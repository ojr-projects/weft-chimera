"""Deterministically generate and SHA256-lock the 3-way splits (DEV / VAL_DEV / VAULT_FINAL).

Strictly metadata-only (donor IDs, aliquot IDs, filenames, chromosome partitions).
NEVER opens or inspects any biological variant coordinates or discovery signals.

Fixes Pass-1 Steers 5 & 6:
  - Steer 5: Hashes PCAWG `donor_unique_id` (from pcawg_sample_sheet.tsv), NOT `aliquot_id`,
    guaranteeing 0 donor overlap across DEV, VAL_DEV, and VAULT_FINAL.
  - Steer 6: Explicitly specifies deterministic seal/exclusion rules for every cross-split
    cell, sex/mitochondrial chromosomes (chrX, chrY, chrM), and inter-chromosomal junctions.
"""

from __future__ import annotations

import csv
import hashlib
import json
import tarfile
import urllib.request
from pathlib import Path
from typing import Dict, List, Set

REPO_ROOT = Path(__file__).resolve().parent.parent
SPLITS_DIR = REPO_ROOT / "splits"
SHARED_DIR = Path("/home/oliver/data/weft_shared")

SPLIT_SEED = "WEFT-Chimera-CP0-20261201"

DEV_CHROMS = ["chr1", "chr3", "chr5", "chr7", "chr9"]
VAL_DEV_CHROMS = ["chr11", "chr13", "chr15", "chr17", "chr19", "chr21"]
VAULT_FINAL_CHROMS = [
    "chr2", "chr4", "chr6", "chr8", "chr10",
    "chr12", "chr14", "chr16", "chr18", "chr20", "chr22",
]
EXCLUDED_CHROMS = ["chrX", "chrY", "chrM"]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _det_bucket(item_id: str, seed: str = SPLIT_SEED) -> float:
    digest = hashlib.sha256(f"{seed}::{item_id}".encode("utf-8")).digest()
    val = int.from_bytes(digest[:8], "big")
    return val / float(1 << 64)


def _list_sv_aliquots(tgz_path: Path) -> List[str]:
    """List aliquot IDs from BEDPE filenames inside a PCAWG SV tarball without reading contents."""
    ids: List[str] = []
    with tarfile.open(tgz_path, "r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            name = Path(member.name).name
            if name.endswith(".bedpe.gz"):
                aliquot = name.split(".")[0]
                ids.append(aliquot)
    return sorted(set(ids))


def _load_aliquot_to_donor(sample_sheet: Path) -> Dict[str, str]:
    """Map PCAWG aliquot_id -> donor_unique_id using pcawg_sample_sheet.tsv."""
    mapping: Dict[str, str] = {}
    with open(sample_sheet, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            aliq = row["aliquot_id"].strip()
            donor = row["donor_unique_id"].strip()
            if aliq and donor:
                if aliq in mapping and mapping[aliq] != donor:
                    raise ValueError(f"Aliquot {aliq} maps to multiple donors: {mapping[aliq]} vs {donor}")
                mapping[aliq] = donor
    return mapping


def _fetch_gse204808_filelist() -> List[Dict[str, str]]:
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE204nnn/GSE204808/suppl/filelist.txt"
    entries: List[Dict[str, str]] = []
    with urllib.request.urlopen(url, timeout=20) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    for line in text.splitlines():
        if not line.startswith("File\t"):
            continue
        parts = line.split("\t")
        if len(parts) >= 5:
            entries.append({
                "filename": parts[1],
                "size_bytes": parts[3],
                "type": parts[4],
            })
    return entries


def main() -> None:
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)

    icgc_tgz = SHARED_DIR / "pcawg" / "consensus_sv" / "final_consensus_sv_bedpe_passonly.icgc.public.tgz"
    tcga_tgz = SHARED_DIR / "pcawg" / "consensus_sv" / "final_consensus_sv_bedpe_passonly.tcga.public.tgz"
    sample_sheet = SHARED_DIR / "pcawg" / "pcawg_sample_sheet.tsv"

    aliq_to_donor = _load_aliquot_to_donor(sample_sheet)
    icgc_aliquots = _list_sv_aliquots(icgc_tgz)
    tcga_aliquots = _list_sv_aliquots(tcga_tgz)

    # Verify every SV aliquot resolves to a donor_unique_id (fallback to aliquot if unmapped, assert none)
    missing_icgc = [a for a in icgc_aliquots if a not in aliq_to_donor]
    missing_tcga = [a for a in tcga_aliquots if a not in aliq_to_donor]
    assert not missing_icgc, f"Unmapped ICGC aliquots: {missing_icgc[:5]}"
    assert not missing_tcga, f"Unmapped TCGA aliquots: {missing_tcga[:5]}"

    # Group aliquots strictly by donor_unique_id so all aliquots of a donor stay together (Steer 5)
    icgc_donor_to_aliqs: Dict[str, List[str]] = {}
    for a in icgc_aliquots:
        icgc_donor_to_aliqs.setdefault(aliq_to_donor[a], []).append(a)
    tcga_donor_to_aliqs: Dict[str, List[str]] = {}
    for a in tcga_aliquots:
        tcga_donor_to_aliqs.setdefault(aliq_to_donor[a], []).append(a)

    icgc_donors = sorted(icgc_donor_to_aliqs.keys())
    tcga_donors = sorted(tcga_donor_to_aliqs.keys())

    # Hash donor_unique_id into DEV (<0.65) vs VAL_DEV (>=0.65)
    dev_donors = sorted([d for d in icgc_donors if _det_bucket(d) < 0.65])
    val_dev_donors = sorted([d for d in icgc_donors if _det_bucket(d) >= 0.65])

    icgc_dev = sorted([a for d in dev_donors for a in icgc_donor_to_aliqs[d]])
    icgc_val_dev = sorted([a for d in val_dev_donors for a in icgc_donor_to_aliqs[d]])

    # Strict disjointness assertions across ALL donors, aliquots, and chromosomes
    dev_d_set: Set[str] = set(dev_donors)
    val_d_set: Set[str] = set(val_dev_donors)
    tcga_d_set: Set[str] = set(tcga_donors)
    assert dev_d_set.isdisjoint(val_d_set), "Donor overlap DEV vs VAL_DEV!"
    assert dev_d_set.isdisjoint(tcga_d_set), "Donor overlap DEV vs VAULT_FINAL!"
    assert val_d_set.isdisjoint(tcga_d_set), "Donor overlap VAL_DEV vs VAULT_FINAL!"
    assert set(icgc_dev).isdisjoint(icgc_val_dev)
    assert set(icgc_dev).isdisjoint(tcga_aliquots)
    assert set(icgc_val_dev).isdisjoint(tcga_aliquots)
    assert len(icgc_dev) + len(icgc_val_dev) == len(icgc_aliquots)
    assert set(DEV_CHROMS).isdisjoint(VAL_DEV_CHROMS)
    assert set(DEV_CHROMS).isdisjoint(VAULT_FINAL_CHROMS)
    assert set(VAL_DEV_CHROMS).isdisjoint(VAULT_FINAL_CHROMS)
    assert len(DEV_CHROMS) + len(VAL_DEV_CHROMS) + len(VAULT_FINAL_CHROMS) == 22

    # Reuse existing GSE204808 filelist if already cached, else fetch metadata
    gse_path = SPLITS_DIR / "gse204808_filelist.json"
    if gse_path.exists():
        with open(gse_path, "r", encoding="utf-8") as fh:
            gse_files = json.load(fh)
    else:
        gse_files = _fetch_gse204808_filelist()

    boundary_rules = {
        "vault_seal_rule": (
            "Any junction where EITHER anchor (chrom_L or chrom_R) lies on a VAULT_FINAL "
            "even chromosome (chr2..22) OR belongs to a VAULT_FINAL donor (TCGA) is SEALED "
            "and MUST NOT be read prior to CP3 sign-off."
        ),
        "interchromosomal_rule": (
            "Inter-chromosomal junctions (chrom_L != chrom_R) belong to a split ONLY if BOTH "
            "anchors lie in that split's chromosome list. Any cross-split translocation touching "
            "a VAULT_FINAL chromosome is SEALED; any DEV<->VAL_DEV translocation is EXCLUDED."
        ),
        "off_diagonal_cells": (
            "ICGC-DEV donors on VAL_DEV chroms, ICGC-VAL_DEV donors on DEV chroms, ICGC donors "
            "on even chroms, and TCGA donors on odd chroms are EXCLUDED (sealed if touching "
            "VAULT_FINAL donors or chroms) so all 3 splits are double-disjoint (donor x locus)."
        ),
        "sex_and_non_autosomal": (
            "chrX, chrY, chrM, and unplaced contigs are EXCLUDED from all primary autosomal analyses."
        ),
        "dedup_key": "donor_unique_id (not aliquot_id) to collapse multi-aliquot clonal breakpoints.",
    }

    common_endpoints = {
        "pcawg_sv_icgc_url": "https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.icgc.public.tgz",
        "pcawg_sv_icgc_sha256": _sha256_file(icgc_tgz),
        "pcawg_sv_tcga_url": "https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.tcga.public.tgz",
        "pcawg_sv_tcga_sha256": _sha256_file(tcga_tgz),
        "pcawg_sample_sheet_local": str(sample_sheet),
        "pcawg_indels_local": "/home/oliver/data/weft_shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz",
        "s1_end_seq_geo_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE204nnn/GSE204808/suppl/",
        "s1_end_seq_n_suppl_files": len(gse_files),
        "circlebase_v2_portal": "http://circlebasev2.beyondthe.top:580/",
        "circlebase_v2_github": "https://github.com/leishenggit/CircleBase2",
        "cresil_github": "https://github.com/visanuwan/cresil",
        "cresil_bioproject": "PRJNA806866",
    }

    dev_manifest = {
        "split": "DEV",
        "seal_status": "OPEN (CP0+)",
        "seed": SPLIT_SEED,
        "hash_unit": "donor_unique_id",
        "chromosomes": DEV_CHROMS,
        "chromosomes_no_chr": [c.replace("chr", "") for c in DEV_CHROMS],
        "excluded_chromosomes": EXCLUDED_CHROMS,
        "pcawg_sv_cohort": "ICGC_DEV_65PCT_BY_DONOR",
        "n_pcawg_sv_donors": len(dev_donors),
        "n_pcawg_sv_aliquots": len(icgc_dev),
        "pcawg_sv_donors": dev_donors,
        "pcawg_sv_aliquots": icgc_dev,
        "boundary_rules": boundary_rules,
        "endpoints": common_endpoints,
    }

    val_dev_manifest = {
        "split": "VAL_DEV",
        "seal_status": "OPEN (CP1+ internal replication & audit follow-ups)",
        "seed": SPLIT_SEED,
        "hash_unit": "donor_unique_id",
        "chromosomes": VAL_DEV_CHROMS,
        "chromosomes_no_chr": [c.replace("chr", "") for c in VAL_DEV_CHROMS],
        "excluded_chromosomes": EXCLUDED_CHROMS,
        "pcawg_sv_cohort": "ICGC_VAL_DEV_35PCT_BY_DONOR",
        "n_pcawg_sv_donors": len(val_dev_donors),
        "n_pcawg_sv_aliquots": len(icgc_val_dev),
        "pcawg_sv_donors": val_dev_donors,
        "pcawg_sv_aliquots": icgc_val_dev,
        "boundary_rules": boundary_rules,
        "endpoints": common_endpoints,
    }

    vault_final_manifest = {
        "split": "VAULT_FINAL",
        "seal_status": "SEALED — DO NOT UNSEAL UNTIL CP3 CLEARS",
        "seed": SPLIT_SEED,
        "hash_unit": "donor_unique_id",
        "chromosomes": VAULT_FINAL_CHROMS,
        "chromosomes_no_chr": [c.replace("chr", "") for c in VAULT_FINAL_CHROMS],
        "excluded_chromosomes": EXCLUDED_CHROMS,
        "tier4_residual_audit_chroms": ["chr18", "chr20", "chr22"],
        "pcawg_sv_cohort": "TCGA_100PCT_BY_DONOR",
        "n_pcawg_sv_donors": len(tcga_donors),
        "n_pcawg_sv_aliquots": len(tcga_aliquots),
        "pcawg_sv_donors": tcga_donors,
        "pcawg_sv_aliquots": tcga_aliquots,
        "boundary_rules": boundary_rules,
        "endpoints": common_endpoints,
    }

    written = {}
    for fname, obj in [
        ("dev_manifest.json", dev_manifest),
        ("val_dev_manifest.json", val_dev_manifest),
        ("vault_final_manifest.json", vault_final_manifest),
    ]:
        p = SPLITS_DIR / fname
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, indent=2, sort_keys=True)
            fh.write("\n")
        written[fname] = _sha256_file(p)

    with open(gse_path, "w", encoding="utf-8") as fh:
        json.dump(gse_files, fh, indent=2, sort_keys=True)
        fh.write("\n")
    written["gse204808_filelist.json"] = _sha256_file(gse_path)

    sums_path = SPLITS_DIR / "SHA256SUMS.txt"
    with open(sums_path, "w", encoding="utf-8") as fh:
        for fname in sorted(written):
            fh.write(f"{written[fname]}  {fname}\n")

    print("Locked donor-disjoint 3-way split manifests (0 donor overlap verified):")
    print(
        f"  DEV        : {len(DEV_CHROMS)} chroms, {len(dev_donors)} donors / {len(icgc_dev)} aliquots "
        f"| sha256={written['dev_manifest.json']}"
    )
    print(
        f"  VAL_DEV    : {len(VAL_DEV_CHROMS)} chroms, {len(val_dev_donors)} donors / {len(icgc_val_dev)} aliquots "
        f"| sha256={written['val_dev_manifest.json']}"
    )
    print(
        f"  VAULT_FINAL: {len(VAULT_FINAL_CHROMS)} chroms, {len(tcga_donors)} donors / {len(tcga_aliquots)} aliquots "
        f"| sha256={written['vault_final_manifest.json']}"
    )
    print(f"  GSE204808  : {len(gse_files)} files | sha256={written['gse204808_filelist.json']}")


if __name__ == "__main__":
    main()
