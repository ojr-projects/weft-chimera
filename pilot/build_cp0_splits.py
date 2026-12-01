"""Deterministically generate and SHA256-lock the 3-way splits (DEV / VAL_DEV / VAULT_FINAL).

Strictly metadata-only (donor IDs, filenames, chromosome partitions).
NEVER opens or inspects any biological variant coordinates or discovery signals.
"""

from __future__ import annotations

import hashlib
import json
import tarfile
import urllib.request
from pathlib import Path
from typing import Dict, List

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

    icgc_aliquots = _list_sv_aliquots(icgc_tgz)
    tcga_aliquots = _list_sv_aliquots(tcga_tgz)

    # Verify strict donor disjointness between ICGC and TCGA
    assert set(icgc_aliquots).isdisjoint(set(tcga_aliquots)), "ICGC and TCGA aliquot overlap!"
    assert set(DEV_CHROMS).isdisjoint(VAL_DEV_CHROMS)
    assert set(DEV_CHROMS).isdisjoint(VAULT_FINAL_CHROMS)
    assert set(VAL_DEV_CHROMS).isdisjoint(VAULT_FINAL_CHROMS)

    icgc_dev = sorted([a for a in icgc_aliquots if _det_bucket(a) < 0.65])
    icgc_val_dev = sorted([a for a in icgc_aliquots if _det_bucket(a) >= 0.65])
    assert len(icgc_dev) + len(icgc_val_dev) == len(icgc_aliquots)

    gse_files = _fetch_gse204808_filelist()

    common_endpoints = {
        "pcawg_sv_icgc_url": "https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.icgc.public.tgz",
        "pcawg_sv_icgc_sha256": _sha256_file(icgc_tgz),
        "pcawg_sv_tcga_url": "https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.tcga.public.tgz",
        "pcawg_sv_tcga_sha256": _sha256_file(tcga_tgz),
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
        "chromosomes": DEV_CHROMS,
        "chromosomes_no_chr": [c.replace("chr", "") for c in DEV_CHROMS],
        "pcawg_sv_cohort": "ICGC_DEV_65PCT",
        "n_pcawg_sv_aliquots": len(icgc_dev),
        "pcawg_sv_aliquots": icgc_dev,
        "s1_end_seq_rule": "GSE204808 breaks restricted to DEV chromosomes only",
        "circlebase_v2_rule": "Human CircleBase V2 Tumor vs Matched Normal restricted to DEV chromosomes",
        "cresil_rule": "Human long-read CReSIL junctions restricted to DEV chromosomes (CP1 Gate 2 replication)",
        "endpoints": common_endpoints,
    }

    val_dev_manifest = {
        "split": "VAL_DEV",
        "seal_status": "OPEN (CP1+ internal replication & audit follow-ups)",
        "seed": SPLIT_SEED,
        "chromosomes": VAL_DEV_CHROMS,
        "chromosomes_no_chr": [c.replace("chr", "") for c in VAL_DEV_CHROMS],
        "pcawg_sv_cohort": "ICGC_VAL_DEV_35PCT",
        "n_pcawg_sv_aliquots": len(icgc_val_dev),
        "pcawg_sv_aliquots": icgc_val_dev,
        "s1_end_seq_rule": "GSE204808 breaks restricted to VAL_DEV chromosomes only",
        "circlebase_v2_rule": "Human CircleBase V2 restricted to VAL_DEV chromosomes",
        "cresil_rule": "Human long-read CReSIL junctions restricted to VAL_DEV chromosomes",
        "endpoints": common_endpoints,
    }

    vault_final_manifest = {
        "split": "VAULT_FINAL",
        "seal_status": "SEALED — DO NOT UNSEAL UNTIL CP3 CLEARS",
        "seed": SPLIT_SEED,
        "chromosomes": VAULT_FINAL_CHROMS,
        "chromosomes_no_chr": [c.replace("chr", "") for c in VAULT_FINAL_CHROMS],
        "tier4_residual_audit_chroms": ["chr18", "chr20", "chr22"],
        "pcawg_sv_cohort": "TCGA_100PCT",
        "n_pcawg_sv_aliquots": len(tcga_aliquots),
        "pcawg_sv_aliquots": tcga_aliquots,
        "s1_end_seq_rule": "GSE204808 breaks restricted to VAULT_FINAL (all even) chromosomes",
        "circlebase_v2_rule": "Human CircleBase V2 on VAULT_FINAL (even) chroms + 100% Mouse 3.6M CircleBase V2",
        "cresil_rule": "Held-out long-read CReSIL junctions on VAULT_FINAL (even) chroms",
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

    # Also save GSE204808 metadata filelist (filenames only)
    gse_path = SPLITS_DIR / "gse204808_filelist.json"
    with open(gse_path, "w", encoding="utf-8") as fh:
        json.dump(gse_files, fh, indent=2, sort_keys=True)
        fh.write("\n")
    written["gse204808_filelist.json"] = _sha256_file(gse_path)

    sums_path = SPLITS_DIR / "SHA256SUMS.txt"
    with open(sums_path, "w", encoding="utf-8") as fh:
        for fname in sorted(written):
            fh.write(f"{written[fname]}  {fname}\n")

    print("Locked 3-way split manifests:")
    print(f"  DEV        : {len(DEV_CHROMS)} chroms, {len(icgc_dev)} ICGC aliquots | sha256={written['dev_manifest.json']}")
    print(f"  VAL_DEV    : {len(VAL_DEV_CHROMS)} chroms, {len(icgc_val_dev)} ICGC aliquots | sha256={written['val_dev_manifest.json']}")
    print(f"  VAULT_FINAL: {len(VAULT_FINAL_CHROMS)} chroms, {len(tcga_aliquots)} TCGA aliquots | sha256={written['vault_final_manifest.json']}")
    print(f"  GSE204808  : {len(gse_files)} supplementary files | sha256={written['gse204808_filelist.json']}")


if __name__ == "__main__":
    main()
