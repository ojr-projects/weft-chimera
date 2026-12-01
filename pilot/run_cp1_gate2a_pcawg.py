"""CP1 Gate 2A: PCAWG HRD vs. HRP Structural Deletions & SVs (DEV Split ONLY).

Strictly uses DEV ICGC donors (1,185) x DEV chromosomes (chr1,3,5,7,9) gated via
`assign_junction_split()`. VAULT_FINAL (TCGA + even chroms) is NEVER read.

Runs frozen WEFT v1.0.0 (`discrete` + `factorial` dd) on:
  - Arm 1 (Primary 1-bp-exact register): PCAWG Consensus MAF Deletions (span >= 32 bp),
    RepeatMasker-masked (hg19), donor-deduped (±32 bp), outer-boundary MH-trimmed,
    exact m in {0,1,2,3,4,5+} stratified.
  - Arm 2 (PCAWG Consensus SV BEDPE, `noDRANGER` assembly-exact DEL/DUP/INV/TRA),
    mapped via `map_bedpe_to_oriented_pair()`, RepeatMasker-masked, donor-deduped,
    MH-trimmed & m-stratified.

Structural-zero policy (Fable CP1 Note 1): `factorial` runs report BOTH the full unexcluded
window AND a boundary-excluded arm via `--exclude-offsets` (`15,16,47,48` for L=64, dropping
all 246 pairs touching those 4 deterministic mismatch positions and leaving 1,770 pairs;
`5,6,17,18` for L=24, dropping 86 pairs and leaving 190 pairs). Per-condition `discrete` arms
test the full window. Writes `results/cp1_gate2a_pcawg.json`.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import sys
import tarfile
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chimera_utils import (
    FROZEN_WEFT_BIN,
    RepeatMaskerIndex,
    assign_junction_split,
    canonicalize_breakpoint_pair,
    dedup_junctions,
    load_fasta_chroms,
    map_bedpe_to_oriented_pair,
    run_weft_discrete,
    run_weft_factorial,
)
from nonb_projector import classify_nonb_pair, parse_lor16, project_theta

REPO_ROOT = Path(__file__).resolve().parent.parent
SHARED = Path("/home/oliver/data/weft_shared")
HG19_FA = SHARED / "pcawg" / "hg19.fa.gz"
HG19_RMSK = SHARED / "annotations" / "hg19_rmsk.txt.gz"
PCAWG_SHEET = SHARED / "pcawg" / "pcawg_sample_sheet.tsv"
PCAWG_SBS = SHARED / "pcawg" / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"
PCAWG_MAF = SHARED / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PCAWG_SV_ICGC = SHARED / "pcawg" / "consensus_sv" / "final_consensus_sv_bedpe_passonly.icgc.public.tgz"


def _gc_q(gc: float) -> int:
    return 0 if gc < 0.36 else (1 if gc < 0.42 else (2 if gc < 0.49 else 3))


def _load_split_context() -> dict:
    dev = json.loads((REPO_ROOT / "splits" / "dev_manifest.json").read_text())
    val = json.loads((REPO_ROOT / "splits" / "val_dev_manifest.json").read_text())
    vlt = json.loads((REPO_ROOT / "splits" / "vault_final_manifest.json").read_text())
    sbs_by_sample = {}
    with open(PCAWG_SBS) as fh:
        for r in csv.DictReader(fh):
            sbs_by_sample[r["Sample Names"]] = float(r["SBS3"])
    aliq_to_donor, donor_sbs3 = {}, {}
    dev_d = set(dev["pcawg_sv_donors"])
    with open(PCAWG_SHEET) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d = r["donor_unique_id"]
            aliq_to_donor[r["aliquot_id"]] = d
            if d in dev_d:
                for col in ("icgc_specimen_id", "submitter_specimen_id", "icgc_sample_id", "aliquot_id"):
                    if r[col] in sbs_by_sample:
                        donor_sbs3[d] = sbs_by_sample[r[col]]
    return {
        "dev_c": set(dev["chromosomes"]),
        "val_c": set(val["chromosomes"]),
        "vlt_c": set(vlt["chromosomes"]),
        "dev_d": dev_d,
        "val_d": set(val["pcawg_sv_donors"]),
        "vlt_d": set(vlt["pcawg_sv_donors"]),
        "aliq_to_donor": aliq_to_donor,
        "donor_sbs3": donor_sbs3,
    }


def _sample_matched_bg(
    fg_recs: List[dict],
    seqs: Dict[str, str],
    rmsk: RepeatMaskerIndex,
    seed: int,
    mult: int = 2,
    half_win: int = 16,
    min_span: int = 32,
) -> List[dict]:
    """Sample real hg19 RepeatMasker-masked non-overlapping background pairs matched on (chrom, span, m_bin, gc_q)."""
    rng = np.random.default_rng([20261201, seed])
    need: Dict[Tuple[str, int, int], List[int]] = defaultdict(list)
    for r in fg_recs:
        for _ in range(mult):
            need[(r["chrom"], r["mh_bin"], r["gc_q"])].append(r["span"])
    bg: List[dict] = []
    used_tiles: set[Tuple[str, int]] = set()
    for (chrom, target_m, target_g), spans in need.items():
        cseq = seqs[chrom]
        clen = len(cseq)
        want = len(spans)
        got = 0
        attempts = 0
        # Cap attempts generously for rare high-m cells
        max_att = max(25000, want * 600)
        while got < want and attempts < max_att:
            attempts += 1
            sp = spans[got]
            # Jitter span ±10% while keeping >= min_span
            sp_j = max(min_span, int(round(sp * rng.uniform(0.90, 1.10))))
            pl = int(rng.integers(5000, clen - sp_j - 5000))
            pr = pl + sp_j
            tl, tr = (chrom, pl // 200), (chrom, pr // 200)
            if tl in used_tiles or tr in used_tiles:
                continue
            cj = canonicalize_breakpoint_pair(
                cseq, pl, cseq, pr, half_win=half_win, trim_mh=True, same_chrom=True
            )
            if cj is None or cj.mh_bin != target_m:
                continue
            if _gc_q(cj.gc_frac) != target_g and attempts < max_att * 0.7:
                continue
            ov_l, _, _ = rmsk.query_interval(chrom, cj.l_env_lo, cj.l_env_hi)
            ov_r, _, _ = rmsk.query_interval(chrom, cj.r_env_lo, cj.r_env_hi)
            if ov_l or ov_r:
                continue
            used_tiles.add(tl)
            used_tiles.add(tr)
            bg.append({
                "chrom": chrom, "span": sp_j, "seq64": cj.seq64,
                "mh_len": cj.mh_len, "mh_bin": cj.mh_bin, "gc_q": _gc_q(cj.gc_frac),
            })
            got += 1
    return bg


def _summarize_weft_o2(summary: dict, o2: List[dict], is_factorial: bool = False, half_win: int = 16) -> dict:
    g2_col = "g2_dd" if is_factorial else "g2"
    lor_col = "lor_diff_16" if is_factorial else "lor_16"
    split_at = 2 * half_win
    sig_01 = []
    class_counts: Dict[str, int] = {}
    for r in o2:
        if int(r["excluded"]) != 0:
            continue
        p_adj = float(r["p_adj"])
        if p_adj <= 0.01:
            i, j = int(r["i"]), int(r["j"])
            reg = "trans-LR" if (i < split_at <= j) else ("cis-L" if j < split_at else "cis-R")
            proj = project_theta(parse_lor16(r[lor_col]))
            cls = classify_nonb_pair(proj, regime=reg)
            key = f"{reg}:{cls}"
            class_counts[key] = class_counts.get(key, 0) + 1
            sig_01.append({
                "pair": [i, j], "regime": reg, "class": cls,
                "g2": round(float(r[g2_col]), 2), "p_emp": float(r["p_emp"]), "p_adj": p_adj,
                "cos_id": round(proj["cos_id"], 3), "cos_WC": round(proj["cos_WC"], 3),
                "cos_RY": round(proj["cos_RY_mirror"], 3), "c_RY": round(proj["c_RY"], 3),
            })
    sig_01.sort(key=lambda x: x["g2"], reverse=True)
    # Gapped trans-(L,R) pairs within 1..min(6, half_win-1) bp outside B^out
    dmax = min(6, half_win - 1)
    gapped_trans_hits = [
        h for h in sig_01
        if h["regime"] == "trans-LR"
        and (
            (half_win + 1 <= h["pair"][0] <= half_win + dmax and split_at + half_win + 1 <= h["pair"][1] <= split_at + half_win + dmax)
            or (half_win - 1 - dmax <= h["pair"][0] <= half_win - 2 and split_at + half_win - 1 - dmax <= h["pair"][1] <= split_at + half_win - 2)
        )
    ]
    cis_hits = [h for h in sig_01 if h["regime"] in ("cis-L", "cis-R")]
    top_all = max((r for r in o2 if int(r["excluded"]) == 0), key=lambda x: float(x[g2_col]))
    return {
        "lambda_1": float(summary["lambda_1"]),
        "lambda_2": float(summary["lambda_2"]),
        "sig_005_o1": int(summary["sig_005_o1"]),
        "sig_005_o2": int(summary["sig_005_o2"]),
        "sig_001_o2": len(sig_01),
        "n_gapped_trans_1_6bp_001": len(gapped_trans_hits),
        "n_cis_001": len(cis_hits),
        "sig_001_class_counts": class_counts,
        "top_pair_overall": {
            "pair": [int(top_all["i"]), int(top_all["j"])],
            "g2": round(float(top_all[g2_col]), 2),
            "p_emp": float(top_all["p_emp"]),
            "p_adj": float(top_all["p_adj"]),
        },
        "top_sig_001": sig_01[:20],
    }


def run_arm_maf(ctx: dict, seqs: Dict[str, str], rmsk: RepeatMaskerIndex, min_span: int = 32, half_win: int = 16, seed_base: int = 500) -> dict:
    """Exact 1-bp PCAWG Consensus MAF deletions (span >= min_span, window L = 4*half_win) in DEV."""
    raw_hrd, raw_hrp = [], []
    exact_ref_ok, exact_ref_tot = 0, 0
    with gzip.open(PCAWG_MAF, "rt") as gz:
        hdr = gz.readline().rstrip("\n").split("\t")
        ic, is_, ie, iv, ir, ib = (
            hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("End_position"),
            hdr.index("Variant_Type"), hdr.index("Reference_Allele"), hdr.index("Tumor_Sample_Barcode"),
        )
        for line in gz:
            p = line.split("\t")
            if p[iv] != "DEL" or len(p[ir]) < min_span:
                continue
            donor = ctx["aliq_to_donor"].get(p[ib])
            if not donor:
                continue
            sp = assign_junction_split(
                "pcawg_indel", p[ic], p[ic], ctx["dev_c"], ctx["val_c"], ctx["vlt_c"],
                donor_id=donor, dev_donors=ctx["dev_d"], val_dev_donors=ctx["val_d"], vault_donors=ctx["vlt_d"],
            )
            if sp != "DEV":
                continue
            s3 = ctx["donor_sbs3"].get(donor, -1.0)
            if s3 < 500.0 and s3 != 0.0:
                continue
            chrom = f"chr{p[ic]}"
            s0, e0 = int(p[is_]) - 1, int(p[ie])
            exact_ref_tot += 1
            if seqs[chrom][s0:e0] == p[ir].upper():
                exact_ref_ok += 1
            rec = (donor, chrom, s0, chrom, e0)
            if s3 >= 500.0:
                raw_hrd.append(rec)
            else:
                raw_hrp.append(rec)

    def _process(raw_list: List[Tuple[str, str, int, str, int]]) -> Tuple[List[dict], List[dict]]:
        kept = dedup_junctions(raw_list, radius=32)
        masked, unmasked = [], []
        for idx in kept:
            donor, chrom, s0, _, e0 = raw_list[idx]
            cj = canonicalize_breakpoint_pair(
                seqs[chrom], s0, seqs[chrom], e0, half_win=half_win, trim_mh=True, same_chrom=True
            )
            if cj is None:
                continue
            ov_l, _, _ = rmsk.query_interval(chrom, cj.l_env_lo, cj.l_env_hi)
            ov_r, _, _ = rmsk.query_interval(chrom, cj.r_env_lo, cj.r_env_hi)
            item = {
                "donor": donor, "chrom": chrom, "span": e0 - s0, "seq64": cj.seq64,
                "mh_len": cj.mh_len, "mh_bin": cj.mh_bin, "gc_q": _gc_q(cj.gc_frac),
                "rmsk_any": ov_l or ov_r,
            }
            unmasked.append(item)
            if not item["rmsk_any"]:
                masked.append(item)
        return masked, unmasked

    hrd_m, hrd_u = _process(raw_hrd)
    hrp_m, hrp_u = _process(raw_hrp)
    bg_hrd = _sample_matched_bg(hrd_m, seqs, rmsk, seed=seed_base + 1, mult=2, half_win=half_win, min_span=min_span)
    bg_hrp = _sample_matched_bg(hrp_m, seqs, rmsk, seed=seed_base + 2, mult=2, half_win=half_win, min_span=min_span)

    L = 4 * half_win
    offs = list(range(L))
    b_offs = [half_win - 1, half_win, 3 * half_win - 1, 3 * half_win]

    # 1. HRD vs matched bg (discrete, excluding deterministic mismatch positions b_offs in sensitivity too)
    s_h, o2_h = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrd_m]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in bg_hrd],
        n_perm=1000, seed=seed_base * 10 + 1, threads=8, offsets=offs,
    )
    # 2. HRP vs matched bg (discrete)
    s_p, o2_p = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrp_m]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in bg_hrp],
        n_perm=1000, seed=seed_base * 10 + 2, threads=8, offsets=offs,
    )
    # 3. Direct HRD vs HRP (discrete, exact m x gc_q stratified)
    s_dir, o2_dir = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrd_m]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrp_m],
        n_perm=1000, seed=seed_base * 10 + 3, threads=8, offsets=offs,
    )
    # 4. Factorial dd: HRD (cond=1) vs HRP (cond=0) against matched hg19 bg
    fact_rows = (
        [(r["seq64"], 1, 1, f"m{r['mh_bin']}") for r in hrd_m]
        + [(r["seq64"], 1, 0, f"m{r['mh_bin']}") for r in bg_hrd]
        + [(r["seq64"], 0, 1, f"m{r['mh_bin']}") for r in hrp_m]
        + [(r["seq64"], 0, 0, f"m{r['mh_bin']}") for r in bg_hrp]
    )
    s_dd, o2_dd = run_weft_factorial(
        fact_rows, n_perm=1000, seed=seed_base * 10 + 4, threads=8, offsets=offs,
    )
    s_dd_ex, o2_dd_ex = run_weft_factorial(
        fact_rows, n_perm=1000, seed=seed_base * 10 + 5, threads=8, offsets=offs, exclude_offsets=b_offs,
    )

    return {
        "min_span": min_span, "half_win": half_win, "window_len": L, "boundary_offsets": b_offs,
        "exact_hg19_ref_match": f"{exact_ref_ok}/{exact_ref_tot}",
        "counts": {
            "raw_hrd": len(raw_hrd), "raw_hrp": len(raw_hrp),
            "unmasked_dedup_hrd": len(hrd_u), "unmasked_dedup_hrp": len(hrp_u),
            "masked_dedup_hrd": len(hrd_m), "masked_dedup_hrp": len(hrp_m),
            "bg_hrd": len(bg_hrd), "bg_hrp": len(bg_hrp),
            "hrd_mh_hist": dict(sorted(Counter(r["mh_bin"] for r in hrd_m).items())),
            "hrp_mh_hist": dict(sorted(Counter(r["mh_bin"] for r in hrp_m).items())),
            "hrd_mean_mh": round(float(np.mean([r["mh_len"] for r in hrd_m])), 3),
            "hrp_mean_mh": round(float(np.mean([r["mh_len"] for r in hrp_m])), 3),
        },
        "hrd_vs_bg_discrete": _summarize_weft_o2(s_h, o2_h, is_factorial=False, half_win=half_win),
        "hrp_vs_bg_discrete": _summarize_weft_o2(s_p, o2_p, is_factorial=False, half_win=half_win),
        "hrd_vs_hrp_direct_discrete": _summarize_weft_o2(s_dir, o2_dir, is_factorial=False, half_win=half_win),
        "hrd_vs_hrp_factorial_dd_full": _summarize_weft_o2(s_dd, o2_dd, is_factorial=True, half_win=half_win),
        "hrd_vs_hrp_factorial_dd_excl_boundary": _summarize_weft_o2(s_dd_ex, o2_dd_ex, is_factorial=True, half_win=half_win),
    }


def run_arm_sv_bedpe(ctx: dict, seqs: Dict[str, str], rmsk: RepeatMaskerIndex) -> dict:
    """Arm 2: PCAWG Consensus SV BEDPE (DEV ICGC, noDRANGER assembly-exact DEL/DUP/INV/TRA)."""
    raw_hrd, raw_hrp = [], []
    with tarfile.open(PCAWG_SV_ICGC, "r:gz") as tf:
        for m in tf.getmembers():
            if not (m.isfile() and m.name.endswith(".bedpe.gz")):
                continue
            aliq = Path(m.name).name.split(".")[0]
            donor = ctx["aliq_to_donor"].get(aliq)
            if not donor or donor not in ctx["dev_d"]:
                continue
            s3 = ctx["donor_sbs3"].get(donor, -1.0)
            if s3 < 500.0 and s3 != 0.0:
                continue
            with gzip.open(tf.extractfile(m), "rt") as gz:
                gz.readline()
                for line in gz:
                    p = line.rstrip("\n").split("\t")
                    if "dRANGER" in p[11]:
                        continue
                    sp = assign_junction_split(
                        "pcawg_sv", p[0], p[3], ctx["dev_c"], ctx["val_c"], ctx["vlt_c"],
                        donor_id=donor, dev_donors=ctx["dev_d"], val_dev_donors=ctx["val_d"], vault_donors=ctx["vlt_d"],
                    )
                    if sp != "DEV":
                        continue
                    cl, pl, sl, cr, pr, sr = map_bedpe_to_oriented_pair(
                        f"chr{p[0]}", int(p[1]), p[8], f"chr{p[3]}", int(p[4]), p[9]
                    )
                    # For SNOWMAN/BRASS DELs using overlap-MH coordinates (L[:pl] suffix == R[pr:] prefix),
                    # detect exact overlap k_ov and shift pr -> pr + k_ov so canonicalizer recovers full MH!
                    if p[10] == "DEL" and cl == cr and sl == "+" and sr == "+":
                        cseq = seqs[cl]
                        k_ov = 0
                        for k in range(1, 25):
                            if pl - k >= 0 and pr + k <= len(cseq) and cseq[pl - k : pl] == cseq[pr : pr + k]:
                                k_ov = k
                        pr = pr + k_ov
                    rec = (donor, cl, pl, cr, pr, sl, sr, p[10])
                    if s3 >= 500.0:
                        raw_hrd.append(rec)
                    else:
                        raw_hrp.append(rec)

    def _proc_sv(raw: List[tuple]) -> List[dict]:
        kept = dedup_junctions([(r[0], r[1], r[2], r[3], r[4]) for r in raw], radius=32)
        out = []
        for idx in kept:
            donor, cl, pl, cr, pr, sl, sr, svcls = raw[idx]
            cj = canonicalize_breakpoint_pair(
                seqs[cl], pl, seqs[cr], pr, trim_mh=True, same_chrom=(cl == cr), strand_l=sl, strand_r=sr
            )
            if cj is None:
                continue
            ov_l, _, _ = rmsk.query_interval(cl, cj.l_env_lo, cj.l_env_hi)
            ov_r, _, _ = rmsk.query_interval(cr, cj.r_env_lo, cj.r_env_hi)
            if ov_l or ov_r:
                continue
            out.append({
                "donor": donor, "chrom": cl, "span": abs(pr - pl) if cl == cr else 100000,
                "seq64": cj.seq64, "mh_len": cj.mh_len, "mh_bin": cj.mh_bin, "gc_q": _gc_q(cj.gc_frac),
                "svclass": svcls,
            })
        return out

    hrd_m = _proc_sv(raw_hrd)
    hrp_m = _proc_sv(raw_hrp)
    bg_hrd = _sample_matched_bg(hrd_m, seqs, rmsk, seed=601, mult=2)
    bg_hrp = _sample_matched_bg(hrp_m, seqs, rmsk, seed=602, mult=2)

    s_h, o2_h = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrd_m]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in bg_hrd],
        n_perm=1000, seed=6101, threads=8,
    )
    s_dir, o2_dir = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrd_m]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in hrp_m],
        n_perm=1000, seed=6102, threads=8,
    )
    fact_rows = (
        [(r["seq64"], 1, 1, f"m{r['mh_bin']}") for r in hrd_m]
        + [(r["seq64"], 1, 0, f"m{r['mh_bin']}") for r in bg_hrd]
        + [(r["seq64"], 0, 1, f"m{r['mh_bin']}") for r in hrp_m]
        + [(r["seq64"], 0, 0, f"m{r['mh_bin']}") for r in bg_hrp]
    )
    s_dd_ex, o2_dd_ex = run_weft_factorial(
        fact_rows, n_perm=1000, seed=6103, threads=8, offsets=list(range(64)), exclude_offsets=[15, 16, 47, 48],
    )
    return {
        "counts": {
            "masked_dedup_hrd": len(hrd_m), "masked_dedup_hrp": len(hrp_m),
            "hrd_mean_mh": round(float(np.mean([r["mh_len"] for r in hrd_m])), 3),
            "hrp_mean_mh": round(float(np.mean([r["mh_len"] for r in hrp_m])), 3),
            "hrd_mh_hist": dict(sorted(Counter(r["mh_bin"] for r in hrd_m).items())),
            "hrp_mh_hist": dict(sorted(Counter(r["mh_bin"] for r in hrp_m).items())),
        },
        "hrd_vs_bg_discrete": _summarize_weft_o2(s_h, o2_h, is_factorial=False),
        "hrd_vs_hrp_direct_discrete": _summarize_weft_o2(s_dir, o2_dir, is_factorial=False),
        "hrd_vs_hrp_factorial_dd_excl_boundary": _summarize_weft_o2(s_dd_ex, o2_dd_ex, is_factorial=True),
    }


def main() -> None:
    t0 = time.time()
    ctx = _load_split_context()
    dev_chroms = sorted(ctx["dev_c"])
    print(f"Loading hg19 DEV chroms ONLY: {dev_chroms}", flush=True)
    seqs = load_fasta_chroms(HG19_FA, chroms=dev_chroms)
    rmsk = RepeatMaskerIndex.from_ucsc_rmsk(HG19_RMSK, chroms=dev_chroms)
    print(f"Loaded hg19 + rmsk in {time.time()-t0:.1f}s", flush=True)

    arm1 = run_arm_maf(ctx, seqs, rmsk, min_span=32, half_win=16, seed_base=500)
    print("\n=== ARM 1: PCAWG MAF DEL>=32 bp (L=64, DEV, RepeatMasker-masked, MH-trimmed) ===", flush=True)
    print("  Counts:", arm1["counts"], flush=True)
    for k in ("hrd_vs_bg_discrete", "hrp_vs_bg_discrete", "hrd_vs_hrp_direct_discrete", "hrd_vs_hrp_factorial_dd_full", "hrd_vs_hrp_factorial_dd_excl_boundary"):
        v = arm1[k]
        print(f"  [{k}] sig001={v['sig_001_o2']} gapped_trans={v['n_gapped_trans_1_6bp_001']} cis={v['n_cis_001']} lam2={v['lambda_2']:.3f} top={v['top_pair_overall']} classes={v['sig_001_class_counts']}", flush=True)

    arm3 = run_arm_maf(ctx, seqs, rmsk, min_span=12, half_win=6, seed_base=700)
    print("\n=== ARM 3: PCAWG MAF DEL>=12 bp (ID6-powered, L=24, DEV, RepeatMasker-masked, MH-trimmed) ===", flush=True)
    print("  Counts:", arm3["counts"], flush=True)
    for k in ("hrd_vs_bg_discrete", "hrp_vs_bg_discrete", "hrd_vs_hrp_direct_discrete", "hrd_vs_hrp_factorial_dd_full", "hrd_vs_hrp_factorial_dd_excl_boundary"):
        v = arm3[k]
        print(f"  [{k}] sig001={v['sig_001_o2']} gapped_trans={v['n_gapped_trans_1_6bp_001']} cis={v['n_cis_001']} lam2={v['lambda_2']:.3f} top={v['top_pair_overall']} classes={v['sig_001_class_counts']}", flush=True)

    arm2 = run_arm_sv_bedpe(ctx, seqs, rmsk)
    print("\n=== ARM 2: PCAWG SV BEDPE noDRANGER (DEV, RepeatMasker-masked, MH-trimmed) ===", flush=True)
    print("  Counts:", arm2["counts"], flush=True)
    for k in ("hrd_vs_bg_discrete", "hrd_vs_hrp_direct_discrete", "hrd_vs_hrp_factorial_dd_excl_boundary"):
        v = arm2[k]
        print(f"  [{k}] sig001={v['sig_001_o2']} gapped_trans={v['n_gapped_trans_1_6bp_001']} cis={v['n_cis_001']} lam2={v['lambda_2']:.3f} top={v['top_pair_overall']} classes={v['sig_001_class_counts']}", flush=True)

    out_path = REPO_ROOT / "results" / "cp1_gate2a_pcawg.json"
    with open(out_path, "w") as fh:
        json.dump(
            {
                "weft_bin": FROZEN_WEFT_BIN,
                "dev_chroms": dev_chroms,
                "arm1_maf_del32": arm1,
                "arm2_sv_bedpe_nodranger": arm2,
                "arm3_maf_del12_L24": arm3,
                "elapsed_sec": round(time.time() - t0, 2),
            },
            fh,
            indent=2,
        )
    print(f"\nWrote {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
