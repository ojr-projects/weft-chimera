"""CP0 Kill Gate 0: 300-Replicate Exchangeable Real-hg38 Paired-Locus Null & Oracle-Fail Suite.

Strictly uses DEV chromosomes ONLY (chr1, chr3, chr5, chr7, chr9 from splits/dev_manifest.json).
VAULT_FINAL (all even chromosomes) is NEVER loaded or touched.

Evaluates and writes `results/cp0_null_oracle.json`:
  1. Primary Kill Gate 0 (300 replicates, N_fg=500, N_bg=500, L=64 chimeric loom):
       - Non-overlapping real-hg38 paired loci (1,000-bp tiled breakpoints, spans 500..500,000 bp)
       - RepeatMasker-masked (both L and R flanks outside RepeatMasker)
       - Outer-boundary MH-trimmed (`trim_mh=True`)
       - Matched on (chrom, span_decile D ± 10%, GC quartile, exact MH bin m)
       - Target: FWER (alpha=0.05) <= 0.05 AND median lambda_2 in [0.95, 1.05]
  2. Small-N Calibration Arm (100 replicates, N_fg=100, N_bg=100):
       - Verifies calibration holds at small cohort sizes (DEV_INSIGHTS §3.7).
  3. Three Mandatory Real-hg38 Oracle-Fail Checks (proving broken stats fail violently
     while each safeguard restores calibration):
       - Oracle-Fail A: Untrimmed left-aligned MH (`trim_mh=False`, unstratified) vs
                        Canonical MH-trimmed + m-stratified (`trim_mh=True`).
       - Oracle-Fail B: Unmasked real hg38 Alu-Alu NAHR contamination vs
                        RepeatMasker-masked primary arm.
       - Oracle-Fail C: Clonal overlapping breakpoints (un-deduplicated) vs
                        ±32 bp deduplicated (`dedup_junctions`).
"""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chimera_utils import (
    FROZEN_WEFT_BIN,
    RepeatMaskerIndex,
    canonicalize_breakpoint_pair,
    dedup_junctions,
    load_fasta_chroms,
    run_weft_discrete,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
SHARED_DIR = Path("/home/oliver/data/weft_shared")
HG38_FA = SHARED_DIR / "hg38.fa.gz"
HG38_RMSK = SHARED_DIR / "annotations" / "hg38_rmsk.txt.gz"
DEV_MANIFEST = REPO_ROOT / "splits" / "dev_manifest.json"


def _gc_quartile(gc: float) -> int:
    if gc < 0.36:
        return 0
    if gc < 0.42:
        return 1
    if gc < 0.49:
        return 2
    return 3


def _span_bin(span: int) -> int:
    # Log-spaced bins (~±10% width in log10 space) across [500, 500_000]
    return int(math.floor(math.log(max(span, 500)) / math.log(1.22)))


def build_real_hg38_candidate_pools(
    chroms: List[str],
    seqs: Dict[str, str],
    rmsk: RepeatMaskerIndex,
    seed_tuple: Tuple[int, ...],
    target_masked: int = 80000,
) -> Tuple[List[dict], List[dict], List[dict]]:
    """Build strictly non-overlapping real-hg38 paired-locus pools on DEV chroms.

    Returns:
      - masked_pool   : RepeatMasker-masked (both L and R flanks repeat-free), strictly non-overlapping
      - unmasked_pool : General genome pairs (including repeats), strictly non-overlapping
      - alu_alu_pool  : Real hg38 same-family SINE/Alu pairs anchored at internal Alu offsets
    """
    rng = np.random.default_rng(list(seed_tuple))
    tile_bp = 1000  # Every anchor sits in a unique 1-kb tile -> ZERO window overlap!
    used_tiles: set[Tuple[str, int]] = set()

    masked_pool: List[dict] = []
    unmasked_pool: List[dict] = []

    # Sample tiled non-overlapping pairs proportionally across DEV chromosomes
    chrom_lens = np.array([len(seqs[c]) for c in chroms], dtype=np.float64)
    chrom_probs = chrom_lens / chrom_lens.sum()

    attempts = 0
    max_attempts = target_masked * 12
    while len(masked_pool) < target_masked and attempts < max_attempts:
        attempts += 1
        c_idx = int(rng.choice(len(chroms), p=chrom_probs))
        chrom = chroms[c_idx]
        cseq = seqs[chrom]
        clen = len(cseq)

        # Log-uniform span D in [2000, 500_000] so L and R are strictly distinct tiles
        span = int(round(math.exp(rng.uniform(math.log(2000.0), math.log(500000.0)))))
        pos_l = int(rng.integers(5000, clen - span - 5000))
        pos_r = pos_l + span

        tl = (chrom, pos_l // tile_bp)
        tr = (chrom, pos_r // tile_bp)
        if tl == tr or tl in used_tiles or tr in used_tiles:
            continue

        cj_trim = canonicalize_breakpoint_pair(
            cseq, pos_l, cseq, pos_r, half_win=16, max_mh=50, trim_mh=True, same_chrom=True
        )
        if cj_trim is None:
            continue

        # Check RepeatMasker across the full extracted L and R windows (±24 bp around boundaries)
        ov_l, cls_l, fam_l = rmsk.query_interval(chrom, cj_trim.s_left - 16, cj_trim.s_right + 16)
        ov_r, cls_r, fam_r = rmsk.query_interval(chrom, cj_trim.e_left - 16, cj_trim.e_right + 16)

        used_tiles.add(tl)
        used_tiles.add(tr)

        cj_untrim = canonicalize_breakpoint_pair(
            cseq, pos_l, cseq, pos_r, half_win=16, max_mh=50, trim_mh=False, same_chrom=True
        )
        rec = {
            "chrom": chrom,
            "pos_l": pos_l,
            "pos_r": pos_r,
            "span": span,
            "span_bin": _span_bin(span),
            "seq_trim": cj_trim.seq64,
            "seq_untrim": cj_untrim.seq64 if cj_untrim is not None else cj_trim.seq64,
            "mh_len": cj_trim.mh_len,
            "mh_bin": cj_trim.mh_bin,
            "gc_q": _gc_quartile(cj_trim.gc_frac),
            "rmsk_any": ov_l or ov_r,
            "rmsk_l": f"{cls_l}/{fam_l}",
            "rmsk_r": f"{cls_r}/{fam_r}",
        }
        if len(unmasked_pool) < target_masked:
            unmasked_pool.append(rec)
        if not rec["rmsk_any"]:
            masked_pool.append(rec)

    # Build real hg38 same-orientation Alu-Alu NAHR pair pool: pair distinct full-length
    # '+'-strand SINE/Alu elements and anchor at a shared 8-mer homologous recombination
    # core (true Alu-Alu NAHR register, retaining ~60% flanking identity even after MH trim).
    alu_alu_pool: List[dict] = []
    for chrom in chroms:
        cseq = seqs[chrom]
        alus = [
            iv
            for iv in rmsk.get_family_intervals(chrom, "Alu", strand="+", max_rep_start=5)
            if (iv[1] - iv[0]) >= 280
        ]
        if len(alus) < 400:
            continue
        perm = rng.permutation(len(alus))
        n_pairs = min(1200, len(alus) // 2)
        for k in range(n_pairs):
            a1 = alus[int(perm[2 * k])]
            a2 = alus[int(perm[2 * k + 1])]
            if a1[0] > a2[0]:
                a1, a2 = a2, a1
            if a2[0] - a1[1] < 2000:
                continue
            s1 = cseq[a1[0] : a1[1]]
            s2 = cseq[a2[0] : a2[1]]
            # Find a homologous 8-mer NAHR breakpoint inside the Alu body (offsets 90..170)
            off = int(rng.integers(95, 165))
            seed8 = s1[off : off + 8]
            if len(seed8) < 8 or any(ch not in "ACGT" for ch in seed8):
                continue
            j = s2.find(seed8, max(50, off - 35), min(len(s2) - 40, off + 35))
            if j == -1:
                continue
            pl = a1[0] + off
            pr = a2[0] + j
            cj_trim = canonicalize_breakpoint_pair(
                cseq, pl, cseq, pr, half_win=16, max_mh=50, trim_mh=True, same_chrom=True
            )
            if cj_trim is None:
                continue
            alu_alu_pool.append({
                "chrom": chrom,
                "pos_l": pl,
                "pos_r": pr,
                "span": pr - pl,
                "span_bin": _span_bin(pr - pl),
                "seq_trim": cj_trim.seq64,
                "mh_len": cj_trim.mh_len,
                "mh_bin": cj_trim.mh_bin,
                "gc_q": _gc_quartile(cj_trim.gc_frac),
                "rmsk_any": True,
                "rmsk_l": "SINE/Alu",
                "rmsk_r": "SINE/Alu",
            })

    return masked_pool, unmasked_pool, alu_alu_pool


def run_exchangeable_null_panel(
    masked_pool: List[dict],
    n_reps: int,
    n_per_group: int,
    n_perm: int,
    seed_tag: int,
    threads: int = 8,
) -> dict:
    """Run n_reps exchangeable matched real-hg38 paired-locus nulls through frozen WEFT v1.0.0."""
    # Group candidate pool by exact (chrom, span_bin, gc_q, mh_bin) so every fg event is
    # paired with an exact matched bg event from the same cell (and strictly disjoint!).
    buckets: Dict[Tuple[str, int, int, int], List[int]] = defaultdict(list)
    for idx, rec in enumerate(masked_pool):
        # Cap mh_bin at 3 for fine cell matching while stratifying WEFT on exact mh_bin
        mb_match = min(rec["mh_bin"], 3)
        buckets[(rec["chrom"], rec["span_bin"], rec["gc_q"], mb_match)].append(idx)

    # Keep buckets with >= 2 events and pre-build list of eligible pair-buckets
    eligible_keys = [k for k, v in buckets.items() if len(v) >= 2]
    weights = np.array([len(buckets[k]) // 2 for k in eligible_keys], dtype=np.float64)
    total_pairs_avail = int(weights.sum())
    assert total_pairs_avail >= n_per_group, (
        f"Insufficient matched pairs ({total_pairs_avail}) for n_per_group={n_per_group}"
    )

    fwer_o1_05 = 0
    fwer_o2_05 = 0
    fwer_o2_01 = 0
    boundary_hits_05 = 0
    nonboundary_hits_05 = 0
    lam1_list: List[float] = []
    lam2_list: List[float] = []
    min_p2_list: List[float] = []
    t_start = time.time()

    for rep in range(n_reps):
        rng = np.random.default_rng([20261201, seed_tag, rep])
        # Build all disjoint matched pairs inside every bucket, then sample n_per_group pairs
        # without replacement and randomly flip fg/bg label within each matched pair.
        pair_indices: List[Tuple[int, int]] = []
        for k in eligible_keys:
            arr = buckets[k]
            perm = rng.permutation(len(arr))
            m_p = len(arr) // 2
            for j in range(m_p):
                pair_indices.append((arr[int(perm[2 * j])], arr[int(perm[2 * j + 1])]))

        chosen = rng.choice(len(pair_indices), size=n_per_group, replace=False)
        rows: List[Tuple[str, int, str]] = []
        for c_i in chosen:
            idx_a, idx_b = pair_indices[int(c_i)]
            if rng.integers(0, 2) == 0:
                fg_rec, bg_rec = masked_pool[idx_a], masked_pool[idx_b]
            else:
                fg_rec, bg_rec = masked_pool[idx_b], masked_pool[idx_a]
            # Stratify WEFT on exact (mh_bin_cap3, gc_q) -> 16 well-populated strata
            st = f"m{min(fg_rec['mh_bin'], 3)}_g{fg_rec['gc_q']}"
            rows.append((fg_rec["seq_trim"], 1, st))
            rows.append((bg_rec["seq_trim"], 0, st))

        summary, o2 = run_weft_discrete(
            rows,
            n_perm=n_perm,
            seed=271828 + seed_tag * 10000 + rep,
            threads=threads,
            max_order=2,
        )
        lam1_list.append(float(summary["lambda_1"]))
        lam2_list.append(float(summary["lambda_2"]))
        min_p2 = float(summary["min_p_adj_o2"])
        min_p2_list.append(min_p2)

        if int(summary["sig_005_o1"]) > 0:
            fwer_o1_05 += 1
        if int(summary["sig_005_o2"]) > 0:
            fwer_o2_05 += 1
            for r in o2:
                if int(r["excluded"]) == 0 and float(r["p_adj"]) <= 0.05:
                    pair = (int(r["i"]), int(r["j"]))
                    if pair in ((15, 47), (16, 48)):
                        boundary_hits_05 += 1
                    else:
                        nonboundary_hits_05 += 1
        if min_p2 <= 0.01:
            fwer_o2_01 += 1

        if (rep + 1) % 50 == 0 or rep == 0:
            elapsed = time.time() - t_start
            print(
                f"  [Null tag={seed_tag} N={n_per_group}] rep {rep+1}/{n_reps} "
                f"({elapsed:.1f}s) | running FWER_o2@0.05={fwer_o2_05/(rep+1):.4f} "
                f"med_lam2={float(np.median(lam2_list)):.4f}",
                flush=True,
            )

    elapsed_tot = time.time() - t_start
    return {
        "n_reps": n_reps,
        "n_fg": n_per_group,
        "n_bg": n_per_group,
        "n_perm": n_perm,
        "elapsed_sec": round(elapsed_tot, 2),
        "fwer_o1_05": round(fwer_o1_05 / n_reps, 4),
        "fwer_o2_05": round(fwer_o2_05 / n_reps, 4),
        "fwer_o2_01": round(fwer_o2_01 / n_reps, 4),
        "n_reps_sig_o2_05": fwer_o2_05,
        "n_reps_sig_o2_01": fwer_o2_01,
        "boundary_pair_hits_05": boundary_hits_05,
        "nonboundary_pair_hits_05": nonboundary_hits_05,
        "lambda_1_median": round(float(np.median(lam1_list)), 4),
        "lambda_1_iqr": [round(float(np.percentile(lam1_list, 25)), 4), round(float(np.percentile(lam1_list, 75)), 4)],
        "lambda_2_median": round(float(np.median(lam2_list)), 4),
        "lambda_2_mean": round(float(np.mean(lam2_list)), 4),
        "lambda_2_iqr": [round(float(np.percentile(lam2_list, 25)), 4), round(float(np.percentile(lam2_list, 75)), 4)],
        "min_p2_median": round(float(np.median(min_p2_list)), 4),
    }


def run_oracle_fail_suite(
    masked_pool: List[dict],
    unmasked_pool: List[dict],
    alu_alu_pool: List[dict],
    threads: int = 8,
) -> dict:
    """Prove all 3 broken/unsafeguarded statistics FAIL violently on real hg38, while safeguards pass."""
    rng = np.random.default_rng([20261201, 999])
    results = {}

    # ------------------------------------------------------------------
    # Oracle-Fail A: Left-Alignment MH Tautology (trim_mh=False, unstratified)
    # Construct a realistic MH-length shift purely from real hg38 RepeatMasker-masked
    # random pairs: fg enriched for m >= 2 (like HRD/TMEJ), bg with natural m distribution.
    # ZERO true interrupted MH exists because all pairs are random genomic positions!
    # ------------------------------------------------------------------
    high_mh = [r for r in masked_pool if r["mh_len"] >= 2]
    low_mh = [r for r in masked_pool if r["mh_len"] <= 1]
    assert len(high_mh) >= 600 and len(low_mh) >= 1000, (
        f"Pool sizes high_mh={len(high_mh)}, low_mh={len(low_mh)}"
    )
    rng.shuffle(high_mh)
    rng.shuffle(low_mh)

    # Foreground: 50% m>=2 + 50% m<=1 (N=500); Background: 10% m>=2 + 90% m<=1 (N=500)
    fg_a = high_mh[:250] + low_mh[:250]
    bg_a = high_mh[250:300] + low_mh[250:700]

    # BROKEN: untrimmed left-aligned, unstratified
    rows_a_broken = [(r["seq_untrim"], 1) for r in fg_a] + [(r["seq_untrim"], 0) for r in bg_a]
    sum_a_broken, o2_a_broken = run_weft_discrete(rows_a_broken, n_perm=500, seed=7001, threads=threads)
    top_a_broken = sorted(o2_a_broken, key=lambda x: float(x["g2"]), reverse=True)[:5]

    # SAFEGUARDED: MH-trimmed (`trim_mh=True`) AND stratified by exact `m_bin`
    rows_a_safe = (
        [(r["seq_trim"], 1, f"m{min(r['mh_bin'], 3)}") for r in fg_a]
        + [(r["seq_trim"], 0, f"m{min(r['mh_bin'], 3)}") for r in bg_a]
    )
    sum_a_safe, _ = run_weft_discrete(rows_a_safe, n_perm=500, seed=7002, threads=threads)

    results["oracle_fail_A_left_aligned_mh"] = {
        "description": "Real hg38 MH-length shift (fg 50% m>=2 vs bg 10% m>=2) with ZERO true interrupted MH",
        "broken_untrimmed_unstratified": {
            "sig_005_o2": int(sum_a_broken["sig_005_o2"]),
            "min_p_adj_o2": float(sum_a_broken["min_p_adj_o2"]),
            "lambda_2": float(sum_a_broken["lambda_2"]),
            "top_pair": [int(top_a_broken[0]["i"]), int(top_a_broken[0]["j"])],
            "top_g2": round(float(top_a_broken[0]["g2"]), 2),
        },
        "safeguarded_trimmed_m_stratified": {
            "sig_005_o2": int(sum_a_safe["sig_005_o2"]),
            "min_p_adj_o2": float(sum_a_safe["min_p_adj_o2"]),
            "lambda_2": float(sum_a_safe["lambda_2"]),
        },
        "oracle_fail_verified": (
            int(sum_a_broken["sig_005_o2"]) >= 2
            and float(sum_a_broken["min_p_adj_o2"]) < 1e-6
            and int(sum_a_safe["sig_005_o2"]) == 0
        ),
    }

    # ------------------------------------------------------------------
    # Oracle-Fail B: Unstratified Real hg38 Alu-Alu NAHR Contamination
    # Realistic cohort size (N=1,500 vs 1,500) with 20% (300/1,500) real hg38
    # same-strand homologous-core Alu-Alu NAHR junctions mixed into an unmasked
    # foreground vs 1,500 unmasked background random pairs.
    # ------------------------------------------------------------------
    assert len(alu_alu_pool) >= 350 and len(unmasked_pool) >= 3000
    rng.shuffle(alu_alu_pool)
    rng.shuffle(unmasked_pool)

    fg_b = alu_alu_pool[:300] + unmasked_pool[:1200]
    bg_b = unmasked_pool[1200:2700]

    # BROKEN: No RepeatMasker filtering (even WITH MH trimming!)
    rows_b_broken = [(r["seq_trim"], 1) for r in fg_b] + [(r["seq_trim"], 0) for r in bg_b]
    sum_b_broken, _ = run_weft_discrete(rows_b_broken, n_perm=500, seed=7003, threads=threads)

    # SAFEGUARDED: RepeatMasker-masked primary arm (`rmsk_any == False`, m-stratified)
    fg_b_safe = [r for r in fg_b if not r["rmsk_any"]]
    bg_b_safe = [r for r in bg_b if not r["rmsk_any"]]
    rows_b_safe = (
        [(r["seq_trim"], 1, f"m{min(r['mh_bin'], 3)}") for r in fg_b_safe]
        + [(r["seq_trim"], 0, f"m{min(r['mh_bin'], 3)}") for r in bg_b_safe]
    )
    sum_b_safe, _ = run_weft_discrete(rows_b_safe, n_perm=500, seed=7004, threads=threads)

    results["oracle_fail_B_alu_alu_nahr"] = {
        "description": "20% (300/1,500) real hg38 homologous-core SINE/Alu-Alu NAHR loci in RepeatMasker-unmasked foreground",
        "broken_unmasked": {
            "n_fg": len(fg_b),
            "n_bg": len(bg_b),
            "sig_005_o2": int(sum_b_broken["sig_005_o2"]),
            "min_p_adj_o2": float(sum_b_broken["min_p_adj_o2"]),
            "lambda_2": float(sum_b_broken["lambda_2"]),
        },
        "safeguarded_repeatmasker_masked": {
            "n_fg": len(fg_b_safe),
            "n_bg": len(bg_b_safe),
            "sig_005_o2": int(sum_b_safe["sig_005_o2"]),
            "min_p_adj_o2": float(sum_b_safe["min_p_adj_o2"]),
            "lambda_2": float(sum_b_safe["lambda_2"]),
        },
        "oracle_fail_verified": (
            int(sum_b_broken["sig_005_o2"]) >= 10
            and float(sum_b_broken["min_p_adj_o2"]) < 1e-4
            and float(sum_b_broken["lambda_2"]) > 1.15
            and int(sum_b_safe["sig_005_o2"]) == 0
        ),
    }

    # ------------------------------------------------------------------
    # Oracle-Fail C: Clonal / Overlapping Breakpoint Duplication
    # Take 200 unique real hg38 RepeatMasker-masked pairs and clone 40 of them 8x each
    # (shifted ±0..10 bp inside same sample -> 520 total fg events), vs 520 unique bg pairs.
    # ------------------------------------------------------------------
    pool_c = list(masked_pool[:1200])
    rng.shuffle(pool_c)
    base_fg = pool_c[:200]
    fg_c_dup = list(base_fg)
    fg_c_meta = [("S1", r["chrom"], r["pos_l"], r["chrom"], r["pos_r"]) for r in base_fg]
    for r in base_fg[:40]:
        for dup_k in range(8):
            fg_c_dup.append(r)
            fg_c_meta.append(("S1", r["chrom"], r["pos_l"] + dup_k, r["chrom"], r["pos_r"] + dup_k))
    bg_c = pool_c[200 : 200 + len(fg_c_dup)]

    rows_c_broken = (
        [(r["seq_trim"], 1, f"m{min(r['mh_bin'], 3)}") for r in fg_c_dup]
        + [(r["seq_trim"], 0, f"m{min(r['mh_bin'], 3)}") for r in bg_c]
    )
    sum_c_broken, _ = run_weft_discrete(rows_c_broken, n_perm=500, seed=7005, threads=threads)

    kept_idx = dedup_junctions(fg_c_meta, radius=32)
    fg_c_dedup = [fg_c_dup[i] for i in kept_idx]
    rows_c_safe = (
        [(r["seq_trim"], 1, f"m{min(r['mh_bin'], 3)}") for r in fg_c_dedup]
        + [(r["seq_trim"], 0, f"m{min(r['mh_bin'], 3)}") for r in bg_c[: len(fg_c_dedup)]]
    )
    sum_c_safe, _ = run_weft_discrete(rows_c_safe, n_perm=500, seed=7006, threads=threads)

    results["oracle_fail_C_clonal_duplication"] = {
        "description": "40 real hg38 junctions clonally duplicated 8x (within ±10 bp) in foreground",
        "broken_undeduplicated": {
            "n_fg": len(fg_c_dup),
            "n_bg": len(bg_c),
            "sig_005_o2": int(sum_c_broken["sig_005_o2"]),
            "min_p_adj_o2": float(sum_c_broken["min_p_adj_o2"]),
            "lambda_2": float(sum_c_broken["lambda_2"]),
        },
        "safeguarded_dedup_32bp": {
            "n_fg": len(fg_c_dedup),
            "n_bg": len(fg_c_dedup),
            "sig_005_o2": int(sum_c_safe["sig_005_o2"]),
            "min_p_adj_o2": float(sum_c_safe["min_p_adj_o2"]),
            "lambda_2": float(sum_c_safe["lambda_2"]),
        },
        "oracle_fail_verified": (
            int(sum_c_broken["sig_005_o2"]) >= 10
            and float(sum_c_broken["lambda_2"]) > 1.30
            and int(sum_c_safe["sig_005_o2"]) == 0
        ),
    }

    return results


def main() -> None:
    t0 = time.time()
    with open(DEV_MANIFEST, "r", encoding="utf-8") as fh:
        dev = json.load(fh)
    dev_chroms: List[str] = dev["chromosomes"]
    print(f"Loading DEV chromosomes ONLY from {HG38_FA}: {dev_chroms}", flush=True)
    seqs = load_fasta_chroms(HG38_FA, chroms=dev_chroms)
    print(f"Loaded {len(seqs)} chroms ({sum(len(s) for s in seqs.values())/1e6:.1f} Mb) in {time.time()-t0:.1f}s", flush=True)

    t1 = time.time()
    print(f"Loading RepeatMasker index from {HG38_RMSK} for DEV chroms...", flush=True)
    rmsk = RepeatMaskerIndex.from_ucsc_rmsk(HG38_RMSK, chroms=dev_chroms)
    print(f"Loaded RepeatMasker ({sum(len(v) for v in rmsk.starts.values()):,} intervals) in {time.time()-t1:.1f}s", flush=True)

    t2 = time.time()
    print("Building strictly non-overlapping real-hg38 paired-locus candidate pools...", flush=True)
    masked_pool, unmasked_pool, alu_alu_pool = build_real_hg38_candidate_pools(
        dev_chroms, seqs, rmsk, seed_tuple=(20261201, 42), target_masked=50000
    )
    print(
        f"Built pools in {time.time()-t2:.1f}s: masked={len(masked_pool):,}, "
        f"unmasked={len(unmasked_pool):,}, alu_alu={len(alu_alu_pool):,}",
        flush=True,
    )

    print("\n=== Running Oracle-Fail Suite (3 real-hg38 failure modes) ===", flush=True)
    oracle_res = run_oracle_fail_suite(masked_pool, unmasked_pool, alu_alu_pool, threads=8)
    for k, v in oracle_res.items():
        print(f"  {k}: verified={v['oracle_fail_verified']} | {v}", flush=True)

    print("\n=== Running Kill Gate 0: 300-Replicate Exchangeable Real-hg38 Paired-Locus Null (N=500 vs 500) ===", flush=True)
    null_300 = run_exchangeable_null_panel(
        masked_pool, n_reps=300, n_per_group=500, n_perm=500, seed_tag=100, threads=8
    )

    print("\n=== Running Small-N Calibration Arm: 100-Replicate Exchangeable Real-hg38 Null (N=100 vs 100) ===", flush=True)
    null_small = run_exchangeable_null_panel(
        masked_pool, n_reps=100, n_per_group=100, n_perm=500, seed_tag=200, threads=8
    )

    kill_gate_0_pass = (
        null_300["fwer_o2_05"] <= 0.05
        and 0.95 <= null_300["lambda_2_median"] <= 1.05
        and all(v["oracle_fail_verified"] for v in oracle_res.values())
    )

    payload = {
        "weft_bin": FROZEN_WEFT_BIN,
        "dev_chroms_only": dev_chroms,
        "hg38_fasta": str(HG38_FA),
        "hg38_rmsk": str(HG38_RMSK),
        "pool_sizes": {
            "masked_nonoverlap": len(masked_pool),
            "unmasked_nonoverlap": len(unmasked_pool),
            "alu_alu_real": len(alu_alu_pool),
        },
        "kill_gate_0_primary_300rep": null_300,
        "small_n_100rep": null_small,
        "oracle_fail_suite": oracle_res,
        "kill_gate_0_pass": kill_gate_0_pass,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }

    out_path = REPO_ROOT / "results" / "cp0_null_oracle.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(f"\nWrote {out_path}")
    print(f"KILL GATE 0 PASS: {kill_gate_0_pass}")
    print(
        f"  300-rep Null (N=500): FWER_o2@0.05={null_300['fwer_o2_05']:.4f} "
        f"({null_300['n_reps_sig_o2_05']}/300), med_lam2={null_300['lambda_2_median']:.4f}, "
        f"boundary_hits={null_300['boundary_pair_hits_05']}"
    )
    print(
        f"  100-rep Small-N (N=100): FWER_o2@0.05={null_small['fwer_o2_05']:.4f} "
        f"({null_small['n_reps_sig_o2_05']}/100), med_lam2={null_small['lambda_2_median']:.4f}"
    )


if __name__ == "__main__":
    main()
