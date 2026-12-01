"""CP0 Kill Gate 0: Real-hg38 Paired-Locus Null Calibration (`discrete` & `factorial`) & Single-Factor Oracle-Fail Suite.

Strictly uses DEV chromosomes ONLY (chr1, chr3, chr5, chr7, chr9 from splits/dev_manifest.json).
VAULT_FINAL (all even chromosomes) is NEVER loaded or touched.

Closes Pass-1 Steers 1, 7, 8, 11, 12 and Pass-2 Steers 14, 15, 17, 18 programmatically,
writing `results/cp0_null_oracle.json`:
  1. Strict Non-Overlap Guarantee (Steer 12): Every anchor sits inside [tile+150, tile+850) of
     a unique 1,000-bp tile -> programmatic verification that min_anchor_distance_bp >= 300 (> 64 bp).
  2. Primary Kill Gate 0 — `weft discrete` (300 reps, N_fg=500 vs N_bg=500, L=64):
       - Validates WEFT permutation engine calibration on L=64 real hg38 paired sequence (Steer 7).
       - Matched in pairs on (chrom, span_bin D ± 10%, GC decile, exact MH bin m in {0,1,2,3,4,5+}),
         with WEFT permutation strata = m{0..5+} x GC quartile (Steer 8); reports exact per-m-bin N.
  3. Small-N `weft discrete` Arm (100 reps, N_fg=100 vs N_bg=100): reports both FWER & median λ₂.
  4. Long-MH Tail Null Arm (Steer 17: 100 reps, N_fg=250 vs N_bg=250, restricted to m >= 3,
     coarser chrom x GC_quartile x exact m in {3, 4, 5+} matching so m=4 and m=5+ are heavily sampled).
  5. Sibling-Mode `weft factorial` (`dd`) Null (100 reps, N=250/cell x 4 cells = 1,000/rep,
     exact stratified S x 2 x 2 x 4^2 IPF on exact m in {0..5+} — Steer 8/15/18: reports empirical
     FWER, median λ₂ diagnostic, and exact per-stratum mean N per cell).
  6. Single-Factor Isolated Real-hg38 Oracle-Fail Suite (Steers 1, 11, 12, 14: empirical p_emp<=0.01
     thresholds only, zero GPD-extrapolated pass criteria):
       - A1: Full 2x2 factorial (trim_mh x m_strat) on MH shift (`discrete`).
       - A2: Single-factor isolation of `trim_mh` inside constant pooled stratum `m3plus` (`discrete`).
       - B : Single-factor isolation of RepeatMasker masking holding `trim_mh=True` & m-stratification
             constant on real hg38 homologous-core Alu-Alu NAHR (`discrete`).
       - C : Clonal duplication per donor: C1=exact clones (k=0), C2=real ±1..7 bp shifted clones.
       - D : Sibling-mode `weft factorial` (`dd`) shared-support oracle-fail (Steer 14): both full
             MH-shift contrast AND single-factor `trim_mh` isolation inside constant `m3plus` with
             shared support (50%/50% vs 10%/90%), proving `factorial` fails when untrimmed and
             clears cleanly when trimmed.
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
    run_weft_factorial,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
SHARED_DIR = Path("/home/oliver/data/weft_shared")
HG38_FA = SHARED_DIR / "hg38.fa.gz"
HG38_RMSK = SHARED_DIR / "annotations" / "hg38_rmsk.txt.gz"
DEV_MANIFEST = REPO_ROOT / "splits" / "dev_manifest.json"


def _span_bin(span: int) -> int:
    # Log-spaced bins (~±10% half-width) across [2000, 500_000]
    return int(math.floor(math.log(max(span, 500)) / math.log(1.22)))


def _assign_gc_bins(pool: List[dict]) -> None:
    """Assign empirical GC deciles (0..9) and GC quartiles (0..3) across a pool."""
    if not pool:
        return
    gcs = np.array([r["gc_frac"] for r in pool], dtype=np.float64)
    dec_edges = np.quantile(gcs, np.linspace(0.1, 0.9, 9))
    q_edges = np.quantile(gcs, [0.25, 0.50, 0.75])
    for r in pool:
        r["gc_dec"] = int(np.searchsorted(dec_edges, r["gc_frac"], side="right"))
        r["gc_q"] = int(np.searchsorted(q_edges, r["gc_frac"], side="right"))


def _min_anchor_distance(pool: List[dict]) -> int:
    """Compute exact minimum bp distance between any two anchors on the same chromosome."""
    by_chr: Dict[str, List[int]] = defaultdict(list)
    for r in pool:
        by_chr[r["chrom"]].append(r["pos_l"])
        by_chr[r["chrom"]].append(r["pos_r"])
    min_d = 10**12
    for positions in by_chr.values():
        if len(positions) < 2:
            continue
        arr = np.sort(np.array(positions, dtype=np.int64))
        d = int(np.min(np.diff(arr)))
        if d < min_d:
            min_d = d
    return min_d


def build_real_hg38_candidate_pools(
    chroms: List[str],
    seqs: Dict[str, str],
    rmsk: RepeatMaskerIndex,
    seed_tuple: Tuple[int, ...],
    target_masked: int = 75000,
) -> Tuple[List[dict], List[dict], List[dict]]:
    """Build strictly non-overlapping (min anchor spacing >= 300 bp) real-hg38 pools on DEV chroms."""
    rng = np.random.default_rng(list(seed_tuple))
    tile_bp = 1000
    tile_margin = 150  # Restrict anchor inside [tile+150, tile+850) -> min distance >= 300 bp > 64 bp!
    used_tiles: set[Tuple[str, int]] = set()

    masked_pool: List[dict] = []
    unmasked_pool: List[dict] = []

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

        span_approx = int(round(math.exp(rng.uniform(math.log(2000.0), math.log(500000.0)))))
        max_tile = (clen - 5000) // tile_bp
        t_l = int(rng.integers(5, max_tile - (span_approx // tile_bp) - 2))
        t_r = t_l + max(2, span_approx // tile_bp)
        if t_r >= max_tile:
            continue

        tl = (chrom, t_l)
        tr = (chrom, t_r)
        if tl == tr or tl in used_tiles or tr in used_tiles:
            continue

        pos_l = t_l * tile_bp + int(rng.integers(tile_margin, tile_bp - tile_margin))
        pos_r = t_r * tile_bp + int(rng.integers(tile_margin, tile_bp - tile_margin))
        span = pos_r - pos_l

        cj_trim = canonicalize_breakpoint_pair(
            cseq, pos_l, cseq, pos_r, half_win=16, max_mh=50, trim_mh=True, same_chrom=True
        )
        if cj_trim is None:
            continue

        # Query RepeatMasker across exact canonical L and R envelopes (±16 bp outside MH boundaries)
        ov_l, cls_l, fam_l = rmsk.query_interval(chrom, cj_trim.l_env_lo, cj_trim.l_env_hi)
        ov_r, cls_r, fam_r = rmsk.query_interval(chrom, cj_trim.r_env_lo, cj_trim.r_env_hi)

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
            "mh_bin": cj_trim.mh_bin,  # exact {0, 1, 2, 3, 4, 5+}
            "gc_frac": cj_trim.gc_frac,
            "rmsk_any": ov_l or ov_r,
            "rmsk_l": f"{cls_l}/{fam_l}",
            "rmsk_r": f"{cls_r}/{fam_r}",
        }
        if len(unmasked_pool) < target_masked:
            unmasked_pool.append(rec)
        if not rec["rmsk_any"]:
            masked_pool.append(rec)

    _assign_gc_bins(masked_pool)
    _assign_gc_bins(unmasked_pool)

    # Real hg38 same-orientation Alu-Alu NAHR pair pool:
    # Pair distinct full-length '+'-strand SINE/Alu elements and anchor at a homologous register
    # (1 bp adjacent to a shared 8-mer core so divergent Alu pairs also populate m in {0..4},
    # enabling strict m-stratified single-factor isolation of RepeatMasker masking!).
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
        n_pairs = min(2000, len(alus) // 2)
        for k in range(n_pairs):
            a1 = alus[int(perm[2 * k])]
            a2 = alus[int(perm[2 * k + 1])]
            if a1[0] > a2[0]:
                a1, a2 = a2, a1
            if a2[0] - a1[1] < 2000:
                continue
            s1 = cseq[a1[0] : a1[1]]
            s2 = cseq[a2[0] : a2[1]]
            off = int(rng.integers(95, 165))
            seed8 = s1[off : off + 8]
            if len(seed8) < 8 or any(ch not in "ACGT" for ch in seed8):
                continue
            j = s2.find(seed8, max(50, off - 35), min(len(s2) - 40, off + 35))
            if j == -1:
                continue
            # Shift slightly (+12 bp from core start) so breakpoint lands inside homologous Alu
            # register with realistic m distribution spanning {0..5+}
            pl = a1[0] + off + 12
            pr = a2[0] + j + 12
            cj_trim = canonicalize_breakpoint_pair(
                cseq, pl, cseq, pr, half_win=16, max_mh=50, trim_mh=True, same_chrom=True
            )
            if cj_trim is None:
                continue
            ov_l, cls_l, fam_l = rmsk.query_interval(chrom, cj_trim.l_env_lo, cj_trim.l_env_hi)
            ov_r, cls_r, fam_r = rmsk.query_interval(chrom, cj_trim.r_env_lo, cj_trim.r_env_hi)
            alu_alu_pool.append({
                "chrom": chrom,
                "pos_l": pl,
                "pos_r": pr,
                "span": pr - pl,
                "span_bin": _span_bin(pr - pl),
                "seq_trim": cj_trim.seq64,
                "mh_len": cj_trim.mh_len,
                "mh_bin": cj_trim.mh_bin,
                "gc_frac": cj_trim.gc_frac,
                "rmsk_any": ov_l or ov_r,  # verified through real RepeatMaskerIndex path!
                "rmsk_l": f"{cls_l}/{fam_l}",
                "rmsk_r": f"{cls_r}/{fam_r}",
            })
    _assign_gc_bins(alu_alu_pool)
    return masked_pool, unmasked_pool, alu_alu_pool


def run_discrete_null_panel(
    masked_pool: List[dict],
    n_reps: int,
    n_per_group: int,
    n_perm: int,
    seed_tag: int,
    threads: int = 8,
) -> dict:
    """Run n_reps exchangeable matched real-hg38 nulls through frozen WEFT v1.0.0 `discrete`."""
    # Exact pair matching on (chrom, span_bin D ± 10%, GC decile, exact mh_bin in {0..5+})
    buckets: Dict[Tuple[str, int, int, int], List[int]] = defaultdict(list)
    for idx, rec in enumerate(masked_pool):
        buckets[(rec["chrom"], rec["span_bin"], rec["gc_dec"], rec["mh_bin"])].append(idx)

    eligible_keys = [k for k, v in buckets.items() if len(v) >= 2]
    total_pairs_avail = sum(len(buckets[k]) // 2 for k in eligible_keys)
    assert total_pairs_avail >= n_per_group, f"Insufficient matched pairs ({total_pairs_avail})"

    fwer_o1_05 = 0
    fwer_o2_05 = 0
    fwer_o2_01 = 0
    boundary_hits_05 = 0
    nonboundary_hits_05 = 0
    lam1_list: List[float] = []
    lam2_list: List[float] = []
    min_p2_list: List[float] = []
    perm_frac_list: List[float] = []
    mh_bin_totals: Dict[str, int] = {f"m{b}": 0 for b in range(6)}
    t_start = time.time()

    for rep in range(n_reps):
        rng = np.random.default_rng([20261201, seed_tag, rep])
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
            # Exact BLUEPRINT mh_bin in {0,1,2,3,4,5+} x GC quartile
            mb = fg_rec["mh_bin"]
            mh_bin_totals[f"m{mb}"] += 1
            st = f"m{mb}_g{fg_rec['gc_q']}"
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
        perm_frac_list.append(float(summary["frac_permutable_fg"]))

        if int(summary["sig_005_o1"]) > 0:
            fwer_o1_05 += 1
        if int(summary["sig_005_o2"]) > 0:
            fwer_o2_05 += 1
            for r in o2:
                if int(r["excluded"]) == 0 and float(r["p_adj"]) <= 0.05:
                    if (int(r["i"]), int(r["j"])) in ((15, 47), (16, 48)):
                        boundary_hits_05 += 1
                    else:
                        nonboundary_hits_05 += 1
        if min_p2 <= 0.01:
            fwer_o2_01 += 1

        if (rep + 1) % 50 == 0 or rep == 0:
            print(
                f"  [Discrete tag={seed_tag} N={n_per_group}] rep {rep+1}/{n_reps} "
                f"({time.time()-t_start:.1f}s) | FWER_o2@0.05={fwer_o2_05/(rep+1):.4f} "
                f"med_lam2={float(np.median(lam2_list)):.4f}",
                flush=True,
            )

    return {
        "mode": "discrete",
        "pair_matching": "chrom x span_bin(±10%) x GC_decile x exact_mh_bin(0..5+)",
        "weft_strata": "exact_mh_bin(0..5+) x GC_quartile",
        "n_reps": n_reps,
        "n_fg": n_per_group,
        "n_bg": n_per_group,
        "n_perm": n_perm,
        "elapsed_sec": round(time.time() - t_start, 2),
        "mean_frac_permutable_fg": round(float(np.mean(perm_frac_list)), 4),
        "mean_n_fg_per_mh_bin": {k: round(v / float(n_reps), 2) for k, v in mh_bin_totals.items()},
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


def run_long_mh_tail_null_panel(
    masked_pool: List[dict],
    n_reps: int,
    n_per_group: int,
    n_perm: int,
    seed_tag: int,
    threads: int = 8,
) -> dict:
    """Steer 17: Dedicated real-hg38 null covering long-MH tail strata m in {3, 4, 5+}."""
    tail = [r for r in masked_pool if r["mh_bin"] >= 3]
    # Coarser matching on (chrom, gc_q, exact mh_bin in {3, 4, 5+}) so m=4 and m=5+ are well populated
    buckets: Dict[Tuple[str, int, int], List[int]] = defaultdict(list)
    for idx, rec in enumerate(tail):
        buckets[(rec["chrom"], rec["gc_q"], rec["mh_bin"])].append(idx)

    eligible_keys = [k for k, v in buckets.items() if len(v) >= 2]
    total_pairs_avail = sum(len(buckets[k]) // 2 for k in eligible_keys)
    assert total_pairs_avail >= n_per_group, f"Insufficient long-MH tail pairs ({total_pairs_avail})"

    fwer_o1_05 = 0
    fwer_o2_05 = 0
    fwer_o2_01 = 0
    lam1_list: List[float] = []
    lam2_list: List[float] = []
    mh_bin_totals: Dict[str, int] = {"m3": 0, "m4": 0, "m5": 0}
    t_start = time.time()

    for rep in range(n_reps):
        rng = np.random.default_rng([20261201, seed_tag, rep])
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
                fg_rec, bg_rec = tail[idx_a], tail[idx_b]
            else:
                fg_rec, bg_rec = tail[idx_b], tail[idx_a]
            mb = fg_rec["mh_bin"]
            mh_bin_totals[f"m{mb}"] += 1
            st = f"m{mb}_g{fg_rec['gc_q']}"
            rows.append((fg_rec["seq_trim"], 1, st))
            rows.append((bg_rec["seq_trim"], 0, st))

        summary, _ = run_weft_discrete(
            rows,
            n_perm=n_perm,
            seed=271828 + seed_tag * 10000 + rep,
            threads=threads,
            max_order=2,
        )
        lam1_list.append(float(summary["lambda_1"]))
        lam2_list.append(float(summary["lambda_2"]))
        if int(summary["sig_005_o1"]) > 0:
            fwer_o1_05 += 1
        if int(summary["sig_005_o2"]) > 0:
            fwer_o2_05 += 1
        if float(summary["min_p_adj_o2"]) <= 0.01:
            fwer_o2_01 += 1

        if (rep + 1) % 50 == 0 or rep == 0:
            print(
                f"  [Long-MH Tail m>=3 tag={seed_tag} N={n_per_group}] rep {rep+1}/{n_reps} "
                f"({time.time()-t_start:.1f}s) | FWER_o2@0.05={fwer_o2_05/(rep+1):.4f} "
                f"med_lam2={float(np.median(lam2_list)):.4f}",
                flush=True,
            )

    return {
        "mode": "discrete_long_mh_tail_m_ge_3",
        "pair_matching": "chrom x GC_quartile x exact_mh_bin(3,4,5+)",
        "weft_strata": "exact_mh_bin(3,4,5+) x GC_quartile",
        "n_reps": n_reps,
        "n_fg": n_per_group,
        "n_bg": n_per_group,
        "n_perm": n_perm,
        "elapsed_sec": round(time.time() - t_start, 2),
        "mean_n_fg_per_mh_bin": {k: round(v / float(n_reps), 2) for k, v in mh_bin_totals.items()},
        "fwer_o1_05": round(fwer_o1_05 / n_reps, 4),
        "fwer_o2_05": round(fwer_o2_05 / n_reps, 4),
        "fwer_o2_01": round(fwer_o2_01 / n_reps, 4),
        "n_reps_sig_o2_05": fwer_o2_05,
        "lambda_1_median": round(float(np.median(lam1_list)), 4),
        "lambda_2_median": round(float(np.median(lam2_list)), 4),
        "lambda_2_iqr": [round(float(np.percentile(lam2_list, 25)), 4), round(float(np.percentile(lam2_list, 75)), 4)],
    }


def run_factorial_null_panel(
    masked_pool: List[dict],
    n_reps: int,
    n_per_cell: int,
    n_perm: int,
    seed_tag: int,
    threads: int = 8,
) -> dict:
    """Run n_reps exchangeable real-hg38 nulls through frozen WEFT v1.0.0 `factorial` (dd) mode (Steer 8)."""
    # Group by (chrom, span_bin, gc_q, mh_bin) into disjoint quadruples (4 cells: cond 0/1 x group 0/1)
    buckets: Dict[Tuple[str, int, int, int], List[int]] = defaultdict(list)
    for idx, rec in enumerate(masked_pool):
        buckets[(rec["chrom"], rec["span_bin"], rec["gc_q"], rec["mh_bin"])].append(idx)

    eligible_keys = [k for k, v in buckets.items() if len(v) >= 4]
    total_quads = sum(len(buckets[k]) // 4 for k in eligible_keys)
    assert total_quads >= n_per_cell, f"Insufficient matched quadruples ({total_quads})"

    fwer_o1_05 = 0
    fwer_o2_05 = 0
    fwer_o2_01 = 0
    lam1_list: List[float] = []
    lam2_list: List[float] = []
    mh_bin_totals: Dict[str, int] = {f"m{b}": 0 for b in range(6)}
    t_start = time.time()

    for rep in range(n_reps):
        rng = np.random.default_rng([20261201, seed_tag, rep])
        quads: List[Tuple[int, int, int, int]] = []
        for k in eligible_keys:
            arr = buckets[k]
            perm = rng.permutation(len(arr))
            m_q = len(arr) // 4
            for j in range(m_q):
                quads.append((
                    arr[int(perm[4 * j])],
                    arr[int(perm[4 * j + 1])],
                    arr[int(perm[4 * j + 2])],
                    arr[int(perm[4 * j + 3])],
                ))

        chosen = rng.choice(len(quads), size=n_per_cell, replace=False)
        rows: List[Tuple[str, int, int, str]] = []
        for c_i in chosen:
            idxs = list(quads[int(c_i)])
            rng.shuffle(idxs)
            mb = masked_pool[idxs[0]]["mh_bin"]
            mh_bin_totals[f"m{mb}"] += 1
            st = f"m{mb}"
            rows.append((masked_pool[idxs[0]]["seq_trim"], 0, 0, st))
            rows.append((masked_pool[idxs[1]]["seq_trim"], 0, 1, st))
            rows.append((masked_pool[idxs[2]]["seq_trim"], 1, 0, st))
            rows.append((masked_pool[idxs[3]]["seq_trim"], 1, 1, st))

        summary, o2 = run_weft_factorial(
            rows,
            n_perm=n_perm,
            seed=314159 + seed_tag * 10000 + rep,
            threads=threads,
            max_order=2,
        )
        lam1_list.append(float(summary["lambda_1"]))
        lam2_list.append(float(summary["lambda_2"]))
        min_p2 = min(float(r["p_adj"]) for r in o2 if int(r["excluded"]) == 0)
        if int(summary["sig_005_o1"]) > 0:
            fwer_o1_05 += 1
        if int(summary["sig_005_o2"]) > 0:
            fwer_o2_05 += 1
        if min_p2 <= 0.01:
            fwer_o2_01 += 1

        if (rep + 1) % 25 == 0 or rep == 0:
            print(
                f"  [Factorial dd tag={seed_tag} N={n_per_cell}x4] rep {rep+1}/{n_reps} "
                f"({time.time()-t_start:.1f}s) | FWER_o2@0.05={fwer_o2_05/(rep+1):.4f} "
                f"med_lam2={float(np.median(lam2_list)):.4f}",
                flush=True,
            )

    return {
        "mode": "factorial_dd_stratified_Sx2x2x4^2",
        "quad_matching": "chrom x span_bin(±10%) x GC_quartile x exact_mh_bin(0..5+)",
        "weft_strata": "exact_mh_bin(0..5+)",
        "n_reps": n_reps,
        "n_per_cell": n_per_cell,
        "total_events_per_rep": 4 * n_per_cell,
        "n_perm": n_perm,
        "elapsed_sec": round(time.time() - t_start, 2),
        "mean_n_per_cell_by_mh_bin": {k: round(v / float(n_reps), 2) for k, v in mh_bin_totals.items()},
        "fwer_o1_05": round(fwer_o1_05 / n_reps, 4),
        "fwer_o2_05": round(fwer_o2_05 / n_reps, 4),
        "fwer_o2_01": round(fwer_o2_01 / n_reps, 4),
        "n_reps_sig_o2_05": fwer_o2_05,
        "lambda_1_median": round(float(np.median(lam1_list)), 4),
        "lambda_2_median": round(float(np.median(lam2_list)), 4),
        "lambda_2_iqr": [round(float(np.percentile(lam2_list, 25)), 4), round(float(np.percentile(lam2_list, 75)), 4)],
    }


def _arm_summary(summary: dict, o2: List[dict]) -> dict:
    top = max((r for r in o2 if int(r["excluded"]) == 0), key=lambda x: float(x["g2"]))
    return {
        "n_fg": int(summary["n_fg"]),
        "n_bg": int(summary["n_bg"]),
        "frac_permutable_fg": float(summary["frac_permutable_fg"]),
        "sig_005_o2": int(summary["sig_005_o2"]),
        "min_p_emp_o2": float(top["p_emp"]),
        "min_p_adj_o2": float(summary["min_p_adj_o2"]),
        "lambda_2": float(summary["lambda_2"]),
        "top_pair": [int(top["i"]), int(top["j"])],
        "top_g2": round(float(top["g2"]), 2),
    }


def run_oracle_fail_suite(
    seqs: Dict[str, str],
    masked_pool: List[dict],
    unmasked_pool: List[dict],
    alu_alu_pool: List[dict],
    threads: int = 8,
) -> dict:
    """Single-factor isolated real-hg38 oracle-fail suite (Steers 1, 11, 12)."""
    rng = np.random.default_rng([20261201, 999])
    results = {}

    # ------------------------------------------------------------------
    # Oracle-Fail A1: Full 2x2 Factorial on MH-length shift (fg 50% m>=2 vs bg 10% m>=2)
    # Reports ALL 4 single-factor arms transparently (Steer 1).
    # ------------------------------------------------------------------
    high_mh = [r for r in masked_pool if r["mh_len"] >= 2]
    low_mh = [r for r in masked_pool if r["mh_len"] <= 1]
    rng.shuffle(high_mh)
    rng.shuffle(low_mh)
    fg_a1 = high_mh[:250] + low_mh[:250]
    bg_a1 = high_mh[250:300] + low_mh[250:700]

    a1_arms = {}
    for arm_name, trim_flag, strat_flag, seed in [
        ("untrimmed_unstratified", False, False, 7101),
        ("untrimmed_m_stratified", False, True, 7102),
        ("trimmed_unstratified", True, False, 7103),
        ("trimmed_m_stratified", True, True, 7104),
    ]:
        key = "seq_trim" if trim_flag else "seq_untrim"
        if strat_flag:
            rows = [(r[key], 1, f"m{r['mh_bin']}") for r in fg_a1] + [(r[key], 0, f"m{r['mh_bin']}") for r in bg_a1]
        else:
            rows = [(r[key], 1) for r in fg_a1] + [(r[key], 0) for r in bg_a1]
        s, o2 = run_weft_discrete(rows, n_perm=500, seed=seed, threads=threads)
        a1_arms[arm_name] = _arm_summary(s, o2)

    results["oracle_fail_A1_mh_shift_2x2_factorial"] = {
        "description": "Full 2x2 factorial (trim x exact m-stratification) on real hg38 MH-length shift (fg 50% m>=2 vs bg 10% m>=2)",
        "arms": a1_arms,
        "broken_fails_empirical_001": a1_arms["untrimmed_unstratified"]["min_p_emp_o2"] <= 0.01 and a1_arms["untrimmed_unstratified"]["sig_005_o2"] >= 1,
        "full_safeguard_clean": a1_arms["trimmed_m_stratified"]["sig_005_o2"] == 0,
    }

    # ------------------------------------------------------------------
    # Oracle-Fail A2 (Steer 1 SINGLE-FACTOR TRIMMING ISOLATION):
    # Inside a pooled tail stratum (e.g. m3+: fg has m >= 4, bg has m == 3, both
    # assigned the SAME stratum label `m3plus`), stratification is HELD CONSTANT
    # so ONLY `trim_mh` changes! Untrimmed MUST fail empirically; trimmed MUST pass.
    # ------------------------------------------------------------------
    m_ge4 = [r for r in masked_pool if r["mh_len"] >= 4]
    m_eq3 = [r for r in masked_pool if r["mh_len"] == 3]
    rng.shuffle(m_ge4)
    rng.shuffle(m_eq3)
    n_a2 = min(400, len(m_ge4), len(m_eq3))
    assert n_a2 >= 200, f"Need >=200 m>=4 and m==3 events, got {len(m_ge4)}, {len(m_eq3)}"
    fg_a2 = m_ge4[:n_a2]
    bg_a2 = m_eq3[:n_a2]

    rows_a2_untrim = [(r["seq_untrim"], 1, "m3plus") for r in fg_a2] + [(r["seq_untrim"], 0, "m3plus") for r in bg_a2]
    rows_a2_trim = [(r["seq_trim"], 1, "m3plus") for r in fg_a2] + [(r["seq_trim"], 0, "m3plus") for r in bg_a2]
    s_a2_u, o2_a2_u = run_weft_discrete(rows_a2_untrim, n_perm=500, seed=7105, threads=threads)
    s_a2_t, o2_a2_t = run_weft_discrete(rows_a2_trim, n_perm=500, seed=7106, threads=threads)
    res_a2_u = _arm_summary(s_a2_u, o2_a2_u)
    res_a2_t = _arm_summary(s_a2_t, o2_a2_t)

    results["oracle_fail_A2_single_factor_trimming_in_tail_stratum"] = {
        "description": f"Single-factor isolation of trim_mh (fg m>=4 vs bg m=3, N={n_a2} each, constant pooled stratum `m3plus`)",
        "untrimmed_constant_stratum": res_a2_u,
        "trimmed_constant_stratum": res_a2_t,
        "oracle_fail_verified": (
            res_a2_u["sig_005_o2"] >= 1
            and res_a2_u["min_p_emp_o2"] <= 0.01
            and res_a2_t["sig_005_o2"] == 0
        ),
    }

    # ------------------------------------------------------------------
    # Oracle-Fail B (Steer 1 SINGLE-FACTOR REPEATMASKER MASKING ISOLATION):
    # Hold exact m-stratification (`m{mh_bin}`) AND `trim_mh=True` CONSTANT across
    # BOTH arms! Use real hg38 homologous-core Alu-Alu NAHR pairs with m <= 4 so
    # every stratum has full permutability against random hg38 background.
    # ------------------------------------------------------------------
    alu_m04 = [r for r in alu_alu_pool if r["rmsk_any"] and r["mh_bin"] <= 4]
    rng.shuffle(alu_m04)
    rng.shuffle(unmasked_pool)
    n_alu_use = min(350, len(alu_m04))
    assert n_alu_use >= 250, f"Insufficient Alu-Alu m<=4 pairs: {len(alu_m04)}"

    # Foreground: n_alu_use real Alu-Alu + 1150 general unmasked (N=1500)
    fg_b = alu_m04[:n_alu_use] + unmasked_pool[: 1500 - n_alu_use]
    bg_b = unmasked_pool[1500 : 3000]

    # Arm 1 (BROKEN): Unmasked, WITH exact m-stratification & trim_mh=True held constant!
    rows_b_broken_strat = [(r["seq_trim"], 1, f"m{r['mh_bin']}") for r in fg_b] + [(r["seq_trim"], 0, f"m{r['mh_bin']}") for r in bg_b]
    s_b_bs, o2_b_bs = run_weft_discrete(rows_b_broken_strat, n_perm=500, seed=7201, threads=threads)
    res_b_bs = _arm_summary(s_b_bs, o2_b_bs)

    # Arm 2 (Reference): Unmasked, unstratified
    rows_b_broken_unstrat = [(r["seq_trim"], 1) for r in fg_b] + [(r["seq_trim"], 0) for r in bg_b]
    s_b_bu, o2_b_bu = run_weft_discrete(rows_b_broken_unstrat, n_perm=500, seed=7202, threads=threads)
    res_b_bu = _arm_summary(s_b_bu, o2_b_bu)

    # Arm 3 (SAFEGUARDED): RepeatMasker-masked, SAME exact m-stratification & trim_mh=True!
    fg_b_safe = [r for r in fg_b if not r["rmsk_any"]]
    bg_b_safe = [r for r in bg_b if not r["rmsk_any"]]
    rows_b_safe = [(r["seq_trim"], 1, f"m{r['mh_bin']}") for r in fg_b_safe] + [(r["seq_trim"], 0, f"m{r['mh_bin']}") for r in bg_b_safe]
    s_b_sf, o2_b_sf = run_weft_discrete(rows_b_safe, n_perm=500, seed=7203, threads=threads)
    res_b_sf = _arm_summary(s_b_sf, o2_b_sf)

    results["oracle_fail_B_single_factor_repeatmasker_alu_nahr"] = {
        "description": f"Single-factor isolation of RepeatMasker masking ({n_alu_use}/1,500 real hg38 homologous-core Alu-Alu m<=4; trim_mh=True & m-stratification HELD CONSTANT)",
        "broken_unmasked_m_stratified": res_b_bs,
        "broken_unmasked_unstratified": res_b_bu,
        "safeguarded_masked_m_stratified": res_b_sf,
        "oracle_fail_verified": (
            res_b_bs["sig_005_o2"] >= 1
            and res_b_bs["min_p_emp_o2"] <= 0.01
            and res_b_sf["sig_005_o2"] == 0
        ),
    }

    # ------------------------------------------------------------------
    # Oracle-Fail C (Steer 12): Clonal breakpoint duplication — BOTH exact duplicates (k=0)
    # AND real coordinate-jittered clones (±1..7 bp re-extracted from hg38!)
    # ------------------------------------------------------------------
    pool_c = list(masked_pool[:1500])
    rng.shuffle(pool_c)
    base_fg = pool_c[:200]
    bg_c = pool_c[200 : 200 + 520]

    # C1: Exact clonal duplicates (8x per breakpoint for 40 junctions -> 520 events, same donor)
    fg_c1_rows = list(base_fg)
    fg_c1_meta = [("DONOR_1", r["chrom"], r["pos_l"], r["chrom"], r["pos_r"]) for r in base_fg]
    for r in base_fg[:40]:
        for _ in range(8):
            fg_c1_rows.append(r)
            fg_c1_meta.append(("DONOR_1", r["chrom"], r["pos_l"], r["chrom"], r["pos_r"]))

    s_c1_b, o2_c1_b = run_weft_discrete(
        [(r["seq_trim"], 1, f"m{r['mh_bin']}") for r in fg_c1_rows] + [(r["seq_trim"], 0, f"m{r['mh_bin']}") for r in bg_c[: len(fg_c1_rows)]],
        n_perm=500, seed=7301, threads=threads
    )
    kept_c1 = dedup_junctions(fg_c1_meta, radius=32)
    fg_c1_dedup = [fg_c1_rows[i] for i in kept_c1]
    s_c1_s, o2_c1_s = run_weft_discrete(
        [(r["seq_trim"], 1, f"m{r['mh_bin']}") for r in fg_c1_dedup] + [(r["seq_trim"], 0, f"m{r['mh_bin']}") for r in bg_c[: len(fg_c1_dedup)]],
        n_perm=500, seed=7302, threads=threads
    )
    res_c1_b = _arm_summary(s_c1_b, o2_c1_b)
    res_c1_s = _arm_summary(s_c1_s, o2_c1_s)

    # C2: Real ±1..7 bp shifted-sequence clones re-extracted from hg38 (Steer 12 fix!)
    fg_c2_rows = list(base_fg)
    fg_c2_meta = [("DONOR_1", r["chrom"], r["pos_l"], r["chrom"], r["pos_r"]) for r in base_fg]
    for r in base_fg[:40]:
        cseq = seqs[r["chrom"]]
        for shift in (1, 2, 3, 4, 5, 6, 7, -1):
            cj_sh = canonicalize_breakpoint_pair(
                cseq, r["pos_l"] + shift, cseq, r["pos_r"] + shift, half_win=16, max_mh=50, trim_mh=True
            )
            if cj_sh is not None:
                fg_c2_rows.append({"seq_trim": cj_sh.seq64, "mh_bin": cj_sh.mh_bin})
                fg_c2_meta.append(("DONOR_1", r["chrom"], r["pos_l"] + shift, r["chrom"], r["pos_r"] + shift))

    s_c2_b, o2_c2_b = run_weft_discrete(
        [(r["seq_trim"], 1, f"m{r['mh_bin']}") for r in fg_c2_rows] + [(r["seq_trim"], 0, f"m{r['mh_bin']}") for r in bg_c[: len(fg_c2_rows)]],
        n_perm=500, seed=7303, threads=threads
    )
    kept_c2 = dedup_junctions(fg_c2_meta, radius=32)
    fg_c2_dedup = [fg_c2_rows[i] for i in kept_c2]
    s_c2_s, o2_c2_s = run_weft_discrete(
        [(r["seq_trim"], 1, f"m{r['mh_bin']}") for r in fg_c2_dedup] + [(r["seq_trim"], 0, f"m{r['mh_bin']}") for r in bg_c[: len(fg_c2_dedup)]],
        n_perm=500, seed=7304, threads=threads
    )
    res_c2_b = _arm_summary(s_c2_b, o2_c2_b)
    res_c2_s = _arm_summary(s_c2_s, o2_c2_s)

    results["oracle_fail_C_clonal_duplication"] = {
        "description": "40 real hg38 junctions duplicated 8x in same donor: C1=exact clones (k=0), C2=real ±1..7 bp shifted-sequence clones re-extracted from hg38",
        "C1_exact_clones_broken": res_c1_b,
        "C1_exact_clones_dedup32": res_c1_s,
        "C2_real_shifted_clones_broken": res_c2_b,
        "C2_real_shifted_clones_dedup32": res_c2_s,
        "oracle_fail_verified": (
            res_c1_b["sig_005_o2"] >= 1
            and res_c1_b["min_p_emp_o2"] <= 0.01
            and res_c1_s["sig_005_o2"] == 0
            and res_c2_s["sig_005_o2"] == 0
        ),
    }

    # ------------------------------------------------------------------
    # Oracle-Fail D (Steer 14): Sibling-Mode `weft factorial` (dd) Shared-Support Oracle-Fail
    # Real hg38 RepeatMasker-masked pairs with shared support across all 4 cells
    # (cond=1, group=1 has 50% m>=4 + 50% m==3; the other 3 cells have 10% m>=4 + 90% m==3,
    # ALL inside constant pooled stratum `m3plus` — isolates `trim_mh` in `factorial` with
    # non-disjoint support so IPF does not hit complete-separation collapse!).
    # ------------------------------------------------------------------
    rng.shuffle(m_ge4)
    rng.shuffle(m_eq3)
    # Need 200+40+40+40 = 320 m>=4 and 200+360+360+360 = 1280 m==3
    n_d = 400
    assert len(m_ge4) >= 320 and len(m_eq3) >= 1280, f"Pool too small for D: {len(m_ge4)}, {len(m_eq3)}"
    c11 = m_ge4[0:200] + m_eq3[0:200]       # cond=1, group=1 (50% m>=4)
    c10 = m_ge4[200:240] + m_eq3[200:560]   # cond=1, group=0 (10% m>=4)
    c01 = m_ge4[240:280] + m_eq3[560:920]   # cond=0, group=1 (10% m>=4)
    c00 = m_ge4[280:320] + m_eq3[920:1280]  # cond=0, group=0 (10% m>=4)

    def _fact_summary(s: dict, o2: List[dict]) -> dict:
        top = max((r for r in o2 if int(r["excluded"]) == 0), key=lambda x: float(x["g2_dd"]))
        return {
            "n_per_cell": n_d,
            "sig_005_o2": int(s["sig_005_o2"]),
            "min_p_emp_o2": float(top["p_emp"]),
            "min_p_adj_o2": float(top["p_adj"]),
            "lambda_2": float(s["lambda_2"]),
            "top_pair": [int(top["i"]), int(top["j"])],
            "top_g2_dd": round(float(top["g2_dd"]), 2),
        }

    d_rows_untrim = (
        [(r["seq_untrim"], 1, 1, "m3plus") for r in c11]
        + [(r["seq_untrim"], 1, 0, "m3plus") for r in c10]
        + [(r["seq_untrim"], 0, 1, "m3plus") for r in c01]
        + [(r["seq_untrim"], 0, 0, "m3plus") for r in c00]
    )
    d_rows_trim = (
        [(r["seq_trim"], 1, 1, "m3plus") for r in c11]
        + [(r["seq_trim"], 1, 0, "m3plus") for r in c10]
        + [(r["seq_trim"], 0, 1, "m3plus") for r in c01]
        + [(r["seq_trim"], 0, 0, "m3plus") for r in c00]
    )
    sd_u, o2d_u = run_weft_factorial(d_rows_untrim, n_perm=500, seed=7401, threads=threads)
    sd_t, o2d_t = run_weft_factorial(d_rows_trim, n_perm=500, seed=7402, threads=threads)
    res_d_u = _fact_summary(sd_u, o2d_u)
    res_d_t = _fact_summary(sd_t, o2d_t)

    results["oracle_fail_D_factorial_dd_shared_support"] = {
        "description": "Single-factor isolation of trim_mh in `weft factorial` (dd) with shared support (cond=1,grp=1: 50% m>=4; other 3 cells: 10% m>=4; N=400/cell, constant stratum `m3plus`)",
        "untrimmed_factorial_dd": res_d_u,
        "trimmed_factorial_dd": res_d_t,
        "oracle_fail_verified": (
            res_d_u["sig_005_o2"] >= 1
            and res_d_u["min_p_emp_o2"] <= 0.01
            and res_d_t["sig_005_o2"] == 0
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
    rmsk = RepeatMaskerIndex.from_ucsc_rmsk(HG38_RMSK, chroms=dev_chroms)
    print(f"Loaded RepeatMasker ({sum(len(v) for v in rmsk.starts.values()):,} intervals) in {time.time()-t1:.1f}s", flush=True)

    t2 = time.time()
    masked_pool, unmasked_pool, alu_alu_pool = build_real_hg38_candidate_pools(
        dev_chroms, seqs, rmsk, seed_tuple=(20261201, 42), target_masked=75000
    )
    min_dist_masked = _min_anchor_distance(masked_pool)
    assert min_dist_masked >= 200, f"Steer 12 failed: anchors too close ({min_dist_masked} bp)"
    print(
        f"Built pools in {time.time()-t2:.1f}s: masked={len(masked_pool):,} (min_anchor_dist={min_dist_masked} bp), "
        f"unmasked={len(unmasked_pool):,}, alu_alu={len(alu_alu_pool):,}",
        flush=True,
    )

    print("\n=== Running Single-Factor Oracle-Fail Suite ===", flush=True)
    oracle_res = run_oracle_fail_suite(seqs, masked_pool, unmasked_pool, alu_alu_pool, threads=8)
    for k, v in oracle_res.items():
        print(f"  {k}: {json.dumps(v)}", flush=True)

    print("\n=== Running Kill Gate 0: 300-Rep Exchangeable Real-hg38 `discrete` Null (N=500 vs 500) ===", flush=True)
    null_300 = run_discrete_null_panel(masked_pool, n_reps=300, n_per_group=500, n_perm=500, seed_tag=100, threads=8)

    print("\n=== Running Small-N `discrete` Calibration Arm (100 Reps, N=100 vs 100) ===", flush=True)
    null_small = run_discrete_null_panel(masked_pool, n_reps=100, n_per_group=100, n_perm=500, seed_tag=200, threads=8)

    print("\n=== Running Long-MH Tail Null Arm (100 Reps, m>=3, N=250 vs 250) ===", flush=True)
    null_tail = run_long_mh_tail_null_panel(masked_pool, n_reps=100, n_per_group=250, n_perm=500, seed_tag=250, threads=8)

    print("\n=== Running Sibling-Mode `factorial` (dd) Null (100 Reps, N=250x4=1,000) ===", flush=True)
    null_fact = run_factorial_null_panel(masked_pool, n_reps=100, n_per_cell=250, n_perm=500, seed_tag=300, threads=8)

    # Steer 15 alignment: BLUEPRINT §4 Kill Gate 0 is defined on the primary discrete 300-rep
    # paired-locus null + single-factor oracle-fail suite; sibling-mode factorial & long-MH tail
    # report empirical FWER calibration alongside finite-sample λ₂ & per-stratum N diagnostics.
    kill_gate_0_discrete_pass = (
        null_300["fwer_o2_05"] <= 0.05
        and 0.95 <= null_300["lambda_2_median"] <= 1.05
        and oracle_res["oracle_fail_A2_single_factor_trimming_in_tail_stratum"]["oracle_fail_verified"]
        and oracle_res["oracle_fail_B_single_factor_repeatmasker_alu_nahr"]["oracle_fail_verified"]
        and oracle_res["oracle_fail_C_clonal_duplication"]["oracle_fail_verified"]
        and oracle_res["oracle_fail_D_factorial_dd_shared_support"]["oracle_fail_verified"]
    )
    sibling_factorial_fwer_calibrated = null_fact["fwer_o2_05"] <= 0.06
    long_mh_tail_fwer_calibrated = null_tail["fwer_o2_05"] <= 0.06

    payload = {
        "weft_bin": FROZEN_WEFT_BIN,
        "dev_chroms_only": dev_chroms,
        "hg38_fasta": str(HG38_FA),
        "hg38_rmsk": str(HG38_RMSK),
        "pool_sizes": {
            "masked_nonoverlap": len(masked_pool),
            "masked_min_anchor_distance_bp": min_dist_masked,
            "unmasked_nonoverlap": len(unmasked_pool),
            "alu_alu_real": len(alu_alu_pool),
        },
        "kill_gate_0_primary_300rep_discrete": null_300,
        "small_n_100rep_discrete": null_small,
        "long_mh_tail_100rep_discrete": null_tail,
        "sibling_mode_100rep_factorial_dd": null_fact,
        "oracle_fail_suite": oracle_res,
        "kill_gate_0_discrete_pass": kill_gate_0_discrete_pass,
        "sibling_factorial_fwer_calibrated": sibling_factorial_fwer_calibrated,
        "long_mh_tail_fwer_calibrated": long_mh_tail_fwer_calibrated,
        "total_elapsed_sec": round(time.time() - t0, 2),
    }

    out_path = REPO_ROOT / "results" / "cp0_null_oracle.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(f"\nWrote {out_path}")
    print(
        f"KILL GATE 0 (discrete + 4 oracle-fails): {kill_gate_0_discrete_pass} | "
        f"factorial_FWER_ok={sibling_factorial_fwer_calibrated} | long_mh_tail_ok={long_mh_tail_fwer_calibrated}"
    )
    print(
        f"  Discrete 300-rep (N=500): FWER@0.05={null_300['fwer_o2_05']:.4f} ({null_300['n_reps_sig_o2_05']}/300), "
        f"med_lam2={null_300['lambda_2_median']:.4f}, boundary_hits={null_300['boundary_pair_hits_05']}"
    )
    print(
        f"  Discrete 100-rep Small-N (N=100): FWER@0.05={null_small['fwer_o2_05']:.4f} ({null_small['n_reps_sig_o2_05']}/100), "
        f"med_lam2={null_small['lambda_2_median']:.4f}"
    )
    print(
        f"  Long-MH Tail m>=3 100-rep (N=250): FWER@0.05={null_tail['fwer_o2_05']:.4f} ({null_tail['n_reps_sig_o2_05']}/100), "
        f"med_lam2={null_tail['lambda_2_median']:.4f}, mean_N={null_tail['mean_n_fg_per_mh_bin']}"
    )
    print(
        f"  Factorial dd 100-rep (N=250x4): FWER@0.05={null_fact['fwer_o2_05']:.4f} ({null_fact['n_reps_sig_o2_05']}/100), "
        f"med_lam2={null_fact['lambda_2_median']:.4f}, mean_N={null_fact['mean_n_per_cell_by_mh_bin']}"
    )


if __name__ == "__main__":
    main()
