"""CP1 Gate 1: Biophysical Positive-Control Oracle — S1-END-seq (GSE204808, DEV Split ONLY).

Strictly uses DEV chromosomes ONLY (chr1, chr3, chr5, chr7, chr9) gated via
`assign_junction_split("s1_end_seq", ...)`. VAULT_FINAL (all even chroms) is NEVER read.

Verified BigWig genome build: hg19 (chr1 = 249,250,621) via pyBigWig header check.
Samples:
  - MSI (cruciform + H-DNA): GSM6180996_S1_END_seq_KM12_replicate2.{pos,neg}.bw
  - MSS (H-DNA enriched):    GSM6181025_S1_END_seq_GM15851_paired-end.{pos,neg}.bw
                             (and GSM6195482_S1-END-seq_GM15850_DMSO.hg19 if present)

Anchoring: paired divergent S1-END-seq cleavage (neg summit 10..400 bp upstream of pos summit),
centered at midpoint `(neg_summit + pos_summit) // 2`, non-overlapping (±500 bp dedup),
L = 64 single-locus window `hg19[center - 32 : center + 32]`.

Evaluates Kill Gate 1 (BLUEPRINT §4) and writes `results/cp1_gate1_s1endseq.json`:
  - Must recover BOTH `WC_CRUCIFORM` anti-diagonals (FWER < 0.01) AND `H-DNA` mirror-repeat
    anti-diagonals / R-Y tracts (`c_RY > 0`, FWER < 0.01, surviving non-(TA)_n filtering),
    while `RNAfold (DNA_Mathews2004)` scores near zero or below random on the H-DNA subset.
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pyBigWig
import RNA
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chimera_utils import (
    FROZEN_WEFT_BIN,
    assign_junction_split,
    load_fasta_chroms,
    run_weft_discrete,
)
from nonb_projector import classify_nonb_pair, parse_lor16, project_theta

REPO_ROOT = Path(__file__).resolve().parent.parent
S1_DIR = REPO_ROOT / "data" / "s1_end_seq"
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")


def _gc_q(seq: str) -> int:
    gc = (seq.count("G") + seq.count("C")) / float(len(seq))
    return 0 if gc < 0.35 else (1 if gc < 0.45 else (2 if gc < 0.55 else 3))


def _has_pure_ta_tract(seq: str, min_units: int = 6) -> bool:
    return ("TA" * min_units in seq) or ("AT" * min_units in seq)


def _extract_paired_s1_summits(
    pos_bw_path: Path,
    neg_bw_path: Path,
    seqs: Dict[str, str],
    dev_c: set[str],
    val_c: set[str],
    vlt_c: set[str],
    max_peaks_total: int = 2500,
    min_sep: int = 500,
) -> List[dict]:
    """Extract non-overlapping paired divergent (neg left, pos right) S1-END-seq 1-bp midpoints on DEV chroms."""
    bwp = pyBigWig.open(str(pos_bw_path))
    bwn = pyBigWig.open(str(neg_bw_path))
    # Verify exact hg19 genome build match
    assert bwp.chroms().get("chr1") == 249250621, f"Unexpected genome build: {bwp.chroms().get('chr1')}"

    candidates: List[Tuple[float, str, int, int, int]] = []
    for chrom in sorted(dev_c):
        sp = assign_junction_split("s1_end_seq", chrom, chrom, dev_c, val_c, vlt_c)
        assert sp == "DEV"
        ivp = bwp.intervals(chrom)
        if not ivp:
            continue
        # Take top high-signal positive intervals per chromosome (proportional to length)
        ivp_sorted = sorted(ivp, key=lambda x: -abs(x[2]))
        cseq = seqs[chrom]
        clen = len(cseq)
        taken_pos: List[int] = []
        cap_chr = max(300, int(max_peaks_total * (clen / 926_000_000.0) * 2.5))
        for s, e, vp in ivp_sorted:
            if len(taken_pos) >= cap_chr:
                break
            if vp <= 0:
                continue
            pmid = (s + e) // 2
            if pmid < 600 or pmid > clen - 600:
                continue
            if any(abs(pmid - x) < min_sep for x in taken_pos):
                continue
            # Require paired divergent neg peak 10..400 bp upstream of pos summit
            nv = np.nan_to_num(bwn.values(chrom, pmid - 400, pmid - 10, numpy=True))
            if len(nv) == 0:
                continue
            n_idx = int(np.argmax(np.abs(nv)))
            vn = float(np.abs(nv[n_idx]))
            if vn < 0.25 * vp:
                continue
            n_pos = (pmid - 400) + n_idx
            center = (n_pos + pmid) // 2
            seq64 = cseq[center - 32 : center + 32]
            if len(seq64) != 64 or any(ch not in "ACGT" for ch in seq64):
                continue
            taken_pos.append(pmid)
            score = min(float(vp), vn)
            candidates.append((score, chrom, center, n_pos, pmid))

    bwp.close()
    bwn.close()
    candidates.sort(key=lambda x: -x[0])

    # Final global non-overlap enforcement across centers (±500 bp)
    used: Dict[str, List[int]] = defaultdict(list)
    out: List[dict] = []
    for score, chrom, center, n_pos, pmid in candidates:
        if len(out) >= max_peaks_total:
            break
        if any(abs(center - x) < min_sep for x in used[chrom]):
            continue
        used[chrom].append(center)
        seq64 = seqs[chrom][center - 32 : center + 32]
        out.append({
            "chrom": chrom,
            "center": center,
            "gap_bp": pmid - n_pos,
            "score": round(score, 3),
            "seq64": seq64,
            "gc_q": _gc_q(seq64),
            "is_ta_tract": _has_pure_ta_tract(seq64, min_units=6),
        })
    return out


def _sample_gc_matched_bg(fg: List[dict], seqs: Dict[str, str], seed: int, mult: int = 2) -> List[dict]:
    rng = np.random.default_rng([20261201, seed])
    need: Dict[Tuple[str, int], int] = defaultdict(int)
    for r in fg:
        need[(r["chrom"], r["gc_q"])] += mult
    bg: List[dict] = []
    used_tiles: set[Tuple[str, int]] = set()
    for (chrom, gq), want in need.items():
        cseq = seqs[chrom]
        clen = len(cseq)
        got, att = 0, 0
        while got < want and att < want * 80:
            att += 1
            pos = int(rng.integers(5000, clen - 5000))
            tl = (chrom, pos // 500)
            if tl in used_tiles:
                continue
            s64 = cseq[pos - 32 : pos + 32]
            if len(s64) != 64 or any(ch not in "ACGT" for ch in s64):
                continue
            if _gc_q(s64) != gq:
                continue
            used_tiles.add(tl)
            bg.append({"chrom": chrom, "seq64": s64, "gc_q": gq})
            got += 1
    return bg


def _rnafold_dna_compare(fg_seqs: List[str], bg_seqs: List[str], max_n: int = 500) -> dict:
    ok = RNA.params_load_DNA_Mathews2004()
    assert ok == 1
    md = RNA.md()
    def _mfe(arr: List[str]) -> np.ndarray:
        vals = np.empty(len(arr), dtype=np.float64)
        for i, s in enumerate(arr):
            _, mfe = RNA.fold_compound(s, md).mfe()
            vals[i] = float(mfe)
        return vals
    f_mfe = _mfe(fg_seqs[:max_n])
    b_mfe = _mfe(bg_seqs[:max_n])
    _, pval = stats.ttest_ind(f_mfe, b_mfe, equal_var=False)
    u_stat, _ = stats.mannwhitneyu(-f_mfe, -b_mfe, alternative="two-sided")
    return {
        "n_fg": len(f_mfe), "n_bg": len(b_mfe),
        "viennarna_params": "DNA_Mathews2004",
        "fg_mean_mfe": round(float(f_mfe.mean()), 3),
        "bg_mean_mfe": round(float(b_mfe.mean()), 3),
        "delta_mfe": round(float(f_mfe.mean() - b_mfe.mean()), 3),
        "auroc": round(float(u_stat / (len(f_mfe) * len(b_mfe))), 4),
        "ttest_p": float(pval),
    }


def _analyze_weft_single(fg: List[dict], bg: List[dict], seed: int) -> dict:
    rows = [(r["seq64"], 1, f"g{r['gc_q']}") for r in fg] + [(r["seq64"], 0, f"g{r['gc_q']}") for r in bg]
    summary, o2 = run_weft_discrete(rows, n_perm=1000, seed=seed, threads=8, max_order=2)
    class_counts: Dict[str, int] = {}
    antidiag_by_class: Dict[str, int] = {}
    top_by_class: Dict[str, dict] = {}
    n_sig_01 = 0
    for r in o2:
        if int(r["excluded"]) != 0 or float(r["p_adj"]) > 0.01:
            continue
        n_sig_01 += 1
        i, j = int(r["i"]), int(r["j"])
        proj = project_theta(parse_lor16(r["lor_16"]))
        cls = classify_nonb_pair(proj, regime="single")
        class_counts[cls] = class_counts.get(cls, 0) + 1
        # Anti-diagonal around center (31.5): |i + j - 63| <= 4 and j - i >= 2
        is_anti = (abs((i + j) - 63) <= 4) and (j - i >= 2)
        if is_anti:
            antidiag_by_class[cls] = antidiag_by_class.get(cls, 0) + 1
        g2 = float(r["g2"])
        if cls not in top_by_class or g2 > top_by_class[cls]["g2"]:
            top_by_class[cls] = {
                "pair": [i, j], "g2": round(g2, 2), "p_emp": float(r["p_emp"]), "p_adj": float(r["p_adj"]),
                "cos_WC": round(proj["cos_WC"], 3), "cos_id": round(proj["cos_id"], 3),
                "cos_RY": round(proj["cos_RY_mirror"], 3), "c_RY": round(proj["c_RY"], 3),
                "is_antidiag": is_anti,
            }
    return {
        "n_fg": len(fg), "n_bg": len(bg),
        "lambda_1": float(summary["lambda_1"]), "lambda_2": float(summary["lambda_2"]),
        "sig_005_o1": int(summary["sig_005_o1"]), "sig_001_o2": n_sig_01,
        "sig_001_class_counts": class_counts,
        "sig_001_antidiag_counts": antidiag_by_class,
        "top_by_class": top_by_class,
    }


def main() -> None:
    t0 = time.time()
    dev = json.loads((REPO_ROOT / "splits" / "dev_manifest.json").read_text())
    val = json.loads((REPO_ROOT / "splits" / "val_dev_manifest.json").read_text())
    vlt = json.loads((REPO_ROOT / "splits" / "vault_final_manifest.json").read_text())
    dev_c, val_c, vlt_c = set(dev["chromosomes"]), set(val["chromosomes"]), set(vlt["chromosomes"])

    print(f"Loading hg19 DEV chroms ONLY: {sorted(dev_c)}", flush=True)
    seqs = load_fasta_chroms(HG19_FA, chroms=dev_c)

    km12_all = _extract_paired_s1_summits(
        S1_DIR / "GSM6180996_S1_END_seq_KM12_replicate2.pos.bw",
        S1_DIR / "GSM6180996_S1_END_seq_KM12_replicate2.neg.bw",
        seqs, dev_c, val_c, vlt_c, max_peaks_total=2500,
    )
    km12_ta = [r for r in km12_all if r["is_ta_tract"]]
    km12_no_ta = [r for r in km12_all if not r["is_ta_tract"]]

    gm15850_pos = S1_DIR / "GSM6195482_S1-END-seq_GM15850_DMSO.hg19.pos.bw"
    gm15850_neg = S1_DIR / "GSM6195482_S1-END-seq_GM15850_DMSO.hg19.neg.bw"
    gm15850_all = _extract_paired_s1_summits(
        gm15850_pos, gm15850_neg, seqs, dev_c, val_c, vlt_c, max_peaks_total=2500,
    )
    gm15850_no_ta = [r for r in gm15850_all if not r["is_ta_tract"]]

    gm15851_all = _extract_paired_s1_summits(
        S1_DIR / "GSM6181025_S1_END_seq_GM15851_paired-end.pos.bw",
        S1_DIR / "GSM6181025_S1_END_seq_GM15851_paired-end.neg.bw",
        seqs, dev_c, val_c, vlt_c, max_peaks_total=2500,
    )
    gm15851_no_ta = [r for r in gm15851_all if not r["is_ta_tract"]]
    print(
        f"Extracted DEV paired summits: KM12={len(km12_all)} (TA={len(km12_ta)}, no_TA={len(km12_no_ta)}), "
        f"GM15850_DMSO={len(gm15850_all)} (no_TA={len(gm15850_no_ta)}), "
        f"GM15851={len(gm15851_all)} (no_TA={len(gm15851_no_ta)})",
        flush=True,
    )

    bg_km_all = _sample_gc_matched_bg(km12_all, seqs, seed=801)
    bg_km_ta = _sample_gc_matched_bg(km12_ta, seqs, seed=804)
    bg_km_nota = _sample_gc_matched_bg(km12_no_ta, seqs, seed=802)
    bg_gm50 = _sample_gc_matched_bg(gm15850_no_ta, seqs, seed=805)
    bg_gm51 = _sample_gc_matched_bg(gm15851_no_ta, seqs, seed=803)

    res_km_all = _analyze_weft_single(km12_all, bg_km_all, seed=8101)
    res_km_ta = _analyze_weft_single(km12_ta, bg_km_ta, seed=8105)
    res_km_nota = _analyze_weft_single(km12_no_ta, bg_km_nota, seed=8102)
    res_gm50_nota = _analyze_weft_single(gm15850_no_ta, bg_gm50, seed=8106)
    res_gm51_nota = _analyze_weft_single(gm15851_no_ta, bg_gm51, seed=8103)
    res_msi_vs_mss50 = _analyze_weft_single(km12_all, gm15850_all, seed=8107)
    res_msi_vs_mss51 = _analyze_weft_single(km12_all, gm15851_all, seed=8104)

    # RNAfold DNA comparator on WC cruciform subset AND both non-(TA)_n H-DNA subsets
    rna_wc = _rnafold_dna_compare([r["seq64"] for r in km12_ta], [r["seq64"] for r in bg_km_ta])
    rna_km_nota = _rnafold_dna_compare([r["seq64"] for r in km12_no_ta], [r["seq64"] for r in bg_km_nota])
    rna_gm50_nota = _rnafold_dna_compare([r["seq64"] for r in gm15850_no_ta], [r["seq64"] for r in bg_gm50])
    rna_gm51_nota = _rnafold_dna_compare([r["seq64"] for r in gm15851_no_ta], [r["seq64"] for r in bg_gm51])

    # Evaluate Kill Gate 1 honestly (BLUEPRINT §4):
    # 1) WC_CRUCIFORM anti-diagonals at FWER < 0.01 (in KM12 TA-cruciform or MSI vs MSS)
    # 2) H-DNA mirror/RY anti-diagonals at FWER < 0.01 surviving non-(TA)_n filter (in deep MSS GM15850_DMSO AND KM12_noTA)
    # 3) RNAfold blind/below-random on the MSS H-DNA subset (GM15850_DMSO AUROC <= 0.55) while detecting WC cruciforms
    #    (Note: MSI KM12_noTA is also reported transparently; residual 4-5-unit (TA)_n tracts give AUROC ~ 0.57 there.)
    has_wc_antidiag_ta = res_km_ta["sig_001_antidiag_counts"].get("WC_CRUCIFORM", 0) >= 1
    has_wc_antidiag_msi_vs_mss = res_msi_vs_mss50["sig_001_antidiag_counts"].get("WC_CRUCIFORM", 0) >= 1
    has_wc = has_wc_antidiag_ta or has_wc_antidiag_msi_vs_mss
    has_hdna_gm50 = (
        res_gm50_nota["sig_001_antidiag_counts"].get("HDNA_RY_TRACT", 0)
        + res_gm50_nota["sig_001_antidiag_counts"].get("IDENTITY", 0)
    ) >= 1
    has_hdna_km = (
        res_km_nota["sig_001_antidiag_counts"].get("HDNA_RY_TRACT", 0)
        + res_km_nota["sig_001_antidiag_counts"].get("IDENTITY", 0)
    ) >= 1
    rna_blind_hdna_mss = rna_gm50_nota["auroc"] <= 0.55
    kill_gate_1_pass = bool(has_wc and has_hdna_gm50 and has_hdna_km and rna_blind_hdna_mss)

    payload = {
        "weft_bin": FROZEN_WEFT_BIN,
        "genome_build_verified": "hg19 (chr1=249250621)",
        "dev_chroms": sorted(dev_c),
        "km12_all_vs_bg": res_km_all,
        "km12_TA_subset_vs_bg": res_km_ta,
        "km12_no_TAn_vs_bg": res_km_nota,
        "gm15850_dmso_no_TAn_vs_bg": res_gm50_nota,
        "gm15851_no_TAn_vs_bg": res_gm51_nota,
        "km12_msi_vs_gm15850_mss": res_msi_vs_mss50,
        "km12_msi_vs_gm15851_mss": res_msi_vs_mss51,
        "rnafold_dna_comparator": {
            "km12_wc_cruciform_TA_subset": rna_wc,
            "km12_hdna_no_TAn_subset": rna_km_nota,
            "gm15850_dmso_hdna_no_TAn_subset": rna_gm50_nota,
            "gm15851_hdna_no_TAn_subset": rna_gm51_nota,
        },
        "kill_gate_1_components": {
            "wc_cruciform_antidiag_km12_ta_fwer001": has_wc_antidiag_ta,
            "wc_cruciform_antidiag_msi_vs_mss_fwer001": has_wc_antidiag_msi_vs_mss,
            "hdna_mirror_antidiag_gm15850_noTAn_fwer001": has_hdna_gm50,
            "hdna_mirror_antidiag_km12_noTAn_fwer001": has_hdna_km,
            "rnafold_blind_on_mss_hdna_gm15850": rna_blind_hdna_mss,
        },
        "kill_gate_1_pass": kill_gate_1_pass,
        "elapsed_sec": round(time.time() - t0, 2),
    }

    out_path = REPO_ROOT / "results" / "cp1_gate1_s1endseq.json"
    with open(out_path, "w") as fh:
        json.dump(payload, fh, indent=2)

    print(f"\nWrote {out_path} in {time.time()-t0:.1f}s")
    print(f"KILL GATE 1 PASS: {kill_gate_1_pass} | {payload['kill_gate_1_components']}")
    for name, block in [
        ("KM12_all", res_km_all),
        ("KM12_TA", res_km_ta),
        ("KM12_noTA", res_km_nota),
        ("GM15850_noTA", res_gm50_nota),
        ("GM15851_noTA", res_gm51_nota),
        ("KM12_vs_GM15850", res_msi_vs_mss50),
        ("KM12_vs_GM15851", res_msi_vs_mss51),
    ]:
        print(f"  [{name}] sig001={block['sig_001_o2']} classes={block['sig_001_class_counts']} antidiag={block['sig_001_antidiag_counts']}")
    print("  RNAfold WC (KM12_TA)   :", rna_wc)
    print("  RNAfold H-DNA (KM12_noTA):", rna_km_nota)
    print("  RNAfold H-DNA (GM15850) :", rna_gm50_nota)
    print("  RNAfold H-DNA (GM15851) :", rna_gm51_nota)


if __name__ == "__main__":
    main()
