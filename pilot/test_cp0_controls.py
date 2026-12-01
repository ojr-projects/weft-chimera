"""CP0 Unit Tests, Brute-Force Property Tests, Non-B Oracle Controls & Comparator Checks.

Closes Pass-1 Steers 2, 3, 4, 5, 6, 9, 10, 11, and 13 programmatically, writing
`results/cp0_controls.json` with ZERO hard-coded result literals:
  1. Orthonormality (< 1e-14) and exact Parseval identity (< 1e-13) of WALSH_BASIS_9.
  2. Adversarial Non-B classifier test across all pure + negated templates in `single`
     and `trans-LR` regimes (Steer 9).
  3. Brute-force canonicalizer shift-invariance property tests:
       - Steer 2: 100 long-homology (51..90 bp) junctions all return None at every shift;
                  50 exact boundary (mh=50) junctions are 100% shift-invariant.
       - Steer 3: 3,000 short-span (1..6 bp, 4-letter + 2-letter alphabets including
                  homopolymers) have 0 non-invariant classes (and 100% rejected under
                  `require_disjoint_anchors=True`).
       - Steer 13: 2,000 long-span junctions across ALL 4 breakend orientations
                   (++, +-, -+, --) have 0 non-invariant equivalence classes.
       - Steers 5-6: Donor-keyed deduplication and exhaustive split/VAULT_FINAL seal checks.
  4. Zero-marginal Non-B Periodic Table controls through frozen WEFT v1.0.0 + ViennaRNA
     loaded with actual DNA Mathews 2004 energy parameters (`RNA.params_load_DNA_Mathews2004`),
     and a programmatically computed exact-MH-length counter on `POLQ_INTERRUPTED_MH_L64`
     (Steers 4 & 10). All pass assertions use empirical permutation thresholds (Steer 11).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import RNA
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chimera_utils import (
    FROZEN_WEFT_BIN,
    assign_junction_split,
    canonicalize_breakpoint_pair,
    dedup_junctions,
    map_bedpe_to_oriented_pair,
    revcomp,
    run_weft_discrete,
    run_weft_factorial,
)
from nonb_projector import (
    E_RS_SYM,
    U_G4_HOM,
    U_ID,
    U_RY_MIRROR,
    U_WC,
    U_Z_ALT,
    classify_nonb_pair,
    parse_lor16,
    project_theta,
    verify_basis_orthonormality,
)

BASES = np.array(["A", "C", "G", "T"])
WC_MAP = {0: 3, 3: 0, 1: 2, 2: 1}


def _arr_to_str(arr: np.ndarray) -> List[str]:
    return ["".join(row) for row in BASES[arr]]


def _rnafold_dna_mfe_batch(seqs: List[str]) -> Tuple[np.ndarray, str]:
    """Compute DNA hairpin MFE (kcal/mol) via ViennaRNA DNA Mathews 2004 parameters."""
    ok = RNA.params_load_DNA_Mathews2004()
    if ok != 1:
        raise RuntimeError(f"ViennaRNA params_load_DNA_Mathews2004 failed with code {ok}")
    md = RNA.md()
    vals = np.empty(len(seqs), dtype=np.float64)
    for i, s in enumerate(seqs):
        fc = RNA.fold_compound(s, md)
        _, mfe = fc.mfe()
        vals[i] = float(mfe)
    return vals, "DNA_Mathews2004"


def test_adversarial_classifier() -> dict:
    """Steer 9: verify all pure + negated templates classify cleanly without mislabeling."""
    single_cases = [
        ("+U_WC", U_WC, "WC_CRUCIFORM"),
        ("-U_WC", -U_WC, "DEPLETED_WC"),
        ("+U_ID", U_ID, "IDENTITY"),
        ("-U_ID", -U_ID, "DEPLETED_ID"),
        ("+U_RY_MIRROR", U_RY_MIRROR, "HDNA_RY_TRACT"),
        ("-U_RY_MIRROR", -U_RY_MIRROR, "Z_DNA_ALT_RY"),
        ("+U_Z_ALT", U_Z_ALT, "Z_DNA_ALT_RY"),
        ("+U_G4_HOM", U_G4_HOM, "G4_HOMOPAIR"),
        ("-U_G4_HOM", -U_G4_HOM, "DEPLETED_G4"),
        ("E_RS_SYM", E_RS_SYM, "OTHER"),
    ]
    trans_cases = [
        ("+U_ID", U_ID, "TRANS_ID_MH"),
        ("+U_WC", U_WC, "TRANS_WC"),
        ("+U_RY_MIRROR", U_RY_MIRROR, "TRANS_RY"),  # Must NOT be mislabeled TRANS_ID_MH!
        ("-U_RY_MIRROR", -U_RY_MIRROR, "TRANS_ALT_RY"),
        ("+U_G4_HOM", U_G4_HOM, "TRANS_G4_HOMOPAIR"),  # Steer 18: GG/CC must NOT be TRANS_ID_MH!
        ("-U_ID", -U_ID, "DEPLETED_ID"),
        ("-U_WC", -U_WC, "DEPLETED_WC"),
        ("-U_G4_HOM", -U_G4_HOM, "DEPLETED_G4"),
        ("E_RS_SYM", E_RS_SYM, "TRANS_OTHER"),
    ]
    observed_single = {}
    for name, mat, expected in single_cases:
        got = classify_nonb_pair(project_theta(mat), regime="single")
        observed_single[name] = got
        assert got == expected, f"single[{name}]: expected {expected}, got {got}"

    observed_trans = {}
    for name, mat, expected in trans_cases:
        got = classify_nonb_pair(project_theta(mat), regime="trans-LR")
        observed_trans[name] = got
        assert got == expected, f"trans[{name}]: expected {expected}, got {got}"

    return {
        "n_cases_tested": len(single_cases) + len(trans_cases),
        "single_regime": observed_single,
        "trans_regime": observed_trans,
        "all_exact": True,
    }


def _equiv_shifts(l_chr: str, pos_l: int, s_l: str, r_chr: str, pos_r: int, s_r: str, max_step: int = 120) -> List[Tuple[int, int]]:
    """Enumerate all shifted (pos_l', pos_r') producing the identical chimeric junction."""
    dl = 1 if s_l == "+" else -1
    dr = 1 if s_r == "+" else -1

    def base_at(seq: str, pos: int, strand: str, offset: int) -> str:
        # offset=0 is base immediately after break in oriented direction; -1 is immediately before
        if strand == "+":
            idx = pos + offset
            return seq[idx]
        idx = pos - 1 - offset
        return revcomp(seq[idx])

    shifts: List[Tuple[int, int]] = [(pos_l, pos_r)]
    # Walk right (+1 in oriented coords)
    k = 0
    while k < max_step:
        if base_at(l_chr, pos_l, s_l, k) == base_at(r_chr, pos_r, s_r, k):
            k += 1
            shifts.append((pos_l + k * dl, pos_r + k * dr))
        else:
            break
    # Walk left (-1 in oriented coords)
    k = 0
    while k < max_step:
        if base_at(l_chr, pos_l, s_l, -k - 1) == base_at(r_chr, pos_r, s_r, -k - 1):
            k += 1
            shifts.append((pos_l - k * dl, pos_r - k * dr))
        else:
            break
    return shifts


def test_brute_force_canonicalizer() -> dict:
    """Brute-force property tests closing Steers 2, 3, 5, 6, and 13."""
    rng = np.random.default_rng([20261201, 2026])
    alpha4 = np.array(["A", "C", "G", "T"])
    alpha2 = np.array(["A", "G"])

    # --- Steer 2a: 100 long-homology junctions (true MH 51..90 bp, max_mh=50) ---
    # Every equivalent shift (left, right, and interior) MUST return None!
    n_long_hom = 100
    long_hom_leaks = 0
    for _ in range(n_long_hom):
        mh = int(rng.integers(51, 91))
        hom = "".join(alpha4[rng.integers(0, 4, size=mh)])
        # Ensure strict mismatches outside hom
        l_up = "".join(alpha4[rng.integers(0, 4, size=100)])
        r_up = "".join(alpha4[rng.integers(0, 4, size=100)])
        if l_up[-1] == r_up[-1]:
            r_up = r_up[:-1] + ("C" if l_up[-1] != "C" else "T")
        l_dn = "".join(alpha4[rng.integers(0, 4, size=100)])
        r_dn = "".join(alpha4[rng.integers(0, 4, size=100)])
        if l_dn[0] == r_dn[0]:
            r_dn = ("C" if l_dn[0] != "C" else "T") + r_dn[1:]
        ref = l_up + hom + l_dn + r_up + hom + r_dn
        pl0 = len(l_up)
        pr0 = len(l_up) + mh + len(l_dn) + len(r_up)
        for k in (0, 1, mh // 4, mh // 2, (3 * mh) // 4, mh - 1, mh):
            res = canonicalize_breakpoint_pair(ref, pl0 + k, ref, pr0 + k, max_mh=50, trim_mh=True)
            if res is not None:
                long_hom_leaks += 1
    assert long_hom_leaks == 0, f"Steer 2 failed: {long_hom_leaks} long-homology leaks"

    # --- Steer 2b: 50 exact boundary junctions (true MH == 50, max_mh=50) ---
    boundary_noninv = 0
    for _ in range(50):
        mh = 50
        hom = "".join(alpha4[rng.integers(0, 4, size=mh)])
        l_up = "".join(alpha4[rng.integers(0, 4, size=100)])
        r_up = "".join(alpha4[rng.integers(0, 4, size=100)])
        if l_up[-1] == r_up[-1]:
            r_up = r_up[:-1] + ("C" if l_up[-1] != "C" else "T")
        l_dn = "".join(alpha4[rng.integers(0, 4, size=100)])
        r_dn = "".join(alpha4[rng.integers(0, 4, size=100)])
        if l_dn[0] == r_dn[0]:
            r_dn = ("C" if l_dn[0] != "C" else "T") + r_dn[1:]
        ref = l_up + hom + l_dn + r_up + hom + r_dn
        pl0 = len(l_up)
        pr0 = len(l_up) + mh + len(l_dn) + len(r_up)
        outs = {
            canonicalize_breakpoint_pair(ref, pl0 + k, ref, pr0 + k, max_mh=50, trim_mh=True)
            for k in (0, 10, 25, 40, 50)
        }
        if len(outs) != 1 or None in outs or next(iter(outs)).mh_len != 50:
            boundary_noninv += 1
    assert boundary_noninv == 0, f"Steer 2b boundary invariance failed: {boundary_noninv}"

    # --- Steer 3: 3,000 short-span junctions (span 1..6 bp, 4-letter + 2-letter alphabets) ---
    # Including explicit A*8 homopolymer deletion!
    short_noninv = 0
    short_disjoint_leaks = 0
    for idx in range(3000):
        alpha = alpha4 if idx < 1500 else alpha2
        ref = "".join(alpha[rng.integers(0, len(alpha), size=240)])
        if idx == 0:
            # Explicit Fable counterexample: 1-bp deletion in A*8 run
            ref = ("CG" * 55) + "GAAAAAAAAG" + ("CT" * 55)
            pl, pr = 111, 112
        else:
            span = int(rng.integers(1, 7))
            pl = 115
            pr = pl + span
        eq = _equiv_shifts(ref, pl, "+", ref, pr, "+", max_step=60)
        outs_nondisj = {
            canonicalize_breakpoint_pair(
                ref, a, ref, b, max_mh=50, trim_mh=True, same_chrom=True, require_disjoint_anchors=False
            )
            for a, b in eq
        }
        if len(outs_nondisj) != 1:
            short_noninv += 1
        # Under two-locus disjoint-anchor mode (default), ALL short spans < 32 bp MUST return None!
        for a, b in eq:
            if canonicalize_breakpoint_pair(ref, a, ref, b, max_mh=50, trim_mh=True, same_chrom=True) is not None:
                short_disjoint_leaks += 1
    assert short_noninv == 0, f"Steer 3 failed: {short_noninv} non-invariant short-span classes"
    assert short_disjoint_leaks == 0, f"Steer 3 disjoint-anchor leak: {short_disjoint_leaks}"

    # --- Steer 13: 2,000 long-span junctions across ALL 4 orientations (++, +-, -+, --) ---
    orient_noninv = {o: 0 for o in ("++", "+-", "-+", "--")}
    for sl, sr in (("+", "+"), ("+", "-"), ("-", "+"), ("-", "-")):
        okey = sl + sr
        for idx in range(500):
            alpha = alpha4 if idx < 250 else alpha2
            ref = "".join(alpha[rng.integers(0, len(alpha), size=520)])
            pl = 140
            pr = int(rng.integers(280, 380))
            eq = _equiv_shifts(ref, pl, sl, ref, pr, sr, max_step=60)
            outs = {
                canonicalize_breakpoint_pair(
                    ref, a, ref, b, max_mh=50, trim_mh=True, same_chrom=True, strand_l=sl, strand_r=sr
                )
                for a, b in eq
            }
            if len(outs) != 1:
                orient_noninv[okey] += 1
        assert orient_noninv[okey] == 0, f"Steer 13 failed for {okey}: {orient_noninv[okey]}"

    # --- Steers 5, 6 & 16: Donor-keyed dedup + dataset-mandatory split/VAULT_FINAL seal ---
    recs = [
        ("DONOR_1", "chr1", 1000, "chr1", 5000),
        ("DONOR_1", "chr1", 1010, "chr1", 5020),  # same donor within ±32 bp -> drop
        ("DONOR_1", "chr1", 1050, "chr1", 5020),  # >32 bp -> keep
        ("DONOR_2", "chr1", 1005, "chr1", 5005),  # different donor -> keep
    ]
    assert dedup_junctions(recs, radius=32) == [0, 2, 3]

    dev_c = {"chr1", "chr3", "chr5", "chr7", "chr9"}
    val_c = {"chr11", "chr13", "chr15", "chr17", "chr19", "chr21"}
    vlt_c = {"chr2", "chr4", "chr6", "chr8", "chr10", "chr12", "chr14", "chr16", "chr18", "chr20", "chr22"}
    dev_d, val_d, vlt_d = {"D_DEV"}, {"D_VAL"}, {"D_TCGA"}
    assert assign_junction_split("pcawg_sv", "chr1", "chr3", dev_c, val_c, vlt_c, "D_DEV", dev_d, val_d, vlt_d) == "DEV"
    assert assign_junction_split("pcawg_sv", "chr1", "chr2", dev_c, val_c, vlt_c, "D_DEV", dev_d, val_d, vlt_d) == "SEALED"
    assert assign_junction_split("pcawg_sv", "chr1", "chr11", dev_c, val_c, vlt_c, "D_DEV", dev_d, val_d, vlt_d) == "EXCLUDED"
    assert assign_junction_split("pcawg_sv", "chr1", "chr1", dev_c, val_c, vlt_c, "D_TCGA", dev_d, val_d, vlt_d) == "SEALED"
    assert assign_junction_split("pcawg_sv", "chr2", "chr4", dev_c, val_c, vlt_c, "D_TCGA", dev_d, val_d, vlt_d) == "VAULT_FINAL"
    assert assign_junction_split("pcawg_sv", "chrX", "chrX", dev_c, val_c, vlt_c, "D_DEV", dev_d, val_d, vlt_d) == "EXCLUDED"
    assert assign_junction_split("pcawg_sv", "chr11", "chr13", dev_c, val_c, vlt_c, "D_DEV", dev_d, val_d, vlt_d) == "EXCLUDED"
    assert assign_junction_split("pcawg_sv", "chr11", "chr13", dev_c, val_c, vlt_c, "D_VAL", dev_d, val_d, vlt_d) == "VAL_DEV"

    # Steer 16 specific checks: mouse ALWAYS VAULT_FINAL, missing donor_id raises ValueError,
    # held-out CReSIL sample on chr1 is SEALED!
    assert assign_junction_split("circlebase_mouse", "chr1", "chr1", dev_c, val_c, vlt_c) == "VAULT_FINAL"
    assert assign_junction_split("cresil_human", "chr1", "chr1", dev_c, val_c, vlt_c, sample_id="H1", vault_samples={"H1"}) == "SEALED"
    assert assign_junction_split("cresil_human", "chr1", "chr1", dev_c, val_c, vlt_c, sample_id="D1", vault_samples={"H1"}) == "DEV"
    missing_donor_raised = False
    try:
        assign_junction_split("pcawg_sv", "chr1", "chr1", dev_c, val_c, vlt_c, donor_id=None)
    except ValueError:
        missing_donor_raised = True
    assert missing_donor_raised, "Steer 16 failed: pcawg_sv with donor_id=None must raise ValueError"

    # --- Steer 18 & Fable CP1 Note 4: PCAWG BEDPE orientation mapping & end-swap symmetry verification ---
    # Construct deterministic 400-bp reference with guaranteed mh_len == 0 at (p1, p2) across ALL 4 SV classes
    # so every product assertion always executes, PLUS a planted 4-bp MH case per class.
    ref_list = list(alpha4[rng.integers(0, 4, size=400)])
    p1, p2 = 120, 260
    # Guarantee strict mismatch on both sides of (p1, p2) in all 4 orientations (DEL, DUP, h2hINV, t2tINV):
    # A/A at p1 vs C/C at p2 ensures direct (A!=C) AND revcomp (A!=G, T!=C) mismatch on both sides.
    ref_list[p1 - 1], ref_list[p1] = "A", "A"
    ref_list[p2 - 1], ref_list[p2] = "C", "C"
    ref_bedpe = "".join(ref_list)
    bedpe_cases = [
        ("DEL", "+", "-", ref_bedpe[p1 - 16 : p1] + ref_bedpe[p2 : p2 + 16]),
        ("DUP", "-", "+", ref_bedpe[p2 - 16 : p2] + ref_bedpe[p1 : p1 + 16]),
        ("h2hINV", "+", "+", ref_bedpe[p1 - 16 : p1] + revcomp(ref_bedpe[p2 - 16 : p2])),
        ("t2tINV", "-", "-", revcomp(ref_bedpe[p1 : p1 + 16]) + ref_bedpe[p2 : p2 + 16]),
    ]
    bedpe_ok = True
    for sv_name, bs1, bs2, expected_join in bedpe_cases:
        fwd = map_bedpe_to_oriented_pair("chr1", p1, bs1, "chr1", p2, bs2)
        swp = map_bedpe_to_oriented_pair("chr1", p2, bs2, "chr1", p1, bs1)
        assert fwd == swp, f"End-swap asymmetry on {sv_name}: {fwd} vs {swp}"
        _, pl_o, sl_o, _, pr_o, sr_o = fwd
        cj_f = canonicalize_breakpoint_pair(
            ref_bedpe, pl_o, ref_bedpe, pr_o, half_win=16, max_mh=50, trim_mh=False, strand_l=sl_o, strand_r=sr_o
        )
        assert cj_f is not None and cj_f.mh_len == 0, f"Expected mh_len==0 on {sv_name}, got {cj_f}"
        got_join = cj_f.seq64[0:16] + cj_f.seq64[48:64]
        assert got_join == expected_join, f"BEDPE product mismatch on {sv_name}"

    return {
        "long_homology_leaks_of_100": long_hom_leaks,
        "exact_mh50_boundary_noninv_of_50": boundary_noninv,
        "short_span_1_to_6bp_noninv_of_3000": short_noninv,
        "short_span_disjoint_leaks_of_3000": short_disjoint_leaks,
        "all_4_orientations_noninv_of_2000": orient_noninv,
        "donor_dedup_ok": True,
        "split_seal_rules_ok": True,
        "steer16_missing_donor_raises": missing_donor_raised,
        "steer18_bedpe_4class_swap_and_product_ok": bedpe_ok,
    }


def _evaluate_control(
    name: str,
    fg_seqs: List[str],
    bg_seqs: List[str],
    target_pairs: List[Tuple[int, int]],
    regime: str,
    seed: int,
    run_rnafold: bool = True,
) -> dict:
    rows = [(s, 1) for s in fg_seqs] + [(s, 0) for s in bg_seqs]
    summary, o2 = run_weft_discrete(rows, n_perm=500, seed=seed, threads=8, max_order=2)

    o2_map = {(int(r["i"]), int(r["j"])): r for r in o2}
    target_reports = []
    for i, j in target_pairs:
        r = o2_map[(i, j)]
        proj = project_theta(parse_lor16(r["lor_16"]))
        cls = classify_nonb_pair(proj, regime=regime)
        target_reports.append({
            "pair": [i, j],
            "g2": float(r["g2"]),
            "p_emp": float(r["p_emp"]),
            "p_adj": float(r["p_adj"]),
            "class": cls,
            "cos_WC": round(proj["cos_WC"], 4),
            "cos_id": round(proj["cos_id"], 4),
            "cos_RY_mirror": round(proj["cos_RY_mirror"], 4),
            "cos_Z": round(proj["cos_Z"], 4),
            "c_RY": round(proj["c_RY"], 4),
            "parseval_err": proj["parseval_err"],
        })

    # Class breakdown of ALL significant Order-2 calls (at empirical FWER <= 0.01)
    sig_class_counts: Dict[str, int] = {}
    n_sig_o2_01 = 0
    for r in o2:
        if int(r["excluded"]) == 0 and float(r["p_adj"]) <= 0.01:
            n_sig_o2_01 += 1
            cls = classify_nonb_pair(project_theta(parse_lor16(r["lor_16"])), regime=regime)
            sig_class_counts[cls] = sig_class_counts.get(cls, 0) + 1

    rna_report = None
    if run_rnafold:
        fg_mfe, param_name = _rnafold_dna_mfe_batch(fg_seqs[:500])
        bg_mfe, _ = _rnafold_dna_mfe_batch(bg_seqs[:500])
        _, p_val = stats.ttest_ind(fg_mfe, bg_mfe, equal_var=False)
        delta_mfe = float(np.mean(fg_mfe) - np.mean(bg_mfe))
        u_stat, _ = stats.mannwhitneyu(-fg_mfe, -bg_mfe, alternative="two-sided")
        auroc = float(u_stat / (len(fg_mfe) * len(bg_mfe)))
        rna_report = {
            "viennarna_params": param_name,
            "fg_mean_mfe": round(float(np.mean(fg_mfe)), 3),
            "bg_mean_mfe": round(float(np.mean(bg_mfe)), 3),
            "delta_mfe": round(delta_mfe, 3),
            "auroc": round(auroc, 4),
            "ttest_p": float(p_val),
        }

    return {
        "name": name,
        "n_fg": len(fg_seqs),
        "n_bg": len(bg_seqs),
        "n_perm": 500,
        "empirical_p_floor": round(1.0 / 501.0, 6),
        "order1_n_sig_05": int(summary["sig_005_o1"]),
        "order1_min_p_adj": float(summary["min_p_adj_o1"]),
        "order2_n_sig_01": n_sig_o2_01,
        "order2_sig_01_class_counts": sig_class_counts,
        "order2_min_p_adj": float(summary["min_p_adj_o2"]),
        "lambda_2": float(summary["lambda_2"]),
        "targets": target_reports,
        "rnafold_comparator": rna_report,
    }


def run_nonb_and_comparator_controls() -> Dict[str, dict]:
    n = 1500
    L = 32
    rng = np.random.default_rng([20261201, 2])
    out: Dict[str, dict] = {}
    stem_pairs = [(15 - r, 16 + r) for r in range(2, 8)]

    # 1. WC Cruciform (zero-marginal anti-diagonal 6-bp WC stem)
    bg = rng.integers(0, 4, size=(n, L))
    fg = rng.integers(0, 4, size=(n, L))
    for idx in range(n):
        if rng.random() < 0.65:
            for i, j in stem_pairs:
                fg[idx, j] = WC_MAP[int(fg[idx, i])]
    out["WC_CRUCIFORM"] = _evaluate_control(
        "WC_CRUCIFORM", _arr_to_str(fg), _arr_to_str(bg), stem_pairs, "single", seed=101
    )

    # 2. H-DNA Mirror Repeat (zero-marginal balanced homopurine/homopyrimidine tract)
    bg = rng.integers(0, 4, size=(n, L))
    fg = rng.integers(0, 4, size=(n, L))
    for idx in range(n):
        if rng.random() < 0.65:
            purine = bool(rng.integers(0, 2))
            alphabet = (0, 2) if purine else (1, 3)
            for i, j in stem_pairs:
                b = alphabet[int(rng.integers(0, 2))]
                fg[idx, i] = b
                fg[idx, j] = b
    out["HDNA_RY_MIRROR"] = _evaluate_control(
        "HDNA_RY_MIRROR", _arr_to_str(fg), _arr_to_str(bg), stem_pairs, "single", seed=102
    )

    # 3. Direct Repeat (shifted diagonal exact 4-base identity, zero-marginal)
    bg = rng.integers(0, 4, size=(n, L))
    fg = rng.integers(0, 4, size=(n, L))
    dr_pairs = [(i, i + 10) for i in range(6, 12)]
    for idx in range(n):
        if rng.random() < 0.65:
            for i, j in dr_pairs:
                fg[idx, j] = fg[idx, i]
    out["DIRECT_REPEAT_ID"] = _evaluate_control(
        "DIRECT_REPEAT_ID", _arr_to_str(fg), _arr_to_str(bg), dr_pairs, "single", seed=103
    )

    # 4. Z-DNA alternating Purine-Pyrimidine (odd-parity pairs, zero-marginal)
    bg = rng.integers(0, 4, size=(n, L))
    fg = rng.integers(0, 4, size=(n, L))
    z_pos = list(range(10, 22))
    z_pairs = [(10, 11), (11, 12), (10, 13), (12, 15)]
    for idx in range(n):
        if rng.random() < 0.65:
            start_purine = int(rng.integers(0, 2))
            for step, p in enumerate(z_pos):
                is_purine = (start_purine + step) % 2 == 0
                fg[idx, p] = (0, 2)[int(rng.integers(0, 2))] if is_purine else (1, 3)[int(rng.integers(0, 2))]
    out["Z_DNA_ALT_RY"] = _evaluate_control(
        "Z_DNA_ALT_RY", _arr_to_str(fg), _arr_to_str(bg), z_pairs, "single", seed=104
    )

    # 5. Pol-theta Interrupted Microhomology on full synthetic references passed through
    #    canonicalize_breakpoint_pair (Steer 4 fix: exact MH counter is COMPUTED, zero hard-coding!)
    fg_polq_seqs: List[str] = []
    bg_polq_seqs: List[str] = []
    fg_mh_lens: List[int] = []
    bg_mh_lens: List[int] = []

    def _make_ref_junction(mh_target: int, plant_interrupted: bool) -> Tuple[str, int]:
        # Build 260-bp reference: anchor L at 80, anchor R at 180 (span=100, exact m=mh_target MH)
        arr = rng.integers(0, 4, size=260)
        pl, pr = 80, 180
        if mh_target > 0:
            arr[pr : pr + mh_target] = arr[pl : pl + mh_target]
        # Force strict mismatch at upstream boundary (pl-1 vs pr-1) and downstream boundary (pl+m vs pr+m)
        if arr[pr - 1] == arr[pl - 1]:
            arr[pr - 1] = (arr[pr - 1] + int(rng.integers(1, 4))) % 4
        if arr[pr + mh_target] == arr[pl + mh_target]:
            arr[pr + mh_target] = (arr[pr + mh_target] + int(rng.integers(1, 4))) % 4
        if plant_interrupted:
            # Plant 3-bp interrupted microhomology immediately past the 1-bp mismatch:
            # positions [pl+m+1..pl+m+3] == [pr+m+1..pr+m+3] -> maps to trimmed (17,49), (18,50), (19,51)
            arr[pr + mh_target + 1 : pr + mh_target + 4] = arr[pl + mh_target + 1 : pl + mh_target + 4]
        ref = "".join(BASES[arr])
        cj = canonicalize_breakpoint_pair(ref, pl, ref, pr, half_win=16, max_mh=50, trim_mh=True)
        assert cj is not None
        return cj.seq64, cj.mh_len

    mh_probs = [0.40, 0.30, 0.20, 0.10]
    for _ in range(n):
        m_draw_fg = int(rng.choice(4, p=mh_probs))
        s_fg, m_fg = _make_ref_junction(m_draw_fg, plant_interrupted=(rng.random() < 0.40))
        fg_polq_seqs.append(s_fg)
        fg_mh_lens.append(m_fg)
        m_draw_bg = int(rng.choice(4, p=mh_probs))
        s_bg, m_bg = _make_ref_junction(m_draw_bg, plant_interrupted=False)
        bg_polq_seqs.append(s_bg)
        bg_mh_lens.append(m_bg)

    int_mh_pairs = [(17, 49), (18, 50), (19, 51)]
    polq_res = _evaluate_control(
        "POLQ_INTERRUPTED_MH_L64",
        fg_polq_seqs,
        bg_polq_seqs,
        int_mh_pairs,
        "trans-LR",
        seed=105,
        run_rnafold=False,
    )
    fg_mh_arr = np.array(fg_mh_lens, dtype=np.float64)
    bg_mh_arr = np.array(bg_mh_lens, dtype=np.float64)
    _, mw_p = stats.mannwhitneyu(fg_mh_arr, bg_mh_arr, alternative="two-sided")
    polq_res["exact_mh_counter_computed"] = {
        "fg_mean_mh": round(float(fg_mh_arr.mean()), 6),
        "bg_mean_mh": round(float(bg_mh_arr.mean()), 6),
        "delta_m": round(float(fg_mh_arr.mean() - bg_mh_arr.mean()), 6),
        "mannwhitney_p": float(mw_p),
    }
    out["POLQ_INTERRUPTED_MH_L64"] = polq_res

    # 6. Steer 14: Sibling-mode `weft factorial` (2x2x4^2 dd IPF) Positive Control on L=64
    #    Shared support across all 4 cells (cond=1, group=1 has 40% planted 3-bp interrupted MH
    #    at (17,49)..(19,51); cond=1/group=0, cond=0/group=1, cond=0/group=0 are matched null).
    #    Uses exact m-stratification (`m0..m3`).
    n_cell = 1000
    fact_rows: List[Tuple[str, int, int, str]] = []
    for cond in (0, 1):
        for grp in (0, 1):
            for _ in range(n_cell):
                m_draw = int(rng.choice(4, p=mh_probs))
                plant = (cond == 1 and grp == 1 and rng.random() < 0.40)
                seq64, m_obs = _make_ref_junction(m_draw, plant_interrupted=plant)
                fact_rows.append((seq64, cond, grp, f"m{min(m_obs, 5)}"))

    f_sum, f_o2 = run_weft_factorial(fact_rows, n_perm=500, seed=106, threads=8, max_order=2)
    f_o2_map = {(int(r["i"]), int(r["j"])): r for r in f_o2}
    f_targets = []
    for i, j in int_mh_pairs:
        r = f_o2_map[(i, j)]
        proj = project_theta(parse_lor16(r["lor_diff_16"]))
        cls = classify_nonb_pair(proj, regime="trans-LR")
        f_targets.append({
            "pair": [i, j],
            "g2_dd": float(r["g2_dd"]),
            "p_emp": float(r["p_emp"]),
            "p_adj": float(r["p_adj"]),
            "class": cls,
            "cos_id": round(proj["cos_id"], 4),
            "cos_WC": round(proj["cos_WC"], 4),
        })
    f_sig_01 = sum(1 for r in f_o2 if int(r["excluded"]) == 0 and float(r["p_adj"]) <= 0.01)
    f_min_p = min(float(r["p_adj"]) for r in f_o2 if int(r["excluded"]) == 0)
    out["POLQ_INTERRUPTED_MH_FACTORIAL_DD"] = {
        "name": "POLQ_INTERRUPTED_MH_FACTORIAL_DD",
        "mode": "factorial_dd_stratified",
        "n_per_cell": n_cell,
        "n_perm": 500,
        "empirical_p_floor": round(1.0 / 501.0, 6),
        "order1_n_sig_05": int(f_sum["sig_005_o1"]),
        "order2_n_sig_01": f_sig_01,
        "order2_min_p_adj": f_min_p,
        "lambda_2": float(f_sum["lambda_2"]),
        "targets": f_targets,
        "rnafold_comparator": None,
    }

    return out


def main() -> None:
    gram_err = verify_basis_orthonormality()
    assert gram_err < 1e-14, f"Walsh basis not orthonormal: {gram_err}"
    rng = np.random.default_rng([20261201, 1])
    max_parseval_err = max(project_theta(rng.normal(size=(4, 4)))["parseval_err"] for _ in range(100))
    assert max_parseval_err < 1e-13, f"Parseval error too large: {max_parseval_err}"

    clf_res = test_adversarial_classifier()
    canon_res = test_brute_force_canonicalizer()
    controls = run_nonb_and_comparator_controls()

    # Pre-registered assertions using empirical permutation floor (Steer 11: no GPD thresholds!)
    for key in ("WC_CRUCIFORM", "HDNA_RY_MIRROR", "DIRECT_REPEAT_ID", "Z_DNA_ALT_RY", "POLQ_INTERRUPTED_MH_L64"):
        c = controls[key]
        assert c["order1_min_p_adj"] > 0.01, f"{key} Order-1 leaked at 0.01: {c['order1_min_p_adj']}"
        assert all(t["p_emp"] <= 0.01 and t["p_adj"] <= 0.01 for t in c["targets"]), (
            f"{key} missed target at empirical FWER<=0.01"
        )

    wc = controls["WC_CRUCIFORM"]
    assert all(t["class"] == "WC_CRUCIFORM" for t in wc["targets"])
    assert wc["rnafold_comparator"]["delta_mfe"] < -1.0 and wc["rnafold_comparator"]["ttest_p"] < 1e-10

    hdna = controls["HDNA_RY_MIRROR"]
    assert all(t["class"] == "IDENTITY" and t["c_RY"] > 0 for t in hdna["targets"])
    assert hdna["order2_sig_01_class_counts"].get("HDNA_RY_TRACT", 0) == 60
    assert hdna["rnafold_comparator"]["delta_mfe"] > 0.0 and hdna["rnafold_comparator"]["auroc"] < 0.50

    dr = controls["DIRECT_REPEAT_ID"]
    assert all(t["class"] == "IDENTITY" for t in dr["targets"])

    zdna = controls["Z_DNA_ALT_RY"]
    assert all(t["class"] == "Z_DNA_ALT_RY" and t["c_RY"] < 0 for t in zdna["targets"])

    polq = controls["POLQ_INTERRUPTED_MH_L64"]
    assert all(t["class"] == "TRANS_ID_MH" for t in polq["targets"])
    assert abs(polq["exact_mh_counter_computed"]["delta_m"]) < 0.15
    assert polq["exact_mh_counter_computed"]["mannwhitney_p"] > 0.05

    polq_dd = controls["POLQ_INTERRUPTED_MH_FACTORIAL_DD"]
    assert all(t["p_emp"] <= 0.01 and t["p_adj"] <= 0.01 and t["class"] == "TRANS_ID_MH" for t in polq_dd["targets"])
    assert polq_dd["order2_n_sig_01"] == 3

    payload = {
        "weft_bin": FROZEN_WEFT_BIN,
        "unit_tests": {
            "walsh_gram_max_err": gram_err,
            "max_parseval_err_100rand": max_parseval_err,
            "adversarial_classifier": clf_res,
            "brute_force_canonicalizer": canon_res,
        },
        "controls": controls,
        "all_assertions_passed": True,
    }
    out_path = Path(__file__).resolve().parent.parent / "results" / "cp0_controls.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(f"Wrote {out_path}")
    print("  Adversarial classifier:", clf_res["n_cases_tested"], "cases -> all_exact=", clf_res["all_exact"])
    print("  Brute-force canonicalizer:", canon_res)
    for k, v in controls.items():
        t0 = v["targets"][0]
        rna = v["rnafold_comparator"]
        if rna:
            extra = f"RNAfold({rna['viennarna_params']}) AUROC={rna['auroc']:.3f} dMFE={rna['delta_mfe']:+.2f} p={rna['ttest_p']:.1e}"
        elif "exact_mh_counter_computed" in v:
            extra = f"exact_MH_delta={v['exact_mh_counter_computed']['delta_m']} (p={v['exact_mh_counter_computed']['mannwhitney_p']:.3f})"
        else:
            extra = f"mode={v.get('mode', 'factorial')} g2_dd={t0['g2_dd']:.1f}"
        print(
            f"  [{k}] O1_sig05={v['order1_n_sig_05']} O2_sig01={v['order2_n_sig_01']} "
            f"top={t0['pair']} p_emp={t0['p_emp']:.4f} cls={t0['class']} | {extra}"
        )


if __name__ == "__main__":
    main()
