"""CP1 Gate 2B: Within-Study Short-Read eccDNA (GSE292750 PCa vs. Male NC) & Independent Long-Read Replication (NanoCircle).

Strictly uses DEV chromosomes ONLY (chr1,3,5,7,9) and DEV-split GSE292750 samples locked in
`splits/eccdna_manifest.json` (Fable CP1 Note 2). VAULT_FINAL samples & even chroms are NEVER read.

Geometry: eccDNA circularization joins 3' end (`pos_l = end`, '+' entering) to 5' start (`pos_r = start`,
'+' exiting) — empirically verified via 7x7 match-rate matrix on DEV chr1 (Circle-Map 0-based [start, end),
split_reads >= 2, span >= 64 bp).

All arms apply: RepeatMasker masking (hg38), per-donor/sample dedup (±32 bp), outer-boundary MH trimming
(`trim_mh=True`), and exact m in {0..5+} stratification. Writes `results/cp1_gate2b_eccdna.json`.
"""

from __future__ import annotations

import gzip
import json
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chimera_utils import (
    FROZEN_WEFT_BIN,
    RepeatMaskerIndex,
    assign_junction_split,
    canonicalize_breakpoint_pair,
    dedup_junctions,
    load_fasta_chroms,
    run_weft_discrete,
    run_weft_factorial,
)
from nonb_projector import classify_nonb_pair, parse_lor16, project_theta

REPO_ROOT = Path(__file__).resolve().parent.parent
SHARED = Path("/home/oliver/data/weft_shared")
HG38_FA = SHARED / "hg38.fa.gz"
HG38_RMSK = SHARED / "annotations" / "hg38_rmsk.txt.gz"
GSE_DIR = REPO_ROOT / "data" / "gse292750_dev"
NANO_PATH = REPO_ROOT / "data" / "circlebase" / "NanoCircle.tsv.gz"


def _gc_q(gc: float) -> int:
    return 0 if gc < 0.36 else (1 if gc < 0.42 else (2 if gc < 0.49 else 3))


def _load_gse292750_group(
    samples: List[Tuple[str, str]],
    seqs: Dict[str, str],
    rmsk: RepeatMaskerIndex,
    dev_c: set[str],
    val_c: set[str],
    vlt_c: set[str],
    vault_samples: set[str],
    max_per_sample: int = 2500,
) -> Tuple[List[dict], dict]:
    """Load DEV GSE292750 Circle-Map BEDs (split_reads >= 2, span >= 64, RepeatMasker-masked, deduped)."""
    raw: List[Tuple[str, str, int, str, int]] = []
    files_used = []
    for gsm, label in samples:
        bed = GSE_DIR / f"{gsm}_{label}_unknown_circle.bed.gz"
        if not bed.exists():
            continue
        files_used.append(bed.name)
        s_recs = []
        with gzip.open(bed, "rt") as gz:
            for line in gz:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                chrom = p[0]
                sp = assign_junction_split(
                    "circlebase_human", chrom, chrom, dev_c, val_c, vlt_c,
                    sample_id=gsm, vault_samples=vault_samples,
                )
                if sp != "DEV":
                    continue
                s0, e0, n_split = int(p[1]), int(p[2]), int(p[4])
                if n_split < 2 or e0 - s0 < 64:
                    continue
                s_recs.append((n_split, gsm, chrom, e0, s0))
        # Prioritize highest split-read confidence if sample is huge so no single donor dominates
        s_recs.sort(key=lambda x: -x[0])
        for _, g, ch, e0, s0 in s_recs[: max_per_sample * 4]:
            raw.append((g, ch, e0, ch, s0))

    kept = dedup_junctions(raw, radius=32)
    out: List[dict] = []
    by_sample = Counter()
    for idx in kept:
        gsm, chrom, e0, _, s0 = raw[idx]
        if by_sample[gsm] >= max_per_sample:
            continue
        cj = canonicalize_breakpoint_pair(seqs[chrom], e0, seqs[chrom], s0, trim_mh=True, same_chrom=True)
        if cj is None:
            continue
        ov_l, _, _ = rmsk.query_interval(chrom, cj.l_env_lo, cj.l_env_hi)
        ov_r, _, _ = rmsk.query_interval(chrom, cj.r_env_lo, cj.r_env_hi)
        if ov_l or ov_r:
            continue
        by_sample[gsm] += 1
        out.append({
            "sample": gsm, "chrom": chrom, "span": e0 - s0, "seq64": cj.seq64,
            "mh_len": cj.mh_len, "mh_bin": cj.mh_bin, "gc_q": _gc_q(cj.gc_frac),
        })
    meta = {
        "n_files_used": len(files_used), "files_used": files_used,
        "n_masked_dedup": len(out),
        "mean_mh": round(float(np.mean([r["mh_len"] for r in out])), 3) if out else 0.0,
        "mh_hist": dict(sorted(Counter(r["mh_bin"] for r in out).items())),
    }
    return out, meta


def _load_nanocircle_dev(
    seqs: Dict[str, str],
    rmsk: RepeatMaskerIndex,
    dev_c: set[str],
    val_c: set[str],
    vlt_c: set[str],
) -> Tuple[List[dict], dict]:
    """Load independent long-read Nanopore eccDNA (CircleBase V2 NanoCircle.tsv.gz) on DEV chroms ONLY."""
    raw: List[Tuple[str, str, int, str, int]] = []
    with gzip.open(NANO_PATH, "rt") as gz:
        hdr = gz.readline().rstrip("\n").split("\t")
        ic, is_, ie = hdr.index("chr_hg38"), hdr.index("start_hg38"), hdr.index("end_hg38")
        for line in gz:
            p = line.rstrip("\n").split("\t")
            chrom = p[ic]
            sp = assign_junction_split("cresil_human", chrom, chrom, dev_c, val_c, vlt_c)
            if sp != "DEV":
                continue
            try:
                s0, e0 = int(p[is_]), int(p[ie])
            except ValueError:
                continue
            if e0 - s0 < 64:
                continue
            raw.append(("NANOCIRCLE_SPERM", chrom, e0, chrom, s0))
    kept = dedup_junctions(raw, radius=32)
    out: List[dict] = []
    for idx in kept:
        _, chrom, e0, _, s0 = raw[idx]
        cj = canonicalize_breakpoint_pair(seqs[chrom], e0, seqs[chrom], s0, trim_mh=True, same_chrom=True)
        if cj is None:
            continue
        ov_l, _, _ = rmsk.query_interval(chrom, cj.l_env_lo, cj.l_env_hi)
        ov_r, _, _ = rmsk.query_interval(chrom, cj.r_env_lo, cj.r_env_hi)
        if ov_l or ov_r:
            continue
        out.append({
            "chrom": chrom, "span": e0 - s0, "seq64": cj.seq64,
            "mh_len": cj.mh_len, "mh_bin": cj.mh_bin, "gc_q": _gc_q(cj.gc_frac),
        })
    meta = {
        "n_raw_dev": len(raw), "n_masked_dedup": len(out),
        "mean_mh": round(float(np.mean([r["mh_len"] for r in out])), 3) if out else 0.0,
        "mh_hist": dict(sorted(Counter(r["mh_bin"] for r in out).items())),
    }
    return out, meta


def _sample_matched_bg(fg: List[dict], seqs: Dict[str, str], rmsk: RepeatMaskerIndex, seed: int, mult: int = 1) -> List[dict]:
    """Sample real hg38 RepeatMasker-masked non-overlapping circularization pairs matched on (chrom, span, m_bin, gc_q)."""
    rng = np.random.default_rng([20261201, seed])
    need: Dict[Tuple[str, int, int], List[int]] = defaultdict(list)
    for r in fg:
        for _ in range(mult):
            need[(r["chrom"], r["mh_bin"], r["gc_q"])].append(r["span"])
    bg: List[dict] = []
    used: set[Tuple[str, int]] = set()
    for (chrom, tm, tg), spans in need.items():
        cseq = seqs[chrom]
        clen = len(cseq)
        want = len(spans)
        got, att = 0, 0
        max_att = max(25000, want * 400)
        while got < want and att < max_att:
            att += 1
            sp_j = max(64, int(round(spans[got] * rng.uniform(0.90, 1.10))))
            s0 = int(rng.integers(5000, clen - sp_j - 5000))
            e0 = s0 + sp_j
            t1, t2 = (chrom, s0 // 200), (chrom, e0 // 200)
            if t1 in used or t2 in used:
                continue
            cj = canonicalize_breakpoint_pair(cseq, e0, cseq, s0, trim_mh=True, same_chrom=True)
            if cj is None or cj.mh_bin != tm:
                continue
            if _gc_q(cj.gc_frac) != tg and att < max_att * 0.7:
                continue
            ov_l, _, _ = rmsk.query_interval(chrom, cj.l_env_lo, cj.l_env_hi)
            ov_r, _, _ = rmsk.query_interval(chrom, cj.r_env_lo, cj.r_env_hi)
            if ov_l or ov_r:
                continue
            used.add(t1); used.add(t2)
            bg.append({"chrom": chrom, "span": sp_j, "seq64": cj.seq64, "mh_len": cj.mh_len, "mh_bin": cj.mh_bin, "gc_q": _gc_q(cj.gc_frac)})
            got += 1
    return bg


def _summarize(summary: dict, o2: List[dict], is_factorial: bool = False) -> Tuple[dict, Dict[Tuple[int, int], dict]]:
    g2_col = "g2_dd" if is_factorial else "g2"
    lor_col = "lor_diff_16" if is_factorial else "lor_16"
    sig01, by_pair = [], {}
    cls_counts: Dict[str, int] = {}
    for r in o2:
        if int(r["excluded"]) != 0:
            continue
        i, j = int(r["i"]), int(r["j"])
        reg = "trans-LR" if (i < 32 <= j) else ("cis-L" if j < 32 else "cis-R")
        lor = parse_lor16(r[lor_col])
        proj = project_theta(lor)
        cls = classify_nonb_pair(proj, regime=reg)
        rec = {
            "pair": [i, j], "regime": reg, "class": cls,
            "g2": round(float(r[g2_col]), 2), "p_emp": float(r["p_emp"]), "p_adj": float(r["p_adj"]),
            "cos_id": round(proj["cos_id"], 3), "cos_WC": round(proj["cos_WC"], 3),
            "cos_RY": round(proj["cos_RY_mirror"], 3), "c_RY": round(proj["c_RY"], 3),
            "lor": lor,
        }
        by_pair[(i, j)] = rec
        if rec["p_adj"] <= 0.01:
            k = f"{reg}:{cls}"
            cls_counts[k] = cls_counts.get(k, 0) + 1
            sig01.append({kk: vv for kk, vv in rec.items() if kk != "lor"})
    sig01.sort(key=lambda x: x["g2"], reverse=True)
    top_all = max(by_pair.values(), key=lambda x: x["g2"])
    rep = {
        "lambda_1": float(summary["lambda_1"]), "lambda_2": float(summary["lambda_2"]),
        "sig_005_o1": int(summary["sig_005_o1"]), "sig_005_o2": int(summary["sig_005_o2"]),
        "sig_001_o2": len(sig01), "sig_001_class_counts": cls_counts,
        "top_pair_overall": {kk: vv for kk, vv in top_all.items() if kk != "lor"},
        "top_sig_001": sig01[:20],
    }
    return rep, by_pair


def _replicate_in_longread(sr_by_pair: Dict[Tuple[int, int], dict], lr_by_pair: Dict[Tuple[int, int], dict], top_k: int = 50) -> dict:
    """Measure replication of top short-read FWER<0.01 pairs inside independent long-read NanoCircle."""
    sr_sig = [v for v in sr_by_pair.values() if v["p_adj"] <= 0.01]
    sr_sig.sort(key=lambda x: x["g2"], reverse=True)
    eval_set = sr_sig[:top_k] if sr_sig else sorted(sr_by_pair.values(), key=lambda x: x["g2"], reverse=True)[:top_k]
    n_eval = len(eval_set)
    # Exclude deterministic mismatch boundary pairs (15,47) and (16,48) from replication correlation
    eval_clean = [v for v in eval_set if tuple(v["pair"]) not in {(15, 47), (16, 48)}]
    cos_list, sr_flat, lr_flat = [], [], []
    n_pos_cos, n_lr_sig005 = 0, 0
    for v in eval_clean:
        p = tuple(v["pair"])
        if p not in lr_by_pair:
            continue
        lv = lr_by_pair[p]
        a = v["lor"].ravel(); a = a - a.mean()
        b = lv["lor"].ravel(); b = b - b.mean()
        na, nb = float(np.linalg.norm(a)), float(np.linalg.norm(b))
        c = float(np.dot(a, b) / (na * nb)) if (na > 0 and nb > 0) else 0.0
        cos_list.append(c)
        if c > 0:
            n_pos_cos += 1
        if lv["p_adj"] <= 0.05:
            n_lr_sig005 += 1
        sr_flat.extend(a.tolist())
        lr_flat.extend(b.tolist())
    r_val, p_val = stats.pearsonr(sr_flat, lr_flat) if len(sr_flat) >= 32 else (0.0, 1.0)
    return {
        "n_sr_fwer001": len(sr_sig),
        "n_evaluated_excl_boundary": len(eval_clean),
        "frac_positive_lor_cosine": round(n_pos_cos / max(1, len(cos_list)), 4),
        "median_lor_cosine": round(float(np.median(cos_list)), 4) if cos_list else 0.0,
        "n_replicated_lr_fwer005": n_lr_sig005,
        "pooled_lor16_pearson_r": round(float(r_val), 4),
        "pooled_lor16_pearson_p": float(p_val),
    }


def main() -> None:
    t0 = time.time()
    dev = json.loads((REPO_ROOT / "splits" / "dev_manifest.json").read_text())
    val = json.loads((REPO_ROOT / "splits" / "val_dev_manifest.json").read_text())
    vlt = json.loads((REPO_ROOT / "splits" / "vault_final_manifest.json").read_text())
    ecc = json.loads((REPO_ROOT / "splits" / "eccdna_manifest.json").read_text())
    dev_c, val_c, vlt_c = set(dev["chromosomes"]), set(val["chromosomes"]), set(vlt["chromosomes"])
    gse_meta = ecc["gse292750_shortread_circleseq_hg38"]
    vlt_samples = {x[0] for grp in gse_meta["VAULT_FINAL_samples"].values() for x in grp}

    print(f"Loading hg38 DEV chroms ONLY: {sorted(dev_c)}", flush=True)
    seqs = load_fasta_chroms(HG38_FA, chroms=dev_c)
    rmsk = RepeatMaskerIndex.from_ucsc_rmsk(HG38_RMSK, chroms=dev_c)
    print(f"Loaded hg38 + rmsk in {time.time()-t0:.1f}s", flush=True)

    pca_recs, pca_meta = _load_gse292750_group(gse_meta["DEV_samples"]["PCa"], seqs, rmsk, dev_c, val_c, vlt_c, vlt_samples)
    nc_recs, nc_meta = _load_gse292750_group(gse_meta["DEV_samples"]["NC_male"], seqs, rmsk, dev_c, val_c, vlt_c, vlt_samples)
    lr_recs, lr_meta = _load_nanocircle_dev(seqs, rmsk, dev_c, val_c, vlt_c)
    print("Loaded DEV masked dedup counts:", {"PCa": pca_meta["n_masked_dedup"], "NC_male": nc_meta["n_masked_dedup"], "NanoCircle_LR": lr_meta["n_masked_dedup"]}, flush=True)

    bg_pca = _sample_matched_bg(pca_recs, seqs, rmsk, seed=901, mult=1)
    bg_nc = _sample_matched_bg(nc_recs, seqs, rmsk, seed=902, mult=1)
    bg_lr = _sample_matched_bg(lr_recs, seqs, rmsk, seed=903, mult=2)

    offs = list(range(64))
    b_offs = [15, 16, 47, 48]

    s_pca, o2_pca = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in pca_recs]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in bg_pca],
        n_perm=1000, seed=9101, threads=8, offsets=offs, exclude_offsets=b_offs,
    )
    s_nc, o2_nc = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in nc_recs]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in bg_nc],
        n_perm=1000, seed=9102, threads=8, offsets=offs, exclude_offsets=b_offs,
    )
    s_dir, o2_dir = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in pca_recs]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in nc_recs],
        n_perm=1000, seed=9103, threads=8, offsets=offs, exclude_offsets=b_offs,
    )
    fact_rows = (
        [(r["seq64"], 1, 1, f"m{r['mh_bin']}") for r in pca_recs]
        + [(r["seq64"], 1, 0, f"m{r['mh_bin']}") for r in bg_pca]
        + [(r["seq64"], 0, 1, f"m{r['mh_bin']}") for r in nc_recs]
        + [(r["seq64"], 0, 0, f"m{r['mh_bin']}") for r in bg_nc]
    )
    s_dd, o2_dd = run_weft_factorial(fact_rows, n_perm=1000, seed=9104, threads=8, offsets=offs, exclude_offsets=b_offs)
    s_lr, o2_lr = run_weft_discrete(
        [(r["seq64"], 1, f"m{r['mh_bin']}_g{r['gc_q']}") for r in lr_recs]
        + [(r["seq64"], 0, f"m{r['mh_bin']}_g{r['gc_q']}") for r in bg_lr],
        n_perm=1000, seed=9105, threads=8, offsets=offs, exclude_offsets=b_offs,
    )

    rep_pca, map_pca = _summarize(s_pca, o2_pca, False)
    rep_nc, map_nc = _summarize(s_nc, o2_nc, False)
    rep_dir, map_dir = _summarize(s_dir, o2_dir, False)
    rep_dd, map_dd = _summarize(s_dd, o2_dd, True)
    rep_lr, map_lr = _summarize(s_lr, o2_lr, False)

    repl_pca_lr = _replicate_in_longread(map_pca, map_lr, top_k=50)
    repl_nc_lr = _replicate_in_longread(map_nc, map_lr, top_k=50)
    repl_dd_lr = _replicate_in_longread(map_dd, map_lr, top_k=50)

    payload = {
        "weft_bin": FROZEN_WEFT_BIN,
        "dev_chroms": sorted(dev_c),
        "boundary_offsets_excluded": b_offs,
        "datasets": {"gse292750_pca_dev": pca_meta, "gse292750_nc_male_dev": nc_meta, "nanocircle_longread_dev": lr_meta},
        "shortread_pca_vs_bg": rep_pca,
        "shortread_nc_vs_bg": rep_nc,
        "shortread_pca_vs_nc_direct": rep_dir,
        "shortread_pca_vs_nc_factorial_dd": rep_dd,
        "longread_nanocircle_vs_bg": rep_lr,
        "longread_replication": {
            "pca_vs_bg_into_nanocircle": repl_pca_lr,
            "nc_vs_bg_into_nanocircle": repl_nc_lr,
            "pca_vs_nc_dd_into_nanocircle": repl_dd_lr,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = REPO_ROOT / "results" / "cp1_gate2b_eccdna.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n")

    print(f"\nWrote {out_path} in {time.time()-t0:.1f}s")
    for k, rep in [
        ("SR_PCa_vs_bg", rep_pca), ("SR_NC_vs_bg", rep_nc),
        ("SR_PCa_vs_NC_direct", rep_dir), ("SR_PCa_vs_NC_dd", rep_dd), ("LR_NanoCircle_vs_bg", rep_lr),
    ]:
        print(f"  [{k}] sig001={rep['sig_001_o2']} lam2={rep['lambda_2']:.3f} top={rep['top_pair_overall']} classes={rep['sig_001_class_counts']}")
    print("  Replication PCa->LR:", repl_pca_lr)
    print("  Replication NC->LR :", repl_nc_lr)
    print("  Replication dd->LR :", repl_dd_lr)


if __name__ == "__main__":
    main()
