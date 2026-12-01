"""Core Stage-1 thin Python utilities for WEFT-Chimera (zero Rust forks).

Provides:
  1. Streaming chromosome loader from .fa / .fa.gz (read-only shared references).
  2. RepeatMasker interval index (UCSC rmsk.txt.gz) with O(log N) overlap, strand & repStart lookup.
  3. Exact, shift-invariant outer-boundary microhomology (MH) canonicalizer supporting ALL 4
     breakend strand orientations (++, +-, -+, --), exact rejection of MH > max_mh (Steer 2),
     exact shift-invariance at all spans including MH >= span (Steer 3), and disjoint-anchor
     enforcement for two-locus L || R chimeric looms.
  4. Programmatic 3-way split & VAULT_FINAL seal guard (`assign_junction_split`, Steer 6).
  5. Per-donor ±32 bp clonal breakpoint deduplication (`dedup_junctions`, Steer 5).
  6. Subprocess wrappers around frozen WEFT v1.0.0 `discrete` and `factorial` modes (<=12 threads).
"""

from __future__ import annotations

import gzip
import json
import os
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np

FROZEN_WEFT_BIN = "/home/oliver/code/WEFT/rust/target/release/weft"
SHARED_DATA_DIR = Path("/home/oliver/data/weft_shared")

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def load_fasta_chroms(
    fasta_path: str | Path,
    chroms: Optional[Iterable[str]] = None,
) -> Dict[str, str]:
    """Load selected chromosomes (uppercase ASCII) from a FASTA or FASTA.gz file."""
    wanted = set(chroms) if chroms is not None else None
    seqs: Dict[str, List[str]] = {}
    cur: Optional[str] = None
    keep = False

    opener = gzip.open if str(fasta_path).endswith(".gz") else open
    with opener(fasta_path, "rt", encoding="ascii") as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                name = line[1:].strip().split()[0]
                if wanted is None or name in wanted:
                    cur = name
                    keep = True
                    seqs[cur] = []
                else:
                    cur = None
                    keep = False
            elif keep and cur is not None:
                seqs[cur].append(line.strip().upper())

    return {k: "".join(v) for k, v in seqs.items()}


class RepeatMaskerIndex:
    """Fast interval lookup index over UCSC rmsk.txt.gz (0-based half-open intervals)."""

    def __init__(
        self,
        starts: Dict[str, np.ndarray],
        ends: Dict[str, np.ndarray],
        max_ends: Dict[str, np.ndarray],
        classes: Dict[str, List[str]],
        families: Dict[str, List[str]],
        strands: Dict[str, List[str]],
        rep_starts: Dict[str, np.ndarray],
    ) -> None:
        self.starts = starts
        self.ends = ends
        self.max_ends = max_ends
        self.classes = classes
        self.families = families
        self.strands = strands
        self.rep_starts = rep_starts

    @classmethod
    def from_ucsc_rmsk(
        cls,
        rmsk_path: str | Path,
        chroms: Optional[Iterable[str]] = None,
    ) -> "RepeatMaskerIndex":
        """Load UCSC rmsk.txt.gz (cols: 5=genoName, 6=genoStart, 7=genoEnd, 9=strand, 11=repClass, 12=repFamily, 13=repStart)."""
        wanted = set(chroms) if chroms is not None else None
        raw: Dict[str, List[Tuple[int, int, str, str, str, int]]] = {}
        opener = gzip.open if str(rmsk_path).endswith(".gz") else open
        with opener(rmsk_path, "rt", encoding="ascii") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 14:
                    continue
                chrom = parts[5]
                if wanted is not None and chrom not in wanted:
                    continue
                s = int(parts[6])
                e = int(parts[7])
                strand = parts[9]
                rclass = parts[11]
                rfam = parts[12]
                rstart = int(parts[13])
                raw.setdefault(chrom, []).append((s, e, rclass, rfam, strand, rstart))

        starts: Dict[str, np.ndarray] = {}
        ends: Dict[str, np.ndarray] = {}
        max_ends: Dict[str, np.ndarray] = {}
        classes: Dict[str, List[str]] = {}
        families: Dict[str, List[str]] = {}
        strands: Dict[str, List[str]] = {}
        rep_starts: Dict[str, np.ndarray] = {}

        for chrom, items in raw.items():
            items.sort(key=lambda x: (x[0], x[1]))
            s_arr = np.fromiter((x[0] for x in items), dtype=np.int64, count=len(items))
            e_arr = np.fromiter((x[1] for x in items), dtype=np.int64, count=len(items))
            starts[chrom] = s_arr
            ends[chrom] = e_arr
            max_ends[chrom] = np.maximum.accumulate(e_arr)
            classes[chrom] = [x[2] for x in items]
            families[chrom] = [x[3] for x in items]
            strands[chrom] = [x[4] for x in items]
            rep_starts[chrom] = np.fromiter((x[5] for x in items), dtype=np.int64, count=len(items))

        return cls(starts, ends, max_ends, classes, families, strands, rep_starts)

    def query_interval(self, chrom: str, start: int, end: int) -> Tuple[bool, str, str]:
        """Return (overlaps_any, repClass, repFamily) for 0-based half-open [start, end)."""
        s_arr = self.starts.get(chrom)
        if s_arr is None or len(s_arr) == 0:
            return (False, "NONE", "NONE")
        e_arr = self.ends[chrom]
        m_arr = self.max_ends[chrom]

        hi = int(np.searchsorted(s_arr, end, side="left")) - 1
        while hi >= 0 and m_arr[hi] > start:
            if e_arr[hi] > start:
                return (True, self.classes[chrom][hi], self.families[chrom][hi])
            hi -= 1
        return (False, "NONE", "NONE")

    def get_family_intervals(
        self,
        chrom: str,
        family: str,
        strand: Optional[str] = None,
        max_rep_start: Optional[int] = None,
    ) -> List[Tuple[int, int]]:
        """Return all (start, end) intervals on chrom matching exact repFamily (and optional strand/repStart)."""
        s_arr = self.starts.get(chrom)
        if s_arr is None:
            return []
        e_arr = self.ends[chrom]
        fams = self.families[chrom]
        st_arr = self.strands[chrom]
        rs_arr = self.rep_starts[chrom]
        out: List[Tuple[int, int]] = []
        for i, f in enumerate(fams):
            if f != family:
                continue
            if strand is not None and st_arr[i] != strand:
                continue
            if max_rep_start is not None and int(rs_arr[i]) > max_rep_start:
                continue
            out.append((int(s_arr[i]), int(e_arr[i])))
        return out


@dataclass(frozen=True)
class CanonicalJunction:
    seq64: str
    mh_len: int
    mh_bin: int
    s_left: int
    s_right: int
    e_left: int
    e_right: int
    l_env_lo: int
    l_env_hi: int
    r_env_lo: int
    r_env_hi: int
    gc_frac: float


def canonicalize_breakpoint_pair(
    seq_l_chr: str,
    pos_l: int,
    seq_r_chr: str,
    pos_r: int,
    half_win: int = 16,
    max_mh: int = 50,
    trim_mh: bool = True,
    same_chrom: bool = True,
    strand_l: str = "+",
    strand_r: str = "+",
    require_disjoint_anchors: bool = True,
) -> Optional[CanonicalJunction]:
    """Shift-invariant outer-boundary MH canonicalizer for ALL 4 breakend orientations.

    Geometry (0-based reference coordinates):
      - `strand_l` is the strand entering the break on L ('+' = left-to-right into pos_l,
        '-' = right-to-left revcomp into pos_l).
      - `strand_r` is the strand exiting the break on R ('+' = left-to-right out of pos_r,
        '-' = right-to-left revcomp out of pos_r).
      - Local oriented buffers L_buf and R_buf place the caller's breakend at index `c = R`.
      - Shifting left by k_l steps and right by k_r steps explores the FULL unrestricted
        equivalence class (up to max_mh + 1 per direction) without clamping `s_r < e_l`:
          * Steer 2 fix: rejects (returns None) whenever `k_l + k_r > max_mh` (including
            when either direction hits the `max_mh + 1` sentinel before a mismatch).
          * Steer 3 fix: guarantees exact shift-invariance across ALL spans >= 1 bp
            (even when true MH >= deletion span). When `require_disjoint_anchors=True`
            (mandatory for two-locus L || R chimeric looms), rejects any same-chromosome
            junction whose canonical L and R genomic envelopes overlap (`l_env_hi > r_env_lo`
            and `r_env_hi > l_env_lo`).
      - `trim_mh=True`: excises the exact contiguous MH tract; returns L_up||L_dn||R_up||R_dn.
      - `trim_mh=False` (oracle-fail toggle): returns left-aligned L_buf[c-k_l-16:c-k_l+16] || R_buf[...].

    Returns None if out of bounds, mh_len > max_mh, anchors overlap (when required), or non-ACGT.
    """
    if strand_l not in ("+", "-") or strand_r not in ("+", "-"):
        raise ValueError(f"Invalid strands: {strand_l}, {strand_r}")

    rad = max_mh + half_win + 2
    if (
        pos_l - rad < 0
        or pos_l + rad > len(seq_l_chr)
        or pos_r - rad < 0
        or pos_r + rad > len(seq_r_chr)
    ):
        return None

    l_raw = seq_l_chr[pos_l - rad : pos_l + rad]
    r_raw = seq_r_chr[pos_r - rad : pos_r + rad]
    l_buf = l_raw if strand_l == "+" else revcomp(l_raw)
    r_buf = r_raw if strand_r == "+" else revcomp(r_raw)

    c = rad
    limit = max_mh + 1

    k_l = 0
    while k_l < limit and l_buf[c - k_l - 1] == r_buf[c - k_l - 1] and l_buf[c - k_l - 1] in "ACGT":
        k_l += 1

    k_r = 0
    while k_r < limit and l_buf[c + k_r] == r_buf[c + k_r] and l_buf[c + k_r] in "ACGT":
        k_r += 1

    mh_len = k_l + k_r
    # Steer 2 fix: if total contiguous MH exceeds max_mh (or hit sentinel), reject shift-invariantly
    if mh_len > max_mh:
        return None

    # Exact genomic envelopes on reference (for RepeatMasker queries & disjoint-anchor check)
    if strand_l == "+":
        s_l = pos_l - k_l
        s_r = pos_l + k_r
        l_env_lo = s_l - half_win
        l_env_hi = s_r + half_win
    else:
        s_l = pos_l - k_r
        s_r = pos_l + k_l
        l_env_lo = s_l - half_win
        l_env_hi = s_r + half_win

    if strand_r == "+":
        e_l = pos_r - k_l
        e_r = pos_r + k_r
        r_env_lo = e_l - half_win
        r_env_hi = e_r + half_win
    else:
        e_l = pos_r - k_r
        e_r = pos_r + k_l
        r_env_lo = e_l - half_win
        r_env_hi = e_r + half_win

    # Steer 3 fix: for two-locus L || R chimeric looms, enforce strictly disjoint genomic anchors
    if same_chrom and require_disjoint_anchors:
        if not (l_env_hi <= r_env_lo or r_env_hi <= l_env_lo):
            return None

    if trim_mh:
        l_win = l_buf[c - k_l - half_win : c - k_l] + l_buf[c + k_r : c + k_r + half_win]
        r_win = r_buf[c - k_l - half_win : c - k_l] + r_buf[c + k_r : c + k_r + half_win]
    else:
        # Left-aligned in oriented breakend coordinates (retains exact MH at L[16..16+m] == R[16..16+m])
        l_win = l_buf[c - k_l - half_win : c - k_l + half_win]
        r_win = r_buf[c - k_l - half_win : c - k_l + half_win]

    seq64 = l_win + r_win
    if len(seq64) != 4 * half_win:
        return None
    if any(ch not in "ACGT" for ch in seq64):
        return None

    gc_frac = (seq64.count("G") + seq64.count("C")) / float(len(seq64))
    return CanonicalJunction(
        seq64=seq64,
        mh_len=mh_len,
        mh_bin=min(mh_len, 5),
        s_left=s_l,
        s_right=s_r,
        e_left=e_l,
        e_right=e_r,
        l_env_lo=l_env_lo,
        l_env_hi=l_env_hi,
        r_env_lo=r_env_lo,
        r_env_hi=r_env_hi,
        gc_frac=gc_frac,
    )


def map_bedpe_to_oriented_pair(
    chrom1: str,
    pos1: int,
    bedpe_strand1: str,
    chrom2: str,
    pos2: int,
    bedpe_strand2: str,
) -> Tuple[str, int, str, str, int, str]:
    """Map a PCAWG/standard BEDPE breakend pair to canonical (c_l, p_l, strand_l, c_r, p_r, strand_r).

    PCAWG BEDPE convention:
      - `bedpe_strand == '+'`: retained sequence is upstream (left) of `pos`.
      - `bedpe_strand == '-'`: retained sequence is downstream (right) of `pos`.
      - DEL = (+, -), DUP = (-, +), h2hINV = (+, +), t2tINV = (-, -).

    Canonical end-ordering (Steer 18 fix):
      1. First order the two breakends lexicographically by (chrom, pos, bedpe_strand) so
         swapping end 1 and end 2 in the input ALWAYS yields the identical 64-mer output.
      2. For tandem duplications `(-, +)`, place the downstream '+' breakend as L (entering
         on '+') and the upstream '-' breakend as R (exiting on '+'), producing the natural
         forward-strand head-to-tail junction `ref[:p2] + ref[p1:]`.
      3. For all other orientations `(+, -)`, `(+, +)`, `(-, -)`, map:
           strand_l = s1,  strand_r = ('-' if s2 == '+' else '+').
    """
    if bedpe_strand1 not in ("+", "-") or bedpe_strand2 not in ("+", "-"):
        raise ValueError(f"Invalid BEDPE strands: {bedpe_strand1}, {bedpe_strand2}")

    e1 = (chrom1, int(pos1), bedpe_strand1)
    e2 = (chrom2, int(pos2), bedpe_strand2)
    if e2 < e1:
        e1, e2 = e2, e1

    c1, p1, s1 = e1
    c2, p2, s2 = e2

    if s1 == "-" and s2 == "+":
        # Tandem duplication: forward-strand head-to-tail join ref[:p2] -> ref[p1:]
        return (c2, p2, "+", c1, p1, "+")

    strand_l = s1
    strand_r = "-" if s2 == "+" else "+"
    return (c1, p1, strand_l, c2, p2, strand_r)


VALID_DATASETS = frozenset({
    "pcawg_sv",
    "pcawg_indel",
    "s1_end_seq",
    "circlebase_human",
    "circlebase_mouse",
    "cresil_human",
})
DONOR_GATED_DATASETS = frozenset({"pcawg_sv", "pcawg_indel"})


def assign_junction_split(
    dataset: str,
    chrom_l: str,
    chrom_r: str,
    dev_chroms: Set[str],
    val_dev_chroms: Set[str],
    vault_chroms: Set[str],
    donor_id: Optional[str] = None,
    dev_donors: Optional[Set[str]] = None,
    val_dev_donors: Optional[Set[str]] = None,
    vault_donors: Optional[Set[str]] = None,
    sample_id: Optional[str] = None,
    vault_samples: Optional[Set[str]] = None,
) -> str:
    """Enforce Steers 6 & 16 split & VAULT_FINAL seal rules deterministically.

    `dataset` is MANDATORY and must be in VALID_DATASETS:
      - 'circlebase_mouse': 100% VAULT_FINAL regardless of chromosome (Steer 16 fix).
      - 'pcawg_sv' / 'pcawg_indel': `donor_id` AND all 3 donor sets are MANDATORY
        (raises ValueError if omitted — a TCGA junction without donor_id can NEVER
        silently return 'DEV'!).
      - 's1_end_seq' / 'circlebase_human' / 'cresil_human': chromosome-gated, plus
        optional `sample_id in vault_samples` seals held-out long-read cohorts.

    Returns one of: 'DEV', 'VAL_DEV', 'VAULT_FINAL', 'SEALED', 'EXCLUDED'.
    """
    if dataset not in VALID_DATASETS:
        raise ValueError(f"Unknown dataset '{dataset}'; expected one of {sorted(VALID_DATASETS)}")

    # 100% of Mouse CircleBase V2 is strictly sealed in VAULT_FINAL (SPLIT_PROTOCOL.md)
    if dataset == "circlebase_mouse":
        return "VAULT_FINAL"

    if dataset in DONOR_GATED_DATASETS:
        if not donor_id:
            raise ValueError(f"donor_id is mandatory for donor-gated dataset '{dataset}'")
        if dev_donors is None or val_dev_donors is None or vault_donors is None:
            raise ValueError(f"dev_donors, val_dev_donors, and vault_donors are mandatory for '{dataset}'")

    c_l = chrom_l if chrom_l.startswith("chr") else f"chr{chrom_l}"
    c_r = chrom_r if chrom_r.startswith("chr") else f"chr{chrom_r}"

    touches_vault_chrom = (c_l in vault_chroms) or (c_r in vault_chroms)
    is_vault_donor = (donor_id is not None) and (vault_donors is not None) and (donor_id in vault_donors)
    is_vault_sample = (sample_id is not None) and (vault_samples is not None) and (sample_id in vault_samples)

    if touches_vault_chrom or is_vault_donor or is_vault_sample:
        both_vault_chrom = (c_l in vault_chroms) and (c_r in vault_chroms)
        if dataset in DONOR_GATED_DATASETS:
            if both_vault_chrom and is_vault_donor:
                return "VAULT_FINAL"
            return "SEALED"
        if both_vault_chrom or is_vault_sample:
            return "VAULT_FINAL" if both_vault_chrom else "SEALED"
        return "SEALED"

    # Both anchors must lie in the SAME open autosomal split (excludes chrX/Y/M and cross-split)
    if (c_l in dev_chroms) and (c_r in dev_chroms):
        if dataset in DONOR_GATED_DATASETS:
            return "DEV" if donor_id in dev_donors else "EXCLUDED"
        return "DEV"

    if (c_l in val_dev_chroms) and (c_r in val_dev_chroms):
        if dataset in DONOR_GATED_DATASETS:
            return "VAL_DEV" if donor_id in val_dev_donors else "EXCLUDED"
        return "VAL_DEV"

    return "EXCLUDED"


def dedup_junctions(
    records: Sequence[Tuple[str, str, int, str, int]],
    radius: int = 32,
) -> List[int]:
    """Collapse clonal/recurrent breakpoints within ±radius bp per donor.

    Each element of `records` is (donor_id, chrom_l, pos_l, chrom_r, pos_r).
    Keying on `donor_id` (Steer 5 fix) collapses clonal SVs shared across multiple
    aliquots of the same donor. Returns sorted indices of retained representatives.
    """
    order = sorted(range(len(records)), key=lambda i: records[i])
    kept: List[int] = []
    last_by_key: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = {}
    for idx in order:
        donor_id, cl, pl, cr, pr = records[idx]
        key = (donor_id, cl, cr)
        prev = last_by_key.setdefault(key, [])
        dup = False
        for prev_pl, prev_pr in reversed(prev):
            if pl - prev_pl > radius:
                break
            if abs(pr - prev_pr) <= radius:
                dup = True
                break
        if not dup:
            prev.append((pl, pr))
            kept.append(idx)
    kept.sort()
    return kept


def _parse_weft_outputs(out_prefix: Path) -> Tuple[dict, List[dict]]:
    with open(f"{out_prefix}.summary.json", "r", encoding="utf-8") as fh:
        summary = json.load(fh)
    order2_rows: List[dict] = []
    o2_path = Path(f"{out_prefix}.order2.tsv")
    if o2_path.exists():
        with open(o2_path, "r", encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                order2_rows.append(dict(zip(header, parts)))
    return summary, order2_rows


def run_weft_discrete(
    rows: Sequence[Tuple[str, int, str]] | Sequence[Tuple[str, int]],
    n_perm: int = 500,
    seed: int = 271828,
    threads: int = 8,
    max_order: int = 2,
    offsets: Optional[Sequence[int]] = None,
    exclude_offsets: Optional[Sequence[int]] = None,
    weft_bin: str = FROZEN_WEFT_BIN,
    work_dir: Optional[Path] = None,
) -> Tuple[dict, List[dict]]:
    """Run frozen WEFT v1.0.0 `discrete` mode via TSV temp files and return (summary, order2_rows)."""
    if threads > 12:
        raise ValueError(f"Local ceiling violated: threads={threads} > 12")

    managed = work_dir is None
    tmp = tempfile.TemporaryDirectory(prefix="weft_chimera_") if managed else None
    base = Path(tmp.name) if managed else Path(work_dir)
    base.mkdir(parents=True, exist_ok=True)
    try:
        in_tsv = base / "input.tsv"
        out_prefix = base / "out"
        with open(in_tsv, "w", encoding="ascii") as fh:
            for r in rows:
                if len(r) == 3:
                    fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\n")
                else:
                    fh.write(f"{r[0]}\t{r[1]}\n")

        cmd = [
            weft_bin,
            "discrete",
            "--input",
            str(in_tsv),
            "--output-prefix",
            str(out_prefix),
            "--max-order",
            str(max_order),
            "--n-perm",
            str(n_perm),
            "--seed",
            str(seed),
            "--threads",
            str(threads),
            "--quiet",
        ]
        if offsets is not None:
            cmd.extend(["--offsets", ",".join(str(x) for x in offsets)])
        if exclude_offsets is not None and len(exclude_offsets) > 0:
            cmd.extend(["--exclude-offsets", ",".join(str(x) for x in exclude_offsets)])

        env = os.environ.copy()
        env["RAYON_NUM_THREADS"] = str(threads)
        subprocess.run(cmd, check=True, env=env)
        return _parse_weft_outputs(out_prefix)
    finally:
        if tmp is not None:
            tmp.cleanup()


def run_weft_factorial(
    rows: Sequence[Tuple[str, int, int, str]] | Sequence[Tuple[str, int, int]],
    n_perm: int = 500,
    seed: int = 271828,
    threads: int = 8,
    max_order: int = 2,
    offsets: Optional[Sequence[int]] = None,
    exclude_offsets: Optional[Sequence[int]] = None,
    weft_bin: str = FROZEN_WEFT_BIN,
    work_dir: Optional[Path] = None,
) -> Tuple[dict, List[dict]]:
    """Run frozen WEFT v1.0.0 `factorial` (2x2x4^k dd IPF) mode (input: seq, cond, group, [stratum])."""
    if threads > 12:
        raise ValueError(f"Local ceiling violated: threads={threads} > 12")

    managed = work_dir is None
    tmp = tempfile.TemporaryDirectory(prefix="weft_chimera_dd_") if managed else None
    base = Path(tmp.name) if managed else Path(work_dir)
    base.mkdir(parents=True, exist_ok=True)
    try:
        in_tsv = base / "input.tsv"
        out_prefix = base / "out"
        with open(in_tsv, "w", encoding="ascii") as fh:
            for r in rows:
                if len(r) == 4:
                    fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")
                else:
                    fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\n")

        cmd = [
            weft_bin,
            "factorial",
            "--input",
            str(in_tsv),
            "--output-prefix",
            str(out_prefix),
            "--max-order",
            str(max_order),
            "--n-perm",
            str(n_perm),
            "--seed",
            str(seed),
            "--threads",
            str(threads),
            "--quiet",
        ]
        if offsets is not None:
            cmd.extend(["--offsets", ",".join(str(x) for x in offsets)])
        if exclude_offsets is not None and len(exclude_offsets) > 0:
            cmd.extend(["--exclude-offsets", ",".join(str(x) for x in exclude_offsets)])

        env = os.environ.copy()
        env["RAYON_NUM_THREADS"] = str(threads)
        subprocess.run(cmd, check=True, env=env)
        return _parse_weft_outputs(out_prefix)
    finally:
        if tmp is not None:
            tmp.cleanup()
