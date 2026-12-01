"""Core Stage-1 thin Python utilities for WEFT-Chimera (zero Rust forks).

Provides:
  1. Streaming chromosome loader from .fa / .fa.gz (read-only shared references).
  2. RepeatMasker interval index (UCSC rmsk.txt.gz) with O(log N) overlap & class lookup.
  3. Exact outer-boundary microhomology (MH) canonicalizer for two-locus junctions,
     plus a `trim_mh=False` left-aligned toggle used for CP0 oracle-fail verification.
  4. Per-sample ±32 bp clonal breakpoint deduplication.
  5. Subprocess wrapper around the frozen WEFT v1.0.0 binary (read-only, <=12 threads).
"""

from __future__ import annotations

import gzip
import json
import os
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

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

        # All intervals with s_arr[idx] < end are candidates; scan backwards while max_end > start.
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
) -> Optional[CanonicalJunction]:
    """Canonicalize a two-locus junction [pos_l, pos_r) into a 64-bp chimeric loom L || R.

    Geometry (0-based reference coordinates, forward-forward deletion/eccDNA junction):
      - Equivalent shifted breakpoints [pos_l + k, pos_r + k) produce the identical
        junction sequence iff ref_L[s_L - 1] == ref_R[e_L - 1] (left shift) and
        ref_L[s_R] == ref_R[e_R] (right shift).
      - Exact contiguous microhomology length is m = s_R - s_L = e_R - e_L >= 0,
        with ref_L[s_L:s_R] == ref_R[e_L:e_R].
      - When `trim_mh=True` (PRIMARY CANONICAL MODE):
          L_win = ref_L[s_L - half_win : s_L] + ref_L[s_R : s_R + half_win]  (32 bp)
          R_win = ref_R[e_L - half_win : e_L] + ref_R[e_R : e_R + half_win]  (32 bp)
        Exact contiguous MH bases are excised completely; m_bin = min(m, 5) is emitted
        for mandatory stratification.
      - When `trim_mh=False` (UNTRIMMED LEFT-ALIGNED ORACLE-FAIL MODE):
          L_win = ref_L[s_L - half_win : s_L + half_win]  (32 bp)
          R_win = ref_R[e_L - half_win : e_L + half_win]  (32 bp)
        Retains the exact left-aligned MH tautology L[16..16+m] == R[16..16+m].

    Returns None if windows go out of bounds or contain any non-ACGT base.
    """
    len_l = len(seq_l_chr)
    len_r = len(seq_r_chr)

    s_l = pos_l
    e_l = pos_r
    shift_l = 0
    while (
        shift_l < max_mh
        and s_l > half_win
        and e_l > half_win
        and seq_l_chr[s_l - 1] == seq_r_chr[e_l - 1]
        and seq_l_chr[s_l - 1] in "ACGT"
    ):
        s_l -= 1
        e_l -= 1
        shift_l += 1

    s_r = pos_l
    e_r = pos_r
    shift_r = 0
    while (
        shift_r < max_mh
        and s_r + half_win < len_l
        and e_r + half_win < len_r
        and (not same_chrom or s_r < e_l)
        and seq_l_chr[s_r] == seq_r_chr[e_r]
        and seq_l_chr[s_r] in "ACGT"
    ):
        s_r += 1
        e_r += 1
        shift_r += 1

    mh_len = s_r - s_l
    if mh_len > max_mh:
        return None

    if trim_mh:
        if (
            s_l - half_win < 0
            or s_r + half_win > len_l
            or e_l - half_win < 0
            or e_r + half_win > len_r
        ):
            return None
        l_win = seq_l_chr[s_l - half_win : s_l] + seq_l_chr[s_r : s_r + half_win]
        r_win = seq_r_chr[e_l - half_win : e_l] + seq_r_chr[e_r : e_r + half_win]
    else:
        if (
            s_l - half_win < 0
            or s_l + half_win > len_l
            or e_l - half_win < 0
            or e_l + half_win > len_r
        ):
            return None
        l_win = seq_l_chr[s_l - half_win : s_l + half_win]
        r_win = seq_r_chr[e_l - half_win : e_l + half_win]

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
        gc_frac=gc_frac,
    )


def dedup_junctions(
    records: Sequence[Tuple[str, str, int, str, int]],
    radius: int = 32,
) -> List[int]:
    """Collapse clonal/recurrent breakpoints within ±radius bp per sample.

    Each element of `records` is (sample_id, chrom_l, pos_l, chrom_r, pos_r).
    Returns sorted indices of retained representative junctions.
    """
    order = sorted(range(len(records)), key=lambda i: records[i])
    kept: List[int] = []
    last_by_key: Dict[Tuple[str, str, str], List[Tuple[int, int]]] = {}
    for idx in order:
        sample, cl, pl, cr, pr = records[idx]
        key = (sample, cl, cr)
        prev = last_by_key.setdefault(key, [])
        dup = False
        # Because sorted by pos_l, scan backwards while pl - prev_pl <= radius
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

        with open(f"{out_prefix}.summary.json", "r", encoding="utf-8") as fh:
            summary = json.load(fh)

        order2_rows: List[dict] = []
        o2_path = Path(f"{out_prefix}.order2.tsv")
        if o2_path.exists():
            with open(o2_path, "r", encoding="utf-8") as fh:
                header = fh.readline().rstrip("\n").split("\t")
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    row = dict(zip(header, parts))
                    order2_rows.append(row)

        return summary, order2_rows
    finally:
        if tmp is not None:
            tmp.cleanup()
