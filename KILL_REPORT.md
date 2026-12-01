# Kill Report — `WEFT-Chimera` (`CP1` Stage-1 Fast-Kill Funnel)

- **Decision:** **KILLED & ARCHIVED AT `CP1`** *(O.J.R. decision on 2026-12-01 following Claude Fable Pass 4 audit at commit `7888654` / `docs/audit/AUDIT_LOG.md` L313–417; runner-up pivot `Intasome-WEFT` declined).*
- **Resources Protected:** **Zero** Stage-2 Rust forks written; frozen `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`) untouched; **`VAULT_FINAL` permanently sealed & untouched** (`splits/SHA256SUMS.txt` 5/5 OK; TCGA-PCAWG tarball never extracted; no even chromosomes or held-out samples ever loaded); zero paid AWS compute spent.

---

## 1. Exact Kill-Gate Outcome (`DEV` Split ONLY, Post-Audit Accounting)

All three `CP1` JSON artifacts (`results/cp1_gate1_s1endseq.json`, `results/cp1_gate2a_pcawg.json`, `results/cp1_gate2b_eccdna.json`) reproduced byte-for-byte in Claude Fable's Pass 4 audit. Incorporating Fable's Steers 19–24 without overstatement:

| Pre-Registered Gate (`docs/BLUEPRINT.md` §4) | What Actually Happened on `DEV` | Audited Verdict |
|---|---|---|
| **Gate 1 — S1-END-seq (`GSE204808`, `hg19`)**<br>*Recover `E_WC`-dominant cruciform & `E_mirror`-dominant H-DNA anti-diagonals (FWER `< 0.01`), `RNAfold` blind on mirror subset* | **Did not establish Non-B geometry (Fable Steer 19).** Contrasts saturated (`GM15850` no-`(TA)_n`: `2,016/2,016` pairs; `KM12` no-`(TA)_n`: `1,811/2,016`; `KM12_TA`: `1,381/2,016`), so anti-diagonal pairs had **no geometric enrichment** over off-anti-diagonal pairs (`1.00 vs 1.00`, `0.91 vs 0.90`, `0.59 vs 0.70`). Foreground windows overlapped RepeatMasker simple repeats `37–83%` vs `2.3%` in random GC-matched `hg19` — a 1-line distinct-3-mer score separated them with `AUROC = 0.71–0.97`. `WC_CRUCIFORM` was `6/1,381` (`0.4%`, not `E_WC`-dominant), Order-1 was significant (`10–49/64` sites, not zero-marginal), and the second non-MSI sample `GM15851` yielded only `24` calls (`0` anti-diagonal). | **FAILED GEOMETRY BAR** *(builder initially called PASS; overturned by Steer 19)* |
| **Gate 2A — PCAWG HRD vs. HRP `dd`**<br>*FWER `< 0.01` `trans-(L,R)` gapped `1–6 bp` interrupted MH or `cis` snap-back surviving RepeatMasker + MH-trim + `m`-strat* | **Did not pass a reduced test (`0` FWER `< 0.01` calls across all 3 arms & 13 contrasts; Fable Steer 22).** Arm 1 (`MAF DEL >= 32 bp`, `L=64`, `N = 630 vs 590`, 113 HRD donors): `min p_adj = 0.070`, `dd p = 0.67`. Arm 2 (`SV BEDPE noDRANGER`, `L=64`, `N = 426 vs 1,250`, 129 HRD donors; note overlap-MH shift rule was flawed per Steer 22): `min p_adj = 0.299`. Arm 3 (`MAF DEL >= 12 bp`, uncalibrated `L=24`, `N = 2,614 vs 3,137`, 139 HRD donors): `min p_adj = 0.308`. Sanity check: 1D MH length *did* shift cleanly in HRD vs HRP MAF arms (`2.10 vs 1.50` and `2.21 vs 1.53`). | **FAIL (Null on Reduced Test)** |
| **Gate 2B — Within-Study eccDNA `dd` + Long-Read Replication**<br>*CircleBase V2 Tumor vs Normal `dd` + `>= 50%` sign & `r > 0.70` in long-read CReSIL* | **Did not pass on substitute datasets (Fable Steers 20–21).** CircleBase V2 bulk downloads throttled `< 8 KB/s`, so CP1 substituted within-study `GSE292750` (`PCa` vs unrelated male `NC`, `N = 14,196 vs 7,500`, `hg38`) + `NanoCircle` sperm (`N = 1,358`). Within-study `PCa vs NC` `dd` yielded **`0` FWER `< 0.01` calls** (`p = 0.90`). The short-read vs-background arm (`31` PCa calls) lacked a unique-mappability filter, had `0/31` pairs reach `p <= 0.05` in Nanopore, and its `r = 0.286` (`24/31` sign over a `54%` baseline) is uninterpretable as biological replication (Steer 20). | **FAIL** |

**Why Option B (Rescoped Go) & Option A (Pivot to `Intasome-WEFT`) Were Both Rejected:**
- **Option B rejected:** Both apparent positives (`Gate 1` and `Gate 2B` vs-background) collapsed under Fable's Pass 4 audit (Steers 19–20).
- **Option A (`Intasome-WEFT`) declined:** Nothing from `weft-chimera`'s `CP0` transfers; starting a fresh `CP0 + CP1` for retroviral/transposase bending carries ~25–35% odds of clearing its own `>= 15%` non-adjacent `KL₂` bar against dinucleotide/`DNAshapeR` baselines, with a modest niche impact ceiling compared to other primary WEFT portfolio tracks.

---

## 2. Systemic Lessons to Feed Back to the Meta-Planner & Sibling WEFT Tracks

These six empirical failure modes from `weft-chimera` directly generalize across the remaining WEFT tracks:

1. **Stage Unique-Mappability (`umap k50 == 1.0`) AND Repeat-Matched Backgrounds in `CP0` — Never Defer to `CP1`:**
   - Random GC-matched genomic backgrounds create huge false positives on real assays: `S1-END-seq` peaks are `37–83%` simple repeats vs `2.3%` random `hg19`, and called eccDNA/SV junctions are uniquely mappable by construction while random genome coordinates are not. Any vs-background arm without both mappability filtering and repeat-matched controls will generate reproducible technical artifacts across independent datasets.
2. **Test a Trivial 1-Line Baseline Before Claiming Order-2 Signal:**
   - On `S1-END-seq`, a 1-line distinct-3-mer count achieved `AUROC = 0.71–0.97` because foreground windows were low-complexity repeats. Every track's `CP1` should include trivial local-complexity / dinucleotide / `k`-mer baselines alongside WEFT.
3. **Never Write Pass Gates That Saturated Contrasts Satisfy Automatically:**
   - Requiring "`>= 1` significant anti-diagonal pair" is vacuously true when `2,016/2,016` pairs are significant (`1.00` on anti-diagonal vs `1.00` off-anti-diagonal). Every geometric/structural claim (anti-diagonals, 10.3-bp phasing, cross-dyad symmetry) must pre-register an **on-structure vs. distance-matched off-structure enrichment contrast** AND require the claimed symmetry class to be dominant, not `0.4%` of calls.
4. **Compute Post-Filter `DEV` Sample Sizes & `MDE_80%` *Before* Launching `CP1`:**
   - Headline cohort numbers ("309k PCAWG SVs / 1.5M indels") shrank ~`100×` after double-disjoint `DEV` splitting (`32%` chroms × `65%` ICGC donors), subgrouping (`113–139` HRD donors), RepeatMasker masking (~55% removed), and donor dedup (`N = 426–2,614`). A blind 9-df whole-matrix scan (`2,016` pairs) has virtually no power for realistic `2–5%` biological effects at `N ~ 1–2k`. Sibling tracks targeting somatic cancer or rare-event cohorts should verify post-filter `DEV` `N` and minimum detectable effect during `CP0` before investing in `CP1`.
5. **When Within-Study `dd` Is Null, Do Not Rescue With vs-Background:**
   - If the artifact-canceling within-study `dd` contrast returns `0` calls, vs-genome-background hits cannot justify advancing — shared mappability/composition biases can produce apparent sign concordance across platforms even when `0` pairs individually replicate.
6. **Commit Every Single Generator & Verification Script (`AGENTS.md` §2.6):**
   - Never quote ad-hoc terminal diagnostics (7×7 coordinate matrices, gapped-identity rates, or manifest hashes) in handoffs without a committed script that regenerates them (Fable Steer 23), put the split/vault guard as the *very first statement* in every parser loop (Steer 24), and never use greedy homology-maximizing coordinate shifts on blunt junctions (Steer 22).

---

## 3. Repository Archive State
- **Code & Artifacts:** Frozen at `7888654` (`CP0` cleared at `f7f1a1a`; `CP1` audited at `7888654`).
- **Open Audit Steers (Archived Unresolved Upon Kill):** Steers 19–24 in `docs/audit/AUDIT_LOG.md` & `AUDIT_STATE.md` remain explicitly marked `OPEN` (never self-closed or waived).
- **`VAULT_FINAL`:** Permanently sealed and untouched.
- **Process Outcome:** The Stage-1 zero-Rust fast-kill funnel + cross-model adversarial audit worked exactly as intended — killing a tempting false-positive rescope in `< 48 hours` before any Stage-2 Rust engineering or AWS spend.
