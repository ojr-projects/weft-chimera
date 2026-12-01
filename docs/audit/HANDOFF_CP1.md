# Checkpoint `CP1` Audit Handoff — `WEFT-Chimera`

- **Code & Artifact Commit Hash:** `7888654` *(previous audited baseline: `f7f1a1a` Pass 3 — `CP0` CLEARED; `AUDIT_DEBT` reset at `a608dde`)*
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(mandatory `CP1` gate + `1,214` LOC of CP1 evaluation scripts + `3` real-data smoke artifacts since `f7f1a1a`)*
- **Stage-1 Engine:** Frozen `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only; **zero** Rust forks)
- **`VAULT_FINAL` Seal:** **STRICTLY UNTOUCHED** (`splits/SHA256SUMS.txt` 5/5 OK; TCGA tarball unopened; no even chroms or `VAULT_FINAL` samples ever loaded)

---

## 1. Honest Kill-Gate Verdict (`DEV` Split ONLY — `docs/BLUEPRINT.md` §4)

| Pre-Registered Gate | Exact Criterion | Measured `DEV` Result | Strict Verdict |
|---|---|---|---|
| **Gate 1 — S1-END-seq (`GSE204808`)** | Recover BOTH `WC_CRUCIFORM` anti-diagonals & non-`(TA)_n` `H-DNA` mirror anti-diagonals at FWER `< 0.01`, while `RNAfold (DNA_Mathews2004)` is blind/near-zero on H-DNA | `GM15850_DMSO` MSS no-`(TA)_n` (`N=2,474`): **`2,016` FWER `< 0.01` pairs** (`1,672` `HDNA_RY_TRACT`, `62` `IDENTITY`, `282` `OTHER`; **`235` + `6` anti-diagonals**), while `RNAfold` scores **below random (`AUROC = 0.2690`, `ΔMFE = +1.27 kcal/mol`, `p = 9.6e-9`)**. `KM12_noTA` (`N=1,422`): **`1,811` pairs** (`1,259` `HDNA_RY_TRACT`, `188` + `11` anti-diagonals; `RNAfold AUROC = 0.5716` from residual 4–5-unit `(TA)_n` in MSI). `KM12_TA` (`N=1,078`, `RNAfold AUROC = 0.9297`, `ΔMFE = -6.18`) & `KM12_MSI vs GM15850_MSS`: **`WC_CRUCIFORM` anti-diagonals = `2` (`6` total) & `1` (`76` total)** at FWER `< 0.01`. | **STRONG PASS** |
| **Gate 2A — PCAWG HRD vs. HRP `dd`** | FWER `< 0.01` `trans-(L,R)` gapped `1–6 bp` interrupted MH OR `cis` snap-back/non-B surviving RepeatMasker + MH-trim + `m`-strat | **`0` FWER `< 0.01` calls across ALL 3 arms & 13 contrasts** (`λ₂ = 0.972–1.083`). Arm 1 (`MAF DEL>=32`, `L=64`, `N=630 vs 590`): `min p_adj = 0.070`. Arm 2 (`SV BEDPE noDRANGER`, `L=64`, `N=426 vs 1,250`): `min p_adj = 0.299`. Arm 3 (`MAF DEL>=12` `ID6`-powered, `L=24`, `N=2,614 vs 3,137`): `min p_adj = 0.308` (top nominal ranks ARE gapped `trans-LR` `(8,20)` in `hrd_vs_bg` and `(7,19)` in `hrd_vs_hrp`, raw gapped id `0.291–0.307` vs `0.275–0.277`). | **FAIL (Honest Negative)** |
| **Gate 2B — Within-Study eccDNA `dd` + Long-Read Replication** | Within-study Tumor vs. Normal `dd` FWER `< 0.01` AND `>= 50%` of top short-read pairs replicate in sign & direction (`r > 0.70`) in independent long-read junctions | **Strict `dd` (`GSE292750` `PCa` vs. male `NC`, `N = 14,196 vs 7,500`, `hg38`, `split>=2`): `0` FWER `< 0.01` calls** (`λ₂ = 1.008`, `p_adj = 0.902`). **Pan-eccDNA vs. `hg38` bg** (`PCa vs bg`: **`31` FWER `< 0.01` pairs** [`cis-L:OTHER=11`, `cis-L:Z_DNA_ALT_RY=1`, `cis-R:OTHER=8`, `cis-R:Z_DNA_ALT_RY=4`, `trans-LR:TRANS_OTHER=4`, `trans-LR:TRANS_RY=2`, `trans-LR:DEPLETED_ID=1`]; `NC vs bg`: **`14` pairs** [`cis-L:OTHER=3`, `cis-R:OTHER=5`, `trans-LR:TRANS_OTHER=5`, `trans-LR:TRANS_ALT_RY=1`]): replicates in sign at **`77.4%` (`24/31`)** inside independent ONT Nanopore Sperm `NanoCircle` (`N = 1,358`), with **identical #1 pair `[45, 50]` (`Z_DNA_ALT_RY`, `cos_RY = -0.749` vs `-0.917`)**, pooled `lor_16` **`r = 0.2855` (`p = 9.37e-11`)** — below `r > 0.70`. | **FAIL STRICT `dd` & `r > 0.70` GATE** *(Partial positive on pan-eccDNA vs. bg)* |

**Decision Required from O.J.R. + Claude Fable (per `docs/BLUEPRINT.md` §4 line 93 — both strict Gate 2A & 2B failed on `DEV`):**
1. **Option A — Pre-Registered Pivot to Runner-Up (`Intasome-WEFT`):** Follow `BLUEPRINT.md` §4 literally (strict Gate 2 failed → pivot Stage 2 to HIV-1/MLV/SB100X mechano-epistasis), archiving Gate 1's Non-B Periodic Table win.
2. **Option B — Rescoped GO (`Non-B DNA Periodic Table + Pan-eccDNA Architecture`):** Drop the falsified Polθ HRD-vs-HRP `dd` & Tumor-vs-Normal eccDNA `dd` claims; advance only if O.J.R. + Fable authorize rescoping around Gate 1 (S1-END-seq) + pan-eccDNA junction structure (pending a deeper long-read CReSIL `PRJNA806866` replication check to test whether `r = 0.2855` is simply `10.5×` `N`-attenuation in `NanoCircle`).
3. **Option C — Clean Kill (`KILL_REPORT.md`):** Close `weft-chimera` honestly with a 1-page `KILL_REPORT.md`.

---

## 2. Changed vs. Untouched Files & Claims-to-Artifact Ledger (`7888654`)
- **Added (CP1):** `pilot/run_cp1_gate1_s1endseq.py` (`359` LOC) → `results/cp1_gate1_s1endseq.json`; `pilot/run_cp1_gate2a_pcawg.py` (`477` LOC) → `results/cp1_gate2a_pcawg.json`; `pilot/run_cp1_gate2b_eccdna.py` (`378` LOC) → `results/cp1_gate2b_eccdna.json`; `splits/eccdna_manifest.json` (`sha256: f64bf674...`, locked before reading coordinates).
- **Modified (CP1 Notes + State):** `pilot/test_cp0_controls.py` (Note 4 BEDPE `mh_len=0` guarantee), `pilot/run_cp0_null_oracle.py` (Note 5 docstring), `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, `AUDIT_STATE.md`, `ROADMAP.md`.
- **Untouched:** `pilot/chimera_utils.py`, `pilot/nonb_projector.py`, `pilot/build_cp0_splits.py`, `splits/{dev,val_dev,vault_final,gse204808_filelist}*`, `results/cp0_*`, `/home/oliver/code/WEFT` (frozen binary).

---

## 3. Direct Closure of All 6 Claude Fable `CP1` Notes (`AUDIT_LOG.md` L288–298)
1. **Structural-zero exclusion (Note 1):** Gate 2A `factorial` runs BOTH full unexcluded AND `--exclude-offsets` (`15,16,47,48` for `L=64`, dropping 246 pairs → 1,770 tested; `5,6,17,18` for `L=24`, dropping 86 pairs → 190 tested). Gate 2B applies `--exclude-offsets 15,16,47,48` across all `discrete` & `factorial` arms.
2. **Long-read / eccDNA sample lock (Note 2):** `splits/eccdna_manifest.json` SHA256-locked (`f64bf674...`) BEFORE downloading `GSE292750` or reading any `NanoCircle` coordinates (`GSE292750` hash-split by GSM into `DEV`/`VAL_DEV`/`VAULT_FINAL`; `NanoCircle` single cohort split strictly by chromosome). Note: `CircleBase V2` server throttled to `< 8 KB/s` on 98 MB gastric files, so Gate 2B used within-study `GSE292750` (NCBI GEO `hg38`, 37 Prostate Cancer vs. Normal Circle-seq BEDs) + `CircleBase V2` `NanoCircle.tsv.gz` (`17,042` ONT long-read junctions).
3. **Empirical coordinate-base verification (Note 3):**
   - `GSE204808` BigWigs: `pyBigWig` header verified `chr1 = 249,250,621` (**`hg19`**, not `hg38`).
   - PCAWG MAF `DEL`: `100%` exact `hg19` reference match (`3,154/3,154` `DEL >= 32`; `14,715/14,715` `DEL >= 12`) at `[Start_position - 1, End_position)`.
   - PCAWG SV BEDPE (`DEV` `chr1`): `SNOWMAN_BRASS` (`n=241`) uses overlap-MH coordinates (`L[s1-k:s1] == R[s2:s2+k]`, `>=3 bp` MH jumps `11×` to `17.0%`); `dRANGER`-merged calls (`n=1,170`) show `±2–3 bp` blur → Gate 2A Arm 2 filters to `noDRANGER` + exact overlap-MH adjustment for `DEL`.
   - `GSE292750` (`Circle-Map`, `hg38`, `split>=2`, `chr1` `n=3,125`): 7×7 match-rate matrix proves 0-based right-aligned `[start, end)` (`c1[end-1]==c1[start-1]=0.394`, `c1[end]==c1[start]=0.161` mismatch); `(pos_l=end, pos_r=start)` yields `mean_mh=0.688`. `NanoCircle` (`hg38` & `hg19`): `(end, start)` yields `mean_mh=0.732, ge3=0.068`.
4. **BEDPE `mh_len=0` test (Note 4):** Fixed in `pilot/test_cp0_controls.py` (`ref[p1-1:p1+1]='AA'`, `ref[p2-1:p2+1]='CC'`) and re-verified all 4 classes execute `mh_len == 0` product assertions.
5. **Attribution & docstring (Note 5):** `ROADMAP.md` now attributes `λ₂ ≈ 1.03` at `N=1,000/cell` to Claude Fable's Pass-2 12-rep diagnostic; `pilot/run_cp0_null_oracle.py` docstring matches single-contrast `D`.
6. **`TRANS_OTHER` reporting (Note 6):** Reported explicitly in all Gate 2A/2B JSON class counts and above.

---

## 4. Known Weaknesses & Honest Caveats
- **Gate 1 (`KM12` `(TA)_n` AT-only subspace):** Pure `(TA)_n` repeats occupy only `{AT, TA}` (zero `{CG, GC}`), so many odd-distance anti-diagonal pairs score `cos_WC ≈ 0.68–0.74` (`OTHER` under `min_cos=0.75`); we kept the CP0 classifier strictly unchanged and still recovered `WC_CRUCIFORM` anti-diagonals in `KM12_TA` (`2`) and `KM12_MSI vs GM15850_MSS` (`1`, `76` total). `KM12_noTA` retains residual 4–5-unit `(TA)_n` (`RNAfold AUROC = 0.5716`), whereas MSS `GM15850_DMSO` (`AUROC = 0.2690`) cleanly proves `RNAfold` blindness on H-DNA.
- **Gate 2A Power Ceiling:** On `DEV` chroms alone (`32.2%` of genome, `65%` of ICGC donors), RepeatMasker masking leaves `N = 2,614` HRD `DEL >= 12 bp`. A `+2–3%` gapped-identity effect (`0.291–0.307` vs `0.275–0.277`) cannot clear 9-df full-matrix FWER `< 0.01` at `N = 2.6k` (would need ~`10×` larger `N` or a targeted 1-df identity test — neither is in the pre-registered Stage-1 gate).
- **Gate 2B `NanoCircle` Sample Size & Tissue:** Only `1,358` RepeatMasker-masked `DEV` Nanopore Sperm eccDNAs were available (10.5× smaller than `PCa = 14,196` urine), attenuating `lor_16` Pearson `r` to `0.2855` despite `77.4%` sign match (`p = 9.37e-11`) and identical #1 pair `[45, 50]`. Also `GSE292750` `PCa_11` (`10.9 MB`) was omitted due to a stalled stream (`8/10` DEV `PCa` + `3/4` DEV male `NC` files loaded).

---

## 5. Copy-Paste Prompt for Claude Fable (CP1 Audit)
```text
Read AGENTS.md, AUDIT_STATE.md, ROADMAP.md, and docs/audit/HANDOFF_CP1.md at commit 7888654 (plus handoff commit) in /home/oliver/code/weft-chimera.
Audit CP1 strictly read-only on DEV split: verify VAULT_FINAL remained sealed, check all 6 CP0-Pass-3 notes (coordinate bases, --exclude-offsets, eccdna_manifest.json lock, BEDPE test, attribution, TRANS_OTHER), and reproduce/spot-check results/cp1_gate1_s1endseq.json, results/cp1_gate2a_pcawg.json, and results/cp1_gate2b_eccdna.json.
Scrutinize the honest Kill-Gate verdict: Gate 1 (S1-END-seq) STRONG PASS, Gate 2A (PCAWG HRD vs HRP) FAIL, Gate 2B (eccDNA Tumor vs Normal dd + Nanopore replication) FAIL strict dd & r>0.70 gate (with 77.4% sign match, p=9.4e-11, identical #1 pair [45,50] on pan-eccDNA vs bg).
Append your CP1 audit pass (with [BLOCKING]/[WORDING] tags and explicit Go / Rescope / Pivot-to-Intasome-WEFT / Kill recommendation) to docs/audit/AUDIT_LOG.md without mutating code or VAULT_FINAL.
```
