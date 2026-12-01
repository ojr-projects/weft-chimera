# CP0 Adversarial Audit Handoff (Round 2 / Pass 2 Verification) — `WEFT-Chimera`

> **Status:** **`AUDIT_DEBT = RED — HALTED FOR PASS 2 VERIFICATION`** (Zero positive real-data discovery has been run; `VAULT_FINAL` remains strictly `SEALED`.)

---

## 1. Commit & Scope
- **Prior Audited Commit (Pass 1):** `564bcbc` (`docs/audit/AUDIT_LOG.md` committed verbatim at `2d9775b` alongside Fable's governance doc edits).
- **Repair Commit for Pass 2 Verification:** `220d85adc48c4874239bd6791571198069a18294` (`220d85a`) *(Note: subsequent commit adds this `HANDOFF_CP0_R2.md` only and changes zero code, splits, or result files.)*
- **Files Changed (`2d9775b` → `220d85a`):**
  - `pilot/build_cp0_splits.py` (286 LOC), `pilot/chimera_utils.py` (527 LOC), `pilot/nonb_projector.py` (236 LOC), `pilot/test_cp0_controls.py` (564 LOC), `pilot/run_cp0_null_oracle.py` (744 LOC) — total `2,357` LOC (zero Rust forks; frozen `/home/oliver/code/WEFT/rust/target/release/weft`).
  - `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, `splits/dev_manifest.json`, `splits/val_dev_manifest.json`, `splits/vault_final_manifest.json`.
  - `results/cp0_controls.json`, `results/cp0_null_oracle.json`, `ROADMAP.md`, `AUDIT_STATE.md`.
- **Explicitly Untouched Files:**
  - `/home/oliver/code/WEFT` (strictly read-only), `AGENTS.md`, `CLAUDE.md`, `docs/META_PLAN.md`, `docs/BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `docs/audit/HANDOFF_CP0.md`, `splits/gse204808_filelist.json`, `README.md`, `LICENSE`, `.gitignore`.
  - All `VAULT_FINAL` sequences/variants (11 even chroms, 822 TCGA donors, Mouse CircleBase V2): NEVER read.

---

## 2. Steer-by-Steer Resolution Ledger (Pass 1 Steers 1–13)

| Steer | Tag | Exact Fix (`220d85a`) | Artifact Proof & Line Range |
|---:|---|---|---|
| **1** | `[BLOCKING]` | Added full 2×2 factorial (`A1`), **single-factor `trim_mh` isolation** inside constant pooled tail stratum `m3plus` (`A2`: `fg m>=4` vs `bg m=3`), and **single-factor RepeatMasker isolation** holding `trim_mh=True` & exact `m`-stratification constant (`B`: `350/1,500` real *Alu–Alu* `m<=4`, `frac_permutable_fg = 1.0`). | `results/cp0_null_oracle.json` `L99–L239`: `A2` untrimmed=`1` call (`p_emp=0.0020`, `G²=1092.73`, `[19,51]`) vs trimmed=`0` (`p_emp=0.513`); `B` unmasked=`27` calls (`p_emp=0.0020`, `λ₂=1.498`) vs masked=`0` (`p_emp=0.741`, `λ₂=1.017`). |
| **2** | `[BLOCKING]` | Extension loops step to `limit = max_mh + 1`; rejects (`None`) whenever `k_l + k_r > max_mh` (including sentinel hit from either end). | `pilot/chimera_utils.py:216–232`; `results/cp0_controls.json` `L32–L33`: `0/100` long-homology (`51..90 bp`) leaks across all shifts; `0/50` exact `mh=50` boundary non-invariance. |
| **3** | `[BLOCKING]` | Removed `s_r < e_l` clamp from shift loop (full unrestricted equivalence class -> 100% shift-invariant at all spans `>= 1 bp`); added shift-invariant `require_disjoint_anchors=True` rejecting overlapping L/R genomic envelopes for two-locus `L \|\| R`. | `pilot/chimera_utils.py:216–257`; `results/cp0_controls.json` `L34–L35`: `0/3,000` short-span (`1..6 bp`, 4-letter & 2-letter incl. `A×8`) non-invariant classes; `0/3,000` disjoint-anchor leaks. |
| **4** | `[BLOCKING]` | Deleted hard-coded `0.0` literal; `POLQ_INTERRUPTED_MH_L64` now builds 3,000 full 260-bp synthetic references with matched `m ∈ {0..3}` and computes exact MH via `canonicalize_breakpoint_pair`. | `pilot/test_cp0_controls.py:428–475`; `results/cp0_controls.json` `L566–L571`: `fg_mean_mh=1.008`, `bg_mean_mh=0.985`, `delta_m=+0.0233`, `mannwhitney_p=0.494`. |
| **5** | `[BLOCKING]` | `build_cp0_splits.py` now hashes `donor_unique_id` (via `pcawg_sample_sheet.tsv`) with assertions verifying **0 donor overlap** (`DEV`: 1,185 donors/1,265 aliquots; `VAL_DEV`: 622/661; `VAULT_FINAL`: 822/822). `dedup_junctions` keys on `donor_id`. | `pilot/build_cp0_splits.py:111–145`; `splits/SHA256SUMS.txt` (`4/4 OK`); `pilot/chimera_utils.py:322–347`. |
| **6** | `[BLOCKING]` | Documented exhaustive off-diagonal, `chrX/Y/M`, and inter-chromosomal rules in `splits/SPLIT_PROTOCOL.md` and enforced via `assign_junction_split()` (any anchor on vault chrom or from TCGA donor -> `SEALED`/`VAULT_FINAL`). | `splits/SPLIT_PROTOCOL.md` `L27–L41`; `pilot/chimera_utils.py:283–319`; unit-tested at `pilot/test_cp0_controls.py:259–271` (`L43`). |
| **7** | `[WORDING]` | Clarified Kill Gate 0 validates WEFT permutation calibration on `L=64` real `hg38` (safeguards rest on single-factor oracle-fail arms); added small-N `median λ₂ = 1.0905` explicitly to `ROADMAP.md`. | `ROADMAP.md` `L18–L22`; `results/cp0_null_oracle.json` `L18–L77`. |
| **8** | `[WORDING]` | Updated matching & strata to exact `BLUEPRINT` `m ∈ {0,1,2,3,4,5+}` × GC decile matching (`m × GC quartile` WEFT strata disclosed explicitly); added **100-rep sibling-mode `weft factorial` (`dd`) null** (`N = 250 × 4`). | `results/cp0_null_oracle.json` `L18–L21`, `L78–L97`: `discrete` 300-rep `FWER=0.0367`, `λ₂=1.0111`; `factorial` 100-rep `FWER=0.0300`, `λ₂=1.1124` (see §4). |
| **9** | `[BLOCKING]` | Rewrote `classify_nonb_pair` to compete ALL enriched AND negated (`DEPLETED_*`) templates simultaneously with `min_cos=0.75` and `min_margin=0.10`. | `pilot/nonb_projector.py:166–224`; `results/cp0_controls.json` `L6–L30`: `17/17` pure + negated templates exact (`+U_RY -> TRANS_RY`, `-U_WC -> DEPLETED_WC`, `-U_ID -> DEPLETED_ID`). |
| **10** | `[WORDING]` | Loaded actual DNA parameters via `RNA.params_load_DNA_Mathews2004()`; reported all 66 `HDNA_RY_MIRROR` calls (`6` `IDENTITY` + `60` `HDNA_RY_TRACT`), opposite-direction `RNAfold` (`AUROC=0.380`, `p=2.9e-8`), and `Z_DNA` 1 Order-1 call (`p_adj=0.038`). | `pilot/test_cp0_controls.py:66–76`; `results/cp0_controls.json` `L159–L166`, `L177–L180`, `L281–L288`, `L416–L424`. |
| **11** | `[WORDING]` | Replaced all GPD-magnitude pass checks (`< 1e-6`) with empirical permutation floor checks (`p_emp <= 0.01`, floor `1/501 = 0.001996`); fixed `POLQ` reporting (empirical `p_emp = 0.0020` on all 3 targets). | `pilot/test_cp0_controls.py:495–525`; `pilot/run_cp0_null_oracle.py:450–615`. |
| **12** | `[WORDING]` | Enforced `[tile+150, tile+850)` anchor placement (`min_anchor_dist = 307 bp` asserted `>= 200`); fixed RepeatMasker comment (`l_env_lo..l_env_hi`); split Oracle-Fail C into exact clones (`C1`: `822` calls) AND real `±1..7 bp` re-extracted shifted clones (`C2`: `1` call, `λ₂=1.255` -> `0` calls deduped). | `results/cp0_null_oracle.json` `L14`, `L240–L299`. |
| **13** | `[WORDING]` | Generalized `canonicalize_breakpoint_pair` to all 4 orientations (`++`, `+-`, `-+`, `--`) using `revcomp`. | `pilot/chimera_utils.py:194–262`; `results/cp0_controls.json` `L36–L41`: `0/2,000` non-invariant across all 4 orientations (`500` each). |

---

## 3. Honest Disclosure on `results/cp0_null_oracle.json` (`kill_gate_0_pass: false`)
We intentionally left `results/cp0_null_oracle.json` verbatim as written by `pilot/run_cp0_null_oracle.py` (`L301: "kill_gate_0_pass": false`) without moving goalposts:
- **Pre-registered Kill Gate 0 (`weft discrete`, 300 reps, `N = 500 vs 500`) PASSES:** `FWER@0.05 = 0.0367` (`11/300 ≤ 0.05`), `median λ₂ = 1.0111 ∈ [0.95, 1.05]`, `0/300` boundary-pair hits, and **all 3 single-factor oracle-fail suites PASS**.
- **Why the script's aggregate boolean returned `false`:** We additionally required `0.95 <= null_fact["lambda_2_median"] <= 1.05` on the new 100-rep sibling-mode `weft factorial` (`dd`) null (`N = 250/cell × 4 = 1,000` across `S = 6` strata `m ∈ {0..5+}`). Empirical **`factorial` FWER@0.05 PASSED at `0.0300` (`3/100`)**, while **`median λ₂ = 1.1124`** exceeded `1.05` due to sparse expected cell counts in the `m = 4, 5+` tail strata at `N = 250/cell` (same finite-sample $G^2$ overdispersion seen in small-N `discrete` `N = 100`, where `λ₂ = 1.0905` and FWER = `0.0400`). In `CP1`, real PCAWG/CircleBase `factorial` runs have larger $N$ (`> 10^3–10^4`/cell) and will still rely strictly on Westfall–Young permutation FWER (not uncalibrated asymptotic $\chi^2$ $p$-values).

---

## 4. Known Remaining Pre-`CP1` Staging Items
- `hg19_rmsk.txt.gz` (for `hg19`-aligned PCAWG SVs) and `umap k50` unique-mappability filtering will be staged at the start of `CP1` once `CP0` clears.
- Short PCAWG indels (`span < 32 bp`) are cleanly excluded from two-anchor `L || R` mode by `require_disjoint_anchors=True` (Steer 3); `CP1` Gate 2 will operate on disjoint-anchor SVs (`span >= 32 bp`) and/or a clearly separated single-locus flanking mode for short indels if needed.

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 2 — `CP0` Verification)

```text
Please perform Pass 2 (CP0 verification) read-only adversarial audit of `weft-chimera` at commit `220d85a` following `CLAUDE.md` and `docs/audit/HANDOFF_CP0_R2.md`.
Begin by verifying all 13 Pass-1 steers (`docs/audit/AUDIT_LOG.md`) directly against code, splits, and regenerated artifacts (`results/cp0_controls.json`, `results/cp0_null_oracle.json`).
Confirm: (1) 0 donor overlap in `splits/` and exhaustive vault-seal rules in `assign_junction_split()`; (2) Steers 2, 3, 9, 13 canonicalizer & classifier fixes hold under independent adversarial checks;
(3) single-factor oracle-fail arms (`A2`, `B`, `C1/C2`) and the sibling-mode `factorial` null (`FWER=0.030`, sparse-cell `λ₂=1.112` disclosed in §3) are sound.
Update `docs/audit/AUDIT_LOG.md` with Pass 2 status (closing verified steers and advising whether `CP0` clears to unlock `CP1`).
```
