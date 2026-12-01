# CP0 Adversarial Audit Handoff — `WEFT-Chimera`

> **Status:** **`AUDIT_DEBT = RED — HALTED FOR PASS 1 AUDIT`** (Zero positive real-data discovery has been run; `VAULT_FINAL` remains strictly `SEALED`.)

---

## 1. Commit & Scope
- **Audited Code & Artifact Commit:** `564bcbcf686379cd4b6188b663ea9189fbdeff10` (`564bcbc`) *(Note: subsequent commit adds this `HANDOFF_CP0.md` only and changes zero code, splits, or result files.)*
- **Files Created / Modified Since Initial Scaffold (`NONE` → `564bcbc`):**
  - Core Stage-1 wrappers (`1,735` total LOC, ZERO Rust forks; invokes read-only `/home/oliver/code/WEFT/rust/target/release/weft`):
    - `pilot/chimera_utils.py` (397 LOC) — FASTA loader, UCSC RepeatMasker interval index, outer-boundary MH canonicalizer (`trim_mh=True/False`), `±32 bp` clonal deduplicator, frozen `weft` subprocess wrapper (`<= 12` threads).
    - `pilot/nonb_projector.py` (223 LOC) — Exact orthonormal 9-df Walsh–Hadamard $V_4$ Parseval projector + signed Non-B template cosines (`WC`, `id`, `RY_mirror`, `Z`, `G4`).
    - `pilot/build_cp0_splits.py` (189 LOC) — Metadata-only deterministic 3-way split builder & SHA256 hasher.
    - `pilot/test_cp0_controls.py` (353 LOC) — Unit tests, 5 zero-marginal Non-B / Polθ oracle controls, and ViennaRNA (`RNAfold`) comparator positive control.
    - `pilot/run_cp0_null_oracle.py` (573 LOC) — 300-rep real-`hg38` (`DEV` chroms only) Kill Gate 0 paired-locus null, 100-rep small-N arm, and 3-arm real-`hg38` oracle-fail suite.
  - Locked Split Manifests & Artifacts:
    - `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, `splits/dev_manifest.json`, `splits/val_dev_manifest.json`, `splits/vault_final_manifest.json`, `splits/gse204808_filelist.json`
    - `results/cp0_controls.json`, `results/cp0_null_oracle.json`
    - `AUDIT_STATE.md`, `ROADMAP.md`
- **Explicitly Untouched Files (Mark Unread / Unmodified):**
  - Frozen foundation repo `/home/oliver/code/WEFT` (strictly read-only; zero edits).
  - Governance docs: `AGENTS.md`, `CLAUDE.md`, `README.md`, `docs/BLUEPRINT.md`, `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `.gitignore`, `LICENSE`.
  - All `VAULT_FINAL` sequences/variants (all 11 even autosomes, all 822 TCGA-PCAWG SV files, Mouse CircleBase V2): NEVER read beyond tarball filename listing of aliquot IDs.

---

## 2. Claims-to-Artifacts Ledger

| Quantitative Claim | Generating Script | Output Artifact & Exact Lines |
|---|---|---|
| 3-way splits strictly disjoint & SHA256-verified (`DEV`: 5 odd chroms / 1,267 ICGC aliquots; `VAL_DEV`: 6 odd chroms / 659 ICGC; `VAULT_FINAL`: 11 even chroms / 822 TCGA) | `pilot/build_cp0_splits.py` | `splits/SHA256SUMS.txt` (`L1–L4`), `splits/SPLIT_PROTOCOL.md` (`L28–L35`) |
| Walsh–Hadamard $V_4$ 9-df basis orthonormal (`max err = 2.22e-16`), Parseval exact (`max err = 7.11e-15`), MH shift-invariance & dedup pass | `pilot/test_cp0_controls.py` | `results/cp0_controls.json` (`L3–L10`) |
| `WC_CRUCIFORM` zero-marginal control: WEFT recovers all 6 stem pairs (`p_adj = 2.17e-16`, `cos_WC = +0.984`), Order-1 blind (`0` calls), `RNAfold` positive control passes (`AUROC = 0.713`, `ΔMFE = -2.86`, `p = 1.28e-35`) | `pilot/test_cp0_controls.py` | `results/cp0_controls.json` (`L12–L120`) |
| `HDNA_RY_MIRROR` zero-marginal control: WEFT recovers anti-diagonal (`p_adj = 6.66e-30`, `cos_id = +0.995`, `c_RY = +2.05`), Order-1 blind (`0`), `RNAfold` blind/anti-correlated (`AUROC = 0.412`, `ΔMFE = +0.81`) | `pilot/test_cp0_controls.py` | `results/cp0_controls.json` (`L121–L229`) |
| `POLQ_INTERRUPTED_MH_L64` (`L = 64` chimeric loom): WEFT recovers exact 3 gapped trans pairs `[17,49]..[19,51]` (`p_adj <= 4.74e-55`, `TRANS_ID_MH`, `0` boundary false calls) at `exact_mh_delta_m = 0` | `pilot/test_cp0_controls.py` | `results/cp0_controls.json` (`L418–L476`) |
| **Kill Gate 0 PASS (300-rep real-`hg38` `DEV` null, `N = 500 vs 500`, `L = 64`, 8T, `48.3 s`):** Order-2 FWER@0.05 = `0.0367` (`11/300 <= 0.05`), median $\lambda_2 = 1.0129 \in [0.95, 1.05]$, `0/300` boundary-pair hits | `pilot/run_cp0_null_oracle.py` | `results/cp0_null_oracle.json` (`L17–L42`, `L126`) |
| **Small-N real-`hg38` null (`100` reps, `N = 100 vs 100`):** Order-2 FWER@0.05 = `0.0400` (`4/100`), median $\lambda_2 = 1.0901$, `0/100` boundary hits | `pilot/run_cp0_null_oracle.py` | `results/cp0_null_oracle.json` (`L43–L68`) |

---

## 3. Oracle-Fail Proof (All 3 Safeguards Proven Necessary on Real `hg38`)
Reproduce via: `/home/oliver/micromamba/envs/chimera/bin/python pilot/run_cp0_null_oracle.py` (reads only `DEV` chroms `chr1,3,5,7,9`, runtime `88.6 s` on 8T; artifact `results/cp0_null_oracle.json` `L69–L125`):

1. **Oracle-Fail A — Left-Aligned MH Tautology (`L70–L88`):** Pure real-`hg38` MH-length shift (`fg` 50% `m >= 2` vs `bg` 10% `m >= 2`, zero true interrupted MH).
   - **Broken (`trim_mh=False`, unstratified):** **`2` false calls**, `min_p_adj = 2.23e-10`, top pair `[17, 49]` (`G^2 = 149.15`).
   - **Safeguarded (`trim_mh=True`, `m`-stratified):** **`0` calls**, `min_p_adj = 0.798`, $\lambda_2 = 1.035$.
2. **Oracle-Fail B — Real *Alu–Alu* NAHR Contamination (`L89–L106`):** `20%` (`300/1,500`) real `hg38` same-strand homologous-core `SINE/Alu` pairs mixed into RepeatMasker-unmasked foreground (even *after* MH trimming).
   - **Broken (unmasked):** **`15` false calls**, `min_p_adj = 1.18e-06`, $\lambda_2 = 1.221$.
   - **Safeguarded (RepeatMasker-masked primary arm):** **`0` calls**, `min_p_adj = 0.743`, $\lambda_2 = 1.021$.
3. **Oracle-Fail C — Clonal Breakpoint Duplication (`L107–L124`):** `40` real `hg38` junctions clonally duplicated `8x` within `±10 bp`.
   - **Broken (un-deduplicated):** **`819` false calls**, `min_p_adj = 1.81e-15`, $\lambda_2 = 4.010$.
   - **Safeguarded (`±32 bp` `dedup_junctions`):** **`0` calls**, `min_p_adj = 0.383`, $\lambda_2 = 1.049$.

---

## 4. Known Weaknesses & Open Risks (For Auditor Scrutiny)
1. **Correction to `BLUEPRINT.md` §2B Parseval Equation:** Raw centered indicators `(I_WC - J/4)` and `(I_id - J/4)` have Frobenius inner product `-1 != 0`, so their squared projections cannot sum to $\|\hat\theta\|_F^2$. We replaced this in `pilot/nonb_projector.py` with the exact orthonormal 9-df Walsh–Hadamard $V_4$ Parseval basis + signed unit-template cosines. Note that `HDNA_RY_MIRROR` anti-diagonal identity and `DIRECT_REPEAT_ID` shifted-diagonal identity share the algebraic label `IDENTITY` and require `(i, j)` coordinate geometry to distinguish.
2. **MH-Trimmed Boundary Structural Zeros & Small-N $\lambda_2$:** Excising exact MH forces deterministic `a != b` diagonal structural zeros at outer boundary pairs `(15, 47)` and `(16, 48)`. Although exchangeable nulls gave `0/300` boundary hits, non-exchangeable real-data contrasts with base-composition shifts should also run a `--exclude-offsets` sensitivity check (or inspect `(15,47)`/`(16,48)` separately). Separately, at `N = 100 vs 100`, finite-sample sparse-cell $G^2$ yields median $\lambda_2 = 1.0901$ while Westfall–Young max-T holds FWER at `0.0400`.
3. **Pre-`CP1` Staging & `factorial` Mode Null:** Only `hg38_rmsk.txt.gz` and `weft discrete` were exercised in `CP0`. Before interpreting `CP1` PCAWG `hg19` HRD vs. HRP `weft factorial` (`dd`) results, we still need `hg19_rmsk.txt.gz`, `umap k50` unique-mappability filtering, and a quick real-genome exchangeable null check for `weft factorial` (sibling-mode safeguard).

---

## 5. Copy-Paste Prompt for Claude Fable (Pass 1 — `CP0` Audit)

```text
Please perform Pass 1 (CP0) read-only adversarial audit of `weft-chimera` at commit `564bcbc` following `CLAUDE.md` and `docs/audit/HANDOFF_CP0.md`.
Verify: (1) 3-way splits (`splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`) are strictly disjoint with `VAULT_FINAL` sealed and untouched;
(2) `pilot/chimera_utils.py` MH canonicalization, `pilot/nonb_projector.py` Walsh–Hadamard V4 math, and `pilot/test_cp0_controls.py` RNAfold comparator controls have no semantic bugs;
(3) `pilot/run_cp0_null_oracle.py` and `results/cp0_null_oracle.json` genuinely satisfy Kill Gate 0 and all 3 real-hg38 oracle-fail checks without silent leakage or checks that cannot fail.
Declare every file read and unread, and append numbered steers to `docs/audit/AUDIT_LOG.md` so O.J.R. can triage them before unlocking CP1.
```
