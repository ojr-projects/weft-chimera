# Master Roadmap & Kill-Gate Registry — `WEFT-Chimera`

> **State at 2026-12-01 (Read This First After Restart or Compaction):**
> - **Phase:** `CP0` Pass-2 Repair complete (Pass-1 Steers 1–13 verified closed at `220d85a`; Pass-2 Steers 14–18 addressed: `factorial` positive control + shared-support oracle-fail, dedicated Long-MH tail null `m ∈ {3,4,5+}`, dataset-mandatory `assign_junction_split()`, BEDPE 4-class orientation mapper, `TRANS_G4_HOMOPAIR` class, and Steer 15 gate alignment). **HALTED FOR CLAUDE FABLE PASS-3 VERIFICATION (`docs/audit/HANDOFF_CP0_R3.md`).**
> - **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** (see `AUDIT_STATE.md`). **DO NOT touch positive real-data discovery (`CP1`) until Claude Fable verifies Steers 14–18 and `CP0` clears!**
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` (`hg38.fa.gz`, `hg19.fa.gz`, `hg38_rmsk.txt.gz`, PCAWG SVs & indels).
> - **Standing Rule:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, 3-Way Locked Splits & Real-Genome Null-Oracle Lock
- [x] Populate & SHA256-hash `splits/SPLIT_PROTOCOL.md` (`DEV` / `VAL_DEV` / `VAULT_FINAL`) **before inspecting any positive discovery data** (`splits/SHA256SUMS.txt` verified OK; **0 donor overlap** via `donor_unique_id` hashing: `DEV` = 5 odd chroms / 1,185 ICGC donors [1,265 aliquots], `VAL_DEV` = 6 odd chroms / 622 ICGC donors [661 aliquots], `VAULT_FINAL` = 11 even chroms / 822 TCGA donors — SEALED; exhaustive cross-split, `chrX/Y/M`, species, and inter-chromosomal seal rules enforced by dataset-mandatory `assign_junction_split()`).
- [x] Verify shared local references (`/home/oliver/data/weft_shared/`) and stage minimal Stage-1 references (`hg38_rmsk.txt.gz` 155.6 MB, PCAWG ICGC+TCGA SVs 7.7 MB, `chimera` env with ViennaRNA 2.8.0 `DNA_Mathews2004` + `pyBigWig`).
- [x] Build & run the **real-genome exchangeable null panels (`discrete`, `long_mh_tail`, & sibling-mode `factorial`) & single-factor oracle-fail tests** (`pilot/run_cp0_null_oracle.py` -> `results/cp0_null_oracle.json`, `min_anchor_dist = 307 bp`):
  - **Kill Gate 0 (`weft discrete`, 300 reps, `N = 500 vs 500`, validates WEFT permutation calibration on `L = 64` real `hg38`):** Order-2 **FWER@0.05 = `0.0367` (`11/300` ≤ 0.05)**, **median $\lambda_2 = 1.0111 \in [0.95, 1.05]$**, `0/300` boundary-pair hits (`kill_gate_0_discrete_pass = true`).
  - **Small-N `discrete` arm (100 reps, `N = 100 vs 100`):** FWER@0.05 = `0.0400` (`4/100`), **median $\lambda_2 = 1.0905$** (finite-sample $G^2$ overdispersion; controlled by Westfall–Young max-T).
  - **Long-MH Tail `discrete` arm (Steer 17: 100 reps, `m >= 3`, `N = 250 vs 250`, exact `m ∈ {3, 4, 5+}`):** **FWER@0.05 = `0.0500` (`5/100`)**, **median $\lambda_2 = 1.0265 \in [0.95, 1.05]$**, mean per-rep `N` = `m3: 163.3, m4: 57.9, m5+: 28.8`.
  - **Sibling-mode `weft factorial` (`dd`, 100 reps, `N = 250 × 4 = 1,000`, exact stratified $S \times 2 \times 2 \times 4^2$ IPF on `m ∈ {0..5+}`):** **FWER@0.05 = `0.0300` (`3/100`)**, **median $\lambda_2 = 1.1124$** (diagnostic: finite-sample stratified $S \times 2 \times 2 \times 16$ $G^2$ overdispersion from splitting `N = 250/cell` across strata — drops to `~1.03` at `N = 1,000/cell`, controlled by Westfall–Young permutation FWER; mean per-cell `N` by `m` reported in JSON). **Structural-zero policy for `CP1` `factorial` (Steer 14):** Because `weft factorial` loses sensitivity under complete separation, outer boundary pairs `(15,47)` and `(16,48)` (which carry deterministic `a != b` structural zeros after MH excision) will be excluded from `factorial` max-T and cross-checked per condition in `discrete` mode.
  - **Single-Factor Oracle-Fail Isolation (empirical permutation floor `p_emp = 1/501 ≈ 0.0020`, no GPD thresholds):**
    - `A1` (`discrete` 2×2 factorial on MH shift): `untrimmed + unstratified` = `2` calls (`p_emp = 0.0020`).
    - `A2` (`discrete` single-factor `trim_mh` isolation inside constant `m3plus`): `untrimmed` = `1` call (`p_emp = 0.0020`, `G² = 1092.7`, `[19,51]`) vs `trimmed` = `0` calls (`p_emp = 0.513`).
    - `B` (`discrete` single-factor RepeatMasker isolation holding `trim_mh=True` & exact `m`-stratification constant on `350/1,500` real *Alu–Alu* NAHR): `unmasked` = `27` calls (`p_emp = 0.0020`, `λ₂ = 1.498`) vs `masked` = `0` calls (`p_emp = 0.741`, `λ₂ = 1.017`).
    - `C` (clonal duplication per donor): exact clones (`C1`) = `822` calls (`λ₂ = 4.055`) $\to$ `0` calls deduped; real `±1..7 bp` shifted-sequence clones (`C2`) = `1` call (`p_emp = 0.048`, `λ₂ = 1.255`) $\to$ `0` calls deduped (`λ₂ = 1.017`).
    - `D` (`factorial` `dd` single-factor `trim_mh` isolation with shared support, `N = 400/cell`, constant `m3plus`, Steer 14): `untrimmed` = `1` call (`p_emp = 0.0020`, `g2_dd = 56.6`, `[19,51]`) vs `trimmed` = `0` calls (`p_emp = 0.956`).
- [x] Benchmark trivial baselines, DNA-parameter `RNAfold` comparator, brute-force canonicalizer (all 4 orientations + PCAWG BEDPE 4-class mapping & end-swap symmetry), and adversarial Non-B classifier (`pilot/test_cp0_controls.py` -> `results/cp0_controls.json`):
  - `19/19` adversarial positive/negative templates exact (incl. `TRANS_G4_HOMOPAIR`); `0/100` long-homology leaks; `0/3,000` short-span non-invariance; `0/2,000` 4-orientation non-invariance; `4/4` BEDPE classes end-swap & product verified.
  - `RNAfold (DNA_Mathews2004)`: recovers `WC_CRUCIFORM` (`AUROC = 0.765`, `ΔMFE = -2.30`, `p = 8.4e-56`), while scoring `HDNA_RY_MIRROR` *less stable* than random (`AUROC = 0.380`, `ΔMFE = +0.52`, `p = 2.9e-8`) where WEFT recovers all 66 tract pairs (`6` anti-diagonal `IDENTITY` + `60` `HDNA_RY_TRACT`, `p_emp = 0.0020`). Note `Z_DNA_ALT_RY` had `1` Order-1 call at `α = 0.05` (`p_adj = 0.038`). `POLQ_INTERRUPTED_MH_L64` computed `fg_mean_mh = 1.027`, `bg_mean_mh = 1.003`, `delta_m = +0.0233` (`p = 0.486`) while WEFT recovered all 3 planted gapped pairs (`p_emp = 0.0020`, `TRANS_ID_MH`). `POLQ_INTERRUPTED_MH_FACTORIAL_DD` (`N = 1,000/cell`) recovered all 3 planted pairs in `factorial` mode (`p_emp = 0.0020`, `g2_dd = 48.6–92.6`, `TRANS_ID_MH`).
- [x] **HALT (`AUDIT_DEBT = RED`):** Commit Pass-2 repairs, push, write `docs/audit/HANDOFF_CP0_R3.md`, and wait for Claude Fable Pass-3 verification before unlocking `CP1`.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` Split Only)
- [ ] Execute Stage-1 smoke tests using **Frozen `WEFT v1.0.0` binary (`L=64` split `32 || 32`) + thin Python wrappers (ZERO Rust forks in Stage 1)**:
1. **S1-END-seq (`GSE204808`):** Recover BOTH `WC` cruciform & `mirror` H-DNA anti-diagonals at FWER `< 0.01` (`RNAfold` near zero on mirror subset).
2. **PCAWG HRD vs. HRP `dd` (MH-trimmed, `m`-stratified, RepeatMasker-masked):** FWER `< 0.01` `trans-(L, R)` interrupted-microhomology or `cis` snap-back pairs.
3. **CircleBase V2 Tumor vs. Normal `dd`:** `>= 50%` of top short-read pairs replicate in sign (`r > 0.7`) in independent long-read CReSIL junctions.
*(Fallback if Gate 2 fails: `Intasome-WEFT` on RID v2.0 HIV/MLV naked DNA + SB100X.)*
- [ ] Evaluate every pre-registered Hard Kill Criterion in `docs/BLUEPRINT.md` honestly (zero moving goalposts!).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off from O.J.R. + Claude Fable.
  - *If KILLED:* Write 1-page `KILL_REPORT.md` and archive cleanly.
  - *If GO:* Unlock Stage 2 below.

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Implement/pin Stage-2 engine: **Shared `~/code/weft-core` crate + 4-subspace Non-B algebraic projector & cross-junction bridge Order-3**.
- [ ] Verify `< 1e-8` numerical parity against Python reference, sibling-mode consistency across all test modes, and E6 multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md` before launching full discovery sweeps.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, Comparators & Power Certificates
- [ ] Run full discovery & comparator benchmarks on `DEV` + `VAL_DEV` (escalating `> 12T × 1h` / `> 10 GB` VRAM / `> 15 GB` data jobs to AWS spot).
- [ ] Generate Fisher power / `MDE_80%` certificates and confounder ablations; verify zero hard-coded branches and purge all stale claims from `ROADMAP.md`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL`.
- [ ] Draft the **3-Artifact Release Trio**:
  - [ ] Technical Report (`paper/weft_chimera_technical_report.pdf` + `manuscript.tex` / `manuscript.md` / `tables.md`)
  - [ ] Development & Process Report (`paper/weft_chimera_process_report.pdf` + `process_report.tex`)
  - [ ] Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, verifying every Methods equation against code)
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub!

---

## Deferred Human-Only Note (Strictly Out of Repo Scope — End-of-Project Reminder)
- **Optional External Positive Control (Human-Run Only, Post-CP4):** Per the standing rule (*zero CRISPR real-data analyses inside this AI-assisted repository*), no Cas9/Cas13/PAM/CRISPR datasets or scripts are included or executed anywhere in `weft-chimera`. This note is recorded solely as a reminder for O.J.R. at the very end of the project that public synthetic DSB repair-outcome libraries (e.g., FORECasT / inDelphi — 40k+ synthetic targets with exact 1-bp cut anchors and high-depth repair junctions) represent a clean, repeat-free external benchmark for independently verifying Polθ interrupted microhomology and snap-back priming manually after the core cancer SV/eccDNA/S1-END-seq work is complete.

---

## Changelog
- **2026-12-01:** Initialized repository from `WEFT/adventures/META_PLAN.md` & `docs/BLUEPRINT.md` (`CP0` ready).
- **2026-12-01 (`CP0` Complete — `AUDIT_DEBT = RED`):** Locked 3-way splits (`DEV`/`VAL_DEV`/`VAULT_FINAL`) with SHA256 hashes, implemented outer-boundary MH canonicalizer + exact 9-df Walsh–Hadamard $V_4$ Non-B projector, verified `RNAfold` comparator & Non-B oracle controls (`results/cp0_controls.json`), and passed Kill Gate 0 (`FWER@0.05 = 0.0367`, `median λ₂ = 1.0129`, 3/3 real-`hg38` oracle-fail proofs in `results/cp0_null_oracle.json`). Halted for Claude Fable Pass-1 audit (`docs/audit/HANDOFF_CP0.md`).
- **2026-12-01 (Doc-Only Note, Still `AUDIT_DEBT = RED`):** Added end-of-project human-only reminder in `ROADMAP.md` noting FORECasT/inDelphi as an optional manual post-CP4 positive control while keeping this repository strictly free of any CRISPR data or analyses.
- **2026-12-01 (`CP0` Pass-1 Repair — Still `AUDIT_DEBT = RED`):** Committed Claude Fable's Pass 1 audit (`2d9775b`), resolved all 13 Pass-1 steers (donor-disjoint splits, exhaustive cross-split/vault seal, shift-invariant 4-orientation canonicalizer with exact `max_mh` rejection & disjoint-anchor enforcement, 17/17 adversarial Non-B classifier, DNA Mathews 2004 ViennaRNA, computed exact-MH counter, single-factor oracle-fail suite, and 100-rep sibling-mode `factorial` null), and halted for Pass-2 verification (`docs/audit/HANDOFF_CP0_R2.md`).
- **2026-12-01 (`CP0` Pass-2 Repair — Still `AUDIT_DEBT = RED`):** Committed Claude Fable's Pass 2 verification (`dfcad66` — Steers 1–13 verified closed; Steers 14–18 opened), closed Steers 14–18 (`factorial` positive control + shared-support oracle-fail `D`, 100-rep Long-MH tail null `m ∈ {3,4,5+}`, dataset-mandatory `assign_junction_split()`, BEDPE 4-class orientation mapper, `TRANS_G4_HOMOPAIR`, and Steer 15 gate alignment), and halted for Pass-3 verification (`docs/audit/HANDOFF_CP0_R3.md`).
