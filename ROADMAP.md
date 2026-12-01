# Master Roadmap & Kill-Gate Registry — `WEFT-Chimera`

> **State at 2026-12-01 (Read This First After Restart or Compaction):**
> - **Phase:** **`CP1` Complete (`DEV` Split ONLY) — HALTED FOR AUDIT & GO / PIVOT / KILL DECISION (`docs/audit/HANDOFF_CP1.md`).**
>   - **Kill Gate 1 (S1-END-seq `GSE204808` Non-B Periodic Table):** **STRONG PASS** (`GM15850_DMSO` MSS H-DNA no-`(TA)_n`: `2,016` FWER `< 0.01` pairs, `235` `HDNA_RY_TRACT` + `6` `IDENTITY` anti-diagonals while `RNAfold DNA_Mathews2004` scores *below random* at `AUROC = 0.2690`, `ΔMFE = +1.27 kcal/mol`; `KM12_TA` & `KM12_MSI vs GM15850_MSS` recover `WC_CRUCIFORM` anti-diagonals at FWER `< 0.01`, `RNAfold AUROC = 0.9297`).
>   - **Kill Gate 2A (PCAWG HRD vs. HRP `dd`):** **FAIL (Honest Negative)** — `0` FWER `< 0.01` calls across ALL 3 RepeatMasker-masked, MH-trimmed, `m`-stratified arms (`MAF DEL>=32 bp` `N=630 vs 590`, `SV BEDPE noDRANGER` `N=426 vs 1,250`, and `ID6`-powered `MAF DEL>=12 bp` `L=24` `N=2,614 vs 3,137`; immaculate calibration `λ₂ = 0.972–1.083`).
>   - **Kill Gate 2B (Within-Study eccDNA `dd` + Long-Read Replication):** **FAIL STRICT `dd` & `r > 0.70` GATE** *(Partial positive on pan-eccDNA vs. bg)* — within-study `GSE292750` `PCa` vs. male `NC` (`N = 14,196 vs 7,500`) yields `0` Tumor-vs-Normal `dd` calls (`λ₂ = 1.008`, `p_adj = 0.902`). However, pan-eccDNA vs. matched `hg38` bg (`31` FWER `< 0.01` pairs in `PCa`, `14` in `NC`, incl. `trans-LR` & symmetric `cis` `(13,18)`/`(45,50)` `Z_DNA_ALT_RY`) replicates in sign at **`77.4%` (`24/31`)** inside independent ONT Nanopore Sperm `NanoCircle` (`N = 1,358`, pooled `lor_16` `r = 0.2855`, `p = 9.37e-11`, identical #1 pair `[45, 50]`), short of `r > 0.70`.
> - **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** (see `AUDIT_STATE.md`). **STOP — await Claude Fable `CP1` audit & O.J.R. Go / Rescope / Pivot (`Intasome-WEFT`) / Kill decision!**
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` (`hg38.fa.gz`, `hg19.fa.gz`, `hg38_rmsk.txt.gz`, `hg19_rmsk.txt.gz`, PCAWG SVs & indels).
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
  - **Sibling-mode `weft factorial` (`dd`, 100 reps, `N = 250 × 4 = 1,000`, exact stratified $S \times 2 \times 2 \times 4^2$ IPF on `m ∈ {0..5+}`):** **FWER@0.05 = `0.0300` (`3/100`)**, **median $\lambda_2 = 1.1124$** (diagnostic: finite-sample stratified $S \times 2 \times 2 \times 16$ $G^2$ overdispersion from splitting `N = 250/cell` across strata — drops to `~1.03` at `N = 1,000/cell` in Claude Fable's Pass-2 12-rep auditor diagnostic, controlled by Westfall–Young permutation FWER; mean per-cell `N` by `m` reported in JSON). **Structural-zero policy for `CP1` `factorial` (Steer 14):** Because `weft factorial` loses sensitivity under complete separation, outer boundary positions `{15,16,47,48}` (carrying deterministic `a != b` structural zeros on `(15,47)` and `(16,48)` after MH excision) are excluded via `--exclude-offsets` in `CP1` sensitivity/primary arms and cross-checked per condition in `discrete` mode.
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
- [x] Execute Stage-1 smoke tests using **Frozen `WEFT v1.0.0` binary (`L=64` / `L=24`) + thin Python wrappers (ZERO Rust forks in Stage 1)**:
  1. **Gate 1 — S1-END-seq (`GSE204808`, verified `hg19`, `pilot/run_cp1_gate1_s1endseq.py` → `results/cp1_gate1_s1endseq.json`):** **PASS.** `GM15850_DMSO` (MSS, non-`(TA)_n`, `N=2,474`): `2,016` FWER `< 0.01` pairs (`1,672` `HDNA_RY_TRACT`, `62` `IDENTITY`, `282` `OTHER`; `235` `HDNA_RY_TRACT` + `6` `IDENTITY` anti-diagonals), while `RNAfold (DNA_Mathews2004)` scores *below random* (`AUROC = 0.2690`, `ΔMFE = +1.27 kcal/mol`, `p = 9.6e-9`). `KM12_noTA` (`N=1,422`): `1,811` FWER `< 0.01` pairs (`1,259` `HDNA_RY_TRACT`, `188` + `11` anti-diagonals; `RNAfold AUROC = 0.5716` due to residual 4–5-unit `(TA)_n` in MSI). `KM12_TA` (`N=1,078`, `RNAfold AUROC = 0.9297`, `ΔMFE = -6.18 kcal/mol`) & `KM12_MSI vs GM15850_MSS`: recover `WC_CRUCIFORM` anti-diagonals at FWER `< 0.01` (`2` and `1` anti-diagonal; `6` and `76` total `WC_CRUCIFORM`).
  2. **Gate 2A — PCAWG HRD vs. HRP `dd` (`pilot/run_cp1_gate2a_pcawg.py` → `results/cp1_gate2a_pcawg.json`):** **FAIL (Honest Negative).** `0` FWER `< 0.01` calls across all 13 contrasts spanning 3 RepeatMasker-masked, donor-deduped, MH-trimmed, `m`-stratified arms: Arm 1 (`MAF DEL>=32 bp`, `L=64`, `N=630 vs 590`, `min p_adj=0.070`), Arm 2 (`SV BEDPE noDRANGER`, `L=64`, `N=426 vs 1,250`, `min p_adj=0.299`), and Arm 3 (`MAF DEL>=12 bp` `ID6`-powered, `L=24`, `N=2,614 vs 3,137`, `min p_adj=0.308`; top nominal ranks are gapped `trans-LR` `(8,20)` in `hrd_vs_bg` and `(7,19)` in `hrd_vs_hrp`, raw gapped id `0.291–0.307` vs `0.275–0.277`). Calibration `λ₂ = 0.972–1.083`.
  3. **Gate 2B — Within-Study eccDNA Tumor vs. Normal `dd` + Long-Read Replication (`pilot/run_cp1_gate2b_eccdna.py` → `results/cp1_gate2b_eccdna.json`, pre-coordinate sample lock `splits/eccdna_manifest.json`):** **FAIL STRICT `dd` & `r > 0.70` GATE** *(Partial positive on pan-eccDNA vs. bg)*. Within-study `GSE292750` `PCa` vs. sex-matched male `NC` (`N = 14,196 vs 7,500`, `hg38`, `split_reads >= 2`) yields `0` FWER `< 0.01` `dd` calls (`λ₂ = 1.008`, `p_adj = 0.902`). Pan-eccDNA vs. matched `hg38` bg yields `31` FWER `< 0.01` pairs in `PCa` (`14` in `NC`, incl. `trans-LR` `(13,45)`, `(14,49)`, `(18,50)` & symmetric `cis` `(13,18)`/`(45,50)` `Z_DNA_ALT_RY`), replicating in sign at **`77.4%` (`24/31`)** inside independent ONT Nanopore Sperm `NanoCircle` (`N = 1,358`, pooled `lor_16` `r = 0.2855`, `p = 9.37e-11`, identical #1 pair `[45, 50]` `Z_DNA_ALT_RY` `cos_RY = -0.749` vs `-0.917`), below the pre-registered `r > 0.70` threshold.
- [x] Evaluate every pre-registered Hard Kill Criterion in `docs/BLUEPRINT.md` honestly (zero moving goalposts!).
- [x] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Rescope / Pivot (`Intasome-WEFT`) / Kill sign-off from O.J.R. + Claude Fable.
  - *Decision Options Presented in `HANDOFF_CP1.md`:* (A) Pre-registered Pivot to `Intasome-WEFT` (since strict Gate 2A & 2B both failed on `DEV`), (B) Rescoped Go focused on Non-B Periodic Table (Gate 1 PASS) + Pan-eccDNA circularization architecture (pending deeper CReSIL long-read test), or (C) Clean Kill (`KILL_REPORT.md`).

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
- **2026-12-01 (`CP0` Cleared → `CP1` Complete — `AUDIT_DEBT = RED`):** Pass 3 verified 18/18 steers closed at `f7f1a1a` (O.J.R. signed off `CP0` at `a608dde`). Executed all 3 `CP1` kill gates strictly on `DEV` split with frozen `WEFT v1.0.0` (zero Rust forks; `VAULT_FINAL` untouched; pre-coordinate lock `splits/eccdna_manifest.json` hashed before reading eccDNA coordinates): **Gate 1 (S1-END-seq) STRONG PASS**; **Gate 2A (PCAWG HRD vs. HRP) FAIL (`0` FWER `< 0.01` calls across 3 arms / 13 contrasts)**; **Gate 2B (eccDNA Tumor vs. Normal `dd` + Long-Read Replication) FAIL strict `dd` (`0` calls) & `r > 0.70` (`r = 0.2855`, `p = 9.37e-11`, `77.4%` sign match in Nanopore `NanoCircle`, identical #1 pair `[45,50]`)**. Addressed all 6 Fable `CP1` notes, flipped `AUDIT_DEBT = RED`, and halted for Claude Fable `CP1` audit & O.J.R. Go / Rescope / Pivot (`Intasome-WEFT`) / Kill decision (`docs/audit/HANDOFF_CP1.md`).
