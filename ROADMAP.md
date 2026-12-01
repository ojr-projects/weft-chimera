# Master Roadmap & Kill-Gate Registry — `WEFT-Chimera`

> **State at 2026-12-01 (Read This First After Restart or Compaction):**
> - **Phase:** `CP0` complete (`Kill Gate 0 PASS`, 3-way splits SHA256-locked, 3/3 real-`hg38` oracle-fail checks verified, `RNAfold` + Non-B controls verified). **HALTED FOR CLAUDE FABLE PASS-1 AUDIT (`docs/audit/HANDOFF_CP0.md`).**
> - **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** (see `AUDIT_STATE.md`). **DO NOT touch positive real-data discovery (`CP1`) until O.J.R. clears `CP0`!**
> - **Frozen Foundation Binary:** `/home/oliver/code/WEFT/rust/target/release/weft` (`v1.0.0`, read-only).
> - **Shared Reference Cache:** `/home/oliver/data/weft_shared/` (`hg38.fa.gz`, `hg19.fa.gz`, `hg38_rmsk.txt.gz`, PCAWG SVs & indels).
> - **Standing Rule:** Zero CRISPR real-data analyses. Local ceiling `<= 12T / 1h` (escalate larger jobs to AWS EC2 spot).

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `CP0` — Design, 3-Way Locked Splits & Real-Genome Null-Oracle Lock
- [x] Populate & SHA256-hash `splits/SPLIT_PROTOCOL.md` (`DEV` / `VAL_DEV` / `VAULT_FINAL`) **before inspecting any positive discovery data** (`splits/SHA256SUMS.txt` verified OK; `DEV` = 5 odd chroms / 1,267 ICGC aliquots, `VAL_DEV` = 6 odd chroms / 659 ICGC aliquots, `VAULT_FINAL` = 11 even chroms / 822 TCGA aliquots — SEALED).
- [x] Verify shared local references (`/home/oliver/data/weft_shared/`) and stage minimal Stage-1 references (`hg38_rmsk.txt.gz` 155.6 MB, PCAWG ICGC+TCGA SVs 7.7 MB, `chimera` env with ViennaRNA 2.8.0 + `pyBigWig`).
- [x] Build & run the **real-genome exchangeable null panel + oracle-fail tests** (`pilot/run_cp0_null_oracle.py` -> `results/cp0_null_oracle.json`):
  - **Kill Gate 0 PASS:** 300-rep real-`hg38` paired-locus null (`N=500 vs 500`, `DEV` chroms, non-overlapping, RepeatMasker-masked, MH-trimmed, matched on chrom/span/GC/`m`) achieved **FWER@0.05 = `0.0367` (`11/300` ≤ 0.05)**, **median $\lambda_2 = 1.0129 \in [0.95, 1.05]$**, **`0/300` boundary-pair hits**; small-N arm (`N=100 vs 100`, 100 reps) achieved FWER@0.05 = `0.0400`.
  - **3/3 Oracle-Fail Checks Verified:** Left-aligned untrimmed MH (`2` calls, $p_{\text{adj}} = 2.23 \times 10^{-10} \to 0$ trimmed), unmasked real *Alu–Alu* NAHR (`15` calls, $p_{\text{adj}} = 1.18 \times 10^{-6}, \lambda_2 = 1.221 \to 0$ masked), and clonal duplication (`819` calls, $\lambda_2 = 4.010 \to 0$ deduped).
- [x] Benchmark trivial baseline + comparator positive control (`pilot/test_cp0_controls.py` -> `results/cp0_controls.json`, correcting `BLUEPRINT.md` §2B raw indicator non-orthogonality into exact orthonormal 9-df Walsh–Hadamard $V_4$ Parseval basis): `RNAfold` detects WC cruciform (`AUROC = 0.713`, `ΔMFE = -2.86`) while scoring below random on zero-marginal H-DNA mirror repeats (`AUROC = 0.412`, `ΔMFE = +0.81`) where WEFT recovers the full stem ($p_{\text{adj}} = 6.66 \times 10^{-30}$).
- [x] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable audit + O.J.R. triage before touching real positive data.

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
