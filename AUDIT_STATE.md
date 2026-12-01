# Audit State & Debt Ledger — `WEFT-Chimera`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-chimera` (`WEFT-Chimera`)
- **Current Checkpoint:** **`KILLED_AT_CP1` — ARCHIVED (`KILL_REPORT.md`)** *(O.J.R. decision on 2026-12-01 following Claude Fable Pass 4 audit; runner-up pivot `Intasome-WEFT` declined)*
- **AUDIT_DEBT:** **`ARCHIVED / KILLED (FINAL RED HALT)`** *(Steers 19–24 left transparently `OPEN` upon project termination — never self-closed or waived. No further development in this repo.)*
- **Last Audited Commit:** `7888654` *(Pass 4 — `CP1` audited; all 3 artifacts reproduce; Steers 19–24 opened; auditor advised against Option B and for pivot or kill; O.J.R. selected Option C Kill — see `KILL_REPORT.md` & `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Local WSL2 (`<= 12T / 1h` ceiling; zero paid AWS compute used)
- **VAULT_FINAL Status:** **`PERMANENTLY SEALED (NEVER UNSEALED)`** *(All 11 even autosomes + 100% TCGA-PCAWG 822 donors + 100% Mouse CircleBase V2 + `splits/eccdna_manifest.json` held-out `GSE292750` samples)*

## Quantitative Debt Counters (Since Last Audited Commit `f7f1a1a`)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` *(frozen `WEFT v1.0.0` only; zero Rust forks)* | `2` |
| Core statistical / evaluation LOC added since last audit | `1,214` *(3 CP1 gate scripts: `359 + 477 + 378`)* | `500` **EXCEEDED (`RED`)** |
| Distinct real-data discovery / benchmark tables since last audit | `3` *(Gate 1 S1-END-seq, Gate 2A PCAWG, Gate 2B eccDNA)* | `3` **REACHED (`RED`)** |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `6` *(Pass 4: Steers 19–24 `OPEN`)* | `1` **EXCEEDED (`RED`)** |
| Unaudited claim upgrades in `ROADMAP.md` | `1` *(CP1 honest smoke-gate verdict added)* | `1` **REACHED (`RED`)** |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`CP0`** | Design, 3-way splits (`DEV`/`VAL_DEV`/`VAULT_FINAL`) & real-genome null-oracle lock | **`CLEARED`** | `f7f1a1a` *(Pass 3)* | `docs/audit/HANDOFF_CP0_R3.md` |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Go / Pivot / Kill) | **`KILLED (ARCHIVED)`** | `7888654` *(Pass 4)* | `docs/audit/HANDOFF_CP1.md` → `KILL_REPORT.md` |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

*Pass 1 (`CP0`, audited commit `564bcbc`): O.J.R. accepted all 13 auditor tags as written on 2026-12-01; none waived.*

*Pass 2 (`CP0` verification, audited commit `220d85a`): Steers 1–13 verified closed by Claude Fable; Steers 14–18 opened with auditor tags (standing unless O.J.R. overrides).*

*Pass 3 (final `CP0` verification, audited commit `f7f1a1a`): Steers 14–18 verified closed by Claude Fable; no new steers. Six notes for `CP1` are recorded in the log (not steers). O.J.R. cleared `CP0` and unlocked `CP1` on 2026-12-01.*

*Pass 4 (`CP1`, audited commit `7888654`): Steers 19–24 opened with auditor tags (standing unless O.J.R. overrides). Go / Pivot / Kill decision pending with O.J.R.*

*O.J.R. decision (2026-12-01): gate rule from `docs/audit/HANDOFF_CP0_R3.md` §3 endorsed. The Kill Gate 0 λ₂ band applies to the pre-registered `discrete` null; `factorial` is gated on permutation FWER, with λ₂ and per-stratum N reported as diagnostics.*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Oracle-Fail A removes two safeguards at once; neither is shown necessary (same shape in B) | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 2 | 1 | `[BLOCKING]` before any unmasked or segmental-duplication-prone arm | MH cap returns long homology as `m = 50` with a homologous flank | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 3 | 1 | `[BLOCKING]` before PCAWG indels; `[WORDING]` if `CP1` is restricted to SVs with span well above 50 bp | Canonicalizer not shift-invariant when MH ≥ deletion span | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 4 | 1 | `[BLOCKING]` | `exact_mh_counter_delta_m = 0.0` is a hard-coded literal | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 5 | 1 | `[BLOCKING]` | 31 donors have aliquots in both `DEV` and `VAL_DEV`; dedup keys on aliquot, not donor | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 6 | 1 | `[BLOCKING]` | Split protocol silent on cross-split cells, chrX/Y and inter-chromosomal junctions | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 7 | 1 | `[WORDING]` | Kill Gate 0 cannot fail when a safeguard is removed; small-N λ₂ missing from `ROADMAP.md` | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 8 | 1 | `[WORDING]` | Strata `{0,1,2,3+}` and GC quartiles deviate from the blueprint without a stated deviation | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 9 | 1 | `[BLOCKING]` before any class label is used as a `CP1` claim; `[WORDING]` for `CP0` | Non-B classifier mislabels patterns the controls never test | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 10 | 1 | `[WORDING]` | H-DNA control and RNAfold comparator described more strongly than measured | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 11 | 1 | `[WORDING]` | `p_adj` magnitudes are tail extrapolations; pass thresholds sit on observed values; handoff misquote | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 12 | 1 | `[WORDING]` | Small overstatements in null/oracle descriptions | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 13 | 1 | `[WORDING]` now, precondition for `CP1` | Canonicalizer covers deletion-type orientation only | `VERIFIED_CLOSED (Fable)` | `220d85a` |
| 14 | 2 | `[BLOCKING]` before any `factorial` result is interpreted in `CP1` | `weft factorial` cannot see a complete-separation pattern; no positive control or oracle-fail arm in that mode | `VERIFIED_CLOSED (Fable)` | `f7f1a1a` |
| 15 | 2 | `[WORDING]` | Artifact says `kill_gate_0_pass: false`; the tail-strata explanation of `factorial` λ₂ is not supported; O.J.R. to decide whether the λ₂ band applies to `factorial` | `VERIFIED_CLOSED (Fable)` | `f7f1a1a` |
| 16 | 2 | `[BLOCKING]` before the function gates any real data file | `assign_junction_split()` returns `DEV` when no donor ID is given (TCGA, mouse) | `VERIFIED_CLOSED (Fable)` | `f7f1a1a` |
| 17 | 2 | `[WORDING]` | Null panels almost never sample the `m = 4` and `m = 5+` strata | `VERIFIED_CLOSED (Fable)` | `f7f1a1a` |
| 18 | 2 | `[WORDING]` | Handoff misquote, docstring mismatch, end-swap orientation convention, GG/CC labelled `TRANS_ID_MH` | `VERIFIED_CLOSED (Fable)` | `f7f1a1a` |
| 19 | 4 | `[BLOCKING]` before Gate 1 is used to justify a rescope or any Non-B claim; `[WORDING]` otherwise | Gate 1 "STRONG PASS" not supported: saturated contrasts, no anti-diagonal enrichment, repeat-driven, GM15851 unreported | `OPEN` | — |
| 20 | 4 | `[BLOCKING]` before it is used to justify a rescope or any claim; `[WORDING]` otherwise | eccDNA-vs-background "partial positive" not interpretable; "identical #1 pair" false; no mappability filter | `OPEN` | — |
| 21 | 4 | `[WORDING]` | Gate 2B ran on substitute datasets; missing files, group selection asymmetry, unexplained data file | `OPEN` | — |
| 22 | 4 | `[WORDING]`; `[BLOCKING]` before any re-test of Gate 2A or reuse of the SV BEDPE arm | Gate 2A is a weak test: 113–139 HRD donors, SBS3-only labels, doubtful BEDPE coordinates, uncalibrated L=24 arm | `OPEN` | — |
| 23 | 4 | `[BLOCKING]` | `eccdna_manifest.json` and several handoff numbers have no generating script | `OPEN` | — |
| 24 | 4 | `[WORDING]` | Sealed MAF/BEDPE rows are parsed before the split check (nothing retained) | `OPEN` | — |
