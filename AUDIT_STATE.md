# Audit State & Debt Ledger — `WEFT-Chimera`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-chimera` (`WEFT-Chimera`)
- **Current Checkpoint:** `CP0` — Design, 3-Way Splits & Real-Genome Null-Oracle Lock (`PASS-2 REPAIRS COMPLETE — AWAITING PASS-3 VERIFICATION`)
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(Pass-1 Steers 1–13 verified closed at `220d85a`; Pass-2 Steers 14–18 addressed; halted pending Claude Fable Pass-3 verification before unlocking `CP1`!)*
- **Last Audited Commit:** `f7f1a1a` *(Pass 3 — Steers 14–18 verified closed; all 18 steers closed, none open; auditor advises `CP0` clears. Clearing `AUDIT_DEBT` is O.J.R.'s action; see `docs/audit/AUDIT_LOG.md`)*
- **Compute Target:** Local WSL2 (`<= 12T / 1h` ceiling; full CP0 null/oracle suite ran in `463.7 s` on 8 threads; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** **`SEALED`** *(All 11 even autosomes + 100% TCGA-PCAWG 822 donors + 100% Mouse CircleBase V2; 0 donor overlap, strictly untouched and SHA256-locked in `splits/SHA256SUMS.txt`!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `0` *(repaired existing wrappers & controls only)* | `2` |
| Core statistical / evaluation LOC added since last audit | `360` *(net over `220d85a`: `2,717` total `pilot/*.py`)* | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` *(zero positive real-data discovery touched!)* | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `0` *(Pass 3: all 18 steers `VERIFIED_CLOSED`)* | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`CP0`** | Design, 3-way splits (`DEV`/`VAL_DEV`/`VAULT_FINAL`) & real-genome null-oracle lock | **`AWAITING_PASS_3 (RED HALT)`** | `220d85a` *(Pass 2)* | `docs/audit/HANDOFF_CP0_R3.md` |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Go / Pivot / Kill) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

*Pass 1 (`CP0`, audited commit `564bcbc`): O.J.R. accepted all 13 auditor tags as written on 2026-12-01; none waived.*

*Pass 2 (`CP0` verification, audited commit `220d85a`): Steers 1–13 verified closed by Claude Fable; Steers 14–18 opened with auditor tags (standing unless O.J.R. overrides).*

*Pass 3 (final `CP0` verification, audited commit `f7f1a1a`): Steers 14–18 verified closed by Claude Fable; no new steers. Six notes for `CP1` are recorded in the log (not steers).*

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
