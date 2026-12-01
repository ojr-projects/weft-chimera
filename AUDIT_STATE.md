# Audit State & Debt Ledger — `WEFT-Chimera`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-chimera` (`WEFT-Chimera`)
- **Current Checkpoint:** `CP0` — Design, 3-Way Splits & Real-Genome Null-Oracle Lock (`COMPLETE — AWAITING AUDIT`)
- **AUDIT_DEBT:** **`RED — HALT & REQUEST AUDIT`** *(CP0 boundary reached + core Stage-1 wrapper/eval LOC > 500 cap; halted strictly before touching any positive real-data discovery signal!)*
- **Last Audited Commit:** `NONE` *(Pending Pass 1 audit of `CP0`)*
- **Compute Target:** Local WSL2 (`<= 12T / 1h` ceiling; CP0 ran in `88.6 s` on 8 threads; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** **`SEALED`** *(All 11 even autosomes + 100% TCGA-PCAWG 822 aliquots + Mouse CircleBase V2; strictly untouched and SHA256-locked in `splits/SHA256SUMS.txt`!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) |
|---|---:|---:|
| New statistical estimators / modes since last audit | `1` *(Walsh–Hadamard $V_4$ 9-df Non-B projector over frozen `weft v1.0.0` `lor_16`)* | `2` |
| Core statistical / evaluation LOC added since last audit | `1,735` *(all `pilot/*.py` Stage-1 wrappers & CP0 null/oracle/control suites)* | `500` |
| Distinct real-data discovery / benchmark tables since last audit | `0` *(zero positive real-data discovery touched!)* | `3` |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `13` *(Pass 1, all `OPEN`)* | `1` |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`CP0`** | Design, 3-way splits (`DEV`/`VAL_DEV`/`VAULT_FINAL`) & real-genome null-oracle lock | **`AWAITING_AUDIT (RED HALT)`** | *(pending Pass 1)* | `docs/audit/HANDOFF_CP0.md` |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Go / Pivot / Kill) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 engine build, sibling-mode parity (`< 1e-8`) & E6 multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, comparators, power certificates (`W`, `MDE_80%`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Full text and evidence for each steer are in the log.)*

*Pass 1 (`CP0`, audited commit `564bcbc`): O.J.R. accepted all 13 auditor tags as written on 2026-12-01; none waived.*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Oracle-Fail A removes two safeguards at once; neither is shown necessary (same shape in B) | `OPEN` | — |
| 2 | 1 | `[BLOCKING]` before any unmasked or segmental-duplication-prone arm | MH cap returns long homology as `m = 50` with a homologous flank | `OPEN` | — |
| 3 | 1 | `[BLOCKING]` before PCAWG indels; `[WORDING]` if `CP1` is restricted to SVs with span well above 50 bp | Canonicalizer not shift-invariant when MH ≥ deletion span | `OPEN` | — |
| 4 | 1 | `[BLOCKING]` | `exact_mh_counter_delta_m = 0.0` is a hard-coded literal | `OPEN` | — |
| 5 | 1 | `[BLOCKING]` | 31 donors have aliquots in both `DEV` and `VAL_DEV`; dedup keys on aliquot, not donor | `OPEN` | — |
| 6 | 1 | `[BLOCKING]` | Split protocol silent on cross-split cells, chrX/Y and inter-chromosomal junctions | `OPEN` | — |
| 7 | 1 | `[WORDING]` | Kill Gate 0 cannot fail when a safeguard is removed; small-N λ₂ missing from `ROADMAP.md` | `OPEN` | — |
| 8 | 1 | `[WORDING]` | Strata `{0,1,2,3+}` and GC quartiles deviate from the blueprint without a stated deviation | `OPEN` | — |
| 9 | 1 | `[BLOCKING]` before any class label is used as a `CP1` claim; `[WORDING]` for `CP0` | Non-B classifier mislabels patterns the controls never test | `OPEN` | — |
| 10 | 1 | `[WORDING]` | H-DNA control and RNAfold comparator described more strongly than measured | `OPEN` | — |
| 11 | 1 | `[WORDING]` | `p_adj` magnitudes are tail extrapolations; pass thresholds sit on observed values; handoff misquote | `OPEN` | — |
| 12 | 1 | `[WORDING]` | Small overstatements in null/oracle descriptions | `OPEN` | — |
| 13 | 1 | `[WORDING]` now, precondition for `CP1` | Canonicalizer covers deletion-type orientation only | `OPEN` | — |
