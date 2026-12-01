# CP0 Adversarial Audit Handoff (Round 3 / Pass 3 Verification) — `WEFT-Chimera`

> **Status:** **`AUDIT_DEBT = RED — HALTED FOR PASS 3 FINAL CP0 VERIFICATION`** (Zero positive real-data discovery has been run; `VAULT_FINAL` remains strictly `SEALED`.)

---

## 1. Commit & Scope
- **Prior Audited Commit (Pass 2):** `220d85a` (Pass-1 Steers 1–13 verified closed; Pass-2 audit log committed verbatim at `dfcad66`).
- **Repair Commit for Pass 3 Verification:** `f7f1a1ac8c3bb0791809b31b54a0a255c74c50ad` (`f7f1a1a`) *(Note: subsequent commit adds this `HANDOFF_CP0_R3.md` only and changes zero code, splits, or result files.)*
- **Files Changed (`dfcad66` → `f7f1a1a`):**
  - `pilot/chimera_utils.py` (+82 LOC: `map_bedpe_to_oriented_pair()`, dataset-mandatory `assign_junction_split()`),
  - `pilot/nonb_projector.py` (+2 LOC: `TRANS_G4_HOMOPAIR` & `DEPLETED_G4` competitors in `trans-LR`),
  - `pilot/test_cp0_controls.py` (+95 LOC: `POLQ_INTERRUPTED_MH_FACTORIAL_DD`, dataset vault-seal tests, 4-class BEDPE swap/product tests, `19/19` adversarial templates),
  - `pilot/run_cp0_null_oracle.py` (+181 LOC: `oracle_fail_D_factorial_dd_shared_support`, `long_mh_tail_100rep_discrete`, per-`m`-bin `mean_N`, Steer 15 gate split & docstring fix),
  - `results/cp0_controls.json`, `results/cp0_null_oracle.json`, `ROADMAP.md`, `AUDIT_STATE.md`.
- **Explicitly Untouched Files:**
  - `/home/oliver/code/WEFT` (read-only), ALL `splits/*` (`SHA256SUMS.txt` unchanged from Pass 2), `pilot/build_cp0_splits.py`, `AGENTS.md`, `CLAUDE.md`, `docs/META_PLAN.md`, `docs/BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `docs/audit/HANDOFF_CP0.md`, `docs/audit/HANDOFF_CP0_R2.md`.
  - All `VAULT_FINAL` sequences/variants: NEVER read.

---

## 2. Steer-by-Steer Resolution Ledger (Pass 2 Steers 14–18)

| Steer | Tag | Exact Fix (`f7f1a1a`) | Artifact Proof & Line Range |
|---:|---|---|---|
| **14** | `[BLOCKING]` before `CP1` `factorial` | (1) Added `POLQ_INTERRUPTED_MH_FACTORIAL_DD` (`N = 1,000/cell`, shared support, exact `m`-stratified `weft factorial`) recovering all 3 planted pairs via `lor_diff_16`. (2) Added `oracle_fail_D_factorial_dd_shared_support` isolating `trim_mh` in `weft factorial` with shared support (`50% m>=4` vs `10% m>=4`, `N = 400/cell`, constant `m3plus`). (3) Documented structural-zero policy in `ROADMAP.md`: exclude `(15,47)`/`(16,48)` from `CP1` `factorial` max-T and cross-check per condition in `discrete`. | `results/cp0_controls.json` `L577–L626`: `3/3` targets (`g2_dd = 92.6, 48.6, 72.6`, all `p_emp = 0.0020`, `TRANS_ID_MH`, `λ₂ = 0.991`). `results/cp0_null_oracle.json` `L349–L376`: untrimmed `1` call (`p_emp = 0.0020`, `g2_dd = 56.61`, `[19,51]`) vs trimmed `0` calls (`p_emp = 0.956`, `λ₂ = 0.968`). |
| **15** | `[WORDING]` | Corrected `factorial` `λ₂ = 1.1124` attribution in `ROADMAP.md` to match Fable's empirical Steer 15 curve (finite-sample stratified $S \times 2 \times 2 \times 16$ $G^2$ overdispersion from splitting `N = 250/cell` across strata, falling to `~1.03` at `N = 1,000/cell`); removed unmeasured `10^3–10^4` forecast; split script booleans into `kill_gate_0_discrete_pass = true` (pre-registered `BLUEPRINT` §4 gate + 4 oracle-fails) and `sibling_factorial_fwer_calibrated = true` (reporting `λ₂` + `mean_n_per_cell_by_mh_bin` diagnostically). | `results/cp0_null_oracle.json` `L119–L149`, `L378–L380`; `ROADMAP.md` `L21`. |
| **16** | `[BLOCKING]` before gating real data | Made `dataset` a mandatory parameter of `assign_junction_split()` (`VALID_DATASETS`): `circlebase_mouse` always returns `VAULT_FINAL`; `pcawg_sv`/`pcawg_indel` raise `ValueError` if `donor_id` or donor sets are omitted; `cresil_human` supports `vault_samples` sealing held-out samples on any chromosome. | `pilot/chimera_utils.py:310–380`; `pilot/test_cp0_controls.py:282–296`; `results/cp0_controls.json` `L43–L45` (`steer16_missing_donor_raises: true`). |
| **17** | `[WORDING]` | Added dedicated **100-rep Long-MH Tail Null (`m >= 3`, `N = 250 vs 250`, coarser `chrom × GC_quartile × exact m ∈ {3,4,5+}` matching)** AND added exact `mean_n_fg_per_mh_bin` / `mean_n_per_cell_by_mh_bin` reporting to every null panel. | `results/cp0_null_oracle.json` `L94–L118`: `FWER@0.05 = 0.0500` (`5/100`), `median λ₂ = 1.0265`, `mean_N = {m3: 163.3, m4: 57.9, m5+: 28.8}`. Also `L28`, `L66`, `L128`. |
| **18** | `[WORDING]` | (a) Fixed `POLQ` quotes verbatim from artifact (`fg_mean_mh = 1.027`, `bg_mean_mh = 1.003`, `delta_m = +0.0233`, `p = 0.486`, `cp0_controls.json` `L570–L575`). (b) Fixed `run_cp0_null_oracle.py:16–18` docstring (`factorial` stratifies on exact `m ∈ {0..5+}`). (c) Added `TRANS_G4_HOMOPAIR`/`DEPLETED_G4` to `trans-LR` (`19/19` adversarial templates exact). (d) Added `map_bedpe_to_oriented_pair()` with lexicographic canonical end-ordering + exact PCAWG BEDPE 4-class strand mapping tested for end-swap invariance and physical product match across `DEL/DUP/h2hINV/t2tINV`. | `pilot/chimera_utils.py:271–308`; `pilot/nonb_projector.py:189–199`; `results/cp0_controls.json` `L20–L31`, `L46`, `L570–L575`. |

---

## 3. Decision Point for O.J.R. (Steer 15)
Per Steer 15, `pilot/run_cp0_null_oracle.py` encodes Fable's recommended split: the `BLUEPRINT.md` §4 `λ₂ ∈ [0.95, 1.05]` gate applies to the pre-registered `discrete` 300-rep null (`kill_gate_0_discrete_pass = true`, `λ₂ = 1.0111`, `FWER = 0.0367`), while `factorial` (`dd`) is gated on empirical permutation FWER (`sibling_factorial_fwer_calibrated = true`, `FWER = 0.0300`) with `λ₂` (`1.1124` at `N = 250/cell`) and per-stratum `mean_N` reported as diagnostics. Please confirm if you endorse this gate rule when clearing `CP0`.

---

## 4. Copy-Paste Prompt for Claude Fable (Pass 3 — Final `CP0` Verification)

```text
Please perform Pass 3 (final CP0 verification) read-only adversarial audit of `weft-chimera` at commit `f7f1a1a` following `CLAUDE.md` and `docs/audit/HANDOFF_CP0_R3.md`.
Verify Pass-2 Steers 14–18 directly against code and regenerated artifacts (`results/cp0_controls.json`, `results/cp0_null_oracle.json`):
(1) Steer 14: `POLQ_INTERRUPTED_MH_FACTORIAL_DD` positive control, `oracle_fail_D_factorial_dd_shared_support`, and the structural-zero policy;
(2) Steer 16: dataset-mandatory `assign_junction_split()` seals `circlebase_mouse`, raises on missing `donor_id` for `pcawg_*`, and seals held-out CReSIL samples;
(3) Steers 15, 17, 18: gate alignment + corrected `factorial` λ₂ attribution, dedicated 100-rep Long-MH Tail null (`m ∈ {3,4,5+}`), `TRANS_G4_HOMOPAIR`, and `map_bedpe_to_oriented_pair()` end-swap & strand mapping.
Update `docs/audit/AUDIT_LOG.md` with Pass 3 status and confirm whether `CP0` is now fully cleared to unlock `CP1`.
```
