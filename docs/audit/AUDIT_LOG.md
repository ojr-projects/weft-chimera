# Running Cross-Model Adversarial Audit Log — `WEFT-Chimera`

*Maintained by External Auditor (Claude Fable) across Checkpoints `CP0`–`CP4`, Each steer is tagged `[BLOCKING]` or `[WORDING]` by the auditor; the tag stands unless O.J.R. overrides it or marks the steer `[WAIVED — O.J.R.]`.*

---

## Pass 1 — `CP0` (2026-12-01, Auditor: Claude Fable)

- **Audited commit:** `564bcbcf686379cd4b6188b663ea9189fbdeff10`. Repo `HEAD` at audit time was `befb644`; `git diff 564bcbc HEAD` touches only `ROADMAP.md` and `docs/audit/HANDOFF_CP0.md`, and the working tree was clean, so `pilot/`, `results/` and `splits/` on disk are the audited versions.
- **Prior steers to verify:** none (first pass).
- **Tags:** each steer carries the auditor's tag, which stands unless O.J.R. overrides it. O.J.R. accepted all 13 Pass 1 tags as written on 2026-12-01; none waived.

### Auditor recommendation

Do not unlock `CP1` yet. Nothing found suggests `VAULT_FINAL` was touched, and every committed number reproduces. But one oracle-fail check does not show what the handoff says it shows (Steer 1), the canonicalizer has two defects that the `CP0` tests cannot see and that `CP1` data will hit (Steers 2–3), one reported result is hard-coded (Steer 4), and the split has two gaps that are cheap to close now and impossible to close cleanly after real data is read (Steers 5–6).

### What was verified and holds

| Check | Result |
|---|---|
| `sha256sum -c splits/SHA256SUMS.txt` | 4/4 OK |
| Aliquot lists across the three manifests | pairwise disjoint (1,267 / 659 / 822, no duplicates) |
| Chromosome lists | pairwise disjoint; 5 + 6 + 11 = all 22 autosomes |
| Hash rule in `build_cp0_splits.py:38-41,91-92` | recomputed for every ICGC aliquot; all `DEV` < 0.65, all `VAL_DEV` ≥ 0.65 |
| PCAWG tarball SHA256 on disk vs manifest `endpoints` | both match |
| TCGA tarball extracted anywhere in `~/data/weft_shared/pcawg/consensus_sv/`? | no; directory holds only the two `.tgz` files |
| Any committed script reads TCGA BEDPE contents? | no; `_list_sv_aliquots` reads member names only (`build_cp0_splits.py:44-55`) |
| `run_cp0_null_oracle.py` chromosomes loaded | `DEV` only, taken from `dev_manifest.json` (`:493-502`) |
| ICGC vs TCGA donor overlap (via `pcawg_sample_sheet.tsv`) | 0 donors |
| `results/cp0_null_oracle.json` oracle-fail block | re-derived from committed code: identical |
| `results/cp0_null_oracle.json` 300-rep null block | re-derived: identical (all fields except wall time) |
| `results/cp0_controls.json` | re-derived: unit tests and all 5 controls identical. This clears a staleness worry: the artifact (12:57) predates the last edit to `chimera_utils.py` (13:12) |
| Walsh–Hadamard basis | orthonormal by inspection and by re-run (2.2e-16); the `BLUEPRINT.md` §2B correction is right (the two centered indicators have inner product −1) |
| Canonicalizer shift-invariance, long spans | 6,000 random junctions (span 200–300 bp, 4-letter and 2-letter alphabets), brute-force equivalence classes: 0 non-invariant, 0 wrong `mh_len` |
| `RepeatMaskerIndex.query_interval` | logic correct by reading; flags 1,214/1,214 planted Alu pairs through the real code path (the builder's pool hard-codes `rmsk_any=True` at `run_cp0_null_oracle.py:198`, which is therefore harmless) |
| Handoff LOC count and ledger line references | 1,735 LOC correct; all cited line ranges point at the stated values |

### Numbered steers

**Steer 1 — Oracle-Fail A does not show that either safeguard is necessary.** Tag: `[BLOCKING]`
- Where: `pilot/run_cp0_null_oracle.py:353-383`; handoff §3 heading "All 3 Safeguards Proven Necessary".
- The broken arm removes two safeguards at once (trimming and `m`-stratification). The safeguarded arm draws foreground and background from the same shuffled pool inside each stratum, so it is exchangeable by construction and passes whether or not trimming works.
- Auditor run on the builder's exact `fg_a` / `bg_a` (N = 500 vs 500, 500 permutations):

| Arm | Calls at 0.05 | min `p_adj` |
|---|---:|---:|
| untrimmed, unstratified (builder "broken") | 2 — (16,48), (17,49) | 2.2e-10 |
| trimmed, stratified (builder "safeguarded") | 0 | 0.80 |
| **untrimmed, stratified** | **0** | 0.14 |
| **trimmed, unstratified** | **0** | 0.81 |

- Either safeguard alone clears this test, so it proves only that at least one is needed.
- A design that does isolate trimming, using the builder's own pooled `m3` stratum (foreground `m ≥ 4`, background `m = 3`, 500 vs 500): untrimmed gives 3 calls led by (19,51) with G² = 1,363; trimmed gives 0 calls (min `p_adj` 0.996). So trimming works and is needed under the cap-3 stratification; the committed test just does not demonstrate it.
- Oracle-Fail B has the same shape (masking and stratification both change between arms; the safeguarded arm is random-vs-random). I did not run single-factor arms for B.
- To close: add single-factor arms, or replace A with a within-stratum MH-shift design, and reword the handoff and `ROADMAP.md` line 19 accordingly.

**Steer 2 — MH length cap lets long homology through as `m = 50` with a fully homologous flank.** Tag: `[BLOCKING]` before any unmasked or segmental-duplication-prone arm
- Where: `pilot/chimera_utils.py:225-253`. Each direction is capped at 50 steps separately, and the reject test is `mh_len > max_mh`.
- Auditor test, true contiguous homology 70 bp, same junction reported at different equivalent positions: left-aligned returns `mh_len = 50` with 16/16 identical bases in `L[16:32]` vs `R[16:32]`; right-aligned returns `mh_len = 50` with 16/16 identical upstream; mid positions return `None`.
- Consequence: for callers that left-align, a long-homology junction is kept, labelled `m = 50`, and carries the exact tautology that trimming is meant to remove. The output is also not shift-invariant.
- Not exercised by `CP0`: the masked pool's largest MH is 9. One of 1,214 Alu pairs landed on `m = 50`.

**Steer 3 — Canonicalizer is not shift-invariant when MH ≥ deletion span.** Tag: `[BLOCKING]` before PCAWG indels; `[WORDING]` if `CP1` is restricted to SVs with span well above 50 bp
- Where: the `s_r < e_l` guard at `pilot/chimera_utils.py:243` applies to the right extension only and starts from the caller's position.
- Auditor test, spans 1–6 bp: 116/3,000 (4-letter) and 579/3,000 (2-letter) equivalence classes return different outputs for equivalent positions.
- Concrete case, 1-bp deletion in an `A×8` run: `mh_len` is 1, 1, 2, 3, 4, 5, 6, 7 depending on which `A` the caller reports, and the trimmed `L` and `R` downstream windows are the same homopolymer offset by one base.
- Consequence: repeat-slippage indels keep tautological identity after trimming and get an arbitrary `m` stratum. `BLUEPRINT.md` Tier 2 lists ~1.5M somatic indels.
- The single hand-built unit test (`test_cp0_controls.py:76-112`) cannot detect either Steer 2 or Steer 3. A brute-force property test over random junctions would.

**Steer 4 — `exact_mh_counter_delta_m = 0.0` is a hard-coded literal.** Tag: `[BLOCKING]` (violates `AGENTS.md` §2.6)
- Where: `pilot/test_cp0_controls.py:290`; quoted in the handoff ledger as "at `exact_mh_delta_m = 0`".
- No contiguous-MH counter is run on the control. Either compute it from the planted sequences for both groups or drop the claim.

**Steer 5 — 31 donors have aliquots in both `DEV` and `VAL_DEV`.** Tag: `[BLOCKING]` (free to fix now, not after `CP1`)
- Where: `pilot/build_cp0_splits.py:91-92` hashes the aliquot ID, not the donor.
- Measured from `pcawg_sample_sheet.tsv`: `DEV` 1,267 aliquots / 1,209 donors; `VAL_DEV` 659 aliquots / 629 donors; 31 donors in both.
- The two splits use different chromosomes, so no junction is shared. But `VAL_DEV` is described as internal replication, and it is not donor-independent; donor-level labels such as HRD status are shared.
- Related: `dedup_junctions` keys on sample (`chimera_utils.py:309`), so clonal breakpoints shared by two aliquots of one donor are not collapsed.

**Steer 6 — The split protocol does not say what happens to data outside the three named cells.** Tag: `[BLOCKING]`
- Where: `splits/SPLIT_PROTOCOL.md:9-22`.
- Undefined: ICGC events on even chromosomes; TCGA events on odd chromosomes; `DEV`-fold aliquots on `VAL_DEV` chromosomes and the reverse; chrX and chrY (in no manifest); and inter-chromosomal junctions with one anchor in each of two splits.
- The last matters most for a two-locus method. A translocation between chr1 and chr2 touches a `VAULT_FINAL` chromosome from an ICGC sample. The protocol should state that any junction with an anchor on a vault chromosome is sealed.

**Steer 7 — Kill Gate 0 cannot fail when a safeguard is removed; the write-ups should not read as if it validates them.** Tag: `[WORDING]`
- Labels are flipped at random inside matched pairs (`run_cp0_null_oracle.py:257-264`), so a permutation test is calibrated whatever the sequences contain.
- Auditor runs, 60 reps each, N = 500 vs 500: untrimmed pool gives FWER 0.050 (3/60), median λ₂ 1.013; unmasked pool gives FWER 0.083 (5/60), median λ₂ 1.014. Both are indistinguishable from the committed 0.037 / 1.013 at this replicate count.
- The gate as pre-registered in `BLUEPRINT.md` §4 is met at N = 500 (11/300; the exact 95% interval is roughly 0.02–0.065). It is evidence that the WEFT permutation engine is calibrated on `L = 64` real sequence, not evidence about trimming, masking or deduplication. Those rest entirely on the oracle-fail arms (Steer 1).
- The λ₂ criterion fails in the small-N arm (median 1.090, IQR 1.076–1.104). The handoff discloses this; `ROADMAP.md` line 18 reports only the small-N FWER.

**Steer 8 — Stratification and matching differ from the blueprint without a stated deviation.** Tag: `[WORDING]`
- `BLUEPRINT.md` §2B.3 requires `m ∈ {0,1,2,3,4,5+}` as strata. Every run uses `min(mh_bin, 3)`, i.e. `{0,1,2,3+}` (`run_cp0_null_oracle.py:220,262,359,406,452`), while the docstring and handoff say "exact MH bin `m`".
- GC is matched in four fixed bins, not deciles (`:54-61`).
- In `weft discrete` the strata restrict the permutations only; the G² statistic is computed on pooled counts (`WEFT/rust/src/perm.rs:470-526`). `weft factorial` uses a stratified statistic. So the `CP0` null says nothing about `factorial`, as the builder's weakness 3 already notes. I endorse that as a `CP1` precondition.

**Steer 9 — The Non-B classifier mislabels patterns the controls never test.** Tag: `[BLOCKING]` before any class label is used as a `CP1` claim; `[WORDING]` for `CP0`
- Where: `pilot/nonb_projector.py:186-212`.
- Template cosines are far from orthogonal: `id`·`RY` = 0.577, `id`·`G4` = 0.775, `RY`·`Z` = −0.832, `WC`·`RY` = −0.577.
- Feeding pure templates to the classifier: a pure purine/pyrimidine coupling in the `trans-LR` regime is labelled `TRANS_ID_MH` (its `cos_id` is 0.577, above the 0.50 threshold, and that branch is tested first). Pure depletion of WC pairs is labelled `HDNA_RY_TRACT`; pure depletion of identity is labelled `Z_DNA_ALT_RY`.
- All five controls are pure archetypes with cosine ≥ 0.98 to their own template, so they cannot expose this. A cross-junction R/Y composition similarity would be reported as interrupted microhomology.

**Steer 10 — H-DNA control and RNAfold comparator are described more strongly than measured.** Tag: `[WORDING]`
- The control plants a 12-position homopurine or homopyrimidine tract. WEFT makes 66 calls at 0.01: the 6 planted anti-diagonal pairs (class `IDENTITY`) plus 60 others (class `HDNA_RY_TRACT`), i.e. every pair among the 12 positions. The handoff reports only "recovers anti-diagonal".
- RNAfold is not blind on it: AUROC 0.412 with p = 1.4e-6 is a significant separation in the opposite direction, caused by the tract. The assertion is one-sided (`auroc <= 0.55`, `test_cp0_controls.py:316`).
- The comparator uses default RNA energy parameters on a DNA string; the comment at `:55` says DNA parameters are used if available, but no code loads them.
- Z-DNA control has one Order-1 call at 0.05 (`p_adj` 0.038). The assertion was written at 0.01 (`:304`) and the handoff does not mention it.

**Steer 11 — Reported `p_adj` magnitudes are tail extrapolations, and several pass thresholds sit on the observed values.** Tag: `[WORDING]`
- With 500 permutations the empirical floor is 1/501. Anything smaller comes from a GPD fit to the permutation maxima (`WEFT/rust/src/gpd.rs:290-309`). The magnitudes are not comparable across runs: G² = 718 gives 2e-16 in one control and G² = 775 gives 4e-140 in another.
- Oracle-fail pass conditions depend on these magnitudes (`min_p_adj < 1e-6`, `< 1e-4`; `run_cp0_null_oracle.py:380,429`).
- Thresholds equal to or just under the observed result: A requires `>= 2` calls and observed 2; RNAfold requires AUROC `> 0.70` and observed 0.713. With one commit I cannot tell whether they were set first. Please state which were fixed in advance.
- Handoff misquote: POLQ control "`p_adj <= 4.74e-55`" is false for pair (18,50), which is 6.4e-44.

**Steer 12 — Small overstatements in the null/oracle descriptions.** Tag: `[WORDING]`
- "Strictly non-overlapping … ZERO window overlap" (`run_cp0_null_oracle.py:76,84`): tiles are unique but windows near tile edges can overlap. In the masked pool, 61 anchor pairs are closer than 64 bp and 11 closer than 32 bp, out of 100,000 anchors. No effect on results.
- Oracle-Fail C "duplicated 8x within ±10 bp": the 8 clones reuse the identical sequence row; only the metadata coordinate is offset by 0–7 bp (`:445-448`). It tests exact duplicates.
- Comment "±24 bp" at `:119` does not match the code (±16 bp plus the MH span).

**Steer 13 — Canonicalizer covers deletion-type orientation only.** Tag: `[WORDING]` now, precondition for `CP1`
- `canonicalize_breakpoint_pair` assumes a forward–forward join (`chimera_utils.py:201`); `revcomp` is defined and never used. PCAWG SVs include tandem duplications, inversions and translocations. `CP1` should either restrict to deletions and eccDNA explicitly or add orientation handling with its own shift-invariance test.

### Scope declaration

**Read in full:** `CLAUDE.md`, `AGENTS.md`, `AUDIT_STATE.md`, `ROADMAP.md`, `docs/BLUEPRINT.md`, `docs/audit/HANDOFF_CP0.md`, `docs/audit/AUDIT_LOG.md`, `pilot/chimera_utils.py`, `pilot/nonb_projector.py`, `pilot/build_cp0_splits.py`, `pilot/test_cp0_controls.py`, `pilot/run_cp0_null_oracle.py`, `results/cp0_controls.json`, `results/cp0_null_oracle.json`, `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`.

**Parsed by script, not read line by line:** `splits/dev_manifest.json`, `splits/val_dev_manifest.json`, `splits/vault_final_manifest.json`, `splits/gse204808_filelist.json`; `~/data/weft_shared/pcawg/pcawg_sample_sheet.tsv` (three columns: aliquot, donor, project).

**Read in part:** frozen `WEFT` source — `rust/src/gpd.rs:215-313`, `rust/src/perm.rs:440-549`, grep hits for summary fields, and `weft discrete --help`. `.gitignore` (grep only).

**Not read:** `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `README.md`, `LICENSE`, `pilot/__pycache__/`, the rest of the `WEFT` repo, the contents of either PCAWG tarball (hashed only, never opened), raw `hg38.fa.gz` / `hg38_rmsk.txt.gz` (accessed only through the builder's loaders, `DEV` chromosomes only), and any other directory under `~/data/weft_shared/`. I did not check whether CircleBase, CReSIL or S1-END-seq files exist on disk.

**Auditor inspection runs:** two scripts kept outside the repo in the session scratchpad (`audit_cp0_inspect.py`, `audit_cp0_controls.py`). They import the builder's modules unchanged, call the frozen `weft` binary, and write nothing inside the repo (`git status` clean afterwards). Their numbers above are auditor measurements, not builder results. One arm I ran (a null on an 8×-cloned pool) was badly designed on my side and is not reported.

**Inference, not verified:** that PCAWG project codes ending `-US` are the TCGA cohort (all 822 vault aliquots carry one; no ICGC-fold aliquot does). That ViennaRNA treats `T` as `U` (a DNA hairpin string folded as expected in a one-line check).

---

## Pass 2 — `CP0` verification (2026-12-01, Auditor: Claude Fable)

- **Audited commit:** `220d85adc48c4874239bd6791571198069a18294`. Repo `HEAD` was `a117ccd`; `git diff 220d85a HEAD` adds only `docs/audit/HANDOFF_CP0_R2.md`. Working tree clean before and after the audit.
- **Tags:** auditor tags stand unless O.J.R. overrides them. No steer is waived.

### Auditor recommendation

All 13 Pass 1 steers are verified closed at `220d85a`. The pre-registered `CP0` content holds: splits are donor- and chromosome-disjoint, `VAULT_FINAL` is untouched, the `discrete` Kill Gate 0 numbers and the single-factor oracle-fail arms reproduce exactly and now show what they claim.

Five new steers (14–18) came out of this pass. None concerns a `CP0` number; all concern tooling that `CP1` uses on its first day. Two are tagged blocking for specific `CP1` actions:
- Steer 14: `weft factorial` cannot see a complete-separation pattern, and there is no positive control or oracle-fail arm in that mode. `CP1` Gate 2 is a `factorial` analysis.
- Steer 16: `assign_junction_split()` returns `DEV` when no donor ID is passed, including for TCGA or mouse data.

My advice is that `CP0` can clear, with Steers 14 and 16 fixed before the actions they name. Under `AGENTS.md` §3 rule 4 any open steer keeps `AUDIT_DEBT` red, so O.J.R. has to choose: a short third repair round (all five are small), or an explicit decision to carry them into `CP1` as its first tasks. I would take the short repair round.

### Pass 1 steers — verification

| Steer | Status | How it was checked |
|---:|---|---|
| 1 | `VERIFIED_CLOSED` | `A1` reports all four arms; `A2` isolates trimming inside one constant stratum (untrimmed 1 call at (19,51), G² = 1,093; trimmed 0 calls); `B` holds trimming and exact `m` strata constant and changes only masking (27 calls → 0). Oracle block re-derived from committed code: identical. |
| 2 | `VERIFIED_CLOSED` | Independent test with planted homology: 1,500 junctions with 51–95 bp all return `None` at every equivalent position; 400 at exactly 50 bp and 800 at 40–49 bp are shift-invariant with correct `mh_len`. |
| 3 | `VERIFIED_CLOSED` | 6,000 short-span (1–6 bp) junctions: 0 non-invariant with the disjoint-anchor check off; all `None` with it on (default). 8,000 mid-span (20–120 bp) junctions: 0 non-invariant under the default. The `A×8` case now gives one answer (`mh_len` 7, or `None` by default). Consequence, as the handoff says: short indels are excluded from two-anchor mode. |
| 4 | `VERIFIED_CLOSED` | The literal is gone; the POLQ control now builds references, runs them through the canonicalizer and computes the MH difference (`test_cp0_controls.py:428-484`). |
| 5 | `VERIFIED_CLOSED` | Recomputed from `pcawg_sample_sheet.tsv`: 0 donors shared between any two splits, by `donor_unique_id` and by `icgc_donor_id`. Counts 1,185/1,265, 622/661, 822/822 match. Hash rule recomputed for every donor. `dedup_junctions` keys on donor. |
| 6 | `VERIFIED_CLOSED` | Protocol table covers every cell. `assign_junction_split()` run over 7,290 combinations (27 contig names squared × 5 donor classes × with/without `chr` prefix): 0 violations of "vault chromosome or TCGA donor is never `DEV`, `VAL_DEV` or `EXCLUDED`". See Steer 16 for a gap outside what Steer 6 asked. |
| 7 | `VERIFIED_CLOSED` | `ROADMAP.md:18-19` now describes the gate as permutation-engine calibration and reports small-N λ₂ = 1.0905. |
| 8 | `VERIFIED_CLOSED` | Strata are exact `m ∈ {0..5+}` × GC quartile, matching uses GC deciles, both stated. A `factorial` null was added. See Steers 15 and 17. |
| 9 | `VERIFIED_CLOSED` | The Pass 1 mislabels are fixed: pure R/Y coupling in `trans-LR` is `TRANS_RY`; −WC and −ID map to `DEPLETED_*`. ID/RY mixtures between 40:60 and 60:40 return `TRANS_OTHER`. Residual in Steer 18. |
| 10 | `VERIFIED_CLOSED` | DNA parameters are loaded (`:66`); the 66-call breakdown, the opposite-direction RNAfold result and the Z-DNA Order-1 call are all reported. |
| 11 | `VERIFIED_CLOSED` | Pass conditions use `p_emp <= 0.01` and call counts `>= 1`; no threshold depends on an extrapolated magnitude or sits on an observed value. |
| 12 | `VERIFIED_CLOSED` | Minimum anchor distance re-derived: 307 bp. `C1` and `C2` are separate; `C2` re-extracts shifted sequence from hg38. |
| 13 | `VERIFIED_CLOSED` | Independent oracle (equality of the joined product string, not the builder's base-walk): 15,000 junctions across `++`, `+-`, `-+`, `--`, 0 non-invariant, 0 wrong `mh_len`, 0 wrong windows, 0 boundary positions that fail to mismatch. Residual in Steer 18. |

### Reproduction of committed artifacts

| Artifact block | Result |
|---|---|
| `cp0_null_oracle.json` pool sizes (63,948 / 307 / 75,000 / 2,041) | identical |
| Oracle-fail suite (`A1`, `A2`, `B`, `C1`, `C2`) | identical |
| 300-rep `discrete` null and 100-rep small-N null | identical (all fields except wall time) |
| 100-rep `factorial` null | identical (all fields except wall time) |
| `cp0_controls.json` classifier, canonicalizer and all 5 controls | identical |
| `splits/SHA256SUMS.txt` | 4/4 OK |

`VAULT_FINAL`: the vault aliquot list and chromosome list are unchanged from `564bcbc`. The TCGA tarball hash still matches the manifest and the directory holds only the two `.tgz` files. No script in `pilot/` opens the TCGA tarball except `build_cp0_splits.py`, which lists member names and hashes the file.

### New steers

**Steer 14 — `weft factorial` does not see a complete-separation pattern, and no control shows the mode can fail.** Tag: `[BLOCKING]` before any `factorial` result is interpreted in `CP1`
- All oracle-fail arms and all positive controls run in `discrete`. The `factorial` mode has only a null.
- Auditor check on hg38, an `A2`-style design in `factorial` (one cell `m ≥ 4`, the other three `m = 3`, 300 per cell, untrimmed): 0 calls; top G² 34.5 at an unrelated pair. The same contrast in `discrete` gives G² above 1,000.
- Auditor synthetic check, 300 per cell, pair (19,51):

| Design | Mode | G² at (19,51) | `p_emp` |
|---|---|---:|---:|
| One cell all identical, other three all mismatched | `factorial` | 4.0 | 1.000 |
| One cell all identical, other three random | `factorial` | 217.6 | 0.002 |
| One cell 40% identical, other three random | `factorial` | 53.1 | 0.002 |
| One group all identical, the other all mismatched | `discrete` | 827.1 | 0.002 |

- So the mode works when all cells share support and collapses when cells have disjoint support. The frozen statistic sums `obs·ln(obs/exp)` only over cells where both are positive after a fixed number of IPF iterations (`WEFT/rust/src/ipf.rs:512-524`); I infer that is the cause but did not trace it.
- The direction is loss of sensitivity, not false calls: the permutation null uses the same statistic, and the `factorial` null FWER is fine. But trimmed junctions have structural zeros at (15,47) and (16,48) in every cell, and a `factorial` non-call at pairs like these says nothing.
- To close: add a `factorial` positive control and an oracle-fail arm with shared support; state how pairs with structural zeros are treated (excluded, or cross-checked per condition in `discrete`).

**Steer 15 — The committed artifact says `kill_gate_0_pass: false`, and the stated reason for the `factorial` λ₂ is not what the data show.** Tag: `[WORDING]`
- Handoff §3 and `ROADMAP.md:20` attribute median λ₂ = 1.112 to sparse `m = 4, 5+` tail strata. Auditor panels on the same pool, same matching:

| `factorial` null design | Reps | Median λ₂ |
|---|---:|---:|
| 250 per cell, exact `m` strata (builder design, new seeds) | 30 | 1.114 |
| 250 per cell, strata pooled to `m0`, `m1`, `m2+` | 30 | 1.110 |
| 250 per cell, no strata | 30 | 1.033 |
| 250 per cell, `m = 0` events only, no strata | 30 | 1.035 |
| 1,000 per cell, exact `m` strata | 12 | 1.034 |
| 1,000 per cell, no strata | 12 | 1.011 |

- Pooling the tail does not help. The inflation comes from splitting a small sample across strata in the stratified statistic at all, and it falls with N. The handoff's general point (finite-sample G², controlled by permutation) holds; the tail-strata attribution does not.
- FWER across these six panels was 6/144, consistent with 0.05.
- The handoff's forecast that `CP1` cells will hold 10³–10⁴ events is not measured. The masked arm keeps about a fifth of random pairs, and events are then split by stratum.
- The script wrote the λ₂ band for `factorial` into the pass condition (`run_cp0_null_oracle.py:697`), it failed, and the docs argue it should not count. Leaving the boolean false was honest. O.J.R. should decide explicitly whether the λ₂ band applies to `factorial`. My view: the `BLUEPRINT.md` §4 gate, read as written, is met by the `discrete` null, and λ₂ should be a reported diagnostic for `factorial` with per-stratum N beside it. The script should then encode that decision so the artifact and the docs agree.

**Steer 16 — `assign_junction_split()` returns `DEV` when no donor ID is given.** Tag: `[BLOCKING]` before the function gates any real data file
- Where: `pilot/chimera_utils.py:353,358` (`donor_id is None` is accepted).
- A TCGA junction on chr1 passed without a donor ID returns `DEV`. So does mouse chr1. `SPLIT_PROTOCOL.md` puts 100% of mouse CircleBase and the held-out CReSIL cohorts in the vault, and says the function enforces the rules; the function has no dataset argument and cannot.
- With a donor ID present the function is safe, including when the vault donor set is omitted (returns `EXCLUDED`).
- To close: make the donor ID mandatory for donor-based datasets and add a dataset or species argument, with tests for both cases.

**Steer 17 — The null panels almost never sample the long-MH strata.** Tag: `[WORDING]`
- Matching on chromosome × span bin × GC bin × `m` leaves few matched units in the tail. Eligible matched pairs for the `discrete` null: 219 at `m = 4` and 67 at `m = 5+`, out of 30,087. Eligible quads for the `factorial` null: 60 and 8 out of 14,803.
- At 250 quads per replicate the `factorial` null expects about one `m = 4` quad and 0.14 `m = 5+` quads. "Exact stratified on `m ∈ {0..5+}`" with "S = 6 strata" overstates what was exercised.
- Long MH is where the HRD/TMEJ contrast lives, so null calibration there is essentially untested. Coarser matching for the tail bins, or a tail-only null, would cover it.

**Steer 18 — Small items.** Tag: `[WORDING]`
- Handoff ledger row 4 quotes `fg_mean_mh=1.008`, `bg_mean_mh=0.985`, `mannwhitney_p=0.494`. The committed artifact has 1.027, 1.003 and 0.486 (`results/cp0_controls.json:567-570`). The difference (+0.0233) is quoted correctly.
- `run_cp0_null_oracle.py:15-16` says the `factorial` null stratifies on `m` × GC quartile; the code and artifact use `m` only (`:394`).
- Orientation, for `CP1`: the same physical `+-` junction described with its two ends swapped yields the reverse complement of the 64-mer, not the same one. The canonicalizer is invariant to position, not to which end is called L. No test maps PCAWG BEDPE strand fields to `strand_l` / `strand_r`. Both need a stated convention and a check against a known junction before non-deletion SVs are used.
- Classifier, for `CP1`: in `trans-LR` a pure GG/CC homopairing pattern is labelled `TRANS_ID_MH` (its identity cosine is 0.775, above the 0.75 threshold, and G4 is not a competitor in that regime).

### Scope declaration

**Read in full:** `docs/audit/HANDOFF_CP0_R2.md`, `AUDIT_STATE.md`, `pilot/run_cp0_null_oracle.py`, `pilot/test_cp0_controls.py`, `pilot/build_cp0_splits.py`, `splits/SPLIT_PROTOCOL.md`, `results/cp0_null_oracle.json`.

**Read in part:** `pilot/chimera_utils.py:170-528` and `pilot/nonb_projector.py:88-237` (the earlier lines were read in Pass 1; `git diff -U0` shows their only changes are the module docstring, one import and one deleted comment). `ROADMAP.md:1-40`. `results/cp0_controls.json` lines 560–574, the rest parsed by script and compared field by field against a re-run. Frozen `WEFT` source: `rust/src/ipf.rs:505-629` and `:720-829`.

**Parsed by script only:** the three split manifests; `pcawg_sample_sheet.tsv` (aliquot, donor and ICGC donor columns).

**Not read this pass:** `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `docs/BLUEPRINT.md` (read in Pass 1), `docs/audit/HANDOFF_CP0.md`, `AGENTS.md`, `CLAUDE.md` beyond what is loaded each session, `README.md`, `LICENSE`, `.gitignore`, `splits/gse204808_filelist.json`, `ROADMAP.md` from line 41, the rest of the `WEFT` repo, the contents of either PCAWG tarball (hashed only), and raw hg38 files other than through the builder's loaders on `DEV` chromosomes.

**Auditor inspection runs:** five scripts in the session scratchpad (`audit_p2_fast.py`, `audit_p2_slow.py`, `audit_p2_slow2.py`, `audit_p2_sib.py`, `audit_p2_misc.sh`). They import the builder's modules unchanged, call the frozen `weft` binary, and write nothing in the repo. `audit_p2_slow.py` crashed on a `factorial` output column name after its first three sections; `audit_p2_slow2.py` reran the remaining two. Numbers in the new steers are auditor measurements at 12–30 replicates and are indicative, not gate-grade.

**Inference, not verified:** the mechanism behind Steer 14 (read from one function, not traced). That the masked arm keeps about a fifth of random pairs is the Pass 1 measurement on the earlier pool (79% repeat overlap), not re-measured.

---

## Pass 3 — final `CP0` verification (2026-12-01, Auditor: Claude Fable)

- **Audited commit:** `f7f1a1ac8c3bb0791809b31b54a0a255c74c50ad`. Repo `HEAD` was `f7e3149`; `git diff f7f1a1a HEAD` adds only `docs/audit/HANDOFF_CP0_R3.md`. Working tree clean before the audit.
- **Scope of change since Pass 2 (`220d85a`):** four `pilot/` scripts, both result artifacts, `ROADMAP.md`, `AUDIT_STATE.md`. `splits/*` and `pilot/build_cp0_splits.py` are byte-identical to Pass 2.

### Auditor recommendation

Steers 14–18 are verified closed at `f7f1a1a`. All 18 steers across three passes are now closed, none waived, and this pass opens no new steer. From the audit side `CP0` is fully cleared and `CP1` can be unlocked. Clearing `AUDIT_DEBT` is O.J.R.'s action; I have not changed that flag.

Handoff §3 asks O.J.R. to endorse the gate rule (the λ₂ band applies to the pre-registered `discrete` null; `factorial` is gated on permutation FWER, with λ₂ and per-stratum N reported). I agree with that rule.

**O.J.R. decision (2026-12-01):** O.J.R. endorses the gate rule as stated in handoff §3. Kill Gate 0's λ₂ band applies to the pre-registered `discrete` 300-rep null; `factorial` is gated on empirical permutation FWER, with λ₂ and per-stratum N reported as diagnostics.

### Pass 2 steers — verification

| Steer | Status | How it was checked |
|---:|---|---|
| 14 | `VERIFIED_CLOSED` | Positive control in `factorial` (1,000 per cell, 40% plant in one cell, exact `m` strata) recovers the 3 planted pairs and makes exactly 3 calls at 0.01. Oracle-fail `D` runs in `factorial` with shared support (one cell 50% `m ≥ 4`, three cells 10%): untrimmed 1 call at (19,51), trimmed 0 calls. The trimmed arm is not exchangeable by construction, so it could have failed. The structural-zero policy is written in `ROADMAP.md:31`; see note 1. |
| 15 | `VERIFIED_CLOSED` | The artifact now carries three separate booleans, all true, and the `discrete` gate no longer depends on `factorial` λ₂. `ROADMAP.md:31` attributes the `factorial` λ₂ to splitting a small sample across strata; the tail-strata claim and the unmeasured `CP1` forecast are gone. |
| 16 | `VERIFIED_CLOSED` | `dataset` is a required first argument. 5,408 PCAWG chromosome × donor combinations: 0 violations. A missing or empty donor ID, omitted donor sets (all three, or just the vault set), an unknown dataset, and the old call signature all raise. `circlebase_mouse` returns `VAULT_FINAL` for every chromosome pair. A sample listed in `vault_samples` is never returned as open. See note 2. |
| 17 | `VERIFIED_CLOSED` | Dedicated tail null (`m ≥ 3`, 250 vs 250, 100 reps): FWER 5/100, median λ₂ 1.027, mean per-replicate N of 163 / 58 / 29 for `m` = 3 / 4 / 5+. Every null panel now reports its per-bin N. |
| 18 | `VERIFIED_CLOSED` | Handoff quotes match the artifact. Docstring fixed. `+U_G4` in `trans-LR` is `TRANS_G4_HOMOPAIR`. BEDPE mapper checked with an independent physical-product oracle: 16,000 same-chromosome cases over the four SV classes and 8,000 inter-chromosomal cases over all four strand pairs, 0 wrong products, 0 end-swap asymmetries. See notes 3 and 4. |

### Reproduction of committed artifacts

| Artifact block | Result |
|---|---|
| Pool sizes and minimum anchor distance | identical |
| Oracle-fail suite, all five blocks (`A1`, `A2`, `B`, `C`, `D`) | identical |
| 300-rep `discrete` null, 100-rep small-N null, 100-rep long-MH tail null | identical (all fields except wall time) |
| 100-rep `factorial` null | identical (all fields except wall time) |
| `cp0_controls.json`: classifier (19 cases), canonicalizer block, all 6 controls | identical |
| `splits/SHA256SUMS.txt` | 4/4 OK; no file under `splits/` changed since Pass 2 |

`VAULT_FINAL`: manifests unchanged, the tarball directory still holds only the two `.tgz` files, and nothing in this commit's diff reads vault data.

### Notes for `CP1` (not steers)

These do not contradict any `CP0` claim. They are things the `CP1` audit will look for.

1. **Structural-zero policy is stated, not implemented.** By its help text, the frozen binary's `--exclude-offsets` drops whole positions (every pair touching 15, 16, 47 or 48), and `--matched-offsets` with those four positions drops six pairs and their Order-1 tests. Neither excludes exactly (15,47) and (16,48). I did not test either flag. `CP1` should say which mechanism it uses and what else that removes.
2. **The held-out CReSIL sample list does not exist yet.** `SPLIT_PROTOCOL.md` puts "held-out long-read CReSIL cohorts" in the vault, but no manifest names them. `assign_junction_split("cresil_human", ...)` returns `DEV` on a DEV chromosome unless the caller passes `vault_samples`. That list needs to be fixed and hashed before any CReSIL file is opened.
3. **BEDPE coordinate base is untested.** The mapper's strand logic is right given its stated convention, which matches my recollection of PCAWG (inference, not checked against a file). Whether a BEDPE position is the last retained base or the first lost one cannot be tested until a real file is parsed. A one-base error on one end shifts R against L by one position and would leave residual identity next to the trimmed microhomology in both groups. The `CP1` handoff should show how the convention was confirmed.
4. **The builder's BEDPE unit test product-checks two of four classes.** The check is skipped when `mh_len != 0`, and the two inversion cases drew a 2 bp microhomology. `ROADMAP.md:46` says 4/4 were product-verified. The auditor check above covers all four, so the function stands; the test should force `mh_len = 0` or compare with the microhomology included.
5. **Naming and attribution.** `kill_gate_0_discrete_pass` also requires oracle-fail `D`, which is a `factorial` run. The docstring at `run_cp0_null_oracle.py:27-30` says `D` covers two contrasts; the code runs one. The "about 1.03 at 1,000 per cell" figure in `ROADMAP.md:31` is the auditor's 12-replicate measurement from Pass 2, not a builder artifact.
6. **Classifier margin.** Mixtures of identity and GG/CC homopairing between 30:70 and 70:30 return `TRANS_OTHER`. GC-rich interrupted microhomology may therefore go unlabelled; class counts in `CP1` should report `TRANS_OTHER` alongside the named classes.

### Scope declaration

**Read in full:** `docs/audit/HANDOFF_CP0_R3.md`; the complete `git diff 220d85a f7f1a1a` for `pilot/chimera_utils.py`, `pilot/nonb_projector.py`, `pilot/test_cp0_controls.py`, `pilot/run_cp0_null_oracle.py` and `ROADMAP.md`; `results/cp0_null_oracle.json` from line 17.

**Read in part:** `AUDIT_STATE.md` lines 1–37 and the steer table. `results/cp0_controls.json` was parsed by script and compared field by field against a re-run.

**Not read this pass:** unchanged regions of the four `pilot/` scripts (read in Passes 1–2), `pilot/build_cp0_splits.py` and `splits/*` (unchanged; checksums verified), `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `docs/BLUEPRINT.md`, earlier handoffs, `AGENTS.md`, `README.md`, `LICENSE`, `.gitignore`, the `WEFT` repo, the contents of either PCAWG tarball, and raw hg38 files other than through the builder's loaders on `DEV` chromosomes.

**Auditor inspection runs:** two scripts in the session scratchpad (`audit_p3_fast.py`, `audit_p3_slow.py`). They import the builder's modules unchanged, call the frozen `weft` binary, and write nothing in the repo. While appending this section, a first attempt through a shell here-document was mangled by quoting and wrote a truncated copy of this text to this file; it was removed and replaced with this version. No other file was affected.

**Inference, not verified:** the PCAWG strand convention in note 3; the flag behaviour in note 1 (from help text only).

---

## Pass 4 — `CP1` audit (2026-12-01, Auditor: Claude Fable)

- **Audited commit:** `7888654`. Repo `HEAD` was `4635772`; `git diff 7888654 HEAD` adds only `docs/audit/HANDOFF_CP1.md`. Working tree clean before the audit.
- **Prior steers to verify:** none open (all 18 closed at `f7f1a1a`). The six Pass 3 notes for `CP1` are checked below.
- **Tags:** auditor tags stand unless O.J.R. overrides them.

### Auditor recommendation

**Do not take Option B (rescoped Go). Follow the pre-registered rule: Option A (pivot to `Intasome-WEFT`), or Option C if O.J.R. does not want the runner-up.**

- All three `CP1` artifacts reproduce exactly from the committed code, and nothing indicates `VAULT_FINAL` or `VAL_DEV` data entered any statistic.
- Gate 2A and Gate 2B did not pass. That part of the builder's verdict is right and was reported without moving the thresholds.
- The two results Option B would be built on are the two weakest in the checkpoint. Gate 1 passes on conditions that could not fail and shows that S1 cleavage sites are microsatellites, which a trivial repeat score also detects (Steer 19). The "partial positive" on eccDNA versus background has no artifact control and its headline replication claim is wrong (Steer 20).
- "Falsified" is too strong for Gate 2. Gate 2A was a low-powered test on 113–139 HRD donors with one arm on doubtful coordinates, and Gate 2B ran on substitute datasets (Steers 21–22). The accurate summary is "did not pass a reduced test". That still triggers the pivot rule in `BLUEPRINT.md` §4 as written.
- If O.J.R. pivots, `Intasome-WEFT` needs its own `CP0` (splits, nulls, oracle-fail). Nothing locked here transfers.

### Verification of the six Pass 3 notes

| Note | Status | Evidence |
|---:|---|---|
| 1 Structural-zero exclusion | Addressed | Gate 2A runs `factorial` both full and with `--exclude-offsets` on the four boundary positions, and states the cost (246 of 2,016 pairs at L=64). Gate 2B excludes them in every arm. |
| 2 Held-out eccDNA sample lock | Partly | `splits/eccdna_manifest.json` exists, is hashed, and its vault sample list is passed to the guard. Only `DEV` sample files are on disk. But there is no script that generates it (Steer 23). CReSIL was not used. |
| 3 Coordinate base | Partly | MAF deletions: 3,154/3,154 and 14,715/14,715 exact reference matches, written by the script into the artifact. The BEDPE and Circle-Map evidence quoted in the handoff is not produced by any committed script (Steer 23), and the BEDPE handling itself is doubtful (Steer 22). |
| 4 BEDPE unit test | Addressed | The test now forces `mh_len == 0` and asserts the product for all four classes. `results/cp0_controls.json` was not regenerated after this edit; I did not re-run it this pass. |
| 5 Naming and attribution | Addressed | Docstring and `ROADMAP.md` attribution corrected. |
| 6 `TRANS_OTHER` reporting | Addressed | Present in the Gate 2A and 2B class counts. |

### Reproduction

| Artifact | Result |
|---|---|
| `results/cp1_gate1_s1endseq.json` | identical (all fields except wall time) |
| `results/cp1_gate2a_pcawg.json` | identical |
| `results/cp1_gate2b_eccdna.json` | identical |
| `splits/SHA256SUMS.txt` | 5/5 OK; the four `CP0` manifests are unchanged |

Method: the builder's modules were imported unchanged with `REPO_ROOT` pointed at a scratch directory holding a byte-identical copy of `splits/`, so results were written outside the repo.

`VAULT_FINAL` and `VAL_DEV`: Gate 2A opens only the ICGC tarball and only members belonging to `DEV` donors; the TCGA tarball is unextracted and its hash is unchanged. Gate 2B reads only the `DEV` sample lists; the 11 GSE292750 files on disk are all `DEV`. Sequences are loaded for `DEV` chromosomes only. See Steer 24 for one place where sealed rows are parsed before being discarded.

### Numbered steers

**Steer 19 — Gate 1 "STRONG PASS" is not supported; the gate conditions could not fail.** Tag: `[BLOCKING]` before Gate 1 is used to justify a rescope or any Non-B claim; `[WORDING]` otherwise
- Where: `pilot/run_cp1_gate1_s1endseq.py:294-306`; handoff §1; `ROADMAP.md` state block.
- The pass conditions require at least one call of the right class on an "anti-diagonal" (defined at `:210` as 271 of the 2,016 pairs). The contrasts are saturated, so that is automatic:

| Arm | Order-1 positions significant | Order-2 pairs at 0.01 | Significant among anti-diagonal pairs | Among all other pairs |
|---|---:|---:|---:|---:|
| GM15850, no `(TA)n` (headline) | 10/64 | 2,016/2,016 | 1.00 | 1.00 |
| KM12, no `(TA)n` | 19/64 | 1,811/2,016 | 0.91 | 0.90 |
| KM12, `(TA)n` subset | 49/64 | 1,381/2,016 | 0.59 | 0.70 |
| KM12 vs GM15850 | 34/64 | 708/2,016 | 0.28 | 0.36 |
| **GM15851, no `(TA)n`** | 0/64 | **24/2,016** | **0.00** | 0.01 |

- No arm shows anti-diagonal enrichment. The `IDENTITY` class sits on anti-diagonals in 8–10% of its calls, against 13% expected by chance. Nothing here tests mirror or cruciform geometry; it tests whether the windows differ from random genome.
- They differ because they are repeats. Fraction of foreground windows overlapping a RepeatMasker simple repeat or low-complexity region: KM12 `(TA)n` 83%, KM12 no-`(TA)n` 49%, GM15850 37%, GM15851 12%; random hg19 windows 2.3%. The background is GC-matched random genome, not repeat-matched.
- A one-line repeat score (number of distinct 3-mers in the window) separates foreground from background with AUROC 0.97, 0.76, 0.71 and 0.56 in the same four arms. The number of WEFT calls tracks the repeat fraction. Order-1 is significant in every arm except GM15851, so the signal is not zero-marginal.
- Watson–Crick: 6 of 1,381 calls in the `(TA)n` subset are `WC_CRUCIFORM` (2 on anti-diagonals), and that subset was selected by a `(TA)×6` text match. The strongest WC calls are adjacent positions, (13,14) and (50,51), which is the TA step itself. `BLUEPRINT.md` §4 asks for "E_WC dominant"; it is 0.4% of calls.
- GM15851, the second non-MSI sample, was run and is in the artifact (24 calls, none anti-diagonal, RNAfold AUROC 0.49). It appears nowhere in the handoff or `ROADMAP.md`. The gate's RNAfold condition was evaluated on GM15850 only; KM12 no-`(TA)n` fails it at 0.57, which the handoff does disclose.
- RNAfold "below random" (AUROC 0.27, p = 1e-8) is again a significant separation in the opposite direction, tested one-sidedly (`auroc <= 0.55`). Same pattern as Pass 1 Steer 10.
- To close: report GM15851; test against a repeat-matched background; add a geometry contrast (anti-diagonal versus distance-matched other pairs); restate the verdict.

**Steer 20 — The eccDNA-versus-background "partial positive" is not interpretable, and "identical #1 pair" is false.** Tag: `[BLOCKING]` before it is used to justify a rescope or any claim; `[WORDING]` otherwise
- Where: handoff §1 row 3 and §4; `ROADMAP.md` state block and changelog.
- `[45,50]` is the top pair in the long-read set at `p_adj` 0.26, i.e. not significant. In the short-read PCa set it ranks 14th of 31; the top short-read pair is `[50,51]`. The long-read set has no significant pair at all, and 0 of the 31 short-read pairs reach 0.05 there (`n_replicated_lr_fwer005: 0` in the artifact).
- Sign agreement of 24/31 has a baseline above one half: across all 1,770 tested pairs the same statistic is 54%, and 53% among clearly non-significant pairs (auditor measurement from the builder's own maps). The quoted `p = 9.4e-11` treats 496 matrix cells as independent.
- `BLUEPRINT.md` §3 specifies a within-study contrast precisely because a junction-versus-genome contrast carries library and mapping artifacts. That within-study contrast is null here (0 calls, both modes). The versus-background arm shows Order-1 significant at 26 of 64 positions (λ₁ 5.4), and 11 of its 31 pairs are adjacent positions clustered within 6 bp of the two breakpoints: composition near called breakpoints.
- No mappability filter exists in any `CP1` script. `BLUEPRINT.md` §2B.4 requires a unique-mappability primary arm, and the `CP0` handoffs said it would be staged at the start of `CP1`. Called junctions are mappable by construction and random background positions are not, which is enough to produce a versus-background signal that also recurs in another eccDNA dataset. The omission is not mentioned in the `CP1` handoff.
- Checked and not a problem: junction recurrence across samples is negligible (49,656 kept per sample versus 49,609 pooled).

**Steer 21 — Gate 2B was run on substitute datasets; the verdict should say so.** Tag: `[WORDING]`
- Pre-registered: CircleBase V2 tumour versus matched normal, replicated in long-read CReSIL. Run: GSE292750 prostate-cancer versus unrelated male controls, replicated in CircleBase `NanoCircle` sperm (1,358 junctions). The handoff gives the reason (server throttling) but the verdict table still reads as the pre-registered gate.
- 8 of 10 `DEV` PCa files and 3 of 4 male control files were used; missing files are skipped silently by `bed.exists()` (`run_cp1_gate2b_eccdna.py:67`). The handoff names one missing PCa file, not both, and not the missing control.
- Selection differs by group: all three control samples hit the top-10,000-by-split-reads cap, while five of eight PCa samples are below it (907 to 7,982 junctions). The two groups therefore differ in junction confidence.
- `data/circlebase/Multiple_Myeloma_Cell_Line.tsv.gz` is on disk and unreferenced anywhere. Please say what it was used for.

**Steer 22 — Gate 2A is a real null but a weak test; "falsified" and "immaculate calibration" overstate it.** Tag: `[WORDING]`; `[BLOCKING]` before any re-test of Gate 2A or reuse of the SV BEDPE arm
- Effective sample size: HRD events come from 113 donors in Arm 1 (top five donors supply 27% of events), 139 in Arm 3, 129 in Arm 2. Permutation is at event level, which is harmless for a null and would be anti-conservative for any positive. No minimum detectable effect is reported.
- Labels: HRD is SBS3 ≥ 500 and HRP is SBS3 = 0, nothing else (147 and 1,019 `DEV` donors, 19 dropped). The blueprint's definition also names BRCA status and ID6.
- A sanity signal worth recording: HRD deletions carry longer microhomology than HRP in both MAF arms (mean 2.10 vs 1.50, and 2.21 vs 1.53). The labels and the canonicalizer are doing something sensible there.
- Arm 2 does not show that shift (1.22 vs 1.24), which points at its coordinates. `run_cp1_gate2a_pcawg.py:357-363` takes the largest `k` up to 24 with `seq[pl-k:pl] == seq[pr:pr+k]` and shifts `pr` by it. For a blunt junction that equality holds by chance about a quarter of the time at `k = 1`, and the shift then moves R by one base and manufactures microhomology. The handoff's support for the convention is that it raises the long-MH fraction, which any homology-maximising rule would do. Duplications, inversions and translocations get no adjustment and no check.
- Arm 3 (L = 24, deletions ≥ 12 bp) is outside the pre-registration and outside everything calibrated at `CP0`, which was L = 64 only. No null or oracle-fail was run at L = 24.
- No mappability filter (see Steer 20).
- Thirteen contrasts are each tested at 0.01 with no adjustment across them. Irrelevant for a null; say so if any are ever cited.

**Steer 23 — Numbers and a split manifest with no generating script.** Tag: `[BLOCKING]` (`AGENTS.md` §2.6)
- `splits/eccdna_manifest.json` has no generator in the repo. It says the split is a SHA256 rule on the GSM ID with seed `weft-chimera-eccdna-v1`; I tried ten seed and format combinations and none reproduces the assignment. The pre-coordinate lock cannot be verified from git, because the manifest, the data loader and the results are all in one commit. File times are consistent with the claim for GSE292750 (manifest 15:58, downloads 15:59–16:02) but `NanoCircle.tsv.gz` was on disk at 15:42.
- Handoff §3.3 quotes a 7×7 match-rate matrix, SNOWMAN/BRASS counts (n = 241, 17.0%), and `mean_mh` figures for Circle-Map and NanoCircle. Handoff §1 and `ROADMAP.md` quote "raw gapped id 0.291–0.307 vs 0.275–0.277". No committed script computes any of these.
- To close: commit the manifest generator and a script that writes the coordinate-convention evidence and the gapped-identity rates to an artifact, or remove the numbers.

**Steer 24 — Sealed rows are parsed before the split check.** Tag: `[WORDING]`
- `run_cp1_gate2a_pcawg.py:215-227` reads variant type and reference-allele length for every MAF row, including ICGC rows on vault chromosomes and rows from `VAL_DEV` donors, and only then applies `assign_junction_split`. The BEDPE loop at `:343-351` likewise reads the caller column first. `SPLIT_PROTOCOL.md` says such rows are "never read or inspected".
- Nothing from those rows is retained, counted or output, so the seal holds in substance. Move the split check to the first statement in each loop so that it also holds in the letter.

### Scope declaration

**Read in full:** `docs/audit/HANDOFF_CP1.md`, `AUDIT_STATE.md`, `pilot/run_cp1_gate1_s1endseq.py`, `pilot/run_cp1_gate2a_pcawg.py`, `pilot/run_cp1_gate2b_eccdna.py`, `splits/eccdna_manifest.json`; the `git diff f7f1a1a 7888654` for `pilot/run_cp0_null_oracle.py`, `pilot/test_cp0_controls.py`, `splits/SPLIT_PROTOCOL.md`, `splits/SHA256SUMS.txt`, and the changed lines of `ROADMAP.md`.

**Parsed by script, not read line by line:** the three `results/cp1_*.json` artifacts (every block summarised and compared field by field against a re-run).

**Not read this pass:** `docs/BLUEPRINT.md` (relied on the Pass 1 reading for the gate wording quoted above), `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `AGENTS.md`, unchanged `pilot/` modules, `results/cp0_*.json` (not re-run), unchanged regions of `ROADMAP.md`, `README.md`, `LICENSE`, `.gitignore`. Raw data (BigWigs, MAF, ICGC tarball, GSE292750 BEDs, `NanoCircle.tsv.gz`, hg19/hg38 and RepeatMasker tables) was touched only through the builder's loaders on `DEV` chromosomes and `DEV` donors or samples. Not opened at all: the TCGA tarball, `Multiple_Myeloma_Cell_Line.tsv.gz`, anything under `VAL_DEV`.

**Auditor inspection runs:** three scripts in the session scratchpad (`audit_cp1_inspect.py`, `audit_cp1_repro.py`, `audit_cp1_misc.sh`). They import the builder's modules unchanged and write nothing in the repo. Extra measurements (repeat overlap, the 3-mer score, the all-pairs sign baseline, donor counts) were taken by wrapping the builder's functions during the reproduction run.

**Inference, not verified:** that Circle-Map BED column 5 is the split-read count (the builder's assumption, which matches my recollection). The "about a quarter" chance-match rate in Steer 22 is the uniform-base expectation, not measured on these junctions. The builder labels GM15850 and GM15851 as MSS lines; my recollection is that they are a Friedreich-ataxia lymphoblastoid line and a control, which would matter for interpreting the gap between them, but I did not check.
