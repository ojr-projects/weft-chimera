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
