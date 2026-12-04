# Post-Kill Reflections: Beyond WEFT — Direct Polθ/TMEJ Junction Biomarkers & eccDNA Biogenesis

> **Context:** Written after `WEFT-Chimera` was cleanly killed and archived at `CP1` ([`KILL_REPORT.md`](../KILL_REPORT.md)). This note steps outside the WEFT framework entirely to ask two broader questions:
> 1. **Who already has good methods** for (a) base-pair-resolution Polθ/TMEJ patient selection and (b) eccDNA junction biogenesis?
> 2. **Is there genuine, unfilled scope for a general computational method** here — and what would make it actually work (or fail)?

---

## 1. Why WEFT Was the Wrong Mathematical Tool for This Biology

`WEFT` is a **fixed-frame, population-averaged log-linear epistasis scanner**. It excels when every molecule shares an exact 1-bp biophysical coordinate frame (e.g., splice donors, TSSs, nucleosome dyads). Somatic DNA end-joining junctions violate that assumption in three ways:

1. **Variable-offset local alignment, not fixed coordinates:** Polθ scans across ~1–15 bp of resected ssDNA to find microhomology (exact *or* 1-bp-mismatched) and can copy **templated insertions (`TINS`, 3–30 bp)** from anywhere within `±50–100 bp` in either direct or inverted ("snap-back") orientation. Aligning every event onto fixed `L[-16..+15] || R[-16..+15]` columns smears variable-offset events across dozens of matrix cells.
2. **WEFT had to throw away the strongest per-event signals:** To test a purely 2nd-order claim, we had to **exclude all inserted junction sequences (`INSSEQ` / `delins`)** and **trim + stratify away exact contiguous microhomology (`m`)** — discarding the two highest-SNR features of Polθ activity in a single patient.
3. **Single-patient clinical power:** A typical HRD whole genome carries only ~60–150 unique-sequence `DEL >= 12 bp`. Clinical patient selection requires **high-specificity per-junction evidence** (e.g., a 6–20 bp locally templated insertion has chance probability `< 10⁻⁴` per individual break), not a `+2–3%` population-level shift that only emerges across 5,000 pooled tumors.

---

## 2. Current Landscape (2024–2026): Who Already Has Good Methods?

### A. Polθ / TMEJ Junction Scars & POLQ-Inhibitor Patient Selection

| Tool / Group | What It Does Well | Hard Gap / Limitation |
|---|---|---|
| **`SIQ` / `SIQPlotteR`** *(van Schendel, Schimmel & Tijsterman — Leiden)* | Gold-standard base-pair dissection of DSB repair scars: exact MH, **templated insertions (`TINS`)**, snap-back priming, and tandem duplications. | Built for **targeted amplicon sequencing** around a single known cut site (e.g., cell-line reporter assays), **not** genome-wide somatic WGS/SV VCFs with clonal/subclonal VAF structure. |
| **`GRIDSS2` + `PURPLE` + `LINX`** *(Cameron, Priestley, Cuppen — Hartwig)* | Best-in-class assembly-exact somatic SV caller & derivative-chromosome interpreter. Recovers exact junction **`INSSEQ`** and **`HOMSEQ`**, and chains multi-break templated-insertion cycles. | Calls and chains SVs brilliantly, but does **not** output a calibrated **per-junction Polθ vs. c-NHEJ vs. SSA posterior** or a **subclonal-vs-clonal active-TMEJ score** for POLQi patient selection. |
| **`HRDetect`** *(Nik-Zainal)* & **`CHORD`** *(Nguyen/Cuppen)* | Well-validated pan-cancer WGS HRD classifiers using coarse genome-wide counts (`SBS3`, `ID6` MH-deletion ratio, SV deletion/TD classes). | **Proxy for a proxy:** Measures cumulative *historical* HR deficiency, not direct Polθ pathway usage right now. Blind to *BRCA* reversions unless subclonal timing is modeled, and misses HR-proficient tumors using TMEJ via other defects (e.g., replication stress, *53BP1*/*REV7*/*SHLD* loss, *POLQ* overexpression). |
| **Clinical POLQi Trials** *(`ART4215`, `ART6043`/POLKA, `RP-3467`, `GSK4524101`)* | Active Phase 1/2 clinical development (monotherapy + PARPi combos). | Patient selection still leans heavily on **`gBRCA1/2` / HRR gene panels, coarse HRD scores, and exploratory `POLQ` mRNA/IHC** (which alone correlates imperfectly with functional dependency). |

### B. eccDNA Calling & Junction Biogenesis

| Tool / Resource | What It Does Well | Hard Gap / Limitation |
|---|---|---|
| **Short-read callers** *(`Circle-Map`, `Circle_finder`, `ECCsplorer`, `nf-core/circdna`)* | High-throughput eccDNA interval calling from Circle-seq / WGS. | Short-read Circle-seq suffers from severe **phi29 RCA chimeras, linear carryover, and mappability/repeat biases**; downstream junction analysis is typically limited to raw contiguous MH histograms. |
| **Long-read callers** *(`CReSIL` / `CReSIL 2.0`, `NanoCircle`)* | Full-pass Nanopore/PacBio circular reconstruction resolving repetitive regions and complex multi-fragment circles. | Focused on **detection/reconstruction**, not calibrated statistical deconvolution of circularization repair mechanisms across cohorts. |
| **`AmpliconArchitect` / `AmpliconClassifier`** *(Bafna / Mischel)* | Gold standard for large cancer **ecDNA** (megabase oncogene amplicons) vs. BFB cycles vs. linear focal amplifications. | Focused on macro-scale copy-number graph topology rather than base-pair ligation mechanism at the circularization breakpoints (though ecDNA junctions *do* carry rich NHEJ/TMEJ/chromothripsis scars!). |
| **`CircleBase V2`** *(Wei et al., NAR Jan 2026)* | Largest curated atlas (7.4M human/mouse eccDNAs) with regulatory annotations, HOMER Order-1 motifs, and basic contiguous MH length. | Aggregation portal with Order-1 PWMs and simple MH counts; no artifact-deconvolved, mappability-controlled mechanistic junction model. |

---

## 3. Is There Real Scope for a General Method Here?

**Yes — and the two problems actually unify cleanly into a single, genuinely unfilled methodological niche**, provided we abandon fixed-position matrices and build a **per-junction generative / probabilistic alignment model**.

### The Unfilled White Space: Probabilistic Per-Junction Repair-Pathway Deconvolution

Given *any* assembly-exact two-anchor junction record $J = (L_{\text{flank}}, \text{INSSEQ}, R_{\text{flank}}, \text{span}, \text{VAF/CCF})$ — whether from **somatic indels (`delins`)**, **somatic SVs (`GRIDSS2`/`SvABA`)**, **cancer `ecDNA` amplicon junctions**, or **long-read `eccDNA` (`CReSIL`)** — compute calibrated per-event posteriors over the physical ligation pathways:

$$P(Z_J = k \mid L_{\text{flank}}, \text{INSSEQ}, R_{\text{flank}}, \text{local context}), \quad k \in \{\text{c-NHEJ},\ \text{TMEJ/Pol}\theta,\ \text{SSA/NAHR},\ \text{MMBIR},\ \text{Artifact/Repeat}\}$$

What makes this genuinely stronger than both `HRDetect`/`CHORD` and `WEFT`:

1. **Full local sequence likelihood per junction (not coarse counts and not fixed-frame matrices):**
   - **Exact + 1-bp-interrupted microhomology** (directly incorporating Li et al. *Nat Commun* 2025: scoring local gapped alignments within `±10 bp` of the break, normalized against the *exact local sequence's* chance match distribution so GC/low-complexity regions don't inflate scores).
   - **Direct & snap-back (inverted) templated insertion (`TINS`) likelihood:** Local alignment of `INSSEQ` (lengths `3–40 bp`) against `±100 bp` of both `L` and `R` on both strands, scored against an exact **local-sequence-conditioned null** (so copying a poly-A or microsatellite doesn't masquerade as Polθ!).
   - **Explicit nuisance/artifact component:** Incorporates unique mappability (`umap`), RepeatMasker homology, and local k-mer entropy directly into the mixture model so Circle-seq chimeras and *Alu–Alu* NAHR are cleanly separated rather than leaking into TMEJ calls.
2. **Attacking the *"active right now"* clinical problem via clonal vs. subclonal timing:**
   - Any bulk DNA scar is **genomic archaeology**: a *BRCA*-mutant tumor that used Polθ for years and acquired a *BRCA* reversion mutation last month still carries all its historical clonal scars.
   - Because this model assigns a **posterior Polθ probability to every individual junction** (rather than a genome-wide summary), a single WGS tumor can be split into **clonal (early/truncal, high-CCF) vs. subclonal (late/private, low-CCF)** junctions — directly testing **$\Delta_{\text{TMEJ}} = \text{TMEJ}_{\text{subclonal}} - \text{TMEJ}_{\text{clonal}}$**!
   - A tumor with high clonal TMEJ but *collapsed* subclonal TMEJ is a direct sequence-level signature of **pathway reversion / loss of POLQ dependency**; a tumor with *rising* subclonal TMEJ (even if `BRCA`-WT / HRD-low globally!) is a direct signature of **newly acquired Polθ addiction**.
3. **Why cancer `ecDNA` + long-read `eccDNA` fit naturally into the same model:**
   - Rather than chasing noisy short-read urinary/plasma Circle-seq catalogs (where apoptotic/healthy circles and RCA artifacts dominate), applying the exact same per-junction mechanistic model to **oncogene `ecDNA` closure junctions** (WGS / `AmpliconArchitect` / `GRIDSS2`) and **long-read `CReSIL` tumor vs. normal circles** asks a sharp, tractable biological question: *Which repair pathway (c-NHEJ vs. Polθ/TMEJ vs. SSA) physically ligates oncogene ecDNAs shut, and does inhibiting POLQ block ecDNA circularization/re-integration?*

---

## 4. Brutally Honest Risks & Pre-Build Reality Checks

Before ever spinning up a project around this idea, four hard constraints must be faced upfront:

1. **Input data quality is make-or-break:** PCAWG's legacy consensus MAF/BEDPE will *not* cut it (it drops `INSSEQ` on SVs and blurs `dRANGER` breakpoints). The method MUST run on **assembly-exact calls** — specifically **Hartwig Medical Foundation (`GRIDSS2`/`PURPLE`/`LINX`, ~5,000+ deep metastatic WGS tumors including post-PARPi/platinum-resistant biopsies with known *BRCA* reversions!)** or raw/re-called assembly-exact BAMs + long-read `CReSIL` / ONT cohorts. (Note: Hartwig WGS requires a standard academic data access application, though synthetic/isogenic `POLQ`-KO WGS cell-line benchmarks are publicly available on ENA/SRA.)
2. **Subclonal junction count per patient is the clinical bottleneck:** Even in deep `100×` WGS (like Hartwig), how many **subclonal** (`CCF < 0.5`) indels/SVs with `>= 5 bp` deletions or `delins` does a single tumor carry? If a reverted patient only has 5–15 late subclonal deletions/SVs, $\Delta_{\text{TMEJ}}$ will still be noisy at `N = 1` patient — **that single number (subclonal junction count per patient in metastatic WGS) should be Day-0 Kill Gate #0** before writing any model!
3. **Clinical POLQi trial ground truth is currently mostly proprietary:** Publicly, you can validate **mechanistic specificity** (`POLQ`-KO vs. WT isogenic WGS, *BRCA1/2*-deficient vs. *BRCA*-reverted metastatic tumors, `RAD51`-foci-stratified cohorts, and `PARPi`-resistant vs. sensitive lines), which is already strong enough for a high-impact methods/cancer-genomics paper — *but* direct human clinical response prediction for `ART6043` / `RP-3467` will ultimately require pharma/academic trial collaboration.
4. **Be ruthless about small `eccDNA`:** Small healthy/urinary Circle-seq eccDNA catalogs have a very poor signal-to-artifact ratio. If eccDNA is included at all, anchor it on **large cancer `ecDNA` closure junctions** and **high-confidence long-read (`CReSIL`/PacBio/ONT) circles**, never uncalibrated short-read Circle-seq vs. random genome contrasts.

---

## 5. Summary Takeaway

| Question | Honest Verdict |
|---|---|
| Did `weft-chimera` prove Polθ junction-scar patient selection is impossible? | **No** — it only showed that *pure 2nd-order epistasis in clean zero-insertion deletions after stripping exact MH* has too small a per-event effect for `N = 1` patient selection. |
| Do existing tools already solve WGS single-patient Polθ activity? | **No.** `SIQ` solves targeted amplicons; `GRIDSS2`/`LINX` gives the raw assembly-exact junctions; `HRDetect`/`CHORD` gives historical HRD proxies. Nobody has combined **exact+interrupted MH + local `TINS`/snap-back likelihood + clonal-vs-subclonal timing** into a calibrated WGS per-junction Polθ activity readout. |
| Is there scope for a real standalone method (non-WEFT)? | **Yes — with two strict prerequisites:** (1) assembly-exact `INSSEQ`/`HOMSEQ` + VAF/CCF inputs (e.g., `GRIDSS2`/`PURPLE` or `POLQ`-KO WGS), and (2) an upfront Day-0 check that individual metastatic tumors carry enough **subclonal** `delins`/SV junctions to power a reversion-sensitive "active right now" score. |
