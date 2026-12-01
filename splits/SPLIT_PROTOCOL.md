# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Chimera`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits were defined, generated deterministically by [`pilot/build_cp0_splits.py`](../pilot/build_cp0_splits.py) (strictly metadata-only: donor IDs, aliquot IDs, filenames, chromosome partitions — zero inspection of variant coordinates or biological signal), and SHA256-hashed during **`CP0`**. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off.**
> *Updated in CP0 Pass-1 repair (Steers 5–6): PCAWG hashing switched from `aliquot_id` to `donor_unique_id` (0 donor overlap across all 3 splits), and all cross-split, sex-chromosome, and inter-chromosomal boundary rules are explicitly defined below.*

## Locked Split Architecture (`SPLIT_SEED = "WEFT-Chimera-CP0-20261201"`)

Double-disjointness guarantee: `DEV`, `VAL_DEV`, and `VAULT_FINAL` are strictly disjoint on **BOTH** genomic coordinates (disjoint autosomes) **AND** PCAWG donors (`donor_unique_id`, 0 shared donors).

- **`DEV` (Open at CP0/CP1):**
  - **Chromosomes (5 odd autosomes, ~926 Mb / 32.2%):** `chr1, chr3, chr5, chr7, chr9`
  - **PCAWG Consensus SVs & Indels:** 65% deterministic SHA256 fold of **ICGC-PCAWG donors** (`1,185` donors / `1,265` aliquots) restricted to `DEV` chromosomes.
  - **S1-END-seq (`GSE204808`) / CircleBase V2 / Long-Read CReSIL:** Restricted to `DEV` chromosomes.
- **`VAL_DEV` (Open CP1–CP3 for internal replication & audit follow-ups):**
  - **Chromosomes (6 odd autosomes, ~540 Mb / 18.8%):** `chr11, chr13, chr15, chr17, chr19, chr21`
  - **PCAWG Consensus SVs & Indels:** Remaining 35% deterministic SHA256 fold of **ICGC-PCAWG donors** (`622` donors / `661` aliquots) restricted to `VAL_DEV` chromosomes.
  - **S1-END-seq / CircleBase V2 / CReSIL:** Restricted to `VAL_DEV` chromosomes.
- **`VAULT_FINAL` (SEALED UNTIL CP3 CLEARS):**
  - **Chromosomes (all 11 even autosomes, ~1,409 Mb / 49.0%):** `chr2, chr4, chr6, chr8, chr10, chr12, chr14, chr16, chr18, chr20, chr22` (includes `chr18, chr20, chr22` for Tier-4 residual audits).
  - **PCAWG Consensus SVs:** 100% of **TCGA-PCAWG donors** (`822` donors / `822` aliquots) restricted to `VAULT_FINAL` chromosomes.
  - **S1-END-seq / CircleBase V2 / Long-Read CReSIL:** Human `VAULT_FINAL` chromosomes + 100% of **Mouse 3.6M CircleBase V2** + held-out long-read CReSIL cohorts.

## Exhaustive Boundary & Cross-Split Seal Rules (Steer 6)

Enforced programmatically by `assign_junction_split()` in `pilot/chimera_utils.py`:

| Data Cell / Event Type | Status | Rule |
|---|---|---|
| `ICGC-DEV donors` × `DEV chroms` (both anchors in `DEV`) | **`DEV`** | Open for CP0/CP1 development & smoke tests. |
| `ICGC-VAL_DEV donors` × `VAL_DEV chroms` (both anchors in `VAL_DEV`) | **`VAL_DEV`** | Open for CP1–CP3 internal replication & audit follow-ups. |
| `TCGA donors` × `VAULT_FINAL chroms` (both anchors in `VAULT_FINAL`) | **`VAULT_FINAL` (`SEALED`)** | Strictly sealed until `CP3` is signed off; single-shot confirmation at `CP4`. |
| **Any junction with EITHER anchor (`chrom_L` OR `chrom_R`) on a `VAULT_FINAL` even chrom (`chr2..22`), OR from any `TCGA` donor** | **`SEALED`** | Never read or inspected prior to `CP3` sign-off (kills cross-chromosome leakage such as `chr1 ↔ chr2` in ICGC). |
| `ICGC-DEV donors` on `VAL_DEV chroms`, `ICGC-VAL_DEV donors` on `DEV chroms`, or `DEV ↔ VAL_DEV` inter-chromosomal translocations | **`EXCLUDED`** | Buffer cells discarded from Stage 1–3 so `DEV` and `VAL_DEV` remain double-disjoint (donor × locus). |
| `TCGA donors` on odd chroms, `ICGC donors` on even chroms | **`SEALED / EXCLUDED`** | Excluded from primary double-disjoint confirmation (never read before `CP3` sign-off). |
| **`chrX`, `chrY`, `chrM`, and unplaced contigs** | **`EXCLUDED`** | Excluded from all primary autosomal analyses (prevents sex-dosage confounding across cohorts). |
| **Inter-chromosomal junctions (`chrom_L != chrom_R`)** | **Same-Split Only** | Admitted to a split **only if BOTH `chrom_L` and `chrom_R` lie in that split's chromosome set** (e.g., `chr1 ↔ chr3` in `DEV`, `chr2 ↔ chr4` in `VAULT_FINAL`). |
| **Clonal breakpoint deduplication key (Steer 5)** | **`donor_unique_id`** | Deduplicate within `±32 bp` keyed by **`donor_unique_id`** (not `aliquot_id`), collapsing clonal SVs shared across multiple aliquots of the same donor. |

## Split Registry & SHA256 Checksums

All manifests verified via `sha256sum -c splits/SHA256SUMS.txt`.

| Split / Asset | Role | Exact File / Manifest Path | $N$ Units | Seed / Rule | SHA256 | Seal Status |
|---|---|---|---:|---|---|---|
| `DEV` | Day 1–2 smoke & rapid iteration | `splits/dev_manifest.json` | 5 chroms / 1,185 ICGC donors (1,265 aliquots) | `WEFT-Chimera-CP0-20261201` (`donor_unique_id` hash < 0.65) | `bcc8ae5de56574ade5eb29ef7cb23b2e6a5c18c3d7f70fd1990dd1f49649e2e9` | `OPEN (CP0)` |
| `VAL_DEV` | Internal replication & CP1–CP3 audit follow-ups | `splits/val_dev_manifest.json` | 6 chroms / 622 ICGC donors (661 aliquots) | `WEFT-Chimera-CP0-20261201` (`donor_unique_id` hash ≥ 0.65) | `7cd9c53cb9501585b4bcab02b851467add051728f5200160d63ded1655a976eb` | `OPEN (CP1+)` |
| `VAULT_FINAL` | Single-shot untouched final confirmation | `splits/vault_final_manifest.json` | 11 even chroms / 822 TCGA donors (822 aliquots) | All even autosomes + 100% TCGA + Mouse | `c42857a4d45ac059e66d8eccce50ce651272c733bca17b26e200d5697b000d0a` | **`SEALED (UNLOCK ONLY POST-CP3)`** |
| `GSE204808` | S1-END-seq GEO supplementary file inventory | `splits/gse204808_filelist.json` | 110 files | NCBI GEO HTTPS metadata snapshot | `8a7cafd581eb11ee230d445e6884893c39174915391323a0dc55aebea34b461f` | `METADATA ONLY` |
| `eccDNA` | Pre-coordinate lock for `GSE292750` (37 Circle-seq samples) & `NanoCircle` long-read split (Fable CP1 Note 2) | `splits/eccdna_manifest.json` | 37 short-read samples + 17,042 long-read rows | `weft-chimera-eccdna-v1` SHA256 sample split + chrom-disjoint long-read | `f64bf674d166b239c1eb9de954d4c65622109b7ff46d448b4ffe9140fba1d3e2` | `DEV OPEN / VAULT SEALED` |

## Verified Stage-1 Public Dataset Endpoints
- **PCAWG Consensus SVs (ICGC, 4.58 MB, staged read-only at `~/data/weft_shared/pcawg/consensus_sv/`):**
  `https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.icgc.public.tgz`
- **PCAWG Consensus SVs (TCGA, 3.13 MB, SEALED in `VAULT_FINAL`):**
  `https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.tcga.public.tgz`
- **PCAWG Consensus Indels & References (already cached read-only, zero re-download):**
  `~/data/weft_shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`, `~/data/weft_shared/pcawg/hg19.fa.gz`, `~/data/weft_shared/hg38.fa.gz`
- **S1-END-seq (`GSE204808`, HTTP 200 OK):**
  `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE204nnn/GSE204808/suppl/`
- **CircleBase V2 (HTTP 200 OK):**
  `http://circlebasev2.beyondthe.top:580/` & `https://github.com/leishenggit/CircleBase2`
- **Long-Read CReSIL:**
  `https://github.com/visanuwan/cresil` & NCBI BioProject `PRJNA806866`

## Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
