# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Chimera`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits were defined, generated deterministically by [`pilot/build_cp0_splits.py`](../pilot/build_cp0_splits.py) (strictly metadata-only: aliquot IDs, filenames, chromosome partitions — zero inspection of variant coordinates or biological signal), and SHA256-hashed during **`CP0`**. **`VAULT_FINAL` MUST remain untouched until `CP3` is explicitly signed off.**

## Locked Split Architecture (`SPLIT_SEED = "WEFT-Chimera-CP0-20261201"`)

Double-disjointness guarantee: `VAULT_FINAL` is strictly disjoint from `DEV` and `VAL_DEV` on **BOTH** genomic coordinates (all 11 even autosomes) **AND** cancer cohorts (100% of TCGA-PCAWG donors, 100% of Mouse CircleBase V2).

- **`DEV` (Open at CP0/CP1):**
  - **Chromosomes (5 odd autosomes, ~926 Mb / 32.2%):** `chr1, chr3, chr5, chr7, chr9`
  - **PCAWG Consensus SVs & Indels:** 65% deterministic SHA256 fold of **ICGC-PCAWG** (`1,267` SV aliquots) restricted to `DEV` chromosomes.
  - **S1-END-seq (`GSE204808`):** 1-bp cleavage events restricted to `DEV` chromosomes.
  - **CircleBase V2 & Long-Read CReSIL:** Human Tumor vs. Matched Normal & CReSIL junctions restricted to `DEV` chromosomes.
- **`VAL_DEV` (Open CP1–CP3 for internal replication & audit follow-ups):**
  - **Chromosomes (6 odd autosomes, ~540 Mb / 18.8%):** `chr11, chr13, chr15, chr17, chr19, chr21`
  - **PCAWG Consensus SVs & Indels:** Remaining 35% deterministic SHA256 fold of **ICGC-PCAWG** (`659` SV aliquots) restricted to `VAL_DEV` chromosomes.
  - **S1-END-seq / CircleBase V2 / CReSIL:** Restricted to `VAL_DEV` chromosomes.
- **`VAULT_FINAL` (SEALED UNTIL CP3 CLEARS):**
  - **Chromosomes (all 11 even autosomes, ~1,409 Mb / 49.0%):** `chr2, chr4, chr6, chr8, chr10, chr12, chr14, chr16, chr18, chr20, chr22` (includes `chr18, chr20, chr22` for Tier-4 residual audits).
  - **PCAWG Consensus SVs:** 100% of **TCGA-PCAWG** (`822` SV aliquots) restricted to `VAULT_FINAL` chromosomes.
  - **S1-END-seq (`GSE204808`):** Restricted to `VAULT_FINAL` chromosomes.
  - **CircleBase V2 & Long-Read CReSIL:** Human `VAULT_FINAL` chromosomes + 100% of **Mouse 3.6M CircleBase V2** + held-out long-read CReSIL cohorts.

## Split Registry & SHA256 Checksums

All manifests verified via `sha256sum -c splits/SHA256SUMS.txt`.

| Split / Asset | Role | Exact File / Manifest Path | $N$ Units | Seed / Rule | SHA256 | Seal Status |
|---|---|---|---:|---|---|---|
| `DEV` | Day 1–2 smoke & rapid iteration | `splits/dev_manifest.json` | 5 chroms / 1,267 ICGC aliquots | `WEFT-Chimera-CP0-20261201` (hash < 0.65) | `017c8199b4db9e1e07e3bb752864862d8e5f8397e6eaa81b7edd517ac9a31297` | `OPEN (CP0)` |
| `VAL_DEV` | Internal replication & CP1–CP3 audit follow-ups | `splits/val_dev_manifest.json` | 6 chroms / 659 ICGC aliquots | `WEFT-Chimera-CP0-20261201` (hash ≥ 0.65) | `c040c7491befa347f8eb2bf567a6c271d54dc782ed3e31632a72a5faa12dfc14` | `OPEN (CP1+)` |
| `VAULT_FINAL` | Single-shot untouched final confirmation | `splits/vault_final_manifest.json` | 11 even chroms / 822 TCGA aliquots | All even autosomes + 100% TCGA + Mouse | `12fd5932edbde4990473452267814648cfa6aada31270a60938c75ad70105281` | **`SEALED (UNLOCK ONLY POST-CP3)`** |
| `GSE204808` | S1-END-seq GEO supplementary file inventory | `splits/gse204808_filelist.json` | 110 files | NCBI GEO HTTPS metadata snapshot | `8a7cafd581eb11ee230d445e6884893c39174915391323a0dc55aebea34b461f` | `METADATA ONLY` |

## Verified Stage-1 Public Dataset Endpoints
- **PCAWG Consensus SVs (ICGC, 4.58 MB, staged read-only at `~/data/weft_shared/pcawg/consensus_sv/`):**
  `https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.icgc.public.tgz`
- **PCAWG Consensus SVs (TCGA, 3.13 MB, SEALED in `VAULT_FINAL`):**
  `https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/final_consensus_sv_bedpe_passonly.tcga.public.tgz`
- **PCAWG Consensus Indels & References (already cached read-only, zero re-download):**
  `~/data/weft_shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`, `~/data/weft_shared/pcawg/hg19.fa.gz`, `~/data/weft_shared/hg38.fa.gz`
- **S1-END-seq (`GSE204808`, HTTP 200 OK):**
  `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE204nnn/GSE204808/suppl/` (individual GSM `.bw` files fetched selectively in CP1, well under 15 GB local cap)
- **CircleBase V2 (HTTP 200 OK):**
  `http://circlebasev2.beyondthe.top:580/` & `https://github.com/leishenggit/CircleBase2`
- **Long-Read CReSIL:**
  `https://github.com/visanuwan/cresil` & NCBI BioProject `PRJNA806866`

## Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
