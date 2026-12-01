# Stage 2: what ankylosing spondylitis summary statistics are actually available

Checked on **2026-11-17**. Every "available" entry below was verified by
listing the bucket or FTP directory, reading the file size and checksum, and
decompressing the first few kilobytes to read the real column header. No
large file has been downloaded yet.

---

## 1. Recommendation in one paragraph

Use FinnGen's own published **FinnGen R12 + UK Biobank meta-analysis of
ankylosing spondylitis** as the known answer to reproduce. Both of its inputs
are public: FinnGen R12 `M13_ANKYLOSPON` and Pan-UKBB phecode 715.2 (EUR).
FinnGen's method is the same as ours (inverse-variance weighting, Cochran's
Q). Their output file contains **each study's own β and SE next to the
meta-analysis result**. That makes the comparison variant-by-variant, and
any disagreement can be traced to the study it comes from. As an optional
second step, add MVP (European ancestry), whose AS summary statistics are now
public, to reproduce FinnGen's three-way FinnGen + MVP + UKBB
meta-analysis. Then compare the lead loci with the literature (IGAS,
Cortes et al. 2013).

---

## 2. Publicly downloadable (verified)

| # | Source | Phenotype | Cases / controls | Ancestry | Build | File size | Integrity | Notes |
|---|---|---|---|---|---|---|---|---|
| 1 | **FinnGen R12** `finngen_R12_M13_ANKYLOSPON.gz` | AS (FinnGen endpoint M13_ANKYLOSPON) | 3,838 / 353,224 | Finnish | GRCh38 | 811 MB | GCS md5 | Effect allele = `alt`. **No INFO, no N column.** |
| 2 | FinnGen R13 `finngen_R13_M13_ANKYLOSPON.gz` | same endpoint | 3,875 / 347,768 | Finnish | GRCh38 | 802 MB | GCS md5 | Released 2026-05-05. Use R12 for the validation, because the known answer uses R12. |
| 3 | **Pan-UKBB** `phecode-715.2-both_sexes.tsv.bgz` | phecode 715.2 "Ankylosing spondylitis" | 495 / 371,238 (EUR) | European | GRCh37 | 532 MB | md5 in Pan-UKBB manifest | Columns: `beta_EUR se_EUR neglog10_pval_EUR af_cases/controls_EUR low_confidence_EUR`. **No INFO, no N.** Pan-UKBB flags it `h2_z_insignificant` (underpowered). |
| 4 | **MVP**, GWAS Catalog GCST90476232 (Verma et al. 2024, *Science*) | phecode 715.2 | 1,637 / 448,993 | European | GRCh38 | 604 MB | md5 `390bd3ab…` | **`standard_error` is `#NA`**: SE must be reconstructed from the OR's 95 % CI (4 significant figures). Has an imputation `r2` column. FinnGen's manifest lists 1,665 MVP cases, so the deposited version may differ slightly from the one FinnGen used. |
| 5 | IGAS Immunochip, GCST005529 (Cortes et al. 2013, *Nat Genet*) | AS | 9,069 EUR + 1,550 EAS cases | mixed | GRCh37 | 6.7 MB | — | Immunochip only: ~129k SNPs concentrated in immune loci, not genome-wide. Useful as a **list of known loci**, not as a meta-analysis input. |
| 6 | UK Biobank WGS, GCST90474065 (2025, *Nature*) | ICD-10 M45 | 2,076 / 456,364 | non-Finnish European | GRCh38 | 3.4 GB | md5 | More UKB cases than Pan-UKBB, but **the same people**: never use together with #3 (see §5). |
| 7 | Pan-UKBB 20002 coding 1313 | self-reported AS | 1,185 / 419,276 | European | GRCh37 | 540 MB | md5 | Also UKB: same rule. |
| 8 | Other UKB GWAS in the Catalog (GCST90436654, GCST90077785, GCST90014438, GCST90558086) | various AS definitions | 413–1,493 cases | European | various | — | — | All UKB; not used (overlap). |

**Known answers (published meta-analyses) found:**

| Meta-analysis | Inputs | Summary statistics | Size | Reproducible? |
|---|---|---|---|---|
| **FinnGen R12 + UKBB** (FinnGen public release) | FinnGen R12 + Pan-UKBB 715.2 | yes, with per-study columns | 1.73 GB | **Yes: both inputs public** |
| FinnGen R12 + MVP + UKBB | + MVP all ancestries | yes | 2.16 GB | Approximately: MVP EUR is public but the case count differs, MVP AFR/AMR are not public, and the SE has to be reconstructed |
| MVP + FinnGen R12 + UKB WGS (Frontiers in Immunology 2026; GCST90994001) | 7,551 cases, 30 loci | **not deposited** | — | Loci only, from the paper |
| Brown et al. 2025, multi-ancestry (Research Square preprint; 25,645 cases, 27 new loci) | IGAS cohorts incl. Immunochip | **none found** | — | No |
| Cortes et al. 2013 (IGAS) | Immunochip | yes (#5) | 6.7 MB | Loci only |

---

## 3. Out of reach (application or not released)

| Resource | What it would add | How to get it |
|---|---|---|
| UK Biobank individual-level data | own GWAS with a custom AS definition | UK Biobank Access Management System application (fee) |
| FinnGen individual-level data | custom endpoints, e.g. a broader SpA definition | FinnGen sandbox via Findata / partner application |
| MVP non-European AS summary statistics, and MVP individual data | AFR/AMR ancestries | dbGaP (phs002453) controlled access |
| IGAS genome-wide data (e.g. Evans et al. 2011, GCST001149) | large clinically ascertained cases | no deposited summary statistics; request from IGAS |
| Brown et al. 2025 meta-analysis | largest AS GWAS to date | not deposited; request from authors |
| Estonian Biobank (ESTBB) | another European biobank | Estonian Biobank application |
| 23andMe | self-reported AS | 23andMe research collaboration application |

---

## 4. Problems found that Stage 3 must handle

1. **Genome builds differ.** FinnGen and MVP use GRCh38; Pan-UKBB and all
   our Stage 1 references use GRCh37. FinnGen lifted Pan-UKBB *up* to
   GRCh38 for its meta-analysis.
2. **Imputation quality (INFO) is not in the FinnGen or Pan-UKBB files.**
   Winkler et al. filter on it, and FinnGen itself dropped r² < 0.6. It is
   available separately:
   - FinnGen: `annotations/finnge_R12_annotated_variants_v1.gz`, **32 GB**
     (1,017 columns). It has `INFO`, `rsid`, and `b37_coord` (FinnGen's own
     GRCh37 position). It can be streamed once, keeping only those columns
     (~1–2 GB on disk).
   - Pan-UKBB: `full_variant_qc_metrics.txt.bgz`, **2.7 GB** (`info`,
     `rsid`, `high_quality`, `af_EUR`).
3. **No sample size (N) column** in FinnGen or Pan-UKBB. N per study comes
   from the manifests above (needed for the "SE vs N" diagnostic plot).
4. **MVP has no SE.** Reconstruct it from the CI, or from β and p as
   FinnGen did. The two differ in precision; to be decided in Stage 3.
5. **Different case definitions and ascertainment.** AS prevalence among
   participants: FinnGen 1.1 %, MVP 0.36 %, Pan-UKBB 0.13 %. Different
   definitions (ICD-10 M45 endpoint vs phecode 715.2) and recording
   (hospital records vs EHR) can create real between-study heterogeneity.
   Cochran's Q will show it.
6. **FinnGen is Finnish.** Its allele frequencies differ from the 1000G EUR
   reference more than other European studies do (see METHODS.md §5.2).

---

## 5. Why only one UK Biobank file can be used

Inverse-variance meta-analysis assumes the studies are **independent
samples**. Two analyses of the same UK Biobank participants, for example
Pan-UKBB 715.2 and the UKB WGS M45 GWAS, are not independent. Their errors
are correlated, so combining them double-counts the same people. That
shrinks the meta-analysis SE and produces false positives. FinnGen, MVP and
UK Biobank are independent cohorts, so each can contribute exactly one file.

---

## 6. Proposed downloads (awaiting approval)

| Set | Files | Size |
|---|---|---|
| **A. Core validation** | FinnGen R12 AS (#1), Pan-UKBB 715.2 (#3), FinnGen R12 + UKBB meta (known answer) | **3.1 GB** |
| **B. Imputation quality** | Pan-UKBB variant QC (2.7 GB); FinnGen annotations streamed once, keeping `#variant, INFO, rsid, b37_coord` | 2.7 GB stored + 32 GB streamed (~35 min at 15 MB/s), ~1–2 GB stored |
| C. Three-way extension (optional) | MVP EUR (#4), FinnGen R12 + MVP + UKBB meta | 2.8 GB |
| D. Known-loci list | IGAS Immunochip (#5) | 7 MB |
