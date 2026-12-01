# Methods

This document records every analytical choice in the pipeline, why it was
made, and the source it rests on. Where conventions differ between published
studies, it says so and states which convention is used here. Threshold
names match the keys in `config/config.yaml`.

Sections are added as each stage is built. Last updated: Stage 4.

---

## 1. Scope

- **Input:** GWAS summary statistics from several independent studies
  (biobanks or consortia), one row per variant.
- **Per-study QC:** follows Winkler et al. 2014 [1]. That paper is a protocol
  for the file-level and meta-level QC of GWAS meta-analyses (GIANT
  consortium).
- **Meta-analysis:** fixed-effect inverse-variance weighting (IVW) in
  METAL [2], with Cochran's Q and I² heterogeneity statistics.
- **Validation:** reproduce the genome-wide significant loci of a publicly
  released ankylosing spondylitis meta-analysis before applying the pipeline to any
  new phenotype.

---

## 2. Software

All software is pinned to an exact version or commit. The pins are in
`scripts/00_setup_env.sh`; the solved conda environments are in
`envs/*.lock.txt`.

| Purpose | Tool | Version / pin | Source | Citation |
|---|---|---|---|---|
| Per-study QC | Easy2 (contains EasyQC2) | 1.3.5, commit `36821a6` | github.com/winkusch/Easy2 | [1] |
| Meta-analysis | METAL | release `2020-05-05`, commit `e2253cc` | github.com/statgen/METAL | [2] |
| LD Score regression | LDSC, Python 3 port | branch `ldsc39`, commit `6c67395` | github.com/CBIIT/ldsc | [3] |
| Data handling | R 4.5.3, data.table 1.18.6.1; Python 3.12, pandas 2.2.3, numpy 2.1.3 | see lock file | conda-forge | — |
| VCF / genotype tools | bcftools 1.21, htslib 1.21, PLINK v2.0.0-a.7.13 | see lock file | bioconda | [5], [6] |
| Package manager | Miniforge (conda 26.9.4, libmamba solver) | release `26.9.4-2`, SHA-256 checked | github.com/conda-forge/miniforge | — |

### 2.1 Choice of QC package: Easy2 (EasyQC2), not GWASinspector

The brief asked for EasyQC, or GWASinspector [4] if it handles modern
imputation panels and indels better. Both were checked on 2026-11-17.

**GWASinspector** (CRAN, v1.7.4, January 2026) is designed to handle indels
and multi-allelic variants better than earlier tools [4]. On that criterion
it would be the better choice. However, its allele and allele-frequency
checks depend on prebuilt SQLite reference databases. Those were
distributed **only** through the project website (gwasinspector.com, cited
in the package vignette and paper). On 2026-11-17 that domain no longer
hosted the project; it served unrelated commercial content. No mirror was
found on CRAN, GitHub or Zenodo. Without the databases, GWASinspector's core
reference checks cannot run against a published reference. Building our own
database would mean a custom reference-construction step, which is what
using an established package is meant to avoid.

**Easy2** is the actively maintained successor of EasyQC, written by the
first author of the protocol we follow (T. Winkler, Regensburg). The
Regensburg software page states that "all functionality by EasyQC is
available in Easy2". The steps in Winkler et al. [1] therefore map directly
onto Easy2's ECF commands. Its reference allele-frequency files (1000
Genomes phase 3 v5 by population, and HRC r1.1) are still downloadable from
the authors' server. Easy2 also provides allele-aware identifiers
(`CREATECPAID`, chromosome:position:alleles) and allele harmonisation
(`HARMONIZEALLELES`), which are what indel handling needs.

*Caveats:*
- Easy2 has no separate publication. Its authors ask users to cite [1]; we
  cite [1] plus the exact commit.
- How well Easy2 handles indels and multi-allelic sites will be **checked on
  real data in Stage 3**, not assumed.

### 2.2 METAL

METAL is not packaged on conda-forge or bioconda. It is compiled from the
upstream tag `2020-05-05`. The setup script checks that the tag still
resolves to commit `e2253cc` and runs METAL's own test suite (12/12 passed
on the development machine). Two build details: CMake is held at 3.30,
because METAL's `CMakeLists.txt` declares a minimum of 3.1, which CMake 4
rejects. The build runs in a temporary directory on the Linux filesystem,
because NTFS timestamps under `/mnt/c` trigger "clock skew" warnings in
`make`.

`scripts/00_check_env.sh` also runs a **correctness check** against a hand
calculation. Two toy studies report one variant:

| | β | SE | weight w = 1/SE² |
|---|---|---|---|
| Study 1 | 0.10 | 0.05 | 400 |
| Study 2 | 0.40 | 0.10 | 100 |

The IVW estimate is β̂ = Σwᵢβᵢ / Σwᵢ = 0.16, with SE = √(1/Σwᵢ) = 0.0447.
Cochran's Q = Σwᵢ(βᵢ − β̂)² = 7.2 on 1 df, so I² = (Q − df)/Q = 86.1 %.
The same variant is also given with study 2's alleles swapped (effect allele
G, β = −0.40). METAL must align the alleles and return the same answer. If
it does not, the build is rejected.

*Why IVW:* each study is weighted by its precision, 1/SE². This gives the
minimum-variance unbiased combination when every study estimates the same
true effect (the fixed-effect assumption). Q and I² measure how far the
data depart from that assumption. METAL's `SCHEME STDERR` gives this
estimator; the default `SCHEME SAMPLESIZE` combines Z-scores weighted by √N
and does not produce an effect-size estimate [2].

### 2.3 LDSC: Python 3 port (flagged)

The reference implementation of LDSC [3] (github.com/bulik/ldsc) still
requires Python 2.7 (numpy 1.16, pandas 0.20). Python 2.7 has been
end-of-life since 2020 and is increasingly hard to install. The original
repository's README points to the NCI/CBIIT Python 3 port, which is used
here. It also powers the LDscore tool in NCI's LDlink web service.

*Caveat:* a port is not the reference implementation, and small numerical
differences are possible. **Checked in Stage 3 (§7.8):** for Pan-UKBB
715.2 our intercept and h² agree with Pan-UKBB's published LDSC estimates
within one SE, so the Python 2.7 tie-breaker was not needed. One bug was
found and worked around: the port's `munge_sumstats.py` cannot read gzipped
input (§7.7).

### 2.4 Environment reproducibility

- **Channels:** conda-forge and bioconda only, with strict channel priority.
  Anaconda's `defaults` channel is not used; this avoids its licence terms and
  mixing builds from two channels.
- **Two environments:** LDSC's pinned 2021-era numpy/pandas cannot coexist
  with the current stack, so LDSC runs in its own environment (`ldsc`).
- **R packages come only from conda.** Easy2 is installed with
  `dependencies = FALSE`, so nothing is pulled from CRAN at an unpinned
  version behind conda's back.
- **Lock files.** `envs/*.lock.txt` (`conda list --explicit --md5`) record
  every package build with its checksum, so the environment can be
  recreated exactly.
- **R is pinned to the patch version (4.5.3).** With only `r-base=4.5`, a
  fresh environment got R 4.5.3, but re-running `conda env update` on it
  re-solved to R 4.5.2. Major.minor pins are therefore not enough for the
  interpreter itself. Easy2 is force-reinstalled on every setup run, so it
  is always built under the R actually present.
- **Verified:** on 2026-11-17 the setup ran both from scratch and as a
  re-run over an existing installation. Both gave R 4.5.3, 12/12 smoke
  tests passing and no version-mismatch warnings.

---

## 3. Genome build: GRCh37 (decided at Stage 2, 2026-11-17)

Variant positions differ between genome assemblies (GRCh37/hg19 vs
GRCh38/hg38). All studies must be on **one** build before positions can be
compared.

| Data | Build |
|---|---|
| All Stage 1 references (1000G EUR AF, HapMap3 positions, LD scores, Easy2 files) | GRCh37 |
| Pan-UKBB | GRCh37 |
| FinnGen R12, MVP, GWAS Catalog harmonised files | GRCh38 |
| FinnGen's released FinnGen + UKBB meta-analysis (known answer) | GRCh38 (FinnGen lifted UKBB up) |

**Decision: harmonise to GRCh37** and lift GRCh38 studies down with UCSC
liftOver (`hg38ToHg19.over.chain.gz`, §5.4). Reason: every reference was
validated on GRCh37 (§5), and converting the studies avoids rebuilding and
re-validating the references. The known answer is compared through each
FinnGen variant's own GRCh38 → GRCh37 mapping, so the comparison is on
identical variants.

*Trade-off (flagged):* the opposite choice is equally defensible, and is
what FinnGen did. Lifting GRCh38 down loses the variants in regions that
have no GRCh37 counterpart. Stage 3 will report how many FinnGen variants
fail to lift. Lifted positions are also checked against the 1000G
reference alleles, which catches the rare cases where liftOver maps a
variant to the wrong place.

**Strand during liftover (bug found by the validation, fixed).** Some
segments are inverted between GRCh38 and GRCh37. A variant mapping into one
lands on the opposite strand, and its alleles would have to be
reverse-complemented. The first version passed liftOver a BED without
strand, so alleles were never complemented. Non-palindromic SNPs were then
caught (their alleles no longer matched 1000G), but **palindromic SNPs
matched with the effect allele reversed**, which is the strand-ambiguity
problem of §5.1 arising through liftover. The known-answer comparison
(§8.3) exposed it: the largest disagreements were C/G and A/T SNPs near the
chr6 and chr10 centromeres with opposite-sign β. Variants mapping to the
'−' strand are now dropped and counted (`lift_minus_strand`).

---

## 4. Compute environment

Development and testing machine: AMD Ryzen 7 5700G (8 cores), 32 GB RAM,
Windows 11 with WSL2 Ubuntu. Two practical constraints follow:

- **Memory.** WSL2 is limited to 50 % of host RAM unless raised in
  `.wslconfig` (see README). A summary-statistics file with ~20 M variants
  and ~10 columns uses roughly 2–4 GB in memory in R `data.table` or pandas
  with explicit column types, and more with default types. Scripts therefore
  set column types explicitly and process one study at a time.
- **Filesystem.** Large files are kept on the Linux filesystem
  (`paths.data_root`), not under `/mnt/c`. WSL2's cross-filesystem I/O is
  several times slower.

---

## 5. Reference data (Stage 1)

Scripts: `scripts/01a_download_reference.py` (download and verify),
`01b_build_af_reference.py` (build), `01c_validate_reference.py`
(validate); run all three with `scripts/01_run_reference.sh`. Every file
is checked against a published checksum (EBI `current.tree`, Zenodo, UCSC
`md5sum.txt`). The one file without a published checksum (Easy2's
frequency table) has its SHA-256 pinned in the config. The exact inputs
are listed in `results/reference/reference_MANIFEST.tsv`.

### 5.1 What the reference is for

A GWAS reports, for each variant, the effect of one allele (the *effect
allele*) relative to the other. Two studies can only be combined if their
effects refer to the same allele. The reference panel lets us detect and
correct three kinds of disagreement:

- **Allele flip (swapped coding).** Study 1 reports allele A with β = +0.1;
  study 2 reports allele G at the same SNP with β = −0.1. Both say the
  same thing. If they were averaged without aligning to a common allele,
  they would cancel. Fix: align every study to the reference's ALT allele
  and negate β when the study's effect allele is the reference's REF
  allele. (The METAL test in §2.2 shows METAL also does this internally.)
- **Strand flip.** DNA is double-stranded, and genotyping arrays sometimes
  report the opposite strand: an A/G SNP then appears as T/C. Because the
  complement of {A, G} is {T, C}, this is detectable and correctable:
  complement both alleles, then align as above.
- **Strand ambiguity (palindromic SNPs).** For an A/T or C/G SNP the
  complement of the allele pair is the same pair, so a strand flip is
  invisible from the alleles alone. The only remaining clue is allele
  frequency. If the reference says A is at 20 % and the study says A is
  at 80 %, the study is probably on the other strand. Near 50 % the clue
  disappears, which is why such SNPs are often dropped. That decision is
  made in Stage 3; the reference flags these SNPs (`PALINDROMIC`).

Allele frequency is also a general QC signal (Winkler et al. [1], the
"AF plot"). A study's reported allele frequencies should track the
reference's. A cloud of variants with f_study ≈ 1 − f_ref means mislabelled
alleles, and broad scatter suggests a population mismatch or poor
imputation.

### 5.2 Allele-frequency reference: 1000 Genomes phase 3, EUR

**Source.** 1000 Genomes phase 3 (release 20130502, v5c) sites-only VCF
[7], GRCh37, 2,504 individuals. Frequencies are the `EUR_AF` field: the
European super-population, 503 individuals (CEU, TSI, FIN, GBR, IBS).

**Why we build it ourselves rather than use Easy2's file.** Easy2's
1000G frequency file codes every indel as `I`/`D` (e.g. `10:100000554:ID`)
instead of its actual sequence. Modern summary statistics (FinnGen,
Pan-UKBB) report real sequences (`AT`/`A`). Matching them against I/D
codes discards information and cannot tell apart two indels at one
position. Easy2's HRC file has no indels at all, because HRC is a SNP-only
panel. Building from the original VCF keeps real alleles for all variants.
Easy2's file is still downloaded, as an independent check on our build
(§5.2, validation A).

**Build steps and counts** (autosomes 1–22):

| Step | Variants |
|---|---|
| Records after splitting multi-allelic sites, SNPs and indels only (structural variants dropped) | 81,646,132 |
| Dropped: monomorphic in EUR (`EUR_AF` exactly 0 or 1) | 57,515,041 |
| **Kept** | **24,131,091** (22,345,659 SNPs; 1,785,432 indels) |
| of which palindromic SNPs (A/T, C/G) | 3,438,433 (15.4 % of SNPs) |
| of which at a position shared with another record (`N_AT_POS` > 1) | 476,938 |

70 % of 1000G variants are absent from Europeans. Most are rare variants
private to other continental groups, and they carry no frequency
information for European studies.

**Validation A (agreement with Easy2).** For the 22,112,628 biallelic SNPs
present in both files, every one has consistent alleles (0 mismatches),
the maximum |ΔAF| is 0.00005 (rounding: 1000G reports AF to 4 decimals)
and r = 0.99999999. Easy2's `ea` column is always the REF allele. This
confirms the build took the right population, split multi-allelic records
correctly and kept REF/ALT the right way round.

*Caveats (flagged):*
- **FIN is part of EUR.** Finns are a founder population with some
  frequencies distinct from other Europeans. FinnGen variants will
  therefore show more allele-frequency outliers against this reference
  than other European studies, and AF-based thresholds must allow for
  that. Finnish-only frequencies would require the 1000G genotype files,
  not the sites file. Decided in Stage 3 if needed.
- **Precision.** 503 people = 1,006 chromosomes. The standard error of a
  reference frequency p is √(p(1−p)/1006), about 0.016 at p = 0.5. An
  allele at 1 % is seen only ~10 times. AF comparisons are therefore noisy
  for rare variants, and palindromic SNPs whose reference AF is
  0.4–0.6 cannot be reliably resolved.
- **Indels are not re-left-aligned** against the GRCh37 FASTA. If a study
  represents an indel differently (e.g. shifted along a repeat), it will
  not match. Stage 3 will measure the indel match rate.
- **No rsIDs.** The v5c sites VCF has `.` in its ID field throughout. The
  pipeline keys variants by `CHR:POS:REF:ALT` instead, which is also how
  modern summary statistics are keyed. rsIDs are only needed for LDSC
  (§5.3).
- **Autosomes only.** chrX needs separate handling (hemizygous males,
  sex-specific frequencies) and is out of scope for the validation.

### 5.3 LD Score regression inputs: HapMap3 SNP list and European LD scores

**Why LDSC needs these.** LD Score regression [3] regresses each SNP's
χ² statistic on its *LD score*, i.e. how much of the genome it tags. True
polygenic signal raises χ² in proportion to LD score; confounding
(population stratification, cryptic relatedness) raises it uniformly. The
regression intercept therefore estimates inflation not explained by
polygenicity. LDSC uses precomputed European LD scores and restricts the
analysis to ~1.2 M HapMap3 SNPs [8], which are well imputed in almost all
studies.

**Source.** The original Broad URLs (`data.broadinstitute.org/alkesgroup/LDSCORE/`)
returned 404 on 2026-11-17. We use the Zenodo copies of `w_hm3.snplist`
and `eur_w_ld_chr` (O. Pain, 2023; re-compressed from bz2 to gzip). They
are verified three ways:

1. **Counts.** The HapMap3 list has 1,217,311 SNPs, matching the LDSC
   tutorial log exactly.
2. **Independent mirror.** All 22 LD-score files are byte-identical
   (after decompression) to an independent copy hosted for the 2023
   Colorado IBG workshop.
3. **Build check.** Of the 1,184,461 HapMap3 SNPs with a position in the
   LD-score files, 99.73 % are found in our 1000G EUR reference at the same
   GRCh37 position with the same two alleles. 350 are found at that
   position with different alleles, and 2,855 are not found among the
   variants polymorphic in 1000G EUR. On a different build
   almost none would match. All matches are on the same strand, and the
   HapMap3 list contains no palindromic SNPs: LDSC excludes them by design.

**The MHC is excluded from the LD scores.** The LD-score files contain
1,290,028 SNPs. The LDSC tutorial's log reads 1,293,150. The difference
is exactly 3,122 SNPs at chr6:25,006,710–33,999,991, the major
histocompatibility complex (MHC). The independent mirror keeps both
versions (`6.*` with the MHC removed, `6_old.*` without). Our files match
the MHC-removed version, so the circulating LD scores exclude it.

This matters particularly for ankylosing spondylitis. Its strongest
genetic risk factor, HLA-B27, lies in the MHC and has an effect far larger
than any other locus. LDSC assumes many small effects spread across the
genome, and the MHC has extreme, long-range LD. One huge effect in such a
region distorts both the slope (heritability) and the intercept.
Excluding the MHC from LDSC is standard practice and appropriate here.
**It applies only to LDSC.** The MHC stays in the meta-analysis itself,
and HLA-B27-tagging variants are expected among the top AS hits in
Stage 4.

*Convention that varies:* MHC boundaries differ between papers, from the
"classical" MHC (~28.5–33.4 Mb, GRCh37) to the "extended" MHC
(~25–34 Mb). We use 25–34 Mb (`reference.mhc_grch37`), which matches the
region removed from the LD scores.

**LDSC needs rsIDs, our data are keyed by position.** LDSC matches SNPs
by rsID, but our reference and most modern summary statistics use
chromosome and position. `01b` therefore writes
`ldsc/hm3_GRCh37_positions.tsv.gz` (rsID, CHR, BP, A1, A2) by joining the
HapMap3 list to the positions in the LD-score files. Stage 3 will use it
to attach rsIDs to HapMap3 SNPs before running LDSC. 32,850 of the
1,217,311 HapMap3 SNPs are absent from the LD-score files. At most 3,122
of them can be MHC SNPs; why the rest are absent is not documented. LDSC
cannot use SNPs without an LD score, so this loses nothing that LDSC
would otherwise use.

### 5.4 Genome-build conversion files

The UCSC liftOver chain files for GRCh37↔GRCh38 are downloaded now, so
either direction is available once the build decision (§3) is made.

---

## 6. Studies and validation target (Stage 2)

The full survey of what is and is not publicly available on 2026-11-17,
including what needs an application, is in
`docs/stage2_data_availability.md`. Downloads and inventory:
`scripts/02a_download_sumstats.py`.

### 6.1 Validation target

The pipeline is validated by reproducing FinnGen's publicly released **FinnGen R12
+ UK Biobank inverse-variance meta-analysis of ankylosing spondylitis**
(endpoint `M13_ANKYLOSPON`; FinnGen R12 public release, file
`meta_analysis/ukbb/summary_stats/finngen_R12_M13_ANKYLOSPON_meta_out.tsv.gz`).
It was chosen over journal-published AS meta-analyses for three reasons:

1. **Both inputs are public.** Most published AS meta-analyses include
   cohorts whose data are not released (IGAS; MVP non-European; a 2026 MVP +
   FinnGen + UKB-WGS meta-analysis without deposited statistics).
2. **The answer is available variant by variant**, with each study's own
   β and SE next to the meta-analysis result. A disagreement can therefore
   be traced to one study's harmonisation or QC rather than to the
   meta-analysis itself.
3. **The method matches ours:** fixed-effect IVW with Cochran's Q,
   described in FinnGen's README (`meta_analysis/mvp_ukbb/README`).

The published literature serves as a second, biological check: the lead
loci should include the established AS loci (e.g. the MHC/HLA-B27 region,
*ERAP1*, *IL23R*), as reported by IGAS [9]. Data sources: FinnGen [10],
Pan-UKBB [11].

*Structure of the known answer:* 32,325,731 rows, which is the union of
both studies' variants, not their intersection. Rows with
`all_meta_N = 1` are present in only one study and simply repeat that
study's result. The comparison in Stage 4 therefore uses rows with
`all_meta_N = 2`.

*Known differences from FinnGen's procedure* (they will produce small,
explainable discrepancies):
- FinnGen worked in GRCh38 and lifted UKBB up; we work in GRCh37 (§3).
- FinnGen dropped FinnGen variants with imputation r² < 0.6, and dropped
  UKBB variants whose allele frequency differs from gnomAD NFE by > 0.2.
  The released FinnGen and Pan-UKBB files contain **no INFO column**, and
  the separate INFO files (FinnGen 32 GB, Pan-UKBB 2.7 GB) were **not
  downloaded at this stage** (decision 2026-11-17). Stage 3 must therefore
  either use a proxy for imputation quality or revisit that decision. This
  is a known gap relative to Winkler et al. [1], who filter on imputation
  quality.

### 6.2 Studies

| Study key | Cohort | Phenotype | Cases / controls | Build | Notes |
|---|---|---|---|---|---|
| `FINNGEN_R12` | FinnGen R12 | endpoint M13_ANKYLOSPON | 3,838 / 353,224 | GRCh38 | effect allele = `alt`; no INFO, no N |
| `PANUKBB_715_2` | UK Biobank (Pan-UKBB) | phecode 715.2, EUR | 495 / 371,238 | GRCh37 | effect allele = `alt`; has `low_confidence_EUR` flag; no INFO, no N; flagged `h2_z_insignificant` by Pan-UKBB |

**Independence.** IVW meta-analysis assumes the studies are independent
samples; overlapping participants make the meta-analysis SE too small. Only
one UK Biobank analysis is used. FinnGen (Finland) and UK Biobank (UK) do
not share participants.

**Case-definition heterogeneity (flagged).** AS prevalence differs sharply
between the two studies (FinnGen 1.1 %, UK Biobank 0.13 %), reflecting
different definitions and data sources:
- FinnGen `M13_ANKYLOSPON` is a registry endpoint: any ICD-10 M45, ICD-9
  7200 or ICD-8 7124 record in the hospital discharge or cause-of-death
  registers (from 1969); definition as listed in FinnGen's Risteys endpoint
  browser.
- Pan-UKBB phecode 715.2 maps UK Biobank hospital ICD codes to phecodes;
  shorter record coverage, and phecode controls exclude related phecodes.

Effect sizes may differ for this reason alone, and Cochran's Q will show
it. The IVW estimate is then a precision-weighted average dominated by
FinnGen, not the effect of one common phenotype. The known-answer
comparison is unaffected (same two inputs).

---

## 7. Per-study QC (Stage 3)

Run with `scripts/03_run_qc.sh`. Every threshold is a key under `qc` in
`config/config.yaml`. The Easy2 script is generated from
`config/easyqc_template.ecf`, and the exact rendered script is saved with
the results (`results/qc/easyqc/qc_rendered.ecf`). Per-study counts for
every step are in `results/qc/03_qc_report.md`.

### 7.1 Architecture: what Easy2 does, and what it does not

All QC decisions (filters, allele alignment, the reference merge, duplicate
removal, the AF/PZ/QQ diagnostics and λGC) are made by **Easy2**, the
maintained successor of EasyQC (§2.1). The commands follow the file-level
template of Winkler et al. [1] (`fileqc_1000G.ecf`) in its order. Both
studies go through **one Easy2 run with identical rules**.

Three things are done outside Easy2, for stated reasons:

1. **Reformatting** (`03a`). Each study's own column names, P-value form
   and frequency columns are mapped onto one standard layout. FinnGen is
   lifted GRCh38 → GRCh37 here, and its INFO is joined. These are format
   adapters, not QC decisions; every row lost is counted.
2. **The SE-N and λ-vs-N plots** (`03c`). Easy2 computes their ingredients,
   but its `RPLOT` cannot draw the reference lines (an identity line; λ = 1
   and 1.1) that make these plots readable.
3. **LDSC** (`03c`), which is a separate program [3].

**Two Easy2 template steps are deliberately not used**, after reading the
Easy2 source (pinned commit):
- `HARMONIZEALLELES` recodes every indel sequence to `I`/`D`, discarding
  the actual alleles (§5.2 explains why we keep them).
- `ADJUSTALLELES` accepts only single-character alleles (`A C G T I D`)
  and drops every real indel as "invalid". It also never uses allele
  frequency to resolve palindromic SNPs; it matches them at face value.

Allele alignment is instead done by **`CREATECPAID` + `MERGE`** (§7.4).
This works for SNPs and indels alike.

### 7.2 Imputation quality (INFO)

*What it catches:* an imputed genotype is a probabilistic guess, and INFO
(0–1) measures how much of the information a directly genotyped variant
would carry. At INFO 0.3 the data behave like ~30 % of the sample. The
effect estimate stays unbiased but is noisy, and a badly imputed variant
in one study makes that study's contribution to the meta-analysis
unreliable.

- **FinnGen.** Its released summary statistics have no INFO column and
  are **not** INFO-filtered. Random sampling of FinnGen's 32 GB annotation
  file (`scripts/tools/check_finngen_info_filter.py`, 40 slices, 110,652
  released variants) found 5.2 % with INFO < 0.6 (minimum 0.017). INFO was
  therefore extracted from that file (`02b`), verified against its md5.
- **Pan-UKBB.** Pan-UKBB kept only variants with INFO > 0.8 before running
  its GWAS (Pan-UKBB QC documentation [11]), so its INFO is `NA` here and
  the rule skips it.
- **Threshold `min_info` = 0.6**, FinnGen's own threshold in its
  meta-analysis, so the known-answer comparison is like-for-like. *Varies
  between papers:* Winkler's file-level template uses 0.3 (MACH r²) or 0.4
  (IMPUTE info) as a lenient first pass; 0.6–0.8 is common for final
  analyses.

### 7.3 Sanity checks and variant filters (Winkler template steps 1–2)

| Rule (config key) | Catches | Source |
|---|---|---|
| missing EA/NEA/β/SE/P/EAF | incomplete rows (in Pan-UKBB, mainly variants with no European result in its multi-ancestry file) | [1] |
| P ∉ [0,1]; SE ≤ 0, ∞ or ≥ `max_se` (10); \|β\| ≥ `max_abs_beta` (10) | corrupted values, non-converged fits; on the log-odds scale \|β\| ≥ 10 means OR > 22,000 | [1] template |
| monomorphic (EAF 0 or 1) | no information | [1] |
| MAC < `min_mac` (7) | minor allele count ≤ 6: estimates rest on a handful of people | [1] template |
| MAF < `min_maf` (0.01) | (decided 2026-11-17) common-variant analysis. With 495 UKB cases, a variant at MAF 0.5 % has ~5 copies among cases, too few for a stable logistic estimate. FinnGen's released meta-analysis used no MAF filter, so we compare on the common variants only | convention varies |
| study low-confidence flag | Pan-UKBB's own flag: minor allele count < 20 [11] | study |

### 7.4 One identifier for every variant, and allele flips

*What an allele flip is:* study A reports β = +0.2 for allele A; study B
reports β = −0.2 for allele G at the same SNP. Both describe the same
association, and averaging them as they stand would cancel it.

Easy2's **`CREATECPAID`** gives every variant the identifier
`CHR:POS:A1_A2`, with the two alleles in alphabetical order. It also
re-orients each study so that the effect allele is A1, negating β and
taking 1 − EAF whenever it swaps them. Because every study **and** the
reference are oriented the same way, flips disappear by construction. The
key includes both alleles, so it remains unique at positions with more
than one variant, and it works for indels written as sequences.

R runs with `LC_ALL=C`, so the alphabetical order inside Easy2 is the same
code-point order Python used to build the reference keys. (In some
locales, R orders strings differently.)

### 7.5 Duplicates, reference matching, multi-allelic and palindromic variants

- **Duplicates** (`CLEANDUPLICATES --strMode removeall`). The same `cpaid`
  twice in one study. The Pan-UKBB duplicates inspected were the *same
  indel listed twice in opposite directions* (e.g. `C→CTGTTT` and
  `CTGTTT→C` at one position) with different β, so at least one record is
  wrong. Winkler's template keeps the copy with the larger N, but N is
  constant within a study, so **all copies are removed**.
- **Not in the reference** (`require_in_reference`). `MERGE` on `cpaid`
  requires the same position *and* the same allele pair as a 1000G EUR
  variant. A variant that does not match cannot have its alleles or
  frequency checked, so it is removed. This includes any uncorrected
  **strand flip**: an A/G SNP reported on the other strand reads T/C, which
  is not the reference's allele pair. Both studies report alleles on the
  + strand of the genome (VCF convention), so strand flips should be rare.
  The not-in-reference count is an upper bound on them.
- **Multi-allelic positions** (`drop_multiallelic`). If a position carries
  more than one variant in the study or in the reference, `CHR:POS`-based
  tools downstream cannot tell them apart, and allele errors concentrate
  there. Removed.
- **Palindromic SNPs** (`palindromic_max_ref_maf` = 0.4; decided
  2026-11-17). For A/T and C/G SNPs the other strand gives the same allele
  pair, so a strand error cannot be seen in the alleles (§5.1). Below MAF
  0.4 a strand error would show up as EAF ≈ 1 − ref AF and be caught by the
  AF check. Between 0.4 and 0.5 the two are indistinguishable, so those SNPs
  are removed. *Varies between papers:* keep all (FinnGen's own meta), drop
  all (LDSC), or drop above a MAF cut-off, commonly 0.4–0.42.

### 7.6 Allele-frequency check (`AFCHECK`)

Each study's EAF is plotted against the reference EAF for the same allele
(`results/qc/easyqc/*AFCHECK*.png`). Correct coding gives a tight diagonal.
Swapped alleles give a cloud along EAF = 1 − ref, and a population
mismatch gives broad scatter. **Rule:** |EAF − ref AF| > 0.2 is removed in
every study (`af_outlier_max_abs_diff`; decided 2026-11-17; 0.2 is Easy2's
`numLimOutlier` default, and FinnGen used 0.2 against gnomAD NFE for UKBB).
For FinnGen, some removed variants are genuine Finnish frequency
differences rather than errors; without a Finnish reference panel the two
cannot be told apart.

### 7.7 Diagnostics

- **P vs Z (`PZPLOT`).** The P recomputed from Z = β/SE is plotted against
  the reported P. They must lie on the identity line. A deviation means the
  SE column is mislabelled or on another scale (e.g. SE of the OR rather
  than of log OR), or P comes from a different test than β/SE.
- **QQ plot.** Observed vs expected −log₁₀ P under the null.
- **λGC** = median(χ²₁) / 0.4549, reported and **not applied**
  (`--blnSuppressCorrection 1`). λ measures inflation of the whole
  distribution, and both confounding and real polygenic signal raise it.
  It is recomputed independently in `03c`, overall and excluding the MHC.
- **LDSC intercept** [3]. It separates the two causes: polygenic signal
  scales with a SNP's LD score, while confounding adds the same amount to
  every SNP (the intercept). Intercept ≈ 1 means the inflation is
  polygenicity. Input: HapMap3 SNPs with rsIDs from the Stage 1 key, MHC
  excluded (§5.3). Only `SNP A1 A2 BETA P N` are passed, because
  `munge_sumstats` silently applies INFO > 0.9 when it finds an INFO
  column. *Software note:* the CBIIT Python 3 port fails on gzipped input
  (a bytes/str error in `read_header`), so inputs are passed uncompressed.
- **SE-N plot** (Winkler et al. [1], adapted to case-control). For a
  logistic model, SE(β) ≈ 2 / √(N_eff · 2p(1−p)) with
  N_eff = 4 / (1/N_cases + 1/N_controls). Therefore
  median(1/√(2p(1−p))) / median(SE) ≈ √N_eff / 2, and each study should
  lie on the identity line. Points off the line indicate SEs on the wrong
  scale, a wrong N, or unaccounted structure.

### 7.8 Results (run 2026-11-17)

Full per-step tables: `results/qc/03_qc_report.md`. Plots:
`results/qc/easyqc/` and `results/qc/03c_SE-N_and_lambda.png`.

| | FinnGen R12 | Pan-UKBB 715.2 |
|---|---|---|
| Autosomal variants in | 20,486,239 | 28,057,486 |
| Lifted to GRCh37 (FinnGen) | 20,285,276 (99.0 %): 123,281 unmapped, 20,751 to another chromosome, 195 changed length, 56,736 to the opposite strand (§3) | — |
| Lifted position = FinnGen's own `b37_coord` | 99.96 % (19,311,677 / 19,318,687) | — |
| INFO < 0.6 removed | 1,123,839 (5.5 %) | 0 (pre-filtered upstream) |
| MAF < 0.01 removed | 9,817,115 | 12,965,091 |
| Duplicates (all copies removed) | 29,078 | 105 |
| Not in 1000G EUR | 388,934 | 123,165 |
| Multi-allelic position | 233,502 | 125,323 |
| Palindromic, ref MAF > 0.4 | 141,230 | 152,432 |
| AF outliers (\|ΔAF\| > 0.2) | 4,390 | 1,482 |
| **Variants after QC** | **8,509,248** | **9,052,941** |
| AF correlation with 1000G EUR | 0.9942 | 0.9987 |

*(Numbers after the liftover-strand fix, §3. Before the fix, FinnGen had
6,105 AF outliers. About 1,700 of them were strand-flipped palindromic
SNPs, which the AF check had partly caught without the cause being
visible.)*
| SE-N observed / expected | 0.984 | 0.993 |
| λGC (Easy2 = recomputed) | 1.082 | 1.015 |
| λGC excluding MHC | 1.068 | 1.006 |
| LDSC intercept (SE) | 1.049 (0.0125) | 1.003 (0.0061) |
| LDSC mean χ² | 1.118 | 1.006 |
| LDSC ratio (SE) | 0.41 (0.11) | uninformative (mean χ² ≈ 1) |
| LDSC observed-scale h² (SE) | 0.010 (0.002) | 0.0005 (0.0011) |

**Reading the diagnostics.**
- *Allele coding is correct in both studies.* The AF plots show no cloud
  along EAF = 1 − ref, and the P-vs-Z plots are exact identity lines.
- *Sample sizes and SE scales are correct.* Both studies lie on the
  identity line of the SE-N plot.
- *Pan-UKBB: LDSC is not informative; λGC and SE-N show no material
  inflation.* With 495 cases, h² = 0.0005 (SE 0.0011) is indistinguishable
  from zero (Pan-UKBB itself flags the heritability as non-significant) and
  mean χ² = 1.006. With no detectable slope, the intercept (1.003) only
  reproduces mean χ² and cannot separate confounding from polygenicity, so
  it is **not** evidence of absent confounding. The judgement rests on
  λGC (1.015; 1.006 excluding the MHC) and SE-N (0.993), which are also
  weak tests at this sample size. The Pan-UKBB LDSC run is still useful as a
  check of the LDSC port (matches Pan-UKBB's own estimates, below).
- *FinnGen: λ = 1.08 with LDSC intercept 1.049 (z ≈ 3.9 against 1); about
  40 % of the excess χ² is attributed to the intercept.* **Flagged; the
  cause cannot be determined from these data.** Candidates: (i) **LD
  mismatch.** The LD scores come from 1000G EUR. Finns, a bottlenecked
  population, have longer-range LD than that panel, and a mismatch between
  study and reference LD is known to inflate the intercept [3]. (ii)
  Residual population structure within Finland. (iii) A genuine
  confounding component. Finnish-specific LD scores would test (i); they
  are not publicly available as LDSC files. Consequence for Stage 4:
  whether to correct FinnGen's statistics (by λGC or by the LDSC
  intercept) is a convention that varies between consortia. FinnGen's own
  meta-analysis (the known answer) applied no correction.
- *FinnGen AF outliers* (4,390, 0.05 %, after the §3 strand fix) lie mostly near EAF ≈ 0 or 1
  rather than along an anti-diagonal. That fits founder-population
  frequency differences (plus possibly a few liftover misplacements). They
  are removed under the uniform rule (§7.6).
- *P = 0.* 1,162 FinnGen variants, all in the MHC, have P = 0 (P below the
  smallest representable double; −log₁₀P up to 359). The rule keeps them:
  they are valid, METAL's SE scheme does not use P, and `MLOG10P` keeps
  their strength. Dropping P = 0 would delete the strongest HLA-B27
  signals.
- *Duplicates.* Before filtering, all 287 duplicated Pan-UKBB `cpaid`s,
  and 89,786 of FinnGen's 89,904, are one allele pair listed twice in
  opposite directions. The other 118 FinnGen duplicates are most likely
  two GRCh38 variants lifting to the same GRCh37 position. After the
  earlier filters, 29,083 (FinnGen) and 105 (Pan-UKBB) remained, and all
  copies were removed.

**LDSC Python 3 port: checked against a published value (§2.3).** For
Pan-UKBB 715.2 (EUR), Pan-UKBB's own published LDSC estimates
(`h2_manifest.tsv.bgz`) are intercept 1.007 (0.0067) and observed h²
0.00006 (0.0011). Ours are 1.003 (0.0061) and 0.0005 (0.0011). Both
differ by less than one SE, despite different LD scores and filters. The
port therefore behaves like the reference implementation for this
purpose.

---

## 8. Meta-analysis and validation (Stage 4)

Run with `scripts/04_run_meta.sh`. Settings: `meta` in `config/config.yaml`.

### 8.1 METAL

Fixed-effect inverse-variance weighting (`SCHEME STDERR`; §2.2), with
Cochran's Q, its P-value and I² (`ANALYZE HETEROGENEITY`). Also used:
`AVERAGEFREQ`/`MINMAXFREQ` (frequency spread across studies, a last allele
check), `TRACKPOSITIONS`, and `CUSTOMVARIABLE N`. The marker is `cpaid`,
so the two studies can only meet on the identical allele pair. The
generated METAL scripts are saved in `results/meta/`.

**Genomic control (decided 2026-11-17).**
- *Primary:* none (`GENOMICCONTROL OFF`), matching the known answer.
- *Sensitivity:* each study's χ² is divided by its LDSC intercept when it
  exceeds 1 (`GENOMICCONTROL <intercept>`; FinnGen 1.049, Pan-UKBB 1.003).
  This is equivalent to SE × √intercept.
- *Varies between consortia:* no correction, correction by λGC (which
  over-corrects polygenic traits, since λGC includes true signal), or
  correction by the LDSC intercept.

**−log₁₀P** is computed from Z = β/SE with the log normal tail. METAL
prints P = 0 for the strongest MHC variants, because their P is below the
smallest representable double.

### 8.2 Loci

**Rule (decided 2026-11-17), applied identically to our results, the
known answer and the literature (`scripts/lib/gwas_loci.py`):**
1. All variants with P < 5×10⁻⁸ in the extended MHC (chr6:25–34 Mb, §5.3)
   form one locus.
2. Otherwise, the most significant remaining variant becomes a lead, and
   every significant variant within ±500 kb joins its locus. Repeat.

A locus is flagged **single-study** when its lead variant is present in only
one study (METAL Direction contains `?`). Such a signal is not replicated
within this meta-analysis.

*Limitation (flagged):* a distance rule cannot separate independent signals
within a window, and it cannot recognise one signal spread over several
megabases by long-range LD. That needs a conditional analysis with an LD
reference matching the study population (§8.6).

### 8.3 Comparison with the known answer

`scripts/04c_compare_known_answer.py`. The two analyses are joined
variant by variant through our cleaned FinnGen file, which carries both our
GRCh37 `cpaid` and FinnGen's original GRCh38 identifier. Effect signs are
aligned by allele. Three levels are compared:

1. **Inputs.** Our cleaned per-study β/SE vs the `FINNGEN_*` and `UKBB_*`
   columns of the known answer. These come from the same source data, so
   any disagreement is a harmonisation difference.
2. **Meta-analysis result.** On variants in both studies in both analyses
   (`all_meta_N` = 2).
3. **Loci,** defined by §8.2 on both sides.

*Results: §8.5.*

### 8.4 Comparison with published AS associations

`scripts/04d_compare_literature.py`. GWAS Catalog curated associations
(REST API v2) for "ankylosing spondylitis" at P ≤ 5×10⁻⁸, saved as a
dated snapshot (`results/meta/04d_catalog_snapshot.json`). Two filters:

- **Independence (decided 2026-11-17).** Studies whose cohort list includes
  UK Biobank or FinnGen are excluded, because agreement with them would be
  partly circular.
- **Reported trait = AS** (`reported_trait_regex`). **Added after the
  first run.** That run showed that the Catalog also tags AS on multi-trait
  analyses. One cross-disease pleiotropy study (GCST005537) contributed 227
  of 365 hits, alongside a SNP×SNP-interaction analysis, "pediatric
  autoimmune diseases" and IBD extra-intestinal manifestations. These are
  not AS association results. The rule was set on that basis, before
  looking at which of our loci it affected.

Each literature locus (§8.2 rule) is looked up among our loci. Below
genome-wide significance is not the same as absent, so the strongest P in
our meta-analysis within each literature locus is also reported, against a
Bonferroni threshold of 0.05 / (number of literature loci).

### 8.5 Results (run 2026-11-18)

Outputs: `results/meta/` (Manhattan/QQ plots, loci tables, comparison
tables and JSON summaries).

**Meta-analysis.** 9,936,356 variants, 7,625,833 in both studies.
λGC = 1.069 (1.055 excluding the MHC); with the LDSC-intercept correction,
1.030 (1.016). 31,554 variants at P < 5×10⁻⁸.

**Loci (primary run): 24.**

| Group | n | Loci |
|---|---|---|
| Replicated, both studies, same direction | 6 | *IL23R* (1p31), *KIF21B*/*INAVA* (1q32), 2p15, *ERAP1* (5q15), **MHC** (−log₁₀P = 1305), *IKZF1* (7p12) |
| FinnGen-only, chr6 21.9–39 Mb, flanking the MHC | 14 | low-frequency leads (MAF 1.6–4 %), absent from Pan-UKBB after QC; 12 shown to be the MHC/HLA-B\*27:05 signal (§8.7) |
| FinnGen-only, chr7 4.5–7.0 Mb | 4 | same pattern |

All 24 remain genome-wide significant in the LDSC-intercept-corrected
sensitivity run. Heterogeneity is significant at two replicated loci: the
MHC (I² 99.8 %, P = 2×10⁻¹¹⁰) and *IKZF1* (I² 84 %, P = 0.012).

**Validation against the known answer (§8.3).**

| Level | Result |
|---|---|
| Inputs: our FinnGen β vs theirs (8.16 M variants) | r = 0.999999, median \|Δ\| 0.00002 |
| Inputs: our Pan-UKBB β vs their UKBB β (7.62 M) | r = 0.999999, median \|Δ\| 0.00003 |
| **Meta β** (7.62 M variants in both studies) | **r = 0.999999, slope 1.000006**, median \|Δ\| 0.00002, max 0.011 |
| Meta SE / −log₁₀P | r = 0.999998 / 0.999998 |
| \|ΔZ\| < 0.1 | 99.995 % of variants |
| Genome-wide significant | 28,923 in both; **0 theirs-only**; 15 ours-only |
| Loci | **all 24 of ours are in theirs**; 25 of their 29 are in ours |

The remaining largest differences (|ΔZ| ≈ 0.37) are at HLA variants with
Z ≈ 70, where the released β is printed to three significant figures.
They reflect rounding.

*Why 24/24 vs 25/29.* Loci are matched by ±500 kb window overlap, so the
two directions have different denominators and the match is many-to-one.
Their 4 loci not in ours all rest on variants our QC removed (checked in
the released file; GRCh38): 17:78511010 G/A (FinnGen MAF 0.008) and
7:3685502 A/T (0.006) fail MAF ≥ 0.01; 10:11343725 G/A passes in FinnGen
(0.010) but not in UKBB (0.007), leaving FinnGen-only P = 4.7×10⁻⁷;
6:39782048 T/TAC sits at a 5-allele position (multi-allelic rule). The
other 25 map onto our 24: the distance rule splits the 7p22 cluster into 5
loci in theirs and 4 in ours; chr6 has 15 each with shifted boundaries.
**The pipeline reproduces the released meta-analysis** (a public data
release, not a peer-reviewed publication). The single substantive
discrepancy found (the strand bug, §3) was traced and fixed.

**Comparison with the independent literature (§8.4).** 93 associations
from independent AS studies form 50 literature loci.
- **5 of them are genome-wide significant in our data**: the MHC, 2p15,
  *ERAP1*, *IL23R* and 1q32. These are the five strongest published AS loci.
- **All 5 of our replicated non-*IKZF1* loci are published AS loci.**
  *IKZF1* is not in this independent set.
- *Calibration:* 38 of the 50 literature loci contain a variant with
  P < 0.001 (Bonferroni 0.05/50) in our meta-analysis. **This is not
  per-locus replication.** In 1,000 random windows of the same widths,
  placed away from AS loci, the same statistic reaches P < 0.001 56.6 % of
  the time, because each window holds thousands of variants on top of
  background polygenicity. The literature loci are enriched over that
  baseline (76 % vs 56.6 %; one-sided binomial P = 0.0035), but individual
  loci are not claimed as replicated.
- *Why most published loci are not reached:* this meta-analysis has 4,333
  cases, against more than 10,000 in the IGAS Immunochip studies, and the
  MVP rare-variant hits are below our MAF ≥ 0.01 filter by design.

### 8.6 Interpretation and open questions (flagged)

1. **The FinnGen-only chr6 flanks (14 loci): 12 are the MHC signal,
   2 unresolved.** Tested in §8.7. They are present in FinnGen's own
   released meta-analysis, so they are not an artifact of this pipeline.
2. **The FinnGen-only chr7 4.5–7.0 Mb cluster (4 loci) is one signal**
   (§8.7), led by `7:5397122:C:T` (GRCh38), which is also FinnGen's own lead.
   It cannot be LD with HLA (different chromosome). It is absent from the
   independent AS literature and from Pan-UKBB after QC (its variants are
   rarer outside Finland). It could be a Finnish-enriched AS signal or a
   FinnGen-specific artifact. **Unresolved, and the main open question for
   replication.**
3. **β at the strongest UKBB HLA variants is not interpretable as an
   effect size, and this drives the MHC heterogeneity (I² 99.8 %).** At
   the MHC lead (6:31348987 A/T; GRCh38 6:31381210) FinnGen β = 1.76
   (SE 0.024, OR ≈ 5.8) but Pan-UKBB β = 7.48 (SE 0.26, OR ≈ 1,800); other
   Pan-UKBB HLA variants show β ≈ 7–9. Pan-UKBB used SAIGE, which
   calibrates P by saddle-point approximation but does not report a
   maximum-likelihood β; with 495 cases vs 371,000 controls its β for a
   very strong effect is unreliable. Different LD between the tag SNP and
   HLA-B\*27 in Finns vs British, and the different phenotype definitions
   (§6.2), can also contribute, but tagging cannot make a tag's effect
   *exceed* that of the tagged allele (B\*27:05 OR ≈ 7 in FinnGen), so they
   cannot explain OR ≈ 1,800. P-values remain valid. FinnGen carries ≈ 99 %
   of the IVW weight, so the pooled β (1.81) ≈ FinnGen's. With SEs this
   small, any real difference gives I² near 100 %.
4. **Locus counts depend on the locus rule** (§8.2). "24 loci" overstates
   the number of independent signals. After §8.7 the defensible summary is:
   **6 replicated loci** (including the MHC, whose FinnGen signal extends
   over ~17 Mb), **1 FinnGen-only signal at chr7p22**, and **2 unresolved
   FinnGen-only chr6 flank signals**.

### 8.7 Follow-up: conditional analysis of the FinnGen-only loci

`scripts/05a_conditional_flank_test.py`; results in
`results/followup/05a_conditional.{tsv,json}`.

**Method.** Approximate conditional analysis with one conditioning variant,
the single-variant case of COJO [12]. If variant *j* is associated only
because it is correlated (r) with variant *k*, then E[Z_j] = r·Z_k, and
Z_{j|k} = (Z_j − r·Z_k)/√(1 − r²). Inputs are FinnGen's own Z = β/SE and
FinnGen's **in-sample** LD from its R12 public LD files (520,210
participants; PLINK 2 unphased dosage r between ALT alleles, which is also
FinnGen's effect allele). These loci are FinnGen-only, so FinnGen-only
statistics are the right ones to condition. LD is queried remotely by
tabix; the 18 GB chr6 file is not downloaded.

**Limit of the data.** The public LD files list only pairs within 3 Mb with
r² ≥ 0.01. An unlisted correlation |r| < 0.1 with the strongest MHC variant
(FinnGen Wald |Z| = 75; FinnGen's own P, from a saddle-point correction,
corresponds to |Z| ≈ 40) could still move Z_j by up to 0.1 × 75 = 7.5.
Hence the three verdicts:
- **explained**: conditional |Z| < 5.45;
- **independent**: conditional |Z| − 7.5 > 5.45;
- **inconclusive**: otherwise.

**Single step.** Of the 14 chr6 flank leads, **12 are explained** by a
stronger nearby variant (conditional |Z| 0.0–3.4). **2 are inconclusive**:
6:24131597 (conditional |Z| 8.2) and 6:35915741 (5.6). But the variants
that explain them sit at the *edges* of the MHC window (25.02 Mb,
33.99 Mb), more than 3 Mb from *HLA-B*, so this step alone does not reach
HLA-B27.

**Chain walk to the HLA core.** From each flank lead, step to a stronger
variant closer to the core, accepting a step only if it makes the current
variant non-significant. The core is within 1 Mb of the strongest MHC
variant, `chr6:31386574:TA:T` (~30 kb from *HLA-B*). **All 12 explained
leads reach the core** in 3–11 steps, every link with conditional
|Z| ≤ 4.3 and r between 0.37 and 0.98. The 2 inconclusive leads fail at
their first step. *Caveat:* "explained" is not strictly transitive, so a
complete chain is strong evidence of one long haplotype signal, not proof.
The definitive test needs joint multi-variant conditioning with LD across
more than 3 Mb, which the public files do not provide.

**What the core is.** FinnGen's public HLA-allele association results for
the same endpoint (`hla/summary_stats/finngen_R12_M13_ANKYLOSPON.gz`) have
**HLA-B\*27:05** as the top allele: −log₁₀P = 1205, β = 1.95 (OR ≈ 7.0),
allele frequency 0.37 in cases vs 0.07 in controls. The next alleles
(C\*02:02, C\*01:02, DRB1\*04:08, A\*02:01) are carried on B27 haplotypes.
That the strongest MHC SNP tags B\*27:05 is inferred from position and
strength; there is no SNP–HLA-allele LD in the public files.

**chr7p22.** All 4 leads are explained (conditional |Z| ≤ 0.53) by the
cluster's strongest variant, `7:5397122:C:T` (Z = 17.6), so this is
**one signal**.

**Interpretation.** In FinnGen, the HLA-B\*27:05 association travels on a
haplotype extending ~17 Mb (21.9–39.0 Mb). That is consistent with
long-range LD in a founder population. This is why a ±500 kb locus rule
splits it into 15 "loci".

### 8.8 Follow-up: FinnGen's SuSiE fine-mapping as a second known answer

`scripts/05b_finemap_compare.py`; results in
`results/followup/05b_finemap_compare.{tsv,json}`. Inputs: FinnGen R12
`finemap/summary/finngen_R12_M13_ANKYLOSPON.SUSIE.{cred.summary,snp.filter}.tsv`
(6 KB, 23 KB; md5 from the bucket metadata, `followup.finemap` in the
config). SuSiE (Wang et al. 2020) fits all signals in a region jointly with
in-sample LD; each 95 % credible set (CS) holds one signal, and FinnGen's
"good" CS (purity filter) count estimates the number of signals. Each good
CS is assigned to the nearest of our loci (≤ 500 kb).

**Results.** 24 CS in 8 regions, 19 good.
- *Replicated non-MHC loci* (*IL23R*, 1q32, 2p15, *ERAP1*): exactly one good
  CS each, containing our lead. *IKZF1* is not fine-mapped (not significant
  in FinnGen alone).
- *chr7p22*: the region chr7:2.54–8.26 Mb holds **one** good CS, the single
  variant `7:5397122:C:T` (log₁₀BF 61), plus one low-purity set of 51,609
  variants. This is the variant on which §8.7 collapsed all four loci:
  **the known answer confirms one signal.**
- *chr6 flanks: not testable by this route.* No fine-mapped region contains
  the MHC core: the chr6 regions (GRCh38) are 20.99–23.99 Mb and
  34.87–40.52 Mb, leaving 24.0–34.9 Mb (incl. *HLA-B*) out. SuSiE can only
  attribute signal to in-window variants, so a flank association that is
  pure long-range LD with HLA-B\*27 still yields CS at the window edge. The
  data show that edge pattern: all 7 good CS in the left window lie within
  328 kb of its MHC-facing edge (window 3,000 kb); all 6 in the right window
  within 1,168 kb (window 5,654 kb); 7 of 13 CS leads have β 1.3–1.8 (vs
  B\*27:05 β 1.95; no non-MHC AS effect here exceeds |β| 0.36). Of our 14
  flank loci, 4 lie between the windows and the core (not fine-mapped) and
  9 of the other 10 have leads in no CS. This argues against 13 independent
  signals but is circumstantial; §8.7 remains the direct evidence for the
  flanks.
- One good CS (1:24974050:T:C, near *RUNX3*, FinnGen P = 1.5×10⁻⁸) has no
  locus of ours: P = 7.6×10⁻⁸ in the released meta-analysis once UKBB is
  added.

---

## References

1. Winkler TW, Day FR, Croteau-Chonka DC, et al. Quality control and conduct
   of genome-wide association meta-analyses. *Nat Protoc.* 2014;9:1192–1212.
   doi:10.1038/nprot.2014.071
2. Willer CJ, Li Y, Abecasis GR. METAL: fast and efficient meta-analysis of
   genomewide association scans. *Bioinformatics.* 2010;26:2190–2191.
   doi:10.1093/bioinformatics/btq340
3. Bulik-Sullivan BK, Loh PR, Finucane HK, et al. LD Score regression
   distinguishes confounding from polygenicity in genome-wide association
   studies. *Nat Genet.* 2015;47:291–295. doi:10.1038/ng.3211
4. Ani A, van der Most PJ, Snieder H, Vaez A, Nolte IM. GWASinspector:
   comprehensive quality control of genome-wide association study results.
   *Bioinformatics.* 2021;37:129–130. doi:10.1093/bioinformatics/btaa1084
5. Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and
   BCFtools. *GigaScience.* 2021;10:giab008. doi:10.1093/gigascience/giab008
6. Chang CC, Chow CC, Tellier LCAM, et al. Second-generation PLINK: rising to
   the challenge of larger and richer datasets. *GigaScience.* 2015;4:7.
   doi:10.1186/s13742-015-0047-8
7. The 1000 Genomes Project Consortium. A global reference for human
   genetic variation. *Nature.* 2015;526:68–74. doi:10.1038/nature15393
8. The International HapMap 3 Consortium. Integrating common and rare
   genetic variation in diverse human populations. *Nature.*
   2010;467:52–58. doi:10.1038/nature09298
9. International Genetics of Ankylosing Spondylitis Consortium (IGAS),
   Cortes A, et al. Identification of multiple risk variants for ankylosing
   spondylitis through high-density genotyping of immune-related loci.
   *Nat Genet.* 2013;45:730–738. doi:10.1038/ng.2667
10. Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic
    insights from a well-phenotyped isolated population. *Nature.*
    2023;613:508–518. doi:10.1038/s41586-022-05473-8
11. Pan-UKB team. Pan-UK Biobank. https://pan.ukbb.broadinstitute.org
    (summary statistics release 2020; manifest dated 2024-06-26).
12. Yang J, Ferreira T, Morris AP, et al. Conditional and joint
    multiple-SNP analysis of GWAS summary statistics identifies additional
    variants influencing complex traits. *Nat Genet.* 2012;44:369–375.
    doi:10.1038/ng.2213
