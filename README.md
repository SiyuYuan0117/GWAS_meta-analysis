# GWAS summary-statistics QC and meta-analysis pipeline

A reproducible pipeline that takes GWAS summary statistics from several
biobanks, quality-controls each study following Winkler et al. (2014,
*Nature Protocols* 9:1192–1212), and meta-analyses them with METAL
(inverse-variance weighted, with heterogeneity statistics).

The pipeline is validated by reproducing a publicly released ankylosing
spondylitis (AS) meta-analysis, FinnGen R12 + Pan-UKBB (4,333 cases), where
the answer is already known.

## Key results

- **Reproduces the known answer.** Meta-analysis β agrees with FinnGen's
  released results at r = 0.999999 (slope 1.000006, 7.62 M variants). None
  of their genome-wide significant variants is missed. All 24 of our loci
  are in theirs (24/24); 25 of their 29 are in ours, and the other 4 rest on
  variants our QC removed ([§8.5](METHODS.md#85-results-run-2026-11-18)).
- **The known-answer comparison found a bug that per-study QC missed.** The
  first liftover (GRCh38 → 37) did not reverse-complement alleles in
  inverted segments, so palindromic (A/T, C/G) SNPs were kept with the
  effect allele reversed. The allele-frequency check flagged some of them
  as outliers but could not show why. The cause became visible only as
  opposite-sign β against FinnGen's released values. Fixed and documented in
  [§3](METHODS.md#3-genome-build-grch37-decided-at-stage-2-2026-11-17).
- **6 replicated loci** (significant in the meta-analysis, same direction
  in both studies): *IL23R*, 1q32, 2p15, *ERAP1*, the MHC (HLA-B\*27) and
  *IKZF1*. Five are established AS loci.
- **1 Finnish-specific signal at 7p22**, absent from Pan-UKBB and the AS
  literature. Its 4 loci are one signal, confirmed by FinnGen's own SuSiE
  fine-mapping (one credible set, lead `7:5397122:C:T`). 12 of the 14
  FinnGen-only loci flanking the MHC are the HLA-B\*27 signal itself
  ([§8.7](METHODS.md#87-follow-up-conditional-analysis-of-the-finngen-only-loci),
  [§8.8](METHODS.md#88-follow-up-finngens-susie-fine-mapping-as-a-second-known-answer)).

**Reports:** [METHODS.md](METHODS.md) (every threshold and decision, with
its justification and citation) ·
[QC report](results/qc/03_qc_report.md) ·
[known-answer comparison](results/meta/04c_known_answer.json) ·
[Manhattan plot](results/meta/primary_manhattan.png) ·
[fine-mapping comparison](results/followup/05b_finemap_compare.tsv).
All thresholds live in one file, [config/config.yaml](config/config.yaml).

## Repository layout

```
METHODS.md                analytical decisions, thresholds, citations, results
config/config.yaml        all paths, thresholds and switches
scripts/                  pipeline stages 00–05 (see "Running the pipeline")
results/                  reports, plots and summary tables from each stage
docs/                     study-selection notes (data availability)
envs/gwas-qc.yml          main conda environment (R + Easy2, Python, tools)
envs/ldsc.yml             separate environment for LD Score regression
envs/*.lock.txt           exact solved environments (written by setup)
envs/tool_versions.txt    pinned commits of Easy2 / METAL / LDSC (written by setup)
tools/                    third-party source built by setup (git-ignored)
```

Large data (reference panels, summary statistics) does **not** live in the
repository. It goes under `paths.data_root` in the config (default
`~/gwas_data`, on the Linux side of WSL).

## Requirements

- x86-64 Linux, or Windows 10/11 with WSL2 (Ubuntu 24.04 tested target)
- About 25 GB of disk for software and reference data, plus the summary statistics
- 16 GB RAM minimum; 32 GB recommended
- Internet access during setup

## Setup

On Windows, first install WSL2 and raise its memory limit
([Appendix](#appendix-windows-wsl2-setup)).

### Build the environment

Inside Linux / Ubuntu:

```bash
sudo apt update && sudo apt install -y git curl ca-certificates
```

```bash
cd "/mnt/c/Users/<you>/path/to/GWAS meta-analysis"   # or wherever you cloned it
```

```bash
bash scripts/00_setup_env.sh
```

This takes about 15–30 minutes the first time. It installs Miniforge if no
conda is present, creates the `gwas-qc` and `ldsc` environments, installs
Easy2 and LDSC at pinned commits, compiles METAL at a pinned release, writes
lock files, and then runs the smoke tests. Re-running it is safe.

To re-run only the tests:

```bash
bash scripts/00_check_env.sh
```

### Exact reproduction

After setup, `envs/*.lock.txt` lists every package build with its checksum.
Someone wanting the identical environment can run:

```bash
conda create -n gwas-qc --file envs/gwas-qc.lock.txt
```

Then run `scripts/00_setup_env.sh` to add the GitHub-pinned tools.

## Running the pipeline

All commands run inside WSL/Linux from the repository root.

### Stage 1: reference data

```bash
bash scripts/01_run_reference.sh
```

This takes about 10 minutes and downloads ~1.6 GB into `paths.reference_dir`.

| Step | Script | Output |
|---|---|---|
| Download and verify checksums | `01a_download_reference.py` | `MANIFEST.tsv`, 1000G sites VCF, Easy2 AF file, HapMap3 list, EUR LD scores, liftOver chains |
| Build EUR allele-frequency reference | `01b_build_af_reference.py` | `1kg_p3_EUR_GRCh37.af.tsv.gz` (+ `.tbi`), `ldsc/hm3_GRCh37_positions.tsv.gz` |
| Validate | `01c_validate_reference.py` | `results/reference/01c_validation_report.md`; exits non-zero if a hard check fails |

Peak memory is ~7 GB, during validation. The validation report, the
build summary and the input manifest are committed under
`results/reference/`; the data files are not.

### Stage 2: study summary statistics

```bash
conda activate gwas-qc
```

```bash
python scripts/02a_download_sumstats.py
```

This downloads ~3.1 GB into `paths.raw_sumstats_dir`. It fetches every
study and known-answer file listed in `config/config.yaml`, verifies the
checksums, and writes an inventory (columns, row counts, chromosomes) to
`results/sumstats/02a_inventory.md`. Which studies were chosen, and why, is
explained in [docs/stage2_data_availability.md](docs/stage2_data_availability.md)
and METHODS.md §6.

### Stage 3: per-study QC

```bash
bash scripts/03_run_qc.sh
```

The first run takes ~45 minutes of QC, plus a one-time ~50-minute FinnGen
INFO download (32 GB downloaded, verified, reduced to 0.45 GB, then
deleted). Peak memory is ~15 GB.

| Step | Script | What it does |
|---|---|---|
| 02b | `02b_extract_finngen_info.py` | FinnGen imputation INFO (not in the released file) |
| 03a | `03a_prepare_studies.py` | reformat each study to one layout; FinnGen GRCh38→37 liftover; INFO join |
| 03b | `03b_run_easyqc.py` | Easy2 QC from `config/easyqc_template.ecf`: filters, allele alignment, AF/PZ/QQ plots, λGC |
| 03c | `03c_inflation_ldsc.py` | λGC cross-check, SE-N plot, LDSC intercept |
| 03d | `03d_qc_report.py` | `results/qc/03_qc_report.md`, the per-step table to read first |

Cleaned per-study files (`CLEANED.<STUDY>.gz`) go to `paths.qc_dir/easyqc/`.

### Stage 4: meta-analysis and validation

```bash
bash scripts/04_run_meta.sh
```

This takes ~25 minutes. Peak memory is ~14 GB.

| Step | Script | Output (`results/meta/`) |
|---|---|---|
| 04a | `04a_run_metal.py` | METAL IVW: primary (no GC) and LDSC-intercept-corrected runs; `METAANALYSIS_1.tbl` in `paths.meta_dir` |
| 04b | `04b_plots_loci.py` | `<run>_manhattan.png`, `<run>_qq.png`, `<run>_loci.tsv` |
| 04c | `04c_compare_known_answer.py` | `04c_known_answer.json`, `04c_known_answer_scatter.png`, `04c_locus_comparison.tsv` |
| 04d | `04d_compare_literature.py` | `04d_literature.json`, `04d_literature_loci.tsv`, dated GWAS Catalog snapshot |

Results and their interpretation: METHODS.md §8.5–8.6.

### Follow-up: are the FinnGen-only loci independent?

```bash
python scripts/05a_conditional_flank_test.py
```

This runs an approximate conditional analysis of the FinnGen-only loci
(chr6 MHC flanks, chr7p22) using FinnGen's public in-sample LD, queried
remotely with no bulk download. It takes ~2 minutes. See METHODS.md §8.7.

```bash
python scripts/05b_finemap_compare.py
```

This compares every locus with FinnGen's own SuSiE fine-mapping
(credible sets) for the same endpoint, a second known answer. It downloads
two small verified files (~30 KB). See METHODS.md §8.8.

### Full run from scratch

```bash
bash scripts/00_setup_env.sh && bash scripts/01_run_reference.sh && python scripts/02a_download_sumstats.py && bash scripts/03_run_qc.sh && bash scripts/04_run_meta.sh
```

## Citation

If you use this pipeline, cite the tools it wraps (full list in
[METHODS.md](METHODS.md#references)): Winkler et al. 2014 (QC protocol and
EasyQC/Easy2), Willer et al. 2010 (METAL), and Bulik-Sullivan et al. 2015 (LDSC).

## License

The code in this repository is released under the [MIT License](LICENSE).
The third-party tools it installs (Easy2, METAL, LDSC) and the summary
statistics it downloads keep their own licences and terms of use.

## Appendix: Windows (WSL2) setup

### 1. Install WSL2

In **PowerShell as Administrator**:

```powershell
wsl --install -d Ubuntu-24.04
```

Reboot when asked. Then open "Ubuntu" from the Start menu and create a Linux
username and password.

**If `wsl --install` fails with `WININET_E_TIMEOUT`:** the network's IPv6
route is probably broken. Windows tries IPv6 first and waits, while `curl -4`
works. Install from the image file instead. Its URL and SHA-256 are listed
under "Ubuntu-24.04" in Microsoft's
[DistributionInfo.json](https://raw.githubusercontent.com/microsoft/WSL/master/distributions/DistributionInfo.json):

```powershell
curl.exe -4 -L -o ubuntu.wsl https://releases.ubuntu.com/24.04.5/ubuntu-24.04.5-wsl-amd64.wsl
```

```powershell
(Get-FileHash ubuntu.wsl -Algorithm SHA256).Hash   # compare with DistributionInfo.json
```

```powershell
wsl --install --from-file ubuntu.wsl --name Ubuntu-24.04
```

### 2. Raise WSL2's memory limit

By default WSL2 gets only **50 % of the host's RAM**. GWAS tables with
10–20 million rows can need more than that. Create
`C:\Users\<you>\.wslconfig` with:

```ini
[wsl2]
memory=24GB      # leave ~8 GB for Windows on a 32 GB machine
processors=8
swap=16GB        # a safety margin: a slow job beats an out-of-memory kill
```

Then run `wsl --shutdown` in PowerShell and reopen Ubuntu. Check with `free -g`.

Then continue with [Build the environment](#build-the-environment).
