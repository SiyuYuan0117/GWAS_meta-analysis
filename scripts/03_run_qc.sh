#!/usr/bin/env bash
# =============================================================================
# 03_run_qc.sh -- Stage 3: per-study QC of all studies in config/config.yaml.
#
#     bash scripts/03_run_qc.sh
#
#   02b  FinnGen imputation INFO (one-time 32 GB download; skipped if done)
#   03a  reformat every study to one standard format (liftover, INFO join)
#   03b  Easy2 (EasyQC2) QC: filters, allele alignment, AF/PZ/QQ plots, lambda
#   03c  lambda GC cross-check, SE-N plot, LDSC intercept
#   03d  combined QC report -> results/qc/03_qc_report.md
#
# Peak memory ~14 GB (Easy2, one study at a time). Runtime ~45 min after 02b.
# =============================================================================
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDA_BASE="$(conda info --base 2>/dev/null || echo "${HOME}/miniforge3")"
# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate gwas-qc

python "${REPO_ROOT}/scripts/02b_extract_finngen_info.py"
python "${REPO_ROOT}/scripts/03a_prepare_studies.py"
python "${REPO_ROOT}/scripts/03b_run_easyqc.py"
python "${REPO_ROOT}/scripts/03c_inflation_ldsc.py"
python "${REPO_ROOT}/scripts/03d_qc_report.py"
