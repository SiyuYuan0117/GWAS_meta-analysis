#!/usr/bin/env bash
# =============================================================================
# 04_run_meta.sh -- Stage 4: meta-analysis, plots, and validation comparisons.
#
#     bash scripts/04_run_meta.sh
#
#   04a  METAL IVW meta-analysis (primary + LDSC-intercept-corrected sensitivity)
#   04b  Manhattan + QQ plots, genome-wide significant loci
#   04c  comparison with the known answer (FinnGen R12 + UKBB published meta)
#   04d  comparison with independent published AS associations (GWAS Catalog API)
#
# Requires Stage 3 outputs. Peak memory ~14 GB (04c). Runtime ~25 min.
# =============================================================================
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDA_BASE="$(conda info --base 2>/dev/null || echo "${HOME}/miniforge3")"
# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate gwas-qc

python "${REPO_ROOT}/scripts/04a_run_metal.py"
python "${REPO_ROOT}/scripts/04b_plots_loci.py"
python "${REPO_ROOT}/scripts/04c_compare_known_answer.py"
python "${REPO_ROOT}/scripts/04d_compare_literature.py"
