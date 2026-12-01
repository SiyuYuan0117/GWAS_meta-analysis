#!/usr/bin/env bash
# =============================================================================
# 01_run_reference.sh -- Stage 1: acquire, build and validate reference data.
#
#     bash scripts/01_run_reference.sh                 # all three steps
#     bash scripts/01_run_reference.sh --skip-mirror   # skip the network cross-check in 01c
#
#   01a  download + checksum-verify all reference files      (~1.6 GB, a few minutes)
#   01b  build the EUR allele-frequency reference from 1000G (~5-10 min)
#   01c  validate everything; exits non-zero if a hard check fails
#
# Outputs: data under paths.reference_dir (config/config.yaml);
#          logs, manifest and validation report under results/reference/.
# =============================================================================
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDA_BASE="$(conda info --base 2>/dev/null || echo "${HOME}/miniforge3")"
# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate gwas-qc

python "${REPO_ROOT}/scripts/01a_download_reference.py"
python "${REPO_ROOT}/scripts/01b_build_af_reference.py"
python "${REPO_ROOT}/scripts/01c_validate_reference.py" "$@"
