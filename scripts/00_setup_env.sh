#!/usr/bin/env bash
# =============================================================================
# 00_setup_env.sh -- Stage 0: build the software environment.
#
# Run inside WSL2 Ubuntu (or any x86-64 Linux):
#     bash scripts/00_setup_env.sh
#
# What it does (idempotent; safe to re-run):
#   1. Installs Miniforge (conda + mamba, conda-forge only) if no conda found.
#   2. Creates/updates the conda environments  gwas-qc  and  ldsc.
#   3. Installs the Easy2 R package (EasyQC2) from GitHub at a pinned commit.
#   4. Compiles METAL from source at a pinned release tag.
#   5. Checks out LDSC (Python 3 port) at a pinned commit.
#   6. Writes exact lock files + a tool-version record into envs/.
#   7. Runs scripts/00_check_env.sh (smoke tests, incl. a METAL correctness test).
#
# Every external source is pinned to an exact commit so that a re-run months
# later builds the same software. To upgrade a tool, change the pin below
# and record the change in METHODS.md.
# =============================================================================
set -euo pipefail

# ---- Pinned external sources -------------------------------------------------
EASY2_REPO="winkusch/Easy2"
EASY2_COMMIT="36821a6f320f0446988c82321ca04b2e216c23ef"   # Easy2 1.3.5 (DESCRIPTION Date 2026-02-24)

METAL_REPO="https://github.com/statgen/METAL.git"
METAL_TAG="2020-05-05"
METAL_COMMIT="e2253cc3901df8403a331bd725d4d9fe1edfb19f"

LDSC_REPO="https://github.com/CBIIT/ldsc.git"
LDSC_BRANCH="ldsc39"
LDSC_COMMIT="6c673952cee74bd5c57aef1555a03b1c015399a0"     # 2026-01-16

MINIFORGE_VERSION="26.9.4-2"   # only versioned installers ship a .sha256 file
MINIFORGE_URL="https://github.com/conda-forge/miniforge/releases/download/${MINIFORGE_VERSION}/Miniforge3-${MINIFORGE_VERSION}-Linux-x86_64.sh"
# ------------------------------------------------------------------------------

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TOOLS_DIR="${REPO_ROOT}/tools"
mkdir -p "${TOOLS_DIR}"

log() { printf '\n[setup %s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die() { printf '\n[setup ERROR] %s\n' "$*" >&2; exit 1; }

# ---- 0. Sanity checks --------------------------------------------------------
[[ "$(uname -s)" == "Linux" ]] || die "Run this inside WSL2/Linux, not Windows."
[[ "$(uname -m)" == "x86_64" ]] || die "Expected x86_64; got $(uname -m)."

if [[ "${REPO_ROOT}" == /mnt/* ]]; then
  log "NOTE: the repository is on the Windows filesystem (${REPO_ROOT})."
  log "      That is fine for code, but keep large data under the Linux"
  log "      filesystem (data_root in config/config.yaml) -- /mnt/c I/O is ~5-10x slower."
fi

mem_gb=$(awk '/MemTotal/ {printf "%d", $2/1024/1024}' /proc/meminfo)
log "Memory visible to Linux: ${mem_gb} GB"
if (( mem_gb < 20 )); then
  log "WARNING: WSL2 defaults to 50% of host RAM. See README 'WSL2 memory' to raise it."
fi

# ---- 1. Miniforge ------------------------------------------------------------
if ! command -v conda >/dev/null 2>&1 && [[ ! -x "${HOME}/miniforge3/bin/conda" ]]; then
  log "Installing Miniforge into ${HOME}/miniforge3"
  tmp=$(mktemp -d)
  curl -fsSL -o "${tmp}/miniforge.sh" "${MINIFORGE_URL}"
  curl -fsSL -o "${tmp}/miniforge.sh.sha256" "${MINIFORGE_URL}.sha256"
  ( cd "${tmp}" && echo "$(cut -d' ' -f1 miniforge.sh.sha256)  miniforge.sh" | sha256sum -c - ) \
    || die "Miniforge checksum mismatch."
  bash "${tmp}/miniforge.sh" -b -p "${HOME}/miniforge3"
  rm -rf "${tmp}"
  "${HOME}/miniforge3/bin/conda" init bash >/dev/null
fi

# Make `conda activate` work in this non-interactive script.
if [[ -x "${HOME}/miniforge3/bin/conda" ]]; then
  CONDA_BASE="${HOME}/miniforge3"
else
  CONDA_BASE="$(conda info --base)"
fi
# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
log "Using $(conda --version) from ${CONDA_BASE} (solver: $(conda config --show solver | awk '{print $2}'))"

# ---- 2. Conda environments --------------------------------------------------
# Plain `conda` is used rather than `mamba`: since conda 23.10 both use the
# same libmamba solver, and conda's `env update --prune` semantics are stable.
make_env() {
  local name="$1" file="$2"
  if conda env list | awk '{print $1}' | grep -qx "${name}"; then
    log "Updating env '${name}' from ${file}"
    conda env update -n "${name}" -f "${file}" --prune
  else
    log "Creating env '${name}' from ${file}"
    conda env create -f "${file}"
  fi
}
# Strict channel priority: a package is taken from conda-forge whenever
# conda-forge has it, never mixed with a same-named bioconda build.
export CONDA_CHANNEL_PRIORITY=strict
make_env gwas-qc "${REPO_ROOT}/envs/gwas-qc.yml"
make_env ldsc    "${REPO_ROOT}/envs/ldsc.yml"

conda activate gwas-qc

# ---- 3. Easy2 (EasyQC2) R package -------------------------------------------
log "Installing Easy2 @ ${EASY2_COMMIT:0:7}"
# dependencies=FALSE: all R dependencies come from conda (envs/gwas-qc.yml),
# so nothing is silently pulled from CRAN at an unpinned version.
# force=TRUE: always rebuild under the R currently in the env (otherwise an
# R update leaves Easy2 built under a different R version).
Rscript -e "
  remotes::install_github('${EASY2_REPO}@${EASY2_COMMIT}',
                          dependencies = FALSE, upgrade = 'never', quiet = TRUE, force = TRUE)
  stopifnot(requireNamespace('Easy2', quietly = TRUE))
  cat('Easy2 version:', as.character(packageVersion('Easy2')), '\n')
"

# ---- 4. METAL ---------------------------------------------------------------
if [[ ! -x "${CONDA_PREFIX}/bin/metal" ]]; then
  log "Building METAL ${METAL_TAG}"
  # Build on the Linux filesystem: NTFS timestamps under /mnt/c cause
  # "clock skew" warnings in make, which can silently skip rebuild steps.
  METAL_BUILD_ROOT="$(mktemp -d)"
  METAL_SRC="${METAL_BUILD_ROOT}/METAL"
  git -c advice.detachedHead=false clone --quiet --depth 1 --branch "${METAL_TAG}" \
      "${METAL_REPO}" "${METAL_SRC}"
  got=$(git -C "${METAL_SRC}" rev-parse HEAD)
  [[ "${got}" == "${METAL_COMMIT}" ]] || die "METAL tag ${METAL_TAG} now points to ${got}, expected ${METAL_COMMIT}."
  cmake -S "${METAL_SRC}" -B "${METAL_SRC}/build" \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="${CONDA_PREFIX}" >/dev/null
  cmake --build "${METAL_SRC}/build" -j "$(nproc)" >/dev/null
  ( cd "${METAL_SRC}/build" && ctest --output-on-failure ) || die "METAL's own test suite failed."
  # The executable is build/metal/metal (build/bin/ exists only after `make install`).
  install -m 0755 "${METAL_SRC}/build/metal/metal" "${CONDA_PREFIX}/bin/metal"
  rm -rf "${METAL_BUILD_ROOT}"
else
  log "METAL already installed in env (delete ${CONDA_PREFIX}/bin/metal to rebuild)"
fi

# ---- 5. LDSC (Python 3 port) -------------------------------------------------
LDSC_DIR="${TOOLS_DIR}/ldsc"
if [[ ! -d "${LDSC_DIR}/.git" ]]; then
  log "Cloning LDSC (${LDSC_BRANCH})"
  git clone --quiet --branch "${LDSC_BRANCH}" "${LDSC_REPO}" "${LDSC_DIR}"
fi
git -C "${LDSC_DIR}" -c advice.detachedHead=false checkout --quiet "${LDSC_COMMIT}"

# ---- 6. Lock files + version record -----------------------------------------
log "Writing lock files"
conda list -n gwas-qc --explicit --md5 > "${REPO_ROOT}/envs/gwas-qc.lock.txt"
conda list -n ldsc    --explicit --md5 > "${REPO_ROOT}/envs/ldsc.lock.txt"
{
  echo "# Generated by scripts/00_setup_env.sh on $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "HOST_OS=$(grep PRETTY_NAME /etc/os-release | cut -d= -f2 | tr -d '\"')"
  echo "KERNEL=$(uname -r)"
  echo "CONDA=$(conda --version | awk '{print $2}')"
  echo "EASY2_REPO=${EASY2_REPO}"
  echo "EASY2_COMMIT=${EASY2_COMMIT}"
  echo "EASY2_VERSION=$(Rscript -e 'cat(as.character(packageVersion("Easy2")))')"
  echo "METAL_TAG=${METAL_TAG}"
  echo "METAL_COMMIT=${METAL_COMMIT}"
  echo "LDSC_REPO=${LDSC_REPO}"
  echo "LDSC_COMMIT=${LDSC_COMMIT}"
  echo "R_VERSION=$(Rscript -e 'cat(R.version.string)')"
  echo "PYTHON_VERSION=$(python -c 'import sys; print(sys.version.split()[0])')"
} > "${REPO_ROOT}/envs/tool_versions.txt"

# ---- 7. Smoke tests ----------------------------------------------------------
log "Running smoke tests"
bash "${REPO_ROOT}/scripts/00_check_env.sh"
log "Stage 0 complete."
