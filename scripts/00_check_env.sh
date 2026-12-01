#!/usr/bin/env bash
# =============================================================================
# 00_check_env.sh -- smoke tests for the Stage 0 environment.
#
#     bash scripts/00_check_env.sh
#
# Besides "does it start", this runs one *correctness* test of METAL: two toy
# studies with known numbers, whose inverse-variance-weighted (IVW) result can
# be computed by hand. If METAL's output disagrees with the hand calculation,
# something is wrong with the build and nothing downstream can be trusted.
#
# Hand calculation (also in METHODS.md, section "Meta-analysis"):
#   study 1: beta = 0.10, SE = 0.05  -> weight w1 = 1/SE^2 = 400
#   study 2: beta = 0.40, SE = 0.10  -> weight w2 = 1/SE^2 = 100
#   beta_IVW = (400*0.10 + 100*0.40) / 500 = 0.16
#   SE_IVW   = sqrt(1/500)                = 0.044721
#   Cochran's Q = 400*(0.10-0.16)^2 + 100*(0.40-0.16)^2 = 7.2, df = 1
#   I^2 = (Q - df)/Q = 86.11 %
#
# Marker rs_test2 carries the same data, but study 2 reports it with the
# alleles swapped (effect allele G, beta = -0.40). METAL must detect the
# swap and flip the sign; if it does, both markers give identical results.
# This is the "allele flip" problem in its simplest form.
# =============================================================================
set -uo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDA_BASE="$(conda info --base 2>/dev/null || echo "${HOME}/miniforge3")"
# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
conda activate gwas-qc

pass=0; fail=0
check() {  # check "<description>" <command...>
  local desc="$1"; shift
  if out=$("$@" 2>&1); then
    printf '  PASS  %-38s %s\n' "${desc}" "$(echo "${out}" | head -1 | cut -c1-60)"
    pass=$((pass+1))
  else
    printf '  FAIL  %-38s\n%s\n' "${desc}" "$(echo "${out}" | tail -5 | sed 's/^/        /')"
    fail=$((fail+1))
  fi
}

echo "== Software present =="
check "R"                     Rscript -e 'cat(R.version.string)'
check "Easy2 (EasyQC2) loads" Rscript -e 'suppressMessages(library(Easy2)); cat("Easy2", as.character(packageVersion("Easy2")))'
check "data.table"            Rscript -e 'cat("data.table", as.character(packageVersion("data.table")), "threads:", data.table::getDTthreads())'
check "Python stack"          python -c 'import pandas, numpy, scipy, matplotlib, pyarrow, yaml; print("pandas", pandas.__version__, "numpy", numpy.__version__)'
check "plink2"                plink2 --version
check "bcftools"              bash -c 'bcftools --version | head -1'
check "bgzip/tabix"           bash -c 'tabix --version | head -1'
check "liftOver on PATH"      command -v liftOver
check "METAL on PATH"         command -v metal
check "LDSC ldsc.py"          conda run -n ldsc python "${REPO_ROOT}/tools/ldsc/ldsc.py" -h
check "LDSC munge_sumstats"   conda run -n ldsc python "${REPO_ROOT}/tools/ldsc/munge_sumstats.py" -h

echo "== METAL correctness (IVW + heterogeneity + allele alignment) =="
tmp=$(mktemp -d); trap 'rm -rf "${tmp}"' EXIT
printf 'SNP\tEA\tNEA\tBETA\tSE\tP\nrs_test1\tA\tG\t0.10\t0.05\t0.0455\nrs_test2\tA\tG\t0.10\t0.05\t0.0455\n'  > "${tmp}/s1.txt"
printf 'SNP\tEA\tNEA\tBETA\tSE\tP\nrs_test1\tA\tG\t0.40\t0.10\t6.3e-05\nrs_test2\tG\tA\t-0.40\t0.10\t6.3e-05\n' > "${tmp}/s2.txt"
cat > "${tmp}/metal.txt" <<EOF
SCHEME STDERR
GENOMICCONTROL OFF
EFFECT_PRINT_PRECISION 8
STDERR_PRINT_PRECISION 8
SEPARATOR TAB
MARKER SNP
ALLELE EA NEA
EFFECT BETA
STDERR SE
PVALUE P
PROCESS ${tmp}/s1.txt
PROCESS ${tmp}/s2.txt
OUTFILE ${tmp}/toy_ .tbl
ANALYZE HETEROGENEITY
QUIT
EOF
( cd "${tmp}" && metal "${tmp}/metal.txt" > "${tmp}/metal.log" 2>&1 )

check "METAL toy meta-analysis" python - "${tmp}/toy_1.tbl" <<'PY'
import sys, math
import pandas as pd
from scipy import stats
t = pd.read_csv(sys.argv[1], sep="\t")
w1, w2 = 1/0.05**2, 1/0.10**2
b = (w1*0.10 + w2*0.40)/(w1+w2); se = math.sqrt(1/(w1+w2))
q = w1*(0.10-b)**2 + w2*(0.40-b)**2; i2 = 100*(q-1)/q
for _, r in t.iterrows():
    sign = 1 if r["Allele1"].upper() == "A" else -1   # METAL may report either allele as Allele1
    got = {"beta": sign*r["Effect"], "se": r["StdErr"], "Q": r["HetChiSq"], "I2": r["HetISq"]}
    exp = {"beta": b, "se": se, "Q": q, "I2": i2}
    tols = {"beta": 1e-6, "se": 1e-6, "Q": 1e-2, "I2": 0.15}  # Q and I2 are printed with few decimals
    for k in exp:
        tol = tols[k]
        assert abs(got[k]-exp[k]) < tol, f"{r['MarkerName']} {k}: METAL {got[k]} vs expected {exp[k]}"
    assert abs(r["HetPVal"] - stats.chi2.sf(q, 1)) < 1e-4
print(f"beta={b:.4f} se={se:.6f} Q={q:.2f} I2={i2:.1f}% -- matches hand calculation for both markers")
PY

echo
echo "== ${pass} passed, ${fail} failed =="
[[ ${fail} -eq 0 ]]
