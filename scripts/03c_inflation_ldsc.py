#!/usr/bin/env python3
"""Stage 3c -- inflation diagnostics per study: lambda GC, SE-N plot, LDSC intercept.

    python scripts/03c_inflation_ldsc.py [--study KEY ...]

1. lambda GC. Easy2 reports it; here it is recomputed independently from the
   cleaned files (median chi2 / 0.4549), overall and excluding the MHC.
   lambda measures inflation of the WHOLE test-statistic distribution. Both
   confounding (stratification, relatedness) and genuine polygenic signal
   inflate it, so a large lambda alone does not prove a problem.

2. LDSC intercept (Bulik-Sullivan et al. 2015). Regresses each HapMap3
   SNP's chi2 on its LD score. Polygenic signal raises chi2 in proportion to
   LD score (the slope); confounding raises it by the same amount
   everywhere (the intercept). Intercept ~1 => inflation is polygenicity.
   Ratio = (intercept - 1) / (mean chi2 - 1) = share of inflation that is
   NOT polygenic. Input: SNP A1 A2 BETA P N only -- deliberately no INFO
   column, because munge_sumstats silently applies INFO > 0.9 if it sees one.

3. SE-N plot (Winkler et al. 2014, adapted to case-control). For logistic
   regression SE(beta) ~ 2 / sqrt(NEFF * 2p(1-p)), so
   c / median(SE), with c = median(1/sqrt(2p(1-p))),
   should equal sqrt(NEFF)/2: each study lies on the identity line. A study
   off the line has SEs on another scale, a wrong N, or unaccounted
   structure. Drawn here (Easy2's RPLOT cannot add reference lines).

Outputs: results/qc/03_qc_summary.json (merged across runs),
         results/qc/03c_SE-N_and_lambda.png
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, get_logger, load_config, repo_root  # noqa: E402

STR = "string[pyarrow]"
CHI2_MEDIAN_1DF = stats.chi2.ppf(0.5, 1)    # 0.45494


def lambda_gc(p: np.ndarray) -> float:
    return float(np.median(stats.chi2.isf(p, 1)) / CHI2_MEDIAN_1DF)


def ldsc_input(cleaned: Path, key: pd.DataFrame, out: Path) -> dict:
    """Attach rsIDs to HapMap3 SNPs by (CHR, POS, allele pair); write SNP A1 A2 BETA P N."""
    d = pd.read_csv(cleaned, sep="\t", usecols=["CHR", "POS", "EA", "NEA", "BETA", "P", "N"],
                    dtype={"CHR": "int8", "POS": "int32", "EA": STR, "NEA": STR,
                           "BETA": "float64", "P": "float64", "N": "float64"})
    m = d.merge(key, left_on=["CHR", "POS"], right_on=["CHR", "BP"], how="inner")
    same = ((m["EA"] == m["A1"]) & (m["NEA"] == m["A2"])) | ((m["EA"] == m["A2"]) & (m["NEA"] == m["A1"]))
    m = m[same]
    # Uncompressed on purpose: the CBIIT Python 3 port of munge_sumstats.py fails on
    # gzipped input ("TypeError: a bytes-like object is required" in read_header).
    m[["SNP", "EA", "NEA", "BETA", "P", "N"]].rename(columns={"EA": "A1", "NEA": "A2"}).to_csv(
        out, sep="\t", index=False)
    return {"n_cleaned": len(d), "n_hm3_matched": int(same.sum())}


def run_ldsc(study: str, inp: Path, ldsc_dir: Path, ref: dict, log) -> dict:
    tool = repo_root() / "tools" / "ldsc"
    pre = ldsc_dir / study
    base = ["conda", "run", "-n", "ldsc", "python"]
    subprocess.run(base + [str(tool / "munge_sumstats.py"), "--sumstats", str(inp), "--out", str(pre),
                           "--merge-alleles", str(ref["hm3"]), "--N-col", "N", "--snp", "SNP",
                           "--a1", "A1", "--a2", "A2", "--p", "P", "--signed-sumstats", "BETA,0",
                           "--chunksize", "500000"], check=True, capture_output=True)
    subprocess.run(base + [str(tool / "ldsc.py"), "--h2", f"{pre}.sumstats.gz",
                           "--ref-ld-chr", f"{ref['ld']}/", "--w-ld-chr", f"{ref['ld']}/",
                           "--out", str(pre)], check=True, capture_output=True)
    text = Path(f"{pre}.log").read_text()

    def grab(pattern):
        m = re.search(pattern, text)
        return m.groups() if m else None
    h2 = grab(r"Total Observed scale h2: ([-\d.e]+) \(([\d.e]+)\)")
    icpt = grab(r"Intercept: ([-\d.e]+) \(([\d.e]+)\)")
    ratio = grab(r"Ratio: ([-\d.e]+) \(([\d.e]+)\)")
    n_snps = grab(r"After merging with regression SNP LD, (\d+) SNPs remain")
    note = re.search(r"Ratio.*", text)
    res = {"h2_observed": float(h2[0]), "h2_observed_se": float(h2[1]),
           "lambda_gc_ldsc": float(grab(r"Lambda GC: ([\d.e]+)")[0]),
           "mean_chi2": float(grab(r"Mean Chi\^2: ([\d.e]+)")[0]),
           "intercept": float(icpt[0]), "intercept_se": float(icpt[1]),
           "ratio": float(ratio[0]) if ratio else None,
           "ratio_se": float(ratio[1]) if ratio else None,
           "ratio_note": None if ratio else (note.group(0) if note else None),
           "n_regression_snps": int(n_snps[0]) if n_snps else None}
    log.info("%s LDSC: intercept %.4f (%.4f), mean chi2 %.4f, h2_obs %.4f (%.4f)", study,
             res["intercept"], res["intercept_se"], res["mean_chi2"], res["h2_observed"], res["h2_observed_se"])
    return res


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", nargs="*")
    args = ap.parse_args()

    cfg = load_config()
    qc_dir, ref_dir = expand(cfg["paths"]["qc_dir"]), expand(cfg["paths"]["reference_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "qc"
    log = get_logger("03c", res_dir / "03c_inflation_ldsc.log")
    mhc = cfg["reference"]["mhc_grch37"]
    studies = args.study or list(cfg["studies"])

    rep = pd.read_csv(qc_dir / "easyqc" / "qc_rendered.rep", sep="\t").set_index("fileInShortName")
    key = pd.read_csv(ref_dir / "ldsc" / "hm3_GRCh37_positions.tsv.gz", sep="\t",
                      dtype={"SNP": STR, "CHR": "int8", "BP": "int32", "A1": STR, "A2": STR})
    ldsc_dir = qc_dir / "ldsc"
    ldsc_dir.mkdir(exist_ok=True)
    # Same gzip bug may affect --merge-alleles: give munge a plain-text copy.
    hm3_plain = ldsc_dir / "w_hm3.snplist"
    if not hm3_plain.exists():
        import gzip
        import shutil
        with gzip.open(ref_dir / cfg["reference"]["sources"]["hm3_snplist"]["file"], "rb") as fi, \
                open(hm3_plain, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    ref = {"hm3": hm3_plain, "ld": ref_dir / "ldsc" / "eur_w_ld_chr"}

    out = res_dir / "03_qc_summary.json"
    summary = json.loads(out.read_text()) if out.exists() else {}
    for s in studies:
        cleaned = qc_dir / "easyqc" / f"CLEANED.{s}.gz"
        d = pd.read_csv(cleaned, sep="\t", usecols=["CHR", "POS", "P"],
                        dtype={"CHR": "int8", "POS": "int32", "P": "float64"})
        in_mhc = (d["CHR"] == mhc["chr"]) & d["POS"].between(mhc["start"], mhc["end"])
        r = rep.loc[s]
        sen_x, sen_y = np.sqrt(r["NEFF_max"]) / 2, r["c_trait_transf"] / r["SE_median"]
        summary[s] = {
            "easy2_report": {k: (v.item() if hasattr(v, "item") else v) for k, v in r.items()},
            "lambda_gc_easy2": float(r["Lambda.P.GC"]),
            "lambda_gc_recomputed": lambda_gc(d["P"].to_numpy()),
            "lambda_gc_excl_mhc": lambda_gc(d.loc[~in_mhc, "P"].to_numpy()),
            "n_genome_wide_sig": int((d["P"] < 5e-8).sum()),
            "neff": float(r["NEFF_max"]),
            "sen_expected_sqrtNeff_over_2": float(sen_x), "sen_observed_c_over_medianSE": float(sen_y),
            "sen_ratio_observed_over_expected": float(sen_y / sen_x),
        }
        del d
        inp = ldsc_dir / f"{s}.ldsc_input.tsv"
        summary[s]["ldsc_input"] = ldsc_input(cleaned, key, inp)
        summary[s]["ldsc"] = run_ldsc(s, inp, ldsc_dir, ref, log)
        log.info("%s: lambda %.4f (recomputed %.4f; excl. MHC %.4f); SE-N ratio %.3f", s,
                 summary[s]["lambda_gc_easy2"], summary[s]["lambda_gc_recomputed"],
                 summary[s]["lambda_gc_excl_mhc"], summary[s]["sen_ratio_observed_over_expected"])
    out.write_text(json.dumps(summary, indent=2, default=str))

    # --- SE-N and lambda-vs-N plots, over every study summarised so far ---
    allst = list(summary)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
    xs = [summary[s]["sen_expected_sqrtNeff_over_2"] for s in allst]
    ys = [summary[s]["sen_observed_c_over_medianSE"] for s in allst]
    lim = max(xs + ys) * 1.15
    ax[0].plot([0, lim], [0, lim], color="orange", lw=1, label="identity (expected)")
    ax[0].scatter(xs, ys, color="black", zorder=3)
    for s, x, y in zip(allst, xs, ys):
        ax[0].annotate(s, (x, y), textcoords="offset points", xytext=(5, -12), fontsize=8)
    ax[0].set(xlim=(0, lim), ylim=(0, lim), xlabel="sqrt(N_eff) / 2",
              ylabel="median(1/sqrt(2p(1-p))) / median(SE)", title="SE-N plot")
    ax[0].legend(loc="upper left", fontsize=8)
    neff = [summary[s]["neff"] for s in allst]
    lam = [summary[s]["lambda_gc_recomputed"] for s in allst]
    ax[1].axhline(1.0, color="orange", lw=1)
    ax[1].axhline(1.1, color="red", lw=1, ls="--")
    ax[1].scatter(neff, lam, color="black", zorder=3)
    for s, x, y in zip(allst, neff, lam):
        ax[1].annotate(s, (x, y), textcoords="offset points", xytext=(5, 5), fontsize=8)
    ax[1].set(xlim=(0, max(neff) * 1.2), ylim=(0.9, max(1.2, max(lam) * 1.05)),
              xlabel="N_eff", ylabel="lambda GC", title="lambda GC vs N_eff")
    fig.tight_layout()
    fig.savefig(res_dir / "03c_SE-N_and_lambda.png", dpi=150)
    log.info("Wrote %s", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
