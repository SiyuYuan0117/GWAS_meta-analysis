#!/usr/bin/env python3
"""Stage 4b -- Manhattan and QQ plots, and genome-wide significant loci, per METAL run.

    python scripts/04b_plots_loci.py

-log10 P is computed from Z = Effect/StdErr with the log normal tail
(scipy norm.logsf), not read from METAL's P column: METAL prints P = 0 for
the strongest MHC variants (below the smallest representable double), and
the log tail keeps their true strength.

Loci (config meta.locus_window_bp, user decision 2026-11-17): all variants with
P < meta.p_genome_wide inside the extended MHC form one locus; then,
repeatedly, the most significant remaining variant becomes a lead and every
significant variant within +/- window on its chromosome joins its locus.
A locus is flagged `single_study` when its lead variant is present in only
one study (METAL Direction contains '?'): such a signal is not replicated
within this meta-analysis.

Plots are thinned for size only: every variant with P < plots.thin_above_p
is drawn, plus a fixed-seed random fraction of the rest. lambda GC is
computed on ALL variants (and excluding the MHC), not the thinned set.
"""
from __future__ import annotations

import json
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
from gwas_loci import define_loci as assign_loci, mlog10p_from_z  # noqa: E402
from pipeline_common import expand, get_logger, load_config  # noqa: E402

STR = "string[pyarrow]"


def read_tbl(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t",
                    usecols=["Chromosome", "Position", "MarkerName", "Allele1", "Allele2", "Freq1",
                             "Effect", "StdErr", "Direction", "HetISq", "HetPVal", "N"],
                    dtype={"Chromosome": "int8", "Position": "int32", "MarkerName": STR,
                           "Allele1": STR, "Allele2": STR, "Freq1": "float64", "Effect": "float64",
                           "StdErr": "float64", "Direction": STR, "HetISq": "float64",
                           "HetPVal": "float64", "N": "float64"})
    d["Z"] = d["Effect"] / d["StdErr"]
    d["MLOG10P"] = mlog10p_from_z(d["Z"].to_numpy())
    return d


def define_loci(sig: pd.DataFrame, window: int, mhc: dict) -> pd.DataFrame:
    sig = assign_loci(sig, window, mhc)           # shared rule (scripts/lib/gwas_loci.py)
    rows = []
    for lid, g in sig.groupby("locus"):
        lead = g.iloc[0]                          # g keeps the descending-MLOG10P order
        rows.append({"locus": int(lid), "chr": int(lead["Chromosome"]),
                     "start": int(g["Position"].min()), "end": int(g["Position"].max()),
                     "lead_cpaid": lead["MarkerName"], "lead_pos": int(lead["Position"]),
                     "effect_allele": str(lead["Allele1"]).upper(), "freq": lead["Freq1"],
                     "beta": lead["Effect"], "se": lead["StdErr"], "mlog10p": lead["MLOG10P"],
                     "direction": lead["Direction"], "n_sig": len(g),
                     "het_i2": lead["HetISq"], "het_p": lead["HetPVal"],
                     "single_study": "?" in str(lead["Direction"]),
                     "is_mhc": bool(lead["Chromosome"] == mhc["chr"] and mhc["start"] <= lead["Position"] <= mhc["end"])})
    return pd.DataFrame(rows).sort_values(["chr", "start"]).reset_index(drop=True)


def nearest_genes(loci: pd.DataFrame, cfg: dict) -> list[str]:
    """Gene label for each lead, from FinnGen's raw `nearest_genes` (cpaid -> GRCh38 MARKER)."""
    qc_dir, raw_dir = expand(cfg["paths"]["qc_dir"]), expand(cfg["paths"]["raw_sumstats_dir"])
    fg_clean = qc_dir / "easyqc" / "CLEANED.FINNGEN_R12.gz"
    fg_raw = raw_dir / cfg["studies"]["FINNGEN_R12"]["sources"]["sumstats"]["file"]
    if not fg_clean.exists():
        return [""] * len(loci)
    want = set(loci["lead_cpaid"])
    m = {}
    for ch in pd.read_csv(fg_clean, sep="\t", usecols=["cpaid", "MARKER"], dtype=STR, chunksize=2_000_000):
        h = ch[ch["cpaid"].isin(want)]
        m.update(dict(zip(h["cpaid"], h["MARKER"])))
    out = []
    for c in loci["lead_cpaid"]:
        if c not in m:
            out.append("")
            continue
        chrom, pos, ref, alt = m[c].split(":")
        res = subprocess.run(["tabix", str(fg_raw), f"{chrom}:{pos}-{pos}"], capture_output=True, text=True).stdout
        genes = [ln.split("\t")[5] for ln in res.splitlines()
                 if ln.split("\t")[2] == ref and ln.split("\t")[3] == alt]
        out.append(genes[0] if genes else "")
    return out


def manhattan(d: pd.DataFrame, loci: pd.DataFrame, pcfg: dict, p_gw: float, title: str, out: Path) -> None:
    rng = np.random.default_rng(pcfg["seed"])
    keep = (d["MLOG10P"] >= -np.log10(pcfg["thin_above_p"])) | (rng.random(len(d)) < pcfg["thin_keep_fraction"])
    s = d.loc[keep, ["Chromosome", "Position", "MLOG10P"]].sort_values(["Chromosome", "Position"])
    offs, ticks, x0 = {}, [], 0
    for c in range(1, 23):
        mx = d.loc[d["Chromosome"] == c, "Position"].max()
        offs[c] = x0
        ticks.append(x0 + mx / 2)
        x0 += mx + 5e6
    x = s["Position"] + s["Chromosome"].map(offs)
    cap = pcfg["ymax_mlog10p"]
    y = s["MLOG10P"].clip(upper=cap)
    col = np.where(s["Chromosome"] % 2 == 1, "#1f3b73", "#7f9cc9")
    fig, ax = plt.subplots(figsize=(14, 5))
    capped = (s["MLOG10P"] > cap).to_numpy()
    ax.scatter(x[~capped], y[~capped], c=col[~capped], s=2, linewidths=0, rasterized=True)
    ax.scatter(x[capped], y[capped], c="#c0392b", s=18, marker="^", linewidths=0, label=f"-log10 P > {cap} (capped)")
    ax.axhline(-np.log10(p_gw), color="#c0392b", lw=0.8, ls="--")
    # Label replicated loci (both studies) with their gene, the MHC once, and
    # single-study loci not at all (they are listed and flagged in the loci table).
    for _, r in loci.iterrows():
        label = "MHC (HLA)" if r["is_mhc"] else (r["gene"].split(",")[-1] if not r["single_study"] else "")
        if label:
            xp = r["lead_pos"] + offs[r["chr"]]
            ax.annotate(label, (xp, min(r["mlog10p"], cap)), fontsize=7, rotation=45,
                        xytext=(2, 4), textcoords="offset points")
    ax.set_xticks(ticks, [str(c) for c in range(1, 23)], fontsize=8)
    ax.set(xlim=(0, x0), ylim=(0, cap * 1.12), xlabel="chromosome (GRCh37)", ylabel="-log10 P", title=title)
    ax.legend(loc="upper right", fontsize=8, frameon=False)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def qqplot(d: pd.DataFrame, mhc: dict, lam: float, lam_nomhc: float, pcfg: dict, title: str, out: Path) -> None:
    in_mhc = ((d["Chromosome"] == mhc["chr"]) & d["Position"].between(mhc["start"], mhc["end"])).to_numpy()
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    cap = pcfg["ymax_mlog10p"]
    for mask, lab, colr in ((np.ones(len(d), bool), f"all variants (lambda {lam:.3f})", "#1f3b73"),
                            (~in_mhc, f"MHC excluded (lambda {lam_nomhc:.3f})", "#e67e22")):
        o = np.sort(d.loc[mask, "MLOG10P"].to_numpy())[::-1]
        n = len(o)
        e = -np.log10((np.arange(1, n + 1) - 0.5) / n)
        idx = np.unique(np.concatenate([np.arange(min(n, 20000)),
                                        np.linspace(0, n - 1, 20000).astype(int)]))
        ax.scatter(e[idx], np.minimum(o[idx], cap), s=3, color=colr, label=lab, linewidths=0)
    mx = -np.log10(0.5 / len(d))
    ax.plot([0, mx], [0, mx], color="grey", lw=0.8)
    ax.set(xlabel="expected -log10 P", ylabel=f"observed -log10 P (capped at {cap})", title=title)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def lambda_gc(z: np.ndarray) -> float:
    return float(np.median(z ** 2) / stats.chi2.ppf(0.5, 1))


def main() -> int:
    cfg = load_config()
    m = cfg["meta"]
    mhc = cfg["reference"]["mhc_grch37"]
    meta_dir = expand(cfg["paths"]["meta_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "meta"
    log = get_logger("04b", res_dir / "04b_plots_loci.log")
    thr = -np.log10(m["p_genome_wide"])

    summary = {}
    for run in m["runs"]:
        d = read_tbl(meta_dir / run / "METAANALYSIS_1.tbl")
        in_mhc = (d["Chromosome"] == mhc["chr"]) & d["Position"].between(mhc["start"], mhc["end"])
        lam, lam_nomhc = lambda_gc(d["Z"].to_numpy()), lambda_gc(d.loc[~in_mhc, "Z"].to_numpy())
        both = ~d["Direction"].str.contains("?", regex=False)
        sig = d[d["MLOG10P"] >= thr]
        loci = define_loci(sig, m["locus_window_bp"], mhc)
        loci["gene"] = nearest_genes(loci, cfg)
        loci.to_csv(res_dir / f"{run}_loci.tsv", sep="\t", index=False, float_format="%.6g")
        manhattan(d, loci, m["plots"], m["p_genome_wide"], f"AS meta-analysis: FinnGen R12 + Pan-UKBB ({run})",
                  res_dir / f"{run}_manhattan.png")
        qqplot(d, mhc, lam, lam_nomhc, m["plots"], f"QQ ({run})", res_dir / f"{run}_qq.png")
        summary[run] = {"n_variants": len(d), "n_in_both_studies": int(both.sum()),
                        "lambda_gc": lam, "lambda_gc_excl_mhc": lam_nomhc,
                        "lambda_gc_both_studies_only": lambda_gc(d.loc[both, "Z"].to_numpy()),
                        "n_genome_wide_variants": len(sig), "n_loci": len(loci),
                        "n_loci_single_study": int(loci["single_study"].sum()),
                        "n_loci_het_p_lt_0.05": int((loci["het_p"] < 0.05).sum())}
        log.info("%s: %s", run, json.dumps(summary[run]))
        del d
    (res_dir / "04b_summary.json").write_text(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
