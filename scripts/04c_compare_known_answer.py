#!/usr/bin/env python3
"""Stage 4c -- compare our meta-analysis with the known answer, variant by variant and locus by locus.

    python scripts/04c_compare_known_answer.py

Known answer: FinnGen's published FinnGen R12 + UKBB IVW meta-analysis
(config known_answer). It is in GRCh38 and keyed by FinnGen's variant id
"chr:pos:ref:alt", with all effects for ALT. Our results are GRCh37, keyed
by cpaid, with effects for the alphabetically-first allele. The bridge is
our cleaned FinnGen file, which carries both cpaid and the original GRCh38
MARKER for every FinnGen variant; effect signs are aligned by allele.

Three levels, each answering a different question:
 1. INPUTS. Our cleaned per-study beta/SE vs FINNGEN_* / UKBB_* columns
    in the known answer. Same source data, so they must agree almost
    exactly; a disagreement means OUR harmonisation (liftover, allele
    orientation) or THEIR munging differs.
 2. META RESULT. Our IVW beta/SE/-log10P vs theirs, on variants present in
    both studies in both analyses (all_meta_N = 2; config
    meta.known_answer_compare.min_studies).
 3. LOCI. Their genome-wide significant variants are mapped to GRCh37
    through FinnGen's positions and grouped with exactly our locus rule
    (scripts/lib/gwas_loci.py). A locus counts as found in the other
    analysis if a locus there lies within the same +/- window
    (meta.locus_window_bp). Known-answer variants present only in UKBB
    (no FinnGen record) cannot be placed on GRCh37 this way; they are counted.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from gwas_loci import define_loci, mlog10p_from_z, overlaps  # noqa: E402
from pipeline_common import expand, get_logger, load_config  # noqa: E402

STR = "string[pyarrow]"
CHUNK = 3_000_000


def load_known(path: Path, keep_snps: set[str] | None = None, min_n: int | None = None,
               min_mlogp: float | None = None) -> pd.DataFrame:
    """Read the 32M-row known answer in chunks, filtering each chunk (memory)."""
    cols = ["SNP", "REF", "ALT", "FINNGEN_beta", "FINNGEN_sebeta", "UKBB_beta", "UKBB_sebeta",
            "all_meta_N", "all_inv_var_meta_beta", "all_inv_var_meta_sebeta",
            "all_inv_var_meta_mlogp", "all_inv_var_het_p"]
    parts = []
    for ch in pd.read_csv(path, sep="\t", usecols=cols, chunksize=CHUNK, na_values=["NA"],
                          dtype={"SNP": STR, "REF": STR, "ALT": STR}):
        if min_n is not None:
            ch = ch[ch["all_meta_N"] >= min_n]
        if min_mlogp is not None:
            ch = ch[ch["all_inv_var_meta_mlogp"] >= min_mlogp]
        if keep_snps is not None:
            ch = ch[ch["SNP"].isin(keep_snps)]
        parts.append(ch)
    return pd.concat(parts, ignore_index=True)


def agreement(ours: np.ndarray, theirs: np.ndarray) -> dict:
    ok = np.isfinite(ours) & np.isfinite(theirs)
    a, b = ours[ok], theirs[ok]
    return {"n": int(ok.sum()), "pearson_r": float(np.corrcoef(a, b)[0, 1]),
            "slope_ours_on_theirs": float((a @ b) / (b @ b)),
            "median_abs_diff": float(np.median(np.abs(a - b))),
            "max_abs_diff": float(np.max(np.abs(a - b)))}


def main() -> int:
    cfg = load_config()
    m, mhc = cfg["meta"], cfg["reference"]["mhc_grch37"]
    qc_dir, meta_dir = expand(cfg["paths"]["qc_dir"]), expand(cfg["paths"]["meta_dir"])
    raw_dir = expand(cfg["paths"]["raw_sumstats_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "meta"
    log = get_logger("04c", res_dir / "04c_compare_known_answer.log")
    known_path = raw_dir / cfg["known_answer"]["FINNGEN_R12_UKBB_META"]["sources"]["sumstats"]["file"]
    thr = -np.log10(m["p_genome_wide"])
    win = m["locus_window_bp"]
    out = {}

    # --- bridge: our cleaned FinnGen (cpaid <-> GRCh38 MARKER), with our per-study inputs
    fg = pd.read_csv(qc_dir / "easyqc" / "CLEANED.FINNGEN_R12.gz", sep="\t",
                     usecols=["cpaid", "MARKER", "EA", "BETA", "SE"],
                     dtype={"cpaid": STR, "MARKER": STR, "EA": STR})
    uk = pd.read_csv(qc_dir / "easyqc" / "CLEANED.PANUKBB_715_2.gz", sep="\t",
                     usecols=["cpaid", "EA", "BETA", "SE"], dtype={"cpaid": STR, "EA": STR})
    log.info("Bridge: %d cleaned FinnGen variants", len(fg))

    # --- 1 + 2: variant level, on rows in both studies of the known answer
    kn = load_known(known_path, keep_snps=set(fg["MARKER"]), min_n=m["known_answer_compare"]["min_studies"])
    log.info("Known-answer rows with all_meta_N >= %d and in our FinnGen bridge: %d",
             m["known_answer_compare"]["min_studies"], len(kn))
    x = kn.merge(fg, left_on="SNP", right_on="MARKER", how="inner")
    x = x.merge(uk.rename(columns={"EA": "EA_uk", "BETA": "BETA_uk", "SE": "SE_uk"}), on="cpaid", how="left")
    meta = pd.read_csv(meta_dir / "primary" / "METAANALYSIS_1.tbl", sep="\t",
                       usecols=["MarkerName", "Allele1", "Effect", "StdErr", "Direction"],
                       dtype={"MarkerName": STR, "Allele1": STR, "Direction": STR})
    x = x.merge(meta, left_on="cpaid", right_on="MarkerName", how="inner")
    alt = x["ALT"].to_numpy(dtype=str)
    s_fg = np.where(x["EA"].to_numpy(dtype=str) == alt, 1.0, -1.0)            # our EA vs their ALT
    s_uk = np.where(x["EA_uk"].fillna("").to_numpy(dtype=str) == alt, 1.0, -1.0)
    s_meta = np.where(np.char.upper(x["Allele1"].to_numpy(dtype=str)) == alt, 1.0, -1.0)
    both = ~x["Direction"].str.contains("?", regex=False).to_numpy(dtype=bool)

    out["inputs_finngen_beta"] = agreement(s_fg * x["BETA"].to_numpy(), x["FINNGEN_beta"].to_numpy())
    out["inputs_finngen_se"] = agreement(x["SE"].to_numpy(), x["FINNGEN_sebeta"].to_numpy())
    has_uk = x["BETA_uk"].notna().to_numpy()
    out["inputs_ukbb_beta"] = agreement((s_uk * x["BETA_uk"].to_numpy())[has_uk], x["UKBB_beta"].to_numpy()[has_uk])
    out["inputs_ukbb_se"] = agreement(x["SE_uk"].to_numpy()[has_uk], x["UKBB_sebeta"].to_numpy()[has_uk])

    ours_b, ours_se = s_meta * x["Effect"].to_numpy(), x["StdErr"].to_numpy()
    ours_lp = mlog10p_from_z(ours_b / ours_se)
    th_b, th_se, th_lp = (x["all_inv_var_meta_beta"].to_numpy(), x["all_inv_var_meta_sebeta"].to_numpy(),
                          x["all_inv_var_meta_mlogp"].to_numpy())
    sel = both
    dz = np.abs(ours_b / ours_se - th_b / th_se)
    out["meta_both_studies"] = {
        "n_variants": int(sel.sum()),
        "beta": agreement(ours_b[sel], th_b[sel]),
        "se": agreement(ours_se[sel], th_se[sel]),
        "mlog10p": agreement(ours_lp[sel], th_lp[sel]),
        "frac_abs_dz_lt_0.1": float(np.mean(dz[sel] < 0.1)),
        "gw_sig_both": int(((ours_lp >= thr) & (th_lp >= thr))[sel].sum()),
        "gw_sig_ours_only": int(((ours_lp >= thr) & (th_lp < thr))[sel].sum()),
        "gw_sig_theirs_only": int(((ours_lp < thr) & (th_lp >= thr))[sel].sum()),
    }
    top = x.assign(ours_beta=ours_b, ours_se=ours_se, ours_mlog10p=ours_lp, abs_dz=dz)[sel]
    top.sort_values("abs_dz", ascending=False).head(50)[
        ["SNP", "cpaid", "ours_beta", "all_inv_var_meta_beta", "ours_se", "all_inv_var_meta_sebeta",
         "ours_mlog10p", "all_inv_var_meta_mlogp", "abs_dz"]].to_csv(
        res_dir / "04c_top_discrepancies.tsv", sep="\t", index=False, float_format="%.6g")

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.5))
    rng = np.random.default_rng(m["plots"]["seed"])
    idx = np.flatnonzero(sel)
    idx = np.union1d(rng.choice(idx, size=min(200_000, idx.size), replace=False),
                     idx[(ours_lp[idx] >= 5) | (th_lp[idx] >= 5)])
    for a, (o, t, lab) in zip(ax, ((ours_b, th_b, "beta"), (ours_se, th_se, "SE"),
                                   (np.minimum(ours_lp, 400), np.minimum(th_lp, 400), "-log10 P"))):
        a.scatter(t[idx], o[idx], s=2, alpha=0.4, color="#1f3b73", linewidths=0, rasterized=True)
        lo, hi = min(t[idx].min(), o[idx].min()), max(t[idx].max(), o[idx].max())
        a.plot([lo, hi], [lo, hi], color="orange", lw=1)
        a.set(xlabel=f"known answer {lab}", ylabel=f"ours {lab}", title=lab)
    fig.suptitle("Ours vs FinnGen R12 + UKBB published meta-analysis (variants in both studies)")
    fig.tight_layout()
    fig.savefig(res_dir / "04c_known_answer_scatter.png", dpi=130)
    plt.close(fig)
    del x, fg, uk, meta, kn

    # --- 3: locus level
    kn_sig = load_known(known_path, min_mlogp=thr)
    prep = pd.read_csv(qc_dir / "prepared" / "FINNGEN_R12.prepared.tsv.gz", sep="\t",
                       usecols=["MARKER", "CHR", "POS"], dtype={"MARKER": STR})
    kn_sig = kn_sig.merge(prep, left_on="SNP", right_on="MARKER", how="left")
    n_total = len(kn_sig)
    n_unplaced = int(kn_sig["POS"].isna().sum())
    kn_sig = kn_sig.dropna(subset=["POS"]).astype({"CHR": "int64", "POS": "int64"})
    kl = define_loci(kn_sig.rename(columns={"all_inv_var_meta_mlogp": "MLOG10P"}),
                     win, mhc, chrom="CHR", pos="POS")
    kloci = kl.groupby("locus").agg(chr=("CHR", "first"), start=("POS", "min"), end=("POS", "max"),
                                    lead=("SNP", "first"), mlog10p=("MLOG10P", "first"),
                                    n_sig=("SNP", "size"), lead_meta_n=("all_meta_N", "first")).reset_index()
    ours = pd.read_csv(res_dir / "primary_loci.tsv", sep="\t")
    rows = []
    for _, r in kloci.iterrows():
        hit = ours[overlaps(r["chr"], r["start"], r["end"], ours, win)]
        rows.append({"source": "known_answer", "chr": r["chr"], "start": r["start"], "end": r["end"],
                     "lead": r["lead"], "mlog10p": r["mlog10p"], "lead_in_n_studies": int(r["lead_meta_n"]),
                     "found_in_other": len(hit) > 0, "other_leads": ";".join(hit["lead_cpaid"].astype(str))})
    for _, r in ours.iterrows():
        hit = kloci[overlaps(r["chr"], r["start"], r["end"], kloci, win)]
        rows.append({"source": "ours", "chr": r["chr"], "start": r["start"], "end": r["end"],
                     "lead": r["lead_cpaid"], "mlog10p": r["mlog10p"],
                     "lead_in_n_studies": 1 if r["single_study"] else 2,
                     "found_in_other": len(hit) > 0, "other_leads": ";".join(hit["lead"].astype(str))})
    lc = pd.DataFrame(rows)
    lc.to_csv(res_dir / "04c_locus_comparison.tsv", sep="\t", index=False, float_format="%.6g")
    out["loci"] = {
        "known_answer_gw_variants": n_total,
        "known_answer_gw_variants_not_placeable_on_GRCh37": n_unplaced,
        "known_answer_loci": int(len(kloci)),
        "known_answer_loci_found_in_ours": int(lc.query("source=='known_answer'")["found_in_other"].sum()),
        "our_loci": int(len(ours)),
        "our_loci_found_in_known_answer": int(lc.query("source=='ours'")["found_in_other"].sum()),
    }
    (res_dir / "04c_known_answer.json").write_text(json.dumps(out, indent=2))
    log.info(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
