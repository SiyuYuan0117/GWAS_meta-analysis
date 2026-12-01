#!/usr/bin/env python3
"""Stage 4d -- compare our loci with published AS associations from independent studies.

    python scripts/04d_compare_literature.py

Source: GWAS Catalog curated associations (REST API v2) for the trait in
config meta.literature.efo_trait, at P <= meta.literature.p_max. A snapshot
of exactly what was retrieved (with the retrieval time) is saved, so the
comparison is reproducible even after the Catalog changes.

Independence (user decision 2026-11-17): associations from any study whose
cohort list contains one of meta.literature.exclude_cohorts (UK Biobank,
FinnGen) are dropped -- those studies share participants with our inputs,
so agreement with them would be partly circular. Studies with no cohort
annotation (e.g. the IGAS consortium papers) are kept.

Catalog positions are GRCh38; they are lifted to GRCh37 with the same UCSC
chain as the studies, then grouped into loci with exactly our rule
(scripts/lib/gwas_loci.py). Each literature locus is looked up among our
genome-wide significant loci (within +/- meta.locus_window_bp) and vice
versa. Our loci absent from the independent literature are listed for
scrutiny, not claimed as discoveries.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from gwas_loci import define_loci, mlog10p_from_z, overlaps  # noqa: E402
from pipeline_common import expand, get_logger, load_config  # noqa: E402


def api_get(url: str) -> dict:
    out = subprocess.run(["curl", "-4", "-sSf", "--retry", "5", "--retry-all-errors", url],
                         capture_output=True, text=True, check=True).stdout
    return json.loads(out)


def fetch_associations(base: str, trait: str, log) -> list[dict]:
    rows, page = [], 0
    while True:
        d = api_get(f"{base}/associations?efo_trait={urllib.parse.quote(trait)}&size=200&page={page}")
        rows += d.get("_embedded", {}).get("associations", [])
        if page + 1 >= d["page"]["totalPages"]:
            break
        page += 1
    log.info("Retrieved %d associations for '%s'", len(rows), trait)
    return rows


def liftover_38_to_37(df: pd.DataFrame, chain: Path) -> pd.DataFrame:
    with tempfile.TemporaryDirectory() as td:
        bi, bo, un = Path(td) / "in.bed", Path(td) / "out.bed", Path(td) / "un.bed"
        pd.DataFrame({"c": "chr" + df["chr38"].astype(str), "s": df["pos38"] - 1, "e": df["pos38"],
                      "i": np.arange(len(df))}).to_csv(bi, sep="\t", header=False, index=False)
        subprocess.run(["liftOver", str(bi), str(chain), str(bo), str(un)], check=True, capture_output=True)
        m = pd.read_csv(bo, sep="\t", header=None, names=["c", "s", "e", "i"])
    idx = m["i"].to_numpy()
    same_chr = m["c"].to_numpy(dtype=str) == np.char.add("chr", df["chr38"].to_numpy()[idx].astype(str))
    out = df.iloc[idx[same_chr]].copy()
    out["CHR"] = out["chr38"].astype(int)
    out["POS"] = m["s"].to_numpy()[same_chr] + 1
    return out


def main() -> int:
    cfg = load_config()
    m, lit, mhc = cfg["meta"], cfg["meta"]["literature"], cfg["reference"]["mhc_grch37"]
    ref_dir = expand(cfg["paths"]["reference_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "meta"
    log = get_logger("04d", res_dir / "04d_compare_literature.log")
    win = m["locus_window_bp"]
    chain = ref_dir / cfg["reference"]["sources"]["chain_hg38_to_hg19"]["file"]

    assoc = fetch_associations(lit["catalog_api"], lit["efo_trait"], log)
    accs = sorted({a["accession_id"] for a in assoc})
    studies = {acc: api_get(f"{lit['catalog_api']}/studies/{acc}") for acc in accs}
    snapshot = {"retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "query": {"efo_trait": lit["efo_trait"]}, "associations": assoc,
                "studies": {k: {f: v.get(f) for f in ("cohort", "disease_trait", "initial_sample_size",
                                                      "discovery_ancestry", "pubmed_id")}
                            for k, v in studies.items()}}
    (res_dir / "04d_catalog_snapshot.json").write_text(json.dumps(snapshot, indent=1, default=str))

    excl = {c.lower() for c in lit["exclude_cohorts"]}
    trait_ok = re.compile(lit["reported_trait_regex"], re.IGNORECASE)
    rows = []
    for a in assoc:
        if not any(trait_ok.match(t.strip()) for t in a.get("reported_trait") or []):
            continue                                   # multi-trait / interaction analyses
        cohorts = [c.lower() for c in (studies[a["accession_id"]].get("cohort") or [])]
        for loc in a.get("locations") or []:
            c, _, p = str(loc).partition(":")
            if not (c.isdigit() and p.isdigit()) or not (1 <= int(c) <= 22):
                continue
            rows.append({"accession": a["accession_id"], "pmid": a.get("pubmed_id"),
                         "author": a.get("first_author"), "p": float(a.get("p_value")),
                         "rsid": ";".join(s["rs_id"] for s in a.get("snp_allele") or []),
                         "genes": ",".join(a.get("mapped_genes") or []),
                         "chr38": int(c), "pos38": int(p),
                         "excluded_overlap": any(x in excl for x in cohorts)})
    cat = pd.DataFrame(rows)
    cat = cat[cat["p"] <= lit["p_max"]]
    indep = liftover_38_to_37(cat[~cat["excluded_overlap"]], chain)
    indep["MLOG10P"] = -np.log10(indep["p"].clip(lower=1e-300))
    log.info("Catalog hits P<=%g: %d; from independent studies: %d (%d placed on GRCh37)",
             lit["p_max"], len(cat), int((~cat["excluded_overlap"]).sum()), len(indep))

    ll = define_loci(indep, win, mhc, chrom="CHR", pos="POS")
    lloci = ll.groupby("locus").agg(chr=("CHR", "first"), start=("POS", "min"), end=("POS", "max"),
                                    lead_rsid=("rsid", "first"), genes=("genes", "first"),
                                    best_p=("p", "first"), n_hits=("rsid", "size"),
                                    pmids=("pmid", lambda s: ";".join(sorted({str(x) for x in s}))),
                                    authors=("author", lambda s: ";".join(sorted({str(x) for x in s})))).reset_index()
    ours = pd.read_csv(res_dir / "primary_loci.tsv", sep="\t")
    lloci["found_in_ours"] = [bool(overlaps(r.chr, r.start, r.end, ours, win).any()) for r in lloci.itertuples()]

    # Below genome-wide significance is not "absent": record the strongest signal
    # in our meta-analysis within each literature locus (+/- window). With K loci
    # looked up, P < 0.05/K is a Bonferroni-corrected replication at locus level.
    meta = pd.read_csv(expand(cfg["paths"]["meta_dir"]) / "primary" / "METAANALYSIS_1.tbl", sep="\t",
                       usecols=["Chromosome", "Position", "Effect", "StdErr"])
    meta["MLOG10P"] = mlog10p_from_z((meta["Effect"] / meta["StdErr"]).to_numpy())
    best = []
    for r in lloci.itertuples():
        w = meta[(meta["Chromosome"] == r.chr) & meta["Position"].between(r.start - win, r.end + win)]
        best.append(float(w["MLOG10P"].max()) if len(w) else np.nan)
    lloci["ours_best_mlog10p_in_window"] = best
    bonf = -np.log10(0.05 / len(lloci))

    # Calibration: a window holds thousands of variants, so its SMALLEST P is
    # small by chance alone. The same statistic in random windows of the same
    # widths, placed away from literature loci, our loci and the MHC, gives the
    # rate expected under no association; the literature rate is tested against it.
    rng = np.random.default_rng(m["plots"]["seed"])
    chr_len = meta.groupby("Chromosome")["Position"].max()
    widths = (lloci["end"] - lloci["start"] + 2 * win).to_numpy()
    avoid = pd.concat([lloci[["chr", "start", "end"]], ours[["chr", "start", "end"]],
                       pd.DataFrame([{"chr": mhc["chr"], "start": mhc["start"], "end": mhc["end"]}])])
    null_best = []
    while len(null_best) < 1000:
        w = int(rng.choice(widths))
        c = int(rng.choice(chr_len.index, p=chr_len / chr_len.sum()))
        s = int(rng.integers(0, max(1, chr_len[c] - w)))
        if overlaps(c, s, s + w, avoid, win).any():
            continue
        sub = meta[(meta["Chromosome"] == c) & meta["Position"].between(s, s + w)]
        if len(sub):
            null_best.append(float(sub["MLOG10P"].max()))
    null_best = np.array(null_best)
    from scipy import stats as _st
    k_lit = int((lloci["ours_best_mlog10p_in_window"] >= bonf).sum())
    p_null = float((null_best >= bonf).mean())
    calib = {"null_windows": len(null_best), "null_rate_best_p_below_bonferroni": p_null,
             "literature_rate": k_lit / len(lloci),
             "binomial_p_literature_vs_null": float(_st.binomtest(k_lit, len(lloci), p_null,
                                                                  alternative="greater").pvalue)}
    del meta
    ours["in_independent_literature"] = [bool(overlaps(r.chr, r.start, r.end, lloci, win).any())
                                         for r in ours.itertuples()]
    lloci.to_csv(res_dir / "04d_literature_loci.tsv", sep="\t", index=False)
    ours[["chr", "start", "end", "lead_cpaid", "mlog10p", "direction", "single_study", "gene",
          "in_independent_literature"]].to_csv(res_dir / "04d_our_loci_vs_literature.tsv", sep="\t",
                                               index=False, float_format="%.6g")
    n_sig_any_trait = sum(1 for a in assoc if float(a.get("p_value") or 1) <= lit["p_max"])
    res = {"catalog_hits_p_le_max_any_reported_trait": n_sig_any_trait,
           "catalog_hits_p_le_max": len(cat),
           "independent_hits": int((~cat["excluded_overlap"]).sum()),
           "independent_hits_on_grch37": len(indep),
           "independent_studies": sorted(indep["accession"].unique().tolist()),
           "literature_loci": len(lloci),
           "literature_loci_found_in_ours": int(lloci["found_in_ours"].sum()),
           "literature_loci_bonferroni_threshold_mlog10p": bonf,
           "literature_loci_ours_best_p_below_bonferroni": int((lloci["ours_best_mlog10p_in_window"] >= bonf).sum()),
           "literature_loci_ours_best_p_below_1e-5": int((lloci["ours_best_mlog10p_in_window"] >= 5).sum()),
           "literature_loci_no_variant_in_window": int(lloci["ours_best_mlog10p_in_window"].isna().sum()),
           "calibration_random_windows": calib,
           "our_loci": len(ours),
           "our_loci_in_literature": int(ours["in_independent_literature"].sum()),
           "our_replicated_loci": int((~ours["single_study"]).sum()),
           "our_replicated_loci_in_literature": int((ours["in_independent_literature"] & ~ours["single_study"]).sum())}
    (res_dir / "04d_literature.json").write_text(json.dumps(res, indent=2))
    log.info(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
