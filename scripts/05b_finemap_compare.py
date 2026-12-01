#!/usr/bin/env python3
"""Follow-up 5b -- compare our loci with FinnGen's own SuSiE fine-mapping (a second known answer).

    python scripts/05b_finemap_compare.py

FinnGen publishes SuSiE credible sets (CS) for every endpoint. A 95% CS is a
small set of variants that contains one causal signal with 95% probability.
The number of "good" CS (FinnGen's purity filter) in a region estimates how
many independent signals it holds. SuSiE fits all signals in a region jointly
with in-sample LD, so the CS count is a published, independent check of the
05a conditional analysis.

For each of our loci we report: whether its lead lies in a FinnGen
fine-mapping region, which good CS fall in the locus, and whether our lead is
itself in a CS. Each good CS is assigned to the nearest of our loci (distance
0 if its lead variant lies inside the locus span); a CS further than
meta.locus_window_bp from every locus is reported as unassigned.

KEY LIMIT (checked, not assumed): SuSiE can only explain an association by
variants INSIDE its region. If no region contains the HLA core, a flank
association that is only long-range LD with HLA-B*27 still appears in the
flank region as one or more CS. The script records whether any fine-mapped
region contains the strongest FinnGen MHC variant; the reading of the chr6
flank CS depends on it.

Inputs: FinnGen R12 cred.summary / snp.filter (config: followup.finemap), our
primary loci (04b), FinnGen prepared/cleaned files (03a/03b) for the
GRCh38 -> GRCh37 and cpaid -> FinnGen-marker mappings.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, fetch_verified, get_logger, load_config, write_manifest  # noqa: E402

HLA_CORE_GRCH38 = ("6", 31386574)   # strongest FinnGen MHC variant (05a: chr6_31386574_TA_T)


def parse_region(s: str) -> tuple[str, int, int]:
    c, rng = s.split(":")
    a, b = rng.split("-")
    return c.replace("chr", ""), int(a), int(b)


def main() -> int:
    cfg = load_config()
    raw_dir, qc_dir = expand(cfg["paths"]["raw_sumstats_dir"]), expand(cfg["paths"]["qc_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "followup"
    res_dir.mkdir(parents=True, exist_ok=True)
    log = get_logger("05b", res_dir / "05b_finemap_compare.log")
    window = int(cfg["meta"]["locus_window_bp"])

    # --- inputs ---------------------------------------------------------------------
    srcs = cfg["followup"]["finemap"]["sources"]
    rows = [fetch_verified(k, s, raw_dir, log) for k, s in srcs.items()]
    if any(r is None for r in rows):
        log.error("checksum failure; stopping")
        return 1
    write_manifest(rows, [res_dir / "05b_MANIFEST.tsv"])
    cs = pd.read_csv(raw_dir / srcs["cred_summary"]["file"], sep="\t", dtype={"v": str})
    snp = pd.read_csv(raw_dir / srcs["snp_filter"]["file"], sep="\t", dtype={"v": str})
    cs["good_cs"] = cs["good_cs"].astype(str).str.lower() == "true"
    cs["r_chr"], cs["r_start"], cs["r_end"] = zip(*cs["region"].map(parse_region))
    log.info("FinnGen SuSiE: %d CS in %d regions (%d good)", len(cs), cs["region"].nunique(),
             int(cs["good_cs"].sum()))

    prep = pd.read_csv(qc_dir / "prepared" / "FINNGEN_R12.prepared.tsv.gz", sep="\t",
                       usecols=["MARKER", "POS"], dtype={"MARKER": str})
    pos37 = dict(zip(prep["MARKER"], prep["POS"]))
    loci = pd.read_csv(expand(cfg["paths"]["results_dir"]) / "meta" / "primary_loci.tsv", sep="\t")
    want = set(loci["lead_cpaid"])
    bridge: dict[str, str] = {}
    for ch in pd.read_csv(qc_dir / "easyqc" / "CLEANED.FINNGEN_R12.gz", sep="\t",
                          usecols=["cpaid", "MARKER"], dtype=str, chunksize=2_000_000):
        h = ch[ch["cpaid"].isin(want)]
        bridge.update(dict(zip(h["cpaid"], h["MARKER"])))

    # --- does any fine-mapped region contain the HLA core? ---------------------------
    regions = cs.drop_duplicates("region")[["region", "r_chr", "r_start", "r_end"]]
    core_in = regions[(regions["r_chr"] == HLA_CORE_GRCH38[0])
                      & (regions["r_start"] <= HLA_CORE_GRCH38[1]) & (regions["r_end"] >= HLA_CORE_GRCH38[1])]
    log.info("chr6 fine-mapped regions (GRCh38): %s",
             "; ".join(regions[regions["r_chr"] == "6"].sort_values("r_start")["region"]))
    log.info("HLA core %s:%d inside a fine-mapped region: %s", *HLA_CORE_GRCH38, bool(len(core_in)))

    # --- assign good CS to our loci --------------------------------------------------
    good = cs[cs["good_cs"]].copy()
    good["pos37"] = good["v"].map(pos37)
    good["chr"] = good["v"].str.split(":").str[0].astype(int)
    good["locus"] = np.nan
    for i, g in good.iterrows():
        same = loci[loci["chr"] == g["chr"]]
        if pd.isna(g["pos37"]) or not len(same):
            continue
        d = np.maximum(0, np.maximum(same["start"] - g["pos37"], g["pos37"] - same["end"]))
        j = d.idxmin()
        if d[j] <= window:
            good.at[i, "locus"] = same.at[j, "locus"]

    snp["tag"] = snp["region"] + "_cs" + snp["cs"].astype(str)
    in_cs = snp.groupby("v")["tag"].agg(";".join).to_dict()
    cs_prob = snp.groupby("v")["cs_specific_prob"].max().to_dict()

    out = []
    for r in loci.sort_values(["chr", "start"]).itertuples():
        marker = bridge.get(r.lead_cpaid)
        p38 = int(marker.split(":")[1]) if marker else -1
        inreg = regions[(regions["r_chr"] == str(r.chr)) & (regions["r_start"] <= p38) & (regions["r_end"] >= p38)]
        mine = good[good["locus"] == r.locus]
        if r.is_mhc:
            group = "MHC"
        elif not r.single_study:
            group = "replicated"
        else:
            group = "chr6 flank" if r.chr == 6 else "chr7p22"
        out.append({
            "group": group, "chr": r.chr, "start37": r.start, "end37": r.end, "lead_cpaid": r.lead_cpaid,
            "lead_finngen": marker, "mlog10p": r.mlog10p, "gene": r.gene,
            "finemap_region": ";".join(inreg["region"]) or "none",
            "n_good_cs": len(mine),
            "good_cs": ";".join(f"{v}(cs{c},log10BF={b:.1f},size={s})" for v, c, b, s in
                                zip(mine["v"], mine["cs"], mine["cs_log10bf"], mine["cs_size"])),
            "lead_in_cs": in_cs.get(marker, ""), "lead_cs_prob": cs_prob.get(marker, np.nan)})
    out = pd.DataFrame(out)
    out.to_csv(res_dir / "05b_finemap_compare.tsv", sep="\t", index=False, float_format="%.4g")
    for r in out.itertuples():
        log.info("%-10s %s  region=%s  good CS=%d  lead in CS=%s", r.group, r.lead_cpaid,
                 r.finemap_region, r.n_good_cs, r.lead_in_cs or "-")

    # --- chr6 flank regions: where do the good CS sit relative to the MHC-facing edge? --
    # A signal from outside a window that SuSiE must explain with in-window variants
    # is absorbed by variants at the edge nearest its source.
    edge = []
    for reg_s, g in good[good["r_chr"] == "6"].groupby("region"):
        _, a, b = parse_region(reg_s)
        facing = b if b < HLA_CORE_GRCH38[1] else a
        dist = (g["v"].str.split(":").str[1].astype(int) - facing).abs()
        edge.append({"region": reg_s, "width_kb": round((b - a) / 1e3), "mhc_facing_edge": facing,
                     "n_good_cs": len(g), "max_dist_to_mhc_edge_kb": round(dist.max() / 1e3),
                     "median_dist_to_mhc_edge_kb": round(dist.median() / 1e3)})
        log.info("%s: %d good CS, all within %.0f kb of the MHC-facing edge (window %.0f kb)",
                 reg_s, len(g), dist.max() / 1e3, (b - a) / 1e3)

    unassigned = good[good["locus"].isna()]
    flank, chr7 = out[out["group"] == "chr6 flank"], out[out["group"] == "chr7p22"]
    summ = {
        "finngen_cs_total": int(len(cs)), "finngen_good_cs": int(cs["good_cs"].sum()),
        "finngen_regions": sorted(regions["region"]),
        "hla_core_grch38": f"{HLA_CORE_GRCH38[0]}:{HLA_CORE_GRCH38[1]}",
        "hla_core_in_finemapped_region": bool(len(core_in)),
        "good_cs_lead_not_on_grch37": int(good["pos37"].isna().sum()),
        "good_cs_per_group": out.groupby("group")["n_good_cs"].sum().to_dict(),
        "loci_per_group": out["group"].value_counts().to_dict(),
        "chr6_flank_loci_outside_any_region": int((flank["finemap_region"] == "none").sum()),
        "chr6_flank_leads_in_a_cs": int((flank["lead_in_cs"] != "").sum()),
        "chr6_flank_cs_position": edge,
        "chr7p22_good_cs": [x for x in chr7["good_cs"] if x],
        "good_cs_without_our_locus": [f"{v} ({reg} cs{c}; {g})" for v, reg, c, g in
                                      zip(unassigned["v"], unassigned["region"], unassigned["cs"],
                                          unassigned["gene_most_severe"])],
    }
    (res_dir / "05b_finemap_compare.json").write_text(json.dumps(summ, indent=2))
    log.info(json.dumps(summ, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
