#!/usr/bin/env python3
"""Follow-up 5a -- are the FinnGen-only loci flanking the MHC (and on chr7p22) independent signals?

    python scripts/05a_conditional_flank_test.py

Question. The meta-analysis has 14 FinnGen-only loci at chr6:21.9-39 Mb, flanking
the extended MHC, and 4 at chr7:4.5-7.0 Mb (METHODS 8.6). Are the chr6 ones
the HLA-B27 signal seen through LD, and are the chr7 ones one signal or several?

Method: approximate conditional analysis with one conditioning variant
(the single-variant case of COJO; Yang et al. 2012, Nat Genet 44:369).
If variant j is associated only through its correlation r with variant k,
then E[Z_j] = r Z_k, and the conditional statistic is

    Z_j|k = (Z_j - r Z_k) / sqrt(1 - r^2).

Inputs are FinnGen's own Z (= beta/sebeta, GRCh38) and FinnGen's in-sample
LD (520,210 participants, PLINK2 unphased dosage r between ALT alleles; ALT
is also FinnGen's effect allele, so signs agree). The flank loci are
FinnGen-only, so FinnGen-only statistics are the right ones to condition.

For each lead j, candidate k are drawn from its LD partners:
  (A) MHC: k inside the extended MHC (GRCh37 window, config) and genome-wide
      significant;
  (B) chain: k genome-wide significant, |Z_k| > |Z_j|, and closer to the MHC
      than j (chr6) / anywhere in the chr7 cluster (chr7).
The k minimising |Z_j|k| is reported.

LIMIT (built into the data, not the method): the public LD files only list
pairs within 3 Mb with r^2 >= 0.01 (|r| >= 0.1). An unlisted correlation
|r| < 0.1 with the strongest MHC variant (|Z| = zmax) can still move Z_j by
up to 0.1 * zmax. So:
  explained              : min |Z_j|k| < Z threshold (P >= 5e-8)  -> solid
  independent            : min |Z_j|k| - 0.1*zmax > Z threshold    -> solid
  inconclusive           : otherwise
"""
from __future__ import annotations

import json
import subprocess
import sys
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from gwas_loci import mlog10p_from_z  # noqa: E402
from pipeline_common import expand, get_logger, load_config  # noqa: E402

LD_URL = "https://storage.googleapis.com/finngen-public-data-r12/ld_matrix/finngen_r12_chr{c}_ld.tsv.gz"
REGIONS38 = {6: (18_000_000, 43_000_000), 7: (1, 12_000_000)}      # generous GRCh38 windows
STR = "string[pyarrow]"


def tabix_df(src: str, region: str, names: list[str]) -> pd.DataFrame:
    out = subprocess.run(["tabix", src, region], capture_output=True, text=True, check=True).stdout
    return pd.read_csv(StringIO(out), sep="\t", header=None, names=names, dtype=str)


def main() -> int:
    cfg = load_config()
    mhc = cfg["reference"]["mhc_grch37"]
    raw_dir, qc_dir = expand(cfg["paths"]["raw_sumstats_dir"]), expand(cfg["paths"]["qc_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "followup"
    res_dir.mkdir(parents=True, exist_ok=True)
    log = get_logger("05a", res_dir / "05a_conditional.log")
    z_thr = float(stats.norm.isf(cfg["meta"]["p_genome_wide"] / 2))           # 5.45
    fg_raw = raw_dir / cfg["studies"]["FINNGEN_R12"]["sources"]["sumstats"]["file"]
    header = ["chrom", "pos", "ref", "alt", "rsids", "genes", "pval", "mlogp", "beta", "se",
              "af", "af_ca", "af_co"]

    # FinnGen Z in the two regions, with GRCh37 positions (from 03a) for the MHC test
    prep = pd.read_csv(qc_dir / "prepared" / "FINNGEN_R12.prepared.tsv.gz", sep="\t",
                       usecols=["MARKER", "CHR", "POS"], dtype={"MARKER": str})
    prep = prep[prep["CHR"].isin(list(REGIONS38))]
    fz = {}
    for c, (s, e) in REGIONS38.items():
        d = tabix_df(str(fg_raw), f"{c}:{s}-{e}", header)
        d["id"] = "chr" + d["chrom"] + "_" + d["pos"] + "_" + d["ref"] + "_" + d["alt"]
        d["marker"] = d["chrom"] + ":" + d["pos"] + ":" + d["ref"] + ":" + d["alt"]
        d["z"] = pd.to_numeric(d["beta"]) / pd.to_numeric(d["se"])
        d = d.merge(prep.rename(columns={"MARKER": "marker", "POS": "pos37"})[["marker", "pos37"]],
                    on="marker", how="left")
        fz[c] = d.drop_duplicates("id").set_index("id")[["marker", "z", "pos37"]]
    f6 = fz[6]
    in_mhc_all = f6["pos37"].between(mhc["start"], mhc["end"])
    zmax = float(f6.loc[in_mhc_all, "z"].abs().max())
    log.info("FinnGen max |Z| inside the MHC: %.1f -> undetectable-LD bound 0.1*zmax = %.2f", zmax, 0.1 * zmax)

    # Leads: our single-study loci on chr6 (outside the MHC) and chr7, mapped to FinnGen ids
    loci = pd.read_csv(expand(cfg["paths"]["results_dir"]) / "meta" / "primary_loci.tsv", sep="\t")
    loci = loci[loci["single_study"].astype(bool) & ~loci["is_mhc"].astype(bool)
                & loci["chr"].isin(list(REGIONS38))]
    want = set(loci["lead_cpaid"])
    bridge = {}
    for ch in pd.read_csv(qc_dir / "easyqc" / "CLEANED.FINNGEN_R12.gz", sep="\t",
                          usecols=["cpaid", "MARKER"], dtype=str, chunksize=2_000_000):
        h = ch[ch["cpaid"].isin(want)]
        bridge.update(dict(zip(h["cpaid"], h["MARKER"])))

    def dist_to_mhc(p37: float) -> float:
        if pd.isna(p37):
            return np.inf
        return 0.0 if mhc["start"] <= p37 <= mhc["end"] else float(min(abs(p37 - mhc["start"]), abs(p37 - mhc["end"])))

    rows = []
    for r in loci.itertuples():
        marker = bridge[r.lead_cpaid]
        c, pos, ref, alt = marker.split(":")
        jid = f"chr{c}_{pos}_{ref}_{alt}"
        zj = float(fz[int(c)].loc[jid, "z"])
        ld = tabix_df(LD_URL.format(c=c), f"{c}:{pos}-{pos}", ["chr", "pos", "v1", "v2", "r", "r2"])
        ld = ld[ld["v1"] == jid].copy()
        ld["r"] = pd.to_numeric(ld["r"])
        ld = ld.join(fz[int(c)], on="v2", how="inner")
        ld["zc"] = (zj - ld["r"] * ld["z"]) / np.sqrt(1 - ld["r"] ** 2)
        sig = ld["z"].abs() >= z_thr
        if int(c) == 6:
            in_mhc = ld["pos37"].between(mhc["start"], mhc["end"])
            closer = ld["pos37"].map(dist_to_mhc) < dist_to_mhc(r.lead_pos)
            cand = {"mhc": ld[sig & in_mhc], "chain": ld[sig & closer & (ld["z"].abs() > abs(zj))]}
        else:
            cand = {"chain": ld[sig & (ld["z"].abs() > abs(zj))]}
        best = {}
        for tag, cd in cand.items():
            if len(cd):
                b = cd.loc[cd["zc"].abs().idxmin()]
                best[tag] = {"k": b["v2"], "r": float(b["r"]), "z_k": float(b["z"]), "z_cond": float(b["zc"])}
        zc_min = min([abs(v["z_cond"]) for v in best.values()], default=abs(zj))
        if zc_min < z_thr:
            verdict = "explained"
        elif zc_min - 0.1 * zmax > z_thr:
            verdict = "independent (robust to unlisted LD)"
        else:
            verdict = "inconclusive"
        row = {"chr": int(c), "lead_grch38": marker, "lead_pos37": r.lead_pos, "z": zj,
               "mlog10p": float(mlog10p_from_z(np.array([zj]))[0]), "n_ld_partners": len(ld)}
        for tag in ("mhc", "chain"):
            for f in ("k", "r", "z_k", "z_cond"):
                row[f"{tag}_{f}"] = best.get(tag, {}).get(f)
        row.update({"min_abs_z_cond": zc_min, "verdict": verdict})
        rows.append(row)
        log.info("%s z=%.1f  min|z_cond|=%.2f  -> %s", marker, zj, zc_min, verdict)

    # --- Chain walk to the HLA core (chr6 leads only) --------------------------------
    # The single-step test can only reach variants within 3 Mb, i.e. the EDGES of the
    # MHC window, not the HLA-B core. From each flank lead, step to a stronger variant
    # nearer the core whenever conditioning on it makes the current variant
    # non-significant; stop at the core (within 1 Mb of the strongest MHC variant) or
    # when no such step exists. Reaching the core means every link in the chain is
    # one shared signal; "explained" is not strictly transitive, so this is evidence
    # of one haplotype signal, not proof.
    core_id = f6.loc[in_mhc_all, "z"].abs().idxmax()
    core_pos = int(core_id.split("_")[1])
    log.info("HLA core (strongest FinnGen MHC variant): %s, |Z| = %.1f", core_id, zmax)
    ld_cache: dict[str, pd.DataFrame] = {}

    def partners(vid: str) -> pd.DataFrame:
        if vid not in ld_cache:
            p = vid.split("_")[1]
            d = tabix_df(LD_URL.format(c=6), f"6:{p}-{p}", ["chr", "pos", "v1", "v2", "r", "r2"])
            d = d[d["v1"] == vid].copy()
            d["r"] = pd.to_numeric(d["r"])
            ld_cache[vid] = d.join(f6, on="v2", how="inner")
        return ld_cache[vid]

    for row in rows:
        if row["chr"] != 6:
            continue
        c, pos, ref, alt = row["lead_grch38"].split(":")
        cur, zcur, path = f"chr6_{pos}_{ref}_{alt}", row["z"], []
        status = "broken"
        for _ in range(25):
            cpos = int(cur.split("_")[1])
            if abs(cpos - core_pos) <= 1_000_000:
                status = "reached core"
                break
            d = partners(cur)
            cd = d[(d["z"].abs() >= z_thr) & (d["z"].abs() > abs(zcur))
                   & ((d["v2"].str.split("_").str[1].astype(int) - core_pos).abs() < abs(cpos - core_pos))].copy()
            if not len(cd):
                break
            cd["zc"] = (zcur - cd["r"] * cd["z"]) / np.sqrt(1 - cd["r"] ** 2)
            b = cd.loc[cd["zc"].abs().idxmin()]
            if abs(b["zc"]) >= z_thr:
                break
            path.append(f"{b['v2']}(r={b['r']:.2f},z={b['z']:.1f},zc={b['zc']:.2f})")
            cur, zcur = b["v2"], float(b["z"])
        row["chain_to_core"] = status
        row["chain_steps"] = len(path)
        row["chain_path"] = " > ".join(path)
        log.info("%s chain: %s after %d steps", row["lead_grch38"], status, len(path))

    out = pd.DataFrame(rows).sort_values(["chr", "lead_pos37"])
    out.to_csv(res_dir / "05a_conditional.tsv", sep="\t", index=False, float_format="%.4g")
    summ = {"z_threshold": z_thr, "finngen_mhc_max_abs_z": zmax, "undetectable_ld_bound": 0.1 * zmax,
            "hla_core_variant": core_id,
            "chain_to_core": out[out["chr"] == 6]["chain_to_core"].value_counts().to_dict(),
            "verdicts": out.groupby(["chr", "verdict"]).size().reset_index(name="n").to_dict("records")}
    (res_dir / "05a_conditional.json").write_text(json.dumps(summ, indent=2))
    log.info(json.dumps(summ, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
