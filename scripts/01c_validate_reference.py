#!/usr/bin/env python3
"""Stage 1c -- validate the reference data before anything depends on it.

    python scripts/01c_validate_reference.py [--skip-mirror]

Four independent checks. Each one asks "could this file be wrong in a way
that would silently corrupt QC later?":

A. Our 1000G EUR allele frequencies vs Easy2's EUR frequency file.
   Both are derived from the same 1000 Genomes phase 3 data, so for
   biallelic SNPs they must agree up to rounding. Agreement shows that our
   build (01b) picked the right population, split multi-allelic records
   correctly and kept REF/ALT the right way round. A systematic error
   (e.g. reporting REF frequency as ALT frequency) would show up as
   AF_ours = 1 - AF_easy2.

B. HapMap3 SNPs (used by LDSC) vs our 1000G reference, BY POSITION.
   The HapMap3 positions come from the LD-score files (GRCh37). Nearly every
   HapMap3 SNP should be found in 1000G EUR at the same position with the
   same two alleles (possibly written on the opposite strand). If the LD
   scores and 1000G were on different genome builds, almost none would be.
   This is the build-consistency check.

C. European LD scores: SNP count, and absence of the MHC (the circulating
   version has it removed; see config `reference.expected.ldscore_n_snps`).

D. The Zenodo copy of the LD scores vs an independent mirror (Colorado IBG
   workshop), file by file on decompressed content. Two copies posted by
   different people agreeing is strong evidence both match the original
   Broad files, which are no longer online.

Hard checks make the script exit non-zero; everything else is reported.
Memory: large files are read in chunks with compact column types
(peak ~7 GB, measured).
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, get_logger, load_config, run  # noqa: E402

STR = "string[pyarrow]"
CHUNK = 5_000_000
COMPLEMENT = str.maketrans("ACGT", "TGCA")
PALINDROMIC_CODES = ["AT", "TA", "CG", "GC"]


# ---------------------------------------------------------------- loading
def load_easy2_snps(path: Path) -> pd.DataFrame:
    """Easy2 afref: cptid ea oa eaf. SNPs have cptid 'chr:pos'; indels 'chr:pos:ID'."""
    parts = []
    for ch in pd.read_csv(path, sep="\t", chunksize=CHUNK,
                          dtype={"cptid": STR, "ea": STR, "oa": STR, "eaf": "float64"}):
        sp = ch["cptid"].str.split(":", expand=True)
        is_snp = sp[2].isna() if 2 in sp.columns else pd.Series(True, index=ch.index)
        ch, sp = ch[is_snp], sp[is_snp]
        chrom = pd.to_numeric(sp[0], errors="coerce")       # X etc. -> NaN
        keep = chrom.notna()
        parts.append(pd.DataFrame({
            "CHR": chrom[keep].astype("int8"),
            "POS": sp.loc[keep, 1].astype("int32"),
            "ea": ch.loc[keep, "ea"], "oa": ch.loc[keep, "oa"], "eaf": ch.loc[keep, "eaf"]}))
    return pd.concat(parts, ignore_index=True)


def load_ours(path: Path, af_col: str, positions: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """One pass over our reference: biallelic SNPs (check A) and rows at given positions (check B)."""
    snps, at_pos = [], []
    usecols = ["CHR", "POS", "REF", "ALT", af_col, "TYPE", "N_AT_POS"]
    for ch in pd.read_csv(path, sep="\t", usecols=usecols, chunksize=CHUNK,
                          dtype={"CHR": "int8", "POS": "int32", "REF": STR, "ALT": STR,
                                 af_col: "float64", "TYPE": STR, "N_AT_POS": "int8"}):
        m = (ch["TYPE"] == "SNP") & (ch["N_AT_POS"] == 1)
        snps.append(ch.loc[m, ["CHR", "POS", "REF", "ALT", af_col]])
        at_pos.append(ch[["CHR", "POS", "REF", "ALT"]].merge(positions, on=["CHR", "POS"]))
    return pd.concat(snps, ignore_index=True), pd.concat(at_pos, ignore_index=True)


# ---------------------------------------------------------------- checks
def check_af(ours: pd.DataFrame, easy2: pd.DataFrame, af_col: str, thr: float) -> dict:
    m = ours.merge(easy2, on=["CHR", "POS"], how="inner")
    same = ((m["ea"] == m["ALT"]) & (m["oa"] == m["REF"])).to_numpy(bool)
    swap = ((m["ea"] == m["REF"]) & (m["oa"] == m["ALT"])).to_numpy(bool)
    eaf = m["eaf"].to_numpy()
    aligned = np.where(same, eaf, np.where(swap, 1 - eaf, np.nan))
    ok = ~np.isnan(aligned)
    ours_af = m[af_col].to_numpy()[ok]
    diff = np.abs(aligned[ok] - ours_af)
    key = ["CHR", "POS"]
    e2_only = easy2.merge(ours[key], on=key, how="left", indicator=True)
    e2_only = e2_only[e2_only["_merge"] == "left_only"]
    return {
        "n_ours_biallelic_snps": len(ours), "n_easy2_snps": len(easy2),
        "n_matched_on_position": len(m),
        "n_allele_consistent": int(ok.sum()),
        "n_easy2_effect_allele_is_ALT": int(same.sum()),
        "n_easy2_effect_allele_is_REF": int(swap.sum()),
        "n_allele_mismatch": int((~ok).sum()),
        "n_easy2_only": len(e2_only),
        "max_abs_af_diff": float(diff.max()) if diff.size else None,
        "mean_abs_af_diff": float(diff.mean()) if diff.size else None,
        "n_af_diff_above_threshold": int((diff > thr).sum()),
        "frac_af_within_threshold": float((diff <= thr).mean()) if diff.size else None,
        "pearson_r": float(np.corrcoef(aligned[ok], ours_af)[0, 1]) if diff.size else None,
        "threshold": thr,
    }


def allele_relation(a1: str, a2: str, ref: str, alt: str) -> str:
    """same_strand: {A1,A2} == {REF,ALT}; opposite_strand: equal after complementing."""
    s, r = {a1, a2}, {ref, alt}
    if s == r:
        return "same_strand"
    if {a1.translate(COMPLEMENT), a2.translate(COMPLEMENT)} == r:
        return "opposite_strand"
    return "mismatch"


def check_hm3(hm3_n: int, key: pd.DataFrame, ours_at: pd.DataFrame, expected_n: int) -> dict:
    pal = (key["A1"] + key["A2"]).isin(PALINDROMIC_CODES)
    m = key.merge(ours_at, left_on=["CHR", "BP"], right_on=["CHR", "POS"], how="inner")
    m["rel"] = [allele_relation(*x) for x in zip(m.A1, m.A2, m.REF, m.ALT)]
    order = {"same_strand": 0, "opposite_strand": 1, "mismatch": 2}
    best = (m.assign(o=m["rel"].map(order)).groupby("SNP")["o"].min()
            .map({v: k for k, v in order.items()}))       # multi-allelic: best match wins
    counts = best.value_counts()
    n_ok = int(counts.get("same_strand", 0) + counts.get("opposite_strand", 0))
    return {"n_snps_in_list": hm3_n, "expected_n": expected_n, "count_ok": hm3_n == expected_n,
            "n_with_grch37_position": len(key),
            "n_palindromic": int(pal.sum()),
            "n_found_at_same_position_in_1000G": int(best.size),
            **{f"n_{k}": int(v) for k, v in counts.items()},
            "frac_same_position_and_alleles": n_ok / len(key) if len(key) else 0.0}


def check_ldscores(ld_dir: Path, chroms: list[int], expected_n: int, mhc: dict) -> dict:
    ld = pd.concat([pd.read_csv(ld_dir / f"{c}.l2.ldscore.gz", sep="\t",
                                usecols=["CHR", "SNP", "BP"]) for c in chroms], ignore_index=True)
    m_total = sum(float((ld_dir / f"{c}.l2.M_5_50").read_text().split()[0]) for c in chroms)
    in_mhc = (ld["CHR"] == mhc["chr"]) & ld["BP"].between(mhc["start"], mhc["end"])
    return {"n_snps": len(ld), "expected_n": expected_n, "count_ok": len(ld) == expected_n,
            "n_snps_in_mhc": int(in_mhc.sum()), "M_5_50_total": m_total}


def sha256_decompressed(path: Path) -> str:
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_mirror(ld_dir: Path, mirror: str, chroms: list[int]) -> dict:
    out = {}
    with tempfile.TemporaryDirectory() as td:
        for c in chroms:
            ours = sha256_decompressed(ld_dir / f"{c}.l2.ldscore.gz")
            names = [f"{c}.l2.ldscore.gz"] + ([f"{c}_old.l2.ldscore.gz"] if c == 6 else [])
            res = {}
            for n in names:
                dest = Path(td) / n
                run(["curl", "-4", "-sSfL", "--retry", "3", "-o", str(dest), f"{mirror}/{n}"])
                res[n] = sha256_decompressed(dest) == ours
            out[str(c)] = res
    return out


# ---------------------------------------------------------------- report
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-mirror", action="store_true", help="skip check D (needs network)")
    args = ap.parse_args()

    cfg = load_config()
    rcfg = cfg["reference"]
    pop, chroms, exp = rcfg["population"], rcfg["chromosomes"], rcfg["expected"]
    af_col = f"{pop}_AF"
    ref_dir = expand(cfg["paths"]["reference_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "reference"
    log = get_logger("01c", res_dir / "01c_validate_reference.log")

    ours_path = ref_dir / f"1kg_p3_{pop}_GRCh37.af.tsv.gz"
    ld_dir = ref_dir / "ldsc" / "eur_w_ld_chr"
    hm3_n = len(pd.read_csv(ref_dir / rcfg["sources"]["hm3_snplist"]["file"], sep=r"\s+", usecols=["SNP"]))
    key = pd.read_csv(ref_dir / "ldsc" / "hm3_GRCh37_positions.tsv.gz", sep="\t",
                      dtype={"SNP": STR, "CHR": "int8", "BP": "int32", "A1": STR, "A2": STR})
    positions = key[["CHR", "BP"]].rename(columns={"BP": "POS"}).drop_duplicates()

    log.info("Reading our reference (%s)", ours_path.name)
    ours_snps, ours_at = load_ours(ours_path, af_col, positions)
    log.info("  %d biallelic SNPs; %d records at HapMap3 positions", len(ours_snps), len(ours_at))
    log.info("Reading Easy2 %s reference", pop)
    easy2 = load_easy2_snps(ref_dir / rcfg["sources"]["easy2_eur_afref"]["file"])
    log.info("  %d SNP rows", len(easy2))

    report = {"run_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")}
    report["A_af_vs_easy2"] = check_af(ours_snps, easy2, af_col, exp["max_abs_af_diff_vs_easy2"])
    del easy2, ours_snps
    report["B_hapmap3"] = check_hm3(hm3_n, key, ours_at, exp["hm3_n_snps"])
    report["C_ldscores"] = check_ldscores(ld_dir, chroms, exp["ldscore_n_snps"], rcfg["mhc_grch37"])
    if not args.skip_mirror:
        log.info("Cross-checking LD scores against independent mirror")
        report["D_mirror"] = check_mirror(ld_dir, rcfg["ldscore_crosscheck_mirror"], chroms)

    A, B, C = report["A_af_vs_easy2"], report["B_hapmap3"], report["C_ldscores"]
    hard = {
        "A: SNP allele frequencies agree with Easy2 (fraction within threshold >= min)":
            (A["frac_af_within_threshold"] or 0) >= exp["min_frac_af_agree_vs_easy2"],
        "B: HapMap3 SNP count equals LDSC tutorial": B["count_ok"],
        "B: HapMap3 SNPs at same GRCh37 position + alleles in 1000G (build check)":
            B["frac_same_position_and_alleles"] >= exp["hm3_min_frac_found_same_alleles"],
        "C: LD-score SNP count equals documented (MHC-removed) version": C["count_ok"],
        "C: no LD-score SNPs inside the MHC region": C["n_snps_in_mhc"] == 0,
    }
    if "D_mirror" in report:
        D = report["D_mirror"]
        hard["D: Zenodo LD scores identical to mirror (all chromosomes except 6)"] = all(
            v[f"{c}.l2.ldscore.gz"] for c, v in D.items() if c != "6")
        if "6" in D:
            hard["D: Zenodo chr6 identical to mirror's MHC-removed chr6"] = D["6"]["6.l2.ldscore.gz"]
    report["hard_checks"] = hard

    (res_dir / "01c_validation_report.json").write_text(json.dumps(report, indent=2, default=str))
    lines = [f"# Reference validation ({report['run_utc']})", ""]
    lines += [f"- {'PASS' if ok else '**FAIL**'} -- {k}" for k, ok in hard.items()]
    for sec in ("A_af_vs_easy2", "B_hapmap3", "C_ldscores", "D_mirror"):
        if sec in report:
            lines += ["", f"## {sec}", "", "```json", json.dumps(report[sec], indent=2), "```"]
    (res_dir / "01c_validation_report.md").write_text("\n".join(lines) + "\n")

    for k, ok in hard.items():
        log.info("%s  %s", "PASS" if ok else "FAIL", k)
    log.info("Report: %s", res_dir / "01c_validation_report.md")
    return 0 if all(hard.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
