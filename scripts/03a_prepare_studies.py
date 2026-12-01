#!/usr/bin/env python3
"""Stage 3a -- put every study into one standard format (no QC decisions here).

    python scripts/03a_prepare_studies.py [--study KEY ...]

Each study arrives in its own format and build. This step only REFORMATS,
so that one Easy2 script (03b) can apply identical QC rules to all studies:

  1. Column mapping via config `qc.adapters.<STUDY>` (effect allele = ALT).
  2. Derived columns: P from -log10 P where no P is given; EAF as the
     case/control-weighted average where only those are given; N and the
     effective sample size NEFF = 4 / (1/N_cases + 1/N_controls).
  3. FinnGen only: imputation INFO joined from the extracted annotation (02b).
  4. FinnGen only: GRCh38 -> GRCh37 with UCSC liftOver. A variant is kept
     only if it maps to the SAME chromosome with the SAME length as its REF
     allele; failures are counted, not silently dropped. The lifted position
     is cross-checked against FinnGen's own b37 coordinate.
  5. N_AT_POS_STUDY: number of study variants at the same GRCh37 position
     (used by the multi-allelic rule in 03b).
  6. Autosomes only.

It also writes the reference in Easy2's format, keyed by `cpaid`
(CHR:POS:A1_A2, alleles in alphabetical order -- exactly the key Easy2's
CREATECPAID builds, so study and reference meet on identical keys).

Memory: everything runs per chromosome (tabix region queries), in parallel.
"""
from __future__ import annotations

import argparse
import gzip
import json
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, get_logger, load_config, run  # noqa: E402

STR = "string[pyarrow]"
OUT_COLS = ["MARKER", "CHR", "POS", "EA", "NEA", "BETA", "SE", "P", "MLOG10P", "EAF",
            "N", "NEFF", "INFO", "LOW_CONF", "N_AT_POS_STUDY"]


def gz_header(path: Path) -> list[str]:
    with gzip.open(path, "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")


def chrom_namer(path: Path):
    """Return a function mapping 1..22 to the chromosome names used in a tabix file."""
    names = set(run(["tabix", "-l", str(path)]).stdout.split())
    return (lambda c: f"chr{c}") if any(n.startswith("chr") for n in names) else (lambda c: str(c))


# ----------------------------------------------------------------- reference
def build_easy2_reference(ref_tsv: Path, out: Path, pop: str, threads: int, log) -> None:
    """1000G EUR reference -> Easy2 MERGE file keyed by cpaid (alphabetical allele order)."""
    if out.exists():
        log.info("Easy2 reference exists: %s", out.name)
        return
    af = f"{pop}_AF"
    tmp = out.with_name(out.name + ".tsv.part")
    for i, ch in enumerate(pd.read_csv(
            ref_tsv, sep="\t", chunksize=4_000_000,
            usecols=["CHR", "POS", "REF", "ALT", af, "MAF", "PALINDROMIC", "N_AT_POS"],
            dtype={"CHR": "int8", "POS": "int32", "REF": STR, "ALT": STR, af: "float64",
                   "MAF": "float64", "PALINDROMIC": "int8", "N_AT_POS": "int8"})):
        alt_first = ch["ALT"] < ch["REF"]           # code-point order == R's C-locale order
        a1 = ch["REF"].where(~alt_first, ch["ALT"])
        a2 = ch["ALT"].where(~alt_first, ch["REF"])
        eaf = ch[af].where(alt_first, 1 - ch[af])   # frequency of a1
        pd.DataFrame({"cpaid": ch["CHR"].astype(STR) + ":" + ch["POS"].astype(STR) + ":" + a1 + "_" + a2,
                      "a1": a1, "a2": a2, "eaf": eaf, "maf": ch["MAF"],
                      "palin": ch["PALINDROMIC"], "nallele": ch["N_AT_POS"]}).to_csv(
            tmp, sep="\t", index=False, header=(i == 0), mode="w" if i == 0 else "a",
            float_format="%.6g")
    run(f"bgzip -@ {threads} -c '{tmp}' > '{out}' && rm '{tmp}'")
    log.info("Wrote Easy2 reference %s", out.name)


# ----------------------------------------------------------------- liftover
def liftover(df: pd.DataFrame, chrom: int, chain: Path, min_match: float, tmp: Path) -> tuple[pd.DataFrame, dict]:
    """Lift POS (GRCh38) to GRCh37. Keeps same-chromosome, same-length, SAME-STRAND mappings only.

    Strand: some segments are inverted between GRCh38 and GRCh37. A variant
    mapping there lands on the '-' strand, and its alleles would need
    reverse-complementing (A<->T, C<->G). Left as they are, a non-palindromic
    SNP no longer matches the reference (and is dropped later), but a
    palindromic SNP (A/T, C/G) silently matches with its effect allele
    reversed. A BED6 with strand '+' makes liftOver report the output strand,
    and '-' mappings are dropped and counted. (Complementing instead would
    also require re-normalising indels against the genome.)
    """
    n = len(df)
    bed_in, bed_out, unmapped = tmp / f"in{chrom}.bed", tmp / f"out{chrom}.bed", tmp / f"un{chrom}.bed"
    start = df["POS"].to_numpy(np.int64) - 1
    end = start + df["REF"].str.len().to_numpy(np.int64)
    pd.DataFrame({"c": f"chr{chrom}", "s": start, "e": end, "i": np.arange(n), "score": 0, "strand": "+"}).to_csv(
        bed_in, sep="\t", header=False, index=False)
    run(["liftOver", f"-minMatch={min_match}", str(bed_in), str(chain), str(bed_out), str(unmapped)])
    m = pd.read_csv(bed_out, sep="\t", header=None, names=["c", "s", "e", "i", "score", "strand"],
                    dtype={"c": str, "s": np.int64, "e": np.int64, "i": np.int64, "strand": str})
    idx = m["i"].to_numpy()
    same_chr = (m["c"] == f"chr{chrom}").to_numpy()
    same_len = (m["e"] - m["s"]).to_numpy() == (end[idx] - start[idx])
    plus = (m["strand"] == "+").to_numpy()
    keep = same_chr & same_len & plus
    stats = {"lift_in": n, "lift_unmapped": n - len(m),
             "lift_other_chrom": int((~same_chr).sum()),
             "lift_length_changed": int((same_chr & ~same_len).sum()),
             "lift_minus_strand": int((same_chr & same_len & ~plus).sum())}
    out = df.iloc[idx[keep]].copy()
    out["POS"] = (m["s"].to_numpy()[keep] + 1).astype(np.int32)
    stats["lift_kept"] = len(out)
    return out, stats


# ----------------------------------------------------------------- per chromosome
def tabix_frame(path: Path, region: str, header: list[str]) -> pd.DataFrame:
    proc = subprocess.Popen(["tabix", str(path), region], stdout=subprocess.PIPE)
    df = pd.read_csv(proc.stdout, sep="\t", header=None, names=header, dtype=str,
                     na_values=["NA", ""], keep_default_na=False)
    if proc.wait() != 0:
        raise RuntimeError(f"tabix failed for {path} {region}")
    return df


def prepare_chrom(chrom: int, ctx: dict) -> dict:
    a = ctx["adapter"]
    df = tabix_frame(ctx["raw"], ctx["chrom_name"](chrom), ctx["header"])
    st = {"chrom": chrom, "raw_rows": len(df)}
    out = pd.DataFrame({
        "CHR": np.int8(chrom),
        "POS": df[a["pos"]].astype(np.int32),
        "REF": df[a["ref"]].astype(STR), "ALT": df[a["alt"]].astype(STR),
        "BETA": pd.to_numeric(df[a["beta"]], errors="coerce"),
        "SE": pd.to_numeric(df[a["se"]], errors="coerce"),
        "MLOG10P": pd.to_numeric(df[a["mlog10p"]], errors="coerce"),
    })
    out["P"] = (pd.to_numeric(df[a["p"]], errors="coerce") if "p" in a
                else np.power(10.0, -out["MLOG10P"]))
    nca, nco = ctx["n_cases"], ctx["n_controls"]
    if "eaf" in a:
        out["EAF"] = pd.to_numeric(df[a["eaf"]], errors="coerce")
    else:
        out["EAF"] = (nca * pd.to_numeric(df[a["eaf_cases"]], errors="coerce")
                      + nco * pd.to_numeric(df[a["eaf_controls"]], errors="coerce")) / (nca + nco)
    out["LOW_CONF"] = ((df[a["low_confidence"]].str.lower() == "true").astype(np.int8)
                       if "low_confidence" in a else np.int8(0))
    out["MARKER"] = (ctx["chrom_name"](chrom) + ":" + out["POS"].astype(STR) + ":"
                     + out["REF"] + ":" + out["ALT"])          # build-native id, traceable to the source

    if a.get("info_from_annotation"):                       # FinnGen: join on GRCh38 key
        info = tabix_frame(ctx["info_file"], ctx["info_chrom_name"](chrom), ctx["info_header"])
        info = pd.DataFrame({"POS": info["pos"].astype(np.int32), "REF": info["ref"].astype(STR),
                             "ALT": info["alt"].astype(STR),
                             "INFO": pd.to_numeric(info["INFO"], errors="coerce"),
                             "B37": info["b37_coord"].astype(STR)}).drop_duplicates(["POS", "REF", "ALT"])
        out = out.merge(info, on=["POS", "REF", "ALT"], how="left")
        st["info_missing"] = int(out["INFO"].isna().sum())
    else:
        out["INFO"] = np.nan

    if a.get("liftover"):
        with tempfile.TemporaryDirectory() as td:
            out, lst = liftover(out, chrom, ctx["chain"], ctx["min_match"], Path(td))
        st.update(lst)
        if "B37" in out:   # FinnGen's own GRCh37 position; format checked at run time
            b37pos = pd.to_numeric(out["B37"].str.extract(r"^(?:chr)?[0-9XYM]+[:_](\d+)")[0], errors="coerce")
            has = b37pos.notna()
            st["b37_available"] = int(has.sum())
            st["b37_agree"] = int((b37pos[has] == out.loc[has, "POS"]).sum())

    out["N"] = nca + nco
    out["NEFF"] = round(4 / (1 / nca + 1 / nco), 1)
    out["EA"], out["NEA"] = out["ALT"], out["REF"]
    out = out.sort_values("POS", kind="stable")
    out["N_AT_POS_STUDY"] = out.groupby("POS")["POS"].transform("size").astype(np.int16)
    out[OUT_COLS].to_csv(ctx["tmp"] / f"chr{chrom}.tsv", sep="\t", header=False, index=False,
                         na_rep="NA", float_format="%.6g")
    st["written"] = len(out)
    return st


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", nargs="*", help="study keys (default: all in config)")
    args = ap.parse_args()

    cfg = load_config()
    q, rcfg = cfg["qc"], cfg["reference"]
    ref_dir = expand(cfg["paths"]["reference_dir"])
    raw_dir = expand(cfg["paths"]["raw_sumstats_dir"])
    qc_dir = expand(cfg["paths"]["qc_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "qc"
    (qc_dir / "prepared").mkdir(parents=True, exist_ok=True)
    log = get_logger("03a", res_dir / "03a_prepare_studies.log")
    threads = int(cfg["compute"]["threads"])

    pop = rcfg["population"]
    build_easy2_reference(ref_dir / f"1kg_p3_{pop}_GRCh37.af.tsv.gz",
                          ref_dir / f"1kg_p3_{pop}_GRCh37.cpaid.tsv.gz", pop, threads, log)

    summary_path = res_dir / "03a_prepare_summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.exists() else {}
    for study in (args.study or list(cfg["studies"])):
        s, a = cfg["studies"][study], q["adapters"][study]
        raw = raw_dir / s["sources"]["sumstats"]["file"]
        ctx = {"adapter": a, "raw": raw, "header": gz_header(raw), "chrom_name": chrom_namer(raw),
               "n_cases": s["n_cases"], "n_controls": s["n_controls"],
               "chain": ref_dir / rcfg["sources"][q["liftover"]["chain_key"]]["file"],
               "min_match": q["liftover"]["min_match"]}
        if a.get("info_from_annotation"):
            ctx["info_file"] = raw_dir / s["info_annotation"]["output"]
            ctx["info_header"] = gz_header(ctx["info_file"])
            ctx["info_chrom_name"] = chrom_namer(ctx["info_file"])
        out = qc_dir / "prepared" / f"{study}.prepared.tsv.gz"
        with tempfile.TemporaryDirectory(dir=qc_dir) as td:
            ctx["tmp"] = Path(td)
            log.info("%s: preparing %s (%d workers)", study, raw.name, threads)
            with ThreadPoolExecutor(max_workers=threads) as ex:
                stats = list(ex.map(lambda c: prepare_chrom(c, ctx), q["chromosomes"]))
            parts = " ".join(f"'{td}/chr{c}.tsv'" for c in q["chromosomes"])
            header = "\\t".join(OUT_COLS)
            run(f"{{ printf '{header}\\n'; cat {parts}; }} | bgzip -@ {threads} > '{out}'")
        total = {k: sum(x.get(k, 0) for x in stats) for k in stats[0] if k != "chrom"}
        summary[study] = {"output": str(out), "per_chrom": stats, "total": total}
        log.info("%s: %s", study, json.dumps(total))

    summary_path.write_text(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
