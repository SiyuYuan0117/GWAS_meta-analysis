#!/usr/bin/env python3
"""Stage 1b -- build the allele / allele-frequency reference from 1000 Genomes.

    python scripts/01b_build_af_reference.py

Input : 1000 Genomes phase 3 sites VCF (GRCh37), downloaded by 01a.
Output: <reference_dir>/1kg_p3_<POP>_GRCh37.af.tsv.gz (+ .tbi), one row per
        (variant, alternative allele), columns:

  CHR POS REF ALT <POP>_AF MAF TYPE PALINDROMIC N_AT_POS VARID

(no rsID column: the phase 3 v5c sites VCF has '.' in its ID field throughout).
Second output: <reference_dir>/ldsc/hm3_GRCh37_positions.tsv.gz -- rsID, CHR,
BP, A1, A2 for the HapMap3 SNPs, which LDSC needs (see build_hm3_key).

What the reference is for (Stage 3)
-----------------------------------
Each study reports an effect for one allele (the "effect allele"). Before
studies can be combined, every study's effect must refer to the SAME
allele, on the SAME DNA strand. The reference supplies, for each position:
  * which two alleles exist there (REF/ALT) -- so a study's alleles can be
    checked, and flipped if the study coded the other allele as "effect";
  * how common ALT is in Europeans (<POP>_AF) -- so a study's reported
    allele frequency can be compared with it. A large disagreement means
    alleles were mislabelled, or the study population differs.

Columns that support later QC decisions
---------------------------------------
PALINDROMIC  1 for A/T and C/G SNPs. On the opposite DNA strand A<->T and
             C<->G, so an A/T SNP read from the other strand is still A/T:
             the alleles alone cannot reveal a strand flip. Only allele
             frequency can (an allele at 0.2 on one strand appears at 0.8
             if the strand is flipped), and that fails when the frequency
             is near 0.5. Stage 3 decides how to treat these.
N_AT_POS     number of distinct REF/ALT records at this position (before the
             monomorphic filter). >1 means a multi-allelic site, or a SNP
             and an indel sharing a position, so CHR:POS alone does not
             identify a variant there; matching must also use the alleles.
VARID        CHR:POS:REF:ALT, an identifier that is unique even at
             multi-allelic sites.

Processing (per chromosome, in parallel)
----------------------------------------
  bcftools view  -v snps,indels   drop structural variants (<CN0>, <INS:ME>, ...)
  bcftools norm  -m -any          split multi-allelic records into one row
                                  per ALT allele (<POP>_AF is split with them)
  bcftools query                  CHR POS ID REF ALT <POP>_AF
then in pandas: count records per position, drop variants monomorphic in
<POP> (AF exactly 0 or 1) if configured, and add the derived columns.

Memory: bcftools output is streamed straight into pandas, and text columns
use Arrow strings (~5x smaller than Python strings). The largest chromosome
(chr2, ~7M records) needs roughly 1-1.5 GB, so `compute.threads` workers
stay well inside the memory budget.

Not done here (flagged in METHODS.md): indels are not re-left-aligned
against the reference genome FASTA. Stage 3 will measure how many study
indels fail to match because of representation differences.
"""
from __future__ import annotations

import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, get_logger, load_config, run  # noqa: E402

STR = "string[pyarrow]"


def process_chrom(chrom: int, vcf: Path, pop: str, vtypes: str,
                  drop_mono: bool, tmp_dir: Path) -> dict:
    af_tag = f"{pop}_AF"
    # The v5c sites VCF carries no rsIDs (ID is '.' throughout), so ID is not extracted.
    cmd = (f"set -o pipefail; bcftools view -r {chrom} -v {vtypes} -Ou '{vcf}' "
           f"| bcftools norm -m -any -Ou "
           f"| bcftools view -v {vtypes} -Ou "
           f"| bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/{af_tag}\\n'")
    proc = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    df = pd.read_csv(proc.stdout, sep="\t", header=None,
                     names=["CHR", "POS", "REF", "ALT", af_tag],
                     dtype={"CHR": "int8", "POS": "int32",
                            "REF": STR, "ALT": STR, af_tag: STR})
    err = proc.stderr.read().decode()
    if proc.wait() != 0:
        raise RuntimeError(f"chr{chrom}: bcftools pipeline failed:\n{err[-2000:]}")
    stats = {"chrom": chrom, "n_records": len(df)}

    # After the split, no AF field may still hold a comma-separated list.
    if df[af_tag].str.contains(",", regex=False).any():
        raise RuntimeError(f"chr{chrom}: {af_tag} still multi-valued after norm -m -any")

    df["N_AT_POS"] = df.groupby("POS")["POS"].transform("size").astype("int8")
    # float64, not float32: 1 - 0.9901 in float32 prints as 0.00990003
    df[af_tag] = pd.to_numeric(df[af_tag], errors="coerce")
    stats["n_missing_af"] = int(df[af_tag].isna().sum())
    df = df.dropna(subset=[af_tag])

    if drop_mono:
        mono = (df[af_tag] <= 0) | (df[af_tag] >= 1)
        stats["n_monomorphic_dropped"] = int(mono.sum())
        df = df[~mono]

    ref, alt = df["REF"], df["ALT"]
    is_snp = (ref.str.len() == 1) & (alt.str.len() == 1)
    pal = (((ref == "A") & (alt == "T")) | ((ref == "T") & (alt == "A"))
           | ((ref == "C") & (alt == "G")) | ((ref == "G") & (alt == "C")))
    df["TYPE"] = pd.Series("INDEL", index=df.index, dtype=STR).mask(is_snp, "SNP")
    df["PALINDROMIC"] = (is_snp & pal).astype("int8")
    af = df[af_tag]
    df["MAF"] = af.where(af <= 0.5, 1 - af)
    df["VARID"] = (df["CHR"].astype(STR) + ":" + df["POS"].astype(STR) + ":" + ref + ":" + alt)

    cols = ["CHR", "POS", "REF", "ALT", af_tag, "MAF", "TYPE",
            "PALINDROMIC", "N_AT_POS", "VARID"]
    df[cols].to_csv(tmp_dir / f"chr{chrom}.tsv", sep="\t", header=False, index=False,
                    float_format="%.6g")

    stats.update({
        "n_kept": len(df),
        "n_snp": int(is_snp.sum()),
        "n_indel": int((~is_snp).sum()),
        "n_palindromic_snp": int(df["PALINDROMIC"].sum()),
        "n_at_shared_position": int((df["N_AT_POS"] > 1).sum()),
    })
    return stats


def main() -> int:
    cfg = load_config()
    rcfg = cfg["reference"]
    pop = rcfg["population"]
    ref_dir = expand(cfg["paths"]["reference_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "reference"
    log = get_logger("01b", res_dir / "01b_build_af_reference.log")
    threads = int(cfg["compute"]["threads"])

    vcf = ref_dir / rcfg["sources"]["kg_sites_vcf"]["file"]
    if not vcf.exists():
        log.error("Missing %s -- run 01a_download_reference.py first", vcf)
        return 1
    out = ref_dir / f"1kg_p3_{pop}_GRCh37.af.tsv.gz"
    tmp_dir = ref_dir / "af_build_tmp"
    tmp_dir.mkdir(exist_ok=True)

    log.info("Building %s from %s (%d workers)", out.name, vcf.name, threads)
    with ThreadPoolExecutor(max_workers=threads) as ex:
        futs = [ex.submit(process_chrom, c, vcf, pop, rcfg["af_reference"]["variant_types"],
                          rcfg["af_reference"]["drop_monomorphic_in_population"], tmp_dir)
                for c in rcfg["chromosomes"]]
        stats = []
        for f in futs:
            s = f.result()
            stats.append(s)
            log.info("chr%-2d kept %9d of %9d (SNP %9d, indel %8d, palindromic %7d, shared-pos %6d)",
                     s["chrom"], s["n_kept"], s["n_records"], s["n_snp"], s["n_indel"],
                     s["n_palindromic_snp"], s["n_at_shared_position"])

    header = "\t".join(["CHR", "POS", "REF", "ALT", f"{pop}_AF", "MAF", "TYPE",
                        "PALINDROMIC", "N_AT_POS", "VARID"])
    parts = " ".join(f"'{tmp_dir}/chr{c}.tsv'" for c in rcfg["chromosomes"])
    run(f"{{ printf '{header}\\n'; cat {parts}; }} | bgzip -@ {threads} > '{out}'")
    run(["tabix", "-f", "-s", "1", "-b", "2", "-e", "2", "-S", "1", str(out)])
    run(f"rm -rf '{tmp_dir}'")

    total = {k: sum(s.get(k, 0) for s in stats) for k in stats[0] if k != "chrom"}
    summary = {"output": str(out), "population": pop, "per_chrom": stats, "total": total}
    (res_dir / "01b_af_reference_summary.json").write_text(json.dumps(summary, indent=2))
    log.info("TOTAL kept %d variants (SNP %d, indel %d); palindromic SNPs %d; "
             "at shared positions %d; dropped monomorphic-in-%s %d; missing AF %d",
             total["n_kept"], total["n_snp"], total["n_indel"], total["n_palindromic_snp"],
             total["n_at_shared_position"], pop, total.get("n_monomorphic_dropped", 0),
             total["n_missing_af"])
    log.info("Wrote %s (+ .tbi)", out)

    hm3_key = build_hm3_key(ref_dir, rcfg)
    log.info("Wrote %s: %d of %d HapMap3 SNPs have a GRCh37 position in the LD-score files",
             hm3_key["path"], hm3_key["n_with_position"], hm3_key["n_hm3"])
    summary["hm3_key"] = hm3_key
    (res_dir / "01b_af_reference_summary.json").write_text(json.dumps(summary, indent=2))
    return 0


def build_hm3_key(ref_dir: Path, rcfg: dict) -> dict:
    """rsID -> GRCh37 position table for the HapMap3 SNPs LDSC uses.

    LDSC matches SNPs by rsID, but modern summary statistics are keyed by
    chromosome:position:alleles and often lack rsIDs. The LD-score files
    contain rsID + CHR + BP (GRCh37); w_hm3.snplist contains rsID + alleles.
    Joining them gives the key Stage 3 needs to attach rsIDs to HapMap3 SNPs.
    """
    hm3 = pd.read_csv(ref_dir / rcfg["sources"]["hm3_snplist"]["file"], sep=r"\s+",
                      dtype={"SNP": STR, "A1": STR, "A2": STR})
    ld_dir = ref_dir / "ldsc" / "eur_w_ld_chr"
    pos = pd.concat([pd.read_csv(ld_dir / f"{c}.l2.ldscore.gz", sep="\t",
                                 usecols=["CHR", "SNP", "BP"],
                                 dtype={"CHR": "int8", "SNP": STR, "BP": "int32"})
                     for c in rcfg["chromosomes"]], ignore_index=True)
    key = hm3.merge(pos, on="SNP", how="inner")[["SNP", "CHR", "BP", "A1", "A2"]]
    key = key.sort_values(["CHR", "BP"])
    path = ref_dir / "ldsc" / "hm3_GRCh37_positions.tsv.gz"
    key.to_csv(path, sep="\t", index=False, compression="gzip")
    return {"path": str(path), "n_hm3": len(hm3), "n_ldscore": len(pos),
            "n_with_position": len(key)}


if __name__ == "__main__":
    sys.exit(main())
