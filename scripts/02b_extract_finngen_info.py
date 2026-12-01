#!/usr/bin/env python3
"""Stage 2b -- get per-variant imputation INFO for FinnGen R12.

    python scripts/02b_extract_finngen_info.py

Why: the released FinnGen summary statistics contain no INFO column and are
not INFO-filtered (a random sample found 5.2% of released variants with
INFO < 0.6; scripts/tools/check_finngen_info_filter.py). Winkler et al.
filter on imputation quality, and so did FinnGen's own meta-analysis.

How: FinnGen's annotation file (32 GB, 1,017 columns, mostly per-batch
counts) is downloaded once with resume and verified against its published
md5. Only the configured columns are extracted, located by header name (not
by hard-coded position). The result is bgzipped and tabix-indexed (~0.5 GB),
and the 32 GB source is deleted if `delete_source_after_extract` is true.

Columns kept (config: studies.FINNGEN_R12.info_annotation.keep_columns):
  chr pos ref alt  -- GRCh38 variant, identical keying to the summary stats
  INFO             -- imputation quality (0..1)
  rsid             -- dbSNP id, for LDSC
  b37_coord        -- FinnGen's own GRCh37 coordinate: an independent check
                      on our liftOver in Stage 3
"""
from __future__ import annotations

import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, fetch_verified, get_logger, load_config, run  # noqa: E402


def main() -> int:
    cfg = load_config()
    raw_dir = expand(cfg["paths"]["raw_sumstats_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "sumstats"
    log = get_logger("02b", res_dir / "02b_extract_finngen_info.log")
    spec = cfg["studies"]["FINNGEN_R12"]["info_annotation"]
    threads = int(cfg["compute"]["threads"])
    out = raw_dir / spec["output"]

    if out.exists() and Path(str(out) + ".tbi").exists():
        log.info("%s already exists -- nothing to do", out)
        return 0

    src = raw_dir / spec["file"]
    row = fetch_verified("FINNGEN_R12:info_annotation", spec, raw_dir, log)
    if row is None:
        return 1

    with gzip.open(src, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    missing = [c for c in spec["keep_columns"] if c not in header]
    if missing:
        log.error("Columns not found in annotation header: %s", missing)
        return 1
    fields = ",".join(str(header.index(c) + 1) for c in spec["keep_columns"])
    log.info("Extracting columns %s (fields %s) -- streaming ~32 GB", spec["keep_columns"], fields)

    tmp = out.with_name(out.name + ".part")
    run(f"bgzip -dc -@ {threads} '{src}' | cut -f {fields} | bgzip -@ {threads} > '{tmp}'")
    tmp.rename(out)
    run(["tabix", "-f", "-s", "1", "-b", "2", "-e", "2", "-S", "1", str(out)])
    n = int(run(f"zcat '{out}' | wc -l").stdout.strip()) - 1
    log.info("Wrote %s: %d variants, %.2f GB", out, n, out.stat().st_size / 1e9)

    # Append the verified source to the Stage 2 manifest (provenance), then delete it.
    manifest = res_dir / "sumstats_MANIFEST.tsv"
    with open(manifest, "a", encoding="utf-8") as fh:
        fh.write("\t".join(str(row[k]) for k in row) + "\n")
    if spec.get("delete_source_after_extract"):
        src.unlink()
        log.info("Deleted source %s (md5 recorded in %s)", src.name, manifest.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
