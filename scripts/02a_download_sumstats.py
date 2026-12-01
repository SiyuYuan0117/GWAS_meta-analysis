#!/usr/bin/env python3
"""Stage 2a -- download study summary statistics and the known answer, then inventory them.

    python scripts/02a_download_sumstats.py

Every file listed under `studies.*.sources` and `known_answer.*.sources` in
config/config.yaml is downloaded to paths.raw_sumstats_dir and verified
against its published checksum (same mechanism as Stage 1; see
pipeline_common.fetch_verified).

Then each summary-statistics file is inventoried WITHOUT loading it into
memory (streamed): header columns, number of variant rows, chromosomes
present. The inventory goes to results/sumstats/02a_inventory.{md,json}.
Stage 3's column mapping is written against this inventory, not against
assumptions about the format.
"""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import (expand, fetch_verified, get_logger, load_config,  # noqa: E402
                             run, write_manifest)


def inventory(path: Path) -> dict:
    with gzip.open(path, "rt") as fh:          # bgzip is gzip-compatible
        header = fh.readline().rstrip("\n").split("\t")
        first = fh.readline().rstrip("\n").split("\t")
    n_rows = int(run(f"zcat '{path}' | wc -l").stdout.strip()) - 1
    chroms = run(["tabix", "-l", str(path)]).stdout.split()
    return {"file": path.name, "n_columns": len(header), "columns": header,
            "n_variant_rows": n_rows, "chromosomes": chroms,
            "first_row": dict(zip(header, first))}


def main() -> int:
    cfg = load_config()
    raw_dir = expand(cfg["paths"]["raw_sumstats_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "sumstats"
    log = get_logger("02a", res_dir / "02a_download_sumstats.log")
    log.info("Raw summary-statistics directory: %s", raw_dir)

    entries = {**{f"study:{k}": v for k, v in cfg["studies"].items()},
               **{f"known:{k}": v for k, v in cfg["known_answer"].items()}}
    rows, failures, inv = [], [], {}
    for name, entry in entries.items():
        for part, spec in entry["sources"].items():
            r = fetch_verified(f"{name}:{part}", spec, raw_dir, log)
            if r:
                rows.append(r)
            else:
                failures.append(f"{name}:{part}")
        if f"{name}:sumstats" not in failures:
            path = raw_dir / entry["sources"]["sumstats"]["file"]
            log.info("Inventorying %s", path.name)
            inv[name] = {"label": entry["label"], "build": entry["build"], **inventory(path)}
            log.info("  %d columns, %d variant rows, chromosomes %s",
                     inv[name]["n_columns"], inv[name]["n_variant_rows"],
                     ",".join(inv[name]["chromosomes"]))

    write_manifest(rows, [raw_dir / "MANIFEST.tsv", res_dir / "sumstats_MANIFEST.tsv"])
    (res_dir / "02a_inventory.json").write_text(json.dumps(inv, indent=2))
    md = ["# Summary-statistics inventory", ""]
    for name, d in inv.items():
        md += [f"## {name}: {d['label']}", "",
               f"- file: `{d['file']}` ({d['build']})",
               f"- variant rows: {d['n_variant_rows']:,}",
               f"- chromosomes: {', '.join(d['chromosomes'])}",
               f"- columns ({d['n_columns']}): `{' '.join(d['columns'])}`", "",
               "First row:", "", "| column | value |", "|---|---|"]
        md += [f"| `{k}` | `{v}` |" for k, v in d["first_row"].items()] + [""]
    (res_dir / "02a_inventory.md").write_text("\n".join(md))
    log.info("Inventory: %s", res_dir / "02a_inventory.md")

    if failures:
        log.error("FAILED: %s", ", ".join(failures))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
