#!/usr/bin/env python3
"""Stage 1a -- download reference data and verify every file's checksum.

    python scripts/01a_download_reference.py

Sources, target paths and expected checksums all come from the `reference`
section of config/config.yaml. For each file:

  1. If it already exists and its checksum matches, it is skipped.
  2. Otherwise it is downloaded to <file>.part with curl (IPv4 forced,
     resumable, retried), its checksum is verified, and only then is it
     renamed to its final name. A file that fails verification is never
     left under its final name, so later scripts cannot pick it up.
  3. The LD-score archive is unpacked into <reference_dir>/ldsc/.

A MANIFEST.tsv recording URL, size, md5 and sha256 of every file is written
to the reference directory and copied to results/reference/, so the exact
inputs of an analysis can be cited later.
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import (expand, fetch_verified, get_logger, load_config,  # noqa: E402
                             safe_extract, write_manifest)


def main() -> int:
    cfg = load_config()
    ref_dir = expand(cfg["paths"]["reference_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "reference"
    ref_dir.mkdir(parents=True, exist_ok=True)
    log = get_logger("01a", res_dir / "01a_download_reference.log")
    log.info("Reference directory: %s", ref_dir)

    sources = cfg["reference"]["sources"]
    rows = {k: fetch_verified(k, spec, ref_dir, log) for k, spec in sources.items()}
    failures = [k for k, r in rows.items() if r is None]

    if "eur_w_ld_chr" not in failures:
        archive = ref_dir / sources["eur_w_ld_chr"]["file"]
        safe_extract(archive, archive.parent)   # idempotent
        log.info("Unpacked %s -> %s/", archive.name, archive.parent)

    write_manifest([r for r in rows.values() if r],
                   [ref_dir / "MANIFEST.tsv", res_dir / "reference_MANIFEST.tsv"])
    log.info("Manifest written: %s", ref_dir / "MANIFEST.tsv")
    if failures:
        log.error("FAILED: %s", ", ".join(failures))
        return 1
    log.info("All %d files present and verified.", len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
