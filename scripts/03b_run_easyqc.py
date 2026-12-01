#!/usr/bin/env python3
"""Stage 3b -- run the Easy2 (EasyQC2) per-study QC.

    python scripts/03b_run_easyqc.py [--study KEY ...]

Renders config/easyqc_template.ecf with the thresholds in config `qc`,
saves the rendered script beside the outputs (so the exact script behind
every result is kept), and runs it with Easy2 in R.

All studies are processed in ONE Easy2 run with identical rules. Outputs
(in paths.qc_dir/easyqc/): CLEANED.<STUDY>.gz, the Easy2 report (*.rep),
AF / PZ / QQ plots, and per-step drop counts. Small outputs (report, plots,
rendered script) are copied to results/qc/easyqc/ for the repository.

R runs with LC_ALL=C so that string ordering inside CREATECPAID is plain
code-point order, identical to how 03a ordered the reference alleles.
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from pipeline_common import expand, get_logger, load_config, repo_root  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--study", nargs="*", help="study keys (default: all in config)")
    args = ap.parse_args()

    cfg = load_config()
    q = cfg["qc"]
    qc_dir = expand(cfg["paths"]["qc_dir"])
    ref_dir = expand(cfg["paths"]["reference_dir"])
    res_dir = expand(cfg["paths"]["results_dir"]) / "qc" / "easyqc"
    out_dir = qc_dir / "easyqc"
    # Easy2 never overwrites: an existing output gets a ".1" suffix instead, so a
    # re-run would leave stale files under the expected names. Start empty.
    for d in (out_dir, res_dir):
        if d.exists():
            shutil.rmtree(d)
    out_dir.mkdir(parents=True, exist_ok=True)
    res_dir.mkdir(parents=True, exist_ok=True)
    log = get_logger("03b", res_dir.parent / "03b_run_easyqc.log")

    studies = args.study or list(cfg["studies"])
    easyin = "\n".join(
        f"EASYIN --fileIn {qc_dir / 'prepared' / f'{s}.prepared.tsv.gz'} --fileInShortName {s}"
        for s in studies)
    template = (repo_root() / "config" / "easyqc_template.ecf").read_text()
    ecf = template.format(
        path_out=out_dir, easyin_lines=easyin,
        ref_file=ref_dir / f"1kg_p3_{cfg['reference']['population']}_GRCh37.cpaid.tsv.gz",
        max_se=q["max_se"], max_abs_beta=q["max_abs_beta"], min_mac=q["min_mac"],
        min_info=q["min_info"], min_maf=q["min_maf"],
        palindromic_max_ref_maf=q["palindromic_max_ref_maf"],
        af_outlier_max_abs_diff=q["af_outlier_max_abs_diff"])
    ecf_path = out_dir / "qc_rendered.ecf"
    ecf_path.write_text(ecf)
    log.info("Rendered %s for studies %s", ecf_path, studies)

    env = {**os.environ, "LC_ALL": "C", "LANG": "C"}
    rlog = res_dir.parent / "03b_easy2_console.log"
    with open(rlog, "w") as fh:
        rc = subprocess.run(["Rscript", "-e", f"library(Easy2); Easy2('{ecf_path}')"],
                            stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
    log.info("Easy2 finished with exit code %d (console log: %s)", rc, rlog)

    # Copy small outputs (reports, plots, rendered script) into the repository results.
    for f in out_dir.iterdir():
        if f.suffix in (".rep", ".png", ".pdf", ".ecf", ".log") or f.name.endswith(".rep.txt"):
            shutil.copy2(f, res_dir / f.name)
    return rc


if __name__ == "__main__":
    sys.exit(main())
