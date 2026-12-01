"""Shared helpers for the numbered pipeline scripts.

Kept deliberately small: config loading, path expansion, logging,
checksums, and running external commands with errors surfaced.
"""
from __future__ import annotations

import csv
import hashlib
import logging
import os
import subprocess
import sys
import tarfile
from datetime import datetime, timezone
from pathlib import Path

import yaml


def repo_root() -> Path:
    """Repository root (this file lives in <root>/scripts/lib/)."""
    return Path(__file__).resolve().parents[2]


def load_config(path: Path | None = None) -> dict:
    path = path or repo_root() / "config" / "config.yaml"
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def expand(p: str) -> Path:
    """Expand ~ and $VARS; resolve relative paths against the repo root."""
    out = Path(os.path.expandvars(os.path.expanduser(p)))
    return out if out.is_absolute() else repo_root() / out


def get_logger(name: str, logfile: Path | None = None) -> logging.Logger:
    log = logging.getLogger(name)
    if log.handlers:
        return log
    log.setLevel(logging.INFO)
    fmt = logging.Formatter("[%(asctime)s %(name)s] %(message)s", "%H:%M:%S")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    log.addHandler(sh)
    if logfile:
        logfile.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(logfile, mode="w", encoding="utf-8")
        fh.setFormatter(fmt)
        log.addHandler(fh)
    return log


def file_checksum(path: Path, algo: str = "md5", chunk: int = 1 << 20) -> str:
    """Streamed checksum: constant memory regardless of file size."""
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _verify(path: Path, spec: dict) -> tuple[bool, str]:
    """Check against md5 or sha256 from the config. Returns (ok, description)."""
    for algo in ("md5", "sha256"):
        if spec.get(algo):
            got = file_checksum(path, algo)
            return got == spec[algo], f"{algo} {got} (expected {spec[algo]})"
    return True, "no published checksum -- sha256 recorded in MANIFEST; pin it in config"


def fetch_verified(key: str, spec: dict, base_dir: Path, log: logging.Logger) -> dict | None:
    """Download spec['url'] to base_dir/spec['file'] and verify its checksum.

    * Skips the download if the file exists and verifies.
    * Downloads to <file>.part with curl (IPv4 forced, resumable, retried),
      and renames to the final name only after the checksum matches; a
      failing file is renamed <file>.BAD, so no later script can use it.
    Returns a manifest row, or None if verification failed.
    """
    dest = base_dir / spec["file"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and _verify(dest, spec)[0]:
        log.info("%-24s present, checksum OK", key)
    else:
        if dest.exists():
            log.info("%-24s present but checksum mismatch -- re-downloading", key)
            dest.unlink()
        log.info("%-24s downloading %s", key, spec["url"])
        part = dest.with_name(dest.name + ".part")
        # -4: force IPv4 (IPv6 is broken on some networks and curl would wait on it)
        # --retry-all-errors: also retry e.g. "HTTP/2 stream reset by server"
        #   (curl error 92, seen on Google Cloud Storage), resuming via -C -.
        run(["curl", "-4", "-L", "--fail", "--silent", "--show-error",
             "--retry", "8", "--retry-delay", "10", "--retry-all-errors",
             "-C", "-", "-o", str(part), spec["url"]])
        part.rename(dest)
        ok, desc = _verify(dest, spec)
        if not ok:
            dest.rename(dest.with_name(dest.name + ".BAD"))
            log.error("%-24s CHECKSUM FAILED: %s -- renamed to .BAD", key, desc)
            return None
        log.info("%-24s verified: %s", key, desc)
    verified = "md5" if spec.get("md5") else ("sha256" if spec.get("sha256") else "none")
    row = {"key": key, "file": spec["file"], "url": spec["url"], "bytes": dest.stat().st_size,
           "md5": file_checksum(dest, "md5"), "sha256": file_checksum(dest, "sha256"),
           "verified_against": verified,
           "downloaded_utc": datetime.fromtimestamp(dest.stat().st_mtime, timezone.utc)
                                     .strftime("%Y-%m-%dT%H:%M:%SZ")}
    if verified == "none":
        log.info("NOTE: %s has no checksum in config; to pin it set sha256: \"%s\"", key, row["sha256"])
    return row


def write_manifest(rows: list[dict], targets: list[Path]) -> None:
    for target in targets:
        target.parent.mkdir(parents=True, exist_ok=True)
        with open(target, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


def safe_extract(archive: Path, dest: Path) -> None:
    """Unpack a downloaded tar archive, refusing absolute paths, '..' and links."""
    with tarfile.open(archive) as tar:
        tar.extractall(dest, filter="data")   # Python >= 3.12 safe-extraction filter


def run(cmd: list[str] | str, **kw) -> subprocess.CompletedProcess:
    """Run a command; raise with its stderr if it fails.

    A string is run through bash with `set -o pipefail`, so a failure
    anywhere in a pipeline is caught (plain `sh -c` would only report the
    exit status of the last command).
    """
    if isinstance(cmd, str):
        cmd = ["bash", "-c", "set -euo pipefail; " + cmd]
    res = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {cmd}\n{res.stderr[-3000:]}")
    return res
