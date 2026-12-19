# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Fetch and verify the two external inputs of the analysis.

1. SHCal20 calibration curve (Hogg et al. 2020, doi:10.1017/RDC.2020.59).
2. Data S1 of Surovell et al. (2026), Science 391, 1283-1288
   (doi:10.1126/science.adw9217): LA-ICP-MS analyses of tephra.

Files are written to data/raw/ and checked against data/SHA256SUMS.
The publisher's site may refuse scripted downloads. In that case the script
explains how to place the file by hand, and a second run verifies it.

Usage: uv run scripts/fetch_data.py
"""
from __future__ import annotations

import hashlib
import sys
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

SOURCES = {
    "shcal20.14c": [
        "https://intcal.org/curves/shcal20.14c",
        # Byte-identical copy distributed with the rcarbon R package.
        "https://raw.githubusercontent.com/ahb108/rcarbon/master/inst/extdata/shcal20.14c",
    ],
    "science.adw9217_data_s1.zip": [
        "https://www.science.org/doi/suppl/10.1126/science.adw9217/suppl_file/science.adw9217_data_s1.zip",
    ],
}
MANUAL = {
    "science.adw9217_data_s1.zip": (
        "Open https://doi.org/10.1126/science.adw9217 in a browser, go to\n"
        "  'Supplementary Materials' and download 'Data S1'. Save the .zip (or the\n"
        "  .xlsx inside it) to data/raw/ under its original name, then run this script again."
    ),
    "shcal20.14c": "Download it from https://intcal.org/curves/shcal20.14c and save it to data/raw/.",
}
XLSX = "science.adw9217_data_s1.xlsx"


def checksums() -> dict[str, str]:
    out = {}
    for line in (ROOT / "data" / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        out[name] = digest
    return out


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def download(name: str, want: str) -> bool:
    dest = RAW / name
    for url in SOURCES[name]:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
            data = urllib.request.urlopen(req, timeout=60).read()
        except Exception as err:  # network errors, HTTP 403, timeouts
            print(f"  {url}\n    failed: {err}")
            continue
        if hashlib.sha256(data).hexdigest() != want:
            print(f"  {url}\n    checksum mismatch (the server may have returned an error page)")
            continue
        dest.write_bytes(data)
        print(f"  downloaded from {url}")
        return True
    return False


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    sums = checksums()
    missing = []

    # SHCal20
    name = "shcal20.14c"
    print(name)
    if (RAW / name).exists() and sha256(RAW / name) == sums[name]:
        print("  present, checksum OK")
    elif not download(name, sums[name]):
        missing.append(name)

    # Data S1: accept the .xlsx directly, or the .zip that contains it.
    print(XLSX)
    xlsx, zname = RAW / XLSX, "science.adw9217_data_s1.zip"
    if xlsx.exists() and sha256(xlsx) == sums[XLSX]:
        print("  present, checksum OK")
    else:
        zpath = RAW / zname
        if not (zpath.exists() and sha256(zpath) == sums[zname]):
            download(zname, sums[zname])
        if zpath.exists() and sha256(zpath) == sums[zname]:
            with zipfile.ZipFile(zpath) as z:
                xlsx.write_bytes(z.read(XLSX))
            print("  extracted from zip")
        if not (xlsx.exists() and sha256(xlsx) == sums[XLSX]):
            if xlsx.exists():
                print("  file present but checksum differs from data/SHA256SUMS")
            missing.append(zname)

    if missing:
        print("\nManual step needed:")
        for m in missing:
            print(f"- {m}\n  {MANUAL[m]}")
        return 1
    print("\nAll inputs present and verified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
