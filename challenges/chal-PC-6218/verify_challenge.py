"""Reproduce the PC-6218 normalization check, offline or from local public sources."""
import os

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from decimal import Decimal as D
import hashlib
import json
from pathlib import Path
import subprocess
import sys

LINE_SHA256 = "76f192ff503c2337125f26ebceb1a2c0d0cc1360f1024a4808cce57c64f0bcfe"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_catalog(path):
    data = json.loads(path.read_bytes())
    matches = [p for p in data["problems"] if p["no"] == 6218]
    require(len(matches) == 1 and matches[0]["id"] == "PC-006218", "Wrong card")
    entry = matches[0]["settled"][0]
    require(entry["url"] == "https://arxiv.org/abs/1908.03453", "Citation changed")
    digest = hashlib.sha256(entry["text"].encode()).hexdigest()
    require(digest == LINE_SHA256, "Record changed. Reassess before using the draft.")
    require("~4 x 10^-28 N m / sqrt(Hz)" in entry["text"], "Unexpected units")
    print("PASS  PC-6218 settled[0] text and source match the audited entry")


def page(folder, filename, number):
    # Poppler sometimes emits unrelated font-weight warnings for the journal PDF.
    result = subprocess.run(
        ["pdftotext", "-raw", "-f", str(number), "-l", str(number),
         str(folder / filename), "-"],
        check=True, capture_output=True,
    )
    compact = "".join(result.stdout.decode("utf-8").split())
    return compact.replace("−", "-").replace("×", "x")


def check_sources(folder):
    check_catalog(folder / "founding.json")
    meta = json.loads((folder / "ahn-metadata.json").read_bytes())["message"]
    require(meta["DOI"] == "10.1038/s41565-019-0605-9", "Wrong journal article")
    require(meta["published-online"]["date-parts"][0] == [2020, 1, 13],
            "Check online publication date")
    print("PASS  Ahn et al. DOI and online date 2020-01-13")

    pre = "ahn-preprint.pdf"
    require("about6x10-28Nmforameasurementtime" in page(folder, pre, 2),
            "Preprint p. 2 torque not found")
    p3 = page(folder, pre, 3)
    require("of100secondsat" in p3 and "suredsensitivityof6x10-27Nm/√Hz" in p3,
            "Preprint p. 3 duration or sensitivity not found")
    print("PASS  Ahn preprint pp. 2-3, torque, duration and sensitivity")

    paper = page(folder, "ahn-published.pdf", 3)
    # The 100 s equation has unreliable math glyphs in the PDF text layer.
    # Check the visually transcribed torque below by inverting the clean ASD.
    require("measurementtimeof100s" in paper, "Journal duration not found")
    require("measuredsensitivityof(4.2±1.2)x10-27NmHz-1/2" in paper,
            "Journal sensitivity not found")
    require("averagevalue4.3x10-27NmHz-1/2" in paper, "Check Fig. 3e")
    require("externaltorqueexertedonasilicananosphere" in paper,
            "Check the torque sensor geometry")
    print("PASS  Journal PDF p. 3, duration, sensitivity, Fig. 3e and nanosphere")

    proposal = page(folder, "revival.pdf", 9)
    require("torquesontheorderof10-30Nmareobservable" in proposal,
            "Check the revival proposal on p. 9")
    print("PASS  Revival preprint p. 9 gives a torque in N m")


def check_numbers():
    # Inputs from the two Ahn versions are separate. Both use a 100 s window.
    seconds = D("100")
    root_time = seconds.sqrt()
    card = D("4e-28")  # nominal value of the rounded catalogue claim
    pre_torque, pre_asd = D("6e-28"), D("6e-27")
    torque = (D("4.2e-28"), D("1.2e-28"))
    asd = (D("4.2e-27"), D("1.2e-27"))
    require(pre_torque * root_time == pre_asd, "Preprint conversion failed")
    require(tuple(x / root_time for x in asd) == torque, "Journal conversion failed")
    require(card < asd[0] - asd[1], "Check the published uncertainty")
    require(card / root_time == D("4e-29"), "Check implied torque")
    print("PC-6218 | Ahn convention: torque ASD = torque uncertainty * sqrt(time)")
    print(f"Duration = {seconds} s, sqrt(time) = {root_time} sqrt(s)")
    print(f"Preprint: {pre_torque} N m -> {pre_asd} N m / sqrt(Hz)")
    print(f"Journal: ({torque[0]} +/- {torque[1]}) N m "
          f"-> ({asd[0]} +/- {asd[1]}) N m / sqrt(Hz)")
    print(f"Catalogue: ~{card} N m / sqrt(Hz) -> ~{card / root_time} N m in 100 s")
    print(f"Preprint / nominal catalogue ASD = {pre_asd / card}")
    print(f"Journal central / nominal catalogue ASD = {asd[0] / card}")
    print("PASS  Both sources contradict the catalogue sensitivity.")
    print("The revival target is a torque. A direct ratio to an ASD has units.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--catalog", type=Path, help="Local commons_founding.json")
    options.add_argument("--sources", type=Path, help="Local files named as in sources.md")
    args = parser.parse_args()
    if args.sources:
        check_sources(args.sources)
    elif args.catalog:
        check_catalog(args.catalog)
    check_numbers()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, IndexError, OSError, subprocess.CalledProcessError) as exc:
        sys.exit(f"FAIL  {exc}")
