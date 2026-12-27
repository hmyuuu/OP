"""Check PC-6178's two source roles and the mathematical distinction they obscure."""

import argparse
import hashlib
import json
import os
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import unicodedata


for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

CARD = "https://openrsi.foundation/openrsi-physics/data/commons/p/308.json"
FIELDS = ("id", "title", "statement", "checked", "sources", "evidence", "year")
CARD_HASH = "ee4fd68b2d605b7b2f3e5b33a3b1aa9b29524f76e2be1a4db55885d98b032628"
# Each entry pins the PDF and locates passages for human inspection.
PAPERS = {
    "earliest": (
        "https://arxiv.org/pdf/2402.07990v1",
        "2b3f25c1c0d2569bec5105ab55b6940e003ed2d511052f38a3a5fdfb8bb2d6b9",
        {2: ("one-dimensional ring", "(1.3)"), 3: ("theorem 1.1", "on the ring"),
         15: ("outlook", "general tasks of quantum routing")},
    ),
    "ring": (
        "https://arxiv.org/pdf/2402.07990v2",
        "2d9a2c21e99e16049d4ecbf189e4cdd88f744a15633a4f65b0d06e3ea5d69d25",
        {2: ("one-dimensional ring", "(1.4)"), 3: ("theorem 1.1", "(1.9)"),
         15: ("outlook", "general tasks of quantum routing")},
    ),
    "star": (
        "https://arxiv.org/pdf/2505.16948v1",
        "83fb956df1f6e38efe98fc7fafba07d13e22b6cd291486df638ed1e2e15fef95",
        {3: ("shift-by-one", "[38]"), 5: ("fig. 3", "global transposition"),
         12: ("proof of theorem 4.1",), 13: ("corollary 4.5", "star graph"),
         15: ("similar lower bound", "more general time-dependent")},
    ),
    "journal": (
        "https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=958987",
        "fc16347b2d726a05e159c1fa94885bd9c0447391be0c6ab53de0836739c0bdf3",
        {3: ("shift-by-one", "[38]"), 6: ("fig. 3", "global transposition"),
         12: ("proof of theorem 4.", "(44)", "(46)", "corollary 1"),
         14: ("vi. discussion", "more general time dependence"),
         15: ("we conjecture", "similar lower bound"),
         25: ("[38] c. yin", "052419")},
    ),
}


def require(ok, message):
    if not ok:
        raise SystemExit("REVIEW NEEDED - " + message)


def load(name, url, folder):
    if folder is not None:
        return (folder / name).read_bytes()
    return subprocess.run(
        ["curl", "-q", "--fail", "--silent", "--show-error", "--location",
         "--max-time", "50", "--proto", "=https", url],
        stdout=subprocess.PIPE, check=True,
    ).stdout


def sources(folder):
    card = json.loads(load("p308.json", CARD, folder))["PC-006178"]
    selection = {key: card[key] for key in FIELDS}
    data = json.dumps(selection, ensure_ascii=False, sort_keys=True,
                      separators=(",", ":")).encode()
    digest = hashlib.sha256(data).hexdigest()
    print("PC-6178 selected fields SHA-256", digest)
    for source in card["sources"]:
        print(" ", source["url"], "=>", source["role"])
    require(digest == CARD_HASH, "the card changed. Review current wording and roles.")
    for name, (url, expected, anchors) in PAPERS.items():
        pdf = load(name + ".pdf", url, folder)
        digest = hashlib.sha256(pdf).hexdigest()
        print(name, "PDF SHA-256", digest)
        require(digest == expected, name + " PDF bytes changed. Inspect this edition.")
        extracted = subprocess.run(
            ["pdftotext", "-raw", "-enc", "UTF-8", "-", "-"],
            input=pdf, stdout=subprocess.PIPE, check=True,
        ).stdout.decode()
        pages = [re.sub(r"\s+", " ", unicodedata.normalize("NFKC", page).lower())
                 for page in extracted.split("\f")]
        for number, fragments in anchors.items():
            for fragment in fragments:
                require(fragment in pages[number - 1],
                        f"inspect {name} p. {number} for {fragment!r}")
        print("  located passages on PDF pages", ", ".join(map(str, anchors)))
        if name in ("earliest", "ring"):
            body = " ".join(pages).split("acknowledgements")[0]
            hits = re.findall(r"\b(?:star|bottleneck|hub)\b", body)
            print("  star / bottleneck / hub whole-word hits in body", len(hits))
            require(not hits, "inspect the ring paper for additional context")
    print("PASS - source fingerprints and page locators. Attribution needs reading.")


def check_models():
    # Act on single-excitation basis labels. Any relabeling preserves cycle lengths.
    print("leaves | fixed sites (swap, shift) | max hub distance | K floor at alpha=2")
    for n in (4, 8, 16, 64, 1024):
        size = n + 1
        m = n // 2
        swap = [0] + list(range(m + 1, size)) + list(range(1, m + 1))
        shift = [(x + 1) % size for x in range(size)]
        require(all(swap[swap[x]] == x for x in range(size)), "swap involution")
        require(all(swap[x] <= m for x in range(m + 1, size)), "right to left")
        fixed = tuple(sum(x == y for x, y in enumerate(p)) for p in (swap, shift))
        require(fixed == (1, 0), "unexpected cycle structure")
        far = max(min(x, size - x) for x in range(1, size))
        require(far == m, "ring distance")
        print(f"{n:6} | {str(fixed):25} | {far:16} | {far**2}")
    # PRX Quantum 7, 010310, Eqs. (44)-(46), in the restricted time window.
    delta = Fraction(1, 5)
    eps = Fraction(1, 16)
    nr, nc = 512, 1
    k = 1
    while Fraction(1, 2 * k + 1) > delta:
        k += 1
    power = (1 - delta) / (2 * delta)
    require(power.denominator == 1, "expected integer power for this example")
    threshold = (8 * 5**int(power) * nc + 2) / (1 - 8 * eps)
    bound = Fraction(1, 4) - Fraction(4 * 5**(k - 1) * nc + 1, 2 * nr) - eps
    require(nr > threshold and bound > eps, "restricted bound at card tolerance")
    print(f"Eq. (46) for delta={delta}, epsilon={eps}, k={k}: N_R={nr} > {threshold}")
    print(f"Eq. (44) gives normalized Frobenius distance >= {bound} > {eps}")
    print("PASS - distinct targets and compatible restricted-case tolerance.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--live", action="store_true", help="check public card and PDFs")
    mode.add_argument("--snapshot", type=Path, help="check previously downloaded files")
    args = parser.parse_args()
    if args.live or args.snapshot is not None:
        sources(args.snapshot)
    else:
        print("Offline math check only. Use --live for the document checks.")
    check_models()
