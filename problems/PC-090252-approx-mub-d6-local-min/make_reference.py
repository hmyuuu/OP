"""Reproduce the reference JSON with 74 significant digits on the d=6 entries."""

import json
import re
import sys
from pathlib import Path

import mpmath as mp

_HERE = str(Path(__file__).resolve().parent)
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from verify_all import HERE, ID, PIN, REF, REPO, TIERS, construct

mp.mp.dps = 100
src_l3 = HERE / "inputs/L3_challenger.json"
if not src_l3.is_file():
    src_l3 = REPO / TIERS[-1]
base = json.loads(src_l3.read_text())


def fmt(x):
    if abs(x) < mp.mpf("1e-90"):
        return 0
    return "EXACT_" + mp.nstr(x, 74)


def col(M, j):
    return [[fmt(mp.re(M[i, j])), fmt(mp.im(M[i, j]))] for i in range(6)]


base["instances"][ID]["bases"] = [
    [col(M, j) for j in range(6)] for M in construct()[1:]
]
base["metadata"] = {
    "description": "Algebraic reference above the strict PC-90252 cutoff. No record claim.",
    "auxiliary": "Unchanged from L3, radiatus-generis/approx-mub-coherence at " + PIN,
}
REF.write_text(
    re.sub(r'"EXACT_([0-9.e+-]+)"', r"\1", json.dumps(base, allow_nan=False)) + "\n"
)
