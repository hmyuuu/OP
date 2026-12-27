#!/usr/bin/env python3
"""Check the PC-90399 duration counterexample offline, or rerun the pinned CLI.

No arguments: audit the saved CLI reports and the exact decision, without NumPy.
--upstream DIR: verify three upstream files and run the actual v1.1 checker.
--emit: write the witness JSON to standard output. No network requests.
"""
import argparse
import hashlib
import json
import os
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile

PINS = {
    "checker.py": "9edea30ac1728c48d35248c69b58290d7ac796344c87ac860cc6349bffaa7a31",
    "spec.json": "472a5bc1dbdc98d1386d832924014405bfd09b2b40809dee2649280efd4a1015",
    "frontier/frontier_summary.json": "632e55a08799b71c9426bb04435cb7b4a67b53694a9ad66322c366816eeb7d15",
}
CASES = (
    ("original", "44.0", "3b5078c8f90cf550eced30c1664fa594c202068c26d2da8a81455b445ea8a9d3"),
    ("witness", "44.000000476837158203125", "d67749efbbfa4fccaf98dabefdf98872385cc8b3e9f3ab6c86f3d73010981c2d"),
    ("longer", "44.00000095367431640625", "a20f91e7a8adf9962887ff72ed486c471d954102ec7e0901b1c54a50a87569e4"),
)
# Every rx90 row of the pinned frontier, at its stored precision.
REFS = {30: Q("17.316782"), 31: Q("15.887860"), 38: Q("15.178511"), 44: Q("13.282678")}

# First halves of the two palindromic arrays in Denis Titov's rx90_T44_opt.json
# (Physics Commons #3580, 20d745299608a9bde84f4d3e4b09df959993a3ca).
# Based on Jiachen Tu's v1.1 data. CC BY 4.0. Attribution and links in sources.md.
# Reconstruct and check the original bytes before changing only the duration.
OX = (
    0.0, -0.7850361843993889, -0.32097586557278407, -0.23296431321814015,
    -0.3838122328359092, -0.5900978887653612, -0.7154914877885078, -0.7194220450589454,
    -0.6454765664274108, -0.5620173542882633, -0.5035103711495195, -0.4536727476245001,
    -0.37160807559180425, -0.23234545250207142, -0.04892275782803582, 0.13730237735315193,
    0.2853360506237049, 0.3785911321392092, 0.4281844169789268, 0.45630395892338926,
    0.47531628195587866, 0.4793474791082291, 0.452740463162946, 0.3862374724255319,
    0.2872483110697086, 0.17689792108760768, 0.07742093869909797, -0.000023697333693614817,
    -0.058649245614393566, -0.10907620836052682, -0.15813630488148064, -0.20218702627008883,
    -0.2297772432334363, -0.23099935431070423, -0.20570287049121397, -0.16411844032924888,
    -0.11995197679188155, -0.08178781579896482, -0.049177887563800246, -0.015627631160454486,
    0.02443285411998149, 0.07010255268194784, 0.11379943140572907, 0.1461645154180731,
    0.16212655218615252, 0.16350256660894946, 0.15637317327524294, 0.14560937874183688,
    0.13098494895964183, 0.10775589478415129, 0.0709308291143984, 0.019704381585280612,
    -0.04129528958465587, -0.10460100477640209, -0.16407396313926612, -0.21740450531338074,
    -0.265216552241678, -0.3077405615654949, -0.34183255393536105, -0.3607577129174849,
    -0.3570066855359142, -0.32609793559238565, -0.26856187843066165, -0.1887484393834798,
    -0.09163433895473201, 0.019707324222932532, 0.1440719866825911, 0.27981451779473926,
    0.4223043188862246, 0.5632258900432081, 0.6923522608706277, 0.8006560251533238,
    0.8827491954225853, 0.9372746027330732, 0.9656402877754819, 0.9708707803513019,
    0.95783494038063, 0.9341317252778812, 0.9097277614773884, 0.8944490219259226,
)
OY = (
    0.0, 0.004815926517890204, -0.03564143148608439, -0.06681269368223199,
    -0.09567054672913099, -0.13227955843370148, -0.18523533719391946, -0.25591526649975527,
    -0.3363954329501386, -0.4156316491474864, -0.48749919460083146, -0.5515965476773758,
    -0.6071710462803374, -0.6482929621982988, -0.6660579222589779, -0.6547019956995404,
    -0.6147895183624359, -0.5514372205855863, -0.4705472704566516, -0.3765295827801814,
    -0.2726605220061684, -0.16276353641548272, -0.052170669416078695, 0.05299742881871349,
    0.14750665545678368, 0.2281682596438287, 0.29379856337515453, 0.3443599540553463,
    0.37985545983463176, 0.3994478400595688, 0.4014798382759868, 0.3848027689838489,
    0.350534059235043, 0.30246108967553054, 0.2454534234144974, 0.18337009356992476,
    0.11831503177578592, 0.051442161350242134, -0.015834657365293856, -0.08122240974477765,
    -0.14173898317205255, -0.19444503916109682, -0.23726956688887132, -0.2694023113063954,
    -0.29093688100209014, -0.302057279443594, -0.30251132239899575, -0.2918295959085351,
    -0.2700373038857716, -0.23821334150148904, -0.19843057717179013, -0.1531037788985642,
    -0.10419696669323139, -0.05280961830904278, 0.0006474089626231906, 0.05588243023087927,
    0.11216831926151213, 0.16814558793960363, 0.22208314200001195, 0.2724124290329161,
    0.3181308434545326, 0.3587074838027704, 0.39356174024508955, 0.4216397362238104,
    0.44146839750901196, 0.4514800574938971, 0.45017511522041465, 0.4360651665677839,
    0.4077105019697096, 0.3640340801930709, 0.3047406900988496, 0.23064390711461596,
    0.14393753785659308, 0.04845668174589095, -0.05025215154130617, -0.1453102123029197,
    -0.22946452251110938, -0.2964808022505052, -0.34234328836300654, -0.365409704635226,
)


def require(ok, what):
    if not ok:
        raise ValueError(what)


def pulse(case):
    name, duration, digest = case
    seed = dict(target="rx90", T=44.0, ox=OX + OX[::-1], oy=OY + OY[::-1])
    raw = (json.dumps(seed) + "\n").encode("ascii")
    require(hashlib.sha256(raw).hexdigest() == CASES[0][2], "seed byte mismatch")
    raw = raw.replace(b'"T": 44.0', b'"T": ' + duration.encode("ascii"), 1)
    require(hashlib.sha256(raw).hexdigest() == digest, name + " byte mismatch")
    return raw


def improvements(t, e):
    return [r for r, cost in REFS.items()
            if (t <= r and e <= cost - Q(1, 10)) or
               (t <= r - Q(1, 2) and e <= cost)]


def audit(case, result):
    name, duration, digest = case
    raw = pulse(case)
    obj = json.loads(raw, parse_float=Q)
    t = obj["T"]
    require(t == Q(duration) == Q(json.loads(raw)["T"]), "inexact binary64 duration")
    require(len(obj["ox"]) == len(obj["oy"]) == 160, "slice count")
    e = t * sum(a*a for key in ("ox", "oy") for a in obj[key]) / 160
    exact = improvements(t, e)
    require(exact == ([44] if name == "original" else []), "exact frontier test")
    require(name == "original" or t > max(REFS), "duration-only exclusion")
    require(e < REFS[44] - Q(1, 10), "energy condition should have ample slack")

    v = result["report"]
    require(result["input_sha256"] == digest, name + " input hash")
    require(v["target"] == "rx90" and v["N"] == 160, "wrong target or N")
    for key in ("hardware_ok", "passband_certified", "stopband_certified", "continuum_certified"):
        require(v[key] is True, name + " " + key)
    require(v["duration_T"] == round(float(t), 6), "reported duration")
    require(v["energy"] == round(float(e), 6), "reported energy")
    reported = improvements(Q(str(v["duration_T"])), Q(str(v["energy"])))
    require(reported == ([] if name == "longer" else [44]), "unexpected rounded result")
    require(v["improves_frontier"] is bool(reported), name + " verdict")
    require(v["improved_reference_points"] == [
        {"file": f"rx90_T{r}_N160.json", "T": r, "E": float(REFS[r])}
        for r in reported], "reference list")
    require(result["exit"] == (0 if reported else 1), "CLI exit status")
    require((exact != reported) == (name == "witness"), "expected exactly one false positive")
    return (f"{name:8} T={duration:24} E={float(e):.12f}  "
            f"exact={str(exact):4} CLI={str(reported):4} exit={result['exit']}")


def replay(root):
    for path, expected in PINS.items():
        require(hashlib.sha256((root / path).read_bytes()).hexdigest() == expected,
                "wrong v1.1 file " + path)
    spec = json.loads((root / "spec.json").read_bytes(), parse_float=Q)
    require((spec["min_delta_T"], spec["min_delta_E"]) == (Q(1, 2), Q(1, 10)), "margins")
    summary = json.loads((root / "frontier/frontier_summary.json").read_bytes(), parse_float=Q)
    refs = [(p["T"], p["E"]) for p in summary["points"] if p["target"] == "rx90"]
    require(sorted(refs) == sorted(REFS.items()), "different rx90 frontier")

    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    records = {}
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        for case in CASES:
            name, _, digest = case
            path = Path(temp) / (name + ".json")
            path.write_bytes(pulse(case))
            proc = subprocess.run(
                [sys.executable, "-B", "checker.py", "--spec", "spec.json",
                 "--pulse", str(path), "--frontier", "frontier/frontier_summary.json"],
                cwd=root, env=env, stdout=subprocess.PIPE, text=True, check=False)
            records[name] = dict(input_sha256=digest, exit=proc.returncode,
                                 report=json.loads(proc.stdout))
    return records


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    options = ap.add_mutually_exclusive_group()
    options.add_argument("--upstream", type=Path, help="pinned v1.1 source directory")
    options.add_argument("--emit", action="store_true", help="print witness JSON only")
    args = ap.parse_args()
    if args.emit:
        sys.stdout.buffer.write(pulse(CASES[1]))
        return
    if args.upstream:
        records = replay(args.upstream.resolve())
        mode = "Live v1.1 replay (three unmodified CLI invocations)"
    else:
        path = Path(__file__).with_name("verification_output.txt")
        records = json.loads(path.read_text(encoding="utf-8").split("\nCLI records\n", 1)[1])
        mode = "Offline audit of saved CLI records (no propagation rerun)"
    rows = [audit(c, records[c[0]]) for c in CASES]
    print(mode)
    print("PC-90399 | rx90 reference durations", sorted(REFS))
    print("All three hardware and continuum checks passed. Lists give beaten reference durations.")
    print(*rows, sep="\n")
    print("Confirmed one false acceptance. 44 + 2^-21 exceeds every rx90 duration.")
    if args.upstream:
        print("\nCLI records")
        print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()
