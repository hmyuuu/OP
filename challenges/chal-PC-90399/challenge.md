# [Challenge] PC-90399: Rounding accepts a pulse longer than every reference

### Problem

PC-90399

### Challenge type

Checker accepts a wrong submission

### Description

The v1.1 checker awards an `rx90` frontier improvement to a pulse whose duration exceeds **every** `rx90` reference. The submitted duration is exactly $44+2^{-21}$. The program certifies the waveform at that duration, rounds it to $44$ for scoring, reports `improves_frontier: true` and exits 0.

Both alternatives in the [listed question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90399) require $T'\le T$. The [four reference durations](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/frontier/frontier_summary.json) are $30,31,38,44$. No energy saving can qualify this waveform. The excess is small but exactly representable in binary64 and changes the pass/fail verdict.

Please compare the original duration and unrounded energy against the pinned frontier. Round only the displayed results. Keep the original pulse and the two longer variants below as regression tests.

### Evidence and references

[Jiachen Tu's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443) opened on 2026-12-16 and was [accepted on 2026-12-19](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443#issuecomment-7864203942). Its [v1.1 rule](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/README.md#L28-L33) allows an energy reduction of at least $0.1$ at no greater duration, or a duration reduction of at least $0.5$ at no greater energy. The [specification](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/spec.json) gives those margins. The safety allowance applies to [fidelity bounds](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L211), with no rounding provision for duration.

In the 2026-12-19 release, [lines 355–356](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L355-L356) round both costs to six decimal places. [Lines 510–520](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L510-L520) pass those values into [the comparison](https://github.com/JiachenTu/physics-commons-su2-slice-selective/blob/42238be85a8a09bf992f4ee2364ffdc8175ff077/checker.py#L463-L466) and use its result to set the exit code.

Use the [public 160-slice pulse](https://github.com/DTitovAI/physics-commons-research/blob/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/rx90_T44_opt.json) from Denis Titov's [#3580](https://github.com/OpenRSI-Foundation/physics-commons/issues/3580), dated 2026-12-19. Its original $T=44$ passes correctly. Change only the `T` token. From the v1.1 root at `42238be85a8a09bf992f4ee2364ffdc8175ff077` run the following with Python and NumPy.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
curl -q -fsSL 'https://raw.githubusercontent.com/DTitovAI/physics-commons-research/20d745299608a9bde84f4d3e4b09df959993a3ca/pc-90399-extended-frontier/rx90_T44_opt.json' -o original.json
python3 -B - <<'PY'
from pathlib import Path
from hashlib import sha256
raw = Path("original.json").read_bytes()
assert sha256(raw).hexdigest() == "3b5078c8f90cf550eced30c1664fa594c202068c26d2da8a81455b445ea8a9d3"
for name, t in [("witness", b"44.000000476837158203125"),
                ("longer", b"44.00000095367431640625")]:
    Path(name + ".json").write_bytes(raw.replace(b'"T": 44.0', b'"T": ' + t, 1))
PY
for name in original witness longer; do
    code=0
    python3 -B checker.py --spec spec.json --pulse "$name.json" \
        --frontier frontier/frontier_summary.json || code=$?
    echo "$name exit $code"
done
```

| Input $T'$ | Reported duration | Continuum certified | Correct improvement | v1.1 improvement | Exit |
|---|---|---|---|---|---|
| $44$ | 44.0 | yes | yes | yes | 0 |
| $44+2^{-21}$ | 44.0 | yes | **no** | **yes** | **0** |
| $44+2^{-20}$ | 44.000001 | yes | no | no | 1 |

The witness has $E'\approx12.85005292$. The checker lists `rx90_T44_N160.json` at $(44,13.282678)$ as beaten. Removing the two rounding calls in a local copy gave exits $0,1,1$ with all three continuum certificates intact. This concerns the public comparison routine. The original #3580 waveform passes both versions.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

`log.md` in the accompanying materials gives a redacted audit log with tool results. `verification_output.txt` contains the three v1.1 reports.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
