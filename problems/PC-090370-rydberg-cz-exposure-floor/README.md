# PC-90370 · Exact two-site Rydberg exposure lower bound C > 2.931542 for an exact CZ gate

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90370](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90370) ([proposal #3314](https://github.com/OpenRSI-Foundation/physics-commons/issues/3314)) — *Can site-resolved lasers beat the certified global Rydberg exposure floor for an exact CZ gate?*
- **Status:** Full solution (**No** — proves $`C > 2.931542`$ for every allowed exact blockaded CZ pulse with independent site-resolved controls $`|u_1|, |u_2| \le 1`$, exceeding the published global benchmark `2.931287735220` in `arXiv:2611.07388v2` by `0.000254264780`)
- **Scope:** Exact blockaded two-site CZ gate with arbitrary measurable independent complex controls $`|u_1(t)|, |u_2(t)| \le 1`$ and arbitrary duration $`T > 0`$ (no time-symmetry assumption). Whether site addressing improves on the true global optimum remains open.

## Headline result

```math
C > 2h = 2.931542 > 2.931287735220, \qquad h = 1.465771.
```

Using a continuous piecewise-polynomial Lyapunov witness $V(x, z)$ on half the exposure interval $[0, h]$ that is odd under the joint-sector sign flip $J$ at $x = h$, running the witness from both ends of any exact CZ pulse produces opposite signs at the midpoint exposure $C/2$ if $C \le 2h$, without assuming pulse time symmetry or prescribing local phases. All polynomial sums-of-squares factors and rounding remainders are certified in exact integer/rational arithmetic.

## Reproducing

Python 3.10+ standard library only (single-threaded, offline, exact integer/rational verification):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte and rejects the deliberately corrupted factor control.

## Files

- [proof.md](proof.md) — full computer-assisted proof (half-exposure symmetry witness, exact SOS certificate, rounding remainder bounds)
- [verify_all.py](verify_all.py) — standalone stdlib exact-rational SOS verifier with negative control
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
