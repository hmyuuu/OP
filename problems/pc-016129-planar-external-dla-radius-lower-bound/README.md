# PC-16129 · Planar external DLA

**Partial Result** for [Physics Commons PC-016129](https://openrsi.foundation/openrsi-physics/commons/p/PC-016129/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

The proposed results concern the square-lattice model in the card, including its first-hit rule on unoccupied neighbors.

* **An explicit density ceiling.** Almost surely the upper density of the limiting aggregate in origin-centered disks is at most $d_* = 4/5 - 27p_4/1225$, where $p_4=2^{-6276480}$. Consequently $\liminf R_n/\sqrt n\ge 1/\sqrt{\pi d_*} > \sqrt{5/(4\pi)}$. A local inequality with an exponential tail holds simultaneously at all growth times. Its proof uses competition between sites for the last step of the incoming walk.
* **Permanent empty squares.** In disjoint squares of side $8k+3$ missing the seed, the events that their central squares of side $2k+1$ stay at distance at least two from the aggregate dominate independent Bernoulli events of probability $p_k=(2^{-26100}k^{-26})^{60k}$. This remains valid after a finite stopping time for guards missing the current aggregate. As a consequence every sufficiently large side-$m$ square in $[-e^m,e^m]^2$ contains a permanently vacant square of radius at least $\lfloor\log m/(4000\log\log m)\rfloor$, almost surely.

The numbers in the construction are conservative. The main improvement in the radius constant comes from the $4/5$ threshold. The empty-square result goes beyond a count of vacancies by controlling their locations and sizes.

**Open boundary.** The exponent in the unconditional radius bound is still $1/2$. Neither divergence of $R_n/\sqrt n$ nor the requested eventual lower bound $R_n\ge n^{1/2+\varepsilon}$ has been established or refuted here. Section 7 of [proof.md](proof.md) gives a sufficient estimate for the latter and explains why the current bound falls short.

## Evidence and prior work

The live card matched the supplied statement and was marked open on 2026-12-30. Searches of the public [Physics Commons tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under `PC-16129`, `PC-016129`, `PC-0016129` and “external DLA” returned no matching issues. No submission was made.

[arXiv:2610.37625v2, Theorem 1.3](https://arxiv.org/pdf/2610.37625v2) already proves a positive vacancy fraction and exponential tails. [arXiv:math/9908030, Part II](https://arxiv.org/pdf/math/9908030) treats finite complementary components. The proposed contributions here are the explicit local inequality, the simultaneous domination for separated vacant squares and its growing-scale consequence. The public search found no earlier proof of these statements. Priority and the mathematical arguments remain subject to independent review.

## Reproduce the checks

Run from the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare the full byte stream with the recorded output, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier is single-threaded and uses only Python standard-library integers, fractions and finite combinatorics. It reads no input files and uses no network or simulation. It checks drift and loss calculations, spectral estimates, explicit lattice routes and disconnection at three scales. All eight `REJECT` lines are required. Each reports a deliberately incorrect variant caught by a specified check.

[proof.md](proof.md) contains the mathematical proof, including the arguments for arbitrary scales and infinite time. [verify_all.py](verify_all.py) audits its finite calculations. [verification_output.txt](verification_output.txt) records the exact standard output.
