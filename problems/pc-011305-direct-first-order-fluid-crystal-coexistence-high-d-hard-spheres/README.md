# PC-11305 · High-dimensional hard-sphere coexistence

**Status — Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

In the thermodynamic limit at each dimension, write $r=2^d\phi$ for
scaled packing fraction. Choose volume units in which the exclusion ball
has volume one, and denote activity by $z$.

* **Fluid range.** For all sufficiently large dimensions the unique
  mixing Gibbs fluid and strictly convex analytic canonical free energy
  extend through $r=cd$ for every fixed $0<c\le (1-\log 2)/2$.
  This raises the leading constant from $0.14384\ldots$ in
  [Corollary 1.10 of the spectral-gap preprint](https://arxiv.org/pdf/2606.28009v1)
  to $0.15342\ldots$ using its activity criterion. The proof gives a
  positive correction of order $d^{1/3}$ and a uniform equation of state
  resolving the triangle and four-cycle terms, with chemical-potential
  error $O(e^{-0.273d})$.
* **Necessary condition for coexistence.** Without assuming uniqueness,
  the proof relates a density difference to the fluctuations of the
  volume available for insertion. For $z\le e^{bd}$ with fixed
  $0\le b<0.1825$, a gap in $r$ of at least $d^{-k}$ for fixed $k\ge0$
  forces an exponentially small birth-death Rayleigh quotient in the
  denser stationary state. One of two test observables within two
  exclusion distances of the origin suffices. The statement concerns
  the specified stochastic dynamics.

**Open gap.** These bounds exclude an early transition. Even assuming
a high-density crystal, they do not determine the order of the first
transition or exclude an intervening equilibrium phase at higher density.

[proof.md](proof.md) states all three theorems, the external inputs and
their normalizations. Section 8 derives the subleading spectral scale
from fixed-index Bessel asymptotics to avoid an apparent difference
between two formulas in the cited preprint.

## Verification

Run in this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) runs offline on one thread. It checks
exponential rates, coefficient algebra, 134 forest extensions, 512
finite graph and field cases, and 3,040 conditional birth cases.
At $d=20000$ and $z=(233/200)^d$ the exact inequalities certify
$3046<r<3047$ and $|\log(z/r)-r|<10^{-260}$ using the analytic
bounds in the proof. All 12 deliberately incorrect mutations fail
their designated checks. Exit status is zero and stdout matches
[verification_output.txt](verification_output.txt) byte for byte.
The finite checks leave the continuum arguments and the cited
theorems for expert review.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011305/)
was open on 2026-12-30. Searches in the
[public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues)
for PC-11305, PC-011305, PC-0011305 and the coexistence phrase found no
competing submission for this card. This search cannot establish priority.
