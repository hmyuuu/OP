# PC-6513 · Foliation rigidity by minimal solutions

**Proposed Full Solution to PC-006513 as stated. The answer is no.**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Counterexample

In every dimension $n\ge2$, put $b=(1,\ldots,1)$ and choose any $a>0$. Take
$$
  V(u,x)=-\frac{a^2}{2}\big(1-\cos(2\pi(u-b\cdot x))\big)^2 .
$$
This analytic potential has all the required periods and a nonzero force. It can be arbitrarily small in the smooth topology.

Subtract $b\cdot x$ from each graph. At nonzero relative slope a scalar flow with strictly positive speed gives the prescribed mean drift. At zero relative slope the speed $a(1-\cos(2\pi s))$ vanishes smoothly at integer heights. Its full flow gives a smooth family of bounded corrections, including both stationary and connecting solutions. A square completion proves minimality against general compactly supported variations.

**The key hypothesis is invariance of the foliation under integer translations.** These translations may permute leaves. At the exceptional slope $b$, a loop on the stationary torus has a nonidentity return map on nearby heights. The lifted graphs are smooth and disjoint, and the descended foliation has noncompact leaves. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006513/) requires bounded deviation and smooth descent for each slope. It imposes no compactness of rational leaves or continuity across slopes.

## What the proof covers

* [Sections 1–4](proof.md) prove the counterexample, including the global inverse leaf label, the translation action and the exact energy difference.
* Section 5 distinguishes this from a foliation conjugate to parallel planes. The example admits that stronger representation at every slope except $b$. At $b$ even an alternative family of periodic minimizing corrections cannot fill the torus.
* Section 6 gives a separate **partial result for the stronger question**. If all rational slopes have foliations by compact leaves, then $V_u=0$ whenever $\sum_{\ell\ne0}\sum_k\ell^2q_{k,\ell}^2 |V_{k,\ell}|\le2$, with $q_{k,\ell}$ the least denominator of $-k/\ell$. The proof gives a strict bound on each resonant coefficient. This also applies to all-slope families continuous at rational slopes in the sense specified there. The stronger question above this threshold remains unresolved here.

The distinction is relevant to [Question 4, page 2](https://arxiv.org/pdf/2602.12896#page=2). Section 5 links the background literature on invariant graph families, conjugacy, and connecting leaves. The proof is independent of any specialized classification theorem. The individual methods have precedents. The proposed contributions are their explicit use to settle the stated smooth all-slope implication and the quantitative obstruction under the additional periodicity assumption.

## Public checks

The live statement was checked against the supplied snapshot on 2026-12-30 (Taipei). Read-only searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) covered titles, bodies and comments for PC-6513, PC-006513 and PC-0006513. The only identifier hit was a [source-label correction in a different issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/7651#issuecomment-8088597587). A title-phrase search also found no competing solution for this card. These searches cannot certify priority. Nothing was submitted or posted.

## Reproduce the exact checks

Run from this directory in a shell with pipeline failure reporting enabled.

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. [verify_all.py](verify_all.py) is single-threaded, uses only the Python standard library, and requires no network or external data. [verification_output.txt](verification_output.txt) is its complete stdout. The program checks the force and PDE signs, square completion, flow identities in two charts, integer translations, periodic drift, the inverse-map Jacobian calculation, Fourier constants, a finite set of resonances, and the example at the threshold. It must reject all 13 deliberate mutations at their designated checks. Any failed baseline or surviving mutation causes a nonzero exit.

These computations audit algebra. The continuous, infinite-dimensional and all-slope assertions are proved in [proof.md](proof.md) and require mathematical review.
