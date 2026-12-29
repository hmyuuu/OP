# PC-13569 · Approaching unit central charge from above

**Partial Result**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013569/) · [Proof](proof.md) · [Exact checks](verify_all.py) · [Recorded stdout](verification_output.txt)

## What this establishes

Consider a hypothetical sequence of compact unitary bosonic 2D CFTs with equal left and right central charges \(c\to1^+\). Write \(g\) for the first nonvacuum Virasoro primary dimension.

**No limiting value of \(g\) lies strictly between \(1/8\) and \(1/2\).** In fact, if \(g\) stays bounded away from zero, the possible subsequential torus limits reduce to three cases. The circle radius convention gives the gap \(1/(2R^2)\) for \(R\ge1\).

| Limiting partition function | Necessary behaviour |
|---|---|
| Self-dual circle | Three spin-one primaries on each side approach conservation. Their small weights must split according to equation (3) in the proof. |
| Radius-two circle | One primary per side approaches conservation. Under the separate regularity hypothesis in §7, two scalar weights must split about 1 at a specified rate. |
| Equal average of radius two and another radius \(R>1,\ R\ne2\) | The unit-normalized lightest scalar four-point function at the crossing point must diverge. |

The argument also treats sequences with vanishing gap. For any fixed cutoff and any uniform bound on the number of scalars below it, a theory sufficiently close to one must have spin-one primaries arbitrarily close to conservation on both sides, in the quantified sense of Theorem 1. Equation (1) bounds scalar counts from below in terms of the thermal trace, even at certain cutoffs shrinking with \(c-1\).

The proof uses the [discrete \(c=1\) modular reduction](https://arxiv.org/pdf/2609.16111) and retains the null-state subtractions inherited from above one. It then uses reflection positivity and crossing for the emerging currents. Theorems 1 and 2 require the standard CFT assumptions stated in §1. They allow additional higher-spin currents and do not assume parity or convergence of the entire operator algebra. Theorem 3 adds a hypothesis about normalized low-energy three-point functions.

**Open boundary.** Neither the existence nor the impossibility of an accumulating sequence follows. The neighbourhood statements do not specify a width in central charge. The bracket \(1\le c_*\le8/7\) is unchanged.

## Reproduction

Run in this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on a match. The verifier is single-threaded, uses only the Python standard library and computes with integers and rational numbers. It has no data inputs and uses no network. Seven modified calculations must each fail at the intended check. The program tests the finite calculations in the argument. The analytic proof and its external dependencies require expert review.

## Public context

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013569/) was marked open when checked on 2026-12-30 in Taipei. Public repository searches for PC-13569, PC-013569 and PC-0013569 across issue titles, bodies and comments found no competing solution. [The matching comment on issue 7286](https://github.com/OpenRSI-Foundation/physics-commons/issues/7286#issuecomment-8059079138) lists this card by similarity to a large-central-charge question. The literature comparison in §8 of the proof is limited to the sources reviewed. Novelty and correctness remain subject to independent review. No material was posted.

