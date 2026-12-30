# Bulk correlations of uniform alternating sign matrices

[PC-014301](https://openrsi.foundation/openrsi-physics/commons/p/PC-014301/) · **Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For any finite list of prescribed entries or oriented vertices, equation
(4) in [the proof](proof.md) gives an exact finite count with
\(O(n^2 2^n)\) arithmetic operations and \(O(2^n)\) working storage.
For example, the probability of a nonzero middle entry at order 5 is
\(59/143\).

The main claim concerns **every square window of diverging side
\(o(n)\)** centered at a sequence approaching any fixed liquid point.
The frequencies of fixed local patterns converge to the equilibrium
law at the local corner-sum slope, with exponentially small probability
in the window area of any fixed positive deviation. The individual
patch probabilities converge in mean total variation over the window,
even after conditioning on distant gradients. Section 8 gives finite
approximations and convergent probability enclosures for computable
slopes.

At the center the limiting nonzero frequency is
\[
 \frac{3\sqrt3}{2}-\frac{\sqrt3}{\pi}-\frac53
 = 0.380080649264857\ldots .
\]
The proof gives a power error for the expected frequency in centered
windows. It derives a uniform finite-box entropy estimate and iterates
an affine approximation down to arbitrarily slowly growing scales.
The external inputs in Section 3 include the recent
[limit-shape preprint](https://arxiv.org/abs/2612.02173),
[gradient-phase uniqueness](https://arxiv.org/abs/math/0304049) and
[periodic free energy](https://arxiv.org/abs/2012.11675).

**Remaining gap.** At an individually prescribed liquid site every
feasible fixed pattern has positive limiting lower probability, and
every subsequential gradient law has a quantitative slope bound.
Convergence at all such sites, including the exact middle entry, is
open in this argument. Sparse exceptional sites are compatible with
the window theorem. Section 10 explains the additional uniqueness
statement that would suffice.

## Verification

Run in this directory with Python 3.8 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[The verifier](verify_all.py) runs offline in one thread using integers
and rational intervals from the standard library. [Saved stdout](verification_output.txt)
includes direct enumeration through order 5, 330 six-type queries,
504 joint entry queries, a triple, and exact center counts for odd
orders through 15. It checks all perimeter counts on squares of sides
1 through 3, discrete concavity examples, the balanced entropy bounds,
and a differential identity. A rational series integral and an
independent closed-form enclosure agree on the central density.
All eight negative controls must be rejected. These finite checks do
not certify the asymptotic proof.

## Public status check

On 2026-12-30 the live card displayed open status. Searches of
[the public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues)
for `PC-14301`, `PC-014301`, `PC-0014301` and `alternating sign matrices`
returned no matching issues. This search cannot establish priority.
