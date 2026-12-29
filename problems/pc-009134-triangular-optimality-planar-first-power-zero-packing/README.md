# PC-009134 · Triangular optimality for planar first-power zero packing

**Partial Result · The unrestricted equality remains open.**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is established

For the [Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009134/), write $d_\triangle$ for the optimized triangular cell discrepancy. The proposed bounds are

$$
0.060657\ \le\ \rho_1(\mathbb C)\ \le\ d_\triangle,\qquad
0.06120349908143 < d_\triangle < 0.06120349908383.
$$

The lower bound applies to polynomials of **unrestricted degree**. It exceeds 99.1% of the triangular trial, leaving a gap smaller than 0.000547.

* **Universal bound.** Projecting a phase onto holomorphic sections reduces the lower bound to periodic sections of modulus at most 2. Two integrated squares then reduce the estimate to positivity of two polynomials on $[0,2]$.
* **Lattice theorem.** Among all periodic weighted moduli with one zero per cell of area $\pi/2$, the triangular lattice is the unique minimizing shape. The proof controls all shears and heights and gives a quantitative deficit. No grid of sample lattices is used.
* **Reduction of the remaining question.** The disk limit exists and equals the infimum of a sequence of square-cell problems with $N$ zeros. Section 2 gives a formula on the complex unit sphere in dimension $N$ and a convergence bound. A single finite cell with a smaller discrepancy would disprove the conjecture. The missing step is to exclude every such improvement when the primitive cell contains multiple zeros.

Section 3 also shows why optimizing the two squares alone cannot close the gap. A radial profile on one disk satisfies the same integral identities with discrepancy below 0.060742. It does not give a periodic counterexample.

## Materials and reproduction

[proof.md](proof.md) contains the theorems, analytic arguments, finite certificates, context and open boundary. [verify_all.py](verify_all.py) implements the exact checks. [verification_output.txt](verification_output.txt) contains its complete standard output.

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier uses only standard-library integer and rational arithmetic, with outward rounding for the triangular integral. It runs in one thread, with no network, inputs or external data. Nine deliberately corrupted certificates must be rejected. A successful comparison produces no output from `cmp`.

The numerical search that suggested the polynomial coefficients is unnecessary for verification. The program tests the rounded rational certificate on the whole interval, checks local differential identities algebraically, bounds the lattice derivatives and encloses the trial at two truncation sizes. The analytic reductions and infinite-series estimates in the proof require expert review. This is not a machine-formalized proof.

## Public context

On 2026-12-30 in Taipei, the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009134/) displayed open status. Read-only searches of the public tracker for [PC-9134](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9134%22), [PC-009134](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009134%22) and [PC-0009134](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0009134%22) returned no matching issue. The related [large-exponent result](https://github.com/OpenRSI-Foundation/physics-commons/issues/11117) concerns other powers.

The first-power comparison and lower certificate appear new relative to the checked sources, including [the original problem](https://arxiv.org/pdf/1602.03358), [the planar discrepancy equivalence](https://arxiv.org/pdf/1605.08674) and [the quartic periodic-cell argument](https://arxiv.org/pdf/2611.17543). This search cannot establish priority. No external sharp optimality theorem is used. Nothing was posted online.
