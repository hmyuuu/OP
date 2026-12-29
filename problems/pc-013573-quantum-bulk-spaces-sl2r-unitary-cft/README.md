# PC-13573 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem PC-013573](https://openrsi.foundation/openrsi-physics/commons/p/PC-013573/) concerns the bulk correspondence in [Conjecture 9.30](https://arxiv.org/pdf/2611.06907v1#page=117). The full bijection remains open.

## Results

The main result is the **local spectral law** in [proof.md](proof.md), Theorem 3, equation (1). For any fixed finite list of distinct ordered pairs of principal-principal primaries, quantum four-point associativity with the specified product kernels forces the normalized coefficient Gram matrix in a translated momentum rectangle to tend to its area times the identity. Both momenta must tend to infinity, at any relative rate. Complementary outputs may approach the vacuum.

For unequal inputs, each exchange parity carries half the limiting mass. The number of distinct coupled joint momenta in a fixed positive-area rectangle tends to infinity. These are necessary tests for a proposed bulk realization. No derivation of this law from abstract Virasoro crossing alone is claimed.

Theorems 1 and 2 give uniqueness and a reconstruction criterion using finite scalar matrices with uniform bounds. Theorem 4 proves a **conditional forward implication**, including normal convergence on the two covers, from the single-block inputs specified in §8. The reverse transfer from Virasoro crossing to quantum associativity is unresolved here.

## Reproduce

Run with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare directly against [verification_output.txt](verification_output.txt) with

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses exact integers and fractions, one thread, no input files and no network. It checks kernel phases, residue exponents, contour inequalities on polyhedral cones, endpoint poles, a nontracial matrix example, and the two reversal identities. Ten deliberate errors must each fail their intended check. The analytic proof is in the manuscript. A clean verifier run certifies the finite checks only.

## Public record

Checked 2026-12-30 (Asia/Taipei). The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013573/) displayed open. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments, including closed issues, returned no matching issue for any of [PC-13573](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13573%22), [PC-013573](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013573%22) or [PC-0013573](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013573%22).

A broader search found related AI-checked submissions on [reconstruction, PC-13574](https://github.com/OpenRSI-Foundation/physics-commons/issues/11175) and [chiral testing, PC-13571](https://github.com/OpenRSI-Foundation/physics-commons/issues/8912). Section 8 discusses the overlap, the common-tensor hypothesis and the reported obstruction to reverse derivative functionals. This is a dated search record, with no claim of exhaustive priority.
