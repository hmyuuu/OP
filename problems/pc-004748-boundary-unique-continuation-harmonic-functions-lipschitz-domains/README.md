# PC-4748 · Boundary unique continuation from one-point flatness

**Partial Result** for [PC-004748](https://openrsi.foundation/openrsi-physics/commons/p/PC-004748/). The unrestricted Lipschitz conjecture remains open in this work.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For a bounded harmonic function with zero Dirichlet data on a relatively open boundary patch, the proposed proof gives uniqueness if **one surface density point of the zero-flux set** satisfies the following condition. In adapted coordinates, at every sufficiently small radius $r$ the domain in the ball lies above height $-K r^2 L(1/r)$ and fills the part above $K r^2 L(1/r)$. The function $L$ can be $1$, $\log R$, or even $\log R\,\log\log R$ for large $R$. Equation (1) of [proof.md](proof.md) gives the general criterion. The main theorem rules out infinite-order vanishing at such a point even without a flux hypothesis.

The surface-measure implication follows for the following classes of Lipschitz graphs, with arbitrary finite slope. Here $\varphi$ is the graph function, and the Laplacian acts on its $m=d-1$ base variables.

| Dimension | Sufficient local condition |
| --- | --- |
| $d=3$ | $\Delta\varphi$ is a locally finite signed Radon measure. |
| $d\ge4$ | $\Delta\varphi$ belongs locally to weak $L^{m/2}$, or more generally satisfies (22). |

These include Lipschitz graphs in $W^{2,m/2}_{\rm loc}$. Section 7 constructs a patch with steep smooth bumps in every neighborhood of a positive-measure set. On that set, neither small local slope in rotated charts nor a uniform vanishing quasiconvexity error is available.

## Proof and limitations

1. Sections 2–4 derive the hemisphere estimate and absorb the rough part of the domain in a strip. The resulting bound at an infinite-order point is $M(r/8)\le C e^{-c/\delta}M(r)$, with $\delta$ the angular width controlling all smaller spheres about that point.
2. Section 5 inverts the solution. The transformed source is confined to a layer. A quasianalyticity argument supplies a cancellation identity with the growing exponential weight. Fourier estimates and a three-ball iteration then force an open zero ball.
3. Section 6 uses the density lemma in [arXiv:2004.10721, Lemma 4.3 and Appendix C](https://arxiv.org/pdf/2004.10721#page=20). It also derives the geometric hypotheses from the graph Laplacian by local potential estimates.

The proof uses standard results on spherical harmonics, Sobolev traces, weak solutions, Fourier transformation, harmonicity under inversion, interior regularity, differentiation of measures and interior uniqueness. It includes the one-variable quasianalyticity argument. The external density lemma is needed for the flux implication. The proposed new analytic estimates require independent mathematical review.

**Open boundary.** At an arbitrary differentiability point the slab height may only be $o(r)$. The strip estimate then gives no adequate lower bound on the rate of growth of its allowable weight. The inverted source need not satisfy the quasianalytic moment bounds used here. The proof does not decide whether a nontrivial solution can have a positive-measure zero-flux set concentrated on points outside the criterion.

## Reproduce the finite checks

Run from this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is deterministic and single-threaded. It uses only integer and rational arithmetic, reads no data files and makes no network calls. [verification_output.txt](verification_output.txt) is the captured stdout. A successful run passes ten groups and rejects all 16 deliberately altered cases at their specified invariants.

The symbolic checks include the angular factorization, the paired spectral recurrence, the resolvent denominator, the cutoff commutator, both Young inequalities, and the Fourier kernel subtraction. Exact rational tests include 216 spectral progressions, 210 explicit hemisphere modes in dimension four, the exponent margins and three-ball geometry. These checks audit finite parts of the reasoning. They cannot certify functional-analytic estimates, limiting arguments, the external lemma or the full conjecture. No Lean verification is claimed.

## Public status and comparison

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004748/) listed the problem as open. Searches of public repository issues including comments for [PC-4748](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4748%22), [PC-004748](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-004748%22) and [PC-0004748](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0004748%22) found no competing solution. The match in [issue 7740](https://github.com/OpenRSI-Foundation/physics-commons/issues/7740) is a similarity reference on an unrelated proposal. Nothing was posted.

The closest one-point comparison found was [arXiv:2307.10517, Theorem 1.3](https://arxiv.org/pdf/2307.10517#page=2), where infinite order is an allowed alternative. The present result excludes that alternative under (1)–(2). For comparison see the [small-slope theorem](https://arxiv.org/abs/2004.10721), [quasiconvex-domain theorem](https://arxiv.org/abs/2405.05044) and [quantitative small-slope result](https://arxiv.org/abs/2612.37415). The [smooth failure result](https://arxiv.org/abs/2608.01683) concerns simultaneous vanishing on a compact set and lacks the required open Dirichlet patch. The search supports a claim of proposed novelty, without establishing priority.
