# PC-141 · YM-C10 · A plaquette interval at inverse coupling 10

**Partial result for expert review.** In four-dimensional $U(N)$ lattice gauge theory with Wilson exponent $`10N\sum_p\mathrm{ReTr}U_p`$, the [argument](proof.md) places every large-rank accumulation point of the periodic plaquette **expectation** in

```math
                         [0.9662,\ 0.9757].
```

The width is $0.0095$. Both odd and even side lengths are covered. This leaves open whether the interval can be reduced to a point, as required by [YM-C10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C10/). In particular, $0.97095$ in the proof is just the midpoint.

## What the bounds mean

| Quantity | Result |
|---|---|
| Expectations, with the thermodynamic limit taken first | $`\limsup_{N\to\infty}\sup_{z\in S_N}\lvert z-0.97095\rvert\le0.00475`$ |
| Random real normalized trace | Outside $(0.949,0.9757)$ with probability at most $e^{-cN^2}$ for sufficiently large ranks |
| Worst eigenvalue of the Hermitian real part | At most $0.73$ with probability at most $e^{-c_1N}$ for sufficiently large ranks |

The probability bounds are uniform over periodic sides $L\ge5$. The positive rate constants and starting ranks are existential. The tighter interval for the expectation uses an extra estimate involving two adjacent time slices. It does not follow that individual configurations obey that tighter interval.

The proof uses unitary twists on random subspaces, transported link derivatives and transfer positivity. It keeps finite-rank trace products throughout. No planar factorization, numerical simulation, or continuum construction is assumed.

## Reproduce

Run in this directory with Python 3.9 or newer. The verifier is standalone and uses only standard-library integer and rational arithmetic.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -I -B -S verify_all.py
```

The expected [output](verification_output.txt) ends with the interval and its width. All 12 intentionally invalid controls must be rejected. The following two runs must each terminate with exit status 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The script checks the six rational intervals of section 4, the 32-link construction on four torus sizes, generator contractions, simplex series, differentiated words, normal ordering, cut signs, and endpoint arithmetic. It does not formally verify the proof. PC-141 has no official checker. The [work log](log.md) records the revisions and failed approaches.

## Sources and scope

* [Physics Commons catalogue](https://doi.org/10.5281/zenodo.25305117), [PC-141](https://openrsi.foundation/openrsi-physics/#commons/p/PC-141) and [roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json). The 21 December 2026 search of open and closed issues returned no YM-C10 match. This is a snapshot of public records.
* [Nissim, arXiv:2510.22788](https://arxiv.org/pdf/2510.22788), [Kazakov and Zheng, arXiv:2203.11360](https://arxiv.org/pdf/2203.11360) and [Shen, Smith and Zhu, arXiv:2202.00880](https://arxiv.org/pdf/2202.00880) provide the strong-coupling, planar and finite-rank comparisons. Section 9 of [proof.md](proof.md) gives the full sources and credits, including the related [YM-C11 frame](https://github.com/OpenRSI-Foundation/physics-commons/issues/4309) and [YM-C7 commutator](https://github.com/OpenRSI-Foundation/physics-commons/issues/4258).

Codex (GPT-6) prepared the proof and checks. The native session was preserved in place. This package has not been independently reviewed or posted online.

STATUS: PARTIAL
