# PC-7033 · Hecke spectral singularity forces Liouville mass

**Partial Result** for [Positive Liouville weight in every semiclassical measure of an Anosov geodesic flow](https://openrsi.foundation/openrsi-physics/commons/p/PC-007033/)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For a compact hyperbolic surface from a torsion-free projective norm-one group of a maximal order in an indefinite rational quaternion division algebra, take **any** sequence of normalized Laplace eigenfunctions and **any fixed finite nonempty set** of split primes. Each eigenfunction determines a probability distribution on joint Hecke eigenvalues by its squared projection norms. Pass to simultaneous limits in phase space and in these spectral variables.

The [proof](proof.md) gives a quantitative bound. If the limiting joint Hecke distribution has singular mass $s$ relative to the product of the regular-tree adjacency laws, then the phase limit satisfies

$$
\mu(E)\ge s\,\mu_L(E)\qquad\text{for every Borel set }E.
$$

Thus positive singular mass answers the card affirmatively for that sequence. A wholly singular limiting distribution forces equidistribution. Singularity is tested **after** taking the weak limit. The discreteness of individual finite-dimensional spectra alone says nothing about $s$.

For example, with $A_p$ the unnormalized degree-$(p+1)$ Hecke sum, the single relation
$\|(A_p/\sqrt p-A_q/\sqrt q)u_j\|_2\to0$
for two distinct split primes forces equidistribution. This test permits continuous marginal laws. The result extends the one-prime point-concentration case in [Brooks–Lindenstrauss, Corollary 1.4](https://arxiv.org/pdf/1112.5311). The proof uses a localization estimate for Borel sets to obtain both recurrence and positive entropy on almost every component, followed by [Lindenstrauss, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf).

**Remaining gap.** The argument gives no positive bound for an exact eigenfunction sequence with only absolutely continuous finite-prime limits, or for general Anosov manifolds. A counterexample on a covered surface would force the simultaneous spectral and eigenspace restrictions in §6. No example of a diffuse limiting joint law for exact eigenfunctions is claimed.

**Sharpness in a larger class.** For normalized quasimodes with $\|(h^2(-\Delta)-1)u\|_2=o(h)$, §7 realizes every Liouville weight in $[s,1]$ at each prescribed limiting law on the product of the tree spectral intervals. This includes distributions on the two-prime diagonal with continuous marginals. The construction gives no counterexample to the exact-eigenfunction conjecture.

## Status and related work

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007033/) displayed **open**, with expert review and a last-check date of 2026-12-02. Searches of the public Physics Commons issues across states found no competing result under [PC-7033](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7033%22), [PC-007033](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007033%22), [PC-0007033](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0007033%22) or the full title.

The target is [Dyatlov, Conjecture 4.4](https://arxiv.org/pdf/2109.09053). The [support result for hyperbolic manifolds](https://arxiv.org/abs/2503.01528) addresses a weaker conclusion. The closest prior argument identified for the arithmetic subclass is [joint quasimode equidistribution](https://arxiv.org/abs/1112.5311). The proposed contributions here are the bound for general joint spectral singularity, the exact-eigenspace obstruction, and the matching quasimode realization theorem. The literature search found no equivalent statement. Priority and the analytic proof remain subject to expert review.

## Reproduction

Run from the directory containing the four files, using Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses integer and rational arithmetic, a single thread and the Python standard library. It reads no input files and uses no network. [verification_output.txt](verification_output.txt) is the exact expected stdout. Each expected failure is a deliberately corrupted calculation that must fail its designated check. A surviving mutation or an unrelated failure makes the program exit unsuccessfully.

| Part of [proof.md](proof.md) | Finite verification |
| --- | --- |
| §2 | Compare walk counts with density moments and check sphere and product Gram matrices |
| §3 | Check the two bounds in (4) on a product of two complete graphs for radii zero and one, with all 16 spectral subsets |
| §4 | Test rational commutator bounds, multinomial counting and a rational majorant for the summable series |
| §7 | Check amplitude transport, a two-prime polynomial relation, filter norms and Parseval |

The nine negative controls alter the density, sphere recurrence, product normalization, filter square, spectral split, tube scale, type bound, series numerator and transport term. These checks audit finite calculations. The arguments for the limiting measures, arithmetic geometry and measure rigidity are in [proof.md](proof.md).

