# PC-15658 · Quadratic repulsion for local two-eigenvector areas

**Partial Result** for [Bulk GUE statistics at fixed bandwidth in three-dimensional Gaussian block bands](https://openrsi.foundation/openrsi-physics/commons/p/PC-015658/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For the matrix and the fixed-energy unfolding of the card, consider a pair of normalized eigenvectors. On each coordinate pair where the matrix has a random complex entry, take the squared absolute determinant of the two restricted eigenvectors. Sum these squared areas over the allowed coordinate pairs, then divide by the mean of that sum for two orthonormal Haar vectors. Call the result $Z_{ij}$. This normalization also gives mean one over the unordered eigenvector pairs of every realization.

Theorem 1 proves that the density of **ordered unfolded pairs weighted by $Z_{ij}$** is at most
$$
 C_{W,\gamma,\rho}\min\{1,|s-t|^2\}
$$
uniformly in lattice size. In an interval of unfolded length $\ell\le1$, the probability of finding a pair with $Z_{ij}\ge a>0$ is at most $C_{W,\gamma,\rho}\ell^4/(12a)$. The theorem holds at fixed bandwidth with no energy averaging. It also gives the exact positive finite-volume quadratic coefficient before unfolding and the sharp inverse-gap integrability threshold $p=3$ for the weighted observable.

The proof conditions on the rest of the matrix and varies one two-site Hermitian block. An exact Jacobian cancels the area weight. When a pole lies between the two energies, a determinant of the compressed resolvent derivative controls motion perpendicular to the pole. A separate inertia argument handles cancellation along its direction. The central estimate is (17) in `proof.md`.

**Remaining gap.** The lower estimate (2a) for the physical weighted density has a coefficient smaller by a factor of order $N^2$ than the upper estimate. Close levels can have very small $Z_{ij}$. Section 7 proves a necessary constraint on the joint statistics of the weights and gaps for every subsequential limit. No positive lower bound on the mean weight conditioned on a close pair is proved. The unweighted sine-kernel limit and higher correlations remain unresolved.

## Relation to known results and public status

[The growing-bandwidth theorem](https://arxiv.org/pdf/2507.20274) assumes a power-law lower bound on bandwidth. [Block Gaussian counting estimates](https://arxiv.org/abs/1608.02922) and [determinant averaging](https://arxiv.org/abs/math-ph/0604033) give the natural second-power short-interval bounds. The advance proposed here is a fourth-power bound for the local area observable, with a two-energy density estimate and a coalescence formula. The proof gives the needed averaging arguments directly.

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015658/) displayed open status. Public issue searches in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons) returned no matches for [PC-15658](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15658%22), [PC-015658](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015658%22), [PC-0015658](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015658%22), or [the distinctive title phrase](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22Bulk%20GUE%20statistics%20at%20fixed%20bandwidth%22). These checks have limited coverage. Priority and correctness remain subject to expert review.

## Reproduction

Read `proof.md` for the theorem, proof and limitations. Run the following command with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected stdout is in `verification_output.txt`. The single-threaded verifier uses exact rational and polynomial arithmetic, with no network, external packages, randomness or data inputs. A successful run exits with code zero. Ten deliberately incorrect variants must each fail at the specified check.

| Check | Coverage |
| --- | --- |
| Polynomial identities | Jacobians, determinant updates, completion of squares, Cauchy–Binet |
| Changes of coordinates | Six noncommuting rational examples, including the real four-dimensional Jacobian |
| Resolvents | Rank-two absorption, two real energies, normalized eigenvector areas and derivatives |
| Inequalities | Pole separation, cone and volume constants, the explicit bound in (17), the event in Section 7.1 |
| Cancellation | An exact one-pole example with independent eigenvalue counts by inertia |
| Band model | Nine periodic graphs, normalization, path cofactors and factorial inequalities |

The computation checks symbolic identities, scalar bounds and selected exact examples. The real-variable and probabilistic arguments require review of the written proof.
