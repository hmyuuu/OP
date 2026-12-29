# PC-10083 · Uniqueness of the infinite-volume sine–Gordon cutoff limit at strong coupling

**Partial Result** for [PC-010083](https://openrsi.foundation/openrsi-physics/commons/p/PC-010083/). Proposed mathematical results for expert review.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

| Question | Claim in [proof.md](proof.md) |
| --- | --- |
| Negative coupling, every $m>0$ and $0<\beta^2<6\pi$ | The joint heat and spatial cutoff limit is unique for every $\lambda<0$, with no condition on their relative speeds. Theorem A gives its characteristic functional. |
| Negative coupling below $4\pi$ | Formula (19) identifies that law with the field representative of the thermodynamic two-component Yukawa gas at activity $-\lambda/2$ per sign. |
| Positive coupling, $0<\beta^2\le 2^{-28}$ and $\lambda$ satisfying (3) | Theorem B gives a cusp in the pressure as a function of the uniform source. On one common sequence of smooth spatial cutoffs and UV scales, the two one-sided limits selected by the source are distinct. |
| Positive coupling at zero source | **Open**, including in the range of Theorem B. The two selected states have nonzero opposite means. Every unperturbed cutoff law is even. |
| Other strong positive-coupling parameters | **Open here**. The small-$\beta$ constants are sufficient bounds. No sharp transition curve or uniqueness for arbitrary field-tilted exhaustions is claimed. |

In Theorem B take $\beta>0$, $\kappa=2^{-12}$, $b_0=\sqrt{\kappa/1024}/m$ and
$$
 w_b=\exp\left(\frac{\beta^2}{2}\int_{b^2}^\infty
                \frac{e^{-m^2s}}{4\pi s}\,ds\right).
$$
The condition is $\lambda\ge\kappa/(\beta^2 b_0^2 w_{b_0})$. With tilt $\exp(h\phi(\rho))$ the pressure increment per area satisfies $p(h)\ge |h|/(2\beta)$. On the selected sequence the mean of one nonnegative test of integral one separates the two limiting laws by at least $1/(2\beta)$. Volume and UV limits precede $h\to0^\pm$. The proof allows the centers of the boxes to move.

## What to check in the argument

1. **Uniformity in volume.** Section 2 compares normalized log Laplace transforms up to a vanishing error per unit area. A short neutral pair gives a finite difference when joined to another group. At fixed positive length, subtraction of its constant phase and Gaussian integration by parts control the remaining terms. This also justifies passage from a nearest-neighbor lattice to the heat regularization in fixed volume.
2. **Removing both cutoffs for the negative sign.** Section 3 uses positivity of cosine covariances at each UV scale. An extensive cosine probe, lattice association and Gaussian domination bound the infinite-volume supremum at that scale from above. Fixed-volume comparison gives the converse bound. The gas identification uses a separate argument below $4\pi$.
3. **Symmetry breaking.** Section 4 estimates the cost when every block has small average or when every pair in a tiling has opposite large averages. Reflection and contour bounds yield order for a clipped observable. Positive association transfers the bound to a linear field. The pressure comparison and the construction of the common sequence are in Sections 4.5 and 4.6.

The main external construction input is [arXiv:2401.13648v3](https://arxiv.org/pdf/2401.13648v3), especially Corollary 1.2 for tightness and the fixed-volume law, and Remark 3.11 for normalization. The [1976 Yukawa result](https://doi.org/10.1007/BF01609843) provides context for (19). The argument does not assume uniqueness of all Gibbs states. The [log-Sobolev work](https://arxiv.org/abs/2611.01403) and [composite-observable work](https://arxiv.org/abs/2611.14296) are background only.

## Reproduction

From this directory run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on a byte match. [verify_all.py](verify_all.py) uses standard-library integer and rational arithmetic in one process without threads, external input files or network access. [verification_output.txt](verification_output.txt) is its captured standard output.

Seven suites check replica and Wick algebra, a formal heat-flow expansion by two methods, affine power bounds, the concentration coefficient and factorial inversion, finite block matrix inequalities, explicit numerical margins and contour combinatorics. Thirteen deliberate mutations must be rejected. The verifier exits with an error if a control survives. These checks cannot certify analytic convergence or replace expert review.

## Public status check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010083/) displayed open status when checked on 2026-12-30 (Taipei). Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-10083`, `PC-010083`, `PC-0010083`, the title and sine-Gordon did not identify a competing submission for this question. The first identifier also returned an unrelated [opacity issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/11891). This is a search result, not a guarantee of priority. No material was posted.

