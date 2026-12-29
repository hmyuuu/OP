# PC-15248 · Ginibre statistics for Neumann bands at logarithmic aspect ratio

**Partial Result** for [Bulk eigenvalue statistics for non-Hermitian bands with Neumann variance](https://openrsi.foundation/openrsi-physics/commons/p/PC-015248/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For the exact path variance profile $(I-W^2\Delta)^{-1}$, put $b=N/W$. Theorem 1 in [proof.md](proof.md) covers

$$
b\to\infty,\qquad
\frac12\log N+\frac34\log\log N-b\to+\infty .
$$

This includes $W=2N/\log N$. On every compact bulk subdisk the expected counting density satisfies $\rho_N(z)\sim N/\pi$. After centering at $z$ and multiplying by the card's $\sqrt{\rho_N(z)}$, the eigenvalue configuration on every bounded window converges in total variation to **unit-intensity Ginibre**. Its two-point density at separation $r$ is $1-e^{-\pi r^2}$.

The bandwidth condition leaves out, for example, $W=N^{0.9}$, as well as the whole narrow regime. This result does not decide whether the narrow limit is Poisson.

## How the proof works

The minimum variance occurs between the endpoints. It permits an exact decomposition into a residual matrix and independent Ginibre noise of entry variance $t/N$. For the stated widths one can take $t\to0$ with $Nt^2/\sqrt{\log N}\to\infty$.

* Sections 1–2 give a sufficient condition for more general symmetric variance profiles. They estimate the averaged Gaussian resolvent equations in the eigenbasis of the variance matrix. A trace identity removes a nearly singular constant mode.
* Sections 3–4 prove a deterministic Gaussian convolution theorem at $Nt^2\to\infty$ using traces at one regularization scale. The calculation controls the sphere conditioning by exponential tilting and cancels pure shift terms before estimating the determinant integral.
* Section 5 proves a separate one-point bound on exceptional matrices. This justifies unfolding by the exact expected density. Inclusion-exclusion then gives convergence on bounded windows.

The [known polynomial correlations](https://arxiv.org/abs/2510.04255) and their [critical continuation](https://arxiv.org/abs/2604.15355) concern characteristic polynomials. The [block-band point-process theorem](https://arxiv.org/abs/2612.04018) treats a periodic model. The proof builds on [Gaussian perturbation and partial Schur methods](https://arxiv.org/abs/2310.11429). The new claims here concern the path variance theorem, its sufficient variance criterion, and the single-scale estimates used to prove them.

## Verification

Run with standard Python 3.9 or later. The verifier is single-threaded, deterministic and offline, with no third-party dependencies.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The captured standard output is [verification_output.txt](verification_output.txt). A byte comparison is available with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) uses rational and Gaussian-rational arithmetic. Eight groups audit the path inverse, mode equations, Gaussian contractions, resolvent and minor identities, Gaussian determinant duality, polar and angular formulas, conditioning identities, and normalization and scale exponents. In particular it expands the two sides of the duality independently. Twelve negative controls alter individual identities or assumptions. Each must fail at its specified check. An unexpected failure or a surviving alteration exits with an error.

These finite checks support expert review. The asymptotic bounds and convergence arguments are mathematical proofs in [proof.md](proof.md) and are not machine-certified.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015248/) displayed open status and a last-check date of 2026-12-19. Searches of the public Physics Commons repository for [PC-15248](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15248%22), [PC-015248](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015248%22) and [PC-0015248](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015248%22) returned no matching issue. A phrase search for “Neumann variance” found other problems. These checks cannot establish priority over unindexed or unpublished work.
