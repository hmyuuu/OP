# PC-004399 · First branching and stationary tests for Galerkin trajectory selection

**Partial Result** for [Physics Commons PC-4399](https://openrsi.foundation/openrsi-physics/commons/p/PC-004399/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For the autonomous three-dimensional no-slip equations with force in $V'$, the question is whether every complete bounded generalized Leray–Hopf history can be recovered from arbitrarily old Stokes truncations. The answer for general forcing remains open.

[The proof](proof.md) gives two reductions and a quantitative consequence.

* **Theorem 1** characterizes equality for each basis by a stability test at first splits and a comparison of stationary averages. A first split occurs when two histories agree through the present and differ arbitrarily soon afterward. The stationary test uses only polynomials of finitely many velocity coordinates measured at one time.
* **Theorem 2** shows what happens if stability passes but equality fails. For each omitted history a single polynomial separates its backward limit set from the Galerkin kernel. Its mean on every window of length $1/(\nu\lambda_1)$ is at least $105/128$ on that limit set. On the Galerkin kernel it is at most $1/16$ pointwise. The proof also constructs continuum many distinct translation orbits with any prescribed past from the limit set and derives a lower bound on the probability of large velocity gradients.
* **Corollary 3 and Theorem 4** give sufficient conditions for equality for all bases. In particular, suppose every ergodic law on complete bounded histories has $\liminf_{M\to\infty}M^4\Pr(\|u(0)\|_V>M)=0$. Then failure for even one basis forces a common singular past accessible in every basis. For each delay $T\ge0$ there must also be a bounded initial velocity, independent of the basis, whose projected solutions have diverging fourth-power $V$ integrals on $[T,T+1/(\nu\lambda_1)]$ as dimension increases.

The reductions do not establish the hypotheses for all forces. The separated sets and the polynomial in Theorem 2 are existential. No specific Navier–Stokes counterexample is asserted.

## Reproduce the exact checks

Use Python 3.9 or later with the standard library. Run the following from the directory containing the files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

To compare stdout byte for byte with [verification_output.txt](verification_output.txt), run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) runs in one thread, reads no problem data and makes no network calls. Integer and rational arithmetic checks the energy budget, the mild-solution constants, the normalized tail, a dyadic layer-cake bound, the binomial moment recurrence and the observable gaps. Thirteen deliberate mutations must each fail at their specified check. The script exits unsuccessfully on unexpected acceptance or rejection.

The finite example uses the two squares $[-1/2,-3/8]^2$ and $[3/8,1/2]^2$ inside $[-1,1]^2$. Their squared separation is $9/8$. The program constructs all $129^2$ coefficients of the degree-128 tensor Bernstein detector with margin 1. For each univariate basis term it clips its maximizer $k/128$ to the transformed coordinate interval. Products of these exact maxima bound each nonnegative tensor term throughout the square. Summation bounds both classification errors, with outward rounding only for display. These squares test the construction independently of any claim about fluid trajectories.

The infinite-dimensional arguments require expert review. The program certifies the stated arithmetic, with the mathematical arguments for compactness, gluing, stationarity and singularity in [proof.md](proof.md).

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004399/) displayed **open** with a last-checked date of 2026-12-05. Searches of the [public repository](https://github.com/OpenRSI-Foundation/physics-commons) covered issues, pull requests and indexed files for `PC-4399`, `PC-004399`, `PC-0004399` and the title phrase “Galerkin trajectory attractor”. No matching competing submission surfaced. Search coverage does not establish priority. Section 9 of the proof compares the result with the [posing survey](https://arxiv.org/pdf/2208.12101) and related literature.

