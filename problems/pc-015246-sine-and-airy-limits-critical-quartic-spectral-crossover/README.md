# PC-15246 · Sine and Airy limits of the critical quartic spectral crossover

**Partial Result · Both limits for $\beta=2$**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem PC-015246](https://openrsi.foundation/openrsi-physics/commons/p/PC-015246/) · [Proof](proof.md) · [Verifier](verify_all.py) · [Expected stdout](verification_output.txt)

## Result

Take the critical quartic limit at fixed $s$ first. At $\beta=2$ the [unitary double-scaling theorem](https://arxiv.org/pdf/math-ph/0501074) supplies this limit. The proof then establishes both extreme-parameter laws in the problem's normalization.

- As $s\to-\infty$, the process in $|s|\xi/(2\pi)$ tends to unit-density $\mathrm{Sine}_2$ in total variation on every bounded window. A cubic phase gives the kernel up to exponentially small error.
- As $s\to+\infty$, the two inner edges in $2^{1/3}\sqrt s\,(|\xi|-\sqrt s)$ tend jointly to **independent** Dirichlet stochastic Airy spectra with noise coefficient $\sqrt2$. This holds in total variation on each pair of half-lines bounded above in those coordinates, so it includes the points closest to the gap center.

The general-$\beta$ problem remains unresolved here. The argument uses the determinantal structure at $\beta=2$ and needs no identification with a conjectural stochastic Dirac operator.

## Quantitative contribution

The two edges still interact at finite $s$. In the reflected coordinate $y=2^{1/3}\sqrt s\,(\sqrt s-|\xi|)$ let $M_+,M_-$ be the maxima on the positive and negative sides of the original spectrum. Set $T=s/2^{2/3}$, let $F_2$ be the unitary Tracy–Widom distribution function and write $D_T(b)=\Pr(M_+\le b)$. The first corrections are
$$
\begin{aligned}
 D_T(b)&=F_2(b)+\frac{F_2''(b)-2b^2F_2'(b)}{8T}+O(T^{-2}),\\
 \Pr(M_+\le b,M_-\le d)-D_T(b)D_T(d)
    &=-\frac{F_2'(b)F_2'(d)}{4T}+O(T^{-2}).
\end{aligned}
$$

The second formula is one instance of a signed-measure identity for the full pair of configurations. Its leading term is a tensor product of derivatives of translated Airy laws, valid uniformly for bounded observables of norm at most one. The proof gives an all-orders expansion with finite-rank kernel corrections and a remainder estimate on the entire gap side of each window.

The main step is to vary the spectral variable and the Painlevé parameter together along $t=-2z^2-2^{1/3}x$. The largest coefficients cancel. The remaining equation transports the known normalization at the gap center to the turning point, fixes the Airy amplitude, and yields a recursion for the corrections. See [proof.md](proof.md), §§4–6.

## Public status and overlap check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015246/) displayed **Open**, with its own last check dated 2026-12-19. Searches of [the public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) without a state filter covered titles, bodies and comments for [PC-15246](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15246%22), [PC-015246](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015246%22), [PC-0015246](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015246%22) and the phrase “critical quartic spectral crossover”. They returned no matching submission. A separate pull-request search for the number also returned no match.

[Issue 14123](https://github.com/OpenRSI-Foundation/physics-commons/issues/14123) concerns PC-15244 and proposes a fixed-$s$ limit. This proof is independent of it. The [critical-kernel gap literature](https://arxiv.org/pdf/1708.06113) and [outer GUE edge analysis](https://arxiv.org/pdf/0902.3870) are discussed in the proof. The public search is a dated check, with no claim of exhaustive priority.

## Offline replay

Use Python 3 with the standard library. Run the following in the directory containing the four files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

A successful run exits zero and prints the exact contents of [verification_output.txt](verification_output.txt). To compare directly, use the following command.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier is single-threaded, uses no network or input files, and performs integer and rational arithmetic, including the exact relation $a^3=2$ and rational interval bounds. It checks the two scales, Lax equations and changes of variables, Painlevé recurrence through order ten, both transport equations and unit determinant through $w^{-20}$, kernel corrections, tail inequalities, a symbolic block determinant and inclusion-exclusion for every configuration in a five-site example. Each of twelve deliberate mutations must fail at the specified check. Unexpected failures and accepted mutations give a nonzero exit.

These checks cover algebra and selected estimates. The analytic convergence arguments and external theorem inputs are in [proof.md](proof.md).

