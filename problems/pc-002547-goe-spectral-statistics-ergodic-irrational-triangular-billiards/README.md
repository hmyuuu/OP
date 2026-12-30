# PC-2547 · Partial Result

**Persistence of arithmetic clustering in nearly right isosceles triangular billiards**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002547/) · [Proof and references](proof.md) · [Exact verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## What is established

The proposed result rules out **uniform GOE convergence over the class** and gives a quantitative range where the opposite statistics persist. It leaves the card's fixed-triangle question open.

Map the right isosceles reference triangle affinely onto the test triangle. Normalize scale so the pulled-back Laplacian has coefficient matrix $I+B$ of trace two. Write $\delta=\|B\|_{\rm op}$. Use the area and perimeter Weyl unfolding, multiplicities, the indices $n,\ldots,2n$ and uniformly sliding intervals fully contained in that window.

For any fixed $C>0$, the conclusions hold uniformly when

$$
                      \delta\le C n^{-3/4}(\log n)^{-8}.
$$

Each such neighborhood contains ergodic scalene triangles with all angles irrational relative to $\pi$, even if the inner half is removed. The existence argument uses classical generic ergodicity.

* For each fixed $z>0$, the fraction of gaps exceeding $z$ is asymptotic to $8K_{\rm LR}/(\pi\sqrt{\log n})$, with $K_{\rm LR}$ the Landau–Ramanujan constant. The gap law tends to a point mass at zero. The rare large gaps keep the mean at one in the limit.
* At each fixed $L>0$, rigidity is $L\log n/(30\pi)+O_L(1)$. Theorem A gives the order-one term and a growing-length law through $L=n^{1/3-\kappa}$ for fixed $0<\kappa<1/3$.
* For **one fixed triangle**, Theorem B makes the two GOE limits equivalent to convergence of two sliding count statistics for almost every interval length. They are the empty-interval fraction and the mean square of the difference between counts in adjacent intervals of equal length. Rigidity is also equivalent to a weighted form factor limit that controls both low and high frequencies.

The main estimate is a vanishing mean-square error between the two counting staircases. Direct eigenvalue comparison allows a displacement of order $n\delta$, which can grow without bound in this range. Sections 2–4 use reflection to obtain Fourier coefficients with zero mean, count pairs of lattice points in thin strips, then control changes in the count by matrix rank and the sum of squares of matrix entries. Section 5 combines this estimate with arithmetic correlations. Sections 6–7 prove the fixed-shape equivalence.

## A finite, reproducible comparison

Section 9 uses a separate explicit bound of $\delta\le1/(1000n)$ at $n=65536$. The bounds apply to the actual infinite-dimensional Dirichlet operator by the variational principle.

| Statistic | Certified window | Bulk GOE bound |
|---|---:|---:|
| Fraction of consecutive gaps at most $1/200$ | $28981/65536>44\%$ | $\le1\%$ |
| Rigidity at $L=1/4$, divided by $L/15$ | $>2.1$ | $\le1$ |

## Reproduce

Run in the directory containing these four files.

~~~
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For a byte comparison with the saved stdout, use a shell with pipeline failure propagation.

~~~
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The verifier uses only Python standard-library integers and rational arithmetic, runs in one thread, and has no network or input-file dependency. It enumerates the complete reference window for the finite certificate, checks exact least-squares integrals against the rigidity kernel, compares direct triangle matrix elements with reflected Fourier coefficients, and checks a 31-mode compression by independent inertia and characteristic-polynomial calculations. It also checks lattice overlap identities and divisor formulas. Nine deliberate mutations must fail at specific checks. The compression is a test of the method. The finite certificate uses complete reference counts and min-max bounds.

The analytic proof requires expert review. The script cannot verify an asymptotic theorem, the cited external results or priority. Section 8 lists dependencies. The quantitative neighborhood, the staircase estimate and the fixed-shape criterion are proposed contributions. No claim of independently established priority is made.

## Status and boundary

On 2026-12-30 the live card displayed open status and matched the supplied problem. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) covered [PC-2547](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-2547%22), [PC-002547](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-002547%22) and [PC-0002547](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0002547%22), including comments. No competing solution was identified. [Issue 6891](https://github.com/OpenRSI-Foundation/physics-commons/issues/6891) cites the card in a separate quantum-graph problem. No material was posted.

For every fixed scalene triangle the shape distance is positive, so the displayed neighborhood eventually excludes it. The known estimates here do not prove the two count limits for such a triangle or demonstrate their failure on a single admissible shape. **PC-2547 remains unresolved at fixed shape.**
