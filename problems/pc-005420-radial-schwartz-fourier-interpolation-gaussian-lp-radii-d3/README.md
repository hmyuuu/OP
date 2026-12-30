# PC-5420 · Radial Schwartz Fourier interpolation

**Partial Result** for [Physics Commons PC-005420](https://openrsi.foundation/openrsi-physics/commons/p/PC-005420/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the argument establishes

Write $t_n=r_n^2/2$, starting with $n=1$. The four samples are the values and radial derivatives of $f$ and $\widehat f$ at each $r_n$, with the $e^{-2\pi i x\cdot y}$ convention.

* **Actual LP radii with a specified tail.** Assume the card's common optimizer contacts and zeros, and suppose $t_n=n-1+B+o(1/n)$ for a real constant $B$. Then $8\mid d$ and $B$ is an integer. In this class reconstruction holds exactly when $d\equiv8\bmod16$ and $B=(d+8)/16$. The failure cases have an explicit finite kernel dimension. No test on the first finitely many nodes is required.
* **Model sequence in every dimension (completing the sketch of Hartman–Mazáč–Rastelli).** T. Hartman, D. Mazáč, and L. Rastelli ([arXiv:1905.01319, §§8.2–8.3, eqs. (251) and (256)–(259)](https://arxiv.org/abs/1905.01319)) sketched the four-data interpolation formula on $t_n^*=n-1+(d+8)/16$ in every dimension. Independently of optimization, Theorem B in [proof.md](proof.md) upgrades that sketch to a rigorous proof of absolute Schwartz-space convergence and topological isomorphism onto the rapidly decreasing sequence space $s$ (with explicit polynomial seminorm and output-derivative bounds needed for Theorem A), establishes a second $16\mid d$ isomorphism at $b=d/16$ omitting first-shell slopes, determines the exact free-interpolation shift interval $b_*-1/4<u_0\le b_*$ and full injectivity/surjectivity index count for all shifts when $d\ge24$ (§5), and proves multiplicity-two uniqueness on the integer grid $t=0,1,2,\ldots$ in [Open Problem 7.1](https://arxiv.org/pdf/1902.05438#page=93).
* **Restrictions under the card hypothesis alone.** A positive self-dual measure obtained from optimality forces the explicit lower bound in [equation (4)](proof.md). If $8\nmid d$, even the phases $e^{2\pi i t_n}$ cannot converge. In dimension 40, exponentially fast approach to the integers in $t_n$ is impossible.

| Dimension | Model $t_1^*$ | Implication for the LP problem |
| --- | ---: | --- |
| 8 | 1 | Recovers the known grid. |
| 16 | 3/2 | The LP sequence cannot converge to this grid in the $t$ coordinate. |
| 24 | 2 | Recovers the known grid. |
| 40 | 3 | The additional estimate $t_n=n+2+o(1/n)$ would suffice for interpolation. |

**Open boundary.** There is no proof here of the extra tail estimate in a new dimension, or that the LP contacts exist beyond the assumed cases. In particular, an obstruction to approximating a grid does not obstruct interpolation on the actual radii. The unrestricted dimension classification in [Open Problem 7.3](https://arxiv.org/pdf/1902.05438#page=94) remains open. The result is proposed for expert review.

## Reading the proof

[proof.md](proof.md) gives the statements and proof. Section 2 derives dense sampling range and a positive Fourier-invariant measure from the optimization problem. Sections 3–5 solve the modular equations on a shifted grid and bound the resulting coefficients. Section 6 proves that the change in the sampling operator is compact on weighted sequence spaces, so the dense range and the index decide interpolation. Section 7 records dependencies.

The model shift also appears as a comparison spectrum in [High-dimensional sphere packing and the modular bootstrap, §4.2](https://arxiv.org/pdf/2006.02560#page=21). No assumption equating the two optimization problems is used. The [sphere interpolation theorem using first-order values](https://arxiv.org/abs/2002.11627) concerns different data.

## Reproducing the finite checks

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp verification_output.txt -
~~~

[verify_all.py](verify_all.py) is single-threaded, standard-library Python. It uses integer and rational arithmetic, reads no inputs, and makes no network requests. The first command prints [verification_output.txt](verification_output.txt). The second is silent on a byte match.

The checks cover the affine modular relations over a formal Laurent polynomial ring with group elements, degree and order calculations, index counts, and the dimension-40 certificate. The latter compares two expansions of the discriminant and checks both endpoint polynomials and an explicit infinite-tail inequality. Eleven deliberate mutations must each fail at the designated check. An unexpected failure or a surviving mutation exits unsuccessfully. These computations do not verify the infinite-dimensional analytic proof or determine unknown radii.

## Public record

On 2026-12-30 in Taipei, the live card displayed open status. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments returned no matches for PC-5420, PC-005420, PC-0005420 or the phrase “Radial Schwartz Fourier interpolation”. These searches cannot establish priority. Nothing was posted.
