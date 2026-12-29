# PC-3720 · An area and topology obstruction for Wilson surface sums

**Partial Result** for [PC-003720, Continuum Wilson-loop surface sums for non-Abelian Yang–Mills above two dimensions](https://openrsi.foundation/openrsi-physics/commons/p/PC-003720/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

How much cancellation remains necessary after adding all the surface weights with a prescribed area and topology? For the canonical finite-rank $U(N)$ expansion in the [lattice surface formula](https://arxiv.org/abs/2307.06790), the resulting total variation has an explicit exponential growth rate.

Fix $N\ge2$. Use a free rectangular lattice box in dimension three or four, a simple loop admitting an oriented filling by distinct squares, normalized fundamental trace, and Wilson density proportional to
$$
  \exp\left(2t\sum_p\operatorname{Re}\operatorname{Tr}U_p\right).
$$
Write $P$ for the number of geometric squares and $\mu_t$ for the signed, partition-function-normalized surface weights. A diagram has $K$ square faces counted with multiplicity and Euler characteristic $\chi$ after puncturing the loop face. In the table, each row first sums signed weights at the specified resolution and then takes absolute values.

| Information retained | Total variation as $t\to\infty$ |
| --- | --- |
| Only $K$ | At most $1$ for all $t>0$ |
| $K$ and $\chi$ | $\exp([2(N^4-N)+o(1)]tP)$ |
| Every diagram | $\exp([2(N^4-N)+o(1)]tP)$ |

The estimates are uniform in box size. The last two rates also hold for the connected restriction with the original normalization when $P=O(t^3)$. A single bounded test achieves the growth rate. Its value is $N^{-(3K+L+\chi)}$ for loop length $L$. The exponent $3K+L+\chi$ counts the vertices and collapsed edge-faces together. The test cancels the matrix-index factor and makes the remaining endpoint sums tractable. A separate estimate controls the connected projection without supposing independence of components.

## Implication for the card

For a fixed physical square inside a unit box with spacing $a$, take $t=\kappa/a$ in three dimensions for fixed $\kappa>0$. In four dimensions the unrestricted estimate holds whenever $t\to\infty$. The divergence persists after multiplication by any nonzero loop factor whose log modulus is $o(tP)$, including ordinary exponential perimeter factors of fixed coefficient in lattice units.

There is no finite signed weak limit of these joint physical-area and Euler-characteristic measures on all continuous tests vanishing at infinity. The variation on each bounded physical-area range tends to zero. This identifies an obstruction for a particular direct scaling route, even if the Wilson expectations themselves converge. A construction using different surface variables, additional cancellations, or flow smoothing remains possible. The paper does not construct continuum Yang–Mills theory or establish a continuum surface representation.

## Reading and verification

- [proof.md](proof.md) gives definitions, Theorem 1, the fixed-rank transform and its sign, the connected estimate, and the continuum consequences. Section 6 also gives the large-deviation law under normalized absolute weights.
- [verify_all.py](verify_all.py) is an offline single-threaded Python 3.8+ verifier using only standard-library integers and rational arithmetic.
- [verification_output.txt](verification_output.txt) contains the complete expected stdout.

Run the following command from the directory containing the files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For an exact comparison, pipe the same command to `cmp - verification_output.txt`. Successful comparison produces no output.

The program checks the Gram pseudoinverse on 90 conjugacy-class cases, including singular orders, and compares the cycle transform with a hook-content evaluation. It checks 11,705 block profiles, a signed anchor class and 80 deletion ratios. It enumerates 5,196 labelled diagrams at ranks two and three, matching trace moments and the connected projection by an independent partition sum. The printed diagram values omit the common Taylor and partition-function factors. Nine mutations must each fail their equality check. An unexpected pass or a failed positive check terminates the program with an error. These finite checks audit the algebra. The bounds uniform in order and volume are proved analytically.

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003720/) displayed open status. Searches of [Physics Commons issues and pull requests](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-3720%22+OR+%22PC-003720%22+OR+%22PC-0003720%22) found no matching submissions under PC-3720, PC-003720 or PC-0003720. Related submissions [#7037](https://github.com/OpenRSI-Foundation/physics-commons/issues/7037) and [#14164](https://github.com/OpenRSI-Foundation/physics-commons/issues/14164) concern large-rank problems. Section 7 of the proof gives the literature comparison. This search cannot certify priority.
