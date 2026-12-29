# PC-14433 · Large-deviation rate for an integral symmetric sign spectrum

**Partial Result** · [Physics Commons card PC-014433](https://openrsi.foundation/openrsi-physics/commons/p/PC-014433/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

Count labelled real symmetric sign matrices of order $n$, with the diagonal signs free. For each fixed $C>0$, the number with integral spectrum and at most $Cn/\log_2 n$ eigenvalues outside $\{-2,2\}$ is

$$
2^{\Theta_C(n^2/\log_2 n)}.
$$

The lower bound holds **for every sufficiently large order, within a single nonsingular spectrum**, with both multiplicities at least $n/3$. The upper bound still holds if the two integers can vary with the matrix and all exceptional eigenvalues are unrestricted. Both bounds count multiplicity when measuring exceptions.

The [proof](proof.md) gives the following consequences.

* For at most $r$ exceptions from two integer values, the base-two log count is at most $2nr+O(n^2/\log n)$. This gives the proposed rate $1/2$ for the joint event of integrality and $r=o(n)$ exceptions.
* In the full ensemble, with $I_n$ the probability of an integral spectrum, the bounds are

$$
\left(\frac{8}{3\pi^2}-o(1)\right)n^{3/2}
\le -\log_2 I_n
\le \frac{n(n+1)}{2}-\Omega(n^2/\log n).
$$

The construction rules out a total count of $2^{o(n^2/\log n)}$. **The unrestricted limit remains open.** The interlacing estimate on the left retains the power $3/2$.

## Method and dependencies

The upper bound eliminates an unknown low-rank error from the row Gram equations, then counts projected sign vectors by a lattice determinant argument. The construction embeds partial Hadamard arrays in differences of coordinate pairs and uses regular blocks on the pair sums to handle odd and even orders. The unrestricted estimate combines interlacing, parity and concentration at the semicircle law.

Sections 2 and 3 respectively use Proposition 2.3 and Theorem 4.4(2) of the [Hadamard counting preprint, version 1](https://hexagonmath.org/pdf/2612.00850v1). Section 4 gives the details of the refinement of the [integral graph interlacing argument](https://math.ucr.edu/~costello/research/CostelloWilliamsIntegralGraphs.pdf). The proof identifies the imported results and their hypotheses.

## Reproduction

Run from the directory containing the four files, with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only the standard library, one thread, no network, no input files, and integer or rational arithmetic. Its complete expected stdout is [verification_output.txt](verification_output.txt). To compare it directly, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The checks include all symmetric sign matrices through order five, 4,096 Gram elimination cases, affine cube fibers, lattice potential chains, exact root multiplicities of five constructed pairs through order 354, and an interval for the semicircle constant. Each pair is distinguished up to signed permutation by the multiset of absolute off-diagonal entries of the square. The verifier requires all ten negative controls to fail for the intended reasons.

The small constructions use feasible parameters independently of the asymptotic rounding rule. That rule is tested separately on 77 powers of two with a sample coefficient, without assigning a numerical value to the preprint's existence constant. The finite checks do not establish the external theorems or the asymptotic estimates.

## Public status and duplicate check

On 2026-12-30 the [live listing](https://openrsi.foundation/openrsi-physics/commons/p/PC-014433/) showed **open**, provisionally, with a displayed last check of 2026-12-06. Searches of titles, bodies and comments across open and closed issues and pull requests in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) returned no matches for [PC-14433](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14433%22), [PC-014433](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014433%22), [PC-0014433](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0014433%22) or [the distinctive title phrase](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22integral+symmetric+sign+spectrum%22). This records a search result, with no claim of exhaustive priority.
