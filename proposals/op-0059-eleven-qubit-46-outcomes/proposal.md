# [New problem] Can an optimal measurement of eleven identical qubits have only 46 outcomes?

### Field

Quantum information — quantum estimation and quantum measurement.

### Statement

A source prepares $N$ copies of an unknown pure qubit state $\psi=|\psi\rangle\langle\psi|$, drawn uniformly from the Bloch sphere. One joint measurement acts on all $N$ copies. Outcome $r$ announces a pure state $`\phi_r`$. The score is the mean fidelity $`\mathbb E\sum_r\mathrm{Tr}(E_r\psi^{\otimes N})\langle\phi_r|\psi|\phi_r\rangle`$. Its maximum is $(N+1)/(N+2)$ [1].

Only the symmetric subspace, of dimension $N+1$, matters. A measurement on it with $n$ nonzero effects and distinct guesses reaches the maximum exactly when

```math
E_r=(N+1)\,w_r\,\phi_r^{\otimes N},\qquad w_r>0,\qquad \sum_{r=1}^n E_r=\Pi_{\mathrm{sym}} .
```

Let $`x_r\in S^2`$ be the Bloch vector of $`\phi_r`$. The condition then says that the weighted sum is exact for every polynomial $f$ of degree at most $N$:

```math
\sum_{r=1}^{n}w_r f(x_r)=\int_{S^2}f\,d\sigma ,\qquad \sigma(S^2)=1 .
```

Let $`n_{\min}(N)`$ be the least possible $n$.

**For $N=11$, does a solution with $n\le46$ outcomes exist?** Give one, or prove that none exists. The weights may be unequal, and no symmetry is assumed.

The number 46 is the value of a conjectured formula from 1998. Since 48 outcomes suffice (see below), a "no" leaves only $`n_{\min}(11)\in\lbrace47,48\rbrace`$ and refutes the formula at $N=11$.

### Best known result

**The conjecture.** Latorre, Pascual and Tarrach [1] found optimal measurements for $N\le7$ and proved them minimal for $N\le5$. In the arXiv version they propose, for all $N$ (square brackets are integer parts),

```math
n_{\min}(N)=\min\left(1+\left[\tfrac{2+(N+1)^2}{3}\right],\ 4+2\left[\tfrac N2\right]+2\left[\tfrac23\left[\tfrac N2\right]^2\right]\right).
```

The formula assumes that a solution exists as soon as there are at least as many unknowns as equations. The first term counts free directions. The second counts antipodal pairs. Two later journal papers call the formula a conjecture [2, 3].

| $N$ | 6 | 7 | 8 | 9 | 10 | **11** | 12 | 13 | 14 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Formula | 18 | 22 | 28 | 32 | 42 | **46** | 58 | 64 | 76 |
| Best known $n$ | 18 | 22 | 28 | 32 | 42 | **48** | 58 | 64 | 72 |

The entries 18, 22, 32 and 72 are explicit solutions. The entries 28, 42, 58 and 64 are numerical. The entry 48 is proved below.

**The formula is not valid for all $N$.** McLaren [4] gave a 72-point rule of degree 14 in 1963. The formula says 76. Here the true minimum is below the formula. At $N=11$ the evidence points the other way: the formula's value seems too small.

**Bounds at $N=11$**

- *Lower bound.* The classical bound for odd degree is $n\ge42$, and equality is impossible. A 2026 preprint [5] also excludes 43. So $n\ge44$ if [5] is correct, and $n\ge43$ without it.
- *Published upper bound.* Lebedev's rule has 50 points and rational weights. Elzenaar and Waldron [6] (2025) list 24 antipodal pairs, so 48 outcomes, as the smallest number found numerically for antipodal sets.
- *Exact upper bound, made for this proposal: $n\le48$.* Take two generic orbits of the 24 rotations of the cube, with one weight per orbit.
  - Rotation symmetry leaves six equations. They are the averages of $1$, $p$, $q$, $p^2$, $J$ and $pq$, where $p=x^4+y^4+z^4$, $q=x^6+y^6+z^6$ and $J=xyz(x^2-y^2)(y^2-z^2)(z^2-x^2)$.
  - Five of them are solved by rational functions of one parameter $u$. The sixth is one equation in $u$ with rational coefficients.
  - It changes sign between $u=6.0247744093$ and $6.0247744094$. All positivity conditions hold on this interval. So an exact solution exists. Its weights are about $0.019783$ and $0.021884$.

**Evidence against 46 (floating point only, not a proof)**

| Search at $N=11$ | Unknowns / equations | Random starts | Best squared residual |
| --- | --- | --- | --- |
| 46, antipodal | 66 / 66 | 1,728 | 0.0469 |
| 46, free | 135 / 144 | 1,436 | 0.0469 |
| 47, free | 138 / 144 | 1,002 | 0.0250 |
| 48, antipodal | 69 / 66 | 3 | below $10^{-26}$, all three |

Each best value came back in at least six starts of every run. The same code found the formula's value within a few starts for $N=7,8,9,10,12$ and $13$. A partial scan of symmetric sets with 43 to 47 points also found nothing.

So $N=11$ is the only case from 2 to 13 where I could not reach the formula's value. For antipodal sets the count is exactly balanced there, 66 to 66. The balance is also exact at $N=9$ (45 to 45), where a solution exists.

I found no proof and no 46-outcome solution in the literature (searched 28 December 2026).

### Why it matters

The number of outcomes is the size of the classical record that an optimal estimate needs. The question of its minimum was raised in [1] and is still quoted as unsolved in [3]. The value for pure states also enters the minimum for mixed qubit states [2]. The case $N=11$ tests the counting rule behind the 1998 formula: does an optimal measurement appear as soon as the parameter count allows it?

### How an answer can be checked

**Existence.** Submit at most 46 directions and positive weights.

- An antipodal solution with rational directions and pair weights can be tested exactly:

  `python3 -I verify_proposal.py --candidate FILE`

- A solution with algebraic coordinates needs exact arithmetic in its number field, or an interval certificate. For 23 pairs, after fixing rotations, the system is square. So an interval Newton test can prove a regular solution.
- For free directions the system has more equations than unknowns. A small residual is not a certificate.

**Nonexistence.** Submit a proof, or a reproducible certificate that the polynomial system has no solution with positive weights for any $n\le46$. Suitable forms are sums of squares in exact arithmetic, or interval branch-and-bound with complete coverage.

**Partial results.** These help but do not settle the question:

- a proof for antipodal sets. Equivalently: $(x^2+y^2+z^2)^5$ is not a sum of 23 or fewer tenth powers of real linear forms;
- a proof that every solution with $n\le46$ is antipodal;
- exclusion of $n=44$ or $n=45$.

The default run of `verify_proposal.py` uses only the Python standard library. It checks the formula, the known solutions, the exact 48-outcome proof and McLaren's rule. It includes 10 negative controls. It does not decide the question.

### Sources

1. J. I. Latorre, P. Pascual and R. Tarrach, [Minimal Optimal Generalized Quantum Measurements](https://doi.org/10.1103/PhysRevLett.81.1351), *Physical Review Letters* **81**, 1351 (1998). Full text read as [arXiv:quant-ph/9803066](https://arxiv.org/abs/quant-ph/9803066); the formula is its Eq. (29).
2. G. Vidal, J. I. Latorre, P. Pascual and R. Tarrach, [Optimal minimal measurements of mixed states](https://doi.org/10.1103/PhysRevA.60.126), *Physical Review A* **60**, 126 (1999). Read as [arXiv:quant-ph/9812068](https://arxiv.org/abs/quant-ph/9812068). For $N>5$ its result "relies on a conjecture proposed in" [1].
3. S. Iblisdir and J. Roland, [Optimal finite measurements and Gauss quadratures](https://doi.org/10.1016/j.physleta.2006.05.045), *Physics Letters A* **358**, 368 (2006). Read as [arXiv:quant-ph/0410237](https://arxiv.org/abs/quant-ph/0410237). It says that the link to quadrature "doesn't solve the problem of finding minimal optimal povm's".
4. A. D. McLaren, [Optimal numerical integration on a sphere](https://doi.org/10.1090/S0025-5718-1963-0159418-2), *Mathematics of Computation* **17**, 361 (1963). Journal version read.
5. Z. Cheng and D. Yu, [Positive cubature on $S^2$: low-degree rigidity and uniform bounds](https://arxiv.org/abs/2609.40210), arXiv:2609.40210 (30 September 2026). Preprint. It gives $`n_{\min}(7)=22`$ and $`n_{\min}(9)=32`$, and claims 28 for $N=8$ with a proof "being prepared". It gives no exact value for $N=11$.
6. A. Elzenaar and S. Waldron, [Putatively Optimal Projective Spherical Designs With Little Apparent Symmetry](https://doi.org/10.1002/jcd.21979), *Journal of Combinatorial Designs* **33**, 222 (2025). Read as [arXiv:2405.19353](https://arxiv.org/abs/2405.19353), Table 1, row $t=5$, $d=3$.
7. T. Tanaka, [Efficient spherical quadrature rules with positive weights](https://zenodo.org/records/10042399), dataset (2023). It lists numerical rules with 28, 42 and 58 points for degrees 8, 10 and 12.

### Materials

Prepared locally and not yet published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature search, duplicate screening, problem formulation, numerical searches, the 48-outcome proof and the verifier. Python 3 standard library for the verifier. NumPy and mpmath for the searches.

### AI trajectory

To be added by the proposer before posting: a link to the redacted session trace.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
