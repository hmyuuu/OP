# [New problem] Does a max–min formula give the limiting current of multi-floor TASEP?

### Field

Nonequilibrium statistical mechanics, interacting particle systems and boundary-driven transport.

### Statement

Consider a multi-floor version of the totally asymmetric simple exclusion process (TASEP). Each of $N$ sites holds up to $c$ particles. Write $`q_i\in\{0,\ldots,c\}`$ for the occupancy of site $i$. Independent Poisson clocks drive a continuous-time Markov chain. A ring with an unmet condition leaves the state unchanged.

- At rate $\alpha$, add one particle at site $1$ if $`q_1<c`$.
- At rate $1$ on each bond $i\to i+1$, move **one** particle to the right if $`q_i>q_{i+1}`$.
- At rate $\beta$, remove one particle at site $N$ if $`q_N>0`$.

Let $\pi_N$ be the unique stationary law. Every state can drain to the empty chain by repeatedly advancing or removing its rightmost particle. In stationarity the mean current across every cut is the same, since the mean number of particles to its left is constant. Thus for $`1\le i<N`$,

```math
J_N(\alpha,\beta;c)
=\alpha\,\pi_N(q_1<c)
=\pi_N(q_i>q_{i+1})
=\beta\,\pi_N(q_N>0).
```

For $`0<r\le1`$ and integer $k\ge1$, define the reference current using the same dynamics with capacity $k$ and unit exit rate,

```math
\phi(r,k)=\lim_{M\to\infty}J_M(r,1;k).
```

This reference limit is known to exist [1, §§1.3 and 2.1].

**Prove or disprove** that for every fixed integer $c\ge2$ and every fixed $`0<\alpha,\beta\le1`$, the stationary current has the limit

```math
\lim_{N\to\infty}J_N(\alpha,\beta;c)
=\max_{\ell\in\{1,\ldots,c\}}
\min\{\phi(\alpha,c-\ell+1),\phi(\beta,\ell)\}.
```

Each choice of floor $\ell$ pairs two reference chains whose capacities add to $c+1$. The claim takes the smaller current in each pair, then the largest of those values. This is [1, Eq. (6) and Conjecture 10(i)] on the rate domain of §1.1, including ties. The question requires no claim about the spatial density profile.

### Best known result

Baryshnikov and Stolyar (30 July 2026) establish the unit-exit reference limit and give $\phi(r,1)=u(1-u)$ with $`u=\min\{r,1/2\}`$. The single-floor case follows from the classical result summarized in [1, §2.1 and Proposition 7]. Define $`a_c=\min\{r\in(0,1]:\phi(r,c)=1/4\}`$. Theorem 1(i) gives $a_1=1/2$ and strict decrease to $1/4$. Theorem 8 proves limiting current $1/4$ for $\alpha\ge a_c$ and $\beta\ge1/2$. The same holds with the rates interchanged by reflecting the chain and replacing particles by holes. The authors still list a proof of Conjecture 10 as future work in §6.

### Why it matters

A site with a spare slot can still block a move when the two neighboring occupancies are equal. The formula would determine how this local constraint and both reservoirs set the macroscopic throughput, using only reference currents with unit exit rate [1, §§1.1 and 5.1].

### How an answer can be checked

A proof must establish convergence and the stated value for all parameters above, including ties. A disproof must give fixed admissible parameters and rigorously establish nonconvergence or a different limiting value. For example, a subsequence separated from the proposed value by a fixed positive gap suffices. Expert review must check the limiting argument and any bounds used for $\phi$.

For a check on the conventions, take $c=2$ and $\alpha=\beta=1/3$. Both terms in the maximum give $2/9$ by monotonicity in capacity and the single-floor formula [1, §2.1]. At $N=2$, the stationary weights in lexicographic order of $`(q_1,q_2)`$ are $(9,9,0,6,15,9,4,6,9)$, giving $J_2=16/67$. A finite-size discrepancy alone cannot settle the conjecture.

### Sources

[1] Yuliy Baryshnikov and Alexander L. Stolyar, [*Multi-floor Generalization of TASEP*](https://link.springer.com/article/10.1007/s10955-026-03671-6), *Journal of Statistical Physics* **193**, 105 (2026). [Journal PDF, p. 21](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=21) and [p. 24](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=24). [arXiv:2603.13610](https://arxiv.org/abs/2603.13610), v2, 16 June 2026, [PDF, Eq. (6), p. 16](https://arxiv.org/pdf/2603.13610#page=16), [Conjecture 10(i), p. 21](https://arxiv.org/pdf/2603.13610#page=21), [§6, p. 23](https://arxiv.org/pdf/2603.13610#page=23).

### Materials

Local draft only. No public materials link.

### Tools used

OpenAI Codex (GPT‑6), web and GitHub search, Python 3 standard library for exact rational checks.

### AI trajectory

No public trajectory. The local work log summarizes the checks.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] I confirm the wording and source attribution.
- [ ] I accept CC BY 4.0 publication and the Foundation’s terms for archiving and redistributing materials.

### Credit consent

- [ ] All listed contributors agree to authorship credit according to their contributions.
- [ ] All listed contributors agree to public display of their names and affiliations.
