# [New problem] Can fewer than 14 intervals protect a qubit from any bath to third order?

### Field

Quantum control — the shortest dynamical decoupling sequences for one qubit.

### Statement

A qubit is coupled to an unknown bath through

```math
H=I\otimes B_0+X\otimes B_1+Y\otimes B_2+Z\otimes B_3 ,
```

where $`B_0,\ldots,B_3`$ are arbitrary Hermitian operators on a finite-dimensional bath. Ideal instantaneous pulses act on the qubit alone. They split the total time $T$ into $N$ intervals of free evolution with lengths $`s_1T,\ldots,s_NT`$, where $`s_j>0`$ and $`\sum_j s_j=1`$. The pulses may be **any** single-qubit unitaries. Let $U_j$ be the product of all pulses applied before interval $j$. Neighbouring $U_j$ differ by more than a phase.

The sequence $`(s_j,U_j)`$ has **order** $n$ if, for every bath and every choice of $`B_0,\ldots,B_3`$,

```math
\prod_{j=N}^{1}\exp\left(-i\thinspace s_jT\thinspace U_j^\dagger H U_j\right)=I\otimes V(T)+O(T^{n+1})\qquad(T\to0)
```

for some bath operator $V(T)$. The sequence itself must not depend on the bath. Let $N_n$ be the smallest number of intervals that achieves order $n$.

**Is $N_3=14$?** Prove that no sequence with 13 or fewer intervals has order 3, or give one and determine $N_3$.

### Best known result

```math
10\le N_3\le14 .
```

**What is published.** Quadratic dynamical decoupling reaches order $n$ with $(n+1)^2$ intervals, so 16 for $n=3$ [1]. West, Fong and Lidar [1] (2010) also report that "an exhaustive numerical search we performed produced optimal pulse sequences of lengths 7, 14, and 23, for n = 2, 3, and 4". They give no sequences, no error control and no proof, and they do not say which pulses were searched. Wang and Liu [2] (2011) raise the general question of whether nested sequences are "optimal or nearly optimal in terms of the number of control pulses". For one qubit they cite only that numerical search. I found no later proof.

**Upper bound 14, in closed form.** Let $r=\sqrt2$ and $s=\sqrt{214-140\sqrt2}$. The first seven lengths, in units of $T/32$, are

```math
4-2r,\quad 8-4r,\quad 4-2r,\quad 10-3r-s,\quad 10-7r+s,\quad -10+7r+s,\quad -10+11r-s .
```

The last seven are the same numbers in reverse order. The frames $U_j$ are

```math
I,\ X,\ I,\ Y,\ Z,\ Y,\ Z,\ I,\ X,\ I,\ X,\ Z,\ Y,\ Z .
```

The attached verifier proves in exact arithmetic that this sequence has order 3. I found no earlier publication of an explicit 14-interval sequence.

**Lower bound 10, derived for this proposal.** It holds for arbitrary pulses and needs independent review. Write $U_j$ as a unit vector $q_j\in\mathbb R^4$ (a quaternion), and let $q(t)$ be its value at time $t$ when $T=1$. The terms with one coupling operator and up to two factors $B_0$ must vanish. This gives

```math
\int_0^1 p(t)\thinspace q(t)q(t)^{\mathsf T}dt=\frac14\int_0^1p(t)\thinspace dt\cdot I_4\qquad\text{for every polynomial } p \text{ of degree at most } 2 .
```

1. Take $k\le3$ consecutive intervals that cover $[u,v]$. Let $\Pi$ be a projector of rank $k$ whose range contains their vectors, and set $g=q^{\mathsf T}\Pi q$. Then $0\le g\le1$, $g=1$ on $[u,v]$, and $\int pg=\frac k4\int p$.
2. It follows that $`\int_u^v p+\int_{[0,1]\setminus[u,v]}\min(p,0)\le\frac k4\int_0^1p`$ for each such $p$.
3. A polynomial that violates this inequality shows that $k$ consecutive intervals cannot cover $[u,v]$. Nine explicit rational polynomials, applied in turn, show that nine intervals end before $t=0.978$. So $N_3\ge10$.

The same method gives $N_2\ge7$. The sequence with frames $I,X,Y,Z,Y,X,I$ and lengths $(1,1,1,2,1,1,1)/8$ has order 2, so $N_2=7$ for arbitrary pulses. Order 3 is the first open case.

**The bound 10 is the limit of this method.** Kim and Marvian [3] (2026) prove that the terms of first order in the coupling can be cancelled through third order in $T$ with at most 9 pulses, hence 10 intervals. A better lower bound must use terms with two or three coupling operators.

**Numerical evidence only.** Least-squares searches support 14.

- *Arbitrary pulses.* At $N=14$, 1,418 of 6,425 random starts reached an exact solution to rounding error. At $N=13$, none of 20,381 starts did. The best squared residual was $7.8\times10^{-4}$ in all three independent runs.
- *Pauli pulses.* All 43,474 inequivalent Pauli words with 13 intervals were tried from 31 starts each. None solved the equations.

### Why it matters

Every pulse in a real device adds error, so the length of the shortest sequence is a basic cost of protecting a qubit. For pure dephasing the minimum is known: order $n$ needs $n+1$ intervals [1]. For a general bath, the published support for optimality is a numerical search whose details were not given. A shorter sequence would be directly useful. A proof of 14 would show that non-Pauli pulses do not help at this order.

### How an answer can be checked

**For a shorter sequence,** submit the lengths and frames in an explicit real number field. Expand the product into words $`B_{b_1}\cdots B_{b_m}`$ with $m\le3$. The sequence has order 3 exactly when the qubit factor of each of these 84 words is proportional to $I$. This is finite exact algebra. `verify_proposal.py --candidate FILE` performs it for arbitrary unitary frames. A rigorous computer-assisted existence proof near a numerical solution is also acceptable. A small residual is not.

**For $N_3=14$,** prove that the same polynomial system has no solution with 13 or fewer positive lengths and arbitrary frames. An analytic proof, exact infeasibility certificates, or interval branch-and-bound with complete coverage are all suitable.

**Partial results.** Useful steps are a proof for Pauli pulses only, which is a finite list of words, or any lower bound above 10. Neither settles the question, unless the lower bound reaches 14.

The default run of `verify_proposal.py` certifies $10\le N_3\le14$, $N_2=7$ and the 16-interval benchmark. It includes ten negative controls. It does not decide the question.

### Sources

1. J. R. West, B. H. Fong and D. A. Lidar, [Near-Optimal Dynamical Decoupling of a Qubit](https://doi.org/10.1103/PhysRevLett.104.130501), *Physical Review Letters* **104**, 130501 (2010). Author manuscript: [arXiv:0908.4490](https://arxiv.org/abs/0908.4490). The search is reported in the Conclusions.
2. Z.-Y. Wang and R.-B. Liu, [Protection of quantum systems by nested dynamical decoupling](https://doi.org/10.1103/PhysRevA.83.022306), *Physical Review A* **83**, 022306 (2011). Author manuscript: [arXiv:1006.1601](https://arxiv.org/abs/1006.1601).
3. L. Kim and M. Marvian, [High-Order Dynamical Decoupling in the Weak-Coupling Regime](https://doi.org/10.1103/bvkl-8pq2), *Physical Review Letters* **137**, 120801 (2026). Author manuscript: [arXiv:2602.05343](https://arxiv.org/abs/2602.05343), Theorem 1.

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

Claude (Anthropic), web and arXiv searches, Crossref, OpenAlex, GitHub search, Poppler, Python 3 standard library for the verifier. The exploratory searches used C, NumPy, SciPy and mpmath.

### AI trajectory

The preparation record in `sources.md` and the search log in `duplicate_check.md` summarize the AI-assisted work. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
