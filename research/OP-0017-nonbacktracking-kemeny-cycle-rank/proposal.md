# [New problem] Which graphs maximize Kemeny’s constant for nonbacktracking walks at fixed cycle rank?

### Field

Mathematical physics — spectral theory and random walks on networks

### Statement

Fix integers $r\ge 3$ and $n\ge 4$ with $r\le (n-1)(n-2)/2$. Consider connected, simple, undirected graphs $G$ with $n$ vertices, minimum degree at least two and $m=n+r-1$ edges. Thus $r=m-n+1$ counts independent cycles. Every such parameter pair is feasible by adding $r-1$ chords to an $n$-cycle.

A particle remembers the edge it just traversed. Its state is one of the $2m$ directed edges, with opposite directions distinct. From $(u,v)$ it chooses $(v,w)$ uniformly among the $d(v)-1$ possibilities with $w\ne u$, where $d(v)$ is the degree of $v$. Let $P$ be this transition matrix. Start at a fixed directed edge $e$, choose the target $f$ independently and uniformly from all directed edges, and count the number of further steps until the first visit to $f$. A target equal to $e$ costs zero steps.

The chain is irreducible and doubly stochastic. Its mean search time is independent of $e$ and has the spectral form

```math
K_E^{\mathrm{nb}}(G)
=\frac{1}{2m}\sum_f \mathbb E_e\!\left[\min\{t\ge 0:X_t=f\}\right]
=\sum_{j=2}^{2m}\frac{1}{1-\lambda_j(P)},
```

where $X_t$ is the directed edge at time $t$ and $\lambda_1=1$ is omitted once. Count all other eigenvalues with algebraic multiplicity, including complex ones. [Li, Sun and Yang, §§1–2](https://arxiv.org/pdf/2612.12817v1#page=4) give both descriptions.

**Determine the sharp bound $`K_E^{\mathrm{nb}}(G)\le B_r(n)`$ and characterize every equality graph up to isomorphism for each fixed $r\ge 3$ and every feasible $n$.** The first new case has $m=n+2$. This is the fixed cyclomatic number question in [§6, p. 22](https://arxiv.org/pdf/2612.12817v1#page=22).

### Best known result

Li, Sun and Yang (8 December 2026) give the general bound $18mn$ in [Theorem 4.4](https://arxiv.org/pdf/2612.12817v1#page=12) and solve the adjacent case $r=2$ in [Theorem 5.7](https://arxiv.org/pdf/2612.12817v1#page=20). For $n\ge6$ the unique maximizer there consists of two disjoint cycles of lengths $\lfloor n/2\rfloor$ and $\lceil n/2\rceil$ joined by a single edge. Its value from [Eq. (5.7)](https://arxiv.org/pdf/2612.12817v1#page=19) is

```math
B_2(n)=\frac{11n^2+14n+2-(n\bmod 2)}{4(n+1)}.
```

The earlier [Breen et al. result, Theorem 5.7](https://arxiv.org/pdf/2203.12049v1#page=19) optimizes over cycle barbells. The December paper extends that result to all admissible bicyclic graphs. I found no general sharp bound with equality cases for $r\ge3$.

### Why it matters

At fixed $n$ and $r$, every network has the same number of possible targets. The arrangement of the cycles determines where the particle can change direction and how long it takes to find a target, making this a sharp test of how network geometry affects transport with one-step memory. See [Breen et al., §§1 and 2.1](https://arxiv.org/pdf/2203.12049v1#page=4).

### How an answer can be checked

A solution should give the bound and a structural description of the maximizers, prove the inequality for all admissible graphs, and prove both directions of the equality criterion. One possible completeness check is to suppress degree-two paths. Since $\sum_v(d(v)-2)=2r-2$, at most $2r-2$ branch vertices remain. A proof using this reduction must allow loops and parallel edges in the reduced graph and account for the lengths that restore a simple graph.

For a finite example, give the edge list and the exact rational value. Factor $\det(tI-P)=(t-1)g(t)$ and check $K_E^{\mathrm{nb}}=g'(1)/g(1)$ by [Li, Sun and Yang, Lemma 2.1](https://arxiv.org/pdf/2612.12817v1#page=4). Independent first-hitting equations give a second check. The accompanying enumeration finds $B_3(6)=769/48$ across 11 isomorphism classes. The general inequality and classification require proof review.

### Sources

- Wei Li, Wensheng Sun and Yujun Yang, [*Extremal problems for nonbacktracking Kemeny’s constant*](https://arxiv.org/abs/2612.12817v1), 8 December 2026. The [last question of §6](https://arxiv.org/pdf/2612.12817v1#page=22) asks for the maximizers at prescribed order and fixed cyclomatic number greater than two.
- Jane Breen, Nolan Faught, Cory Glover, Mark Kempton, Adam Knudson and Alice Oveson, [*Kemeny’s constant for non-backtracking random walks*](https://arxiv.org/abs/2203.12049v1), 22 March 2022. See [§2.1](https://arxiv.org/pdf/2203.12049v1#page=4) and [Theorem 5.7](https://arxiv.org/pdf/2203.12049v1#page=19).

### Materials

[Local verification guide and exact examples](README.md). No public materials have been posted.

### Tools used

OpenAI Codex, web and GitHub search, Python 3 standard library.

### AI trajectory

[Redacted activity log in the local materials](log.md).

### Contributors

[Full name] | [Affiliation] | [Optional profile] | [Optional GitHub handle] | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
