# [New problem] Which graphs maximize Kemeny’s constant for nonbacktracking walks at fixed cycle rank?

### Field

Mathematical physics — spectral theory and random walks on networks

### Statement

Fix an integer cycle rank $r\ge 4$. For every integer $n\ge 5$ satisfying $r\le (n-1)(n-2)/2$, consider connected simple undirected graphs $G$ on $n$ vertices with minimum degree at least two and $m=n+r-1$ edges. Thus $r=m-n+1$ counts independent cycles. Adding $r-1$ distinct chords to an $n$-cycle realizes every feasible pair.

A particle remembers the edge it just crossed. From the directed edge $(u,v)$ it chooses $(v,w)$ uniformly among the $d(v)-1$ continuations with $w\ne u$, where $d(v)$ is the degree of $v$. Let $P$ be its transition matrix. Starting from a fixed directed edge $e$, choose a target $f$ independently and uniformly from all $2m$ directed edges. Opposite orientations are distinct. A target equal to $e$ costs zero steps.

The chain is irreducible and doubly stochastic. Its mean search time is independent of $e$ and equals

```math
K_E^{\mathrm{nb}}(G)
=\frac{1}{2m}\sum_f \mathbb E_e\!\left[\min\{t\ge 0:X_t=f\}\right]
=\sum_{j=2}^{2m}\frac{1}{1-\lambda_j(P)}.
```

Here $X_t$ is the directed edge at time $t$. Omit $\lambda_1=1$ once and count the remaining eigenvalues with algebraic multiplicity, including complex ones. See [Li, Sun and Yang, §§1–2](https://arxiv.org/pdf/2612.12817v1#page=4).

**Open question.** For every fixed $r\ge 4$ and every feasible $n$, determine the least $B_r(n)$ such that $`K_E^{\mathrm{nb}}(G)\le B_r(n)`$ for every admissible graph. Characterize all equality graphs up to isomorphism. The first case is $r=4$, with $m=n+3$.

**Rank three is settled.** For $r=3$ we have $m=n+2$. The [complete classification](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#evidence) gives a unique winner up to isomorphism for every $n\ge 4$. The six exceptional orders are $4\le n\le 9$.

- $n=4,5,6$ give $133/12$ on $K_4$, $2741/210$ on two triangles meeting at a vertex with a cross edge avoiding that vertex, and $769/48$ on disjoint triangles joined by two edges with a common endpoint.
- $n=7,8$ give $302/15$ and $1151/50$. A bridge joins a triangle or a four-cycle, respectively, to a degree-three vertex of a diamond ($K_4$ minus an edge).
- $n=9$ gives $611/22$ on three disjoint triangles connected by two bridges with a common endpoint.

For $n\ge 10$, put $\varepsilon=0$ if $3\mid(n-1)$ and $\varepsilon=1$ otherwise. Then $B_3(n)=(55m^2-99m-27-10\varepsilon)/(18m)$. Equality holds exactly for three disjoint cycles joined to one new hub by one bridge per cycle. Their lengths are at least three, sum to $n-1$ and differ pairwise by at most one.

### Best known result

[Li, Sun and Yang, §6](https://arxiv.org/pdf/2612.12817v1#page=22) asked about all fixed ranks greater than two. The Omega Institute’s [trureturing result](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html) gives the sharp maximum and complete equality classification for $r=3$. Rank three is infeasible for $`n<4`$. Each row gives the **unique** maximizing isomorphism class. A diamond is $K_4$ with one edge deleted.

| $n$ | $B_3(n)$ | Equality graph |
|---:|---:|---|
| 4 | $133/12$ | $K_4$ |
| 5 | $2741/210$ | Identify one vertex of each of two triangles, then add an edge between a nonshared vertex of one and a nonshared vertex of the other. |
| 6 | $769/48$ | Take disjoint triangles and join one vertex of the first to two distinct vertices of the second. |
| 7 | $302/15$ | Join a triangle by one edge to a vertex of degree three in a disjoint diamond. |
| 8 | $1151/50$ | Join a four-cycle by one edge to a vertex of degree three in a disjoint diamond. |
| 9 | $611/22$ | Take three disjoint triangles. Join one vertex of the first by a bridge to each of the other two triangles. |

For every $n\ge 10$, with $m=n+2$ and $\varepsilon$ equal to zero when $3\mid(n-1)$ and one otherwise,

```math
B_3(n)=\frac{55m^2-99m-27-10\varepsilon}{18m}.
```

The unique maximizer adds one vertex to three vertex-disjoint cycles and joins it by one edge to each cycle. The cycle lengths sum to $n-1$, are at least three and differ by at most one. The [remaining question](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#gap) concerns ranks four and above.

For all ranks here, [Li, Sun and Yang, Theorem 4.4](https://arxiv.org/pdf/2612.12817v1#page=12) give $K_E^{\mathrm{nb}}(G)\le 18mn$. Their [Theorem 5.7](https://arxiv.org/pdf/2612.12817v1#page=20) solves rank two. For $n\ge 6$ its unique winner has two disjoint cycles of lengths $\lfloor n/2\rfloor$ and $\lceil n/2\rceil$ connected by a single edge. [Breen et al., Theorem 5.7](https://arxiv.org/pdf/2203.12049v1#page=19) previously optimized within the cycle barbell family.

### Why it matters

At fixed $n$ and $r$, every graph offers the same number of targets. A degree-two vertex forces the next step, so the lengths of the forced paths and the places where the particle can turn determine transport with one-step memory. The change from two cycles joined directly to three cycles joined through a hub raises a concrete question about how the worst geometry changes as more independent cycles become available.

### How an answer can be checked

A solution must prove the bound for all admissible graphs, exhibit attainment and prove both directions of the equality criterion. One approach is to suppress degree-two paths. Since $\sum_v(d(v)-2)=2r-2$, at most $2r-2$ branch vertices and $3r-3$ core edges remain. Count loops and parallel edges with multiplicity. In the subdivision each loop needs length at least three and each parallel class allows at most one edge of length one.

For a finite witness, give the edge list and exact rational score. Factor $\det(tI-P)=(t-1)g(t)$ and compute $K_E^{\mathrm{nb}}=g'(1)/g(1)$ by [Li, Sun and Yang, Lemma 2.1](https://arxiv.org/pdf/2612.12817v1#page=4). First-hitting equations give a second check. For example, the two admissible classes at $(n,r)=(5,4)$ give $B_4(5)=14089/960$, attained only by deleting two incident edges from $K_5$. Such finite checks leave the general proof open.

### Sources

- The Omega Institute, [*Maximizing the directed-edge nonbacktracking Kemeny constant*](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html), especially Evidence and Gap. The [versioned source](https://github.com/the-omega-institute/trureturing/blob/bdb9e9bff6d5f253388d65fd50bce0a77b2b0d8c/Problems/li-sun-yang-2026-nonbacktracking-kemeny.md) records the rank-three theorem and attainment.
- Wei Li, Wensheng Sun and Yujun Yang, [*Extremal problems for nonbacktracking Kemeny’s constant*](https://arxiv.org/abs/2612.12817v1), 8 December 2026. See [§6, p. 22](https://arxiv.org/pdf/2612.12817v1#page=22) for the original question.
- Jane Breen, Nolan Faught, Cory Glover, Mark Kempton, Adam Knudson and Alice Oveson, [*Kemeny’s constant for non-backtracking random walks*](https://arxiv.org/abs/2203.12049v1), 22 March 2022. See [§2.1](https://arxiv.org/pdf/2203.12049v1#page=4) and [Theorem 5.7](https://arxiv.org/pdf/2203.12049v1#page=19).

### Materials

https://github.com/hmyuuu/OP/tree/main/research/OP-0017-nonbacktracking-kemeny-cycle-rank

### Tools used

OpenAI Codex, web and GitHub search, Python 3 standard library.

### AI trajectory

https://github.com/hmyuuu/OP/tree/main/research/OP-0017-nonbacktracking-kemeny-cycle-rank/trace

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
