# [New problem] A uniform bound on missed boundary events in bond percolation

### Field

Statistical mechanics — Bernoulli bond percolation and correlation inequalities

### Statement

If an open cluster reaches the boundary, how likely is it to miss every boundary vertex whose associated event occurs?

Let $G=(V,E)$ be any finite undirected graph without loops. Parallel edges are allowed and counted separately. Choose an origin $o\in V$ and any set $B\subseteq V$ called the boundary. Open each edge independently with the same probability $`0<p<1`$, writing $\omega$ for the resulting bit vector. Let $C_b$ be the event that an open path joins $o$ to $b$, allowing a path of length zero. Set $`H=\bigcup_{b\in B} C_b`$.

For each $b\in B$, specify an event $A_b$. It can depend on the entire edge configuration and on additional randomness shared with other events. Require that

```math
f_b(x)=\Pr(A_b\mid \omega=x)
```

is nondecreasing in each edge bit and that $\Pr(A_b)\ge 1-\varepsilon$ for every $b$. No independence between the $A_b$ is assumed.

For $`0<\varepsilon<1`$, define the worst conditional probability of missing every successful vertex by

```math
D(\varepsilon)=\sup
\Pr\!\left(\bigcap_{b\in B}(C_b^c\cup A_b^c)\,\middle|\,H\right),
```

where the supremum includes all the choices above with $`\Pr(H)>0`$, including arbitrarily large graphs and boundary sets.

**Prove or disprove**

```math
\lim_{\varepsilon\downarrow0} D(\varepsilon)=0.
```

This is [Flammant’s Conjecture 2.2, Eq. (2.1)](https://arxiv.org/pdf/2609.03492v2#page=3) in failure-probability form. Any rate tending to zero uniformly would suffice.

### Best known result

[Flammant, 4 September 2026, Theorem 2.3](https://arxiv.org/pdf/2609.03492v2#page=3) bounds this failure probability by $2\sqrt{\varepsilon}$ when the graph has a planar embedding with $o$ and every vertex of $B$ on the boundary of the outer face. The paper [identifies the general case as open](https://arxiv.org/pdf/2609.03492v2#page=2).

For arbitrary graphs, consider the special choice $`A_b=\{b\leftrightarrow t\}`$ for a single fixed target $t$. On $H$, success then means $o\leftrightarrow t$. The [Kozma–Nitzan inequality as given by Jorritsma, 8 December 2026, Eq. (1)](https://arxiv.org/pdf/2612.12949v1#page=1) bounds conditional failure in this case by $\varepsilon$.

That sharper bound can fail for the allowed events. Take a star with five leaves, center $o$, all leaves in $B$ and $p=1/2$. Let $A_b$ mean that some edge other than the edge to $b$ is open. Each $A_b$ has probability $15/16$. Of the 31 equally likely nonempty edge sets, exactly the five singletons fail. Thus $D(1/16)\ge 5/31$.

### Why it matters

An open cluster selects which boundary events can contribute to success, using the same random edges that can determine those events. [Flammant’s Proposition 2.5](https://arxiv.org/pdf/2609.03492v2#page=5) shows that replacing the connections by arbitrary increasing events can make conditional success tend to zero. The question asks whether the geometry of connectivity alone prevents this on every finite graph.

### How an answer can be checked

A proof must control the supremum uniformly, even if $\Pr(H)$ tends to zero. A disproof must exhibit a fixed $`\delta>0`$ and admissible instances with $\varepsilon_j\downarrow0$ and conditional failure at least $\delta$ along the sequence. A violation of one proposed rate at a single parameter value leaves the limit open.

For a finite instance with rational inputs, enumerate edge configurations and check every one-bit increase and every marginal. For fixed $x$, the smallest possible conditional probability of success is the largest $f_b(x)$ among vertices reached, with empty maximum zero. The union contains each eligible event, and equality is attained simultaneously by taking $`A_b=\{U\le f_b(\omega)\}`$ for one independent uniform $U$ on $[0,1]$. This gives an exact finite check. The uniform argument or the asymptotic counterexample needs expert review.

### Sources

- Lucas Flammant, *A finite-graph conjecture related to θ(p_c)=0 for Bernoulli bond percolation on ℤ^d*, [arXiv:2609.03492v2](https://arxiv.org/abs/2609.03492v2), [§2, pp. 2–5](https://arxiv.org/pdf/2609.03492v2#page=2).
- Joost Jorritsma, *Exploration-based proof of the Kozma–Nitzan inequality*, [arXiv:2612.12949v1](https://arxiv.org/abs/2612.12949v1), [§1, p. 1](https://arxiv.org/pdf/2612.12949v1#page=1).

### Materials

Local review package with an [exact finite checker](verify_all.py), [sample run](verification_output.txt) and [reproduction instructions](README.md). No public upload.

### Tools used

OpenAI Codex, arXiv PDF and literature search, GitHub issue search and Python 3 standard library.

### AI trajectory

[Redacted work log](log.md) and [source and duplicate checks](sources.md) in the local materials.

### Contributors

<!-- Human proposer to complete before submission. Full name | Affiliation | Optional profile | Optional GitHub handle | proposer -->

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
