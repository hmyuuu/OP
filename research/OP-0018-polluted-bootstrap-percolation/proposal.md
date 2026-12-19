# [New problem] Can the log-log factor be removed in polluted modified bootstrap percolation?

### Field

Statistical mechanics, interacting particle systems and nucleation in a random environment.

### Statement

On the infinite square lattice $\mathbb Z^2$, independently give each site one of three initial states. It is occupied with probability $p$, permanently closed with probability $q$, and open with probability $1-p-q$, where $`0<p<1`$ and $0\le q\le 1-p$.

Occupied sites stay occupied. At each integer step update all open sites simultaneously. An open site becomes occupied exactly when, at the preceding step, it has **at least one occupied horizontal neighbor and at least one occupied vertical neighbor**. Only the four nearest neighbors count.

Write $\theta(p,q)$ for the probability that the origin is occupied at some finite time, including time zero. Put $L=\log(1/p)$ and $\ell=\log L$, using natural logarithms.

**Prove or disprove that there exists a constant $`c>0`$ such that**

```math
\lim_{p\downarrow0}\theta\!\left(p,c\,p^2/L\right)=1.
```

Equivalently, the limit must hold uniformly for $`0\le q\le c\,p^2/L`$ as $p\downarrow0$. Indeed, draw one independent uniform variable per site, reserve $`[0,p)`$ for occupied sites and $`[p,p+q)`$ for closed sites. Increasing $q$ can only shrink the occupied set at every time. The endpoint is admissible for all sufficiently small $p$.

### Best known result

Gravner, Holroyd, Lee and Sivakoff (2025) give the following bounds in [Theorems 1.1 and 1.2, pp. 2–3](https://arxiv.org/pdf/2503.15746v1#page=2).

- For some $`C>0`$, if $q\ge C p^2/L$, then $\theta(p,q)\to0$ as $q\downarrow0$.
- If $q\le p^2/(L\ell^4)$, then $\theta(p,q)\to1$ as $p\downarrow0$.

On p. 2, immediately after Figure 1, the authors explicitly ask whether the extra power of $\log\log(1/p)$ in the lower bound can be removed. The question above allows an arbitrary fixed positive prefactor. The ratio of the proposed endpoint to the proved sufficient bound is $c\ell^4$, which diverges even for very small fixed $c$.

### Why it matters

A one-site-wide unoccupied strip capped by closed sites can block growth even if both long sides become occupied, because each site still lacks a neighbor along the strip. A positive answer would locate, up to constant factors, the obstacle density separating near-certain occupation of the origin from near-certain blocking. [The authors illustrate the mechanism in Figure 1.](https://arxiv.org/pdf/2503.15746v1#page=2)

### How an answer can be checked

A positive answer must prove the limit with one $`c>0`$ independent of $p$ and of the error tolerance. One sufficient certificate is a proof that for every $`\varepsilon>0`$ and all sufficiently small $p$, a finite square centered at the origin with exterior permanently closed gives occupation probability at least $1-\varepsilon$ at the stated endpoint. Its radius may depend on $p$ and $\varepsilon$. This gives a lower bound by monotonicity. Such squares exhaust the event because occupation at time $t$ depends only on sites within distance $t$.

A negative answer must show that for **every** $`c>0`$ there are $`\varepsilon_c>0`$ and a sequence $p_j\downarrow0$ with $`\theta(p_j,c\,p_j^2/\log(1/p_j))\le1-\varepsilon_c`$. Failure for one large $c$ is already covered by Theorem 1.1.

Expert review must check the infinite-volume comparison, the quantifiers and the uniform error bounds. A fixed finite enumeration or simulation alone cannot decide the limit.

### Sources

- Janko Gravner, Alexander Holroyd, Sangchul Lee and David Sivakoff, *Polluted Modified Bootstrap Percolation*, [arXiv:2503.15746v1](https://arxiv.org/abs/2503.15746), 19 March 2025. [Primary PDF](https://arxiv.org/pdf/2503.15746v1), §1, pp. 1–3, especially the open question on p. 2 and equations (1.2)–(1.3). Published in *Electronic Communications in Probability* **30** (2025), 1–10, [DOI 10.1214/25-ECP713](https://doi.org/10.1214/25-ECP713).

### Materials

No public materials link. The statement and proof criteria above are self-contained.

### Tools used

OpenAI Codex, web and arXiv searches, GitHub read-only queries, and Python 3 standard-library checks.

### AI trajectory

No public trajectory link. A private research log accompanies this draft.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] I confirm that this statement is in my own words or marks and attributes quotations, and that the sources are genuine.
- [ ] I agree to CC BY 4.0 publication of the issue and to the form’s archiving and redistribution terms for linked materials.

### Credit consent

- [ ] All listed contributors agree to authorship credit on follow-up papers according to contribution.
- [ ] Contributors agree to public display of their names and affiliations.
