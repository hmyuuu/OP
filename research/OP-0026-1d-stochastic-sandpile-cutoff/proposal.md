[New problem] Does the one-dimensional stochastic sandpile exhibit total variation cutoff?

### Field

Statistical mechanics — stochastic dynamics and mixing, interacting particle systems.

### Statement

For each integer $m\ge 2$, put sinks at $0$ and $m$ on the path $`\{0,\ldots,m\}`$. A stable state assigns zero or one particle to each interior site, so $`\Sigma_m=\{0,1\}^{m-1}`$.

One step starts by choosing a site uniformly from **all $m+1$ sites**, independently of the past, and adding one particle. An addition at a sink counts as a step and leaves the state unchanged. While any site holds at least two particles, topple the leftmost such site. Remove two particles and send each independently one step left or right with equal probability, using fresh choices each time. Particles entering sinks disappear immediately. Finish stabilizing before the next addition. The choice of legal toppling order leaves the final law unchanged [1, Lemma 2.1 and pp. 5–6].

Write $P_m$ for this chain's transition matrix and $\pi_m$ for its unique stationary law. Define

```math
d_m(t)=\max_{\eta\in\Sigma_m}\frac12\sum_{\xi\in\Sigma_m}
\left|P_m^t(\eta,\xi)-\pi_m(\xi)\right|,
\qquad
T_m(a)=\min\{t\in\mathbb Z_{\ge 0}:d_m(t)\le a\},\quad 0<a<1.
```

**Prove or disprove** that for every fixed $`0<\varepsilon<1/2`$,

```math
\lim_{m\to\infty}\frac{T_m(\varepsilon)}{T_m(1-\varepsilon)}=1.
```

This is [Conjecture 5.4, p. 23](https://arxiv.org/pdf/2612.07571v1#page=23). Only the ratio is at issue. The conjecture does not require identifying a limiting mixing speed.

### Best known result

Campailla, Kaiser, Sava-Huss and Überbacher [1, 4 December 2026, Theorem 1.2, p. 4] prove that for every fixed $`0<a<1`$,

```math
\frac12\le\liminf_{m\to\infty}\frac{T_m(a)}{m-1}
\le\limsup_{m\to\infty}\frac{T_m(a)}{m-1}
\le\frac4a+\frac{\log 2}{2\log(5/3)}.
```

The empty state attains the maximum in $d_m(t)$ at every time [1, Lemma 4.4, p. 19]. The lower bound ensures a positive denominator for all sufficiently large $m$. The bounds put both threshold times on the same linear scale and leave room for a gap of order $m$.

### Why it matters

Each addition can trigger an avalanche, so the number of additions needed to forget the initial state measures relaxation under slow driving [1, §§1 and 5]. Cutoff would mean that the drop from distance $1-\varepsilon$ to $\varepsilon$ takes a vanishing fraction of the mixing time.

### How an answer can be checked

A proof can establish $`T_m(\varepsilon)-T_m(1-\varepsilon)=o(m)`$ for every fixed admissible $\varepsilon$. By Theorem 1.2 this is equivalent to the displayed limit. A disproof can give a fixed such $\varepsilon$, a constant $`c>0`$ and an unbounded sequence of $m$ on which this difference is at least $cm$. Expert review must verify the asymptotic argument. Exact finite transition matrices can test the dynamics and threshold conventions, but a finite list of ratios cannot decide the limit.

### Sources

[1] Concetta Campailla, Robin Kaiser, Ecaterina Sava-Huss and Julia Überbacher, *Stochastic sandpile on ℤ mixes in linear time*, [arXiv:2612.07571v1](https://arxiv.org/abs/2612.07571v1), submitted 4 December 2026. See the [model and mixing bounds](https://arxiv.org/pdf/2612.07571v1#page=2) and [open conjecture](https://arxiv.org/pdf/2612.07571v1#page=23).

### Materials

No public materials link.

### Tools used

OpenAI Codex, web and GitHub searches, and Python standard-library exact arithmetic.

### AI trajectory

AI-assisted preparation. A local research log is available. No public trajectory link.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
