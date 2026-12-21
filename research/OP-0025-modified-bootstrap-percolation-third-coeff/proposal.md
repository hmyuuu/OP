[New problem] Does the third coefficient in the infection time for modified bootstrap percolation exceed the local prediction?

### Field

Statistical mechanics, interacting particle systems and nucleation.

### Statement

On the infinite square lattice $\mathbb Z^2$, put each site in $A_0$ independently with probability $p\in(0,1)$. Call the sites in $A_t$ infected. They stay infected. To form $A_{t+1}$, add every site that has **at least one infected horizontal neighbour and at least one infected vertical neighbour** in $A_t$. Use only nearest neighbours and update simultaneously. All sites can become infected.

Let $`\tau=\inf\{t\ge0:0\in A_t\}`$, with $\inf\varnothing=+\infty$. Use natural logarithms. Define

```math
a=\sqrt{2+\sqrt2},\qquad \lambda_1=\frac{\pi^2}{6},\qquad
\lambda_2=\frac{a}{2},\qquad \lambda_3=a(2\log 2+1-\log a).
```

Set

```math
B(p)=\frac{\lambda_1}{p}-\frac{\lambda_2\log(1/p)}{\sqrt p},
\qquad D_p=\sqrt p\,\bigl[B(p)-\log(\max\{1,\tau\})\bigr].
```

**Prove or disprove that there is a finite constant $`c>\lambda_3`$ such that, for every $`\varepsilon>0`$,**

```math
\lim_{p\downarrow0}\mathbb P_p\bigl(|D_p-c|>\varepsilon\bigr)=0.
```

Here $\mathbb P_p$ is the initial product law. Taking the maximum with one handles $\tau=0$, an event of probability $p$. An infinite time counts as a deviation. This is [Conjecture 8.2, p. 62](https://arxiv.org/pdf/2612.27602v1#page=62), with $c$ denoting the authors' $\lambda'_3$. A larger coefficient means **earlier** infection.

### Best known result

Hartarsky, Maura and Teixeira (16 December 2026) prove in [Theorem 1.1, Eq. (6), p. 4](https://arxiv.org/pdf/2612.27602v1#page=4) that for some finite $`C>0`$, with probability tending to one as $p\downarrow0$,

```math
\exp\!\left(B(p)-\frac{C}{\sqrt p}\right)\le \tau \le
\exp\!\left(B(p)-\frac{\lambda_3}{\sqrt p}+p^{-9/20}\right).
```

Thus $`\lambda_3-p^{1/20}\le D_p\le C`$ with high probability. This leaves both convergence and strict separation from $\lambda_3\approx3.27482$ open.

### Why it matters

The [local comparison process](https://arxiv.org/pdf/2612.27602v1#page=6) tracks growth from one marked seed at a time. In the full process, separately growing infected patches can merge. The proposed strict inequality tests whether [these additional growth paths](https://arxiv.org/pdf/2612.27602v1#page=63) accelerate infection beyond the local prediction by an amount of order $1/\sqrt p$ in the logarithm of the time.

### How an answer can be checked

A positive answer must bound both deviation tails for the same deterministic $c$ and prove $`c>\lambda_3`$. A rigorous characterization of $c$ with that strict bound suffices. A negative answer could establish convergence to $\lambda_3$ or exhibit two different subsequential limits in probability. Reviewers should check the error on the $\log\tau$ scale is $o(p^{-1/2})$ in probability for a claimed expansion. Finite simulations alone cannot resolve the limit. A proof requires expert review.

### Sources

- Ivailo Hartarsky, Christian Maura and Augusto Teixeira, *Locality for modified two-neighbour bootstrap percolation*, [arXiv:2612.27602v1](https://arxiv.org/abs/2612.27602v1), 16 December 2026. [Model, Eqs. (1)–(2)](https://arxiv.org/pdf/2612.27602v1#page=3), [bounds](https://arxiv.org/pdf/2612.27602v1#page=4), [local comparison](https://arxiv.org/pdf/2612.27602v1#page=6), [open question and discussion](https://arxiv.org/pdf/2612.27602v1#page=62).

### Materials

No public materials linked.

### Tools used

OpenAI Codex, web and GitHub searches, Poppler and Python 3 standard library.

### AI trajectory

AI-assisted preparation. No public trajectory attached.

### Contributors

[Proposer's full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
