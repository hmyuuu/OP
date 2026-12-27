# [New problem] Are four mutually unbiased qutrit bases maximally incompatible under arbitrary noise?

### Field

Quantum measurement theory · Joint measurability and quantum steering

### Statement

Consider four measurements on a single three-level quantum system. For each setting $`x\in\{1,2,3,4\}`$ let $E_{a|x}$ be positive semidefinite $3\times3$ complex matrices that sum to $I_3$ over a finite, nonempty outcome set $A_x$. These are positive operator-valued measures (POVMs). The numbers of outcomes may differ.

For $`J=A_1\times\cdots\times A_4`$, define $\eta_g(E)$ as the largest $\eta\in[0,1]$ for which there exist matrices $G_j$ satisfying

```math
G_j\succeq0,\qquad \sum_{j\in J}G_j=I_3,\qquad
\sum_{j:\,j_x=a}G_j\succeq\eta E_{a|x}\quad\text{for every }a,x .
```

A single parent measurement with effects $G_j$ then supplies all four noisy measurements by reading the corresponding coordinate. For $`\eta<1`$, the excess in each marginal divided by $1-\eta$ forms an arbitrary noise POVM for that setting. The noise may depend on the setting and need not itself be jointly measurable. Smaller $\eta_g$ means greater incompatibility.

**Prove or disprove the sharp bound**

```math
H_4^g(3):=\inf_E\eta_g(E)=\frac{3+\sqrt5}{8}=:c .
```

The proposed minimizer consists of the computational basis and the three bases with vectors

```math
|v_{b,a}\rangle=\frac1{\sqrt3}\sum_{r=0}^2
\omega^{br^2+ar}|r\rangle,\qquad \omega=e^{2\pi i/3},\quad
b,a\in\{0,1,2\}.
```

Here $b$ selects a basis and $a$ labels its outcomes. Take each effect to be the projector onto one basis vector. Vectors from different bases have squared overlap $1/3$. The open direction is whether **every** quadruple of qutrit POVMs admits a parent at $c$, including nonprojective measurements.

### Best known result

Designolle [1, Eqs. (4), (7), (41), §§6.2 and 7, June 2026] gives the analytic lower bound and identifies complete sets of mutually unbiased bases starting at dimension three as candidates. The bounds are

```math
0.637146\ \simeq\ \frac{5+\sqrt7}{12}
\ \le H_4^g(3)\le\frac{3+\sqrt5}{8}\simeq0.654508 .
```

The right endpoint is exact for the displayed bases. Write $P$ for their effects and $`S_j=\sum_xP_{j_x|x}`$. The largest eigenvalue over all $S_j$ is $L=(3+\sqrt5)/2$. For any feasible parent, $`12\eta\le\sum_j\mathrm{Tr}(S_jG_j)\le3L`$. Conversely the top spectral projectors on the 72 strings reaching $L$, each divided by 24 and with zero effects elsewhere, give marginals $`cP_{a|x}+(1-c)(I_3-P_{a|x})/2`$. This uses the parent construction of [2, Eq. (11)]. The depolarizing visibility tabulated there is $(1+3\sqrt5)/16$, a different parameter.

Designolle and Farkas [3, Table I and text following Eq. (24)] report a numerical lower estimate of about $0.64656$ from their hierarchy for four settings and three outcomes, with a transfer to fixed dimension. That numerical value falls short of $c$. The exact result of [4, Theorem 1.2] concerns **three** four-outcome measurements in arbitrary dimension.

### Why it matters

If equality holds, even detectors with many outcomes cannot beat these four bases at resisting noise chosen to make their measurements compatible. The same threshold bounds the steering robustness achievable with four settings and entanglement dimension at most three [1, §5.3].

### How an answer can be checked

A positive answer needs a proof of parent feasibility at $c$ for every allowed quadruple. It suffices to treat at most nine nonzero outcomes per setting. Hermitian qutrit matrices form a nine-dimensional real vector space, so any ten effects are linearly dependent. In a nontrivial relation $`\sum_a t_aE_{a|x}=0`$ among nonzero effects, the coefficients have both signs. Vary the factors $1+s t_a$ to the two endpoints of their nonnegative interval. This expresses the original POVM as a mixture of two with fewer nonzero effects. Iterate, restore zero labels, and mix the parents using the product of the four mixture weights.

For a negative answer, give exact POVMs and positive semidefinite $X_{a|x}$ with a Hermitian $Y$ such that

```math
Y\succeq\sum_x X_{j_x|x}\quad(j\in J),\qquad
\mathrm{Tr}(Y)<c\sum_{x,a}\mathrm{Tr}(X_{a|x}E_{a|x}).
```

Tracing the marginal inequalities against $X$ and summing would force $`c\sum_{x,a}\mathrm{Tr}(X_{a|x}E_{a|x})\le\sum_j\mathrm{Tr}(YG_j)=\mathrm{Tr}(Y)`$ for any parent at $c$. One can verify all principal minors and the strict scalar inequality. The local checker supports this certificate over $\mathbb Q(\omega,\sqrt5)$. Other rigorous certificates or proofs are welcome. Checking the benchmark alone leaves the universal inequality open.

### Sources

1. S. Designolle, [Most incompatible measurements and sum-of-squares optimisation](https://doi.org/10.1088/1367-2630/ae72ba), *New Journal of Physics* **28**, 064509 (2026), pp. 10–11. [Published PDF](https://iopscience.iop.org/article/10.1088/1367-2630/ae72ba/pdf)
2. S. Designolle, P. Skrzypczyk, F. Fröwis and N. Brunner, [Quantifying Measurement Incompatibility of Mutually Unbiased Bases](https://doi.org/10.1103/PhysRevLett.122.050402), *Physical Review Letters* **122**, 050402 (2019). [Author PDF](https://arxiv.org/pdf/1805.09609v3)
3. S. Designolle and M. Farkas, [$k$-fold unbiased measurements and maximal incompatibility](https://arxiv.org/abs/2609.20728v1), preprint (17 September 2026).
4. D. Ganz, [Sharp universal incompatibility of three four-outcome quantum measurements](https://hexagonmath.org/2612.00398v1), Hexagon preprint (4 December 2026).

### Materials

Local review files `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

OpenAI Codex, web and GitHub search, Crossref, OpenAlex, Poppler and Python 3 standard library.

### AI trajectory

See the redacted work log in `sources.md` and the search record in `duplicate_check.md`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
