# Sources and mathematical checks

Checked on 28 December 2026 (Taipei). The proposal asks for a uniform threshold for the same-parity comparison. The paper states the comparison as a conjecture. This draft specifies the quantifiers and asks for the least cutoff.

## 1. Published source of the question

Satoya Imai, Augusto Smerzi and Luca Pezzè, “Metrological usefulness of entanglement and nonlinear Hamiltonians,” *Physical Review A* **111**(2), L020402, published 10 February 2025 by the American Physical Society. [Published DOI 10.1103/PhysRevA.111.L020402](https://doi.org/10.1103/PhysRevA.111.L020402) · [APS record](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.111.L020402) · [Crossref record](https://api.crossref.org/works/10.1103/PhysRevA.111.L020402) · [Author record](https://arxiv.org/abs/2405.15703).

Crossref identifies a journal article with these authors, title, volume, issue, article number and publication date. The registered APS target and the author record give the same journal DOI. The preprint first appeared on 24 May 2024. Version 2 is dated 9 March 2025. Page numbers and quoted words below refer to the [opened 16-page author PDF](https://arxiv.org/pdf/2405.15703v2), which includes the supplementary material. The publisher PDF required access.

| PDF location | Evidence for the proposed problem |
|---|---|
| [p. 1, Eqs. (1)–(3)](https://arxiv.org/pdf/2405.15703v2#page=1) | The ratio is the unrestricted maximum QFI divided by its fully separable maximum. |
| [p. 2, Eq. (4) and Observation 1](https://arxiv.org/pdf/2405.15703v2#page=2) | The exact quadratic bound in Eq. (5) is $`N(N-1)^3/[2(2N-3)]`$ for $N\ge3$. Part (b) reports numerical evidence up to $N=8$ and $k=5$ for a symmetric maximizer at higher powers. |
| [p. 3, after Eq. (14) and Eq. (15)](https://arxiv.org/pdf/2405.15703v2#page=3) | The authors distinguish stationarity from global optimality and report cubic Hessian checks through $N=15$. Eq. (15) gives the squared spectral width in each parity case. |
| [p. 4, Observation 3 and following paragraph](https://arxiv.org/pdf/2405.15703v2#page=4) | The reported linear and cubic ordering switches between six and seven. The authors write “another hierarchical order $`s_k > s_{k+2}`$ exists for a large $N$” and “We leave this as a conjecture for further research.” Math typography normalized. |
| [p. 8, Appendix C, Eqs. (C1a)–(C1e) and Fig. 3](https://arxiv.org/pdf/2405.15703v2#page=8) | The plot covers $3\le N\le9$ and $1\le k\le9$. The final paragraph repeats the conjecture. |

**Scope.** The authors do not specify a uniform cutoff of seven. The draft tests that value because the first odd step changes direction there. If a counterexample occurs above six, the threshold question still makes sense. Failure at unbounded sizes would rule out any universal cutoff. The draft uses the spectral width directly, so no choice of a particular degenerate eigenstate or symmetry assumption enters the unrestricted optimum.

## 2. Published asymptotic benchmark

Sergio Boixo, Animesh Datta, Steven T. Flammia, Anil Shaji, Emilio Bagan and Carlton M. Caves, “Quantum-limited metrology with product states,” *Physical Review A* **77**(1), 012317, published 15 January 2008 by the American Physical Society. [Published DOI 10.1103/PhysRevA.77.012317](https://doi.org/10.1103/PhysRevA.77.012317) · [APS record](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.77.012317) · [Crossref record](https://api.crossref.org/works/10.1103/PhysRevA.77.012317) · [Author record](https://arxiv.org/abs/0710.0285).

The [opened author PDF, Sec. III, pp. 4–5](https://arxiv.org/pdf/0710.0285v2#page=4) organizes the expansion in Eq. (3.2) by distinct indices. The authors call these “the leading- and subleading-order terms in an expansion”. Eq. (3.7) retains a remainder of order $N^{2k-2}$. For local eigenvalues $\pm1/2$, [p. 6, Eqs. (3.18)–(3.19)](https://arxiv.org/pdf/0710.0285v2#page=6) give the leading optimal product variance $A_k N^{2k-1}/4^k$, with $A_k=k(1-1/k)^{k-1}$ for $k\ge2$. The publisher and Crossref supply the 2008 publication year. The arXiv journal-reference line has 2007.

Multiplying that variance by four and dividing into the unrestricted QFI gives, for fixed $k$,

```math
s_k(N)\sim
\begin{cases}
N/A_k & k\text{ odd},\\
N/(4A_k)&k\text{ even}.
\end{cases}
```

Here $A_1=1$ and $s_1=N$ exactly. For $k\ge2$, $`A_{k+1}/A_k=(k^2/(k^2-1))^{k-1}>1`$, and $`A_3=4/3>A_1`$. Each fixed pair is therefore eventually ordered. This leaves the dependence of the onset on $k$ uncontrolled. A proof with one cutoff for every $k$ has to address that gap.

## 3. Why the finite checker covers every separable input

This is a derivation for the accompanying program. The two papers above supply the physical model and prior benchmarks.

### Reduction to one continuous variable

Use $g(j)=(2j-N)^k$. Rescaling the generator leaves the gain invariant. The spectral width of $g$ is $D=2N^k$ for odd $k$ and $D=N^k-(N\bmod 2)^k$ for even $k$. For $N\ge2$ it is positive. A superposition of the two extremes attains $D^2$ in QFI. QFI convexity reduces the separable maximum to pure products, on which the normalized QFI is $4\mathrm{Var}(g(X))/D^2$ with $X$ the number of independent $+1$ outcomes.

**Lemma.** For any real function $g$ on $`\{0,\ldots,N\}`$, a maximum of $\mathrm{Var}(g(X))$ over independent Bernoulli probabilities exists with all *strictly interior* probabilities equal. Entries equal to zero and one are allowed.

**Proof.** Compactness gives a maximizer. Pick one with as few strictly interior entries as possible. Suppose two interior entries $x,y$ differ. Freeze all other entries. In coordinates $u=x+y$, $v=xy$, the probabilities of zero, one and two successes of this pair are $1-u+v,u-2v,v$. Thus both $`\mu=\mathbb E[g(X)]`$ and $`q=\mathbb E[g(X)^2]`$ are affine functions of $(u,v)$.

The feasible region is $0\le u\le2$, $\max(0,u-1)\le v\le u^2/4$, obtained by requiring the two roots of $z^2-uz+v=0$ to lie in $[0,1]$. The chosen pair gives an interior point. Take any nonzero direction $(b,c)$ preserving $\mu$ and choose its sign so that $c\le ub/2$. Both signs are locally feasible. Since $q-\mu^2$ is maximal and affine on this line, its slope vanishes there.

Along the positive ray the distance in the vertical coordinate to the upper boundary stays strictly positive, because

```math
\frac{(u+tb)^2}{4}-(v+tc)
=\frac{u^2}{4}-v+t(ub/2-c)+t^2b^2/4>0
\qquad(t\ge0).
```

The compact region ends on $v=0$ or $v=u-1$ along this ray. At least one root is now zero or one, with unchanged variance. This contradicts minimality. The lemma follows.

Hence one may check every $X=a+\mathrm{Binomial}(m,p)$ with integers $a,m\ge0$, $a+m\le N$ and $p\in[0,1]$. The other $N-a-m$ probabilities are zero. This includes $m=0$ and does not require that $m=N$ be optimal.

### Strict upper bounds and witnesses

For an independent copy $X'$ use $`4\mathrm{Var}(g(X))=2\mathbb E[(g(X)-g(X'))^2]`$. The degree- $2m$ Bernstein coefficients of the normalized QFI on a branch $(a,m)$ are

```math
b_t=\frac{2}{D^2\binom{2m}{t}}
\sum_{\substack{i+j=t\\0\le i,j\le m}}
\binom mi\binom mj\bigl(g(a+i)-g(a+j)\bigr)^2.
```

The basis polynomials $\binom{2m}t p^t(1-p)^{2m-t}$ are nonnegative and sum to one. For the upper order $k+2$ the program uses direct moments at one rational product input to get a feasible value $L\le R_{k+2}(N)$. Its search only selects a witness. For order $k$, on every branch the program certifies strict positivity of the polynomial with coefficients $L-b_t$. It bisects intervals by de Casteljau averaging until all coefficients on every piece are positive. Clearing a common denominator and scaling each half by $2^{2m}$ preserves signs. A nonpositive endpoint or an unresolved depth limit stops certification. Thus $`R_k(N)<L\le R_{k+2}(N)`$.

The program also compares explicit sign sums, direct moments and Bernstein evaluations, and checks the linear optimum and a quadratic saturation case. At $N=6$ the full cubic upper bound is strictly below $1/6=R_1(6)$, so an attempted cutoff of six fails. At $N=7$ the cubic trial $p=7/8$ gives $`354979/2458624>1/7`$. The standard run exits successfully after confirming this reversal and the finite grid. Running `python3 -I -B -S verify_proposal.py --negative-control` separately prints the rejected six-qubit claim and exits with code 1. The transcript is for the standard run.
