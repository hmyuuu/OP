# [New problem] Is the diffraction rank bound sharp for local stability on random supports?

### Field

Optics and photonics — inverse scattering, X-ray diffraction and crystallographic phase retrieval

### Statement

A crystal is modeled by real amplitudes on a periodic grid. The permitted sites are known. A detector records all Fourier intensities from one unmasked diffraction pattern. Up to what support size are nearby amplitudes stably distinguishable?

Fix an integer $d\ge 1$. Consider any sequence of grids $`\Gamma=\mathbb Z_{n_1}\times\cdots\times\mathbb Z_{n_d}`$ of size $`N=\prod_j n_j\to\infty`$, with positive integer side lengths and coordinatewise modular arithmetic. Define

```math
\Gamma[2]=\{v\in\Gamma:2v=0\},\qquad
R=\frac{N+|\Gamma[2]|}{2}.
```

For each grid choose an integer $1\le t\le R$ and draw $T$ uniformly from the $t$-element subsets of $\Gamma$. Let $x\in\mathbb R^T$ be extended by zero outside $T$. The measured intensities are $|\mathcal F x|^2$ for the unitary discrete Fourier transform on $\Gamma$. Equivalently, use the circular autocorrelation and its Jacobian with respect to the allowed amplitudes,

```math
A_v(x)=\sum_{i\in\Gamma}x_i x_{i-v},\qquad
J_T(x)_{v,i}=x_{i-v}+x_{i+v}
\quad(v\in\Gamma,\ i\in T).
```

**Prove or disprove the conjecture of Zhang and Zhang [1, §6.2, p. 15].** For every such sequence of grids and sizes, including $t=R$, the conjectured limit is

```math
\Pr_T\!\left[
  \mathrm{rank}_{\mathbb R} J_T(x)=t
  \ \text{for Lebesgue-almost every }x\in\mathbb R^T
\right]\longrightarrow 1.
```

Only the support is random in this probability. The full-rank condition is equivalent to a locally Lipschitz inverse on the fixed support at the given signal [1, Lemma 2.4]. The local constant may depend on the signal and the grid.

### Best known result

The rows at $v$ and $-v$ agree. There are $R$ inversion orbits and hence at most $R$ distinct rows, so every support larger than $R$ fails [1, equation (6) and Remark 2.5].

Zhang and Zhang [1, 30 November 2026, Theorem 3.2] prove success probability at least $1-KN^{-\varepsilon}$ for all sufficiently large $N$ whenever

```math
(2+2^d)\lceil 1/\varepsilon\rceil\le t\le C N^{1-\varepsilon},
\qquad 0<\varepsilon\le 1,\quad C>0,
```

with $d,\varepsilon,C$ fixed and $K$ depending only on them. The conjecture reaches linear sizes, since $|\Gamma[2]|\le 2^d$. Their numerical tests in §6.2 include the endpoint. Edidin and Suresh [2, Theorem 1.1(ii)] assume a generic sparsifying basis, whereas the sites here are fixed grid coordinates.

### Why it matters

In X-ray crystallography a detector measures intensities and loses the phases [1, §1]. The conjecture asks whether counting independent intensity readings predicts the typical limit for locally stable recovery when the allowed sites are known.

### How an answer can be checked

A proof must control the fraction of bad supports throughout the stated range. A disproof can exhibit a fixed dimension, a sequence of growing grids and admissible sizes, and a positive lower bound on that fraction along a subsequence.

For one support, an integer assignment and a nonzero determinant of a $t\times t$ minor certify generic full rank. The determinant is a polynomial, so one nonzero value suffices [1, Proposition 3.1]. To prove failure on a support, show that every such minor vanishes identically. At $t=R$ there is just one determinant after retaining one row per inversion orbit.

For example, exact expansion on $`\mathbb Z_2\times\mathbb Z_4`$ at $t=R=6$ gives 24 good supports out of 28. The four exceptions show why a finite bad support alone cannot settle the limiting probability. A program can check these finite certificates. The asymptotic argument requires proof review.

### Sources

1. Ruilin Zhang and Hai Zhang, [*Stability of Sparse Crystallographic Phase Retrieval*](https://arxiv.org/pdf/2611.40405v1#page=15), arXiv:2611.40405v1, 30 November 2026. See [pp. 4–7](https://arxiv.org/pdf/2611.40405v1#page=4) for the model and bounds, and §6.2, pp. 14–15 for the conjecture.
2. Dan Edidin and Arun Suresh, [*The generic crystallographic phase retrieval problem*](https://arxiv.org/pdf/2307.06835v3#page=2), arXiv:2307.06835v3, 30 April 2026, Theorem 1.1(ii) and §1.1.1.

### Materials

The local package includes a proof of the finite obstruction, an exact determinant checker, an exhaustive small-grid census and a replay transcript. No public materials link has been created.

### Tools used

OpenAI Codex assisted with literature searches, duplicate checks, source verification, drafting and programming. Poppler rendered the PDFs. The checker uses the Python 3 standard library.

### AI trajectory

AI-assisted draft. No public trajectory link has been created.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
