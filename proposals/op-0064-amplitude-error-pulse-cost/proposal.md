# [New problem] How many pulses does each order of amplitude-error correction cost?

### Field

Quantum control — composite pulses for single-qubit gates with a systematic amplitude error.

### Statement

A pulse of nominal angle $\theta$ and phase $\phi$ over-rotates by an unknown fixed fraction $\epsilon$:

```math
M_\phi(\theta)=\exp\!\left[-\tfrac i2(1+\epsilon)\theta\,\sigma_\phi\right],\qquad \sigma_\phi=X\cos\phi+Y\sin\phi .
```

The target is a $\pi/2$ rotation about $X$. Apply the pulse $`M_0(\pi/2)`$ together with $L$ correcting pulses of nominal angle $2\pi$. The phases $`\phi_1,\dots,\phi_L`$ are free real numbers and do not depend on $\epsilon$. The sequence **corrects to order $n$** if

```math
M_{\phi_1}(2\pi)\cdots M_{\phi_L}(2\pi)\,M_0(\pi/2)=e^{-i\pi X/4}+O(\epsilon^{\,n+1})\qquad(\epsilon\to0).
```

The global phase counts, as in [1]. This forces $L$ to be even. Let $L(n)$ be the smallest possible $L$.

**Find the long-run cost per order, $`\kappa=\lim_{n\to\infty}L(n)/n`$. In particular, is $\kappa<2$?**

If the limit does not exist, prove that, and find the upper and lower limits.

**Equivalent form.** Put $x=\pi\epsilon$ and shift every phase by $\pi$. The condition becomes

```math
e^{ix\sigma_{\phi_1}}e^{ix\sigma_{\phi_2}}\cdots e^{ix\sigma_{\phi_L}}=e^{i\gamma xX}+O(x^{\,n+1}),\qquad \gamma=\tfrac14 .
```

So $L$ full small rotations must imitate a quarter of one, to order $n$.

### Best known result

**Published.** Low, Yoder and Chuang [1] (2014) prove $L(n)>n$. They give sequences with $L=2n$ for $n\le12$ at this angle. They call $2n$ "optimal", but their lower bound matches it only up to a constant factor. In [2] (2016) they prove that $2n+1$ is optimal in the special case of a NOT gate made from $\pi$ pulses. That is $\gamma=1$ in the form above. For $\gamma=\frac14$ I found no such proof.

**Derived for this proposal** (short proofs in `sources.md`):

```math
\tfrac32\,n\le L(n)\le2n\quad\text{for every }n,\qquad\text{so any limit satisfies}\quad \tfrac32\le\kappa\le2 .
```

**$2n$ is not optimal.** Twelve pulses reach order 7, where the published length is 14. The exact values are:

| $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $L(n)$ | 2 | 4 | 6 | 8 | 10 | 12 | **12** | **14** | **16** | **18** | **20** | **22** | **24** | **24** |
| $2n$ | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 |

An exact certificate also shows that 72 pulses reach order 42, so $L(42)\le72$ instead of 84.

**Numerical trend (not a proof).** Write $L=2m$. The smallest $m$ that reaches order $m+j$ is

| $j$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| $m$ | 6 | 12 | 18 | 24 | 30 | 36 | 43 | 49 | 55 | 62 |

The steps are close to 6.2. If this continues, $\kappa\approx1.72$. That is strictly inside the interval $[\frac32,2]$. I know no formula for this number.

**Why this is not a finite problem.** For each fixed pair $(L,n)$ the question is a convex feasibility problem. A computer can settle it. The open part is the limit.

### Why it matters

Composite pulses are a standard defence against miscalibrated drive strength. Random errors grow with the number of pulses, so [1] looks for the shortest sequences. It asks: "With what minimum $L$ is this possible"? A 2021 journal paper [3] still uses $2n+1$ pulses for order $n$ in general rotation gates. The table shows that shorter sequences exist from order 7. The value of $\kappa$ would give the true price of each extra order.

### How an answer can be checked

**Exact reformulation.** Let $y=\sin^2x$ and $L=2m$. A sequence exists if and only if there are real polynomials $P$ (degree $\le m$) and $q$ (degree $\le m-1$) with

```math
P(y)=\cos\gamma x+O(x^{n+1}),\qquad \sin x\cos x\;q(y)=\sin\gamma x+O(x^{n+1}),
```

```math
R(y)=1-P^2-y(1-y)q^2=O(y^{\,n+1}),\qquad R\ge0\ \text{ on }[0,1].
```

The order conditions are together linear in the coefficients. The last condition is convex.

**Full answer.** A proof that gives $\kappa$, either in closed form or as a number defined by an explicit equation. It needs two parts: a family of sequences for all large $n$, and a matching lower bound.

**Partial results.** These help, but do not find $\kappa$:

- a proof that $\limsup L(n)/n<2$, which settles the yes-or-no part;
- a proof that $\liminf L(n)/n>\frac32$;
- a certified pair with $L/n<\frac{12}7$. I found none for $n\le72$.

**Program.** `python3 -I verify_proposal.py --candidate FILE` checks any rational pair $(P,q)$ exactly. A finite list of pairs does not prove a limit, so the asymptotic proof needs expert review or a formal proof.

The default run uses only the Python standard library and rational arithmetic. It proves the table: each short sequence by a positivity test, each exclusion by a dual certificate. It also checks explicit phases for the 12-pulse sequence and the finite cases of both bounds. Nine negative controls are rejected. It does not decide the question.

### Sources

1. G. H. Low, T. J. Yoder and I. L. Chuang, [Optimal arbitrarily accurate composite pulse sequences](https://doi.org/10.1103/PhysRevA.89.022341), *Physical Review A* **89**, 022341 (2014). Read as [arXiv:1307.2211v2](https://arxiv.org/abs/1307.2211), Sections III, IV, VI and VII.
2. G. H. Low, T. J. Yoder and I. L. Chuang, [Methodology of Resonant Equiangular Composite Quantum Gates](https://doi.org/10.1103/PhysRevX.6.041067), *Physical Review X* **6**, 041067 (2016). Read as [arXiv:1603.03996v3](https://arxiv.org/abs/1603.03996), Section IV B.
3. H. L. Gevorgyan and N. V. Vitanov, [Ultrahigh-fidelity composite rotational quantum gates](https://doi.org/10.1103/PhysRevA.104.012609), *Physical Review A* **104**, 012609 (2021). Read in part as [arXiv:2012.14692](https://arxiv.org/abs/2012.14692).

Source [1] asks for the minimum $L$ and leaves a gap between $n$ and $2n$. No source states the limit question in this form. I found no solution in the literature (searched 28 December 2026).

### Materials

`proposal.md`, `sources.md` (proofs), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. SciPy/HiGHS and python-flint for the search. The verifier needs only the Python 3 standard library.

### AI trajectory

Link to the redacted session trace is to be added when the issue is posted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
