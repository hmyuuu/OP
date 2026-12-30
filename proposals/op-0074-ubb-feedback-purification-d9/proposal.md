# [New problem] Can unbiased-basis feedback purify a nine-level system 80/3 times faster than measurement alone?

### Field

Quantum measurement and control — rapid purification of a qudit by continuous measurement and feedback.

### Statement

Start with a full-rank $D$-level state $\rho$ with distinct eigenvalues. Measure $J_z$, with equally spaced levels $-(D-1)/2,\ldots,(D-1)/2$, continuously at strength $\gamma>0$ and unit efficiency. In the feedback frame,

```math
d\rho=-\gamma[X,[X,\rho]]\,dt+
\sqrt{2\gamma}\big(X\rho+\rho X-2\langle X\rangle\rho\big)\,dW .
```

Instantaneous, unlimited feedback can choose $X(t)=U(t)J_zU(t)^\dagger$ from the past record. A protocol is **unbiased-basis (UBB)** if the squared overlaps between the measurement basis and a current eigenbasis of $\rho$ all equal $1/D$.

Write $L=1-\operatorname{Tr}\rho^2$. Under measurement alone, the mean impurity decays with exponential rate $\gamma$ [1,6]. Define the **speed-up** by the long-time exponent of the mean,

```math
S(D)=\sup_{\pi\in\mathrm{UBB}}\liminf_{t\to\infty}
\frac{-\log \mathbb E_\pi L(t)}{\gamma t}.
```

The initial state is fixed as $t\to\infty$. The supremum permits rates arbitrarily close to the boundary.

**Is $S(9)=80/3$?** The bounds below give $26.337<S(9)\le80/3$.

**Equivalent finite problem.** Let $H$ be a $9\times9$ complex Hadamard matrix with entries of modulus one and $H^\dagger H=9I$. Assign levels $x_r$ from $-4$ to $4$ to its rows in any order. Columns label state eigenvectors. Define

```math
w_{ij}=|X_{ij}|^2=\frac1{81}\left|\sum_r x_r\overline{H_{ri}}H_{rj}\right|^2
\quad(i\ne j).
```

For an ordering of the columns, let $W(M)$ be the sum of $w_{ij}$ over unordered pairs in the first $M$ columns. Equality holds if and only if there is a finite probability distribution over triples (matrix, level assignment, column order) with

```math
\langle W(M)\rangle\ge\frac{10}{3}(M-1)
\qquad(M=2,3,\ldots,8).
```

The brackets here average over the same mixture for every $M$. Its probabilities specify time fractions for switching between controls.

### Best known result

**Published work.** Combes et al. [1] gave the lower bound $2(D+1)/3$ and a large-$D$ upper estimate $D^2/2$. **Combes and Wiseman [6] already reported attainable $O(D^2)$ scaling in 2011.** Their quantum Fourier transform (QFT) protocol permutes state eigenvalues before applying the transform. [Section IV C, Fig. 14 and Eqs. (45)–(50)](https://arxiv.org/pdf/1105.0961#page=13) give analytical bounds and numerical evidence. The purely quadratic fit is $0.19D^2$, close to the QFT upper estimate $2D^2/\pi^2$ at large $D$. A [determinant bound](https://arxiv.org/pdf/2607.07434#page=4) in the 2026 preprint [5, Eqs. (5), (15)] gives $S(9)\le30$ at unit efficiency in the present normalization.

**Why Sec. VI reports 32.** In [6, Sec. IV C 2] the binary state $\rho_2$ has just two nonzero eigenvalues. [Section VI, p. 17](https://arxiv.org/pdf/1105.0961#page=17) explicitly assumes that its predictive accuracy for the QFT carries over to other bases. The authors then conduct a nonexhaustive numerical search for the largest $|X_{ij}|^2$ for $2\le D\le10$. The odd-$D$ trend reported alongside [Fig. 19](https://arxiv.org/pdf/1105.0961#page=18) is $(D-1)^2/2$, giving $32$ at $D=9$. To see what the search measures, use [6, Eq. (29)] to write

```math
-\frac{1}{\gamma}\frac{d\log L}{dt}
=8\,\frac{\sum_{i<j}w_{ij}\lambda_i\lambda_j}
         {\sum_{i<j}\lambda_i\lambda_j}
\le8\max_{i<j}w_{ij}.
```

A binary state on the maximizing pair realizes the instantaneous bound. The reported $32$ corresponds to a single weight of $4$ in this conversion. Inferring a full-rank asymptotic rate from it would require controlling the discarded eigenvalues throughout the evolution.

**Full-rank upper bound derived here.** Put $A=(D^2-1)/24$. Since $X_{ii}=0$ and $(X^2)_{ii}=2A$ by unbiasedness, every row of $w$ sums to $2A$. The total edge weight is $DA$, so omitting any one column leaves $(D-2)A$.

Let $e_m$ be the sum of products of eigenvalues over all $m$-element index sets, and $W(I)$ the weight inside an index set $I$. The measurement equation gives

```math
\frac{de_m}{dt}=-8\gamma\sum_{|I|=m}W(I)\prod_{i\in I}\lambda_i .
```

Indeed, expand $e_m$ as a sum of principal minors in the current eigenbasis. The diagonal noise vanishes. In each minor, the diagonal drift and the Itô product of off-diagonal entries for an internal pair give $2\gamma w_{ij}[(\lambda_i-\lambda_j)^2-(\lambda_i+\lambda_j)^2]$ times the remaining factors. For a pair with just one index inside the minor, exchanging the two indices gives a second minor with the opposite drift contribution. This calculation also holds at ties.

Consequently $e_{D-1}(t)=e_{D-1}(0)e^{-8\gamma(D-2)At}$. Since $\operatorname{Tr}\rho^2\le\lambda_{\max}$, every eigenvalue except the largest is at most $1-\lambda_{\max}\le L$, so $e_{D-1}\le D L^{D-2}$. For $D\ge3$ this gives the pathwise bound

```math
L(t)\ge\left(\frac{e_{D-1}(0)}D\right)^{1/(D-2)}
e^{-\gamma(D^2-1)t/3}.
```

At $D=9$, **every full-rank start** has $\mathbb E L(t)\ge(e_8(0)/9)^{1/7}e^{-80\gamma t/3}$. The positive prefactor rules out $32$ even for arbitrarily small initial tails. Setting seven eigenvalues to zero first gives $e_8(0)=0$ and loses this constraint.

**Other results derived here.** For general $D$, `sources.md` proves $S(D)=8\max_{\mu}\min_{2\le M\le D}\frac{\mathbb E_{\mu}[W(M)]}{M-1}$, where $\mu$ ranges over mixtures. For the lower bound, keep the Fourier columns in natural order and change the **row assignment of measurement levels**. List indices $0,\ldots,D-1$ with evens increasing and then odds decreasing, and subtract $(D-1)/2$. Every prefix of consecutive columns contains $M-1$ neighboring edges of weight $c_1=|D^{-1}\sum_r x_r e^{2\pi i r/D}|^2$. Thus $S(D)\ge8c_1$. The rescaled levels converge to a triangle wave with first Fourier coefficient $-2/\pi^2$, giving

```math
\liminf_{D\to\infty}\frac{S(D)}{(D^2-1)/3}\ge\frac{96}{\pi^4}\approx0.98553.
```

The contribution is the full-rank ceiling, the finite test for equality and a proved lower bound within about 1.45% of that ceiling asymptotically. Whether the ceiling is sharp depends on the dimension.

| $D$ | 3 | 4 | 5 | 6 | 7 | **9** |
|---|---|---|---|---|---|---|
| Ceiling $(D^2-1)/3$ | $8/3$ | $5$ | $8$ | $35/3$ | $16$ | **$80/3$** |
| $S(D)$ | $8/3$ | $5$ | $\approx7.93548$ | $35/3$ | $16$ | **$26.337<S(9)\le80/3$** |
| Equality? | yes | yes | no | yes | yes | **open** |

The exact value $S(5)=4+44\sqrt5/25$ uses Haagerup's order-five classification as reported in [3].

**Numerical evidence.** The original searches reached the ceiling to floating-point accuracy at $D=8,10$. At $D=9$ the best candidate in five seeded searches gave about $26.4165$. In 12,145 optimization runs, the largest sum found for two disjoint sets of four columns was approximately $19.828835$, short of the required $20$ (see the check for a negative answer). These observations suggest a strict gap at nine levels and provide no proof of one.

### Why it matters

For state preparation, the useful rate is how fast the total impurity falls. A controller can suppress one error quickly while slower errors remain. This problem asks whether unbiased measurements can suppress all of them fast enough to reach the full-rank ceiling. It ties that physical question to the geometry of complex Hadamard matrices of order nine.

### How an answer can be checked

**Yes.** Give a finite mixture satisfying the seven inequalities. The command `python3 -I -B verify_proposal.py --candidate FILE` checks rational probabilities and entries in a common cyclotomic field using exact arithmetic. See `sources.md` for the JSON format. Other exact certificates can be reviewed separately.

**No.** Any rigorous upper bound strictly below $80/3$ for all allowed protocols settles the problem. One sufficient route is to show that for every matrix and level order and every pair of disjoint four-column sets $Q,Q'$,

```math
W(Q)+W(Q')<20 .
```

Indeed, $W(5)=10/3+W(\text{last four})$. The constraints at $M=4,5$ require mean weights at least $10$ on the first and last four columns separately, forcing some triple to have sum at least $20$. An obstruction restricted to the four-parameter Fourier family in [3] would be a partial result.

**Verifier scope.** The default run checks a weak-measurement step, small-dimensional certificates, the nine-level Fourier lower bound and the distinction between binary and full-rank rates, including the $e_8$ drift. It also rejects 11 negative controls. The program does not decide $S(9)$.

### Sources

1. J. Combes, H. M. Wiseman, K. Jacobs and A. J. O'Connor, [Rapid purification of quantum systems by measuring in a feedback-controlled unbiased basis](https://doi.org/10.1103/PhysRevA.82.022307), *Physical Review A* **82**, 022307 (2010). [arXiv:1005.4230v2](https://arxiv.org/abs/1005.4230).
2. A. Shabani and K. Jacobs, [Locally Optimal Control of Quantum Systems with Strong Feedback](https://doi.org/10.1103/PhysRevLett.101.230403), *Physical Review Letters* **101**, 230403 (2008). [arXiv:0803.2705v2](https://arxiv.org/abs/0803.2705).
3. W. Tadej and K. Życzkowski, [A Concise Guide to Complex Hadamard Matrices](https://doi.org/10.1007/s11080-006-8220-2), *Open Systems & Information Dynamics* **13**, 133–177 (2006). [arXiv:quant-ph/0512154v2](https://arxiv.org/abs/quant-ph/0512154).
4. J. Combes and K. Jacobs, [Rapid State Reduction of Quantum Systems Using Feedback Control](https://doi.org/10.1103/PhysRevLett.96.010504), *Physical Review Letters* **96**, 010504 (2006). [arXiv:quant-ph/0508007](https://arxiv.org/abs/quant-ph/0508007).
5. J. Liu, Z. Wang, F. Li and D. Ma, [Efficiency-Induced Freezing in Quantum-State Purification](https://arxiv.org/abs/2607.07434), arXiv:2607.07434v2 (July 2026).
6. J. Combes and H. M. Wiseman, [Maximum Information Gain in Weak or Continuous Measurements of Qudits: Complementarity Is Not Enough](https://doi.org/10.1103/PhysRevX.1.011012), *Physical Review X* **1**, 011012 (2011). [arXiv:1105.0961v2](https://arxiv.org/abs/1105.0961v2), especially [Sec. IV C](https://arxiv.org/pdf/1105.0961#page=13) and [Sec. VI](https://arxiv.org/pdf/1105.0961#page=16).

Sources [1,4,6] concern UBB purification. Source [2] considers more general strong feedback near purity, [3] gives the Hadamard background and [5] studies detection loss and full-rank bounds. I found no resolution of the nine-level equality in the literature checked through 30 December 2026.

### Materials

- [Proofs, literature audit and candidate format](sources.md)
- [Duplicate screening and scope of this revision](duplicate_check.md)
- [Verifier](verify_proposal.py) and [recorded output](verification_output.txt)
- The [original submission archive](https://github.com/hmyuuu/OP/tree/352dc49679cda0024b26ab44c9173ff61df60ec9/proposals/op-0074-ubb-feedback-purification-d9) records the exploratory work.

### Tools used

Claude Code (`claude-opus-5-6`) assisted with the original literature review, duplicate screening, derivations, numerical searches and verifier. The original searches used single-threaded C, NumPy and SciPy. Codex checked the papers, revised the proofs and extended the verifier, which uses only the Python 3 standard library.

### AI trajectory

The [redacted trace of the original preparation](https://github.com/hmyuuu/OP/blob/352dc49679cda0024b26ab44c9173ff61df60ec9/proposals/op-0074-ubb-feedback-purification-d9/trace.jsonl) covers approximately 32 minutes of Claude Code work with high reasoning. The orchestration harness performed independent replay and submission packaging. The subsequent Codex revision reviewed [6] directly, distinguished the binary estimate from the full-rank rate, added the principal-minor proof and reran the checks.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
