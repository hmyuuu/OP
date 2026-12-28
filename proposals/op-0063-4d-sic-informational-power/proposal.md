# [New problem] Is 0.567 bits the most information a four-dimensional SIC measurement can reveal?

### Field

Quantum measurement — informational power of symmetric informationally complete (SIC) measurements.

### Statement

Let $x=\sqrt{2+\sqrt5}$ and $`\mathcal N=5+\sqrt5`$. Take these 16 vectors in $\mathbb C^4$:

```math
\begin{array}{llll}
(x,1,1,1) & (x,1,-1,-1) & (x,-1,1,-1) & (x,-1,-1,1)\\
(i,x,1,-i) & (i,x,-1,i) & (-i,x,1,i) & (-i,x,-1,-i)\\
(i,i,x,-1) & (i,-i,x,1) & (-i,i,x,1) & (-i,-i,x,-1)\\
(i,1,-i,x) & (i,-1,i,x) & (-i,1,i,x) & (-i,-1,-i,x)
\end{array}
```

Call them $`v_1,\dots,v_{16}`$. The normalized states $`v_k/\sqrt{\mathcal N}`$ have pairwise overlaps $\frac15$. They form a SIC measurement with outcome probabilities

```math
p_k(\psi)=\frac{|\langle v_k|\psi\rangle|^2}{4\thinspace\mathcal N},\qquad \sum_{k=1}^{16}p_k(\psi)=1 .
```

Let $`H(\psi)=-\sum_kp_k(\psi)\ln p_k(\psi)`$ be the Shannon entropy of the outcomes.

**Does every unit vector $\psi\in\mathbb C^4$ satisfy**

```math
H(\psi)\ \ge\ 2.3795273174\ \text{nats}\thinspace ?
```

Prove it, or give a state with smaller entropy.

**Meaning.** The *informational power* $W$ of a measurement is the largest mutual information between an input ensemble and the outcomes. The maximum is over all ensembles. For this SIC,

```math
W=\ln16-\min_\psi H(\psi).
```

This holds because a $`\mathbb Z_4\times\mathbb Z_4`$ symmetry acts transitively on the 16 outcomes. The orbit of a minimizing state has average $I/4$, so all outcomes are then equally likely.

The number $2.3795273174$ is the best known entropy, rounded down in the tenth decimal. A "yes" fixes $W=0.39306140\ldots$ nats $=0.56706\ldots$ bits, to within $10^{-10}$ nats. A "no" shows that the SIC reveals more.

### Best known result

```math
0.3930614048\ \le\ W\ <\ \ln\tfrac85=0.4700036\ldots\ \text{nats}.
```

**Lower bound.** Take the real vector

```math
\psi_*\propto(60207792,\ 39006652,\ -65044214,\ 24955025).
```

Its entropy is $`2.37952731743\ldots`$ nats. The verifier certifies this with rational interval arithmetic.

**Agreement with the literature.** Dall'Arno, Buscemi and Ozawa [1] (2014) searched numerically over input states for the 16 $`\mathbb Z_4\times\mathbb Z_4`$ covariant SICs in dimension 4. They used more than 1000 starting states. For each SIC they found a minimum of about 3.433 bits. The state $`\psi_*`$ has 3.43293 bits. They give no proof that this is the global minimum.

**Upper bound.** For every SIC in dimension $d$ and every pure state, $`\sum_kp_k^2=\frac{2}{d(d+1)}`$. This gives $H\ge\ln\frac{d(d+1)}2$ and $W\le\ln\frac{2d}{d+1}$ [1,2]. Equality needs $\frac{d(d-1)}2$ outcomes of probability zero.

**Strict inequality here (elementary, checked exactly for this proposal).** Equality in $d=4$ would need six zero outcomes. But any four of the 16 vectors are linearly independent. So at most three outcomes can have probability zero, and $W<\ln\frac85$.

**Solved dimensions.** The bound $\ln\frac{d(d+1)}2$ is reached in dimension 2, by the covariant SICs in dimension 3 [1,3], and by the Hoggar SIC in dimension 8 [2]. In dimension 4 it is not reached, so a new argument is needed.

**New numerical evidence (not a proof).** I ran 54,206 local minimizations from random complex starts. They ended at four entropy values:

| Local minimum (nats) | Share of runs |
| --- | --- |
| 2.3795273 | 90.6 % |
| 2.4018566 | 3.5 % |
| 2.4020655 | 3.9 % |
| 2.4142098 | 2.0 % |

At the lowest value I found 48 distinct states. They match one orbit of the 96 unitary and antiunitary symmetries of the SIC. Each is fixed by an antiunitary symmetry. The Hessian at $`\psi_*`$ is positive in all six directions.

### Why it matters

SIC measurements are a standard tool for state tomography. The informational power says how much classical information one use of the measurement can extract. It also fixes the best input ensemble for that task.

The published upper bound is exact in dimensions 2, 3 and 8. Dimension 4 is the first case where it fails, and no exact value is known. Reference [1] says that for $d\ge4$ "it is not clear whether the upper bounds in Theorem 2 are tight or not". Szymusiak [3] also reports numerical results for dimensions four to six that break the pattern of dimension 3. The paper adds that "it is still possible that the global maximizers of the relative entropy of WH SIC-POVMs possess some special algebraic properties". The maximizers of relative entropy are the minimizers of $H$.

An answer would show whether those numerical optima are global. The proof method could also apply to other measurements whose entropy bound is not reached.

### How an answer can be checked

**A counterexample.** Submit four Gaussian rationals. The command

`python3 -I verify_proposal.py --candidate FILE`

encloses $H$ with rational arithmetic and decides whether $H<2.3795273174$. A strict improvement can always be rounded to rational data, because $H$ is continuous.

**A proof of "yes".** Suitable forms are:

- an analytic proof;
- a rigorous branch-and-bound over the six real parameters of a pure state, with outward rounding and published code;
- a polynomial lower bound for $-p\ln p$ together with an exact sum-of-squares or dual certificate.

The best known entropy exceeds the threshold by only about $3.1\times10^{-11}$ nats. A branch-and-bound therefore needs a local convexity argument near the 48 known states.

**Partial results.** These help but do not settle the question:

- a proof for real vectors $\psi$ only;
- an explicit upper bound on $W$ below $\ln\frac85$;
- a proof that every minimizer is fixed by an antiunitary symmetry.

The default run of `verify_proposal.py` uses only the Python standard library. It checks the SIC, its symmetry and the independence of every four vectors in exact arithmetic. It certifies the entropy of $`\psi_*`$. It checks states that attain the bound in dimensions 2 and 3. As negative controls, it rejects false SICs, states that do not improve the record, and false claims. It does not decide the question.

### Sources

1. M. Dall'Arno, F. Buscemi and M. Ozawa, [Tight bounds on accessible information and informational power](https://doi.org/10.1088/1751-8113/47/23/235302), *Journal of Physics A: Mathematical and Theoretical* **47**, 235302 (2014). Publisher page opened; full text read as [arXiv:1402.0602v2](https://arxiv.org/abs/1402.0602), Section IV.
2. A. Szymusiak and W. Słomczyński, [Informational power of the Hoggar symmetric informationally complete positive operator-valued measure](https://doi.org/10.1103/PhysRevA.94.012122), *Physical Review A* **94**, 012122 (2016). Read in part as [arXiv:1512.01735v2](https://arxiv.org/abs/1512.01735), Section III.
3. A. Szymusiak, [Maximally informative ensembles for SIC-POVMs in dimension 3](https://doi.org/10.1088/1751-8113/47/44/445301), *Journal of Physics A: Mathematical and Theoretical* **47**, 445301 (2014). Publisher page opened; read in part as [arXiv:1405.0052v2](https://arxiv.org/abs/1405.0052), Section 4.

No source states this exact yes-or-no question. Source [1] reports the numerical minimum and leaves the tightness of its bound open for $d\ge4$. The threshold and the yes-or-no form are mine. I found no solution in the literature (searched 28 December 2026).

### Materials

Prepared locally and not yet published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature search, duplicate screening, problem formulation, numerical searches and the verifier. Python 3 standard library for the verifier. NumPy and SciPy for the numerical searches.

### AI trajectory

To be added by the proposer before posting: a link to the redacted session trace.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
