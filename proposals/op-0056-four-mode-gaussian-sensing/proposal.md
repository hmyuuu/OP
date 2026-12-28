# [New problem] Can four modes beat the two-mode ceiling on joint Gaussian sensing?

### Field

Quantum Estimation and Quantum Metrology

### Statement

Four independent optical modes carry one unknown parameter. The parameter changes only the noise width of each mode. A Gaussian measurement may read the modes one by one, or read them jointly. The question is how much a joint reading can gain.

**Model.** Order the quadratures as $(q_1,\dots,q_4,p_1,\dots,p_4)$ and set the vacuum variance to one. Mode $i$ has width $\nu_i\ge1$ and real response $\mu_i$, the derivative of $\nu_i$ with respect to the parameter. At least one response is nonzero. Define

```math
V=\mathrm{diag}(\nu_1,\dots,\nu_4,\nu_1,\dots,\nu_4),\qquad
D=\mathrm{diag}(\mu_1,\dots,\mu_4,\mu_1,\dots,\mu_4),\qquad
\Omega=\begin{pmatrix}0&I_4\\-I_4&0\end{pmatrix}.
```

**Joint measurement.** A Gaussian measurement is a real symmetric $8\times8$ matrix $M$ with $M+i\Omega\succeq0$. Its outcome has covariance proportional to $V+M$. Its classical Fisher information is

```math
F(M)=\frac12\,\mathrm{Tr}\left[\left((V+M)^{-1}D\right)^2\right].
```

**Separate measurement.** The best mode-by-mode Gaussian measurement gives

```math
F_{\mathrm{sep}}=\sum_{i=1}^{4}\frac{\mu_i^2}{\Gamma(\nu_i)},\qquad
\Gamma(\nu)=\min\left\lbrace 2\nu^2,\,(\nu+1)^2\right\rbrace .
```

The first entry of $\Gamma$ is homodyne detection. The second entry is heterodyne detection.

**Question.** Prove or disprove that, for all widths $\nu_i\ge1$, all responses $\mu_i$ and all allowed $M$,

```math
F(M)\le(4-2\sqrt2)\,F_{\mathrm{sep}} .
```

The constant is $4-2\sqrt2=1.17157\ldots$, a gain of $(\sqrt2-1)^2=17.157\ldots$ percent. The matrix $M$ may contain arbitrary squeezing and correlations. Setting some $\mu_i=0$ includes every case with fewer modes.

### Best known result

**Origin.** Cenni, Lami, Acín and Mehboudi [1] (*Quantum*, 2022) asked whether joint Gaussian measurements help thermometry of independent thermal modes. They conjectured that they do not (Eq. (47)) and proved this for identical modes. Navarro, Morelli, Sanz and Mehboudi [2] (*Quantum Science and Technology*, 2026) proved additivity for identical copies when only the covariance changes.

**The equality fails for unequal modes.** Liu, Wang and Ma [3] (preprint, 2 October 2026) found that Bell homodyne detection beats separate readout for two unequal widths. Bell homodyne records $q_1-q_2$ and $p_1+p_2$. Its value is

```math
F_{\mathrm{Bell}}=\left(\frac{\mu_1+\mu_2}{\nu_1+\nu_2}\right)^2\le(4-2\sqrt2)\,F_{\mathrm{sep}} .
```

**The constant cannot be lowered.** Take $\nu=(1,1+\sqrt2)$ and $\mu=(1,3+2\sqrt2)$. Then $F_{\mathrm{Bell}}=4$ and $F_{\mathrm{sep}}=2+\sqrt2$, so the ratio is exactly $4-2\sqrt2$. Finite squeezing approaches this value from below. Two silent modes, or a second copy of the pair, give the same ratio with four modes.

**What is proved about the upper bound.** Reference [3] proves the ceiling for passive networks followed by homodyne detection, in these cases:

- two modes, also with one vacuum ancilla;
- three modes, with any vacuum ancillas counted among the three.

**What is open.** For $N'\ge4$ modes, ancillas included, [3, Sec. S6] states that the bound “rests on one algebraic lemma”. The lemma has numerical support only. General squeezed measurements are also covered there only by numerical search, apart from specific two-mode thermal cases. I found no proof and no counterexample for four modes.

My own floating-point search over widths, responses and pure squeezed $M$ used 320 local optimizations at four modes. The largest ratio was $1.171525$, just below the ceiling. This is evidence, not a bound.

### Why it matters

A thermal field or a sensor array has many modes, and homodyne detection is the standard hardware. For unrestricted measurements, joint readout gives no gain here, because quantum Fisher information is additive over independent modes. The gain exists only because the detector is Gaussian [1, 3]. The answer decides whether pairs of modes already give the best worst-case gain, or whether a genuinely four-mode detector can do better.

### How an answer can be checked

**Disproof.** Submit exact $\nu$, $\mu$ and $M$. A program checks three things: $\nu_i\ge1$, $M+i\Omega\succeq0$, and $F(M)>(4-2\sqrt2)F_{\mathrm{sep}}$. The supplied script does this exactly for entries in $\mathbb{Q}(\sqrt2)$, with `--candidate FILE.json`. A strict violation can be rounded to rational entries.

**Proof.** The responses can be eliminated. Let $W=(V+M)^{-1}$ and let $W_{ij}$ be its $2\times2$ block for modes $i$ and $j$. Define

```math
K_{ij}=\frac12\,\lVert W_{ij}\rVert_{\mathrm F}^2 .
```

Then $F(M)=\mu^{\mathsf T}K\mu$. The claim is equivalent to one $4\times4$ matrix inequality for all allowed $\nu$ and $M$:

```math
K\preceq(4-2\sqrt2)\;\mathrm{diag}\left(\frac1{\Gamma(\nu_1)},\dots,\frac1{\Gamma(\nu_4)}\right).
```

It is enough to treat pure $M$, since adding noise to $M$ cannot raise $F$. This is a finite semialgebraic problem. A sum-of-squares certificate or a covering in interval arithmetic can be replayed by a program. An analytical proof needs expert review.

**Partial results.** A proof limited to passive networks with homodyne detection at four modes would settle the smallest case left open in [3]. It should be labelled as partial.

The script verifies the benchmark, finite squeezed approximations, the published two-mode witness, and small random cases with two, three and four modes. It includes failing negative controls. It does not prove the ceiling.

### Sources

1. Marina F. B. Cenni, Ludovico Lami, Antonio Acín and Mohammad Mehboudi, “Thermometry of Gaussian quantum systems using Gaussian measurements”, *Quantum* **6**, 743 (23 June 2022), https://doi.org/10.22331/q-2022-06-23-743. Peer-reviewed. Sec. 3.2, Eq. (47): the question and conjecture on joint Gaussian measurements. Preprint: https://arxiv.org/abs/2110.02098.
2. Javier Navarro, Simon Morelli, Mikel Sanz and Mohammad Mehboudi, “On super additivity of Fisher information in fully Gaussian metrology”, *Quantum Science and Technology* **11**, 0450f4 (2026), https://doi.org/10.1088/2058-9565/aec629. Peer-reviewed. Preprint: https://arxiv.org/abs/2512.20534.
3. Jiaxin Liu, Zuoxian Wang and Danyue Ma, “Gaussian Fisher Information Is Superadditive”, https://arxiv.org/abs/2610.02625 (2 October 2026). Preprint. Supplement Sec. S6: Propositions 1–3, the open lemma for four or more modes, and the numerical tests.

### Materials

Local draft package: `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Not yet uploaded to a public location.

### Tools used

Claude (Opus 5.6) through Claude Code, arXiv, Crossref, OpenAlex, Semantic Scholar, DataCite, GitHub search, NumPy and SciPy for exploration, Python 3 standard library for the exact checks.

### AI trajectory

No trajectory file is attached yet. The preparation steps are summarised under “Preparation record” in `sources.md`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
