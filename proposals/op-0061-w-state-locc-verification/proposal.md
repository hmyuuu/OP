# [New problem] Can local measurements verify every W state at the separable limit?

### Field

Quantum measurement and tomography — verification of entangled states with local measurements.

### Statement

A source should emit the $n$-qubit W state

```math
|W_n\rangle=\frac1{\sqrt n}\left(|10\cdots0\rangle+|01\cdots0\rangle+\cdots+|0\cdots01\rangle\right).
```

Each copy gets one pass/fail test. The $n$ parties may use local operations and classical communication (LOCC). The number of rounds is finite but not bounded, and shared randomness is free. Let $\Omega$ be the averaged pass operator, $0\le\Omega\le1$. The target must always pass: $`\Omega|W_n\rangle=|W_n\rangle`$.

The **gap** is $`\nu(\Omega)=1-\lambda_2(\Omega)`$, where $`\lambda_2`$ is the second-largest eigenvalue. A larger gap needs fewer copies: about $`\ln(1/\delta)/(\nu\epsilon)`$ copies for infidelity $\epsilon$ and significance level $\delta$. Let

```math
\nu_{\rm LOCC}(n)=\sup_{\Omega\in{\rm LOCC}}\nu(\Omega),\qquad
\nu_*(n)=\frac{s_n}{1+s_n},\qquad s_n=\sqrt{\frac{2n}{n-1}} .
```

The value $`\nu_*(n)`$ is an upper bound. It holds for every fully separable pass operator (proof below).

**Is $`\nu_{\rm LOCC}(n)=\nu_*(n)`$ for every $n\ge3$?** Prove it, or give one $n$ with a strict gap.

The supremum may be approached without being reached.

### Best known result

| $n$ | Best formula in a journal | Zenodo preprint [3] | New LOCC protocol, certified here | Upper bound $`\nu_*(n)`$ |
| --- | --- | --- | --- | --- |
| 3 | 0.625 [1] | 0.4 | **0.6339745** | 0.6339746 |
| 4 | 0.375 [1] | 0.36 | **0.6202040** | 0.6202041 |
| 5 | 0.3796 [1] | 0.3386 | **0.6118** | 0.6126 |
| $\to\infty$ | tends to 0 [1] | $1/(1+e)\approx0.269$ | — | $2-\sqrt2\approx0.586$ |

**Published.** Li et al. [1] (2021) give a one-way protocol with gap exactly $5/8$ for $n=3$. They call it "nearly optimal". Their upper bound for $n=3$ is $`(9-3\sqrt2)/7\approx0.680`$, from a cut into two parties. For large $n$ their W-state gap falls as $1/\sqrt n$. The journal column uses the formulas of [1], also reproduced in [2] (2026). I found no larger journal value, but [2] shows its own $n$-dependent gaps only in a figure.

**Preprint, not peer reviewed.** Cha and Lee [3] (2026) give a nonadaptive protocol with gap $`c_n/(1+c_n)`$, $`c_n=(1-1/n)^{n-2}`$. It stays above $1/(1+e)$ for every $n$.

**Upper bound for all $n$ (derived here).** A pass effect of an LOCC test is a sum of product effects.

- Take a product vector $`\bigotimes_i(|0\rangle+z_i|1\rangle)`$. Let $`S=\sum z_i`$, $`P=\sum|z_i|^2`$ and $`e_2=\sum_{i<j}z_iz_j`$.
- Since $`2e_2=S^2-\sum z_i^2`$, the triangle inequality gives $`|S|^2-P\le2|e_2|`$.
- With the arithmetic–geometric mean inequality this becomes

```math
\frac{|S|^2}{n}\le\frac{s_n}2+\frac1{n-1}\left(P-\frac{|S|^2}n\right)+\frac{s_n}2\cdot\frac{|e_2|^2}{\binom n2}.
```

- The left side is the overlap with $`W_n`$. The three terms on the right are weights on $`|0\cdots0\rangle`$, on the other one-excitation states, and on the symmetric two-excitation state. Vectors with a $|1\rangle$ factor follow by continuity.
- Sum over the product terms of $\Omega$. The left side gives 1. The right side is at most $`\lambda_2(s_n/2+1+s_n/2)`$. So $`\lambda_2\ge1/(1+s_n)`$.

The inequality behind this bound also appears in my earlier public comment on noisy W states, [issue 11827](https://github.com/OpenRSI-Foundation/physics-commons/issues/11827).

**This bound cannot be lowered by separability of the pass operator alone.** Let $`\beta=1/(1+s_n)`$ and $`x^4=2/(n(n-1))`$. Average $`(|0\rangle+x|1\rangle)^{\otimes n}`$ over a common phase. Add the projector on all one-excitation basis states, and multiply the sum by $\beta$. This operator is fully separable, fixes $`W_n`$, and has $`\lambda_2=\beta`$. I do not know an LOCC protocol for it.

**Lower bounds for small $n$ (new).** `verify_proposal.py` contains explicit protocols as lists of integers. For $n=3$ each run uses five measurements: two weak and three projective. For $n=4$ there are eight: four weak and four projective. The remaining distance to $`\nu_*`$ is below $10^{-7}$ in both cases. For $n=5$ there are eleven (six weak, five projective), and the distance is $0.0007$. These results do not prove equality for any of these $n$.

**Why this does not settle the question.** The protocols come from numerical search. They show no pattern in $n$ that I can continue. The search effort grows fast with $n$, because the tree doubles in every round. For $n=5$, one more weak round cut the best distance found from $0.0023$ to $0.0007$, but it is not yet small. For large $n$ the proven range is only $0.269$ to $0.586$.

I found no answer in the literature (searched 28 December 2026).

### Why it matters

The gap fixes how many copies a laboratory must measure to certify a state. Optimal local tests are known for two-qubit pure states and GHZ states, among others. W states are a standard case outside the stabilizer family. Li et al. [1] write about their optimal protocol for antisymmetric states: "This is the only optimal protocol known for multipartite nonstabilizer states." They add that it is "extremely difficult to construct optimal verification protocols under LOCC" for genuinely multipartite entangled states.

A positive answer gives an exact optimum for a second such family. A negative answer shows that LOCC is weaker than the separable limit in a simple certification task.

### How an answer can be checked

**A positive answer** needs, for every $n\ge3$ and every $\eta>0$, a finite LOCC protocol with gap at least $`\nu_*(n)-\eta`$.

- Give the protocol family and a proof of its sector eigenvalues.
- Check small $n$ with `python3 -I verify_proposal.py --candidate FILE`. It accepts a tree of real measurements with a fixed order of parties, in the built-in format. It returns a certified lower bound on the gap.

**A negative answer** needs one $n$ and a proof that every finite LOCC protocol has gap at most $`\nu_*(n)-\eta`$ for a fixed $\eta>0$. The proof must cover any number of rounds. A failed search is not a proof. A bound for one-way LOCC only is not enough.

**Partial results** that help but do not settle the question:

- an exact proof of equality for one $n\ge3$;
- an LOCC family with a large-$n$ gap above $1/(1+e)$;
- the exact value of $`\lim_{n\to\infty}\nu_{\rm LOCC}(n)`$.

The default run uses only the Python standard library and one thread, and takes about 10 seconds. It checks the bound identities, rebuilds the published $n=3$ protocol, and certifies the new protocols in exact arithmetic. It rejects nine false claims as negative controls. It does not decide the question.

### Sources

1. Z. Li, Y.-G. Han, H.-F. Sun, J. Shang and H. Zhu, [Verification of phased Dicke states](https://doi.org/10.1103/PhysRevA.103.022601), *Physical Review A* **103**, 022601 (2021). Abstract read on the journal page. Text read as [arXiv:2004.06873v2](https://arxiv.org/abs/2004.06873), mainly Secs. I, V and VII.
2. Z. Li and H. Zhu, [Universal and efficient quantum state verification via Schmidt decomposition and mutually unbiased bases](https://doi.org/10.22331/q-2026-03-04-2011), *Quantum* **10**, 2011 (2026). Read as [arXiv:2506.19809](https://arxiv.org/abs/2506.19809), Appendix E.3. It compares W-state protocols and still uses the formulas of [1] as benchmarks.
3. H. Cha and J. Lee, [Constant-copy verification of W states with local measurements](https://zenodo.org/records/23453521), Zenodo preprint (18 October 2026). Not peer reviewed. Full text read.
4. K. Wang and M. Hayashi, [Optimal verification of two-qubit pure states](https://doi.org/10.1103/PhysRevA.100.032315), *Physical Review A* **100**, 032315 (2019). Origin of the two-party bound, cited through [1].

No source states this exact question. The gap in the literature is the unknown optimum in [1].

### Materials

Prepared locally and not yet published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature search, duplicate screening, derivation of the bound, numerical searches and the verifier. Python 3 standard library for the verifier. NumPy, SciPy and JAX for the searches.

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
