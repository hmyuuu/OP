# [New problem] Can quantum processes without a fixed causal order violate every tight bipartite causal inequality?

### Field

Quantum foundations — indefinite causal order, process matrices, causal inequalities

### Statement

Alice and Bob each act once in a closed laboratory. If one of them acts first, or the order is chosen at random, their statistics obey causal inequalities. Quantum theory without a fixed order can violate some of these. **Does it violate every tight one?**

**Scenario.** Alice has finitely many settings $x$, each with a finite number $m_x\ge1$ of outcomes $a$. Bob has settings $y$, each with $n_y\ge1$ outcomes $b$. A setting with one outcome is called silent. A behaviour is a table $p(a,b|x,y)\ge0$ with $\sum_{a,b}p(a,b|x,y)=1$ for all $x,y$. Signalling in both directions is allowed in a behaviour.

**Causal polytope.** A behaviour has order $A\prec B$ if $\sum_b p(a,b|x,y)$ does not depend on $y$. It has order $B\prec A$ if $\sum_a p(a,b|x,y)$ does not depend on $x$. The causal polytope $\mathcal C$ is the convex hull of all behaviours of either order.

**Tight causal inequality.** This is an inequality $I(p)=\sum \alpha_{abxy}\,p(a,b|x,y)\le\beta$ that defines a facet of $\mathcal C$ and that some behaviour violates. The second condition removes the trivial facets, such as $p(a,b|x,y)\ge0$.

**Quantum process.** Take finite-dimensional spaces $A_I,A_O,B_I,B_O$. A process matrix is an operator $W\ge0$ on $A_I\otimes A_O\otimes B_I\otimes B_O$ with $\mathrm{Tr}\,W=d_{A_O}d_{B_O}$. With $`{}_XW:=\mathrm{Tr}_XW\otimes I_X/d_X`$, it must also satisfy

```math
{}_{B_IB_O}W={}_{A_OB_IB_O}W,\qquad {}_{A_IA_O}W={}_{B_OA_IA_O}W,\qquad W={}_{A_O}W+{}_{B_O}W-{}_{A_OB_O}W .
```

Alice's instrument for setting $x$ is a set of Choi matrices $M_{a|x}\ge0$ with $`\mathrm{Tr}_{A_O}\sum_aM_{a|x}=I_{A_I}`$. Bob's $N_{b|y}$ are defined in the same way. The process gives $p(a,b|x,y)=\mathrm{Tr}[(M_{a|x}\otimes N_{b|y})W]$.

**Question.** Prove or refute: for every finite bipartite scenario and every tight causal inequality $I\le\beta$, some finite-dimensional process matrix and instruments give $I(p)>\beta$.

- **Yes** means a proof for all scenarios.
- **No** means one scenario, one tight inequality, and a proof that every process matrix obeys it.

### Best known result

**Published cases.** Every tight inequality tested so far is violated.

- Two binary settings per party: the polytope has 48 facets. The 32 nontrivial ones form two families, GYNI and LGYNI. Both are violated with qubits [1].
- Three parties, each with one binary and one silent setting: all 302 nontrivial families are violated [2]. The authors conclude that violation is "rather ubiquitous".

**Tightness matters.** Liu and Chiribella [3] study a biased LGYNI inequality. They prove that no process matrix violates it when the bias is $\alpha\le(4-\sqrt5)/11\approx0.16$. That inequality is not tight. In the authors' manuscript they call it "an interesting open question" whether tight causal inequalities with no quantum violation exist.

**New exact check, supplied with this proposal.** The program enumerates every facet of 14 bipartite scenarios. All 1,332 nontrivial facets are violated by explicit qubit processes, in exact rational arithmetic. The scenarios include:

| Outcomes per setting, Alice \| Bob | Facets | Nontrivial |
|---|---:|---:|
| 2,2 \| 2,2 | 48 | 32 |
| 2,2 \| 2,2,1 | 180 | 160 |
| 2,2 \| 3,2 | 100 | 80 |
| 3,1 \| 3,1,1 | 162 | 144 |
| 2,1,1,1,1 \| 2,1,1,1,1 | 420 | 400 |

A new type of facet appears once each party has two silent settings. Let setting 0 be the active one. Put $a_y=p_A(0|0,y)$ and $b_x=p_B(0|x,0)$. Then $a_1-a_2-b_1+b_2\le1$ is tight, and a qubit process reaches $\sqrt2$.

**What is missing.** Two families of qubit processes violate every facet above. I found no rule in the literature that turns an arbitrary facet into a violating process. I also found no known tight inequality without a violation.

### Why it matters

A tight causal inequality with no quantum violation would show a boundary that definite causal order and quantum theory share, although logic alone allows more. In the Bell case, multipartite GYNI is such an inequality [3, 4]. A proof that none exists for two parties would mean that every facet of the causal polytope can detect indefinite causal order.

### How an answer can be checked

**A "no" answer** has two parts.

1. *Tightness.* The supplied program takes the scenario, integer or rational coefficients, and the bound. It checks causal validity, facet dimension and nontriviality exactly.
2. *No violation.* Liu and Chiribella [3] give a dimension-independent semidefinite upper bound for every causal inequality. It is exact when each party's outcome matters for only one setting. A dual solution with value $\beta$ is a finite certificate. An exact or rigorously rounded version can be checked by a short program. Other proofs need expert review.

**A "yes" answer** needs a proof that covers all scenarios. A constructive proof can be tested: the program supplies facets, and the construction must return a valid process and instruments that violate each one.

**Partial results** can be checked in the same way. Examples are a proof for all scenarios with binary outcomes, or a full treatment of a larger scenario such as 2,2 | 2,2,2.

### Sources

1. C. Branciard, M. Araújo, A. Feix, F. Costa, Č. Brukner, [The simplest causal inequalities and their violation](https://doi.org/10.1088/1367-2630/18/1/013008), *New Journal of Physics* **18**, 013008 (2016); [arXiv:1508.01704](https://arxiv.org/abs/1508.01704).
2. A. A. Abbott, C. Giarmatzi, F. Costa, C. Branciard, [Multipartite causal correlations: Polytopes and inequalities](https://doi.org/10.1103/PhysRevA.94.032131), *Physical Review A* **94**, 032131 (2016), violation section and conclusion; [arXiv:1608.01528](https://arxiv.org/abs/1608.01528).
3. Z. Liu, G. Chiribella, [Tsirelson bounds for quantum correlations with indefinite causal order](https://doi.org/10.1038/s41467-025-58508-9), *Nature Communications* **16**, 3314 (2025). The open question and the biased LGYNI proof are in the appendix of the authors' manuscript, [arXiv:2403.02749](https://arxiv.org/abs/2403.02749).
4. M. L. Almeida et al., [Guess Your Neighbor's Input: A Multipartite Nonlocal Game with No Quantum Advantage](https://doi.org/10.1103/PhysRevLett.104.230404), *Physical Review Letters* **104**, 230404 (2010); [arXiv:1003.3844](https://arxiv.org/abs/1003.3844). Abstract only, for the Bell comparison.
5. F. Costa, G. Rubino, C. Branciard, Č. Brukner, M. T. Quintino, [Indefinite Quantum Causality](https://arxiv.org/abs/2606.19438), review preprint (June 2026). It surveys tight causal inequalities and their violations. A text search of it found no answer to this question.

Related Physics Commons problem: [PC-275](https://openrsi.foundation/openrsi-physics/#commons/p/PC-275) asks the analogous question for *Bell* facets. It uses shared entanglement and no signalling. Its polytopes, its quantum set and its partial solutions are different.

### Materials

`verify_proposal.py` (Python 3 standard library, about 12 s), `verification_output.txt`, `sources.md`, `duplicate_check.md`. No public link yet.

### Tools used

Claude Opus 5.6 (Claude Agent SDK / Lody), web search, arXiv sources, Crossref, GitHub CLI, Python 3; NumPy and SciPy for exploration only.

### AI trajectory

Not yet exported. The session is saved locally. A redacted copy can be added before posting.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
