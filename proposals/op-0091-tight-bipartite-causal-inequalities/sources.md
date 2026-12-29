# Sources, proofs and audit — OP-0091

Problem: does some process matrix violate every tight bipartite causal inequality?

## 1. Literature audit

| Source | Status | What I read | What it supports |
|---|---|---|---|
| Branciard et al., *New J. Phys.* **18**, 013008, doi:10.1088/1367-2630/18/1/013008 | Peer reviewed; DOI metadata checked on Crossref | LaTeX of arXiv:1508.01704 | 112 vertices, 48 facets, 16 trivial, GYNI and LGYNI families, both violated with qubits |
| Abbott et al., *Phys. Rev. A* **94**, 032131, doi:10.1103/PhysRevA.94.032131 | Peer reviewed; DOI metadata checked | LaTeX of arXiv:1608.01528 | All 302 nontrivial tripartite families violated. Conclusion: "the violation of causal inequalities is rather ubiquitous in this framework, as for every nontrivial inequality considered it was possible to find a corresponding violation" |
| Liu, Chiribella, *Nat. Commun.* **16**, 3314, doi:10.1038/s41467-025-58508-9 | Peer reviewed; DOI metadata checked | Published main text on PMC (through a reading agent) and LaTeX of arXiv:2403.02749 | Dimension-independent bound; exact for single-trigger inequalities; open question on tight inequalities |
| Almeida et al., *Phys. Rev. Lett.* **104**, 230404, doi:10.1103/PhysRevLett.104.230404 | Peer reviewed; DOI metadata checked | arXiv abstract | GYNI as a Bell-type game with no quantum advantage |
| Indefinite Quantum Causality, arXiv:2606.19438 | Preprint review, 2026 | Text search for facet, tight, violation, open | Status in 2026; no answer found |
| Indefinite causal order with output-signalling instruments, arXiv:2609.31863 | Preprint, 2026 | Facet and violation passages | Different polytope: parties signal outputs only. Some of its facets had no violation in a see-saw search. This does not answer the question here |

### Where the open question is stated

- **Peer-reviewed framing.** Abbott et al. (PRA 2016) report a violation for every tight inequality they considered. They do not prove that this always holds.
- **Explicit question.** The appendix of arXiv:2403.02749 says: "An interesting open question is whether there exist examples of tight causal inequalities with no quantum ICO violation".
- **Limit of my check.** That sentence is **not** in the published main text or Methods. The published article sends the biased LGYNI analysis to its Supplementary Information. I could not download that file, so I have not confirmed the sentence there. The proposal attributes it to the authors' manuscript.

## 2. Exact results in `verify_proposal.py`

All arithmetic uses integers and fractions.

**Vertices.** The causal polytope is the convex hull of deterministic one-way strategies. The program lists them and removes duplicates.

**Facets.** The double-description method runs on homogenised vertices. It returns every facet. For two binary settings per party it gives 48 facets, which agrees with Branciard et al.

**Nontriviality.** The maximum of $I$ over all behaviours splits into one maximum per setting pair. A facet is nontrivial if this maximum exceeds $\beta$.

**Processes.** With $r=7/10<1/\sqrt2$, in the order $A_I,A_O,B_I,B_O$:

- $W_1=\frac14[1+r(ZZZ1+Z1XX)]$, from Branciard et al.;
- $W_2=\frac14[1+r(1ZZ1+Z1XZ)]$, the Oreshkov–Costa–Brukner form;
- both with the parties exchanged.

The two $r$-terms anticommute and square to 1. So $W$ has eigenvalues $\frac14(1\pm\sqrt2\,r)$, and $W\ge0$ exactly when $r\le1/\sqrt2$. The program also checks positivity by exact elimination, plus the linear constraints and the trace.

**Instruments.** Two kinds are used:

- transmit the qubit and give a fixed outcome;
- measure $Z$ or $X$, choose an outcome from the result, and send $|0\rangle$ or $|1\rangle$ depending on the result.

**Search.** Seeded coordinate ascent picks instruments. The search is heuristic. Each reported violation is an exact rational number, so it is a proof for that facet.

**Result.** 14 scenarios, 1,332 nontrivial facets, all violated. In the primitive integer form of each facet the violation is 1/8 or 1/20. These numbers are not maximal violations.

### The three-setting facet

Setting 0 is active and binary. Settings 1 and 2 are silent. Put $a_y=p_A(0|0,y)$ and $b_x=p_B(0|x,0)$.

*Claim.* $a_1-a_2-b_1+b_2\le1$ on the causal polytope.

*Proof.* If $A\prec B$, then $a_1=a_2$, and $b_2-b_1\le1$. If $B\prec A$, then $b_1=b_2$, and $a_1-a_2\le1$. Mixtures keep the bound. ∎

The program checks that it is a facet.

*Violation.* Use $W_2$.

1. On a silent setting, Alice sends a bit that encodes the setting.
2. On setting 0, Bob measures $Z$. His result has correlation $r$ with that bit.
3. On a silent setting, Bob measures $X$, gets $m$, and sends $m\oplus$ (his setting bit).
4. On setting 0, Alice measures $Z$. Her result has correlation $r$ with Bob's setting bit.

So $a_1-a_2=r$ and $b_2-b_1=r$. The total is $2r$, which is $\sqrt2$ at $r=1/\sqrt2$.

**Not reached.** I also started the scenarios 2,2,1 | 2,2,1 (496 vertices) and 2,2 | 2,2,2 (736 vertices). I stopped the runs after about 5 minutes, before the facet lists were complete. They give no evidence either way.

## 3. Numerical exploration (evidence, not proof)

I coded the Liu–Chiribella semidefinite program with a small ADMM solver, in floating point.

| Single-trigger scenario | Classes of nontrivial facets | Maximum minus causal bound |
|---|---:|---|
| 1 active binary + 1 silent | 1 | 0.277603 |
| 1 active binary + 2 silent | 3 | 0.277603, 0.414214, 0.414214 |
| 1 active binary + 3 silent | 3 | 0.277603, 0.414214, 0.414214 |
| 1 active ternary + 1 silent | 3 | 0.2776 for each |

- The first value matches the known LGYNI value: $4(0.8194-0.75)=0.2776$.
- The value 0.414214 agrees with $\sqrt2-1$ to six digits.

## 4. Why the question is not settled by a short argument

- **Nontriviality alone is not enough.** Biased LGYNI is nontrivial, and process matrices do not violate it at small bias. A proof must use tightness.
- **The known violations are case by case.** Two families of $W$ work for all 1,332 facets here. I found no general map from a facet to a process.
- **The Bell analogue is also unsettled.** PC-275 is listed as partially resolved. Its solution #4050 covers broad families, not all scenarios.
- **Risk.** The pattern is regular, so a constructive proof may exist for some families, such as binary outcomes. I did not find one.

## 5. Candidates I rejected

| Candidate | Reason |
|---|---|
| Most incompatible four or six qubit measurements | Solved: Nechita and Laurent, arXiv:2612.36545 (22 Dec 2026) |
| Most incompatible five qubit measurements | Solved in a preprint: Maley, doi:10.5281/zenodo.25576216 (23 Dec 2026). Also a sibling of our OP-0035 |
| Qutrit isotropic steering with all POVMs | Already PC-1742 |
| Does GYNI reach 0.7592? | Answered by public Lean-checked bounds [0.622165, 0.622184], github.com/anshM123/GYNI-Causal-Problem. Not peer reviewed |
| Largest violation of the simplest tripartite inequalities | Single-trigger, so the exact theorem of Liu and Chiribella already applies |

## 6. Candidate formats

**Counterexample.** `python3 verify_proposal.py FILE.json` with

```json
{"A":[2,1], "B":[2,1], "coeff":[[0,0,1,1,"1"],[0,1,0,0,"1"],[1,0,0,0,"1"]], "bound":"2"}
```

`A[x]` is the number of outcomes of setting $x$. Each `coeff` row is `[x,y,a,b,value]`. The program tests tightness only. A no-violation proof must be supplied separately. The example is LGYNI. It is tight, but it is not a counterexample because it is violated.

**Proof.** A written proof for all finite bipartite scenarios, or a Lean proof.
