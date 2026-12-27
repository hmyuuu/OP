# [New problem] Can six forward calls transpose an unknown qutrit gate?

### Field

Quantum control and quantum information — exact transformations of unknown unitary gates.

### Statement

A device applies an unknown unitary $U\in\mathrm{SU}(3)$ to a qutrit. Every call applies the same $U$ in the forward direction. Fix the computational basis for transposition.

**Can a deterministic circuit implement $U^\top$ exactly for every $U$ using at most six calls?** For one use of the target gate, the output channel must satisfy

```math
\Phi_U(\rho)=U^\top \rho\,\overline U
```

for every qutrit state $\rho$, where $\overline U$ denotes entrywise complex conjugation. This equality must also hold after extending both channels by the identity on any reference system.

Use a fixed causal order. Allow arbitrary finite-dimensional memory, known quantum channels between calls, measurements with feed-forward, and discarding of systems. All initial resources and controls are independent of $U$. The data may participate from the first call. Count every call, including any made before the data arrive. There is no free controlled, reverse or conjugate version of the device. Success must be unconditional. The final memory may depend on $U$ and need not be reusable.

### Best known result

The minimum is **six or seven**. Odake, Yoshida and Murao [1] proved a lower bound of $d+3$ calls in dimension $d\ge 3$ in December 2025 and asked whether it can be attained. For $d=3$, Chen [2] gave an exact seven-call circuit in October 2026. Three calls prepare a state independently of the data. Four more apply the transpose and return that state.

Chen also proved that processing takes at least four calls, and that using exactly four requires at least three preparation calls. A six-call circuit could still use the data from the start, or prepare a state with one call and process the data with five. In December 2026 Grinko et al. [3] reported a six-call average process fidelity of $0.998243$. They identify this value as a lower estimate, leaving fidelity one open.

### Why it matters

Two uses of a qutrit transpose circuit on an antisymmetrically encoded input can undo the unknown evolution [2, Corollary 2]. The qutrit is the first dimension in which the published lower bound for exact transposition has no known matching construction [1, 2].

### How an answer can be checked

For **yes**, supply an exact circuit or a positive Choi matrix for a deterministic six-slot quantum comb, the representation of a circuit with memory. Verify the gates or the recursive partial-trace constraints, then verify the channel identity. A circuit using fewer calls can spend spare calls on discarded qutrits.

For **no**, one route is a certified upper bound strictly below one on the Haar average of

```math
F(U)=\frac{1}{9}\mathrm{Tr}\!\left[J(\Phi_U)J(\mathcal T_U)\right],
\qquad \mathcal T_U(\rho)=U^\top\rho\,\overline U,
```

where $J(\Lambda)=\sum_{i,j=0}^{2}|i\rangle\langle j|\otimes\Lambda(|i\rangle\langle j|)$. The normalized target Choi matrix is pure. Thus $F(U)\le 1$ with equality exactly for the desired channel. Continuity makes average fidelity one equivalent to exactness everywhere. With six slots the integral uses only the seventh balanced Haar moment and is linear in the comb. See [3, Appendix B.1]. A dual certificate must cover all allowed circuits and justify any symmetry reduction. Check the equalities and positivity with exact arithmetic or rigorous enclosures. A general impossibility proof can also be reviewed directly.

The accompanying verifier checks a seven-call construction by polynomial identities. It does not decide six-call feasibility.

### Sources

1. T. Odake, S. Yoshida and M. Murao, [Analytical Lower Bound on Query Complexity for Transformations of Unknown Unitary Operations](https://doi.org/10.1103/drp2-rzzw), *Physical Review Letters* **135**, 230603 (5 December 2025). Corollary 3, Eq. (4), and [conclusion on p. 230603-5](https://harvest.aps.org/v2/journals/articles/10.1103/drp2-rzzw/fulltext#page=5).
2. Y.-A. Chen, [A Catalytic Algorithm for Transposing Unknown Qutrit Unitaries with Tight Query Bounds](https://arxiv.org/abs/2610.12664v1), preprint (8 October 2026). Theorems 1, 3 and 4. The [discussion on p. 4](https://arxiv.org/pdf/2610.12664v1#page=4) singles out the unrestricted one-use question.
3. D. Grinko, S. Yoshida, M. Murao and M. Ozols, [Sequential quantum processes with group symmetries](https://arxiv.org/abs/2510.07100v3), preprint (revised 16 December 2026). [Tables 1–2](https://arxiv.org/pdf/2510.07100v3#page=12) and Appendix B.1.

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

OpenAI Codex, web and arXiv searches, APS, Crossref, GitHub search, Poppler and Python 3 standard library.

### AI trajectory

The preparation record in `sources.md` and the search log in `duplicate_check.md` summarize the AI-assisted work. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
