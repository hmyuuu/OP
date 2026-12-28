# [Challenge] PC-15105: The example (3,5), D = 15, listed as open is already settled, and the entry point sends solvers to it

### Problem

PC-15105

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The statement (record checked 2026-12-18) says:

> All other pairs are open, for example (3,5) with D = 15 (four bases) and (2,11) with D = 22.

The entry point says: "Test dimension fifteen by searching for vectors unbiased to all four bases, using algebraic solvers and the Weyl symmetry of the set."

**The pair (3,5) is not open. No fifth basis exists.**

1. The review of McNulty and Weigert, Quantum 10, 2051 (1 April 2026), Sec. 6.10, p. 48, says: "For d = 9, 15, the eigenbases of Z, X, XZ, and XZ^2 lead to four unextendible MU bases".
2. The posing paper says the same in its own background section. See arXiv:2611.18232, p. 4, in v1 (13 November 2026) and in v2: "In dimensions d = 9 and d = 15, the eigenbases of {Z, X, XZ, XZ^2} form sets of four unextendible MUBs". This sentence comes directly after the d = 14 sentence. PC-15105 uses the d = 14 fact to settle (2,7), and omits the d = 15 fact.
3. The Damski–Życzkowski (DZ) set for (3,5) is that same Weyl–Heisenberg set, up to a unitary and complex conjugation. This is the reduction PC-15105 already accepts for (2,7). We checked it here in exact arithmetic.
4. A complete short proof is given below. It excludes even a single unbiased vector, so the correction does not depend on the quoted sentences.

The closing section of the posing paper (v2, p. 12) says that "other values of p and q" remain open. That sentence does not use the paper's own p. 4 remark. The record copied the closing sentence.

**Related stale line, (2,11) with D = 22.** Accepted result #3427 on PC-11817 (accepted 2026-12-19, one day after this record was checked) excludes any vector unbiased to the eigenbases of Z, X, XZ for D = 22, 34 and 38, among others. For these three dimensions the DZ set is equivalent to that set. So (2,11), (2,17) and (2,19) are settled if #3427 stands. We did not re-prove or re-run #3427.

**Suggested correction**

- Statement: replace the "All other pairs are open" sentence with: "For (3,5) (D = 15) the set is equivalent to the eigenbases of Z, X, XZ, XZ^2, which are unextendible. For (2,11), (2,17) and (2,19) the same reduction and accepted result #3427 on PC-11817 give a negative answer. Other pairs are open, for example (3,7) with D = 21."
- Settled list: add the Quantum review (Sec. 6.10), accepted result #4057 on PC-6341 (Theorem 3 covers every product quadruple in C^3 ⊗ C^5) and #3427.
- Entry point: replace dimension fifteen with an open case, for example D = 21.

The general question stays open. This challenge does not ask to close the problem.

### Evidence and references

**Proof for D = 15.** Let ω = exp(2πi/5). The set is A_r ⊗ B_r for four labels r. The A_r are all four Weyl bases of C^3. The B_r are four of the six Weyl bases of C^5. Suppose a unit vector ψ has all squared overlaps equal to 1/15.

1. *Marginals.* Sum the overlaps over one factor. The reduced state ρ_A has a uniform diagonal in all four bases of C^3. These bases form a complete set, so ρ_A = I/3. Hence ρ_B = P/3, where P is a projector of rank 3. The diagonal of P is 3/5 in each measured basis B_r. So P − (3/5)I is a sum of two traceless parts, one diagonal in each of the two omitted bases L and L'.
2. *Coordinates.* Weyl operators of different lines satisfy WW' = ω^s W'W with s ≠ 0. So the operator diagonal in L permutes the vectors of every other Weyl basis in one cycle. In L coordinates, the vectors of any other Weyl basis are therefore (c_x ω^{jx})_x for j = 0,…,4, with |c_x| = 1/√5. After a diagonal change of phases, P = diag(a) + C, where C is circulant with zero diagonal and entries c_s.
3. *P is diagonal in L or in L'.* Take the entry (j, j−s) of P² = P. It gives c_s(a_j + a_{j−s} − 1) + (a term that does not depend on j) = 0. If some c_s ≠ 0, then a_j + a_{j−s} is constant in j, so a_j = a_{j−2s}. Since 5 is prime, a is constant. Then P is circulant, so it is diagonal in L'. If every c_s = 0, P is diagonal in L.
4. *Three coordinates.* Let P be diagonal in L (the other case is the same). Then P projects onto a set S of three coordinates, and ψ = Σ_{x∈S} v_x ⊗ |x⟩ with v_x orthogonal and |v_x|² = 1/3.
5. *A lone difference.* The three pairs in S have differences ±1 or ±2 modulo 5. Three points of a 5-cycle never form a triangle, so one of the two classes occurs exactly once. Let that pair be (x, y).
6. *Contradiction.* Fix a vector a of some A_r. The five overlaps with a ⊗ b_j have equal modulus, so the cyclic autocorrelation of ⟨a,v_x⟩ c̄_x vanishes at every nonzero lag. At the lone difference this gives ⟨a,v_x⟩⟨v_y,a⟩ = 0, for every a in all four bases. But a complete set in C^3 satisfies Σ_a |⟨a,u⟩|²|⟨a,v⟩|² = |u|²|v|² + |⟨u,v⟩|², which is 1/9 here. This is a contradiction. ∎

The use of the two marginals and of a difference that occurs once follows the unrefereed preprint of Yi Yu, Zenodo 24803795 (3 December 2026), Theorem 1. That preprint proves a stronger quantitative bound for the same four product bases. The argument above is an exact, shorter version.

**Computation.** `verify_challenge.py` uses the Python standard library, exact cyclotomic integers and one thread. It takes about 6 s and exits with code 0. It checks:

- the DZ set for (3,5) from Eqs. (12), (39), (41) and (B11) of the paper: orthogonality, all overlaps 1/15, and maximal entanglement of 45 vectors;
- the finite facts used in steps 1, 2, 3, 5 and 6 (the statement in step 2 about the two omitted bases relative to each other is proved by hand above and is not checked by the script);
- the exact map, vector by vector, from {Z, X, XZ, XZ^2} in C^15 to the DZ product set, and from {Z, X, XZ} in C^22 to the DZ product set;
- for D = 34 and 38, the same equivalence at the level of Clifford action on the Weyl lines, without the vector-by-vector comparison;
- negative controls. If one basis is dropped, the remaining three are extendible and the certificate refuses them. The certificate also refuses (3,7) and (5,7). One changed phase breaks unbiasedness. Control D6 in the script is vacuous as written, and we do not count it.

D = 26 is not reached by this equivalence, so we make no claim about (2,13).

**Sources opened**

1. D. McNulty and S. Weigert, "Mutually Unbiased Bases in Composite Dimensions – A Review", Quantum 10, 2051 (2026-04-01), https://doi.org/10.22331/q-2026-04-01-2051, arXiv:2410.23997v2, Sec. 6.10, p. 48. The review says "unextendible" for d = 15, which means that no further basis exists. It does not say "strongly unextendible".
2. B. S. Damski and K. Życzkowski, arXiv:2611.18232, v1 (2026-11-13) and v2 (2026-12-22), p. 4; v2 also p. 12 and Eqs. (12), (28), (39), (41), (B11).
3. M. Grassl, D. McNulty, L. Mišta and T. Paterek, "Small sets of complementary observables", Phys. Rev. A 95, 012118 (2017-01-17), https://doi.org/10.1103/PhysRevA.95.012118, arXiv:1611.08962, Sec. V. This paper defines the family. It states a verification only for even dimensions. For d = 15 it reports different sets of three bases. We therefore cite the review, not this paper, for the four-basis statement.
4. Yi Yu, Zenodo 24803795 (2026-12-03, not peer reviewed), Theorem 1, https://zenodo.org/records/24803795.
5. Accepted results #4057 (PC-6341, accepted 2026-12-21), https://github.com/OpenRSI-Foundation/physics-commons/issues/4057, and #3427 (PC-11817, accepted 2026-12-19), https://github.com/OpenRSI-Foundation/physics-commons/issues/3427. We read them and did not re-run their programs.

**Prior notice and disclosure.** The automated check report on accepted solution #9488 of PC-15105 already remarks that the D = 15 case is reported as unextendible, conditional on that report. The statement, settled list and entry point were not changed. We found no challenge on this point in the issue tracker (all states, 2026-12-28). #3427 has the same contributor as this challenge.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

Assisted by an AI agent (Claude Code, Claude Opus 5.6). Work log in log.md.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
