# Sources (checked 28 December 2026)

## Primary sources

| # | DOI | Journal record | What was opened | What it supports |
| --- | --- | --- | --- | --- |
| 1 | [10.1088/1751-8113/47/23/235302](https://doi.org/10.1088/1751-8113/47/23/235302) | J. Phys. A: Math. Theor. 47(23), 235302, 20 May 2014 | **IOP article page** (title, abstract, volume, DOI), Crossref record, and arXiv:1402.0602v2 (abstract and Section IV) | Bound H >= log(d(d+1)/2); numerical minimum of about 3.433 bits in d = 4; tightness open for d >= 4 |
| 2 | [10.1103/PhysRevA.94.012122](https://doi.org/10.1103/PhysRevA.94.012122) | Phys. Rev. A 94(1), 012122, 29 July 2016 | Crossref record and arXiv:1512.01735v2 (Section III) | Index of coincidence 2/(d(d+1)); equality condition; bound reached in d = 2, 3, 8 |
| 3 | [10.1088/1751-8113/47/44/445301](https://doi.org/10.1088/1751-8113/47/44/445301) | J. Phys. A: Math. Theor. 47(44), 445301, 20 October 2014 | **IOP article page**, Crossref record, and arXiv:1405.0052v2 (Sections 3 and 4 in part) | Covariant SICs in d = 3; numerical results in d = 4 to 6 |

The typeset journal PDFs were not read. The full text was read in the arXiv versions. arXiv:1402.0602v2 is dated one day after journal publication.

## Quotes

- [1], Section IV: in dimension d >= 4 "it is not clear whether the upper bounds in Theorem 2 are tight or not. Nonetheless, some light can be shed by numerical optimization."
- [1], Section IV: "For any considered POVMs, the optimal state we found has H(Y|X = x) ~ 3.433, so the bound H(Y|X = x) >= log 10 ~ 3.322 is not saturated. If a state saturating such bound does not exist, then the upper bound in Eq. (4) is not tight for Z4 x Z4 4-dimensional SIC POVM."
- [1] ends its outlook with "We believe that these tantalizing open problems well deserve future investigation." This sentence follows three general questions: is the informational power equal for all SICs in one dimension; is there always an optimal ensemble with average I/d; and does the informational power of a SIC equal the accessible information of its ensemble. It is **not** a direct statement of the question proposed here.
- [2], Section III: the bound "is achieved for SIC-POVMs in dimensions 2 and 3, but numerical results suggest that this is not the case for known SIC-POVMs in dimensions 4 and 5".
- [3], Section 4: "Some numerical calculations in dimensions four to six show that one can find a vector of higher relative entropy than the ones predicted by the potential analogues of theorems presented in this paper. However, it is still possible that the global maximizers of the relative entropy of WH SIC-POVMs possess some special algebraic properties that may be revealed during further study."

## What the sources do not say

No source asks "is 2.3795273174 nats the global minimum?". Source [1] gives only the rounded numerical value. The threshold and the yes-or-no form come from this proposal.

Physics Commons also has a "Newly posed problem" form, for questions that no paper states as open. The proposer should decide which form fits before posting. The brief asked for the "New problem" form.

## Derived for this proposal (needs independent review)

- **The explicit 16 vectors.** They were built by a short computer search in a monomial basis. The verifier proves in exact arithmetic that they form a SIC with a regular Z4 x Z4 symmetry. The same minimum value as in [1] was found (3.43293 bits). No claim is made that all SICs in dimension 4 are equivalent.
- **W < ln(8/5).** Equality needs six zero probabilities. All 1820 four-element subsets are linearly independent, so at most three outcomes can vanish. The state space is compact, so the inequality is strict.
- **W = ln 16 - min H.** The upper bound holds for any ensemble, because the output entropy is at most ln 16. It is reached by the symmetry orbit of a minimizing state. The verifier checks that the orbit average of every operator is a multiple of I.

## Numerical searches (floating point, single thread, not proofs)

| Search | Result |
| --- | --- |
| 54,206 random complex starts, L-BFGS | Four local values: 2.3795273 (49,133 runs), 2.4018566 (1,893), 2.4020655 (2,109), 2.4142098 (1,071) |
| Distinct states at the lowest value | 48. One such state is fixed by exactly one of the 96 symmetries (48 unitary, 48 antiunitary), and it is antiunitary. This fits one orbit of size 48 |
| Hessian at the best state | Six positive eigenvalues, 0.268 to 4.344, plus two zeros for scale and phase |
| About 12,000 random real starts | Same lowest value |

Scripts: `scratch/sic4.py`, `scratch/sym.py`, `scratch/real.py`.

## Search for a later solution

- OpenAlex lists 22 works that cite [1]. It lists 22 for [3], 36 for [2] and 20 for the related paper 10.1103/PhysRevA.90.052311. All were screened by title. Most were not opened. None announces a solution in dimension 4.
- Web, arXiv and GitHub repository searches for "informational power", SIC, entropy and dimension 4 found no solution.
- A Zenodo search did not return useful results: one query gave unrelated records and the other timed out. **Zenodo was not screened.**

## Rejected topics

- Three orthonormal bases for pure states in dimension 4: settled by arXiv:2607.27719 (July 2026).
- Sharp overlap threshold for excluding n pure states: Zenodo records of December 2026 claim the cases n = 5 and n = 6.
