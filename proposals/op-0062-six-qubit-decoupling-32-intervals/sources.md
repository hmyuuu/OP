# Sources (checked 28 December 2026)

## Primary sources

Crossref confirms every journal record below. Each DOI resolves to the publisher.

| # | DOI | Journal record | What was opened | What it supports |
| --- | --- | --- | --- | --- |
| 1 | [10.1109/TIT.2006.880059](https://doi.org/10.1109/TIT.2006.880059) | IEEE Trans. Inf. Theory 52(9), 4171-4181, September 2006 | **Published journal PDF** (Caltech repository copy with IEEE page headers), relevant sections, and arXiv:quant-ph/0409135 | Definition with unequal lengths; local terms included; irregular three-qubit scheme (Fig. 1); equivalence for regular schemes (Theorem 21) |
| 2 | [10.1103/PhysRevA.66.042311](https://doi.org/10.1103/PhysRevA.66.042311) | Phys. Rev. A 66, 042311, 17 October 2002 | arXiv:quant-ph/0106085v2, relevant sections | Number of time steps as a complexity measure; general local unitaries; bound n-1 for inversion |
| 3 | [10.1109/TIT.2016.2535183](https://doi.org/10.1109/TIT.2016.2535183) | IEEE Trans. Inf. Theory 62(5), 2881-2894, May 2016 | arXiv:1509.00408v2, conclusion | Published open question on optimal scheme length (asymptotic, bounded controls) |
| 4 | [10.1103/PhysRevA.64.052301](https://doi.org/10.1103/PhysRevA.64.052301) | Phys. Rev. A 64, 052301, 1 October 2001 | arXiv:quant-ph/0107059v1, Section IV and appendix | OA(16,5,4,2) and OA(32,9,4,2); the untouched extra qubit (Theorem 3) |
| 5 | [10.1103/8q24-zj73](https://doi.org/10.1103/8q24-zj73) | PRX Quantum 7, 020338, 27 May 2026 | arXiv:2508.08213v2, keyword search and conclusion | Orthogonal arrays are still the standard construction |

For 2 to 5 the arXiv text was read, not the typeset journal page.

## Quotes

- [1], Section II: "Definition 2 includes decoupling schemes consisting of time slots of different length." and "However, there is a preference for equal length schemes in the literature".
- [1], Conclusion: "we have shown the equivalence of regular decoupling schemes for t-local Hamiltonians and orthogonal arrays of strength t". The symbol t is missing in the extracted text and is restored here.
- [2]: "In the following we consider both the number of time steps and the time overhead as complexity measures." The paper turns an N-step inversion into an (N+1)-step decoupling scheme, and back.
- [3], Conclusion: "An open question is whether the schemes so derived are optimal in the asymptotic sense".

## What the sources do not say

No source states the question "is 32 minimal for six qubits?". Source [3] asks about asymptotic scaling for bounded controls. This is a different setting. The finite question follows from the conditions of Theorem 21 in [1]: equal lengths, and frames from one unitary error basis.

Physics Commons also has a "Newly posed problem" form. It is for questions that no paper states as open. The proposer should decide which form fits before posting. The brief asked for the "New problem" form.

## Checked and not a solution

| Work | Reason |
| --- | --- |
| Wocjan, Rötteler, Janzing, Beth, [10.1103/PhysRevA.65.042309](https://doi.org/10.1103/PhysRevA.65.042309), arXiv:quant-ph/0109088 | Orthogonal-array constructions. Lower bounds concern time overhead |
| Wocjan et al., [10.26421/QIC2.2-3](https://doi.org/10.26421/QIC2.2-3), arXiv:quant-ph/0109063 | A single d-level system needs d^2 steps of equal length |
| Janzing, Wocjan, Beth, [10.1142/S0129054103002072](https://doi.org/10.1142/S0129054103002072), arXiv:quant-ph/0203061 | Rank bounds for simulating one given interaction by another |
| Leung, [10.1080/09500340110109674](https://doi.org/10.1080/09500340110109674), arXiv:quant-ph/0107041 | Hadamard-matrix construction. Says that its size bound is "not a strict lower bound" |
| Rötteler, arXiv:quant-ph/0408078 | Fewer kinds of pulses, not fewer intervals |

OpenAlex lists 123 works that cite [1], [2], [3], [4] or Leung. All were screened by title. Most were not opened.

## Derived for this proposal (needs independent review)

- m(n) >= 16 for n >= 2, m(n) >= 3n+1, and m(6) >= 20.
- N >= 23 for six qubits when only the four Pauli frames are used.
- The equivalent form with real unit vectors in R^4.

Detail for step 3 of the lower bound. If N = 19, each qubit adds exactly 3 dimensions. Then all matrices qq^T of one qubit lie in the span of four of them, b_1 b_1^T to b_4 b_4^T. Their weighted sum is I/4, so the b vectors are orthogonal. A rank-one matrix in this span is one of the four. The 18 sign functions and the constant function are then an orthonormal basis of the 19-dimensional function space. This gives 1/p_j = 1 + 3*6 = 19.

## Numerical searches (floating point, single thread, not proofs)

| Search | Result |
| --- | --- |
| Deformation of 90 random linear 32-interval schemes, n = 6 | Solution families have dimension 120 to 168. Of these, 36 are trivial frame changes. The tested interval stayed at 1/32. No reduction. Log: `scratch/deform_log.txt` |
| Random starts, general unitaries, n = 2 to 5, N = 16 | Exact schemes found again |
| Random starts, general unitaries, n = 6 | N = 31: 37 starts, none converged. N = 32: 33 starts, none converged. The search misses the known scheme, so **it gives no evidence** |
| Integer program, Pauli frames, n = 6, N <= 31, no symmetry | Not finished in 60 s. **No conclusion** |
| Same, invariant under a cyclic shift of five qubits | Reported infeasible (floating point) |
| Same, order-3 symmetries | Two classes reported infeasible, three not finished |
| Two symbols: n = 4, 5, 8 | Minimum 8, 8, 12, as for equal lengths. The case n = 4 is certified in the verifier |
| Three symbols: n = 5 | Minimum 18, as for equal lengths |

Scripts: `scratch/env/branch.py`, `deform.py`, `lm.py`, `milp.py`, `small.py`.
