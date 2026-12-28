# Sources (checked 28 December 2026)

## Primary sources

| # | DOI | Journal record (Crossref) | What was opened | What it supports |
| --- | --- | --- | --- | --- |
| 1 | [10.1103/PhysRevA.98.012301](https://doi.org/10.1103/PhysRevA.98.012301) | Phys. Rev. A 98(1), 012301, 2 July 2018, journal-article, Zeng and Barnes | APS accepted manuscript (`link.aps.org/accepted/...`) and arXiv:1802.10241v2, full text | Hamiltonian, plane-curve map, Eq. (12), switching times in Eq. (B4), the symmetry assumption |
| 2 | [10.1103/PhysRevA.110.022603](https://doi.org/10.1103/PhysRevA.110.022603) | Phys. Rev. A 110, 022603, 5 August 2024, journal-article | arXiv:2309.05360v1, relevant sections | Table I: X gate, second-order frequency robustness, 4.28 in units of a pi-pulse time. Time step 0.005. Appendix A: singular arcs not excluded |
| 3 | [10.1103/rn5j-kjq3](https://doi.org/10.1103/rn5j-kjq3) | Phys. Rev. A 112, 022618, 26 August 2025, journal-article | arXiv:2503.11830v1, introduction, robustness section, conclusion | Recent remark that earlier derivations, including [1], assume unverified control properties |

For 2 and 3 the arXiv text was read, not the typeset journal page. Crossref confirms the journal records.

## Quotes used

- [1], Sec. III: "here we assume without rigorous proof that the optimal solutions are mirror symmetric about an axis". For second order: "we will again assume that the curve is symmetric about the x-axis", and "By comparing several possible arrangements, we found that ...".
- [2], Appendix A: "We are not able to prove that singular arcs do not exist, but from our numerical simulations it is always the case."
- [3], Introduction: "they explicitly assume control properties that have not been verified in a generic way."

## Checked and not a solution

| Work | Reason |
| --- | --- |
| Zeng, PhD thesis, Virginia Tech | Repeats the same assumption |
| arXiv:2510.07183, Zeng and Deng | Lower bounds for first-order robustness only |
| arXiv:2405.11170, Kukita, Kiya and Kondo ([10.1088/1402-4896/ad8281](https://doi.org/10.1088/1402-4896/ad8281)) | Abstract and keyword search only. First-order detuning robustness; time optimality is called "probable" |
| arXiv:2604.23031, Nelson and Barnes ([10.1103/28zn-ch8y](https://doi.org/10.1103/28zn-ch8y)) | Keyword search only. Speed limits without a robustness constraint |
| arXiv:2610.21596, Balada Gaggioli | Abstract and keyword search only. First-order cancellation; its second-order remark concerns another construction |
| arXiv:2611.08107, Willwock Lussi et al. | Abstract and keyword search only. Smooth pulses with a different cost |
| Zenodo 10.5281/zenodo.24250502, Marín Muñoz | Read only through its DataCite abstract, because Zenodo blocked access. Qubit-memory transfer, not a robust NOT gate |

The 58 works that OpenAlex lists as citing [1] were screened by title. The works citing [2] and [3] were screened in the same way. The full text of most of them was not read.

## Derived for this proposal (needs independent review)

- The closed equation for k. It follows from the centres of the five tangent unit circles.
- The bound T_min > 2 pi.
- The reduction to a space curve with antiparallel end tangents.
- The numerical searches. Method: least squares to a feasible point, then SLSQP on the total time. Scripts: `work/gn.py` (phase control) and `work/planar.py` (one axis). Logs of the last six runs: `work/g_1*.txt`. The first six runs were printed to the session only.

## Rejected first idea

"Can three orthonormal bases distinguish all pure states in dimension 4?" was open in Eur. Phys. J. D 69, 179 (2015). The preprint arXiv:2607.27719 (2026) states a proof that four bases are needed. The idea was dropped.
