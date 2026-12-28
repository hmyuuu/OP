# Sources (checked 28 December 2026)

Bibliographic data for every DOI below was read from Crossref. "Opened" says what was actually read.

## Primary journal source

**Z. Li, Y.-G. Han, H.-F. Sun, J. Shang, H. Zhu, "Verification of phased Dicke states", Physical Review A 103, 022601 (3 February 2021).** DOI [10.1103/PhysRevA.103.022601](https://doi.org/10.1103/PhysRevA.103.022601).

- Opened: the DOI resolves to the article page at journals.aps.org. The abstract and the citation metadata were read there. Secs. I-III, V, VII and IX were read in arXiv:2004.06873v2 (10 February 2021). The typeset journal PDF was not opened.
- Abstract, on the journal page: "This is the only optimal protocol known for multipartite nonstabilizer states." It refers to antisymmetric basis states, not to W states.
- Sec. VII B, arXiv version: "For quantum states with GME, it is extremely difficult to construct optimal verification protocols under LOCC".
- Sec. V, Eq. (61): upper bound (9 - 3 sqrt 2)/7 = 0.6796 for n = 3, for LOCC or separable measurements.
- Sec. V, Eqs. (62)-(72): three tests with probabilities 1/8, 5/8, 1/4 and, after symmetrization, gap 5/8. The verifier rebuilds this.
- Role: gives the unknown optimum that motivates the problem. It does not state the all-n question.

## Other sources used in the proposal

| Source | Opened | Use |
| --- | --- | --- |
| Z. Li, H. Zhu, Quantum 10, 2011 (4 March 2026), DOI [10.22331/q-2026-03-04-2011](https://doi.org/10.22331/q-2026-03-04-2011) | arXiv:2506.19809, Appendices A.2 and E.3; Eqs. (A14), (E2)-(E4) | Reproduces the W-state gaps of Li et al. (2021) as benchmarks. Its own W-state gaps are in Fig. 18 only. They were not digitized |
| H. Cha, J. Lee, Zenodo [23453521](https://zenodo.org/records/23453521) (18 October 2026) | Full PDF | Constant gap c_n/(1+c_n). Not peer reviewed. An earlier Zenodo version exists |
| K. Wang, M. Hayashi, Phys. Rev. A 100, 032315 (2019), DOI [10.1103/PhysRevA.100.032315](https://doi.org/10.1103/PhysRevA.100.032315) | Crossref record only | Two-qubit optimum 1/(1 + s0 s1), quoted through Li et al. (2021) |

## Read for the openness check, not cited in the proposal

| Source | Finding |
| --- | --- |
| Y.-C. Liu et al., Phys. Rev. Applied 12, 044020 (2019), arXiv:1904.01979 | First Dicke-state protocols; gap 1/3 for n = 3 and 1/(n-1) for n >= 4, as reproduced in the 2022 review |
| X.-D. Yu, J. Shang, O. Gühne, Adv. Quantum Technol. 5, 2100126 (2022), arXiv:2109.10805 | Review. The section on W and Dicke states gives no optimum |
| arXiv:2208.01083, arXiv:2412.19540, arXiv:2507.11180 | Searched for W-state results. Homogeneous, GHZ-W subspace and experimental W3 protocols. The W3 gaps stated there (3/13 and 1/2) are below 5/8 |
| D. Bao et al., Physica A 639, 129681 (2024), DOI [10.1016/j.physa.2024.129681](https://doi.org/10.1016/j.physa.2024.129681) | **Full text not accessible.** The abstract (read on IDEAS/RePEc) describes four adaptive tests with numerically optimized probabilities, then a symmetrized version. It gives no gap value and no proof of optimality. The bound proved in the proposal limits it to 0.63398 |
| H. Cha, Zenodo 20919575 (June 2026) | Uses two-qubit measurements, so it is not LOCC between single qubits |
| Dangniam, Han, Zhu, Phys. Rev. Research 2, 043323 (2020); arXiv:2612.17315 (December 2026) | Stabilizer states only |
| OpenAlex list of works citing the primary source (44 recorded) | Titles screened. None announces an optimal W-state protocol |

## Statements without a published source

These were derived or computed for this proposal:

- the bound s_n/(1 + s_n) as a limit on the verification gap, and the separable operator that reaches it;
- the protocols for small n and their certified gaps.

The inequality behind the bound was published by the proposer in Physics Commons issue 11827, for the white-noise tolerance of W states. That issue does not treat verification or LOCC.
