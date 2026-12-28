# Sources

All pages were opened on 2026-12-28.

## The card

- Site data: https://openrsi.foundation/openrsi-physics/data/commons_founding.json, generated 2026-12-24T09:56:37Z, fetched twice.
- Page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-16115
- Status "partially_resolved", type "numerical_bound", last checked 2026-12-19.
- Challenged sentences: "The noisy three-qubit W state, the equal superposition of the three one-excitation basis states, gives ε\*(m) ≤ √3/(D+√3) for m ≥ 3 by using extra qubits in a product state and projecting them back onto that state. This upper bound has the same exponential rate as the original GHZ upper bound 2/(D+2)."
- Entry point: "Numerically compute the exact full-separability threshold for the worst-case four-qubit pure state and test whether W-type states beat GHZ-type states."
- The card cites arXiv:2210.10054 with the locator "Sec. 3.1, three-qubit states".

## Papers

| Source | Read | What it supports |
|---|---|---|
| Ohst, Yu, Gühne, Nguyen, SciPost Phys. 16, 063 (2024), arXiv:2210.10054v4 | Full text | Table 1 (Sec. 3.3): W (4 qubits) lower 0.0926, upper 0.0926\*; GHZ (4 qubits) upper 1/9; W (5 qubits) lower 0.046956. Eq. (4) defines the threshold as the pure-state weight. The caption says an asterisk marks a bound known to be tight. |
| Girardin, Brunner, Kriváchy, Phys. Rev. Research 4, 023238 (2022), arXiv:2112.08055v5 | Full text | Table II: 4-qubit W, full separability, previous bound 0.093\*, credited to reference [63], Chen and Jiang. The caption says an asterisk marks an exact bound. |
| Chen, Jiang, Phys. Rev. A 101, 012308 (2020) | Abstract only | "The criterion is necessary and sufficient for noisy W states of three, four, and five qubits." Also reports a necessary and sufficient criterion for generalized noisy four-qubit Dicke states. |
| Chen, Ma, Gühne, Severini, Phys. Rev. Lett. 109, 200503 (2012), arXiv:1207.2889v2 | Full text | Three-qubit W is entangled for p > √3/(8+√3) ≈ 0.178. The card's m = 3 value is correct. |
| Gurvits, Barnum, Phys. Rev. A 72, 032322 (2005), arXiv:quant-ph/0409095v4 | Sec. VI | Pseudopure-state setting and the 6^(−m/2) guarantee. |
| Zhou, Ge, Huang, Jiang, Chen, Quantum Inf. Process. 21, 76 (2022), doi:10.1007/s11128-021-03392-7 | **Not opened** (publisher returned error 503). Crossref metadata only. | Origin that Ohst et al. name for 0.0926. Not listed as a source in the draft. |

Publication dates come from Crossref.

## Duplicate search

Repository: OpenRSI-Foundation/physics-commons, issues, all states.

- Full dump of 11,578 issues and pull requests, searched for "16115" in titles and bodies. The relevant hit was #8137. Two other hits were digit strings inside unrelated text (#7432, #169).
- GitHub search, titles, bodies and comments, for "16115" and "pseudopure": only #8137.
- GitHub search for "2210.10054": none. For "four-qubit W": #11530, on Schmidt number of isotropic states, unrelated.
- The separability solutions #2833 and #4673 were also listed. They belong to PC-12852, on the separable ball, and are not reports against PC-16115.

#8137 is an accepted partial solution by DTitovAI. It improves the exponential rate. It does not report that the listed constant is out of date.

PC-16115 is not in the exclusion list in the brief.
