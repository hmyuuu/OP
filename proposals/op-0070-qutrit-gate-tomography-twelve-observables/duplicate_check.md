# Duplicate and novelty check

Date: 29 December 2026. Nothing was posted online.

## 1. OpenRSI-Foundation/physics-commons

**Data.** I downloaded the public catalogue `problems/index.json` (11,272 entries) and all issues through the GitHub API, open and closed (12,052 records, pull requests included). I searched titles, summaries and issue bodies locally with regular expressions. I also ran GitHub issue searches.

| Search | Result |
|---|---|
| `interactive observable`, `Gutoski`, `1309.0840`, `1404.2877`, `012110` | No related problem. `Gutoski` occurs in three issue bodies, none with a title on this topic. |
| `Kech`, `1503.00506`, `unitary orbit`, `Bob-unitary` | Body matches only. No title on identifying gates. |
| `process tomography` | Issue bodies of #12181, #12150, #7738 only. They ask about unitary designs and gate certification. |
| `gate tomography`, `gate set tomography` | None |
| `unitary channel`, `unknown gate`, `unknown unitary` | #11002 and #11824 ask how many calls transpose a qutrit gate. A different question. |
| `identify every gate`, `expectation values identify` | None |
| `Stiefel`, `non-immersion`, embedding of `PU` or `SU` | None |
| `tomography` (all titles) | State tomography, shadow tomography, neutrino and mantle tomography. None on gates. |

**Closest entries.**

| Entry | Difference |
|---|---|
| #12249, six local settings for pure states of three qubits | Unknown state, not gate. Counts local settings. |
| #11386, 26 rank-one outcomes for pure states of three qubits | Unknown state. Counts outcomes of one measurement. |
| #11397, bases for two-qubit marginals | Unknown state, partial information. |
| #10881, Pauli measurements, pure against mixed states | Unknown state, Pauli observables only. |
| #11002, transposing an unknown qutrit gate | Builds another gate from calls. Nothing is identified. |
| #12181, exact qutrit 2-designs | Averages over a set of gates. |

## 2. Exclusion list in `BRIEF.md`

I compared the problem with OP-0008 to OP-0069. The tomography proposals are OP-0037, OP-0053, OP-0054, OP-0059, OP-0066 and OP-0069. All of them concern states. OP-0048 concerns gates but asks for transposition. None asks how many numbers identify a gate.

## 3. Literature

| Source | What it settles | What it leaves open |
|---|---|---|
| Gutoski and Johnston 2014 | 6 for a qubit, 26 for a qutrit, 17 for generic observables | The minimum |
| Kech, Vrana and Wolf 2015 | 15 for a qutrit | The minimum |
| Baldwin, Kalev and Deutsch 2014 | 12 outcomes for almost every qutrit gate | Every gate |
| Heinosaari, Mazzarella and Wolf 2013 | The pure-state problem | Gates |

Web searches covered unitary process tomography, unitary channels with prior information, informationally complete measurements for gates, embeddings of $PU(3)$, and phase retrieval for unitary matrices, with a focus on 2025 and 2026. An arXiv API query on abstracts covered "unitary channel" and "unitary gates" combined with "minimal number", "informationally complete", "uniquely determine" and "expectation values". I also looked at the papers that Semantic Scholar lists as citing Kech, Vrana and Wolf. Its citation lists for the papers of Gutoski and Johnston and of Baldwin et al. came back empty, so I could not check those two.

Recent papers on unitary tomography, for example [arXiv:2609.38145](https://arxiv.org/abs/2609.38145), [arXiv:2609.36127](https://arxiv.org/abs/2609.36127) and [arXiv:2612.11096](https://arxiv.org/abs/2612.11096), count uses of the gate for a given error. That is a different quantity. I read only their search summaries.

I found no paper that gives $N(3)$, or a qutrit bound below 15. A result under other terms could have been missed.

## 4. Ideas that I dropped

- **Pairwise overlaps and antidistinguishability of five or more states.** The question is open in *Quantum* **9**, 1622 (2025), but preprints from 2026 now claim the case of five states.
- **Accessible information of two mixed states.** Recent preprints claim a proof in every finite dimension.
- **A pair of unbiased bases with no third basis in dimension seven.** Already PC-11818.
- **Three maximally entangled states and LOCC.** Already PC-90312 and PC-90339.
- **"Can 14 observables identify every qutrit gate?"** This was my first version. I then found the proof for 14, so the question moved to 12.
