# Duplicate check (28 December 2026)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
| --- | --- | --- |
| `data/commons_founding.json` (founding problems and accepted PC-9xxxx proposals) | 11,605 records read | downloaded 15:24 UTC |
| `data/commons.json` | 85 problems | downloaded 15:24 UTC |
| `data/commons_contributions.json` | 8,056 records read | downloaded 15:24 UTC |
| GitHub issues, open and closed, titles and bodies | 11,946 items, numbers up to 12145 | downloaded 14:17 to 14:44 UTC |
| GitHub issues changed since 14:00 UTC | 84 items, numbers up to 12163 | downloaded about 16:00 UTC |
| `hmyuuu/OP` proposals, local clone | OP-0008 to op-0065 | searched for "Dicke", then titles read |

The first issue list comes from the local snapshot made for op-0065 on the same day. Some issue numbers are absent from the API. Issue comments were not downloaded. All files were searched offline with regular expressions. Three queries were repeated with the live GitHub search and gave no result: "Dicke settings", "fidelity local settings", "tensor rank measurement".

## Queries

Counts are matching records in all files together. One problem can match more than once.

| Query | Matches |
| --- | --- |
| DOI or arXiv number of Tóth 2009, Gühne 2007, Zhou 2019 | 1: issue 555, an ultracold-atom problem that lists arXiv:0706.2432 with another topic |
| DOI or arXiv number of the two six-photon experiments (PRL 103, 020503 and 020504), and of Michałek et al. | 0 |
| arXiv 2609.37442, 2609.33094 | 0 |
| "Dicke" | 156, none on settings for a fidelity |
| "Dicke" near "fidelity", "settings" or "projector" | 16, see below |
| "fewest / minimum / how many / number of ... settings" | 56, see below |
| "local settings", "collective settings" | 9, Bell tests and tomography |
| "fidelity estimation", "fidelity of a ... state" | 10, none on the number of settings |
| "permutationally invariant tomography" | 0 |
| "Waring" | 0 |
| "tensor rank" | 25, see below |

## Nearest neighbours

| Item | Why it is different |
| --- | --- |
| Issue 12087 = op-0061, verification of W states at the separable limit | Spectral gap of a random test for a W state. It does not count the settings that determine a fidelity |
| Issue 3721 = PC-90528, Pauli settings for overlapping tomography | Covers all k-body Pauli words of all states with Pauli axes only. Here one projector is the target and the axes are free |
| Issue 11397 = op-0054, two-qubit marginals of three qubits | Entangled bases, all marginals of all states |
| Issue 3386 = PC-90388, unitary settings on $L^2(\mathbb R)$ | Identification of pure states of a continuous system |
| Issue 1680 = PC-90150, Pauli settings for graph states | Verification with a gap above 1/2 |
| op-0053, op-0059, op-0051, OP-0037 | Outcomes or Pauli measurements for state identification and estimation |
| PC-2573, PC-3842 | Feedback preparation of Dicke states. The target fidelity is a control goal |
| PC-15824 | Fidelity data that determine a process fidelity |
| PC-4232, PC-3082, PC-3083 | Circuits that prepare Dicke and W states |
| Problem 7 (tensor rank of physics algebras) | Rank of multiplication tables such as su(3) and octonions |
| OP-0035, OP-0042, OP-0044 | Joint measurability of noisy observables |

No topic on the brief's exclusion list asks for the number of local settings that determine a fidelity.

## Literature status

| Search | Outcome |
| --- | --- |
| Settings for the projector on D(6,3), 2009 to 2026 | Always 21. Two preprints of September 2026 still use this decomposition method (21 settings for six photons, 29 for eight) |
| Fewer settings for a fidelity **bound** or a witness | Known with 2 or 3 settings (Tóth et al. 2009 and arXiv:2210.03048). These do not give the exact fidelity |
| Lower bound for D(6,3) | Only the general bound of Zhou et al. 2019, which is 1 here |
| Real rank of this special sextic | No result found |

**Solved candidates that were rejected first**

- Three bases for all pure states in dimension 4: a preprint of 2026 (arXiv:2607.27719) reports the solution.
- Settings for the W-state fidelity: I found a short proof that $2N-1$ is optimal (`sources.md`, Section 6).

## Limits

This is a dated negative result. A paper that uses other words can be missed. In particular, a paper on real tensor rank could contain the answer under a different name. Repeat the check immediately before any submission.
