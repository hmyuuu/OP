# Duplicate check (29 December 2026, local time)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
|---|---|---|
| `data/commons_founding.json` | 11,361 records read | downloaded 28 December, 17:00 UTC |
| `data/commons_contributions.json` | 1,287 records read | downloaded 28 December, 17:00 UTC |
| `data/commons.json` | 85 problems | downloaded 28 December, 17:00 UTC |
| GitHub issues, open and closed, titles and bodies | 11,946 items | local snapshot made for op-0065 on 28 December |
| GitHub issues changed since 28 December, 13:30 UTC | 149 items, numbers up to 12171 | downloaded 28 December, 17:00 UTC |
| `hmyuuu/OP` proposals | OP-0008 to op-0066 | exclusion list in the brief; notes of op-0057 read in part |

Some issue numbers are absent from the API. Issue comments were not downloaded. The files were searched offline with regular expressions.

## Queries

| Query | Matches |
|---|---|
| "anticoherent", "anticoherence" | 1: issue 11773 = op-0057 |
| DOI or arXiv number of the three cited papers | 0 |
| "rotosensor", "unknown axis" | 1: issue 11773 |
| "anticlique" | see PC-862 below; none about spin operators |
| "numerical range" | 14, none about spin operators of one spin |
| spin $j$ or 11/2 near "subspace" or "code" | 0 |
| "subspace" or "code" near "zero mean spin", "spin expectation", "angular-momentum error" | 0 |
| "largest dimension", "maximal subspace", "subspace dimension" | 27, see below |
| "Majorana constellation / stellar / representation" | 4, only issue 11773 is about spin states |
| Live GitHub search: "anticoherent subspace", "spin subspace expectation", "rotation sensing subspace" | 0 |
| Live GitHub search: "anticoherent" | 1: issue 11773 |

## Nearest neighbours

| Item | Why it is different |
|---|---|
| Issue 11773 = op-0057, spin-9/2 state with isotropic moments through order 3 | One pure state, order 3. Here: a subspace, order 1, another spin |
| op-0056, note in its record | It mentions a dropped candidate on two-dimensional **second-order** subspaces at spins 4 and 9/2. It was not proposed. Order and dimension differ |
| op-0047, spin-4 quantum protractor | One state for rotations about a known set of axes |
| op-0058, spin squeezing for half-integer spin | Convexity of a squeezing bound |
| PC-273, guaranteed subspace dimension for arbitrary errors | Worst case over all error sets. Here the errors are the three spin operators and the answer depends on their algebra |
| PC-862, quantum Turán number (closest in form) | It asks which rank is **guaranteed** for every operator system of a given dimension. For four operators on $\mathbb C^{12}$ its formula guarantees rank 3 only. It does not ask for the maximum of the spin operators, and it does not decide rank 5 |
| PC-90135, PC-90892, issue 1794 | Permutation-invariant and two-mode loss codes that correct errors with a given distance |

## Literature status

| Search | Outcome |
|---|---|
| Largest first-order anticoherent subspace | Bound ⌊j⌋ and numerical values in *Phys. Rev. A* 111, 022435. Value ⌊s+1⌋ in *J. Math. Phys.* 58, 062107, which contradicts the bound |
| Papers of 2026 | arXiv:2606.04681 calls the general scaling unknown. No exact values |
| Linear programming bounds for a single spin | No result for this question found |
| Zenodo notes of December 2026 (records 25124919, 25147679, 25124915, 25119301) | Search results describe second-order subspaces, spin-5/2 mixed probes and single pure states. Zenodo removed all four on 18 December 2026 (reason given: spam). **The full text could not be read** |
| "Quantum anticlique" of the spin operators | No result for this question found |

## Candidates rejected first

| Candidate | Reason |
|---|---|
| Overlap threshold for excluding one of five pure states (*Quantum* 9, 1622) | Open in the paper, but a Zenodo note of 30 November 2026 reports that the bound is sharp at five and not at six (seen only in search results) |
| Narrowing six pure states to four candidates | A Zenodo note of December 2026 reports the sharp value (seen only in search results) |
| Local discrimination of three maximally entangled states | Duplicate of PC-90312 and PC-90339 |
| Four-dimensional anticoherent subspace at spin 4 | I found a proof that it does not exist (`sources.md`, Section 3) |

## Limits

This is a dated negative result. A paper that uses other words can be missed, for example "isotropic subspace" or "error-detecting spin code". The four removed Zenodo notes could not be read. Repeat the check immediately before posting.
