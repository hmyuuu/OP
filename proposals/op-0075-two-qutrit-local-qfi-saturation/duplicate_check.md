# Duplicate check

Date: 29 December 2026. All access was read-only. Nothing was posted.

**Result: no duplicate found.** No catalog entry and no issue asks if local measurements without communication reach the quantum Cramér–Rao bound for bipartite pure states.

## 1. What was searched

| Data | Records | How |
|---|---|---|
| Website catalog, full statements and sources | 11,470 | `data/commons_founding.json` and `data/commons.json` from openrsi.foundation |
| Repository catalog index | 11,272 | `problems/index.json`, commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc` |
| GitHub issues, titles and bodies | 12,308 (2,068 open, 10,240 closed) | `gh issue list --state all --limit 30000`, issues #1 to #12512 |

Just after the download, the GitHub search count was 12,328 issues. So up to 20 issues may be missing from the local copy. The five live searches in Section 3 also cover them.

A first download stopped at a limit of 5,000 issues. It was replaced by the full download above. All counts below use the full download.

## 2. Pattern search

Case-insensitive regular expressions on the full text of each record. The columns are the numbers of matching records.

| Pattern | Website | Index | Issues |
|---|---|---|---|
| `1809\.06017` | 1 | 1 | 1 |
| `ab71f8` | 0 | 0 | 0 |
| `2310\.00285` | 0 | 0 | 0 |
| `111\.022436` | 0 | 0 | 0 |
| `Sisi Zhou` | 0 | 0 | 2 |
| `Chang-Ling Zou\|C\.-L\. Zou` | 0 | 0 | 0 |
| `Jia-Xuan Liu\|J\.-X\. Liu\|Hai-Long Shi\|Sixia Yu` | 0 | 0 | 0 |
| `QCRB` | 1 | 0 | 1 |
| `Cram.{1,8}r.{1,3}Rao` | 14 | 1 | 40 |
| `quantum Fisher information` | 29 | 3 | 35 |
| `local measurements?.{0,80}(Fisher\|metrolog\|Cram)` | 0 | 0 | 0 |
| `(Fisher\|metrolog\|Cram.{1,8}r).{0,80}(LOCC\|classical communication\|local measurement)` | 1 | 0 | 0 |
| `without (classical )?communication` | 5 | 1 | 2 |
| `non-?adaptive.{0,60}(measurement\|metrolog\|sensing)` | 4 | 0 | 4 |
| `two.qutrit.{0,60}(measure\|metrolog\|estimat\|sens)` | 3 | 0 | 5 |
| `hollowi[sz]` | 0 | 0 | 0 |
| `simultaneous(ly)? zero.diagonal\|zero.diagonal bas[ie]s` | 0 | 0 | 0 |
| `separable measurement\|product measurement` | 9 | 1 | 9 |
| `Zhou.{0,40}Zou.{0,40}Jiang` | 0 | 0 | 0 |
| `distributed (quantum )?sens(ing\|or)` | 0 | 0 | 0 |
| `communication.{0,80}(Fisher\|metrolog\|quantum estimation)` | 1 | 0 | 1 |
| `(Fisher\|metrolog).{0,80}product (basis\|bases\|measurement)` | 0 | 0 | 0 |
| `qutrit.{0,80}(Fisher\|metrolog)` | 0 | 0 | 1 |

For all patterns with 10 or fewer hits per column, the titles were read. For the two larger sets, `Cram.{1,8}r.{1,3}Rao` and `quantum Fisher information`, all website and issue titles were also read. The 80 "New problem" and "Newly posed problem" issues on quantum measurement, tomography or estimation were also read by title.

## 3. Live GitHub issue searches

`gh search issues --repo OpenRSI-Foundation/physics-commons`

| Query | Hits |
|---|---|
| Cramér-Rao local measurement | 0 |
| 1809.06017 | 1 (#6627, a solution of PC-7824) |
| quantum limit without communication | 0 |
| two qutrits Fisher information | 0 |
| LOCC metrology | 0 |

## 4. Nearest records and why they differ

| Record | Topic | Difference |
|---|---|---|
| PC-7824, #6627, #12257, #12307 | adaptive linear optics and photon counting for the phase quantum Fisher information | It cites source [1] for its LOCC theorem. The mixer can depend on earlier clicks, so there is feed-forward. The states are photon states. Our question forbids communication and is about two qutrits. |
| PC-90916, #7906, #8879 | radical-pair magnetometer and the Cramér–Rao bound | One fixed two-outcome readout. No local measurement of two parties. |
| PC-90531, #3778 | gap between the most informative and the Nagaoka–Hayashi bound | Several parameters and mixed states. Our question has one parameter and a pure state. |
| PC-91205, #10787 | Nagaoka–Hayashi to Holevo ratio for four qutrit parameters | A ratio of two bounds for one qutrit. No locality condition. |
| PC-91223, #10946 | two-qutrit elegant joint measurement | A joint measurement in a network. No Fisher information. |
| PC-90312, #2889 | LOCC discrimination of maximally entangled states | State discrimination with communication. |
| #10817 (OP-0034) | largest quantum Fisher information of PPT states | It optimizes the probe, not the measurement. |

## 5. Topics in `BRIEF.md`

The list OP-0008 to OP-0074 was compared by title. `BRIEF.md` gives no title for OP-0030 and OP-0031, so these two could not be compared. The nearest topics are these:

- **OP-0032, OP-0036:** Holevo and Nagaoka–Hayashi bounds.
- **OP-0034:** quantum Fisher information of PPT states.
- **OP-0046:** two-qutrit elegant joint measurement.
- **OP-0049:** stellar interferometry with passive optics.
- **OP-0073:** direction sensing with tilted spins.

None of them asks when local measurements without communication are optimal.

## 6. Candidate that was dropped

The first idea was: "Can three orthonormal bases identify every pure state in dimension 4?" It is stated as open in Carmeli et al. (2015). A 2026 preprint, arXiv:2607.27719, reports that three bases are not enough. So this idea was dropped.
