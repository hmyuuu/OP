# Duplicate check

**Result: no duplicate found.** Checked 29 December 2026, issue list refreshed about 05:18 UTC.

## What was searched

| Collection | Size | Method |
|---|---|---|
| Physics Commons catalog, `problems/index.json` (generated 2026-12-27T04:24:48Z) | 11,272 entries | regular-expression search over every field, including titles, summaries and source links |
| GitHub issues of `OpenRSI-Foundation/physics-commons`, open and closed | 13,056 items (13,049 issues and 7 pull requests), highest number 13263 | full download by the REST API, then regular-expression search over title and body |

Issue comments were not searched. The catalog index holds one-line summaries, not full statements.

## Searches for this proposal

Searches ignore case. Counts are catalog entries / GitHub items.

| Pattern | Hits | Reading |
|---|---|---|
| `2204\.03029\|PhysRevA\.106\.052423` | 0 / 0 | main source |
| `1103\.0480\|physleta\.2011\.08\.002` | 0 / 0 | original task |
| `2405\.11202\|PhysRevA\.110\.042422` | 0 / 0 | indefinite order follow-up |
| `0810\.1732\|0912\.0195\|PhysRevA\.81\.032324` | 0 / 0 | learning of unitaries |
| `2610\.36972` | 0 / 0 | latest related preprint |
| `1809\.10751\|s00220-020-03884` | 0 / 3 | #4060, #3050, #1824: nonlocal computation and localization, different questions |
| `Lewandowska\|Kukulski\|Pawela\|Puchala\|Puchała` | 0 / 7 | #4882, #2735, #2434, #1995, #1679, #1441, #400: other papers or topics |
| `Bisio\|Perinotti\|Sedl[aá]k` | 0 / 4 | #2974, #1775, #74, #71: quantum switch, loss estimation, reconstruction |
| `von neumann measurement` | 0 / 1 | #11305: key distribution |
| `storage.and.retrieval` | 0 / 0 | name of the task |
| `port.based` | 0 / 6 | #10333, #5836, #4060, #2314, #1035, #1003: Majorana spectroscopy and nonlocal computation |
| `(learn\|reproduc\|replicat\|clon\|program)[a-z]*.{0,40}(unknown )?(quantum )?measurement` | 13 / 21 | listed titles read; none asks to reproduce an unknown measurement |
| `unknown.{0,20}(measurement\|instrument\|detector\|observable)` | 0 / 2 | #7777, #5511: gravitational-wave data, quasiclassical histories |
| `measurement learning\|quantum learning` | 1 / 6 | PC-1414 and tomography or testing of states |
| `unitary (estimation\|learning)\|learning (an )?unknown unitar` | 0 / 0 | neighbouring task |
| `detector tomography\|measurement tomography` | 0 / 0 | neighbouring task |
| `programmable (measurement\|quantum)` | 0 / 3 | #13170, #7806, #1229: unrelated |
| `qutrit` | 19 / 236 | all catalog titles and the 25 newest issue titles read; nearest items below |

## Nearest items and why they differ

| Item | Its question | Difference |
|---|---|---|
| #11002 / PC-91231 | How many calls transpose an unknown qutrit **gate** exactly? | exact gate transformation, not learning a measurement |
| #12293 | Can twelve expectation values identify every qutrit gate? | number of observables, no reproduction and no limit in $N$ |
| #11306 / PC-91293 | Fewest outcomes of an optimal measurement of three identical qutrits | state estimation at fixed copy number |
| #12448 | Tilted spins for sending a direction | product states carry the direction; no black box |
| PC-1425 | Controllers that imitate classical processing of measurement results | different object |

## Topics in `BRIEF.md`

I read the full list, OP-0008 to OP-0079. None is about learning or reproducing an unknown measurement. The nearest are OP-0048 (gate transpose calls), OP-0051 (three-qutrit estimation), OP-0070 (qutrit gate tomography) and OP-0073 (quantum orienteering). They differ as shown above. The brief gives no title for OP-0030 and OP-0031, so I could not compare those two by name.

## Other candidates screened in the same session

| Candidate | Why dropped |
|---|---|
| Tightness of the Nagaoka bound for two parameters | covered by PC-90531, #3778, #5344, #10748 |
| Do three bases distinguish all pure states in dimension 4? | a 2026 preprint is reported to answer it |
| Linear-optical Bell measurement with two ancilla photons | already Problem 80 |
| Fastest global Rydberg CZ gate | already Problem 101 |
