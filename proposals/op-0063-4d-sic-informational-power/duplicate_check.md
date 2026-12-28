# Duplicate check (28 December 2026)

Result: **no duplicate found.**

## Data searched

| Source | Size | Snapshot |
| --- | --- | --- |
| `data/commons_founding.json` (founding problems and accepted PC-9xxxx proposals) | 11,344 problems | generated 2026-12-24T09:56:37Z, downloaded 12:50 UTC |
| `data/commons.json` (own problems) | 85 problems | live file, 12:50 UTC |
| `data/commons_contributions.json` | full text: 1,270 problem and 6,642 solution entries | live file, 12:50 UTC |
| GitHub issues, `state=all`, titles and bodies | 11,919 items, numbers 1 to 12118 | downloaded 13:03 to 13:05 UTC |
| GitHub issues 12119 to 12121, titles | 3 items | read at 13:07 UTC |
| `hmyuuu/OP` proposals | 40 folders, OP-0008 to op-0062 | live listing, screened by title |

199 issue numbers up to 12118 are absent from the API (deleted, moved or never public). They could not be searched.

All files were searched offline with regular expressions. The main terms were repeated with the live GitHub search API at 13:07 UTC. Issue comments were not downloaded.

## Queries

Counts are matching records. One problem can match more than once.

| Query | Catalogs | Issues |
| --- | --- | --- |
| DOI 10.1088/1751-8113/47/23/235302, arXiv 1402.0602 | 0 | 0 |
| DOI 10.1088/1751-8113/47/44/445301, arXiv 1405.0052 | 0 | 0 |
| DOI 10.1103/PhysRevA.94.012122, arXiv 1512.01735 | 0 | 0 |
| DOI 10.1007/s11128-015-1157-z, arXiv 1402.0375 | 0 | 0 |
| DOIs 10.1103/PhysRevA.90.052311, .92.012328, .83.062304, arXiv 1504.04429 | 0 | 0 |
| Szymusiak, Słomczyński | 0 | 0 |
| Dall'Arno, Buscemi | 4, unrelated | 1, unrelated |
| "informational power" | 2, see below | 0 (1 in live search: 4781) |
| "accessible information" | 2, unrelated | 2 (6 in live search), see below |
| "SIC-POVM", "symmetric informationally", "SIC" | 48, many are silicon carbide | 47, see below |
| "Hoggar", "Hesse SIC" | 7, see below | 14, see below |
| output, measurement or Shannon entropy near "POVM" or "measurement" | 1, unrelated | 0 |
| "quantum pyramid" | 0 | 0 |
| "minimum entropy" near "pure state" or "measurement" | not run | 0 |
| "minimum entropy", "minimal entropy" | 9, unrelated | not run |
| "Wehrl" | not run | 2, unrelated |
| "equiangular" | not run | 11, see below |

No issue mentions a quantum SIC together with "entropy", "information gain" or "mutual information" in a way that asks for this minimum. A combined search for these terms returned no issue.

## Nearest neighbours

| Item | Why it is different |
| --- | --- |
| PC-90002 / issue 246, Zauner's conjecture | Asks whether SICs exist in every dimension. Here the SIC is given |
| PC-90047 / issue 824 and PC-90053 / issue 939, most non-projective measurement in dimensions 3 and 4 | Ask how much noise makes a measurement projectively simulable. No entropy or input state |
| PC-3662, PC-9503, PC-9504, PC-10978 | Simulation of measurements by projective ones |
| PC-90950 | Cyclicity of Clifford orbits |
| PC-15825 | Certification bounds for equiangular rays |
| PC-90564, minimum stabilizer purity of two five-level systems | Another functional and another system |
| PC-90007, "informational power" in monitored fermions | Many-body charge sharpening |
| Issue 2373, strong data locking | A channel capacity question, not the entropy of one fixed measurement |
| Issue 11306 = op-0051, op-0059 | Fewest outcomes of an optimal estimation measurement |
| op-0050, qutrit random access code; OP-0042, qutrit MUB incompatibility | Other tasks, other measurements, dimension 3 |

No topic on the brief's exclusion list asks for the informational power or the minimum output entropy of a measurement.
