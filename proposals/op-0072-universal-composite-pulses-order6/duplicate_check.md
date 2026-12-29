# Duplicate screening — OP-0072

Result: **no duplicate found.** Screened 28 December 2026, 20:43–21:06 UTC (29 December local time). Read-only. Nothing was posted.

Topic: shortest universal composite pulse that inverts a qubit and cancels every pulse error through order 6.

## 1. Data that was searched

| Source | Content | Size |
|---|---|---|
| Physics Commons catalog, `data/commons_founding.json` | full problem cards, including `PC-90xxx` community problems | 11,360 problem records |
| Community data, `data/commons_contributions.json` | community problems and solutions | 1,286 problems, 6,866 solutions |
| GitHub issues and pull requests, open and closed | titles and full bodies from the REST API | 12,141 items (12,136 issues, 5 pull requests), up to #12340 |
| Newer GitHub issues | titles #12341–#12343, read by hand | 3, unrelated |

The repository clone was at commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc`. The issue download is complete: GitHub reported 12,136 issues in total. Issue comments were not downloaded.

## 2. Local text searches

Case-insensitive `grep -E` over every full record. The numbers count distinct records.

| Pattern | Catalog | Contributions | Issues |
|---|---|---|---|
| `1403\.1201\|113\.043001` (source 1) | 0 | 0 | 0 |
| `2002\.08321\|101\.013827` (source 2) | 1 | 1 | 0 |
| `1609\.09416\|118\.133202` (source 3) | 0 | 0 | 0 |
| `2612\.18435\|2604\.21594` (recent preprints) | 0 | 0 | 0 |
| `Genov` | 0 | 0 | 1 |
| `Halfmann\|Schraft` | 0 | 0 | 0 |
| `Vitanov` | 3 | 3 | 7 |
| `Tycko\|Levitt` | 1 | 1 | 3 |
| `composite[ -]pulse\|composite sequence` | 3 | 5 | 4 |
| `universal(ly robust)? .{0,40}(pulse\|sequence)` | 8 | 6 | 13 |
| `population inversion` | 3 | 1 | 1 |
| `number of pulses\|pulse count\|fewest pulses` | 6 | 4 | 9 |
| `pulse sequence` | 8 | 6 | 9 |
| `robust (control\|pulse)` | 1 | 1 | 5 |
| `dynamical decoupling` | 3 | 1 | 3 |

I read the titles of all hits. I opened the closest ones, listed in section 4. The one `Genov` hit is a turbulence solution (#8390).

## 3. Live GitHub searches

Search API, repository `OpenRSI-Foundation/physics-commons`, all states.

| Query | Hits |
|---|---|
| `universal composite pulse` | 3: #1443, #125, #9028 |
| `composite pulse` | 11: #12140, #1443, #6007, #3712, #4816, #7107, #5313, #11480, #125, #9028, #178 |
| `Genov Vitanov` | 0 |
| `1403.1201` | 0 |
| `2002.08321` | 0 |
| `1609.09416` | 0 |
| `pulse error order inversion` | 11: #11812, #12109, #969, #7107, #11087, #11571, #102, #853, #2032, #1836, #3391 |

## 4. Closest items and why they differ

| Item | Its question | Difference |
|---|---|---|
| #12140 (our OP-0064) | Pulses per order for a $\pi/2$ rotation with amplitude error only | One known error type and correcting pulses of nominal angle $2\pi$. It asks for a limit. Here the error is arbitrary, the target is inversion, and one finite length is asked. |
| #12053 (our OP-0060) | Fastest second-order NOT gate under detuning | Continuous control and total time, not a count of identical pulses. |
| #11416 (our OP-0055) and #12109 (our OP-0062) | Fewest intervals for dynamical decoupling | Ideal pulses and an unknown bath. Here the pulses themselves are wrong. |
| PC-91241 (issue #11064) | Loss rate of stacks of retarders over a frequency band | Known retardance, free thicknesses, asymptotic rate. It cites source 2 only as background. |
| PC-90399 (issue #1443) | Shaped pulses for slice selection | Numerical design over a fixed range of offsets and field strengths. "Universal" there means a full rotation. |
| PC-91022 (issue #9028) | Shortest rolling path of a sphere for a robust half-turn | Continuous path and one error parameter. |
| PC-90469 (issue #3689) | Fewest exchange pulses for a CNOT | Exact gate with perfect pulses. |

None asks for the shortest universal inversion sequence at any order.

## 5. Topics already used in this project

The list in `BRIEF.md` was compared by topic. The nearest entries are OP-0060 and OP-0064. Their differences are given above.

## 6. Candidate dropped during screening

My first candidate was the most incompatible set of five qubit measurements. **PC-12419** ("Extremal measurement incompatibility under depolarizing noise") already covers it. So I dropped it.
