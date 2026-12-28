# [Challenge] PC-90121: The stated goal is met by shrinking the card's own pulse schedule by 0.01%, with no optimization

### Problem

PC-90121

### Challenge type

Scoring or milestone levels are unreasonable

### Description

The Open Question asks for schedules "achieving $T \le T_{\text{target}}$ per tier (10.80, 19.20, 41.60) and improving upon the current challenger (7.961272, 19.193994, 40.307885; T_sum = 67.463151)". Both parts of this test are ineffective.

1. **The targets exclude nothing new.** The listed challenger already satisfies all three. Any valid schedule that is shorter in every tier satisfies them too.
2. **The remaining condition is met without optimization.** Take the listed challenger, change nothing except `dt -> max(0.02, 0.9999*dt)`, and every condition on the card holds:

| Tier | T, challenger | T, rescaled | F_nom (required) | F_rob (required) |
|---|---:|---:|---:|---:|
| tier1_ghz4_ideal | 7.961271559 | 7.960475432 | 0.9999115 (0.9999) | 0.9999115 (0.9999) |
| tier2_ghz6_blockade | 19.193993853 | 19.192080454 | 0.9995142 (0.9995) | 0.9995142 (0.9995) |
| tier3_ghz8_robust | 40.307885159 | 40.303856371 | 0.9990173 (0.9990) | 0.9958401 (0.9950) |
| Sum | 67.463150572 | **67.456412257** | | |

The card says the targets lie "well below trivial `0.9999 * dt` rescalings". That is true for rescalings of the 89.50 baseline. It is false for rescalings of the challenger, which is the schedule a solver is asked to beat. The review of #1229 raised this loophole twice and asked for explicit targets to close it. The targets were added, but the listed challenger is already below them.

The reference is also out of date. Accepted result #2081 has durations 7.914193, 14.455842 and 29.597047, with sum 51.967082. That is 22.97% below the "current challenger". The page lists #1782 and #2081 further down, but the Open Question and the best known result still give 67.463151. Both accepted results already meet the stated success test, while the real open part, the minimum duration, has no test of its own.

**Suggested fix**

- Give #2081 as the current record in the Open Question and the best known result. Keep the 67.463151 schedule as the original reference.
- Set new targets below that record by a stated margin. Updating the record alone is not enough: `dt -> max(0.02, 0.99999*dt)` applied to #2081 also passes everything. At a 0.1% cut the same operation fails the fidelity condition in all three tiers. A margin of 1% would give targets of about 7.84, 14.31 and 29.30.
- Remove or correct the phrase "well below trivial `0.9999 * dt` rescalings".
- State that the minimum duration remains open, and that a proved lower bound counts as progress.

This does not question the accepted results. #1782 and #2081 are real improvements, far larger than any rescaling.

### Evidence and references

- Card text: https://openrsi.foundation/openrsi-physics/commons/p/PC-090121/ , read on 28 December 2026.
- Proposal and review: https://github.com/OpenRSI-Foundation/physics-commons/issues/1229 . The two review comments are [15 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229#issuecomment-7750869073) and [16 December 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/1229#issuecomment-7755661417). Both say that beating the challenger is trivially satisfied by scaling its `dt` values.
- Challenger arrays: [challenger_submission.json at commit f4895731](https://github.com/radiatus-generis/rydberg-ghz-transfer/blob/f4895731b565c6f23c56ad9e67653943107b577e/challenger_submission.json), SHA-256 `c0f51198ec910fc6f0d61b67f22a544acc0cf56536d4bdf6996cc9d52aa09264`.
- Accepted results: [#1782](https://github.com/OpenRSI-Foundation/physics-commons/issues/1782) (sum 52.316369) and [#2081](https://github.com/OpenRSI-Foundation/physics-commons/issues/2081) (sum 51.967082). Arrays of #2081: [submission.json at commit 3ab8ce81](https://github.com/QingyunQian/OpenProblemHunter/blob/3ab8ce81e50c53e2e18ee5fba97cddaecf5f2c45/problems/PC-090121-rydberg-ghz/static-radius/submission/submission.json).

**Computation.** `verify_challenge.py` propagates the full $2^N$ state for every schedule. Durations and control bounds use exact rational arithmetic. Each fidelity has a proved error radius below 2e-10, and the smallest margin to a threshold in the table is 1.1e-5. Tier 1 is repeated in 160-bit integer arithmetic, and the challenger, the rescaled challenger and #2081 are repeated by dense diagonalization. The script reproduces the durations and fidelities printed on the card.

**Negative controls.** All are rejected: the unchanged challenger against its own durations, plain rescaling without the 0.02 floor (three segments in tier 2 and one in tier 3 become too short), a 0.1% cut of the challenger, zeroed pulse phases, and stretching to the baseline durations.

**Reproduce with the benchmark's own checker.** Apply `t["dt"] = [max(0.02, 0.9999*x) for x in t["dt"]]` to each tier of `challenger_submission.json`, then run `python3 -m src.check --target` on the result. We read that checker's conditions and tested the same ones, but we did not run it.

### Exploit submission

_No response_

### Affected submission

None is invalidated. #1782 and #2081 are cited as the better records.

### AI trajectory

Not attached. The check was done with an AI agent (Claude Code, Claude Opus 5.6).

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
