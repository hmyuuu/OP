# Audit log

**28 December 2026.** Read-only research and local computation. Nothing was posted.

## Selection

Read the brief and excluded its listed problems. Also removed problems that already appear in a `[Challenge]` issue title. Screened quantum information, estimation, metrology, measurement, control and tomography cards, with their `best_known` text where present.

Main candidates that were dropped:

| Problem | Reason |
| --- | --- |
| PC-90335 | The upper bound 0.765197 is loose, but accepted submission #3298 already lowers it to 1/2 |
| PC-90528 | The upper bounds 85 and 604 are better than the public covering array table, which has 86 and 619 |
| PC-90327 | The quoted weight-two rate matches arXiv:2410.22295. Open challenge #11383 covers its citations |
| PC-90421, PC-90453 | Recomputed the quoted numbers. All agree |
| PC-14806 | Repeats the 0.1623 threshold already challenged in PC-14807 |

PC-14962 was selected because its defect is exact and the cited source settles it.

## Evidence checks

1. Summed the printed table for each setting. The result is 2 for every $p$.
2. Computed the CHSH value of the printed table. It is $4+4p$, against the stated $2+2p$.
3. Read Eq. (24) in the source text and on the rendered page. Its entries are half the printed ones.
4. Rebuilt the corrected table from the PR box and the eight deterministic strategies.
5. Recovered the published one-way threshold 0.318 from the corrected table.
6. Considered other readings. The printed values are normalized as $P(b|a,x,y)$ or as probabilities of the event $a\oplus b=xy$ and its complement. The statement writes $P_p(a,b|x,y)$ and decomposes it as a joint distribution, so neither reading rescues it.

## Duplicate checks

Searched issues in `OpenRSI-Foundation/physics-commons` in all states on 28 December 2026.

| Query | Relevant results |
| --- | --- |
| `PC-14962`, `PC-014962`, `14962` | none |
| `Secret-key distillation Bell limit` | none |
| `no-signalling secret key` | none |
| `Scarani secrecy extraction` | none |
| `"quant-ph/0606197"` | none |
| `isotropic CHSH` | #4320, a solution for PC-8718 |
| `advantage distillation` | #228 and #2941, unrelated |

A filtered list of up to 400 recent issues with the challenge label had no entry for this problem. The catalogue and contribution files show no solution or revision for it.

## Computation

One process, Python standard library, exact rational and integer arithmetic. The first draft of the verifier used needlessly large integer powers and was stopped. The final version uses the least common multiple as exponent and runs in about 0.1 s. All 13 checks pass, including five negative controls.

This log is a summary, not a session export.
