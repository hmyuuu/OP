# PC-2313 · Redacted audit record

28 December 2026, Asia/Taipei. Selected technical actions and results from the AI-assisted audit. Public sources were read only. No issue, comment or submission was posted.

## Selection

Read the supplied brief first. Filtered the public Physics Commons index to skip the excluded identifiers and avoid estimation, metrology and control. Used the full public card text for the candidate checks. This was a targeted screen, with a detailed audit of PC-2313.

| Check | Result |
|---|---|
| State tomography, PC-90299 | [Theorem 1](https://arxiv.org/pdf/2601.04444#page=2) uses nonadaptive Pauli product bases. The pure-state fidelity conversion used on the card is consistent. |
| Process fidelity, PC-15823 | [Theorem 3](https://arxiv.org/pdf/1805.04491#page=5) gives the same mean-error coefficient. |
| POVM compatibility, PC-90342 | [Eq. (16) and the conjecture following Eq. (17)](https://arxiv.org/pdf/2304.08548#page=3) distinguish the projective threshold from the conjecture for general POVMs. |
| Bell nonlocality, PC-3110 | [Issue #2960](https://github.com/OpenRSI-Foundation/physics-commons/issues/2960) had already raised the [distillable-state result](https://arxiv.org/pdf/2612.24527#page=2) for this card and the maintainer acknowledged it. Excluded as overlapping. |
| Entropy inequality, PC-2313 | PC-296 records a refutation of the very conjecture that PC-2313 still labels open. Selected for primary-source verification. |

## Card and paper checks

1. `github_fetch_file` on `OpenRSI-Foundation/physics-commons` read `problems/index.csv` and `.github/ISSUE_TEMPLATE/challenge-problem.yml`. The index row for PC-2313 gave `partially_resolved`. The template has ten fields.
2. `github_fetch_file` on `OpenRSI-Foundation/openrsi-physics` at `23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23` read `commons/p/PC-002313/index.html`, `data/commons/p/115.json` and `commons/p/PC-000296/index.html`. Lines 61–64 of PC-2313 show the statement, open status and special case. Line 64 of PC-296 credits the counterexample. The live PC-2313 page independently returned the same open-status sentence and check date. A second repository read still matched the pinned HTML.
3. `web.run` opened the versioned PDFs and searched for `Conjecture 6` and `Claim 4`. Compared the sign and all three conditionals. Transcribed the six masses from p. 11 of the second paper, keeping its variable order for input. Checked dates against the arXiv histories, Springer and the two DOI records. The exact version dates and the prior public application precede the last-check date. The later maintainer comment and extension document credit only.
4. `github_fetch` on `/issues/68/comments` and `/issues/3103/comments` confirmed that the first discussion records the result on PC-296 and the second accepts an extension on PC-2313. Neither applies a correction to PC-2313's open status.

## Duplicate check

Used `github_search_issues` in `OpenRSI-Foundation/physics-commons` with `is:issue`. The unfiltered search covers `state=all`. Repeated the identifier and challenge checks separately with `state=open` and `state=closed`.

| Query terms | Open | Closed |
|---|---:|---:|
| `"PC-2313"` | 0 | 3 |
| `"PC-2313" "[Challenge]"` | 0 | 0 |
| `"PC-002313" "[Challenge]"` | 0 | 0 |
| `label:"type:challenge" "Linden-Winter"` | 0 | 0 |
| `label:"type:challenge" "Romashchenko" in:title,body,comments` | 0 | 0 |

The three matches are #3103 (extension), #3102 (companion work on PC-2304) and #2401 (review of issue number 2313, for PC-90185). Searching `"1207.5742"` returned #68. The numeric-only challenge search `label:"type:challenge" "2313"` returned #8316, an unrelated article number. A final all-state search for the identifier plus the challenge tag returned zero. No prior challenge or applied status fix for this defect was located.

## Local verification

Ran `python3 -I -B -S verify_challenge.py` with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. The first structural check caught a reversal in the test of which bit is fixed in each branch. Checked the raw atom table and corrected that test. The table itself was unchanged. In card order $D=0$ fixes $A=0$, and $D=1$ fixes $B=0$.

For a marginal probability $a+be$ with $`a>0`$, the quadratic and cubic coefficients of $-(a+be)\ln(a+be)$ are $-b^2/(2a)$ and $b^3/(6a^2)$. For $a=0$, the entire contribution is $-be\ln b-be\ln e$. The script retains both terms. All constant, linear and logarithmic coefficients cancel exactly. The quadratic and cubic coefficient pairs in nats are $(2,4)$ for $g$, $(0,4)$ for both $x$ and $y$, and $(0,0)$ for $z$. Conditional independence gives $z=0$ identically.

Five direct evaluations in bits agree with the closed forms. At $e=1/1024$ the ratio $g/(x+y)$ is approximately 256.499674. See `verification_output.txt` for the full run. The analytic bound in `challenge.md` covers all finite coefficients.
