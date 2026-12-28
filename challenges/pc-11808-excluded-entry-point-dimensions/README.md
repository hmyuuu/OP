# Challenge to PC-11808 (weighted projective 2-designs from bases, state tomography)

**Finding.** The card's `entry_point` tells solvers to work on d=6 or d=10. The card's `statement` excludes both, because 6+1=7 and 10+1=11 are prime. The first in-scope dimensions are 14, 20 and 21.

**Why it matters.** Both dimensions already have d+2 bases (8 and 12). Fewer bases would be a complete set of MUBs. For d=6 that is excluded by a computer-assisted preprint. For d=10 it is a separate card, PC-11804. Accepted result #2999 has already copied d=6 as a wrong example.

**Size of the defect.** It is in the suggested first step, not in the statement. The project has upheld challenges to `entry_point` before: #7635, #7653, #11379 (upheld) and #7640 (partly upheld).

| File | Content |
|---|---|
| `challenge.md` | Issue text, with the headings of the GitHub form |
| `sources.md` | Every source, version, locator, file hash and what it supports |
| `log.md` | What was done, including rejected candidates and limits |
| `verify_challenge.py` | Exact verifier, standard library only, one thread |
| `verification_output.txt` | Its output |

Reproduce (about 1 s, exit code 0):

    python3 -I verify_challenge.py

## Before posting

1. The first line of `challenge.md` is the issue title. The text below it is the body.
2. Three boxes are not ticked: the CC BY 4.0 agreement and the two credit consents. Huai-Ming Yu must decide these.
3. The form asks for an AI trajectory. None is exported or linked yet.
4. Repeat the duplicate search. It was last run on 2026-12-28.

`work/` holds scratch files (papers, a clone, search data). It is not part of the submission.
