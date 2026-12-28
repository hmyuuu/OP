# CHAL-0039: PC-15105 lists a settled case as open

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

PC-15105 asks when the Damski–Życzkowski set of p+1 mutually unbiased bases in C^p ⊗ C^q can be extended.
The record gives (3,5), D = 15, as an open example. Its entry point tells solvers to start there.
This case is settled: no fifth basis exists.

| Evidence for D = 15 | Date | Strength |
|---|---|---|
| Quantum 10, 2051, Sec. 6.10 | 2026-04-01 | peer reviewed, one sentence, no proof shown |
| Posing paper arXiv:2611.18232, p. 4 | v1 2026-11-13 | background remark |
| Zenodo 24803795, Theorem 1 | 2026-12-03 | full proof, not peer reviewed |
| Accepted Commons result #4057 | 2026-12-21 | read, not re-run |
| Proof in `challenge.md` | this work | exact, hand-checkable, finite facts checked by script |

D = 22, 34 and 38 also follow, but only if accepted result #3427 stands. We did not re-run it.

## Run

    OMP_NUM_THREADS=1 python3 -I -B verify_challenge.py

Standard library only. About 6 s. Exit code 0. Output is in `verification_output.txt`.

## Known limits of the script

- Control D6 is vacuous: its `or` clause is always true. Do not count it. Controls D1 to D5 are real.
- The script does not check that the two omitted bases are characters of each other. The proof covers this by hand (step 2).
- The planned fix for both points was blocked by the permission check of the agent session. The script is unchanged since its first run.

## Files

`challenge.md` (issue text), `sources.md`, `log.md`, `verify_challenge.py`, `verification_output.txt`.
`repo/` and `work/` hold downloads and scratch files. They are not part of the submission.

## Before posting

Nothing was posted. The two credit consent boxes are left empty for Huai-Ming Yu to decide.
