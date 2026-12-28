# Work log (28 December 2026)

1. Read `BRIEF.md`. Listed the 34 excluded problems and checked them against the public folder `hmyuuu/OP/challenges`.
2. Downloaded the live problem list (11,329 problems) and the public issues. About 1,170 problems already have a challenge issue. I excluded them.
3. Read the statements of unchallenged quantum problems, with metrology, tomography, measurement and control first. Checked numbers by hand or script. These held up and were dropped:
   - PC-5965: the coefficient 0.41 N² is π²/24 ≈ 0.411 for ideal superradiant pulses.
   - PC-1409 and PC-11108: brute force gives the stated local bounds 3 and 7.
   - PC-3752: the 81% and 5/9 figures are right. PC-7724: the 2(d−1)/(3d−2) threshold is right.
   - PC-90332 (81/100), PC-91208 (equality case), PC-90342 (threshold formula), PC-10272 (γ ranges) and PC-12899 (eigenvalues): all right.
4. Compared quantitative `settled` lines with arXiv abstracts. PC-311 stood out: the line says three settings and the cited abstract says two.
5. Read v1 and v2 of arXiv:2610.06604. The line matches v1. Version 2 moved the result to two settings.
6. Read arXiv:2609.10508. It recovers the correlator (TLM) criterion, not the full set with marginals.
7. Found issue #2141, which reports v2 against PC-2373. It was upheld and applied there. PC-311 is not mentioned.
8. Derived two exact certificates that are not in the paper: the sum of squares with value −1/8, and the rational contraction bounds 1/4 + 2/3 = 11/12.
9. Wrote and ran `verify_challenge.py`. Offline and `--live` both exit 0. A copy with a corrupted probability table fails its checks and exits 1.

## Duplicate screen

- Repository `OpenRSI-Foundation/physics-commons`, all states, up to issue #12090.
- Searched titles and bodies for PC-311, both arXiv ids, "information causality", both author names and "three binary settings". Ran GitHub search as well.
- Issues naming PC-311 in the title: #1 (verifier) and #7838 (solution). Neither reports this line.
- No open or closed challenge concerns PC-311.
- 199 issue numbers below #12088 do not exist publicly (GitHub returns 404). All other numbers were read.

## Limits

- IC for all protocols rests on Theorem 2 and Corollary 2 of a preprint. I checked its hypothesis exactly and its conclusion only on small one-copy protocols.
- A scan for cited papers revised after an entry was last checked was partly blocked by arXiv rate limits (HTTP 429). It was exploratory and supports no claim here.
- The topic is quantum information theory (Bell correlations), not metrology. No metrology candidate I checked had a defect that held up.
- Only public data was read. Nothing was posted.
