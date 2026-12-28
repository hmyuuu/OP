# Log (2026-12-28)

1. Read `BRIEF.md`. Cloned `physics-commons` and downloaded the public card data (11,329 Founding Collection cards).
2. Screened cards on quantum information, estimation, metrology, measurement, control and tomography. Left out every problem on the brief's exclusion list.
3. Recomputed some card claims. These agreed with the cards, so they gave no challenge:
   - PC-1409: local bound 3, by enumeration.
   - PC-5964 and PC-5965: quantum Fisher information coefficient, 0.4102 at n=80 against 0.41.
   - PC-90162: s_k = 3, 17, 99, 449 for k = 1 to 4.
   - About 20 other cards were checked by hand only.
4. Compared `entry_point` lines with statements. PC-11808 contradicts itself.
5. Kept one fallback, PC-1420: a blind guess can meet its receiver test when the Helstrom error is near 1/2. Dropped it, because it is close to the earlier PC-12691 challenge.
6. Read the relevant parts of the four papers in `sources.md`. All agree that d=6 and d=10 are not open cases of this problem.
7. Checked the live card on the website and on GitHub. The text is unchanged.
8. Found the same wrong example, d=6, in the listed result, issue text and review reply of #2999.
9. Duplicate screen on GitHub, all states. Terms: PC-11808, 11808, weighted projective 2-design, orthonormal bases 2-design, Roy Scott, McConnell Gross, "d=6 or d=10", entry point. No challenge on PC-11808 was found. Searched the title, body and comments of #2999, #3041, #3243, #3301, #3483, #3543, #3920, #4053 and #4274 for the terms "entry point", "d=6", "d=10", "out of scope" and "PC-11808". No report of this defect was found.
10. Found a differentially 1-uniform map Z_14 → Z_20 with a short random backtracking search (about 9 s). It gives a 21-basis design in d=14. This matches the known count and is not a new result.
11. Wrote and ran `verify_challenge.py`: all checks passed, exit code 0, about 1 s, one thread. Its seven negative controls were all rejected as intended.

**Not done**

- Nothing was posted online.
- The no-four-MUBs certificates for d=6 were not re-run.
- The d=20 and d=21 designs of #3243 were not recomputed.
- No AI trajectory was exported.
