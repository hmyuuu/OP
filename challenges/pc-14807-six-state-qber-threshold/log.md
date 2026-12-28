# Redacted activity log · CHAL-0027

Work done on 2026-12-28 by Claude Opus 5.6 in Claude Code. This is a curated account, not a raw session export. It omits private session data and machine paths. All computation was single-threaded.

1. **Brief and rules.** Read the brief, the workspace rules, the challenge form and one earlier challenge for layout.
2. **Catalog.** The local founding catalog was truncated, so the live JSON was downloaded (11,287 records). Listed existing challenges and removed those problem numbers from the screen.
3. **Screening.** Read about 70 cards on tomography, measurement, steering, Bell tests, metrology, thermometry, control, key distribution and channel capacity. Checked numerical claims by hand or by a short calculation. Examples that turned out consistent:
   - PC-11709: the axis entropy 1.41109 and the lower value 1.41042 were reproduced numerically.
   - PC-10272: the γ ranges follow from the quoted eigenvalue criteria.
   - PC-15823: the simplex and SIC cases of the attaining mixture agree with the formula.
   - PC-90332: probability 81/100 and trace distance √(47/1728) are correct.
4. **Lead.** For PC-14807, computed when Eve's measured channel is less noisy than Bob's. The condition is a cubic with root 0.162435. The card prints 0.1623 as an upper bound.
5. **Sources.** Opened both versions of the PRL preprint, the longer PRA paper, the symmetric-extension paper and the Kern–Renes paper. The PRL prints 0.1623 and the PRA prints 0.163.
6. **Strengthening.** A different measurement by Eve might have rescued 0.1623. Bounded all per-copy measurements with the SLD quantum Fisher information. The best guess attains that bound, so none can.
7. **Verifier.** Wrote `verify_challenge.py`. The first run stopped at an assertion because the expected fraction for f(0.1623) had been entered as a guess. Replaced it with the computed value −148678633/250000000000. No other check changed. The script then passed under two Python versions with identical output.
8. **Mutation tests.** Replacing the card's value by 0.163, and altering Eve's bias formula, each made the script fail. Running with `-O` is refused.
9. **Overlap.** Searched open and closed issues by problem number, values, authors and topic. Found no report of this defect. See `sources.md`.
10. **Release.** Wrote the draft and supporting files. Posted nothing online. License and credit boxes are left for the contributor.
