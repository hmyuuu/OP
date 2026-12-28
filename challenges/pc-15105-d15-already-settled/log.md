# Work log, 2026-12-28 (UTC+8)

1. Read BRIEF.md. Cloned the public repository. Downloaded the live problem list (11,344 problems).
2. Downloaded all 1,250 challenge issues through the REST endpoint. The first download stopped at the 1,000-item cap and was replaced.
3. Selected 287 unchallenged quantum measurement, metrology, control, Bell, entanglement and tomography problems. Removed the exclusion list and key-distribution problems. Read the statements.
4. Tested candidates and dropped them because the record was right:
   - PC-11108: a linear program gives the stated bound S = 7.
   - PC-1409: enumeration gives the stated local bound 3.
   - PC-8221: the saturating points span a facet for N = 3, 4, 5, as stated.
   - PC-90528: the listed upper bounds 85 and 604 are below the archived Colbourn tables (89 and 645).
   - Hand checks of constants in PC-14450, 15106, 10277, 12899, 90332, 90453, 7724 and others found no error.
5. Compared the records on mutually unbiased bases. PC-15105 lists D = 15 as open. PC-11817 and PC-6341 cite results for it.
6. Opened the primary PDFs. Found the D = 15 sentence in the Quantum review and in both versions of the posing paper.
   The 2017 PRA paper does not state the four-basis check for D = 15. The challenge says so.
7. Wrote the exact proof for D = 15, after reading Zenodo 24803795. The structure is credited to it.
8. Wrote verify_challenge.py. It passed on the first run (exit 0, about 6 s).
9. Review of the script found two weak points: control D6 is vacuous, and one sub-fact of step 2 is not checked.
   The command to fix them was blocked by the session's automatic permission check. The same command also contained
   replays of the verifiers of #3427 and #4057, so those were not run. No other route was tried for either.
   The written proof was extended so that it does not need the missing sub-check.
10. Duplicate screen, all states: searches for 15105, Damski, 1611.08962, PC-11817 and unextendible, plus a scan of all
    challenge bodies. No challenge on PC-15105. Nearest: #7646 on PC-5142, about D = 10.
    The check report on #9488 already mentions the D = 15 literature sentence. The challenge discloses this.
11. Nothing was posted online.
