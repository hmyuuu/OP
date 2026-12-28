# Activity log (redacted)

28 December 2026. All computation ran on one thread. Nothing was posted online.

1. Read the task brief and the rules on earlier challenges.
2. Downloaded the public catalog and the list of existing challenge issues. Removed cards that already had a challenge.
3. Screened quantum-information, sensing, measurement and control cards. Recomputed selected constants and compared quoted numbers with the cited papers.
4. Dropped several leads. The covering-array values on PC-90528 were already better than the public tables. The 0.41 N² coefficient on PC-5964 agreed with a direct calculation. The better rate for PC-90327 was already recorded as a solution.
5. Read PC-15463. Its values 1/6 and 1/15 did not match "about 2/d^2", so the photon cost was checked in arXiv:2505.16816.
6. Found in Table I, the introduction and Protocol III.3 that odd dimensions use d − 1 photons. Found the correct count on PC-15936.
7. Read the minimum-photon statement in arXiv:2401.15066, the qutrit rates in arXiv:1906.09697 and the table in arXiv:2509.18756.
8. Read accepted solutions #7405 and #6941. Confirmed that neither corrects the statement of PC-15463.
9. Wrote `verify_challenge.py`. The first run failed an assertion because the script had left out the bin permutation in step 2 of Protocol III.3. After adding it, all checks passed.
10. Repeated the duplicate search in all issue states. No challenge on this card was found.
11. Ran the script twice and compared the outputs.

AI assistance: Claude (claude-opus-5-6) did the screening, source reading, programming and drafting.
