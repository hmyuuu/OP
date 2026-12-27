# CHAL-0020 audit log

This is a redacted summary of the AI-assisted work on 27 December 2026 UTC (28 December in Taipei). It records the public queries, decisions and checks. No full session transcript is included.

## Screening

- Read `BRIEF.md` first. Filtered the public index and full catalogue by the exclusions before selecting cards for review. Screened quantum estimation, sensing, thermometry, Hamiltonian routing, state transfer and open-system control. Used one computational thread throughout.
- Fetched the Physics Commons form and index through GitHub. The full catalogue was too large for the web viewer, so a read-only HTTP request saved the public data in the chat workspace. The audit used the statement, sources, checked date and existing community results.
- Set aside PC-3840 because the card already documents the normalization correction. For PC-90121, the public verifier uses the listed Rabi phase convention and averages the two static errors as specified. No verifier defect was established.
- For PC-2920, checked the radar review directly in the downloaded PDF and inspected the joint range–velocity lidar paper. The joint performance figure alone does not establish a matching delay-only record. No record-line challenge was pursued.

## Wording and experiment

- By 18:27 UTC, reviewed the solution and comments on #6635 and the separate calibration decision on #4750. The open question for the listing was whether mere resource matching could distinguish better processing of the same data from a better probe.
- Selected two frequency bins with the same photon numbers, losses and observation time in both experiments. A Kerr phase before the first split makes the input entangled. Keeping the vacuum loss outputs in the probability calculation gives a phase of unit modulus for each complete count tuple. The detected distributions therefore agree.
- Used a pooled count difference and a frequency-weighted count difference. Both estimates have unit local derivative. Their variances differ by $v/(45s^2)$. Bounding the weighted estimate's bias using the cubic sine remainder proves the strict difference over a full rectangle of delay and loss parameters.
- At 18:28 UTC, checked the current GitHub listing against a pinned copy and searched issues in both states. The query results and comment links are in [sources.md](sources.md). A further title search with `"PC-2920" "[Challenge]" in:title` returned no match. A commit search for `PC-2920` in the catalogue and site repositories found no matching commit message. The current statement retains the wording in question.
- At 18:29 UTC, independently expanded the two-arm optical paths using Gaussian integers, traced out the loss modes and checked the observed probabilities against the conditional multinomial law. Both bins passed for each input number from 0 through 10. The two-frequency phase point was $x=2\arctan(1/10)$. The analytic argument, independent of this check, is exact in every sector.
- At 18:30 UTC, verified equality of the public JSON statement and the pinned GitHub statement. The SHA-256 of the UTF-8 statement without a trailing newline was `a422ce6b6b6acc35ebe73465e0a125e7c3d0b82faab729318a135b9003cad4f6`.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_challenge.py
```

The saved [output](verification_output.txt) gives the exact lower bound $203933/11059200$ on the normalized MSE difference. The analytic check uses all outcomes. There was no random sampling, no use of hidden evaluation material and no external submission.
