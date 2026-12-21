# OP-0025 · Infection time in modified bootstrap percolation

The proposal asks whether the third coefficient in the logarithm of the time to infect the origin converges to a constant strictly larger than the local prediction. This is [Conjecture 8.2 of Hartarsky, Maura and Teixeira](https://arxiv.org/pdf/2612.27602v1#page=62). The first two terms and a bounded interval for the third are known.

## Review the draft

- [proposal.md](proposal.md) contains the issue title on line one and the Physics Commons form fields below it.
- [sources.md](sources.md) maps the statement and the rescaled bound to the primary PDF.
- [log.md](log.md) records the literature search, the full-text catalogue checks, the GitHub searches and the closest match.
- [verify_all.py](verify_all.py) and [verification_output.txt](verification_output.txt) contain the offline checks and their unedited output.

The two catalogues both reference the source paper in [PC-90518, issue #3868](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868). That problem varies the density of permanently blocked sites and asks about eventual occupation. The present question fixes a lattice without blocked sites and asks about the time of occupation. No duplicate surfaced in the 21 December 2026 search.

## Reproduce the checks

Run in the directory containing the six files with Python 3. Only the standard library and the draft are needed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
```

A successful run exits with code 0. Each `REJECT` line is an expected rejection of a deliberately damaged input. Passing an alternate draft as the final argument checks it against the same form and mathematical transcription. The program exits nonzero for an invalid draft or an unexpectedly accepted control. It does not use the internet.

The checker bounds the constants with rational arithmetic, checks the endpoint algebra, and enumerates the 13-site neighbourhood that determines the first two time steps. It also compares the full and single-seed dynamics on small squares. For instance, place one infection in each column of a four-by-four square, in rows 2, 1, 4 and 3 respectively. Two diagonal pairs fill separate two-by-two patches. These can merge under the full rule, but each single-seed run stalls in one patch. This finite example illustrates the distinction. It cannot establish the asymptotic conjecture.

## Release state

The scientific proposal is ready for review. The proposer name and affiliation are placeholders. The confirmation and credit boxes remain unsigned for the actual contributor. The research log records searches and checks and is not a session export. No issue, upload or external message was sent.
