# PC-6290 · Revision and verification log

## 2026-12-23 · Submission #4458

Worked on copies in the chat workspace. All eight source files covered by the original checksum manifest matched their recorded SHA-256 digests. No submission or comment was posted.

### Review and changes

* Read [Kapustin et al., §5.2](https://arxiv.org/pdf/1406.7329v2#page=10), [Guo et al., Theorem 14 and (7.11)–(7.12)](https://arxiv.org/pdf/1812.11959v1#page=43), their [definition (3.16)](https://arxiv.org/pdf/1812.11959v1#page=13), and [Brumfiel–Morgan, §3](https://arxiv.org/pdf/1803.08147v1#page=15) and [§6.1](https://arxiv.org/pdf/1803.08147v1#page=31). Compared the known generators, spin evaluations and product law with the formulas in the proof.
* Compared [Ning et al., Eq. (37)](https://arxiv.org/pdf/2512.25069v1#page=13) with [their Fig. 8 example](https://arxiv.org/pdf/2512.25069v1#page=16). Checked the listed directed pairs and both loop parities separately from the reversal search.
* Stated the character and layer assumptions up front. Separated the continuum product evaluation from the conditional microscopic trace calculation for both surface groups.
* Retained the three-skeleton square. Section 3 now gives the common face coordinates, normal bundle, relative section perturbation, stable lift and bordism argument. Added an independent local transport computation.

### Exact replay

Used Python 3.14.7 with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS set to 1. Ran `python3 -B -IS -W error verify_all.py` twice in separate processes, sequentially. Both exited 0 with empty stderr and identical 1,560-byte stdout. Saved the first run verbatim in [verification_output.txt](verification_output.txt).

SHA-256 of the transcript is `f30314845c5fee8495f77bc6de209c00c699fd2006a1389e8f31e5c186800628`.

| Separate invocation | Exit | Observed failure |
| --- | --- | --- |
| `--negative-control` | 1 | Literal last pair violates parity at decoration mask 8 |
| `--split-control` | 1 | None of 256 cochains solves the split equation |
| `-O` | 1 | Optimized execution rejected |
| `-OO` | 1 | Optimized execution rejected |

The successful run covers 80 local frame and transport cases, both Fig. 8 matchings with all four symmetry inputs, 256 local moves, 1,024 five-simplex patterns, 32 antiunitary words on both paths and the remaining finite checks in the transcript. The code performs no microscopic sewing or global transversality test. The manuscript remains a partial result.
