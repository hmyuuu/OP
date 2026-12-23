# PC-6525 verification log

## Original submission · 2026-12-21

The original submission reviewed the ghost-imaging benchmark and two theoretical references and forecast a nominal residual product near 0.1714. Its selection, moment and statistical claims are superseded by this revision.

## Revision 1 · 2026-12-23

- Inspected the supplied submission and the problem statement archived in its trace. Worked on copies only. All original files listed in the source SHA256SUMS matched the manifest after revision. No online publication or new experimental data.
- Derived the restricted floor and checked a fixed-gate LHS false positive. Added explicit slot, gate, multiple-hit, no-report and diagnostic subtraction rules.
- Constructed the normalized pair state and compatible common filters. The input pupil compensation changes its normalization. The conservative transmission bound exceeds 10% **conditional on that input branch**. Verified detector scales, covariance and all gain corners.
- Replaced the assumed null moment cap with a trusted electron tail calculation and a bounded cost. Added the rate gate, calibration error allocation, conditional clean power and separate population proofs for both cosine scores. Removed unsupported source combinations and earlier auxiliary tail claims.

## Local replay

Used CPython 3.14.7, one process per run, sequentially, with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`.

| Invocation | Observed result |
|---|---|
| `python3 -B -IS -W error verify_all.py` twice | Both exited 0. Five expected rejections per run. Empty stderr. Both stdout streams and `verification_output.txt` were identical, 1,970 bytes each. |
| `python3 -B -IS -W error -O verify_all.py` | Exited 1 with the optimization guard. |
| `python3 -B -IS -W error -OO verify_all.py` | Exited 1 with the same guard. |

| File | SHA-256 |
|---|---|
| `verify_all.py` | `ae440240bef1b46193a743c62659c0f5b0198f75f6b6c749a6203c1910a31754` |
| `verification_output.txt` | `1555c6788ca65ac7571bad94acaf9c181ffdfab36084412a78b7767f50e610c6` |

The replay checks arithmetic and synthetic controls. Experimentally verifying the trusted filters, reporting mechanism, calibration coverage and pair rates remains open.
