# PC-6544 · Revision and verification log

## 2026-12-23 · Submission #4453 · pc-intake:revision-1

Copied the five editable artifacts into a separate workspace and added `REVISION_NOTES.md`. Compared the eight source entries against their original `SHA256SUMS`. All matched after the edits. No online actions were taken.

### Scope of the source check

The source package provides the original figure coordinates, proof, verifier, transcript, references and a trace with prior paper extracts and PDF landmark checks. The revision used those materials and the supplied review. The original PDFs and the full S16 and S19 supplement pages were unavailable. The detailed YAO findings are from the review. The calculation uses the same plotted energy unit for all S19B states and scales all state allowances with that unit. Its ratio requires no assumed count of formula units per cell.

The earlier 2026-12-21 package records the following PDF SHA-256 values. They identify the versions used for the earlier optional landmark check. I did not repeat that check in this revision.

```text
574db17d27292e4c90da2c7f1eb6d7a355d1ad03633b83905a46ea9a40ebf13e  jiang.pdf
3085e9885723a04ef7d03d3c423ed80caa1bc13ed4ca14ffbea3163ae0b8648d  puphal.pdf
dd02f7fe4a117eff73d37357f4ad8022aa1fde782641b072ee3dc7dc86f9b8f5  zhao.pdf
```

### Changes

1. Separated the Fermi-referenced mean gap, hopping comparison and compressed fixed-trace positivity threshold. Corrected the old strict mean bound of 0.376594 eV to the exact 827/2196 eV. Verified the reviewer's reversal, replaced the earlier generic matrix control with tests bracketing the actual cap and documented continuous coverage. Removed the separate 40 GPa transfer estimate because the listed sources did not document its model inputs.
2. Recomputed the quartic ratio from full angle and energy intervals. The old 10.57° and 16.56° one-sided bounds held for central readings only. The conservative bounds still exceed 3.10 and 1.17. Distinguished the tilt proxy, rotation comparison and layer-resolved evidence.
3. Corrected the former area-change label to square-equivalent linear strain. Added the interpolation hypothesis, both lattice conventions, the normal component of the pressure tensor, finite buckling in the possible bulk superconducting phase and the adverse YAO example.

### Verification

Python 3.14.7, single thread, standard library only. The recorded run used

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
set -o pipefail
python3 -B -IS -W error verify_all.py > verification_output.txt
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
```

Both runs succeeded with identical bytes (53 lines, 3,740 bytes). Invocations adding `-O` and `-OO` each exited 1 with `Refusing optimized execution (-O or -OO).` The verifier contains no `assert` statements.

The seven controls rejected an SLAO match, a constant effective quartic, the 0.20 eV hopping ordering, a uniform 0.113 eV lift, a uniform 13.3% cut, the PSD witness just below the critical cap and strict obstruction just above it. Two in-memory changes to the reversal control confirmed that accepting the false claim or failing for the wrong reason both abort the verifier.

A separate 48-digit decimal check used $8t^2=(U-L)^2-(2Q-L-U)^2$ across 729 grid points in the three panels. It reproduced the hopping enclosures, and a separate compressed-panel grid reproduced the cost minima at all three caps. The independently evaluated critical cap was 0.2253783083487200 eV. These are cross-checks. The continuous bounds follow from the argument in [proof.md](proof.md).

```text
b95978afb02553c6af78e20caa8dfb18f2002f63c1cf3cb0cc0f8349ab355a33  verify_all.py
b2ee1c738c745b778a7c1d11561b8af9ea356e77b20d918a442c41a506f9c20a  verification_output.txt
```
