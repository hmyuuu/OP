# Where to look for the propargyl cation’s lowest excited singlet

**Partial Result · PC-10496 / PC-010496**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

A new EOM-CCSD calculation favors **a lower singlet origin near 10.97 eV binding energy**. It gives a singlet term of **2.268 eV** above the ionic ground state, compared with the [published assignment of 2.683 eV, p. 1525](https://cosmicchemist.com/wp-content/uploads/2019/03/acs.jpca_.8b11809.pdf). The independently computed lower triplet term is 1.798–1.805 eV across the two local bend models, close to the assigned 1.809 eV.

Two overlaps could hide the singlet. Its origin is predicted just above a triplet overtone. The strongest singlet vibrational satellite near **11.21 eV** falls close to the onset of a different triplet. The two singlet lines account for about 89% of that channel in the local model. The calculation does not establish how strong the channel is in the experiment.

[The analysis and electronic reproduction recipe](proof.md) give the energy surfaces, a quantized out-of-plane triplet bend, a Franck–Condon calculation with mode mixing, and two tests that tolerate unknown electronic channel strengths. Section 7 specifies inequalities for four integrated areas. Section 8 predicts how carbon-13 substitution changes the two overlaps.

**The measured carrier remains unresolved.** I used the published term assignments. I could not obtain the original excited-band intensities for a fit. The theory favors reassignment, with no rigorous error bound on the electronic energies. The new result is a quantitative, falsifiable interpretation of the bands.

## Offline verification

Run from this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) contains all decimal energy samples. It uses the standard library, one thread, exact rationals and outward-rounded intervals. It verifies the surface fits, harmonic modes, quartic eigenvalue and overlap bounds, intensity tails, four ordinary-isotope model variants, isotope shifts and nine negative controls. [verification_output.txt](verification_output.txt) is the complete stdout. Compare a repeat run directly with the saved output.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier starts at the exported electronic energies. It does not rerun the floating-point PySCF solves or authenticate the experimental inputs. Sections 2, 3 and 5 give the electronic method, coordinates, sample order and optional regeneration code. Arithmetic intervals apply to the stated models only.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010496/) listed the problem as open. On 2026-12-30, searches of titles, bodies and comments in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matches for PC-10496, PC-010496, PC-0010496 or propargyl. This search cannot exclude unindexed or unpublished work. The [2025 conference abstract, FF03](https://isms.illinois.edu/2025/schedule/schedule_session.php?sID=1691) already reports the discrepancy and describes simulations. The numerical predictions and conditional tests in this package are from the independent calculations described here.
