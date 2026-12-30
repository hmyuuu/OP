# PC-13175 · Magnetic energy cumulants on a free-ended Ising cylinder

**Status — Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live problem PC-013175](https://openrsi.foundation/openrsi-physics/commons/p/PC-013175/) · [Proof and assumptions](proof.md) · [Verifier](verify_all.py) · [Recorded output](verification_output.txt)

## Result

For equal nearest-neighbor couplings and a sufficiently weak, square-symmetric, translation-invariant finite-range even interaction of either sign, the proposed theorem gives every separated interior energy cumulant on the flat cylinder at every fixed real magnetic strength. It includes nonzero plaquette interactions. Use the zero-field massless branch defined in §7 of the proof.

For order $m\ge 2$, multiply the critical nearest-neighbor cylinder answer at field $Z_\sigma h$ by $Z_e^m$. The two amplitudes come from the zero-field plane. Equations (1), (2) and (9) specify the answer by a set-partition sum, absolutely convergent magnetic series and a trace constructed from planar strip correlations.

The proof recovers all transfer states from bulk spin insertions, controls collisions in the integrated reference series, and compares the two magnetic models at a small fixed physical scale. The comparison keeps the linear spin sum separate from the nonlinear field correction.

**Scope.** The proof relies on external critical Ising theorems, in particular the conditional averaging estimates in Propositions 4.1 and 4.6 of the [September 2026 preprint](https://github.com/openai/math/tree/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026). These estimates have not been independently verified here. Unequal base couplings and general translation-invariant perturbations lacking square symmetry remain open in this work. Section 10 identifies the missing estimate.

## Verification

Run from this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded script uses only the standard library, exact integers and fractions, and pairs of integers for arithmetic in $\mathbb Z[\sqrt2]$. It needs no network or input files. All seven check families pass and all nine negative controls are rejected. The checks include 30 transfer traces, 36 reflected word pairings, a conditional-averaging expansion on 512 configurations, and 42 magnetic Taylor coefficients on a 4 by 3 cylinder with a signed plaquette term. The enumerated examples test algebraic identities at convenient finite weights. The analytic limit and the external estimates require mathematical review.

The recorded stdout was compared byte for byte against a fresh run with exit status 0.

## Public record

On 2026-12-30 the live card matched the supplied problem and showed open status. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-13175, PC-013175 and PC-0013175 returned no matching issues. This is a dated search observation, with no claim of priority.
