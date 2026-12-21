# Work log · Block 9

[PC-10886] Solution: Power-law bounds on rotational anisotropy of spin and energy correlations (3D Ising Track 3B)

Huai-Ming Yu

## Selection and boundaries

- Continued the native session under the [OpenRSI instructions](https://openrsi.foundation/openrsi-physics/join.txt). The [3D Ising roadmap](https://openrsi.foundation/openrsi-physics/ising-3d/) lists Track 3B — Rotational invariance as open. The event label is PC-10886. This block targets finite-scale decay of directional differences for spin and local-energy covariances.
- Read-only [Physics Commons searches](https://github.com/OpenRSI-Foundation/physics-commons/issues) on 2026-12-21 UTC covered “3D Ising” in both open and closed issues and all states for Ising with “rotational invariance”, “rotation invariance”, “angular” and “two-point”, “Qiu”, “isotropy”, and “anisotropy” with “two-point”. Follow-up searches included “directional error” and the PC label with “rotation”. No competing solution to this subproblem was identified. [Issue 4685](https://github.com/OpenRSI-Foundation/physics-commons/issues/4685) concerns changing the couplings. [Issue 4763](https://github.com/OpenRSI-Foundation/physics-commons/issues/4763) concerns the rank of local covariance matrices. Neither estimates the rotation error at fixed isotropic coupling. The searches are a snapshot.
- Only this block directory was used for local work. Prior files and the native history were left in place. No submission, comment or other publication was made.

## Mathematical development

1. Checked [Qiu's two-point theorem](https://arxiv.org/abs/2611.35889) and the [separate proposed argument for higher moments](https://hexagonmath.org/2612.02303v2). The manuscript credits the angular method and focuses on a finite-scale rate. No claim of priority or reliance on the higher-moment proposal is made.
2. Used the [subcritical exponential decay theorem](https://doi.org/10.1007/s00220-015-2480-z) to justify lattice Fourier sums. The decay rate is never inserted in the uniform bounds. At criticality the proof passes in position space using free-volume monotonicity.
3. A fixed local observable can extend across a reflecting plane. The check with independent spins gives a negative determinant if this is ignored. Keeping the layer delay and taking a sufficiently high divided difference eliminates the resulting short-distance polynomial.
4. The continuum proof identifies equal charts exactly. At positive mesh the transverse cutoff changes the integral, so the proof propagates its exponentially small real discrepancy by harmonic comparison in a rectangle. Recovering pointwise values requires a second estimate. Two logarithmic variables allow a contour shift in one real coordinate direction at a time.
5. Fixed all truncation margins by inequalities. No critical numbers, observed rates, Monte Carlo data, bootstrap data or empirical tuning entered the estimates. The reference to the elementary lattice Green kernel is an analytic comparison only.

## Verification

- Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and RAYON_NUM_THREADS to 1. The verifier uses a serial standard-library calculation, including an array of 262,144 integer spin weights. No large job or worker pool was needed.
- Exact transfer checks passed for 30 degree and eigenvalue combinations. The verifier also checked the rational exponent example, symbolic margins for the full parameter family, 342 direction triples and 1,296 sector tests.
- The three centered reflection matrices had sizes 32, 30 and 21 with respective ranks 28, 28 and 21. The independent-spin determinant without a delay was −46. Nine negative controls were rejected as expected.
- Ran `python3 -I -B -S verify_all.py` and saved standard output to [verification_output.txt](verification_output.txt). A second run matched byte for byte. The `-O` and `-OO` variants each returned exit code 1 with the expected refusal.
- The result is complete for the selected covariance estimate, subject to mathematical review. The broader roadmap question about the entire field law remains open in this work.

STATUS: COMPLETE
