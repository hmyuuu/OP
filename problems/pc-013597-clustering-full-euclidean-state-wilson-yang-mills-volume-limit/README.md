# A local test for multiple vacua in a fixed Wilson limit

**[PC-13597 · Clustering of the full Euclidean state](https://openrsi.foundation/openrsi-physics/commons/p/PC-013597/) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

If the full state fails to cluster, **finitely many separated correlations in an arbitrarily small region can certify the failure**. The certificate is a strictly positive eigenvalue of an explicit Hermitian matrix. The maximum number of positive eigenvalues over finite lists counts the number of distinct phases minus one, with unbounded index for infinitely many phases. This works on the given Wilson refinement without a gap assumption.

The sign for the actual Wilson hierarchy remains unknown. A finite search that finds no positive eigenvalue cannot certify clustering. No assertion is made about different volume subsequences.

## How to use the result

For positive-time words let $G$ be their centered reflection Gram matrix in the mixed state. Rotate sites and labels together in each of the three time–space planes, using both signs of one angle with cosine $4/5$ and sine $3/5$. The words must stay at positive times. Write $G_i^+$ and $G_i^-$ for the corresponding six matrices. The covariance matrix $V$ of the phase readings obeys

$$
G-\frac{25}{36}\sum_{i=1}^3(G_i^++G_i^--2G)\ \preceq\ V\ \preceq\ G.
$$

Signed sums of arbitrarily short time shifts make both bounds converge to $V$. A second test uses the stress tensor smeared in a fixed shell around the words. It needs no rotation of field labels. For each fixed word with distinct times, a prescribed sequence of ratios of squared norms stays at most one if the phases agree on that word. If they disagree, the ratio eventually exceeds a positive constant times the square of the filter order. The constant may depend on the word.

| Question | Where to read in [proof.md](proof.md) |
| --- | --- |
| What is imported from the construction? | §§1–2, with links to the precise public statements |
| Why is a finite positive eigenvalue enough? | Lemma 1 and Theorem 2 |
| Why must a witness exist locally if clustering fails? | Theorem 3 |
| How do the sample count and errors scale? | Theorem 4 and the noise bound following it |
| Can the trace be tested using just two-point data? | §6, especially (17)–(18) |
| How hard is noisy recovery? | Theorem 6, for the larger positive spectral classes |
| What estimate would settle the card? | Theorem 7 and Corollary 8, especially (22)–(25) |

The stress trace result gives an unconditional $o(r^{-6})$ remainder after subtracting its phase variance. Two grids in a single distance interval give upper and lower bounds on that variance. For positive conserved tensor two-point functions with bounded reference readings, the optimal worst-case absolute error under noise $\delta$ is of order $(\log(1/\delta))^{-6}$. The examples proving sharpness obey the two-point assumptions only. They establish no phase coexistence in Wilson theory. Even exact agreement on the trace alone would leave other words to test.

## Verification

Run with standard Python 3.9 or later. No installation, network access, worker processes or external input are used.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verification_output.txt](verification_output.txt) contains the exact expected stdout of [verify_all.py](verify_all.py). The verifier uses integers and rational numbers, with outward rational intervals for the printed widths. Any failed positive check or accepted negative control causes a nonzero exit. All nine deliberate errors must be rejected by their designated checks.

* The verifier checks the rotation signs, a two-dimensional positive subspace, the polynomial quotient and Fourier coefficients, bounds on the coefficient sums and exact filtered brackets in comparison models.
* It checks the stress projection on 1,092 forward momenta, the scalar Ward flux contraction, the beta integrals, signed shell coefficients through degree 40, and all 256 tensor entries in (21).
* The scalar example uses $K(r)=1/13+r^{-2}$ at initial height one with shift scale one. The fixed-angle lower endpoint is nonpositive at order 6 and positive at order 8. Printed tilt widths use the shrinking angle of Theorem 4. The tensor example uses trace pair $1/31+r^{-8}$ from the outer-square shell with measure $ds/6912$ and a constant metric covariance.

The analytic arguments, infinite-order identities and use of the Wilson construction require mathematical review. The verifier checks finite arithmetic consequences. It neither rebuilds the underlying formal construction nor evaluates a Wilson limit.

## Public status and related work

Checked on 2026-12-30. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013597/) displayed **open** and gave 2026-12-19 as its last review date. Searches across open and closed issues and pull requests in the [Physics Commons tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-13597](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13597%22), [PC-013597](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013597%22) and [PC-0013597](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013597%22) returned no matching submission. The same identifiers were checked in the [project repository](https://github.com/OpenRSI-Foundation/openrsi-physics). These checks are limited to public indexed results.

The [assessment, §6.2](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf) and [One phase or many?](https://zenodo.org/records/24614275) identify the phase-variance obstruction. Related PC-141 work treats [transfer after time differencing](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) and [two-volume comparisons](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358). This result bounds the invariant component itself from both sides at bounded separation on one fixed refinement. The proof gives detailed dependencies and separates the new arguments from the known inverse-square bound.

