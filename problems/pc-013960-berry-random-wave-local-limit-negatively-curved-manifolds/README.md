# PC-013960 · A positive fourth-order test for Berry’s local limit

**Partial Result** · [Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013960/) · [Proof](proof.md)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

On a closed negatively curved **surface**, sample a real eigenfunction and a frame as in the card. For the rescaled field $F$, rotate its gradient by a right angle and apply its Hessian. The statistic
$$
 Q(F)=2\,|D^2F(0)J_\perp\nabla F(0)|^2
$$
is zero on a single plane wave and has mean one for the Gaussian random plane wave.

* For every sufficiently high mode, its average on any fixed nonempty patch with a smooth nonzero nonnegative weight has positive lower and finite upper bounds independent of the mode. Convergence of these weighted averages to the integrals of the weights is **equivalent to microlocal equidistribution**. Even the corresponding one-sided lower bounds suffice.
* Consequently $\mathbb E Q\to1$ and $\mathbb E(\det D^2F(0))^2\to3/16$ along a density-one subsequence of every basis, and along full real joint eigenfunction sequences in the [compact arithmetic setting of Corollary 1.4](https://arxiv.org/pdf/1112.5311) with one fixed good Hecke prime.
* For microlocally equidistributed modes, all frame-averaged four-point correlations equal the Gaussian pairings plus one explicit multiple of $\int u^4dm-3$, up to an absolute error tending to zero with all derivatives on compact sets. This holds even if $\int u^4dm$ grows.
* The original surface law converges to the Gaussian law if and only if it converges after weighting both laws by $Q$ and normalizing each to mass one. A second version uses a weight computed from four signed samples. Its distribution tests use only squared values on two lines.

The proof identifies the fourth-order limits as weighted intersections of short geodesic arcs. The determinant calculation remains valid when the limiting spatial energy measure is singular. It avoids an assumption that fourth moments stay bounded.

**Open boundary.** The full-sequence Gaussian law remains open here, including on surfaces. The convergence of the normalized weighted tests is an equivalent remaining problem. This work gives neither the scalar fourth-moment upper bound nor a result in dimensions above two. The arithmetic conclusion concerns the stated statistics only.

## Reading guide

| [Proof](proof.md) | Content |
| --- | --- |
| §§1–2 | Precise statements, normalizations and external inputs |
| §§3–6 | Determinant estimate, geodesic crossings, positive jet statistic and converse |
| §7 | Change of sampling and the argument excluding hidden mass |
| §8 | Four-point formula via angular Fourier modes |
| §9 | Four-sample weight and exact formula for its Gaussian mean |
| §10 | Scope and prior work |

The main dependencies include the standard surface eigenfunction estimates, geodesic invariance of semiclassical measures, [full support](https://arxiv.org/pdf/1906.08923), and the recent [uniform projection theorem](https://arxiv.org/pdf/2611.18817) for the converse in Theorem A. Equidistributed sequences are supplied by [quantum ergodicity](https://arxiv.org/pdf/2103.08093) or arithmetic results. The analytic arguments require expert review.

## Reproducibility

Run from this directory using Python 3 with the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) is single-threaded. It uses integer and rational arithmetic, no input files, no network and no random samples. [verification_output.txt](verification_output.txt) contains the expected stdout. A successful comparison is silent.

The checks include symbolic determinant and connection identities, division on the unit circle, all 24 ordered jet assignments, Gaussian contractions, and an alternating-series interval for the four-sample normalization. Five finite torus controls compare direct Fourier convolution with independent angular sums, using up to 36 directions. These are algebraic controls outside the curvature hypothesis. Ten deliberately incorrect variants must each fail at the named check. The verifier does not certify the analytic estimates or the open conjecture.

## Public comparison

The live card was checked on 2026-12-30 in Taipei time and listed the problem as open. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across issue states under PC-13960, PC-013960 and PC-0013960 found no matching submission. The two unquoted short-ID hits referred to an unrelated arXiv identifier. Related keyword searches identified [#14209](https://github.com/OpenRSI-Foundation/physics-commons/issues/14209), [#12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707), [#11144](https://github.com/OpenRSI-Foundation/physics-commons/issues/11144) and [#11032](https://github.com/OpenRSI-Foundation/physics-commons/issues/11032). The closest comparison is #14209 on PC-607. Its four-point decomposition assumes bounded fourth moments, and its interior spectral calculation assumes a square-integrable projection. Section 10 of the proof describes the overlap and the additional results claimed here. This screen cannot establish exhaustive priority. No material was posted.
