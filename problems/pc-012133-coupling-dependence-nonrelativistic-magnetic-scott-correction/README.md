# PC-12133 | Coupling dependence of the nonrelativistic magnetic Scott correction

**Partial Result · Proposed proof for expert review**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the result says

In the [Physics Commons normalization](https://openrsi.foundation/openrsi-physics/commons/p/PC-012133/), the proposed answer at the weak-coupling endpoint is

\[
                    \lim_{\kappa\downarrow0}
                 \frac{1/4-S(\kappa)}{\kappa}=0 .
\]

Thus the first-order gain vanishes even after optimizing the field. Both one-sided slopes at positive couplings also tend to zero as the coupling decreases to zero.

There is a separate, exact exclusion result. Fix any \(0<L<\infty\). For all sufficiently small \(\kappa>0\) depending on \(L\), the hydrogenic Scott variational problem restricted to **magnetic fields supported in the ball of radius \(L\kappa^{-2}\)** has value \(1/4\). The radius is in Scott coordinates, with the nucleus at the origin. The support restriction is imposed before taking the infinite-volume limit. The proof includes a gauge argument for the physical curl cost.

**Open boundary.** A deficit smaller than linear in \(\kappa\) remains possible. Fields extending beyond every fixed multiple of \(\kappa^{-2}\) along a sequence of decreasing couplings are outside the support theorem. The analysis also leaves open a first drop at a positive coupling. It does not decide whether the unrestricted coefficient ever falls below \(1/4\) in the established interval.

## Reading the proof

[proof.md](proof.md) uses signed spin-inclusive traces. Equation (2) explains the factor of two between the original paper and the card. The essential steps are as follows.

| Sections | Argument |
| --- | --- |
| 2–3 | A threshold resolvent bound controls very narrow hydrogenic spectral windows. Relative energy estimates then allow strong \(L^2\) approximation of the rescaled potentials despite only a gradient bound. |
| 4–5 | For smooth profiles the leading terms of the current cancel. A trial projection onto a graph transfers that cancellation to arbitrarily small amplitudes. The resulting compact-field estimate is (3). |
| 6 | A completion of the localized density matrix matches the smooth magnetic field near the cutoff. The annular estimate (21) controls more distant shells. |
| 7 | Comparing costs at different couplings proves the endpoint result. A separate argument proves the support theorem directly from (3). |

The main external inputs are the [Scott reduction, Theorem 2.4](https://arxiv.org/abs/1105.0521), the [threshold resolvent bound, Theorem 1.3](https://arxiv.org/abs/1106.4654), [local spectral asymptotics, §2.1](https://arxiv.org/abs/1608.03963), and the [sharp magnetic trace bound, Theorem 4.1(i)](https://arxiv.org/abs/1108.4188v4). The last input is needed for the unrestricted endpoint result. The compact-field and support results are independent of it. The proof gives the precise use of each theorem, including the monograph reference for (21). This submission does not independently reprove those theorems.

## Reproduction

Run from this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) is deterministic, single-threaded, and uses only Python standard-library integer and rational arithmetic. It reads no data files and has no network operations. Its seven check groups cover the units and zero-field sum, current cancellation, scaling, dyadic estimates, graph projections, localization and the final cost comparison. Each of 14 deliberate mutations must fail at its designated test. [verification_output.txt](verification_output.txt) contains the exact stdout. The second command is silent on a match.

These checks can detect mistakes in the algebra and finite-dimensional models. They cannot validate infinite-dimensional estimates, uniform remainders or novelty. The status is a partial result subject to mathematical review.

## Public status check

On 2026-12-30 (Asia/Taipei), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012133/) displayed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments found no matches for [PC-12133](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12133%22), [PC-012133](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012133%22) or [PC-0012133](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0012133%22). The broader phrase “magnetic Scott” returned two issues about a different, relativistic card. The original problem is discussed in [Remark 1.4](https://arxiv.org/abs/1105.0521) and [Remarks 3.19](https://arxiv.org/abs/2204.10081). I found no prior statement of the two estimates above in the sources checked. This was a targeted search, with no claim of exhaustive priority verification.
