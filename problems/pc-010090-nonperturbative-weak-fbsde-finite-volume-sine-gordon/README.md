# PC-10090 · A weak FBSDE for finite-volume sine–Gordon up to 8π

**Proposed Full Solution** for [Physics Commons PC-010090](https://openrsi.foundation/openrsi-physics/commons/p/PC-010090/). Expert review is pending.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Claim

For the massive heat interpolation on the plane, every smooth real compactly supported activity, every real coupling and $48\pi/7\le\beta^2<8\pi$, the construction in [proof.md](proof.md) gives a global forward diffusion and a uniformly integrable correction density. The terminal law under the optimal zero-observable tilt is the limit of the normalized Wick cosine measures. The weak control value satisfies
$$
 -\log \nu_{\rm sG}^\rho(e^{-g})=\mathcal W(g)-\mathcal W(0).
$$
For bounded Borel observables the proof gives attainment and the scalar backward equation. For smooth bounded cylinder observables with bounded first derivatives, including zero, it also identifies the optimal control with the solution of the force-valued backward equation. The force acts on smooth tests and is convolved with the covariance rate in the forward equation.

The construction uses the heat interpolation in [arXiv:2607.20632, (1.24)](https://arxiv.org/pdf/2607.20632), with a deterministic change of time. It proves existence in that convention. It makes no claim about the endpoint $8\pi$, infinite volume, or universality under changes of regularization.

## Main step

The order-by-order approximation in [arXiv:2607.20632, Theorem 1.1 and Remark 1.4](https://arxiv.org/pdf/2607.20632) leaves a large-field difficulty at the seventh threshold. [arXiv:2611.01403](https://arxiv.org/abs/2611.01403) treats a log-Sobolev inequality on a lattice torus. The present argument derives estimates for densities with one spatial point fixed, then modifies the higher-order potential at that point. It keeps the terminal interaction unchanged.

* Sections 2–3 derive the charged and neutral estimates, including the simultaneous control of all required spatial moments. They give a recursion with no terminal cutoff.
* Section 4 proves bounds (18)–(19). The drift is bounded deterministically. The remaining large-field cost is proportional to the area where a local derivative norm is large.
* Sections 5–6 use the spatially averaged norm's Gaussian Lipschitz constant of order $e^{-r}$ to prove all finite exponential moments for the integrated absolute defect and identify the limiting measure.
* Section 7 gives the seventh-order term and the next threshold. Sections 8–9 prove optimality and the adjoint equation (27).

The finite order is used to choose a reference potential. All residual terms enter the exact exponential tilt. The argument does not use a small-coupling limit or a prior construction of the interacting measure.

## Public record checked 2026-12-30

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010090/) displayed **open**, with its last check dated 2026-12-14. The submission tracker linked from the card returned no issue matches in titles, bodies or comments for [PC-10090](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-10090%22+in%3Atitle%2Cbody%2Ccomments), [PC-010090](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-010090%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0010090](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0010090%22+in%3Atitle%2Cbody%2Ccomments). The searches included closed issues. The [website repository](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) also returned no matches for these IDs.

Related public issues concern [shift regularity below 6π](https://github.com/OpenRSI-Foundation/physics-commons/issues/8976), [the whole-plane massless law](https://github.com/OpenRSI-Foundation/physics-commons/issues/4233) and [terminal singularity and vertex fields](https://github.com/OpenRSI-Foundation/physics-commons/issues/11137). Their stated claims differ from this finite-volume weak control construction. These searches record what was publicly indexed at the time.

## Reproduction

Run the standalone standard-library verifier with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses integers and exact rational arithmetic, a single thread and no network or input files. Expected stdout is [verification_output.txt](verification_output.txt). Any failed positive check, surviving negative control or rejection for an unexpected reason exits unsuccessfully.

The verifier checks symbolic scale margins, 244 threshold cases, 1,022 signed charge words, an independent two-site partition expansion through order eight, the heat multiplier estimate, the defect product rule, the likelihood signs and a noncommuting adjoint calculation. Fourteen deliberately corrupted cases must fail. These checks cover algebraic parts of the argument. The continuum estimates, stochastic calculus and cutoff limit require review of the written proof.
