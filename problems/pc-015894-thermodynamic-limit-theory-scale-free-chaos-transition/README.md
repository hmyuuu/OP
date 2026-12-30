# PC-15894 · Weak confinement in the discrete metric swarm

**Partial Result** for [Physics Commons PC-015894](https://openrsi.foundation/openrsi-physics/commons/p/PC-015894/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

A swarm can grow without developing long-lived collective velocity correlations. In one joint stationary limit of the three-dimensional harmonically confined Vicsek model, the scaled positions become Gaussian, polarization vanishes, and the normalized velocity correlation at wavelengths of order the cloud size tends to a geometric sequence in the lag. A second result locates the onset of pair encounters for a specified preparation. A third gives a restriction on density motion that still applies at finite density.

**The existence of the scale-free chaos transition, its limiting state, and its critical exponents remain open.** The encounter scale below concerns the first time an interaction occurs. Identifying it with a chaos boundary would have no justification.

## Results and regimes

The [proof](proof.md) uses the discrete velocity-sum update including self, a hard interaction radius $a$, unit speed in step-length units, spring $\beta A$ with fixed positive definite $A$, and independent area-uniform angular caps with fixed half-angle $0<\alpha<\pi$. These choices spell out the convention used for the noise. The angle is not calibrated to a reported simulation value of $\eta$.

| Setting | Result | Proof |
|---|---|---|
| Independent initial draws from the invariant law of a self-only trapped particle, $N^2\sqrt\beta\to\ell<\infty$ | By time $t/\beta$ the number of distinct interacting pairs converges to a Poisson variable of mean $\ell t q_a/2$. With high probability no particle belongs to two such pairs. | Theorem 1, §§2–7 |
| Any interacting invariant law | At a snapshot the probability of any contact is at least $c\beta^{3/2}$. For $\alpha>\pi/2$ it is at most $C e^{CN^3}\beta^{3/2}$. These powers match for fixed $N\ge2$ and wide caps. | Theorem 2, §8 |
| Interacting invariant laws with $\alpha>\pi/2$, $N\to\infty$, $N^3=o(\log(1/\beta))$ | Mean polarization is asymptotic to $2\sqrt{2/(3\pi N)}$, cumulative susceptibility tends to zero and normalized velocity correlation at fixed nonzero scaled wave vector tends to $m^j$ at lag $j$, uniformly in lag in absolute error. | Theorems 2 and 4, §§3, 8, 10 |
| Stationary centered cloud tight at scale $L$, fixed positive angular noise, two or three dimensions | $1+\chi\gtrsim N/L^2$. Order-one changes in a fixed smooth density probe on this scale require at least order $L\sqrt{N/(1+\chi)}$ steps in rms. | Theorem 3, §9 |

Here $m=(1+\cos\alpha)/2$. In the first and third rows, on scaling positions by $\sqrt\beta$ and time by $\beta$, the empirical path law tends to stationary linear diffusion with drift $-2m A y/[3(1-m)]$ and covariance per unit time $(1+m)I/[3(1-m)]$. Its stationary covariance is $\Sigma=(1+m)A^{-1}/(4m)$.

The finite-size diagnostic in §9 uses the same cumulative susceptibility as the review. If $N\asymp L^d$, $L\asymp\beta^{-\nu}$ and $1+\chi\asymp\beta^{-\gamma}$, then $d-2\le\gamma/\nu\le d$. The central planar fits give $2.6>2$, excluding that combination of asymptotic laws. Using the two 3D central fits conditionally gives minimum density-shape time exponents of about 1.445 and 1.271. The velocity time exponent in the card refers to a different observable. Neither comparison assumes the fitted powers have been established.

## A prediction with an explicit enclosure

If $H_N$ is the first contact, Theorem 1 gives

$$
\Pr(\beta H_N>t)\longrightarrow \exp(-\ell t q_a/2),\qquad
q_a=\frac{|B_a| e_a}{8\pi^{3/2}\sqrt{\det\Sigma}} .
$$

The factor $e_a$ is the probability of no later return for a pair of independent untrapped discrete flights starting with separation uniform inside the interaction ball and independent uniform headings. It accounts for repeated visits. Appendix A bounds it without simulation. For $a=1$ and $\alpha=\pi/2$, $5/44\le e_a\le4/5$, with the following outward-rounded enclosures.

| Trap | $q_1/2$ |
|---|---|
| $A=I$ | $[0.0082256,0.0579085]$ |
| $A=\mathrm{diag}(1,1,1/2)$ | $[0.0058163,0.0409475]$ |

Halving the vertical spring multiplies the rate by exactly $1/\sqrt2$ at the same radius and noise. The first-encounter scale $\beta\asymp N^{-4}$ depends on preparing independent particles and observing order $1/\beta$ steps. In a much denser critical regime the calculation only implies early first contact for this preparation.

## Reproduction and review

Run in this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) uses only the standard library, integer and rational arithmetic, and outward integer rounding. It reads no data files and uses no network, worker pool or randomness. The second command is silent on a byte match with [verification_output.txt](verification_output.txt). Eleven deliberate mutations must each fail a designated check.

The finite checks cover angular response and variance, Legendre modes 1–24, radial drift signs, the anisotropic Hessian contraction, matching fluxes, ball overlap and the Fourier bound, rate enclosures, centering and exponent arithmetic. The script is not a formal proof assistant. The stochastic estimates and limits in [proof.md](proof.md) require mathematical review. The main points to inspect are the uniform frozen-field estimates in §2, microscopic density matching in §5, the change from independent to interacting paths in §7 and the stationary flux argument in §8. Standard analytic and probability results used are identified in the proof.

## Relation to public work

The [posing review](https://arxiv.org/abs/2611.04046) and [earlier review, Eqs. (2)–(4), (11), (14) and Table I](https://arxiv.org/pdf/2602.10242) give the question, observable conventions, update and numerical comparisons. The [three-dimensional simulation study](https://arxiv.org/abs/2208.08121), [extended critical-region study](https://arxiv.org/abs/2309.05064), [planar study](https://www.mdpi.com/1099-4300/25/12/1644) and [mean-field theory](https://arxiv.org/abs/2305.14085) provide context. The proposed contribution here is a dilute asymptotic theory for the discrete many-particle process and a separate finite-density constraint. I found no equivalent result in the sources checked. This is a limited literature check, not a guarantee of priority.

On 2026-12-30 the live card displayed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments found no matching entry for `PC-15894`, `PC-015894` or `PC-0015894`. A broader search for “Vicsek” returned work on other cards. No material was posted.
