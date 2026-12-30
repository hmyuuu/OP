# PC-1620 · Can a magnetic field increase the sharp Lieb–Thirring constant?

**Partial Result** for [PC-001620](https://openrsi.foundation/openrsi-physics/commons/p/PC-001620/), mathematical physics.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved in the manuscript

In the plane, the sharp constant for arbitrary spinless magnetic fields has the same leading small-moment asymptotic as the sharp nonmagnetic constant. [Theorem 1](proof.md#1-result) gives

$$
 L^{\rm mag}_{\gamma,2}\sim L_{\gamma,2}\sim\frac1{4\pi e\gamma},
 \qquad
 \frac{L^{\rm mag}_{\gamma,2}}{L_{\gamma,2}}=1+O\!\left((\gamma\log^2(1/\gamma))^{1/6}\right)
 \quad(\gamma\downarrow0).
$$

This rules out a magnetic improvement of any fixed positive percentage along a sequence of planar exponents tending to zero. The field and potential may both vary with the exponent. The explicit, conservative range in (1) is $0<\gamma\le 2^{-782}$.

[Theorem 2](proof.md#8-stability-on-the-logarithmic-energy-scale) gives a quantitative spectral restriction on sequences approaching that optimum. Weight potential values $U=V_-$ by $U^{1+\gamma}\,dx$ and negative eigenvalues by $|E|^\gamma$. With the normalization in Theorem 2, the distributions of $\gamma\log U-1$ and $\gamma\log |E|$ approach one another against all bounded unit Lipschitz tests. This holds without first choosing a common depth for the wells.

**Open boundary.** Neither equality at any fixed exponent below $3/2$ nor an example of strict increase of the universal constant is established here. The question remains for $d=2,\ 0<\gamma<3/2$ and $d\ge3,\ 0\le\gamma<3/2$. An increase in the moment at a particular fixed potential would be insufficient to establish a strict inequality between the two suprema. This package does not meet the card's full-range affirmative Lean checker.

## How to review the proof

The magnetic ingredient in [proof.md](proof.md) is a local linear constraint obtained by polarizing estimates on four moduli. It costs at most one dimension per selected square. Sections 2–3 show that the costs remain summable across scales while retaining the planar annular coefficient. Sections 4–6 aggregate the potential, charge a unit for each constraint and absorb the boundary error at finite spectral rank. The slope of the concave function in Section 4 supplies the factor $1/e$. Section 7 supplies the lower test. Section 8 tracks the contribution of each point to the counted units and converts a bound on the counting function into an estimate on energy distributions.

The analytic argument uses standard form and spectral theory, planar Sobolev interpolation, Fourier analysis and integration. It needs no unproved sharp-constant conjecture or recent preprint theorem. The new claims proposed for review are the unrestricted magnetic estimate with its rate and the accompanying stability bound. Independent mathematical review remains necessary.

## Reproduction

Run in this directory with Python 3.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses only integer and rational arithmetic and rational interval bounds for exponentials. It runs in one process and one thread with no network or data files. [verification_output.txt](verification_output.txt) contains its standard output. A byte comparison can be made without creating another file.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The checker bounds polynomials on the full interval $0<t\le 2^{-128}$ after factoring out the lowest power and bounding negative coefficients. It audits the constants, checks algebraic identities, and tests aggregation and charge conservation on finite rational examples. The small examples check the rules independently of the very large analytic scale ratio. Ten mutations must fail at their intended checks. The script does not prove the functional inequalities, the min–max argument or novelty.

## Public record checked on 2026-12-30

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001620/) displayed open status, last checked 2026-11-30. Read-only searches of the public tracker for [PC-1620](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-1620%22), [PC-001620](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-001620%22) and [PC-0001620](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0001620%22), plus title and subject searches, located no competing submission for this card. The short form returned unrelated hits including tracker issue number 1620. No online submission was made.

The [December planar preprint](https://arxiv.org/abs/2612.36743) proves exact one-particle optimality at sufficiently small moments without a field. [Tracker issue 13162](https://github.com/OpenRSI-Foundation/physics-commons/issues/13162) discusses that scalar problem. The [magnetic flux and lifting paper](https://zenodo.org/records/24632317) and [compensated lifting paper](https://arxiv.org/abs/2612.37724) address different estimates. I found no matching unrestricted magnetic small-exponent theorem in the sources checked. This search cannot certify priority.
