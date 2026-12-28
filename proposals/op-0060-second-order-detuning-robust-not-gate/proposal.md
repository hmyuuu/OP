# [New problem] Can phase control beat the fastest known second-order detuning-robust NOT gate?

### Field

Quantum control — time-optimal and noise-robust single-qubit gates.

### Statement

A qubit has an unknown constant detuning $\delta$. The drive has bounded strength, and its phase can be chosen freely:

```math
H_\delta(t)=\tfrac12\left[\Omega_x(t)X+\Omega_y(t)Y\right]+\tfrac{\delta}{2}Z,\qquad \Omega_x(t)^2+\Omega_y(t)^2\le1 .
```

The controls are measurable and do not depend on $\delta$. Time is in units of the inverse maximum Rabi frequency. Let $`U_\delta(T)`$ be the propagator at time $T$. The pulse is a **second-order robust NOT gate** if

```math
U_0(T)=e^{i\alpha}X\ \text{ for some real }\alpha,\qquad U_\delta(T)=U_0(T)+O(\delta^3)\quad(\delta\to0).
```

Let $`T_{\min}`$ be the shortest possible $T$. Let $k$ be the only root in $(0,1)$ of

```math
(1-k)\sqrt{4-(1+k)^2}-k\sqrt{4-k^2}=\frac{\pi}{2},
```

and define

```math
T_*=\pi+4\arccos\frac{1+k}{2}+4\arccos\frac k2=13.4514573048\ldots
```

A published pulse reaches $`T_*`$ with a fixed drive axis: $`\Omega_y=0`$ and $`\Omega_x=\pm1`$ [1].

**Is $`T_{\min}=T_*`$?** Prove it, or give a faster second-order robust NOT gate.

**Equivalent curve problem.** Set $r(0)=0$ and $`r'(t)\cdot\vec\sigma=U_0(t)^\dagger Z\thinspace U_0(t)`$. Then $r$ is a unit-speed curve in $\mathbb R^3$ with curvature at most 1. The first-order error is $r(T)$. The second-order error vanishes when, in addition, the vector area is zero. So $`T_{\min}`$ is the length of the shortest curve with

```math
r(T)=0,\qquad \int_0^T r\times r'\thinspace dt=0,\qquad r'(T)=-r'(0),\qquad |r''|\le1 .
```

The last tangent condition allows a half-turn about any axis in the $xy$ plane. A constant shift of the drive phase turns this axis to $x$ without changing $T$. The question is therefore whether the shortest such space curve is the known plane curve.

### Best known result

```math
2\pi<T_{\min}\le T_*=13.4514573048\ldots
```

**Upper bound (published).** Zeng and Barnes [1] (2018) give the pulse for a drive with one fixed axis. The signs of $`\Omega_x`$ are $-,+,-,+,-$. The interval lengths are

```math
\psi_1,\quad \psi_1+\psi_2,\quad 2\psi_2+\pi,\quad \psi_1+\psi_2,\quad \psi_1,\qquad \psi_1=\arccos\tfrac{1+k}{2},\ \ \psi_2=\arccos\tfrac k2 .
```

They find $k$ numerically. The closed equation for $k$ above was derived for this proposal. The verifier encloses $`T_*`$ in rational interval arithmetic.

**Two gaps in the optimality claim**

- *Inside the plane.* Paper [1] says: "we assume without rigorous proof that the optimal solutions are mirror symmetric". For second order it keeps this assumption and selects the pulse "By comparing several possible arrangements".
- *Outside the plane.* Paper [1] does not treat phase control, which gives space curves.

**Published numerics with phase control.** Cao et al. [2] (2024) optimize both drive components. For the X gate with second-order frequency robustness they list the shortest time as $4.28$ in units of $\pi$. Here $`T_*/\pi=4.28173\ldots`$. They describe their value as an approximate limit, and state: "We are not able to prove that singular arcs do not exist".

**Lower bound (elementary, derived for this proposal).** The tangent $v=r'$ moves on the unit sphere with speed at most 1. For $T<2\pi$ this gives $v(t)\cdot v(T/2)\ge\cos(t-T/2)$. The integral is then at least $2\sin(T/2)>0$, which contradicts $r(T)=0$. At $T=2\pi$ only the unit circle closes, and its area is not zero. A shortest curve exists by compactness, so $`T_{\min}>2\pi`$.

**New numerical evidence (not a proof).** I searched pulses with 7 to 24 constant segments. Lengths and phases were free. In four of the eight runs the amplitudes were also free in $[0,1]$.

| Rotation angle | Random starts | Converged | Shortest time found | Single-axis value [1] |
| --- | --- | --- | --- | --- |
| $\pi$ (NOT) | 1,035 | 677 | 13.45146 | 13.45146 |
| $3\pi/4$ | 135 | 53 | 12.89435 | 12.89435 |
| $\pi/2$ | 114 | 47 | 12.65419 | 12.65419 |
| $\pi/4$ | 127 | 40 | 12.57668 | 12.57668 |
| $0$ (identity) | 223 | 141 | 12.56637 | $4\pi=12.56637$ |

No run found a faster pulse. In the best runs all segments of nonzero length lie on one drive axis. A separate search with one drive axis, but without mirror symmetry, also found no faster pulse. The known pulse satisfies the first-order Pontryagin conditions, also when phase control is allowed. These conditions are necessary, not sufficient.

I found no proof and no faster pulse in the literature (searched 28 December 2026).

### Why it matters

A robust gate must be fast, because it competes with other decoherence. The optimal time is the reference value for every pulse design with a bounded drive. Most hardware controls the drive phase, but the best known pulse does not use it. A proof would show that phase control gives no speed advantage here. A counterexample would be a faster robust gate.

A 2025 journal paper [3] cites [1] among derivations that "explicitly assume control properties that have not been verified in a generic way". That paper itself treats errors in the drive strength, not detuning.

### How an answer can be checked

**A faster pulse.** Submit the segments (length, amplitude, phase).

- Screen them with `python3 -I verify_proposal.py --candidate FILE`. This is a floating-point test.
- Then prove that an exact solution exists near the numerical one. An interval Newton test on the closure, area and flip equations is suitable. A small residual alone is not a proof.

**A proof that $`T_{\min}=T_*`$.** It must cover all measurable controls, not only piecewise-constant ones. Suitable forms:

- an analytic proof for the curve problem;
- a complete classification of the Pontryagin extremals, including singular arcs, with certified exclusion of times below $`T_*`$;
- a certified dual bound, for example sums of squares in exact arithmetic.

**Partial results.** These help but do not settle the question:

- a proof that $`T_*`$ is optimal for one fixed drive axis, without assuming mirror symmetry;
- a proof that some shortest space curve is planar;
- a lower bound clearly above $2\pi$.

The default run of `verify_proposal.py` uses only the Python standard library. It certifies the value of $`T_*`$. It checks the pulse by independent propagation, and it checks two small cases in exact arithmetic. As negative controls, it rejects seven false pulses. It does not decide the question.

### Sources

1. J. Zeng and E. Barnes, [Fastest pulses that implement dynamically corrected single-qubit phase gates](https://doi.org/10.1103/PhysRevA.98.012301), *Physical Review A* **98**, 012301 (2018). Read as the accepted manuscript on the APS server and as [arXiv:1802.10241](https://arxiv.org/abs/1802.10241). The paper writes the noise along $x$ and the drive along $z$. Its case $\varphi=0$ is the NOT gate here.
2. X. Cao, J. Cui, M. H. Yung and R.-B. Wu, [Robust control of single-qubit gates at the quantum speed limit](https://doi.org/10.1103/PhysRevA.110.022603), *Physical Review A* **110**, 022603 (2024). Read as [arXiv:2309.05360](https://arxiv.org/abs/2309.05360), Table I and Appendix A.
3. O. Fresse-Colson, S. Guérin, X. Chen and D. Sugny, [Application of the Pontryagin maximum principle to the robust time-optimal control of two-level quantum systems](https://doi.org/10.1103/rn5j-kjq3), *Physical Review A* **112**, 022618 (2025). Read as [arXiv:2503.11830](https://arxiv.org/abs/2503.11830), Introduction and Conclusion.

No source states this exact yes-or-no question. The gaps are the unproved assumption in [1] and the numerical status of [2].

### Materials

Prepared locally and not yet published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature search, duplicate screening, problem formulation, numerical searches and the verifier. Python 3 standard library for the verifier. NumPy and SciPy for the searches.

### AI trajectory

To be added by the proposer before posting: a link to the redacted session trace.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
