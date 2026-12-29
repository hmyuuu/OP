# [Challenge] PC-11462: the "about 3 µm/s²" benchmark for Rb above gold is about 14 times larger than the card's own formula gives

### Problem

[PC-11462](https://openrsi.foundation/openrsi-physics/commons/p/PC-011462/) · Experimental confirmation of steady atom-surface quantum friction

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks for a measurement of quantum friction that is accurate enough "to compare with the planar-conductor benchmark". It gives this benchmark twice, and **the two versions disagree by a factor of about 14**.

1. A formula: "a ~ -(18/pi^3)(hbar/m) alpha_0^2 rho^2 v^3/(2 z_a)^10", with $\rho$ the resistivity.
2. A number: "For Rb above gold this is about 3 micrometres per second squared" at 340 m/s and 1 nm.

**The number does not follow from the formula.** Insert $^{87}\mathrm{Rb}$ and the room-temperature resistivity of gold:

| Resistivity of gold used | $\rho$ (Ω·m) | Deceleration from the formula |
| --- | --- | --- |
| Reference table, 293 K | 2.214 × 10⁻⁸ | **0.22 µm/s²** |
| Drude model, 9 eV and 30 meV | 2.75 × 10⁻⁸ | 0.34 µm/s² |
| Drude model, 9 eV and 35 meV | 3.21 × 10⁻⁸ | 0.47 µm/s² |
| Reference table, 1–10 K, one very pure sample | 0.022 × 10⁻⁸ | about 2 × 10⁻⁵ µm/s² |
| **Needed to get 3 µm/s²** | **8.2 × 10⁻⁸** | 3 µm/s² |

- The two Drude rows use values that the same research group calls typical for gold in earlier papers.
- A resistivity of 8.2 × 10⁻⁸ Ω·m belongs to gold between 900 K and 1000 K.
- The card requires the opposite: a material "effectively at zero temperature". Cooling lowers $\rho$, so it makes the mismatch worse.

**The formula is right. The number is wrong.** We derived the prefactor again from the near-field Green tensor. The result is exactly $18/\pi^3$ (Step 1 below).

**Why it matters**

- A measured 3 µm/s² at 1 nm and 340 m/s would agree with the number and disagree with the formula. A measured 0.22 µm/s² would do the reverse. The card does not say which one is the benchmark.
- The suggested first step is to "estimate the signal". A design based on the number expects a signal 14 times too large. With white noise, the averaging time is then too short by a factor of about 180.
- The card concludes that the deceleration "reaches the sensitivity of atom interferometers" at these conditions. The source supports this with the value 3 µm/s² and a precision "below a micrometer" per second squared. With the corrected value, room-temperature gold is already below 1 µm/s², and cold gold is much further below. The sentence needs a new check.

The error is also in the source paper. The card copied it.

**Suggested fix**

1. Replace the number: "For Rb above gold, with the room-temperature resistivity 2.2e-8 ohm metre, this is about 0.2 micrometres per second squared times (v/340 m/s)^3 (z_a/1 nm)^-10."
2. Add: "The value scales as rho^2, so it is smaller for a cold, pure metal. State the resistivity used."
3. Name the formula as the benchmark, and revise the sentence on interferometer sensitivity.

### Evidence and references

**Sources opened**

- Card: [PC-11462](https://openrsi.foundation/openrsi-physics/commons/p/PC-011462/), site data read on 29 December 2026.
- Card source: D. Reiche, F. Intravaia, K. Busch, "Wading through the void: Exploring quantum friction and nonequilibrium fluctuations", APL Photonics 7, 030902 (2022), [doi:10.1063/5.0083067](https://doi.org/10.1063/5.0083067). We read the TeX source of [arXiv:2112.12195v2](https://arxiv.org/abs/2112.12195v2). It contains both the formula and the number. We could not open the journal version.
- R. A. Matula, "Electrical resistivity of copper, gold, palladium, and silver", J. Phys. Chem. Ref. Data 8, 1147 (1979), [NIST copy](https://srd.nist.gov/JPCRD/jpcrd155.pdf), Table 5, page 1209.
- D. A. Steck, "Rubidium 87 D Line Data", [PDF](https://steck.us/alkalidata/rubidium87numbers.pdf): mass and ground-state polarizability $\alpha_0=h\cdot0.0794(16)$ Hz/(V/cm)².
- [arXiv:1811.03623](https://arxiv.org/abs/1811.03623), "Extended hydrodynamic description for nonequilibrium atom-surface interactions": 9 eV and 30 meV as typical parameters for gold.
- [arXiv:1804.01453](https://arxiv.org/abs/1804.01453), "Nonequilibrium atom-surface interaction with lossy multi-layer structures": 9 eV and 35 meV as "typical values for gold".
- [arXiv:1604.06405](https://arxiv.org/abs/1604.06405), "Failure of local thermal equilibrium in quantum friction": an older prefactor, $864/(5\pi^3)$.
- [arXiv:2110.13635](https://arxiv.org/abs/2110.13635), "Electromagnetic Viscosity in Complex Structured Environments: From black-body to Quantum Friction": the prefactor $18/\pi^3$ again, and a Drude set with 100 meV.

**Step 1: the prefactor.** At zero temperature the moving atom makes pairs of excitations in the metal, with wave vectors $\mathbf k_1$ and $\mathbf k_2$. Their total energy is $\hbar(k_{1x}+k_{2x})v$. At low frequency the metal gives $\mathrm{Im}\thinspace r=2\epsilon_0\rho\omega$. The integral over frequency is $W^3/6$ with $W=(k_{1x}+k_{2x})v$. This leaves

```math
F=-\frac{\hbar\alpha_0^2\rho^2v^3}{12\pi}\int\!\frac{d^2k_1\,d^2k_2}{(2\pi)^4}\,(k_{1x}+k_{2x})^4\,k_1k_2\,e^{-2(k_1+k_2)z_a}\,\bigl(1-\cos(\phi_1-\phi_2)\bigr)^2 .
```

The last factor is the squared overlap of the two near-field polarizations. The radial integrals give factorials. The angular averages are rational numbers. The sum is

```math
\sum_{j=0}^{4}\binom4j\,(j+2)!\,(6-j)!\,A_j=1620-2160+1404=864,\qquad F=-\frac{864}{48\pi^3}\,\frac{\hbar\alpha_0^2\rho^2v^3}{(2z_a)^{10}}=-\frac{18}{\pi^3}\,\frac{\hbar\alpha_0^2\rho^2v^3}{(2z_a)^{10}} .
```

Here $A_j$ is the mean of $\cos^j\phi_1\cos^{4-j}\phi_2\thinspace(1-\cos(\phi_1-\phi_2))^2$ over both angles.

**Step 2: the number.** Use $\alpha_0=5.26\times10^{-39}$ C·m²/V (47.3 Å³), $m=1.443\times10^{-25}$ kg, $\rho=2.214\times10^{-8}$ Ω·m, $v=340$ m/s and $z_a=1$ nm.

```math
\frac{18}{\pi^3}\,\frac{\hbar}{m}\,\frac{\alpha_0^2\rho^2v^3}{(2z_a)^{10}}\approx0.581\times\bigl(7.31\times10^{-10}\bigr)\times\bigl(5.2\times10^{2}\bigr)\ \mathrm{m/s^2}\approx2.2\times10^{-7}\ \mathrm{m/s^2}.
```

With the full uncertainty of $\alpha_0$, the value lies between 0.212 and 0.230 µm/s². For every $\rho$ up to 4 × 10⁻⁸ Ω·m it stays below 0.76 µm/s². That range covers gold up to 500 K.

**Strongest defences of the card**

- *"The card says 'about'."* Rounding cannot turn 0.22 into 3.
- *"This is a unit convention."* It is not. The product $\alpha_0\rho$ has the same value in SI and Gaussian units. In SI, the formula has the unit of force with no extra factor.
- *"The authors used an effective optical damping rate."* This is possible. The source does not state its $\rho$. A paper by the same group uses 9 eV and 100 meV for a generic Drude surface, which means $\rho=9.18\times10^{-8}$ Ω·m and gives about 3.8 µm/s². But the card defines $\rho$ as the resistivity, and the relevant frequencies here are far below the optical range. The resistivity of gold is about four times smaller than that value.
- *"The number is quoted correctly from the source."* Yes. The card still presents it as the value of the formula ("For Rb above gold this is …"), and that is false.

**A possible origin (not proven).** With the older prefactor $864/(5\pi^3)$ and the 9 eV, 30 meV set, the result is 3.1 to 3.4 µm/s². That prefactor belongs to a different dipole model. The number may have been kept when the prefactor changed.

**Limits.** We do not dispute the $v^3$ or $z_a^{-10}$ law, the open status, or the difficulty of the experiment. The value for cold gold depends on sample purity. At low temperature the electron mean free path is long, so the local formula may not apply to real gold at 1 nm. The cold row only shows what the card's own formula gives.

**Computation.** `verify_challenge.py` uses only the Python standard library, exact fractions and rational intervals. Run `python3 -I -B verify_challenge.py`; it takes less than one second. It passes 21 checks and 7 negative controls. The output is in `verification_output.txt` and ends with `RESULT: CHALLENGE CONFIRMED`.

- It derives $18/\pi^3$ in two ways, and reproduces the older $864/(5\pi^3)$ with the older dipole model.
- It evaluates the formula for each row of the table.
- Controls: a wrong polarization sign gives $108/\pi^3$, and a truncated Green tensor gives $63/\pi^3$. The test accepts "about 3" when $\rho=8.2\times10^{-8}$ Ω·m, so it can also pass.

**Duplicate check.** On 29 December 2026 we found no open or closed challenge on PC-11462. Challenge [#562](https://github.com/OpenRSI-Foundation/physics-commons/issues/562) cites the same source paper, but it concerns a different card and a different error.

### Exploit submission

Not applicable. The card has no automatic checker.

### Affected submission

None found.

### AI trajectory

An AI agent (Claude) screened the card, read the sources, derived the prefactor and wrote the verifier. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
