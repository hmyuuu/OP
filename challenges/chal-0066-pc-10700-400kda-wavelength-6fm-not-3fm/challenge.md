# [Challenge] PC-10700: "at most about 3 fm" is wrong for 0.4–1 MDa clusters; at 400 kDa the wavelength is 6.2 fm and the quantum and classical curves are far apart

### Problem

[PC-10700](https://openrsi.foundation/openrsi-physics/commons/p/PC-010700/) · Discriminating quantum from classical fringes for megadalton sodium clusters in a Talbot–Lau interferometer

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card says this about the sodium clusters of 0.4–1 MDa:

> "there the de Broglie wavelength (a few femtometres; the paper quotes at most about 3 fm) is so short that quantum and classical models give nearly the same visibilities"

**This is false for a large part of that mass range.** The card gives beam velocities of "roughly 120–170 m/s". The wavelength is $\lambda=h/(mv)$:

| Mass | 120 m/s | 160 m/s (measured mean) | 170 m/s |
| --- | --- | --- | --- |
| 400 kDa | 8.31 fm | **6.23 fm** | 5.87 fm |
| 600 kDa | 5.54 fm | 4.16 fm | 3.91 fm |
| 800 kDa | 4.16 fm | 3.12 fm | 2.93 fm |
| 1000 kDa | 3.33 fm | 2.49 fm | 2.35 fm |

- At 160 m/s, "at most 3 fm" is true only above 831 kDa.
- At 120 m/s, it is true for no mass in the range.
- A 400 kDa cluster needs 333 m/s to reach 3 fm. The fastest clusters have 170 m/s.

**The conclusion is also false at the light end.** We used the source's own equations at 400 kDa and 160 m/s. $P_2$ is the laser power in the middle grating.

| $P_2$ | Quantum visibility | Classical visibility |
| --- | --- | --- |
| 6 mW | 0.68 | 0.69 |
| 8 mW | 0.56 | 0.23 |
| **8.75 mW** | **0.43** | **0.006** |
| 10 mW | 0.17 | 0.31 |

The gap at 8.75 mW is more than three times the reported visibility error (0.09). The source scanned $P_2$ up to about 20 mW, so this power is accessible. The two models do nearly agree at 1 MDa. There the largest gap in 1 mW steps from 1 to 20 mW is 0.09.

**Why it matters**

- The card dismisses the whole range 0.4–1 MDa. It then says that a beam near 25 m/s is needed. For the light part of the range, the source's model separates the two theories at the existing beam speed. A mass-selected power scan near 400 kDa is a useful intermediate step, and the card hides it.
- A solver who uses 3 fm at 400 kDa gets $L/L_T=0.17$. The correct value is 0.35. The predicted quantum curve is then wrong.
- The card has no wavelength condition for its target "at least 1 MDa". At 25 m/s the wavelength is 16 fm at 1 MDa, but it is again 3 fm at 5.3 MDa. A mass alone does not define the quantum regime.

The 3 fm value is also in the source paper. The card copied it.

**Suggested fix**

1. Replace the sentence by: "For clusters of 0.4–1 MDa they also recorded high-contrast fringes (visibility about 0.66). At 160 m/s the de Broglie wavelength falls from about 6.2 fm at 0.4 MDa to 2.5 fm at 1 MDa. (The paper quotes ≲ 3 fm, which holds only above about 0.83 MDa.) The quantum and classical predictions converge toward 1 MDa. The authors report that both models describe this mixed-mass data set equally well, so it does not establish wave behaviour."
2. Add: "A mass-selected scan near 0.4 MDa could still separate the models at the present beam speed."
3. State the target with the control parameter, for example: "at least 1 MDa, with $L\lambda/d^2$ large enough that the two predicted curves differ by more than the measurement error."

### Evidence and references

**Sources opened**

- Card: [PC-10700](https://openrsi.foundation/openrsi-physics/commons/p/PC-010700/), page read on 29 December 2026.
- Card source: S. Pedalino et al., "Probing quantum mechanics with nanoparticle matter-wave interferometry", Nature, published online 21 January 2026, [doi:10.1038/s41586-025-09917-9](https://doi.org/10.1038/s41586-025-09917-9). The Nature site returned an error, so we read the full text at Europe PMC, [PMC12823444](https://europepmc.org/article/PMC/PMC12823444).
- Preprint and its Supplementary Information: [arXiv:2507.21211v1](https://arxiv.org/abs/2507.21211v1), 28 July 2025.

We did not open the third source on the card, [doi:10.1116/5.0301389](https://doi.org/10.1116/5.0301389).

**What the source says**

- Main text: clusters "travel at velocities around 160 m/s with de Broglie wavelengths between 10 − 22 fm". This is for clusters of 5,000–10,000 atoms, and it is correct.
- Methods: the distribution "covers masses beyond 1 MDa and velocities between 120 − 170 m/s".
- Main text, for 400 kDa to 1 MDa: "the de Broglie wavelength in this mass range (λdB ≲ 3 fm) is too short to distinguish quantum from classical predictions".
- Fig. 3 uses 160 m/s for all masses up to 1 MDa. Its quantum bands still bend at 400 kDa. Its classical bands are flat.
- Suppl. Sec. 1.4 also uses "the given velocity of 160 m/s" for the high-mass clusters.

The first two statements contradict the third one.

**Step 1: the control parameter.** The grating separation is $L=0.983$ m and the period is $d=133$ nm. At 400 kDa and 160 m/s:

```math
\lambda=\frac{6.62607\times10^{-34}}{(4\times10^{5})(1.66054\times10^{-27})(160)}\ \mathrm{m}=6.23\ \mathrm{fm},\qquad \xi=\frac{L}{L_T}=\frac{L\lambda}{d^2}=0.346 .
```

**Step 2: quantum against classical.** In the source (Methods, Eqs. (2)–(9)) the two models differ only in the middle grating:

```math
\zeta_{\rm coh}=\phi_0\sin(\pi\xi)\ \text{or}\ \phi_0\pi\xi,\qquad \zeta_{\rm ion}=\tfrac{n_0}{2}\cos(\pi\xi)\ \text{or}\ \tfrac{n_0}{2}.
```

The classical limit needs $\sin(\pi\xi)/(\pi\xi)\to1$ and $\cos(\pi\xi)\to1$. At 400 kDa these factors are 0.81 and 0.46. They are not close to 1.

**Step 3: visibilities.** $V=2|S_1|/S_0$. We used the source's values: polarizability $-4\pi\varepsilon_0\times4.5$ Å³ per atom, $\sigma_{\rm ion}=(0.537\,m/\mathrm{kDa}-1.5)\times10^{-20}$ m², $P_1=P_3=60$ mW, and a vertical waist of 575 µm. The table above follows.

**Step 4: robustness.** The gap stays above 0.27 (three error bars) in each of these cases:

- polarizability 4.0 or 5.0 Å³ per atom, which is the quoted uncertainty range;
- velocity 120 or 170 m/s;
- an average over the source's mass window ($\Delta m/m=0.32$) and a 10 m/s velocity spread. The result at 8.75 mW is 0.42 against 0.03;
- the same average multiplied by the source's global contrast factor 0.78.

The best $P_2$ changes with polarizability and velocity.

**Step 5: a test that does not need the polarizability.** The visibility minimum near 9–11 mW moves with mass only in the quantum model.

| Model | Minimum at 400 kDa | Minimum at 1 MDa |
| --- | --- | --- |
| Quantum | 10.7–10.8 mW | 9.15–9.25 mW |
| Classical | 8.7–8.8 mW | 8.9–9.0 mW |

The quantum minimum moves down by about 14%. The classical minimum moves up by about 2%. This also holds for 4.0 and 5.0 Å³.

**Strongest defences of the card**

- *"The number is quoted correctly from the paper."* Yes. But the card also states in its own words that the models give nearly the same visibilities over 0.4–1 MDa. The card's own velocities contradict the number.
- *"A few femtometres covers 6 fm."* Perhaps. "At most about 3 fm" does not cover 6.2 fm or 8.3 fm.
- *"The heavy clusters may be faster."* The source gives 120–170 m/s for a distribution that goes beyond 1 MDa. 3 fm at 400 kDa needs 333 m/s.
- *"The mixed-mass data fit both models."* The source says so (Suppl. Fig. 4b), and we do not dispute it. That is a statement about one data set with a wide mass range and large error bars. It is not a property of every mass in the range.
- *"The polarizability was fitted to the same data."* A free polarizability can hide part of the gap at one mass. It cannot hide the shift of the minimum with mass (Step 5).

**Limits.** We do not claim that the published 0.4–1 MDa data prove wave behaviour. We do not dispute the 172 kDa result, the open status, or the usefulness of a 25 m/s beam at 1 MDa. We did not model the signal rate of a mass-selected 400 kDa beam. The visibilities use the source's ideal model with the listed averages.

**Computation.** `verify_challenge.py` uses only the Python standard library, exact fractions and outward-rounded rational intervals. Run `python3 -I -B verify_challenge.py`; it takes less than 10 seconds. All 24 checks pass, and 5 of them are negative controls. The output is in `verification_output.txt` and ends with `RESULT: CHALLENGE CONFIRMED`.

- It reproduces the quoted 10–22 fm for the light clusters, and the masses where $L_T=L$ in Fig. 3 (139 kDa at 160 m/s, 887 kDa at 25 m/s).
- Controls: the gap test does not fire at 1 MDa. It does not fire at 400 kDa if the wavelength is forced to 3 fm. For $\lambda\to0$ the quantum model becomes the classical model.

**Duplicate check.** On 29 December 2026 we searched the open and closed challenges and found none on PC-10700. Challenge [#575](https://github.com/OpenRSI-Foundation/physics-commons/issues/575) concerns the same experiment, but it is about a different card (PC-2835) and an outdated record.

### Exploit submission

Not applicable. The card has no automatic checker.

### Affected submission

None found.

### AI trajectory

To be linked by the submitter: redacted session trace, `verify_challenge.py` and `verification_output.txt`. Harness and model: Claude Code (`claude-opus-5-6`).

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
