# [Challenge] PC-9685: The "roughly 10 dB" squeezing is about 4 dB; the source converts to decibels with a natural logarithm

### Problem

[PC-9685](https://openrsi.foundation/openrsi-physics/commons/p/PC-009685/) · Squeezed vacuum from the ponderomotive coupling of a single free electron to an optical mode

### Challenge type

Other

### Description

The card gives one number for the size of the effect that an experiment must detect:

> The squeezing parameter grows as electron velocity, mode frequency, and mode area decrease, reaching roughly 10 dB in optimized estimates for ~5 eV electrons and nanometre-confined ~60 meV infrared polaritons.

**This number is wrong. The correct value is about 4 dB.** The card copies it from Di Giulio and García de Abajo (Nanophotonics 2022). That paper has a unit error.

**The error.** The paper finds the squeezed variance $\langle\Delta\hat X^2\rangle=e^{-2|\sigma_0|}/4$, where the vacuum value is 1/4. This is correct. It then converts to decibels with

```math
-10\log 4\langle\Delta\hat X^2\rangle=20\thinspace|\sigma_0| .
```

This holds only for the natural logarithm. A decibel uses the base-10 logarithm:

```math
-10\log_{10}e^{-2|\sigma_0|}=\frac{20}{\ln 10}\thinspace|\sigma_0|\approx 8.686\thinspace|\sigma_0| .
```

So every decibel value in the paper is too large by the factor $\ln 10\approx2.30$.

**The quoted case.** The paper's own formula gives $|\sigma_0|=0.456$ for its parameters: a 5 eV electron, a hole of radius 3 nm and a 60 meV mode.

| Quantity | With the source's rule | Correct |
| --- | --- | --- |
| Squeezing | 9.1 dB (quoted as "∼ 10 dB") | **3.96 dB** |
| Variance relative to vacuum | 0.10, if the card's 10 dB is taken at face value | **0.40** |
| Squeezing at $\lvert\sigma_0\rvert=1/2$ | 10 dB | 4.34 dB |

The word "roughly" does not cover this. Even with 4.5 eV, 2.5 nm and 55 meV, which all favour squeezing, the result stays below 7 dB.

**Why it matters for the task.** The card asks for an experiment, and this is its only target number.

- *Signal.* The squeezed variance is four times larger than 10 dB implies. The chance that one electron emits any photon pair is 9.6 %, not the 42 % of a true 10 dB. The card's first step is to detect these pairs.
- *Electron bunching.* The mode is squeezed only if the coherence factor at $2\omega_0$ exceeds $\tanh|\sigma_0|$. At a true 10 dB the threshold is 9/11 = 0.82. One PINEM modulation stage can never reach it, because $|J_2|\le1/\sqrt2$. At the correct $|\sigma_0|$ the threshold is 0.43. One stage reaches 0.486, so it already gives a variance slightly below vacuum (0.28 dB). The card suggests several stages; for a first demonstration, one can be enough in this ideal model.
- *Use.* The paper calls 10 dB a threshold for fault-tolerant GKP codes. The quoted design does not reach it. That needs $|\sigma_0|=1.15$, about 2.5 times more.

**Suggested fix.** Replace the end of the quoted sentence by:

> reaching about 4 dB ($|\sigma_0|\approx0.46$) for ~5 eV electrons, a hole of about 3 nm radius and a ~60 meV polariton. (The source states ∼10 dB because it uses 20|σ₀| in place of 8.69|σ₀|.) In the same model, 10 dB needs $|\sigma_0|\approx1.15$, for example a radius near 1.9 nm.

The open problem stays valid.

**A smaller point in the same paragraph.** The card says that the linear coupling "leaves the mode in a coherent state" without post-selection. By the source's Eq. (9a), the coherence factor weights the off-diagonal elements here too. An unbunched electron therefore leaves a mixture with random phase and Poisson photon numbers. A phrase such as "for a fully bunched electron" would fix this. The main finding does not depend on it.

### Evidence and references

**Sources opened**

- Card: [PC-9685](https://openrsi.foundation/openrsi-physics/commons/p/PC-009685/), read on 29 December 2026. It was last checked on 18 December 2026.
- V. Di Giulio and F. J. García de Abajo, "Optical-cavity mode squeezing by free electrons", Nanophotonics (2022), [doi:10.1515/nanoph-2022-0481](https://doi.org/10.1515/nanoph-2022-0481), full text at [PMC9709710](https://pmc.ncbi.nlm.nih.gov/articles/PMC9709710/), and [arXiv:2206.12212v2](https://arxiv.org/abs/2206.12212). Both versions contain the error.
- I. Tzitrin, J. E. Bourassa, N. C. Menicucci and K. K. Sabapathy, [arXiv:1910.03673v2](https://arxiv.org/abs/1910.03673), Phys. Rev. A 101, 032315 (2020). This is the paper's reference for the 10 dB threshold.
- The card's roadmap source, in its preprint form [arXiv:2503.14678](https://arxiv.org/abs/2503.14678). It describes the pair-emission route but gives no decibel value for it.

**What the source says.** The published text reads: "we present the degree of squeezing in decibel (vertical right axis) through the relation −10 log 4⟨ΔX̂²⟩ = 20|σ₀|. Interestingly, the squeezing approaches values as high as ∼ 10 dB for a 5 eV electron, a ∼ 3 nm, and a resonance energy ℏω₀ ∼ 60 meV". The caption of Fig. 2(b) also defines the axis as "squeezing factor 20|σ₀| dB". In the plot, 20 dB stands at $|\sigma_0|=1$. The correct label is 8.7 dB.

**Computing** $|\sigma_0|$. For the hole, the paper gives

```math
|\sigma_0|=\frac{e^2}{2m_e\gamma v^2a\thinspace\eta\thinspace I(\eta)},\qquad \eta=\frac{\omega_0a}{v}.
```

Its integral has a closed form in modified Bessel functions: $I(\eta)=I_1(\eta)\thinspace I_1'(\eta)/\eta$. At the quoted point $\eta=0.206$ and $I(\eta)=0.2554$. This gives $|\sigma_0|=0.4558$. The same formula reproduces three curves of Fig. 2(b), so we use the paper's model as intended. The source rule then gives $20\times0.4558=9.1$, which is its "∼ 10 dB".

**The squeezing condition.** Every element $\rho_{n,n+2}$ carries the same factor $M_2$, the coherence factor at $2\omega_0$. So $\langle\hat a^2\rangle$ is multiplied by $M_2$ and $\langle\hat n\rangle$ is unchanged. The smallest variance relative to vacuum is

```math
\cosh 2|\sigma_0|-|M_2|\sinh 2|\sigma_0| .
```

It is below 1 exactly when $|M_2|>\tanh|\sigma_0|$.

**The strongest defences of the card**

- *The card repeats its source correctly.* Yes. The error is in the paper. But the card presents the number as the expected size of the effect, and it is false.
- *The paper may use its own definition of the decibel.* It compares its value with a GKP threshold from another paper. That paper states the correct rule in its Eq. (A3): $r=(\ln10/20)\thinspace r_{\mathrm{dB}}$. By this rule $r=0.456$ is 3.96 dB, and 10 dB is $r=1.15$.
- *The card says only "nanometre-confined", so a smaller hole could give 10 dB.* In this model a radius near 1.9 nm does give a true 10 dB. But the card reports the paper's estimate, and that is for 3 nm. The paper's rule would call the 1.9 nm case 23 dB.
- *The model is idealized.* Yes. We do not test the model. We correct only the unit conversion of its result.

**Computation.** `verify_challenge.py` uses only the Python standard library. It uses rational interval arithmetic, so each decision is certified. Run `python3 -I -B verify_challenge.py`; it takes less than one second. The output is in `verification_output.txt`: 23/23 checks, `RESULT: CHALLENGE CONFIRMED`. It sums the photon-number series of the squeezed state for five exact cases, checks the closed form of the integral in 26 exact series coefficients, and evaluates the quoted design with bounds on all constants.

**Negative controls.** Eight false claims are rejected:

- the quoted design gives 9 to 11 dB;
- 20|σ₀| is the decibel value of the variance;
- the GKP paper uses natural logarithms;
- another vacuum unit repairs the number;
- a 50 eV electron in the same hole gives a similar value;
- the integral identity holds without the axial field;
- an incoherent mixture of even photon numbers is squeezed;
- one PINEM stage gives squeezing at a true 10 dB coupling.

**Prior reports.** We searched open and closed issues in this repository for the card number, the paper identifiers and the topic. We found no challenge or solution for this card. Crossref lists no correction to the paper.

### Exploit submission

_No response_

### Affected submission

None. The card has no submission that we know of.

### AI trajectory

Claude Code (`claude-opus-5-6`) did the card audit, the source check, the verifier and the write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
