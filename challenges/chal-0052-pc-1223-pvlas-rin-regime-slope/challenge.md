# [Challenge] PC-1223: the "large modulation" condition should be η₀ ≫ σ, not η₀ ≫ σ², and k = 1.6×10⁻⁵ is about 75 (not 50) times the laser-RIN slope

### Problem

[PC-1223](https://openrsi.foundation/openrsi-physics/commons/p/PC-001223/) · Origin of excess modulation-proportional ellipticity noise in photoelastic-modulator polarimetry

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks for a quantitative model of an excess noise $S_\Psi=k\,\eta_0$. Two facts that define this target are wrong. The physical question itself is still good.

**Defect 1: the regime is wrong.** The card says:

> Standard noise modeling predicts a sensitivity degradation at large modulation depth eta_0 >> sigma^2 proportional to eta_0 times the laser relative intensity noise (RIN) spectral density at nu_m

The standard model is the equation `eq:SRIN` of the card's only source. It gives this for the card's $\sigma^2=10^{-7}$ and $N_{\mathrm{RIN}}=3\times10^{-7}/\sqrt{\mathrm{Hz}}$:

| $\eta_0$ | $\eta_0/\sigma^2$ | RIN noise in the source model (1/√Hz) | Linear law $N_{\mathrm{RIN}}\eta_0/\sqrt2$ (1/√Hz) | Ratio |
| --- | --- | --- | --- | --- |
| $10^{-5}$ | 100 | 3.0×10⁻⁹ | 2.1×10⁻¹² | 1415 |
| $10^{-4}$ | 1000 | 3.2×10⁻¹⁰ | 2.1×10⁻¹¹ | 14.9 |
| $3.76\times10^{-4}$ | 3761 | 1.5×10⁻¹⁰ (minimum) | 8.0×10⁻¹¹ | 1.85 |
| $3.16\times10^{-3}$ | 31623 | 6.8×10⁻¹⁰ | 6.7×10⁻¹⁰ | 1.01 |

At $\eta_0=100\,\sigma^2$ and $1000\,\sigma^2$ the condition $\eta_0\gg\sigma^2$ holds. But the predicted noise **falls** there. From the first row to the second it falls by a factor of 9.5. The card says it should rise by a factor of 10.

The correct condition is $\eta_0^2\gg\sigma^2$, that is $\eta_0\gg\sigma$. Here $\sigma\approx3\times10^{-4}$, while $\sigma^2=10^{-7}$.

**Defect 2: the slope and the factor of 50 do not fit together.** The card gives $k=(1.6\pm0.3)\times10^{-5}/\sqrt{\mathrm{Hz}}$, "about 50 times larger than laser RIN accounts for".

- In the source model, laser RIN accounts for the slope $N_{\mathrm{RIN}}/\sqrt2=2.1\times10^{-7}/\sqrt{\mathrm{Hz}}$.
- The card's $k$ is 75 times this slope.
- The number 50 is $k/N_{\mathrm{RIN}}$. It leaves out the factor $1/\sqrt2$.
- In the source, the factor of about 50 compares two values of $N_{\mathrm{RIN}}$: the fitted one, $1.6\times10^{-5}$, and the measured one, $3\times10^{-7}$.
- A fitted $N_{\mathrm{RIN}}$ of $1.6\times10^{-5}$ means a slope of $1.1\times10^{-5}$. The source's own fit plot agrees with this value, not with $1.6\times10^{-5}$.

**Why it matters.** The card's first step is to "measure the noise slope". A solver who works at $\eta_0=1000\,\sigma^2$ meets the card's condition, but the standard RIN noise has the opposite slope there. A solver who then models the slope has two targets that differ by $\sqrt2$.

**Suggested fix**

1. Replace "eta_0 >> sigma^2" with "eta_0 >> sigma (that is, eta_0^2 >> sigma^2)".
2. State the standard limit: $S_{\mathrm{RIN}}\to N_{\mathrm{RIN}}\,\eta_0/\sqrt2$.
3. Say that the fit of the source model needs $N_{\mathrm{RIN}}=(1.6\pm0.3)\times10^{-5}/\sqrt{\mathrm{Hz}}$, about 50 times the measured value. Give the slope as $k=N_{\mathrm{fit}}/\sqrt2\approx(1.1\pm0.2)\times10^{-5}/\sqrt{\mathrm{Hz}}$.
4. If the authors confirm that $1.6\times10^{-5}$ is the slope itself, keep it and write "about 75 times" instead.

### Evidence and references

**Sources opened**

- Card: [PC-1223](https://openrsi.foundation/openrsi-physics/commons/p/PC-001223/), statement read from the live catalogue on 29 December 2026.
- Card source: A. Ejlli, F. Della Valle, U. Gastaldi, G. Messineo, R. Pengo, G. Ruoso, G. Zavattini, "The PVLAS experiment: a 25 year effort to measure vacuum magnetic birefringence", [arXiv:2005.12913v1](https://arxiv.org/abs/2005.12913v1). We read the TeX source and the vector figures. We did not open the journal version (Physics Reports 871, 1–74, 2020).

**Step 1: the source model.** The source gives (TeX label `eq:SRIN`)

```math
S^{\mathrm{(RIN)}}_{\Psi}=N^{\mathrm{(RIN)}}_{\nu_m}\,\frac{\sqrt{(\sigma^2+\eta_0^2/2)^2+(\eta_0^2/2)^2}}{\eta_0}.
```

Square it and expand:

```math
\Bigl(\frac{S}{N}\Bigr)^2=\frac{\sigma^4}{\eta_0^2}+\sigma^2+\frac{\eta_0^2}{2}.
```

The first term falls with $\eta_0$. The last term rises. They are equal at

```math
\eta_0^4=2\sigma^4,\qquad \eta_0=2^{1/4}\,\sigma .
```

This is the minimum. Below it the noise falls strictly as $\eta_0$ grows. Above it the noise rises. The turning point is set by $\sigma$, not by $\sigma^2$. For $\sigma^2=10^{-7}$ it is at $3761\,\sigma^2$.

**Step 2: the large-modulation limit.** For $\eta_0\gg\sigma$ only the last term remains. So $S\to N\eta_0/\sqrt2$. At $\eta_0=10\,\sigma$ this is correct within 1.1%.

**Step 3: the source's figures show the same.**

- *Noise budget (file `Fig5bis`, $\sigma^2=2\times10^{-7}$).* The plotted RIN curve falls from $6.0\times10^{-9}$ at $\eta_0=10^{-5}$ to a minimum at $\eta_0\approx5\times10^{-4}$. That is about $2600\,\sigma^2$.
- *Total noise.* The text puts the minimum of the total at $\eta_0\approx10^{-2}$. With the source parameters we get 0.0103 to 0.0108 for 273 K to 320 K. That is more than $50000\,\sigma^2$.
- *Measured noise at 25 Hz (file `Noise_25_Hz`).* The first five points run from $\eta_0=3.8\times10^{-5}$ to $6.4\times10^{-4}$. The noise falls by more than a factor of 5.
- *Text.* The authors write "For $\eta_0>10^{-2}$ the sensitivity deteriorates proportionally to $\eta_0$." This is the regime in which the slope was seen.

**Step 4: the slope in the 25 Hz panel.** The source fits all 24 curves with the model above plus a constant noise $A_\nu$. The free common parameter is $N_{\mathrm{RIN}}$. For 25 Hz it gives $A=(1.99\pm0.05)\times10^{-7}/\sqrt{\mathrm{Hz}}$.

| Quantity (1/√Hz) | Read from the plot | With slope 1.6×10⁻⁵ | With slope 1.6×10⁻⁵/√2 |
| --- | --- | --- | --- |
| Last data point, $\eta_0=0.049$ | 5.9×10⁻⁷ (bar 5.3 to 6.5) | 7.9×10⁻⁷ from this term alone | 5.9×10⁻⁷ with $A$ |
| Fit curve at $\eta_0=0.1$ | 1.27×10⁻⁶ | 1.6×10⁻⁶ from this term alone | 1.15×10⁻⁶ with $A$ |

The plotted fit curve has a slope between $1.21\times10^{-5}$ and $1.28\times10^{-5}$. Multiply by $\sqrt2$ and the result is inside $(1.6\pm0.3)\times10^{-5}$. So $1.6\times10^{-5}$ is the fitted $N_{\mathrm{RIN}}$, not the slope.

**Strongest defences of the card**

- *"The source uses the same words."* Partly true. The source says the extra contribution "dominated for $\eta_0\gg\sigma^2$ just as equation [`eq:SRIN`] does", with "$k\approx(1.6\pm0.3)\times10^{-5}$". This loose sentence conflicts with the source's own equation and figures. The card goes further. It makes $\eta_0\gg\sigma^2$ the condition for the standard model's prediction. It also applies the factor of 50 to $k$, while the source applies it to $N_{\mathrm{RIN}}$.
- *"Large modulation depth is clear enough."* The card gives a condition in symbols. From $10\,\sigma^2$ to $3761\,\sigma^2$, more than two decades of $\eta_0$, the predicted noise falls instead of rising.
- *"The factor $\sqrt2$ is inside the error."* The error of $k$ is 19%, and $\sqrt2$ is a 41% change. With $k$ one standard error lower, the ratio is still above 61. "About 50" is reached only because the factor is missing.
- *"The $\sqrt2$ depends on incoherent addition."* The source assumes incoherent addition. If the terms add coherently, the coefficient is about 0.75 to 0.79 instead of 0.71. The ratio is still above 67, and the turning point is still of order $\sigma$.

**Limits.** Defect 1 is exact. Defect 2 is smaller and depends on numbers that the source rounds: $N_{\mathrm{RIN}}\approx3\times10^{-7}$ has one digit. A slope of $1.3\times10^{-5}$ is not excluded by the data. We read plot coordinates, not the raw data. The source gives no temperature, so we used a range. We do not explain the excess noise, and we do not dispute that it exists.

**Computation.** `verify_challenge.py` uses only the Python standard library. It runs in less than a second with `python3 -I -B verify_challenge.py`. The algebra and the ratios use exact fractions. The figure checks use 50-digit logarithms with stated reading tolerances. All 31 checks pass. The output is in `verification_output.txt` and ends with `RESULT: CHALLENGE CONFIRMED`.

**Negative controls.** Ten false claims are rejected. Examples: the noise rises from $100\,\sigma^2$ to $1000\,\sigma^2$; the corrected condition $\eta_0\gg\sigma$ has the same defect; perfect polarizers ($\sigma=0$) have the same defect; the fit curve has slope $1.6\times10^{-5}$; the model still matches when the axis is misread by one decade.

**What is new here.** On 29 December 2026 we searched open and closed issues for the card number, the source identifier, "PVLAS", "photoelastic", "ellipticity" and "polarimetry". We found no challenge, solution or other issue about PC-1223.

### Exploit submission

_No response_

### Affected submission

None. The card has no submission that we know of.

### AI trajectory

No public trace is linked yet. `challenge.md`, `verify_challenge.py` and `verification_output.txt` are local files at this time.

- **Harness / tools:** Claude Code (`claude-opus-5-6`) did the card audit, read the source TeX and vector figures, wrote the verifier and wrote this text.
- **Elapsed time:** about half an hour, including the search through other cards.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
