# [Challenge] PC-5424: "Detuning of 2g_a" has no sign or reference; only one of eight readings gives the stated decay

### Problem

[PC-5424](https://openrsi.foundation/openrsi-physics/commons/p/PC-005424/) · Experimental observation of quantum-recoil-limited phonon saturation in non-Hermitian damped optically bound nanoparticles

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card says:

> Choose sin(kd)sin φ=1, so the reciprocal coupling vanishes and the positive antireciprocal rate is g_a=G/(kd) […]. With an axial mechanical detuning of 2g_a, the rotating-wave model predicts decay of b_-=(a₁−i a₂)/√2 […]. It predicts a mean occupation of D₁₁/(2g_a)−1/2 after the transient

**This prediction depends on a sign and a reference that the card leaves out.** With the wrong choice, $b_-$ does not decay. Its occupation then grows without limit, and the plateau in the question does not exist.

The card omits three facts.

1. **Order of the detuning.** The source result needs $\delta\omega=\omega_2-\omega_1=+2g_a$. The card says only "detuning of 2g_a".
2. **Bare or shifted frequencies.** Optical binding also shifts the two trap frequencies, by $+g_a$ and $-g_a$. The source includes this shift. The card does not mention it. The value $2g_a$ refers to the frequencies *before* the shift. It is chosen to cancel the shift.
3. **Order of the phase difference.** The source uses $\varphi=\varphi_1-\varphi_2$. The card says only "the phase difference". The opposite order changes the sign of $g_a$.

**What each reading predicts** (source equations, $g_{\rm r}=0$, $\varphi=\varphi_1-\varphi_2$):

| Meaning of "detuning of 2g_a" | Eigenfrequencies | Mode $b_-$ | $\langle n_-\rangle$ at $g_at=5$ |
| --- | --- | --- | --- |
| $\omega_2-\omega_1$, before the shift (source) | $\pm i g_a$ | decays to the plateau 4.5 | 4.4998 |
| $\omega_1-\omega_2$, before the shift | $\pm\sqrt3\,g_a$ | no decay, no plateau | 66.48 |
| difference after the shift, either order | $0$, defective | exceptional point, no plateau | 653.3 |

The last column uses $D_{11}=D_{22}=10\,g_a$ and starts from the vacuum. For the last row it is computed for $\omega_2-\omega_1$.

With both orders of the phase there are eight readings. Exactly one gives the decay in the card. In one other reading $b_-$ is the mode that grows exponentially.

**This is a practical trap.**

- Taking "first minus second" for both differences is a natural choice. It gives $\varphi=\varphi_1-\varphi_2$ and detuning $\omega_1-\omega_2$. That is the second row, with no decaying mode.
- A solver who uses only the couplings named in the card, plus a $2g_a$ detuning, gets the third row. The suggested first step ("Simulate the coupled dynamics") then starts from a model without a plateau.
- An experiment set to the wrong sign would see no plateau. It could be reported as a negative answer, although it never tested the prediction.
- The convention is not standard. The related experiment [arXiv:2310.02610v2](https://arxiv.org/abs/2310.02610v2) shares all four source authors and uses the same formula for $g_a$. It defines the phase as $\phi_2-\phi_1$, the opposite order. It does state $\Delta\Omega=\Omega_2-\Omega_1$ explicitly.

The source paper is not in error here. With its own definitions, the decay and the plateau value are correct, and we re-derived both. The error is in the card's summary. The experimental question itself stays open.

**Suggested fix.** Replace the two sentences by:

> Let φ=φ₁−φ₂ and choose sin(kd)sin φ=1. The reciprocal coupling then vanishes and g_a=G/(kd)>0. Let ω₁ and ω₂ be the axial trap frequencies without optical binding. Optical binding shifts them by +g_a and −g_a. Set ω₂−ω₁=+2g_a, so that the shifted frequencies are equal. The rotating-wave equations are then da₁/dt=i g_a a₂+ξ₁ and da₂/dt=−i g_a a₁+ξ₂. The mode b_-=(a₁−i a₂)/√2 decays at amplitude rate g_a, and b_+=(a₁+i a₂)/√2 grows at the same rate.

Writing the two equations fixes all signs, whatever phase convention a reader uses.

### Evidence and references

**Sources opened** (29 December 2026)

- Card: [PC-5424](https://openrsi.foundation/openrsi-physics/commons/p/PC-005424/), and the same text in `data/commons_founding.json`, generated 24 December 2026.
- Card source: H. Rudolph, U. Delić, K. Hornberger, B. A. Stickler, "Quantum Optical Binding of Nanoscale Particles", [arXiv:2412.03204v1](https://arxiv.org/abs/2412.03204v1), 4 December 2024; Phys. Rev. Lett. 133, 233603 (2024). We read the arXiv version, PDF and TeX.
- Related experiment: M. Reisenbauer et al., "Non-Hermitian dynamics and nonreciprocity of optically coupled nanoparticles", [arXiv:2310.02610v2](https://arxiv.org/abs/2310.02610v2), first posted 4 October 2023. We read the TeX, section "Non-Hermitian Hamiltonian" and the setup paragraph.

We searched open and closed issues for "PC-5424", "2412.03204", "optically bound" and "antireciprocal" and checked all issue titles. We found no challenge or submission for this card.

**Step 1: what the source defines.** The text before Eq. (6) sets $\varphi=\varphi_1-\varphi_2$. Eq. (6b) is $g_{\rm a}=\frac{G}{kd}\sin(kd)\sin\varphi$. Eq. (9) is the local shift

```math
\delta H_0/\hbar=(g_{\rm r}+g_{\rm a})z_1^2+(g_{\rm r}-g_{\rm a})z_2^2 .
```

Eq. (11) is the dynamical matrix, with $\dot a=-iH_{\rm NH}a+\xi$:

```math
H_{\rm NH}=\begin{pmatrix}-\frac{\delta\omega}{2}+g_{\rm a}&-g_{\rm r}-g_{\rm a}\\-g_{\rm r}+g_{\rm a}&\frac{\delta\omega}{2}-g_{\rm a}\end{pmatrix}.
```

So $\delta\omega=\omega_2-\omega_1$, taken before the shift. The $\pm g_{\rm a}$ on the diagonal is the shift. The verifier derives this matrix from the source's master equation, Eq. (7), with exact operator algebra.

**Step 2: eigenfrequencies.** For $g_{\rm r}=0$,

```math
H_{\rm NH}^2=\tfrac14\,\delta\omega\,(\delta\omega-4g_{\rm a})\,\mathbb 1 .
```

This agrees with Eq. (12) of the source. A decaying mode exists only for $0<\delta\omega<4g_{\rm a}$.

- $\delta\omega=+2g_{\rm a}$ gives $H^2=-g_{\rm a}^2$. One mode decays and one grows.
- $\delta\omega=-2g_{\rm a}$ gives $H^2=3g_{\rm a}^2$. Both eigenfrequencies are real.
- A *shifted* difference $\delta\omega-2g_{\rm a}=\pm2g_{\rm a}$ means $\delta\omega=4g_{\rm a}$ or $0$. Then $H^2=0$ but $H\ne0$. These are the two exceptional points named in the source.

**Step 3: no plateau in the other readings.** Take $D_{11}=D_{22}$ and the vacuum as the start. At this phase ${\rm Re}\,D_{12}=0$. The exact occupation is

```math
\langle n_-\rangle+\tfrac12=\tfrac12f(t)+D_{11}\int_0^tf(s)\,ds .
```

- Source reading: $f=e^{-2g_{\rm a}t}$. This gives the plateau $D_{11}/(2g_{\rm a})-\tfrac12$.
- $\omega_1-\omega_2=2g_{\rm a}$: with $\theta=\sqrt3\,g_{\rm a}t$, $f=\tfrac23+\tfrac13(\sqrt3\sin\theta-\cos\theta)^2\ge\tfrac23$. The occupation gains exactly $\tfrac43D_{11}T$ in each period $T=\pi/(\sqrt3\,g_{\rm a})$.
- Shifted $\omega_2-\omega_1=2g_{\rm a}$: with $u=g_{\rm a}t$, $f=1-2u+2u^2\ge\tfrac12$. The occupation grows as $t^3$.

In both failing cases $\langle n_-\rangle+\tfrac12\ge\tfrac12D_{11}t$. So there is no plateau for any $D_{11}>0$.

**Step 4: phase order.** If $\varphi$ is replaced by $\varphi_2-\varphi_1$, then $g_{\rm a}\to-g_{\rm a}$ in the matrix. With $\omega_2-\omega_1=2G/(kd)$ there is no decaying mode. With $\omega_1-\omega_2=2G/(kd)$, $b_-$ grows and $b_+$ decays.

**Reproduction.** Run `python3 -I -B verify_challenge.py` (standard library only, about one second). It makes 33 checks and exits 0. All verdicts use exact arithmetic in rationals and $\mathbb Q(\sqrt3,i)$. A separate integration of the moment equations uses rational Taylor bounds and gives the numbers in the table. Seven of the checks are negative controls. For example, the verifier rejects "b_- decays for ω₁−ω₂=2g_a", and rejects the claim that the source convention lacks a plateau. The output is in `verification_output.txt`.

**Limits.** We checked the linear rotating-wave model that the card names. We did not check nonlinear trapping or gas heating. We do not decide which phase order matches the laboratory geometry.

### Exploit submission

_No response_

### Affected submission

None. We found no submission for this card.

### AI trajectory

Claude Code session (`claude-opus-5-6`): card audit, reading of both papers, derivation, exact verifier and write-up. The redacted trace is to be linked here when the materials are published.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
