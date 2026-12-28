# [Challenge] PC-5963: whether the hybrid is "strictly better" depends on a twist limit the card never gives; without one, twisting alone cannot be beaten

### Problem

[PC-5963](https://openrsi.foundation/openrsi-physics/commons/p/PC-005963/) · Optimal phase sensitivity and loss tolerance of hybrid one-axis-twisting and QND free-electron spin squeezing

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card compares three ways to prepare electrons for a phase measurement: twisting, a measurement of $S_z$ (QND), and twisting followed by that measurement (the hybrid). It asks:

> Is the hybrid protocol strictly better than the optimized single-stage alternatives in phase uncertainty or in the lowest transmission at which it beats the incident-dose shot-noise limit 1/√N?

The strengths are to be optimized "under the same stated device constraints". **The card states no device constraints.** The answer depends on them:

- **No limit on the twist: no.** Without loss and noise, twisting alone already reaches the best precision that quantum mechanics allows, for every $N$. For two electrons the hybrid never wins, at any transmission, detector efficiency or readout noise. This covers both criteria in the question.
- **Any twist limit below $\chi_{\mathrm{int}}=\pi$: yes, at least for two electrons without loss.** The hybrid is then strictly better than both alternatives.

**Example without loss.** $F$ is the Fisher information. The phase uncertainty is $1/\sqrt F$, and shot noise is $F=N$. The measurement of $S_z$ is ideal.

| Electrons | Twist limit | Twisting alone | Measurement alone | Hybrid | Hybrid strictly better? |
| --- | --- | --- | --- | --- | --- |
| 2 | 0.885 | 2.856 | 3 | 3.428 | yes |
| 2 | none | 4 | 3 | 4 | **no** |
| 40 | 0.122 | 267 | 820 | 837 | yes |
| 40 | none | 1600 | 820 | at most 1600 | **no** |

The limit 0.122 is the source's own example of a device (100 keV electrons, channel spacing ten times the radius).

**The source does not have this gap.** It proposes "weak one-axis twisting" before the measurement, and says that this "could reduce the strength required from either individual squeezing stage". It also says that $\chi_{\mathrm{int}}=\pi$ gives a GHZ state at the Heisenberg limit. The card dropped the word "weak".

**This has already caused trouble.** An earlier version of [#7076](https://github.com/OpenRSI-Foundation/physics-commons/issues/7076) reported a win for the hybrid. The reviewer lifted the author's own limits, and twisting alone then did better (8.931 against 6.632). The accepted version reports both answers: twisting is optimal without limits, and "Only in the capped comparison grid does active feedback win".

**Suggested fix**

1. State the limits: a largest twist $\chi_{\max}<\pi$, and a largest measurement strength $\chi_{\mathrm{meas}}$. The source's values would do, for example $\chi_{\max}=0.122$ at $N=40$.
2. Ask for a region instead of one yes or no: "For which limits, transmissions and detector efficiencies is the hybrid strictly better, and by how much?"
3. Record the case without a twist limit as answered "no" for $T=1$ without noise (all $N$), and for $N=2$ at every transmission and noise level.

### Evidence and references

**Sources opened**

- Card: [PC-5963](https://openrsi.foundation/openrsi-physics/commons/p/PC-005963/), read on 29 December 2026.
- Card source: S. Even-Haim et al., "Quantum Metrology in Transmission Electron Microscopy", [arXiv:2507.09243v2](https://arxiv.org/abs/2507.09243v2), 18 November 2026 (v1: 12 July 2025). We used Eqs. (4) and (5), the text on $\chi_{\mathrm{int}}=\pi$, and the hybrid paragraph in the Discussion. That paragraph is in v2 only. We did not have the Supplementary Material.
- Accepted result [#7076](https://github.com/OpenRSI-Foundation/physics-commons/issues/7076) (Q. Qian, accepted 25 December 2026) and its review comments.

**Setting.** As in the card, the twist is $\exp(-\mathrm{i}\chi_{\mathrm{int}}S_z^2/2)$, and the phase is a rotation about $z$. The state is prepared first. Loss, phase and readout follow. Rotations are free between the steps. The measurement record is kept, so $F$ is averaged over the records.

**1. No loss, no limit, any $N$.** Every state of $N$ electrons obeys $F\le N^2$. The twist $\chi_{\mathrm{int}}=\pi$ gives a GHZ state, which reaches $N^2$. So the hybrid can tie but not win. The source states this GHZ property itself.

**2. Two electrons, no limit, any loss and noise.** The hybrid cannot win, for three reasons:

- *Twisting reaches every symmetric two-electron state.* After the twist, the concurrence (a measure of entanglement from 0 to 1) is $C=\sin(\chi_{\mathrm{int}}/2)$. It takes every value from 0 to 1. Two symmetric two-qubit states with the same $C$ differ only by a collective rotation (Takagi factorization of the symmetric $2\times2$ amplitude matrix).
- *The measurement only produces mixtures of such states.* Its Kraus operators are functions of $S_z$, also when the photon detector is imperfect. They keep a symmetric state symmetric.
- *Mixing does not help.* The record does not depend on the phase. For fixed loss and readout, $F$ is convex in the prepared state. So the average over records is at most the best single symmetric state, and twisting alone can prepare that state.

The two protocols therefore have the same best $F$ at every transmission. They also have the same lowest transmission.

*Value of that transmission.* Let each electron survive with probability $T$, and let the readout be ideal. For $T\ge2/3$ the best value is $F=4T^2$, reached at $\chi_{\mathrm{int}}=\pi$. For $T\le2/3$ it is $T(2-T)^2/(2(1-T))\le16/9$. Shot noise is $F=2$, so both protocols beat it exactly when $T>1/\sqrt2$.

*Derivation.* Let $q_0,q_1,q_2$ be the probabilities of both electrons in L, one in each path, and both in R. The two-electron and one-electron outcomes give

```math
F\le 4T^2\bigl[q_0+q_2-(q_0-q_2)^2\bigr]+2T(1-T)\sum_{x\in\lbrace q_0,\,q_2\rbrace}\frac{2\,x\,q_1}{x+q_1/2}.
```

This is concave in $(q_0,q_1,q_2)$ and symmetric in $q_0,q_2$, so $q_0=q_2=p/2$ is best. Then $F=4T^2p+8T(1-T)p(1-p)$. Its maximum over $p$ is at $p=\min\bigl(1,\tfrac{2-T}{4(1-T)}\bigr)$.

**3. Two electrons, no loss, twist limit $\chi_{\max}<\pi$.** Put $C=\sin(\chi_{\max}/2)<1$ and $D=1-e^{-\chi_{\mathrm{meas}}}$, with $\chi_{\mathrm{meas}}>0$ as in Eq. (5) of the source. Then

| Protocol | Fisher information |
| --- | --- |
| Twisting alone, best | $2+2C$ |
| Measurement alone, best | $2+D$ |
| Hybrid, at least | $2+2C+D(1-C)$ |

The hybrid is ahead of twisting by $D(1-C)>0$ and ahead of the measurement by $C(2-D)>0$.

*Derivation.* A symmetric state with concurrence $C$ has best $F=2+2C$. This gives the first row. For the hybrid, twist to $C$ and then rotate by 90° about $x$. Up to a phase the amplitudes of LL, LR, RL, RR are now $(a,b,b,a)$ with $a^2=(1-C)/4$ and $b^2=(1+C)/4$. For a record $h$, the Gaussian measurement multiplies the amplitude of $S_z=m$ by a factor proportional to $e^{-\chi_{\mathrm{meas}}(m-h)^2/2}$. All amplitudes stay real. Counting the electrons in each path then gives, averaged over $h$,

```math
F=2+4\bigl(b^2-e^{-\chi_{\mathrm{meas}}}a^2\bigr)=2+2C+D(1-C).
```

No step depends on the record. The same calculation from an unentangled state gives at most $2+D$, which is the source's own formula for $N=2$.

**4. Forty electrons.** The twisting values use the standard one-axis-twisting variances. The verifier checks them against the full state. The value 820 is the source's measurement-only formula at perfect resolution. The hybrid value is $\tfrac12N^2+N-2V_{\min}$, where $V_{\min}$ is the smallest spin variance after the twist. With the limit 0.177, the source's best twist for conventional readout, the values are 428, 820 and 838.

**Strongest defences of the card**

- *"The solver is meant to state the constraints."* Then "yes" and "no" are both correct answers. Two correct solutions could contradict each other.
- *"A full twist is unrealistic."* We agree, and so does the source. This is why the card needs a limit.
- *"GHZ states do not survive loss."* True for many electrons. But for two electrons the result holds at every transmission. The card also includes the lossless case.
- *"#7076 already shows this."* It covers four electrons at 1% bit error and $T\ge0.86$. The question on the page was not changed, and the status is still "Open".

**Limits.** We do not decide who wins for $N\ge3$ with loss and no twist limit. The argument in step 2 fails there, because twisting no longer reaches every symmetric state. We do not compute the lowest transmission under a twist limit. Loss between the twist and the measurement is not covered. At $N=40$ the hybrid gains only about 1% in phase uncertainty over the ideal measurement alone.

**Computation.** `verify_challenge.py` uses only the Python standard library. Run `python3 -I -B verify_challenge.py`; it takes about a second. The output is in `verification_output.txt`: 18 checks, `RESULT: CHALLENGE CONFIRMED`.

- Exact arithmetic: the GHZ values for $N=2,\dots,8$, the two-electron formulas, and the threshold $1/\sqrt2$.
- Certified bounds: the order of the three protocols for $N=40$.
- Floating point, as a cross-check only: 2000 random symmetric states rebuilt from one twist and one rotation, and the integral over the noisy record.

**Negative controls.** Seven false claims are rejected. Examples: the hybrid wins without a limit; a measurement without resolution helps; two electrons beat shot noise at $T=0.70$; step 2 also holds for three electrons.

**What is new here.** The GHZ remark is from the source, and the four-electron result is from #7076. New here are the two-electron result for all loss and noise, the exact two-electron formulas with a twist limit, and the report that the card omits the limit that decides its question. We searched open and closed issues for the card number, the source identifier and the topic. We found one solution to this card (#7076) and no challenge.

### Exploit submission

_No response_

### Affected submission

None. Accepted result #7076 is used as evidence and is not disputed.

### AI trajectory

Not linked yet. The redacted session trace must be added before posting. Claude Code (`claude-opus-5-6`) did the card audit, the source check, the proof, the verifier and the write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
