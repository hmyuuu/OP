# [Challenge] PC-3995: the requested purification erases the clock offset, and independent phase conventions hide it

### Problem

[PC-3995](https://openrsi.foundation/openrsi-physics/commons/p/PC-003995/) · Spatially separated experimental realization of foundational qubit-entanglement clock synchronisation

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks for an experiment that cannot succeed as described. It wants two stations to:

- have "different time origins and independent local phase conventions";
- use a purification that "prepares singlets in the stations' local conventions";
- read the clock offset from local qubit measurements, "without a shared phase reference or propagation-time information in the offset estimator".

Let $\omega$ be the qubit frequency, $\delta$ the clock offset, and $\chi$ the unknown phase between the two conventions. Each station runs its operations at chosen readings of its own clock.

**1. Independent conventions hide the offset.** The qubit data depend on $\delta$ and $\chi$ only through

```math
\varphi=\omega\delta+\chi .
```

So an offset $\delta+s$ with convention phase $\chi-\omega s$ gives exactly the same data as $(\delta,\chi)$. This holds for any number of pairs and any local operations with classical messages. Any estimator must be wrong by at least $s/2$ in one of the two cases. If $\chi$ is unrestricted, its worst error is at least half the "unambiguous range". A guess without data does equally well.

**2. The purification step erases the offset, even if $\chi$ is known.** The purification removes $\varphi$, and $\omega\delta$ is part of $\varphi$. Suppose Alice and Bob purify at local readings $\tau_1,\tau_2$, then measure $X$ at readings $\tau_A,\tau_B$. For perfectly purified pairs,

```math
\langle X_AX_B\rangle=-\cos\big(\omega[(\tau_B-\tau_2)-(\tau_A-\tau_1)]\big).
```

Neither $\delta$ nor $\chi$ appears. Raw singlets give $-\cos(\omega(\tau_B-\tau_A)-\varphi)$, which does contain the offset.

Preskill reached this conclusion in 2000. After purification, "the phase of the new pairs is determined by their time offset and therefore still unknown. Alice and Bob are no better off." The card does not mention this.

**3. The "phase-capture range" is already a phase reference.** Purification to the right state needs $|\varphi|<90°$. The stations must therefore know $\omega\delta+\chi$ to within a quarter period in advance. This conflicts with independent conventions.

**Suggested fix**

Drop the purification step and state the phase reference openly. For example:

> Two remote stations have clocks with a common calibrated rate. They share raw entangled pairs of two-level systems with frequency $\omega$. First calibrate the total phase from pair delivery and pulse conventions at one known offset, and show that it stays stable. Then impose test changes of the offset and recover them modulo $2\pi/\omega$ from local measurements and exchanged outcomes. Vary the classical communication delay. Report the calibration as a shared phase reference, with its contribution to the error.

An absolute offset is possible with the two-frequency method of Jozsa et al. It needs both species to have the same total phase between the stations. The card should then require evidence for that. It gives the offset modulo $2\pi/|\omega_1-\omega_2|$.

The card should also cite Preskill, and Yurtsever and Dowling. It should ask any purification-based proposal to show where the offset survives.

We do not claim that entangled qubits are useless for comparing clocks. Raw pairs with a known phase do carry the offset. The problem is this combination of requirements.

### Evidence and references

**Sources opened**

- Card: [PC-3995](https://openrsi.foundation/openrsi-physics/commons/p/PC-003995/), read on 29 December 2026. It lists one source and no settled results.
- Card source: M. Krelina et al., [arXiv:2604.10243v2](https://arxiv.org/abs/2604.10243v2), 10 December 2026, p. 3. It describes Preskill's objection, then says that purification "can eliminate the unknown phase errors". It credits the 2018 paper below.
- R. Jozsa et al., [arXiv:quant-ph/0004105v3](https://arxiv.org/abs/quant-ph/0004105v3), 30 June 2000. Page 3 gives the two-frequency method, with one "common offset" phase for both frequencies.
- J. Preskill, [arXiv:quant-ph/0010098v1](https://arxiv.org/abs/quant-ph/0010098v1), 29 October 2000. The quote is in Section VI, p. 5.
- U. Yurtsever and J. P. Dowling, [arXiv:quant-ph/0010097v1](https://arxiv.org/abs/quant-ph/0010097v1), 27 October 2000. The abstract says "asynchronous entanglement purification is not possible".
- E. O. Ilo-Okeke et al., [arXiv:1709.08423v1](https://arxiv.org/abs/1709.08423v1), 25 September 2017. We read the arXiv version. The journal site was unavailable, so we did not check the published version (npj Quantum Information 4, 40, 2018).
- H. A. Oujaa et al., [arXiv:2510.16895v2](https://arxiv.org/abs/2510.16895v2), 2 December 2025. Page 4 gives the capture condition $|\varphi|<\pi/2$.

**Why the data depend only on $\varphi$.** Take $H=\omega|1\rangle\langle1|$ for each qubit. Bob's clock reads $\tau=t+\delta$. Suppose he applies an operation $M$ at reading $\tau$, in his own convention. Refer it back to $t=0$:

```math
M\ \to\ V^\dagger M_\tau V,\qquad V=e^{i\varphi|1\rangle\langle1|}.
```

Here $M_\tau$ is $M$ evolved to reading $\tau$, and contains neither $\delta$ nor $\chi$. The same $V$ appears in every operation Bob makes. All these factors therefore collapse to one $V$ per qubit, acting on the delivered state. An unknown phase in the delivered pairs adds to $\varphi$ in the same way. Local noise that is constant in time and has no preferred phase changes nothing.

**The strongest defence of the card.** Ilo-Okeke et al. say that purification solves Preskill's problem, and that the original protocol can then be run. Their first claim is right: the output is a singlet in the local conventions. But their phase $\varphi$ (Eqs. 5–6) already includes $\omega\delta t$, where $\delta t$ is the time between the two stations' first operations. The output state (Eq. 9) has $\varphi=0$ for every $\delta t$. When the operations start at agreed local readings, $\delta t$ is fixed by the clock offset. So the offset is removed together with the unwanted phase.

Oujaa et al. use the time since Alice's measurement as the signal. After purification that time is measured relative to the lag $\tau_2-\tau_1$ between the purification steps, so the offset cancels again.

**Before full purification.** After random bilateral rotations, a pair depends on $\varphi$ only through the fidelity $F=p/4+(1-p)\cos^2(\varphi/2)$, where $p$ is the noise strength. So with $\chi=0$, such pairs cannot tell $+\delta$ from $-\delta$. Any remaining information disappears as $F\to1$.

**What still works.** The script confirms these cases, so the claim is not too broad:

- Raw pairs with a known total phase reveal the offset.
- Two species with one common phase reveal the offset.
- Purification at a known true simultaneous time keeps the signal, but this needs synchronized clocks.
- A clock step made between purification and readout is visible. The offset present before the step is not.

**Computation.** `verify_challenge.py` uses only the Python standard library and exact rational arithmetic. It simulates the clocks, free evolution, rotations, a two-pair purification round and the readout directly. It does not assume the result in point 1. Run `python3 -IS -B verify_challenge.py`; it takes about two seconds. The output is in `verification_output.txt`: 24/24 checks, `RESULT: CHALLENGE CONFIRMED`.

**Negative controls.** Three false claims are rejected: raw pairs never carry the offset; purified pairs still show it; and one common phase can hide it for two species. Shifting $\delta$ alone also changes the data, as it should.

**What is new here.** The objection to purification is Preskill's, and Yurtsever and Dowling made a similar one. New here are the direct check against the later purification proposal and the link to the card's wording. We found no issue in this repository that reports it. The nearest is [#7714](https://github.com/OpenRSI-Foundation/physics-commons/issues/7714), on PC-3992. It uses the same review article but concerns optical time transfer.

### Exploit submission

_No response_

### Affected submission

None. The card lists no accepted results.

### AI trajectory

The session was run in Claude Code (`claude-opus-5-6`) on 29 December 2026. It covered the card audit, source reading, issue search, exact simulation and write-up. A redacted trajectory has not been exported yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
