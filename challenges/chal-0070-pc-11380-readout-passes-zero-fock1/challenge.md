# [Challenge] PC-11380: The readout clause passes states with zero |1⟩ population, so it does not certify the target

### Problem

PC-11380

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks for an experiment that prepares and certifies the single-phonon Fock state $|1\rangle$. Its only readout requirement is this:

> experimental readout after recompression must certify quantum non-Gaussianity of the prepared motional state, for example via quadrature tomography reconstructing Wigner negativity or a quantum non-Gaussianity witness.

This clause does not test for $|1\rangle$. It passes states that contain no $|1\rangle$ at all. The card gives no minimum fidelity, no target population and no confidence level.

**The same control scheme makes such states.** Write $p_1=\langle1|\rho|1\rangle$ for the target population.

| Prepared state | $p_1$ | Passes the clause? | Why |
| --- | --- | --- | --- |
| $\lvert2\rangle$ or $\lvert3\rangle$ | 0 | yes | The Wigner function is negative |
| Even cat state | 0 | yes | Even parity removes $\lvert1\rangle$; the Wigner function is negative |
| $\psi_m\propto\lvert0\rangle+\sqrt{48}\,m^{-3}\lvert3\rangle$, integer $m\ge2$ | 0 | yes | The Wigner function is negative at $(x,p)=(-m/2,0)$ |
| $(1-\epsilon)\lvert0\rangle\langle0\rvert+\epsilon\lvert1\rangle\langle1\rvert$ | any $\epsilon>0$ | yes, by a witness | No mixture of Gaussian states gives it |

The first two rows are not exotic. The card's own source, arXiv:2606.10042, prepares higher Fock states and even cat states with the same static cubic term and the same modulated linear force.

The third row shows that the state can also be almost pure vacuum. At $m=4$ the vacuum population is already $0.988$.

So an experiment can follow every step, miss $|1\rangle$ completely, and still pass the readout clause.

**The source uses a different test.** It optimizes and reports the fidelity with the target state. The card lost this part.

**The same gap was fixed on a sister card.** [Challenge #4724](https://github.com/OpenRSI-Foundation/physics-commons/issues/4724) by Qingyun Qian and Xiang Hao was upheld for PC-14191. That card now needs a one-sided 95% lower confidence bound above 0.50 on the target population. PC-11380 did not get this fix. The last row of the table is their example. The first three rows are stronger: the target population is exactly zero, and full tomography really does show Wigner negativity.

**Suggested fix.** Replace the readout clause with:

> Experimental readout after recompression must give a one-sided 95% lower confidence bound $L>0.50$ on $p_1=\langle1|\rho|1\rangle$. Here $\rho$ is the normalized motional state averaged over all eligible runs, in the declared Fock basis of the tight trap. The bound must include finite-sample, calibration and readout errors, and must account for unmeasured higher levels.

No separate non-Gaussianity test is then needed, because

```math
\pi W(0,0)=\sum_n(-1)^np_n\le1-2p_1<0\qquad\text{when }p_1>\tfrac12 ,
```

while every mixture of Gaussian states has $W\ge0$. The `still_open` field should name the same threshold.

**What this challenge does not say.** The experiment is still open and worth doing. The title and the first sentence do name $|1\rangle$. The problem is that the stated pass condition does not check it. The accepted partial result [#3833](https://github.com/OpenRSI-Foundation/physics-commons/issues/3833), which shares a contributor with this challenge, bounds $p_1$ directly and is not affected.

### Evidence and references

**Sources opened**

- Card PC-11380, read on 29 December 2026 from [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json). Its status is open.
- P. T. Grochowski and O. Romero-Isart, [arXiv:2606.10042v1](https://arxiv.org/abs/2606.10042v1), 8 June 2026. This is the source that posed the problem.
  - p. 4, Eq. (13): the control Hamiltonian $\hbar\omega[\frac12(\hat p^2+\hat x^2)+\eta_\omega\hat x^3+f(t)\hat x]$. The system is "approximately controllable, i.e., by modulating the linear term, one can realize any quantum state with the fidelity arbitrarily close to 1". The authors "use the state-transfer fidelity with respect to the target state".
  - p. 5: after compression "the state needs to be measured and certified".
  - p. 6: the example for $|1\rangle$ reaches $1-F\approx0.005$.
  - p. 7 and Fig. 3(b): the same control applied to "high-number Fock states $|n\rangle$ and symmetric cat states".
- Physics Commons [#4724](https://github.com/OpenRSI-Foundation/physics-commons/issues/4724): the upheld challenge on PC-14191, with the maintainer's decision.
- Physics Commons [#3833](https://github.com/OpenRSI-Foundation/physics-commons/issues/3833): the accepted partial result on this card.

I searched the open and closed issues on 29 December 2026. I found no challenge on PC-11380.

**Conventions.** $[x,p]=i$. The vacuum has $W(0,0)=1/\pi$. Units are those of the trap where the state is read.

**Fock states.** $\pi W(0,0)=(-1)^n$ for $|n\rangle$, so $|3\rangle$ is negative at the origin. For $|2\rangle$, $\pi W(1,0)=-e^{-1}$.

**Even cat states.** Take $\psi\propto e^{-(x-a)^2/2}+e^{-(x+a)^2/2}$ with $a>0$. Then

```math
W(0,p)\propto e^{-p^2}\left[\cos(2ap)+e^{-a^2}\right].
```

At $p=\pi/(2a)$ the bracket is $e^{-a^2}-1<0$. The state is even and $|1\rangle$ is odd, so $p_1=0$ exactly.

**Mostly-vacuum states.** Take $\psi_m\propto[1+H_3(x)/m^3]\,e^{-x^2/2}$, where $H_3=8x^3-12x$. This is the third row of the table. Then

```math
\pi W\left(-\tfrac m2,0\right)=-\frac{48}{m^6+48}\left(\tfrac38m^4-\tfrac32m^2+1\right)e^{-m^2/4}<0\qquad(m\ge2).
```

| $m$ | $p_0$ | $p_1$ | $p_3$ | $\pi W(-m/2,0)$ |
| --- | --- | --- | --- | --- |
| 2 | 0.5714 | 0 | 0.4286 | $-0.158$ |
| 3 | 0.9382 | 0 | 0.0618 | $-0.116$ |
| 4 | 0.9884 | 0 | 0.0116 | $-0.0155$ |

The negativity becomes tiny for large $m$. The rows $m=2,3$ are large enough to matter in practice.

**A direct link to the card's controls.** Add the constant force $f=-\frac32\eta_\omega$ to the static cubic term. Then

```math
\left(x^3-\tfrac32x\right)|0\rangle=\tfrac{\sqrt3}{2}\,|3\rangle .
```

To first order in $\eta_\omega$, this drive sends the vacuum only to $|3\rangle$ and never to $|1\rangle$. The second-order term cannot reach $|1\rangle$ either, by parity. This is a perturbative statement, and the effect is small at $\eta_\omega=0.04$. It shows the mechanism. Larger amplitudes need the shaped force of the source.

**The mixture.** This is the argument of #4724. A Gaussian mixture for this state could use only Gaussian states with no population above level 1. A pure Gaussian state has the generating function $e^{az^2+bz}$. Setting its $z^2$ and $z^3$ coefficients to zero gives $a=-b^2/2$ and $b^3=0$, so only the vacuum is left. Mixed Gaussian states are mixtures of pure ones. Hence every $\epsilon>0$ is non-Gaussian. For $\epsilon\le\frac12$ the Wigner function is nowhere negative, so this row needs a witness and not Wigner negativity.

**Computation.** `verify_challenge.py` uses only the Python standard library. Every decision uses exact rational arithmetic. It computes the Wigner functions from the Weyl integral and the populations from Gaussian moments. It does not check the cat-state formula, which is proved above. Run

```text
python3 -I -B verify_challenge.py
```

The output is in `verification_output.txt`: 25/25 checks, `RESULT: CHALLENGE CONFIRMED`. It includes negative controls, such as the vacuum, the true target $|1\rangle$ and a state with some $|1\rangle$ added. Three tampered runs (`--tamper force`, `state` or `point`) each fail and exit with code 1.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

Claude (Claude Opus 5.6, Claude Agent SDK) screened the public cards, found the gap, wrote the verifier and drafted this text. The argument, the verifier and its output are given in full. No session transcript is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
