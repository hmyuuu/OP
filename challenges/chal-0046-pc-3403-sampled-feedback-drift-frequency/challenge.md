# [Challenge] PC-3403: the requested Delta_max cannot be a function of measurement strength, gain and nominal rate alone; the card's own settled list says so

### Problem

[PC-3403](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/) · Sampled-data closed-loop stability bounds for finite-bin quantum instrument feedback

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks for

> explicit maximum sampling-period bounds Delta < Delta_max (as a function of measurement strength, feedback gain, and nominal continuous-time convergence rate) that guarantee closed-loop asymptotic or practical stability

for a command "held constant or interpolated" in each bin.

**For a held command, no such function exists at useful gains.** The missing argument is the frequency of the plant's own drift Hamiltonian. The drift does not change the nominal rate. It does decide whether the sampled loop is stable.

The page already contains this fact. The first item under "Already settled" (accepted result [#511](https://github.com/OpenRSI-Foundation/physics-commons/issues/511)) says: "At fixed measurement strength, gain and exact nominal rate, no positive system-independent sampling period guarantees stabilization for zero-order hold." But the statement still asks for the three-argument function, and "Still open" repeats the start of the old statement, cut off in the middle of a sentence. A solver is sent to look for something the same page rules out.

**The three-argument form is not in the source.** The cited review (Section 7.2) says that a theory should quantify how sampling period, measurement strength, gain and nominal rate "jointly determine closed-loop behavior", and that "one seeks conditions of the form Δ < Δmax". It does not say that Δmax depends on only those quantities.

**Example: same three numbers, same period, opposite results**

A qubit S is damped toward the target $|0\rangle$ at rate $\lambda$. A second qubit R is monitored with strength $\kappa$. The drift is $\Omega Z_S/2$. The feedback Hamiltonian is $g(yX_S-xY_S)/2$, where $(x,y,z)$ is the estimated Bloch vector of S. Take $\lambda=1$, $g=8$, $\Delta=1/20$, any $\kappa$, and a product initial state with nonzero coherence and infidelity below $2.6\times10^{-7}$.

| Drift frequency | Nominal rate | Sampled loop with held command |
| --- | --- | --- |
| $\Omega=0$ | 1 | Infidelity falls in every bin. It is below $10^{-11}$ after 240 bins. |
| $\Omega=90$ | 1 | Infidelity grows to above 0.33 and stays there from bin 120 to bin 240. |

During one bin the drift turns the state by $\Omega\Delta=4.5$ rad, but the command stays fixed. Averaged over the bin, the feedback has the wrong sign.

**Suggested fix**

1. Replace the parenthesis by: "(as a function of measurement strength, feedback gain, nominal convergence rate **and a bound on the drift Hamiltonian, or on the bandwidth of the plant, for a stated hold or interpolation rule**)".
2. Replace "Still open" by what remains after the accepted results: sharp or general bounds that include this extra scale, and bounds for stated interpolation rules.
3. Update "A possible first step". It asks for Delta_max for the damped qubit with $Z$ measurement and zero-order hold. Accepted result [#326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) already gives the sharp one-step threshold without drift.

The problem stays meaningful after this change. For a given plant, a small enough period can still work.

### Evidence and references

**Sources opened**

- Card: [PC-3403](https://openrsi.foundation/openrsi-physics/commons/p/PC-003403/), read on 29 December 2026.
- Card source: W. Liang, J. Zhang, G. Guo, D. Dong, [arXiv:2609.06111v1](https://arxiv.org/abs/2609.06111v1), 5 September 2026, Section 7.2.
- Accepted result [#511](https://github.com/OpenRSI-Foundation/physics-commons/issues/511) (D. Titov, 11 December 2026) and its [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/fbf11f6a4dba28822340f7e3d69cc7c79c89b757/pc-3403-sampling-frequency/proof.md).
- Accepted result [#326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) (K. Liu, 8 December 2026) and its [pinned proof](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/f58bd2067912df64a495191e2b4735f9292d8116/PC-3403/proof.md), Section 4.3.

**Claim.** Let $\kappa\ge0$, $g\ge3\lambda>0$ and $0<\Delta\le1/(2g)$. The plant above with $\Omega=9/(2\Delta)$ has nominal rate exactly $\lambda$. With a held command, no product initial state with nonzero coherence in S converges to the target. So a function $\Delta_{\max}(\kappa,g,\lambda)$ that guarantees stability must be zero whenever $g\ge3\lambda$.

**Proof**

*Nominal loop.* Let $v=(1-z)/2$ and $w=x+iy$. The drift commutes with $Z_S$, and the measurement noise has zero mean. So for every $\Omega$ and $\kappa$, and also for correlated states of S and R,

```math
\frac{d}{dt}\mathbb E\,v=-\lambda\,\mathbb E\,v-\frac g2\,\mathbb E|w|^2\le-\lambda\,\mathbb E\,v .
```

Diagonal states reach equality. The nominal rate is therefore exactly $\lambda$.

*One sampled bin.* For product states the record of R carries no information about S, so S evolves deterministically. Write $w(s)=w_0\,q(s)$, $u=1-z$ and $\mu=i\Omega-\lambda/2$. Then

```math
\dot q=\mu q-g z,\qquad \dot u=-\lambda u-g|w_0|^2\,\mathrm{Re}\,q,\qquad q(0)=1 .
```

Since $|z|\le1$, we have $|q(s)|\le1+gs$. Positivity gives $|w_0|^2\le2u_0$. Hence $u(s)\le(1+gs)^2u_0$.

*Growth.* Solve for $q(\Delta)$ and take the real part of $e^{-i\Omega\Delta}q(\Delta)$. Put $c=-\sin(9/2)/(9/2)=0.2172\ldots$ This gives

```math
|q(\Delta)|\ \ge\ 1+\Delta\Big[cg-\frac\lambda2-\frac{\lambda g\Delta}{4}-g(1+g\Delta)^2u_0\Big].
```

*Conclusion.* Suppose $u$ stayed below a value that keeps the bracket positive. Then $|w|$ would grow geometrically, which is impossible because $|w|\le1$. Also $|w|$ never becomes zero, because $|q(\Delta)|\ge e^{-\lambda\Delta/2}-g\Delta>0$. Therefore

```math
\limsup_{k\to\infty}v_k\ \ge\ \frac{c-\frac{\lambda}{g}\left(\frac12+\frac{g\Delta}{4}\right)}{2(1+g\Delta)^2}\ >\ 0 .
```

The numerator is at least 0.0088 for $g\ge3\lambda$ and $g\Delta\le1/2$. Practical stability with a tolerance below this floor fails too. ∎

**The extra scale is enough for this plant.** From the same equation, $\mathrm{Re}\,q(s)\ge1-(|\Omega|+\lambda/2+g)s$. So every $\Delta\le1/(|\Omega|+\lambda/2+g)$ keeps the nominal rate. #511 proves a bound of the same form.

**The strongest defences of the card**

- *"As a function of" may not mean "only of".* Then the card should name the other argument. Without it, a solver cannot know which bound is acceptable, and the page itself says that the listed form fails.
- *The monitored qubit R is separate from S.* The card allows any finite-dimensional system with $r$ channels, so this is a valid example. The effect also appears when S itself is monitored. With $\lambda=1$, $g=8$, $\Delta=1/1000$ and $\kappa=1/4,1,4$, one bin raises the mean infidelity of a near-target state for $\Omega=4500$ and lowers it for $\Omega=0$. For that case we claim only the one-bin result.
- *Interpolation can help.* Yes. #511 shows that a command rotated with the known drift restores the nominal guarantee. That rule needs $\Omega$, which again is not among the three arguments.

**Computation.** `verify_challenge.py` uses only the Python standard library, with exact rationals and outward-rounded intervals. No floating-point number enters a check. Run `python3 -I -B verify_challenge.py`; it takes under one minute. The output is in `verification_output.txt`: 25/25 checks, `RESULT: CHALLENGE CONFIRMED`. It checks the equations against the Lindblad generator, the growth bound at 120 points, both rows of the table, the directly monitored case, and the drift-aware rule at 32 points. The general claim rests on the proof above, not on the test points.

**Negative controls.** Eight false claims are rejected. Examples: the $\Omega=0$ plant also stays above 0.33; growth also occurs at $g=2\lambda$; growth also occurs when the drift turns the state by only 1.5 rad per bin; the drift-aware rule can be stretched to $\Delta=1/20$ at $\Omega=90$.

**What is new here.** The obstruction itself is due to #511. It gives general inequalities for small periods and an explicit non-convergence example for one parameter set with $\Delta\le10^{-3}$. New here are the report that the statement still asks for the excluded form, the comparison with the source, and a short proof with explicit ranges: every $\kappa$, every $g\ge3\lambda$ and every $\Delta\le1/(2g)$. We searched open and closed issues in this repository for the card number and the source identifier. We found solutions, a verifier and reviews, but no challenge to this card.

### Exploit submission

_No response_

### Affected submission

None. The accepted results #326 and #511 are used as evidence and are not disputed.

### AI trajectory

To be added by the submitter: link to the redacted session trace. Claude Code (`claude-opus-5-6`) was used for the card audit, source checks, proof, exact verifier and write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
