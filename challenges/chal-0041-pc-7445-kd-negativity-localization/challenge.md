# [Challenge] PC-7445: Part (b) joins two different claims that have different answers

### Problem

[PC-7445](https://openrsi.foundation/openrsi-physics/commons/p/PC-007445/) · Kirkwood–Dirac negativity in dose-limited absorber localization

### Challenge type

Statement is ambiguous or differs from its source

### Description

Part (b) asks to decide "whether, as Hance found for binary detection of a weak absorber, negativity gives only a single-shot gain, **that is**, whether the asymptotic error exponent of $N$-trial localization depends on the dark outputs alone". The words "that is" treat two claims as one. For localization they are different claims, and the answers do not agree.

**1. The second claim is false for every $d\ge2$ and every $0\le t<1$.** Use the uniform probe and compare two readouts.

- **A:** detect each path directly.
- **B:** the same, but replace paths 1 and 2 by the outputs $(1,\pm i)/\sqrt2$ on those two paths.

Both have the same probe, the same absorption in every path, $N_{\rm tot}=0$ and no dark output. In A, the laws for two absorber positions differ only by exchanging two click probabilities, $t/d$ and $1/d$. In B, positions 1 and 2 give identical laws. The localization exponent is the smallest Chernoff information over pairs of paths. The values are

$$
C_A=-\ln\left[1-\frac{(1-\sqrt t)^2}{d}\right]>0,\qquad C_B=0 .
$$

So neither the dark outputs nor $N_{\rm tot}$ fixes the exponent. A dark output can also be useless. The outputs $(1,\pm1)/\sqrt2$ on paths 1 and 2 give a dark port that fires, and the exponent is still zero.

**2. The first claim has no single answer, because the card does not say what is held fixed.** For $d=2$ and $0<t<1$:

| What is held fixed | Does negativity raise the best exponent? |
|---|---|
| Balanced probe | Yes. The best value rises from $-\ln[(1-t)/2+\sqrt t]$ to $-\ln[(1-t)/2+2t/(1+t)]$ |
| Nothing: probe and readout both optimized | No. The best value is $-\ln t$, reached with $N_{\rm tot}=0$ |

Neither case needs a dark output. Accepted result [#9016](https://github.com/OpenRSI-Foundation/physics-commons/issues/9016) proves both rows. It also notes that dark data alone need not fix the exponent at $d=2$. The card still asks (b) as one open yes/no question.

In the first row the pattern is even the reverse of "only a single-shot gain". The readout $(1,-\sqrt t)$, $(\sqrt t,1)$, up to normalization, has $N_{\rm tot}>0$. Its one-trial error is larger than that of A by $t(1-t)/[2(1+t)]$, but its exponent is larger too. Exact errors at $t=1/4$:

| Trials $N$ | A, $N_{\rm tot}=0$ | Negative readout, $N_{\rm tot}=1/10$ |
|---:|---:|---:|
| 1 | 0.3125 | 0.3875 |
| 8 | 0.0742 | 0.0651 |
| 32 | 0.001780 | 0.000143 |

**3. The step from Hance's test to localization is not valid.** Hance compares "absorber present" with "absorber absent". An absorption is impossible when the absorber is absent. This gives his Eq. (32), where the exponent is a fixed absorption term plus a dark-output term. In localization an absorber is always present, so absorption can happen under every hypothesis. With a uniform probe it carries no information about position. The fixed term is gone, and bright clicks can set the exponent.

The card also allows all $0\le t<1$, including an opaque absorber. Hance limits the finding to weak absorbers and says that for a strongly absorbing object "negativity does raise the exponent".

**Suggested fix**

- Delete "that is, whether the asymptotic error exponent of $N$-trial localization depends on the dark outputs alone". Record it as false for all $d\ge2$.
- Define the exponent as the smallest Chernoff information over pairs of paths, with absorptions included.
- Ask two separate questions for $d\ge3$. At a fixed probe, can a readout with $N_{\rm tot}>0$ beat every readout with $N_{\rm tot}=0$? Does the answer change when the probe is optimized as well?
- Ask separately whether the best exponent needs dark outputs.
- Record the $d=2$ answers from #9016 as settled.
- Say that Hance's finding is for a weak absorber in a present/absent test, and use it as motivation only.

This challenge does not concern part (a). We have not solved the repaired questions for $d\ge3$.

### Evidence and references

- Card text: [PC-7445](https://openrsi.foundation/openrsi-physics/commons/p/PC-007445/), read on 28 December 2026.
- Source: [J. R. Hance, arXiv:2610.00740v2](https://arxiv.org/abs/2610.00740v2), 3 November 2026. Section V B (pp. 13–14) has Eq. (32), the statement that the absorbed outcome never occurs when the object is absent, and the sentence on strongly absorbing objects. The localization question is on p. 18. It asks how negativity and null structure trade off. It does not claim that the exponent depends on dark outputs alone.
- Accepted result: [#9016](https://github.com/OpenRSI-Foundation/physics-commons/issues/9016), 26 December 2026, and its [proof](https://github.com/DelicateNorman/pc-7445/blob/a69b306c3b0963456c08055c5de972eddd9ebe0f/submission/proof.pdf), Section 5, Eqs. (5a) and (6).

**What is new here.** The counterexample for every $d$, the zero-exponent pair, the useless dark port, and the reason why the binary argument does not transfer. The two optimal values in the $d=2$ table and the negative readout are from #9016.

**Proof of point 1.** Write $P_a$ for the outcome law when the absorber is in path $a$.

- Design A: click $a$ has probability $t/d$, every other click $1/d$, and absorption $(1-t)/d$. For $a\ne b$ the Chernoff sum is $1-(1+t)/d+(t^s+t^{1-s})/d$. By the inequality of arithmetic and geometric means its minimum is at $s=1/2$, which gives $C_A$. All KD entries are $0$ or $1/d$.
- Design B: for the absorber in path 1 or path 2, both outputs $(1,\pm i)/\sqrt2$ click with probability $(1+t)/(2d)$. All other outcomes also agree, so the two laws are identical. The error cannot go to zero and $C_B=0$. The KD entries of paths 1 and 2 with these outputs have real part $+1/(2d)$, and each output has empty-device probability $1/d$.

**Computation.** `verify_challenge.py` uses only the Python standard library and exact rational arithmetic. It derives every outcome law in two ways, from attenuated amplitudes and from the KD matrix. It tests point 1 for $d=2,\dots,8$ at 41 values of $\sqrt t$, and it checks the closed forms used in point 2. It computes the exact errors after $N$ trials by summing over all outcome counts. It also reproduces Eq. (32) for present/absent detection, where the two readouts A and B do have equal exponents. Run `python3 -IS -B verify_challenge.py`. The output is in `verification_output.txt`: 29/29 checks, `RESULT: CHALLENGE CONFIRMED`.

**Negative controls.** All are rejected: pairs with different dark outputs, different $N_{\rm tot}$ or different probes, a design compared with itself, a transparent object, a non-orthogonal readout, a gain at $t=0$, and a false exponent.

### Exploit submission

_No response_

### Affected submission

None is invalidated. [#9016](https://github.com/OpenRSI-Foundation/physics-commons/issues/9016) is cited in support.

### AI trajectory

Not linked yet. The work was done in Claude Code with `claude-opus-5-6`: card and issue search, reading of the source and of #9016, derivation, verifier and text. A redacted trace link will be added before posting.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
