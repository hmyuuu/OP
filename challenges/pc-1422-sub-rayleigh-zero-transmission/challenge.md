# [Challenge] PC-1422: A receiver that detects no light meets both error targets

### Problem

[PC-1422](https://openrsi.foundation/openrsi-physics/commons/p/PC-001422/) · Sub-Rayleigh quantum optical super-resolution without prior centroid alignment

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card sets two targets for a sub-Rayleigh receiver:

> "Show a separation mean squared error below that of ideal direct imaging of the same scenes, with the same incident photon budget and centroid information, on a declared sub-Rayleigh interval and centroid field of view. Determine under what loss and alignment conditions the error is within a prespecified tolerance of the quantum precision bound for those scene assumptions."

The solver declares the interval. The card does not say which direct-imaging estimator must be beaten, and it does not ask for a worst-case error. It also does not say which quantum bound applies to a biased estimate. Mean squared error rewards knowing the interval, so **a receiver with zero transmission can meet both targets**. It always reports the midpoint of the interval.

Lengths are in units of $\sigma$, the intensity width of a Gaussian point-spread function. The budget is $N=10^6$ incident photons, as in the card's registered Lean milestone.

| Declared interval | Zero-light receiver, worst MSE | Locally unbiased direct imaging, any separation | Quantum Cramér–Rao value $4/N$ |
|---|---:|---:|---:|
| $[0.02,0.08]$, the Lean interval | $9.0\times10^{-4}$ | at least $1.24\times10^{-3}$ | $4\times10^{-6}$ |
| $[0.078,0.080]$ | $1.0\times10^{-6}$ | at least $1.24\times10^{-3}$ | $4\times10^{-6}$ |

On the second interval the zero-light receiver is four times *below* the quantum Cramér–Rao value. The second task then has no content. Any estimate clipped to that interval has MSE at most $4\times10^{-6}$, at every loss and every misalignment.

**The prose and its checker disagree.** The Lean target fixes $[0.02,0.08]$ and bounds the worst case of *every* measurable direct-imaging estimator, biased or not. The constant fails that target. The prose has no such rule, and `still_open` repeats the loose comparison. The accepted results in #402 and #3883 use the worst-case form, so this report does not affect them.

**Best defense.** A referee may say that a constant does not "estimate" anything. But a real mode sorter with a clipped estimate does use its data, and it passes the second row at any loss. A referee may also give direct imaging the same interval knowledge. That is the right rule, and the card should state it.

**Suggested correction.** Replace the two sentences above with:

> Before taking data, fix an interval I = [s₁, s₂] of sub-Rayleigh separations, a centroid field of view, the mean incident photon number N and a tolerance κ. Score every method by its largest separation mean squared error over I and the field of view. Show that this error is below the smallest worst-case error that any estimator, biased or unbiased, can reach from ideal direct imaging with the same N, I and field of view. Determine the loss and alignment conditions under which it is at most κ times B_Q, a lower bound on the worst-case error of every quantum measurement. For a Gaussian point-spread function of intensity width σ, B_Q = 1/(N/(4σ²) + 4π²/w²) with w = s₂ − s₁. An error below B_D = 1/(N ∫_I F(s) q(s) ds + 4π²/w²) is a sufficient test against direct imaging. Here q(s) = (2/w) cos²(π(s − (s₁+s₂)/2)/w), and F(s) is the Fisher information per photon of ideal direct imaging with known centroid.

A receiver without signal has worst-case error at least $w^2/4$. This is above $B_D$ and more than $\pi^2$ times $B_Q$, so it fails on every interval when $\kappa\le\pi^2$. The sorter bound $1.425\times10^{-5}$ of #3883 still passes. It is at most $0.168\thinspace B_D$ and $3.72\thinspace B_Q$.

### Evidence and references

**Zero-light receiver.** Report $(s_1+s_2)/2$. Its MSE is at most $w^2/4$ for every centroid, loss and offset. An estimate clipped to $I$ has MSE at most $w^2$.

**Direct imaging.** Take the centroid as known, which can only help direct imaging. One photon position has density $p_s(x)=\varphi(x)e^{-s^2/8}\cosh(sx/2)$. Its score is $\frac{x}{2}\tanh\frac{sx}{2}-\frac{s}{4}$. With $\tanh^2u\le u^2$ and $E[x^4]=3+\frac{3s^2}{2}+\frac{s^4}{16}$,

```math
F(s)=E\left[\frac{x^2}{4}\tanh^2\frac{sx}{2}\right]-\frac{s^2}{16}
\le\frac{s^2}{16}\left(2+\frac{3s^2}{2}+\frac{s^4}{16}\right).
```

The right side increases with $s$. For $s\le0.08$ it gives $1/(NF)\ge1.244\times10^{-3}$. This is the Cramér–Rao limit for locally unbiased estimates, which is the usual benchmark in this literature.

**Worst-case bounds.** For any prior $q$ on $I$ that vanishes at both ends, the worst-case MSE is at least $`1/(\int q\thinspace J+\int q'^2/q)`$, where $J$ is the Fisher information of all the data. The $\cos^2$ prior gives $`\int q'^2/q=4\pi^2/w^2`$. For any quantum measurement $J\le N/(4\sigma^2)$.

`verify_challenge.py` checks every comparison with exact fractions. It includes five controls that must fail.

Sources, all opened:

- M. Tsang, [J. Mod. Opt. 65, 1385](https://doi.org/10.1080/09500340.2017.1377306), online 18 September 2017, [arXiv:1605.03799](https://arxiv.org/pdf/1605.03799#page=2). Page 2 states this exact problem for source separation: "If biased estimators are allowed, MSE(θ) can be arbitrarily low". Its example is a deterministic estimator $\check\theta(y)=\theta_0$. It adopts the worst-case error, with the bound in Eqs. (B1)–(B4).
- M. Tsang, R. Nair and X.-M. Lu, [Phys. Rev. X 6, 031033](https://doi.org/10.1103/PhysRevX.6.031033), 29 August 2016, [arXiv:1511.00552](https://arxiv.org/pdf/1511.00552#page=13). Eq. (3.11) gives the quantum information $N/(4\sigma^2)$. Appendix E reports simulated errors that "go below the bounds" because the estimator is biased.
- S. Pirandola et al., [Nature Photonics 12, 724](https://doi.org/10.1038/s41566-018-0301-6), 28 November 2018, [arXiv:1811.01969](https://arxiv.org/pdf/1811.01969#page=10). The card's posing source asks for alignment without a known centroid. It does not define this error comparison.
- I. Ozer et al., [arXiv:2409.04323](https://arxiv.org/pdf/2409.04323#page=13), v2, 12 December 2024, cited by the card. Page 13: "we do not see a consistent trend of sub-Rayleigh superiority over direct imaging in terms of MSE". It attributes this to estimator bias.
- Lean target: theorem `finitePhotonBSPADEAdvantage` in the public [`Solution.lean`](https://github.com/bochencs/pc1422-finite-photon-bspade-advantage-lean/blob/bb3209edbc0a5546375f6fd058e5ee8ca7211483/submission/Solution.lean#L1251-L1258) of [#3883](https://github.com/OpenRSI-Foundation/physics-commons/issues/3883).
- Card text: [data file at commit `abc2bf0`](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/abc2bf098d19a71e27f444763f7278353dff6c98/data/commons/p/71.json), 28 December 2026.

Related precedent: [#6267](https://github.com/OpenRSI-Foundation/physics-commons/issues/6267) was upheld for the direct-imaging comparison in PC-2923. The $B_D$ wording above follows that repair. PC-1422 was not changed. The quantum-bound target and the mismatch with the Lean target are specific to PC-1422.

### Exploit submission

Not applicable. The registered Lean checker rejects this receiver. The defect is in the prose statement.

### Affected submission

None. #402 and #3883 use worst-case comparisons. The card also lists #1270, whose summary compares with the direct-imaging minimax error.

### AI trajectory

`log.md` in the accompanying materials is a redacted summary of the source checks, calculations and duplicate searches.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
