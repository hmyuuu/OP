### Problem

[PC-6812](https://openrsi.foundation/openrsi-physics/commons/p/PC-006812/) · Adaptive phase-structured illumination surpassing random phase illumination in single-pass diffraction-plane TEM phase retrieval

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks: "Can selecting later masks from earlier diffraction counts yield strictly better precision than the random-mask baseline?" It compares "the best sequential mask-selection protocol" with "a baseline using independent random phase masks".

This comparison cannot answer the question. The best sequential protocol may ignore the counts. So a "yes" can come from choosing a good mask in advance, with no feedback at all. The card has no baseline of masks fixed in advance.

**1. "Yes" is nearly automatic.** The random masks are recorded, so the random-mask error is an average of the errors of fixed mask schedules. The best fixed schedule is never worse than this average. It is strictly better unless almost all schedules tie. This holds for every object ensemble and every dose.

With one electron there are no earlier counts. Take $N=2$ and a relative phase of $+\delta$ or $-\delta$ with equal probability. Set $s=\sin\delta$. The mean-square errors are:

| Mask | Error divided by $\delta^2$ | At $s=20/101$ |
|---|---|---:|
| Fixed, $\pi/2$ on one pixel | $1-s^2$ | 0.9608 |
| Uniform random | $1-s^2/(1+s)$ | 0.9673 |

The strict gain exists, but feedback is impossible.

**2. At large dose and weak phase, feedback adds nothing to leading order.** Let $F(\theta)$ be the Fisher matrix per electron for mask $\theta$. For any feedback policy, the total Fisher matrix at a given object is the sum of the expected $F(\theta_t)$. A schedule drawn in advance with the same average mask frequencies gives the same matrix. For a weak object the operating point is known in advance (phases near zero), so the best frequencies are known too.

Random masks are still clearly worse. The table gives the Cramér–Rao value of the summed squared error of the $N-1$ relative phases, times the number of electrons, for phases near zero.

| Pixels | One fixed mask | Its value | Uniform random masks | Limit for any one-electron measurements, with or without feedback |
|---:|---|---:|---:|---:|
| 3 | $(0°,0°,240°)$ | $2$ | $2/(4/3-\sqrt3/\pi)\approx2.558$ | $3/2$ |
| 4 | $(0°,60°,0°,120°)$ | $10/3$ | at least $9/2$ | $3$ |

Four pixels is the source's own first test case. There, most of the possible gain over random masks needs no feedback. This also holds for finite weak phases. We took 27 objects with pixel phases $0$ or $\pm a$, where $a\approx0.313<\pi/10$ (the source's range is $\pm\pi/10$). The same fixed mask beats random masks for each one. Its mean value is $3.553$. So mask choice gains at least $0.947$, and feedback could add at most $0.553$.

**3. The card omits what the source reports on this question.** Section 7.2 of the source asks if it would be more efficient "to devise a new illumination scheme based on insights gained from previous experiments". It then says the authors tried this. They used the conjugate of the current phase estimate (feedback), and also Hadamard, Fourier and $\pm\pi$ masks (no feedback needed). They report "nearly identical results to our simpler random phase illumination scheme". The card lists no settled result and does not mention this one.

**Suggested fix**

> Compare three protocols at the same dose, detector and prior: (a) masks chosen from earlier counts, (b) the best mask schedule fixed before the first electron, (c) independent random masks. Is (a) strictly better than (b)? Report (b) against (c) separately.

- Say that the masks are known to the estimator in all three cases.
- Say whether the target is finite-dose Bayesian error or the large-dose limit. By point 2, the leading large-dose term for weak objects shows no feedback gain.
- Change the suggested first step in the same way. It now says "compare optimized sequential masks with random masks".
- Add the numerical finding of Section 7.2 to the record.

We do not claim that feedback is useless. At finite dose it can help, as #7052 shows for $N=2$. We have not solved the repaired question for general $N$.

### Evidence and references

- Card: [PC-6812](https://openrsi.foundation/openrsi-physics/commons/p/PC-006812/), read on 29 December 2026.
- Source: F. Vega Ibáñez and J. Verbeeck, [arXiv:2408.10590v2](https://arxiv.org/abs/2408.10590v2), 6 November 2024. We read the arXiv version, not the journal version. Used here: p. 3 (random-mask model), p. 7 and Fig. 2 (four pixels, $\pm\pi/10$, 16 random masks), and Section 7.2, pp. 11–12.
- Accepted partial result [#7052](https://github.com/OpenRSI-Foundation/physics-commons/issues/7052), 24 December 2026.

**What was already known.** #7052 treats $N=2$ with known $\delta$. It compares feedback with fixed schedules and with random masks separately, which is the split we ask the card to make. Its check report on the card page adds that one fixed mask, $\theta=\delta$, stays within a factor of two of the feedback optimum at every dose. Neither one reports this as an error in the card. The check report also says it found no adaptive-mask result in the source by text search. Section 7.2 does contain one. New here are the one-electron comparison, the large-dose argument, the three- and four-pixel values, the bound below, and the omission of Section 7.2.

**Why the feedback policy has no local gain.** The likelihood is a product of terms $p(k_t\mid\theta_t,\varphi)$, and $\theta_t$ depends only on earlier counts and on randomness. The score terms are uncorrelated, so the total Fisher matrix is $\sum_t\mathbb E[F(\theta_t)]$.

**Bound for uniform random masks, any $N$.** Let $u_1,\ldots,u_N$ be the unit waves at one detector pixel, with sum $S$. Let $\alpha_j$ be the angle between $u_j$ and $S$. Then

```math
\mathrm{tr}\thinspace F=\frac{4}{N^2}\sum_{k}\sum_j\sin^2\alpha_{kj}.
```

For uniform random masks the waves are independent and uniform. Fix $j$ and let $t$ be the length of the sum of the other waves. The angular average of $\cos^2\alpha_j$ is

```math
\frac{3-t^2+|1-t^2|}{4}\ \ge\ \frac12 .
```

So the mean of $\mathrm{tr}\thinspace F$ is at most 2. By convexity, the Cramér–Rao value is at least $(N-1)^2/2$. The limit for any one-electron measurement is $N(N-1)/4$, from the quantum Fisher matrix $(4/N)(I-J/N)$, where $J$ is the all-ones matrix.

For $N=3$, $t=2\cos x$ with $x$ uniform on $[0,\pi/2]$. The mean of $\cos^2\alpha_j$ is then $1/3+\sqrt3/(2\pi)$. Hence $F$ averages to $c\thinspace(I-J/3)$ with $c=4/3-\sqrt3/\pi\approx0.782$. The fixed mask gives exactly $I-J/3$. Random masks need about 1.279 times the dose.

**Computation.** `verify_challenge.py` uses only the Python standard library. All decisive comparisons are exact in $\mathbb Q(\sqrt3)$ or use certified rational bounds. It also checks random masks with 12 phase levels, and random masks limited to $[0,\pi]$, which the source prefers. Run `python3 -IS -B verify_challenge.py`. It takes about two seconds. The output is in `verification_output.txt`: 36/36 checks, `RESULT: CHALLENGE CONFIRMED`.

**Negative controls.** All are rejected: an uninformative fixed mask; a poor fixed mask with four pixels; wrong weights in the feedback identity; a fixed mask beating the quantum limit; a quantum matrix that is too small; and a large-dose gain at $N=2$, where all masks tie.

### Exploit submission

_No response_

### Affected submission

None is invalidated. [#7052](https://github.com/OpenRSI-Foundation/physics-commons/issues/7052) already compares feedback with fixed schedules for $N=2$, so it also answers the repaired question in that case.

### AI trajectory

Claude Code (`claude-opus-5-6`) did the card audit, the source and issue checks, the derivations, the verifier and this text. A redacted session trace is not linked yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
