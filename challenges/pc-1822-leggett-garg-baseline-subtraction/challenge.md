# [Challenge] PC-1822: Without baseline subtraction, a constant signal violates the stated Leggett–Garg inequality

### Problem

[PC-1822](https://openrsi.foundation/openrsi-physics/commons/p/PC-001822/) · Operational noninvasiveness for continuous weak Leggett–Garg measurements

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card models the detector current as $I(t)=I_0+(\Delta I/2)Q(t)+\xi(t)$ "with baseline I₀". It then says that at lag $\tau>0$ "the current autocorrelation equals (ΔI/2)²⟨Q(t)Q(t+τ)⟩ plus the cross terms" between $Q$ and $\xi$. That is false for the current it defines. The autocorrelation also contains $`I_0^2+I_0\Delta I\langle Q\rangle`$, and the card never says to subtract $I_0$.

The source that poses the problem does subtract it. Emary, Lambert and Nori define $`C_I(\tau)=\langle[I(t)-I_0][I(t+\tau)-I_0]\rangle_t`$ in Eq. (52). The card keeps their symbol $C_I$ and their bound but drops this definition.

The omission breaks the test. Take $Q(t)=+1$ forever and a detector with no back-action. Both cross terms vanish, which is the card's condition for its inequality to carry over to the current. For the current as written, the left side is $(I_0+\Delta I/2)^2$ and the bound is $(\Delta I/2)^2$. At $I_0=10\,\Delta I$ the left side is **441 times the bound**. Once $`|I_0/\Delta I|>(1+\sqrt{37})/6\approx1.18`$, **every** macrorealist history breaks the inequality, even with perfect noninvasiveness. A control that proves the cross terms vanish, which is what the problem asks for, would then not make a violation meaningful.

**Suggested correction.** Replace the sentence beginning "At a lag τ > 0" with

> Define $`C_I(\tau)=\langle[I(t)-I_0][I(t+\tau)-I_0]\rangle_t`$, where $I_0$ is calibrated independently and $\langle\cdot\rangle_t$ is a long-time average with $\langle\xi\rangle_t=0$. For $\tau>0$ it equals $`(\Delta I/2)^2\langle Q(t)Q(t+\tau)\rangle_t`$ plus $\Delta I/2$ times the cross terms $`\langle Q(t)\xi(t+\tau)\rangle_t`$ and $`\langle\xi(t)Q(t+\tau)\rangle_t`$ (white detector noise does not contribute at $\tau>0$).

The rest of the statement can stay. The open question is unchanged.

### Evidence and references

**Expansion.** With $\langle\xi\rangle=0$ and white noise, for $\tau>0$

```math
\langle I(t)I(t+\tau)\rangle=I_0^2+I_0\Delta I\langle Q\rangle+\left(\tfrac{\Delta I}{2}\right)^2\langle Q(t)Q(t+\tau)\rangle+\tfrac{\Delta I}{2}\big[\langle Q(t)\xi(t+\tau)\rangle+\langle\xi(t)Q(t+\tau)\rangle\big].
```

**Effect on the inequality.** Let both cross terms vanish. Write $u=2I_0/\Delta I$ and let $G$ be the Leggett–Garg combination of $Q$, so $-3\le G\le1$. Three readings of "autocorrelation" give

| Quantity used for $C_I$ | $[C_I(\tau_1)+C_I(\tau_2)-C_I(\tau_1+\tau_2)]/(\Delta I/2)^2$ | Constant $Q=+1$, $I_0=10\Delta I$ |
|---|---|---:|
| Raw current | $G+u^2+2u\langle Q\rangle$ | 441 |
| $I-I_0$ (source) | $G$ | 1 |
| $I-\langle I\rangle$ | $G-\langle Q\rangle^2$ | 0 |

Only the source definition gives the card's formula in general. Subtracting the measured mean matches it only when $\langle Q\rangle=0$.

**Every macrorealist history fails.** Time averages do not depend on the starting point, so $\langle Q\rangle$ is the average of $(a+b+c)/3$ over triples $(a,b,c)=(Q(t),Q(t+\tau_1),Q(t+\tau_1+\tau_2))$. For $u>2$, minimizing over the eight sign triples gives

```math
G+u^2+2u\langle Q\rangle-1\ \ge\ \min\{u^2-2u,\ u^2-\tfrac23u-4\}.
```

This is positive for $u>(1+\sqrt{37})/3$. Negative $u$ follows from $Q\to-Q$. The condition is sufficient, and I do not claim it is sharp.

**The raw test cannot detect quantum behavior.** In the weak-coupling limit of the source's Eq. (56), $\cos\Omega\tau=1/2$ gives $G=3/2$ with $\langle Q\rangle=0$. At $I_0=10\Delta I$ the raw value is 401.5, below the 441 of the constant signal.

**Time average.** The card's averages have no subscript. If each lag is taken from one fixed start, the history $Q=+1,+1,-1$ at $t=0,\tau,2\tau$ gives $1+1-(-1)=3$. The source's $\langle\cdot\rangle_t$ removes this ambiguity too.

`verify_challenge.py` checks all of this in exact rational arithmetic, including invasive and noninvasive noise models.

**Sources opened**

- [Emary, Lambert and Nori, *Leggett–Garg inequalities*](https://arxiv.org/pdf/1304.5133#page=22), Rep. Prog. Phys. 77, 016001, published online 23 December 2013, [doi:10.1088/0034-4885/77/1/016001](https://doi.org/10.1088/0034-4885/77/1/016001). arXiv v3, p. 22, Eqs. (49)–(56), and p. 23, Sec. 4.5, where the problem is posed.
- [Ruskov, Korotkov and Mizel, PRL 96, 200404](https://intra.ece.ucr.edu/~korotkov/papers/PRL-96-200404-2006.pdf#page=2), 24 May 2006, [doi:10.1103/PhysRevLett.96.200404](https://doi.org/10.1103/PhysRevLett.96.200404). Page 2, Eqs. (2)–(5). Eq. (3) defines $`K_I(\tau)\equiv\langle[I(t)-I_0][I(t+\tau)-I_0]\rangle`$.
- [Palacios-Laloy et al., Nature Physics 6, 442](https://arxiv.org/pdf/1005.3435#page=7), 18 April 2010, [doi:10.1038/nphys1641](https://doi.org/10.1038/nphys1641). The experiment. arXiv v1, PDF p. 7 uses $`\langle(X(t)-\bar X)(X(t+\tau)-\bar X)\rangle_t/(\delta X/2)^2`$.

### Exploit submission

Not applicable. This problem has no checking program.

### Affected submission

None. The accepted result [#3055](https://github.com/OpenRSI-Foundation/physics-commons/issues/3055) is not affected. [Its proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4514a611ea6b85d5b6f52cf2128f0bbb54a556f9/problems/PC-001822-negative-control-audit/proof.md) starts from "the baseline-subtracted record", which already departs from the card's wording.

### AI trajectory

`log.md` in the accompanying materials contains a redacted account of the source checks, calculations and duplicate searches.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
