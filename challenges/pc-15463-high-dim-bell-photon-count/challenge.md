# [Challenge] PC-15463: The odd-dimension success rates use one photon above the stated minimum

### Problem

[PC-15463](https://openrsi.foundation/openrsi-physics/commons/p/PC-015463/) · Optimal success probability of linear-optical high-dimensional Bell measurements for qudit teleportation

### Challenge type

Statement is ambiguous or differs from its source

### Description

The problem asks for the best success probability at each dimension $d$ and each budget of $k$ auxiliary photons. It gives $d-2$ as the minimum budget and says "Existing schemes reach this minimum". The third scheme in that list is Üstün et al. (2025), with "success probability about 2/d^2 for every d".

For odd $d$ that scheme does **not** use the minimum. It embeds the qudits in $d+1$ levels, uses $d-1$ entangled auxiliary photons, and succeeds with probability $`2/[d(d+1)]`$. The last sentence of the card then lists 1/6, 1/8 and 1/15 for $d=3,4,5$ under "with d - 2 or more", without photon counts. The first and third values cost one photon more than $d-2$.

This changes the benchmark in the card's own entry point, which asks for a bound for "three-level states with one auxiliary photon" to compare "with the known achievable value". The only qutrit value tabulated on the card is 1/6, which needs **two** photons. In the cited papers the one-photon values are 1/9 (analytic) and 0.116 (numerical). A solver who takes 1/6 as the $k=1$ record overstates it by a factor of about 1.44.

The catalog already has the correct count elsewhere. [PC-15936](https://openrsi.foundation/openrsi-physics/commons/p/PC-015936/) says the same 2025 scheme reaches $2/(d(d+1))$ "but with d - 1 auxiliary photons". The two cards disagree on the resource that defines this problem.

**Suggested correction.** Replace the Üstün et al. clause by: "Üstün et al. (2025) extend the even- $d$ scheme to odd $d$ with success probability $`2/[d(d+1)]`$, using $d-1$ entangled auxiliary photons, one above the minimum." Replace the tabulated values by entries that state the budget:

| $d$ | $k$ | Success probability | Auxiliary state |
|---|---|---|---|
| 3 | 1 | 1/9 analytic, 0.116 numerical | one single photon |
| 3 | 2 | 1/6 | entangled |
| 4 | 2 | 1/8 | entangled |
| 5 | 3 | 2/25, accepted solution [#7405](https://github.com/OpenRSI-Foundation/physics-commons/issues/7405) | entangled |
| 5 | 4 | 1/15, now below the $k=3$ entry | entangled |

Add the photon count to the second settled line too. This challenge does not claim that 1/6 is impossible with one auxiliary photon. That remains part of the open problem.

### Evidence and references

**The source states the count.** Table I of Üstün et al. prints each success probability "followed by the number of ancillary photons required". Its row for the new protocol reads 0.166; 2, then 0.125; 2, then 0.067; 4 for $d=3,4,5$. The minimum is 1, 2, 3. The introduction gives the ancilla as a state "of d − 2 or d − 1 photons in the even and odd cases respectively". The abstract mentions only a "$(d-2)$-qudit ancillary state", which may be how the slip arose.

**Why the count is $d-1$.** Protocol III.3 needs an even embedding dimension $D\ge d$ and the ancilla of the $D$-level scheme, which holds $D-2$ photons. Theorem III.4 gives

```math
P=\frac{2}{dD},\qquad k=D-2 .
```

Even $d$ allows $D=d$. Odd $d$ needs $D=d+1$, so $k=d-1$.

**Independent check.** `verify_challenge.py` builds the interferometer and the ancilla and sums over all accepted detection records in exact integer arithmetic. It checks that each accepted effect is a known unitary times a constant.

| $d$ | $D$ | Exact success | Photons in the ancilla | Minimum $d-2$ |
|---|---|---|---|---|
| 3 | 4 | 1/6 | 2 | 1 |
| 4 | 4 | 1/8 | 2 | 2 |
| 5 | 6 | 1/15 | 4 | 3 |

It also derives 1/81 and 1/9 exactly for the one-photon qutrit scheme of Luo et al. A double-precision calculation reproduces all five qutrit entries of Table IV of Üstün et al. The one-photon entry is 0.115777, printed there as 0.116. The negative controls remove an ancilla term or one ancilla photon, and the same circuit then has no accepted record.

- [Üstün, Rieffel, Devitt and Saied, Phys. Rev. Applied 24, 044024, 8 October 2025](https://arxiv.org/pdf/2505.16816v2#page=3), Table I (p. 3). See also the introduction (p. 2), Protocol III.3 and Theorem III.4 (pp. 8–9) and Table IV (p. 17). Page numbers refer to arXiv v2.
- [Bharos, Markovich and Borregaard, Quantum 9, 1711, 18 April 2025](https://arxiv.org/pdf/2401.15066v3#page=2), p. 2. The minimum of $d-2$ auxiliary photons, and $2/d^2$ for even dimensions.
- [Luo et al., Phys. Rev. Lett. 123, 070505, 2019](https://arxiv.org/pdf/1906.09697v2#page=5), p. 5 of the preprint. One auxiliary photon gives 1/81, or 1/9 with feed-forward.
- [Review of Bell state measurements, arXiv:2509.18756v2](https://arxiv.org/pdf/2509.18756v2#page=11), Table I (p. 11). It lists 1/6, 1/8 and 1/15 without photon counts.

### Exploit submission

Not applicable. The problem has no registered checker.

### Affected submission

None is invalidated. [#7405](https://github.com/OpenRSI-Foundation/physics-commons/issues/7405) reports 2/25 at $d=5$ with three auxiliary photons. Against the corrected record it improves the success probability and also uses one photon fewer. Its review note already mentions the $d-1$ photon ancilla, but the problem statement still needs the correction.

### AI trajectory

`log.md` in the accompanying materials contains a redacted account of the source checks, calculations and duplicate searches.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
