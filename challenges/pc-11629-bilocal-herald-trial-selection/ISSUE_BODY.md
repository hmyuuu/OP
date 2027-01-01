TITLE: [Challenge] PC-11629: A setting-independent herald can fake the ideal bilocal Bell violation

### Problem

PC-11629

### Challenge type

Statement is ambiguous or differs from its source

### Description

[PC-11629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) requires every trial to count, mentions “heralding that does not depend on the settings” in item (3), and suggests event-ready swapping with a bilocality inequality. Which events define a trial? If a joint relay flag can start the trial on that criterion alone, **independent classical sources can reproduce the entire ideal quantum table on the counted trials**. Counting every source attempt instead gives no violation.

Independence at emission and independence in the tested sample are different requirements. The card asks for physical justification of source independence, but leaves the ensemble unspecified. The distinction is essential even if the herald precedes the choices, every accepted trial yields all outcomes, and the flag is independent of each source separately.

Please clarify item (3) and the suggested first step along these lines.

> Define the attempts before any joint selection at the relay. Include failed heralds and no-clicks in a valid test, or establish the bound for the actual trial-selection procedure. To apply an unchanged independent-source inequality to heralded trials, justify that selection preserves the required network structure and setting independence under the allowed local models. Setting independence of the herald alone is insufficient.

This leaves the experimental question open.

### Evidence and references

Use the four-output test in [arXiv:1112.4502](https://arxiv.org/pdf/1112.4502) (posted 19 December 2011, Phys. Rev. A 85, 032119, 2012), Eqs. (5)–(6), (21)–(23), (30)–(31). For bits $x,z,a,b_0,b_1,c$, define $E_j(x,z)=\mathbb E[(-1)^{a+b_j+c}\mid x,z]$, $I=\sum_{x,z}E_0/4$ and $J=\sum_{x,z}(-1)^{x+z}E_1/4$. Bilocality requires $S=\sqrt{|I|}+\sqrt{|J|}\le1$.

1. The two sources distribute $(t,r)$ and $(u,s)$ respectively, all four bits independent and fair. Alice and Charlie choose fresh independent settings and output $a=r\oplus tx$ and $c=s\oplus uz$.
2. Bob sets $H=1$ exactly when $t=u$. He can announce this one readiness bit before the settings are drawn, with the three final readouts spacelike separated. Success has probability $1/2$ for every setting pair and even conditional on either source alone. Given success the two type bits are identical and fair. With a private fair bit $d$, Bob outputs $(r\oplus s,d)$ for type zero and $(d,r\oplus s)$ for type one.
3. In one branch $a\oplus c=b_0$, in the other $a\oplus c=b_1\oplus x\oplus z$. Each branch is uniform on eight outcomes. Their equal mixture is precisely the two-singlet Bell-measurement distribution in Eq. (30),

$$
P(a,b_0,b_1,c\mid x,z,H=1)=
\frac{1}{16}\left[1+\frac{(-1)^{a+c}}{2}
\left((-1)^{b_0}+(-1)^{x+z+b_1}\right)\right].
$$

Thus $I=J=1/2$ and **$S=\sqrt2$**. Retain failures by assigning Bob two fresh fair bits on each failure, as in Sec. III C 1. Both correlators halve and **$S=1$**. The full model including the failure symbol is bilocal by construction.

Even **99% heralding efficiency** can give a false violation. Keep the matching branch, and also accept mismatched types with probability $49/50$, reporting two independent fair bits there. The success rate is $1/2+(1/2)(49/50)=99/100$. Only matches contribute to the correlators, so on successes $I=J=(1/4)/(99/100)=25/99$ and $S^2=100/99>1$.

The card's own fair-sampling reference, [arXiv:2501.14027](https://arxiv.org/pdf/2501.14027#page=2) (posted 23 January 2025, Phys. Rev. Lett. 135, 160802, 2025), gives a product condition on incoming systems in Proposition 1 and a preservation result in Proposition 2. Here the relay acceptance matrix on $(t,u)$ is the identity of rank two. A product filter has rank at most one. The [card's review, p. 28](https://arxiv.org/pdf/2104.10700#page=28) (v3 posted 5 April 2022, Rep. Prog. Phys. 85, 056001, 2022) describes event-ready ordinary Bell tests as indirect tests. Their local bound permits shared randomness.

### Exploit submission

Not applicable. This concerns the problem statement.

### Affected submission

None.

### AI trajectory

AI-assisted research. A public-source work log is in README.md under “Research record”. No session export is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | challenger

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
