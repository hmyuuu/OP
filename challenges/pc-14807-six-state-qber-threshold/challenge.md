# [Challenge] PC-14807: The cited attack stops one-way key at QBER 0.16243, not 0.1623

### Problem

PC-14807

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The card states "Known bounds are 0.14593 <= e\*\_-> <= 0.1623". It bases the upper bound on "an explicit attack in which Eve measures her purification, after which the classical one-way key rate vanishes".

That attack does not reach 0.1623. Its exact threshold is

```math
Q_M=0.1624345647\ldots,\qquad 4Q_M^3-12Q_M^2+8Q_M-1=0 .
```

At 0.1623 the classical one-way rate left by the attack is still positive. This holds for **every** measurement Eve can make on her separate copies, so a better choice of measurement does not help. The PRL prints 0.1623. The longer paper by the same three authors, also in the card's source list, prints 0.163 for the same attack. The value 0.163 is valid and 0.1623 is not.

The shift is small, about 0.00013 in QBER. It matters because this number is the record to beat. A proof of $e^\ast\le 0.1624$ would be a new result, but the card would score it as weaker than the known bound.

**Suggested correction.** Write $0.14593\le e^\ast\le Q_M\approx 0.162435$, or quote the safe published value 0.163. PC-14806 repeats the number ("vanishes for QBER of at least about 0.1623") and should say about 0.1625.

This challenge does not claim that key can be distilled at 0.1623. A collective attack may give a lower bound on what Eve can stop. The point is that the cited argument does not prove the printed bound.

### Evidence and references

**Eve's states.** Write $Q$ for the QBER. The card's state has Bell weights $1-3Q/2,\ Q/2,\ Q/2,\ Q/2$. Bob's bit is Alice's bit sent through a binary symmetric channel with squared bias $\beta=(1-2Q)^2$. Eve's purification splits into two orthogonal branches.

- Bob has an error (probability $Q$): Eve's two states are orthogonal. She learns Alice's bit.
- Bob has no error (probability $1-Q$): Eve holds one of two pure states with overlap $c=(1-2Q)/(1-Q)$. Her best guess has squared bias $s=1-c^2=Q(2-3Q)/(1-Q)^2$.

Define $F=Q+(1-Q)s$. Direct algebra gives

```math
F-\beta=\frac{4Q^3-12Q^2+8Q-1}{1-Q}.
```

The cubic has one root in $(0,1/2]$, namely $Q_M=1-\frac{2}{\sqrt3}\cos\left(\frac13\arccos\left(-\frac{3\sqrt3}{8}\right)\right)$.

**Above $Q_M$ the attack works.** Let Alice's bit have bias $t$. The second derivative in $t$ of $I(A;Z)-I(A;B)$ is

```math
-\frac{1}{\ln 2}\left[\frac{Q}{1-t^2}+\frac{(1-Q)s}{1-st^2}-\frac{\beta}{1-\beta t^2}\right].
```

The function $y/(1-yt^2)$ is convex and increasing in $y$. By Jensen the bracket is at least $F/(1-Ft^2)-\beta/(1-\beta t^2)$, which is nonnegative when $F\ge\beta$. So $I(U;B|V)\le I(U;Z|V)$ for all preprocessing. The additivity argument in Sec. IV.B of Renner, Gisin and Kraus extends this to blocks. This proves $e^\ast\le Q_M$.

**Below $Q_M$ it fails for every per-copy measurement.** Take $U$ uniform and let Alice flip it with probability $q$. Put $r=1-2q$ and $\phi(y)=1-h\left((1+\sqrt y)/2\right)$, with $h$ the binary entropy. For a measurement outcome $z$ let $a_z$ be the bias of Alice's bit given $z$. Since $\phi$ is convex with $\phi(0)=0$,

```math
I(U;Z)=\sum_z p_z\,\phi(r^2a_z^2)\le \phi(r^2)\sum_z p_z a_z^2\le F\,\phi(r^2).
```

The last step is the quantum Cramér–Rao (Braunstein–Caves) inequality. $F$ is the SLD quantum Fisher information of Eve's state with respect to the bias of Alice's bit, at zero bias. Bob has $I(U;B)=\phi(r^2\beta)$. As $r\to0$ the ratio $\phi(r^2\beta)/\phi(r^2)$ tends to $`\beta>F`$, so $`I(U;B)>I(U;Z)`$ for small $r$.

**Certified values** (rational arithmetic, rounded down):

| QBER | Flip probability $q$ | Eve's measurement | Lower bound on $I(U;B)-I(U;Z)$ |
|---:|---:|---|---:|
| 0.1623 | 2/5 | best guess | 9.23e-6 bits |
| 0.1623 | 9/20 | any per-copy POVM | positive |
| 0.1624 | 19/40 | any per-copy POVM | positive |
| 0.16243 | 49/100 | any per-copy POVM | positive |
| 0.162435 and above | any | best guess | no key |

`verify_challenge.py` checks these with the Python standard library. It also rebuilds the first row from Eve's state vectors. As a control, the same test applied to BB84 gives the known threshold $(1-1/\sqrt2)/2\approx0.1464$.

**Sources opened**

- B. Kraus, N. Gisin, R. Renner, PRL 95, 080501 (15 August 2005), [arXiv:quant-ph/0410215v2](https://arxiv.org/pdf/quant-ph/0410215v2): "the protocol is insecure for all Q ≥ 0.1623". Version 1 (26 October 2004) attributes the number to "individual attacks".
- R. Renner, N. Gisin, B. Kraus, PRA 72, 012332 (25 July 2005), [arXiv:quant-ph/0502064](https://arxiv.org/pdf/quant-ph/0502064): six-state section and Fig. 1 give a zero rate "whenever Q ≥ 0.163" for a von Neumann measurement by Eve.
- T. Moroder, M. Curty, N. Lütkenhaus, PRA 74, 052301 (1 November 2006), [arXiv:quant-ph/0603270](https://arxiv.org/pdf/quant-ph/0603270): quotes the bound as 16.3 percent.
- O. Kern, J. M. Renes, QIC 8, 756 (2008), [arXiv:0712.1494](https://arxiv.org/pdf/0712.1494): source of the lower bound 14.5930 percent, which is not challenged.

### Exploit submission

Not applicable. The problem has no checking program.

### Affected submission

None. No submission for PC-14807 was found.

### AI trajectory

`log.md` in the accompanying materials is a redacted account of the source checks, calculations and duplicate searches.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
