# [Challenge] PC-90460: A cited finite-energy converse lowers the upper bound from 0.979145 to 0.681967

### Problem

[PC-90460](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90460) asks for the energy-constrained quantum capacity of a bosonic thermal attenuator.

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The last example under “Tightest closed-form finite-energy upper bounds and remaining gaps” in [the accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600) reports an upper endpoint of $0.979145$ at $(\eta,\nu,N_S)=(0.90,2,3)$. The inequality is valid. The claim of tightness fails at this point.

A 2017 published converse already gives $Q\le 0.871047$. The finite-energy theorem cited immediately after the examples gives **$Q\le 0.681967$** with outward rounding. The card mentions this theorem for two-way communication but omits its value from the comparison. Every unassisted code is an allowed two-way protocol that exchanges no classical messages. This inclusion preserves the input budget and error criterion.

Please include the finite-energy converse in the minimum over applicable bounds and update this example. A conservative six-decimal bracket is $0.298457\le Q\le 0.681967$ qubits per use. The lower bound here is the same thermal rate rounded down. The upper endpoint improves by more than $0.297178$ qubits per use. The exact capacity remains open.

### Evidence and references

1. [Sharma et al., 15 June 2018, Theorem 46, Eqs. (11.2)–(11.3)](https://arxiv.org/pdf/1708.07257v3#page=49) reproduce the listed value. With $`g(x)=(x+1)\log_2(x+1)-x\log_2 x`$, $y=\eta N_S+(1-\eta)\nu=29/10$ and $\eta_0=\eta-(1-\eta)\nu=7/10$, the bound is

```math
U_4=g(29/10)-g(87/70)=0.979144783505\ldots.
```

   Equation (6.1) gives the thermal lower bound $g(29/10)-g(3/5)-g(1/2)=0.298457517043\ldots$.

2. [Pirandola, Laurenza, Ottaviani and Banchi, Nature Communications 8, 15043, 26 April 2017, Eqs. (23)–(25)](https://www.nature.com/articles/ncomms15043.pdf#page=7) use the same intensity transmissivity and bath mean $`\bar n=\nu=2<\eta/(1-\eta)=9`$. Allowing two-way assistance and dropping the energy constraint gives

```math
Q(\Phi_{\eta,\nu},3)\le Q_2(\Phi_{\eta,\nu})\le -\log_2[(1-\eta)\eta^\nu]-g(\nu)=\log_2(4000/2187)=0.871046779613\ldots.
```

3. [Pirandola, arXiv:2610.08786v2, 14 October 2026, Table I, Eq. (5) and Theorem 1, Eqs. (10)–(14)](https://arxiv.org/pdf/2610.08786v2#page=3) gives a stronger bound at the **same** energy. This preprint uses vacuum covariance $I_2$, $\tau=\eta$, $v=(1-\eta)\nu=1/5$ and $N=N_S=3$. Its sum of unconditional transmitted means is bounded by $nN$, precisely the card's block budget. The non-entanglement-breaking branch applies since $`v<\tau`$.

   For $\phi(x)=x\log_2 x$, substitute

```math
L=1+N+y=69/10,\qquad t=\frac{L-\sqrt{L^2-4\tau N(N+1)}}2=12/5,
```

```math
u=N-t=3/5,\qquad w=y-t=1/2,\qquad L-t=9/2.
```

   The theorem gives

```math
Q\le Q_2(\Phi_{\eta,\nu},N)\le F=\phi(t)+\phi(L-t)-\phi(N)-\phi(y)-g(u)-g(w).
```

   In particular,

```math
2^{10F}=\frac{3^{75}5^{15}}{2^6\,29^{29}}<2^7,\qquad F=0.681966011869\ldots.
```

   Thus even the exact comparison $`F<0.7`$ suffices. Both improvements were public before [proposal #3600](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600) on 19 December 2026.

### Exploit submission

Not applicable. This concerns the best-known result.

### Affected submission

None. The correction concerns the problem listing.

### AI trajectory

AI-assisted audit. The local materials include `log.md`, `verify_challenge.py` and `verification_output.txt`. A full redacted session export is not included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
