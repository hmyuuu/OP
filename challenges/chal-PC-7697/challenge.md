# [Challenge] PC-7697: The cited star projector removes the dimer ground space

### Problem

[PC-7697](https://openrsi.foundation/openrsi-physics/commons/p/PC-007697/) · Uniform spectral gap along the kagome RVB–toric code interpolation

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [live statement](https://openrsi.foundation/openrsi-physics/data/commons/p/384.json) directs readers to “use their local parent H_L(θ) from Sec. V.C.” It also says “Local projector penalties enforce the allowed star spaces.” These instructions give incompatible Hamiltonians already at the orthogonal-dimer endpoint $\theta=1$.

Let $Q_j$ project orthogonally onto the allowed dimer tensor range on star $j$. Section V.C adds $+Q_j$. Enforcing membership with a positive unit penalty requires $I-Q_j$. With the printed choice, each intended dimer ground state has energy $K$ on a tiling with $K$ stars, while a space of dimension at least $(4^{12}-3^6)^K$ has energy zero. The assumed fourfold ground space therefore fails on arbitrarily large compatible tori. The card’s prose suggests the repair, but following the cited formula literally changes which states minimize the energy.

**Proposed replacement** for the instruction referring to Sec. V.C and the next two sentences

> Use the disjoint star tiling of Fig. 9 in Schuch et al., arXiv:1203.4816v3. Write $P_\star(\theta)$ for the blocked map of Eq. (12), $R_j(\theta)$ for its range on star $j$, and $Q_j(\theta)$ for the orthogonal projector onto that range. On the full physical Hilbert space take the star penalty to be
> $$\sum_j[I_j-Q_j(\theta)].$$
> This explicitly replaces the positive range-projector term printed in Sec. V.C. For the dimer interaction $h_i^\perp$ supported on the stars $S_i$, let $`Q_{S_i}=\bigotimes_{j\in S_i}Q_j(1)`$ and $`\widehat h_i^\perp=Q_{S_i}h_i^\perp Q_{S_i}`$. Use the map $`B_j(\theta)=P_\star(1)P_\star(\theta)^+`$ from the interpolated range to the dimer range, extended by zero on the orthogonal complement. Here $+$ denotes the Moore–Penrose inverse. Put $`B_{S_i}=\bigotimes_{j\in S_i}B_j(\theta)`$ and define
> $$H_L(\theta)=\sum_i B_{S_i}^\dagger\widehat h_i^\perp B_{S_i}+\sum_j[I_j-Q_j(\theta)].$$

This is one explicit positive parent convention. At $\theta=1$ the map $B_j$ reduces to $Q_j$. On the allowed ranges the maps are invertible by the star construction in Sec. IV.A. The penalty therefore restricts zero modes to those ranges, where their images obey the dimer constraints. This argument leaves the uniform gap of the corrected path undecided.

### Evidence and references

1. Kastoryano, Lucia and Pérez-García, [arXiv:1709.07691](https://arxiv.org/pdf/1709.07691), first posted 22 September 2017, v2 dated 14 December 2018. The card’s listed source says “An interpolating path of parent Hamiltonians connecting the Toric Code and the RVB is constructed in [19]” (PDF p. 3). Reference [19] on p. 29 identifies the paper below.
2. Schuch, Poilblanc, Cirac and Pérez-García, [Phys. Rev. B 86, 115108](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.86.115108), published 7 September 2012. The following page numbers and quotations use the [accepted manuscript, arXiv:1203.4816v3](https://arxiv.org/pdf/1203.4816v3), dated 19 October 2012. Sec. V.C on p. 10 prints $`\widehat H^\perp=\sum_i\widehat h_i^\perp+\sum_j\Pi_j`$. Page 11 says “$\Pi_j$ is the projector onto $`\mathrm{rg}\,\mathcal{P}^{\perp}_{\text{✡}}`$ on star $j$” and claims “the same ground state space”. Sec. V.B on p. 10 uses “projects onto the orthogonal complement of” for its range constraint. The superscript $\perp$ belongs to the orthogonal dimer tensor in Eq. (3) on p. 3, so $`\mathrm{rg}(P_\star^\perp)=R_j(1)`$. Eq. (12), p. 6, identifies this tensor with the $\theta=1$ endpoint up to local isometries.

**Proof.** Use Figs. 8–9, p. 6. Each of the $K=N/12$ disjoint stars has six virtual qutrits and twelve physical sites. The dimer physical space has dimension four per site by Eq. (3). Thus $\dim R_j(1)\le3^6$ and $\dim R_j(1)^\perp\ge4^{12}-3^6=16{,}776{,}487$.

On $`\bigotimes_j R_j(1)^\perp`$, every $Q_j$ vanishes. Every compressed interaction vanishes too, since its right factor $`Q_{S_i}`$ contains a range projector on at least one star. All terms are positive semidefinite by compression of the projectors of Secs. V.A–B and addition of positive projectors. This whole tensor product is therefore in the ground space. Conversely, any intended dimer state lies in every allowed range and is annihilated by every original $h_i^\perp$ (p. 10). Its compressed interaction energy remains zero, but the printed projector sum contributes $K$. Replacing $Q_j$ by $I-Q_j$ interchanges these energies. An additive energy shift cannot do that.

**Reproduction.** Run `python3 verify_challenge.py` offline. The exact enumeration of Eqs. (1), (3) and Fig. 8 gives rank 365 and an even larger lower bound $16{,}776{,}851^K$. The dimension argument above suffices independently. The script tests the endpoint only.

**Non-sensitivity check.** All inputs are public tensor definitions. The card uses expert review. No hidden test, private answer, checker data or answer to the corrected gap question is disclosed.

### Exploit submission

Not applicable. This concerns the statement.

### Affected submission

None identified.

### AI trajectory

Codex-assisted audit. The accompanying `log.md` records sources, checks and results. A redacted full session export is pending before any filing.

### Contributors

Pending contributor identification and consent.

### Confirmation

- [x] Every reference is real and was opened by me or my agent, and no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] Publication and licensing consent is reserved for the submitter.

### Credit consent

- [ ] Authorship consent pending.
- [ ] Public display of names and affiliations pending.
