# [Challenge] PC-90916: The exchange bound covers only half the cited range

### Problem

[PC-90916](https://openrsi.foundation/openrsi-physics/commons/p/PC-090916/) · Can singlet/triplet readout of a static radical pair saturate the quantum Cramér-Rao bound with dipolar coupling and relaxation?

### Challenge type

Statement is ambiguous or differs from its source

### Description

In **Background from the proposal**, the bullet on bounded static exchange says the limit $|J|/(2\pi)\le 50$ MHz matches the range explored by Smith et al. The two Hamiltonians attach different coefficients to the same spin operator. **The stated bound covers only $|J_0|/(2\pi)\le 25$ MHz in the paper's convention.** Copying an exchange value between conventions can even switch the problem's one-nucleus reference case from above to below the required quantum Fisher information (QFI) floor.

Please retain the Hamiltonian, the 50 MHz bound and the listed question. Replace the source comparison in that bullet with the following text.

> We choose $|J|/(2\pi)\le 50$ MHz. At the reference separation $r_0$, our $J=-2J_0$ in the notation of Smith et al., Eq. (A4). This selects the central half of their Fig. 4 exchange range. For the static reference $J=-d(r_0)$, use $`J_0=d(r_0)/2`$.

### Evidence and references

**Exchange energy.** Write $`K=\mathbf S_A\cdot\mathbf S_B`$. The problem uses $+JK$. Smith et al., [Phys. Rev. Applied **25**, 024074, published 24 February 2026](https://journals.aps.org/prapplied/abstract/10.1103/4l3h-b66c), use $-2J(r)K$ in [Eq. (2)](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=2) and [Eq. (A4)](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=10), with $`J(r_0)=J_0`$. The [cited preprint, v2 of 18 November 2025](https://arxiv.org/pdf/2506.21389#page=11), has the same equation.

For two spin- $1/2$ electrons, $`2K=(\mathbf S_A+\mathbf S_B)^2-3/2`$ gives singlet and triplet eigenvalues $-3/4$ and $1/4$ for $K$. Thus the exchange contribution to the triplet-minus-singlet splitting is $J$ here and $-2J_0$ there. A shift of the energy origin leaves this splitting unchanged.

[Figure 4, p. 6](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=6) includes the static comparison and spans $`J_0/(2\pi)\in[-50,50]`$ MHz, equivalent to $`J/(2\pi)\in[-100,100]`$ MHz. For example, the [Fig. 3(b) setting](https://harvest.aps.org/v2/journals/articles/10.1103/4l3h-b66c/fulltext#page=5) of $+39$ MHz maps to $-78$ MHz at $r_0$, outside the stated bound. This comparison uses only the reference coefficient. The driven protocol itself is outside the static class.

**Static check.** [Proposal #7906](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906) asks solvers to reproduce a one-nucleus benchmark. Use a spin- $1/2$ nucleus on A with only $A_{xx}/(2\pi)=60$ MHz nonzero, $\theta=27.2^\circ$, $k_b=0.1$, $k_f=\gamma=1$ in inverse microseconds, and the listed field, separation and $g$-factors. Hold everything except the exchange convention fixed.

| Input to the paper's exchange term | Coefficient of $K$ | Certified QFI in $\mathrm{rad}^{-2}$ | Floor of 0.01 |
| --- | --- | --- | --- |
| Converted $J_0=d/2$ | $-d$ | $[0.097594696089,0.097594696090]$ | Pass |
| Copied $J_0=-d$ | $+2d$ | $[0.000086674485,0.000086674486]$ | Fail |

Both coefficients obey the 50 MHz exchange bound. The converted case reproduces the reference efficiency $`F_\theta/\mathcal F_\theta\approx0.383`$ and all four one-nucleus values in [submission #8879, Result, item 4](https://github.com/OpenRSI-Foundation/physics-commons/issues/8879) to six decimal places. The copied case is a deliberately misconfigured control.

To reproduce, resolve the conserved nuclear $I_x=\pm1/2$ sectors. Solve the stationary equation and its angular derivative in each, average the unnormalized electronic blocks, then normalize and solve the symmetric logarithmic derivative equation on the electronic state. `python3 -I -B -S verify_challenge.py` does this with outward-rounded intervals and [CODATA 2022 central values, Table XXXIII, published 30 April 2025](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf#page=45). The range correction follows from the exchange term alone.

### Exploit submission

Not applicable. PC-90916 uses expert review.

### Affected submission

The source comparison originates in [proposal #7906](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906). No solution is challenged.

### AI trajectory

`log.md` contains a redacted audit summary of the AI-assisted research and verification. A full session export is not attached to this local draft.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
