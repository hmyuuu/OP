# Sources

All pages were opened on 2026-12-28.

## Card under challenge

- PC-1552, [live page](https://openrsi.foundation/openrsi-physics/commons/p/PC-001552/), [pinned page, line 65](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/9a3bc17c519f8518e6518f1e68274fba3ff71dac/commons/p/PC-001552/index.html#L65). Status `partially_resolved`. Card literature check 2026-11-30.
- Full text of settled[1] (counting from 0): "Wiersig and Rotter (2026) established exact scattering-matrix single-parameter QFI bounds for passive open non-Hermitian scattering sensors, proving EPs give no fundamental SNR divergence over optimal regular resonances while flagging linearized near-threshold amplifier analyses as problematic." URL `https://arxiv.org/abs/2603.10614`. Locator `Sec. 1`.
- PC-377, [pinned page, line 65](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/9a3bc17c519f8518e6518f1e68274fba3ff71dac/commons/p/PC-000377/index.html#L65). Its item on the same paper: "A 2026 Reports on Progress in Physics study derived finite quantum Fisher information and conditional sensing improvements for coherent passive scattering at fixed mode decay rates (while a passive microwave experiment showed enhanced reflectance response to a global perturbation)."

## Primary paper

J. Wiersig and S. Rotter, "Fundamental limits of non-Hermitian sensing from quantum Fisher information", *Rep. Prog. Phys.* 89, 067501 (2026), [doi:10.1088/1361-6633/ae75a2](https://doi.org/10.1088/1361-6633/ae75a2). Published online 16 June 2026. [arXiv:2603.10614](https://arxiv.org/abs/2603.10614): v1 of 11 March 2026, v2 of 3 June 2026. The published PDF and v2 were both read. v1 was searched for the factors 4 and 64/9 and contains both. All versions predate the card check date.

| Printed page | Place | Content |
|---:|---|---|
| 1 | Abstract | "we demonstrate that EPs can enhance the QFI compared to isolated modes or diabolic points with identical decay rates, and that the QFI can be further increased by moving away from the EP" |
| 2 | Sec. 1 | "[37] asserts that for reciprocal systems, sensors based on EPs do not offer an advantage regarding the quantum-limited signal-to-noise ratio." |
| 2 | Sec. 1 | On near-threshold amplifiers: "this analysis, relies on a linearization that could be problematic near the laser threshold [39]" |
| 8 | Eq. (50) | Enhancement factor of the upper bounds: at most $(2n)^{n-1}$ for an order-$n$ EP |
| 10 | Eqs. (55)–(57) | $4\gamma^2/\lvert V\rvert^4$; $1024/\gamma^2$ at the EP; $256/\gamma^2$ for the isolated mode; "enhanced at the EP by a factor of 4" |
| 14 | Eqs. (67)–(69) | $4096/\gamma^2$ and $576/\gamma^2$; "a factor of 64/9 ≈ 7.1" |
| 15 | Eq. (73) | $64(1+\rho)^2/\gamma^2$; "larger by a factor of 4 if compared to the DP case" |
| 15–16 | Eqs. (76)–(80) | Reduced QFI with uniform loss $\kappa$; "the EP maintains its advantage over the isolated mode up to the critical value" $\kappa_c=(\sqrt2-1)\gamma/2$ |
| 17 | Figs. 5, 6 | Curves with loss; "being at the EP is not necessarily optimal for sensing applications" |
| 18 | Sec. 6 | "we have shown that the QFI is enhanced at an EP when compared to an isolated mode or a DP with equal decay rate" |
| 18 | Sec. 6 | "The QFI is diverging to infinity when a mode with vanishing decay rate is formed." |
| 19 | Sec. 6 | "Other studies report the absence of an enhancement of the QFI at the EP [37, 39, 40, 44, 72]. This discrepancy can be attributed to the omission of at least one of the crucial aspects revealed in this work" |

## Second paper

H. Loughlin and V. Sudhir, "Exceptional-Point Sensors Offer No Fundamental Signal-to-Noise Ratio Enhancement", *Phys. Rev. Lett.* 132, 243601 (2024), [doi:10.1103/PhysRevLett.132.243601](https://doi.org/10.1103/PhysRevLett.132.243601). Read as [arXiv:2401.04825v2](https://arxiv.org/abs/2401.04825v2). Journal data were checked with Crossref. This is Ref. [72] of the primary paper. That the card mixed up the two papers is not claimed; only the similar wording is noted.

## Conventions

- $\hbar=1$. The QFI is the maximum over the input wavefront, per unit incoming photon flux, for one parameter.
- $\gamma$ is the waveguide coupling and $\kappa$ is the uniform internal loss rate. A single ring with coupling $c$ has pole decay rate $(c+\kappa)/2$.
- "Equal decay rate" means equal $\lvert\mathrm{Im}\,\omega\rvert$ of the pole. The comparison ring therefore has coupling $\gamma/2$ for the second-order EP and $\gamma/3$ for the third-order EP.
- With loss, the QFI is the reduced QFI of the transmitted light, as in Eq. (74).
