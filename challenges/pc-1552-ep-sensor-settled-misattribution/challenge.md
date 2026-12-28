# [Challenge] PC-1552: settled[1] credits arXiv:2603.10614 with a no-go proof it does not contain and omits its EP enhancement at equal decay rate

### Problem

[PC-1552](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1552) · Quantum-limited precision of exceptional-point sensors with saturating optical gain

### Challenge type

Statement is ambiguous or differs from its source

### Description

The second "Already settled" item ([card line](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/9a3bc17c519f8518e6518f1e68274fba3ff71dac/commons/p/PC-001552/index.html#L65)) says that Wiersig and Rotter (2026) established QFI bounds

> proving EPs give no fundamental SNR divergence over optimal regular resonances

with locator "Sec. 1". The paper contains no such theorem. Its main comparison points the other way, and the card does not mention it.

**What the paper says.** The conclusion (Sec. 6, p. 18) reads: "we have shown that the QFI is enhanced at an EP when compared to an isolated mode or a DP with equal decay rate." Here EP is an exceptional point, DP is a diabolic point and QFI is the quantum Fisher information. The abstract says the same. For lossless passive devices with waveguide coupling $\gamma$, the maximal QFI per incoming photon flux is:

| Device | QFI at the EP | Reference with equal decay rate | Ratio |
|---|---:|---:|---:|
| Two rings, second-order EP, Eqs. (56), (57) | $1024/\gamma^2$ | $256/\gamma^2$ (isolated mode) | $4$ |
| Three rings, third-order EP, Eqs. (67), (69) | $4096/\gamma^2$ | $576/\gamma^2$ (isolated mode) | $64/9$ |
| Ring with a perfect end mirror, Eq. (73), $\rho=1$ | $256/\gamma^2$ | $64/\gamma^2$ (DP, $\rho=0$) | $4$ |

**Where the divergence is.** The QFI at a passive EP with nonzero decay rate is finite. The unbounded QFI is on the regular side. Eq. (55) gives $4\gamma^2/|V|^4$ for the two rings. It grows without limit as the intercavity coupling $|V|$ falls below its EP value $\gamma/4$. Without internal loss, that scan has no "optimal regular resonance" to compare with.

**With internal loss the answer is conditional.** Eqs. (77) and (78) keep the total decay rates equal. For a uniform internal loss rate $\kappa$ their ratio is

```math
\frac{I_{\rm EP}}{I_{\rm isolated}}=\frac{4}{(1+2\kappa/\gamma)^4}.
```

The EP wins for $`\kappa<\kappa_c=(\sqrt2-1)\gamma/2`$. The isolated mode wins above it.

**What is right in the item.** The QFI is finite at a passive EP. An EP also need not be optimal, and the paper says so. Retuning $|V|$ at fixed $\gamma,\kappa$ does at least as well as the EP, Eq. (80). Fig. 5(b) also shows a higher peak for the isolated mode when $\kappa$ is fixed and $\gamma$ is free. From Eqs. (77) and (78) I get peaks of $4/\kappa^2$ and $(729/256)/\kappa^2$. This is one matching rule in one example, in Sec. 5. It is not a general proof, and it is not in Sec. 1.

**The locator points to other authors' views.** Sec. 1 is the literature survey. It says that Ref. [37] "asserts" no advantage in signal-to-noise ratio for reciprocal systems. Sec. 6 then lists Refs. [37, 39, 40, 44, 72] as reporting no enhancement. It attributes the discrepancy to "the omission of at least one of the crucial aspects revealed in this work". Ref. [72] is Loughlin and Sudhir, "Exceptional-Point Sensors Offer No Fundamental Signal-to-Noise Ratio Enhancement". The card therefore credits Wiersig and Rotter with a view close to the one they dispute.

**Why it matters here.** PC-1552 asks whether EP tuning beats regular tuning "at matched resources". The item reads as if the passive case were settled against EPs. The paper shows that the sign depends on what is matched. The sibling card [PC-377](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/9a3bc17c519f8518e6518f1e68274fba3ff71dac/commons/p/PC-000377/index.html#L65) cites the same paper and describes it as "conditional sensing improvements for coherent passive scattering at fixed mode decay rates". The two cards disagree.

**Suggested correction.** Replace the item with:

> Wiersig and Rotter (2026) derived upper bounds on the single-parameter QFI for coherent-light scattering from passive open systems. At equal decay rate and negligible internal loss, an EP enhances the maximal QFI over an isolated mode or diabolic point (4 times for two coupled rings, 64/9 for three). The EP is not generally optimal: linewidth splitting away from it can raise the QFI further, and in the two-ring example the isolated mode wins once the uniform internal loss exceeds (√2−1)γ/2. Gain and saturation are not treated.

Suggested locator: "Abstract; Secs. 3.3, 4.1, 4.2, 5 and 6; Eqs. (50), (55)–(57), (67)–(69), (77)–(80)". The remark on linearization near the laser threshold can stay as a separate sentence with locator "Sec. 1", which reports it from Ref. [39]. The problem statement and its open status do not need to change.

### Evidence and references

- J. Wiersig and S. Rotter, "Fundamental limits of non-Hermitian sensing from quantum Fisher information", *Rep. Prog. Phys.* **89**, 067501, published online 16 June 2026, [doi:10.1088/1361-6633/ae75a2](https://doi.org/10.1088/1361-6633/ae75a2), [arXiv:2603.10614v2](https://arxiv.org/abs/2603.10614v2). Page numbers are from the published version. Equation numbers agree in both versions.
  - Abstract, p. 1. Survey, Sec. 1, p. 2. Enhancement bound, Eq. (50), p. 8.
  - Two rings, Eqs. (55)–(57), p. 10. Three rings, Eqs. (67)–(69), p. 14. Mirror, Eq. (73), p. 15.
  - Internal loss, Eqs. (76)–(80), pp. 15–16, and Fig. 5, p. 17. Conclusion, pp. 18–19.
- H. Loughlin and V. Sudhir, "Exceptional-Point Sensors Offer No Fundamental Signal-to-Noise Ratio Enhancement", *Phys. Rev. Lett.* **132**, 243601 (2024), [doi:10.1103/PhysRevLett.132.243601](https://doi.org/10.1103/PhysRevLett.132.243601), [arXiv:2401.04825](https://arxiv.org/abs/2401.04825).

`verify_challenge.py` rebuilds the scattering matrices and checks every ratio above with exact fractions. It confirms that each EP is a full Jordan block and that the decay rates are equal. It rejects seven wrong inputs, including the reading "an EP never beats a regular mode" and the opposite slogan "an EP always wins".

### Exploit submission

Not applicable. This concerns a literature entry on the card.

### Affected submission

None identified. The accepted results [#361](https://github.com/OpenRSI-Foundation/physics-commons/issues/361) and [#4837](https://github.com/OpenRSI-Foundation/physics-commons/issues/4837) treat specific saturating-gain models and cite this paper only for background or comparison.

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
