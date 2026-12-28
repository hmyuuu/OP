# Evidence for PC-1422

## The card

- Page: [PC-001422](https://openrsi.foundation/openrsi-physics/commons/p/PC-001422/). Record: [`data/commons/p/71.json`](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/abc2bf098d19a71e27f444763f7278353dff6c98/data/commons/p/71.json) at commit `abc2bf098d19a71e27f444763f7278353dff6c98`, 28 December 2026.
- The page, the pinned record and the bulk catalogue carry the same statement. SHA-256 of the UTF-8 statement: `94b0c7b874d6cfceb3605d3bcb509a0be73e5f0645d63af4474eb85ecaeb9d09`.
- Status `partially_resolved`, verification `lean`, literature check 2026-11-30.
- `still_open` asks for a receiver that "beats ideal direct imaging in separation MSE per incident photon". It names no estimator, interval rule or worst case.

## The registered Lean target

The task package is gated, and it was not opened. The formal target is public in the accepted solution [#3883](https://github.com/OpenRSI-Foundation/physics-commons/issues/3883), file [`Solution.lean`](https://github.com/bochencs/pc1422-finite-photon-bspade-advantage-lean/blob/bb3209edbc0a5546375f6fd058e5ee8ca7211483/submission/Solution.lean), which the official checker accepted.

| Item | Lines | Content |
|---|---|---|
| `separationInterval` | 35 | [1/50, 2/25] in units of σ |
| `quantumBenchmark` | 84 | 4 / incident photons |
| `finitePhotonBSPADEAdvantage` | 1251–1258 | Sorter MSE ≤ 10 benchmarks for all separations. Every measurable direct-imaging estimator exceeds 25 benchmarks at some separation. |
| `uniform_risk` | 713 | Sorter MSE ≤ 0.00001425 |
| `sharp_lower` | 1221 | Direct-imaging worst case > 0.000678 |

The source was read. The Lean proof was not rebuilt here. The report uses only the bound 0.00001425, to show that the proposed tests keep the accepted result.

## Papers opened

Page numbers refer to the linked arXiv PDFs. Journal dates come from Crossref.

1. M. Tsang, *Conservative classical and quantum resolution limits for incoherent imaging*, J. Mod. Opt. **65**(11), 1385–1391. Online 18 September 2017, print 25 June 2018. [DOI](https://doi.org/10.1080/09500340.2017.1377306), [arXiv:1605.03799](https://arxiv.org/abs/1605.03799). Page 2 gives the constant-estimator example and adopts the worst-case error. Appendix B, Eqs. (B1)–(B4), gives the Bayesian Cramér–Rao bound. Appendix C extends it to any quantum measurement.
2. M. Tsang, R. Nair and X.-M. Lu, *Quantum Theory of Superresolution for Two Incoherent Optical Point Sources*, Phys. Rev. X **6**, 031033, 29 August 2016. [DOI](https://doi.org/10.1103/PhysRevX.6.031033), [arXiv:1511.00552v3](https://arxiv.org/abs/1511.00552). Eqs. (3.2) and (3.5) state the bounds "for any unbiased estimator". Eq. (3.11) gives N/(4σ²). Appendix E, page 13, reports errors below the bounds and points to the Bayesian version for "any biased or unbiased estimator".
3. S. Pirandola et al., *Advances in photonic quantum sensing*, Nature Photonics **12**, 724–733, 28 November 2018. [DOI](https://doi.org/10.1038/s41566-018-0301-6), [arXiv:1811.01969](https://arxiv.org/abs/1811.01969). Page 10 says that the centroid is generally unknown and that alignment is an important step.
4. I. Ozer, M. R. Grace, P.-A. Blanche and S. Guha, *Adaptive Super-Resolution Imaging Without Prior Knowledge Using a Programmable Spatial-Mode Sorter*, [arXiv:2409.04323v2](https://arxiv.org/abs/2409.04323), 12 December 2024. Page 13 has the quoted sentence on MSE and the attribution to bias.

All four predate the card's literature check. The third source cited by the card, [arXiv:2601.14876](https://arxiv.org/abs/2601.14876), was downloaded but is not used as evidence.

## Conventions and derivations

- **Model.** One-dimensional Gaussian intensity of standard deviation σ = 1, independent photons, equal brightness. This matches the Lean definitions. An unknown centroid can only reduce the information available, so the direct-imaging bound stays valid.
- **Direct imaging.** Write a = s/2. Then E[x tanh(ax)] = a and E[x⁴] = 3 + 6a² + a⁴. These give the upper bound on F(s) in the draft. Simpson quadrature at five separations agrees and lies 0.05% to 5% below the bound.
- **Local unbiasedness.** The Cramér–Rao limit 1/(NF) needs a response slope of one. A constant has slope zero, so the limit does not apply to it. That is the loophole.
- **Prior term.** For q(s) = (2/w)cos²(πu/w) with u measured from the midpoint, ∫q′²/q = 4∫((√q)′)² = 4π²/w².
- **No-signal floor.** If the outcome law does not depend on s, the worst of the two endpoint errors is at least w²/4. This follows from (a² + b²)/2 ≥ w²/4 when |a| + |b| ≥ w. Hence worst error / B_Q ≥ Nw²/16 + π² > π², and worst error / B_D > π².
- **Rounding.** B_D uses the analytic upper bound on F and π² < 9.8697. The printed B_D and B_Q are therefore lower bounds, and passing them is conservative.

## Duplicate check, 28 December 2026

A local index of issue titles was built from the GitHub API, with 1153 titles containing `[Challenge]`. Searches of titles and bodies covered open and closed issues.

| Search in OpenRSI-Foundation/physics-commons | Result |
|---|---|
| Challenge titles naming PC-1422 or PC-001422 | 0 |
| "PC-1422" anywhere | #402, #3883 and #9920. No challenge. |
| #1270, listed on the card as an accepted result | The issue no longer resolves on GitHub. The card summary describes a worst-case comparison with minimax direct imaging. |
| "superefficiency", "blocked receiver" | 0 |
| "constant estimate" with imaging, "mode sorter" with challenge | #6267 on PC-2923 is the only relevant hit |

[#6267](https://github.com/OpenRSI-Foundation/physics-commons/issues/6267) (closed, upheld) concerns PC-2923 only. The PC-1422 statement at the pinned commit still has the original wording. PC-1422 is absent from the exclusion list in the brief.
