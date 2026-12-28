# Sources for PC-14807

## The card

- Page: <https://openrsi.foundation/openrsi-physics/commons/p/PC-014807/>, read on 2026-12-28. Status open, expert verification, no checker, literature check dated 2026-12-14.
- Catalog: `data/commons_founding.json`, generated 2026-12-24T09:56:37Z. SHA-256 of the UTF-8 statement: `e3711cfc3ee202dc8d4432942d457b04c278706075e9d716a2237e79583ecfa4`.
- Challenged text: "Known bounds are 0.14593 <= e\*\_-> <= 0.1623." and "The upper bound comes from an explicit attack in which Eve measures her purification, after which the classical one-way key rate vanishes (Kraus, Gisin and Renner 2005)."
- [PC-14806](https://openrsi.foundation/openrsi-physics/commons/p/PC-014806/) repeats the number: "its one-way key vanishes for QBER of at least about 0.1623". A search of the founding statements found 0.1623 in these two cards only.

## Papers opened

All passages were read in the arXiv PDFs. Journal data and dates come from Crossref, except for item 4.

1. B. Kraus, N. Gisin, R. Renner, Phys. Rev. Lett. **95**, 080501, 15 August 2005, [doi](https://doi.org/10.1103/PhysRevLett.95.080501), [arXiv:quant-ph/0410215](https://arxiv.org/abs/quant-ph/0410215).
   - v2 (6 February 2005): "On the other hand, the protocol is insecure for all Q ≥ 0.1623."
   - v1 (26 October 2004): "For the upper bound, achievable by individual attacks, we obtain R ≤ 0 for all q ≥ 0.1623."
   - Neither version gives the calculation.
2. R. Renner, N. Gisin, B. Kraus, Phys. Rev. A **72**, 012332, 25 July 2005, [doi](https://doi.org/10.1103/PhysRevA.72.012332), [arXiv:quant-ph/0502064](https://arxiv.org/abs/quant-ph/0502064).
   - The six-state section says "we get r(X, Y, Z) = 0 whenever Q ≥ 0.163". Fig. 1 shows 16.3 percent.
   - Sec. IV.B proves that the upper-bound quantity is additive over copies.
   - The PDF prints projectors along θ(0,0) ± θ(1,1). With the paper's own definition of these states, those directions are ν1 and ν2. They carry no information on Alice's bit when Bob has no error. The stated value 0.163 needs the rotated pair (ν1 ± ν2)/√2, so this looks like a misprint. The challenge uses the rotated pair and also bounds every other per-copy measurement.
3. T. Moroder, M. Curty, N. Lütkenhaus, Phys. Rev. A **74**, 052301, 1 November 2006, [doi](https://doi.org/10.1103/PhysRevA.74.052301), [arXiv:quant-ph/0603270](https://arxiv.org/abs/quant-ph/0603270). Quotes the newer six-state bound as 16.3 percent. Its own symmetric-extension bound is 1/6.
4. O. Kern, J. M. Renes, Quantum Inf. Comput. **8**, 756–772 (2008), [arXiv:0712.1494](https://arxiv.org/abs/0712.1494). Gives 14.5930 percent at block size 300. The 14.6447 percent it mentions is the BB84 upper bound.

The proof also uses the Braunstein–Caves inequality (classical Fisher information is at most the SLD quantum Fisher information). That paper was not opened. The inequality follows in two lines here: with L the SLD of the averaged state σ, Cauchy–Schwarz gives (Tr EΔ)² ≤ Tr(Eσ) Tr(E LσL), and summing over effects gives Tr σL² = F.

## Search for a better published bound

Two web searches on 2026-12-28 covered six-state one-way upper bounds and later work on one-way distillable key. They returned items 1–3 and no paper with a different one-way value for this protocol. This was a limited search.

## Duplicate checks

GitHub issues in `OpenRSI-Foundation/physics-commons`, open and closed, on 2026-12-28:

| Query | Relevant result |
|---|---|
| `"PC-14807"`, `"PC-014807"`, `"14807"` | none |
| `"PC-14806"` | none |
| `"0.1623"`, `"0.16243"`, `"0.14593"` | no related issue |
| `quant-ph/0410215`, `Kraus Gisin Renner` | #3032, a proposal on the depolarizing channel's private capacity |
| `Kern Renes` | #3032 and the PC-250 solutions #228, #231, #909 on BB84 |
| `six-state`, `six-state QKD`, `QBER`, `one-way secret key` | no challenge or solution on this bound |

The text of #3032, #231 and #10720 was searched for the six-state upper bound. None discusses it. PC-14807 is not on the brief's exclusion list.
