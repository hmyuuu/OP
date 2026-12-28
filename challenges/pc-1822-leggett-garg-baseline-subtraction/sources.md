# PC-1822 evidence register

All access was read-only on 28 December 2026.

## Card

| Item | What was checked |
|---|---|
| [Live page](https://openrsi.foundation/openrsi-physics/commons/p/PC-001822/) | Status shown as "advanced by the community" (`partially_resolved` in the index). No checking program. The page lists arXiv:1304.5133 as the source that poses the problem. |
| [Card JSON](https://openrsi.foundation/openrsi-physics/data/records/PC-001822.json) | Fetched again at 09:29 UTC. The statement contains the three passages quoted by the verifier and no mention of a subtraction. SHA-256 `d51199469bf9c6339fdeeab3e012a88403696748b9f306cd4c622223cd63c448` |
| [Challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) | Headings and confirmation text, at repository commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc` |

## Primary papers

The dates come from Crossref records for the DOIs. Equations were read in the PDFs. The key pages of the first two were also rendered and read as images, because text extraction garbles symbols.

| Paper | Location | Content |
|---|---|---|
| Emary, Lambert, Nori, *Leggett–Garg inequalities*, Rep. Prog. Phys. 77, 016001 (online 23 December 2013). [arXiv:1304.5133v3](https://arxiv.org/pdf/1304.5133), 30 January 2014 | p. 22, Eq. (49) | $I(t)=I_0+(\Delta I/2)Q(t)+\xi(t)$, with $I_0$ called an offset |
| | p. 22, Eqs. (50), (52) | Zero time average of the noise. $C_I(\tau)=\langle[I(t)-I_0][I(t+\tau)-I_0]\rangle_t$ |
| | p. 22, Eqs. (53)–(55) | Vanishing cross terms, the resulting formula and the inequality used on the card |
| | p. 22, Eq. (56) | Quantum correlation function |
| | p. 23, Sec. 4.5 | The open question about noninvasiveness |
| Ruskov, Korotkov, Mizel, *Signatures of Quantum Behavior in Single-Qubit Weak Measurements*, [PRL 96, 200404](https://intra.ece.ucr.edu/~korotkov/papers/PRL-96-200404-2006.pdf) (24 May 2006). Also [arXiv:quant-ph/0505094](https://arxiv.org/pdf/quant-ph/0505094) | p. 2, Eqs. (2)–(5) | Same signal. $K_I(\tau)\equiv\langle[I(t)-I_0][I(t+\tau)-I_0]\rangle$, with a coefficient $\Delta I/2$ on the back-action term. Averages are time averages |
| Palacios-Laloy et al., *Experimental violation of a Bell's inequality in time with weak measurement*, Nature Physics 6, 442–447 (18 April 2010). [arXiv:1005.3435v1](https://arxiv.org/pdf/1005.3435) | PDF p. 5 | Idealized signal $V(t)=(\delta V/2)z(t)+\xi(t)$, which has no offset |
| | PDF p. 7 | Real signal with offset $\bar X$. $K(\tau)=\langle(X(t)-\bar X)(X(t+\tau)-\bar X)\rangle_t/(\delta X/2)^2$ |

The challenge cites the published PRL PDF.

PDF SHA-256

```
67f3514941675c55fa29e6fa7075c7c701407a36e3d3018dd4acf59827e6aa9e  arXiv 1304.5133
1075a80a832f273116740126ef88b41ad7d121d76ba4d5b2ab853ec319672736  PRL 96 200404
4342026bb20fa58bf20eb21a7b4bcf8f2d50648f0a3c3b8ad3c92168097e83cd  arXiv quant-ph/0505094
298287d8693232c7ba318447b52d7b9d018343777c1e2672caed30407af7ccb8  arXiv 1005.3435
```

## Derived here, not quoted from a paper

- The expansion of the raw autocorrelation and the constant-signal example.
- The sufficient condition $`|I_0/\Delta I|>(1+\sqrt{37})/6`$.
- The comparison of 401.5 and 441 at $I_0=10\Delta I$. The factor 10 is an illustration, not a measured device value.

## Duplicate screen

Repository `OpenRSI-Foundation/physics-commons`, open and closed issues, latest issue number seen 11742.

| Search | Result |
|---|---|
| `PC-1822 in:title` | [#3055](https://github.com/OpenRSI-Foundation/physics-commons/issues/3055), an accepted solution, and [#3338](https://github.com/OpenRSI-Foundation/physics-commons/issues/3338), its review. No challenge |
| `PC-1822 label:type:challenge` | 0 |
| `PC-001822` | 0 |
| `Ruskov`, `quant-ph/0505094` | 0 |
| `1304.5133` | #3869 (PC-344) and #6006 (PC-1824), both solutions to other problems |
| `Leggett-Garg` | 13, read by title. The three challenges are #4531 (PC-8629), #7702 (PC-344) and #8083 (PC-1821) |
| Local copy of the challenge label, 1,244 issues | No title or saved body text mentions 1822. Bodies were saved up to 6,000 characters |

The text and comments of #3055, #3338 and #8083 contain no mention of a baseline, an offset, $I_0$ or a subtraction. The proof linked from #3055 does start from a baseline-subtracted record. PC-1822 is not on the exclusion list in the brief or in the `hmyuuu/OP` challenge folder.
