# Sources for PC-2313

## The listing

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-002313/) and the [archived HTML, lines 59–64](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/commons/p/PC-002313/index.html#L59-L64) identify a single yes/no question. The status paragraph explicitly describes the full problem as open. The “Already settled” section lists a special case. The accepted submission's review mentions the earlier refutation under a different problem number.

The [public card data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/data/commons/p/115.json) at key `PC-002313` gives `status = partially_resolved` and `checked = 2026-12-05`. The page calls this the last check. It gives no separate freeze date. Both primary texts and the public application in #68 precede this check.

The [corresponding PC-296 entry, line 64](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/commons/p/PC-000296/index.html#L64) records the counterexample. Refuting one proposed inequality gives partial progress on the broader entropy-cone question while fully answering PC-2313.

## Primary texts and dates

1. Noah Linden and Andreas Winter, *A New Inequality for the von Neumann Entropy*. [PDF, p. 7, Conjecture 6](https://arxiv.org/pdf/quant-ph/0406162v1#page=7), [arXiv record, 22 June 2004](https://arxiv.org/abs/quant-ph/0406162), [Springer, published 19 May 2005](https://link.springer.com/article/10.1007/s00220-005-1361-2). Communications in Mathematical Physics 259, 129–138. The paper puts $I(C:D)-I(C:AB)$ on the left of a nonnegativity inequality. Moving that difference to the opposite side produces the card's sign. Conditional mutual information is symmetric in its first two arguments.
2. Tarik Kaced and Andrei Romashchenko, *Conditional Information Inequalities for Entropic and Almost Entropic Points*. [PDF, Claim 4 and its proof, pp. 10–11](https://arxiv.org/pdf/1207.5742v4#page=11), [arXiv record](https://arxiv.org/abs/1207.5742), [Crossref journal metadata](https://api.crossref.org/works/10.1109/TIT.2013.2274614). First posted 24 July 2012. The precise version checked is v4, dated 16 August 2013, 09:17:51 UTC. The journal record gives November 2013, IEEE Transactions on Information Theory 59(11), 7149–7167, DOI `10.1109/TIT.2013.2274614`. Crossref specifies the issue month only. The DOI creation timestamp records registration. The PDF identifies the accepted work and DOI on p. 1. The proof gives the six atoms used here. The authors phrase Claim 4 in terms of an Ingleton expression. The application to the card is credited below.

## Public prior work

- [Sebastian Krausch, #68](https://github.com/OpenRSI-Foundation/physics-commons/issues/68), opened 2 December 2026 at 20:25:19 UTC, applies the relabeling to Conjecture 6. [Maintainer response, 9 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/68#issuecomment-7550014488) recognizes this as a partial result for PC-296.
- [Denis Titov, #3103](https://github.com/OpenRSI-Foundation/physics-commons/issues/3103), 18 December 2026, explicitly attributes the negative answer to #68 and studies the size of violations. [Acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/3103#issuecomment-7850131050) records the extension on PC-2313. Neither comment changes the open-status paragraph on that card.

## Reproduction and scope

The script starts in the paper's variable order. For the card it assigns $`(A,B,C,D)_{\mathrm{card}}=(C,D,A,B)_{\mathrm{paper}}`$. Every marginal is diagonal. The script computes the coefficients with natural logarithms, then independently evaluates the same entropy differences with base-two logarithms. Changing units multiplies all terms by $1/\ln 2$.

The [challenge template](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the field order and category. The [all-state issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-2313%22%20%22%5BChallenge%5D%22) is reproducible. See `log.md` for the queries and results.
