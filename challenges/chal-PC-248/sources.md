# Sources for the PC-248 record correction

## The entry being challenged

The [live PC-248 page](https://openrsi.foundation/openrsi-physics/commons/p/PC-000248/) specifies one qubit, no assistance and total Pauli error $p$. The [pinned catalogue data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/3649e15a752168632587bd2d7933631f7cda1d39/data/commons/p/12.json) have key `PC-000248` and `checked` date 2026-12-19. The last `settled` entry reports Mao and Fang's Haar threshold. The `still_open` field starts new exact-capacity work at that same endpoint. The card shows a last-check date and gives no separate freeze date for this literature claim. Both omitted results were public by 16 December.

[PC-90489 in the same catalogue snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/3649e15a752168632587bd2d7933631f7cda1d39/data/commons/p/4524.json) already uses Bhalerao et al. for general qubit Pauli channels. Its key is `PC-090489`. Setting all three nonidentity weights to $p/3$ gives precisely PC-248. That entry was checked on 20 December, so the timing evidence comes from the papers themselves.

## Primary documents

### Hongyu Mao and Kun Fang

[Quantum capacity of all low-noise channels: exact solution and high orders, v2 PDF](https://arxiv.org/pdf/2612.20522v2) · [arXiv history](https://arxiv.org/abs/2612.20522v2). Version 2 was submitted on 16 December 2026 at 14:39:17 UTC.

- Pages 2–3, §1.2, Eqs. (6), (9) and (10). At $d=2$, the three Weyl errors are Pauli conjugations up to phases. Each has probability $p/3$. Corollary 1.3 gives the hashing formula through $p_H(2)$.
- [Page 25](https://arxiv.org/pdf/2612.20522v2#page=25), Eqs. (101)–(102), and [page 27](https://arxiv.org/pdf/2612.20522v2#page=27), Eq. (113) and Table 1. With $\nu=4p/3$, $\gamma=3/4$, $\theta=1/2$, $r=1+3\nu/2$, the root equation is

```math
\left(2\sqrt{(1-p)p/3}+2p/3\right)
\left(3+\nu r-\gamma+\sqrt{(\gamma+\nu r)^2+16\nu\theta}\right)
=(1-\nu)^2.
```

The left side increases and the right side decreases over the interval being tested. Exact square-root enclosures give opposite signs for their difference at the two consecutive eight-place decimals in the verifier.

- [Page 28, Remark 6.2](https://arxiv.org/pdf/2612.20522v2#page=28) mentions an extension of Eq. (8) below $0.05468356$ and omits details. The proposed change does not depend on this assertion.
- [Version 1 PDF](https://arxiv.org/pdf/2612.20522v1#page=2) was submitted 13 December 2026 at 08:07:45 UTC. Its Theorem 1.1, Eq. (4), gives a different qubit endpoint, $0.05290318\ldots$. Correia's historical comparison uses v1. PC-248 and the audit's baseline use v2.

### Sujeet Bhalerao and coauthors

[Single-letter quantum capacity of low-noise channels, v1 PDF](https://arxiv.org/pdf/2612.22841v1#page=4) · [arXiv history](https://arxiv.org/abs/2612.22841v1). Version 1 was submitted 14 December 2026 at 18:16:15 UTC. The [December quant-ph listing](https://arxiv.org/list/quant-ph/2026-12?show=500&skip=500) includes entry 893. Correia's published PDF also cites this version on page 11 and describes its $0.0444$ endpoint on page 2.

- Page 4, Theorem 1, Eqs. (7)–(8). The probability convention is identical to PC-248. Optimized coherent information per use is exactly $`1-h_2(p)-p\log_2 3`$ for every positive block length when $0\le p\le111/2500$. The corresponding replacement probability is $37/625$.
- [Pages 14–15, Lemma 9 and Theorem 1 proof](https://arxiv.org/pdf/2612.22841v1#page=14). The verifier checks Eq. (63), both curvature bounds in Eq. (67) and the endpoint comparison in Eq. (68). The positive margins and concavity give the scalar comparison on the full unit interval. Eq. (69) connects it to the proof's upper bound.
- [Appendix A, Eqs. (A1)–(A2)](https://arxiv.org/pdf/2612.22841v1#page=36) gives a second way to check the symmetric specialization from a general Pauli channel.

### Tomás Correia

[Weak additivity of coherent information for depolarizing channels in dimensions 2, 3, and 4, edition 2.0 PDF](https://zenodo.org/api/records/25260795/files/depolarizing-coherent-info-additivity.pdf/content) · [Zenodo publication metadata](https://zenodo.org/api/records/25260795). DOI `10.5281/zenodo.25260795`. The manuscript is dated 15 December 2026. Zenodo gives publication on 16 December 2026 and creation at 00:05:24 UTC. The deposit is marked CC BY 4.0 and identifies the work as an AI-assisted preprint pending independent specialist review.

- Page 1, Theorem 1, and §3.1. Correia's $q$ is PC-248's $p$. Correia's $p$ is the replacement probability, denoted $\lambda$ here. In dimension two, $q=3\lambda/4$. The theorem covers all inputs across every number of independent uses and gives the unassisted capacity through $q_2=22968867/422968867$.
- Pages 4–6, §§4.1–4.3, and Appendix A, pages 12–14. The verifier includes the 11 sets of 67 numerical coefficients from the appendix. It constructs the two endpoint arrays from Eq. (4.1), applies the prescribed transformations and tests the matrices of Eqs. (4.2)–(4.3). For each value of $x$, there are 12 adjacent pairs, two signs and four labels. The extra point on page 6 uses $x=864691/6250000$ and gives $3x^2/(1+3x^2)=0.05430433452038\ldots$. The draft uses the explicit Theorem 1 endpoint as a conservative inclusion.
- Section 3 and Proposition 1 supply the analytic steps connecting the finite test to all block lengths. The replay checks the 16-by-16 blocks directly. It makes no claim of independently verifying the full proofs.

## Duplicate and form checks

[Issue #2250](https://github.com/OpenRSI-Foundation/physics-commons/issues/2250) proposed adding Mao and Fang and a separate positivity claim. The [18 December decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/2250#issuecomment-7835635544) accepted the former. The [20 December follow-up](https://github.com/OpenRSI-Foundation/physics-commons/issues/2250#issuecomment-7879644030) reported the update live. The omission here is visible after that update.

[Issue #1946](https://github.com/OpenRSI-Foundation/physics-commons/issues/1946) concerns checker input format. [Issue #2972](https://github.com/OpenRSI-Foundation/physics-commons/issues/2972) addresses positivity bounds on PC-6558. [Review #6260](https://github.com/OpenRSI-Foundation/physics-commons/issues/6260) discusses the Mao–Fang abstract and threshold evidence. None requests the two additions documented here.

The draft follows the [pinned challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml). The scientific evidence consists of public statements and numerical certificates.
