# PC-90460 evidence and dates

## Record under review

- The [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) identifies [PC-90460](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90460) by `no = 90460` and `id = PC-090460`. In the snapshot marked `2026-12-24T09:56:37Z`, inspect `best_known`, last bullet, final example. It gives $0.298458\le Q\le 0.979145$ at $(0.90,2,3)$ and then cites arXiv:2610.08786v2 for the two-way capacity.
- [Proposal #3600](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600) was opened on 19 December 2026 at 11:29:51 UTC and [accepted later that day](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600#issuecomment-7876374693). Its “Best known result” section contains the same heading, example and reference. The [public index](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/problems/index.csv) identifies the problem as open with no checker.
- The [catalogue guide](https://openrsi.foundation/openrsi-physics/join.txt) defines `checked` as the literature search date. Here it is 19 December 2026. Neither the record nor the proposal specifies a separate freeze date. Both stronger bounds predate the proposal and its literature check. The finite-energy paper was explicitly cited in the proposal itself.

## Primary sources

### Published upper bound independent of the energy budget

S. Pirandola, R. Laurenza, C. Ottaviani and L. Banchi, *Fundamental limits of repeaterless quantum communications*, Nature Communications **8**, 15043. Published **26 April 2017**. The [journal PDF](https://www.nature.com/articles/ncomms15043.pdf#page=7) gives the date on page 1 and the thermal-loss result on page 7, Eqs. (23)–(25). See also the [author PDF, page 8](https://arxiv.org/pdf/1510.08863v8#page=8).

The beam splitter acts on amplitudes with coefficients $\sqrt{\eta}$ and $\sqrt{1-\eta}$. The bath mean is $\bar n=\nu$, and $h$ in Eq. (24) equals $g$ in the card. Equation (25) bounds the two-way quantum capacity using Eq. (23). With $`\nu=2<9`$, the formula yields $\log_2(4000/2187)$. Dropping the photon budget and allowing free classical communication enlarge the permitted protocol set.

### Source of the listed endpoints

K. Sharma, M. M. Wilde, S. Adhikari and M. Takeoka, *Bounding the energy-constrained quantum and private capacities of phase-insensitive bosonic Gaussian channels*, New Journal of Physics **20**, 063025. The [journal PDF](https://iopscience.iop.org/article/10.1088/1367-2630/aac11a/pdf#page=2) gives **15 June 2018** as the publication date. [arXiv v3](https://arxiv.org/abs/1708.07257) was also posted that day.

- [Equation (6.1), page 33](https://arxiv.org/pdf/1708.07257v3#page=33) gives the single-mode thermal coherent information with $N_B=\nu=2$ and $N_S=3$. Its two subtracted entropy arguments are $3/5$ and $1/2$.
- [Theorem 46, page 49, Eqs. (11.2)–(11.3)](https://arxiv.org/pdf/1708.07257v3#page=49) applies since $\eta=9/10\ge 1/2$ and $`\eta>(1-\eta)N_B=1/5`$. Its arguments $29/10$ and $87/70$ reproduce the upper endpoint to six decimals.

### Stronger converse at the specified energy

S. Pirandola, *Energy-constrained two-way capacity bounds for noisy Gaussian channels*. The [arXiv version history](https://arxiv.org/abs/2610.08786v2) lists v1 on **6 October 2026** and v2 on **14 October 2026** at 13:53:36 UTC. This is a preprint. The challenge uses the same version as the card.

- [PDF pages 1–2, Table I and Eqs. (1)–(2)](https://arxiv.org/pdf/2610.08786v2#page=2) set the vacuum covariance to $I_2$. The thermal channel has $\tau=\eta$, $v=(1-\eta)\nu$. Thus $2v+1-\tau=(1-\eta)(2\nu+1)$. The added mean $v=1/5$ differs from the bath mean $\nu=2$.
- [Page 2, Eqs. (5)–(7)](https://arxiv.org/pdf/2610.08786v2#page=2) allow a total of $nN$ mean transmitted photons and vanishing entanglement infidelity. An arbitrary entangled block can be prepared in local memory and sent mode by mode with no feedback. This realizes the parallel code with the same unconditional marginals, joint output and total energy.
- [Page 3, Theorem 1, Eqs. (10)–(14)](https://arxiv.org/pdf/2610.08786v2#page=3) give the base-two formula for $F_{\tau,v}(N)$ and the thermal-loss specialization. Equation (15) also states the energy-independent limit. The finite-energy calculation uses $N=3$ directly.

## Review history

[Solution #4537](https://github.com/OpenRSI-Foundation/physics-commons/issues/4537) addresses small-noise non-Gaussian advantages and curvature. [Proposal #5031](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031) concerns a different channel. Neither corrects the benchmark. See `log.md` for the duplicate searches and the [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) for the draft fields.
