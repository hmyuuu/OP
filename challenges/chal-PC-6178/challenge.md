# [Challenge] PC-6178: The star-routing conjecture is attributed to the ring-shift paper

### Problem

PC-6178

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [PC-6178 source list](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6178) credits Yin, Lucas and Stephen (2024) with posing the problem and labels Devulapalli et al. as having restated it. This reverses the roles of the paper that supplied a proof technique and the paper that formulated the extension at issue.

The question asks whether the near-square-root lower bound for swapping paired leaves through one central qubit survives removal of a minimum segment duration. The earlier paper suggests exploring other applications of its technique to routing. It gives neither this star bound nor the restriction that PC-6178 asks to remove. Devulapalli et al. establish the restricted bound and explicitly conjecture its extension to more general time dependence.

Please mark arXiv:2402.07990 as `background` and arXiv:2505.16948 as `posed`. Describe PC-6178 as the bounded-control, fixed-pairing specialization of the latter conjecture, with the card specifying the $1/16$ tolerance. The mathematical question and the listed community result can stay unchanged.

### Evidence and references

1. In the [public card data](https://openrsi.foundation/openrsi-physics/data/commons/p/308.json), look up `PC-006178` and inspect `sources[0].role` and `sources[1].role`. They read `posed` and `restated as open` respectively.

2. Yin, Lucas and Stephen, [Phys. Rev. A 109, 052419](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.109.052419), published 10 May 2024. In the [authors’ PDF](https://arxiv.org/pdf/2402.07990v2#page=2), Eq. (1.4) shifts every site by one on a ring. Theorem 1.1 uses the ring distance and the bound $`\|H_{xy}(t)\|\le K d(x,y)^{-\alpha}`$ in Eq. (1.9). The [outlook, p. 15](https://arxiv.org/pdf/2402.07990v2#page=15), raises a general question about the method's reach.

   A relabeling cannot identify these tasks. The card's permutation fixes the hub and squares to the identity. A one-site shift has no fixed site. Even allowing an overall phase, the two operations send a basis state with its sole excitation at the hub to orthogonal states. Their operator-norm distance is at least $\sqrt{2}$.

3. Devulapalli et al., [arXiv:2505.16948](https://arxiv.org/abs/2505.16948), submitted 22 May 2025, [PRX Quantum 7, 010310](https://doi.org/10.1103/7b1x-hjcy), published 15 January 2026. On [p. 3](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=3) the authors identify the ring result, Ref. [38], as inspiration for their proof. Section II.D and Fig. 3 on p. 6 define precisely the paired leaf exchange. Set $`N_L=N_R=N/2`$ and $N_C=1$ for $N$ leaves. Every right-hand qubit crosses the cut, so the permutation meets the hypothesis used in the [proof of Theorem 4, p. 12](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=12). Corollary 1 gives the restricted star scaling. The normalized Frobenius distance in Eq. (1) is at most the operator distance, so the proof's constant-error obstruction applies at the card's tolerance.

   The decisive passage is [Section VI, pp. 14–15](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=14). It identifies the time restriction as a limitation of the proof and conjectures a similar bound for more general time dependence. The same proposal appears in [the 2025 preprint, §6](https://arxiv.org/pdf/2505.16948v1#page=15).

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

`log.md` contains the redacted audit record with tool inputs and results. `verification_output.txt` contains the live verification run.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
