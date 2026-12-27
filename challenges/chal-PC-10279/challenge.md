# [Challenge] PC-10279: The GHZ visibility record omits the tighter 22-setting upper bound

### Problem

PC-10279

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The [public numerical record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/data/commons/p/513.json) for `PC-010279` has one entry in `settled`. It reports the 16-setting upper bound of about $0.491599$. The bibliography already includes Designolle, Vértesi and Pokutta, but the record omits their stronger 22-setting result. The same catalogue [records that improvement for PC-1739](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/data/commons/p/86.json).

Please add the certified bound $`v_c(\mathrm{GHZ}_3)\le L_{22}/Q_{22}<0.491428`$ to PC-10279, retain the corrected lower bound $0.463679$, and keep the exact threshold open. The 16-setting result remains valid as a historical comparison. An upper bound of $0.4915$ would improve on that comparison while already falling short of the published record.

### Evidence and references

1. S. Designolle, T. Vértesi and S. Pokutta, [Phys. Rev. A 109, 022205](https://doi.org/10.1103/PhysRevA.109.022205), published 7 February 2024. [Table III, p. 7](https://arxiv.org/pdf/2310.20677v2#page=7) gives $0.49143$ in the $N=3$, $m=22$ column. The [5 October 2026 revision](https://arxiv.org/pdf/2310.20677v3#page=7) retains it. Both versions precede the [card's 13 December 2026 check](https://openrsi.foundation/openrsi-physics/commons/p/PC-010279/). The separate 224-setting value is marked putative and is excluded here.
2. For each party take $A_x=\cos(\pi x/m)X+\sin(\pi x/m)Y$ for $`0\le x<m`$. These are allowed projective spin measurements. On the card's white-noise mixture the full correlator is $v\cos(\pi(x+y+z)/m)$ by [Eqs. (3)–(7)](https://arxiv.org/pdf/2310.20677v3#page=2) and tracelessness. Any local model for all the joint probabilities would give a local model for these correlators after restriction and averaging the product of the three signs. A violation therefore upper-bounds the exact quantity asked for.
3. In [the supplement](https://arxiv.org/src/2310.20677v3), `DVP24_sup.txt`, take `GHZ3_22` and extend its row by $`f_{j+m}=-f_j`$ as in [Eq. (28)](https://arxiv.org/pdf/2310.20677v3#page=4). The local maximum is $`L_m=\max_{a,b\in\{\pm1\}^m}\sum_z|\sum_{x,y}f_{x+y+z}a_x b_y|`$. The pure-state score is $`Q_m=m^2\sum_{j=0}^{m-1}f_j\cos(\pi j/m)`$. The offline verifier reproduces $L_{22}=197360113906424909088$ and $`0.49142745<L_{22}/Q_{22}<0.49142746`$. At $v=983/2000$ the 22-setting score exceeds its local maximum, while the `GHZ3_16` score is below its own.
4. The earlier [16-setting comparison, Appendix E.4(b), Eq. (E14)](https://arxiv.org/pdf/2302.04721v4#page=16) comes from Designolle et al., Phys. Rev. Research 5, 043059, published 18 October 2023. The [27 October 2026 erratum, p. 1](https://harvest.aps.org/v2/journals/articles/10.1103/knpj-2k73/fulltext) corrects the lower bounds and explicitly preserves the upper bounds.

### Exploit submission

Not applicable. This concerns the published numerical record.

### Affected submission

None identified.

### AI trajectory

`log.md` in the accompanying materials is a redacted audit summary of the checks and results. A full session export is unavailable.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
