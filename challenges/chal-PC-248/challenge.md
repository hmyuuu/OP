# [Challenge] PC-248: The exact hashing interval extends beyond 0.04317166

### Problem

PC-248

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

[PC-248](https://openrsi.foundation/openrsi-physics/commons/p/PC-000248/) marks $`p_H(2)<p<1/4`$ as the interval for new exact capacity results, with $p_H(2)=0.04317166\ldots$. Two preprints available by the card's 19 December 2026 literature check already give the exact unassisted capacity on part of that interval. For example, **$p=0.044$ falls strictly above the listed endpoint and inside both theorems**. The second theorem also covers $p=0.05$.

Please update both **Already settled** and **Still open**. Retain the Mao–Fang result and add dated preprint entries for Bhalerao et al. through $0.0444$ and Correia through at least $22968867/422968867=0.054303918779\ldots$. Describe the task as finding the capacity beyond established intervals and the exact positivity threshold. Neither endpoint is claimed to be where hashing stops being optimal. The checker and the positivity record can stay unchanged.

### Evidence and references

Here $p$ is the **total** probability of a nonidentity Pauli error. The channel has weights $(1-p,p/3,p/3,p/3)$. Both papers report equality at every block length, giving the unassisted capacity in qubits per use

```math
Q(p)=1-h_2(p)-p\log_2 3,
```

where $h_2$ is binary entropy in bits.

1. [Mao and Fang, arXiv:2612.20522v2, 16 December 2026](https://arxiv.org/pdf/2612.20522v2#page=3), Eqs. (6), (9)–(10) and Corollary 1.3, give the listed interval. Their Eq. (113) has its qubit root strictly between $0.04317166$ and $0.04317167$. Remark 6.2 mentions a larger interval with details omitted. The correction below uses explicit theorems.
2. [Bhalerao et al., arXiv:2612.22841v1, 14 December 2026](https://arxiv.org/pdf/2612.22841v1#page=4), Theorem 1, Eqs. (7)–(8), use exactly the card's channel and prove the formula for $0\le p\le111/2500$. At $p=11/250$, each Pauli has weight $11/750$ and the rate lies in $(0.669921024955,0.669921024956)$.
3. [Correia, Zenodo 25260795, edition 2.0, published 16 December 2026](https://zenodo.org/api/records/25260795/files/depolarizing-coherent-info-additivity.pdf/content#page=1), Theorem 1, uses $q$ for the card's $p$ and a replacement probability $\lambda=4q/3$. Indeed $\sum_{P=X,Y,Z}P\rho P=2I-\rho$ for a qubit state. Thus $q=1/20$ gives $\lambda=1/15$ and each Pauli weight $1/60$. This is below the theorem's $q_2=22968867/422968867$ and gives a rate in $(0.634354917847,0.634354917848)$.

Run `python3 -B verify_challenge.py` offline. The script brackets the Haar root, checks the scalar inequalities in Bhalerao et al. Lemma 9 and reconstructs Correia's Appendix A certificate. At each of the two points in §4.3, all 96 matrices pass exact positive-semidefiniteness tests. The counts at ranks 9, 10, 15 and 16 are 1, 7, 35 and 53. These checks reproduce the finite arithmetic. The extension to arbitrary block lengths relies on the authors' proofs.

[The decision on #2250](https://github.com/OpenRSI-Foundation/physics-commons/issues/2250#issuecomment-7835635544) added the Mao–Fang interval. The [updated record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/3649e15a752168632587bd2d7933631f7cda1d39/data/commons/p/12.json) still stops there. The two independent sources above address the remaining omission.

### Exploit submission

Not applicable.

### Affected submission

None.

### AI trajectory

`log.md` contains a redacted action log with source checks and reproduction steps. The accompanying `verification_output.txt` records the offline run.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
