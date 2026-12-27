# Source record for PC-6178

Reviewed on 28 December 2026 in Taipei, 27 December UTC. The card's `checked` field reads 1 December 2026. Both primary works were public by then. The challenge concerns who posed the question, independent of subsequent progress.

## Public record

- [Physics Commons PC-6178](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6178) displays a source role beside each citation. The [site code](https://openrsi.foundation/openrsi-physics/) renders `x.role` in the source list and describes evidence class E1 as a problem posed in the cited source.
- The [catalogue index](https://openrsi.foundation/openrsi-physics/data/commons/index.json) gives a shard size of 20. The [record in shard 308](https://openrsi.foundation/openrsi-physics/data/commons/p/308.json) is keyed by `PC-006178`. Division gives $\lfloor6178/20\rfloor=308$. Its first citation assigns `posed` to arXiv:2402.07990, its second assigns `restated as open` to arXiv:2505.16948. The latter also appears in the account of progress.
- [Issue 6943](https://github.com/OpenRSI-Foundation/physics-commons/issues/6943) and its [closing comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/6943#issuecomment-8069473588) concern a submitted solution. No source-role change is recorded there. The challenge makes no claim about verification or priority of that solution.
- The [official issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the ten headings and the statement/source category.

## What each paper contributes

**Chao Yin, Andrew Lucas and David T. Stephen, [Frobenius light cone and the shift unitary](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.109.052419).** Physical Review A 109, 052419, published 10 May 2024. The [arXiv history](https://arxiv.org/abs/2402.07990) dates [v1](https://arxiv.org/pdf/2402.07990v1) to 12 February 2024 and [v2](https://arxiv.org/pdf/2402.07990v2) to 23 September 2024. The authors mark v2 as the published version.

- Pages 2–3 of v2 define a cyclic translation, the distance around a ring and the power-law interaction constraint in Eqs. (1.4), (1.6) and (1.9). Theorem 1.1 bounds how closely short evolutions can approximate that translation.
- Section 4 on p. 15 of both versions suggests trying the technique on broader routing tasks. It supplies no central qubit, matched leaf exchange, star exponent or control-segment cutoff. That distinction matters even if one considers star routing a natural application of this research direction.

**Dhruv Devulapalli et al., [Quantum Routing and Entanglement Dynamics Through Bottlenecks](https://doi.org/10.1103/7b1x-hjcy).** PRX Quantum 7, 010310, published 15 January 2026. The [arXiv history](https://arxiv.org/abs/2505.16948) dates [v1](https://arxiv.org/pdf/2505.16948v1) to 22 May 2025. The [journal PDF](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy) and [NIST copy](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=958987) use the journal numbering below. The verifier fingerprints the NIST copy.

| Evidence | Journal PDF | Preprint v1 |
|---|---|---|
| The authors credit the ring work as inspiration for their technique | p. 3, Ref. [38] on p. 25 | p. 3, Ref. [38] on p. 17 |
| A single central site separates two equal groups of leaves, exchanged pairwise | §II.D, Fig. 3, p. 6 | Fig. 3, p. 5 |
| Bound for a permutation moving every right-hand qubit across the cut | Proof of Theorem 4, Eqs. (42)–(46), p. 12 | Proof of Theorem 4.1, p. 12 |
| Star lower bound with minimum segment width proportional to $N^{-1/2}$ | Corollary 1, p. 12 | Corollary 4.5, p. 13 |
| Explicit proposed extension to more general time dependence | §VI, pp. 14–15 | §6, pp. 14–15 |

The published conjecture also discusses removing the bound on local fields. PC-6178 retains bounded local terms and specifies a fixed approximation tolerance. The correction identifies the source of this specialization without attributing every choice of constant to the paper.

## Mathematical checks

**Targets.** For $N=2m$ leaves, label the hub 0 and pair $j$ with $j+m$ for $1\le j\le m$. This choice represents every pairing up to relabeling. A single excitation on site 0 stays there under the paired exchange. A cyclic shift on the same number of sites moves it to another site in every labeling. The two output vectors have squared distance 2 even after multiplication by arbitrary phases. This comparison uses the shift's definition alone.

**Allowed controls.** Take every star coupling to be $`X_0 X_j`$ with unit strength, where $X$ is the Pauli matrix. In any ring ordering one of these interactions spans distance $N/2$. Its unit two-site Pauli coefficient forces the norm of that pair term to be at least one. The earlier paper's Eq. (1.9) would therefore require $K\ge (N/2)^\alpha$. The verifier illustrates the growth for $\alpha=2$. This rules out recovering the full star control class by relabeling sites at fixed $K$.

**Tolerance.** In the journal proof, $`N_L=N_R=N/2`$ and $N_C=1$ give $`N_R^{1-\delta}/(\sqrt{N_L}N_C)=(N/2)^{1/2-\delta}`$. Eq. (1) divides the squared Frobenius norm by Hilbert-space dimension, hence $`\|A\|_F\le\|A\|_{\mathrm{op}}`$. Substituting $\delta=1/5$, $\epsilon=1/16$, $k=2$ and $N_R=512$ meets the first size condition in Eq. (46), $`512>404`$. Within the proof's short-time and segment-width assumptions, Eq. (44) gives

```math
\|U-U_p\|_F\ \ge\ \frac14-\frac{4\cdot 5^{k-1}+1}{2N_R}-\epsilon
=\frac{171}{1024}>\frac1{16}.
```

This illustrates the match to the card's restricted case. The challenge does not attempt to establish a bound for unrestricted time dependence.
