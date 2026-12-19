# Primary sources and verification map

## Open status

Christopher Arriagada Cortés and Vladimir Juričić, [*Maximal Chern Numbers from Finite-Range Hopping*](https://arxiv.org/abs/2609.31437v1), arXiv:2609.31437v1 [cond-mat.mes-hall], submitted 25 September 2026. The [version history](https://arxiv.org/abs/2609.31437) listed only v1 at review. I checked the authors, title, date and identifier against the [eight-page primary PDF](https://arxiv.org/pdf/2609.31437v1) and opened the [33-page ancillary PDF](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf) from the same arXiv record. They are parts of the same preprint. No journal publication is assumed.

The [last paragraph before the acknowledgments, p. 6](https://arxiv.org/pdf/2609.31437v1#page=6) explicitly leaves the exact maximum for arbitrary hopping range open. The sentence quoted in the draft comes from that paragraph. The paper also discusses gap optimization and other lattices. The proposed question retains the original two-orbital model and varies only the number of included shells. Searches through 19 December 2026 found no subsequent general formula. The [search record](log.md) gives the scope and limits of that finding.

## Cross-checks against the PDFs

| Claim in the draft | Primary location and check |
|---|---|
| Orbit convention and allowed coefficients | [Main pp. 1–2, Eqs. (1)–(3)](https://arxiv.org/pdf/2609.31437v1#page=1) and [supplement pp. 3–4, Eqs. (S4)–(S8)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=3). The cutoff is Euclidean. Mixed harmonics have equal weights internally. Distinct representatives at a common distance are independent. Zero coefficients are allowed. |
| Gap and orientation | [Main p. 2](https://arxiv.org/pdf/2609.31437v1#page=2) and [supplement p. 4, Eqs. (S9)–(S13)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=4). Squaring the Pauli Hamiltonian gives $(X^2+Y^2+m^2)I$. The minus in front of $Y\sigma_y$ and the lower-band minus in (S9) cancel in the degree of $(X,Y,m)$. At simple zeros the north-pole degree counts the Jacobian signs for positive mass. Total vortex charge vanishes on the periodic torus, giving the half-sum in main Eq. (4). |
| What the sign-counting method leaves unresolved | [Supplement pp. 4–5, (S16)–(S19)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=4). A mismatch changes one term from $+1/2$ to $-1/2$. Minimizing mismatches at fixed hybridization leaves a further maximization over hybridizations. |
| General upper estimate | [Supplement p. 5, (S22)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=5). For simple zeros the count is at most twice the area of the displacement hull. Each contributes at most one half in magnitude. Gapped deformations preserve the degree, as in [Section SXVI.B, (S226)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=26). For shell 13 the full hull has vertices given by the signed permutations of $(5,0)$ and $(4,3)$. Its area is 74 by the shoelace formula. |
| First four sharp results | [Main p. 5, text below Table I](https://arxiv.org/pdf/2609.31437v1#page=5) and [supplement pp. 5–9, SIII–SVI](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=5). The first two use an average and a convex mass relation. For shells 3 and 4, the two positive relations in each maximal-zero sector exclude zero or one mismatch. The respective maxima are 1, 3, 6 and 8. |
| Shells 5–13 | [Main pp. 4–5, Eq. (10) and Table I](https://arxiv.org/pdf/2609.31437v1#page=5) and [supplement p. 27, Table S3](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=27). Both give 12, 17, 19, 23, 28, 30, 36, 40 and 51. In the supplement’s notation the upper bound $D_{\rm fin}/2-r$ agrees with the exhibited $N_0/2-\eta$ in every row. The code recomputes the polygon areas and both expressions using the supplied ranks and root data. |
| Physical meaning and last three shells | [Main pp. 1 and 5](https://arxiv.org/pdf/2609.31437v1#page=5), [supplement pp. 19–22](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=19). The two 88-zero examples have 8 and 4 mismatches, hence 36 and 40. The 116-zero example has 7, hence 51. These counts describe the particular witnesses. |

For the source’s uniform upper bounds, [Sections SXVI.A–B](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=23) relate the absolute signature of a Hermitian form to $2|C|$. A totally isotropic evaluated probe space of dimension $r$ forces at least $r$ directions of each sign, giving (S222). [Sections SXVI.C–G](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=26) check support and boundary conditions by range. In particular the tenth shell has four boundary roots, giving 76 finite roots from a count of 80. At shell 13, [Eqs. (S243)–(S251)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=30) give $264-62-62=140$ and $r=13+4+2=19$, hence $140/2-19=51$. The occupied-band degree computations in this package are independent of those counts. The paper’s proofs supply the uniform bounds. Its numerical minimum-gap estimates are unused.

## Witness transcription

The source uses supplementary coefficients $`t_{ab},\Delta t_{ab},\Delta\epsilon`$. The code implements (S8) by multiplying each pair $`(t_{ab},\Delta t_{ab})`$ by 2 for $b=0$ or $a=b$, and by 4 for $`a>b>0`$, to obtain $`(\tau_{ab},\nu_{ab})`$. The onsite term is $\mu_0=\Delta\epsilon$. For $a=b$ the two identical terms in each harmonic still both appear.

Each row gives the positive factors applied to the entire hopping vector and to the entire onsite-first mass vector before this conversion. Positive rescaling in either sector is continuously connected to the identity and preserves simultaneous nonvanishing. The integer arrays in `verify_all.py` therefore give the same Chern numbers as the printed witnesses, without claiming the same energy gaps.

| Shell | Supplement location | Hopping factor | Mass factor |
|---|---|---:|---:|
| 1 | [SIII, pp. 5–6, after (S24)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=6) | 1 | 1 |
| 2 | [SIV.C, p. 6, first example](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=6) | 1 | 2 |
| 3 | [SV.C, p. 8, text preceding (S51) and (S51)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=8) | 10 | 1 |
| 4 | [SVI.C, p. 9, (S74), (S76)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=9) | 10 | 1 |
| 5 | [SVII.D, p. 11, (S89), (S94)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=11) | 10 | 1 |
| 6 | [SVIII.D, p. 12, (S113), (S116)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=12) | 10 | 100 |
| 7 | [SIX, pp. 13–14, (S125), (S130)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=13) | 4 | 10 |
| 8 | [SX, p. 15, (S140), (S146)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=15) | 4 | 10 |
| 9 | [SXI, pp. 16–17, (S159), (S165)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=16) | 4 | 20 |
| 10 | [SXII, p. 18, (S176), (S182)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=18) | 2 | 100 |
| 11–12 | [Table S1, p. 20, both columns per shell](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=20) | 1000 | 1000 |
| 13 | [SXV.B, pp. 21–22, (S206)–(S209)](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf#page=22) | 100000 | 1000000 |

The orbit order is increasing squared radius, then decreasing first coordinate. This puts $(5,0)$ before $(4,3)$, as in (S206).
