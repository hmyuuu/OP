# Evidence for the B11-00119 problem

Checked on 21 December 2026. The references below use printed PDF pages. Each paper was opened as a PDF and checked against its arXiv metadata. The proposed problem comes from the first paper. The November follow-up fixes the precise unitary category.

## 1. The question and the reported bound

Jonah Berean-Dutcher, Clay Córdova, Julio Parra-Martinez and Richard Tuddenham, **The Anyon Atlas**, 18 October 2026. [arXiv record](https://arxiv.org/abs/2610.25439v1) · [PDF, 78 pages](https://arxiv.org/pdf/2610.25439v1)

* [Page 9](https://arxiv.org/pdf/2610.25439v1#page=9) explicitly includes the rank-11 example in the conjecture. [Appendix D, pp. 69–71](https://arxiv.org/pdf/2610.25439v1#page=69) gives the exact product in (D.1) and specializes to rank 11. The proposal fixes the realization B11-00119. It asks one instance of (D.1), independently of the broader question at the end of §5.
* [Section 5, pp. 42–45](https://arxiv.org/pdf/2610.25439v1#page=42) identifies the interface interpretation, explains anisotropy and prints (5.1)–(5.3). The first twist is that of the vacuum. The three seventh roots at labels 6–8 have exponents $5,10,20$ over 35. The fifth roots at labels 4, 9 and 10 give $28,14,28$. The second twist-one simple is label 5. A negative level reverses orientation (p. 49, footnote 13).
* [Page 71, footnote 15](https://arxiv.org/pdf/2610.25439v1#page=71) reports testing all parent candidates through rank $10^4$. This is an attributed search result. The checker does not reimplement that classification. I use the explicit cutoff instead of extrapolating from the much larger example in (D.4).
* The paper supplies necessary conditions on pp. 70–71. A theory surviving them has no demonstrated interface solely on that basis. The authors do not claim their example minimizes the rank.

### Independent arithmetic for (D.4)

At $t=0$, the pointed factor has rank $|\det K|=7$ for $K=((2,1),(1,4))$ in row notation. The other factors, in order, are $G_{2,1}$, $\mathrm{Sp}(136)_1$, $\mathrm{Spin}(66)_6$ and $\mathrm{Sp}(50)_9$. The symplectic arguments denote defining dimensions. Counting the integrable weights of p. 49 gives the ranks below. With finite highest-coroot coefficients $w_i$, count nonnegative Dynkin labels satisfying $`\sum_i w_i a_i\le k`$, or extract the degree- $k$ coefficient of $`(1-x)^{-1}\prod_i(1-x^{w_i})^{-1}`$.

| Type and level | Weights | Rank |
|---|---|---:|
| $G_2$, 1 | one 1 and one 2 | 2 |
| $C_{68}$, 1 | 68 ones | 69 |
| $D_{33}$, 6 | three ones and thirty twos | 10,744 |
| $C_{25}$, 9 | 25 ones | 52,451,256 |

For $D_{33}$ the weight-two labels sum to some $j$ from 0 to 3. Stars and bars gives $\sum_{j=0}^3\binom{29+j}{j}\binom{9-2j}{3}$. For $C_{25}$ the answer is $\binom{34}{9}$. The product including 7 equals **544,376,060,452,224**, matching the rounded $5.44\times10^{14}$ in the paper. The code also evaluates the coefficient recurrence. This check concerns the product size only.

### A short check of anisotropy

By [§4.2.1, pp. 38–39](https://arxiv.org/pdf/2610.25439v1#page=38), connected condensable algebras contain the vacuum once and have trivial twist on their support. Within $\mathcal M$ the only nontrivial possibility is therefore $\mathbf1\oplus m V_5$, $m\ge1$. Its multiplicity vector would be the vacuum row of the branching matrix $B$. For unnormalized Hopf-link matrices, the paper requires $`B S_{\mathcal M}=d_A S_{\mathcal M_A^0} B`$. The vacuum row of the right side is nonnegative because the dimensions are positive and the branching multiplicities are nonnegative.

In column 4 the left side is $`d_4+m S_{54}`$. The exact entries in (5.2)–(5.3) give $`S_{54}=-(d_4+d_1)`$, also checked in the cyclotomic ring by the program. Thus this entry is at most $`-d_1<0`$. This rules out a nontrivial condensation **inside** $\mathcal M$. An algebra in $\mathcal C\boxtimes\mathcal M^{\mathrm{rev}}$ is a different object and remains the open target.

## 2. The fixed category and reproducible data

The same four authors, **Computing F-Symbols from Modular Data**, 18 November 2026. [arXiv record](https://arxiv.org/abs/2611.24753v1) · [PDF, 27 pages](https://arxiv.org/pdf/2611.24753v1)

* [Page 4 and footnote 1](https://arxiv.org/pdf/2611.24753v1#page=4) identify the unitary realization and recall the two categorical definitions. [Section 2.3, p. 13](https://arxiv.org/pdf/2611.24753v1#page=13) fixes the ordering, the square and cube of $V_1$ in (2.30)–(2.31), the maximum multiplicity 4, the 10,886 nontrivial blocks and the 3,855,922 scalar entries. Sections 3.3–3.4 describe reconstruction and certification. Section 4, p. 24, cautions that different realizations can have the same modular data.
* The code uses **unnormalized** $S$ from [1, (5.2)], with $S_{00}=1$, $`d_x=S_{0x}`$ and $`D^2=\sum_xd_x^2`$. In [2], $S$ denotes the normalized matrix $S/D$ in this notation. By [1, (A.57)–(A.62), pp. 57–58](https://arxiv.org/pdf/2610.25439v1#page=57), the self-dual case has $S^2=D^2 I$ and $`(ST)^3=D^2(\sum_x d_x^2\theta_x)I`$. The checker verifies both and computes all fusion entries by (A.59), using exact integer polynomials modulo $\Phi_{35}$. For each output label $d$, the dimension of the associator block is $`\sum_x N_{ab}^x N_{xc}^d`$. Count nonzero blocks with $a,b,c\ne0$ and sum their squared dimensions to recover the two reported counts.
* The one-matrix presentation in the proposal is an independent computation from the Verlinde coefficients. The checker builds the eleven vacuum powers, finds determinant $-38269$ by exact rational elimination and verifies $`N_iK=[N_1^je_i]_{j=0}^{10}`$ for each $i$. This determines the fusion table from the printed digits. The associator and braiding still belong to the fixed realization.
* [Equations (2.16)–(2.17)](https://arxiv.org/pdf/2611.24753v1#page=10) relate each twist to the dimension-weighted trace of the identical-particle exchanges and give $`R_c^{ba}R_c^{ab}=\frac{\theta_c}{\theta_a\theta_b}I`$. All 917 nonempty ordered blocks and all eleven trace identities pass over the same field, using $`\zeta_{70}=-\zeta_{35}^{18}`$. The code reads the archive as data and executes none of its contents.

The [catalog record linked by the authors](https://anyonatlas.org/data/B11-00119) provides the [F export](https://anyonatlas.org/symbols/objects/68c6c51cae73efed00b350b1/AnyonAtlas-B11-00119-F-symbols-v1.tar.xz) and [R export](https://anyonatlas.org/symbols/objects/3b077ae57b9a7ac8e389b753/AnyonAtlas-B11-00119-R-symbols-v1.tar.xz). The proposal lists the compressed SHA-256 values from the catalog. The [manifest](https://anyonatlas.org/data-v2-compact/catalog/manifest.json) led to the [versioned detail pack](https://anyonatlas.org/data-v2-compact/p-a9cbe6689c07383d/catalog/bosonic/detail-packs/11/00008.json.gz) and [fusion pack](https://anyonatlas.org/data-v2-compact/p-a9cbe6689c07383d/catalog/bosonic/fusion-packs/11/00000.json.gz). The fusion pack stores the 66 unordered input pairs. Reversing their order gives the same coefficients. The downloaded R export is 6,048 bytes. Data integrity and block counts alone do not certify the pentagons or hexagons.

## 3. The certificate equivalence

Alexei Davydov, Michael Müger, Dmitri Nikshych and Victor Ostrik, **The Witt group of non-degenerate braided fusion categories**, version 2, 6 September 2011. [arXiv record](https://arxiv.org/abs/1009.2117v2) · [PDF, 37 pages](https://arxiv.org/pdf/1009.2117v2)

[Corollary 5.9, p. 23](https://arxiv.org/pdf/1009.2117v2#page=23) equates equality of Witt classes with the folded product being a Drinfeld center. [Corollary 4.1(i), p. 16](https://arxiv.org/pdf/1009.2117v2#page=16) gives the braided equivalence to the center from a connected étale algebra saturating the dimension bound. The proof of Proposition 4.4 constructs such an algebra in every center. [Definition 4.6, p. 17](https://arxiv.org/pdf/1009.2117v2#page=17) names it Lagrangian. The proposal expands the Frobenius–Perron dimension of the algebra and of the ambient fusion category into the displayed numerical condition. The product is nondegenerate as required.

## 4. Subsequent literature check

J. Berean-Dutcher, C. Córdova, J. Parra-Martinez, R. Tuddenham and Z. Zhu, **Learning the Anyon Atlas**, 18 November 2026. [arXiv record](https://arxiv.org/abs/2611.24752v1) · [PDF, 24 pages](https://arxiv.org/pdf/2611.24752v1#page=17)

Page 17 discusses evidence through rank 42 for the general question in §5 of the Atlas. It gives no all-rank resolution of (D.1). This extension of the modular-data catalog counts output anyon types. The parent-rank cutoff in Appendix D concerns a different search. The literature checks in the log found no subsequent resolution of the fixed instance.
