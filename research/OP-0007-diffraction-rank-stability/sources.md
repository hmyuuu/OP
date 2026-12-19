# Primary sources and checks

## The open question

Ruilin Zhang and Hai Zhang, [*Stability of Sparse Crystallographic Phase Retrieval*](https://arxiv.org/abs/2611.40405), [arXiv:2611.40405v1](https://arxiv.org/pdf/2611.40405v1), 30 November 2026, math.NA. The title, authors, identifier, date and version agree on the abstract page and PDF. The unversioned and versioned downloads were identical.

PDF SHA-256 (29 pages)  
`acf4dbe27e6a050370ee5aa5d7881b84aea8d03b3746d35054dd2ea2447047d6`

| Location in the PDF | What the draft uses |
|---|---|
| [Page 1, §1](https://arxiv.org/pdf/2611.40405v1#page=1) | Real signals on products of cyclic grids. The detector records the squared modulus of the unitary unmasked Fourier transform. The motivating application is X-ray crystallography. |
| [Pages 4–5, Definitions 2.1–2.2](https://arxiv.org/pdf/2611.40405v1#page=4) | Circular autocorrelation, its Fourier normalization above (3), and the two terms in the derivative (4). The restricted matrix retains every output row and only columns in the known support. |
| [Pages 5–6, (6)–(7), Lemma 2.4 and Remark 2.5](https://arxiv.org/pdf/2611.40405v1#page=5) | Inversion pairs give the rank ceiling. The midpoint identity gives the local Lipschitz criterion. Injectivity fails everywhere above the ceiling. |
| [Page 7, §3](https://arxiv.org/pdf/2611.40405v1#page=7) | The support is a uniformly sampled subset of a prescribed size. Nonsingularity concerns Lebesgue-almost every real vector in the support subspace. Proposition 3.1 allows a single full-rank witness. Theorem 3.2 supplies the sublinear range and probability estimate. |
| [Pages 14–16, §6.2 and Figure 3](https://arxiv.org/pdf/2611.40405v1#page=15) | The authors explicitly conjecture the entire range through $R$ at the end of §6.2 on p. 15. They sample 200 supports per setting on cyclic and square grids with $N=n^2$ and $n=20,30,40$. Their numerical classification uses a singular-value tolerance of $10^{-8}$. |
| [Pages 17–22, Appendix A](https://arxiv.org/pdf/2611.40405v1#page=17) | Theorem 3.2 uses an indicator witness on a smaller subset. Lemma A.5 combines the three failure estimates. Equations (41)–(43) and the conclusion on p. 22 give the probability bound. |

**Interpretation.** Dimension is fixed as in Theorem 3.2 and the sentence following the conjecture, where the authors use $|\Gamma[2]|\le 2^d$ to obtain $R/N\to 1/2$. Each even side contributes two self-inverse coordinates, each odd side one. The hypothesis concerns all positive sizes through $R$ and does not impose a lower size cutoff. The cutoff belongs to the proved theorem. The Bernoulli support model elsewhere in the paper concerns different quantitative bounds.

### Nonvacuous check of the published baseline

In [Lemma A.5 and (41), p. 21](https://arxiv.org/pdf/2611.40405v1#page=21), set $r=\lceil 1/\varepsilon\rceil$ and $k=(2+2^d)r$ as in Theorem 3.2. For $k\le t\le N$ and $`k<N`$, the proof bounds the probability of failure of sufficient conditions by

```math
B=\frac{3k^4}{N}+\frac{k^3(t-k)}{N-k}
   +N\binom{2k^2}{r}\left(\frac{t}{N}\right)^{r+1}.
```

Equation (42) makes this an upper bound on the singular-support probability as well. With $d=2$, $\varepsilon=1/2$, $C=1$, $N=10^{12}$ and $t=10^6$, we have $r=2$, $k=12$. Exact rational substitution gives

```math
B=\frac{3822446863592335161}{88778409089843750000}
  <\frac{431}{10000}.
```

Thus the proved estimate gives a success probability above 95.69% at this size. The verifier computes the bound without constructing the grid. This verifies the numerical substitution. The probabilistic argument is the authors' proof.

## Distinguishing a nearby result

Dan Edidin and Arun Suresh, [*The generic crystallographic phase retrieval problem*](https://arxiv.org/pdf/2307.06835v3#page=2), arXiv:2307.06835v3, math.FA. The arXiv stamp on p. 1 reads 30 April 2026, and the manuscript footer reads 4 May 2026. The [submission history](https://arxiv.org/abs/2307.06835) records the first version in July 2023. The paper is included only to compare assumptions.

PDF SHA-256  
`3e1f1e7ab7de02d145537ee125cd214b4d26a30d04026db89e7b858a10dd0ead`

[Theorem 1.1(ii) and §1.1.1, p. 2](https://arxiv.org/pdf/2307.06835v3#page=2) require a generic basis of the real signal space. For $`M<\lfloor N/2\rfloor+1`$ they obtain recovery of a generic sparse vector up to sign in that model. Randomly selecting coordinates from the fixed physical grid does not supply the generic-basis hypothesis. The proposed question also concerns local conditioning and includes the exact endpoint $R$.

## What was checked independently

I opened both primary PDFs, read the cited statements and compared the rendered equations with text extraction. I rederived the Fourier normalization, differentiated the autocorrelation, counted the inversion orbits and checked the polynomial test. The [finite census and fiber argument](README.md) are additional checks for this proposal. The paper's large floating-point experiments were not rerun.

On 19 December 2026, searches of arXiv full text and the web by identifier, exact title, author names and combinations of “nonsingular supports”, “autocorrelation Jacobian”, “generic local stability”, “random support”, “rank bound” and “crystallographic phase retrieval” found no later resolution of the stated limit. This is a dated literature assessment. The [duplicate search log](log.md) covers Physics Commons separately.
