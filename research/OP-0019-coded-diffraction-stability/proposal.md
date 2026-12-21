# [New problem] Can logarithmically many coded diffraction patterns give dimension-independent stability?

### Field

Optics and photonics — inverse scattering, coherent diffraction imaging and wavefront recovery

### Statement

A far-field detector records the intensity of a complex wavefront after each of $L$ random masks. Can the root-mean-square change in the recorded intensities bound the reconstruction error with a constant independent of the number $n$ of pixels? This is the first open question in [1, §VIII, p. 36], with the sampling and probability conventions of Theorem 2.

Fix a unit vector $x_\star\in\mathbb C^n$ **before** drawing the masks. Write $`X_\star=x_\star x_\star^*`$, where $`*`$ denotes conjugate transpose. Draw $L$ diagonal matrices $D_\ell$ of size $n$. All $nL$ diagonal entries are independent copies of one complex variable $d$ with

```math
d\overset{\mathrm{law}}{=}-d,\qquad
\mathbb E d=\mathbb E d^2=0,\qquad
\mathbb E|d|^2=1,\qquad \mathbb E|d|^4=2,\qquad |d|\le M\ \text{almost surely}.
```

For example, take $d=0$ with probability $1/2$ and each of $\sqrt2,-\sqrt2,i\sqrt2,-i\sqrt2$ with probability $1/8$.

Use the unnormalized Fourier columns $f_k(j)=\exp(2\pi i jk/n)$ for $`0\le j,k<n`$. Set $`a_{\ell k}=D_\ell^* f_k`$ for $1\le\ell\le L$. For any Hermitian matrix $H$, define

```math
\mathcal A(H)_{\ell k}=a_{\ell k}^*H a_{\ell k},\qquad
Q(H)=\frac{1}{nL}\sum_{\ell=1}^L\sum_{k=0}^{n-1}
             |\mathcal A(H)_{\ell k}|^2 .
```

The noiseless data are $`\mathcal A(X_\star)_{\ell k}=|f_k^*D_\ell x_\star|^2`$. Let $`\|H\|_F^2=\sum_{i,j}|H_{ij}|^2`$.

**Prove or disprove the following assertion.** For every fixed $M\ge\sqrt2$ and $\omega\ge1$, there exist $`0<b<B`$, $`c,K>0`$ and an integer $N$, depending only on $M,\omega$, such that for every $n\ge N$, every integer $b\log n\le L\le B\log n$, every admissible mask law and every fixed unit $x_\star$,

```math
\Pr_{D_1,\ldots,D_L}\!\left[
  Q(X-X_\star)\ge c\,\|X-X_\star\|_F^2
  \quad\text{for every Hermitian }X\succeq0
\right]\ge 1-Kn^{-\omega}.
```

Here $\log$ is natural. The candidate $X$ may depend on all the masks and may have any rank or trace. The probability is evaluated separately for each fixed wavefront.

### Best known result

Cai, Jin, Wu and Xia [1, 25 September 2026, Theorem 2, pp. 6–7, (9)–(11)] prove the same guarantee with

```math
Q(X-X_\star)\ge \frac{c_0}{\log^4(2n)}\,\|X-X_\star\|_F^2 .
```

Their size hypothesis $n\ge C\log^4(2n)$ holds for all sufficiently large $n$. The fourth power appears in the squared bound. The corresponding error bound for fitting noisy data loses a factor $\log^2(2n)$ [1, Corollary 3, (12)–(13)].

### Why it matters

In Fraunhofer diffraction the detector loses phase, and the readings in one pattern share a mask [1, §I, p. 2]. If both the true and fitted positive semidefinite matrices match the observed intensities within Euclidean error $\delta$, the proposed bound would give Frobenius error at most $`2\delta/\sqrt{c\,nL}`$ by the triangle inequality [1, §III-B].

### How an answer can be checked

A positive answer needs a proof of one event controlling all positive semidefinite candidates, including those chosen after seeing the data. Check the dependence of the constants, the shared mask across the $n$ frequencies, and uniformity over the admissible laws.

A negative answer must fix some $M,\omega$ and defeat **every** choice of $b,B,c,K,N$. For each choice, exhibit admissible $n,L$, a law and a predetermined unit wavefront for which the probability that some candidate violates the inequality exceeds $Kn^{-\omega}$. A single unlucky set of masks or failure at just one sampling constant cannot establish this. Expert review is needed for the probability and dimension quantifiers. Exact finite checks can test the normalization and proposed witnesses.

### Sources

1. Jian-Feng Cai, Zhibo Jin, Tong Wu and Ruizhe Xia, *Stable Recovery and Benign Overparameterized Landscapes for Phase Retrieval from Coded Diffraction Patterns* (25 September 2026). [arXiv:2609.30825v1](https://arxiv.org/abs/2609.30825v1) · [Model and mask law, p. 5](https://arxiv.org/pdf/2609.30825v1#page=5) · [Theorem 2, p. 7](https://arxiv.org/pdf/2609.30825v1#page=7) · [Open question, p. 36](https://arxiv.org/pdf/2609.30825v1#page=36).

### Materials

Local review package only. The accompanying verification script checks finite examples. No public materials link has been created.

### Tools used

OpenAI Codex, web and arXiv literature search, GitHub search, Python 3 standard library.

### AI trajectory

`log.md` in the local review package records the searches, decisions and verification steps.

### Contributors

[Proposer to complete before submission] | [Affiliation] | | | proposer

### Confirmation

- [ ] Confirm original wording, attribution and source accuracy.
- [ ] Accept the form’s CC BY 4.0 publication and materials redistribution terms.

### Credit consent

- [ ] Confirm that all listed contributors agree to authorship according to contribution.
- [ ] Permit display of contributor names and affiliations.
