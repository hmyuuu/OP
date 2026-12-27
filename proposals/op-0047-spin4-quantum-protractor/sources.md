# Spin 4 as a perfect quantum protractor

## Published question and open-status check

The primary source is Michał Piotrak, Marek Kopciuch, Arash Dezhang Fard, Magdalena Smolis, Szymon Pustelny and Kamil Korzekwa, [*Perfect quantum protractors*](https://doi.org/10.22331/q-2024-09-03-1459), *Quantum* **8**, 1459, published 3 September 2024. I opened the [publisher's record](https://quantum-journal.org/papers/q-2024-09-03-1459/), [journal PDF](https://quantum-journal.org/papers/q-2024-09-03-1459/pdf/), [arXiv record](https://arxiv.org/abs/2310.13045) and [v2 full text](https://arxiv.org/html/2310.13045v2). The [Crossref works record](https://api.crossref.org/works/10.22331/q-2024-09-03-1459) gives type `journal-article`, matching DOI, title, authors, journal, date, volume and page, with ISSN 2521-327X. The [journal's editorial description](https://quantum-journal.org/about/) confirms peer review. The arXiv entry links back to this DOI.

| Location in the article | What it establishes |
| --- | --- |
| Definition 1 and §3.1, Proposition 1, Eqs. (14)–(16) | A full orthogonal orbit for one axis is equivalent to a uniform distribution in its spin basis. Equal angle spacing suffices. |
| §3.2, Corollary 1 | Any pair of axes admits a common probe. Only existence for a pair is needed here. |
| §§3.3.1–3.3.6 | Positive cases at spins 1, 3/2 and 3, negative cases at 1/2, 2 and 5/2. The entropy search gives numerical evidence at 7/2 and is inconclusive higher up. |
| §5.2, Eqs. (90)–(95) | Single-use discrimination of discrete rotations with the measurement chosen for the generator. |
| §7, p. 13 continuing onto p. 14 | The authors identify “the existence of perfect quantum protractors for all values of $j\geq4$” as the main open problem. The draft asks only for its first case. |

**Search cutoff, 28 December 2026 in Taipei.** I checked the journal's five listed citing works by title, followed up on the two 2026 metrology papers below and searched the web and indexed paper text. Search terms included `"perfect quantum protractors" existence proof 2026`, `"quantum protractor" "spin-4"`, `"perfect quantum protractor" three axes` and variants combining `angular momentum`, `unbiased vectors`, `uniform distributions`, `spin 4` and `Piotrak`. The publisher's citation list was updated on 27 December 2026. Its coverage is incomplete by design.

- [Du et al., *Quantum* 10, 2130 (2026)](https://quantum-journal.org/papers/q-2026-06-08-2130/) study precision scaling for multiparameter unitary estimation, including readout through first and second moments. Uniformity requires the entire output distribution.
- [Aragón-Muñoz et al., *Physical Review A* 114, 032406 (2026)](https://journals.aps.org/pra/abstract/10.1103/gpp5-n5j6) optimize fidelity averaged over orientations. Here the overlap must vanish at eight specified nonzero angles for each of three fixed axes.

I found no later construction or impossibility proof for spin 4. This is a dated literature finding. The article explicitly poses the family, and the evidence for openness of this member also depends on the search. See `duplicate_check.md` for the separate catalog and issue screen.

## Reduction to finite equations

The calculations below are supporting work for this draft. Set $n=2j$, $d=n+1$ and $B_k=\binom nk$. Use magnetic numbers $m=j-k$ in descending order. For any nonzero complex vector $w$, define

```math
S=\sum_{k=0}^n |w_k|^2/B_k,\qquad
|\psi(w)\rangle=\frac{1}{\sqrt S}\sum_{k=0}^n \frac{w_k}{\sqrt{B_k}}|j-k\rangle_z .
```

For $`K_r(k)=[t^r](1-t)^k(1+t)^{n-k}`$, the $J_x$ change of basis can be taken as $`U_{rk}=2^{-n/2}\sqrt{B_k/B_r} K_r(k)`$. To see this, sum the products of two generating polynomials in $t,u$ with weights $B_k$. The binomial theorem gives $2^n(1+tu)^n$, proving row orthonormality. The recurrence

```math
k K_r(k-1)+(n-k)K_r(k+1)=(n-2r)K_r(k)
```

follows by applying $n-2t\thinspace d/dt$ to the generating polynomial. With zero terms dropped at the endpoints it gives exactly the $J_x$ eigenvalue equation for row $r$. The verifier checks both identities for $n=1,\ldots,8$. Rotating the $x$ eigenkets about $z$ by $\pi/2$ gives $y$ eigenkets. Taking bras leaves a phase $(-i)^k$ up to a common factor. Thus

```math
p_{z,r}=\frac{|w_r|^2}{S B_r},\qquad
p_{a,r}=\frac{\left|\sum_{k=0}^n K_r(k)q_a^k w_k\right|^2}{S\,2^n B_r},
\qquad q_x=1,\quad q_y=-i .
```

For a perfect probe, uniform $z$ probabilities allow the choice $w_0=1$ and force $S=d$. This scaling loses no solutions. At $n=8$ the targets are precisely the integer quadratic equations in the draft. The $x$ and $y$ equations are coupled through the same phases. Counting equations alone is inconclusive, since probabilities sum to one and $`J_x^2+J_y^2+J_z^2=20I`$.

## Exact benchmarks from the paper

Run `python3 -IS -W error verify_proposal.py`. The script uses only standard-library integer and rational arithmetic, including integer square roots. It has no network, worker pool, random seed or external data dependency.

- At spin 1/2 the $z$-uniform vector has relative amplitude $u+iv$ with $u^2+v^2=1$. The unnormalized differences of the two squared transform amplitudes for $x,y$ are $4u,4v$, which cannot both vanish.
- At spin 1 the script checks Eq. (96). At spin 3/2 it uses the first choice in Eq. (34) with Eq. (31). These are exact examples.
- At spin 3, Eqs. (58)–(59) give phases in the order $m=3,2,1,0,-1,-2,-3$. With $h=\pi/4$ and $\theta=\tfrac12\arctan\sqrt{15}$, the list used is

```math
(-\theta-h,\ h,\ \theta+3h,\ 0,\ -\theta+h,\ -h,\ \theta-3h).
```

The last phase label in Eq. (59) of the v2 HTML repeats the up arrow. I assign that value to the remaining $m=-1$ amplitude, as in the order of Eq. (58). Using $e^{i\theta}=(\sqrt5+i\sqrt3)/\sqrt8$, the script represents $`4\sqrt{B_k}e^{i\phi_{j-k}}`$ as $\sqrt3(u+iv)+\sqrt5(s+it)$ for integers $u,v,s,t$. Separating the rational and radical parts of each squared modulus verifies all 21 probabilities exactly.

### Numerical spin-7/2 example and a transcription caveat

In [Appendix B, Eqs. (132)–(135)](https://arxiv.org/html/2310.13045v2#A2), let $a,b,c,d'$ be the four printed phase values in Eq. (135) in order. Put

```math
s=(b+a+d')/2,\qquad g=\sqrt{7/15}\sin\!\left(c+(b-a-d')/2\right).
```

As rendered in the v2 HTML, Eq. (134) places $g+s$ inside the inverse sine. Direct interval evaluation gives $`-1.960<g+s<-1.959`$, outside the real domain. To test the reported numerical behavior I used **my own reconstruction** $\theta=-\arcsin(g)$ in Eq. (133), leaving the other phases unchanged. Equivalently $e^{i\theta}=\sqrt{1-g^2}-ig$. For the printed decimals treated as exact inputs, the maximum deviation from $1/8$ over the 24 probabilities lies strictly between $2.43\times10^{-9}$ and $2.44\times10^{-9}$. The $z$ distribution is exact by construction. The other two use degree-30 Taylor enclosures for each sine and cosine with remainder at most $|x|^{31}/31!$, and rational square-root enclosures of width $10^{-24}$. This does not establish exact existence at spin 7/2. No spin-4 claim depends on the reconstruction.

## Exact spin-4 benchmark for two axes

Here is a concrete realization of the two-axis guarantee, constructed for this draft. Identify complex numbers with real plane vectors with dot product $\mathrm{Re}(u\overline v)$. Take

```math
w=(1,B,C,D,E,-D,C,-B,1),\qquad B=\sqrt8,\quad D=i\sqrt{56}.
```

Choose $1,C,E$ with real Gram matrix

```math
G(x)=\begin{pmatrix}1&x&y\\ x&28&z\\ y&z&70\end{pmatrix},
\qquad y=(16x-35)/6,\qquad z=(70-14x)/3 .
```

Here $9\det G(4)=3101$ and $9\det G(5)=-12285$. At any intervening zero the leading two-by-two block is positive definite because $`28-x^2>0`$. Its scalar Schur complement vanishes. Hence $G$ is positive semidefinite of rank two and the vectors exist in the plane, with the first rotated to $1$. Their lengths give $`|w_k|^2=B_k`$.

For even $r$ the $x$ transform uses only $1,C,E$ and its squared modulus is affine in $x$. For odd $r$ it uses only $B,D$, which are perpendicular. Evaluating the resulting expressions at both endpoints checks the identity $256 B_r$ throughout the interval. This interpolation uses formal Gram entries at the endpoints, so it requires no endpoint realization. For $y$ the vector with entries $(-i)^k w_k$ is mirror symmetric. Since $`K_r(8-k)=(-1)^r K_r(k)`$, the four odd rows vanish. This explicitly demonstrates why checking a pair of axes cannot certify a perfect probe.

## A spin-4 probe with a certified success bound on all three axes

The following **different** vector uses the general normalization $S$ above. I found it by iterating weighted averages of vectors with equalized moduli in the three bases, adjusting the weights toward the worst readout, then rounding the scaled coordinates. Only the final integer coefficients enter the proof.

```math
\begin{aligned}
w={}&(1000,\ 2309+116i,\ 3985+3436i,\ 924+7305i,\ -5098+5469i,\\
&\hspace{14mm}7305-924i,\ -3985-3436i,\ -116+2309i,\ 1000).
\end{aligned}
```

The normalization is $S=56340957/7$. As an independent check, the verifier constructs the nine spectral projectors for each axis directly from the spin matrices. For row $r$ the projector is the product of $(J_a-(4-s)I)/(s-r)$ over $s=0,\ldots,8$ with $s\ne r$. In the weighted coordinates the ladder operators have integer entries, and the squared norm has weights $1/B_k$. All 27 probabilities agree exactly with the transform calculation.

For axis $a$, write the probe coefficients in its eigenbasis as $`\sqrt{p_{a,r}}e^{i\alpha_{a,r}}`$. Measure in the basis

```math
|b_{a,\ell}\rangle=\frac{1}{3}\sum_{r=0}^8
e^{i\alpha_{a,r}}e^{-2\pi i\ell(4-r)/9}|4-r\rangle_a.
```

The Fourier columns are orthonormal. For any angle label $\ell$, the Born probability of reading that label is $`P_a=(\sum_r\sqrt{p_{a,r}})^2/9`$. The script computes each probability exactly as a rational number, encloses each square root by adjacent multiples of $10^{-15}$, then sums and squares outward.

| Axis | Strict lower bound on $P_a$ | Strict upper bound on $P_a$ |
| --- | ---: | ---: |
| $x$ | 0.993883803 | 0.993883804 |
| $y$ | 0.993883803 | 0.993883804 |
| $z$ | 0.993896132 | 0.993896133 |

These are bounds for one explicit strategy. In particular the optimal worst-case success lies in $(0.99388,1]$. The upper endpoints in the table apply only to the displayed strategy. Whether the optimal value is one is precisely the question.

The negative controls corrupt one transform entry, flip a spin-3 phase, change its normalization, test the two-axis construction on the missing axis, and flip the first spin-4 benchmark coefficient. The verifier exits with an error if any of the tested false claims passes. Its output is in `verification_output.txt`.
