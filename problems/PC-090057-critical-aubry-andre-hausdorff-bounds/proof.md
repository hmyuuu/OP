# Lower bounds and the small-dimension exceptional sets for the critical almost Mathieu spectrum

**PC-90057 · Partial solution.** Let $\Sigma_\alpha$ be the spectrum on the whole line of

```math
 (H_\alpha f)_n=f_{n+1}+f_{n-1}+2\cos(2\pi n\alpha)f_n,
 \qquad D(\alpha)=\dim_{\rm H}\Sigma_\alpha.
```

All frequencies below are irrational and in $(0,1)$. Logs are natural unless marked otherwise. Write $`[0;a_1,a_2,\ldots]`$ for $\alpha$, with convergents $`p_k/q_k`$ starting at $0/1$. Define

```math
 L=\limsup_n n^{-1}\log q_n,\qquad
 S_n=\sum_{i=1}^n [1+\log(1+\log a_i)].
```

## Results

1. **Almost everywhere**

```math
      \quad \frac{1}{10}<\frac{133}{1323}\le D(\alpha)\le\frac12 .\quad
```

   In particular, the proposal's cuts at $r\le133/1323$ are decided. Outside one set of frequencies of Hausdorff dimension strictly below one, the same lower bound holds inside every open energy interval meeting the spectrum.
2. There is an absolute $`c_*>0`$ such that, for every irrational,

```math
   D(\alpha)\ge \liminf_n\frac{c_* S_n}{\log q_n+c_* S_n}. \tag{1}
```

   In particular $`L<\infty`$ implies $`D>0`$. This includes **every bounded-type frequency**, e.g. the golden mean. In the semiclassical sectors specified in Section 6, $D=0$ if and only if $L=\infty$.
3. **Sharp exceptional-set dimension.** In every nonempty open interval $U\subset(0,1)$,

```math
   \dim_{\rm H}\{\alpha\in U:D(\alpha)=0\}=1/2. \tag{2}
```

   The same equality holds with the further restriction $`\log q_{n+1}/\log q_n\to1`$. For $`s>0`$ put $`d_U(s)=\dim_{\rm H}\{\alpha\in U:0<D(\alpha)\le s\}`$. Then

```math
     \frac14\ \le\ \liminf_{s\downarrow0}\frac{d_U(s)-1/2}{s}
      \ \le\ \limsup_{s\downarrow0}\frac{d_U(s)-1/2}{s}<\infty . \tag{3}
```

   Thus the excess over $1/2$ has linear order. The lower estimate even uses only bounded-type frequencies. The upper estimate allows $D=0$ too.
4. For continued fractions with all tail digits in $[A,B_0 A]$ for fixed $B_0\ge1$ after a fixed odd-denominator prefix (possibly empty), the Hausdorff and both box dimensions are

```math
       \frac{2\log\log A-\log\log\log A+O(1)}{\log A}\qquad(A\to\infty).
```

   Section 7 proves this uniformly, including the constant-digit case.

These are claims of the present argument, subject to review. **They do not prove or disprove almost-everywhere constancy.** In particular (2) and (3) concern sets of Lebesgue measure zero for small $s$. No estimate here equates $D(\alpha)$ and $`D(\{1/\alpha\})`$.

### Relation to the sources and dependencies

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/965) cites [Qu and Wang, Theorem 1.1 and Remark 1.2(i)](https://arxiv.org/abs/2611.33930v1) for an unspecified positive a.e. lower bound and the conjecture, and [Becker, Jitomirskaya and Krasovsky, Theorem 1.1](https://arxiv.org/abs/1909.04429v2) for the upper bound. Their [extended Harper preprint, Theorems 1.1–1.2](https://arxiv.org/abs/2610.35822v1) gives additional measure and box estimates. The [Sturmian result of Damanik and Gorodetski](https://doi.org/10.1007/s00220-015-2331-y) uses a different potential.

We use the signed-sine model of Becker, Jitomirskaya and Krasovsky and the endpoint measure, second-solution matrix and return-window idea of Qu and Wang. We rederive the ingredients for the lower bounds. Qu and Wang's displayed choice in Sections 3–5 uses $a_{k+1}\ge2048$, $D_0=5(1+\varrho)^2$ in their Lemma 4.1, $\rho=\log(1+1/2048)\log(1+1/D_0)/40$, and exponent $`\rho/(1+\rho)<1/400000`$. This compares **the displayed proof constants** only. Here an integral identity for local solutions, separated-row estimates, and an average over all convergents give the explicit bound. Grouping many returns at one digit gives the weight in (1).

[Helffer, Liu, Qu and Zhou (2018)](https://doi.org/10.1007/s00220-018-3278-6) proved positivity on a dense set of positive Hausdorff dimension. [Avila, Last, Shamis and Zhou, Theorem 1](https://doi.org/10.1215/00127094-2023-0022) give zero dimension under $`\limsup (\log q_{n+1})/q_n>0`$, a much stronger approximation condition than the one in our examples for (2). We use the published [Helffer–Liu–Qu–Zhou semiclassical covering theorem](https://doi.org/10.1017/fms.2026.10242) as an external input in Sections 6–7, and the classical [Bonami–Bruna triangular truncation theorem](https://doi.org/10.5565/PUBLMAT_43199_10) in Section 5. Both inputs are stated in the form needed. The explicit a.e. lower bound uses neither. Basic results such as the spectral theorem and the pointwise ergodic theorem are used throughout.

## 1. The half-line model and an exact window formula

Let $b_j=2\sin(\pi j\alpha)$ and let $J$ on $\ell^2(\mathbb N_0)$ have zero diagonal and edge $b_j$ from $j-1$ to $j$. Write $\mu$ for its spectral probability measure at $e_0$.

Here is a direct check of $\mathrm{supp}\mu=\Sigma_\alpha$. On the full line let $Uf(n)=f(n-1)$, $Vf(n)=e^{i\pi(n\alpha+\theta)}f(n)$, averaging $\theta$ uniformly modulo 2. Use the pairs

```math
 (A,B)=(V^2,U),\qquad (A,B)=(-iVU,iV^{-1}U).
```

In either case $AB=e^{2\pi i\alpha}BA$. The averaged origin matrix element of $A^jB^k$ is zero except at $(0,0)$, when it is one. Indeed a shift must vanish and the power of $V$ must vanish, two independent conditions in each case. Thus $`A+B+A^*+B^*`$ has the same averaged moments and hence the same averaged measure for the two pairs. These operators are the phased almost Mathieu and the full-line signed-sine operator with edges $2\sin\pi(n\alpha+\theta)$. In either family translations shift the phase by multiples of $\alpha$, dense modulo 2, and the operators are norm continuous in phase. Each spectrum is therefore phase independent. The averaged measure has that full support, since a nonnegative continuous function with zero average diagonal at the origin has zero diagonal there at all phases, hence at every site by translation, so its positive operator vanishes. At phase zero the signed-sine operator splits at $b_0=0$, with the two halves related by reflection and alternating signs. Finally $e_0$ is cyclic for $J$ because no $b_j$ with $`j>0`$ vanishes.

Let $u,v$ be formal polynomial solutions

```math
 (J-z)u=0,\quad u_0=1,\qquad (J-z)v=e_0,\quad v_0=0 .
```

Thus $`u_1=z/b_1,\ v_1=1/b_1`$, and the subsequent recurrence is $`b_{j+1}f_{j+1}=zf_j-b_jf_{j-1}`$. We have $`u_j(J)e_0=e_j`$, so the $u_j$ are orthonormal in $L^2(\mu)$. Define

```math
 F(n)=\sum_{j=0}^{n-1} u_j(E)^2 \qquad (E\in\mathbb R).
```

The lower bounds we obtain for $F$ below are uniform in $E$.

Use the strictly lower triangular matrix (Qu–Wang, formula (3.5))

```math
 H_{ij}=\frac{(-1)^{(i-j-1)/2}}{b_{(i+j+1)/2}}
 \quad(i>j,\ i-j\text{ odd}),\qquad H_{ij}=0\ \text{otherwise},
 \qquad K=H-H^T .
```

Then $v=Hu$. Indeed $`JH-HJ=e_0e_0^T`$ entrywise. The diagonal telescopes, and for $`i-j=2d>0`$ the off-diagonal cancellation is

```math
 \frac{b_i+b_j}{b_{j+d}}=\frac{b_{i+1}+b_{j+1}}{b_{j+d+1}}=2\cos(\pi d\alpha).
```

All other entries vanish by parity or triangularity. Also $`b_j(u_{j-1}v_j-v_{j-1}u_j)=1`$ for $j\ge1$ by the recurrence.

For integers $1\le h\le Q$ let $`I=[Q-h,Q+h)`$, with integer indices understood, and use subscripts for restrictions and principal blocks. Then

```math
             u_I^T K_I^{-1} v_I=F(h). \tag{4}
```

In fact, integrating the polynomial matrix $vu^T-uv^T$ against $\mu$ gives $K$ by orthonormality. On $I$, choose the two polynomial solutions to the homogeneous interior recurrence whose central values at $(Q,Q-1)$ are $(1,0),(0,1)$. Their entries at distance $j$ outward on either side have degree at most $j$. Expand each of these solution columns in $`p=(u_0,\ldots,u_{h-1})^T`$, writing the two columns as $`L_1p,L_2p`$. The square matrix $`L'=[L_1\ L_2]`$ is invertible. Ordering rows and columns in pairs by distance and degree gives a lower block triangular matrix with nonsingular diagonal blocks, since propagation outward has nonzero leading coefficient on its own side and one lower degree from the opposite side. The same recurrence represents $`u_I,v_I`$ by these columns with their respective central values. The central Wronskian and integration yield

```math
 K_I=b_Q^{-1} L'\begin{pmatrix}0&1_h\\-1_h&0\end{pmatrix}(L')^T
```

where $1_h$ denotes the identity. Inverting and using the Wronskian again gives (4). This argument also works at the window touching site 0 since the endpoint equation there is not used for propagation.

For later use let $`0<\Delta\le1/2`$ be a lower bound for $`\|j\alpha\|_{\mathbb T}`$ for $`0<j<h`$ and let $\theta=Q\alpha-p$ with $p$ the nearest integer. Set $t=|\theta|/\Delta\le1/2$. Then

```math
          (1-4t^2) F(h)\le |b_Q|\,\|u_I\|\,\|v_I\| . \tag{5}
```

To see this, the two parity classes of $K_I$ have size $h$. Taking rows $Q-h+2i$ and columns $Q+h-1-2j$ for $`0\le i,j<h`$ gives entries $(-1)^{i+j-h}/b_{Q+i-j}$. Thus the singular values of $`b_Q K_I`$ are those of

```math
   B_{ij}=\sin(\pi\theta)/\sin(\pi(\theta+(i-j)\alpha))
```

each repeated twice. The diagonal of $B$ is one. By the partial fraction expansion $\pi\csc\pi x=\sum_{m\in\mathbb Z}(-1)^m/(x-m)$ (symmetric summation), an off-diagonal entry of its symmetric part has absolute value at most

```math
 \sum_{m\in\mathbb Z}\frac{\theta^2}{((i-j)\alpha-m)^2-\theta^2}.
```

For fixed $i$ the lifted points in the sum over $j\ne i$ are $\Delta$-separated and avoid $(-\Delta,\Delta)$, taking $\Delta\le1/2$. Thus each row sum off the diagonal is at most
$2t^2\sum_{\ell\ge1}(\ell^2-1/4)^{-1}=4t^2$ by telescoping. For a real unit vector $v$ we have $`\|Bv\|\ge v^T Bv\ge 1-4t^2`$, giving the least singular value bound. This proves (5) by (4).

### Passage to Hausdorff dimension

Write $`\delta_k=|q_k\alpha-p_k|`$ and $x_k=G^k\alpha$ for the Gauss map $`Gx=\{1/x\}`$. We use

```math
 \delta_k/\delta_{k-1}=x_k,\qquad
 \delta_{k-1}=a_{k+1}\delta_k+\delta_{k+1},\qquad
 q_k\delta_{k-1}+q_{k-1}\delta_k=1 .
```

Here $`q_{-1}=0,p_{-1}=1`$, $`q_{k+1}=a_{k+1}q_k+q_{k-1}`$ and similarly for $p_k$. The formulas follow from the determinant of consecutive convergents having absolute value one and $`\alpha=(p_k+x_kp_{k-1})/(q_k+x_k q_{k-1})`$. For $`0<j<q_k`$, $`\|j\alpha\|_{\mathbb T}\ge\delta_{k-1}`$. Indeed express $(j,m)$ in the unimodular basis $`(q_{k-1},p_{k-1}),(q_k,p_k)`$. The first coefficient is nonzero and the coefficients cannot have the same strict sign, so the two signed errors do not cancel.

In particular $`\|H_{[0,q_k)}\|\le C q_k\log(2q_k)`$ by row and column sums. In each such sum the denominator indices are distinct in $`[1,q_k)`$, their phases separated from zero and each other by $`\delta_{k-1}>1/(2q_k)`$, and $`|2\sin\pi y|\ge4\|y\|_{\mathbb T}`$. Put $z=E+i r$, $`r>0`$, $w=(J-z)^{-1}e_0$, $m=w_0$. Then $w=mu(z)+v(z)$ and $`\|w\|^2=\mathrm{Im}m/r`$. Also $`|u_j(z)|\ge|u_j(E)|`$ since $u_j$ is a real multiple of the characteristic polynomial of a real symmetric leading block, by the recurrence. Restricting to $q_k$ coordinates gives

```math
 |m|\le C q_k\log(2q_k)+\sqrt{|m|/(rF(q_k))}.
```

Consequently

```math
 \mu([E-r,E+r])\le 2r\mathrm{Im}m
 \le C'\big(r q_k\log(2q_k)+1/F(q_k)\big). \tag{6}
```

The first estimate integrates the Poisson kernel. The second uses $2ab\le a^2+b^2$.

If $`\log F(q_k)\ge \lambda_k-O_\alpha(1)`$ uniformly in $E$ for an increasing unbounded sequence $\lambda_k$, take the largest $k$ with $`r q_k\log(2q_k)e^{\lambda_k}\le1`$. Then (6) gives a uniform $`O_\alpha(e^{-\lambda_k})`$ mass bound, and

```math
 D(\alpha)\ge\liminf_{k\to\infty}
 \frac{\lambda_k}{\lambda_{k+1}+\log q_{k+1}+\log\log(2q_{k+1})}. \tag{7}
```

Indeed $\log(1/r)$ is strictly less than the denominator in (7) by maximality. For any smaller positive exponent this gives a uniform power bound in $r$, which can be summed over arbitrary small interval covers of any set of positive $\mu$-mass. This proves the local assertion too.

## 2. Two estimates for rectangular matrices

All operator norms are Euclidean. We use the classical partial fraction expansions of $\pi\csc\pi x$ and $\pi^2\csc^2\pi x$ (the second is $\sum_{m\in\mathbb Z}(x-m)^{-2}$), also obtained by logarithmic differentiation of the sine product, using $\csc x=\cot(x/2)-\cot x$ for the first.

**Separated union.** For nodes $z_i$ mutually separated modulo one by $`\eta>0`$, the matrix with entries $`\csc\pi(z_i-z_j)`$ and zero diagonal has norm at most $1/\eta$. This is the cosecant [Montgomery–Vaughan inequality](https://doi.org/10.1112/jlms/s2-8.1.73). Here is the short argument. Call the matrix $T$, and put $`c_i=\sum_{\ell\ne i}\cot\pi(z_i-z_\ell)`$. Off the diagonal,

```math
 (T^2)_{ij}=T_{ij}(c_i-c_j-2\cot\pi(z_i-z_j))
```

by the sine addition rule. The commutator with $\mathrm{diag}c$ has zero expectation on an eigenvector of the skew-Hermitian $T$. The remaining terms, including the diagonal, have absolute row sums at most $`3\max_i\sum_{j\ne i}|T_{ij}|^2\le\eta^{-2}`$ by the squared partial fractions and separation of the lifts on the real line. Testing $-T^2$ on a unit eigenvector proves the estimate. Rectangular restrictions inherit the bound.

**Widely separated rows.** Suppose rows $x_i$ are mutually separated by $8\eta$ modulo one, columns $y_j$ by $\eta$, and all cross distances are at least $\eta$, with $8\eta\le1$. Then

```math
 \left\|\left(\frac{1}{2\sin\pi(x_i-y_j)}\right)\right\|
          \le \frac{2.11}{2\pi\eta}. \tag{8}
```

We first prove the norm bound $2.11$ for the matrix $`1/(X_i-Y_j)`$ on the real line with separations $8,1,1$ respectively. Use $z=3/5$ and the smoothed entries

```math
 \int_{Y_j-1/2}^{Y_j+1/2}\frac{X_i-t}{(X_i-t)^2+z^2}\,dt.
```

The indicators of the integration cells are orthonormal. The Gram matrix of the row functions on the real line has entries $`2\pi z/((X_i-X_{i'})^2+4z^2)`$ by integrating the product (equivalently, the Fourier transform of $t/(t^2+z^2)$ is $-i\pi\mathrm{sgn}(\xi)e^{-z|\xi|}$ with angular frequency). Thus the norm of the smoothed matrix is at most

```math
 \sqrt{\pi/(2z)+4\pi z(\pi^2/6)/64}<1.68 .
```

At distance $d\ge1$ the absolute error equals

```math
 e(d)=1/d-\mathrm{atanh}\!\left(\frac d{d^2+61/100}\right).
```

Indeed integration gives the indicated hyperbolic arctangent with the sign of $`X_i-Y_j`$. The function $e$ decreases to zero, as differentiation shows using $`3(61/100)>1`$, and $e(d)\le(61/100)d^{-3}$ by $\mathrm{atanh}(v)\ge v$. For $`d<4`$ the row supports are disjoint, so the error norm is at most $`\sqrt{2\sum_{j=1}^3 e(j)^2}<0.391`$. For $d\ge4$ the row and column sums are respectively bounded by

```math
 1.22(4^{-3}+1/32),\qquad 1.22(4^{-3}+1/256)
```

by the integral test with steps 1 and 8. The geometric mean is less than $0.037$. These three estimates prove the real-line assertion.

Lift both lists by adding integers $0,\ldots,N-1$ and scale all coordinates by $1/\eta$. The assumed separations hold, including between copies. Compress the real-line matrix by the isometric embeddings which repeat each coordinate with factors $(-1)^m/\sqrt N$ on copy $m$. Its entries become

```math
 \eta\sum_{|m|<N}(1-|m|/N)\frac{(-1)^m}{x_i-y_j+m}.
```

The Cesàro limit is $`\eta\pi\csc\pi(x_i-y_j)`$, proving (8).

## 3. Explicit bounds on a return window

For all sufficiently large $k$ let

```math
 Q=q_k,\quad h=h_k=q_{k-5},\quad I=I_k=[Q-h,Q+h),\quad P=[0,Q-h).
```

Repeated substitution in the recurrence for the errors gives
$`\delta_{k-6}\ge13\delta_k`$ and $`\delta_{k-6}\ge8\delta_{k-1}`$. Thus (5) holds with left coefficient $c_0=165/169$ by taking $\Delta=\delta_{k-6}$. The block $H_{I,P}$ splits by parity into two full rectangles. After row and column signs their entries are $`1/(2\sin\pi(x_i'-y_j'))`$ with $`x_i'=(i+1)\alpha/2,\ y_j'=-j\alpha/2`$ on opposite parities. Row differences correspond to positive index gaps $`<h`$, column differences to gaps $`<Q`$, and all cross indices $(i+j+1)/2$ lie in $`[1,Q)`$. By (8),

```math
 |b_Q|\|H_{I,P}\|\le 2.11\,\delta_k/\delta_{k-1}=R_k:=2.11 x_k. \tag{9}
```

For $`L>0`$ write $`\Delta(L)=\min_{1\le d<L}\|d\alpha\|_{\mathbb T}`$ with value $1/2$ for the empty minimum. We next prove

```math
 |b_Q|\,\|H_I\|\le 1+4\pi\delta_k
       \sum_{\substack{j\ge0\\ h/2^j>1/2}}\Delta(h/2^j)^{-1}. \tag{10}
```

Here $`\|Q\alpha\|_{\mathbb T}=\delta_k`$ is the smallest phase distance among the denominator indices in $I$, since each is $Q+s$ with $`|s|<h`$ and $`\delta_{k-6}\ge13\delta_k`$.

Bisect the interval $I$ recursively into two consecutive parts as equal as possible, stopping at singletons. At each split take the rectangle of rows in the right half and columns in the left. This partitions the strict lower triangle. At depth $j$ the parent length is at most $\lceil2L\rceil$ with $L=h/2^j$. Separate the two opposite-parity rectangles as in (9). The row nodes and the column nodes are each internally separated by $\eta=\Delta(L)$, since their nonzero index differences after halving are $`<L`$. Distinct cross indices in one rectangle also differ by $`<L`$, since the sum of the two site indices ranges over a span at most the parent length minus 2. Remove entries of cross distance $`<\eta/2`$. At most one entry per row or column is removed at that depth by separation within each node list.

The remaining rectangle, with removed entries set to zero, has norm at most $1.5/\eta$. Move each column node involved in a removed pair to the paired row node modulo one, moving it by $`<\eta/2`$ and keeping the nearest real lift. The union of distinct resulting nodes is $\eta/2$-separated. At coincidences use zero. The separated-union estimate gives norm $\le1/\eta$ for the modified matrix with the factor $1/2$ in its kernel. Integer shifts of representatives merely change signs. For the difference on the retained positions, the old and new arguments differ by at most $\eta/2$. The new column in a changed pair coincides modulo one with a row node. Therefore the absolute row sums and column sums of the difference are at most

```math
 \frac{1}{\pi\eta}\sum_{\ell\ge1}\frac{1/2}{\ell(\ell-1/2)}
   =\frac{2\log 2}{\pi\eta}<\frac{0.5}{\eta}.
```

Indeed apply the cosecant partial fractions termwise to the difference. Along a row the changed nodes correspond to distinct row nodes, and down a changed column the row nodes are distinct. Their lifts other than the excluded coincident pair have distances at least $\ell\eta$ in either direction in order. This proves the claimed rectangle bound. At one depth the rectangles have disjoint row and column sets, so their norms take a maximum.

For the removed entries fix one row or column over all depths. At depths $\ge j$ the indices $(i+j'+1)/2$ of those entries lie in a one-sided strip of span $`<L`$ next to that fixed index, since $`i>j'`$ and both indices belong to its depth- $j$ parent. They are distinct. Hence the second largest absolute entry from these depths is at most $1/(2\Delta(L))$, because at most one phase can lie at distance $`<\Delta(L)/2`$ from zero. In the entire list the entry of rank $j+2$ in decreasing size is bounded by this same quantity, since at most $j$ entries come from coarser depths. The largest is at most $1/|b_Q|$. This bounds both absolute row and column sums of the removed matrix. Adding the retained estimates over depths and using $`|b_Q|\le2\pi\delta_k`$ proves (10).

For $`q_{i-1}< L\le q_i`$ one has $\Delta(L)=\delta_{i-1}$ (an empty range causes no problem). The number of dyadic $L$ in this range is at most
$`\lceil\log_2(a_i+1)\rceil=g(a_i)`$, where $g(a)=1+\lfloor\log_2 a\rfloor$. There is at most one final $L\in(1/2,1]$. We may therefore use

```math
 |b_Q|\,\|H_I\|\le M_k:=1+4\pi\left(2\delta_k+
       \sum_{i=1}^{k-5}g(a_i)\prod_{j=i}^k x_j\right). \tag{11}
```

## 4. Averaging the growth

Let $`Y_k=F(q_k+h_k)`$, $`P_k=\log Y_k`$, $`d_k=P_k-P_{k-1}\ge0`$ and $`b=P_{k-1}-P_{k-6}`$. The recurrence for $q_k$ shows $`q_{k-1}+h_{k-1}\le q_k-h_k`$ and $`q_{k-6}+h_{k-6}\le h_k`$. In particular the windows are disjoint. By (5), (9), (11) and $v=Hu$,

```math
 c_0 e^{-b}\le M_k y^2+R_k yz,\quad
 y=\|u_{I_k}\|/\sqrt{Y_{k-1}},\quad z=\|u_P\|/\sqrt{Y_{k-1}},\quad
 z\ge1,\quad y^2+z^2=e^{d_k}.
```

If $`e^{d_k}<2`$ then $y^2\le e^{d_k}-1$ and $yz\le\sqrt{e^{d_k}-1}$, since $z^2(e^{d_k}-z^2)$ decreases for $z^2\ge1$. If $e^{d_k}\ge2$, the term $`M_k(e^{d_k}-1)`$ alone dominates $c_0$. Thus with

```math
 A=5^5/6^6,\qquad B=(11/12)^6/\sqrt{11}
```

we get

```math
 b+6d_k\ge \log\frac{c_0}{A M_k+B R_k}. \tag{12}
```

Here $A,B$ are the respective maxima of $t/(1+t)^6$ and $\sqrt t/(1+t)^6$ for $t\ge0$. In summing (12) through $k=n$, the left side is at most $11P_n$, since $b$ is the sum of five previous increments.

We give details of a bound on the right side that uses only one-dimensional Gauss averages. Write $\nu(dx)=dx/((1+x)\log 2)$ and use the transfer operator

```math
 \mathcal P f(x)=\sum_{a=1}^\infty
       \frac{1+x}{(a+x)(a+x+1)} f(1/(a+x)).
```

Change of variables on each branch gives $`\int f\cdot(v\circ G)\,d\nu=\int v\,\mathcal P f\,d\nu`$, and $\mathcal P 1=1$. For completeness, ergodicity follows since $G^n$ maps each digit cylinder of depth $n$ onto the irrational interval with inverse derivative in absolute value $`(q_n+xq_{n-1})^{-2}`$. This has distortion at most four. An invariant set of positive measure has a Lebesgue density point, so its relative Lebesgue measure tends to one in the shrinking cylinders there. Bounded distortion and invariance force its complement to be null on the full interval. The ergodic theorem thus applies also for Lebesgue-a.e. starting point. Moreover $`\delta_{n-1}=\prod_{j=0}^{n-1}x_j`$ lies between $1/(2q_n)$ and $1/q_n$. Expanding $1/(1+x)$ in the integral of $-\log x$ gives

```math
 n^{-1}\log q_n\longrightarrow \frac{\pi^2}{12\log 2}<1.19 . \tag{13}
```

Let $w(x)=(1+3x/20)/(1+x)$, $f(x)=g(\lfloor 1/x\rfloor)$ on irrationals, and $\iota(x)=x$. We use the certified estimates

```math
 \mathcal P f\le2.55,\qquad \mathcal P\iota\le0.66w,\qquad
 \mathcal P(\iota w)\le0.405w . \tag{14}
```

Indeed $\mathcal P f=1+\sum_{j\ge1}(1+x)/(2^j+x)$, bounded at $x=1$ (sum ten terms and bound the tail by $2/2^{10}$). For the other two ratios the summands after extracting $(1+x)/w(x)$ are

```math
 \frac{1}{t^2(t+1)},\qquad \frac{t+3/20}{t^2(t+1)^2},\quad t=a+x,
```

both decreasing. On each of 512 equal subintervals take the prefactor at the right endpoint, the first 64 summands at the left, and add $1/(2\cdot64^2)$ inside the sum for the tail. The verifier checks these rational bounds.

For every fixed nonnegative continuous test function $V$ on $[0,1]$, almost surely

```math
 \limsup_n\frac1n\sum_{k=6}^n V(x_k)(M_k-1)
      \le\int V(x)\,x w(x)\,d\nu(x). \tag{15}
```

To prove this take a fixed lag $\ell=k-i\ge5$ in (11). Its time average without $4\pi$ equals, by the ergodic theorem started at $x_{i-1}$ and the transfer formula,

```math
 \int V(x)x\, [(\mathcal P \circ \mathcal M_{\iota})^\ell \mathcal P f](x)\,d\nu(x),
 \qquad \mathcal M_{\iota}v(x)=xv(x).
```

The bracket is bounded by $1.7(0.405)^{\ell-1}w(x)$ by (14). The discarded long lags have vanishing upper mean as the cutoff tends to infinity. Indeed $`\prod_{j=i}^k x_j\le 1/\mathrm{Fib}_{\ell+2}`$ by the error recurrence with $`\mathrm{Fib}_1=\mathrm{Fib}_2=1`$, and the time averages of $g(a_i)$ are bounded a.e. since $f$ is integrable. Also $\delta_k\to0$. Summing gives (15) since $`4\pi\cdot1.7(0.405)^4/(1-0.405)<1`$.

Set $U(x)=A(1+xw(x))+2.11 B x$. The tangent inequality for the logarithm gives

```math
 \log(A M_k+B R_k)
 \le\log U(x_k)+\frac{A}{U(x_k)}(M_k-1-x_k w(x_k)).
```

Use (15) with $V=A/U$ and the ergodic theorem. It follows that the lower mean of the right side of (12) is at least

```math
 \mathcal G=\frac1{\log 2}\int_0^1
       \log\left(\frac{165}{169 U(x)}\right)\frac{dx}{1+x}
         >1.471 . \tag{16}
```

The integrand is positive and decreasing because $xw(x)$ increases and $`U(1)<165/169`$. The verifier uses the right Riemann sum on 512 equal pieces. It bounds $\sqrt{11}$ below by integer square root after scaling by $10^{14}$, and uses
$\log y=2\sum_{j\ge0}v^{2j+1}/(2j+1)$ with $v=(y-1)/(y+1)$ after dividing out powers of two to reach $`1\le y<2`$. All omitted terms are nonnegative. For the upper bound on $\log 2$ the tail after 18 terms is at most $2(1/3)^{37}/(37(1-1/9))$.

Now $11P_n$ dominates the sum in (12), so for almost every $\alpha$, uniformly in real $E$,
$`\log F(q_n)\ge P_{n-1}\ge0.133 n-O_\alpha(1)`$. Uniformity holds since the entire right side of (12) is independent of $E$. Equations (7) and (13) give $D\ge0.133/(1.19+0.133)=133/1323$. This uses (7) only at convergent lengths, so no estimates of periodic spectral band widths are involved.

### 4.1. The exceptional set for the explicit bound has dimension strictly below one

In fact

```math
 \dim_{\rm H}\{\alpha:D(\alpha)<133/1323\}<1 .
```

Here is a proof to account for the distinction between an exceptional null set and one of dimension less than one.

First let $f$ be nonnegative and continuous on the irrational interval in its relative topology, with $f(x)\le C(1+\log a_1(x))$. For any fixed $`\varepsilon>0`$ the set where

```math
 \left|\frac1n\sum_{j=0}^{n-1} f(G^j\alpha)-\nu(f)\right|>\varepsilon
```

infinitely often has Hausdorff dimension less than one. We also allow bounded continuous functions of either sign by adding a constant.

To prove it, for a word of length $N$ let $`Z_N^+,Z_N^-`$ be the supremum and infimum of the block average over that cylinder. Both converge to $\nu(f)$ in Lebesgue $L^1$. Indeed the oscillation of the average is bounded by the average of the oscillations of $f$ on the suffix cylinders of lengths $N,N-1,\ldots,1$ evaluated at the successive iterates. The $\nu$ integrals of these oscillations tend to zero by shrinking cylinders, continuity and domination by $2C(1+\log a_1)$. Use invariance and Cesàro averaging. The average itself converges in $L^1$ by the ergodic theorem (also in $L^2$ here), and the two reference densities are bounded relative to each other.

Fix $N$ so large that for every probability density at most 4 relative to Lebesgue measure the two expectations differ from $\nu(f)$ by less than $\varepsilon/4$. For the upper deviation put $W=Z_N^+-\nu(f)-\varepsilon/2$, for the lower put $W=\nu(f)-\varepsilon/2-Z_N^-$. Both have negative mean $\le-\varepsilon/4$ for every such density. For this fixed $N$ they have uniformly bounded small exponential moments of the absolute value. Indeed cylinder lengths are at most $\prod a_i^{-2}$ and $`Z_N^\pm\le C(1+N^{-1}\sum_{i=1}^N\log a_i)`$. Taylor's inequality for the exponential therefore gives a fixed $`\lambda>0`$ and $`\rho<1`$ with expectation of $\exp(\lambda W)$ at most $\rho$ under all these densities.

Under Lebesgue measure, conditionally on any prefix, the density of the tail is at most 4 by the inverse derivative formula. Iteration over consecutive $N$-blocks gives
$\mathbb E\exp(\lambda\sum_{j=0}^{m-1} W\circ G^{jN})\le\rho^m$.
Thus the union of $mN$-cylinders with nonnegative sum has total length at most $\rho^m$. For arbitrary large $n$, extending the upper sum to the next block boundary or shortening the lower sum to the previous boundary preserves a deviation of at least $\varepsilon/2$ in the relevant direction, by nonnegativity and the fixed block length. So these cylinder unions cover the exceptional set in the limsup sense. Finally, over all $mN$-cylinders $I$ one has $\sum |I|^{3/4}\le(\sum_{a\ge1}a^{-3/2})^{mN}$. Hölder's inequality bounds the total cost on the selected cylinders at exponent $1-\tau/4$ by

```math
 \left[\rho^{1-\tau}\left(\sum_{a\ge1}a^{-3/2}\right)^{N\tau}\right]^m .
```

This is summable for small enough $`\tau>0`$, proving the assertion.

Apply this fact to $-\log x$ with the strict slack in (13). For (15) with $V=A/U$, one only needs finitely many tests at a fixed precision. More explicitly, the sum of all terms of lag $`>J`$ in the average on the left is at most

```math
 4\pi\|V\|_\infty\left(\frac1n\sum_{i=1}^n g(a_i)\right)
                    \sum_{\ell>J}\frac1{\mathrm{Fib}_{\ell+2}}.
```

The parenthesized mean is eventually at most $\nu(f_g)+1$, where $`f_g(x)=g(a_1(x))`$, outside an exceptional set of dimension less than one. Choose $J$ to make the display less than $0.001$. Each remaining lag is an average of

```math
 x\longmapsto f_g(x)\,V(G^{\ell+1}x)\prod_{j=1}^{\ell+1}G^j x,
```

of the required class. For an upper bound extend each nonnegative sum through $i=n$. Choose the finitely many tolerances so the total error, including the factor $4\pi$, is below $0.001$. The vanishing $\delta_k$ contribution causes no limiting error. Use the same fact for $\log(c_0/U)$ and $V(x)xw(x)$, with errors below $0.001$ each. The tangent estimate and the verified bound $`\mathcal G>1.471`$ leave a lower mean greater than $1.463$. This proves the assertion because only finitely many exceptional sets were used.

## 5. A bound for every frequency by grouping returns

We now need a uniform constant instead of the explicit average (11). We use one external analytic theorem, also used in Qu–Wang §7. By [Bonami–Bruna, Theorem 1(a) and formula (2)](https://doi.org/10.5565/PUBLMAT_43199_10), if $\psi$ is bounded on the circle then

```math
 \left\|\left(\mathbf{1}_{i\ge j+\ell}\widehat\psi(i+j)\right)_{i,j\ge0}\right\|
       \le C_{\rm BB}\|\psi\|_\infty,\qquad \ell=0,1 .
```

Only trigonometric polynomials are needed here. We give the extension and perturbation arguments since the matrices are finite and the return need not be an especially accurate convergent.

Use the same $Q=q_k$, $h=q_{k-5}$ for sufficiently large $k$, put $a=a_{k+1}$, $p=p_k$ and $M=\max(1,\lfloor a/4\rfloor)$. Write $`I_m=[mQ-h,mQ+h)`$ for $1\le m\le M$ in this section. We have $h\le Q/8$, $`m\delta_k\le\delta_{k-1}`$, and $`\delta_{k-6}\ge8\delta_{k-1}`$. In particular (5) applies at $mQ$ with $\Delta=\delta_{k-6}$ and left coefficient at least $15/16$.

**Uniform local estimate.** There is an absolute $C$ with

```math
             |b_{mQ}|\,\|H_{I_m}\|\le C . \tag{17}
```

The anti-diagonal with denominator index $mQ$ has norm at most $1/|b_{mQ}|$. For the others use the $2Q$-periodic sequence

```math
 c_s=\begin{cases}
 (2\sin(\pi sp/Q))^{-1},&Q\nmid s,\\
 0,&Q\mid s .
 \end{cases}
```

For $`0<|s|<h`$ we have

```math
 \left|1/b_{mQ+s}-(-1)^{mp}c_s\right|
       \le \frac{C}{Q\|s\alpha\|_{\mathbb T}^2}.
```

Indeed the two phases after subtracting $mp$ are $s\alpha+m(Q\alpha-p)$ and $sp/Q$. Both are within $`\delta_{k-1}<1/Q`$ of $s\alpha$ and $`\|s\alpha\|_{\mathbb T}\ge8\delta_{k-1}`$. Apply the sine difference bound and the two sine lower bounds. The sum of the right sides is $O(Q)$ by separation of the points $s\alpha$ and zero by $`\delta_{k-1}>1/(2Q)`$, since $`2h<Q`$. This bounds the error norm by row and column sums, as each such index occurs at most once per row or column.

For the rational part write $`c_s=\sum_{l=0}^{2Q-1}d_l e^{2\pi i ls/(2Q)}`$. We claim $|d_l|\le2$. Multiplying by $2i\sin(\pi sp/Q)$ gives

```math
 d_{l-p}-d_{l+p}
   =i\left(\mathbf{1}_{l=0}-\frac{1+(-1)^l}{2Q}\right)
```

with indices modulo $2Q$. The step $2p$ traverses each parity class. The total absolute variation along each cycle is at most 2, and the sum on each cycle is zero by $`c_0=c_Q=0`$. This proves the claim.

Let $F_N^{\rm Fej}$ be the nonnegative Fejér kernel with coefficients $(1-|n|/N)_+$. The polynomial $`V=2F_{4h}^{\rm Fej}-F_{2h}^{\rm Fej}`$ has coefficients one for $|n|\le 2h$. Put

```math
 \psi(t)=\sum_{l=0}^{2Q-1} d_l e^{2\pi i l(1-h)/(2Q)}V(t+l/(2Q)).
```

Then $\widehat\psi(n)=c_{n+1-h}$ for $0\le n\le2h-2$, and $`\|\psi\|_\infty\le12Q`$, since each Fejér kernel here sums to $2Q$ on a translated grid of $2Q$ points. In $I_m$ use local labels $0,\ldots,2h-1$. Pairing rows $2i+1$ with columns $2j$, or rows $2i$ with columns $2j+1$, the denominator index is $mQ+i+j+1-h$. Up to row and column signs the rational blocks are therefore the first $h$ rows and columns of the two triangular Hankel matrices in the theorem. They have norm $O(Q)$. Since $`|b_{mQ}|\le2\pi m\delta_k\le2\pi/Q`$, this proves (17).

**Successive blocks.** Partition the nonnegative sites into

```math
 B_j=[jQ-\lfloor Q/2\rfloor,(j+1)Q-\lfloor Q/2\rfloor)\cap\mathbb N_0
 \quad(j\ge0),\quad y_j=\|u_{B_j}\|,\quad T_m=\sum_{j=0}^m y_j .
```

For $0\le j\le m$ the matrix from $`B_j\cap[0,mQ-h)`$ into $I_m$ is a full rectangle on each parity pair, up to signs. Within either set of nodes the separation is at least $\delta_{k-1}$. Each cross index $t$ has $`(mQ-h)/2\le t<mQ`$. Its phase distance is at least $m\delta_k/3$, as follows.

* For $m=1$, use $`0<t<Q`$.
* For $m\ge2$ and $Q\nmid t$, the distance is at least $1/Q-m\delta_k$ by comparison with $p/Q$. Here $m\delta_k\le1/(4Q)$ because $m\le a/4$ and $`\delta_k<1/q_{k+1}`$.
* For $t=lQ$ one has $`m/3\le l<m`$, so the distance is $l\delta_k$.

Thus the separated-union estimate bounds each rectangle norm by $C/(m\delta_k)$. Since $`I_m\subset B_m`$, combining with (17) gives $`|b_{mQ}|\|v_{I_m}\|\le C T_m`$. By (5),

```math
               F(h)\le C y_m T_m\qquad (1\le m\le M). \tag{18}
```

Multiply by $1/m$ and sum. The matrix with entries $\mathbf{1}_{j\le m}/m$, $m\ge1,j\ge0$, is bounded on $\ell^2$. With weights $(j+1)^{-1/2}$, each weighted row sum is at most $4(m+1)^{-1/2}$ and each weighted column sum at most $4(j+1)^{-1/2}$ by the integral test. Weighted Cauchy–Schwarz gives the norm bound. Hence

```math
 F(h)\sum_{m=1}^M \frac1m\le C\sum_{j=0}^M y_j^2 .
```

For $a\ge4$ the blocks here all end by $q_{k+1}$, and the harmonic sum is comparable to $1+\log a$. For every $a$ we also get a strict multiplicative gain. Indeed in (18) for $m=1$ the proof uses only input sites $`<Q+h`$, so one can replace $y_1$ by $`\|u_{B_1\cap[0,Q+h)}\|`$ on both sides of the product. This restricted block is disjoint from $`[0,h)`$, and $Q+h\le q_{k+1}$. Thus

```math
 F(h)\le C\sqrt{(F(q_{k+1})-F(h))F(q_{k+1})}.
```

Combining the two estimates, $`F(q_{k+1})/F(q_{k-5})`$ is at least $1+c$ and also at least $c(1+\log a)$, with some absolute $`c>0`$. Its log is therefore at least $`c'[1+\log(1+\log a)]`$ for some $`c'>0`$ (use the second bound for large $a$ and the first on the remaining finite range).

Summing these logarithmic differences through $k=n-1$ counts each nonnegative increment of $\log F(q_j)$ at most six times. Consequently $`\log F(q_n)\ge c_* S_n-O_\alpha(1)`$ for an absolute $`c_*>0`$. Substituting in (7) gives (1), since
$`S_{n+1}-S_n\le1+\log(1+\log q_{n+1})=o(\log q_{n+1})`$. In particular $`D\ge c_* /(L+c_*)`$ for $`L<\infty`$.

## 6. Sharp estimates in frequency space

### 6.1. Upper bound for small sublevel sets

A continued-fraction cylinder of depth $n$ has length $`1/(q_n(q_n+q_{n-1}))`$, by integrating the derivative in Section 4. For $`0\le s<1/2`$ and $`\varepsilon>0`$, any $\alpha$ with $D(\alpha)\le s$ lies in infinitely many cylinders with

```math
 S_n\le T\log q_n,\qquad T=s/(c_*(1-s))+\varepsilon
```

by (1). At dimension $1/2+T$ the total cost of such level- $n$ cylinders is at most

```math
 \sum q_n^{-1} e^{-2 S_n}
 \le \left(e^{-2}\sum_{a\ge1}\frac{1}{a(1+\log a)^2}\right)^n
 \le (2e^{-2})^n .
```

The first sum may be extended to all words, and $`q_n\ge\prod_{i\le n}a_i`$. The last bound is the integral test. Summing from an arbitrarily large starting depth and then letting $\varepsilon\downarrow0$ gives

```math
 \dim_{\rm H}\{\alpha:D(\alpha)\le s\}
 \le 1/2+\frac{s}{c_*(1-s)}. \tag{19}
```

### 6.2. The spectral cover used in the opposite direction

Fix any initial word of length $m\ge1$ with $q_m$ odd. There is a threshold $A_0$ depending on that word for which the following estimates hold whenever every later $`a_j\ge A_0`$. For $`0<s<1`$ the spectrum has a nested finite interval cover with mesh tending to zero, starting at finitely many roots, such that at the step for digit $a_j$, $`j>m`$, every parent $I$ satisfies

```math
 \sum_{\text{children }J}\left(\frac{|J|}{|I|}\right)^s
   \le C s^{-1}(1+\log a_j)\,a_j^{-s}. \tag{20}
```

Here and below in this subsection $C$ is independent of the tail and $s$, but can depend on the initial word.

We detail the deduction from [Helffer, Liu, Qu and Zhou, Theorem 5.2, (1), (2-1), (2-2) and Definitions 3.1–3.5](https://arxiv.org/html/2506.03577v1) ([published version](https://doi.org/10.1017/fms.2026.10242)). In their notation take $\hat m=m$, $\hat M$ at least 2 and the largest prefix digit, choose their fixed $\epsilon$ smaller than $\varsigma/100$ and $\epsilon_0$, then take $A_0$ large enough that

```math
 h=2\pi G^{j-1}\alpha\in[2\pi/(a_j+1),2\pi/a_j]
```

is below their $h_0$ and all fixed smallness thresholds used below. Their theorem supplies the cover with at most $\kappa$ disjoint subintervals of a parent, each carrying an affine copy of a standard configuration. The union of the resulting limit sets is the full spectrum. The standard interval length lies between $2\varsigma$ and 8, so it suffices to sum powers of the standard child lengths with a fixed constant loss. The needed size estimates from their Definition 3.2 are as follows.

* The central and inner families have $O(1+|\log h|)$ intervals of lengths at most $C h$.
* The outer family has $O(h^{-1})$ intervals of lengths at most $\exp(-c/h)$ for a fixed $`c>0`$.
* A middle interval of center $v$, $M h\le |v|\le\epsilon$, has length at most $C h\exp(-c|v|/h)$. The adjacent gap on its side toward zero, with center $g$, has length at least $h/(C|\log|g||)$.

The central interval contains 0. On each side there are at least two noncentral inner intervals for $h$ sufficiently small by Definition 3.2(iv), each of length at least $h/(C|\log h|)$. All middle intervals on that side occur farther out, so $|g|\ge h/(C|\log h|)$ and $`|g|<\epsilon`$. Hence this gap length is at least $c' h/|\log h|$. Consequently in each shell $`lh\le |v|<(l+1)h`$ there are at most $C(1+|\log h|)$ middle centers, by spacing on either side. Summation over $l$ gives a bound $C h^s(1+|\log h|)/s$ using $\sum_{l\ge0}e^{-csl}\le C/s$. For the outer contribution, $h^{-1}e^{-cs/h}\le C h^s/s$, since $(s/h)^{1+s}e^{-cs/h}$ and $s^{-s}$ are bounded for $`0<s<1`$. The inner contribution fits the same bound. This proves (20) using $h\asymp1/a_j$. In particular one choice of the prefix and tail threshold works for every $s$.

Along a subsequence with $(\log q_n)/n\to\infty$, set $`T_n=\sum_{m<j\le n}\log a_j`$. Then $T_n/n\to\infty$ by $`q_n\le\prod_{i\le n}(a_i+1)`$. For fixed $`s>0`$ smaller than 1, iterating (20) bounds the log of the total level cost by

```math
 O_s(n)+(n-m)\log(1+T_n/(n-m))-sT_n
```

by concavity of $\log$. This tends to $-\infty$ along that subsequence. The covers prove $D=0$. Together with (1), this is the claimed criterion on these sectors.

### 6.3. The zero set

In any open $U$ as above choose a cylinder lying inside $U$ whose last denominator is odd. Take a sufficiently deep prefix of an irrational point in $U$, extending if necessary, since consecutive denominators are coprime. Fix this word and take an integer $A\ge A_0$. At step $m+i$ allow all integers in $`[A+i,2(A+i))`$, independently with equal probability. Every such frequency has $L=\infty$ and $`\log q_{n+1}/\log q_n\to1`$ by the product lower and upper bounds for $q_n$. Thus $D=0$ by Section 6.2.

For $j$ free digits each cylinder has probability $`P_j=\prod_{i=1}^j(A+i)^{-1}`$ and length at least

```math
       l_j=\frac1{2q_m^2}\prod_{i=1}^j(2(A+i))^{-2}.
```

These follow from the cylinder formula and $`q_{m+i}\le(a_{m+i}+1)q_{m+i-1}`$. An interval of length $r$ with $`l_{j+1}<r\le l_j`$ meets at most three level- $j$ cylinders with positive mass, since the cylinder interiors are disjoint. For each $`0<t<1/2`$, $`P_j\le C_t l_{j+1}^t`$ since $\sum_{i\le j}\log(A+i)$ grows faster than $j$. The resulting mass bound proves dimension at least $1/2$. Equation (19) now gives (2), including its restricted version.

### 6.4. Strictly positive small dimensions

Fix the same prefix. For a large real $L_0$ and integer $A=\lceil e^{L_0}\rceil$ use the alphabet $A\le a\le A^2$ at every free position. These frequencies are of bounded type and hence have $`D>0`$. By (20) the cost ratio per parent is at most

```math
             C s^{-1}(1+2\log A)A^{-s}.
```

Given any fixed $`\epsilon>0`$, set $L_0=(2+\epsilon)\log(1/s)/s$. As $s\downarrow0$ the last display tends to zero. For all sufficiently small $s$ iteration proves $D\le s$ on this alphabet.

Take $`0<\epsilon<1`$, $`t=1/2+(1-\epsilon)\log L_0/(2L_0)`$. Then

```math
 \sum_{a=A}^{A^2}(a+1)^{-2t}
   \ \ge\ \frac{(A+1)^{1-2t}-(A^2+2)^{1-2t}}{2t-1}
   \ \longrightarrow\infty .
```

The last expression is asymptotic to $`L_0^\epsilon/((1-\epsilon)\log L_0)`$. The parameter set has dimension at least $t$. Indeed give the digits independent probabilities proportional to $(a+1)^{-2t}$. A cylinder of free digits has probability at most the product of these weights for $s$ sufficiently small, and length at least $(2q_m^2)^{-1}$ times the product of $(a+1)^{-2}$. Thus its probability is at most a constant times its length to the power $t$. Stop along each branch on the first cylinder of length $\le r$. Because the alphabet is finite, the child-to-parent length ratio is bounded below, e.g. by $1/(2(A^2+1)^2)$, using the cylinder formula. The stopped cylinders have disjoint interiors and lengths comparable to $r$, so only boundedly many meet any interval of length $r$. This proves the asserted dimension bound by summing the mass estimate. Constants can depend on $s$ here.

Thus the lower limit of $(d_U(s)-1/2)/s$ is at least $(1-\epsilon)/(2(2+\epsilon))$, since $\log L_0/\log(1/s)\to1$. Letting $\epsilon\downarrow0$ and applying (19) completes (3).

## 7. Matching asymptotics in the large-digit regime

Another consequence of the same published covering theorem gives a comparison with the scale $(\log 2)/\log A$ discussed for constant digits in [Helffer–Liu–Qu–Zhou, introduction before Theorem 1.3](https://arxiv.org/html/1804.01658v1). Fix the prefix as in Section 6.2, allowing also the empty prefix since the proof of their [later Theorem 5.2](https://doi.org/10.1017/fms.2026.10242) explicitly includes $\hat m=0$. Fix $B_0\ge1$ and take all subsequent digits in $[A,B_0 A]$. Put $L_0=\log A$. Uniformly over these tails as $A\to\infty$,

```math
 \boxed{\quad
 D(\alpha)=\frac{2\log L_0-\log\log L_0+O(1)}{L_0}.
 \quad} \tag{21}
```

The same estimate holds for both box dimensions, defined by the lower and upper limits of $\log N(r)/\log(1/r)$ for the least covering number by length- $r$ intervals. In particular this applies to $[0;A,A,A,\ldots]$ for integers $A\to\infty$. The constants can depend on the fixed prefix and $B_0$.

Indeed set $`s_\pm=(2\log L_0-\log\log L_0\pm K)/L_0`$ for a fixed large $K$. By (20) each parent's cost ratio at $s_+$ is at most
$`C L_0 e^{-s_+L_0}/s_+\le C'e^{-K}<1`$ for large $A$. For each fixed $A$ the minimum relative length of a child is bounded below uniformly in the tree by a positive constant $\gamma_A$, by the lower length bound in [Lemma 3.7(1)](https://arxiv.org/html/2506.03577v1), since $h\asymp 1/A$ and $k_w\le\kappa$. Stop on first reaching length $\le r$ for $r$ smaller than all root lengths. The mesh tends to zero, so this is a finite cover. Its $s_+$ cost is bounded by the root cost, while each stopped interval has length at least $\gamma_A r$. Thus the upper box dimension is at most $s_+$.

For the lower bound put $s=s_-$. Consider one of the standard configurations in each parent, with its own parameter $h\asymp1/A$. In standard coordinates look at the positive strip $[h/s,2h/s]$. For large $A$ this lies inside the standard interval. Every child and every gap has length $\le Ch$ by [Definition 3.2(iii)–(vi)](https://arxiv.org/html/2506.03577v1). A gap is associated with the child on its side farther from zero. Hence any child or gap meeting the strip belongs to the middle family, since the associated child lies strictly between $Mh$ and $\epsilon$ for large $A$. The centers of this child and gap are between $h/(2s)$ and $3h/s$. Their absolute logarithms are between $L_0/2$ and $2L_0$. The upper bounds of Definition 3.2(vi) therefore make the length of each such piece at most $Ch/L_0$. Since the children and intervening gaps fill the strip and each child accounts for at most two pieces, at least $c L_0/s$ distinct children occur. By the **lower** bound of the same definition each such child has standard length at least

```math
              c h\, e^{-C/s}/L_0.
```

The chosen subinterval of the parent has relative length at least $\rho/\kappa$ by Definition 3.5, so these children have relative lengths at least $\gamma=c' A^{-1}e^{-C/s}/L_0$ in the parent.

Retain $N=\lfloor c L_0/s\rfloor$ of them at every step in a single root, reducing $c$ if necessary. Then

```math
  N\gamma^s\ \ge\ c''(L_0/s)e^{-sL_0}L_0^{-s}
                      \ \ge\ c'''e^K>1
```

for sufficiently large fixed $K$ and then large $A$, since $`s\sim2\log L_0/L_0`$ and $s\log L_0\to0$. Constants in these last inequalities may be chosen independently of $K$, with the threshold on $A$ depending on $K$. Give equal conditional mass to the retained children. A level- $j$ interval has mass $N^{-j}$ and length at least the root length times $\gamma^j$, hence mass at most a constant times its length to power $s$. Stopping at length $r$ again gives disjoint intervals of lengths between $\gamma r$ and $r$. Any interval of length $r$ meets at most $2+1/\gamma$ stopped intervals up to endpoints. The resulting power bound on mass proves Hausdorff dimension at least $s_-$. The nested limit belongs to the spectrum by Theorem 5.2(2-1). Together with the upper box bound this proves (21).

## Verification and scope

Run `python3 verify_all.py` with ordinary Python 3. The included `verification_output.txt` records its stdout. The verifier uses integer and rational bounds for (8), (14), (15)'s geometric sum and (16), including the final exponent conversion. It tests finite instances of the recurrence and (4) with rational sine and cosine data, rational energies and exact linear elimination. It also checks examples of the dyadic partition, the Fourier differences in (17), and multiple-return separation by integer residues. A flipped sign and an inflated numerical certificate are rejected. These checks supplement the proofs. They do not check the external theorems, the infinite arguments, or any almost-sure equality in a proof assistant.

The unknown part of PC-90057 remains the distribution of $D$ on the full-measure set. In particular the bounds above do not settle whether all cuts inside $(133/1323,1/2]$ have probability zero or one.

