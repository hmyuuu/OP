# A positive extension of all separated Ising energy moments

## Result and scope

**Yes**, for the moment problem in [Physics Commons PC-6886](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6886). There is one probability law on real tempered distributions on the plane such that, for every $n\ge1$ and every family of smooth compactly supported real functions with pairwise disjoint supports,

```math
 \mathbb E\prod_{j=1}^n\Phi(f_j)
 =\int M_n(z_1,\ldots,z_n)\prod_{j=1}^n f_j(z_j)\,d^2z_j.                 \tag{1}
```

We identify the plane with $\mathbb C$, use $d^2z$ for area, and write $\Omega=\mathbb C$ in the plane case. Products over labels include the area elements. In unit normalization $M_0=1$, the odd plane moments vanish and for even $n$

```math
 M_n=\left|\mathrm{Pf}\left[\frac{1}{z_i-z_j}\right]_{i,j=1}^n\right|^2
 \qquad (z_i\ne z_j\text{ for }i\ne j),                                     \tag{2}
```

with zero diagonal. The construction also works in $\mathcal D'(\Omega)$ for the domain kernels specified in Section 3, including fixed, free and mixed critical Ising boundaries in the setting of [Chelkak, Hongler and Izyurov, Theorems 1.2–1.3](https://arxiv.org/abs/2103.10263). A different real normalization multiplies the field by the same factor. If centering by the domain expectation is desired, subtract the deterministic one-point function from the field.

For **arbitrary** test functions all joint moments exist and define distributions on the product space. In fact each test evaluation has exponential moments of every real order. The plane covariance can be taken Euclidean invariant. The full law constructed below is nonstationary. Sections 5–6 describe the price of the extension. In particular, on each fixed nonzero test envelope the least possible high-frequency growth of the second moment is quadratic. A stationary plane field with exact dimension-one scaling in law is impossible.

The key is to separate off **all** paired copies of the singular kernel using one Gaussian field. The remaining functions are integrable after a spatial weighting. A random finite signed measure then realizes them simultaneously. Its signs have a prescribed product. After averaging over signs, a configuration of size $n$ contributes to disjoint-support moments only at positive order $n$. Coincident arguments are allowed to use the same atom more than once.

## 1. A Gaussian field for the singular pair

Write $P(x,y)=|x-y|^{-2}$. Fix $`a>0`$. Use the following bilinear forms on real Schwartz functions on $\mathbb R^2$, where $\Delta_h f(x)=f(x+h)-f(x)$.

```math
\begin{aligned}
 T_a(f,g)&=\int_0^a\iint f(x)g(y)e^{-t|x-y|^2}\,dx\,dy\,dt\\
 &\quad-\frac12\iint \frac{e^{-a|h|^2}}{|h|^2}
                 \Delta_h f(x)\Delta_h g(x)\,dx\,dh,\\
 Q_a(f,g)&=T_a(f,g)+\frac{\pi}{4a}\int\nabla f\cdot\nabla g .
\end{aligned}                                                               \tag{3}
```

Each Gaussian convolution in the first term is positive, for example by its positive Fourier transform for $`t>0`$. For the second term, integrate the gradient along the segment, square by Cauchy–Schwarz and use translation invariance of area. This gives

```math
 \frac12\iint \frac{e^{-a|h|^2}}{|h|^2}|\Delta_h f(x)|^2\,dx\,dh
 \le \frac12\int dx\int e^{-a|h|^2}\left|\frac h{|h|}\cdot\nabla f(x)\right|^2dh
 =\frac{\pi}{4a}\|\nabla f\|_2^2 .
```

Thus $`0\le Q_a(f,f)\le a\|f\|_1^2+\pi\|\nabla f\|_2^2/(4a)`$. On disjoint supports the gradient term vanishes and expanding the differences gives the kernel

```math
 (1-e^{-a|h|^2})/|h|^2+e^{-a|h|^2}/|h|^2=P(x,x+h).
```

The last term in (3) has kernel $-(\pi/4a)\Delta_x\delta(x-y)$. Its coefficient can be arbitrarily small and positive by choosing $a$.

We construct a samplewise continuous version explicitly. Take the Hilbert completion for $Q_a$ modulo zero norm. It is separable by the displayed bound and separability of $L^1\oplus L^2(\mathbb R^2;\mathbb R^2)$. Map an orthonormal basis to independent standard real normals, extending by $L^2$ limits. This gives a linear map $G_0$ to Gaussian variables with covariance $Q_a$.

For a simultaneous version, take a smooth partition of unity of integer translates $\chi_m$ supported inside $m+(-2,2)^2$, constructed by dividing translates of a nonnegative bump by their positive sum. Choose translates $\eta_m$ of a smooth cutoff in these boxes equal to one on the corresponding supports. Expand $\chi_m f$ in the box Fourier series, giving

```math
 f=\sum_{m,k\in\mathbb Z^2}c_{mk}(f)e_{mk},\qquad
 e_{mk}(x)=\eta_m(x)\exp(i\pi k\cdot(x-m)/2).
```

For every $L$, integration by parts bounds $|c_{mk}|$ by a Schwartz seminorm times $(1+|m|+|k|)^{-L}$. The seminorms of $e_{mk}$ grow only polynomially, so the series converges in Schwartz space. By (3), $`\mathbb E|G_0(e_{mk})|\le C(1+|k|)`$ using complexification. The sum of these random absolute values weighted by $(1+|m|+|k|)^{-8}$ is finite almost surely. On that single event the corresponding series with $`G_0(e_{mk})`$ defines a continuous linear functional $G$ agreeing with $G_0(f)$ in $L^2$ for each $f$. Choose conjugate versions for opposite modes. Measurability follows since the sequence of evaluations is measurable in the indicated weighted $\ell^1$ space and the series defines a continuous map from that space to the strong dual. We restrict this real Gaussian random tempered distribution to $\Omega$ by extension of compactly supported tests by zero.

## 2. Realizing an integrable remainder by a single random configuration

For a finite set $I$ of labels write $M_I$ for the target on those labels. A matching $D$ consists of disjoint unordered pairs of labels and can be empty. Write $V(D)$ for their union and $`P_D=\prod_{\{i,j\}\in D}P(z_i,z_j)`$. Define at distinct points

```math
 R_I=\sum_{D\text{ on }I}(-1)^{|D|}P_D M_{I\setminus V(D)},\qquad
 M_I=\sum_{D\text{ on }I}P_D R_{I\setminus V(D)}.                            \tag{4}
```

Indeed each nonempty combined matching cancels in the second sum after substitution by the binomial theorem. $R_\varnothing=1$. More generally the operation of summing over matchings with pair kernel $A$ composes with the operation for $B$ to give the operation for $A+B$, by coloring the pairs. No singular product on a diagonal is involved here.

Suppose a positive measurable weight $w$ with locally bounded reciprocal satisfies

```math
 I_n=\int_{\Omega^n}|R_n(z)|\prod_{j=1}^n w(z_j)\,d^2z_j
       \ \le C^n n^{5n/6}\quad(n\ge1).                                     \tag{5}
```

We prove this below. In the plane $w(z)=2/(1+|z|^2)$. Values of $R_n$ on null diagonals are immaterial.

Draw $N\ge1$ with $\Pr(N=n)=2^{-n}$. If $I_n=0$, set $J=0$ on that event. Otherwise draw an ordered tuple with density $`|R_n|\prod_j w(z_j)/I_n`$ relative to area. Given it, choose signs uniformly among the $2^{n-1}$ choices with product $\mathrm{sgn}R_n(z)$. Put

```math
 b_n=(2^n I_n/n!)^{1/n},\qquad
 J=b_n\sum_{j=1}^n \frac{\sigma_j}{w(z_j)}\,\delta_{z_j}.                   \tag{6}
```

This uses a positive probability throughout. In particular for $n=1$ the sign is prescribed. The bound $n!\ge(n/e)^n$ gives $b_n\le 2eC n^{-1/6}$. Consequently

```math
 |J(f)|\le 2eC N^{5/6}\sup_\Omega |f/w|.
```

The supremum is a continuous seminorm on the indicated test space, including Schwartz space in the plane. Since $`\sum_n2^{-n}\exp(t n^{5/6})<\infty`$ for each $t$, all claimed exponential moments follow also after adding an independent $G$.

For $m\ge1$ pairwise disjoint tests, only injections of their labels into the atoms survive in the product of $m$ evaluations. If $`m<n`$, the sign product of each injection has conditional mean zero, by flipping one used and one unused sign. If $`m>n`$ there is no injection. For $m=n$ every permutation uses the full prescribed product. Symmetry of $R_n$ makes their integrals equal, and

```math
 2^{-n} b_n^n n!/I_n=1.
```

Thus $`\mathbb E\prod_{j=1}^m J(f_j)=\int R_m\prod_j f_j`$, also when $I_m=0$. Now set

```math
                         \Phi=G+J
```

with independent summands. In expanding products, the Gaussian subproducts pair in all possible ways, as follows by differentiating the Gaussian moment generating function. On disjoint tests each pair gives $P$. The second identity of (4) proves (1).

This construction specifies the overlapping moments as well. The expected tensor powers $\mathbb E J^{\otimes m}$ are locally finite signed measures by the same bound applied to total variation on compact sets, with polynomial weights on the plane. In (3) the kernels are distributions, as seen directly by testing the difference term on a two-variable function $F$ with the combination
$F(x+h,x+h)-F(x+h,x)-F(x,x+h)+F(x,x)$, which is $O(|h|^2)$ locally. Rapid decay handles infinity for Schwartz tests. Each full moment is a finite sum of tensor products in disjoint sets of variables of these Gaussian pair kernels and the expected tensor powers of $J$. This also proves distributional extension on the whole product space.

## 3. The separated kernels used as input

We give the precise algebraic input so the extension argument can be checked independently of results on convergence from a lattice. A Pfaffian sums signed products over perfect matchings of its ordered slots. The sign is that of putting the slots into the listed pairs, with the matrix entries in that orientation. Exchanging whole pairs preserves the sign.

Give each point two consecutive slots $+,-$. In the plane use the skew matrix with like-slot entries $`1/(z_i-z_j)`$ and $`1/(\bar z_i-\bar z_j)`$ respectively, and zero unlike entries. Then $i^n$ times its Pfaffian equals (2). In fact, grouping like slots has sign $(-1)^{n(n-1)/2}$, canceled for even $n$ by $i^n$, and odd $n$ cannot be matched. This is the usual massless Majorana formula, also obtained by moving the wired half-plane boundary to infinity in the formula below. See [Giuliani, Greenblatt and Mastropietro, equations (1.8)–(1.11) and the fermionic pairing discussion](https://arxiv.org/abs/1204.4040) for the connected plane form and the normalization freedom.

For clarity the following is the entire domain input needed. It allows a finite sum

```math
 M_I=\sum_{\nu} c_\nu\, i^{|I|}
       \mathrm{Pf} F^\nu[B_\nu,\ (j+,j-)_{j\in I}].                   \tag{7}
```

Here $B_\nu$ is a fixed even list of auxiliary slots, possibly empty. The coefficients, auxiliary slots and two-slot kernels are fixed independently of $I$, with (7) normalized to one on $\varnothing$. The sum is real and symmetric. Each interior point has a local choice of signs for the two slots together such that in a common local chart the like-slot entries at $z,u$ are

```math
 \frac1{z-u}+O(1),\qquad \frac1{\bar z-\bar u}+O(1).
```

The remainders are locally bounded jointly. All other entries, including the unlike entry within a point, are bounded on interior compact sets, as are the like entries away from collision. Changing the sign of both slots of any point leaves the Pfaffian unchanged.

These specifications include the usual domain energy kernels. For example, using [Chelkak, Hongler and Izyurov, Example 3.20(i)](https://arxiv.org/abs/2103.10263) in the wired upper half-plane take the consecutive coordinates $`z_1,\bar z_1,\ldots,z_n,\bar z_n`$ and the skew Cauchy matrix of their inverse differences, multiplied at the Pfaffian level by $i^n$. Changing wired to free reverses the one-point sign and multiplies the moments by $(-1)^n$. Equivalently change the signs of the unlike contractions. Sending all $z_j$ up by the same imaginary translation makes every unlike contraction tend to zero. For a conformal bijection $\varphi:\Omega\to\Omega^\prime$ the dimension-one transformation of separated kernels is realized by testing the field on $\Omega^\prime$ against $(f/|\varphi^\prime|)\circ\varphi^{-1}$, by the area Jacobian.

For general boundaries, here is the correspondence with [Chelkak, Hongler and Izyurov](https://arxiv.org/pdf/2103.10263) in their setting of bounded finitely connected domains without point boundary components and finitely many boundary arcs.

* Their (5.9)–(5.14) and Definition 5.17 insert two consecutive fermions with factor $i/2$ for each energy. Rescaling each of these two slots by $1/\sqrt2$ gives (7). Lemma 3.17, in particular (3.13) and its proof, gives the common simple poles before rescaling with residue 2, and the regular unlike term. Different choices of lift affect both slots by the same sign. Reality follows also from Proposition 5.18.
* For standard wired/free conditions this suffices with $B$ empty. For prescribed plus, minus and free arcs, Definition 5.26 expands over finitely many subsets of fixed boundary spin marks. Terms of odd spin parity vanish. For each remaining subset the spin prefactor and the double cover are fixed. Definition 5.24 inserts a fixed list of boundary fermions, with a denominator independent of the energy points. Their boundary limits in Definition 5.15 and Remark 5.16 are taken entrywise in the Pfaffian after the specified boundary rescalings. The auxiliary entries are locally bounded in the interior by boundary continuation or the contour formula in Remark 3.26. Lemmas 5.23 and 5.25 handle the normalizing denominators. Absorbing the fixed factors into $c_\nu$ yields (7). No positivity of the individual coefficients is needed.

Only the identification of the requested separated functions uses the Ising references. We next prove (5) directly under (7).

## 4. Absolute integral estimate at simultaneous collisions

We first arrange a finite measure $\mu$, a distance $d$ and a positive slot factor $H$. Divide each bulk row and corresponding column in (7) by $H(z)$, leaving auxiliary slots unchanged. Denote the resulting moments by $`\widetilde M_I=M_I/\prod_{j\in I}H(z_j)^2`$ and put

```math
 \widetilde P(z,u)=P(z,u)/(H(z)^2 H(u)^2),\qquad
 w(z)\,d^2z=H(z)^{-2}d\mu(z).
```

By (4) the same division gives $\widetilde R_I$, and $`I_n=\int|\widetilde R_n|\,d\mu^n`$. We will use the following properties.

1. Uniformly for $`0<s\le1`$, $`\mu\{u:d(z,u)<s\}\le C_0s^2`$.
2. In the divided matrices each like-slot entry is a principal part $p(z,u)$ or $\overline{p(z,u)}$, respectively, plus a bounded remainder. Here $p$ is skew, $|p|\le 1/d$, and $|p|^2=\widetilde P$. It can depend on the summand. All other entries are bounded.

**Plane.** Take $w=2/(1+|z|^2)$, $H=\sqrt w$, $\mu=w^2d^2z$, $d(z,u)=\sqrt{w(z)w(u)}|z-u|$. These are area and chord distance on the unit sphere in stereographic coordinates. Directly, the map to the sphere is $(w\Re z,w\Im z,1-w)$, with area factor $w^2$. A cap of chord radius $s$ has height $s^2/2$ and area $\pi s^2$. Take $p=1/(H(z)H(u)(z-u))$.

**Domain.** Use Euclidean distance and $\mu=(1+|z|^2)^{-2}d^2z$ restricted to $\Omega$. Make measurable choices of the lifts in (7), using a countable cover of local charts. For each pair, up to a common symmetric sign, the two principal parts before division are $1/(z-u)$ and its conjugate. Choose the sign minimizing the sum of the absolute errors in the two entries, resolving ties by $+1$. The errors are bounded on each $K\times K$ for $K\Subset\Omega$ by a finite chart cover near the diagonal and compactness away from it. For a nested compact exhaustion $K_j$ whose interiors cover $\Omega$, let $L_j\ge1$ be increasing bounds for all those errors and regular entries on $K_j$, including entries with one auxiliary slot. At a point first in $K_j$ take $H=L_j$. Then division by $H(z)H(u)$ bounds the errors by one, and division by $H(z)$ suffices with one auxiliary slot. Take the chosen signed principal part divided by $H(z)H(u)$ for $p$. The reciprocal of $w$ is locally bounded.

**Cancellation of the double poles.** Fix $`0<\rho\le1`$. Split $`\widetilde P=P_{<}+P_{\ge}`$ by $`d<\rho`$ and $d\ge\rho$. In each divided matrix split off the near entries $`p\,\mathbf 1_{d<\rho}`$ and their conjugates, on like slots only. Call the remaining matrix $B$. Its entries are at most $C_1/\rho$ in modulus. Expand a Pfaffian by specifying a partial matching of near entries and taking the Pfaffian of $B$ on the remaining slots, with the induced sign. This follows by expanding each product in the defining formula.

A pair of vertices joined by both near entries is isolated in this expansion. Moving the two-slot vertices to the front preserves the sign since each has even size. In the order $+,-,+,-$ the like-like matching has sign $-1$. Combining it with $i^2=-1$ gives $`(-1)i^2 p\bar p\,\mathbf 1_{d<\rho}=P_{<}`$ times the expression with both vertices deleted. This argument also holds with auxiliary slots present. Grouping by the complete set of such doubles exhibits $\widetilde M$ as the unsigned matching sum for $`P_{<}`$ applied to the expansion **without** near doubles. By (4), $\widetilde R$ is therefore the matching sum for $-P_{\ge}$ applied to that latter expansion. This cancellation takes place before any absolute values or integrals.

**Integrating the remaining near graph.** Its vertices have degree at most two. At a degree-two vertex the two edges have different slot types, so all cycles are even. With doubles removed, their length is at least four. Ignoring isolated vertices, the graph consists of paths and such cycles. Each edge is bounded by $`\mathbf 1_{d<\rho}/d`$. For $1\le t\le4/3$, splitting into rings of radii $2^{-j}\rho$ and using property 1 gives

```math
 \sup_z\int_{d(z,u)<\rho} d(z,u)^{-t}\,d\mu(u)
 \le C_2\rho^{2-t},                                                       \tag{8}
```

uniformly since the geometric ratio is at most $2^{-2/3}$. A path of $r$ edges integrates to at most $\mu(\Omega)(C_2\rho)^r$ by deleting leaves. For a cycle of $r\ge4$ edges with factors $a_e\ge0$ use

```math
 \prod_e a_e\le \frac1r\sum_e \prod_{e'\ne e} a_{e'}^{r/(r-1)}
```

by the arithmetic-geometric mean inequality. Each path on the right integrates to at most $\mu(\Omega)C_2^{r-1}\rho^{r-2}$ by (8). Since $r-2\ge r/2$, the integral of any allowed near graph of $k$ edges over all $n$ vertices is bounded by $C_3^n\rho^{k/2}$. This controls nested and simultaneous collisions as well.

**Counting and the bounded Pfaffian.** For $\ell$ far pairs in (4) and $k$ remaining near edges, let $m=n-2\ell-k\ge0$. The far pairs cost at most $\rho^{-2\ell}$. The remaining matrix $B$ has $2m+q$ slots with fixed $q=|B_\nu|$. By $\mathrm{Pf}(B)^2=\det B$ and the row norm determinant bound,

```math
 |\mathrm{Pf}(B)|\le
 \left(\sqrt{2m+q}\,C_1\right)^{m+q/2}\rho^{-m}
 \le C_4^n n^{m/2}\rho^{-m}.
```

The empty Pfaffian is one. In the first bound use that each entry involving an auxiliary slot is uniformly bounded independently of $\rho$, so the $q$ auxiliary rows have norm at most $C\sqrt{2m+q}$, with no $\rho^{-1}$. The fixed polynomial factor in $n$ is absorbed in $C_4^n$.

There are at most $2^n n^\ell$ choices for the far matching and at most $2^{2n}(2n)^k$ for the partial near matching, by choosing slots and then pairing. Thus after absorbing fixed sums and the polynomial number of $(\ell,k)$ choices, the absolute integral is bounded by a constant to the $n$ times the maximum of

```math
 n^{\ell+k+m/2}\rho^{k/2-2\ell-m}
   = n^{(n+k)/2}\rho^{3k/2-n}.
```

Taking $\rho=n^{-1/3}$ gives $n^{5n/6}$ for every $k$. This proves (5) and completes existence.

## 5. Plane covariance and failure of stationarity of the full law

For (2), $`R_1=R_2=R_3=0`$. In particular, the correction has zero mean. For a spherical rotation in complex coordinates $Tz=(az+b)/(cz+d)$ represented by a unitary matrix of determinant one,

```math
 Tz-Tu=\frac{z-u}{(cz+d)(cu+d)},\qquad w(Tz)=|cz+d|^2 w(z).
```

Thus $`M_n/\prod_jw(z_j)`$ is rotation invariant on the sphere up to null sets, by factoring one multiplier per slot from the plane Pfaffian in (2). The same holds for $`R_n/\prod_jw(z_j)`$ by (4). Conditional on $N=n$ with $`I_n>0`$, the point density relative to $\mu^n$ is consequently rotation invariant, and each marginal is $\mu/(4\pi)$. Indeed averaging any rotated point uniformly over rotations gives that surface measure.

Since every such $n$ is at least four, distinct signs are pairwise uncorrelated. The weight cancels from the second moment, giving

```math
 \mathbb E\Phi(f)\Phi(g)=Q_a(f,g)+c_0\int fg,\qquad
 c_0=\frac1{4\pi}\sum_{n:I_n>0} 2^{-n} n b_n^2 <\infty .                    \tag{9}
```

This covariance is Euclidean invariant. At $(0,1,i,2+i)$ formula (2) gives $13/20$, whereas the sum over the three Gaussian pairings is $17/20$. Thus $R_4=-1/5$ there. Continuity off collisions gives $`I_4>0`$ and $`c_0>0`$. The example also rules out any purely Gaussian solution to (1) on the plane.

For translations $f_x=f(\cdot-x)$ of a nonzero compactly supported test, $`\Pr[J(f_x)\ne0]\to0`$ as $|x|\to\infty$ because $J$ has finite support almost surely. Yet its second moment is $`c_0\|f\|_2^2`$. By Cauchy–Schwarz its fourth moment tends to infinity. Independence and centered Gaussianity imply the same divergence for $\Phi(f_x)$. This makes the limitation on the full law explicit.

## 6. A sharp local obstruction for any positive extension

Take any field satisfying the problem with finite second moments, and let $K$ be its second moment distribution. Even if only sample continuity is assumed, this distribution exists. On tests supported in a fixed compact set the linear map into $L^2$ has closed graph, since convergence there has an almost surely convergent subsequence and testing is samplewise continuous. By the closed graph theorem it is continuous. The second moment bilinear form therefore has a distribution kernel. Explicitly on relatively compact coordinate boxes, expand a two-variable test in a double Fourier series and multiply the modes by cutoffs equal to one on the support projections. The bilinear form grows only polynomially on pairs of cutoff modes, whereas the coefficients decrease faster than any power, as in Section 1. The resulting continuous functional agrees on simple tensors and is unique by the same expansion. These local kernels agree on overlaps. This argument on disjoint boxes also gives $K=M_2$ off the diagonal.

By (4)–(5), $`R_2=M_2-P`$ is locally integrable. Thus $`D=K-T_a-R_2`$ is supported on the diagonal. Fix a nonzero real $\chi\in C_c^\infty(\Omega)$ and a unit vector $v$. For $f_\lambda(x)=\chi(x)e^{i\lambda v\cdot x}$ use complex linear extension of testing. Then

```math
 \mathbb E|\Phi(f_\lambda)|^2
   =p_{\chi,v}(\lambda)-2\pi\|\chi\|_2^2\log\lambda+O(1)
        \quad (\lambda\to+\infty),                                        \tag{10}
```

where $p_{\chi,v}$ is a real even polynomial. Indeed $D$ multiplied by $\chi(x)\chi(y)$ and projected to $v\cdot(x-y)$ is a distribution supported at zero. Such a distribution depends on a finite jet. To see this, take its order $r$ on a fixed neighborhood and test on a function vanishing through order $r$ at zero, multiplied by a cutoff equal to one near zero and supported at scale $\epsilon$. All derivatives up to $r$ of the product go to zero by Taylor's formula. Hence the Fourier evaluation is polynomial, real and even by reality and exchange symmetry.

The $R_2$ term and first term of (3) are bounded. In the difference term replace $`\int\chi(x+h)\chi(x)\,dx`$ by $`\|\chi\|_2^2`$ at bounded total cost, since the difference is $O(|h|^2)$ near zero. The remaining negative term is $`-\|\chi\|_2^2`$ times

```math
 \int\frac{e^{-a|h|^2}}{|h|^2}(1-\cos(\lambda v\cdot h))\,dh
 =\pi\int_a^\infty (1-e^{-\lambda^2/(4t)})\,\frac{dt}{t}
 =2\pi\log\lambda+O(1).
```

The first equality follows by integrating the Gaussian from $a$ to infinity and the second by substituting $s=\lambda^2/(4t)$ and splitting at one. This proves (10).

Nonnegativity forces an even degree at least two with positive leading coefficient, **for every** $\chi,v$. In real terms (10) is the sum of the second moments of the cosine and sine tests. A contact correction of the form $u(x)\delta(y-x)$, even with distributional $u$, contributes only a constant and cannot suffice. Our construction attains degree two. The $J$ contribution stays bounded by (6) and (3) adds precisely $`\pi\|\chi\|_2^2\lambda^2/(4a)`$ to leading order. In particular there is no positive extension with a locally uniform $o(\lambda^2)$ bound on these second moments.

There is a further symmetry obstruction on the plane. A translation invariant second moment has the form $dx\otimes U$ in coordinates $x,h=y-x$, with $U$ a distribution. Indeed translation invariance annihilates $x$ derivatives. Subtract from a test its $x$ integral times a fixed product of two unit-integral bumps in $x$. The difference is a sum of $x$ derivatives of test functions, by subtracting the first coordinate average times its bump, taking a primitive in that coordinate, and doing the same for the remaining second coordinate. Off zero $U$ equals $|h|^{-2}$. Exact dimension-one scaling would imply $U(\psi(\cdot/s))=U(\psi)$ for $`s>0`$, by applying the covariance scaling rule to two tests $s^{-1}f(\cdot/s)$ and extending by tensor density. For a radial compactly supported smooth $\psi$ equal to one near zero the difference is instead

```math
 U(\psi(\cdot/s)-\psi)=2\pi\int_0^\infty(\psi(r/s)-\psi(r))\,dr/r
 =2\pi\log s ,
```

by a lower radial cutoff and change of variables. The difference vanishes near zero so no contact can change this contradiction.

## Relation to the question and evidence

[Garban and Kupiainen, Section 1.2, Question 2 and Theorem 2.5](https://arxiv.org/abs/2502.02554) discuss the moment question and the possibility of diagonal renormalization. Their singularity theorem concerns near-critical and critical scaling limits. The motivating change-of-measure argument requires a coupling to the critical configuration and a tilt producing the near-critical law. Neither is imposed by (1). Exponential integrability here concerns smooth tests and does not assert a pairing with the indicator of the whole domain. A literal ordinary integral of $M_2$ against a repeated nonzero nonnegative test diverges. Formula (3) gives a distributional choice across the collision.

[Jiang, Theorem 1 and Remarks 1–3](https://arxiv.org/abs/1908.06704) concern total lattice energy with a logarithmic fluctuation factor and its scaling interpretation. [Cahen, Garban and Sepúlveda, introduction, item (5)](https://arxiv.org/abs/2610.02064) discuss the energy scaling question in a paper reconstructing the magnetization field. The present result settles the specified separated-moment extension problem. It gives no convergence theorem for lattice energies, reconstruction from interfaces, or conformal covariance of the extended law. The question leaves the contact terms free, and there are many solutions. For instance, one can add independent Gaussian white noise of any variance without changing (1).

## Reproducible checks

Run the standalone verifier with Python 3 and its standard library.

    python3 -B -IS -W error verify_all.py

The checks use rational arithmetic, including pairs of rationals for complex numbers. They compare the alternating sum (4) to a separately enumerated expansion with near doubles removed, test (6) by summing over sign configurations on finite sets, and check the spherical weight and the counting exponents. One additional finite model uses rational amplitudes instead of roots in (6), with probabilities adjusted by the inverse amplitude to the power of the configuration size. It checks the moment matrix for polynomials of degree at most two in five variables, including repeated labels. Its Gaussian diagonal is chosen by diagonal dominance.

There is also a direct continuum test of (3). For $f_b(x)=e^{-b|x|^2}$, $`b,c>0`$ and $r=bc/(b+c)$, completing the square gives $`\int f_b(x)f_c(x+h)\,dx=\pi e^{-r|h|^2}/(b+c)`$. At $a=1$ the first term of (3) then gives $\log((1+r)/r)$ in units of $\pi^2/(b+c)$. The difference term gives $-\log(1+r)$ using $`\int_0^\infty(e^{-u}-e^{-(1+r)u})\,du/u=\int_1^{1+r}dt/t`$, and the gradient term gives $r$. Thus

```math
 Q_1(f_b,f_c)/\pi^2 = \big(\log(1/r)+r\big)/(b+c).
```

The verifier encloses these logarithms by a power series with a geometric tail bound and certifies positivity for $`b,c\in\{1,2,4,8,16,32,64,128\}`$ after subtracting a matrix error bound. Four negative controls must be rejected, covering omission of the derivative contact, Gaussian pairing alone, reversing the prescribed product of signs and retaining near doubles. These finite checks supplement the all-order analytic proof.
