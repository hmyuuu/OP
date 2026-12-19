# Finite-energy homodyne partners for every four directions

**Partial result for PC-90384.** Every nonempty set of at most four quadrature lines admits orthogonal **Schwartz** partners exchanged by reflection. More generally, the conclusion holds for any finite set that, after deletion of one line, is projectively equivalent to a set of rational slopes. There is no arithmetic condition on the deleted line. For four distinct angles the construction costs less than $`375\pi/\min_{i<j}|\sin(\theta_i-\theta_j)|`$ per state. For the example with slopes $0,1,\infty,\pi$ both energies can be made **less than 56**.

Sections 1–3 prove existence. Section 4 gives the energy estimates. Section 5 constructs arbitrarily large finite orthonormal families in the same class of directions. Section 6 gives a separate $O(mL^2)$ sufficient budget for integer directions. Section 7 proves a limitation of the construction for generic packets.

The general question in [Fang and Hou, §5.4](https://arxiv.org/pdf/2612.01046#page=12) remains open here. The starting ingredients are the rational-direction Zak construction of [Andreys and Jaming](https://arxiv.org/abs/1501.03905), in the modular form of [Zhang and Cui, §§5–6](https://github.com/DelicateNorman/finite-energy-homodyne/blob/4a91e1fd6598535bb9f6602fe3bd450eb78c1d59/proof.md), and the triple reduction of [Carmeli et al.](https://arxiv.org/abs/1411.6874). The extra step is to use two opposite Weyl translates of the **same** packet. Their difference gives an imaginary multiplier in the exceptional representation. In the other representations they can be kept away from the original packet.

## 1. Coordinates and modular localization

Write $X_v=aQ+bP$ for $v=(a,b)^T$ and $\ell=\sqrt{2\pi}$. A nonzero scaling of $v$ just rescales the outcome. The energy is $`E(h)=\Vert Qh\Vert _2^2+\Vert Ph\Vert _2^2`$. Partners are orthonormal vectors with equal probability laws for every listed $X_v$. For $v=(\cos\theta,\sin\theta)^T$ this means equality almost everywhere of their full densities $|F_\theta h|^2$.

Work first with a nonempty list of integer representatives $`v_j=(a_j,b_j)^T`$, and one more real line $z=(c,d)^T$ distinct from all of them. Write

```math
D_j=b_jc-a_jd,\qquad L_j=|a_j|+|b_j|,\qquad
 \|y\|_{\mathbb T}=\mathrm{dist}(y,\mathbb Z).
```

All $D_j$ are nonzero. Put $W=\exp(i\ell t X_z)$ for a positive real $t$. Its action is

```math
(Wh)(x)=e^{i\ell t c(x+\ell t d/2)}h(x+\ell t d).
```

In particular $`W^{-k}X_{v_j}W^k=X_{v_j}+\ell kt D_j`$ for integer $k$.

On $[-1/2,1/2)^2$ use the unitary Zak transform

```math
(Zh)(s,u)=\sqrt{\ell}\sum_{n\in\mathbb Z}
 h(\ell(s+n)) e^{-2\pi i n u}.
```

Unitarity follows by partition and Fourier series, with the inverse given by taking the coefficients in $u$. The operators $e^{i\ell Q}, e^{i\ell P}$ multiply this transform by $e^{2\pi i s},e^{2\pi i u}$ respectively. The Weyl formula therefore sends $`e^{i\ell X_{v_j}}`$ to multiplication by

```math
(-1)^{a_j b_j} e^{2\pi i(a_j s+b_j u)}.
```

Choose a real smooth unit packet $G$ compactly supported in $(-w,w)^2$, $`0<w<1/2`$, with $G(-s,-u)=G(s,u)$. Then $h=Z^{-1}G$ is even and Schwartz. Indeed its inverse Fourier coefficients, including those of every $s$ derivative, decay faster than any power of $|n|$ by integration by parts. They vanish near every cell seam. Reflection acts by $(s,u)\mapsto(-s,-u)$.

Let $h_k=W^k h$. In the $`X_{v_j}`$ representation the full real law of $h_k$ is supported on

```math
B_{jk}=\{x\in\mathbb R:\ \|x/\ell-a_j b_j/2-ktD_j\|_{\mathbb T}\le wL_j\}. \tag{1}
```

Indeed the law of $`e^{i\ell X_{v_j}}`$ is the pushforward under $x\mapsto e^{2\pi i x/\ell}$. Its arc support for $h$ follows from the displayed multiplier, and conjugation by $W^k$ shifts the real reading. Thus disjoint arcs imply disjoint real supports even though each real support can contain infinitely many intervals.

## 2. One arbitrary extra direction

Choose $t,w$ such that

```math
\|tD_j\|_{\mathbb T}>2wL_j\quad\text{for every }j,
 \qquad
 \|2tD_{j_0}\|_{\mathbb T}>2wL_{j_0}
 \quad\text{for at least one }j_0. \tag{2}
```

For example take $`t=1/(4\max_j|D_j|)`$ and $`w=\min_j t|D_j|/(4L_j)`$. By (1) the three packets $`h_0,h_1,h_{-1}`$ are orthonormal. In every integer representation $h_0$ is disjoint from both others. Only one representation has to separate $h_1$ from $h_{-1}$.

Set

```math
f=\frac{h_0}{\sqrt2}+\frac{h_1-h_{-1}}2,
 \qquad
 g=\frac{h_0}{\sqrt2}-\frac{h_1-h_{-1}}2. \tag{3}
```

In (3) the subscripts index translates. The coefficient rows are orthonormal. Reflection fixes $h_0$ and swaps $`h_1,h_{-1}`$, so $g(x)=f(-x)$. In each integer representation the cross term between $h_0$ and $`h_1-h_{-1}`$ vanishes pointwise almost everywhere by (1)–(2). In the $X_z$ representation the two vectors are

```math
(1/\sqrt2\ \pm i\sin(\ell t x))\,h^{(z)}(x),
```

where $h^{(z)}$ denotes the representative of $h$. These multipliers have equal modulus at every real $x$. All laws agree, and the vectors are Schwartz since $W$ preserves that space.

## 3. Consequences under changes of coordinates

For $S\in SL(2,\mathbb R)$ there is a unitary $U$ with $`U^\ast X_v U=X_{Sv}`$. This follows by decomposing $S$ into proper rotations and a reciprocal dilation. The rotations are implemented by fractional Fourier operators and the dilation by a unitary change of scale. All commute with reflection and preserve Schwartz space. Thus applying $U$ to the constructed vectors gives the claim in the original coordinates. Also $`E(Uh)\le\Vert S\Vert _{\rm op}^2 E(h)`$ by the two-component transformation of $(Qh,Ph)$.

A real projective map with negative determinant taking a list to rational slopes can be composed with a sign flip of one coordinate and rescaled to determinant one. Any three distinct lines admit such a map. In a basis along the first two lines the third has two nonzero coordinates, so rescaling the axes sends it to slope one while keeping the axes fixed. Consequently every quadruple is covered. For smaller lists add distinct directions to reach four.

This includes the proposed test case. Its cross ratio, up to a rational fractional transformation, is $\pi$. Integer lines have rational cross ratios, and a rotated regular angular grid has algebraic cross ratios by removing its rotation and using roots of unity. Thus the old reductions alone do not cover this example.

## 4. Energy and a concrete certificate

Since the three packets have disjoint supports in the $j_0$ representation, their mutual oscillator form cross terms vanish as well. Rotate to the normalized direction of $`v_{j_0}`$. The oscillator form is invariant under this rotation, and multiplication by $x$ and weak differentiation preserve support in the respective closed sets. Also

```math
E(h_k)=E(h)+2\pi k^2 t^2(c^2+d^2)
```

by conjugating $Q,P$ and using evenness to eliminate both first moments. Thus

```math
E(f)=E(g)=E(h)+\pi t^2(c^2+d^2). \tag{4}
```

On the Zak side $Q$ acts by $\ell s+i\partial_u/\ell$ and $P$ by $-i\partial_s/\ell$. These formulas follow by taking Fourier coefficients and differentiating. For real $G$ this gives

```math
E(h)=2\pi\|sG\|_2^2+\frac{\|G_s\|_2^2+\|G_u\|_2^2}{2\pi}. \tag{5}
```

The same formulas and construction hold for a real even $H^1_0((-w,w)^2)$ packet extended by zero. Approximate it by real, even, normalized smooth packets supported inside the square. Equations (4)–(5) pass to the limit by form convergence, and all separation conditions are unchanged.

For $`v_1=(1,0)^T,v_2=(0,1)^T,v_3=(1,1)^T`$ and $z=(1,\pi)^T$ choose

```math
t=\frac1{1+\pi},\qquad w=\frac{1207}{10000}.
```

The three shifts modulo one are $t,t,2t$. Since $`2w<t<1/4`$, (2) holds with $j_0=2$. Use the product of two normalized copies of $p(s/w)$ on $[-w,w]$, extended by zero, where $p(y)=(1-y^2)(1-y^2/4)$. Direct integration on $[-1,1]$ gives

```math
I_0=\int p^2=\frac{313}{315},\qquad
 I_2=\int y^2p^2=\frac{89}{693},\qquad
 I_D=\int(p')^2=\frac{103}{42}.
```

Equations (4)–(5) give the common energy

```math
2\pi w^2\frac{I_2}{I_0}
 +\frac{I_D}{\pi w^2 I_0}
 +\pi t^2(1+\pi^2)<56. \tag{6}
```

For a direct check, $`3.141592653589793<\pi<3.141592653589794`$ gives $`55.927<E(f)=E(g)<55.928`$ for the polynomial packet by bounding the positive numerator and denominator of each term separately. Hence the strict bound of 56 persists for sufficiently close smooth approximants. The polynomial's extension by zero is only used in the form domain.

### A bound in the original angles

For four distinct angles put $`\mu=\min_{i<j}|\sin(\theta_i-\theta_j)|`$. The partners can be chosen Schwartz with

```math
E(f)=E(g)<375\pi/\mu. \tag{7}
```

Here is a way to control the distortion in §3. Take unit representatives $`u_1,u_2,u_3,z`$ in the original frame. Choose $p_i$ along $u_i$ so that $`p_3=p_1+p_2`$ and $`T=[p_1\ p_2]`$ has determinant one. Indeed, write $u_3$ as a linear combination of $`u_1,u_2`$, take the two summands, interchange them if needed and scale both by the same positive factor. Relabel the first two directions accordingly. With $`d_{ij}=|\det(u_i,u_j)|`$, each pair of $p_i$ has absolute determinant one, giving

```math
|p_i|^2=\frac{d_{jk}}{d_{ij}d_{ik}}\le \frac2\mu,
 \qquad \{i,j,k\}=\{1,2,3\}.
```

The inequality uses the sine addition formula, $`d_{jk}\le d_{ij}+d_{ik}`$.

Put $S=T^{-1}$. The vectors $S p_i$ are the two axes and their sum. Take integer multiples $`v_i=m_i S p_i`$ with

```math
m_i=\left\lceil\frac{1}{\sqrt{2\mu}\,|p_i|}\right\rceil,\qquad
 \frac1{\sqrt{2\mu}}\le m_i|p_i|\le\sqrt{2/\mu}.
```

For the upper bound, if $`m_i>1`$, rounding up adds less than $1/\sqrt{2\mu}$ to the target length. Use $S z$ as the fourth vector in the transformed frame. The signed shifts per unit $t$ are $`D_i=\det(S z,v_i)=m_i\det(z,p_i)`$, with $|D_i|\ge\sqrt{\mu/2}$.

Choose $t$ uniformly on $[0,5\sqrt{2/\mu}]$. For each of $`D_1,D_2,D_3,2D_1`$, the absolute product with $t$ is uniform on an interval $[0,B]$ with $B\ge5$. For $`0<e<1/2`$ the fraction with distance at most $e$ from an integer is at most $2e+e/B$. Each full period contributes $2e$, and the last fraction $r$ contributes at most $2er+e$ by intersecting $[0,r]$ with $[0,e]\cup[1-e,1]$. For $e=1/9$, the four bad fractions sum to at most $44/45$. Thus a single $t$ makes all four distances greater than $1/9$.

Use $y=(s,u)^T$, $\rho=\sqrt{\mu}/36$ and

```math
G(y)=H(S^T y),
```

where $H$ is a real even smooth unit packet compactly supported in $(-\rho,\rho)^2$. This change has Jacobian one. The support is inside the cell since $y=T^T S^T y$ and $|p_i|\sqrt2\rho\le1/18$. Furthermore

```math
|v_i\cdot y|\le m_i|p_i|\sqrt2\rho\le1/18.
```

Use this projected half-width in place of $wL_j$ in (1)–(2). The three packets separate in the first representation, and the required disjointness holds in the other two. Apply (3) and pull back by $U$ of §3. The translates now act by powers of $\exp(i\ell t X_z)$, with $z$ unit. The form orthogonality argument for (4) still applies in the original first direction. Hence each energy is $E(Uh)+\pi t^2$, where $h=Z^{-1}G$.

It remains to bound $E(Uh)$. In cell coordinates the pair $(Q,P)^T$ acts by $`\ell s e_1+(i/\ell)J\nabla_y`$, with $e_1=(1,0)^T$ and $`J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)`$. Conjugating by $U$ multiplies the pair on the left by $S^T$. The chain rule and $S^T J S=J$ exactly cancel the distortion in the derivative term. Since $G$ is real,

```math
E(Uh)=2\pi |S^T e_1|^2\|sG\|^2+\frac1{2\pi}\|\nabla H\|^2.
```

The first term is strictly below $\pi/\mu$ since $`|S^T e_1|=|p_2|`$ and $`|s|<1/2`$. The normalized product of the two Dirichlet cosines $\rho^{-1/2}\cos(\pi x/(2\rho))$ extended by zero has derivative contribution $\pi/(4\rho^2)=324\pi/\mu$. Adding $\pi t^2\le50\pi/\mu$ gives the strict bound (7) for this form-domain packet. Approximation as in §4 by smooth packets inside the same square preserves the strict inequality and exact equality of the two laws in each direction.

## 5. Arbitrarily many orthogonal partners

Fix $r\ge1$ and $M=3^r-1$. Choose $`t>0`$ so $`Mt\max_j|D_j|<1/2`$ and then $`0<2wL_j<t|D_j|`$ for all $j$, with $`w<1/2`$. Formula (1) separates all translates with $|k|\le M/2$ in every integer representation. For each sign vector $\epsilon\in\lbrace-1,1\rbrace^r$ take

```math
f_\epsilon=\prod_{q=0}^{r-1}
 \left(\frac{I}{\sqrt2}+
 \epsilon_q\frac{W^{3^q}-W^{-3^q}}2\right)h.
```

The exponents $`\sum_q k_q3^q`$ for $k_q\in\lbrace-1,0,1\rbrace$ are distinct, as follows by successive reduction modulo three. Hence the coefficient vectors in the orthonormal translates are tensor products of the two orthonormal rows in (3). Their coefficient moduli are independent of $\epsilon$, which gives identical integer-direction laws by disjointness. In the last representation each factor has squared modulus $1/2+\sin^2(3^q\ell t x)$, independent of the sign. This proves the claim for $2^r$ states, from which any smaller family may be selected.

## 6. A smaller budget for integer directions

There is a separate improvement to the sufficient budget $\pi/2+16\pi m^2 L^2$ in [Zhang and Cui, §5](https://github.com/DelicateNorman/finite-energy-homodyne/blob/4a91e1fd6598535bb9f6602fe3bd450eb78c1d59/proof.md). Suppose now that **all** $m$ directions have primitive integer representatives, and put $`L=\max(2,\max_j L_j)`$. For any prime $p$ such that their reductions omit some line in $\mathbb F_p^2$, there are $p$ orthonormal Schwartz partners, each with

```math
E<\pi p L^2+\frac{\pi}{2pL^2}. \tag{8}
```

In particular a prime $m\le p\le 2m$ works since there are $p+1$ lines. Such a prime exists by Bertrand's postulate, using $p=2$ for $m=1$. This gives the uniform bound $2\pi m L^2+\pi/(4L^2)$.

**A vector-valued Zak transform.** Write $\delta=\sqrt{2\pi/p}$, and $\mathcal W(\alpha,\beta)=\exp(i(\alpha Q+\beta P))$. For $`0\le j<p`$, $s,u\in[-1/2,1/2)$, put

```math
(\mathcal Z h)_j(s,u)=\sqrt\delta\sum_{n\in\mathbb Z}
 h(\delta(s+j+pn))e^{-2\pi i(n+j/p)u}.
```

This is unitary onto the $p$-component cell space by partition and Fourier series. For a unit vector $C\in\mathbb C^p$ take $\mathcal Z h_C=C G$, with a real smooth unit packet $G$ compactly supported in $(-w,w)^2$, $w=1/(2L)$. As before these are Schwartz, and $C\mapsto h_C$ is isometric. The coordinate operators are $\delta s+i\partial_u/\delta$ and $-i\partial_s/\delta$. Hence

```math
E(h_C)=\delta^2\|sG\|^2+\delta^{-2}(\|G_s\|^2+\|G_u\|^2).
```

The normalized product of $w^{-1/2}\cos(\pi x/(2w))$ on $[-w,w]$, extended by zero in each factor, has each derivative norm $\pi/(2w)$ and $`\Vert sG\Vert ^2<w^2`$. Its energy is strictly below (8), so real smooth approximations inside the square attain the same strict bound.

For integer $v=(a,b)^T$ direct substitution gives

```math
\mathcal Z\mathcal W(\delta v)h_C
 =e^{2\pi i(a s+b u)/p}G(s,u)A_v C,\qquad
 (A_v C)_j=e^{2\pi i a(j+b/2)/p}C_{j+b\bmod p}. \tag{9}
```

The same operator acts on general cell vectors by that scalar multiplier and matrix. In particular $\mathcal W(p\delta,0)$ and $\mathcal W(0,p\delta)$ multiply by $e^{2\pi i s}$ and $e^{2\pi i u}$.

**Why all real characteristic values are covered.** Fix a measured primitive $v=(a,b)^T$ and $\tau\in\mathbb R$. The cell support of $\mathcal W(\delta\tau v)h_C$ is shifted by $(-\tau b,\tau a)$ modulo one. This follows by conjugating the last two multipliers. For its inner product with $h_C$ to be nonzero one needs integers $l,q$ with

```math
|\tau a-l|<2w,\qquad |\tau b-q|<2w.
```

Then $`|bl-aq|<2w(|a|+|b|)\le1`$, forcing $(l,q)=k(a,b)$ with $k\in\mathbb Z$ by primitivity. Write $r=\tau-k$. For $(s,u)$ on the support of $G$, the transformed vector for $\mathcal W(\delta r v)h_C$ there is

```math
e^{(2\pi i/p)ra(s+rb/2)}G(s+rb,u-ra)C, \tag{10}
```

using zero extension of $G$. In fact the two shifted coordinates have absolute values below $3w\le1-w$. If either leaves the cell, no wrapped copy can meet the open support. Otherwise (10) follows directly by substitution in $\mathcal Z$. Now apply (9) for $kv$, since collinear Weyl operators multiply without a phase. The characteristic value $`\langle h_C,\mathcal W(\delta\tau v)h_C\rangle`$ is therefore a scalar independent of $C$ times $\langle C,A_{kv} C\rangle$. The no-overlap case was already zero.

**A common eigenbasis for the construction.** Lift a generator of a missing line to an integer vector $y$. Choose any orthonormal eigenbasis of the unitary $A_y$. From (9),

```math
A_y A_{kv}=e^{-2\pi i k\det(y,v)/p} A_{kv}A_y.
```

For $p\nmid k$ the phase differs from one, so the expectation of $A_{kv}$ in every basis vector is zero. For $p\mid k$, (9) makes $A_{kv}$ scalar. This proves equality of the characteristic functions for all real arguments in every measured direction. Fourier uniqueness gives the full laws and proves (8).

## 7. A sharp limitation for finite sums of translates of a generic packet

This section describes the scope of the construction. It imposes **no** obstruction on arbitrary finite-energy pairs.

Fix a closed square $K$ with nonempty interior inside the open Zak cell. In the Fréchet space $\mathcal E=C^\infty_K(\mathbb R^2;\mathbb C)$ of smooth complex functions supported in $K$, there is a residual set of packets $G$ with the following property. Put $h=Z^{-1}G$. If two finite complex linear combinations of $\mathcal W(\xi,\eta)h$ have identical laws in two distinct irrational slopes, they are proportional. The coefficients, real shifts and slopes may all depend on $G$. For non-unit vectors here, equality means equality of the unnormalized squared moduli.

Thus in fixed coordinates one exceptional irrational direction is sharp for this generic construction. The positive construction (1)–(3) works for **every** normalized packet on a sufficiently small square, including complex packets without symmetry, if one drops the reflection conclusion. Indeed only disjointness and the multiplier identity are needed. In particular no nonempty open set of packets admits nonproportional partners of this form for two irrational slopes.

### 7.1. Interpolation on an irrational line

Diagonalize $P+\alpha Q$ by

```math
H_\alpha h(x)=(2\pi)^{-1/2}\int e^{-ixy+i\alpha y^2/2}h(y)\,dy.
```

An irrational slope corresponds to irrational $\alpha$. For distinct real $`x_1,\ldots,x_d`$, the map $`G\mapsto ((H_\alpha Z^{-1}G)(x_j))_{j=1}^d`$ is onto $\mathbb C^d$ whenever $\alpha$ is irrational.

To see this, insert the inverse Zak formula. Up to a common nonzero factor the distribution paired with $G(s,u)$ for evaluation at $x$ is

```math
e^{i\pi\alpha s^2-i\ell xs}\,T_\alpha(u+\alpha s-x/\ell),
 \qquad T_\alpha(v)=\sum_{n\in\mathbb Z} e^{i\pi\alpha n^2}e^{2\pi i n v}.
```

The series defines a periodic distribution by boundedness of its coefficients. Pairing against a smooth packet recovers the integral by rapid decay of the Fourier coefficients in $u$. Its support is all of $\mathbb R$. In fact it is nonzero by its constant coefficient, and reindexing gives

```math
T_\alpha(v+\alpha)=e^{-i\pi\alpha-2\pi i v}T_\alpha(v).
```

The closed support is invariant under both $1$ and $\alpha$. Now change variables to $(s,v)=(s,u+\alpha s)$ and restrict to any open product rectangle in the image of the interior of $K$. After canceling the common quadratic phase, any dependence would be a sum of distinct exponentials in $s$ with distributional coefficients in $v$. Test first in $v$ and use independence of the exponentials on the $s$ interval. Each coefficient must vanish on the $v$ interval, impossible for a nonzero multiple of a translate of $T_\alpha$. This proves surjectivity.

### 7.2. Simultaneous exclusion of nontrivial quadratic identities

We give the parameter argument because testing countably many chosen shifts would leave a gap. Write $H=H_\alpha Z^{-1}G$. In this representation a translate is

```math
H_\alpha\mathcal W(\xi,\eta)h(x)
   =e^{i\eta(x-b/2)} H(x-b),\qquad b=\xi-\alpha\eta.
```

Group a pair of sums according to their distinct shifts $`b_1,\ldots,b_d`$. They take the form

```math
\sum_j A_j(x)H(x-b_j),\qquad \sum_j B_j(x)H(x-b_j),
```

where the $`A_j,B_j`$ are finite exponential polynomials with real frequencies. With $`Y=(H(x-b_j))_{j=1}^d`$, equality of intensities reads

```math
Y^* M(x)Y=0,\qquad M_{jk}(x)=\overline{A_j(x)}A_k(x)-\overline{B_j(x)}B_k(x).
```

It holds everywhere if it holds almost everywhere, by continuity. We show that generically it forces $M\equiv0$ for every such choice with irrational $\alpha$.

Fix the numbers of shifts and terms, including the possibility of empty sums. The parameters $\lambda$ consisting of $\alpha$, the shifts, frequencies and real and imaginary coefficient parts lie in a finite-dimensional real space of dimension $D$. Take a parameter point with irrational $\alpha$, distinct shifts and $M\not\equiv0$. Pick $`R>D`$ sample points $x_i$ with $M(x_i)\ne0$ and all $Rd$ shifted arguments distinct. This is possible by avoiding finitely many differences at each step. For each $i$ choose a real direction in $\mathbb C^d$ (viewed as $\mathbb R^{2d}$) along which the Hermitian quadratic form is nonzero. By §7.1 there are $Rd$ fixed complex packet perturbations whose simultaneous evaluation matrix at these arguments is invertible.

All these properties except irrationality persist on an open neighborhood in parameter space. Evaluations depend smoothly on the parameters, since the inverse Zak map on $\mathcal E$ is continuous into Schwartz space by the Fourier coefficient estimates, and the chirp integral can be differentiated there. Take a countable cover of the parameter points in question by compact balls each contained in such a neighborhood, retaining the corresponding samples, perturbations and directions. This is possible by a countable Euclidean basis.

For one such ball, packets for which no parameter in the ball satisfies all $R$ sample equations form an open set by compactness and joint continuity. To prove density, start at any packet and vary the complex coefficients of its $Rd$ perturbations, giving $N=2Rd$ real variables. For each parameter in the neighborhood the map from these variables to the $R$ vectors $Y_i$ of samples is invertible affine. Thus we may use $`(\lambda,Y_1,\ldots,Y_R)`$ as smooth coordinates. Each equation $`q_i=Y_i^\astM(x_i)Y_i=0`$ involves only its own sample block and the parameters. Let $t_i$ be a real coordinate along the chosen direction in that block, so $`\partial_{t_i}^2 q_i\ne0`$.

At any simultaneous zero, use $q_i=0$ if $`\partial_{t_i}q_i\ne0`$, and otherwise use the weaker equation $`\partial_{t_i}q_i=0`$. For each of the finitely many choices, the resulting equations have diagonal invertible Jacobian in the $t_i$ on the corresponding open regular locus. By the implicit function theorem the simultaneous zeros are covered by countably many smooth charts of dimension $`D+N-R<N`$. Their projections back to the $N$ perturbation variables have Lebesgue measure zero, since smooth maps are locally Lipschitz. Arbitrarily small perturbations therefore avoid all these parameters. This proves density. Baire's theorem applied to all balls and all term counts proves the asserted generic implication.

### 7.3. Two lines force proportionality

Fix such a packet and two distinct irrational parameters $\alpha,\beta$. Expand the finite union of displacements uniquely in coordinates

```math
(\xi,\eta)=s_j(\alpha,1)+t_k(\beta,1)
```

with increasingly ordered lists of distinct $s_j$ and $t_k$. Let $`F_{jk},G_{jk}`$ now denote the two coefficient arrays, filling absent entries by zero and merging repeated displacements. Assume the first array is nonzero, and discard rows and columns absent from both.

For $H_\alpha$, each column $k$ gives one shift $(\beta-\alpha)t_k$ and distinct frequencies $`s_j+t_k`$ within the column, with fixed nonzero phase factors common to the two arrays at each entry. For $H_\beta$ the same holds with rows and columns interchanged. By §7.2 both Hermitian matrices vanish. Thus the two vectors of column polynomials are pointwise proportional wherever nonzero and all their two-by-two minors vanish identically. The same holds for the row polynomials. The diagonal equalities and independence of distinct frequencies show that the two arrays occupy the same rows and the same columns.

Subtract a scalar multiple of the first array from the second, chosen to cancel the top occupied $s_j$ in a particular column of the first. Call the result $B$. All the minor identities remain true. Suppose $B\ne0$. The identities force $B$ to occupy every column occupied by the first array and conversely. Indeed a product of two nonzero exponential polynomials cannot vanish identically, so a column missing on just one side contradicts a minor with a nonzero column on that side. Likewise the occupied rows coincide.

Let $u_k$ and $v_k$ be the largest occupied $s_j$ in column $k$ of the first array and of $B$, respectively. In a product of exponential polynomials the largest frequency is the sum of the largest frequencies, with a nonzero coefficient. The column minors give $`u_k+v_l=u_l+v_k`$ for all $k,l$, since the $`t_k+t_l`$ cancel. Thus $`u_k-v_k`$ is constant. The occupied rows coincide, so $`\max_k u_k=\max_k v_k`$ and the constant is zero. This contradicts cancellation in the chosen column. Therefore $B=0$, proving proportionality.

For example, every four-element subset of the slopes $0,1,\infty,\pi,\pi^2$ has transcendental cross ratio. Replace $\pi$ by an indeterminate $X$. All five cross ratios are rational functions over $\mathbb Q$ taking distinct values at $X=2$ and $X=3$ for each fixed subset. If one took an algebraic value at $\pi$, clearing denominators would yield a nonzero polynomial over the algebraic numbers vanishing at $\pi$. Hence every projective frame leaves at least two irrational slopes.

This example falls outside §§1–3. Section 7 excludes finite combinations of translates of a generic packet in any chosen frame for this example. Special packets and other constructions remain possible. In particular the five-line existence problem and the universal finite-energy assertion are unresolved by this argument.

## 8. Verification

Run from the directory containing this note.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > verification_output.txt
```

The standalone script uses the Python standard library. It bounds $\pi$ with Machin's identity and alternating-series remainders, integrates the polynomial packet over the rationals, and checks the support margins and energy in §4. It verifies Gram matrices and all Laurent coefficients of the exceptional intensities for two, four and eight states over $\mathbb Q(\sqrt2)$. It checks the constants in (7), the geometry of 140 choices of a quadruple with a distinguished line, and the finite matrices in §6 for $p=2,7$. For §7 it tests the five rational functions, the phase identities and the leading-frequency argument on all pairs of nonempty three-by-three supports.

The three controls deliberately widen the packet, change one translate sign and choose a measured residue line. Each must be rejected for the specified reason. The output records exact finite checks. The operator identities, regularity, continuum statements, Baire argument and arbitrary-size quantifiers rely on the proofs above.
