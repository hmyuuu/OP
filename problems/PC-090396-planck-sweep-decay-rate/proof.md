# The exponential rate of the finite-band Planck sweep (PC-90396)

## Result and comparison

Let $P:L^2([1/10,1],dx)\to L^2([1,6/5],dt)$ have kernel

```math
 p(t,x)=x^3\left(\frac{1}{e^{2\pi x/t}-1}-\frac{1}{e^{2\pi x}-1}\right).
```

Write $\sigma_n$ for its singular values in decreasing order, starting at one. With the **parameter** convention

```math
 K(v)=\int_0^{\pi/2}\frac{du}{\sqrt{1-v\sin^2 u}},
 \qquad v=\frac{1089}{7250},\qquad
 G=\pi\frac{K(1-v)}{K(v)},
```

the answer is

```math
 \boxed{\displaystyle \lim_{n\to\infty}\frac{1}{n}\log\frac{\sigma_1}{\sigma_n}
      =G=4.58819067861868912443\ldots .}
```

In fact there are $`0<c_1<c_2<\infty`$ such that

```math
                 c_1 e^{-Gn}\le \sigma_n\le c_2 e^{-Gn}
                 \qquad(n\ge 1).                                      \tag{1}
```

We use $\asymp$ for such two-sided bounds by constant multiples. These bounds allow fluctuations of consecutive ratios.

The [proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3415) and their [pinned proof, §§3–11](https://github.com/DelicateNorman/thermal-sweep-resolution/blob/512507e43d17990963198ff715f78ec11d413b5b/proof.md) give the reduction to a sum of dilations, the one-pair rate $G_1=G$, and bounds from $4.56975159\ldots$ to $4.94617091\ldots$ on the full lower and upper rates. We use their reduction and prove that the **full** operator has rate $G_1$ at the stated positive cutoff.

The key is to apply the dilations on an intermediate complex domain. Its boundary is a level curve for the two intervals, and its interior contains zero. All the dilations from the higher poles send the closed domain strictly inside it. In suitable coordinates this places an identity plus a compact operator **between** two diagonal exponential factors. We give the geometry explicitly, then prove the singular value comparison with the endpoint weights included.

## 1. Reduction and a matrix estimate

Put $b=1/100$, $d=36/25$, $E=[-d,-1]$, $F=[b,1]$. Use Lebesgue measures $dy,ds$ on these intervals. For $h\in L^2(E)$ define

```math
 Ch(z)=\int_E\frac{h(y)}{z-y}\,dy\quad (z\notin E),\qquad
 Sh(s)=\sum_{m\ge 1}m^{-2}Ch(s/m^2),\qquad s\in F.
```

Since $s/m^2-y\ge1$, the kernel series for $S$ converges uniformly. Both $S$ and $P$ are compact by continuity of their kernels on compact rectangles. For $`u>0`$,

```math
 \frac1{e^{2\pi u}-1}
 =\frac1{2\pi u}-\frac12+\frac{u}{\pi}\sum_{m\ge1}\frac1{u^2+m^2}.
```

For example, the cosine series of $\cosh(u v)$ on $[0,\pi]$ has constant term $\sinh(\pi u)/(\pi u)$ and coefficients $2u(-1)^m\sinh(\pi u)/(\pi(u^2+m^2))$ by integration. It converges absolutely, and evaluation at $\pi$ gives the identity. Substituting $u=x/t$ and $u=x$ leaves the rank-at-most-two kernel

```math
 \frac{x^2(t-1)}{2\pi}-\frac{x^4}{\pi}\sum_{m\ge1}\frac{1}{x^2+m^2}
```

in addition to $(x^4/\pi)\sum_{m\ge1} t/(x^2+m^2t^2)$. Thus, up to rank two,

```math
 (P^*g)(x)=\frac{x^4}{2\pi}(Sh)(x^2),\qquad h(y)=g(\sqrt{-y}).
```

Indeed $`dy=-2t\,dt`$ for $y=-t^2$ and $m^{-2}/(x^2/m^2-y)=1/(x^2+m^2t^2)$. Both changes of variable and the displayed multiplier are bounded isomorphisms on the respective spaces since the windows stay away from zero. Taking the adjoint preserves singular values.

We use the following basic singular value facts. For compact operators between Hilbert spaces, $s_n(A)$ is the infimum of $`\|A-B\|`$ over ranks below $n$, by truncating the singular expansion and testing on the first $n$ right singular vectors. This gives $`s_n(LAR)\le\|L\|\|R\|s_n(A)`$ and $`s_{n+q}(A+B)\le s_n(A)`$ for $\mathrm{rank} B\le q$, also with $A+B$ and $A$ interchanged. In particular, bounded isomorphisms and fixed finite-rank changes preserve $s_n\asymp e^{-Gn}$. It suffices to prove (1) for $S$.

**Diagonal factor lemma.** On $\ell^2$ indexed by $k=1,2,\ldots$, put $D_\lambda=\mathrm{diag}(e^{-\lambda k})$. Let $`X=X_0+K_0`$ be bounded with $K_0$ compact. Suppose the leading $n$ by $n$ blocks of $X_0$ are invertible with uniformly bounded inverses. Then for $`\alpha,\beta>0`$,

```math
             s_n(D_\alpha X D_\beta)\asymp e^{-(\alpha+\beta)n}.           \tag{2}
```

Indeed, subtract a finite-rank approximation to $K_0$ leaving norm less than half the reciprocal of the uniform inverse bound. This only changes the product by finite rank. The leading blocks of the resulting $X$ now have uniformly bounded inverses by the geometric series. The leading $n$ by $n$ block of the product has least singular value at least a fixed positive multiple of $e^{-(\alpha+\beta)n}$, giving the lower estimate by compression.

For the upper estimate, split $X$ after coordinate $n$ into blocks $X_{ij}$, $`i,j\in\{1,2\}`$. Replace $X_{22}$ by $`X_{21}X_{11}^{-1}X_{12}`$. The result factors through the first $n$ coordinates, since its bottom block row is $`X_{21}X_{11}^{-1}`$ times the top row. The change has uniformly bounded norm and is supported on the last block. After multiplication on both sides by the diagonal factors the error is $O(e^{-(\alpha+\beta)(n+1)})$, proving (2).

## 2. Rectangle coordinates

Define

```math
 Q(z)=(z+d)(z+1)(z-b)(z-1),\quad
 I=\int_b^1\frac{ds}{\sqrt{|Q(s)|}},\qquad
 J=\int_{-1}^{b}\frac{ds}{\sqrt{Q(s)}}.
```

We will check $G=\pi J/I$ in §6. In the upper half-plane take $\sqrt Q$ positive just above the real axis to the right of $1$, using the product of the four principal square roots. Set

```math
          L(z)=\int_1^z\frac{du}{\sqrt{Q(u)}},\qquad
          \xi(z)=\frac{\pi}{I}L(z).
```

The map $L$ takes the upper half-plane conformally onto the rectangle $(0,J)+i(0,I)$. Here are details. Its continuous boundary values at $1,b,-1$ are $0,iI,J+iI$ by the successive phases of the square root. On $E$ the root is $-i\sqrt{|Q|}$ and to the left of $E$ it is positive. Both real ends at infinity give the same value $c$, since the derivative is $O(|z|^{-2})$ on large semicircles. Hence $L(-d)=J$ and $`0<c<J`$. Each side is traced monotonically, with infinity mapping to the interior of the real side. The primitive is continuous up to the corners by square-root integrability. The boundary is therefore a homeomorphism onto the rectangle boundary with positive orientation. The argument principle gives one preimage inside for every interior point and none for exterior points (one can first map the half-plane to a disk and use concentric circles approaching its boundary).

Write $H=\mathrm{Re}L$ above the real line and extend it evenly by conjugation below. Thus $H$ is continuous on the sphere, harmonic off $E\cup F$ by reflection, equal to $0$ on $F$, $J$ on $E$ and $c$ at infinity. For $`0<\tau<c`$, let

```math
             \Omega_\tau=\{z:H(z)<\tau\}.
```

It is a bounded domain containing $F$. Its boundary consists of the inverse image of the vertical segment at real part $\tau$ and the reflected arc. They join in the real gap and to the right of $1$.

Parameterize the two slits by the upper boundary values

```math
          \xi(s(\theta))=i\theta,\qquad
          \xi(y(\theta))=G+i\theta,\qquad 0\le\theta\le\pi .
```

Here $s$ runs from $1$ to $b$ and $y$ from $-d$ to $-1$. We shall use

```math
        |s'(\theta)|\asymp \sin\theta,\qquad |y'(\theta)|\asymp\sin\theta.       \tag{3}
```

In each case the absolute derivative is $(I/\pi)\sqrt{|Q|}$ evaluated on the slit. Distance to a simple endpoint is comparable to squared angular distance from that endpoint, by integration of the inverse square root. In the interior the derivatives never vanish, proving (3).

## 3. A level curve closed under inward scaling

We prove

```math
 \tau=\frac13<c,\qquad
 \lambda\overline{\Omega_\tau}\subset\Omega_\tau
                     \quad (0\le\lambda<1).                              \tag{4}
```

The specific endpoints matter here. Write $A=143/100$, $D=9/625$, so that

```math
 Q(z)=z^4+A z^3-\frac{634}{625}z^2-Az+D.
```

For $z=x+iv_0$ in the upper half-plane with $r=|z|$,

```math
 \frac{\mathrm{Im}(Q(z)/z^2)}{v_0}
          = A(1+r^{-2})+2x(1-D/r^4).
```

This is positive throughout $\ell\le r\le R$, where $\ell=1/40$ and $R=6/5$. Indeed,

```math
                   A(r^3+r)>2|r^4-D|.
```

For $r^4\le D$ use $`A\ell>2D`$. For $r^4\ge D$ use the increasing function $2r^3/(1+r^2)$ and its value at $R$, which is less than $A$.

Consequently $\sqrt{Q(z)}/z$ lies in the first quadrant there. The choice follows by continuity from the positive real axis at $`1<r<R`$, since its square stays in the upper half-plane. For $z=r e^{i\phi}$, $`0<\phi<\pi`$, this implies

```math
 \partial_{\log r}H=\mathrm{Re}\frac{z}{\sqrt{Q(z)}}>0,\qquad
 \partial_\phi H=-\mathrm{Im}\frac{z}{\sqrt{Q(z)}}>0 .
```

Thus the maximum on the inner circle occurs at $-\ell$ and the minimum on the outer circle at $R$. Bounding the three nonsingular factors in the respective real integrals gives

```math
 \begin{aligned}
 H(-\ell)&\le\frac{2\sqrt{b+\ell}}{\sqrt{(d-\ell)(1-\ell)(1-b)}}<\frac13,\\
 H(R)&\ge\frac{2\sqrt{R-1}}{\sqrt{(d+R)(1+R)(R-b)}}>\frac13 .
 \end{aligned}                                                           \tag{5}
```

In particular $`c>H(R)`$. By the maximum principle the whole closed inner disk has $`H<1/3`$, using $H=0$ on the portion of $F$ inside. The minimum principle outside the outer circle gives $`H>1/3`$, since $`J>c>1/3`$ on $E$ and $H(\infty)=c$. Every nonreal ray therefore crosses this level exactly once, increasing strictly through it. The positive real ray crosses to the right of $1$, and the negative ray crosses in the gap, by the real boundary values in §2. Hence on each ray the sublevel set starts at zero and ends at the unique crossing, which belongs to its closure. This proves (4) and $`\overline{\Omega_\tau}=\{H\le\tau\}`$.

By compactness there is also a $\tau'$ with $`\tau<\tau'<c`$ such that

```math
 \{\lambda z: z\in\overline{\Omega_{\tau'}},\ 0\le\lambda\le 1/4\}
             \ \text{is a compact subset of }\Omega_\tau.                \tag{6}
```

Indeed, a sequence violating inclusion as $\tau'\downarrow\tau$ has a subsequence limiting to a violation of (4). The sets of points stay bounded since one may start below $c$.

## 4. Analytic functions on the intermediate domain

Set $\alpha=\pi\tau/I$ and $`\beta=G-\alpha>0`$. Define

```math
                   p_k(z)=\cosh(k\xi(z)),\quad k=0,1,\ldots .
```

These functions extend holomorphically to the sphere minus $E$. In fact on $F$ they are $\cos(k\theta)$, in the gap the imaginary part of $\xi$ is $\pi$, and on the two exterior real intervals $\xi$ is real. Hence reflection gives the continuation, with the isolated bounded points at $b,1,\infty$ removable. Also

```math
           |p_k(z)|\le e^{k\pi H(z)/I}\qquad(z\notin E).
```

Use the Hilbert space $\mathcal H$ of functions on $\Omega_\tau$ given by

```math
              f(z)=\sum_{k\ge0} a_k e^{-\alpha k}p_k(z),
              \qquad \|f\|_{\mathcal H}^2=\sum_{k\ge0}|a_k|^2 .
```

The series converges uniformly on compact subsets, with evaluation bounded uniformly there by Cauchy–Schwarz. Uniqueness follows from the cosine series on $F$.

We need a converse estimate. If $f$ is holomorphic on $\Omega_{\tau'}$ and bounded by $B_0$ there, then $`f|_{\Omega_\tau}\in\mathcal H`$ and, for any $`\alpha<\rho<\pi\tau'/I`$,

```math
                      |a_k|\le 2B_0 e^{-(\rho-\alpha)k}.                  \tag{7}
```

To see this, let $Z$ be the inverse of $\xi$ in the upper rectangle. On the portion $`0<\mathrm{Re}\xi<\pi\tau'/I`$ both horizontal edges map to finite real points since $`\tau'<c`$. Reflection across the horizontal lines of imaginary parts $0,\pi$ continues $Z$ periodically with period $2\pi i$. Reflect also across the imaginary axis, which maps to $F$ on the original edge. At the resulting corners the extensions are bounded and the reflected pieces agree, since the two perpendicular reflections commute there and both use complex conjugation of the values. Thus the corner singularities are removable. We get an even function $Z$ on $`|\mathrm{Re}\xi|<\pi\tau'/I`$, since $Z(\bar\xi)=Z(-\bar\xi)=\overline{Z(\xi)}$. Its values lie in $\Omega_{\tau'}$.

Now $f(Z(\xi))$ has a Laurent expansion in $w=e^\xi$ on the corresponding annulus. The coefficients $c_k$ and $c_{-k}$ agree by evenness, and those at $k\ge0$ have modulus at most $B_0 e^{-\rho k}$ by integration on $|w|=e^\rho$. Pairing opposite powers gives $`a_0=c_0`$ and $`a_k=2e^{\alpha k}c_k`$ for $`k>0`$, proving (7). The resulting series equals $f$ first in the upper part of $\Omega_\tau$ and then throughout by holomorphic identity.

For $m\ge2$ the operators $B_m f(z)=f(z/m^2)$ on $\mathcal H$ are compact, with norms bounded uniformly in $m$. Indeed (6) bounds the images of the unit ball on $\Omega_{\tau'}$ by one constant, and (7) gives a uniformly vanishing $\ell^2$ tail. Hence

```math
                  T=1_{\mathcal H}+\sum_{m\ge2}m^{-2}B_m
```

is the identity plus a compact operator, by norm convergence. It preserves the subspace of constants. Let $M_0$ be its matrix on the positive coordinates, meaning inclusion with $a_0=0$, application of $T$, and deletion of coordinate zero. Then $M_0$ is the identity plus a compact operator on $\ell^2$. In particular the positive coordinates of $Tf$ depend only on the positive coordinates of $f$. This step treats the entire infinite pole sum on one space.

## 5. From the jump on $E$ to singular values on $F$

Define $h^{(k)}(y(\theta))=\sin(k\theta)$ for $k\ge1$. Across $E$ the jump of $p_k$ (upper minus lower) is $2i\sinh(kG)\sin(k\theta)$. Applying Cauchy's formula around the slit gives

```math
                Ch^{(k)}(z)=\frac{\pi}{\sinh(kG)}
                                  \big(p_k(\infty)-p_k(z)\big).          \tag{8}
```

Indeed, $`p_k(z)-p_k(\infty)`$ is the integral of the jump against $dy/(2\pi i(y-z))$ from $-d$ to $-1$. The endpoint arcs contribute zero in the limit by boundedness for fixed $k$.

Let $V:\ell^2\to L^2(E)$ synthesize the sine series in these $h^{(k)}$, and let $U:\ell^2\to L^2(F)$ synthesize $`\sum_{k\ge1}a_k\cos(k\theta)`$ at $s(\theta)$. Both are bounded by (3) and orthogonality. Finite sine sums are dense in $L^2(E)$ since one may first cut off neighborhoods of the two endpoints and then approximate in $L^2(d\theta)$.

For $h\in L^2(E)$ set

```math
 h_k=\frac2\pi\int_0^\pi h(y(\theta))\sin(k\theta)\,d\theta\quad(k\ge1),
 \qquad h_j=0\quad(j\le0).
```

Each functional is bounded by (3) and $|\sin(k\theta)|\le k\sin\theta$. In handling the whole sequence we keep the endpoint weights. Define

```math
                 (Bh)_k=h_k-h_{k-2},\quad k\ge1.
```

Then $B:L^2(E)\to\ell^2$ is bounded. For $k\ge2$ the difference of the sines is $2\sin\theta\cos((k-1)\theta)$, and for $k=1$ the integrand uses just $\sin\theta$. Apply Bessel's inequality to $h(y(\theta))\sin\theta$, whose $L^2(d\theta)$ norm is controlled by (3).

Let $W$ denote the unilateral forward shift on $\ell^2$, with $`We_k=e_{k+1}`$, and define

```math
 A_\beta h=(e^{-\beta k}h_k)_{k\ge1},\qquad
 L_\beta=(\mathrm{Id}-e^{-2\beta}W^2)^{-1}.
```

The coefficient recurrence and sine orthogonality give bounded maps satisfying

```math
                    A_\beta=L_\beta D_\beta B,\qquad
                    A_\beta V=D_\beta.                                 \tag{9}
```

For the first identity, the geometric series for $L_\beta$ solves the recurrence entry by entry starting with two zeros.

By (8), for a finite sine sum the positive $\mathcal H$ coordinates of $Ch$ are

```math
       -\frac{\pi e^{\alpha k}}{\sinh(kG)}h_k
             =-2\pi\frac{e^{-\beta k}}{1-e^{-2kG}}h_k .
```

For these inputs $(TCh)(s)=Sh(s)$ on $F$ by bounded point evaluation and the definition of $T$. Restriction to $F$ sends each positive basis element $e^{-\alpha k}p_k$ to $e^{-\alpha k}\cos(k\theta)$. We obtain

```math
 S=-2\pi\,U D_\alpha M A_\beta+\text{an operator of rank at most one},
 \qquad M=M_0\mathrm{diag}\left((1-e^{-2kG})^{-1}\right).            \tag{10}
```

The difference has constant output on finite sine sums. Since $S$ and the displayed product are bounded and constants form a closed subspace, the same holds on all of $L^2(E)$. In particular no unweighted sine expansion is required of an arbitrary input. The matrix $M$ is the identity plus a compact operator since its diagonal factor tends to the identity entrywise.

Write $`A_*=U D_\alpha M A_\beta`$. By (9),

```math
                      A_*=U D_\alpha (M L_\beta)D_\beta B .
```

The middle matrix differs compactly from $L_\beta$. Its comparison matrix $L_\beta$ has leading blocks $(\mathrm{Id}-e^{-2\beta}W_n^2)^{-1}$, where $W_n$ is the forward shift truncated to $n$ coordinates. This follows directly from the one-way shift in the geometric series. Their inverses have norm at most $1+e^{-2\beta}$. Thus (2) and boundedness of $U,B$ give $`s_n(A_*)\le C e^{-Gn}`$.

For the reverse bound use the bounded output analysis map $Y:L^2(F)\to\ell^2$ given by

```math
              (Yg)_k=\frac2\pi\int_0^\pi
               g(s(\theta))\sin\theta\sin((k+1)\theta)\,d\theta,
                     \quad k\ge1.
```

Boundedness follows as for $B$. Since $2\sin\theta\sin((k+1)\theta)=\cos(k\theta)-\cos((k+2)\theta)$, we have $`YU=\tfrac12(\mathrm{Id}-(W^*)^2)`$. Using $`(W^*)^2D_\alpha=e^{-2\alpha}D_\alpha(W^*)^2`$ gives

```math
          Y A_* V=\tfrac12 D_\alpha
                  \big((\mathrm{Id}-e^{-2\alpha}(W^*)^2)M\big)D_\beta.
```

The middle matrix now differs compactly from $`\mathrm{Id}-e^{-2\alpha}(W^*)^2`$. Its comparison blocks have inverses of norm at most $(1-e^{-2\alpha})^{-1}$ by the geometric series. By (2),

```math
       e^{-Gn}\asymp s_n(Y A_* V)\le \|Y\|\,\|V\|\,s_n(A_*).
```

Together with (10) and §1 this proves (1) with exponent $\pi J/I$. In particular all the singular values are positive and $`\log(\sigma_1/\sigma_n)=Gn+O(1)`$.

## 6. Evaluation and checks

Put

```math
 v=\frac{(d-1)(1-b)}{2(b+d)}=\frac{1089}{7250},
 \qquad w=\frac{(b+d)(u+1)}{(b+1)(u+d)} .
```

The substitution maps $-1,b,1$ to $0,1,1/(1-v)$ in order and satisfies

```math
           Q(u)(dw/du)^2=2(b+d)w(1-w)(1-(1-v)w).
```

Taking absolute values for the interval integral, use $w=\sin^2 t$ for $J$ and $w=(1-v\sin^2 t)^{-1}$ for $I$. This gives

```math
         J=\frac{2K(1-v)}{\sqrt{2(b+d)}},\qquad
         I=\frac{2K(v)}{\sqrt{2(b+d)}} .
```

This completes the identification of the limit.

The companion program **verify_all.py** checks the rational polynomial identities, the strict inequalities used to construct (4), and a rational interval for $G$. For $`0<x<1`$ the binomial series and integration by parts for the even sine moments give

```math
 \frac{2K(x)}{\pi}=\sum_{j\ge0}\left(\frac{\binom{2j}{j}}{4^j}\right)^2 x^j .
```

Indeed the Taylor coefficients of $(1-z)^{-1/2}$ and the normalized moments $`(2/\pi)\int_0^{\pi/2}\sin^{2j}t\,dt`$ both start at one and have successive ratios $(2j-1)/(2j)$. The tail from $j=N$ is bounded by $x^N/(1-x)$. For $\pi$ the checker uses the alternating arctangent series and $\pi/4=4\arctan(1/5)-\arctan(1/239)$, which follows by taking the argument of $(5+i)^4(239-i)$, with equal positive real and imaginary parts and angle between $0$ and $4/5$.

The program also tests the shift identities on finitely supported rational sequences and requires rejection of deliberately false certificates. The analytic arguments in §§1–5 supply the infinite-dimensional proof. The numerical interval only locates the exact constant.
