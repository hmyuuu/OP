# PC-90382 · Global comparison and the first threefold phase instability

## Result

For the [problem of Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3403) I obtain

```math
1\ \le a_* < 1.470656127.
```

Here a pupil is a measurable unit-modulus function on the unit disk. Darkness means that its disk average vanishes. The scan consists of a regular hexagon of radius $a$ and its center, with the background and normalization in §1. Write $J(P,a)$ for the smaller eigenvalue of the per-photon Fisher matrix at zero displacement. Let $A(a)$ be its supremum over dark phase pupils and $B(a)$ the supremum restricted to dark phase pupils in one of the sectors $P(r,\theta+\pi/3)=e^{im\pi/3}P(r,\theta)$, $m=0,\ldots,5$. The quantity $a_\ast$ is the infimum of all positive radii with $`A(a)>B(a)`$.

In fact, through radius 1 every maximizing pupil is one of two specified sector optimizers up to a constant phase. The sector optimum itself is characterized exactly through radius 1.471.

There is a sharper result for a restricted question. Start at a sector optimizer and multiply the pupil by $\exp(-i\epsilon F)$ with $F$ real, bounded and invariant under rotation by $2\pi/3$. Let $a_{\rm ph}$ be the infimum of radii admitting a **positive second variation** of the score in this class. I get

```math
1.470656126 < a_{\rm ph} < 1.470656127.
```

The upper endpoint gives a strict advantage over **every** symmetry sector. The lower endpoint of this short interval is only a control for the second variation. A finite change of pupil, or a perturbation of different symmetry, could give an earlier global loss. The requested width $0.01$ for $a_\ast$ remains open.

I use the normalization and the idea of alternating vertex triples from the proposers' [pinned proof, especially §§3–4 and 11](https://github.com/DelicateNorman/minflux-scan-symmetry/blob/13de353f47a85097b2095b502a3232df3e69f658/proof.md). Their interval was $`[0.002,1.6)`$. The main changes here are a tight support functional for a sector, a weighted norm comparison for arbitrary pupils, and a rank-three test of phase perturbations about the actual sector optimum.

**Correction and credit.** Xinglang Zhang and Zhiqing Cui identified an incorrect tangential coefficient in the original (12) and supplied the repair in [review #3567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3567) of [solution #3541](https://github.com/OpenRSI-Foundation/physics-commons/issues/3541). The proof below uses their distinction between the field and tangential ratios and their residual estimate. The verifier also tests the erroneous substitution directly at $a=1$.

**Replay.** Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py` without `-O`. The standard-library verifier uses fractions and integer intervals with denominator $10^{40}$. Lower endpoints round down, upper endpoints round up, and square roots use integer square root. All numerical inequalities used below are outward bounds. The transcript is in `verification_output.txt`.

## 1. Moment conventions and photon normalization

Use the disk probability measure $d\lambda=d^2k/\pi$, polar coordinates $(r,\theta)$, and

```math
d\mu=\tfrac32 r\,d\lambda=3r^2\,dr\,d\theta/(2\pi).
```

A pupil has $|P|=1$ and $\int P\thinspace d\lambda=0$. Write $g(x)=\int P(k)e^{ik\cdot x}d\lambda$. Use the six angles $\phi=j\pi/3$, and let $E$ denote their uniform average. At the point $a e^{i\phi}$, use the field and derivatives

```math
g=ia f/3,\qquad \partial_{\rm rad}g=i g_r/3,\qquad
       \partial_{\rm tan}g=-g_t/3 .
```

The tangent is the positive unit tangent. For $w=\exp(iar\cos(\theta-\phi))$ the kernels for $`(f,g_r,g_t)`$ against $`P\,d\mu`$ are

```math
\left(\frac{2(w-1)}{iar},\ 2\cos(\theta-\phi)w,\ -2i\sin(\theta-\phi)w\right),
```

using darkness and the removable limit at $r=0$. Thus, identifying a planar vector with a complex number, the intensity gradient is

```math
\frac{2a}9\,e^{i\phi}
     \{\mathrm{Re}(\bar f g_r)-i\mathrm{Im}(\bar f g_t)\}.
 \tag{1}
```

At displacement $x$ use the seven rates $`m_j(x)=1/4+|g(x+r_j)|^2`$, with $r_6=0$ and $r_j=a e^{ij\pi/3}$ for the other six. For their sum $S$, differentiating the normalized probabilities $m_j/S$ gives

```math
I=\frac1S\sum_j \frac{\nabla m_j\nabla m_j^T}{m_j}
        -\frac{\nabla S\nabla S^T}{S^2}.
 \tag{2}
```

The dark central point adds $1/4$ to $S$ and has zero rate gradient. Define $s=4a^2/9$ and divide the score by $192a^2/567$, calling the result $\mathcal J$. For one sector the field moments all transform by the same character. The gradient vectors rotate, (2) is scalar, and

```math
\mathcal J=
 \frac{(\mathrm{Re}\bar f g_r)^2+(\mathrm{Im}\bar f g_t)^2}
 {(1+s|f|^2)(1+6s|f|^2/7)} .
 \tag{3}
```

Here and below a real or imaginary part of a product applies to the whole product.

### Fourier kernels

For the sector with index $m$ define the three-component kernel $L_m$ for integration against $P\thinspace d\mu$ at $\phi=0$. With $z=ar$ it is

```math
L_m=\sum_{\substack{n\equiv m\ (6),\ j\ge0\\ \ell=|n|+2j\ge1}}
 i^{|n|-1}e^{-in\theta}
 \frac{(-1)^j z^{\ell-1}}{2^{\ell-1}j!(|n|+j)!}
 (1,\ell,n).
 \tag{4}
```

Indeed expand the two exponentials with exponents $iz e^{\pm i(\theta-\phi)}/2$, subtracting the constant by darkness. Radial differentiation of $af$ gives the multiplier $\ell$ and angular differentiation gives $in$. At each vertex the term indexed by $n$ acquires $e^{in\phi}$. Thus the Fourier coefficients of the three samples are $\int P L_m\thinspace d\mu$. The same pupil enters all three moments at all vertices.

Summing absolute coefficients at order $\ell$ over all $n$ gives $2/\ell!$ before multiplying by $z^{\ell-1}$ and the moment factors. For $z\le A$ and $`2A<N+1`$ the tail beyond $\ell=N$ in any component is bounded by $4A^N/N!$. This also bounds the tail after division by $r$ when every omitted power is at least one and $A$ bounds $a$. The functions `kernels` and `uniform_checks` implement (4) and the elementary estimates in the next section.

## 2. A sharp sector support and its weight

Write $`(f_1,g_1,h_1)=e^{i\theta}L_1`$, using lower-case letters here for kernels. For a real $\lambda_0\in[0,2]$ put

```math
K=g_1+\lambda_0 f_1,\qquad p=\overline K/|K|,\qquad
 P_*=e^{i\theta}p,\qquad
 (X,Y,Z)=\int p(f_1,g_1,h_1)\,d\mu .
 \tag{5}
```

These moments are real by reflection. $P_\ast$ is a phase-only sector-1 pupil, hence dark. Distinguish the field and tangential ratios

```math
r_f=X/Y,\qquad r_t=Z/Y.
```

Choose $\lambda_0$ by

```math
u=\frac{sX^2}{1+sX^2},\quad v=\frac{6sX^2}{7+6sX^2},\quad
 \tau=1-u-v,\qquad \lambda_0=\tau/r_f=\tau Y/X .
 \tag{6}
```

Write $`H_\ast=Y+\lambda_0 X=\int |K|\thinspace d\mu`$.

Here are bounds used to justify this definition for $0\le a\le 1.471$. The $n=1$ terms of $`f_1,g_1,h_1`$ are $`f_0,g_0,f_0`$, respectively, where

```math
f_0=1-z^2/8+z^4/192-z^6/9216+\cdots,\qquad
 g_0=(zf_0)' .
```

By the alternating series, $`.72<f_0\le1`$, $`.30<g_0\le1`$, $`f_0-g_0\ge .20 z^2`$. The last bound follows from $z^2/4-z^4/48$. The lower polynomials through $z^6$ are decreasing here. The other terms have absolute sums at most $(.003,.015,.015)r^4$ by (4). They are also bounded by the same constants times $z^4/1.471^4$. In particular $`|h_1-f_1|\le .017`$, $`\mathrm{Re}(\bar g_1 f_1)>0`$ and $`|g_1|>|h_1-f_1|`$. The normalization map $w\mapsto w/|w|$ has differential of norm $1/|w|$. Along the segment from the principal term of $K$ to $K$, this gives

```math
|p-1|\le \frac{.015+.003\lambda_0}{.285+.717\lambda_0}r^4
 \le .053r^4.
```

Both $X\ge Y$ and $Z\ge Y$ follow. For the real parts of $`p(f_1-g_1)`$ and $`p(h_1-g_1)`$ a common lower bound is

```math
(1-.053^2/2)\,.20z^2-.030z^4/1.471^4\ge0.
```

Indeed $`\mathrm{Re}\,p=1-|p-1|^2/2`$ and the sums of the two alias bounds are $.018$ and $.030$. The error from replacing each of $X,Y,Z$ by its integrated principal term is at most

```math
\frac3{11}(.053^2/2+.053\cdot .015)<.00062.
 \tag{7}
```

Here the nonprincipal kernels have zero angular average. Consequently $`X>.84,\ Y>.55,\ X\le1.003`$. We have $`sX^2<1`$, so $`0<\tau\le1`$. The right side of (6) maps $[0,2]$ continuously into itself and a fixed point exists.

**Why the two ratios differ.** For small $a$, let $q_0=(ar)^4/1920$ and $\omega=e^{6i\theta}$. The first alias of $f_1$ is $q_0\omega$ from $n=-5$ in (4), with multipliers $5,-5$ for $`g_1,h_1`$. Uniformly in the disk and $0\le\lambda_0\le2$, the principal terms are $1+O(a^2)$ and the aliases are $O(a^4)$. Thus $p=1+O(a^4)$, $X,Y=1+O(a^2)$ and any fixed point in (6) satisfies $\lambda_0=1+O(a^2)$. The imaginary perturbation of $K$ divided by its real principal term has leading multiplier $`(5+\lambda_0)/(1+\lambda_0)=3+O(a^2)`$. Hence

```math
h_1-f_1=-6q_0\omega+O(a^6),\qquad
p=1-3i q_0\sin(6\theta)+O(a^6).
```

The angular mean of $`h_1-f_1`$ vanishes exactly. The leading angular average of $`(p-1)(h_1-f_1)`$ is $-9q_0^2$, and $`\int r^8\,d\mu=3/11`$. It follows that

```math
Z-X=-\frac{27}{11\cdot1920^2}a^8+O(a^{10}).
```

At $a=1$ the independent interval test in §5 gives $Z-X\in[-1.03998654264,-1.03998654255]\cdot10^{-6}$.

**Optimality in sector 1.** Fix the global phase of a competing sector-1 pupil so that $f=x\ge0$. Write $y=\mathrm{Re}g_r$ and $b=-\mathrm{Im}g_t$. For any real $c,d$ with $c^2+d^2=1$,

```math
cy+db+\lambda_0 x\le \int|c g_1+\lambda_0 f_1+i d(h_1-f_1)|\,d\mu \le H_* .
 \tag{8}
```

The subtraction of $f_1$ uses $f$ real. To see the second bound, apply Cauchy–Schwarz with weight $|K|$. In the integrated squared modulus divided by $|K|$, the mixed term involving $i d$ vanishes by reflection. Subtracting the trial integral from the one for $K$ leaves the integral of

```math
\frac{(1-c^2)(|g_1|^2-|h_1-f_1|^2)
      +2(1-c)\lambda_0\mathrm{Re}(\bar g_1 f_1)}{|K|}\ge0.
```

Thus $`\sqrt{y^2+b^2}\le H_\ast-\lambda_0 x`$. For $`x>0`$ define

```math
D(x)=\sqrt{x^{-2}+13s/7+6s^2 x^2/7}.
```

It is convex as the Euclidean norm of the nonnegative convex components $1/x,\sqrt{13s/7},\sqrt{6/7}\thinspace s x$. Since $XD'(X)/D(X)=-\tau$, its tangent gives $`Y D(x)/D(X)\ge H_\ast-\lambda_0 x`$. Equation (3) proves optimality, including the trivial case $x=0$. For $`c<1`$ the second term in the numerator of the difference in (8) is strictly positive since $`\lambda_0>0`$ and $`\mathrm{Re}(\bar g_1 f_1)>0`$. Equality therefore requires $c=1$, and then the phase maximizing the pointwise support is unique since $K$ never vanishes. This proves uniqueness up to phase and gives the reflected optimizer in sector 5.

**Remaining sectors.** For $m=0,2,3$ bound $`|f|, |g_r|, |g_t-mf|`$ by summing the absolute coefficients in (4) times $3/(\ell+2)$ at $a=1.471$, with multipliers $1,\ell,|n-m|$ respectively. For $m=0$ replace the $\ell=2,n=0$ terms in the first two kernels by $ia(r/2-1/(4r))$ and twice that quantity. This uses $\int P/r\thinspace d\mu=0$, and their $L^1$ norms are $3a/16,3a/8$. The third multiplier then vanishes for this term. Dropping the denominator in (3) gives upper bounds $.063156,.055079,.003859$ respectively, since $\mathrm{Im}(\bar f m f)=0$. Reflection handles sector 4. For $P_\ast$, (3) exceeds $.07$ using $`Y>.55,\ X>.84`$ and monotonicity of $1/D(x)$ for $`s x^2<1`$. This establishes the exact formula

```math
B(a)=\frac{192a^2}{567}(XY)^2(1-u)(1-v)
       \qquad(0<a\le1.471).
 \tag{9}
```

## 3. Global comparison on $`0<a\le1`$

This section does not assume that the pupil is close to $P_\ast$. The argument compares the trace with a specially chosen direction of small information. The weight from (8) cancels a first-order error in the trace. The directional test handles mixtures of the two opposite charges, which can have large trace.

### 3.1. Normalized moments and the residual identity

For arbitrary admissible $P$ normalize the moments at the six vertices by setting

```math
x=f/X,\qquad y=g_r/Y,\qquad z=g_t/Y,\qquad
 q=|x|^2,\qquad W=1-u+u q,\qquad D_*=1-v+v E q .
```

From now on $z$ in an array denotes the normalized angular moment. Write $e=e^{i\phi}$ and

```math
V=e\{\mathrm{Re}(\bar x y)-i\mathrm{Im}(\bar x z)\}.
```

For a complex number $b$ use two quadratic forms

```math
|b|_T^2=|b|^2,\qquad |b|_D^2=2(\mathrm{Im}b)^2 .
```

The second uses a coordinate frame specified below. The first computes the half-trace and the second a directional Rayleigh quotient, both with the same normalization. By (1)–(2) either gives

```math
\frac{J(P,a)}{B(a)}\le
 \frac1{D_*}\left(E\frac{|V|_i^2}{W}-
              \frac{|EV|_i^2}{EW+(1-u)/6}\right),\qquad i=T,D.
 \tag{10}
```

Indeed each outer rate equals $(1+sX^2)W/4$ and $S=(7+6sX^2)D_\ast/4$. The gradient in (1) is $(2aXY/9)V$. Substitution in (2) and division by (9) yield (10), with $(1-u)/6$ accounting for the central exposure.

For $0\le C\le1$ complete the square at $CW e$. Put

```math
R(C)=V-CW e,\qquad
 \widehat R(C)=R(C)-ER(C)+\sqrt{.4}\,E(V-2.5Cu q e).
```

Whenever $(1-u)/(EW+(1-u)/6)\ge .6$, the numerator on the right of (10) is at most

```math
2C E\langle V,e\rangle_i-C^2 E W |e|_i^2
            +\frac{E|\widehat R(C)|_i^2}{1-u}.
 \tag{11}
```

Indeed, bound $1/W\le1/(1-u)$ only in the squared residual. Its mean term is bounded using
$`|b-d|_i^2-.6|b|_i^2\le .4|b-2.5d|_i^2`$ with $b=EV$, $d=Cu E(q e)$. Subtracting the left side from the right gives exactly $1.5|d|_i^2$ for either form. The term $-.6|b|_i^2$ comes from differentiating the probability denominator. The bilinear forms in (11) are the polarizations of the displayed squared expressions.

### 3.2. Orthogonal splitting

Set $d\nu=|K|\thinspace d\mu/H_\ast$. This probability measure is invariant under rotation by $\pi/3$. Its six character spaces are mutually orthogonal. In $L^2(\nu)$ remove from $P$ its two components along $P_\ast$ and $\overline{P_\ast}$, unit vectors in sectors $1,-1$. For $-1$ one can use the conjugate since the first two kernels at opposite odd indices are conjugate and the third has the additional minus sign. After reflection if necessary, a common phase, and a choice of coordinate axes, the moments contributed by these components have the form

```math
x_M=y_M=\alpha e+\beta\bar e,\qquad
       z_M=r_t(\alpha e-\beta\bar e),\qquad \alpha\ge\beta\ge0 .
 \tag{12}
```

For $P=P_\ast$ the first sample has $(x,y,z)=(1,1,Z/Y)$ by (5). This forces $r_t$ in (12). Reflection changes the sign of the tangential moment. The projection weight $|K|/H_\ast$ only uses the support parameter $`\lambda_0=\tau/r_f`$.

Here a change of axes allows a common angular offset in the six $\phi$'s. Indeed the original pair of coefficients has two phases which are a common phase plus opposite angles. The vectors in (10) rotate with the axes. We retain any unit phase factors when identifying Fourier powers modulo 6, or bound them in absolute value. No continuous rotational symmetry of the scan is assumed.

Use

```math
d=\alpha^2+\beta^2,\quad p_0=\alpha\beta,\quad t=\sqrt{1-d},\quad
 w=\alpha+\beta,\quad n=\alpha-\beta,\quad s_0=\sqrt d.
```

Split the rest of $P$ into its odd-sector part $O$ of norm $th$ and even-sector part $L$ of norm $tk$, with $0\le h\le1,\ k=\sqrt{1-h^2}$. This uses $|P|=1$. When $t=0$ the value of $h$ is immaterial. For the residual in each of sectors $\sigma=\pm1$ there are exact relations and bounds on the corresponding sample coefficients

```math
\widehat y_\sigma=-\tau \widehat x_\sigma,\quad
    |\widehat x_\sigma|\le x_1\,\|O_\sigma\|_\nu,\qquad
    |\widehat z_\sigma-\sigma r_t \widehat x_\sigma|\le \epsilon_1\,\|O_\sigma\|_\nu .
 \tag{13}
```

In (13) the $x_1$ on the right is a **norm bound**, called `delta` in the verifier. To see the relation, the functional $(y+\tau x)/(1+\tau)$ in sector 1 is exactly the projection coefficient along $P_\ast$ by (5)–(6). The conjugate gives the other relation. In fact $H_\ast=Y(1+\tau)$, and integration against $`\overline{P_\ast}\,d\nu`$ is integration against $`e^{-i\theta}K\,d\mu/H_\ast`$. We can therefore use the kernel of $(x-y)/(1+\tau)$ for the residual $x$. The last inequality in (13) requires an extra estimate, given below.

### 3.3. A table of moment norms

In the rest of this section $`x_i,y_i,z_i`$ with nonnegative numeric subscripts denote upper bounds on the norms of the respective linear functionals on a single sector of absolute index $i$. Use $`y_1=x_1`$, $`z_1=R x_1+\epsilon_1`$ on the residual spaces. Capital $U,V_b,R$ bound $u,v,r_t$ from above. The table from `norm_table` is in units $10^{-4}$.

| $i$ | $x_i$ | $y_i$ | $z_i$ |
|---|---:|---:|---:|
| 0 | 2683 | 6003 | 3 |
| 1 residual | 681 | 681 | as above |
| 2 | 2051 | 4563 | 4843 |
| 3 | 420 | 1439 | 1484 |

In the same units $`(\epsilon_1,U,V_b,R)=(23,2772,2474,11827)`$. The lower bound from §2 and the table give $1\le r_t\le R$. Parseval and Cauchy–Schwarz give $Eq\le1+x_1^2$ by grouping the main and residual coefficients in $\pm1$, since $`x_0,x_2,x_3\le1`$. Thus

```math
\frac{1-u}{EW+(1-u)/6}\ge
 \frac{1-U}{1+Ux_1^2+(1-U)/6}>.6
```

as required in (11).

For clarity, the additional entries bound the following **single-sector** functionals, evaluated on $(x,y,z)$ in the indicated sector. Here $0\le C\le1$.

| Bound | Sector | Functional |
|---|---:|---|
| $A_0(C)$ | 0 | $y+(1+r_t-5Cu)x\ \pm z$ |
| $L_0(C)$ | 0 | $y+(1-r_t-2Cu)x\ \pm z$ |
| $A_2(C)$ | 2 | $y+(1-r_t-5Cu)x+z$ |
| $L_2(C)$ | 2 | $y+(1+r_t-2Cu)x-z$ |
| $J_4$ | 2 | sum of the norms for $y+(1\pm r_t-2Cu)x\pm z$ with matching signs |

The two signs in sector 0 have equal radial majorants. The same $A_0$ bounds the functional omitting $z$ by averaging. Sector $-2$ uses the opposite sign of $z$ throughout. Linear interpolation of the endpoint ceilings is valid by convexity of norms.

| Bound in units $10^{-4}$ | $C=0$ | $C=1$ |
|---|---:|---:|
| $A_0$ | 11856 | 8204 |
| $L_0$ | 5562 | 4172 |
| $A_2$ | 9057 | 6353 |
| $L_2$ | 4386 | 3273 |
| $J_4$ | 14775 | 14775 |

**Verification of the tables.** For a functional with kernel $F$ in $d\mu$, Cauchy–Schwarz bounds its norm in $L^2(\nu)$ by $(\int |F|^2 H_\ast/|K|\thinspace d\mu)^{1/2}$. In sector 0 add $.175a/r$ and $.336a/r$ to the $n=0$ radial polynomials for the first and second moments after stripping $i^{-1}$, before division by $X,Y$. Darkness permits these subtractions of constant-pupil components. To remove the singularity use the Fourier coefficients of $rF$, integrating their squares against $3\thinspace dr$.

The code in `norm_table` and `norm_cell` partitions $[0,1]$ for $a$ into 100 closed intervals and $[0,1]$ for $r$ into 160. Use (4) through order 12, with principal terms $`f_0^{[12]},g_0^{[12]}`$. A radial upper bound on $H_\ast/|K|$ is

```math
\frac{H_*}{g_0^{[12]}+\lambda_0 f_0^{[12]}
       -(.0035+.0007\lambda_0)(ar)^4-4\cdot10^{-8}} .
 \tag{14}
```

By (4) at $ar=1$, the three alias sums for $a\le1$ are bounded by $(.0007,.0035,.0035)(ar)^4$, using $|n|\le\ell$ for the third. The principal terms obey $g_0\ge .625$ and $f_0\ge .875$, so the phase estimate of §2 improves to

```math
|p-1|\le
\frac{.0035+.0007\lambda_0}{.625-.0035+(.875-.0007)\lambda_0}r^4
\le .006r^4.
```

The principal integrals through order 13 widened by $.00012$ enclose $X,Y,Z$ separately by (7), since

```math
.006^2/2+.006\cdot .0035+10^{-8}<.00012 .
```

In particular $X$ and $Z$ occupy the same interval because their principal terms coincide. In $1/X$ and $Z/Y$, ordinary interval arithmetic permits $X$ and $Z$ to take different values in that interval. The fixed point, $H_\ast$ and the measure $\nu$ still use $X$ in the field position. The combinations in the second table use $r_t$.

With (14) one integrates the squared Fourier polynomial exactly in angle by orthogonality and uses interval upper sums in $r$. The code adds $.000002$ to each resulting norm. Indeed the kernel tail is below $10^{-8}$ per unscaled component, the normalizing divisors exceed $1/2$, $`r_f,r_t,\lambda_0<2`$, the sum of absolute multipliers in each normalized combination is at most 10, and (14) is below 9. The maxima over radius intervals are rounded upward to the table units.

**Residual correction in (13).** For sector $+1$, the Fourier kernel of $z-r_f x$ has multiplier $(n-1)r_f$ on each normalized field term. This cancels the whole principal harmonic. Sector $-1$ has multiplier $(n+1)r_f$ for $z+r_f x$ and the same norm bound by reflection. The verifier calls the resulting norm ceiling $\epsilon_f$ (`eps_f`), with $\epsilon_f=.0022$. The cancellation depends on $r_f$. To use $r_t$ in (13), the zero angular mean of $`h_1-f_1`$ gives

```math
|r_t-r_f|
=\frac{|\int(p-1)(h_1-f_1)\,d\mu|}{Y}
\le\frac{.006(.0035+.0007)}{.55}\frac3{11}
=\frac{189}{15125000}<\frac1{80000}.
```

The triangle inequality on the residual space now gives

```math
|\widehat z_\sigma-\sigma r_t\widehat x_\sigma|
\le(\epsilon_f+x_1/80000)\|O_\sigma\|_\nu,\qquad
.0022+.0681/80000=.00220085125<.002201.
```

Rounding upward gives $\epsilon_1=.0023$ (`eps`) for the scalar tests.

### 3.4. Bounding the residual harmonics

For an array write $`\Vert b\Vert _2=(E|b|^2)^{1/2}`$. We give the details behind the scalar cover to specify precisely what is being certified. Put

```math
\begin{aligned}
 F_b&=\max(x_0y_0,x_2y_2),&G_b&=x_3 y_3,\\
 X_L&=\sqrt{x_0^2+2x_2^2},&X_O&=\sqrt{2x_1^2+x_3^2},\\
 T_I(b)&=\max_{j\in I}\sqrt{(y_j+b x_j)^2+z_j^2},
       & I_L&=\{0,2\},\qquad I_O=\{1,3\},\\
 B_b&=X_L T_{I_L}(U),& H_b&=X_O T_{I_O}(U),\\
 Z_b&= X_L T_{I_O}(0)+X_O T_{I_L}(0)
      +2U X_O\max(x_0,x_2)/\sqrt{.4},\\
 D_b^2&=\max\left\{((U+V_b)x_1)^2+\epsilon_1^2,\right.\\
 &\quad\left.\frac{((U+V_b)x_1)^2+(2R x_1+\epsilon_1)^2
                 +(x_3+y_3)^2+(z_3+R x_3)^2}{2}\right\},\\
 M&=D_b w h+t(B_b k^2+H_b h^2),\qquad
 Q_b=2(F_b k^2+G_b h^2).
\end{aligned}
\tag{15}
```

Here $V_b$ is distinct from the gradient array $V$. The terms in $R(C)$ with odd Fourier indices are unchanged by the mean correction in $\widehat R$. Among them the terms other than the contribution from (12) and the constant background have norm at most $tM$.

To verify this, a single part $L$ or $O$ has $`\Vert x\Vert _\infty`$ bounded by $X_L$ or $X_O$ times its pupil norm, by summing the Fourier coefficients. The self-product in $V-Cu q e$ is bounded in modulus by $|x|\sqrt{|y-Cu x|^2+|z|^2}$. Parseval gives the $`B_b,H_b`$ terms. For the mixed product of a main mode $\sigma=\pm1$ with a residual mode $j$, the two coefficients, apart from the main amplitude, are

```math
\frac{U_j-V_j}{2},\quad\frac{\overline{U_j+V_j}}2,\qquad
 U_j=y+(1-2Cu)x,\quad V_j=z-\sigma r_t x
 \tag{16}
```

at frequencies $1+j-\sigma,1-j+\sigma$. Indeed

```math
V-Cu q e=\frac{e}{2}\{\bar x(y-z-Cu x)+x(\bar y+\bar z-Cu\bar x)\}.
```

Inserting the main coefficient $(1,1,\sigma r_t)$ and a residual coefficient $(x,y,z)$ into the cross terms gives (16). When $j=\sigma$ they combine to give a norm at most $`\sqrt{|U_j|^2+|V_j|^2}`$. For $j=-\sigma,3$ the two frequencies are distinct, the squared norm is $`(|U_j|^2+|V_j|^2)/2`$, and the two pairs use the same two frequencies, disjoint from $1$. Apply (13), $|u+v-2Cu|\le U+V_b$ and Cauchy–Schwarz across the two residual modes. This gives $D_b$ for either main mode, hence $wD_b$ in combination.

The even frequencies of $\widehat R$ come from pairing $L$ with the main modes in (12) or with $O$. The contribution from pairing $O$ with $L$ has norm at most $t^2hk Z_b$. Indeed the part from $V$ has the first two bounds in $Z_b$ by the same supremum and Parseval argument. Shrinking its mean costs nothing. On $Cu q e$ the modified mean multiplier is $1/\sqrt{.4}$, and $`\Vert 2\mathrm{Re}(\bar x_O x_L)\Vert _2\le 2\Vert x_O\Vert _\infty\Vert x_L\Vert _2`$.

Write $\lambda=\sqrt{.4}$, and use the Euclidean operator norm for the following nonnegative two-by-two matrices. All table functions on the right have argument $C$.

```math
\begin{aligned}
 N_T(C)&= k\left(
 \left\|\frac12\begin{pmatrix}
 \lambda w A_0&\lambda s_0 A_2\\
 w L_0&s_0\sqrt{L_2^2+J_4^2}
 \end{pmatrix}\right\|+ Z_b th\right),\\
 N_D(C)&= k\left(
 \left\|\begin{pmatrix}
 \lambda(n A_0+w z_0)/\sqrt2&\lambda s_0 A_2/\sqrt2\\
 w L_0/2&s_0(L_2+J_4)/2
 \end{pmatrix}\right\|+\sqrt2 Z_b th\right).
\end{aligned}
\tag{17}
```

The even-frequency part has norm at most $tN_T$ in the trace test and $tN_D$ in the directional test (the latter norm is $\sqrt{2E(\mathrm{Im}b)^2}$).

For details, use (16) with $j=0,\pm2$, replacing $2Cu$ by $5Cu$ at frequency zero and multiplying that coefficient by $\lambda$. The columns act on $`\Vert L_0^{\rm pupil}\Vert _\nu`$ and $`(\Vert L_2^{\rm pupil}\Vert _\nu^2+\Vert L_{-2}^{\rm pupil}\Vert _\nu^2)^{1/2}`$, whose joint norm is $tk$. For $j=0$ the resulting coefficients are at $0,2$ with bounds $`\lambda w A_0/2,w L_0/2`$ per unit norm. In fact, with $A=y+(1+r_t-5Cu)x$ the frequency-zero coefficient is

```math
\frac{\lambda}{2}\{\alpha(A-z)+\beta\overline{(A+z)}\}.
```

Its imaginary part is $`\lambda(n\,\mathrm{Im} A-w\,\mathrm{Im} z)/2`$. This gives the top-left entry for the direction, including the factor $\sqrt2$ in the norm.

For $j=\pm2$ the frequency $0$ and $2$ bounds are $`\lambda s_0 A_2/2,s_0 L_2/2`$ by Cauchy–Schwarz on $(\alpha,\beta)$. The remaining pair $4,-2$ coincides modulo 6. For each of $j=2,-2$ the opposite main charge supplies both signs in $J_4$. The triangle inequality gives $J_4/2$ per unit amplitude and norm, and Cauchy–Schwarz on $(\beta,\alpha)$ gives the combined bound $`s_0 J_4/2`$. In trace, combine the $2,4$ bounds in quadrature for this second column, then apply the triangle inequality between columns. For the direction, projecting the two frequencies onto the imaginary axis gives at most the sum of their bounds in the scaled norm, since either frequency alone has equal real and imaginary mean squares. This proves (17).

### 3.5. Two scalar sufficient tests

Since $`\bar x_M z_M=r_t(\alpha^2-\beta^2+p_0(e^2-e^{-2}))`$, (12) gives

```math
q_M=d+p_0(e^2+e^{-2}),\qquad
 V_M=d e+(1+r_t)p_0 e^{-1}+(1-r_t)p_0 e^3.
 \tag{18}
```

Set $`W_M=1-u+u q_M`$. The coefficients of $`V_M-CW_M e`$ in order $1,-1,3$ are

```math
d-C(1-ut^2),\qquad (1+r_t-Cu)p_0,\qquad (1-r_t-Cu)p_0.
```

First consider

```math
D_*-2C E\langle V,e\rangle_T+C^2 E W .
```

Subtract the corresponding main expression, with $Eq_M=d$. The difference is bounded below by

```math
-2U(1-C)x_1 s_0 t h-C t^2 Q_b.
 \tag{19}
```

In detail, the change is that of $(v+C^2u)E|x|^2-2C E\mathrm{Re}(\bar x y)$. Only the $\pm1$ residuals give a linear term. By (13) its coefficient after factoring out twice the real pairing with $x_M$ is $v+C^2u-C(1-\tau)=(1-C)(v-Cu)$. The quadratic terms from those residuals are nonnegative. For the other sectors drop the positive squares and use (15).

For direction $D$, one has $\langle V,e\rangle_D=\mathrm{Re}(V\bar e-Ve)$ and $`|e|_D^2=1-\mathrm{Re}\,e^2`$. The difference from the trace expression before the squared residual is $`2C\,\mathrm{Re}\,E[eR(C/2)]`$. The extra nonmain term in the change of the expression is therefore $2C$ times the real part of the nonmain coefficient at $-1$ of $R(C/2)$. Only odd frequencies contribute to this coefficient. Thus (19) still applies with the additional subtraction of $2CtM$.

The following two tests are lower bounds on $D_\ast$ minus (11). Strict positivity of **either** proves a strict loss versus $P_\ast$.

**Trace.** Take $C=d/(1-u t^2)$ and put $\bar C=d/(1-Ut^2)$. The main contribution before subtracting the squared residual is $`t^2[1-v+(1-u)C]`$. Use $C\le\bar C$, $(1-u)C\ge(1-U)\bar C$, $1-C\le t^2$ and $`N_T(C)\le N_T(d)`$ by the decreasing table entries. The main residual has zero coefficient at 1. The sum of the squared moduli at $-1,3$ is

```math
p_0^2[2(1-Cu)^2+2r_t^2]\le p_0^2[(1+R)^2+(R-1)^2].
```

Consequently use

```math
T=t^2[1-V_b+(1-U)\bar C-2U x_1 s_0 th-\bar C Q_b]
 -\frac{(p_0\sqrt{(1+R)^2+(R-1)^2}+tM)^2+t^2 N_T(d)^2}{1-U}.
 \tag{20}
```

**Direction.** Take $C=d-2p_0$. The main linear expression including $D_\ast$ is

```math
1-vt^2-2C[d-(1+r_t)p_0]+C^2[1-u(t^2+p_0)].
```

The coefficients at $1,-1$ are real. Their projected norm is the absolute value of their difference, since $2E\sin^2\phi=1$ in every offset frame. Substituting $C=d-2p_0$ gives the difference

```math
d-C(1-ut^2)-(1+r_t-Cu)p_0
=-(r_t-1)p_0+Cu(t^2+p_0).
```

Since $1\le r_t\le R$, the first term is nonpositive and the second is nonnegative. The larger of their absolute values therefore bounds the absolute difference. The frequency $3$ coefficient has modulus $`(r_t-1+Cu)p_0`$ and its imaginary projection is orthogonal to frequency 1. Its projected norm costs at most $\sqrt{2}$ times that modulus, allowing for the angular offset. Put

```math
L_*^2=\max\{(R-1)p_0,\,CU(t^2+p_0)\}^2+
              2(R-1+CU)^2p_0^2 .
```

Use the bound $\sqrt2\thinspace tM$ for the remaining odd part in directional norm. Discard the nonnegative $`2C(r_t-1)p_0`$ in the main linear expression, leaving $1-C^2-vt^2-u C^2(t^2+p_0)$. Now $`1-C^2=(1+d)t^2+4(d-p_0)p_0`$ and $1-C=t^2+2p_0$. This gives

```math
\begin{split}
 D={}&[4(d-p_0)-U C^2]p_0-2CtM
       +t^2[1-V_b-U C^2+d-C Q_b]\\
    &-2U x_1 s_0 th(t^2+2p_0)
       -\frac{(L_*+\sqrt2\,tM)^2+t^2 N_D(C)^2}{1-U}.
 \end{split}
 \tag{21}
```

In both tests, odd and even parts are orthogonal even after projection onto a real direction, by opposite vertices.

**Complete cover.** The only free variables in (20)–(21) are $t,h\in[0,1]$ and $0\le p_0\le (1-t^2)/2$. For $(t,p_0)\ne(0,0)$ set $b=\max(t,p_0)$ and $`(t,p_0)=b(r_0,l_0)`$. Chart 0 uses $`(r_0,l_0)=(1,j)`$ and $0\le b\le1$, chart 1 uses $(j,1)$ and $0\le b\le1/2$, with $0\le j\le1$. In chart 0 test $T/b^2$, and in both charts test $D/b$, cancelling $b$ before interval evaluation. This avoids a zero margin at the optimizer. The routine `cover` bisects closed boxes in $(b,j,h)$, clipping $d-2p_0$ at zero and discarding boxes strictly infeasible by that constraint. Nonnegative matrix norms are bounded by evaluating at entrywise upper bounds, using

```math
\left\|\begin{pmatrix}a&b\\c&d\end{pmatrix}\right\|
 =\tfrac12(\sqrt{(a+d)^2+(b-c)^2}+\sqrt{(a-d)^2+(b+c)^2}).
```

With $\epsilon_1=.0023$, (15) gives $D_b\in[.22556,.22557]$. The verifier returns the following counts.

| Chart | Splits | Infeasible | Trace | Direction | Leaves | Maximum depth |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 3678 | 42 | 1561 | 2076 | 3679 | 22 |
| 1 | 8 | 1 | 0 | 8 | 9 | 7 |

Each split replaces one closed box by two covering it, so the leaf count equals the split count plus one. Every feasible leaf passes a strict test after cancellation. At the actual origin $t=p_0=0$ one has $\alpha=1,\beta=0$ and zero residual norm. The projection gives $P=P_\ast$ almost everywhere in the chosen phase and reflection. This proves $A=B$ through 1 and identifies all maximizers up to phase and reflection.

## 4. Phase perturbations with threefold symmetry

Return to (5)–(6) for $1\le a\le1.471$. In this section $F$ is a real bounded function invariant under two scan steps. The pupil $P_\ast e^{-i\epsilon F}$ transforms under two steps by $e^{2\pi i/3}$ and is exactly dark for all $\epsilon$. The gradients on each vertex triple are related by rotations through $2\pi/3$ and the rates are constant on that triple. Each triple therefore has zero gradient sum and isotropic second moment, so (10) is an equality for the trace and $EV=0$. The score is smooth in $\epsilon$.

The shift through one step, compensating the baseline phase, preserves the score. It splits $F$ into a part fixed by the shift and a part changing sign, with no mixed Hessian term. The former stays in sector 1 and cannot have a positive second variation. The first derivative vanishes on both parts by optimality and shift symmetry, respectively. Hence it suffices to treat

```math
F(r,\theta+\pi/3)=-F(r,\theta).
 \tag{22}
```

At the first vertex set $`(b_0,b_1,b_2)=e^{i\theta}L_4`$, and define real functionals

```math
\begin{aligned}
 d_0+i g &= -i\int p b_0 F\,d\mu/X,&
 d_1+i h &= -i\int p b_1 F\,d\mu/Y,\\
 k &= \int \mathrm{Re}(p b_2)F\,d\mu/Y+(Z/Y)g,&
 c &= u+v .
\end{aligned}
```

Here $g,h,k$ denote scalars only in this perturbation calculation. Since $p$ is carried to its conjugate by reflection $\theta\mapsto-\theta$ and the $b_j$ are carried to their negative conjugates, $`d_0,d_1`$ depend only on the reflection-even part and $g,h,k$ only on the odd part.

**Expansion.** The coefficient of $\epsilon^2$ in $J(P_\ast e^{-i\epsilon F},a)/B(a)$ is

```math
\begin{split}
  \mathcal Q(F)={}&k^2+2gh-cg^2\\
     &+[d_1+(1-2u)d_0]^2+2d_0d_1-cd_0^2
       -\int |K|F^2\,d\mu/Y .
 \end{split}
 \tag{23}
```

Indeed after removing the vertex phase, the linear field and radial terms alternate in sign. The radial intensity-gradient component in units of $XY$ has first variation $`\pm(d_0+d_1)`$ and the tangent has first variation $\pm k$. Write $x''=-\int p f_1 F^2d\mu/X$ and $y''=-\int p g_1 F^2d\mu/Y$. At second order the radial coefficient is $`d_0d_1+gh+\mathrm{Re}(x''+y'')/2`$ and the intensity coefficient in units of $X^2$ is $d_0^2+g^2+\mathrm{Re}x''$. Expanding the factors $1/W$ and $1/D_\ast$ in (10) yields (23), since $\mathrm{Re}(\tau x''+y'')=-\int |K|F^2d\mu/Y$.

### 4.1. A rank-three sign test

On odd functions use the Hilbert norm $`\Vert F\Vert _\ast^2=\int |K|F^2d\mu/Y`$. Let $`U_0,U_1,U_2`$ represent $g,h,k$ in this norm. With $`B_i=\mathrm{Re}(p b_i)`$, the representers are $Y/|K|$ times the rows of the following matrix applied to the column of $B_i$.

```math
\begin{pmatrix}
 -1/X&0&0\\
 0&-1/Y&0\\
 -Z/(XY)&0&1/Y
 \end{pmatrix}.
 \tag{24}
```

All three are bounded, odd and satisfy (22). Their Gram matrix follows by congruence from $`Y\int B_iB_j/|K|\thinspace d\mu`$. Let $`L=cU_0-U_1`$. Completing the square in (23) yields

```math
\mathcal Q(F)=k^2+h^2/c-\langle L,F\rangle_*^2/c-\|F\|_*^2.
```

For the stronger norm with the extra square, the dual inner product becomes

```math
[A,B]=\langle A,B\rangle_*-
       \frac{\langle A,L\rangle_*\langle B,L\rangle_*}{c+\|L\|_*^2}
```

by direct rank-one inversion. The odd quadratic form is strictly negative with a uniform margin in the original norm if

```math
m=c-[U_1,U_1]>0,\qquad
 \Delta=m(1-[U_2,U_2])-[U_1,U_2]^2>0 .
 \tag{25}
```

This is the positive-definiteness test for the diagonal matrix with entries $c,1$ minus the dual Gram matrix of $`U_1,U_2`$. Equivalently the map to $(h/\sqrt c,k)$ has norm less than one in the stronger norm.

For a positive test use the explicit choice

```math
F=.457428\,U_0+.237968\,U_1+U_2 .
 \tag{26}
```

The interval calculation in §5 gives

| $a$ | $m$ | $\Delta$ in units $10^{-9}$ | $\mathcal Q(F)$ in units $10^{-9}$ |
|---|---:|---:|---:|
| 1.470656126 | $`>.51`$ | $[1.715,1.812]$ | $[-3.578,-3.335]$ |
| 1.470656127 | $`>.51`$ | $[-.516,-.420]$ | $[.795,1.039]$ |

In particular (26) improves on the full sector optimum at the second radius for all sufficiently small nonzero $\epsilon$. The formula gives a single phase-only pupil for all exposures. Positivity persists just to the left by continuity. The first row is a failing control for the same construction and a negative test for the entire odd subspace.

**An explicit finite increment.** Both signs also hold for $\epsilon=10^{-14}$. Here the increment is chosen for a simple analytic error bound. From (4), each $`|b_i|<2`$, and (24)–(26) give $`\Vert F\Vert _\infty<24`$ using $|K|\ge.285$ and $Y,|Z|\le1.015$. Continue the score ratio in $\epsilon$ to the complex disk $|\epsilon|\le R_0=10^{-4}$ by using the trace formula, replacing conjugated moments by the conjugate of their evaluation at $\bar\epsilon$ and expanding real and imaginary parts by half-sums and half-differences. This is valid since the trace formula is exact on the real line for these pupils.

Each moment kernel before division by $X,Y$ has modulus at most 2 in $d\mu$ from the plane wave with its constant subtracted for the field. Thus each normalized moment changes by at most $`2\cdot24R_0/((1-24R_0)\cdot.55)<.01`$, also for the reflected factors. At zero the moduli are $1,1,|Z|/Y$. Hence $`|q-1|<.021`$, the denominators $W,D_\ast$ have modulus above $.97$, and the two gradient components in the rotating frame have moduli below $1.03,1.90$. The continued ratio has modulus below 6. It is even by the scan shift. By the Cauchy coefficient estimate the remainder after the quadratic term is at most

```math
\frac{6(\epsilon/R_0)^4}{1-(\epsilon/R_0)^2}<10^{-11}\epsilon^2.
```

At $1.470656127$ this gives an absolute score advantage above $4\cdot10^{-39}$, while the same construction at $1.470656126$ scores below $B$. This small finite advantage certifies strictness only.

### 4.2. Excluding earlier positive threefold second variations

This step is only for the restricted threshold $a_{\rm ph}$. The global bounds in §§3 and 4.1 already give the stated interval for $a_\ast$. The goal here is to compare quadratic forms at different radii without assuming that $`A>B`$ is monotone.

**Branch derivatives.** All derivatives in this subsection are in $a$ unless specified. First keep $\lambda_0$ fixed. The principal terms of $`(f_1,g_1,h_1)`$ have derivatives bounded in magnitude by $(.37,1.11,.37)$ by the alternating series. The nonprincipal terms have derivative bounds $(.009,.041,.041)r^4$ by (4). Differentiating the argument of $K$ using $|\mathrm{Im}(p\thinspace \partial K)|/|K|$ gives

```math
|\partial_a p|\le .36 r^4,\qquad |\partial_{\lambda_0}p|\le .20 r^4 .
```

For example the numerator in the first test is at most $`[.041+.009\lambda_0+.053(1.11+.37\lambda_0)]r^4`$ and the denominator at least $.285+.717\lambda_0$. For $`\partial_{\lambda_0}`$ the numerator bound is $(.003+.053)r^4$. As in (7), the partial derivatives in $a$ of $X,Y,Z$ differ from the derivatives of their principal integrals by less than

```math
\tfrac3{11}(.36\cdot.068+.053^2\cdot1.11/2+.053\cdot.041)<.008.
```

Here $|\partial\mathrm{Re}p|\le |p-1|\thinspace |\partial p|$. Their partial derivatives in $\lambda_0$ have bounds $`\tfrac3{11}\cdot .20\cdot .068<.0038`$.

Let $b=u(1-u)+v(1-v)$. For increments of the moments and radius, the differential of the right side of (6) is

```math
\frac{\tau\,dY-Y((\tau+2b)dX/X+2b\,da/a)}{X}.
 \tag{27}
```

`radius_box` uses the principal integrals from (4) through order 19 widened by $.00062$ for values and $.008$ for partial derivatives. The omitted tails are covered by the slack in the preceding inequalities. It checks that (27) on the $\lambda_0$ partial has modulus less than one uniformly on $[0,2]$. Thus the fixed point is unique and smooth here. Its derivative is the $a$ partial of the right side divided by one minus the $\lambda_0$ partial. These operations give enclosures for total derivatives of $X,Y,c,\lambda_0$. For $Z$ the code widens the enclosure of $X$ by $.00124$ and that of $X'$ by $.016+.0076|\lambda_0'|$. These are twice the separate error bounds relative to the common principal integral and its derivative. In particular $`|\lambda_0'|<2`$.

**Odd perturbations.** To compare operators use the same measure for every radius. Change variables to $\psi=\sqrt{|K|/Y}\thinspace F$ in $L^2(\mu)$. Write $\chi=3\theta$ and define

```math
U_i^{\rm num}=\frac{-\mathrm{Re}(\bar K b_i)}{r\sin\chi},\qquad
 (T_0,T_1,T_2)=
 \left(\frac YX U_0^{\rm num},\
 U_1^{\rm num}-\frac{cY}{2X}U_0^{\rm num},\
 -U_2^{\rm num}+\frac ZX U_0^{\rm num}\right).
 \tag{28}
```

Values at removable zeros are taken by limits. The three kernels for $g,h-cg/2,k$ against $\psi\thinspace d\mu$ are respectively

```math
r\sin\chi\,\frac{T_i}{\sqrt{Y}|K|^{3/2}} .
 \tag{29}
```

For every $1\le a\le1.471$ the verifier proves the six strict inequalities

```math
T_i>0,\qquad
       T_i'-\tfrac12(Y'/Y+3\,\partial_a\log |K|)T_i>0.
 \tag{30}
```

The derivative in the logarithm is along the branch. Thus the three kernels have the same pointwise sign and increasing magnitudes. On this subspace (23) reads $`\mathcal Q=k^2+2g(h-cg/2)-\Vert\psi\Vert_{L^2(\mu)}^2`$. Replacing $\psi$ by $\mathrm{sgn}(\sin\chi)|\psi|$ preserves oddness and (22), preserves the norm, and makes the three integrals nonnegative and at least as large as their previous absolute values. The weights and their reciprocals are uniformly bounded, so transfer back to $F$ at another radius preserves boundedness. For that replacement $k^2+2g(h-cg/2)$ is nondecreasing with $a$. Consequently (25) at the control radius excludes all positive odd variations back to 1.

**Verification of (30).** `stable_box` uses 88 intervals of $a$ and 100 of $r$. Its `Jet` pairs enclose a value and its derivative. Expand $K$ and $b_i/r$ through $\ell=18$ in $\zeta=e^{i\chi}$. Coefficients of $K$ are real on even powers, and those of $b_i/r$ are $i$ times real coefficients on odd powers. For indices $j$ of $b_i/r$ and $l$ of $K$, the product for (28) uses $\sin((j-l)\chi)/\sin\chi$. For $j-l=1$ use 1, for 3 use $[-1,3]$ by the triple-angle identity, and otherwise use $[-|j-l|,|j-l|]$, reversing the sign for negative indices. If $K_0$ is the principal term, enclose the logarithmic derivative by

```math
\frac{K_0'}{K_0}\ \pm\
 \frac{\sum_{l\ne0}|K_l'|+|K_0'/K_0|\sum_{l\ne0}|K_l|}
      {K_0-\sum_{l\ne0}|K_l|}.
 \tag{31}
```

Here $K_l$ denotes the coefficient of $\zeta^l$. In the code the center uses the truncated principal term, and the sums in (31) include bounds on all omitted terms, including the omitted principal tail. This follows by subtracting the center times $K$ from $K'$.

For the error estimates use the Fourier norm $`\sum_j(1+|j|)|b_j|`$, which is submultiplicative and accommodates the sine quotient. For each component of $e^{i\theta}L_1$ and $e^{i\theta}L_4/r$ and its $a$ derivative, the tail is below $10^{-8}$. Indeed the total at degree $\ell\ge19$ is at most $2\ell(\ell+1)1.471^{\ell-1}/(\ell-1)!$ by (4), and the sum is at most twice the first bound. The truncated norms are below 3 for values and 4 for derivatives by direct summation. Thus the tails of $K,K'$ are at most $3\cdot10^{-8},5\cdot10^{-8}$ and their truncated norms at most $9,18$. The product rule gives error below $10^{-6}$ in each $U_i^{\rm num}$ and its derivative. The six lower bounds from (30) in the order of that display, first all values then all derivative tests, are $.0826,.1776,.3348,.0314,.1424,.3296$.

**Even perturbations.** For each fixed radius let $`D_0,D_1`$ bound the dual norms of $`d_0,d_1`$. Dropping the negative term $-c d_0^2$, the positive part of (23) in this subspace is bounded relative to $`\Vert F\Vert _\ast^2`$ by

```math
(D_1+(1-2u)D_0)^2+2D_0D_1.
 \tag{32}
```

Here $`u<1/2`$. For $b_i/r$ let $S_i$ be the sum of absolute Fourier coefficients. Its imaginary part is a sum of nonconstant cosines, so its angular root mean square is at most $S_i/\sqrt2$. Including $p$ gives $(.708+.053)S_i$ as an upper bound by (7)'s pointwise phase estimate. If $K_{\rm lo}$ is the lower denominator in (31), one may take

```math
D_i^2=\int_0^1
  \frac{3r^4 Y}{K_{\rm lo}}\left(\frac{(.708+.053)S_i}{X_i}\right)^2dr,
                    \qquad (X_0,X_1)=(X,Y).
```

Interval upper sums on the same boxes give (32) at most $.7862$.

Combining both parities, the second variation cannot be positive for any of (22) through the control radius. The strict margin in (25) persists on a neighborhood by continuity, as does positivity of (26) at the upper endpoint. The preserving part of a threefold perturbation was already covered by sector optimality. Section 3 handles radii below 1. This proves the claimed enclosure of $a_{\rm ph}$.

## 5. Validated integrals for the ratio control and the two sign tests

The routine `moments` computes the three components of (5) and the six upper-triangular entries of $`\int B_i B_j/|K|\thinspace d\mu`$ for (24). It encloses the full $\lambda_0$ interval at each radius. The last two columns specify the angular and radial rules below.

| $a$ | Center of $\lambda_0$ interval | Half-width | Angles $N$ | Panels $M$ |
|---|---:|---:|---:|---:|
| 1 | 0.404178772013416 | $10^{-15}$ | 128 | 25 |
| 1.470656126 | 0.145711152874 | $10^{-11}$ | 64 | 20 |
| 1.470656127 | 0.145711152486 | $10^{-11}$ | 64 | 20 |

The image under (6) lies strictly inside each input interval, proving that the enclosed moments apply to a fixed point. At $a=1$ the image is in $[.40417877201341562,.40417877201341570]$. The resulting bounds

```math
\begin{aligned}
r_f&\in[1.179771833789157,1.179771833789158],\\
r_t&\in[1.179770510501879,1.179770510501880]
\end{aligned}
```

are disjoint. For the first sample of $P_\ast$, `ratio_control` verifies that $Y r_t-Z$ encloses zero while $Y r_f-Z$ excludes zero.

**Analytic bounds.** Integrate against $dr\thinspace d\chi/(2\pi)$ with $3r^2$ inside the integrand. For fixed real $\chi$ extend $r$ to disks of radius $1/16$ about $[0,1]$. Separately, at real $r$ extend $\zeta=e^{i\chi}$ to $1/2\le|\zeta|\le2$. Conjugated factors are extended by conjugating coefficients and reversing powers of $\zeta$, leaving $r$ unchanged. Real parts use half-sums. Write $|K|$ in the formulas as the product of the principal square roots of $K$ and its reflected factor.

Use $`(A,\lambda_{-},\lambda_{+})=(1,.40,.41)`$ for the ratio control and $(1.471,.14,.15)$ for the two sign tests, so $a\le A$ and $`\lambda_{-}\le\lambda_0\le\lambda_{+}`$. In both extensions each component kernel has modulus below 4, and $K$ and its reflection have real part above $.2$ and modulus below 7. For real arguments the principal term of $K$ is at least

```math
1+\lambda_{-}-(3+\lambda_{-})A^2/8+(5+\lambda_{-})A^4/192-(7+\lambda_{-})A^6/9216,
```

by positivity of $f_0$ and monotonicity of this lower polynomial. For $`(R_0,Z_0)=(17/16,1),(1,2)`$ subtract the absolute sums in (4) through order 24 with moment multiplier $\ell+\lambda_{+}$, using the factors

```math
R_0^{\ell-1}-1\quad(n=1),\qquad
        R_0^{\ell-1} Z_0^{|(1-n)/3|}\quad(n\ne1)
```

in addition to $A^{\ell-1}$. The first follows from the binomial theorem for displacement from a real center. For individual kernel bounds use the second factor also at $n=1$. With $b=1$ or $1.3$ respectively, $Z_0^{|(1-n)/3|}\le b^{\ell+1}$. A tail majorant for these tests is $2b\cdot4(A R_0 b)^{24}/24!$, covering also the combined multiplier. The stated bounds follow by rational arithmetic. The nine integrands have modulus below $10^6$, since even the product integrands are bounded by $4\cdot 7^2\cdot4^2\cdot5^3$.

**Angular average.** The $N$ equally spaced points of the circle give error at most $2\cdot10^6/(2^N-1)$, since the Laurent coefficients are bounded by $10^6 2^{-|j|}$ and only nonzero multiples of $N$ alias into the mean. The integrands are even and $\pi$-periodic in $\chi$, so $N/4+1$ nodes with endpoint half weights suffice. The roots are obtained by half-angle square roots and integer-interval complex multiplication.

**Radial average.** Divide $[0,1]$ into $M$ equal panels. On each, use a positive 24-point rule rescaled from the uniform probability measure on $[-1,1]$. `quad_rule` constructs approximate Legendre nodes, then verifies positivity, inclusion in the interval, and absolute errors at most $10^{-24}$ in each monomial moment through degree 47. No assertion about the exact roots is needed. The ratio of panel half-width to analytic radius is $b=8/M$. Taylor expansion about the center and Cauchy's estimate bound the radial error by

```math
10^6\frac{3b^{48}+2\cdot10^{-24}}{1-b}.
```

The factor 3 covers both the true average and the weight sum in the tail. One can first estimate the angular error at each real $r$, then the radial error of the finite angular average. The sum is below $10^{-12}$ per integral in the two sign tests and $2\cdot10^{-17}$ at $a=1$. At the nodes (4) is truncated after degree 24, inflating each real and imaginary component by $10^{-18}$ before further interval operations. The quadrature allowance is added afterward.

## 6. Why the weighted norm comparison cannot finish the problem

Section 3 uses the unit-modulus constraint only through $`\Vert P\Vert _\nu=1`$. At $a=7/5$ that enlarged class already beats $B(a)$. This gives a check on the scope of the method.

Indeed take $D_2=r e^{-2i\theta}$ and set

```math
P_\epsilon=\frac{P_*+\epsilon D_2}{\sqrt{1+\epsilon^2\|D_2\|_\nu^2}} .
```

The summands are orthogonal in $L^2(\nu)$ and have the same two-step character, so the test is dark and has unit weighted norm. For $\epsilon\ne0$ the modulus near $r=0$ stays strictly below one. This disqualifies it as a phase-only competitor.

The unscaled moments of $D_2$ in the convention of §1 are $`(i f_2,i g_2,-2i f_2)`$ at the first vertex, where

```math
(f_2,g_2)=
 \sum_{j\ge0}\frac{(-1)^j a^{2j+1}}{2^{2j+1}j!(j+2)!}
              \frac{3}{2j+5}(1,2j+2).
```

In the expansion leading to (23), $g=f_2/X$, $h=g_2/Y$, $k=(2+Z/X)f_2/Y$, and $`d_0=d_1=0`$. The second derivatives of the normalized field and radial moment now both equal $`-\Vert D_2\Vert _\nu^2`$. Therefore the coefficient of $\epsilon^2$ in the score ratio becomes

```math
\frac{2f_2g_2}{XY}+\frac{(2+Z/X)^2 f_2^2}{Y^2}
       -c\,\frac{f_2^2}{X^2}-\frac1Y\int |K|r^2\,d\mu > .35 .
```

The verifier sums ten terms for $`f_2,g_2`$ with error $10^{-8}$ and uses the integrated principal polynomial through order 19 for the last integral, adding $.022$ for the tail and all other harmonics by §2. This obstruction concerns this particular relaxation, and leaves the actual phase-only comparison at $1.4$ undecided.

## Scope of the conclusion

The uniform comparison uses every character of an arbitrary measurable pupil and the full photon normalization. The sharp short interval refers to the onset of an improving quadratic phase direction with threefold symmetry. Extending that short interval to the global threshold would require, in particular, excluding competitors outside this perturbative analysis on the remaining radii above 1. No such exclusion is asserted here.

