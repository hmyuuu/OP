# PC-90133 · A certified denominator bound for one leader and three pursuers

**Partial result.** If the survival exponent is $\beta=p/q$ with $p,q$ positive integers, then

```math
q>5.643\times 10^{2089}.
```

I also obtain a globally stable characterization of the ground state by two scalar equations. It yields a closed interval of length $11\times 10^{-4180}$ for $\beta$. The *least* denominator of any rational in this interval is between $5.643\times 10^{2089}$ and $5.644\times 10^{2089}$. The calculation identifies a rational attaining that interval minimum. There is no assertion that this rational equals $\beta$.

For each column of the following table and **every** nonzero integer polynomial $P$ of degree at most $d$ and maximum absolute coefficient at most $10^a$, the same certificate gives

```math
|P(\beta)|>10^a/2^{13872}.
```

| $d$ | 2 | 3 | 4 | 6 | 8 | 12 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $a$ | 1390 | 1042 | 833 | 594 | 462 | 318 | 243 |

These are finite exclusions. **Whether $\beta$ is irrational remains open here.**

### Relation to previous work

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1683) gives $`q>4\times 10^{52}`$ from the correctly rounded $T_8$ entry of [Dahne and Salvy, §§3.8–3.9 and Table 3](https://arxiv.org/pdf/2003.08095v2). They certify the eigenvalue by the method of particular solutions and discuss the exponent $-(2\beta+3/2)$. [Biroli, Eqs. (18)–(27) and Supplements II–V](https://arxiv.org/pdf/2611.35079v1) introduced the quartic symmetry and continued fraction used here, reported a numerical cross-check to 115 digits and searched for polynomial relations for $\nu=2\beta$ through degree 12 with coefficients below $10^6$. The degree-12 column here also excludes integer polynomials in $\nu$ of height at most $10^{314}$, by substituting $2x$ for the variable.

My additions are a branch-selection proof by decay and contraction, a uniform inverse error estimate on the whole ground-state strip, a finite backward evaluation with a proved tail bound, and the arithmetic certificates. No published numerical enclosure or unproved convergence or root-selection assumption is used as input. All finite tests below are in the accompanying standard-library Python verifier. Run `python3 verify_all.py` to reproduce the supplied stdout.

## 1. Geometry and the first mode

Orthogonal projection off $(1,1,1,1)$ gives standard three-dimensional Brownian motion in a cone. Projection preserves the three differences $`x_0-x_i`$. The inward unit normals have mutual scalar products $1/2$, so we may take them as

```math
n_1=(1,-1,0)/\sqrt2,\qquad n_2=(1,0,-1)/\sqrt2,\qquad n_3=(0,-1,-1)/\sqrt2.
```

Let $T$ be the unit vectors with $`n_i\cdot x>0`$ for all $i$. The projected initial direction is $c=(1,-1,-1)/\sqrt3$, and the radius is $\sqrt3/2$. Only those three edges are absorbing. Interchanges of pursuers act as symmetries. See also [Ratzkin and Treibergs, §§1–2](https://arxiv.org/pdf/math/0505274v1).

Write $u$ for the positive first Dirichlet eigenfunction on $T$ and $\lambda_1$ for its eigenvalue under $-\Delta_{S^2}$. We use standard Dirichlet spectral theory on a connected Lipschitz domain, in particular simplicity and positivity of the lowest mode. For clarity, the exponent conversion in the question follows directly from scaling. Let $W(x)$ be survival to time one starting at $x$. Then survival to $t$ is $W(x/\sqrt t)$ and the heat equation gives $\Delta W+x\cdot\nabla W=0$ inside the cone with zero lateral boundary values. For a spherical Dirichlet mode with eigenvalue $`\lambda_j=\nu_j(\nu_j+1)`$, $`\nu_j>0`$, the radial coefficient satisfies

```math
f''+(2/r+r)f'-\lambda_j f/r^2=0.
```

This follows by projection in the angular weak equation. The bounded solution is a constant times $`r^{\nu_j}\mathbb E[\exp(-r^2 U/2)]`$, where $U$ has beta distribution with parameters $`\nu_j/2,(\nu_j+3)/2`$. Substitution and integration by parts verify it, and the other indicial exponent is $-\nu_j-1$. The first coefficient is positive by positivity of $W$ and $u$. For $`0<r\le1`$ each coefficient is bounded by $`e^{1/2}r^{\nu_j}|f_j(1)|`$. Parseval therefore bounds the remainder after the first mode by $O(r^{\nu_2})$ in angular $L^2$. This holds pointwise at $c$ too, by the interior $L^2$ to supremum estimate for $`\Delta_y+r^2 y\cdot\nabla_y`$ on a fixed ball about $c$ inside the cone, applied to the remainder at $ry$ and integrating the angular bound over radii. Hence

```math
\beta=\nu_1/2=(\sqrt{1+4\lambda_1}-1)/4.
```

Set $V=(-1,-1,-1)/\sqrt3$, $E=(2,-1,-1)/\sqrt6$, $J=V\times E$. Use coordinates $x=V\cos\theta+(E\cos\phi+J\sin\phi)\sin\theta$. The first two walls cut out the lune $`|\phi|<\pi/3`$. The third inequality holds throughout this sector for $`0<\theta\le\pi/2`$. At $c$ we have $\phi=0$, $\cos\theta=1/3$. The positive lune eigenfunction $(\sin\theta)^{3/2}\cos(3\phi/2)$ has eigenvalue $15/4$. The cap $`x\cdot c>1/\sqrt3`$ lies in $T$ since $n_i\cdot c=\sqrt{2/3}$, and has positive Dirichlet eigenfunction $3(x\cdot c)^2-1$ of eigenvalue 6. Strict domain monotonicity gives

```math
15/4<\lambda_1<6.
```

## 2. Corner expansion and the quartic operator

Use a variable $\lambda\in[15/4,6]$ and put $t=\tan(\theta/2)$, $s=(1-\cos\theta)/2$. The radial solution regular at the pole for order $`m>0`$ is proportional to

```math
R_m(\theta)=\frac{t^m}{\Gamma(m+1)}h_m(s),\qquad
h_m(s)=\sum_{n\ge0}b_n s^n,\quad b_0=1,\quad
b_{n+1}=\frac{n(n+1)-\lambda}{(n+1)(n+m+1)}b_n .
```

Indeed substitution into $`R_m''+\cot\theta\,R_m'+(\lambda-m^2/\sin^2\theta)R_m=0`$ gives precisely these coefficients. The identities

```math
(\partial_\theta+m\cot\theta)R_m=R_{m-1},\qquad
(\partial_\theta-m\cot\theta)R_m=-[\lambda-m(m+1)]R_{m+1}
```

follow by matching coefficients. The same series formula works for the negative half-integer orders when needed formally.

At $\lambda=\lambda_1$ the ground state is even in $\phi$ by simplicity. The even Dirichlet Fourier basis on the lune has orders $m_k=3k+3/2$, $k\ge0$. Projecting onto these cosines in the sector gives the radial equation above. Finite energy excludes its singular solution at zero. With a positive normalization we have

```math
u=\sum_{k\ge0}(-1)^k a_k\,(\sqrt2\, t)^{m_k} h_{m_k}(s)\cos(m_k\phi),\qquad a_0=1 .
```

The first cosine is positive in the sector, so its projection is strictly positive at small radii. At $\theta=\pi/2$ the Fourier coefficients are bounded, and $h_m(1/2)\ge1-3/(m+1)$ for $m\ge9/2$ since the terms from $n=2$ on are nonnegative. Consequently $a_k=O(2^{-3k/2})$. This argument uses the full angular interval out to the equator. The series and its fixed-order derivatives converge locally for $`0<\theta<\pi/2`$ up to the two incident sides. Indeed the radial power series and its fixed-order $s$ derivatives are uniformly bounded on compact subsets of $`|s|<1`$ for $m\ge3/2$ by the coefficient recursion. Derivatives of the remaining factors cost only polynomial factors in $m$ away from the pole. In local smooth coordinates, derivatives of order $j$ near the pole are $O(\theta^{3/2-j})$ by the same geometric decay. The other corners are equivalent by symmetry. In these Cartesian coordinates one can use the swaps of coordinates 2 and 3 and of coordinates 1 and 2 with both their signs reversed. These generate the permutations of the three inward normals and preserve the quartic operator below.

Let $L=-i x\times\nabla$ and $`\mathcal O=\sum_{i=1}^3 L_i^4`$ in the original Cartesian axes of the displayed normals. Each rotation generator commutes with the spherical Laplacian. The wall reflections are signed coordinate permutations, so $\mathcal O$ commutes with them too, including the axial-vector sign change. Odd reflection extends $u$ smoothly across the open edges, and $\mathcal O u$ vanishes there.

Here is the corner calculation, with azimuth measured from the bisector. Put $Z=L\cdot V$, $L_\pm=L\cdot(E\pm iJ)$. On the eigenvalue equation at $\lambda$ the result is

```math
\mathcal O=D(Z)-\frac{\sqrt2}{6}\{Z,L_+^3+L_-^3\},\qquad
D(m)=-\frac76m^4+(\lambda-5/6)m^2+\lambda^2/2,
```

where $`\{A,B\}=AB+BA`$. To see this, the Cartesian components, in some order, are $`-Z/\sqrt3+(\zeta^j L_++\zeta^{-j}L_-)/\sqrt6`$ with $\zeta^3=1$, $\zeta\ne1$, $j=0,1,2$. Summing fourth powers keeps only terms with net shift $0,\pm3$. Use $`[Z,L_\pm]=\pm L_\pm`$ and $`L_\pm L_\mp=\lambda-Z^2\pm Z`$. For zero shift the sums of the 12 words of type $`ZZL_+L_-`$ and the 6 of type $`L_+L_+L_-L_-`$ are respectively

```math
-12Z^4+(12\lambda-10)Z^2+2\lambda,\qquad
6(\lambda-Z^2)^2-4(\lambda-Z^2)+6Z^2 .
```

Their weights are $1/6$ and $1/12$, in addition to $Z^4/3$. The verifier checks these identities by expanding every ordering on the grid $`m,\lambda\in\{0,1,2,3,4\}`$. This suffices by interpolation, since a zero-shift word has degree at most four in each variable (every raising step has a matching lowering step). For a triple shift the four placements of $Z$ give twice the anticommutator.

On $R_m e^{im\phi}$ the operators $`L_\pm=e^{\pm i\phi}(\pm\partial_\theta+i\cot\theta\,\partial_\phi)`$ shift the order by $\pm1$ with factors $`-[\lambda-m(m+1)]`$ and $-1$, respectively. Thus on $R_m\cos(m\phi)$ the downward shift by three has coefficient $\sqrt2(2m-3)/6$ and the upward shift has coefficient

```math
\frac{\sqrt2}{6}(2m+3)\prod_{i=0}^2[\lambda-(m+i)(m+i+1)] .
```

Crucially the downward shift from $3/2$ vanishes. The shifted series still starts at order $3/2$, with at most polynomial extra growth of its coefficients in the scaled basis. Hence $\mathcal O u$ is in $H^1_0(T)$ and solves the same Dirichlet eigenproblem, first on compactly supported tests and then by density. Simplicity gives $\mathcal O u=\kappa_1 u$.

We will need $\kappa_1\ge0$. For real rotation fields $`X_i=i L_i`$, integrate $`\int u\sum_i X_i^4u`$ twice by parts after excising corner disks of radius $\epsilon$. The fields are divergence free. The boundary term is the normal flux of

```math
\sum_i \big(u X_i^3u-(X_i u)(X_i^2u)\big)X_i .
```

On an open edge its normal component vanishes by reflection, since the vector field is equivariant under the wall reflection by oddness of $u$ and the signed permutation of the $X_i$. The corner flux is $O(\epsilon)$ by the derivative bounds above. Thus $`\kappa_1\int u^2=\sum_i\int (X_i^2u)^2\ge0`$.

## 3. The branch forced by the ground state

Work on the strip $`\mathcal S=\{15/4\le\lambda\le6,\ \kappa\ge0\}`$. Write $m=m_k$ in the following definitions.

```math
\begin{aligned}
\Delta_k&=\kappa-D(m),\\
A_k&=\frac{k}{2}\prod_{i=1}^3\frac{\lambda-(m-i)(m-i+1)}{m-i+1}\quad(k\ge1),\\
B_k&=4(k+1)(m+1)(m+2)(m+3).
\end{aligned}
```

Comparing the coefficients in $\mathcal O u=\kappa_1 u$ gives, at the true pair,

```math
A_k a_{k-1}+\Delta_k a_k+B_k a_{k+1}=0,
```

with the first term omitted at $k=0$. Indeed the coefficient in the $R_m$ basis is $(-1)^k 2^{m/2}\Gamma(m+1)a_k$, which accounts for the signs and the factors in $`A_k,B_k`$.

For any pair in $\mathcal S$ define $r_k$ by the infinite backward recursion

```math
r_k=T_k(r_{k+1}),\qquad T_k(z)=\frac{-A_k}{\Delta_k+B_k z},\qquad 0\le r_k\le1/6\quad(k\ge2).
```

For $k\ge2$, $m\ge7.5$ and

```math
\Delta_k\ge m^4,\qquad 0<-A_k\le m^4/6,\qquad B_k/m^4<10/3.
```

For the first bound use $`7/6-(31/6)/m^2-18/m^4>1`$, for the second bound each positive factor of $-A_k$ apart from $k/2$ is less than $m$, and for the third use $k+1=(m+1.5)/3$ and evaluate the decreasing ratio at $7.5$. Thus each $T_k$ maps $[0,1/6]$ into itself and has Lipschitz constant at most $5/9$ there. Backward iteration from arbitrary terminal data in that interval converges for each fixed index to a unique such tail. Set $`r_1=T_1(r_2)`$. Here $`\Delta_1>355`$, $B_1=2145$, and

```math
A_1=\frac{(\lambda-3.75)(8.75-\lambda)(15.75-\lambda)}{78.75}.
```

The first two numerator factors have product at most $6.25$ with derivative bounded by 5 in magnitude. Hence $0\le A_1\le1$, $`|\partial_\lambda A_1|\le1`$, and $-0.003\le r_1\le0$.

Why must these be the true ratios? Put $`e_k=a_k-r_k a_{k-1}`$ at the true pair. The three-term equation gives

```math
e_k=-\frac{B_k}{\Delta_k+B_k r_{k+1}}e_{k+1}.
```

The multiplier in absolute value is eventually below 2 since $`B_k/\Delta_k\to8/7`$. But $e_k=O(2^{-3k/2})$ from the equatorial coefficients. Iterating to infinity gives $e_k=0$ for every $k\ge1$. In particular no division by a possibly zero Fourier coefficient or asymptotic assumption on the ratios was needed.

On the entire strip now set $a_0=1$, $`a_k=\prod_{i=1}^k r_i`$ and define

```math
\begin{aligned}
G_m&=m h_m(1/3)+(4/9)\partial_s h_m(1/3)
     =\frac{m}{3}\big(4h_{m-1}(1/3)-h_m(1/3)\big),\\
H&=\kappa-D(3/2)+(315/2)r_1,\\
F&=\sum_{k=0}^\infty(-1)^k a_k G_{m_k}.
\end{aligned}
```

The expression for $G_m$ follows by applying $`\sin\theta\,\partial_\theta`$ at $c$ to $`(\sqrt2\,t)^m h_m`$ and using the lowering identity. The first row gives $H=0$ at the true pair. The order-three rotation about $c$ fixes $u$, so its tangent gradient vanishes there. The differentiated expansion at $c$ therefore gives $F=0$.

## 4. Uniform inverse estimate

For two pairs in $\mathcal S$, denote differences by $\delta$ and put $X=\max(|\delta\lambda|,|\delta\kappa|/12)$. We prove

```math
X\le40\max(|\delta H|,|\delta F|).
\tag{1}
```

In particular the ground-state pair is the unique simultaneous zero on this strip. All terminating decimals in the estimates are exact rationals. The verifier checks the main constant inequalities using rational arithmetic.

**Ratio bounds.** For $k\ge2$ the logarithmic derivative of $-A_k$ in $\lambda$ has absolute value at most

```math
1/18.75+1/29.75+1/42.75<0.112.
```

Along a line segment joining the pairs, parameterized by $v\in[0,1]$, the bound on $`|\partial_v\log\Delta_k|/X`$ for $`X>0`$ is $`(m^2+6+12)/m^4<0.024`$. Interpolating along the segment between the two input pairs with $z$ fixed therefore gives

```math
|\delta r_k|\le (0.112+0.024)X/6+(5/9)|\delta r_{k+1}|\le0.06 X
```

where the last inequality follows by iterating the first one and summing the geometric series. For $k=1$ we obtain

```math
|\delta r_1|\le\left(\frac1{355}+0.003\,\frac{38.25+2145(0.06)}{355}\right)X<0.0045X
```

for $`X>0`$. It follows that $`|\delta H-\delta\kappa|\le(8.25+157.5\cdot0.0045)X<9X`$ for distinct pairs.

**Radial bounds.** Write $`c_n=b_n/3^n`$ in the series for $h_m(1/3)$, and use a prime here for $\partial_\lambda$. For $m\ge3/2$,

```math
c_1=-\frac{\lambda}{3(m+1)},\qquad
c_2=\frac{\lambda(\lambda-2)}{18(m+1)(m+2)},\qquad
0\le c_{n+1}\le c_n/3\quad(n\ge2).
```

Consequently $1/5\le h_m(1/3)\le1$, using $1+c_1$ and $`1+c_1+3c_2/2`$ as bounds. Also $`|c'_{n+1}|\le |c'_n|/3+c_n/9`$ for $n\ge2$. Summation gives

```math
|\partial_\lambda h_m(1/3)|\le
\frac1{3(m+1)}+\frac{(3/2)(10+24/6)}{18(m+1)(m+2)}
\le\frac1{m+1}.
```

Thus for $m\ge9/2$, $|G_m|\le4m/3$, $|G'_m|\le5/3$.

For the leading order we need a signed estimate. In $`G_{3/2}=\sum_{n\ge0}(3/2+4n/3)c_n`$ the $n=1$ derivative is $-17/45$. We have $c'_2\le10/157.5$. Since the recurrence multiplier $`[n(n+1)-\lambda]/[3(n+1)(n+m+1)]`$ decreases in $\lambda$ and is nonnegative for $n\ge2$, the positive part of $c'_3$ is at most $(10/157.5)(2.25/40.5)$, with subsequent positive parts dropping at least geometrically by $1/3$. This gives

```math
G'_{3/2}\le
-\frac{17}{45}+\frac{25}{6}\frac{10}{157.5}
+\frac{10}{157.5}\frac{2.25}{40.5}\left(\frac{11}{2}\frac32+1\right)
<-0.08 .
```

**Assembly.** Write $z=1/6$ and $`S(z)=\sum_{k\ge1}m_k z^{k-1}=4.5/(1-z)+3z/(1-z)^2`$. The product difference inequality applied to $a_k$ gives

```math
\begin{aligned}
\sum_{k\ge1}m_k|\delta a_k|
&\le (0.0045 S(z)+0.003\cdot0.06 S'(z))X,\\
|\delta(F-G_{3/2})|
&\le\left[\frac43(0.0045\cdot6.12+0.003\cdot0.06\cdot12.528)
+\frac53\frac{0.003}{1-z}\right]X
\le0.046 X.
\end{aligned}
```

Here $S(1/6)=6.12$ and $S'(1/6)=12.528$. If $X=|\delta\lambda|$ then $|\delta F|\ge0.034 X$. Otherwise $|\delta H|\ge3X$. This proves (1).

## 5. Evaluating the infinite residuals with integer intervals

Here the true parameters are unknown. All computations of $H,F$ are at a specified **trial pair** $(\lambda,\kappa)=(L/Q,K/Q)$, $Q=2^{14100}$. The two decimal integers in the verifier, divided by $10^{4270}$ and rounded down to the grid $1/Q$, specify this pair. They were found by numerical Newton iteration on truncations. Their quality is tested entirely by residuals. Use $N=5400$ and $M=3N+1$.

### Backward radial calculation

For $j\ge0$ let $`u_j=h_{j+1/2}(1/3)`$, independent of the eigenfunction notation of §1. The two ladder identities in §2, eliminating the derivative at $c$, give for $m=j+1/2$, $j\ge1$,

```math
u_{j-1}=(u_j+p_j u_{j+1})/2,\qquad p_j=1-\lambda/(m(m+1)).
```

In fact the lowering identity gives $`G_m=(m/3)(4u_{j-1}-u_j)`$, while the raising identity gives $`G_m=(m/3)(u_j+2p_j u_{j+1})`$. Run this recurrence for $d_j$ with $`d_M=d_{M+1}=1`$ down to $j=0$. For $j\ge2$, $0\le p_j\le1$, and $|p_1|\le1$. Thus $`1/5\le u_j\le d_j\le1`$ for $1\le j\le M+1$ by the radial bounds and induction. The two sequences can differ in normalization. Put $`C=u_1/d_1\in(0,1]`$.

For $`W_j=u_{j-1}d_j-u_j d_{j-1}`$ we have $`W_j=-(p_j/2)W_{j+1}`$ and $|W_{M+1}|\le1$. Therefore $|W_j|\le 2^{j-M-1}$. Telescoping $`u_j/d_j`$ from $j=1$ and using $d_j\ge1/5$ gives

```math
|u_j-Cd_j|\le25\,2^{j-M}\qquad(1\le j\le M).
```

At $j=0$ use $`|W_1|/d_1\le5\,2^{-M}`$. Write $`G^d_{m_k}=(m_k/3)(4d_{j-1}-d_j)`$ for $j=3k+1$. Then

```math
|G_{m_k}-C G^d_{m_k}|\le25m_k\,8^{k-N}\quad(0\le k\le N).
```

Let $`F_d=\sum_{k=0}^N(-1)^k a_k G^d_{m_k}`$, still with the exact infinite-recursion ratios. Since $|a_k|\le 6^{-k}$, the weighted errors up to $N$ sum to at most $100m_N6^{-N}$ by a geometric sum with ratio $6/8$ read backwards. The omitted tail is bounded by

```math
\frac43\sum_{k>N}m_k6^{-k}
=\frac43\,6^{-N}(m_N/5+18/25)\le m_N6^{-N}.
```

In particular the implementable upper bound is

```math
|F|\le |F_d|+101m_N6^{-N}.
\tag{2}
```

### Fixed-point details

The verifier represents intervals by two integers in units $1/Q$, with floor for lower and ceiling for upper endpoints. A signed right shift by 14100 gives the floor after division by $Q$. The radial recurrence uses the sign of $p_j$ in choosing endpoints. The ratio recursion starts with the **whole** interval $[0,1/6]$ at $r_{N+1}$, rounded outwards. At each step it encloses $|r_k|$ by dividing the interval for $|A_k|$ by that for $`\Delta_k+B_k r_{k+1}`$. The latter is positive. The only negative ratio at the trial point is $r_1$.

For auditing the scaled formulas, let $l=2m_k=6k+3$, $w=(l-4)(l-2)l$, and take $x,y,z$ to be $t(t+2)$ at $t=l-6,l-4,l-2$, respectively. Then

```math
\begin{aligned}
96\Delta_k&=96\kappa+7l^4-4(6\lambda-5)l^2-48\lambda^2,\\
96B_k&=48(k+1)(l+2)(l+4)(l+6),\\
-96 A_k&=6k(x-4\lambda)(y-4\lambda)(z-4\lambda)/w .
\end{aligned}
```

In the first line, replacing $Q\lambda^2$ by its floor needs a correction in $[-48,0]$ in the scaled numerator. In the cubic product multiplied by $Q$, flooring $Q\lambda^2,Q\lambda^3$ needs a correction in $`[-64,16(x+y+z)]`$. All these intervals are included. The nested sum starts at $S_{N+1}=0$ and uses $`S_k=-r_k(G^d_{m_k}+S_{k+1})`$. The code checks the positive sign of each parenthesis before multiplying. It adds $G^d_{3/2}$ to $S_1$ to get $F_d$. For $H$ the code uses units $1/(96Q)$ since $96B_0=15120$.

For $R=10^{4180}$, the exact integer checks, including (2), give

```math
\max(|H|,|F|)\le1/R .
```

The negative control shifts the first-row residual by $1/1024$ and requires rejection. Taking the other point in (1) to be the actual ground-state pair, already shown to be in $\mathcal S$ and to have zero residuals, gives

```math
|\lambda_1-L/Q|\le40/R,\qquad |\kappa_1-K/Q|\le480/R.
```

## 6. Exact arithmetic consequences

Set

```math
b_*=\left\lfloor\frac{\left\lfloor R\sqrt{1+4L/Q}\right\rfloor-R}{4}\right\rfloor,\quad
I=[(b_*-5)/R,(b_*+6)/R].
```

The inner floor is an integer square root of the floored radicand after scaling by $R^2$. The derivative of $(\sqrt{1+4\lambda}-1)/4$ is at most $1/8$ on the strip. Hence $\beta\in I$. Its decimal expansion begins $0.91287850208722812548727036737919442639342193101536\ldots$.

**Denominators.** Given a closed interval, the verifier finds strict outside neighbors $`a/b<c/d`$ with $bc-ad=1$ and mediant inside. It uses the Stern–Brocot search with consecutive moves in the same direction grouped by integer division. Only the final inequalities and determinant matter. For any $p/q$ inside,

```math
q=d(bp-aq)+b(cq-dp)\ge d+b .
```

The mediant attains equality. Here are the bounds on the actual interval minima $q_{\min}$, with $`l_*=\lfloor RL/Q\rfloor`$, $`k_*=\lfloor RK/Q\rfloor`$. The last column gives the integer $h$ such that $`h\times 10^{2086}<q_{\min}<(h+1)10^{2086}`$.

| Quantity | Closed interval | $h$ |
|---|---|---:|
| $\beta$ | $I$ | 5643 |
| $\nu_1$ | $2I$ | 5138 |
| $2\beta+3/2$ | $2I+3/2$ | 3074 |
| $\lambda_1$ | $`[l_*-40,l_*+41]/R`$ | 1206 |
| $\kappa_1$ | $`[k_*-480,k_*+481]/R`$ | 216 |

The output includes the full minimizing numerator and denominator for $I$.

**Polynomial exclusions.** We give a short way to verify many simultaneous approximations without requiring a correctness theorem for the routine searching for them. In this last argument write $D=2^{13872}$ and let $x$ be the left endpoint of $I$. The verifier checks $I\subset(0,1)$ and $`D\,|I|\le1`$. Define $v_0=D$ and $`v_j=\lfloor x v_{j-1}\rfloor`$ for $1\le j\le d$. Then

```math
|D\beta^j-v_j|\le2j
```

by induction, since the two errors from $x$ in place of $\beta$ and rounding are each at most one per step.

The integer matrix used initially has first row $`(D,v_1,\ldots,v_d)`$ and other rows $D$ times the remaining standard basis vectors. Divide its first column by $2^{24}$ exactly, alternating with row swaps and integer multiples of one row added to another, for $13872/24$ rounds. Every division is checked. Column rescaling commutes with all the row operations. Thus at the end the rows have the form

```math
(q,e_1,\ldots,e_d),\qquad e_j=q v_j-Dp_j ,
```

where the vectors $`(q,p_1,\ldots,p_d)`$ form a unimodular basis. Indeed they started with the first standard vector and the negatives of all the others. The approximate orthogonalization used to choose operations can make arbitrary decisions without affecting this invariant.

For each table entry the code verifies, with $W$ the maximum over these rows,

```math
W=\max_{\rm rows}\left(\sum_{j=1}^d |e_j|+d(d+1)|q|\right),\qquad 2\cdot10^a W<D .
```

Take $`P(X)=\sum_{j=0}^d c_j X^j\ne0`$ of height at most $10^a$. Some row has $`z=q c_0+\sum_{j=1}^d p_j c_j\ne0`$ by independence. Since $z$ is an integer,

```math
|qP(\beta)-z|\le 10^a W/D<1/2,\qquad |qP(\beta)|>1/2.
```

Here $`0<|q|\le W<D/(2\cdot10^a)`$, proving the asserted separation. This argument covers every polynomial in each finite range. Neither it nor the denominator computation supplies a bound for all heights, so irrationality remains undecided.
