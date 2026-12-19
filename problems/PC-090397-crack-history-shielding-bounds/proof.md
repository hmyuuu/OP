# Full-slope bounds and localization for PC-90397

**Partial result.** Let $p:[0,3]\to\mathbb R$ be Lipschitz, zero on $[0,1]$ and at 3, with $|p'|\le1$ a.e. Let $P=0$ on $[0,1]$ and $P(x)=\min(x-1,3-x)$ thereafter. For the finite capacity difference $D$ of the question, I obtain the following computer-assisted bounds.

| Class | Certified conclusion |
|---|---|
| Single turn | $`0.09073869<D(P)<0.09088308`$ |
| All admissible histories | $`D(p)<0.093705`$ |
| All histories with $`\lvert p(2)\rvert\le17/24`$ | $`D(p)<0.090619<D(P)`$ |

In particular $`B(p)<1.033 B(P)`$. Any history with $B(p)\ge B(P)$, after possibly changing its sign, satisfies

```math
 p(2)>17/24,\qquad \|P-p\|_\infty<7/24,\qquad
 \|P'-p'\|_{L^1}<7/12 .
```

Indeed $P-p$ increases weakly to $x=2$ and decreases weakly thereafter. The model is invariant under angular reflection. These conclusions cover intermediate slopes, including functions with no finite partition into monotone pieces.

The [proposal by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419) and its [pinned proof](https://github.com/DelicateNorman/crack-history-shielding/blob/21ef5a69a8f0253679fc417ed7301d65658fbce8/proof.md) give the reduction $B=\pi D/2$, quadratic-order optimality, a global full-slope upper bound $0.1735$, and the single-turn interval $(0.09062,0.09100)$. I use their tip argument, shear and variational principles, rederived below. The improvements here use a fixed even trial field, exact minimization in a finite set of odd angular modes with **unrestricted radial dependence**, and a bound on a weighted cut with a mass constraint. The upper bound loses information in all three steps. **Whether $B(p)\le B(P)$ always holds remains open in this work.**

## 1. From the gap to an interface at $x=1$

On the cylinder of circumference $2\pi$ and length 3, $C_\delta(p)$ is the minimum of the Dirichlet integral with value 1 at the left end, 0 at the right end and 0 on $y=p(x)$ for $x\ge\delta$. This closed affine trace problem has a unique minimizer by coercivity on the variation space. It is harmonic away from the slit and between 0 and 1 by truncation. Define $`G_\delta=e^{-\delta}\partial_\delta(1/(2C_\delta))`$ and $`B=\lim_{\delta\downarrow0}\log(1/\delta)(1-G_\delta(p)/G_\delta(0))`$.

Here is the near-tip calculation needed to take this limit. In a right half disk of radius $R=1/2$ centered at $(0,0)$, use polar coordinates $\rho,\phi$ with $`|\phi|<\pi/2`$. On each of the two sectors $`\delta<\rho<R`$ the minimizer $u$ differs from $`u_*=2|\phi|/\pi`$ by a bounded harmonic function zero on the rays. In log radius the sectors are rectangles. The sine modes of order $2j$, $j\ge1$, from the two ends have bounded coefficients. Their radial factors are the ratios of $`\sinh(2j\,\text{distance to opposite end})`$ to $\sinh(2j\log(R/\delta))$. For small $\delta$ they are bounded by $2(\delta/\rho)^{2j}$ and $2(\rho/R)^{2j}$, respectively. Derivatives in angle or log radius satisfy the same estimates up to a factor $O(j)$. Thus on $\sqrt\delta\le\rho\le2\sqrt\delta$,

```math
 |\nabla(u-u_*)|\le C\delta/\rho.
```

For the derivative at this $\delta$ fix a smooth radial cutoff $\chi$, equal to 1 below the band and 0 above it, with $|\chi'|\le C/\sqrt\delta$. The flow of $V(X)=\chi(|X|)X$ moves the tip to $\delta e^t$ while preserving the ends and the rest of the slit as required. Pullback fixes the space of competitors. Its energy tensor is differentiable in $L^\infty$ and coercive for small times. Subtracting the two Euler equations and testing by the minimizer difference bounds the change in gradient in $L^2$ by $O(|t|)$ at fixed $\delta$. Stationarity thus makes the effect of re-minimizing $O(t^2)$. Differentiating the Jacobian and inverse derivatives gives

```math
 \delta C_\delta'=\int(\mathrm{div}V\,|\nabla u|^2-2\nabla u^t DV\nabla u)
 =\int \rho\chi'(\rho)\big(|\nabla u|^2-2u_\rho^2\big)\,\rho\,d\rho\,d\phi
 =-4/\pi+O(\delta).
```

Here $`u_*`$ contributes $`(4/\pi)\int\chi'(\rho)\,d\rho=-4/\pi`$, and the band estimate bounds the error. At any other fixed $`0<\delta<1`$ a cutoff reaching just past the tip and supported before $x=1$ gives differentiability by the same argument. Integration yields $C_\delta=(4/\pi)\log(1/\delta)+c(p)+O(\delta)$. In the release ratio the derivative ratio is $1+O(\delta)$ and the other factor is $`(C_\delta(0)/C_\delta(p))^2`$. Consequently

```math
 D(p)=\lim_{\delta\downarrow0}(C_\delta(p)-C_\delta(0))=c(p)-c(0),
 \qquad B(p)=\pi D(p)/2 .
```

Write $v=p'$, $R_0=(0,3)\times(0,2\pi)$, and $T=(1,3)\times(0,2\pi)$. Shearing by $(x,y)\mapsto(x,y+p(x))$ pulls the energy back to the matrix

```math
 A_v=\begin{pmatrix}1&-v\\-v&1+v^2\end{pmatrix}.
```

It is uniformly positive definite since its determinant is 1 and trace at most 3. If $U_\delta$ is the straight minimizer, write the pulled-back field as $U_\delta+w$. Subtract the straight energy and use stationarity of $U_\delta$. In the limit this gives

```math
 D(p)=\min_{w\in H^1_0(R_0)}
 \left\{\int_{R_0}|\nabla w|^2+
 \int_T \nabla(U+w)^t(A_v-I)\nabla(U+w)\right\},                 \tag{1}
```

where, writing $a_j=j/2$,

```math
 U(x,y)=\sum_{j\ge1,\ j\ {\rm odd}}
 \frac{2}{\pi a_j}\frac{\sinh(a_j(3-x))}{\sinh(3a_j)}\sin(a_j y).
```

Indeed $U_\delta$ converges to the bounded rectangle solution with constant 1 on the left and 0 on the remaining sides. Bounded harmonic compactness and odd reflection after subtracting side values give the boundary values away from the left corners, with double reflection at the right corners. Bounded solutions are unique by logarithmic barriers at the exceptional corners. This gives uniform gradient convergence on $\overline T$, and the series follows by separation of variables. At finite gap the variations have zero traces on the ends and on the slit lips, with matching traces across the gap. Their spaces decrease to $`H^1_0(R_0)`$. The minimizers of the subtracted problems are bounded in $H^1$ by coercivity, Poincaré and the bounded loads on $T$. Any weak limit has all zero traces. Lower semicontinuity of the positive quadratic part and testing with fixed zero-trace variations prove (1).

For $u=(U+w)|_T$, let $f_j$ be the sine coefficients of $u(1,y)$ with normalization $1/\pi$. Put

```math
 d_j=a_j\coth a_j,\qquad
 \ell_j=\begin{cases}2/(\pi\sinh a_j)&j\text{ odd},\\0&j\text{ even},\end{cases}
 \qquad
 C_*=\sum_{j\ge1,\ j\ {\rm odd}}\frac{4}{\pi a_j}
                     (\coth a_j-\coth(3a_j)).
```

Then our working formula is

```math
 D(p)=C_*+\min_u\left\{
 \int_T\nabla u^t A_v\nabla u+
 \pi\sum_{j\ge1}(d_j f_j^2-2\ell_j f_j)\right\}.                 \tag{2}
```

The minimum is over $H^1(T)$ fields zero on the two horizontal sides and at $x=3$, with $`\sum d_j f_j^2<\infty`$. To see this, write $`U_j,U'_j`$ for the values and derivatives of the sine coefficients at 1. The least energy of $w$ on the left is $`\pi\sum d_j(f_j-U_j)^2`$ by the modes $`\sinh(a_j x)/\sinh a_j`$. The remaining straight terms on the right, integrated by parts, give $`\pi\sum(2f_j U'_j-U_j U'_j)`$. Now $`d_j U_j-U'_j=\ell_j`$ and $`\pi\sum U_j\ell_j=C_*`$. The harmonic extension on the left glues to $u-U$, so this elimination works in both directions.

## 2. A full-slope comparison with a fixed kernel

Fix positive integers $L,N$. In (2) take

```math
 u=W+\sum_{n=1}^N z_n(x)\sin(ny),\qquad
 W=\sum_{i=0}^{L-1} F_i(x)\sin((i+1/2)y).
```

The $F_i$ will be continuous piecewise linear, fixed independently of the history, with $F_i(3)=0$. The $z_n$ vary freely in $H^1(1,3)$ with $z_n(3)=0$. The fixed field $W$ is even about $y=\pi$, and the sum involving the $z_n$ is odd. Denote

```math
 b_n(x)=\frac1\pi\int_0^{2\pi}W(x,y)\cos(ny)\,dy
 =\sum_{i=0}^{L-1}\frac{2(i+1/2)F_i(x)}{\pi((i+1/2)^2-n^2)}.
```

Write $`k=\sqrt{2}\,n,\ \rho_n=n\coth n`$ for a given mode. Define

```math
 H_n(z)=\rho_n z(1)^2+\int_1^3(z'^2+k^2 z^2),\qquad
 T_{n,v}(z)=n\int_1^3v(b_n z'-b_n' z),\qquad
 R_n(v)=\sup_z\{2T_{n,v}(z)-H_n(z)\}.
```

Let $E_W$ be the right side of (2) evaluated at $W$ and constant slope $+1$, including $`C_*`$. This reference is only an algebraic trial cost. The $v$-linear term at $W$ vanishes by parity.

In the odd part, increase $1+v^2$ to 2. The only even-odd coupling comes from the shear term and equals $`2\pi\sum T_{n,v}(z_n)`$, since $`\int W_y\sin(ny)=-\pi n b_n`$. The sign in minimizing is immaterial by $z\mapsto-z$. Thus

```math
 D(p)\le E_W-\int_T(1-v^2)W_y^2-\pi\sum_{n=1}^N R_n(v).           \tag{3}
```

The middle term will handle slopes of magnitude below one.

For the inverse of $H_n$ use

```math
 r=\frac{k-\rho_n}{k+\rho_n},\quad
 l(x)=e^{k(x-1)}+r e^{-k(x-1)},\quad
 q(x)=e^{k(3-x)}-e^{-k(3-x)},\quad
 J=2k e^{2k}(1+r e^{-4k}).
```

Here $l'(1)=\rho_n l(1),\ q(3)=0$, and $l'q-lq'=J$. The Green function is $l(s)q(t)/J$ for $`s<t`$, extended by symmetry. For this mode set

```math
 A_n=l'b_n-lb_n',\qquad B_n=-q'b_n+qb_n',\qquad
 K(s,t)=\pi\sum_{n=1}^N\frac{n^2}{J} A_n(s) B_n(t)\quad(s<t),     \tag{4}
```

where each summand uses its own $k,r,l,q,J$. This kernel may have either sign.

The squared dual norm $R_n(v)$ is obtained by applying $T_{n,v}$ in both variables of the Green function. Its mixed derivative includes $+\delta_{s=t}$, since the jump of the first-variable derivative as the second variable increases through the first is $J/J=1$. Away from the diagonal the two first-order operations give $`-A_n(s)B_n(t)/J`$ for $`s<t`$. Hence

```math
 R_n(v)=n^2\int_1^3 b_n^2 v^2-
          \frac{2n^2}{J}\int_{s<t} A_n(s)B_n(t)v(s)v(t)\,ds\,dt.   \tag{5}
```

For a direct justification the representing field at $s$ is
$`n[q(s)\int_1^s v A_n-l(s)\int_s^3 v B_n]/J`$,
by testing against the Green function at $s$. Differentiating the integrals adds $n v b_n$ to the terms from the two prefactors. Substitution into $T_{n,v}$ proves (5) for bounded measurable $v$.

Put $`C_+=E_W-\pi\sum R_n(1)`$, $z=(1+v)/2$ and
$d(s,t)=z(s)(1-z(t))+z(t)(1-z(s))$.
Then $0\le z\le1$, $\int_1^3z=1$ by closure, and $2d=1-v(s)v(t)$. Bessel's inequality gives $`\pi\sum_{n\le N}n^2 b_n(x)^2\le\int W_y(x,y)^2\,dy`$ at each $x$. On subtracting $C_+$ from the upper bound (3), the diagonal terms from (5) combine with the middle term of (3) to give

```math
 -\int_1^3(1-v(x)^2)\left[\int_0^{2\pi}W_y(x,y)^2\,dy-\pi\sum_{n\le N}n^2 b_n(x)^2\right]dx\le0 .
```

The remaining difference is $`2\int_{s<t}K(s,t)(v(s)v(t)-1)\,ds\,dt`$. We conclude

```math
 \displaystyle D(p)\le C_+-4\int_{1<s<t<3}K(s,t)d(s,t)\,ds\,dt . \tag{6}
```

There is no omitted-mode error in (6). Every finite choice of these modes gives an admissible family of upper trials.

## 3. From the continuous class to a finite lower bound for the integral

Partition $[1,3]$ into $2m$ equal cells $I_i$ of width $1/m$, indexed from zero. Let $w_{ij}$ be any lower bounds on $K$ for $`s\in I_i,\ t\in I_j,\ s<t,\ i\le j`$, up to null sets. For $`i<j`$ decrease them if necessary so that $`2w_{ij}\le w_{ii}+w_{jj}`$. Put $`x_i=m\int_{I_i} z`$. Since $d\ge0$, the integral in (6) multiplied by $m^2$ is bounded below by

```math
 F(x)=\sum_i w_{ii} x_i(1-x_i)
 +\sum_{i<j} w_{ij}(x_i+x_j-2x_i x_j).                           \tag{7}
```

The first term follows by symmetry on each cell square. The constraints are $x_i\in[0,1]$, $\sum x_i=m$. For a restricted comparison we additionally require

```math
 g\le\sum_{i<m} x_i\le m-g
 \quad\Longleftrightarrow\quad |p(2)|\le 1-2g/m                      \tag{8}
```

for an integer $0\le g\le m/2$. The unrestricted case has $g=0$.

In direction $`e_i-e_j`$ the quadratic coefficient of $F$ is $`2w_{ij}-w_{ii}-w_{jj}\le0`$. If two fractional entries belong to the same half, move along that direction to one endpoint of the feasible interval without increasing $F$. Repeat until at most one fractional coordinate remains in each half. If any remain, there are two with sum one by integrality of the total. Since the endpoints of (8) are integers, those two coordinates can also be rounded in either direction while keeping feasibility. Concavity again lets us choose an endpoint without increasing the value. Thus a lower bound for every binary assignment is valid for the continuous problem. The binary assignments serve only to bound (7).

For binary labels, $F$ is the sum of weights between unlike labels. The following relaxation is useful even for signed weights. Fix $`0<c<m`$ and process cells from left to right. At cell $j$, partition its predecessors into $`I=\{i<j:i<c\}`$ and $`II=\{i<j:i\ge c\}`$. If the proposed label differs from exactly $a$ labels of $I$ and $b$ labels of $II$, charge the sum of the $a$ smallest $w_{ij}$ in $I$ plus the $b$ smallest in $II$. Each such charge is a lower bound for the actual contribution. Different steps can choose their lowest weights independently.

Minimize the sum of charges by dynamic programming. Up to $c$, retain just the least cost for each number of plus labels. For each final prefix count $b_0$ separately, continue retaining the least cost for each plus count since the split. These counts and the current index determine both prices for the next step. Taking the minimum over the two incoming labels therefore gives the exact minimum of the relaxed charges by induction. Complementing every label permits $2b_0\ge c$. Impose (8) at the midpoint and exactly $m$ plus labels at the end. The code also prunes counts that cannot meet these constraints even with all remaining labels available. If $Q_{\rm cut}$ is the resulting minimum, then

```math
 D(p)\le C_+-4 Q_{\rm cut}/m^2.                                    \tag{9}
```

## 4. Evaluating the upper certificates

The following details specify the numerical proof in `verify_all.py`. The two choices of $W$ are generated by `propose_even` and rounded to multiples of $10^{-13}$. Each $F_i$ uses $M$ equal intervals of length $h=2/M$. As a way of finding good fields, the generator iterates linear solves using the average response for auxiliary slopes changing sign at indices $M/2+s$ with $s$ in the indicated list. These auxiliary slopes need not close. Only the resulting $F_i$ enter the certificate. All stated bounds use (8) and closed histories.

| Scope | $M$ | $L$ | $N$ | Shifts $s$, inclusive | $2m$ | $c$ | $g$ |
|---|---:|---:|---:|---|---:|---:|---:|
| Global | 96 | 30 | 144 | $-5,\ldots,7$ | 768 | 331 | 0 |
| Restricted | 80 | 20 | 100 | $-12,\ldots,-5$ and $5,\ldots,14$ | 480 | 205 | 35 |

For $E_W$ use (2) with $v=1$. The right integral divided by $\pi$ is $`\sum_i\int(F_i'^2+2(i+1/2)^2F_i^2)`$, integrated exactly by linear interpolation. For $R_n(1)$ the solver `odd_gain` eliminates the interiors of the $M$ intervals exactly. On each one decompose $z_n$ into the solution of $`-z_n''+k^2z_n=0`$ with given endpoint values and a zero-endpoint remainder. They are orthogonal for the interior energy. The nodal energy matrix per interval has diagonal $k\coth(kh)$ and off-diagonal $-k/\sinh(kh)$, by integration by parts. Add $\rho_n$ at the first node and fix the last node to zero. Put $\alpha=\tanh(kh/2)/k$, the integral of either homogeneous nodal basis function. With $`b_0,b_1`$ the values of $b_n$ and $`b'=(b_1-b_0)/h`$, integration by parts in the load gives the nodal vector

```math
 n(-b_0-2\alpha b',\ b_1-2\alpha b').
```

The remainder load is the constant $-2nb'$. Its squared dual norm is $4n^2(b')^2(h-2\alpha)/k^2$, since the solution with unit forcing and zero ends is $`k^{-2}(1-\phi_0-\phi_1)`$ for the two homogeneous nodal functions $`\phi_0,\phi_1`$. Add these gains to the nodal squared dual norm, computed by tridiagonal elimination. For a separate consistency check on (4), the verifier also multiplies each load by the corresponding single-turn sign and checks that the cut lower bound for this word does not exceed $`\pi\sum (R_n(P')-R_n(1))`$, with the factor $4/m^2$ included.

To enclose (4), set $\Delta=1/m$. The fine cells subdivide every interpolation interval. For a cell $[a,a+\Delta]$ bound $A_n$ scaled by $e^{-k(a-1)}$, and $B_n$ scaled by $e^{-k(3-a-\Delta)}$. In the interior

```math
 A_n'=k^2 l b_n,\qquad B_n'=-k^2 q b_n .
```

Since $`l>0,q\ge0`$, the one-sided endpoint values enclose the factors whenever $b_n$ has one sign on the cell. Otherwise use interval evaluation over the entire cell. Explicitly, before scaling, the two factors at $x$ are

```math
 e^{k(x-1)}[kb_n-b_n'-r e^{-2k(x-1)}(kb_n+b_n')],\qquad
 e^{k(3-x)}[kb_n+b_n'+e^{-2k(3-x)}(kb_n-b_n')].
```

For cells $i\le j$ the product of the scaled factors has multiplier

```math
 \frac{\pi n^2}{2k(1+r e^{-4k})}\exp[-k\Delta(j-i+1)] .
```

Take the lower endpoint of the product, using the upper multiplier when that endpoint is negative. For speed one may skip distant pairs in a mode. The code charges **every** entry the product of the largest absolute bounds for both scaled factors and the largest upper multiplier in the skipped range. It sums the lower bounds, rounds down and then enforces the inequality used for (7). The resulting signed integer graph is in units of $10^{-30}$.

| Scope | Upper bound for $C_+$ | Lower bound for $4Q_{\rm cut}/m^2$ | Upper bound in (9) |
|---|---:|---:|---:|
| Global | 0.1209842271 | 0.0272795105 | 0.0937047165 |
| Restricted | 0.1174622418 | 0.0268433112 | 0.0906189305 |

Each displayed quantity is rounded outward separately, with the subtraction performed before display rounding. Here $1-2(35)/240=17/24$.

## 5. Independent enclosure of the comparator

The upper trial is (2) itself. For a lower trial on $T$ let $\psi$ be any continuous bilinear finite element function, without trace restrictions, and $`J_0\nabla\psi=(\psi_y,-\psi_x)`$. Completing the square, using $`J_0^t A_v^{-1}J_0=A_v`$, gives

```math
 \int_T\nabla u^t A_v\nabla u\ \ge
 -2\int_0^{2\pi}u(1,y)\psi_y(1,y)\,dy-\int_T\nabla\psi^t A_v\nabla\psi .
```

The rotated field is divergence free with continuous normal component across cell edges because tangential derivatives of the traces agree. Only the left boundary contributes. If $b_j$ are the cosine coefficients of $\psi(1,y)$ with normalization $1/\pi$, then $`-a_j b_j`$ are the sine coefficients of its derivative. Minimizing the interface quadratic in (2) term by term yields

```math
 D(p)\ge C_*-\int_T\nabla\psi^t A_v\nabla\psi
              -\pi\sum_{j\ge1}\frac{(\ell_j-a_j b_j)^2}{d_j}.          \tag{10}
```

For $P$ both fields use $192\times512$ uniform rectangular cells of sizes $h=2/192,\ d=2\pi/512$. The slope reversal at $x=2$ is a mesh line. With corner values $a,b,c,e$ at lower left, upper left, lower right and upper right, set $X=c+e-a-b,\ Y=b+e-a-c,\ Z=e+a-b-c$. The contribution to either right-hand energy for slope $v=\pm1$ is

```math
 \frac{(d/h)(3X^2+Z^2)+2(h/d)(3Y^2+Z^2)-6vXY}{12}.
```

This follows by integrating the affine partial derivatives of the bilinear function. Primal traces on the three fixed sides are checked exactly. The routine `propose` uses floating transforms and tridiagonal solves to propose the two arrays. The verifier rounds the nodes as in Section 4 and uses only the rounded trials.

Let $H=512$, with boundary node values $V_r,\ 0\le r\le H$. For $1\le j\le H$, the required coefficient, sine for the primal and cosine for the dual, is

```math
 b_j=\frac2H\left(\frac{\sin(\pi j/(2H))}{\pi j/(2H)}\right)^2
 \sum_{r=0}^H{}' V_r\,\mathcal T(\pi jr/H),
```

where $\mathcal T$ is the chosen trigonometric function and the prime gives half weight to the endpoints. This is direct integration of the linear hats, with zero primal endpoint values. Here $`b_j=f_j`$ in the primal case. Parseval applied to the derivative leaves

```math
 R=\sum_{j>H} a_j^2 b_j^2
 =\frac{1}{\pi d}\sum_{r=0}^{H-1}(V_{r+1}-V_r)^2
   -\sum_{j=1}^H a_j^2 b_j^2.
```

For the primal derivative the constant cosine mode vanishes by the endpoint condition. Before the factor $\pi$, the omitted series in either (2) or (10) is bounded above by

```math
 (1+10^{-8})\coth(H/2)\,(2/H)R+10^{-30}.
```

Indeed use $2|xy|\le10^{-8}x^2+10^8 y^2$ in energy units, and bound the residual load by
$`(1+10^8)\sum_{j>H}\ell_j^2/d_j<10^{-30}`$.
This last estimate already holds for $H\ge128$ by $|\ell_j|\le 2e^{-j/2}$ there and geometric summation. The primal tail is also at least $-10^{-30}$ by completing the square, and the dual sum is nonnegative. The two trials yield lower endpoint $0.0907386945$ and upper endpoint $0.0908830781$ after outward display rounding.

## 6. Verification and scope

Run the following in this directory with Python 3.10 or newer. No packages, downloads or input files are required.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B verify_all.py
~~~

The arithmetic in the checks uses integers and intervals with endpoints in units of $10^{-30}$, rounded out by integer floor and ceiling division. The only floating-point computations generate candidate nodes. They need no error estimate because the variational arguments apply to every accepted set of rational nodes.

* The square root of 2 uses integer square root. The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by tangent addition and the angle range. The first 24 terms of each arctangent have error at most $`5^{-49}/49<10^{-30}`$.
* For $0\le x\le1024$ evaluate $e^{-x/8192}$ through degree 20, widening by $10^{-30}$ since $`8^{-21}/21!<10^{-30}`$, then square 13 times. Cosines reduce to $[0,\pi/2]$ and use degree 48 with $`2^{50}/50!<10^{-30}`$. Sines use complementary angles.
* In $`C_*`$ the sum stops at $j=63$. The omitted terms are bounded by $`\sum_{j\ge65}16e^{-j}/(\pi j(1-e^{-j}))<10^{-26}`$, which is the widening used. All finite angular restrictions in Section 2 are trial choices. The only infinite interface tails needed for Section 5 are controlled there.

The script refuses optimized mode, rejects deliberately invalid primal and even-field traces, and tests the cut recursion against exhaustive small signed examples. The bounds follow from the continuum inequalities and the full integer checks, independently of the small tests. The captured stdout is in `verification_output.txt`.

The remaining range includes paths arbitrarily close to $P$ and $-P$. The loss from fixing $W$ and relaxing the cut is not controlled by the distance to those paths. Neither the numerical gap nor the localization proves the sign of $D(p)-D(P)$ throughout that range.

