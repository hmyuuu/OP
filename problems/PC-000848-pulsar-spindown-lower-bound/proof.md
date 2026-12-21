# A branch-independent positive lower bound on spin-down in PC-848

## Result and scope

Use the point-dipole normalization and the admissible class of [Mingzhe Li's PC-848 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15). Write $P=\psi_{\rm open}$, $`k=\int_0^P |A(p)|\,dp`$. All integrals below are in one meridional half-plane with the weights displayed explicitly.

**Theorem.** There are universal constants $`c,\kappa>0`$ such that **every** admissible solution, for **every** $`0<x_Y<1`$, satisfies

```math
       k\ge \kappa P,\qquad k\ge \kappa c/2 .
```

Thus **no cluster point has zero luminosity**, even for sequences with unbounded flux. In fact $`P_*=+\infty`$ requires $`k_*=+\infty`$. The proof uses a geometric bound involving the smallest radius where the separatrix has left a fixed narrow cone. Set

```math
 \epsilon=10^{-16},\quad L=\exp(10/\epsilon),\quad
 \delta=L^{-1},\quad \eta_0=10^{-20},\qquad
 \eta=\min\{\eta_0,\ \min_{\mathcal S,\ x^2/r^2\ge\delta}r\},
 \quad r=(x^2+z^2)^{1/2}.
```

One may take $\kappa=c^2/(1024 L^2)$, where the geometric bound and $c$ are

```math
             \eta^3 k+\eta P\ \ge\ c=10^{-110}\delta^3/L^2 .       \tag{1}
```

The inner minimum exists and is positive by the two endpoint conditions. A bounded family of pairs therefore also has a uniform radius of polar confinement of the separatrix. The constants are deliberately conservative. The bound is intended to distinguish zero from positive cluster values.

Two further necessary conditions are

```math
 A'(0)=-2,\qquad
 \int_0^\infty\frac{A(\psi(1,z))^2}{\sqrt{1+z^2}}\,dz\le 2k .       \tag{2}
```

The argument leaves existence near the light cylinder and the exact cluster set open. It permits vanishing open flux with positive limiting luminosity, but forces the current amplitude to diverge in that case. It does not select between positive numerical extrapolations.

The main steps are to bound stress entering the exterior by the wind power, and to use an auxiliary linear dipole and a specially chosen vector field to control both the separatrix and a weighted integral of the flux on the cylinder. Magnetic dominance forces the latter integral to grow if the luminosity gets too small relative to the flux. Section 7 combines the estimates.

## 1. Equations and the wind

Here are the hypotheses used. In $`x,z>0`$ the closed component adjacent to the inner equator has $`\psi>P`$, the open component has $`0<\psi<P`$, and their common $C^1$ interface has trace $P$. The current function $A$ is supported on the open side. Put

```math
 q=x^{-1}-x,\quad V=A(\psi)^2/(2x).
```

On the closed side put $V=A=0$. The equation in either component is

```math
                  \mathrm{div}(q\nabla\psi)=-AA'/x .
```

The normal pressure $q|\nabla\psi|^2/2+V$ agrees across the interface. Strict magnetic dominance forces the closed component into $`x<1`$. The interface cannot meet $x=1$ when $A(P^-)\ne0$, by pressure balance. We establish this nonvanishing below. The curve is a compact arc including its endpoints, with $`x_Y<1`$ and polar end $\theta_s(r)=\sqrt{Pr}(1+O(r))$. The stipulated dipole asymptotics are

```math
 d_0=x^2/r^3,\qquad \psi-d_0=O(r),\qquad \nabla(\psi-d_0)=O(1)
```

on both sides. The $C^1$ traces away from the origin, the bulk $C^2$ condition including light-cylinder passage, the closed Neumann and open constant equatorial data, and the zero axis trace are as in the proposal. In particular both gradients have finite limits at the tip. The current is $C^1$ up to one-sided endpoint limits, $A(0)=0$ and $A\le0$.

Measure $\theta$ from the positive $z$-axis. Let $s=\sin\theta=x/r,\ t=s^2$, and write $F(\theta)=\psi_\infty(\theta)$. On interior angles the rescalings $\psi(Rx,Rz)$ converge in $C^1_{\rm loc}$ to $F$ by the angular convergence and $r\psi_r=o(1)$. The rescaled divergence coefficient is $R^{-2}/x-x$. Passing to the weak equation gives

```math
 (sF')'=A(F)A'(F)/s,\qquad (sF')^2=A(F)^2.
```

The constant of integration is zero at the pole. Hence

```math
 -A(F)=sF',\qquad A(P^-)=-F'(\pi/2)<0,\qquad
 k=\int_0^{\pi/2} A(F)^2\,d\theta/s .                              \tag{3}
```

Here we used strict increase, the $C^1$ endpoint data, and $F(0)=0,F(\pi/2)=P$. In fact $`-A(p)>0`$ for $`0<p\le P`$ on the open side. If $A$ vanished at such a value, $F$ would reach it at a positive angle. The equation $F'=-A(F)/s$ has a locally Lipschitz right side in $F$ there, so uniqueness backwards would force $F$ to be constant locally. This also applies at $\pi/2$ using the one-sided data. In particular $`\max_{\mathcal S}x<1`$ by pressure balance.

For completeness put $\alpha=-A'(0)$. Since $(\log F)'=(-A(F)/F)/s$, an $`\alpha<2`$ would give $F\ge c_1\tan(\theta/2)^\beta$ near zero for some $`\alpha<\beta<2`$, contradicting $F=O(s^2)$. To see the other inequality, for all sufficiently large $z$ use the entire open strip $`0<x<1`$. With

```math
 M(z)=\int_0^1 x(1-x^2)\psi(x,z)\,dx
```

testing by $x^2$ gives $`M''=\int_0^1 x(4\psi-AA')\,dx`$. There is no boundary term since $q(1)=0$, $\psi(0,z)=0$ and $x^2q\to0$ at zero. The identity also follows distributionally. The weighted angular convergence gives $\psi=O(x^2/z^2)$ there. If $`\alpha>2`$, $`AA'/\psi\to\alpha^2>4`$ makes $M$ strictly concave on a tail, impossible for a positive function tending to zero. This proves the first part of (2).

## 2. Stress and the exterior estimate

For any scalar $v$ write

```math
 T[v]=q(\nabla v\otimes\nabla v-\tfrac12|\nabla v|^2 I),\qquad
 T_{\rm o}=T[\psi]+V I
```

in the open component. If $X=(u,v_2)$ is a multiplier, write

```math
 Q_X[p]=q\big(p^T DX\,p-\tfrac12\mathrm{div}X\,|p|^2\big)
                   -\tfrac12q' u |p|^2,\qquad
 B_X=\mathrm{div}X-u/x.
```

Product differentiation gives

```math
 \mathrm{div}(T[w]X)=Q_X[\nabla w]+(\mathrm{div}(q\nabla w))X\cdot\nabla w,
 \qquad
 \mathrm{div}(T_{\rm o}X)=Q_X[\nabla\psi]+V B_X .             \tag{4}
```

For $X=e_r=(x,z)/r$, $B_X=0$ and

```math
 Q_X[p]=(x/r)p_r^2+(xr)^{-1}p_\theta^2
```

where the components are orthonormal. For $`R>1`$ set

```math
 D_R=\{x>1,\ z>0,\ r<R\},\qquad
 \mathcal I(H)=\int_0^H\frac{A(\psi(1,z))^2}{\sqrt{1+z^2}}\,dz .
```

The equatorial flux vanishes since $e_r$ is tangential and $\psi$ is constant along the equator. On $x=1$ the outward normal of $D_R$ is $-e_x$, $q=0$ and $V=A^2/2$. Since $`e_r\cdot(-e_x)=-1/r`$ there, the wall contributes $`-\mathcal I(\sqrt{R^2-1})/2`$. On the arc the normal is $e_r$ and the length element is $`R\,d\theta`$. Thus (4) gives the following balance for the outward arc flux $\Phi_R$.

```math
 \begin{aligned}
 \Phi_R
 &=\int_{\arcsin(1/R)}^{\pi/2}
 \frac{(R^{-2}-s^2)((R\psi_r)^2-\psi_\theta^2)+A(\psi)^2}{2s}\,d\theta\\
 &=\int_{D_R} Q_{e_r}[\nabla\psi]\,dx\,dz
    +\tfrac12\mathcal I(\sqrt{R^2-1}).
 \end{aligned}
```

Extend the arc integrands by zero to the pole. On the arc $R^{-2}\le s^2$, so the absolute gradient integrand is bounded by $`s((R\psi_r)^2+\psi_\theta^2)/2\le C s`$ for large $R$. The current integrand is at most $C s^3$ by $\psi=O(s^2)$ and $A(0)=0$ with $A$ Lipschitz. For each interior angle, $R\psi_r\to0$, $\psi_\theta\to F'$ and $\psi\to F$. Dominated convergence and (3) give

```math
 \lim_{R\to\infty}\Phi_R
 =\int_0^{\pi/2}\frac{s(F')^2}{2}\,d\theta
  +\int_0^{\pi/2}\frac{A(F)^2}{2s}\,d\theta
 =\frac{k}{2}+\frac{k}{2}=k .
```

The bulk integral and the wall term on the right are nonnegative and nondecreasing in $R$. Hence

```math
 \int_{\{x>1,\ z>0\}} Q_{e_r}[\nabla\psi]\,dx\,dz
       +\tfrac12\mathcal I(\infty)=k,
 \qquad \mathcal I(\infty)\le 2k .
```

This proves (2). For the interior strip the outward normal at $x=1$ is $+e_x$. The multiplier in Section 4 equals $X=e_r/2$ on $r\ge1$, so the flux available there is

```math
 \int_0^\infty (T_{\rm o}X)(1,z)\cdot e_x\,dz
       =\tfrac14\mathcal I(\infty)\le \tfrac{k}{2}.
```

## 3. A closed-zone comparison field

Fix any $`\max(3/4,\max_{\mathcal S}x)<b<1`$. We need a reference dipole $d$ on $`0<x<b`$, even in $z$, satisfying

```math
 \mathrm{div}(q\nabla d)=0,\quad d_x(b,z)=0,\quad
 d>0,\quad (x\partial_x+z\partial_z)d\le0.
```

Decay at infinity may depend on $b$. We use the following uniform bounds.

```math
 \begin{aligned}
 d&=x^2 U,\quad |U-r^{-3}|\le 4/r+4,\quad
 |\nabla(U-r^{-3})|\le 1000/r^2\quad (r\le1/8),\\
 d(b,z)&\ge e^{-32}/2\quad (0\le z\le1/32).
 \end{aligned}                                                      \tag{5}
```

Here are construction details. Regard $x=|y|$ for $y\in\mathbb R^4$, with fifth coordinate $z$. The equation for $U$ is

```math
 \mathcal L U=\Delta_5 U-\frac{2y\cdot\nabla_y U+4U}{1-x^2}=0,\qquad
 U_x+2U/b=0\quad(x=b).
```

Use the cylinder $`|y|<b,\ |z|<N`$ minus a ball of radius $\rho$ at zero, prescribing $r^{-3}$ on the small sphere and zero on the ends. Existence on the truncations follows by minimizing the coercive quadratic form with bulk terms $(1-x^2)|\nabla U|^2+4U^2$ and boundary term $2(1-b^2)U^2/b$ on the side, with the indicated Dirichlet traces. Uniqueness gives the symmetries. Positivity and comparison follow by testing with the negative or positive part of the difference.

The two barriers are $r^{-3}\pm(4/r+4)$. In fact

```math
 (1-x^2)\mathcal L r^{-3}=(6t-4)r^{-3},\qquad
 (1-x^2)\mathcal L (4/r+4)=-8r^{-3}+16(t-1)/r-16 .
```

On the side the Robin operator multiplied by $b$ gives $(2-3t)r^{-3}$ and $4(2-t)/r+8$, respectively. These have the needed dominance since $`r\ge b>3/4`$. On $|z|\ge1$ a multiple of $\exp(1-|z|)$ is an upper barrier as well. Local elliptic compactness, including smooth Robin boundary regularity away from the ends, gives a positive limit as $\rho\downarrow0,N\uparrow\infty$. Its derivatives decay exponentially on the tails for each $b$.

For an explicit gradient bound write $W=U-r^{-3}$ on a ball of radius $r/2$ about a point at distance $r\le1/8$. There $|W|\le12/r$ and $|\Delta_5 W|\le|\nabla W|+64/r^3$. On a five-ball of radius $a$ the center gradient is at most $5\sup|W|/a+2a\sup|\Delta W|$, by the Poisson formula (the center derivative of the Dirichlet Green kernel is bounded by $2|y|^{-4}/|\mathbb S^4|$ in centered coordinates). Let $D$ denote distance to the boundary of the original ball and $M=\sup D|\nabla W|$. Apply this bound at each point with $a=D/4$, using $|\nabla W|\le4M/(3D)$ on the smaller ball. It gives $M\le248/r+rM/3$, proving (5)'s gradient estimate.

For any $`\ell>0`$, $U(x,2\ell-z)-U(x,z)\ge0$ on $`z>\ell`$ by comparison, using the positive reflected pole, zero difference on the plane, the Robin condition and decay. Thus $d_z\le0$ for $`z>0`$. For $`E=x\partial_x+z\partial_z`$ and $`D_b=\partial_{xx}+\partial_{zz}-a(x)\partial_x`$, $a=1/x+2x/(1-x^2)$, one has

```math
 D_b(Ed)=(a+xa')d_x=\frac{4x}{(1-x^2)^2}d_x .
```

A positive interior maximum of $Ed$ requires $`d_x>0`$, a contradiction. On the wall $Ed=zd_z\le0$, on the axis away from zero it vanishes, at infinity it tends to zero, and near the pole it is negative by (5). Even reflection handles $z=0$.

Finally $d(1/16,z)\ge1$ for $|z|\le1/16$ by the lower barrier. In $1/16\le x\le b,\ |z|\le1/16$ compare from below with
$`\exp[-32(x-1/16)]\cos(8\pi z)`$. Its $D_b$ is nonnegative, and its outward derivative at $b$ is nonpositive. This proves the wall bound in (5).

## 4. A multiplier adapted to the polar cap

The reason for changing the radial multiplier near zero is that the open dipole cap contributes a divergent flux there for $e_r$. A cubic field can keep the cost finite. Its gradient form needs to have a sign in the open cone only. In the rest of the small ball we can use the linear closed equation to correct it.

Let $R=\eta/L$, and let $H(y)$ equal 0 for $y\le0$, $3y^2-2y^3$ on $[0,1]$, and 1 above 1. Define

```math
 \lambda=1-H\left(\frac{\log(r/R)}{\log L}\right),\qquad
 \phi=H\left(\frac{\log(t/\delta)}{\log(1/(100\delta))}\right).
```

Thus $\phi=0$ for $t\le\delta$, $\phi=1$ for $t\ge1/100$, with its axis value defined by continuity. The absolute values of $r\lambda',r^2\lambda'',t\phi',t^2\phi''$ are at most $\epsilon$ piecewise. Write

```math
 f_0=(R^2+r^2)^{-1},\qquad
 f=\begin{cases} f_0&r\le R,\\ 1/(2r^2)&r>R,\end{cases}
 \qquad m=-rf'/f.
```

Then $m=2r^2/(R^2+r^2)$ up to $R$ and 2 beyond. Set

```math
 Y=(3xr^2/2,\ z^3+x^2z/2),\quad
 X=\lambda fY+(1-\lambda)\frac{(x,z)}{2\max(1,r)},\qquad
 w=\lambda(2 f x^2\phi-10^4 f_0 r^4).                               \tag{6}
```

Only first derivatives of $X$ are used. Write $X d=X\cdot\nabla d$.

We prove three facts. In the strip $`x<1`$ the open component satisfies

```math
                  Q_X\ge0,\qquad B_X\ge0 .                          \tag{7}
```

On the separatrix,

```math
                         -X d\ge w d.                               \tag{8}
```

For the energy estimate below use the region $`G=\{0<x<b,\ z>0\}`$ and put

```math
 J_h=\int_{r<\eta} q f r^2\big[(t+m/2)h_x^2+h_z^2\big]\,dx\,dz.
```

For the continuous piecewise smooth function $h$ in section 5, we will need the bound

```math
 \int_{G\cap\{r<\eta\}}\!
    \big(Q_X[\nabla h]+q w|\nabla h|^2\big)\,dx\,dz
  -\tfrac12\int_{G\cap\{r<\eta\}} h^2\mathrm{div}(q\nabla w)
                \ \ge\ 10^{-3}J_h .                                 \tag{9}
```

The divergence in (9) includes the derivative jump at $R$.

**Matrix check.** In $`x<1`$ the matrix of $Q_X/q$ is

```math
 \frac12\begin{pmatrix}
 u_x-v_{2,z}+u/x & u_z+v_{2,x}\\
 u_z+v_{2,x} & v_{2,z}-u_x+u/x
 \end{pmatrix}+\frac{xu}{1-x^2}I .
```

The final term is nonnegative. For $X=fY$ the first matrix divided by $fr^2$ has entries

```math
 a_m=\tfrac{11}4t-\tfrac m2(3t-1-t^2/2),\quad
 b_m=\sqrt{t(1-t)}\left(2-\tfrac m2(5/2-t/2)\right),\quad
 c_m=3/2-a_m.
```

Denote it by $N_m$. Also $B_{fY}/(2fr^2)=3/2+t/4-m(1+t^2/2)/2\ge1/4$.

* At $m=0$, $t\le1/100$, conjugating $N_0$ by $\mathrm{diag}(t^{-1/2},1)$ gives determinant $1/8-57t/16$ and trace $\le17/4$. Thus $N_0\ge\mathrm{diag}(t,1)/100$. Use continuity at zero.
* For all $t$, $N_0+2t I$ satisfies the same lower bound. After the same conjugation the determinant is $(19/4)(3/2-3t/4)-4(1-t)\ge3$ and the trace is at most $25/4$.
* $N_2\ge I/12$ throughout. Indeed $a_2=1-t/4+t^2/2$ lies in $[3/4,5/4]$, $c_2\ge1/4$, and $|b_2|\le1/4$. The determinant is at least $1/8$ and the trace is $3/2$.

For $`r<\eta`$ every open point has $`t<\delta`$. On a circle there, the arc $t\ge\delta$ is connected to the closed equator without crossing the separatrix (and $\eta\le x_Y$). Thus the uncorrected estimates apply in the open component. For $`r<R`$ the corrected matrix $N_m+2t\phi I$ is at least $\mathrm{diag}(t+m/2,1)/100$ by affine interpolation in $m$, using the first two checks in their respective ranges. The negative correction divided by $fr^2$ is $10^4 r^2$ in absolute value, at most $10^4(2\eta_0^2)m/2$.

For $`R<r<\eta`$ we interpolate the $m=2$ field with $(x,z)/2$, whose first matrix is $I/4$ and whose $B_X=1/2$. Derivatives of $\lambda$ change the matrix and $B_X$ by at most $10\epsilon$ in norm since $|fY|+r/2\le2r$. Here $fr^2=1/2$ and $f_0\le2f$. These bounds prove (7) inside $\eta$ and give, throughout $`r<\eta`$,

```math
 Q_X[p]+q w |p|^2\ \ge\ \tfrac1{200}q f r^2
                 \big[(t+m/2)p_x^2+p_z^2\big].                       \tag{10}
```

Outside $\eta$, $X=(x,z)/2$ up to radius 1, with $Q_X=(1+x^2)|p|^2/(4x)$, then $X=e_r/2$. This completes (7).

**Interface sign.** Writing $`Yd_0=Y\cdot\nabla d_0`$ gives $`-Y d_0/d_0=3r^2t^2/2`$. For $d=x^2 U$, (5) gives

```math
 |Y\log(d/d_0)|=|Y\log(1+r^3 W)|\le10^4 r^4\quad(r\le\eta_0)
```

using $|Y|\le2r^3$. On the part of $\mathcal S$ in $`r<\eta`$ we have $\phi=0$. Since $f_0\ge f$ and $Ed\le0$, this proves (8) there. Outside, (8) follows directly from $Ed\le0$.

**Cost of differentiating the correction.** In the small ball, put

```math
 D_0=\partial_{xx}+\partial_{zz}-x^{-1}\partial_x
     =\partial_{rr}+r^{-2}(\partial_{\theta\theta}-\cot\theta\,\partial_\theta).
```

Then $`q^{-1}\mathrm{div}(q\nabla w)=D_0 w-2xw_x/(1-x^2)`$.
In the distributional upper bound below the jump of $f'$ is favorable since it is downward and multiplies $2\lambda x^2\phi\ge0$. The negative term of $w$ uses smooth $f_0$. Away from the jump one has

```math
                 \mathrm{div}(q\nabla w)
       \le (100\epsilon+10^8\eta_0^2)q f .                           \tag{11}
```

For details, the angular operator on $t\phi$ gives
$-2t\phi+(8t-10t^2)\phi'+4t^2(1-t)\phi''$.
The last two terms cost at most $12\epsilon$. The undifferentiated $\lambda,\phi$ terms from $D_0(2\lambda f x^2\phi)$ have factor $r^2 f''+4rf'\le0$ for both pieces of $f$. Terms with derivatives of $\lambda$ cost at most $2(1+4+4)\epsilon f$, using $|rf'|\le2 f$. The drift term for this part costs at most $100\eta_0^2 f$. For the radial part $-10^4\lambda f_0r^4$, $`|r f_0'|\le2f_0,\ |r^2 f_0''|\le10 f_0,\ f_0\le2 f`$ give a total bound $10^7 r^2 f$, including the drift.

Finally,

```math
                  \int_{r<\eta} q f h^2\,dx\,dz\le 1000 J_h .        \tag{12}
```

Indeed on $`R/2\le r<\eta`$, $m/2\ge1/5$. The angular inequality $`\int h^2\,d\theta/s\le\int h_\theta^2\,d\theta/s`$ follows from $h(r,0)=0$ in polar coordinates and Cauchy–Schwarz, since $`\int_0^{\pi/2}(1-\cos\theta)\,d\theta/s=\log2<1`$. Thus the integral with weight $f/x$ over this shell is at most $10J_h$, using $1-x^2\ge1/2$. Inside $R/2$, take a radial cutoff $\chi=1$ up to $R/2$, linear to zero at $R$. Use $`\int g^2\,dr\le4\int r^2g_r^2\,dr`$ for $g=\chi h$ by parts on each ray. Since $1/(2R^2)\le f\le1/R^2$ there, the inner integral with weight $f/x$ is bounded by

```math
 16\int_{r<R} f r^2 h_r^2\,dx\,dz/x
 +64\int_{R/2<r<R} f h^2\,dx\,dz/x\le (64+640)J_h ,
```

using $`h_r^2\le2(th_x^2+h_z^2)`$. This proves (12). Combining (10)–(12) gives (9).

## 5. Adding the two pieces at the separatrix

Extend $`U_c=\psi_{\rm IN}-P`$ by zero off the closed component. Set $h=d-U_c$ in $G$. Thus $h=d$ on $\mathcal S$, in the open part of $G$, and on the wall $x=b$. It is continuous, bounded near zero, zero on the axis and has zero equatorial normal derivative away from the tip. All quantities depending on $d$ below are on $G$ only.

Let $n$ point out of the closed component, $g=|\nabla\psi_{\rm IN}|$ on the curve. Then $\nabla U_c=-g n$ on the inside by positivity and the constant trace. Write $`d\sigma=qg\,d\ell`$ for the nonnegative measure on the curve. Away from the origin,

```math
 \mathrm{div}(q\nabla h)=-\sigma,\qquad
 \nabla h_{\rm in}=\nabla d+g n,\quad \nabla h_{\rm out}=\nabla d .
```

Let $`J=\int_{\mathcal S} qg^2 X\cdot n\,d\ell/2`$, interpreted with a small circular excision until the terms are combined. There is no assumption that $X\cdot n$ has a sign.

In the open strip $`0<x<1`$, (4) has nonnegative right side by (7). The outward flux on the curve equals $-J$ by the exact pressure jump. Denote the inward-facing small-circle flux there by $I_{\rm o}$. Retain part of the nonnegative bulk integral,

```math
 \mathcal B=\int_{\Omega_{\rm OUT}\cap\{0<x<1,\ z>1\}}
                          Q_X[\nabla\psi]\,dx\,dz .
```

After the axis and top limits the net outward flux is $\mathcal I(\infty)/4+I_{\rm o}-J$. It dominates $\mathcal B$. The wall estimate from Section 2 therefore gives

```math
                           k/2+I_{\rm o}\ge J+\mathcal B .            \tag{13}
```

Here and below the excision radius is the same in every term. For $h$, sum (4) separately in both pieces of $G$. The sum of the outward interface tractions, contracted with $X$, is

```math
 X\cdot (T[h_{\rm in}]-T[h_{\rm out}])n
                  =qg\,X d+qg^2 X\cdot n/2 .
```

The flux through $x=b$ is nonpositive since $`h_x=d_x=0`$ there and $u\ge0$. Thus with $I_h$ the corresponding small-circle flux on all angles,

```math
                 J+I_h\ge \int_G Q_X[\nabla h]-\int_{\mathcal S} Xd\,d\sigma .
                                                                         \tag{14}
```

The last term on the right, with its displayed minus sign, is bounded below by $`\int wh\,d\sigma`$ by (8). Testing the equation for $h$ with $wh$, then integrating the mixed term by parts, gives in the zero-radius limit

```math
 \int wh\,d\sigma=\int_G q w|\nabla h|^2
                      -\tfrac12\int_G h^2\mathrm{div}(q\nabla w).   \tag{15}
```

All area integrals without measures use $`dx\,dz`$.

Here are details justifying the flux limits.

* At the equator $X$ is tangential and all tangential-normal products vanish. Also $\partial_z w=0$ there. The small circles meet the curve once for sufficiently small radii. Indeed near the polar end the tangent is parallel to the axis in the limit, so radial distance is locally strictly increasing along the outgoing arc. Alternatively, $\partial_\theta\psi$ on the curve is $2\sqrt{P/r}(1+o(1))$ by the stipulated gradient error, precluding a radial turning point. Isolated junctions away from zero give vanishing small-arc terms by the finite gradient traces. The interface integrations can be made first on compact subarcs by the divergence theorem with continuous one-sided stresses and locally integrable divergence, or by inward graph approximation.
* Near an axis segment away from zero, $\psi=O(x^2)$, $\nabla\psi=O(x)$ locally uniformly. To see uniformity from the stated traces, lift $\psi/x^2$ as in section 3. Its equation has an additional bounded zeroth-order coefficient $AA'/((1-x^2)\psi)$ near the axis. Initially the lifted function is $O(x^{-1})$ with gradient $O(x^{-2})$ by the $C^1$ trace. The equation extends weakly across $x=0$ since the tube surface factor is $x^3$. Local elliptic regularity gives a bounded function with bounded first derivatives. In detail the lift is locally in $L^3$, the smooth leading divergence coefficient is $1-x^2$, so interior $W^{2,3}$ regularity gives boundedness in dimension five and then $W^{2,p}$ for every finite $p$. For $z$ large the weighted wind bound directly gives $|\psi|\le C x^2/z^2$ in $`x<1`$, and the same lift or interior disks of radius $x/4$ give $|\nabla\psi|\le Cx/z^2$ in $`x<1/2`$. On $1/2\le x\le1$ the uniform angular and radial hypotheses suffice for vanishing top flux. For $h$ at large $z$ use (5)'s construction. These estimates justify both the axis and top limits.
* On $r=\rho\downarrow0$, $X=fY$, with radial component $f\rho^3(1+t^2/2)$ and angular component $`f\rho^3 s\cos\theta\,(1+t)/2`$. For the dipole the orthonormal gradient components are $(-t,2s\cos\theta)/\rho^2$. On the polar cap $0\le\theta\le\theta_s(\rho)$ the inward flux density of $T[d_0]X$, including arc length, is

```math
 \frac{f(1-\rho^2t)}{\rho s}
 \left[\frac{4t-5t^2}{2}(1+t^2/2)+t^2(1-t)(1+t)\right]\,d\theta
       =\frac{f}{\rho}\,(2s+O(s^3+\rho^2s))\,d\theta .
```

Its integral tends to $P/R^2$. The $V$ term tends to zero since $A(\psi)=O(\psi)$ and $\psi=O(t/\rho+\rho)$ with $\psi=O(t/\rho+x)$ also available by integrating the bounded dipole gradient error from the axis. The latter bound handles the $1/s$ weight. For $h=d$ on the cap, (5) gives a gradient error $O(s)$. For $\psi$ the $O(1)$ gradient error makes the mixed term vanish, but its square requires care at $s=0$.
* For this last point fix the solution. In $x\le c_2 z^{3/2}$ near the pole, for sufficiently small $`c_2>0`$, the polar asymptotic places us in the open side. Integrating the dipole gradient error horizontally gives $|\psi|\le C(x^2/z^3+x)$. At a fixed small height $z$, in a five-ball centered on the axis of radius $a=c_3 z^{3/2}$ small enough to stay open, the lift is bounded by $C(z^{-3}+1/|y|)$. Its $L^3$ mean is at most $C(z^{-3}+a^{-1})$. Interior estimates on the half-ball after scaling give $|\nabla\psi|\le C x/z^3$ there. Consequently on the arc the error is bounded by $C\min(1,s/\rho^2)$ after enlarging $C$. Its squared contribution is at most $C f\rho^3(1+|\log\rho|)$, tending to zero. On the closed part $\nabla h=O(1)$ by cancellation, and its flux is of this same vanishing order since $\theta_s\asymp\sqrt{\rho}$. Thus

```math
                    I_{\rm o}\longrightarrow P/R^2,\qquad
                    I_h\longrightarrow P/R^2 .                      \tag{16}
```

* For (15), $|w|=O(r^2)$, $|\nabla w|=O(r)$ for fixed $R$. In the closed part $h=O(1),\nabla h=O(1)$. In the cap $h=O(t/r),\nabla h=O(s/r^2)$. These bounds make both small-circle terms of (15) vanish, including the angular weight $1/s$. They give absolute integrability of the terms in (15) and of $J_h$. For example the cap contribution from $qfr^2 t h_x^2$ per $dr$ is $O(f r^{-2}\theta_s^4)=O(f)$; for $h_z$ use $|d_z|\le C t/r^2$ from (5). On the curve $w=O(r^4)$, $h=P+O(r)$, and $qg=O(r^{-3})$. One may combine (13) and (14) before taking limits, so no separate absolute convergence of $J$ is needed.

Add (13) and (14) at the same excision radius to cancel $J$. Use (8) and (15) for the remaining interface term. The two limits in (16) contribute $2P/R^2$ in total, and (9) bounds the corrected energy from below. This gives

```math
 k/2+2P/R^2\ \ge\ \mathcal B+\mathcal E,\qquad
 \mathcal E=10^{-3}J_h+\int_{G\cap\{r\ge\eta\}} Q_X[\nabla h] .      \tag{17}
```

This step uses both one-sided fields. Treating the open cap as a regular boundary point would miss the term $2P/R^2$.

## 6. Energy cannot disappear

There are two ways to force a cost in (17).

First, along the horizontal segments $`1/64\le z\le1/32,\ 0<x<b`$, the form in the outer integral is at least $h_x^2/8$. This follows from the formulas after (10), since $`r>1`$ in this strip requires $`x>1/2`$ and $`r<2`$. The trace goes from zero to $d(b,z)$. By Cauchy–Schwarz and (5),

```math
                         \mathcal E\ge e^{-64}/2048.                \tag{18}
```

This suffices if $\eta=\eta_0$.

Second, suppose $`\eta<\eta_0`$. Choose a point of $\mathcal S$ with $r=\eta,\ t\ge\delta$. Follow the curve toward the origin up to its first exit from

```math
                 \eta/2<r<2\eta,\qquad t>\delta/2 .
```

On this whole subarc including its exit, $h=d\ge\delta/(8\eta)$ by (5). The projection onto $r$ covers an interval of length at least $\eta/2$, or that onto $\theta$ covers one of length at least $\delta/2$, since $|dt/d\theta|\le1$. This uses no graph assumption on the rest of the curve.

Write $a=r/\eta$, $H_1(a,\theta)=h(\eta a,\theta)$ in polar coordinates, and

```math
 D=\int_{1/2}^2\int_0^{\pi/2}
       (|\partial_a H_1|^2+|\partial_\theta H_1|^2)\,d\theta\,da .
```

On this annulus the energy density in (17) is at least $10^{-4}|\nabla h|^2/x$, since $`\eta/2>R`$ and $m=2$ below $\eta$. Hence $\mathcal E\ge10^{-4}D/(4\eta)$. For fixed $a$, $`\sup_\theta H_1^2\le2\int|\partial_\theta H_1|^2\,d\theta`$ using the axis trace. For fixed $\theta$, $`\sup_a H_1^2\le 4\int(H_1^2+|\partial_a H_1|^2)\,da`$ by the fundamental theorem of calculus and averaging. Integrating the latter in $\theta$ gives at most $16D$ by the former estimate. Thus either projection gives $16D\ge(\delta/2)(\delta/(8\eta))^2$, and

```math
                      \mathcal E\ge 10^{-9}\delta^3/\eta^3 .         \tag{19}
```

The trace estimates apply to the continuous piecewise $C^1$ field, also by one-dimensional Sobolev restriction on almost all slices.

If $\eta=\eta_0$, (18) gives $`\eta^3\mathcal E\ge 10^{-60}e^{-64}/2048>2\cdot10^{-110}`$ using $`e<3`$. Otherwise (19) gives $\eta^3\mathcal E\ge10^{-9}\delta^3$. Since $`0<\delta<1`$, (17) with $R=\eta/L$ and $\mathcal B\ge0$ now yields

```math
 \tfrac12\eta^3 k+2L^2\eta P\ \ge\ \eta^3\mathcal E
     \ \ge\ 2\cdot10^{-110}\delta^3 .
```

Dividing by $2L^2$ and using $L\ge1$ proves (1) with the stated constant.

```math
 \eta^3 k+\eta P\ \ge\ \frac{\eta^3 k}{4L^2}+\eta P
       \ \ge\ 10^{-110}\delta^3/L^2=c .
```

In particular no sequence with $x_Y\to1^-$ can have both coordinates tend to zero.

## 7. Luminosity alone stays positive

Here the open component's energy $\mathcal B$ matters. For $`z>1`$, the function $v=\min(\psi,P)$ is continuous and has gradient equal to the open gradient on the open side and zero on the closed side. The axis trace is zero. In this entire strip $X=e_r/2$. For any vector $p$ the component $`p_x=(x p_r+z p_\theta)/r`$ satisfies

```math
 |p_x|^2\le \frac{2x(1+z^2)}{r}\, Q_X[p] .
```

The integral of the coefficient on the right over $`0<x<1`$ is
$`2(1+z^2)/(\sqrt{1+z^2}+z)\le(1+z^2)/z\le2z`$. Thus Cauchy–Schwarz on horizontal lines gives

```math
               \mathcal B\ge\frac12\int_1^\infty
                            \psi(1,z)^2\,\frac{dz}{z}.                \tag{20}
```

By (3), $`B(p)=-A(p)>0`$ on $`0<p\le P`$, including its open endpoint value. Put $`U_1(p)=\int_p^P du/B(u)`$. Exterior magnetic dominance says

```math
                    |\nabla U_1(\psi)|\le(x^2-1)^{-1/2}\quad(x>1).
```

From the equator at $x=1+z$, go vertically to height $z$, then horizontally to $x=1$. The endpoint singularity of this bound is integrable. For $z\ge1$ we obtain

```math
 U_1(\psi(1,z))\le z/\sqrt{(1+z)^2-1}+\mathrm{arcosh}(1+z)
                   \le 3+\log z .
```

Indeed the vertical term is at most $1$, and the horizontal term is at most $\log(2(1+z))\le\log(4z)\le 2+\log z$. Another Cauchy–Schwarz inequality, this time in flux, gives

```math
          (P-\psi(1,z))^2\le k\,U_1(\psi(1,z))\le k(3+\log z).
```

If $`k<P^2/32`$, then $\psi(1,z)\ge P/2$ throughout $1\le z\le\exp(P^2/(8k))$, since $`3/32+1/8<1/4`$. On this interval (20) gives $\mathcal B\ge (P^2/8)(P^2/(8k))$. Using (17), $\mathcal E\ge0$ and $R=\eta/L$ gives the alternative

```math
           k\ge P^2/32\quad\text{or}\quad
           \frac{P^4}{64 k}\le\mathcal B\le k/2+2L^2P/\eta^2 .       \tag{21}
```

Since $`0<c\le1\le L`$, we have $\kappa\le1$, so $k\ge P$ already implies $k\ge\kappa P$. Suppose $`k<P`$. By (1) and $\eta\le1$,

```math
 c\le\eta^3 k+\eta P\le 2\eta P,\qquad
 \eta\ge\frac{c}{2P},\qquad P\ge\frac c2 .
```

If $k\ge P^2/32$, then $k\ge cP/64$. If $`k<P^2/32`$, the two terms on the right of (21) satisfy

```math
 \frac k2<\frac{P^2}{64}\le\frac{P^3}{32c},\qquad
 \frac{2L^2P}{\eta^2}\le\frac{8L^2P^3}{c^2}.
```

Since $c/L^2\le1$, we obtain

```math
 \frac{P^4}{64k}\le\mathcal B\le\frac k2+\frac{2L^2P}{\eta^2}
 \le\left(8+\frac{1}{32}\right)\frac{L^2P^3}{c^2}
 \le\frac{9L^2P^3}{c^2}.
```

Cancelling $`P^3>0`$ gives $k\ge c^2P/(576L^2)$. Both $c/64$ and $c^2/(576L^2)$ dominate $\kappa=c^2/(1024L^2)$. Thus $k\ge\kappa P$ in all cases. Finally (1) gives $c\le P+k\le k/\kappa+k\le 2k/\kappa$, so $k\ge c\kappa/2$.

Consequently, in the extended quadrant,

```math
 \mathcal C\ \subset\
 \{(P_*,k_*):\ k_*\ge\max(c\kappa/2,\kappa P_*)\}.
```

Since $A(0)=0$, integrating $`|A(p)|\le\min(\|A\|_\infty,p\|A'\|_\infty)`$ gives $`k\le\min(P\|A\|_\infty,P^2\|A'\|_\infty/2)`$. Thus $`\|A\|_\infty\ge c\kappa/(2P)`$ and $`\|A'\|_\infty\ge c\kappa/P^2`$. In particular any branch with uniformly bounded current amplitude has flux bounded away from zero as well. The argument assumes no such bound.

## 8. Comparison and verification scope

The proposal asks for existence near the light cylinder and the exact cluster set. The theorem excludes the entire zero-luminosity edge even if several branches exist. It does not rule out $P\to0$ with luminosity bounded away from zero. The comparison field is an auxiliary linear solution with a reflecting wall $`b<1`$, never an asserted magnetosphere in the admissible class.

The underlying equation is that of [Scharlemann and Wagoner (1973)](https://doi.org/10.1086/152195). The radial wind relation is consistent with the asymptotic analysis of [Contopoulos, Kazanas and Fendt (1999)](https://arxiv.org/abs/astro-ph/9903049). The local T-point analysis of [Uzdensky (2003)](https://doi.org/10.1086/378849) and critical-circle behavior discussed by [Gruzinov (2005)](https://arxiv.org/abs/astro-ph/0407279) concern a different scale from the uniform estimate (1). For the point-dipole far problem see also [Gralla, Lupsasca and Philippov (2016)](https://arxiv.org/abs/1604.04625).

The separate confined construction in [Contopoulos et al. (2024)](https://arxiv.org/abs/2404.05408) has no open wind of the stipulated kind. Our exclusion concerns its proposed interpretation as a joint zero endpoint of admissible open solutions. The finite-radius extrapolation in [Rigas et al. (2026), Fig. 9 and Table 3](https://arxiv.org/abs/2606.10686), the numerical sequences in [Timokhin (2006)](https://arxiv.org/abs/astro-ph/0511817), and the time-dependent estimates in [Spitkovsky (2006)](https://arxiv.org/abs/astro-ph/0603147) are compatible with this very small lower bound. It does not certify any of those solutions or their extrapolations.

The accompanying Python verifier uses exact polynomial identities and rational bounds. It checks the two wind contributions, the wall factors in (2), (13), (17) and (21), the multiplier algebra, cutoff and trace estimates, and the final constants. Six negative controls test that incorrect inputs are rejected. The limiting arguments, elliptic regularity, integration by parts and geometric projection argument are analytic. No numerical PDE solve enters the proof.
