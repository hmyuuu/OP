# PC-2445 — A positive radial response bound excludes the requested mode

## Result and scope

The proposed existence statement is false for nonnegative regular spherical equilibria with a **real** growth exponent $`s=\sigma>0`$. The obstruction holds without any monotonicity assumption. In particular the two negative signs reported in [Wang, Guo, Lin and Zhang, *Unstable Galaxy Models*, arXiv version](https://arxiv.org/abs/1303.2988) cannot hold for the self-consistent models and the form specified there. Section 6 gives positive numerical lower bounds for those very tests.

**Theorem.** Let $`G>0`$ and let $f_0\ge0$ be a bounded, compactly supported spherical stationary phase density on $\mathbb R^6$, with continuous spatial density $`\rho_0=\int f_0\,dv`$. Let $U=U_0$ be its Newtonian potential, vanishing at infinity. Write

```math
 k(r)=4\pi G\rho_0(r),\quad D=v\cdot\nabla_x-\nabla U\cdot\nabla_v,\quad
 L=|x\times v|^2,\quad r=|x|.
```

Stationarity means invariance under the characteristic flow, as holds in particular for $f_0=\phi(E,L)$ with $E=|v|^2/2+U(r)$. For $`s>0`$, the only spherical solution of

```math
 (s+D)g=\mathrm{div}_v(f_0\nabla\psi),\qquad
 \Delta\psi=4\pi G\int g\,dv,\qquad \psi(\infty)=0                         \tag{1}
```

is zero. This includes distributional solutions with $g$ any finite signed measure, or $`g\in L^p(dx\,dv)`$ for any $1\le p\le\infty$, with locally integrable field. For finite measures local field integrability follows from the Newton kernel. Real and imaginary parts can be taken separately.

For a radial trial potential $\psi\in C_c^\infty$, let $g_s[\psi]$ be its forced transport response (the first equation alone, with the backward, exponentially weighted integral). Then

```math
 \begin{split}
 Q_s(\psi)&=\int|\nabla\psi|^2 dx+4\pi G\langle g_s[\psi],\psi\rangle\\
 &\ge \int |\nabla\psi(x)|^2
 \left(1-4\pi G\int\frac{f_0(x,v)}{s^2+k(r)+L/r^4}\,dv\right)dx\\
 &\ge \frac{s^2}{s^2+\|k\|_\infty}\int|\nabla\psi|^2 dx .                  \tag{2}
 \end{split}
```

Values on $r=0$ are immaterial. In the usual bounded energy-derivative setting the first bound passes to the Guo–Lin form at $s=0$. In fact Section 5 gives a positive coercivity constant even at zero. We exclude modes using (2) at positive $s$.

The main idea is to transfer the velocity derivative in the linearized equation from $f_0$ onto the characteristic flow. The response can then be averaged with the **nonnegative** weight $f_0$. On one orbit the radial displacement solves a forced second-order equation. We bound its work against the force by splitting it into even and odd parts and comparing at fixed $o+2\dot e/s$. The curvature term from self-gravity supplies precisely $4\pi G\rho_0$ in the denominator of (2).

This theorem concerns spherical perturbations with a positive real exponent only. It leaves open oscillatory growth with nonzero imaginary part, nonspherical modes and nonlinear instability. We use the usual nonnegativity of a gravitational phase density throughout.

## 1. An inequality on one orbit

For a bound noncircular orbit with $`L>0`$, take time zero at pericenter and time $T$ at apocenter. The radial motion has period $2T$. On $`0<t<T`$ put

```math
 w=\dot r>0,\qquad F=U'(r)-L/r^3,\qquad C=F'(r)=k-2F/r+L/r^4 .
```

A dot denotes orbital time differentiation. Thus $\dot w=-F,\ \ddot w=-Cw$, and $w$ has simple zeros at $0,T$. These orbit facts are justified in Section 2. Let $B=B(r)$ be continuous and suppose $q$ is a real $C^2$, $2T$-periodic solution of

```math
 -(\partial_t+s)^2q-Cq=B(r(t)).                                           \tag{3}
```

We will prove

```math
 \int_0^{2T} Bq\,dt\ \ge\
 -\int_0^{2T}\frac{B^2}{s^2+k+L/r^4}\,dt .                              \tag{4}
```

Write $q=e+o$ for its even and odd parts about zero. At both endpoints $\dot e=o=0$. All unmarked integrals in the rest of this section run from $0$ to $T$. Define

```math
 \mathcal H[y]=\int(\dot y^2-Cy^2),\qquad
 J(e,o)=\mathcal H[e]-\mathcal H[o]-s^2\int(e^2-o^2)+4s\int\dot e\,o .
```

On $H^1_0(0,T)$, $\mathcal H\ge0$. Indeed for compactly supported smooth $y$, integration by parts using $\ddot w=-Cw$ gives $`\mathcal H[y]=\int w^2(\partial_t(y/w))^2`$, and density gives the inequality.

The even and odd equations are

```math
 -\ddot e-(C+s^2)e-2s\dot o=B,\qquad
 -\ddot o-(C+s^2)o-2s\dot e=0 .
```

Integrating by parts gives, for $d\in H^1,\ h\in H^1_0$,

```math
 J(e,o)=\int Be,\qquad
 J(e+d,o+h)=J(e,o)+2\int Bd+J(d,h).                                     \tag{5}
```

In the second identity the integrated boundary term is
$`2[\dot e\,d-\dot o\,h+2s o d]_0^T=0`$.

**Fix $p=o+2\dot e/s$.** On differences preserving $p$, i.e. $h=-2\dot d/s$, the form is strictly negative. In fact

```math
 \begin{split}
 J(d,h)&=-\mathcal H[h]-\int(3\dot d^2+(s^2+C)d^2)\\
 &=-\mathcal H[h]-\int\left[(s^2+k+L/r^4)d^2+\dot d^2+
                      2(\dot d-wd/r)^2\right].                           \tag{6}
 \end{split}
```

Here $\int 2F d^2/r=\int(4w d\dot d/r-2w^2d^2/r^2)$, since $w=0$ at both ends.

**There is a pair with this same $p$ and $J\ge0$.** This is the key comparison. Seek $\bar e=wa,\ \bar o=wb$ with $\dot b=-sa$. The constraint becomes

```math
 -2\partial_t(w\dot b)+s^2wb=s^2p.                             \tag{7}
```

For completeness, $p\in H^1_0$, so $`\int p^2/w<\infty`$ by the simple endpoint zeros of $w$ and the Cauchy–Schwarz bound on $p$ from either endpoint. Complete $C^1[0,T]$ in the norm squared $\int w(2\dot b^2+s^2b^2)$. By the Hilbert space representation theorem the continuous functional $b\mapsto s^2\int pb$ has a representing element in this space. That element solves (7) weakly and is $H^1$ on every compact interior interval.

In detail, the flux $w\dot b$ has integrable derivative $s^2(wb-p)/2$ and finite limits at the ends. Both limits vanish since $`\int w\dot b^2<\infty`$ and $1/w$ is nonintegrable there. Near zero,
$`\int_0^t w|b|\le(\int_0^t w)^{1/2}(\int_0^t wb^2)^{1/2}=O(t)`$, and $p$ is bounded. Hence $w\dot b=O(t)$ and $\dot b$ is bounded. The other end works identically. Thus $b$ extends Lipschitz continuously, $a=-\dot b/s$ is bounded and locally $H^1$, and $\bar e,\bar o\in H^1_0$ with $\dot{\bar e}=s(p-wb)/2$. In particular $w\dot a\in L^2$.

Substitution now gives

```math
 J(wa,wb)=\int w^2\left[(\dot a+sb)^2-(\dot b+sa)^2\right]\ge0 .           \tag{8}
```

Indeed the difference of the two integrands is the derivative of
$w\dot w(a^2-b^2)+2sw^2ab$, which has zero endpoint values. One can integrate first on interior intervals and pass to the endpoints using the bounds just proved.

Use $d=\bar e-e,\ h=\bar o-o$ in (5). By (6)–(8), with $m=s^2+k+L/r^4$,

```math
 0\le J(\bar e,\bar o)\le\int Be+\int(2Bd-md^2)\le\int Be+\int B^2/m .
```

Doubling proves (4), because the odd part integrates to zero against $B$. This argument uses no sign of an energy derivative.

## 2. Characteristics and the displacement produced by a field

Write $z=(x,v)$, $`\Phi_t z=(X_t,V_t)`$ for the flow of $D$, $`K=\mathrm{supp}(f_0\,dz)`$, and $`P_t(z)=\partial_v X_t(z)`$ (a $3\times3$ matrix). The zero-density case is trivial, so suppose the total mass is positive. Poisson's equation gives

```math
 U'(r)=G M(r)/r^2,\qquad M(r)=4\pi\int_0^r u^2\rho_0(u)\,du .
```

In particular $U$ is $C^2$ with bounded Hessian, also at zero by continuity of $\rho_0$. The global $C^1$ flow preserves volume, $`f_0\,dz`$, and the compact set $K$.

For $`L>0`$, $r^3F=G rM(r)-L$ crosses zero exactly once, with strictly positive derivative there. The effective potential $U+L/(2r^2)$ has one nondegenerate minimum and tends to zero from below at infinity. A noncircular orbit in $K$ therefore has two simple turning points and finite radial period, by $\dot r^2=2(E-U)-L/r^2$. The exceptional circular and $L=0$ sets have zero phase volume.

We record a useful uniform estimate. For each $`\epsilon>0`$,

```math
 \sup_{z\in K}\|D_z\Phi_t(z)\|\le C_\epsilon e^{\epsilon |t|}.             \tag{9}
```

Here $D_z$ denotes the full initial-data derivative. A proof avoids any assumption of uniform period bounds.

* At each fixed orbit with $`L>0`$, use local coordinates consisting of the angular momentum vector, $r,w$, and the angle in a smoothly chosen orthonormal frame of the orbital plane. Changes of coordinates and their differentials are bounded along this orbit, using the angle modulo $2\pi$. The angular momentum vector is constant. At fixed angular momentum the radial variational equation is $y''+Cy=0$. In the noncircular case its monodromy has determinant one by the Wronskian and eigenvalue one from the nonzero periodic solution $w$. Its powers grow at most linearly in either direction, by the two-dimensional characteristic polynomial. On a circular orbit $`C>0`$ is constant. Variations of angular momentum add bounded forcing to this radial system, and the angular equation $\dot\theta=\sqrt L/r^2$ costs at most one further integration. Variation of constants thus gives polynomial growth on each such orbit.
* A moving orbit with $L=0$ in $K$ is periodic along a diameter. Its signed coordinate $u$ oscillates between simple outer turning points, since $`U(0)<E<0`$ and $`U'>0`$ where $`U>U(0)`$. The longitudinal variational equation has periodic solution $\dot u$, the two transverse equations have periodic solution $u$ by rotation, and the same Wronskian argument applies. At rest the force vanishes and the Hessian is positive semidefinite, giving at most linear growth.
* For either time direction and each $z\in K$, choose an integer $n_z\ge1$ with $`\|D_z\Phi_{\pm n_z}\|<e^{\epsilon n_z}`$ in that direction. This inequality holds on a neighborhood. Take a finite subcover. Along a trajectory successively use an available block length until the remaining time is less than the largest length in this finite list. The chain rule and a uniform bound on the remaining bounded interval give (9).

For a continuous radial vector field $A(x)=B(r)x/r$, define a displacement and velocity variation by

```math
 \binom{\xi}{\eta}(z)=-\int_0^\infty e^{-st}
   D_z\Phi_t(\Phi_{-t}z)\binom{0}{A(X_{-t}z)}\,dt,\qquad z\in K .           \tag{10}
```

This converges uniformly by (9). Along a trajectory it solves

```math
 (s+\partial_t)\xi=\eta,\qquad
 (s+\partial_t)\eta=-\nabla^2U\,\xi-A .
```

Indeed splitting the integral at any earlier time gives precisely the variation-of-constants formula. Each impulse in (10) preserves angular momentum to first order, as the impulse is radial and angular momentum is conserved under the flow. Consequently $\delta(x\times v)=0$. Put $q=(x/r)\cdot\xi$. Linearizing the radial identities $\dot r=w,\ \dot w=-U'(r)+L/r^3$ gives

```math
 (s+\partial_t)q=\delta w,\qquad (s+\partial_t)\delta w=-Cq-B .
```

Equivalently, differentiate the usual trajectory with displacement $e^{st}(\xi,\eta)$ and added acceleration $-e^{st}A$. This explains both the sign and the $3L/r^4$ term in (3). By rotation equivariance of (10), $q$ depends only on $r,w,L$. Thus it is periodic with the radial period, even when the spatial orbit precesses.

Define the vector field

```math
 \mathcal T_s A(x)=-\int f_0(x,v)\xi(x,v)\,dv
   =\int f_0(z)\int_0^\infty e^{-st} P_t(\Phi_{-t}z)A(X_{-t}z)\,dt\,dv .   \tag{11}
```

It is radial for radial input. For general measurable inputs this operator is bounded on each of $L^1,L^2,L^\infty$ and only uses the input on the spatial projection $K_x$ of $K$. For each $t$ the averaging of $|A(X_{-t}z)|$ against $`f_0\,dv`$ has norm at most $`\|\rho_0\|_\infty`$ on those spaces, by invariance for $L^1$, directly for $L^\infty$, and by Cauchy–Schwarz for $L^2$. Multiply by the matrix bound in (9) with $`\epsilon<s`$ and integrate.

## 3. The field estimate and the linearized equations

For radial phase integrands, $`dx\,dv=4\pi^2 dr\,dw\,dL`$ after angular integration. This follows by writing $v=w x/r+v_\perp$ and $L=r^2|v_\perp|^2$. On each sign of $w$, $`dr\,|dw|=dr\,dE/|w|`$ in the change of variables, so both branches together give $dE$ times integration in time over one period. The stationary weight is constant a.e. along this radial motion. For a measurable invariant density, one can average the identity $`f_0\circ\Phi_\tau=f_0`$ over $\tau$ on these circles by Fubini, using rotation invariance to discard the spatial angle. Thus (4) integrated with the nonnegative weight $`4\pi^2 f_0\,dE\,dL`$ gives

```math
 \int A\cdot\mathcal T_s A\,dx
   \le \iint \frac{f_0(x,v)|A(x)|^2}{s^2+k+L/r^4}\,dx\,dv .                \tag{12}
```

The minus sign in (11) was used here. The inequality extends from smooth compactly supported radial fields to all radial $L^2$ fields by density and the operator bound. The right side is bounded by $`\int \rho_0 |A|^2/(s^2+k)\,dx`$.

To see the link to (1), let $A=\nabla\psi$. For any compactly supported smooth phase test $\chi$, differentiate $e^{-st}\langle g,\chi\circ\Phi_t\rangle$ using (1), then integrate from zero to infinity. This gives

```math
 \langle g,\chi\rangle=-\int_0^\infty e^{-st}
     \iint f_0(z) A(x)\cdot\nabla_v(\chi\circ\Phi_t)(z)\,dz\,dt .            \tag{13}
```

Indeed, with $`\chi_t=\chi\circ\Phi_t`$ we have $`D\chi_t=\partial_t\chi_t`$ and

```math
 \partial_t(e^{-st}\langle g,\chi_t\rangle)
 =-e^{-st}\langle(s+D)g,\chi_t\rangle
 =e^{-st}\iint f_0 A\cdot\nabla_v\chi_t\,dz .
```

The use of $C^1$ tests on finite intervals follows by approximation. The terminal term vanishes by boundedness of the test for measures or volume preservation and Hölder for $L^p$ solutions. Absolute convergence on the right follows from (9) and $`\int\rho_0 |A|<\infty`$.

For a trial field, (13) defines the forced transport response. Testing its right hand side on $(s-D)\chi$ gives $`-\iint f_0 A\cdot\nabla_v\chi\,dz`$ by integrating in $t$, since $`e^{-st}((s-D)\chi)\circ\Phi_t=-\partial_t(e^{-st}\chi_t)`$. This verification uses only $C^1$ test bounds, also valid for $(s-D)\chi$. Formula (13) shows any such mode $g$ is supported on $K$, by testing off $K$.

Use a spatial test $u(x)$ in (13), inserting a velocity cutoff equal to one in a neighborhood of the velocity projection of $K$. Using $`\nabla_v(u(X_t))=P_t^T\nabla u(X_t)`$ and changing variables $z\mapsto\Phi_t z$ gives

```math
 \langle g,u\rangle=-\int\nabla u\cdot\mathcal T_s A\,dx .
```

This proves (2) by (12). For a mode, Poisson's equation gives $\int\nabla u\cdot(A-4\pi G\mathcal T_s A)=0$ for every $u$. A locally integrable radial vector field of zero divergence on **all** of $\mathbb R^3$ vanishes. Away from zero it would have to be $c x/r^3$, whose divergence has point mass $4\pi c$ at zero. Therefore

```math
 A=4\pi G\mathcal T_s A .                                                 \tag{14}
```

In particular $A$ is supported in $K_x$. If $A\in L^2$, applying (12) to (14) gives

```math
 \|A\|_2^2\le \frac{\|k\|_\infty}{s^2+\|k\|_\infty}\|A\|_2^2 ,
```

so $A=0$, and then $g=0$ by (13). This proves the assertion in the finite-field-energy space.

## 4. Removing the finite-field-energy assumption

This section only concerns the extension in the theorem. By (14) we already have $A\in L^1$ with compact support. We show it is bounded. The following details handle possible focusing of neighboring trajectories.

For fixed $z$, the matrix $`P_t=\partial_v X_t`$ solves

```math
 P''=-\nabla^2U(X_t)P,\qquad P_0=0,\quad P'_0=I.
```

The times when $\det P_t=0$ are isolated. In fact $P^TP'=(P')^TP$ by differentiating the difference, and $P'$ is injective on $\ker P$ by uniqueness of the second-order system. At a singular time $t_0$, $`P'_{t_0}`$ therefore maps $`\ker P_{t_0}`$ isomorphically onto $`(\mathrm{im} P_{t_0})^\perp`$. In a domain basis adapted to this kernel, divide the kernel columns of $`P_{t_0+h}`$ by $h$. The resulting matrix has an invertible limit, proving the claim. On every bounded interval $[-N,N]$ it follows that

```math
 \sup_{z\in K} |\{t\in[-N,N]:|\det P_t(z)|<\delta\}|\longrightarrow0
 \quad(\delta\downarrow0).                                                \tag{15}
```

Otherwise take a converging subsequence of points of $K$ violating the assertion and use continuity and dominated convergence outside the zero set at the limit point.

Split (11) into a good part $S$ with $0\le t\le N,\ |\det P_{-t}(z)|\ge\delta$, and the remainder $R$. The norms of $R$ on **both** $L^1$ and $L^\infty$ can be made smaller than $1/(4\pi G)$. The large-time tail is small by (9). For bounded times the matrix factor is uniformly bounded, and (15) gives smallness for $L^\infty$ by integrating in $t$ first. For $L^1$ use invariance with $y=\Phi_{-t}z$. The identity
$`P_{-t}(\Phi_t y)=-P_t(y)^T`$ follows from the symplectic inverse formula for the differential of the flow. Explicitly the variational system preserves $`\delta x_1\cdot\delta v_2-\delta v_1\cdot\delta x_2`$ by symmetry of the Hessian, so its inverse has upper right block equal to the negative transpose of that block. The bad-time condition now uses $`|\det P_t(y)|<\delta`$, and (15) again applies before integration against $`f_0(y)|A(y_x)|\,dy`$, where $y_x$ denotes the position part.

For these fixed $N,\delta$, $S:L^1\to L^\infty$ is bounded. Cover the compact good region in $K\times[0,N]$ by finitely many neighborhoods where the map
$(x,v,t)\mapsto(x,X_{-t}(x,v),t)$ is one-to-one with Jacobian bounded away from zero. This is possible by the inverse function theorem. Within each neighborhood change velocity to $X_{-t}$ for fixed $x,t$, using the boundedness of $f_0$ and of the matrix factor. This bounds the integral by a constant times $`\|A\|_1`$, after summation and time integration.

Now $(I-4\pi G R)A=4\pi G S A$ has right hand side in $L^1\cap L^\infty$, since it vanishes off $K_x$. Its geometric series solution converges in both norms and is unique in $L^1$. Thus $A\in L^\infty\cap L^1\subset L^2$, completing the proof of the theorem.

## 5. Zero growth and the Guo–Lin test

Assume here that $\phi$ is locally Lipschitz in $E$ with bounded a.e. $\phi_E$ on the realized support, as in the examples below. For smooth radial $\psi$, the source in the transport equation is $\phi_E D\psi$ since a radial velocity variation leaves $L$ fixed. Thus

```math
 g_s[\psi](z)=\phi_E(E,L)
  \left(\psi(x)-s\int_0^\infty e^{-st}\psi(X_{-t}z)\,dt\right).
```

This follows by integration by parts in time. For a periodic radial observable the weighted average tends to its time mean $\bar\psi(E,L)$ as $s\downarrow0$, by summing the geometric series over periods. Dominated convergence and integration over each orbit give

```math
 Q_0(\psi)=\int|\nabla\psi|^2 dx+
    4\pi G\iint \phi_E(E,L)(\psi-\bar\psi)^2\,dx\,dv
 \ \ge\ \int |\nabla\psi|^2
 \left(1-4\pi G\int\frac{f_0}{k+L/r^4}\,dv\right)dx .                    \tag{16}
```

The right side is the limit in (2), taking the inner integral as zero in vacuum. Its coefficient lies in $(0,1]$ a.e. Where $`k>0`$, $`L>0`$ at almost every velocity, so the subtracted quantity is strictly smaller than $4\pi G\rho_0/k=1$. In vacuum the coefficient is one. Formula (16) extends by approximation to radial $\dot H^1(\mathbb R^3)$ potentials with zero constant at infinity. Indeed the velocity integral with $|\phi_E|$ is bounded on a bounded spatial region, the orbit mean is a contraction in $`L^2(|\phi_E|\,dx\,dv)`$ by averaging, and $\dot H^1$ convergence implies local $L^2$ convergence by the Sobolev inequality.

In fact (16) is uniformly coercive for each fixed equilibrium. Let $`r\le R_*`$, $`|v|\le V_*`$ on $K$ and $`N=8\pi^2G R_*^2 V_*\|f_0\|_\infty`$. For $`k>0,\ r>0`$, the velocity probability $`f_0\,dv/\rho_0`$ assigns mass at most $N b$ to $L/r^4\le b k$. Indeed this set inside the velocity support lies in a cylinder of length $`2V_*`$ and cross-sectional area $\pi r^2 b k$. For $`N>0`$ take $b=1/(2N)$. At least half the probability has $`L/r^4>b k`$, so the coefficient in (16), the expectation of $(L/r^4)/(k+L/r^4)$, is at least $1/(2+4N)$. The vacuum case is immediate. Thus $`Q_0(\psi)\ge(2+4N)^{-1}\|\nabla\psi\|_2^2`$.

The left side of (16) is the form in [Guo and Lin, Theorem 1.1 and Remark 2](https://arxiv.org/abs/0704.1012), and [Wang et al., equation (6)](https://arxiv.org/abs/1303.2988) when $G=1$. For clarity the radial phase integration contributes $`4\pi^2\,dL\,dE`$ times a **full** period, or $`8\pi^2\,dL\,dE`$ times the outward integral $dr/w$. With $\ell=|x\times v|$ as used by Wang et al., $`dL=2\ell\,d\ell`$, giving their prefactor $32\pi^3$ with this differential. The argument above is independent of the sufficiency theorem in those papers.

## 6. Quantitative checks on the proposed examples

Here we use [the arXiv text of Wang et al., Examples 1 and 2, equations (8), (9), (16), and Tables 1 and 4](https://arxiv.org/pdf/1303.2988), [published in Kinetic and Related Models](https://doi.org/10.3934/krm.2013.6.701). Work in their $G=1$ and their initial potential gauge. We show that the exact self-consistent models exist and have small enough radii that just the exterior term in (16) proves

```math
 \boxed{\quad Q_0(e^{-r})>0.18\quad\text{in Example 1},\qquad
 Q_0(\psi_{\rm printed})>20\quad\text{in Example 2}.\quad}                 \tag{17}
```

The second test uses the printed decimals exactly. The script includes all seven coefficients. These are one-sided bounds, independent of any numerical orbit integration.

### A support estimate

For $f_0=L^l\mu(E)$, $l=2$ or $0$, write $u_0=U(0)$, $E_c=\sup\mathrm{supp}\mu$, $`D_0=E_c-u_0`$, $n=2l+2$, $\alpha=l+1/2$. The density equation by spherical velocity integration is

```math
 \Delta U=r^{n-2}\mathcal A(U),\qquad
 \mathcal A(u)=c_l\int\mu(E)(E-u)_+^\alpha\,dE,\qquad
 c_l=2^{l+7/2}\pi^2\int_0^1 t^l(1-t)^{-1/2}dt.
```

The last integral is $16/15$ for $l=2$ and $2$ for $l=0$. The factor $r^{2l}|v|^{2l}$ comes from $L^l$, with the angle integral supplying the displayed beta integral. In both examples $\mathcal A$ is decreasing in the weak sense and locally Lipschitz (even the exponent $-1/2$ after differentiation is integrable). The regular solution exists uniquely by iteration of

```math
 U(R)=u_0+\int_0^R t^{n-1}(1-t/R)\mathcal A(U(t))\,dt .                   \tag{18}
```

Indeed the local sup-norm contraction factor is bounded by the Lipschitz constant times $`R^n/[n(n+1)]`$ on a fixed neighborhood of $u_0$, and the integral maps that neighborhood into itself for small $R$. Thereafter $U'\ge0$ by the radial equation, and $`U-u_0\le A_0 r^n/[n(n+1)]`$, $`A_0=\mathcal A(u_0)`$, precludes finite-radius blowup together with the analogous integrated bound $U'\le A_0 r^{n-1}/(n+1)$.

Suppose $`0<S<R`$, $`A_0 S^n\ge D_0 n(n+1)`$. Restrict (18) to $t\le S$, replace $1-t/R$ by $1-S/R$ and $U(t)$ inside $\mathcal A$ by its upper bound. Substitute $`y=A_0 t^n/[n(n+1)]`$ and integrate first in $y$ to obtain

```math
 U(R)-u_0\ge(1-S/R)\frac{n+1}{A_0}\int_0^{D_0}\mathcal A(u_0+y)\,dy
 =2(1-S/R)
 \frac{\int\mu(E)(E-u_0)^{\alpha+1}dE}{\int\mu(E)(E-u_0)^\alpha dE}.       \tag{19}
```

Here the energies are above $u_0$ and $(n+1)/(\alpha+1)=2$. The ratio is at least $\int\mu(E)(E-u_0)dE/\int\mu(E)dE$. To see this, integrate $(x-y)(x^\alpha-y^\alpha)\ge0$ for independent $x,y$ with the law of $E-u_0$ under the normalized weight $\mu(E)dE$.

If the bound exceeds $D_0$ the matter ends strictly before $R$. The vacuum continuation has finite $`U(\infty)>E_c`$. Subtracting $U(\infty)$ from both potential and energy labels gives the required normalization without changing any orbit or quadratic form. Both densities are nonnegative, nonzero, compactly supported also in velocity and Lipschitz on phase space, with the two signs of $\phi_E$ realized on open sets. Their corner at the energy peak is harmless here.

### Example 1 and an independent discrepancy in Table 1

Take $`l=2,\ u_0=3,\ E_c=5`$ and
$`\mu(E)=[(\min\{(3/2)(E-4),5-E\})_+]^2`$, with the positive part applied to the minimum. Integrating the two polynomial pieces gives $\int\mu=3/25$ and the mean of $E-3$ is $29/20$. By convexity
$`A_0\ge c_2(3/25)(29/20)^{5/2}>130`$.
We use $`\pi>3,\ \sqrt2>7/5,\ \sqrt{29/20}>6/5`$.
Take $S=93/100,\ R=3$. Then $130 S^6>84$, and (19) gives at least $2(1-31/100)(29/20)>2$. Thus (16) bounds the form below by $4\pi\int_3^\infty r^2e^{-2r}\,dr=25\pi e^{-6}>0.18$.

Independently, wherever $U(r)\le3.2$, all smaller radii have $`\mathcal A(U)\ge c_2(3/25)(4/5)^{5/2}>21`$. Hence $U(r)\ge3+r^6/2$ there. A particle with energy $3.2$ must have

```math
 \ell^2\le 2r^2(3.2-U(r))\le (2/5)y-y^4,\qquad y=r^2 .
```

The maximum occurs at $y^3=1/10$ and equals $`3y/10<3/20`$. Thus $`\ell<0.4`$, inconsistent with the approximately $0.453$ in Table 1. This check uses just Poisson's equation and the specified profile. The cause of the discrepancy remains undetermined.

### Example 2

Take $`l=0,\ u_0=-15.1,\ E_c=5.1`$,
$`\mu(E)=2[(\min\{(3/2)(E-1.9),5.1-E\})_+]^{2.01}`$.
The triangular base has height $48/25$, giving
$`\int\mu=2(5/3)(48/25)^{3.01}/3.01>7`$.
Here $E-u_0\ge17$ on the support, so $`A_0\ge c_0\sqrt{17}\int\mu>5500`$. Take $S=3/20,\ R=3/8$. Then $5500 S^2>6(20.2)$, and (19) gives at least $2(1-2/5)17=20.4>20.2$.

For $`\psi_{\rm printed}=\sum_i v_i e^{-\lambda_i r}`$ with rates $(1,1/2,1/3,2,3,4,5)$ and the coefficients from the cited equation (16), the exterior contribution at $R$ is exactly

```math
 4\pi\sum_{i,j}v_iv_j\lambda_i\lambda_j e^{-c_{ij}R}
 \left(\frac{R^2}{c_{ij}}+\frac{2R}{c_{ij}^2}+\frac2{c_{ij}^3}\right),
 \qquad c_{ij}=\lambda_i+\lambda_j .
```

For a reproducible rational lower bound let $`P_n(x)=\sum_{h=0}^n(-x)^h/h!`$. For each positive summand coefficient use $`P_{49}(c_{ij}R)`$ in place of the exponential, and for each negative one use $P_{48}$. Taylor's remainder gives the indicated directions for $x\ge0$. The resulting sum before $4\pi$ exceeds $5/3$ by exact rational arithmetic in the accompanying verifier. Using $`\pi>3`$ proves the second inequality of (17). The same Taylor bounds suffice for the first example.

## 7. Interpretation and verification

[Rein's review, p. 60](https://arxiv.org/pdf/2305.02098) describes the absence of a rigorous growing-mode construction and refers to the numerical work. [Moreno, Rioseco and Van Den Bosch](https://arxiv.org/abs/2305.05749) study decreasing energy profiles and oscillatory spectrum. [Straub, Section 5](https://arxiv.org/abs/2405.01235) discusses radial instability among future numerical investigations. Neither an oscillation nor an instability with a complex frequency would meet the positive-real-exponent requirement here.

The numerical angular-momentum truncation estimates of [Wang et al., Sections 3.1–3.2](https://arxiv.org/pdf/1303.2988) do not validate the potential and all interior integrations. More decisively, (16)–(17) contradict the reported negative values for the intended equilibria. This conclusion retains the Guo–Lin implication from a negative direction. It rules out its premise in this radial setting. Section 3 separately excludes a positive real mode, which would not follow merely from failure of a sufficient test.

Run `python3 verify_all.py` in the deliverable directory. The verifier uses rational polynomial identities, elementary rational inequalities and Taylor enclosures. It checks the fluxes in the orbit identities, the square completion, a harmonic-well solution for arbitrary $s$, the support and angular-momentum bounds, and the exterior estimates for the two tests. Negative controls include reversing the mixed-term sign. The functional analysis is proved in the text and is outside the scope of the script. The captured standard output is in `verification_output.txt`.
