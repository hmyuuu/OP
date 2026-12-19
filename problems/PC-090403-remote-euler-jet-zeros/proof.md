# Single-order small values of remote Euler jets

## Result and scope

I obtain a partial result for [PC-90403](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90403), proposed by Xinglang Zhang and Zhiqing Cui in [issue 3443](https://github.com/OpenRSI-Foundation/physics-commons/issues/3443).

Use the unit disk $D$, the transported vorticity with initial value $f$, velocity $\nabla^\perp\Delta_D^{-1}\omega$ with zero Dirichlet stream function and $`\nabla^\perp=(-\partial_2,\partial_1)`$, and the flow $X$ starting at the identity. Set

```math
 \Omega(r)=(1+\log(2/r))^{-1},\quad
 \|f\|_*=\|f\|_\infty+\sup_{y\ne z\in\bar D}
       |f(y)-f(z)|/\Omega(|y-z|),\qquad E=\{1/2\le |x|\le3/4\}.
```

At zero take $\Omega(0)=0$. Write

```math
 L_n=1+\lceil\log_2 n\rceil,\quad P_n=\partial_t^nX(0,\cdot)/n!,
 \quad Z_n=P_n/L_n^n,\quad R_n=|Z_n|^{1/n}.
```

All other logs are natural. Lengths and singular values use real Euclidean coordinates.

**Theorem.** There is one real continuous, mean-zero $f$ of norm $`\|f\|_*\le1`$, supported in an arbitrarily small prescribed disk centered at zero of radius at most $1/4$, with the following properties. There are constants $`b\ge1,C<\infty,N`$ common to the whole closed annulus. Put $`S_n=\{x\in E:Z_n(x)=0\}`$.

1. For every $n\ge N$, $S_n$ consists of at most $C n^2/\log L_n$ interior points. Each has distance at least $e^{-14bn}$ from the boundary and least singular value of $D Z_n$ at least $e^{-10bn}$. Distinct points at order $n$ are at least $e^{-12bn}$ apart. For every $H\ge30b$,

```math
    \{x\in E:R_n(x)\le e^{-H}\}
       \ \subset\ \bigcup_{a\in S_n} B(a,e^{-(H-11b)n}).                 \tag{1}
```

   More precisely if $|Z_n(x)|\le e^{-30bn}$ then
   $`\mathrm{dist}(x,S_n)\le 2e^{10bn}|Z_n(x)|`$. For $`d_n(x)=\min(1,\mathrm{dist}(x,S_n))`$, taking distance to the empty set as infinity, this gives the global comparison

```math
           e^{-30b}d_n(x)^{1/n}\le R_n(x)\le e^{2b}d_n(x)^{1/n}.         \tag{1a}
```

   For each $H\ge30b$ the sublevel set in (1) consists of exactly $\#S_n$ disjoint closed topological disks. On each disk $Z_n$ maps diffeomorphically onto the closed Euclidean disk of radius $e^{-Hn}$ about zero.
2. For **all** $`N\le n<m`$ and $x,y\in E$ with $|x-y|\le e^{-14bm}$,

```math
                \max(|Z_n(x)|,|Z_m(y)|)>e^{-12bm}.                       \tag{2}
```

   Thus for every $`A>1`$ and every integer $M\ge N$, in $[M,AM]$ at most one order can have $R_n(x)\le e^{-12b A}$ at any given label. The same holds with labels allowed to vary in any subset of diameter at most $e^{-14bAM}$. In particular at each label there are at most $1+\log(T/N)/\log A$ such misses through order $T\ge N$, uniformly in the label.
3. One can additionally require $`\inf_{n\ge N}\min_K R_n>0`$ on a **preassigned** nonempty compact $K\subset E$ under the condition below, including examples of Hausdorff dimension two. For $`\rho>0`$ let

```math
   w_K(\rho)=\sup_{1/2\le r\le3/4}
     \frac1{2\pi}\big|\{\theta\in[0,2\pi):\mathrm{dist}(re^{i\theta},K)\le\rho\}\big|.
```

   It suffices that for some $`a>0`$,

```math
           \sum_{n\ge3}\frac{n^2}{\log L_n}\, w_K(e^{-an})<\infty.       \tag{3}
```

   The order threshold can be increased for $K$. One may include a prescribed compact set of upper box dimension less than two at the same time.

**Comparison.** The [pinned proposal paper, pp. 1–22](https://github.com/DelicateNorman/euler-remote-annulus/blob/d74eff27aff178587a6ac6ffbe006be406a120b2/proof.pdf) gives the adjacent-order bound, a dimension-zero exceptional set for the pointwise liminf, and single-order uniformity on a prescribed compact set of upper box dimension below two. The construction and its two colliding tests here are theirs. I adapt their estimates, including the [earlier disk estimates, pp. 3–4 and 14–20](https://github.com/DelicateNorman/euler-every-order/blob/2c5261018e19a2938a0ff54c327031ea18e2f0c5/proof.pdf), with proofs below. The additions are the estimate across arbitrary pairs of stages, quantitative isolation of true zeros, a subquadratic count via complex rotations of only the outer part of the data with prescribed inner motion, and the rotation argument for (3). The polynomial count also gives a logarithmic Hausdorff gauge improvement for the exceptional set, even after projection onto the radius or angle.

For this field the requested assertion is equivalent to $S_n=\varnothing$ eventually, by (1). I cannot rule out one or more simple zeros at infinitely many orders. Even (2) allows them to move with $n$.

## 1. Disk estimates used in the construction

We give the analytic details so that the conclusions need no conjectural lower estimate from the earlier papers. We use standard smooth 2D Euler theory, bounded-vorticity uniqueness as in the problem, and standard elliptic, Sobolev and maximal-function theorems. For background see [Drivas and Elgindi](https://arxiv.org/abs/2203.17221v2) and [Sueur on time smoothness](https://doi.org/10.1016/j.jde.2011.07.035).

On each ball $`\|f\|_*,\|g\|_*\le B`$ we need

```math
 \|P_n(f)\|_{C^{0,3/4}(\bar D)}\le(C_B L_n)^n,\qquad
 \|P_n(f)-P_n(g)\|_\infty\le(C_B L_n)^n\|f-g\|_8.                         \tag{4}
```

The jets are degree- $n$ homogeneous polynomials on finite-dimensional spans. Here and below $C_B$ may increase by an absolute factor at each use.

### Finite-order identities

For smooth data let $`Y_j=P_j(f)`$. Area preservation, conservation of the curl of $(DX)^T X_t$ in labels (its time derivative as a one-form is exact), and the wall condition $|X|^2=1$ give

```math
\begin{aligned}
 \mathrm{div}Y_k&=-\sum_{i+j=k}\det(\partial_1Y_i,\partial_2Y_j),\\
 \mathrm{curl}Y_k&=\mathbf1_{k=1} f-
        \sum_{i+j=k}(j/k)\mathrm{curl}((DY_i)^TY_j),\\
 x\cdot Y_k&=-\tfrac12\sum_{i+j=k}Y_i\cdot Y_j\quad (|x|=1).
\end{aligned}                                                            \tag{5}
```

Indices in these sums are positive. The second derivatives in the curl cancel. Subtract the extension $`-x\sum Y_i\cdot Y_j/2`$ to get zero normal trace. The zero-normal field is the sum of the gradient of the Neumann potential of its divergence and the rotated gradient of the Dirichlet potential of its curl, by simple connectivity. This proves polynomiality. At fixed order induction using ordinary $W^{2,p}$ estimates, products at doubled exponents and Sobolev embedding bounds $Y_k$ in every $W^{1,p}$, $`2<p<\infty`$, from a sup bound on the curl. The same induction gives convergence there for smooth uniformly converging approximations.

To see the identification for continuous curls, the smooth velocities on a fixed compact time interval are uniformly bounded in $W^{1,p}$ for each such $p$ by transport. Their time derivatives are bounded in $L^2$ by projecting the convection term onto divergence-free tangent fields. Spatial compactness in $C^0$ and time equicontinuity in $L^2$ give space-time compactness in $C^0$ since on the compact closure of the profiles the two topologies agree. The limit solves the weak equation with bounded curl, hence is the given solution. Paths converge by compactness and ODE uniqueness for the log-Lipschitz velocity (the kernel below gives this modulus by splitting at twice the label distance). Restarting (5) at any time bounds time derivatives through each fixed order plus one, so the paths converge in each finite time differentiability class at a fixed label. This proves the identification and polynomiality by approximation and interpolation.

### Uniform-in-order estimates

Use normalized disk area for norms in this subsection. Set $\mu(r)=1/(8+\log(2/r))$ for $`0<r\le2`$, extended constantly above 2. Then $\mu\asymp\Omega$ on $(0,2]$, $\mu(2r)\le 2^{1/4}\mu(r)$ and $\mu(r)\gtrsim r^{1/4}$ there. For $Q=B_r(x)\cap D$ let $h_Q$ denote the average and $m_s(h;Q)$ the $s$-power mean of $|h|$. Use

```math
 \mathcal S_s h(x)=\sup_{0<r\le2} m_s(h-h_Q;Q)/\mu(r),\quad
 B_p=1+\sum_{i=1}^{\lceil p\rceil}\mu(2^{-i}),\quad
 N_p(h)=B_p(\|h\|_2+\|\mathcal S_2h\|_p).
```

We have $`B_{8n}\lesssim L_n`$ and $`N_p(f)\lesssim B_p\|f\|_*`$. For $`8\le p<\infty`$ the following constants are independent of $p$,

```math
 \|\mathcal S_4h\|_p\lesssim\|\mathcal S_2h\|_p,\quad
 \|h\|_p\lesssim N_p(h),\qquad \|h\|_8\lesssim N_p(h)/B_p.              \tag{6}
```

Here are details of the high-moment step. The map $`u\mapsto u\|u\|_\infty/|u|`$ from the square $[-1,1]^2$ to the disk, fixing zero, is bi-Lipschitz by the bounded Lipschitz angular factors in it and its inverse. Use pulled-back area, comparable to Lebesgue measure. In any subsquare $Q_0$ and its dyadic subdivisions, put $`v^\#(x)=\sup_{R\ni x}m_1(v-v_R;R)`$. For $p'\ge2$ we have

```math
 m_{p'}(v-v_{Q_0};Q_0)\lesssim p'\,m_{p'}(v^\#;Q_0).
```

Indeed select recursively in each selected $R$, starting with $Q_0$, the maximal descendants where the mean of $|v-v_R|$ exceeds twice its mean on $R$. They occupy at most half the parent mass and their mean jumps are bounded by a constant times the parent oscillation by testing their immediate dyadic parents. Telescoping and differentiation bound $`|v-v_{Q_0}|`$ by a constant times the sum over selected $R$ of their mean oscillations times $\mathbf1_R$. When pairing with a test function, its absolute integral on $R$ is bounded by twice the integral of its dyadic maximal function on the part of $R$ left over. These parts are disjoint. Use Hölder and the dyadic maximal bound $p'$ at exponent $p'/(p'-1)$.

The preimage of a disk ball fits in a subsquare of comparable diameter and area whose image is in a fixed enlargement of that ball. Each descendant of side $h_0$ fits after mapping in a disk ball of comparable area of radius $\le C h_0$ about any of its image points. Comparing means and using doubling bounds $v^\#$ on the subsquare by $C\mu(r)\mathcal S_2 h$ in corresponding coordinates for the pullback of $h$. Applying the last inequality with $p'=4$ yields
$`\mathcal S_4h\lesssim(\mathcal M[(\mathcal S_2h)^4])^{1/4}`$ for the disk maximal operator. Its $L^{p/4}$ norm is uniformly bounded for $p/4\ge2$. For the $L^p$ estimate descend on the whole square to depth $k=\lceil p\rceil$. Each mean jump at level $j$ to $j+1$ costs pointwise $C\mu(2^{-j})\mathcal S_2h$. Apply the dyadic inequality with $p'=p$ on the final squares and sum their $p$-th powers. The remaining error in norm is at most $`Cp\mu(2^{-k})\|\mathcal S_2h\|_p`$, absorbed by $`C B_p\|\mathcal S_2h\|_p`$. Add the initial mean. The bound at exponent eight implies the last part of (6).

For $1/p=1/q+1/s$, $p\ge8$, one has

```math
 N_p(hg)\lesssim N_q(h)N_s(g),\qquad N_p(ah)\lesssim_a N_p(h)
```

for each fixed Lipschitz $a$. For the first estimate compare $hg$ with $`h_Qg_Q`$. The two terms for $\mathcal S_2$ are bounded by $`\mathcal S_4h\,(\mathcal M|g|^4)^{1/4}`$ and its interchange. Use (6), Hölder and $`B_p\le\min(B_q,B_s)`$, and eighth moments for the global term. For the multiplier compare to $a(x)h_Q$. The additional oscillation after division by $\mu(r)$ costs at most $`C_a r^{3/4}\|h\|_8/\mu(r)`$ by the area bound.

Every Hessian entry $T$ of either inverse Laplacian in (5) (subtract the mean for Neumann) satisfies $`N_p(Th)\lesssim N_p(h)`$. Indeed $T1$ is constant, $T$ is $L^2$ bounded, and its kernel off the diagonal has first $x$ derivatives bounded by $C|x-y|^{-3}$. For the last assertion the two Green functions up to terms independent of $x$ are

```math
 \frac{\log|x-y|-\log|1-x\bar y|}{2\pi},\qquad
 \frac{\log|x-y|+\log|1-x\bar y|-|x|^2/2}{2\pi}
```

in complex notation. Use $|1-x\bar y|\ge |x-y|$. Write $Q_j$ for the concentric disk ball of radius $\min(2,2^j r)$. Subtract $`h_{Q_1}`$ before applying $T$. On $Q_1$ use the $L^2$ estimate and area comparison. For the input on $`Q_{j+1}\setminus Q_j`$ with $j\ge1$ compare the output on $Q$ with its value at $x$. The derivative bound and telescoping of means cost
$`C2^{-j}\sum_{i=1}^{j+1}\mu(2^ir)\mathcal S_2h(x)`$.
Sum using doubling, giving $`\mathcal S_2(Th)\lesssim\mathcal S_2h`$.

For a zero-normal $Y$, the potentials thus control $N_p(DY)$ by the sum of the $N_p$ norms of divergence and curl. This controls $N_p(Y)$ as well by Poincaré, $`\int Y_i=-\int x_i\mathrm{div}Y`$, and $`\mathcal S_2Y\lesssim\|DY\|_8`$ by Morrey and (6). Use component sums. With $p_j=8n/j$ for $j\le n$, (5) and the product rule including the lift give

```math
 a_j=N_{p_j}(Y_j)+N_{p_j}(DY_j),\quad
 a_1\le C B_{8n}\|f\|_*,\qquad a_k\le C\sum_{i+j=k}a_i a_j\quad(k>1).
```

The Catalan bound gives $`\|Y_j\|_{W^{1,p_j}}\le(C_B L_n)^j`$ by (6). Morrey proves the first part of (4). For differences set $1/r_j=1/8+(j-1)/(8n)$. In each product change one factor at a time and use $`1/r_{i+j}=1/r_i+1/p_j`$. The ordinary div-curl estimate into $W^{1,r}$ is uniform on $4\le r\le8$ by interpolation of the potential estimates. Thus $`d_j=\|Y_j(f)-Y_j(g)\|_{W^{1,r_j}}`$ satisfies

```math
 d_1\lesssim\|f-g\|_8,\qquad d_k\le C\sum_{i+j=k}d_i(C_B L_n)^j\quad(k>1).
```

After division by $`(C_B L_n)^k`$ the partial sums increase at most geometrically, giving (4) by embedding. All estimates hold first for smooth data and pass to our compactly supported continuous data by mollifying the zero extension (the modulus is preserved by comparison to the vanishing boundary value). Equivalently the finite identities and estimates apply directly by induction.

For later use, estimates (4) for fixed norm bounds also hold for first or second data derivatives in fixed directions of norm at most one, with the same directions in differences and enlarged $C_B$. Interpolate the polynomial in each of at most two real parameters on $[-1,1]$. For the $n+1$ equispaced nodes the sum over cardinal polynomials of their coefficient absolute sums is at most $(2e)^n$, by denominators $(2/n)^n j!(n-j)!$ and numerator cost at most $2^n$. The same argument bounds every coefficient in those parameters.

## 2. Remote motion and the mixed derivative

Write $`v^\pm=v_1\pm i v_2`$, independent coordinates after complexification. The velocity kernel for ordinary area is

```math
 K^-(q,y)=\frac{-i}{2\pi}\left(\frac{1}{q^+-y^+}
                              +\frac{y^-}{1-q^+y^-}\right),             \tag{7}
```

with conjugate formula for $K^+$. This follows by differentiating the Dirichlet Green function. In kernel expressions $K$ denotes this kernel. Put $`E'=\{2/5\le |x|\le 17/20\}`$.

For data supported in the central quarter disk with a fixed norm bound,

```math
                  \|Z_n\|_{C^2(E')}\le C_B^n.                          \tag{8}
```

Indeed replace the source paths by $`A(t,y)=y+\sum_{j=1}^n t^jP_j(f;y)`$. On $|t|\le c/L_n$ their displacements are uniformly small by (4). Solve $`Q'=\int K(Q,A(t,y))f(y)\,dy`$ with $Q(0)=x$ in a fixed complex neighborhood of each point of $E'$. The two gaps in (7) are bounded below. Picard iteration gives a bounded holomorphic solution by reducing $c$. By vorticity transport and preservation of area the coefficients through order $n$ agree with the true ones. This can first be done for smooth approximants with support up to radius $1/3$, then passed to the limit by the finite-order convergence above. Cauchy's estimates give (8).

We develop the mixed derivative with two tests in a hole, following [Zhang and Cui's collision argument](https://github.com/DelicateNorman/euler-remote-annulus/blob/d74eff27aff178587a6ac6ffbe006be406a120b2/submission/proof.md). The bounds on the motion of the background will also be useful for counting zeros.

### A separated evolution

Let $F$ be smooth, supported in $R\le |l|\le1/4$, $R=e^{-J}$, with $`\|F\|_\infty+R\|\nabla F\|_\infty\le C_0`$. Choose a smooth label cutoff $\chi$ supported on $R/2\le |l|\le 15/16$, one on $R\le|l|\le17/20$, with derivatives of orders $i\le2$ bounded by $C_i R^{-i}$. Use small displacements $Y$ in the complex Banach space $C^{1,1/2}(\mathbb R^2)$ supported in the cutoff shell, $Z(l)=l+Y(l)$. Write

```math
\begin{split}
 \Phi_F(Y)(p)&=\chi(p)\int K(Z(p),Z(l)) F(l)\,dl,\\
 \mathcal K(Y,q)(p)&=\chi(p)K(Z(p),q),\\
 U(Y,q)&=\int K(q,Z(l))F(l)\,dl .
\end{split}
```

On a fixed small ball of $Y$ these maps are holomorphic, the latter two for $`|q^\pm|<R/3`$. We use the bounds

```math
 \|\Phi_F\|\le C R^{-2}\|F\|_{C^{0,1/2}},\qquad
 \|\mathcal K\|\le C R^{-6},\qquad |U|\le C R^{-1}\|F\|_1.             \tag{9}
```

For the last two, $|Y(l)|\le\epsilon |l|$ and the gap costs at most $C/R$ per reciprocal. Two spatial derivatives of the kernel suffice for the Hölder composition bound, followed by the cutoff. The image term in $\Phi_F$ is regular. For its direct term take real $Y$, $w=Z^+$, $z=p^+$, and

```math
 G(p)=\pi^{-1}\int F(l)/(w(p)-w(l))\,dl.
```

This is the Cauchy transform of the pushed density evaluated at $w(p)$. The chain rule and the Jacobian of the change of variables give
$`G_{\bar z}=(w_{\bar z}/w_z)G_z+F/w_z`$.
The Cauchy transform $\mathcal C$, convolution with $1/(\pi z)$, takes compactly supported $C^{0,1/2}$ inputs in the unit disk boundedly into $C^{1,1/2}$ by the logarithmic potential Schauder estimate and the separated kernel outside. Decay and uniqueness give
$`G=\mathcal C((w_{\bar z}/w_z)G_z+F/w_z)`$.
The linear part is a contraction for small $Y$, yielding the claimed analytic dependence by a Neumann series, linear also in complex densities. Exchange the two coordinates for the other component. Multiplication by $\chi$ gives (9). This argument requires no complex area-preservation assumption.

For $T=c R^{10}$, $|t|\le T$, solve

```math
 Y'=\Phi_F(Y),\qquad Q_y'=U(Y,Q_y),\qquad Y(0)=0,\quad Q_y(0)=y
```

for $`|y^\pm|<R/8`$. By (9), Picard iteration works on slightly larger disks with displacement at most $CTR^{-6}$ and contraction factor at most $CTR^{-7}$. Thus $`D_y Q_y=I+O(R^3)`$ on $|y^\pm|\le R/16$ by Cauchy. All variation equations below have zero initial conditions. A unit of added vorticity at $a$ has outer response kernel $B_a$ satisfying

```math
 B_a'=D\Phi_F(Y)B_a+\mathcal K(Y,Q_a).
```

It is bounded by a constant on these smaller disks. For two distinct real labels $a,b$ in the inner hole let

```math
\begin{aligned}
 A_y&=D_q U(Y,Q_y),\qquad C_y=D_q\mathcal K(Y,Q_y),\\
 W_{b|a}'&=A_b W_{b|a}+D_YU(Y,Q_b) B_a+K(Q_b,Q_a),\\
 V_{a,b}'&=D\Phi_F(Y)V_{a,b}+D^2\Phi_F(Y)[B_a,B_b]\\
 &\quad+D_Y\mathcal K(Y,Q_a) B_b+D_Y\mathcal K(Y,Q_b) B_a
       +C_a W_{a|b}+C_b W_{b|a}.
\end{aligned}                                                            \tag{10}
```

Use also the equation with $a,b$ exchanged. Then for smooth tests $`h_1,h_2`$ of disjoint compact supports inside $`|y|<R/32`$, at $x\in E'$,

```math
\begin{split}
 DP_m(F;x)[h_1]&=\int [t^m]B_a(x)h_1(a)\,da,\\
 D^2 P_m(F;x)[h_1,h_2]&=\iint [t^m]V_{a,b}(x) h_1(a)h_2(b)\,da\,db.
\end{split}                                                              \tag{11}
```

For justification, for smooth data $`F+\lambda h_1+\nu h_2`$ extend the outer displacement by moving labels with velocity multiplied by $\chi$ at the initial label. True paths are used on the support of $F$ and on $E'$. The outer equation has right side $`\Phi_F(Y_*)+\int\mathcal K(Y_*,q_y)(\lambda h_1+\nu h_2)(y)\,dy`$ where $q_y$ are true probe paths. This follows from transport using only true source paths. At first order in the parameters this gives $B$. For a label $b$ on the second support, set $\nu=0$ and differentiate the equation $`q_b'=U(Y_*,q_b)+\lambda\int K(q_b,q_a)h_1(a)\,da`$ in $\lambda$ at zero. The disjointness gives a positive gap and this gives $W_{b|a}$ integrated against $h_1$. Reverse the roles and take the coefficient of $\lambda\nu$ in the outer equation to get (10)–(11). All operations are on finite time coefficients by the smooth equations and polynomiality. No dynamics for a point vortex acting on itself is used.

### Collision and the angular coefficient

Set $a=0,\ b=r e,\ e=(\cos\theta,\sin\theta)$, $W=rW_{b|a}$ and $`S=W_{b|a}+W_{a|b}`$. The differences $`(Q_b^\pm-Q_a^\pm)/r`$ extend holomorphically within $1/2$ of $e^{\pm i\theta}$ on $`|r|<R/64`$. The direct singularities in $S'$ cancel by antisymmetry. Its terms involving $W,S$ become $`A_a S+(A_b-A_a)W/r`$, and the last terms of $V'$ become

```math
                          C_a S+(C_b-C_a)W/r.                            \tag{12}
```

The quotients extend by differentiation. Hence $W,S,V$ extend holomorphically across $r=0$ with bounded norms for $|t|\le T$. In detail (9) and Cauchy charge a constant for each of at most two $Y$ derivatives and $C/R$ per $q$ derivative up to two. Coefficients and forcings in the successive linear equations cost at most $CR^{-8}$ when earlier unknowns are bounded, so time $T$ suffices. Also for real $`0<|b|<R/64`$ and $`|a^\pm|<|b|/8`$ the unreduced equations give $`\|V_{a,b}\|\le C/|b|`$ by the mutual gap, holomorphically in $a$.

At collision put $`M=D_y Q_y|_{y=0}`$ and $`\beta=\partial_{\bar z}u_F^+(0)`$ for the initial velocity. Then $W'=A_0 W+\mathcal D$, where

```math
 \mathcal D^-=\frac{-i}{2\pi}\frac1{(Me)^+},\qquad
 (Me)^+=a(t)e^{i\theta}+b(t)e^{-i\theta},\qquad
 a(0)=1,\quad b(0)=0,\quad b'(0)=\beta.
```

The reciprocal has terms $(-b)^j a^{-1-j}e^{-i(2j+1)\theta}$. At time order $k\ge1$ in $W$ the largest absolute frequency is at most $2k-1$, with extreme term in $W^-$ equal to
$-i(-\beta)^{k-1}e^{-i(2k-1)\theta}/(2\pi k)$
and conjugate in $W^+$. Indeed $A_0 W$ uses lower time orders. In $S'$ the regular forcing at collision has no angular dependence and the coefficient multiplying $W$ is linear in $e$. Thus $[t^k]S$ has frequencies of modulus at most $2(k-1)$. By induction in (10)–(12) the order $m$ of $V$ has no frequency beyond $2m-2$, and for $m\ge2$ only the second term of (12) at its highest possible frequency can attain this bound. Its factor at time zero is $`D_y^2 K(x,0)[e,W]`$ with minus component

```math
                \frac{-i}{\pi}\big((x^+)^{-3}e^+W^++x^+ e^-W^-\big).
```

For $n\ge2$ let $T_{m,n}$ denote the map from $\xi=u+iv$ to the angular average of the collision coefficient $[t^m]V$ against $u\cos((2n-2)\theta)+v\sin((2n-2)\theta)$. It vanishes for $`m<n`$. Writing $z=x^+$ and $H=(-\beta)^{n-2}$ gives

```math
 (T_{n,n}\xi)^-=
       \frac{z^{-3}\overline H\,\xi-z H\,\bar\xi}{4\pi^2 n(n-1)}.       \tag{13}
```

Here time integration divides by $n$ and angular averaging by two. The least singular value is at least $(|z|^{-3}-|z|)|\beta|^{n-2}/(4\pi^2 n(n-1))$ on $E'$. In particular the two terms cannot cancel there.

### Smooth tests

For integers $2\le P\le J$ use scales

```math
          r_c=e^{-20J},\qquad d=e^{-60J},\qquad d_0=e^{-120J}.
```

Let $\nu_\rho$ be the density of $\rho s e_\theta$ under $`\psi(s)ds\,d\theta/(2\pi)`$ with $\psi$ smooth, nonnegative, compactly supported in $(1,2)$ and of integral one. Superscript $l[\xi]$ multiplies a density by $u\cos l\theta+v\sin l\theta$. For $u_j=1+j/P$, $0\le j\le P$, let $w_j$ be the interpolation weights evaluating at zero. Set $`E_\rho=\sum_j w_j\nu_{\rho u_j}`$. The sum of $|w_j|$ is at most $\sum_j(2P)^P/(j!(P-j)!)\le(4e)^P$. Use

```math
      h_0=e^{-400J}(E_{d_0}-\nu_{r_c}),\qquad
      h_n[\xi]=e^{-200J} E_d^{2n-2}[\xi]\qquad (2\le n\le P).
```

Each has mean zero. The support of $h_0$ misses all the variable supports. Their summed $C^1$ norms for $|\xi|\le2$ are at most $e^{-10J}$ for large $J$ since the density bound is $C(1+l)\rho^{-3}$ before weighting and the largest exponents before interpolation are $-40J,-20J$.

Uniformly for $1\le m\le P,\ 2\le n\le P$ on $E'$ we have in operator norm

```math
 \|DP_m(F)[h_n]\|_\infty+
 \|D^2P_m(F)[h_0,h_n]-e^{-600J}T_{m,n}\|_\infty\le e^{-10JP}.           \tag{14}
```

For the first term expand $[t^m]B$ in radius to degree $P$ and interpolate to zero. Only the constant survives interpolation and it has zero angular average against the test. In the inner part of the second term first extrapolate $a$ to zero at fixed real $d\le |b|\le4d$, using a circle of radius $d/16$, then extrapolate $b$ radially by the collision extension. For the mean correction fix $a$ at scale $r_c$, extrapolate $b$ on a circle of radius $r_c/16$ and again use zero angular mean. The ratios for the Taylor tails are bounded by constant multiples of $`d/R,d_0/d,d/r_c`$ respectively for the indicated separated, inner and correction expansions. Every remainder including the interpolation weights is bounded, even dropping the small masses, by

```math
           C(4e)^{2P}T^{-m}e^{120J}(Ce^{-40J})^{P+1}
```

by Cauchy's formula and the geometric tail. Since $T^{-1}=c^{-1}e^{10J}$, their sum gives (14) for sufficiently large $J,P$. This argument uses the whole collision limit only after the first extrapolation.

## 3. A common family and estimates for any pair of orders

Take $\Lambda=2^{24}$, $N_k=\Lambda^k$, $`J_k=\tau N_k`$ for a large even $\tau\ge\Lambda$. At stage $k$ use $`J=J_k,\ P=N_{k+1}`$. Put in the main shells

```math
  \sum_{j=J/2}^{J}\frac{\phi(e^j r)\cos(2\theta)}{1+\log 2+j}
```

for fixed smooth $\phi\ge0$, nonzero and compactly supported in $(1,2)$. Starting at a late stage add

```math
         \alpha_J h_0+\epsilon_J\sum_{n=N_k}^{P-1}h_n[\xi_n],
       \qquad \alpha_J=e^{-5000J},\qquad \epsilon_J=e^{-12000J},         \tag{15}
```

with two independent real coordinates in $[-1,1]$ per order. We assign each order to just one stage. The main shells start at $k=0$, and $\tau$ can be increased to achieve the prescribed support. Denote the sum before normalization by $g$.

The shell supports are disjoint since $`2<e`$, the tests are deeper, and $`2e^{-\Lambda J/2}<e^{-120J}`$ separates stages. A main shell at scale $\rho=e^{-j}$ has sup and gradient bounded respectively by $C\Omega(\rho)$ and $C\Omega(\rho)/\rho$. Use $\Omega(\rho)\min(1,s/\rho)\le\Omega(s)$, since $\Omega(r)/r$ is nonincreasing, and the $C^1$ bound for each packet of tests. At most two of these disjoint pieces enter a difference. There is a common $`\|\,\cdot\,\|_*`$ bound $B\ge1$ independent of $\tau$ and of the parameters, also for partial sums by stages. Uniform convergence holds by disjointness and decay of the sup norms. Every term is mean-zero and invariant under $y\mapsto-y$. Put $f=g/B$. Since the number $B$ is fixed throughout the parameter cube, $`Z_m=B^{-m}P_m(g)/L_m^m`$.

Let $F$ consist of all main shells through the current stage and all earlier tests. It obeys the assumptions of (9) with $R=e^{-J}$ and uniform $C_0$ by the gradient estimates and $120 J_{k-1}<J$ for earlier stages. The direct part of $\beta$ from stage $h\le k$ of main shells is

```math
      -\frac i2\int_1^2\phi(s)\,\frac{ds}s
               \sum_{j=J_h/2}^{J_h}(1+\log 2+j)^{-1},                  \tag{16}
```

where the $i$ multiplying the integral denotes the imaginary unit. This follows from the angular factor $-i e^{2i\theta}/(2\pi r^2)$ in the derivative of $K^+$. Each sum is bounded below uniformly. The wall contribution is bounded. In fact **$\beta$ is independent of all test choices**. In the direct and wall derivatives only harmonics of absolute frequency two contribute (the image derivative is proportional to $(y^+)^2$). All test modes are radial or have frequency greater than two since we start the tests where $N_k\ge3$.

Consequently $`|\beta|\ge c_0 L_n`$ at late stages for $`N_k\le n<P`$ since $L_n\le1+24(k+1)$. Formula (13) then gives $`\sigma_{\min}(T_{n,n}/L_n^n)\ge c_1^n`$ on $E'$ for $`0<c_1<1`$ independent of $\tau$. Choose $\tau$ large enough that $c_1^n\ge e^{-J}$ and all fixed exponential costs $C^m$ from (4), (8) and the fixed-parameter interpolations, including normalization by $B$ or its inverse, are bounded individually by $e^J$ through $m\le P$. This is possible since $P/J=\Lambda/\tau$. Fix the start of testing afterwards.

Write $`\widehat Z_m=P_m(g)/L_m^m`$. For $n$ in stage $J$ and **any** $1\le m\le P$ set $`A_{mn}=DP_m(g)[h_n]/L_m^m`$. Then

```math
 \left\|A_{mn}-\alpha_J e^{-600J}T_{m,n}/L_m^m\right\|\le e^{-9990J},
 \qquad \|A_{mn}\|\le e^{-4990J}.                                     \tag{17}
```

Indeed, future stages have joint $L^8$ norm at most $C e^{-\Lambda J/8}$ by their area. Removing them from the derivative costs this times $e^J$ by (4) and interpolation. Removing the variable part of (15) costs at most $C\epsilon_J e^J$. Expand the derivative at $`F+\alpha_J h_0`$ in $\alpha_J$ using the coefficient bound following (6). The terms from degree two onwards cost $\le 2\alpha_J^2 e^J$. The constant and linear coefficients are given up to (14), with the linear coefficient itself bounded by $e^J$. This gives both bounds for all sufficiently late stages. In particular (17) applies when $m$ belongs to **any earlier stage**, even the first one. No ratio restriction on the two orders is needed.

### Two possibly distant stages

Fix $x\in E'$, freeze all coordinates except the selected ones and average the control Jacobian along any straight segment in their cube. The average gives the difference of values upon application to the difference of controls. For $`\xi_n\mapsto\widehat Z_n(x)`$ the averaged block has smallest singular value $\ge e^{-17602J}$ by (17), since $`\partial_{\xi_n}\widehat Z_m=\epsilon_J A_{mn}`$ and the leading diagonal map is fixed along the segment by (16).

Now take orders $`n<m`$ with stage scales $I\le J$ respectively and the pair of those outputs and controls. Write the averaged Jacobian as

```math
                        \begin{pmatrix}D_n&U\\ V&D_m\end{pmatrix}.
```

The diagonal inverses have norms at most $e^{17602 I},e^{17602 J}$. The upper right has norm $\le e^{-21990J}$ by (17) applied at the later stage and $T_{n,m}=0$. If $I=J$ then $`\|V\|\le e^{-16990J}`$ by (17). If $`I<J`$, use only the derivative bound (4) at order $m$ to get $`\|V\|\le e^{J-12000 I}`$. In the latter case $I\le J/\Lambda$. Thus the inverse of the lower triangular part has norm at most

```math
 e^{17602I}+e^{17602J}+e^{17602(I+J)}\|V\| <e^{18500J}.
```

Indeed the last exponent in units of $J$ is at most $18214$ in one stage and $17603+5602/\Lambda$ in different stages. Restoring $U$ loses at most its norm in least singular value. Hence the distance between the two output pairs is at least $e^{-19000J}$ times the distance between the corresponding controls. The single-order map has the same lower bound with its own scale. This averaging uses the fixed leading diagonal matrices, since a lower singular-value bound for varying matrices alone would not suffice.

Give all real coordinates independent uniform laws. Continuity of the field in the product topology follows by the uniform tail bound. Finite jets and their values on compact label sets are continuous by (4) and (8). For a single output or pair within balls of radius $r$ at zero, the preimage in the active cube has diameter at most $`2\sqrt2\,B^m e^{19000J}r`$ after normalization to $f$, with $m$ the largest selected order. Bound its measure by the volume of an enclosing box and integrate in the frozen controls. Since $J\le\tau m$, for a fixed $b\ge1$ sufficiently large (for example $b=20000\tau+\log B+10$ after the above choice of $\tau$), all late orders and $x\in E'$ satisfy

```math
\begin{split}
 \|Z_n\|_{C^2(E')}&\le e^{bn},\\
 \Pr\{|Z_n(x)|\le r\}&\le e^{2bn}r^2,\\
 \Pr\{\max(|Z_n(x)|,|Z_m(x)|)\le r\}&\le e^{4bm}r^4\qquad(n<m).
\end{split}                                                             \tag{18}
```

The two probability estimates hold at every $`r>0`$. The first follows from (8). The derivatives are measurable, for instance by difference quotients on the interior of $E'$.

## 4. Isolation, separation and the reduction to actual zeros

For each $m$ take a net in $E$ of mesh $\delta=e^{-14bm}$ with at most $C\delta^{-2}$ points. If (2) fails for $`n<m`$, at a net point within $\delta$ of $x$ both outputs are at most $2e^{-12bm}$ for large $m$, by (18) on the padded region. The probability summed over $`n<m`$ in the testing range is at most

```math
                  C m e^{(28+4-48)bm}.
```

It is summable. On the two boundary circles an $e^{-14bn}$ net costs $C e^{14bn}$ points. The single-order bound in (18) yields a summable $C e^{(14+2-24)bn}$ for the event $`\min_{\partial E}|Z_n|\le e^{-12bn}`$. By Borel–Cantelli, (2) and the boundary lower bound hold eventually almost surely. Within $e^{-14bn}$ of the boundary this gives $`|Z_n|>\tfrac12e^{-12bn}`$ for large $n$.

For the key interior estimate, let $s=bn$. If at $x\in E$

```math
                 |Z_n(x)|\le e^{-22s},\qquad
                 \sigma_{\min}(D Z_n(x))\le e^{-10s},                 \tag{19}
```

take a unit vector of least expansion. On the segment through $x$ in this direction of half-length $e^{-12s}$, Taylor's estimate bounds the output by $2e^{-22s}+C e^{-23s}$. Thicken the segment by $e^{-24s}$ in the perpendicular direction. The rectangle is in $E'$ and the output is at most $4e^{-22s}$ there for large $s$. Its area is $4e^{-36s}$. But the expected area in $E'$ where this last bound holds is at most $C e^{(2-44)s}$ by Fubini and (18). Thus the probability that (19) holds anywhere is $\le C e^{-6s}$. This is summable. All the preceding almost-sure statements hold on a single event.

Fix a realization on that event. At a zero $a$ in $E$ we have least singular value at least $e^{-10s}$. Taylor's inequality with the Hessian bound $e^s$ excludes any other zero within $e^{-12s}$, since the linear term dominates there. If $|Z_n(x)|\le e^{-30s}$, $x$ is away from the boundary as above and $D Z_n(x)$ has inverse norm at most $e^{10s}$. On the closed ball centered at $x$ of radius $2e^{10s}|Z_n(x)|$ the map

```math
                     y\longmapsto y-D Z_n(x)^{-1}Z_n(y)
```

has Lipschitz constant at most $`2e^{-9s}<1/2`$ and takes the center at most half the radius away. The ball is inside $E$. Its fixed point is a zero, with the zero-radius case immediate. This proves the covering in (1).

The lower bound in (1a) follows from the last distance estimate if $|Z_n|\le e^{-30s}$, and from $d_n\le1$ otherwise. If $`d_n(x)<1/20`$, the segment from $x$ to a closest zero stays in $E'$ and (18) gives $`|Z_n(x)|\le e^s d_n(x)`$. For $d_n(x)\ge1/20$ use $`|Z_n(x)|\le e^s\le e^{2s}d_n(x)`$ for large $n$. These estimates are uniform for arbitrary sequences of labels. In particular their normalized roots have zero liminf precisely when their capped distances to the corresponding zero sets have zero liminf after taking $n$-th roots.

For the topology statement, on the ball of radius $e^{-18s}$ at each $a\in S_n$ use the map

```math
             y\longmapsto y-DZ_n(a)^{-1}(Z_n(y)-v)
```

with arbitrary $|v|\le e^{-Hn}$. It moves the center by at most $e^{-20s}$ and has derivative norm at most $e^{-7s}$. Thus each value has a unique preimage there, in the interior, and the derivative of $Z_n$ is invertible throughout the ball. These balls are disjoint and inside $E$. By (1) there are no other preimages in $E$, since $H-11b\ge19b$. The inverse function theorem gives the stated disks including their boundaries.

The order-window and counting conclusions of part 2 follow because $n,m\in[M,AM]$ imply $An\ge m$ when $`n<m`$, so two misses would violate (2). Successive misses at a fixed label must have ratio greater than $A$.

## 5. Counting the possible failures

A direct use of (8) and analytic approximation on fixed neighborhoods would lead to a quadratic count. We get a growing complex domain using the long gaps in the support, the finite angular bandwidth outside each gap, and central symmetry. The next argument uses finite Taylor coefficients throughout.

### Complex rotations and bounds for source moments

Fix a large order $n$, denote $L=L_n$ and take $J$ to be the largest stage scale $J_k$ with

```math
                          J\le \eta\sqrt{\log L}
```

for a sufficiently small fixed $`\eta>0`$. Thus $`J>\eta\sqrt{\log L}/\Lambda`$ eventually. Split $f=F+G$ with $F$ all stages up to and including this $J$ and $G$ the rest. Here $F$ includes the tests at $J$ and is already normalized. Its support lies at radii $\ge R=e^{-120J}$, whereas $G$ lies in $|y|\le2e^{-\Lambda J/2}$. The angular frequencies of $F$ are at most $2J$ in modulus by $P\le J$. Also $`\|F\|_{C^1}\le C e^{C J}`$ by the shell and packet estimates.

Use the truncated source paths

```math
                 A(t,y)=y+\sum_{j=1}^n P_j(f;y)t^j,\qquad |t|\le c/L.
```

By (4) these have uniformly bounded $C^{0,3/4}$ norm if $c$ is small enough. They vanish at zero because the flow is odd by rotational symmetry through $\pi$ and uniqueness. In particular on $\mathrm{supp}G$ both $|A^\pm|$ are at most $C e^{-3\Lambda J/8}$. For a complex parameter $\lambda\ne0$ define $D_\lambda$ on complex vectors by

```math
              (D_\lambda v)^+=\lambda v^+,\qquad
              (D_\lambda v)^-=\lambda^{-1}v^-.
```

On the unit circle these are real rotations. Let $F_\lambda$ be the trigonometric polynomial $F$ with each mode $e^{ih\theta}$ multiplied by $\lambda^{-h}$. For $e^{-J}\le|\lambda|\le e^J$,

```math
       \|F_\lambda\|_{C^{0,1/2}}\le e^{C J^2},\qquad
       |(D_\lambda A(t,y))^\pm|< R/8\quad(y\in\mathrm{supp}G).    \tag{20}
```

Indeed each Fourier projection, written as an average of real rotations times phases, has norm at most $`\|F\|_{C^{0,1/2}}`$, and there are at most $4J+1$ modes. This avoids any requirement of spatial analyticity in radius.

With the cutoff for this $R$ from (9), solve on the outer labels

```math
 Y_\lambda'=\Phi_{F_\lambda}(Y_\lambda)
       +\int\mathcal K(Y_\lambda,D_\lambda A(t,y))G(y)\,dy,\qquad
 Y_\lambda(0)=0.                                                       \tag{21}
```

On a fixed small displacement ball the right side and its displacement derivative on a smaller ball are at most $`e^{C_* J^2}`$ by (9), (20) and Cauchy, with $`C_*`$ independent of $n$. Fix $\eta$ so that $`C_*\eta^2<1/4`$. Picard iteration on $|t|\le c/L$ therefore gives a solution in the small ball, holomorphic in time and $\lambda$ (the bounds have slack, or use the open annulus and continuity to its boundary). Only the outer data have been rotated as functions of labels. The entire inner motion was supplied in (21), so we incur no cost for rotating the angular frequencies of the inner vorticity.

For every integer $h\ge1$ define the moments

```math
 M_h^\pm(t)=\int (A^\pm(t,y))^h f(y)\,dy
```

and

```math
 M_{h,\lambda}^\pm(t)=
   \int\big((p+Y_\lambda(t,p))^\pm\big)^h F_\lambda(p)\,dp
       +\int \big((D_\lambda A(t,y))^\pm\big)^h G(y)\,dy .
```

For $0\le j\le n$,

```math
       [t^j]M_{h,\lambda}^\pm=\lambda^{\pm h}[t^j]M_h^\pm.             \tag{22}
```

To justify this first take $|\lambda|=1$. For a smooth finite truncation of the stages, rotation covariance gives the true rotated inner paths by rotating both the initial labels and their paths. Substitution in the outer equation gives (21) through the required orders, since the cutoff is one at outer sources, and replacing the inner paths by their Taylor polynomials preserves the coefficients. Change variables only by a real rotation in the integrals. This proves (22) for the finite truncation. As more stages are taken, the data and fixed jets converge uniformly by Section 1. The coefficients of (21) converge by recursion using (9) and the gaps for the inner arguments, with $F$ fixed. Thus the identity holds on the unit circle for $f$. Holomorphy in $\lambda$ now gives it on the whole annulus.

By (20)–(21) the left hand moment before coefficient extraction has size $`\le C^h e^{C_*' J^2}`$, increasing the constant $`C_*'`$ if needed. Use the outside circle for plus and the inside circle for minus in (22), and Cauchy in time. This gives

```math
       |[t^j]M_h^\pm|\le e^{C_*' J^2}(Ce^{-J})^h(L/c)^j
                   \qquad(0\le j\le n).                               \tag{23}
```

We may and do take $\eta$ small enough that also $`C_*'\eta^2<1/4`$. There is no dependence of these constants on $\eta$.

### Extension in the two spatial variables

Let $M_h^{\pm,[n]}$ be the truncation through order $n$ of $M_h^\pm$. On $|t|\le c/(2L)$ use the following velocity, in independent variables $q^\pm$,

```math
 U^-(t,q)=-\frac{i}{2\pi}
       \sum_{h\ge1}\left(
       \frac{M_h^{+,[n]}(t)}{(q^+)^{h+1}}
        +(q^+)^{h-1} M_h^{-,[n]}(t)\right).
                                                                            \tag{24}
```

For $U^+$ interchange the signs of the coordinates and the moments and use $+i$ instead of $-i$ in the prefactor. There is no monopole since $\int f=0$. On the original real observation region these are the correct velocity coefficients at fixed spatial position through order $n$ by (7), geometric expansion, and the source change of variables. Equivalently, first expand (7) with the untruncated moments of $A$ on a fixed neighborhood of $E$ where the geometric series is uniformly convergent for small $c$, then take time coefficients.

For $`e^{-J/2}<|q^\pm|<e^{J/2}`$ the series converge normally. Both velocity and first spatial derivatives are bounded by $`C e^{C_*' J^2+C J}\le L^{1/2}`$ eventually. Indeed each summand costs at most a fixed prefactor times $`e^{C_*' J^2+J}(1+h)(Ce^{-J/2})^h`$, also for the first derivatives. For initial values

```math
                 e^{-J/3}<|x^\pm|< e^{J/3}
```

solve $Q'=U(t,Q)$, $Q(0)=x$. Picard iteration works up to $|t|\le c/(4L)$ since the displacement $O(L^{-1/2})$ is much smaller than $e^{-J/3}$ and the contraction factor tends to zero. Thus the coefficient $`[t^n](Q-x)/L^n`$ is holomorphic on this product of annuli with norm at most $C_2^n$ by Cauchy. It gives $Z_n$ on $E$ by equality of the trajectory recursions. The extension does not presume that any actual particle series has positive time radius.

### Polynomial approximation and a real zero count

In the Laurent expansion in the two independent variables $z=x^+,w=x^-$ the coefficient of $z^u w^v$ is bounded by

```math
                     C_2^n e^{-J(|u|+|v|)/4}
```

by the two Cauchy circles in each variable. Restrict to $w=\bar z$, and truncate to $|u|,|v|\le d=\lceil D_0 n/J\rceil$ where $D_0$ is fixed sufficiently large. On $E$ the real components, taking real parts after the linear change back to Cartesian coordinates, give a real Laurent approximation $V_n$ with

```math
                \|Z_n-V_n\|_{C^1(E)}\le e^{-40bn}.                     \tag{25}
```

Indeed a monomial and its first derivatives there cost $\le C(1+|u|+|v|)2^{|u|+|v|}$, so the tail is bounded by $C C_2^n e^{-Jd/8}$ for large $J$. Taking real parts only interchanges or conjugates coefficients and swaps exponents. Multiplication by $(zw)^d=|x|^{2d}$ gives two real polynomials of total degree at most $4d$.

For every $a\in S_n$, on the ball of radius $e^{-20bn}$ about $a$, the map $`y\mapsto y-DZ_n(a)^{-1} V_n(y)`$ has derivative norm at most
$`e^{10bn}(e^{-19bn}+e^{-40bn})<1/2`$ and moves the center by at most $e^{-30bn}$. The balls lie inside $E$ and are pairwise disjoint. There is a zero of $V_n$ with invertible derivative in each by contraction. They remain regular common zeros after clearing denominators.

For clarity, the number of such regular common zeros of two polynomials of degrees $\le D$ is $O(D^2)$. If either is zero identically there are none. Divide by their complex polynomial gcd, which cannot vanish at a regular common zero since the two gradients would then be dependent. For any finite list of the remaining regular zeros choose linear coordinates giving distinct first coordinates and preserving the full degrees as degrees in the second variable (avoid finitely many directions). The resultant in the second variable is nonzero by coprimality. Its Sylvester determinant has at most $2D$ rows, entries of degree at most $D$ in the first coordinate, and vanishes at every first coordinate on the list. Thus the list has size at most $2D^2$. This proves

```math
                     \# S_n\le 32 d^2=O(n^2/\log L_n),                \tag{26}
```

since $`J>\eta\sqrt{\log L_n}/\Lambda`$. This proves part 1.

## 6. Prescribed sets and exceptional projections

Give the constructed field one additional independent uniform real rotation about zero. All assertions about zeros, (1) and (2) are invariant under this rotation. Conditional on a realization as in Sections 4–5, the probability that some rotated zero at order $n$ lies within $e^{-an}$ of $K$ is at most

```math
                         \#S_n\, w_K(e^{-an}).
```

If (3) holds, only finitely many such orders occur almost surely. Choose $H\ge30b$ with $H-11b\ge a$. By (1) the rotated field has $`R_n>e^{-H}`$ on $K$ for all sufficiently large $n$. Measurability can also be seen by minimizing continuous functions on compact sets, for example the condition that some zero lies in a closed neighborhood of $K$.

For an additional prescribed compact set $K_0$ of upper box dimension below $`s_0<2`$, fix the rotation first. Use an $e^{-(H+2b)n}$ net in the inversely rotated $K_0$, of cardinality at most $C e^{s_0(H+2b)n}$. The first two bounds in (18) give probability at most $`C e^{[s_0(H+2b)+2b-2H]n}`$ of a point with $R_n\le e^{-H}$ there. This is summable for large $H$, uniformly in the rotation. Fubini gives the simultaneous choice. This proves part 3.

Here is a full-dimensional example testing the gain in (26). For sufficiently large integers $k$ put

```math
             p(k)=\left\lfloor\log_2(k^3\log k\log\log k)\right\rfloor.
```

Eventually $`p(k)<k`$ and its increments are zero or one. Prescribe a set of binary digit positions whose count through $k$ is $p(k)$ for every sufficiently large $k$, using arbitrary initial positions with the right first count. Let $C_0\subset[0,1]$ consist of numbers represented by binary strings with all those digits zero. It is compact as the image of the closed string space. Take

```math
                K=\{ r e^{i\theta}:1/2\le r\le3/4,\ \theta\in C_0\}.
```

There are $2^{k-p(k)}$ allowed prefix intervals of length $2^{-k}$. At angular scale comparable to $2^{-k}$ the neighborhood length is comparable to $2^{-p(k)}$ by enlarging these intervals for the upper bound and using the allowed left endpoints for the lower bound. Angular distance modulo $2\pi$ is bounded by a constant times Euclidean distance on $E$. Hence for every fixed $`a>0`$,

```math
          w_K(e^{-an})\asymp_a (n^3\log n\log\log n)^{-1}.
```

Condition (3) holds by comparison with $\sum 1/(n\log n(\log\log n)^2)$, whereas the analogous series with $n^2$ alone in the numerator weight diverges. Independent fair choices of the free digits give mass at most $C2^{-k+p(k)}$ to any interval of length $2^{-k}$. Taking the product with normalized Lebesgue measure in radius and using the bi-Lipschitz polar chart here bounds the mass of a ball of radius $r$ by $C_\delta r^{2-\delta}$ for every $`\delta>0`$. The mass distribution bound gives $\dim_{\rm H}K=2$.

Finally fix any $H\ge30b$ and let $F_H$ be the set where $R_n\le e^{-H}$ infinitely often. For small $`t>0`$ set $\ell=\log(1/t)$ and

```math
                   h(t)=\frac{1}{\ell^3\log\ell\log\log\ell}.
```

By (1), (26) and the same convergent series, the sum of $h$ of the covering diameters over all sufficiently large orders is finite. Taking tails gives $\mathcal H^h(F_H)=0$. The same is true for the set of radii whose circles contain a failing label at infinitely many orders, and the set of angles whose rays do so. The label may change at each order. Indeed project each cover before taking the limsup, using the Lipschitz radius and unit-direction maps on $E$ and $h(Ct)\asymp h(t)$ for fixed $`C>0`$. In particular these conclusions also apply to pointwise zero liminf. This does not preclude an infinite succession of nonempty $S_n$.

## Verification and provenance

The accompanying standard-library Python verifier checks the finite algebra used in the proof. It recomputes collision harmonics by formal Laurent arithmetic on test frames, checks signed interpolation and the image term, and checks the exponent inequalities for the derivative blocks, probability bounds, inverse estimates and counting argument. It includes deliberately incorrect controls. These checks do not prove the analytic estimates or select an infinite sequence of controls. The existence result uses the proof above.

The problem and the input construction are due to Xinglang Zhang and Zhiqing Cui. The preceding derivation adapts their [remote-observation text at the proposal revision](https://github.com/DelicateNorman/euler-remote-annulus/blob/d74eff27aff178587a6ac6ffbe006be406a120b2/submission/proof.md) and [disk jet text at the cited revision](https://github.com/DelicateNorman/euler-every-order/blob/2c5261018e19a2938a0ff54c327031ea18e2f0c5/submission/proof.md), distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The modifications and remaining gap are stated at the start. The finite polynomial example through order 13 in the proposal concerns a different field and is not used here.
