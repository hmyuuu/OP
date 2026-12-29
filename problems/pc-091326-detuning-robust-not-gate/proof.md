# Second-order detuning-robust NOT gates: the single-axis optimum, near-planar optimality, and T > 3π with phase control

**Contributors:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: partial solution of OP-0060.** The question "is $T_{\min}=T_*$ for every phase-controlled drive?" stays open. This note proves three theorems that narrow it.

## 0. Setting and results

A pulse is a measurable drive with $\Omega_x^2+\Omega_y^2\le 1$. Its error curve is $r(0)=0$, $r'=v$, $v\cdot\vec\sigma=U_0^\dagger ZU_0$. The pulse is a second-order robust NOT gate exactly when

$$|v|=1,\quad |v'|\le 1,\quad r(T)=0,\quad \int_0^T r\times v\,dt=0,\quad v(T)=-v(0). \tag{1}$$

We call such a curve *admissible*. We write $\angle$ for the angle on $S^2$; $|v'|\le1$ means $\angle(v(s),v(t))\le|s-t|$. A constant phase shift of the drive rotates the curve about the $z$ axis; in the curve problem all rotations of $\mathbb R^3$ are symmetries.

$T_*=13.4514573048\ldots$ and $k,\psi_1,\psi_2$ are as in the problem statement. The *known pulse* has signs $-,+,-,+,-$ and lengths $\psi_1,\ \psi_1+\psi_2,\ 2\psi_2+\pi,\ \psi_1+\psi_2,\ \psi_1$.

**Theorem 1 (one drive axis, no symmetry assumption).** Let $\Omega_y=0$ and $|\Omega_x|\le1$, $\Omega_x$ measurable. Every second-order robust NOT gate has $T\ge T_*$. Equality holds only for the known pulse and its sign reversal. Equivalently: every admissible curve whose tangent stays on one great circle has $T\ge T_*$.

Mirror symmetry is a result here, not an assumption. This closes the "inside the plane" gap of Zeng and Barnes.

**Theorem 2 (near-planar phase control).** There is $\varepsilon>0$ such that every admissible curve whose tangent stays within angle $\varepsilon$ of some great circle has $T\ge T_*$. Equality holds only for the known pulse, up to a rotation. In particular the known pulse is a strict local minimum of $T$, modulo a constant phase, under arbitrary small two-component perturbations of the drive (small in $L^1$).

The proof gives no value for $\varepsilon$.

**Theorem 3 (global lower bound).** For every phase-controlled pulse, $T>3\pi$. Hence
$$3\pi=9.4247\ldots<T_{\min}\le T_*=13.4514\ldots$$
The earlier bound was $2\pi$.

**What is computer-assisted.** `verify_all.py` (standard library only) does the finite checks.

| Part | Used in | Arithmetic |
| --- | --- | --- |
| A, B | Theorem 1 | outward-rounded intervals on 200-bit integers |
| C, D | Theorem 2 | the same |
| E | Theorem 3 | IEEE double precision; accepted only if the certified sum exceeds $10^{-2}$. Each sum has under 200 terms of size below 200, so the rounding error is below $10^{-7}$, if the C library's sin and cos are accurate to $10^{-12}$ |

---

## 1. Theorem 1

### 1.1 Extremals

Write $v=e^{i\theta}$, $\theta(0)=0$, $\theta'=u\in[-1,1]$. For complex numbers put $a\wedge b=\operatorname{Im}(\bar a b)$ and $a\cdot b=\operatorname{Re}(\bar a b)$. The constraints are $r(T)=0$, $\int r\wedge v=0$, $\theta(T)=n\pi$ with $n$ odd. The set of admissible controls is weak-* compact for bounded $T$, and the constraints are weak-* continuous. It is non-empty (known pulse), so a minimizer exists.

Pontryagin's principle gives constants $p\in\mathbb C$, $a,m_0\in\mathbb R$, not all zero, with
$$M(r)=m_0-p\cdot(ir)-\tfrac a2|r|^2,\qquad \lambda(r)=p+a\,ir,\qquad u=\operatorname{sign}M\ \text{where }M\ne0,\qquad |M|+\lambda\cdot v\equiv H\ge0. \tag{2}$$
(Adjoint equations: the $r$-costate is $p+\tfrac a2 ir$. The $\theta$-costate $M$ satisfies $M'=-\lambda\cdot(iv)$, which integrates to the formula. If $p=a=m_0=0$ then $H=0$ and the multiplier is trivial.)

Note $\lambda=-i\nabla M$. So $\lambda$ is tangent to the level lines of $M$.

*The base point.* At $t=0$ and $t=T$ the point $r=0$ is the same, so $M$ and $\lambda$ are the same, but $v$ changes sign. Since $H$ is constant,
$$\lambda(0)\cdot v(0)=0. \tag{3}$$

*Shape of $\{M=0\}$.* If $u$ has constant sign $\pm1$ a.e., the curve is a unit circle, and closure gives $v(T)=v(0)$, which is false. So $M\circ r$ takes both signs, or vanishes on a set of positive measure. Hence $M$ is not a nonzero constant, and $\{M=0\}$ is not empty or one point. So $\Gamma=\{M=0\}$ is

- a circle with centre $c$ and radius $R>0$, if $a\ne0$: $M=\tfrac a2(R^2-|r-c|^2)$, $\lambda=a\,i(r-c)$; or
- a line parallel to $p$, if $a=0$ ("$R=\infty$").

By (3) the initial velocity $v(0)$ is *radial* (parallel to $r(0)-c$), or perpendicular to the line. (If $r(0)=c$ every direction is radial.) The curve consists of unit-circle arcs that turn one way inside $\Gamma$ and the other way outside, and possibly of pieces that lie in $\Gamma$. After a reflection the first arc of nonzero $M$ turns counterclockwise (ccw).

If a unit circle meets $\Gamma$ at a nonzero angle at one end of an arc, it leaves $\Gamma$ at the same angle at the other end, by reflection in the line through both centres. So all crossings of the curve with $\Gamma$ are transversal with the same angle, or all contacts are tangential.

### 1.2 Tangential contacts are too long

Assume all contacts are tangential. Then $A:=r(0)\notin\Gamma$, because at a base point on $\Gamma$ the radial velocity is transversal. Every arc between two contacts is a full unit circle ("loop", length $2\pi$, area $\pm\pi$). The rest of the contact set is a finite union of intervals on which $r$ runs along $\Gamma$. There $|\theta'|=1/R$ a.e., so such a run needs $R\ge1$.

*A run exists.* Suppose there is none. Then all contacts are at one point $P$. The first arc lies on a unit circle with centre $O_1=A\pm iv(0)$. This centre is not on the axis $cA$ (or, for a line, on the perpendicular through $A$), by (3). The last arc lies on the mirror image of this circle in the axis, with centre $O_2\neq O_1$. If $R>1$, only one unit circle on the side of $A$ is tangent to $\Gamma$ at $P$, so $O_1=O_2$, a contradiction. If $R\le1$, no unit circle other than $\Gamma$ itself lies inside $\Gamma$. So all arcs are outside, $u$ is constant, and this was excluded in 1.1.

So $R\ge1$. For $R=1$ the same argument puts $A$ outside. For $R\ge1$ a tangent unit circle outside $\Gamma$ is externally tangent. Let $\rho_0=|A-c|$, let $P_1$ be the first contact and $P_2$ its mirror image, the last contact. Choose the reflection so that the outside sign is ccw. Then all runs along $\Gamma$ are clockwise (cw), and inside arcs and loops are cw.

**(a) $A$ outside, $v(0)$ pointing away from $c$.** Then $(R+1)^2=\rho_0^2+1$. Let $\sin\eta=1/(R+1)$. The end arcs have length $s=\tfrac{3\pi}2+\eta$ each. The run from $P_1$ to $P_2$ is cw by $2\eta$, plus $j\ge0$ full turns.
Without extra turns and loops, $T\ge2s\ge3\pi$, and the signed area is $s+\rho_0-\eta R^2$. This is positive: $\eta<\tan\eta=1/\rho_0$ and $R^2<\rho_0^2$. So at least one extra turn or loop is needed. Each costs at least $2\pi$. So $T\ge5\pi>T_*$.

**(b) $A$ outside, $v(0)$ pointing to $c$.** The end arcs have length $\tfrac\pi2-\eta$. The run is cw by $2\pi-2\eta$ plus full turns. The area without loops and extra turns is $-S$ with $S=(\pi-\eta)R^2+\rho_0-\tfrac\pi2+\eta$. Since $R\ge1$, $\eta\le\pi/6$ and $\rho_0\ge\sqrt3>\pi/2$,
$$S>\pi R^2-\eta(R^2-1)\ge\tfrac{5\pi}6R^2+\tfrac\pi6\ge\pi .$$
Only outside loops add positive area, $\pi$ each. So at least two are needed, and $T\ge4\pi+(2\pi-2\eta)R\ge4\pi+\tfrac{5\pi}3>T_*$.

**(c) $A$ inside.** Then $R\ge2$ and $(R-1)^2=\rho_0^2+1$. Let $v(0)$ be the direction 1, $A-c=\epsilon\rho_0$ with $\epsilon=\pm1$, and $\varphi_0=\arctan(1/\rho_0)\in(0,\tfrac\pi2]$. For $\epsilon=+1$ the end arcs have length $s=\tfrac\pi2+\varphi_0$ and the run has cw angle $\omega=2\pi-2\varphi_0$. For $\epsilon=-1$, $s=\tfrac{3\pi}2-\varphi_0$ and $\omega=2\varphi_0$. In both cases the total turning is $2s+\omega=3\pi$, so the length is at least $3\pi$. The cw area is $\epsilon\rho_0+s+\tfrac12\omega R^2$. It is positive. This is clear for $\epsilon=1$. For $\epsilon=-1$ use $\varphi_0\ge(1+\rho_0^2)^{-1/2}$ and $R^2\ge1+\rho_0^2$, so $\varphi_0R^2\ge\sqrt{1+\rho_0^2}>\rho_0$. So an extra loop or turn is needed, and $T\ge5\pi>T_*$.

**(d) $\Gamma$ a line.** $A$ has distance 1 from the line and $v(0)$ is perpendicular to it. If $v(0)$ points to the line, the run starts at $P_1$ and moves away from $P_2$; the curve cannot close. If $v(0)$ points away, the end arcs have length $\tfrac{3\pi}2$ and the run has length 2. The area without loops is $\tfrac{3\pi}2+2\neq0$ (two sectors and a $2\times1$ rectangle). So a loop is needed and $T\ge5\pi+2$.

So a minimizer has only transversal crossings. A crossing changes the sign of $M$. Crossing times are isolated, so there are finitely many arcs, and $|u|=1$ a.e.

### 1.3 Transversal crossings: the word is symmetric

*First and last arc have the same sign, and equal length.* If $A\notin\Gamma$, both arcs lie on the side of $A$, so the signs agree. If $A\in\Gamma$, the radial velocity $v(0)$ points to one side; the curve leaves to that side, and at time $T$ it arrives with velocity $-v(0)$, so it arrives from the same side. The signs agree again. Read backwards, the last arc starts at $A$ in direction $v(0)$ and turns the other way. So it is the mirror image of the first arc in the line through $A$ along $v(0)$, and this line is a symmetry axis of $\Gamma$. Both arcs end at the first contact with $\Gamma$. So they have equal length $s$.

*Inner arcs.* All inner arcs on one side of $\Gamma$ are congruent. So the word is
$$P(s)\,N(\alpha)\,P(\beta)\,N(\alpha)\cdots P(\beta)\,N(\alpha)\,P(s),\qquad k\text{ arcs }N(\alpha),\ k-1\text{ arcs }P(\beta), \tag{4}$$
with $P$ = ccw, $N$ = cw and $0<\alpha,\beta<2\pi$. Here $\beta$ is the length of a full ccw arc even if $k=1$. The first arc is part of a full ccw arc, so $0\le s\le\beta$. Also $k\ge1$.

*Outside arcs have length at least $\pi$.* Let the first ccw circle have centre $O$, and let $h=\pm|A-c|$ with $c=A+h\,v(0)$. Then $d^2=|O-c|^2=1+h^2$. Seen from $O$, the direction to $A$ and the direction to $c$ make the angle $|\tau|=\arctan|h|<\tfrac\pi2$. The part of this circle inside $\Gamma$ is the arc of half-angle $\mu$ around the direction to $c$.
- If $A$ is outside, then $\mu\le|\tau|<\tfrac\pi2$, so $\beta=2\pi-2\mu>\pi$.
- If $A$ is inside or on $\Gamma$, then $|h|\le R$. The cw circles have centres at distance $d_2$ from $c$ with $d^2+d_2^2=2(R^2+1)$ (parallelogram law at a crossing). The half-angle $\mu'$ of their inside part has $\cos\mu'=\dfrac{1+d_2^2-R^2}{2d_2}=\dfrac{2+R^2-h^2}{2d_2}>0$. So $\alpha=2\pi-2\mu'>\pi$.
- If $\Gamma$ is a line, arcs on both sides are congruent, so $\alpha=\beta$. A full ccw arc is symmetric about the point where its heading is parallel to $\Gamma$. It contains $A$, where the heading is perpendicular to $\Gamma$. So $\beta/2\ge\pi/2$.

Hence $\max(\alpha,\beta)\ge\pi$. For $T\le T_*<5\pi$ we get $k\le4$ if $\alpha\ge\pi$, and $k-1\le4$ if $\beta\ge\pi$. So $k\le5$.

### 1.4 The finite problem

Let $\theta_0=0,\theta_1=s,\theta_2=s-\alpha,\theta_3=s-\alpha+\beta,\dots$ be the headings at the switches. The final heading is $2s+(k-1)\beta-k\alpha=n\pi$, $n$ odd. So
$$s=\tfrac12\bigl(n\pi+k\alpha-(k-1)\beta\bigr),\qquad T=n\pi+2k\alpha. \tag{5}$$
A ccw arc from heading $\theta$ to $\theta'$ has displacement $-i(e^{i\theta'}-e^{i\theta})$, a cw arc has $+i(\cdot)$. With the symmetry $\theta_{2k+1-j}=n\pi-\theta_j$, closure is one real equation:
$$E_1=\sum_{j=1}^k(-1)^{j+1}\cos\theta_j-\tfrac12=0. \tag{6}$$
Twice the area is $E_3=\sum_{i<j}\Delta_i\wedge\Delta_j+\sum_j\epsilon_j(\ell_j-\sin\ell_j)$, with $\Delta_j$ the arc displacements, $\ell_j$ the lengths, $\epsilon_j$ the signs. $E_1$ and $E_3$ are explicit trigonometric polynomials in $(\alpha,\beta)$, plus a linear term. For example, for $k=2$, $n=1$:
$$E_1=\sin\tfrac{\beta-2\alpha}2-\sin\tfrac\beta2-\tfrac12,\quad E_3=\pi+8\sin\alpha-8\sin(\alpha-\beta)+4\sin(2\alpha-\beta)-4\sin\beta .$$

**$k=1$.** $\cos s=\tfrac12$ and $0<\alpha=2s-n\pi\le2\pi$ leave $(s,\alpha)=(\tfrac\pi3,\tfrac{5\pi}3)$ and $(\tfrac{5\pi}3,\tfrac\pi3)$. Twice the area is $-6.60\ldots$ and $12.88\ldots$. Both fail (verifier, part B).

**$2\le k\le5$.** By (5), $s\ge0$ and $\alpha,\beta\le2\pi$ give $n\ge-2k$, and $T\le T_*$ gives $n\le3$. For each pair $(k,n)$ the verifier covers
$$\{(\alpha,\beta)\in[0,2\pi]^2:\ n\pi+2k\alpha\le13.4515,\ 0\le s\le\beta,\ \max(\alpha,\beta)\ge\pi\}$$
by boxes. On each box it proves $E_1\ne0$ or $E_3\ne0$ from the midpoint value and a Lipschitz constant. The only exception is the box of half-width $0.05$ around the known pulse, for $(k,n)=(2,1)$. There the interval Jacobian of $(E_1,E_3)$ has a determinant without zero for every choice of row points, so the map is injective, and the known pulse is the only zero.

So the minimizer is the known pulse up to reflection. Any admissible planar curve with $T\le T_*$ is a minimizer, hence it is this pulse. $\qquad\blacksquare$

---

## 2. Theorem 2

### 2.1 Data of the known pulse

Use bars for the known pulse, in the plane $\mathbb C\subset\mathbb C\oplus\mathbb R=\mathbb R^3$. Normalize $a=1$. Then $\bar M=\tfrac12(R^2-|\bar r-c|^2)$, $\bar\lambda=i(\bar r-c)$, $c=1.71996\ldots$, $H=|\bar M(0)|=0.98919\ldots$. Put $m=|\bar M|$ and $\bar\epsilon=\operatorname{sign}\bar M$, so $\bar\theta'=\bar\epsilon$. Then $\bar\lambda\cdot\bar v=H-m$ and $\bar M'=-\bar\lambda\cdot(i\bar v)$. On an arc with sign $\epsilon$ and centre $z$,
$$m=H-\epsilon-(z-c)\wedge\bar v,\qquad m''=H-\epsilon-m. \tag{7}$$
$m>0$ inside the arcs. The four switches $t_j$ are simple zeros: $|\bar M'(t_j)|=0.03729\ldots$ at each.

**Two forms.** For a real function $d$ let
$$\mathcal R(d)=-\tfrac12\int_0^{T_*}(H-m)\,d^2\,dt+\tfrac12\int_0^{T_*}\Bigl(\int_0^t i\bar v\,d\Bigr)\cdot(\bar v\,d)\,dt,$$
$$K(\xi)=\int_0^{T_*}\bigl(m\,\xi'^2+(H-2m)\,\xi^2\bigr)dt .$$

**Lemma 1.** Let $d=\sum_jJ_j1_{t>t_j}$ with $\sum J_j=0$ and $\sum J_j\bar r(t_j)=0$. Then $q(J)=\mathcal R(d)-\tfrac14\sum_j|\bar M'(t_j)|J_j^2<0$ unless $J=0$.

*Proof.* The switches form an isosceles trapezoid, so the conditions leave one direction, $J=(1,-w_1/w_2,w_1/w_2,-1)$, with $w_1,w_2$ the signed parallel sides. On each arc all integrals are elementary. Part C gives $q(J)=-0.49738\ldots$ in interval arithmetic. ($-q/H$ is the second derivative coefficient of $T$ along the one-parameter family of asymmetric five-arc pulses. As a test, I followed that family in 40-digit arithmetic. The coefficient agreed to six digits.) $\square$

**Lemma 2.** Let $\xi\in L^2(0,T_*)$ be locally $H^1$ away from the switches, with $\int m\xi'^2<\infty$, $\xi(T_*)=-\xi(0)$ and
$$\int\xi=0,\quad\int\bar r\,\xi=0,\quad\int\bar v\,\xi=0. \tag{8}$$
Then $K(\xi)\ge0.1\,\|\xi\|^2$. No continuity at the switches is needed.

*Proof (part D).* Replace $\xi$ by $-\xi$ on the last arc and join it to the first arc. By $\xi(T_*)=-\xi(0)$ the result is continuous at the base point. This leaves four independent intervals with $m=0$ at their ends. Cut them into cells of length $h$. Write $\xi=\xi_j+\phi_j$ on cell $j$ with mean $\xi_j$.

- *Potential.* $\int(H-2m)\xi^2\ge V_j(h\xi_j^2+\int\phi_j^2)$ with $V_j=H-2\max_jm$.
- *Kinetic part, share $h^2$.* The Poincaré inequality gives $h^2\int m\xi'^2\ge h^2m_j(\pi/h)^2\int\phi_j^2$, $m_j=\min_jm$. The verifier checks $R_j=V_j+h^2m_j(\pi/h)^2-0.1>0$.
- *Kinetic part, share $1-h^2$.* For every continuous, piecewise linear $g$ that is zero at the ends of the interval, $\int\tilde m\xi'^2\ge2\int g\xi'-\int g^2/\tilde m=2\sum_jg_j(\xi_{j+1}-\xi_j)-\int g^2/\tilde m$, with $\tilde m=(1-h^2)m$. In end cells $m\ge\text{slope}\cdot t$, so $\int g^2/\tilde m$ is finite. The supremum over $g$ is a quadratic form $\xi^TD^TW^{-1}D\xi$ with an explicit tridiagonal upper bound $W$.
- *Constraints.* Each condition in (8) reads $(C\xi)_q+\eta_q=0$, where $C$ uses exact cell integrals and $\eta_q$ is the part from $\phi$. All functions in (8) have derivative at most 1, so $|\eta|^2\le\Lambda\sum_jR_j\int\phi_j^2$ with $\Lambda=4\sum_jh^3/(12R_j)$.

So $K(\xi)-0.1\|\xi\|^2\ge\xi^T\bigl(\operatorname{diag}(h(V_j-0.1))+D^TW^{-1}D+\Lambda^{-1}C^TC\bigr)\xi$. This matrix is positive definite if and only if the block matrix
$$\begin{pmatrix}\operatorname{diag}&D^T&C^T\\D&-W&0\\C&0&-\Lambda\end{pmatrix}$$
has as many positive eigenvalues as there are cells. The verifier counts pivot signs in an interval $LDL^T$ elimination. Bounds for $m$ on a cell come from the end values and (7), with $0\le m\le H+1+|z-c|<6$. $\square$

Condition $\int\bar v\,\xi=0$ removes the rotations of the plane: $K$ vanishes on $\xi=\cos\bar\theta,\sin\bar\theta$. The verifier's negative controls show that the bound fails without it.

### 2.2 Local statement

**Proposition 3.** Let $v_n:[0,T_*]\to S^2$ satisfy (1) with $T=T_*$, and $v_n\to\bar v$ uniformly. Then for large $n$, $v_n$ is a rotation of $\bar v$.

*Proof.* Drop the index $n$. Let the unit vector $\nu$ be an eigenvector of $\int vv^T$ for its smallest eigenvalue. The limit matrix has a simple eigenvalue 0 with eigenvector $e_3$. So after a small rotation $\nu=e_3$. Write
$$v=(\rho e^{i\theta},\zeta),\qquad\rho=\sqrt{1-\zeta^2}.$$
Then $\int\zeta\,\rho e^{i\theta}=0$. Rotate in the plane so that $\theta(0)=\bar\theta(0)$. Put $\delta=\theta-\bar\theta$; $\sup|\zeta|$ and $\sup|\delta|$ tend to 0. From $v(T_*)=-v(0)$: $\zeta(T_*)=-\zeta(0)$ and $\delta(T_*)=0$.

*Exact out-of-plane constraints.* Closure gives $\int\zeta=0$. Let $r_\perp$ be the planar part of $r$ and $z=\int\zeta$. The in-plane components of $\int r\times v=0$ give $\int(z\,r_\perp'-r_\perp\zeta)=0$. Integration by parts gives $\int r_\perp\zeta=0$.

*Speed.* $\rho^2\theta'^2+\zeta'^2/\rho^2\le1$. So $\mu:=\rho^{-1}-\bar\epsilon\theta'$ satisfies
$$\tfrac12\zeta'^2\le\mu\le2/\rho,\qquad\delta'=\bar\epsilon(\rho^{-1}-1-\mu). \tag{9}$$

*Identity.* Let $w=\rho e^{i\theta}$. The constraints $\int w=0$ and $\int r_\perp\wedge w=0$ give $p\cdot\int w+\tfrac12\int r_\perp\wedge w=0$. The same holds for $\bar v$. With $\Delta w=w-\bar v$ and $\Delta r=\int\Delta w$, subtraction and one integration by parts (using $\bar r(T_*)=0$) give exactly
$$0=\int\bar\lambda\cdot\Delta w+\tfrac12\int\Delta r\wedge\Delta w .$$
Here $\bar\lambda\cdot\Delta w=(\rho\cos\delta-1)(H-m)-\rho\sin\delta\,\bar M'$. Put $\mathbf e=\|\zeta\|_2^2$ and $\mathbf d=\|\mu\|_1$. By (9), $\sup|\delta|\le\mathbf d+C\mathbf e$. Expand, and use $-\int\delta\bar M'=\int\bar M\delta'=\int m(\rho^{-1}-1-\mu)$. The result is
$$0=-\int m\,\mu\,dt-\tfrac12\int(H-2m)\zeta^2dt+\mathcal R(\delta)+o(\mathbf d^2+\mathbf e). \tag{10}$$
($\mathbf d\to0$: (10) gives $\int m\mu\to0$, and $\mu$ is bounded while $m$ vanishes only at the switches.)

*Blow-up.* Let $N^2=\mathbf d^2+\mathbf e$. If $N=0$, then $\zeta=0$, $\mu=0$, $\theta'=\bar\epsilon$ and $v=\bar v$. Suppose $N>0$ along a subsequence. By (10), $\int m\mu\le CN^2$. For small $\kappa$ let $B_\kappa$ be the set of times within $\kappa$ of a switch.

1. Outside $B_\kappa$, $\int\mu\le C_\kappa N^2$. So $\mu/N$ concentrates at the switches. Let $m_{j\pm}$ be the limit masses of $\mu/N$ on the two sides of $t_j$. By (9), $\delta/N$ is bounded in total variation. A subsequence converges in $L^2$ to a step function $d$ with jumps $J_j$, $|J_j|=|m_{j+}-m_{j-}|$, because $\bar\epsilon$ changes sign at $t_j$.
2. $\delta(0)=\delta(T_*)=0$ gives $\sum J_j=0$. $\int w=0$ gives $\int i\bar v\,\delta=O(\mathbf e+\sup|\delta|^2)=O(N^2)$, so $\int i\bar v\,d=0$, which is $\sum J_j\bar r(t_j)=0$.
3. $\mu\le2+o(1)$ and $m\approx|\bar M'(t_j)||t-t_j|$. The cheapest way to place mass $x$ on one side is at full density next to $t_j$. So $\liminf N^{-2}\int_{B_\kappa}m\mu\ge\tfrac14\sum_j|\bar M'(t_j)|(m_{j+}^2+m_{j-}^2)$, up to a factor that tends to 1 as $\kappa\to0$. Since $m_{j+}^2+m_{j-}^2=J_j^2+2m_{j+}m_{j-}$, this is at least $\tfrac14\sum|\bar M'(t_j)|J_j^2$, with equality only if one side is empty.
4. Outside $B_\kappa$, $\int m\mu\ge\tfrac12\int m\zeta'^2$. So $\zeta/N$ is bounded in $H^1$ there. A subsequence converges to $\xi$ weakly in $L^2$, strongly in $L^2$ outside each $B_\kappa$, and uniformly near $0$ and $T_*$ (there $m\approx H>0$). $\xi$ satisfies (8), $\xi(T_*)=-\xi(0)$ and $\int m\xi'^2<\infty$. Let $b\ge0$ be the part of $\|\zeta\|^2/N^2$ that concentrates at the switches. There $H-2m\approx H$, so it contributes $\tfrac12Hb$.

Divide (10) by $N^2$, let $n\to\infty$, then $\kappa\to0$:
$$0\le\Bigl[\mathcal R(d)-\tfrac14\sum_j|\bar M'(t_j)|(m_{j+}^2+m_{j-}^2)\Bigr]-\tfrac12K(\xi)-\tfrac12Hb .$$
By Lemma 1 the bracket is $\le0$, and it is zero only if all $m_{j\pm}=0$. By Lemma 2, $K(\xi)\ge0.1\|\xi\|^2$. So all limits vanish. But $\bigl(\sum_j(m_{j+}+m_{j-})\bigr)^2+\|\xi\|^2+b=\lim(\mathbf d^2+\mathbf e)/N^2=1$. This is a contradiction. $\square$

### 2.3 End of the proof

*Scaling.* If $r$ is admissible with duration $T$ and $\ell\ge1$, then $\ell\,r(\cdot/\ell)$ is admissible with duration $\ell T$ and $|v'|\le1/\ell$. $\quad(11)$

Suppose Theorem 2 is false. Then there are admissible curves $v_n$ with $2\pi<T_n\le T_*$ (the elementary lower bound), not rotations of the known pulse or its mirror image, whose tangents have distance $\varepsilon_n\to0$ from great circles. Scale them to duration $T_*$ by $\ell_n=T_*/T_n\ge1$ and rotate the great circles into one plane. By Arzelà–Ascoli a subsequence converges uniformly. The limit is admissible, planar, and has duration $T_*$. By Theorem 1 it is the known pulse up to a rotation (a reflection in the plane is the restriction of a rotation of $\mathbb R^3$). By Proposition 3 the scaled curve is a rotation of $\bar v$ for large $n$. So $|v'|=1$ a.e., $\ell_n=1$, and $v_n$ is the known pulse. This is a contradiction.

A drive close to the known drive in $L^1$ gives a tangent $v$ uniformly close to $\bar v$. This gives the last statement of the theorem. $\qquad\blacksquare$

---

## 3. Theorem 3

By (11), if an admissible curve with $T\le3\pi$ exists, then one with $T=3\pi$ exists. We exclude $T=3\pi$.

### 3.1 Split at the farthest point

Let $t_0$ maximize $|r(t)-r(0)|$, and let $y>0$ be the maximum. Then $0<t_0<T$. Put $e=v(t_0)$. Define two *half curves*, both starting at $0$ with tangent $e$:
$$c_+(s)=r(t_0+s)-r(t_0),\ 0\le s\le L_+=T-t_0;\qquad c_-(s)=r(t_0)-r(t_0-s),\ 0\le s\le L_-=t_0 .$$
Since $r(T)=r(0)$, $c_+(L_+)=-c_-(L_-)=:yN$. At the maximum, $e\perp N$. Put $N_+=N$, $N_-=-N$. So each half curve $c$ satisfies $c(L)=yN_\pm$. For a half curve let
$$x=c\cdot e,\quad F=c\cdot N_\pm,\quad f=F'=c'\cdot N_\pm,\quad\psi=\angle(c',e),\quad Z=\int_0^Lx\,dF .$$

**Lemma 4.** $x(L)=0$, $F(L)=y$, and $Z_++Z_-=0$.

*Proof.* The vector area of the closed curve does not depend on the origin; take $r(t_0)$. The part $t>t_0$ gives $\int c_+\times c_+'$. In the part $t<t_0$, reversal of time changes the sign and $c\mapsto-c$ does not. It gives $-\int c_-\times c_-'$. So the two vector areas are equal. Take the component along $e\times N$. For $c_+$ it is $\int(x\,dF-F\,dx)=2Z_+$, because $x(L)=0$. For $c_-$ it is $-2Z_-$, because $N_-=-N$. $\square$

### 3.2 Inequalities for one half curve

Let $L$ be the length of the half curve, and $T$ the total time. Put $G(a)=\int_0^a\cos\min(\pi,t)\,dt$.

**Lemma 5.** With $\psi=\psi(s)$ and $q=L-s$:
1. $\psi\le\min(s,\pi)$, $x'=\cos\psi$, $|f|\le\sin\psi$, and $L\ge\pi$.
2. $\displaystyle x(s)\ge\int_0^s\cos\min(\pi,\psi+t,s-t)\,dt$ and $\displaystyle x(s)\ge-\int_0^{q}\cos\max(0,\psi-t)\,dt$. In the first integral $t$ is the time before $s$.
3. $\displaystyle x(s)\le s-\psi+\sin\psi$ and $\displaystyle x(s)\le-\int_0^{q}\cos\min(\pi,\psi+t)\,dt$.
4. $y\,f(s)\ge G(s)+G(L-s)$ and $y\,f(s)\ge G(T-s)-G(L-s)$.
5. $y\,f(s)\le G(s)-G(s+T-L)$.

*Proof.* (1) $\psi$ is 1-Lipschitz and $\psi(0)=0$. So $x(s)\ge\sin s>0$ on $(0,\pi)$, and $x(L)=0$ needs $L\ge\pi$. (2), (3) Use $x(s)=\int_0^s\cos\psi=-\int_s^L\cos\psi$ and the Lipschitz bounds from both sides. (4), first part: $yf(s)=c'(s)\cdot c(L)=\int_0^Lc'(s)\cdot c'(t)dt$, and $\angle(c'(s),c'(t))\le|s-t|$. (5) For $c_+$, $yN_+=-\int_0^{t_0}v$. So $yf(s)=-\int_0^{L_-}v(t_0+s)\cdot v(t_0-u)\,du$, and the angle is at most $s+u$. (4), second part: here the NOT condition enters. The path from $t_0-u$ back to time $0$, the flip $v(0)=-v(T)$, and the path from $T$ back to $t_0+s$ give $\angle\bigl(-v(t_0-u),v(t_0+s)\bigr)\le(L_--u)+(L_+-s)$. So $-v(t_0+s)\cdot v(t_0-u)\ge\cos\min(\pi,\cdot)$. Integrate over $u$. $c_-$ is the same with time reversed. $\square$

**Lemma 6.** For $0\le s\le L$:
1. $|x(s)|\le y$ and $0\le F(s)\le2y$.
2. $F(s)\ge2\sin^2(s/2)/y$ for $s\le2\pi$.
3. $|F(s)-y|\le L-s$, and $F(s)\le\int_0^s\sin\min(t,\tfrac\pi2)\,dt$.

*Proof.* All points of the curve lie in the ball of radius $y$ around $r(0)$. So $|c(s)-yN_\pm|\le y$, that is $|c(s)|^2\le2yF(s)$ and $x^2+(F-y)^2\le y^2$. This gives (1). For (2), $|c(s)|\ge\int_0^sc'(t)\cdot c'(s/2)\,dt\ge2\sin(s/2)$. (3) is clear from $|c'|=1$, $|f|\le\sin\psi$ and $\psi\le s$. $\square$

**Lemma 7.** $y\ge2\sin(L/2)$ for $L\le2\pi$, and $y\le(\sin\chi+L-\chi)/\sin\chi$ for every $\chi\in[\tfrac\pi2,\pi)$.

*Proof.* The first bound is Lemma 6 (2) at $s=L$. For the second, let $g=\cos\chi\,e+\sin\chi\,N_\pm$. Then $y\sin\chi=c(L)\cdot g\le\int_0^L\cos\max(0,\chi-s)\,ds$. $\square$

### 3.3 The dual bound and the certificate

Let $0=s_0<\dots<s_{n+1}=L$ and let $\kappa_0,\dots,\kappa_n$ be any real numbers. Since $F(0)=0$ and $F(L)=y$,
$$Z=\sum_{i=0}^n\int_{s_i}^{s_{i+1}}(x-\kappa_i)f\,ds+\kappa_ny-\sum_{i=0}^{n-1}(\kappa_{i+1}-\kappa_i)F(s_{i+1}). \tag{12}$$
Lemma 5 bounds the pair $(x,f)$ on each cell: for each small range of $\psi$ it lies in an explicit rectangle, and $(x-\kappa_i)f$ is smallest at a corner. Lemma 6 bounds $F(s_{i+1})$. So (12) gives a lower bound $\underline Z(L,y;\kappa)$. It is uniform for $(L,y)$ in a box: all bounds in Lemma 5 are monotone, concave or convex in each variable, so extreme values occur at the ends of the ranges (the comments and code of `cells` list the cases).

Let $L_1\le L_2$ be the two half lengths, $L_1+L_2=3\pi$. By Lemma 5 (1), $L_1\in[\pi,\tfrac{3\pi}2]$, and $L_2\le2\pi$. By Lemma 7, $y\in[2\sin(L_1/2),\,y_{\max}(L_1)]$. The verifier covers this region by 344 boxes. For each box the embedded certificate gives two vectors $\kappa$, and the verifier evaluates
$$\underline Z(L_1,y;\kappa^{(1)})+\underline Z(L_2,y;\kappa^{(2)})>0.01 .$$
This contradicts $Z_++Z_-=0$. So no admissible curve has $T=3\pi$, and none has $T\le3\pi$. A minimizer exists by compactness, so $T_{\min}>3\pi$. $\qquad\blacksquare$

The verifier generates the cover itself. A wrong certificate can only make the check fail. The vectors $\kappa$ were found by linear programming; this step needs no trust.

---

## 4. What remains open

- Whether a phase-controlled pulse with $3\pi<T<T_*$ exists. By Theorem 2 its tangent must leave the $\varepsilon$-neighbourhood of every great circle.
- An explicit $\varepsilon$ in Theorem 2.
- The bound of Section 3 uses only one component of the vector area. In my floating-point tests, stronger forms of this relaxation stop near $T\approx9.95$. So this method alone does not reach $T_*$. A full proof needs all three area components, or a classification of the nonplanar extremals.

## 5. How to check

```
python3 -I verify_all.py      # about 10 s, exit code 0, last line ALL CHECKS PASSED
```

The verifier also propagates the known pulse and three nonplanar NOT pulses ($T=14.25,\,16.24,\,16.82$) and confirms that Lemmas 4-6 hold along them. It includes 11 negative controls. For example, the planar search finds the known pulse if its box is not excepted, and the certificate of Theorem 3 fails at $T=13.4515$, where a pulse exists.

## Sources

- J. Zeng and E. Barnes, *Phys. Rev. A* **98**, 012301 (2018), arXiv:1802.10241: the known pulse.
- X. Cao, J. Cui, M. H. Yung, R.-B. Wu, *Phys. Rev. A* **110**, 022603 (2024), arXiv:2309.05360: numerics with phase control.
- Pontryagin's maximum principle, the Poincaré inequality, Sylvester's law of inertia and the Arzelà–Ascoli theorem are used as standard results.
