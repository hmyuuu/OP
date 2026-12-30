# Two crossings of the chiral curvature in a dynamically bosonized matrix flow

**PC-12719 · Partial Result**

## 1. Results and scope

The question has two different dynamical parts. Can vacuum fluctuations of a full meson matrix reverse the sign change that creates a condensate? Does the trajectory selected by the asymptotically free gauge theory do this as the conformal window is approached?

Here are results on the first part and a constraint relevant to the second. Throughout, the temperature, quark masses, external sources and chemical potential vanish. Use $s=\log(k_0/k)$ increasing towards the infrared, with a finite matching scale $k_0$. Write $n=N_f$. A prime denotes $d/ds$ unless an argument is indicated.

**Analytic result.** In the origin projection below, at a stationary contact $w=w'=0$ of the dimensionless curvature with zero, the quartic flow gives a strictly positive lower bound on the acceleration after subtracting the changes in the Yukawa coupling and threshold weights. In particular there is no fixed point with $w=0$, nonzero Yukawa coupling and stable, vector-aligned quartics for $n\ge9$ under the conditions of Section 4. We give the explicit combination of sextic couplings necessary to evade the obstruction. This test also applies with resummed anomalous dimensions under stated hypotheses. A fixed point can perfectly well have $w>0$ with dimensionful curvature going to zero.

**Computer-assisted result.** For the coupled projection (1)–(5) below, take the matching data

$$
(a,x,w)(0)=(1/40,1/10,3/50),\qquad A(0)=B(0)=0,\qquad
0<c(0)\le10^{-5}.
$$

Use any constant stabilizer coefficient $1/2\le d\le2$. The following two **separate** closed flavor intervals admit exactly one open interval of scales with a nonzero minimizing radius. The table gives strict enclosures in $s$.

| $n$ | onset $s_\chi$ | restoration $s_m$ |
|---|---|---|
| $[8.9999,9.0001]$ | $(8/64,9/64)$ | $(38/64,39/64)$ |
| $[9.9995,10.0005]$ | $(11/64,12/64)$ | $(18/64,19/64)$ |

These statements hold for independent changes of up to $10^{-7}$ in each of $a(0),x(0),w(0)$. They concern the global minimum of the specified potential. In particular at the integers 9 and 10 there are precisely $n^2-1$ massless mesons in the interior of the window. In momentum units $k_m=k_0 e^{-s_m}<k_\chi=k_0 e^{-s_\chi}$. The minimum stays at zero after $s_m$, including the limit $k\downarrow0$.

At each restoration crossing $w'>0.03$. Keeping just $\sigma,\pi$ in the boson trace there would give $w'<-0.28$. Even keeping all $2n^2$ modes with a radial potential of identical singlet shape would give $w'<-0.20$. These are comparisons of the vector field at the same state. They isolate the specific effect of the independent second invariant. They do not compare three separately integrated trajectories.

There are two further conclusions.

* Raising only the central $w(0)$ to $9/100$ keeps the minimum at zero at **all** scales in the first flavor interval, with the same tolerances.
* For the original central data there is a unique fold of the two crossings in $10.1700\le n\le10.1704$. Below this fold within that interval there is one window, above it none. At the fold the window closes at a finite scale. The square-root law for its width is derived in Section 6. No interpolation between any of the three verified flavor intervals is used.

**Unresolved.** The matching data were selected to test the mechanism. The initial Yukawa coupling is large and the initial meson curvature is already small. Neither the matching data nor the error of this projection for the gauge theory are established here. The fold is a local threshold of this family and has no demonstrated identification with $N_f^{\rm crit}$. These results do not place even one integer inside the proposed physical precondensation interval.

## 2. Definition of the approximation and its sources

The vacuum study [2412.12254, Secs. III D, V D and App. C](https://arxiv.org/pdf/2412.12254) discussed the missing modes. The result of [2602.11265, Sec. III B](https://arxiv.org/pdf/2602.11265) involves thermal thresholds. Of particular relevance, [2608.23674v3, Secs. 2–3 and App. B](https://arxiv.org/html/2608.23674v3) already treats the full matrix and two invariants in a dynamical bosonization calculation focused on the symmetric regime. It discusses sensitivity to the order of expansion. See also [1210.6490](https://arxiv.org/abs/1210.6490) and [1409.3695](https://arxiv.org/abs/1409.3695) for invariant matrix flows. The contributions claimed here are the contact bound, the validated double crossings with the determinant, the accompanying comparisons and the local fold with control of the infinite tail.

Let $C=1/(32\pi^2)$, $\Phi=\sqrt{Z_\phi}\Sigma/(k\sqrt C)$, $u=U_k/(Ck^4)$, $a=Cg^2$, $x=Ch^2$ with renormalized gauge and Yukawa couplings. The generators have $\mathrm{tr}\, T^A T^B=\delta^{AB}/2$ and $T^0=I/\sqrt{2n}$. Real coordinates have norm squared $2\,\mathrm{tr}\,\delta\Phi^\dagger\delta\Phi$. Define

$$
 X=\Phi^\dagger\Phi,\quad r=\mathrm{tr}\,X,\quad T=\mathrm{tr}\,X^2,\quad
 D=\det\Phi+\overline{\det\Phi},\quad L=A+B/n .
$$

Our potential up to a field-independent constant is

$$
 u=w r+A r^2+B T-cD+d(r/n)^{n-2}.
 \tag{1}
$$

The quartic part is $L r^2+B(T-r^2/n)$. Thus this uses exactly the three types of invariants in the question. The last term stabilizes the large-field potential in the presence of the determinant. Its coefficient is held fixed by the closure. We keep the neutral terms of degree two and four and the lowest charged term (degree $n$) in the beta functions. We discard other projected terms, including sextics. The truncation is imposed at the origin even when the minimum moves away. All modes use a common wave function, and the Yukawa coupling is field independent. These are substantial restrictions.

**Flow input.** The physical loop input is assumed, not derived from a construction of QCD. We use the optimized four-dimensional constant-field trace of Eq. (32) of [2608.23674v3](https://arxiv.org/html/2608.23674v3), also compare Eq. (C19) of [2412.12254](https://arxiv.org/pdf/2412.12254). At fixed dimensionless fields its infrared-time form in our conventions is

$$
 \partial_s u=4u-(1+y/2)\mathcal E u
 -b\,\mathrm{Tr}_{2n^2}(I+u'')^{-1}
 +12 f\,\mathrm{tr}_n(I+xX)^{-1}.
 \tag{2}
$$

Here $\mathcal E$ is the real field Euler operator and $u''$ the canonical real Hessian. We set $y=\partial_s\log Z_\phi$, $e=\partial_s\log Z_\psi$, $b=1-y/6$, $f=1-e/5$. The scaling sign follows directly by differentiating $\Sigma=k\sqrt{C/Z_\phi}\Phi$ at fixed $\Phi$. Thus the coefficient of $r\partial_r$ from scaling in infrared time is $-(2+y)$, as in reversing the scaling in (C20) of 2412.12254. This specifies our convention independently of the sign printed in Eq. (31) of 2608.23674v3. The color and Dirac multiplicity is $4N_c=12$. The gauge and ghost terms are taken field independent, and the composite-field shift proportional to a fermion bilinear vanishes on pure meson backgrounds.

For reproducibility the other flow inputs are as follows, with $z=(1+w)^{-1}$.

$$
\begin{aligned}
 y&=12x,\qquad e=2nxz^2,\\
 a'&=4a^2[\beta_0+2a\beta_1+4a^2\beta_2],\\
 x'&=x(32a-y-2e)+\tfrac{57}{4}a^2w,\\
 \beta_0&=11-2n/3,\qquad \beta_1=102-38n/3,\\
 \beta_2&=2857/2-5033n/18+325n^2/54 .
\end{aligned}\tag{3}
$$

* The gauge input is the massless three-loop $\overline{\mathrm{MS}}$ SU(3) polynomial, using Eq. (11) of [hep-ph/9701390](https://arxiv.org/pdf/hep-ph/9701390) with $g^2/(16\pi^2)=2a$ and reversing $\log k^2$. We use it as a model at all scales. It includes flavor screening but no field-dependent decoupling or confinement feedback.
* In Eqs. (19) and (25) of 2608.23674v3 we drop anomalous-dimension insertions on the right to get $e,y$. We retain their weights in (2). In Eqs. (10)–(11), (28a), (29) and (30) we set the other four-fermion couplings to zero and drop anomalous-dimension insertions in the vertex and box. Specifically in $t=\log k$ the gauge vertex contributes $-8g^2 h/(16\pi^2)$. The scalar-channel box is $F=-9(3N_c^2-8)g^4/(16N_c\,16\pi^2)$. Choosing the bosonization rate $-F/h$ to cancel the pointlike coupling adds $wF/h$ to $\partial_t h$. Multiplying both contributions by $-2Ch$ gives $32ax+(57/4)a^2w$. The wave-function part gives $-(y+2e)x$. This implements scale-dependent bosonization in a single channel. It also explains why the box contribution vanishes right at a crossing even though it affects the trajectory.

Thus (3) is a hybrid leading-vertex model. In particular we do not use all the feedback terms of either cited gauge-fermion calculation. There is no assumption that a three-loop gauge zero at strong coupling is accurate.

For integer $n\ge8$ all field manipulations below use actual matrices. For real $n$ we continue the resulting coefficients algebraically and define the minimum by the aligned radial formula in Section 5. This is an explicit continuation prescription. No noninteger-dimensional matrix or uniqueness of analytic continuation is assumed.


## 3. Projecting the trace

Let $Q$ be the real Hessian of $A r^2+B T$. Use a singular-value decomposition to evaluate its traces on $\Phi=\mathrm{diag}(t_i)$ with $t_i\ge0$. Only the neutral quartic is under consideration here, so the full unitary rotations are available. Put

$$
\begin{aligned}
 M&=n^2+1,\qquad S=4M A+8n B=4M L+4(n^2-1)B/n,\\
 H&=(n^2+4)A^2+4nAB+3B^2,\qquad K=6AB+2nB^2 .
\end{aligned}
$$

In diagonal real directions the block is $\mathrm{diag}(2Ar+6B t_i^2)+4A t t^T$, and in diagonal imaginary directions it is $\mathrm{diag}(2Ar+2B t_i^2)$. Each pair $i<j$ gives eigenvalues $2Ar+2B(t_i^2+t_j^2\pm t_i t_j)$ twice each. To see the blocks, vary by $\epsilon Y$. The quadratic coefficient in $T$ is $\mathrm{tr}(\Phi^\dagger Y+Y^\dagger\Phi)^2+2\,\mathrm{tr}(XY^\dagger Y)$. Use $Y_{ij}=(p_{ij}+i q_{ij})/\sqrt2$ and the sums and differences of the two off-diagonal real or imaginary coordinates. For $r^2$ the Hessian is $2r I$ plus twice the real field outer product. Adding the diagonal entries and the squares of all entries, using $\sum_{i\ne j} t_i^2t_j^2=r^2-T$, gives

$$
 \mathrm{Tr}\,Q=Sr,\qquad \mathrm{Tr}\,Q^2=8(Hr^2+K T).
$$

In the inverse in (2) use $zI-z^2Q+z^3 Q^2$ to quartic order. The quark trace is $n-xr+x^2 T+\cdots$. For $n\ge8$ the determinant Hessian has degree at least six. The stabilizer Hessian has degree $2n-6>n$. This yields

$$
\begin{aligned}
 w'&=(2-y)w+b z^2 S-12 f x,\\
 A'&=-2y A-8 b z^3 H,\\
 B'&=-2y B+12 f x^2-8 b z^3 K .
\end{aligned}\tag{4}
$$

In particular, $B$ is sourced even at $A=B=0$. At a singlet background the coefficients of $r$ in the quartic Hessian eigenvalues are $6L$ for $\sigma$, $2L$ for each of the $n^2$ pseudoscalars, and $2L+4B/n$ for each adjoint scalar. This gives the two restricted traces $2(n^2+2)L$ and $4M L$ used in Section 1. At a crossing $z=1$ and the fermionic term stays fixed in these comparisons.

For the determinant projection use complex entries $Z_{i\alpha}=\Phi_{i\alpha}$. Write $D_+=\det\Phi$. The real Laplacian is $2\sum\partial_Z\partial_{\bar Z}$, so $D_+$ is harmonic. The trace of the product of its real Hessian with $Q$ is the contraction of its holomorphic second derivatives with

$$
 \partial_{\bar Z_{i\alpha}}\partial_{\bar Z_{j\beta}}(Ar^2+BT)
 =2A Z_{i\alpha}Z_{j\beta}+2B Z_{i\beta}Z_{j\alpha}.
$$

This follows by replacing each real derivative by the sum or imaginary difference of the two complex derivatives divided by $\sqrt2$. The first contraction without $2A$ is $n(n-1)D_+$ by homogeneity. The second without $2B$ is its negative by the column antisymmetry of determinant minors. Adding the conjugate gives $\mathrm{Tr}(Q D'')=2(A-B)n(n-1)D$. The two orderings in the resolvent square give the only charged contribution of degree $n$, since two determinant Hessians already have degree $2n-4>n$. Including scaling and the sign in $-cD$,

$$
 c'=\gamma c,\qquad
 \gamma=4-n-ny/2+4b z^3 n(n-1)(B-A).
 \tag{5}
$$

No nonperturbative source of the anomaly has been calculated. We supply a positive seed. The equations are triangular in $c$. This fact concerns the projection, and does not exclude feedback via discarded couplings or via evaluation at the moving minimum.

## 4. A bound at a double zero, including the effect of sextics

For this section allow differentiable threshold weights $b=1-y/6$, $f=1-e/5$ independently of (3). Consider $n\ge9$, $B,L\ge0$, $x,b,f>0$. Write

$$
 P=4M H+8nK
   =\frac{n^2+4}{4M}S^2+\frac{12(n^2-1)^2}{M}B^2
   \ \le\ \frac{7n^2+16}{16M}S^2 .
 \tag{6}
$$

The identity follows by substitution and the bound by $4(n^2-1)B\le n S$. Both extremes at fixed $S$ are attained, at $B=0$ and $L=0$ respectively.

Allow also a neutral sextic $u_6=\lambda r^3+\mu rT+\nu\,\mathrm{tr}\,X^3$. Define

$$
 T_6=4M[6(n^2+2)\lambda+8n\mu+6\nu]
       +8n[2(n^2+4)\mu+12n\nu].
$$

In fact $\Delta r^3=6(n^2+2)r^2$, and $\Delta(rT)=8n r^2+2(n^2+4)T$ by the product rule and Euler homogeneity. Differentiating the trace of a power first with respect to $\bar Z$ gives $p\Phi X^{p-1}$ entrywise. Differentiating with respect to $Z$ and summing yields $\Delta\,\mathrm{tr}\,X^p=2p\sum_{i=0}^{p-1}\mathrm{tr}\,X^i\,\mathrm{tr}\,X^{p-1-i}$. Hence $\Delta\,\mathrm{tr}\,X^3=6r^2+12n T$. Only the linear resolvent term in $u_6''$ enters at quartic order. Its addition to $S'$ is $b z^2 T_6$. For the $U(\rho,\tau,\xi)$ restriction, take $\nu=0$. Higher neutral potential orders cannot change the calculation directly.

At $w=w'=0$, $bS=12fx$ and $z'=0$. Differentiating (4) and applying (6) gives

$$
\begin{aligned}
 w''-b'S+12(fx)' - b^2 T_6
 &=96n b f x^2-24y f x-8 b^2 P\\
 &\ge f x^2\left[96n b-24y/x-72(7+9/M)f\right].
\end{aligned}\tag{7}
$$

The bracket exceeds **64** in each of the following cases.

1. With (3) at $w=0$ it equals
$$
 96n-792-648/M + n x\left[-192+\tfrac{144}{5}(7+9/M)\right].
$$
The constant term is increasing for $n\ge9$ and at 9 equals $72-648/82>64$. The coefficient of $x$ is positive.
2. Take $y=12x(1-e/4)$, $0\le y\le2$, $e\ge ny/10$. Relative to $96n-792-648/M$, the correction is
$$
 -16ny+\left[72+\tfrac{72}{5}(7+9/M)\right]e\ge0.
$$
For instance the last condition follows at $w=0$ from the resummed Eqs. (19), (25) of [2608.23674v3](https://arxiv.org/html/2608.23674v3) if $e\ge0$, the gauge contribution to $e$ is nonnegative and $0\le y\le2$. Indeed $e\ge2nx(1-y/5)\ge(6/5)nx\ge ny/10$.

Consequently, if $x,b,f$ are stationary there and $T_6=0$, then $w''>64f x^2$. This excludes a fixed point satisfying these hypotheses at $w=0$, independently of the gauge beta function. With sextics a necessary condition for such a fixed point is $T_6<-64 f x^2/b^2$. This condition presumes the same field-independent Yukawa and kinetic projection and absence of other additions to (4). An interacting fixed point with nonzero dimensionless curvature, a jump of the minimum, or an unstable fixed point from which the flow escapes all require separate analysis.


## 5. From curvature to the global order parameter

For the certified runs Sections 6–7 verify the following inequalities over whole time intervals. The first step has length $1/64$ for the integer neighborhoods and $1/200$ for the fold.

* Everywhere $a>0$, $0<x<1/6$, $f>0$, $w>-1/20$, $A>-1/500$ and $\gamma<0$.
* On the first step $B',L'>0$ and $w>0.02$. After the first step $B>0$ and $L>0.00002$.

Thus $0<c(s)\le10^{-5}$ for every finite $s$ by (5). For fixed $r$, $T\ge r^2/n$ by Cauchy–Schwarz and $D\le2(r/n)^{n/2}$ by arithmetic-geometric mean applied to the squared singular values. The bounds can be saturated simultaneously. For $r>0$ and $c>0$ saturation of the determinant bound requires all singular values equal and the determinant positive. The minimizing orbit at fixed $r$ is $\sqrt{r/n}\,SU(n)$. The global radial problem is therefore

$$
 G(r)=w r+L r^2-2c t^{n/2}+d t^{n-2},\qquad t=r/n,\qquad r\ge0 .
 \tag{8}
$$

The following estimates use only $8\le n\le11$ and apply also to the continued problem. On the first step $G_r=w+2Lr-c t^{n/2-1}+d(n-2)t^{n-3}/n>0$ for $t\le1$. For $t\ge1$ the stabilizer derivative dominates the negative term since $(n-2)/n\ge3/4$ and $n-3\ge n/2-1$. On later steps

$$
 G_{rr}=2L-\frac{c(n-2)}{2n}t^{n/2-2}
              +\frac{d(n-2)(n-3)}{n^2} t^{n-4} >0 .
$$

For $t\le1$ use $2L>4\cdot10^{-5}$, and for $t\ge1$ compare the last two terms directly. Since $G_r(0)=w$ and $G$ is coercive, the minimum is unique in $r$ and positive exactly for $w<0$. This excludes an earlier first-order jump or a hidden deeper minimum in (1). A positive singlet representative has $\sigma_{\min}= k\sqrt{2Cr_{\min}/Z_\phi}$. For $w\ge0$ it is zero. We use the running minimum at positive $k$ and then take the limit.

At a broken minimum let $t=r_{\min}/n>0$. In canonical units the Hessian eigenvalues there are

| mode | multiplicity | squared curvature mass in units of $k^2$ |
|---|---|---|
| $\pi$ | $n^2-1$ | $0$ |
| $\sigma$ | $1$ | $2r_{\min}G_{rr}$ |
| $\eta$ | $1$ | $n c\,t^{n/2-1}$ |
| adjoint scalar | $n^2-1$ | $4Bt+2c\,t^{n/2-1}$ |

Indeed rewrite the potential as $G(r)+B(T-r^2/n)+c(2t^{n/2}-D)$. The orbit tangents are exact zero modes. For a traceless Hermitian generator $J$ normalized by $\mathrm{tr}\,J^2=1/2$, insert $\sqrt t I+\epsilon J$. The second invariant contributes $2t\epsilon^2$ before multiplication by $B$, and $\det(\sqrt t I+\epsilon J)=t^{n/2}(1-\epsilon^2/(4t))+O(\epsilon^3)$. Since $r$ grows by $\epsilon^2/2$, the determinant penalty contributes $c t^{n/2-1}\epsilon^2$. For the singlet phase variation $\sqrt t e^{i\theta}I$ the determinant penalty is $2c t^{n/2}(1-\cos n\theta)$ and the squared tangent length per $\theta^2$ is $2nt$. The singlet radial curvature follows by the chain rule. Vector symmetry and complex conjugation separate the four blocks. This proves the claimed strict gaps of the three non-Goldstone sectors. There is no claim of a uniform gap as a crossing is approached.

**Regularity away from the origin.** Even at general matrices the inverse in (2) is regular for these integer trajectories. The $B T$ Hessian is positive semidefinite by the blocks in Section 3. The $A r^2$ Hessian is bounded below by $-6r/500$ and the stabilizer Hessian by $3t^{n-3}/8$. For a real unit direction $Y$ after singular-value decomposition, the second determinant derivative is a sum over $i\ne j$ of
$(Y_{ii}Y_{jj}-Y_{ij}Y_{ji})\prod_{\ell\ne i,j}t_\ell$
up to a common phase. Each product is bounded by $(r/(n-2))^{(n-2)/2}$. The sum of absolute values of the two types of quadratic factors is at most $(n-1)\mathrm{tr}\,Y^\dagger Y=(n-1)/2$, by $2|uv|\le |u|^2+|v|^2$. Including the conjugate gives
$\|D''\|\le40t^{(n-2)/2}$ since $(n-1)(n/(n-2))^{(n-2)/2}\le10(4/3)^{9/2}<40$. Thus $I+u''$ is bounded below by the scalar

$$
 0.95-0.132t+0.375t^{n-3}-0.0004 t^{(n-2)/2}.
$$

It is positive on $[0,2]$ by bounding the negative terms at 2, and beyond 2 because the positive power dominates both negative terms already at 2 and has the highest exponent. The fermion denominator is positive automatically. This checks consistency of the trace, without any claim that a high-field polynomial is accurate for QCD.

## 6. Crossing certification and the flavor fold

Let $v=(a,x,w,A,B)$ and $F(n,v)$ denote the right side of (3)–(4). We use local existence, uniqueness, continuation on compact subsets of the smooth domain, and differentiable dependence for smooth finite-dimensional ODEs (Picard–Lindelöf and its usual continuation and parameter theorems). Here $F$ is rational with $w>-1$. All bounds on $w$ apply to the trajectory, including the part where the origin is unstable.

For each of the two integer neighborhoods the first 64 validated steps cover $[0,1]$. On all cells except the two tabulated ones the range of $w$ has strict sign, negative between the cells and positive outside. On the first special cell the endpoint signs are $+,-$ and $F_w(n,a,x,0,A,B)<-0.04$ throughout the enclosure of the other coordinates. On the second they are $-,+$ and $F_w(n,a,x,0,A,B)>0.03$. Here $F_w$ denotes the curvature component, not a derivative. In testing a zero we substitute $w=0$ in the vector field, including the thresholds. Strict and identical orientation of every possible zero on each such cell, together with opposite endpoint signs, proves existence and uniqueness on that cell. The restricted-trace bounds of Section 1 are checked on the entire second cell with the same substitution. For the heavier matching case all 64 cells have positive $w$.

For the fold take $I_n=[10.1700,10.1704]$ and $J=[43/200,47/200]$. The first 50 steps now cover $[0,1/4]$. Outside the interior of $J$ the curvature is positive. On $J$ the verifier proves

$$
 w_{ss}=(F_v F)_w>1,\qquad
 w_n>0.003,\qquad
 w_s(43/200)<0<w_s(47/200).
$$

Here subscripts on $w$ are partial derivatives. The unique interior minimum in $s$ varies smoothly with $n$ by the implicit function theorem. Its value has derivative $w_n$ by stationarity. At $n=10.1700$, $w(45/200)<-10^{-6}$. At $n=10.1704$, $w-w_s^2/2>10^{-6}$ at the same time. This last expression bounds the minimum from below by integrating $w_{ss}\ge1$ and minimizing the resulting quadratic minorant. Hence the minimum passes through zero at a unique $n_*$ in the open flavor interval. Strict convexity then gives the stated classification. Taylor expansion at the contact $(s_*,n_*)$ gives

$$
 \log\frac{k_\chi}{k_m}=s_m-s_\chi
 =2\sqrt{\frac{2w_n(s_*,n_*)}{w_{ss}(s_*,n_*)}}\sqrt{n_*-n}
   +O(n_*-n).
$$

For example set $n=n_*-\epsilon^2$ and $s=s_*+\epsilon u$. Divide the Taylor expansion by $\epsilon^2$ and use the implicit function theorem at each of the two simple limiting roots in $u$. Both scales approach $k_0 e^{-s_*}>0$. This is one way in which a finite-scale window may disappear without providing a conformal-boundary measurement.

For each run the remaining finite integration reaches $s=12$ with $w>0$ on every cell. The proof for the unbounded time interval follows next.


## 7. Independently reproducible interval proof

The companion script is part of the proof. It computes enclosures from the equations and rational data alone. No sampled trajectory, external numerical library, network, or floating-point arithmetic is required. Standard input consists of the mathematical assumptions above, elementary linear algebra, Taylor's theorem with remainder, the fundamental theorem of calculus, and the ODE and implicit function theorems stated earlier. This section explains the finite checks so that a different implementation can reproduce them.

### 7.1 Finite steps

Each interval endpoint is an integer multiple of $1/U$, $U=2^{110}$. Multiplication rounds the smallest endpoint product down and the largest up. Positive inversion reverses the endpoints with the same directed rounding. Decimal constants are first read as rationals. The only nonrational quantities needed for the certificates are square roots, bounded with integer square root and an extra unit of $1/U$. Sign tests are strict.

Write $h_s=1/m$ for a step and use normalized time $0\le t\le1$. With initial box $V$ and fixed flavor interval $N$, the routine **tube** obtains $Y$ with

$$
 V+[0,1]h_s F(N,Y)\subset\mathrm{int}\,Y.
$$

All inverse evaluations require positive denominators. By integrating to a hypothetical first exit this gives containment and existence for the entire step. Failure to find the inclusion is fatal to the certificate.

The Taylor coefficients about a point satisfy $v_0=v$, $v_{j+1}=[t^j]F(n,\sum_i v_i t^i)/((j+1)m)$. The code uses coefficient convolution and the inverse recurrence $p_0=1/z_0$, $p_j=-p_0\sum_{i=1}^j z_i p_{j-i}$ for the series $1/z$. For order $p$ it takes coefficients through $p-1$ on $V$ and coefficient $p$ on $Y$. Autonomy means that the last coefficient encloses the scaled Taylor remainder coefficient at any intermediate point, component by component. Horner evaluation on $[0,1]$ encloses the entire path. The $(m,p)$ choices are $(64,10)$ for the first unit of time around the integers, $(200,7)$ for the first quarter unit around the fold and $(32,11)$ subsequently.

For endpoint accuracy the routine **Orbit** keeps signed error columns, i.e. the joint state $(v,n)$ is enclosed by $\mu+E[-1,1]^l$. Start with a midpoint rounded down and diagonal radii rounded up. Use the row sums of absolute values for box radii. For the first five coordinates write the endpoint as

$$
 \mu_v+h_s F(\mu_n,\mu_v)+R\delta+
 \sum_{j=2}^{p-1} v_j(V,N)+v_p(Y,N),
 \quad \delta=(v,n)-\mu .
$$

This is an inclusion. By the mean value formula $R$ belongs to $[I_5\ \ 0]+h_s[F_v\ \ F_n]$ evaluated on the starting box. The analytic derivatives are given by **jac** and **flavor_column**. For the dyadic midpoint $R_0$, retain $R_0 E$ with each entry rounded down. Each row incurs at most $l/U$ absolute error. Bound $(R-R_0)\delta$ by the matrix of interval radii times the vector of input radii, rounding up. Add both bounds and the radius of the remaining interval sum about its new midpoint as one fresh column per output coordinate. The flavor row is transported exactly, with zero entries in new columns. This proves the endpoint enclosure inductively and keeps the dependence on a single common flavor parameter over time.

For the fold, **dsens** integrates $v_n'=F_v v_n+F_n$, $v_n(0)=0$. It uses the validated path box for the coefficients, the same strict tube inclusion for $v_n$ and the integrated interval right side for its endpoint. These enclosures suffice on the short time range in Section 6.

### 7.2 Infinite tail

For each flavor box let $v_c$ be the corresponding rational center in **anchors**. It need not be a fixed point. Put $u_*=D_s(v-v_c)$ with $D_s=\mathrm{diag}(1000,100,j,5000,100)$, $j=3$ around nine and $1$ elsewhere. Take $R=1/20$ around nine and the fold, $R=1/10$ around ten. For a positive definite matrix $P_*$ let $V_*=u_*^T P_*u_*$. We use the ellipsoid $V_*\le R^2$.

To specify $P_*$ reproducibly, form the scaled Jacobian enclosure $D_s F_v(N,v_c)D_s^{-1}$, round each lower dyadic midpoint down to a multiple of $10^{-5}$ to get $J_0$, and solve $P_*J_0+J_0^TP_*=-I$ over the rationals with symmetric unknowns. This just proposes a metric. The actual checks in **trap** are

1. $P_*\succ0$ and the entire time-12 endpoint box lies inside $V_*<R^2$.
2. On the box $|(u_*)_i|\le R\sqrt{(P_*^{-1})_{ii}}$, which contains the ellipsoid by Cauchy–Schwarz, set $J=D_s F_v D_s^{-1}$. For $\alpha=1/4$ the interval test gives $-P_*J-J^TP_*-\alpha P_*\succ0$. Positive definiteness is proved by strictly positive pivots in interval symmetric elimination, i.e. successive Schur complements.
3. With $r_c=D_s F(n,v_c)$, one has $4r_c^T P_*r_c<\alpha^2 R^2$ throughout the parameter interval.
4. On the same enclosing box $w>1$ and all the post-initial structural tests of Section 5 hold.

Integrate the Jacobian along the segment from $v_c$ to the current point. On the boundary,

$$
 V_*'\le-\alpha R^2+2R\sqrt{r_c^T P_*r_c}<0 .
$$

Thus there is no first exit. Compact containment gives continuation to all finite $s$ and $w>1$ in the tail. In particular there is no hidden later window. The same Jacobian inequality on segments between two points gives contraction in the metric for fixed flavor. This argument only needs the projected state. Equation (5) extends by scalar integration, and the wave functions stay positive at all finite times if positive initially.

### 7.3 Checks and limitations

The verifier tests the block traces on several exact backgrounds, checks determinant contractions, compares first derivatives with series differentiation, and checks the polynomial sign in Section 4 case 1 by exact interpolation in $n-9$. The finite algebra tests supplement the general derivations. Eight mutations must each fail at their specified test, including altered multiplicities and quartic coefficients, removal of the box source, a different mass presented as a broken example, a negative quartic, a displaced tail state and an excessive contraction rate. An unexpected failure or a surviving mutation makes the run fail.

The certificate covers interval errors and the infinite-time argument for the stated ODEs. It supplies no estimate of errors from dropping other interactions, using a common wave function, omitting an anomaly source, freezing the stabilizer, mixing a perturbative gauge input with a functional matter flow, or choosing data at $k_0$. In particular, a meson mass that can be varied independently at matching need not be a free input in the gauge theory. The missing step is to control the image of the gauge-theory ultraviolet trajectory in this or a systematically improved projection, including its dependence on $n$ and the behavior of $k_\chi$. Without that step neither the requested physical interval nor persistence up to the physical conformal boundary follows.

