# Pointwise dynamical ionization bounds for a Hartree atom

**PC-618 (PC-000618) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Consider the three-dimensional flow

$$
 i u_t=(-\Delta-Z/r+V)u,\qquad
 r=|x|,\quad \rho=|u|^2,\quad V=|\cdot|^{-1}*\rho,\qquad Z>0.
$$

Write $N=\int\rho,\ T=\int|\nabla u|^2,\ P=\int\rho/r,\ D=\int V\rho$,
$W=ZP-D/2,\ E=T-W$. Write $N(b,t),T(b,t)$ for the integrals restricted to $\{|x|\le b\}$. The stationary set consists of $H^1$ solutions of the corresponding eigenvalue equation with real eigenvalue $\lambda\le0$, including zero. Its suprema of $N,T$ are $M_Z,K_Z$.

**Theorem.** For every $u_0\in H^1(\mathbb R^3)$ and fixed $0<b<\infty$ one has

$$
 \limsup_{t\to\infty} N(b,t)\le 2Z.  \tag{1}
$$

Also, uniformly over translations of the averaging interval,

$$
 \limsup_{H\to\infty}\sup_{s\ge0}\frac1H\int_s^{s+H}
 N(b,t)^2\,dt\le (2Z)^2,\quad
 \limsup_{H\to\infty}\sup_{s\ge0}\frac1H\int_s^{s+H}
 T(b,t)\,dt\le K_Z=-\min_{H^1}E.  \tag{2}
$$

The last constant is optimal uniformly in $b,u_0$. Here $E$ is minimized over all masses.

If either $u_0$ is radial **or** $r u_0\in L^2$, then

$$
 \limsup_{t\to\infty} T(b,t)\le \min(4K_Z,Z^2N).  \tag{3}
$$

Consequently **both requested bounds hold** under either of these hypotheses when $N\le 16Z/135$, with no restriction on initial kinetic energy. In fact $N\le K_Z/Z^2$ suffices. For radial data the positive orbit is relatively compact in $H^1_{\rm loc}$. Both requested bounds also hold for arbitrary radial mass if

$$
 N(b,t+h)-N(b,t)\longrightarrow 0
 \quad\text{for each fixed } b>0,\ h>0.  \tag{4}
$$

In particular convergence of each ball mass suffices. Condition (4) is an extra hypothesis.

The comparison is with [Dynamical ionization bounds for atoms](https://msp.org/apde/2013/6-5/apde-v6-n5-p07-p.pdf), Conjecture 3 and Theorem 4, denoted [DI] below. Theorem 4 there gives first-moment time averages with mass constants $4Z,2Z$ and kinetic constants $Z^3,Z^3/2$ in the general and radial cases respectively. Our pointwise mass proof uses *both* a current estimate on entire limiting trajectories and a moving exterior moment followed by a rescaled cubic virial inequality. Merely shortening the averaging interval in [DI] does not give (1).

## 2. Analytic preliminaries

We use global well-posedness, continuity in $H^1$, and conservation of $N,E$ as in [DI, §1]. All orbits in use have a uniform $H^1$ bound, since $P\le\sqrt{NT}$ by integration of ${\rm div}(x/r)=2/r$ and Cauchy–Schwarz. Write $C$ for finite constants depending on this bound, $Z$, and fixed smooth functions. Translated Hardy gives $\|V\|_\infty\le 2\sqrt{NT}$ and $\|\nabla V\|_\infty\le4T$. We use the usual Sobolev, Hardy, Rellich and Hardy–Littlewood–Sobolev inequalities.

Let $j={\rm Im}(\bar u\nabla u)$, $e=x/r$, $F=g(r)e=\nabla f$, and $A_g=2\int F\cdot j$. We use $j_r=e\cdot j,\ \partial_r=e\cdot\nabla,\ \nabla_\perp=\nabla-e\partial_r$. The continuity equation is $\rho_t=-2\,{\rm div}\,j$. For fixed $g$ the virial identity [DI, (3-3)], with its radial square expanded by parts, reads

$$
 A_g'=4\int (g'|\partial_r u|^2+(g/r)|\nabla_\perp u|^2)
 -\int (g'''+4g''/r)\rho -2Z\int g\rho/r^2+\mathcal I_g,  \tag{5}
$$

$$
 \mathcal I_g=-2\int \rho F\cdot\nabla V=
 \iint \frac{(F(x)-F(y))\cdot(x-y)}{|x-y|^3}\rho(x)\rho(y)\,dx\,dy .
$$

Thus $\mathcal I_g\ge0$ for nonnegative increasing (always allowing non-strict increase) $g$. For moving weights add $2\int \partial_t F\cdot j$. These formulas for bounded Lipschitz fields with the smooth cutoffs below follow by approximation in the integrated identities. In particular one can first use compact cutoffs at infinity and smooth data. The interaction kernel is dominated by ${\rm Lip}(F)/|x-y|$, and terms of order $1/r$ at zero are continuous as forms on $H^1$. For $g=r^2$ near zero one may smooth on $r<2\epsilon$ with third derivative $O(1/\epsilon)$ there, since $\int_{r<2\epsilon}\rho/\epsilon=O(\epsilon T)$. Equivalently the radial kinetic and fourth derivative terms in (5) together equal

$$
 4\int g'|\partial_r u+u/r|^2-\int g'''\rho .
$$

This follows by integrating the cross term $4\int(g'/r)\partial_r\rho$, initially on smooth test functions, then by Hardy and density. The linear-growth fields in §7 are justified separately.

Call a weak $H^1$ limit of $u(t_n)$, $t_n\to\infty$, a limit state. Its entire solution $v(t)$ consists of limit states. Indeed shifts have uniformly bounded time derivative in $H^{-1}$, hence are equicontinuous in $L^2$ by interpolation. On compact time intervals one can extract convergence in $C_tL^2_{\rm loc}$ and weak $H^1$ at each time, then diagonalize. In the potential, the part at distances $>L$ is bounded by $N/L$, and on bounded sets local $L^p$ convergence for $2\le p<6$ allows passage through the Coulomb singularity by Hölder. The limit solves the equation. For clarity, bounded $H^1$ distributional solutions here agree with the strong flow by Duhamel for the self-adjoint nuclear Hamiltonian and $L^2$ uniqueness. Indeed
$\|V[f]-V[h]\|_\infty\le 2(\|\nabla f\|_2+\|\nabla h\|_2)\|f-h\|_2$
by translated Hardy. Gronwall applies. This argument also preserves radiality. Local mass and compactly supported current tests pass to such limits. In general local kinetic energy need not pass by this reasoning.

### The kinetic constant

For every mass cap $m>0$, minimize $E$ on $N\le m$. A minimizer exists by the direct method. Coercivity follows from $P\le\sqrt{NT}$, $D$ is lower semicontinuous by Fatou, and $P$ is weakly continuous on bounded sets by local compactness, Hardy at zero and the tail bound $m/L$. The infimum is negative by small amplitude and spatial dilation of a test function. A minimizer has multiplier $\lambda\le0$ by the one-sided constraint. Every stationary profile satisfies $2T=W$ by (5) with $g=r$ up to radius $R$, smoothly flattened to a constant beyond $2R$, then $R\to\infty$ by domination. In particular $T=-E$.

For completeness every nonzero stationary profile has $N<2Z$. Test by $\min(r,R)\bar u$ and take real parts. The kinetic form for the weight $w=\min(r,R)$ is nonnegative by completing the square with $\nabla w/(2w)$, or equivalently by the identity

$$
 {\rm Re}\int\nabla u\cdot\nabla(w\bar u)
 =\int|\nabla(\sqrt w u)|^2-\int\frac{|\nabla w|^2}{4w}\rho\ge0
$$

using Hardy. The cusp at zero follows by approximation. Monotone convergence and symmetrization now give
$ZN\ge\int r V\rho>N^2/2$ by strict triangle inequality almost everywhere. Hence all caps $m\ge2Z$ yield the same minimum, attained by a stationary state, proving the formula in (2). Its maximizer has $T\le Z^2N/4<Z^3/2$. The trial density $n a^3 e^{-2ar}/\pi$ gives

$$
 T=na^2,\quad P=na,\quad D=5an^2/8,\quad
 n=16Z/15,\quad a=Z/3 \quad\Longrightarrow\quad K_Z\ge16Z^3/135 .
$$

For $n=a=1$ the mass on shells is $4r^2 e^{-2r}dr$, and the angular average of the Coulomb kernel is $1/\max(r,s)$ by direct integration. Ordering the radii gives $D=8\int_0^\infty s^2(2s+1)e^{-4s}ds=5/8$. Scaling gives the stated value. Also $M_Z\ge 4K_Z/Z^2$. Applying $E\ge-K_Z$ to $s^{3/2}u(sx)$ for all $s>0$ yields

$$
 W\le 2\sqrt{K_Z T}.  \tag{6}
$$

## 3. Two localized virials

Use $g_R(r)=\int_0^r 2s\,\zeta(s/R)\,ds$, where $0\le\zeta\le1$ is smooth, decreasing, one up to 1 and zero from 2 on. Put $w=g_R/r^2$ and $Q(r)=\int_{|x|\le r}\rho$. The measure $d\mu=-w'(r)\,dr$ is a probability on $[R,\infty)$, since $w$ decreases from one to zero. Indeed $g_R(r)\ge r^2\zeta(r/R)$, so $-w'=(2g_R/r-g_R')/r^2\ge0$. A useful improvement over a pointwise estimate on the pair kernel comes from the field identity

$$
 \mathcal I_g=\frac1{4\pi}\int
 \left[(2g/r-g')|\partial_r V|^2+g'|\nabla_\perp V|^2\right]dx .  \tag{7}
$$

Indeed insert $-\Delta V=4\pi\rho$ in (5) and integrate by parts. The resulting quadratic form on $\nabla V$ has matrix $({\rm div}F)\,{\rm Id}-2\nabla F$ with prefactor $1/(4\pi)$. Its eigenvalues follow from those of $\nabla F$, namely $g',g/r,g/r$. First use compact smooth densities, for which the boundary term at infinity vanishes for bounded $F$, then approximate in $L^{6/5}$ using $\nabla V\in L^2$ and the kernel bound in §2. For $g_R$ both coefficients are nonnegative. The flux identity $\int_{S^2}\partial_r V(r\omega)d\omega=-4\pi Q(r)/r^2$ and Cauchy–Schwarz imply

$$
 \mathcal I_{g_R}\ge\int Q^2\,d\mu,\qquad \int w\rho=\int Q\,d\mu .
$$

The completed square in §2 has coefficient $4g_R'=8r\zeta(r/R)$, and $\|g_R'''\|_\infty\le C/R$. We retain the square for later use. Thus

$$
 A_{g_R}'\ge 8\int r\zeta(r/R)|\partial_r u+u/r|^2+\int (Q^2-2ZQ)\,d\mu-CN/R.  \tag{8}
$$

Since $|A_{g_R}|\le CR^2$, averaging and Cauchy–Schwarz bound the square root of the joint average of $Q^2$ by $Z+\sqrt{Z^2+CN/R+CR^2/H}$. This proves the first part of (2) by $H\to\infty$, then $R\to\infty$, since $Q\ge N(b,t)$ on the support of $d\mu$ once $R\ge b$.

For the second virial take $d_R(r)=\int_0^r\zeta(s/R)\,ds$, and a smooth spatial cutoff $0\le\psi_R\le1$ equal to one on $B_{R/2}$ and zero outside $B_R$, scaled from a fixed function. Put $f_R=\psi_R u$. Dropping nonnegative pair interactions except those weighted by $\psi_R^2(x)\psi_R^2(y)$ gives

$$
 A_{d_R}'\ge 4T[f_R]-2ZP[f_R]+D[f_R]-C/R
 =2(T[f_R]+E[f_R])-C/R,\qquad R\ge1.  \tag{9}
$$

Here $T[f_R]=\int\psi_R^2|\nabla u|^2-\int\psi_R\Delta\psi_R\,\rho$. The nuclear tail costs $O(1/R)$. Since $|A_{d_R}|\le CR$, (9) proves the second part of (2) with error $C(1/R+R/H)$ when $R>2b$. Take the minimizing stationary state and let $b\to\infty$ to see optimality.

## 4. Exterior current of a limit state

For any fixed smooth increasing step $h$ which is zero up to 1 and constant from 2 on, let $B_L=A_{h(r/L)}$ for $L\ge1$. If $L=L(t)$ and $|L'|\le L^{-1/2}$, then

$$
 \frac{d}{dt}B_{L(t)}\ge-C L^{-2}.  \tag{10}
$$

Indeed the moving term is $-2\int (r/L)L' h'(r/L) j_r/L$. Complete the square with $4\int h'(r/L)|\partial_r u|^2/L$, at cost $CN(L')^2/L$. Nuclear and fourth derivative costs are $O(L^{-2})$ and $O(L^{-3})$, respectively. The repulsion helps.

We claim that *for every limit state and all its time translates*

$$
 |B_L[v(t)]|\le C L^{-1/2}.  \tag{11}
$$

Here is the comparison that removes the escaping part of the original orbit. Let $\ell(t)=(1+3t/2)^{2/3}$ for $t\ge0$. By (10) and boundedness, $B_{\ell(t)}[u(t)]$ has a finite limit $J$. Starting at a large time $s$ with radius $L$, expand with $L'=L^{-1/2}$. The integrated error is at most $2C/\sqrt L$. At infinity this radius divided by $\ell(t)$ tends to one, so the two observables have the same limit by uniform continuity under scaling and $\int|j|\le C$. This yields $B_L[u(s)]\le J+2C/\sqrt L$. Going backwards from $(s,L)$ with $L'=-L^{-1/2}$ meets the baseline $\ell$ at $s/2+(L^{3/2}-1)/3$, tending to infinity as $s\to\infty$ with $L$ fixed. Integration forward from the crossing yields $B_L[u(s)]\ge J-2C/\sqrt L-o(1)$. For fixed $S>L$, the difference $B_L-B_S$ has compact spatial support, so passes to limit states. Letting $S\to\infty$ on the limiting function proves (11). More explicitly, the limit of the difference has absolute value at most $2C(L^{-1/2}+S^{-1/2})$. No convergence rate on the baseline is needed.

The same estimate holds for any smooth function zero near zero with derivative compactly supported in $(0,\infty)$. The proof of (10) works unchanged with different positive endpoints for the transition, and any signed derivative can be split into a difference of two smooth nonnegative ones by adding a dominating bump. It follows also that

$$
 |A_{g_R}[v(t)]|\le C R^{3/2},\qquad R\ge1.  \tag{12}
$$

In fact $g_R-g_{R/2}$ is $R^2$ times a fixed step at scale $R$ which vanishes up to $R/2$ and is constant from $2R$ on. Sum the geometric series down to scale one, using the trivial bound at the last scale.

## 5. Excluding excess mass without symmetry

Let $v$ be an entire limit trajectory of mass $m$. All currents and densities in this section belong to $v$. Suppose $m>2Z$. We first locate its mass on the length scale $t^{2/3}$, then retain the radial current square in (8) to contradict that localization. No spatial moment of the data or of $v$ is assumed.

### 5.1 A moving exterior cutoff

For any $S\ge1$, integration of the continuity equation against a smooth step at scale $S$, using (11) for the derivative of the step, gives

$$
 \int_{r>2S}\rho(t)\le\int_{r>S}\rho(0)+C t S^{-3/2},\qquad t\ge0.  \tag{13}
$$

We will obtain the stronger statement for some fixed $C_0$,

$$
 \lim_{R\to\infty}\ \sup_{0\le t\le R^{3/2}}
 \int_{r>C_0 R}\rho(t)=0.  \tag{14}
$$

The difference is important. In (13) the bound on the tail for a fixed large multiple of $t^{2/3}$ may be small but does not tend to zero.

Take a smooth increasing step $\chi$, zero up to 0 and one from 1 on. Put

$$
 a(t)=D_0(R^{3/2}+t)^{2/3},\qquad
 c(t,r)=\chi((r-a(t))/R),\qquad H(t,r)=R\int_{-\infty}^{(r-a(t))/R}\chi(y)\,dy.
$$

In particular $H_r=c,\ H_t=-a'c,\ a''<0$. We can fix $D_0\ge 2$ large enough that, for all large $R$ and **all** $t\ge0$,

$$
 \mathcal I_c\ge 2 Z\int c\rho/r^2 .  \tag{15}
$$

Indeed choose $0<\epsilon<1$ with $m(1-\epsilon)/(1+\epsilon)^3>Z$. For $m>2Z$ the explicit choice $\epsilon=1/12$ works even with $m$ replaced by $3Z/2$, giving a force ratio $2376/2197$. By (13) with $2S=\epsilon a(t)$, the mass outside this inner ball is at most the initial tail beyond $\epsilon D_0R/2$ plus $C(2/(\epsilon D_0))^{3/2}$. Choose $D_0$ and then $R$ so the mass inside times $(1-\epsilon)/(1+\epsilon)^3$ exceeds $Z$. For $r=|x|>a$ and $|y|\le\epsilon a$ the pair kernel in (5) is at least $c(t,r)(1-\epsilon)/[r^2(1+\epsilon)^3]$. Use both orders of these pairs and nonnegativity of all other pairs. Only $m>Z$ is needed here.

Define the change in the ramp moment by

$$
 F(t)=\int_0^t\left(A_{c(s,\cdot)}[v(s)]-a'(s)\int c(s,r)\rho(s)\right)ds .
$$

This is finite even when $\int H\rho$ is infinite. Using (5), the continuity equation and (15),

$$
 F''(t)\ge \int c_r|2\partial_r v-i a'v|^2
              -a''\int c\rho-C R^{-3}\ge -C R^{-3}.  \tag{16}
$$

In detail the two moving cross terms sum to $-4a'\int c_r j_r$, and the derivative of the moving step contributes $(a')^2\int c_r\rho$. The fourth derivative costs $O(R^{-3})$ since $a\ge R$.

Write $H^*_S$ for the fixed ramp of threshold and width $S$, so $(r-2S)_+\le H^*_S\le(r-S)_+$. For every $S\ge1$ we have the exact comparison

$$
 F(t)=\int(H(t)-H^*_S)\rho(t)-\int(H(0)-H^*_S)\rho(0)
       +\int_0^t A_{(H^*_S)'}[v(s)]\,ds .
$$

It follows by differentiating the bounded ramp difference. The last term has absolute value at most $Ct/\sqrt S$ by (11).

Take $\tau=R^{9/4},\ S=R^{3/2}$. For large $R$, $a(\tau)\ge2S$ and $a(0)+R\le S$, so $H(\tau)\le H^*_S\le H(0)$ by the ramp bounds. Consequently $F(\tau)\le C\tau/\sqrt S$. Convex interpolation of $F(t)+Ct^2/(2R^3)$ between 0 and $\tau$ gives

$$
 F(t)\le Ct(S^{-1/2}+\tau/R^3)\le CtR^{-3/4},\qquad 0\le t\le\tau .
$$

For the lower bound take $C_0=2D_0+3$ and any fixed $D>C_0+1$, now using $S=DR$. For $0\le t\le R^{3/2}$, $a(t)+R\le(C_0-1)R$. Thus $H(t)-H^*_S$ is nonnegative and at least $R$ on $r>C_0 R$. The initial subtraction costs at most $2DR\int_{r>D_0R}\rho(0)=o_D(R)$. We conclude

$$
 R\int_{r>C_0R}\rho(t)\le C R^{3/4}+o_D(R)+CR/\sqrt D .
$$

Let $R\to\infty$ first, then $D\to\infty$. This proves (14).

### 5.2 A bounded cubic moment after rescaling

Write $s=t/R^{3/2}$ and $B=2C_0R$, and use the cutoff $\zeta$ from §3. Define

$$
 f_B(r)=r^3\zeta(r/B),\qquad
 J_R(s)=R^{-3}\int f_B\rho(t),\qquad
 Y_R(s)=3R^{-3/2}A_{g_B}[v(t)] .
$$

Pass to a subsequence $R\to\infty$ with $J_R$ converging weak-star in $L^\infty(0,1)$ to $J$, possible by the uniform bound and separability of $L^1$. Then

$$
 0\le J(s)\le m C_0^3 s^2 \quad\text{a.e.},\qquad
 Y_R\longrightarrow J'\quad\text{in distributions on }(0,1).
$$

For the first assertion, at each fixed $s>0$ use (14) with radius parameter $s^{2/3}R$, then dominated convergence on the positive part of $J_R-m C_0^3s^2$.

For the derivative claim, the continuity equation gives $J_R'=3R^{-3/2}A_{f_B'/3}$. The difference field $k=g_B-f_B'/3$ vanishes up to $B$, is bounded by $CB^2$, and equals a constant $k_\infty$ beyond $2B$. For fixed $D>4C_0$ subtract $k_\infty h(r/(DR))$ with $h$ an increasing step from zero to one as in §4. The remaining field has a primitive vanishing up to $B$ and bounded by $CB^2 DR$. The rescaled moment of this primitive, divided by $R^3$, tends uniformly to zero by (14). Its derivative in $s$ is the corresponding rescaled current with factor $R^{-3/2}$. The subtracted current after rescaling costs at most $C R^{-3/2} B^2/\sqrt{DR}\le C'/\sqrt D$ by (11). Letting $D\to\infty$ proves the assertion. This step avoids any assumption that a small exterior mass has small kinetic energy.

### 5.3 Retaining the radial kinetic term

Let $\gamma$ be any real smooth function of $s$ bounded on compact subsets of $(0,1)$. We show in distributions that

$$
 J''\ \ge\ 3m(m-2Z)+\frac43\gamma J'-\frac23\gamma^2 J .
$$

Indeed $Y_R'=3 A_{g_B}'(t)$ where the right derivative is in physical time. In (8), $Q\to m$ uniformly on the support of $d\mu$ for $0\le s\le1$ by (14). Since $\zeta$ is decreasing, three times the first term in (8) dominates

$$
 24\int r\,\eta(r/B)|\partial_r v+v/r|^2,\qquad \eta(z)=\zeta(2z)
$$

with the remaining localization error in (8) of order $1/B$. Subtracting $i\gamma(s)r v/(6R^{3/2})$ inside the square gives the lower bound

$$
 \frac{8\gamma}{R^{3/2}}\int r^2\eta(r/B)j_r
 -\frac{2\gamma^2}{3R^3}\int r^3\eta(r/B)\rho .
$$

The two normalized moments $R^{-3}\int r^3\eta\rho$ and
$R^{-3}\int [\int_0^r 3z^2\eta(z/B)\,dz]\rho$ differ from $J_R$ by $o(1)$ uniformly by (14), since all weights agree up to $B/2$ and are bounded by $CB^3$. The $s$-derivative of the second is $6R^{-3/2}\int r^2\eta j_r$. This proves the distributional inequality by passage against nonnegative compactly supported tests.

Take $\gamma=2/s$ and write $J(s)=s^2 y(\log s)$. The inequality becomes

$$
 y''+\tfrac13 y'-\tfrac23 y\ge 3m(m-2Z)\quad\text{on }(-\infty,0).
$$

The change of variables is smooth on each compact subinterval and preserves the distributional inequality, by testing or local regularization of the linear identity. But $y$ is bounded and nonnegative. Testing against a nonnegative nonzero bump $\varphi(\cdot/L)$ with $\varphi\in C_c^\infty(-2,-1)$, the left side is bounded above by $C(1+1/L)$ and the right grows linearly in $L$. This contradiction proves $m\le2Z$ without symmetry. Taking a subsequence realizing any local mass limsup and using §2 proves (1).

## 6. Radial compactness and absence of positive limit energy

Here we prove (3) for radial data with no moment hypothesis. The distinction between weak and strong local convergence is essential.

### 6.1 A one-dimensional propagation estimate

Pass to the odd function $w(t,x)=\sqrt{2\pi}\,x u(t,|x|)$ on the line, writing $x$ now for a signed real coordinate. This is unitary on radial $L^2$ and $\|w'\|_2^2=T$ by integration by parts. The free flow intertwines by the radial Laplacian, first on smooth radial functions and then by density. Thus

$$
 i w_t=p^2w+Uw,\qquad p=-i\partial_x,\qquad
 U=-Z/|x|+V(t,|x|).
$$

By the radial flux formula and the shell formula for $V$,

$$
 |U|\le C/|x|,\quad |U'|\le C/|x|^2\ (x\ne0),\qquad \|Uw\|_2\le C
$$

(the last estimate also follows by Hardy). This holds for limit trajectories too.

Fix $\delta>0$. Let $q(p)$ be a smooth real multiplier zero for $p\le\delta$ and one for $p\ge2\delta$, taking values in $[0,1]$. Use $q_K(p)=q(p)\beta(p/K)$ with smooth $\beta=1$ on $[-1,1]$, zero outside $[-2,2]$, $0\le\beta\le1,\ K\ge4\delta$. In this paragraph $p$ in symbols denotes the real frequency. Let $h$ be an increasing step from 0 to 1 on $[1,2]$, $h'=a^2$ for a smooth compactly supported $a$. Put $L=R+\delta t,\ R\ge1,\ f=q_K(p)p w$. We prove, uniformly in $K$,

$$
 \frac d{dt}\int h(x/L)|f|^2\,dx\ge-C_\delta L^{-2}
 \qquad(t\ge0).  \tag{17}
$$

Time origins may be shifted. In (17) only outgoing frequencies on the right are used.

First, with $b=q_K$, the kernels of $b(p)$ and $p b(p)$, denoted $k_0,k_1$, have for $j=0,1$

$$
 |k_j(z)|\le C_{\delta,m}
 \begin{cases}|z|^{-1-j}&0<|z|\le1,\\ |z|^{-m}&|z|\ge1\end{cases}
$$

for arbitrarily large $m$. Indeed split the symbol into dyadic smooth annuli at scales $P\gtrsim\delta$, with uniform derivatives of order $i$ bounded by $C_i P^{j-i}$ there. Each inverse transform is bounded by $C_m P^{1+j}(1+P|z|)^{-m}$ by rescaling and integration by parts. Sum separately at $P|z|=1$. In particular $\int|z k_0(z)|dz\le C_\delta$, and both $L^1$ tails past $L/2$ are $O_\delta(L^{-2})$.

Truncate $U$ smoothly to $U_L$ equal to $U$ on $x\ge L/2$ and zero for $x\le L/4$. Its derivative is bounded by $C L^{-2}$. On the right exterior $x>L$, Young's convolution inequality gives

$$
 \|\mathbf{1}_{x>L}(b(p)p(Uw)-U_L f)\|_2\le C_\delta L^{-2}.
$$

Indeed for the discarded part use the tail of $k_1$ and $\|(U-U_L)w\|_2\le C$. For $U_L w$ the terms are $b(p)(-iU_L'w)$ and $[b(p),U_L]p w$, the latter controlled by the first absolute moment of $k_0$. The real potential $U_L$ itself does not contribute to the derivative.

Writing $a_L=a(x/L)$, the free and moving terms in the derivative are

$$
 \frac2L\left(\langle a_L f,p a_L f\rangle-
 \frac\delta2\int(x/L)|a_L f|^2\right).
$$

For $\widehat f$ supported in $[\delta,\infty)$,

$$
 \int_{\xi<\delta}(\delta-\xi)|\widehat{a_L f}(\xi)|^2\,d\xi
 \le C L^{-1}\|f\|_2^2 .
$$

Indeed bound $(\delta-\xi)^{1/2}$ by $|\xi-\eta|^{1/2}$ on the convolution domain $\eta\ge\delta$, then use the $L^1$ norm of $|\xi|^{1/2}\widehat{a_L}$. Since $x/L\le2$ on this support in physical space, this proves (17). All differentiations with finite $K$ hold in $L^2$ by the band cutoff and the bound on $Uw$.

Integrate (17) at cost $C_\delta/R$. Run it backwards from time $t$ to zero on the conjugated time reversal of the original trajectory. The terminal quantity there is bounded by the tail of $q_K(-p)p w(0)$ beyond $R+\delta t$. First let $K\to\infty$ at fixed $t,R$, then let $t\to\infty$. This gives

$$
 \limsup_{t\to\infty}
 \|\mathbf{1}_{x>2R} q(-p)p w(t)\|_2^2\le C_\delta/R.  \tag{18}
$$

Reflection gives the incoming estimate on the left.

For an entire radial limit trajectory we also have the **outgoing** bound, uniformly at every time. In fact for every $c>0$ and fixed time origin $t_0$,

$$
 \int_{r>c t}|v(t_0\pm t)|^2\longrightarrow0\qquad(t\to\infty).  \tag{19}
$$

To prove this, integrate the continuity equation for a smooth exterior mass cutoff at fixed scale $S=ct/2$ over that interval. Its change is $O(t S^{-3/2})$ by (11) applied to the derivative of the cutoff, and the initial tail tends to zero. Consequently the terminal term in (17) at time $t\to\infty$ tends to zero for **fixed** $K$. The multiplier $p q_K(p)$ has a Schwartz kernel, so this follows by splitting the input at radius $(R+\delta t)/2$ and using (19). Let $K\to\infty$ now. Both time directions and both half-lines are available. Splitting off the frequencies $|p|\le2\delta$, whose differentiated norm is at most $2\delta\|w\|_2$ if the high cutoffs are chosen between zero and one, gives

$$
 \lim_{R\to\infty}\sup_{s\in\mathbb R}\int_{r>R}|\nabla v(s)|^2=0.  \tag{20}
$$

Indeed first take $R\to\infty$ at fixed $\delta$, then $\delta\downarrow0$, using $w'-w/x$ for the radial gradient.

Take (9) on this trajectory. By (20), $T[f_R]\to T[v]$ uniformly, and likewise $E[f_R]\to E[v]$ since $V\le m/r$ controls the discarded pair terms. Average first over arbitrarily long intervals at fixed $R$, then let $R\to\infty$. Since the kinetic term is nonnegative, we obtain $E[v]\le0$. Thus

$$
 T[v]\le W[v]\le\min(2\sqrt{K_Z T[v]},Z\sqrt{m T[v]}).  \tag{21}
$$

### 6.2 No local kinetic defect for the original radial orbit

We give details ensuring that (21) bounds the requested limsup. For $0<h\le1$ there is a uniform approximation

$$
 \|u(t)-e^{ih\Delta}u(t-h)\|_{H^1}\le C\sqrt h ,\qquad t\ge h.  \tag{22}
$$

For the Hartree term use the $W^{1,\infty}$ potential bound. For the nuclear term use $\|u/r\|_2\le C$ and
$\|r\nabla(u/r)\|_2\le\|\nabla u\|_2+\|u/r\|_2$. By Duhamel and duality the required derivative estimate follows from Cauchy–Schwarz in time and

$$
 \int_{\mathbb R}\|r^{-1}e^{it\Delta}\phi\|_2^2\,dt\le C\|\phi\|_2^2 .
$$

For a proof of the latter, take smooth Fourier data supported in an annulus, write the Fourier integral in polar coordinates with frequency $k\omega$, and use Plancherel in time with variable $k^2$. The resulting expression is a constant times
$\int_0^\infty k^3 dk\int r^{-2}|\int_{S^2}e^{ikx\cdot\omega}\widehat\phi(k\omega)d\omega|^2dx$.
With a factor $e^{-\epsilon r}$ in the spatial weight, its Fourier transform is $4\pi\arctan(|\xi|/\epsilon)/|\xi|$ in the unnormalized convention, by radial integration. Hence the inner integral is bounded by $C k^{-1}\|\widehat\phi(k\,\cdot)\|_{L^2(S^2)}^2$ by the bounded spherical integrals of $|\omega-\nu|^{-1}$. Use monotone convergence and density. This also justifies the distributional differentiation in Duhamel by testing against smooth functions.

On the line, approximate $p w(t)$ by $e^{-ihp^2}p w(t-h)$ with error $C\sqrt h$. To localize the latter to $[-b,b]$, split off the two high frequency cutoffs $q(p),q(-p)$ at $\delta=1$. The low part is precompact on this interval by bounded frequencies. For the positive part write

$$
 e^{-ihp^2}\,\theta(p)\,[q(p)p w(t-h)]
$$

where $\theta$ is smooth, one on $[1,\infty)$ and zero on $(-\infty,1/2]$. The input restricted to $x<-2R$ has limsup norm $O(R^{-1/2})$ by (18). On the remaining half-line $y\ge-2R$ the restricted operator is Hilbert–Schmidt. Its kernel is the oscillatory integral with phase $(x-y)\xi-h\xi^2$ and symbol $\theta(\xi)$. For $z=x-y$ bounded above it is locally bounded, and for $z\to-\infty$ it is $O_h((1+|z|)^{-2})$. Indeed on dyadic frequencies $P\ge1$ with $|z|+hP$ comparable to the phase derivative in absolute value, repeated integration by parts gives $C_n P[P(|z|+hP)]^{-n}$. On compact $z$-sets only finitely many other bands occur for fixed $h$. The negative part follows by reflection. Thus for every tolerance choose $h$ small, then $R$ large, to put the late orbit on $[-b,b]$ within that tolerance of a precompact set. Finite time intervals are already compact by continuity. This proves relative compactness of $p w$ locally. Translation back to the ball uses the one-dimensional Hardy bound $\int_0^b|w/x|^2\le4\int_0^b|w'|^2$ for differences vanishing at zero (the boundary term has favorable sign). It follows that local gradients converge strongly along the weakly converging subsequences of §2. This proves (3) in the radial case.

## 7. Finite variance without symmetry

Assume $r u_0\in L^2$. Write $I=\int r^2\rho$. By continuity and Cauchy–Schwarz, $\sqrt I$ grows at most linearly (first apply to $\min(r,R)^2$, then pass to the limit). The global identities are

$$
 I'=4\int x\cdot j,\qquad I''=8T-4W.
$$

Indeed use the truncated moment for the first and twice (5) with $d_R$ for the second, passing on bounded time intervals by domination, including the time endpoints for the integrated second identity. Thus for $t>0$

$$
 S(t)=\|(\nabla-i x/(2t))u\|_2^2=T-I'/(4t)+I/(4t^2),\qquad
 B(t)=S-W=E-I'/(4t)+I/(4t^2).
$$

Direct differentiation gives $(tB)'=-S$. In particular $B(t)\le B(1)/t$ for $t\ge1$. Apply (6) and $P\le\sqrt{NT}$ to $e^{-ir^2/(4t)}u$, which has kinetic energy $S$ and unchanged density. This gives $S\le\min(2\sqrt{K_Z S},Z\sqrt{NS})+O(t^{-1})$. On $B_b$ the gradient norm is at most $\sqrt S+b\sqrt N/(2t)$. This proves (3) for finite variance.

Combining (3) with the trial bound in §2 and conservation of mass proves the small mass result with no initial energy restriction, since $16Z/135\le K_Z/Z^2\le M_Z$.

## 8. A criterion in terms of mass alone

Assume radial data throughout this section. Under (4), evaluation on the shifts of §2 gives time-independent ball masses for each entire limit trajectory. By radiality its density is independent of time. In the odd representation, the current on $x>0$ is constant in space by continuity, hence zero by integrability. We justify why separate phases across radial nodes do not furnish exceptions.

Let $a(x)=|w(0,x)|$ for $x>0$. The radial potential $U$ is now fixed in time. On each component $J$ of $a>0$, the continuous representative has $w(t,x)=c_J(t)a(x)$ with $|c_J|=1$, since the derivative of $w/a$ vanishes there by the zero current and the modulus identity. Testing the equation on $J$ against a compactly supported smooth real function pairing nontrivially with $a$ gives $c_J(t)=c_J(0)e^{-i\lambda_J t}$ with real $\lambda_J$. For any nonempty component choose its $\lambda_J=\lambda$. Take the weak $H^1$ subsequential limit of

$$
 H^{-1}\int_0^H e^{i\lambda t}w(t)\,dt,\qquad H\to\infty .
$$

It coincides on each component with $w(0)$ if its frequency is $\lambda$, and vanishes there otherwise. It is zero on the zero set in $L^2$, and solves $-y''+Uy=\lambda y$ on the positive half-line by integration in time. A nonzero solution cannot vanish on any open interval by ordinary differential equation uniqueness away from zero. Thus every component has the same frequency and the whole trajectory is a standing wave. If the density vanishes identically the conclusion is immediate.

For a nonzero profile we also need $\lambda\le0$. If $\lambda>0$, choose $R$ so large that $\lambda-U\ge\lambda/2$ beyond $R$. Then $J=|y'|^2+(\lambda-U)|y|^2>0$ has $|J'|\le (2/\lambda)|U'|J$. Since $|U'|\le C/r^2$, $J$ is bounded below by a positive constant there, contradicting $H^1$. The standing wave already solves the original equation across zero by §2. Hence every limit state belongs to the required stationary set. Local strong $H^1$ convergence in §6.2 proves both target inequalities.

## 9. Scope

The unconditional estimates (1) and (2), the two alternatives in (3), and the sufficient condition (4) leave the following gaps. We have no general replacement of the pointwise mass bound by $M_Z$, nor of the pointwise kinetic constants by $K_Z$. The moment and radial hypotheses in (3) have not both been removed. We have not proved stabilization (4) or stationarity of arbitrary limit states. A sharp averaged kinetic estimate does not exclude isolated peaks. This is a partial result on [PC-618](https://openrsi.foundation/openrsi-physics/commons/p/PC-000618/).

For comparison, the related public [PC-1129 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14412) proposes conditional stationarity criteria, including a broader radial temporal-spectrum condition. The elementary stationary-density argument of §8 is given for completeness, with no priority claim for that criterion. The step from weak limit stationarity to the local kinetic limsup here uses §6.2. No theorem from that submission is assumed.

The accompanying exact checks audit finite identities, signs and scales in this argument. All infinite-dimensional estimates and limit passages are analytic arguments in this document. No formal proof assistant result is claimed.

