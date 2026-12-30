# Boundary unique continuation under a one-point height bound

**PC-004748 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements and scope

Use the hypotheses of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004748/), in particular an open zero Dirichlet patch $U$, a connected domain and $d\ge3$. Extend $h$ locally by zero outside $\Omega$. Write $M_p(r)=\sup_{B_r(p)}|h|$. Infinite order at $p$ means $M_p(r)=O_N(r^N)$ for every positive integer $N$.

Call $L$ admissible if it is $C^1$ on a ray $[R_0,\infty)$, $R_0\ge 2$, and
\[
 L\ge 1,\qquad 0\le RL'(R)/L(R)\le 1/10,\qquad
 \int_{R_0}^{\infty}\frac{dR}{R L(R)}=\infty.                 \tag{1}
\]
Examples on sufficiently late rays are $1$, $\log R$, and $\log R\log\log R$. The derivative bound is convenient for the estimates below.

**Theorem A.** Suppose that after moving $p\in U$ to zero and rotating axes, the following inclusions hold for all sufficiently small $r$, with fixed $K>0$ and admissible $L$:
\[
 B_r\cap\{x_d>K r^2 L(1/r)\}\ \subseteq\ \Omega\cap B_r
 \ \subseteq\ B_r\cap\{x_d>-K r^2 L(1/r)\}.               \tag{2}
\]
If $h$ vanishes to infinite order at $p$, then $h\equiv0$. No regularity of the normals near $p$ beyond the original Lipschitz hypothesis is imposed. In particular, the rotated tangent plane need not be a plane over which the whole patch is a graph.

**Theorem B.** The implication in PC-004748 holds if even one surface density point of the flux zero set in $U$ satisfies (2). In particular, it holds if (2) holds at surface almost every point of the patch, with point-dependent axes, scales, $K$ and $L$. This includes Lipschitz charts with graph function
\[
 \varphi\in W^{2,m/2}_{\rm loc},\qquad m=d-1.
\]
For $m=2$ it suffices that $\nabla\varphi\in BV_{\rm loc}$. More generally, Section 6.1 only needs the distributional Laplacian of the graph to be a locally finite measure for $m=2$, or to satisfy (22) for $m>2$, which includes local weak $L^{m/2}$.

**A rate for general flat points.** Take $p\in U$ and $r$ small enough that $\partial\Omega\cap\overline B_r(p)\subset U$. For a nonzero solution of infinite order at $p$, suppose that on every sphere of radius $0<\rho\le r$ about $p$, the domain contains all directions of latitude $s>\delta/2$ and excludes all $s<-\delta/2$, for one axis and $0<\delta\ll_d1$. Then
\[
 M_p(r/8)\le C_d\exp(-c_d/\delta)M_p(r).                  \tag{3}
\]
The axis and $\delta$ may be selected anew for each $r$. At a differentiability point of a Lipschitz chart such apertures tend to zero. The rate of convergence is the obstruction in the argument below.

The new steps proposed here are a strip estimate for a conjugated cylinder operator, giving (3), and a uniqueness argument after inversion for a source in a slowly widening layer. The latter uses cancellation at **both** signs of a real exponential Fourier weight. A one-point conical limit alone leaves infinite order as a possibility in [arXiv:2307.10517, Theorem 1.3](https://arxiv.org/pdf/2307.10517#page=2). The geometric hypotheses here differ from local small slope in [arXiv:2004.10721](https://arxiv.org/abs/2004.10721) and uniform quasiconvexity in [arXiv:2405.05044](https://arxiv.org/abs/2405.05044). Section 7 gives a positive-measure example of the distinction. None of those uniqueness conclusions are used to prove Theorem A.

## 2. An estimate on the fixed hemisphere

Put $a=(d-2)/2$, $H=S^{d-1}\cap\{\theta_d>0\}$, and use latitude $s$ and longitude $\omega$ so that $\theta=(\cos s\,\omega,\sin s)$. All cylinder integrals use $dt$ and spherical surface measure. On $\mathbb R\times H$ set
\[
 \lambda=a+k+\tfrac12,\quad k\in\mathbb N,\quad \lambda\ge2,\qquad
 \mathcal L_\lambda=-(\partial_t-\lambda)^2-\Delta_S+a^2.
\]
Use the norm $\|w\|_\lambda^2=\int(|w_t|^2+|\nabla_S w|^2+(\lambda^2+a^2)|w|^2)$ and the form
\[
 Q(w,b)=\int\big(w_t\overline{b_t}+\nabla_S w\cdot\overline{\nabla_S b}
       +2\lambda w_t\bar b+(a^2-\lambda^2)w\bar b\big).
\]
It is bounded uniformly in this norm. Constants in Sections 2–4 depend only on dimension unless otherwise indicated.

### 2.1. Zero trace

For zero lateral trace the operator is invertible as a map from $H^1_0$ to its dual, with
\[
 \|\mathcal L_{\lambda,D}^{-1}(F+G)\|_\lambda
 \le C(\|F\|_2+\lambda\|G\|_{\lambda,*}),                  \tag{4}
\]
where the dual norm uses zero-trace tests of norm at most one. Indeed odd reflection gives the Dirichlet spectrum $j(j+d-2)$ on $H$, $j\ge1$, by the spherical harmonic decomposition. Taking temporal Fourier transform with $\partial_t\mapsto i\tau$, the denominator is $\mu^2-(\lambda-i\tau)^2$ with $\mu=j+a$. Its squared modulus is
\[
 ((\mu-\lambda)^2+\tau^2)((\mu+\lambda)^2+\tau^2)
 \ge \tfrac14(\mu^2+\lambda^2+\tau^2).
\]
For the dual bound the ratio $(\mu^2+\lambda^2+\tau^2)/|\mu^2-(\lambda-i\tau)^2|$ is $O(\lambda)$ when $\mu^2+\tau^2\le4\lambda^2$, and $O(1)$ otherwise. This proves (4) by Plancherel. The adjoint has the same bounds.

### 2.2. Nonzero trace

For $g\in H^{1/2}(\mathbb R\times\partial H)$ let $P g$ solve $\mathcal L_\lambda P g=0$ with trace $g$ and finite $H^1$ norm. This exists uniquely by the trace extension theorem and (4). Define $P^*g$ analogously for the adjoint, replacing $\lambda$ by $-\lambda$ in the operator. We need
\[
 \begin{split}
 &\|Pg\|_2+\|P^*g\|_2\le C\|g\|_2,\qquad
   \|Pg\|_\lambda=\|P^*g\|_\lambda=:Y,\\
 &D:=\operatorname{Re}Q(Pg,P^*g)
   = Y^2-2\lambda^2\|Pg\|_2^2\ \ge -C\lambda\|g\|_2^2 .
 \end{split}                                                \tag{5}
\]
The factor $\lambda$ in the last lower bound matters. Merely using the $L^2$ estimate loses a power.

Here is a derivation. For a unit longitude harmonic of degree $l\ge0$ and spectral parameter $z$, solve
\[
 (-\Delta_S+a^2-z^2)u=0
\]
on $H$ with that boundary harmonic. Write its profile as $\phi_l(s)$ with $\phi_l(0)=1$, regular at the pole, and $m_l(z)=-\phi'_l(0)$. For $|\operatorname{Re}z-\lambda|\le1/4$ there is no Dirichlet or Neumann eigenvalue at $z^2$ for $-\Delta_S+a^2$, by odd and even reflection. Thus $m_l$ is holomorphic near this strip, finite and nonzero there. This also follows by solving with a smooth lift and the Dirichlet resolvent. The coefficients are real for real $z$.

We claim
\[
 |m_l(z)|\le C_d(l+\lambda+|\operatorname{Im}z|+1).        \tag{6}
\]
To see the cancellation behind this bound, put $\beta=l+a$, $y=(\cos s)^a\phi_l$. The latitude equation becomes
\[
 H_\beta y=z^2 y,\qquad H_\beta=-\partial_s^2+\beta(\beta-1)\sec^2 s.
\]
Indeed the longitude eigenvalue is $l(l+2a-1)$ and the first derivative term of $-\Delta_S$ is $2a\tan s\,\partial_s$. With $A_\beta=\partial_s+\beta\tan s$, $B_\beta=-\partial_s+\beta\tan s$, one has
\[
 B_\beta A_\beta=H_\beta-\beta^2,\qquad
 A_\beta B_\beta=H_{\beta+1}-\beta^2 .
\]
So $A_\beta y$ is a regular solution for the next degree. At the pole the original smooth mode is $(\cos s)^l$ times a smooth even function of $\cos s$ near zero, by the Taylor expansion in polar coordinates and longitude orthogonality. Hence $A_\beta$ cancels the derivative of the leading factor $(\cos s)^\beta$, giving the required regularity. At zero, $A_\beta y=-m_l$ and $(A_\beta y)'=\beta^2-z^2$. Consequently
\[
 m_l(z)m_{l+1}(z)=D_\beta:=\beta^2-z^2.                   \tag{7}
\]

For $l\ge 4(\lambda+a+1)$ the real part of the angular form is coercive on the degree $l$ space, controlling the integral of $|\nabla_S u|^2+(l+\lambda+|\operatorname{Im}z|+1)^2|u|^2$ up to a fixed factor. This follows from $l(l+2a-1)\sec^2s\ge l^2$. With $b=l+\lambda+|\operatorname{Im}z|+1$, extend the boundary mode by $e^{-bs}$ times a fixed smooth cutoff equal to one near zero and supported in $s<\pi/4$. Its squared energy in this norm is $O(b)$. Testing the equation with the difference of the solution and this extension, coercivity and form boundedness give the same bound for the solution. Green's formula gives $|m_l|\le C b$, and here $|D_\beta|^{1/2}\asymp b$.

For smaller $l$, set $J_l=|m_l|^2/|D_\beta|$. By (7),
\[
 J_l=J_{l+2}\left|\frac{D_\beta D_{\beta+2}}{D_{\beta+1}^2}\right|
 =J_{l+2}\prod_{\pm}\left|1-\frac{1}{(\beta+1\pm z)^2}\right|.
\]
Iterate to the first degree of the same parity in the coercive range. The product is bounded above by the exponential of the sum of $|\beta+1\pm z|^{-2}$ along the progression. The minus denominators have real parts separated from zero by at least $1/4$ and spaced by two. The plus denominators grow at least linearly. Thus the sum is uniformly bounded. This proves (6), since $|D_\beta|^{1/2}\le b$.

Return to $z=\lambda-i\tau$. Write $u$ for the single mode of unit trace. Then
\[
 m_l(z)=\int_H\big(|\nabla_S u|^2+(a^2+\tau^2-\lambda^2+2i\lambda\tau)|u|^2\big).
                                                               \tag{8}
\]
If $l+|\tau|>8(\lambda+a+1)$, the real part controls $(l+|\tau|)^2\|u\|_2^2$ up to a positive factor, so (6) suffices. Otherwise $\operatorname{Re}m_l\ge-C_d\lambda$. For $|\tau|\ge1/8$ in this latter range the imaginary part of (8) gives $\|u\|_2^2\le C_d$. For $|\tau|<1/8$, (6) on the strip and the Cauchy derivative estimate on disks of radius $1/8$ along the vertical segment from $\lambda$ to $z$ give $|\operatorname{Im}m_l(z)|\le C_d\lambda|\tau|$. This yields the same bound, including at zero by continuity.

The adjoint profiles are conjugates at the same frequency. Orthogonality and Plancherel now give (5), using $Q(Pg,P^*g)=Q(Pg,Pg)$ because the difference of the tests has zero trace. One can first take finite angular sums and smooth compact frequency supports, then use trace extension and (4) for fixed $\lambda$ to pass to the stated space.

**Size check.** The linear scale of the negative term in (5) is necessary already for $d=4$. For $l=0$, $\beta=1$ and the transformed equation is $-y''=z^2 y$. Regularity imposes $y(\pi/2)=0$, giving $m_0(z)=z\cot(\pi z/2)$. At $\lambda=2n+3/2$ with $n\ge1$, this is $-\lambda$. Temporal data with unit $L^2$ norm supported in frequency arbitrarily close to zero and constant longitude approach this form value by continuity. This tests the power in (5), without implying optimality of (2).

## 3. The rough strip

Consider an open set $\mathcal O$ in $\mathbb R\times S^{d-1}$ which contains $s>\delta/2$ and excludes $s<-\delta/2$. Let $w\in H^1_0(\mathcal O)$ solve $\mathcal L_\lambda w=F\in L^2$ weakly there. We use the same form and norm with the integration region specified by context. There are dimensional constants $\varepsilon>0,C$ such that
\[
 \lambda\delta\le\varepsilon\quad\Longrightarrow\quad
 \|w\|_\lambda\le C\|F\|_2 .                              \tag{9}
\]
Only small $\delta>0$ is of interest. Extend $w,F$ by zero. Split the cylinder at $s=\delta$, above the unknown part of the boundary.

In $s<\delta$, write $X=\|w\|_{\lambda,s<\delta}$ and let $g$ be the trace at $s=\delta$ in $(t,\omega)$ coordinates. Integration from $s=-\delta$ along each latitude variable, using the comparable volume weights in the strip, yields
\[
 \|w\|_{2,s<\delta}\le C\delta X,\qquad
 \|g\|_2^2\le C\delta X^2,\qquad
 \operatorname{Re} Q_{s<\delta}(w,w)\ge(1-C\lambda^2\delta^2)X^2.   \tag{10}
\]
The real part of the temporal first derivative integrates to zero on the full time line, using the extension. No integration by parts on the rough boundary is involved.

Pull $s>\delta$ back to $H$ by $s\mapsto s+\delta\psi(s)$, with $\psi=1$ near zero and $\psi=0$ for $s\ge\pi/4$, smooth and fixed. The map is the identity near the pole. Write $W$ for the pullback of $w$. Its form is $Q+B$ where
\[
 |B(W,b)|\le C\delta\|W\|_\lambda\|b\|_\lambda.            \tag{11}
\]
Indeed the density, inverse metric and first derivative change by $O(\delta)$ in the modified band, and $2\lambda\|\partial_t W\|_2\|b\|_2$ is controlled in the displayed norms. The pulled-back forcing with its density has norm at most $C f$, where $f=\|F\|_2$.

Since $W-Pg$ has zero trace, (4) applied to its equation and (11) give
\[
 \|W-Pg\|_\lambda\le C(f+\lambda\delta\|W\|_\lambda),
 \qquad \|W\|_\lambda\le C(f+Y)                           \tag{12}
\]
after absorption, with $Y$ from (5). Now use the test equal to $w$ below the interface and to the transported $P^*g$ above. It is admissible because it differs from $w$ by the zero extension of a zero-trace function on the upper cylinder contained in $\mathcal O$. The unperturbed upper form becomes $Q(Pg,P^*g)$, since $Q(W-Pg,P^*g)=0$. Thus (5), (10)–(12) give
\[
 (1-C\lambda^2\delta^2)X^2+D
 \le C f\sqrt{\delta}\,X + C\delta(f+Y)Y .                \tag{13}
\]
For clarity, the upper forcing was tested against a function of $L^2$ norm at most $C\|g\|_2$.

Use both consequences of (5):
\[
 D\ge -C\lambda\delta X^2,\qquad D\ge Y^2-C\lambda^2\delta X^2.
\]
Take their convex combination with weight $1/\lambda$ on the second. The left of (13) is at least
$(1-C(\lambda\delta+(\lambda\delta)^2))X^2+Y^2/\lambda$.
Taking $\varepsilon$ small and using Young's inequality gives
\[
 X^2+Y^2/\lambda\le C(\delta+\lambda\delta^2) f^2
 \le C f^2/\lambda .
\]
For explicit absorption, dominate all constants in (13) and the two bounds for $D$ by $M\ge1$, after (12) has been secured. Put $q=M\lambda\delta\le1/16$. Each mixed term with $f$ costs at most one quarter of the corresponding square $X^2$ or $Y^2/\lambda$, plus respectively $M^2\delta f^2$ or $M^2\lambda\delta^2 f^2$. The remaining coefficients are at least $3/4-q^2-2q$ and $3/4-q$, both above $1/2$. Together with (12) this proves (9). All constants are independent of the oscillations inside the strip.

## 4. Infinite order forces decay at the reciprocal aperture

Translate and scale so the radius in (3) is one and put $u(x)=h(p+rx)$ in the chosen axes. For $t=-\log|x|>0$, $v(t,\theta)=e^{-at}u(e^{-t}\theta)$ solves $\mathcal L_0v=0$ in the transformed domain. Indeed $|x|^2\Delta$ becomes $\partial_t^2-(d-2)\partial_t+\Delta_S$. The function has locally finite energy up to the lateral boundary, and its zero extension is locally $H^1$. One direct justification is to test the harmonic equation separately with cutoffs times $(u-\eta)_+$ and $(-u-\eta)_+$ for $\eta>0$. Their supports after cutoff stay away from the zero boundary. Cauchy–Schwarz and passage to zero in $\eta$ give the usual Caccioppoli estimate and the zero-trace assertion by weak closure. On each annulus this implies
\[
 \|v\|_{H^1([T,T+1]\times S^{d-1})}
 \le C e^{-aT} M_p(r e^{1/4-T})\qquad(T\ge1/2)
\]
by a cutoff enlarged by $1/4$ on either side in $t$.

For the use of (9), extend the cylinder domain to $t\le0$ by taking the union of its $t>0$ part with the full set $\{s>\delta/2\}$ for all $t$. Let $\chi$ be zero for $t\le1/2$ and one for $t\ge1$. Set $w=e^{\lambda t}\chi v$, zero before the cutoff. For each fixed $\lambda$ the infinite order and annular estimates imply $w\in H^1_0(\mathcal O)$, by truncation at late times. Its forcing is
\[
 \mathcal L_\lambda w=e^{\lambda t}(-\chi''v-2\chi'v_t),
 \qquad \|F\|_2\le C e^\lambda M_p(r).
\]
There is no source at the actual lateral boundary in this weak Dirichlet problem. It follows from (9) that on $3/2\le t\le 2$ the unweighted $L^2$ norm of $v$ is at most $C e^{-\lambda/2}M_p(r)$. On this fixed annulus the same bound holds for $u$ in Euclidean volume. The zero extension of $|u|$ is subharmonic, for instance by the same positive-part truncations. Apply the mean inequality in small fixed balls on the sphere $|x|=e^{-7/4}$, then the maximum principle inside. Since $1/8<e^{-7/4}$, choosing the largest allowed $\lambda=a+k+1/2\le\varepsilon/\delta$ proves (3) for sufficiently small $\delta$.

Under (2) the ratio $\rho L(1/\rho)$ increases with $\rho$ by (1). Applying (2) with radii decreasing to $\rho$ shows that $\delta=C_K rL(1/r)$ works, with $C_K$ large enough to account for latitude. With
\[
 A(R)=R/L(R),\qquad 9/10\le R A'(R)/A(R)\le1,            \tag{14}
\]
(3) and boundedness give, for small $|x|$,
\[
 |h(x)|\le C\exp(-c A(1/|x|)).                            \tag{15}
\]
Here $A(R/16)\ge A(R)/16$ for large $R$. The constants in the remainder of the proof can depend on the given solution and geometry.

## 5. Inversion and uniqueness in a widening layer

Use coordinates $y=(x',s)\in\mathbb R^{d-1}\times\mathbb R$ in this section, with $s$ now Euclidean height. Invert at zero and form
\[
 V(y)=|y|^{2-d}h(y/|y|^2)
\]
for large $|y|$, with the zero extension. Cut it off radially to zero in a fixed inner ball. By (2) and harmonicity of the Kelvin transform, for $R=|y|$ sufficiently large this function is harmonic above $s=C L(R)$ and zero below $s=-C L(R)$. By (15) it is bounded by $C e^{-c A(R)}$.

Convolve with a smooth radial kernel of integral one supported in the unit ball, writing $v$ for the result and $f=-\Delta v$. On unit balls inside the harmonic region $v=V$ at the center by the mean value property. Enlarging the constant in the layer and extending $L$ as a constant on the missing bounded interval, we have
\[
 \begin{split}
 &\operatorname{supp} f\subset\{|s|\le C L(|y|)\},\qquad
 v=0\ \text{if }s<-C L(|y|),\\
 &|\partial^\gamma v|+|\partial^\gamma f|\le C_\gamma e^{-c A(|y|)}
 \quad\text{for large }|y| .
 \end{split}                                               \tag{16}
\]
The derivative bounds follow by differentiating the kernel. The comparisons over unit balls follow from (1), (14). In particular $L(R)\le C R^{1/10}$ and $A(R)\ge c R^{9/10}$ for large $R$.

### 5.1. Cancellation at both signs

For a unit vector $\omega\in\mathbb R^{d-1}$ and real $b$ consider
\[
 G_\omega(b)=\int f(x',s)\exp(-ib\omega\cdot x'-b s)\,dx'\,ds .
\]
For $b>0$ this vanishes. The exponential is harmonic, and integration by parts against $-\Delta v$ is valid by radial cutoffs at infinity. At negative heights in the support of $v$ the possible growth $e^{CbL(R)}$ is absorbed by (16). At positive heights there is no growth.

In fact $G_\omega=0$ on the entire real axis. Here are details of the quasianalytic step. On every bounded $b$-interval, (16) on the support of $f$ gives
\[
 |G_\omega^{(n)}(b)|\le C_I M_n,\qquad
 M_n=\sup_{R\ge R_0}R^n e^{-c_0 A(R)}                     \tag{17}
\]
for a sufficiently small $c_0>0$. Indeed $|-i\omega\cdot x'-s|\le R$ and the remaining exponential is integrable. The bounded region is covered by increasing $C_I$. The positive sequence $M_n$ is log convex as a supremum of exponentials in $n$. If $R_n$ maximizes the expression, then for large $n$ it is interior and $n=c_0R_n A'(R_n)$, so
\[
 \mu_n:=M_n/M_{n-1}\le R_n\le A^{-1}(C n).
\]
The decreasing-function integral test gives $\sum 1/\mu_n=\infty$, since after the substitution $u=A(R)$,
\[
 \int^\infty\frac{du}{A^{-1}(u)}
 =\int^\infty\frac{A'(R)}{R}\,dR
 \ \ge\ \tfrac9{10}\int^\infty \frac{dR}{R L(R)} .
\]

For completeness, the needed one-dimensional quasianalyticity argument follows. Divide by the constant in (17) and call the function $g$. Then
$B(b)=\sup_{j\ge0}|g^{(j)}(b)|/(e^j M_j)$ is continuous by the uniform tail bound $e^{-j}$. For any integer $q\ge1$, Taylor expansion through order $q-j-1$ with the order $q-j$ remainder for $j<q$ gives
\[
 B(y)\le\max\{B(x),e^{-q}\}\exp(e\mu_q|y-x|).
\]
Indeed $M_{j+i}/M_j\le\mu_q^i$ for $j+i\le q$, and the remainder uses $|g^{(q)}|\le M_q$. For $j\ge q$ use the tail bound. If $B$ rose from zero to a positive value on a segment, the first successive crossings of levels $e^{-q}$ to $e^{1-q}$ would require disjoint lengths at least $1/(e\mu_q)$ for every sufficiently large $q$. This is impossible. Since $G_\omega$ vanishes on the positive ray, this proves the assertion on arbitrary bounded intervals containing a positive point. This is the log-convex case of the [quasianalyticity criterion, Theorem 5.4](https://arxiv.org/pdf/1311.2175#page=22).

With hats denoting Fourier transform in $x'$ only, take $b=-|\xi|$ and $\omega=-\xi/|\xi|$. We obtain the second sign
\[
 \int_{\mathbb R} e^{|\xi|s}\widehat f(\xi,s)\,ds=0
 \qquad(\xi\ne0).                                        \tag{18}
\]
The sign matters because integration by parts at positive heights would not directly justify (18).

### 5.2. The two frequency ranges

For $s$ large on the support of $f$, (16) implies $|y|\ge c s^{10}$. Splitting the decay exponential into two equal factors, one for integration over $x'$ and the other for this lower bound, gives
\[
 \|\widehat f(\cdot,s)\|_\infty+\|\widehat f(\cdot,s)\|_2
 \le C e^{-c s^9}.
\]
Both norms are also integrable in $s$ over the full line. For $k=|\xi|>0$ the decaying solution of the transformed equation at height $t$ is
\[
 \widehat v(\xi,t)=\frac1{2k}\int_{\mathbb R} e^{-k|t-s|}\widehat f(\xi,s)\,ds.
\]
Subtract $e^{-kt}/(2k)$ times (18), obtaining
\[
 \widehat v(\xi,t)=-\int_t^\infty\frac{\sinh(k(s-t))}{k}\widehat f(\xi,s)\,ds .
                                                               \tag{19}
\]
For $t$ large and $0<k\le t^3$, the kernel in absolute value is at most $(s-t)e^{t^3(s-t)}$ and $t^3(s-t)\le s^4$ for $s\ge t$. Thus $|\widehat v|\le C e^{-c' t^9}$ uniformly, including the limit at $k=0$. The $L^2$ cost of the frequency ball is polynomial.

For $k>t^3$ use the original decaying kernel. On $s\le t/2$ it is at most $e^{-t^4/2}/(2t^3)$, and on $s>t/2$ use the bound $1/(2t^3)$ and the tail of $\|\widehat f(\cdot,s)\|_2$. The triangle inequality in $L^2$ and Plancherel give
\[
 \|v(\cdot,t)\|_2\le C e^{-c t^4}.                        \tag{20}
\]

### 5.3. Propagation back from infinity

For large $T$ the ball $B(Te_d,7T/8)$ and its unit enlargement lie entirely in the harmonic region of $V$ since $L(R)=O(R^{1/10})$. Thus $v=V$ there. Write $b(T)$ for the root mean square of $v$ on $B(Te_d,T/4)$. Equation (20) gives $b(T)\le C e^{-cT^4}$. The ball $B((T/2)e_d,T/8)$ lies in $B(Te_d,5T/8)$. Log convexity of the harmonic ball root mean square in log radius, at radii $(2,5,7)T/8$, yields
\[
 b(T/2)\le C_d' b(T)^\eta,\qquad
 \eta=\frac{\log(7/5)}{\log(7/2)}>\frac14 .               \tag{21}
\]
Here the constant absorbs the root volume ratio $5^{d/2}$ and a uniform upper bound for $v$ on the outer balls. For log convexity, the squared mean is a sum of nonnegative multiples of $r^{2j}$ by orthogonality of the homogeneous harmonic expansion, so Hölder suffices. The strict inequality follows from $(7/5)^4>7/2$. Starting at $T=2^n T_0$ and iterating $n$ times gives a bounded constant times $\exp(-c (16\eta)^n T_0^4)$ at $T_0$, since $\sum_{j\ge0}\eta^j<\infty$. Thus $b(T_0)=0$. Inverting the resulting open zero ball and using interior uniqueness proves Theorem A.

## 6. From a flux zero set to geometric classes

The density lemma [arXiv:2004.10721, Lemma 4.3 and Appendix C](https://arxiv.org/pdf/2004.10721#page=20) is the external boundary PDE input. In a Lipschitz domain, for a nontrivial harmonic function continuous up to an open zero patch, at a surface density point $p$ of a positive-measure set there with zero normal derivative it gives
\[
 \frac{\int_{B_r(p)\cap\Omega}|h|}
      {\int_{B_{6r}(p)\cap\Omega}|h|}\ \longrightarrow 0.
\]
This step does not require small Lipschitz constant. If continuity on the whole closure is desired, restrict first to a bounded smaller Lipschitz graph cylinder whose closure meets the original boundary only in the patch. It can be formed over a small base cube with a flat top above the graph. Its sides meet the bottom transversely in Lipschitz charts, as can also be seen by choosing an inward direction pointing into the base and sufficiently steeply up. The new boundary agrees near $p$, and nontriviality is retained by interior uniqueness.

For any $N$, eventually the ratio is at most $6^{-N-d}$. Iteration and the mean inequality for the subharmonic zero extension of $|h|$ give $M_p(r/2)=O_N(r^N)$. Theorem A contradicts nontriviality when (2) holds there. The surface differentiation theorem gives the almost-everywhere version.

### 6.1. A condition on the distributional Laplacian of the graph

The pointwise condition can be obtained from the **base-variable** Laplacian of the Lipschitz graph function $\varphi$ alone. We prove the following sufficient conditions locally on charts.

* For $m=2$, $\Delta\varphi$ is a locally finite signed Radon measure. In particular this holds for $\nabla\varphi\in BV_{\rm loc}$.
* For $m>2$, $\Delta\varphi=f$ distributionally, with $p=m/2$ and
\[
 \frac{|f|^p}{\log(e+|f|)\,[\log\log(e^e+|f|)]^p}
       \in L^1_{\rm loc}.                                 \tag{22}
\]
This includes $f\in L^{p,\infty}_{\rm loc}$ (weak $L^p$), hence in particular the stated $W^{2,p}_{\rm loc}$ class. Indeed on a compact set where the distribution function is bounded by $C t^{-p}$, summing the contributions of $2^j\le |f|<2^{j+1}$ for $j\ge3$ costs at most $C'\sum_{j\ge3}1/(j(\log j)^p)<\infty$.

Localize $\Delta\varphi$ with a compactly supported cutoff equal to one near the base point and denote the resulting measure by $\mu$. In (22) the density is locally integrable since $p>1$. Locally $\varphi=H+\Gamma*\mu$ in distributions, where $\Delta\Gamma=\delta_0$ in $\mathbb R^m$ and $H$ is harmonic by the distributional regularity of the Laplacian. Here $\Gamma$ is a dimensional multiple of $\log|x|$ for $m=2$ or $|x|^{2-m}$ otherwise. We may work on countably many fixed smaller chart balls so the cutoffs are chosen in advance.

At almost every base point $x$ we have, for all small $s$,
\[
 |\mu|(B_s(x))\le C_x s^m,
\]
by differentiation of finite measures, and in dimensions $m>2$ the integral of (22) over $B_s(x)$ is also at most $C_xs^m$. Fix such a point. Define
\[
 b=\nabla H(x)+\int\nabla\Gamma(x-z)\,d\mu(z).
\]
This is absolutely convergent since $|\nabla\Gamma(w)|\le C|w|^{1-m}$ and dyadic shells of radii $\le 4r$ about $x$ contribute in total at most $C_xr$.

Smooth the representation with a fixed smooth radial probability kernel supported in a ball of radius $\epsilon=r^2$ by dilation. On $B_r(x)$ this changes $\varphi$ by at most $C r^2$, preserves $H$, and replaces $\Gamma$ by $\Gamma_\epsilon$, equal to $\Gamma$ for $|w|>\epsilon$ by harmonicity. For $y\in B_r(x)$ compare smoothed values at $y,x$, subtracting $b\cdot(y-x)$. The smooth part costs $O_x(r^2)$. On $|z-x|>4r$, Taylor's estimate for the kernel costs at most $C r^2 |z-x|^{-m}$. Its integral is $O_x(r^2\log(e/r))$ by summing shells up to a fixed radius and using finiteness farther out. For $|z-x|\le4r$ the subtracted linear term costs at most $C_x r^2$ by the gradient bound above.

It remains to bound the near potential uniformly at $y\in B_r(x)$, including $y=x$. For $m=2$ the smoothed logarithm is bounded there by $C\log(e/\epsilon)$ in absolute value, giving $O_x(r^2\log(e/r))$. For $m>2$ we have
\[
 |\Gamma_\epsilon(y-z)|\le C (|y-z|+\epsilon)^{2-m}.
\]
Both smoothed kernel bounds follow by scaling for $|y-z|\le2\epsilon$ and the unsmoothed formulas outside. Put $p'=m/(m-2)$ and $J=\log(e/r)$. The $L^{p'}(B_{4r}(x))$ norm in $z$ of this last majorant is at most $C J^{1/p'}$, since the power at the endpoint is $-m$.

Choose a fixed $B>0$ with $B(p-1)/2\ge m-2$. Where $|f|\le r^{-B}$ in $B_{4r}(x)$, (22) gives the truncated $L^p$ norm at most
\[
 C_x r^{m/p}J^{1/p}\log(eJ).
\]
Hölder therefore bounds this contribution by $C_x r^2 J\log(eJ)$. Where $|f|>r^{-B}$, the integrand in (22) dominates $|f|^{1+(p-1)/2}$ for sufficiently small $r$. The $L^1$ mass there is at most $C_x r^{m+B(p-1)/2}$. Multiplication by the supremum bound $C r^{-2(m-2)}$ costs at most $C_x r^2$ in total.

Thus in every case
\[
 \sup_{y\in B_r(x)}|\varphi(y)-\varphi(x)-b\cdot(y-x)|
 \le C_x r^2 J\log(eJ).                                  \tag{23}
\]
In an ambient ball the sign of the height above the affine graph determines membership whenever that height exceeds the error in absolute value. Rotation therefore gives (2) with $L(R)=\log R\log\log R$ on a sufficiently late ray, increasing $K$ if needed. The graph map preserves null sets in both directions. This proves Theorem B including the stated extensions.

## 7. A patch with no small-slope or quasiconvex neighborhood on a large set

Here is a construction for every $m\ge2$. In a unit base cube choose open balls with pairwise disjoint closures, compactly contained in the cube, with dense union and radii $\rho_j\le 2^{-j-5}$, reducing the bound further if needed so the total volume is below $1/2$. For example visit a countable basis, placing a new closed ball in the basis element whenever the element misses the previous open balls. Finitely many previous spheres cannot fill an open set.

Take a fixed radial smooth function $\psi$ supported in $B_{1/2}^m$, nonnegative with $\psi(0)=1$, and decreasing with radial derivative $-1$ at some radius in $(0,1/2)$ (choose a smooth plateau then a drop). Put
\[
 \varphi(y)=\sum_j M\rho_j\,\psi((y-c_j)/\rho_j)
\]
for any fixed large $M$, with $c_j$ the centers. The gradient is bounded by $M\|\nabla\psi\|_\infty$ almost everywhere, and the sum is Lipschitz by the uniform limit of the finite sums with this bound. The $m/2$ powers of the Hessian norms sum to $C M^{m/2}\sum_j\rho_j^{m/2}<\infty$, so this is a $W^{2,m/2}$ example. Take a bounded graph cylinder above it with top higher than all peaks and take the open bottom as $U$ away from the sides.

On the complement of the closed balls, a set of positive base measure, every neighborhood contains entire bumps of arbitrarily small radii. Indeed one may first avoid any finite list of closed balls, then use density and the radii tending to zero, or take a sequence of points in distinct balls converging to the given point. On opposite flanks of each bump are normals proportional to $(\pm M e_1,-1)$, of mutual angle $2\arctan M$. In a graph chart of slope $\tau$ any two oriented normals at smooth points make angle at most $2\arctan\tau$. Thus even after rotation the local slope cannot be made small there.

At the top of each bump the domain also fails a uniform asymptotic supporting half-space condition at scale comparable to $\rho_j$. In units of $\rho_j$ about the peak, closure points include $(0,1)$ and $(\pm e_i,-M)$ for all $i=1,\ldots,m$. Their convex hull contains a ball centered at zero of radius $c(m,M)>0$, since the base cross-polytope contains zero in its relative interior and the apex lies strictly above zero. In a ball of radius $(M+3)\rho_j$ no half-space through the peak can contain the domain up to an error $o(\rho_j)$ uniformly in $j$. This violates the vanishing uniform error in the [quasiconvexity hypothesis, Definition 1.2](https://arxiv.org/pdf/2405.05044#page=3) in every such neighborhood. Theorem B still applies, including for a hypothetical flux zero set concentrated on this residual part of the graph.

## 8. Exact remaining gap

A general Lipschitz graph is differentiable almost everywhere, which gives a slab of height $o(r)$ at such points. It need not give (2). Estimate (9) permits a weight only up to a constant times the reciprocal angular width. For example a bound $O(r^{1+\alpha})$ at just one point, with $0<\alpha<1$, gives exponential decay with exponent of order $R^\alpha$ after inversion by (3). The corresponding moment bounds alone would give a convergent quasianalyticity test, and the layer may also be too wide for the weighted integrals. This proof gives no contradiction in that generality. It neither excludes every positive-measure zero flux set in arbitrary Lipschitz domains nor constructs a counterexample.

The computations in `verify_all.py` audit identities and estimates used above. The analytic argument, including the density lemma, is a mathematical proof offered for review. No machine-checked proof of the problem's full scope is claimed.
