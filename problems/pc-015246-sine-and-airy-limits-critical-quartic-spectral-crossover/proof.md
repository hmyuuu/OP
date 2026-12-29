# The two inner edges of the critical quartic process at $\beta=2$

**PC-015246 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Consider the quartic ensemble in [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015246/), with weight
$\exp[-n\sum_i(\lambda_i^4/4-c\lambda_i^2)]$ times the squared Vandermonde, $c=1+s/(2n^{2/3})$. Throughout, **$\beta=2$**. We first take $n\to\infty$ at fixed $s$ in the variable $\xi=n^{1/3}\lambda$. Write $\Pi_s$ for this limiting process. We obtain its existence from the unitary double-scaling theorem.

Set $a=2^{1/3}$, $A=\operatorname{Ai}$, $B=A'$ and write
$$
 K(y,v)=\frac{A(y)B(v)-B(y)A(v)}{y-v}
       =\int_0^\infty A(y+r)A(v+r)\,dr .
$$
All removable diagonal values are filled in by continuity. The integral identity follows by the Airy equation and decay. Write $\mathcal A$ for the determinantal process with kernel $K$, and
$F_2(b)=\Pr\{\mathcal A((b,\infty))=0\}$. We use the variation norm of a signed measure, $\|\mu\|=\sup_{|h|\le1}|\int h\,d\mu|$.

**Theorem 1 (bulk).** As $s=-L\to-\infty$, the image under $u=L\xi/(2\pi)$ converges locally in total variation to unit-density $\mathrm{Sine}_2$. On any fixed bounded window its law has an asymptotic expansion to every order in $L^{-3}$. The correlation kernel, with a uniform exponentially small error $O(e^{-c_0 L^{3/2}})$ on that window for some $c_0>0$, is
$$
 \frac{\sin(\theta_L(u)-\theta_L(v))}{\pi(u-v)},
 \qquad \theta_L(u)=\pi u+\frac{8\pi^3u^3}{3L^3}. \tag{1}
$$

**Theorem 2 (two edges).** For $s>0$ put $T=s/a^2$. Separate the points of $\Pi_s$ by sign and on each side use
$$
 y=a\sqrt s\,(\sqrt s-|\xi|).
$$
Denote the positive and negative images by $Y_+,Y_-$. For any fixed $b,d\in\mathbb R$, their joint law $P_T^{b,d}$ on $[b,\infty)\sqcup[d,\infty)$ has an expansion to arbitrary order in $T^{-1}$ in variation norm, with leading term $\mathcal A_b\otimes\mathcal A_d$. Here $\mathcal A_b$ denotes the law of the restriction of $\mathcal A$ to $[b,\infty)$. In particular the two limiting processes are independent. Write $P_T^b,P_T^d$ for the respective marginal laws and set
$$
 \nu_b=\left.\frac{d}{dr}\right|_{r=0}
    \operatorname{Law}\!\left((\mathcal A-r)|_{[b,\infty)}\right).
$$
The derivative exists in variation norm, and the first term measuring dependence is
$$
 P_T^{b,d}-P_T^b\otimes P_T^d
     =-\frac{1}{4T}\nu_b\otimes\nu_d+O_{\rm var}(T^{-2}). \tag{2}
$$
Consequently the leading term holds simultaneously for all pairs of observables of absolute value at most one. The rate in (2) is sharp. At every positive order the kernel corrections generating the law expansion have finite rank, with factors that are polynomials times $A$ and $B$.

**Corollary (points closest to zero).** Put $D_T(b)=\Pr\{\sup Y_+\le b\}$, with $\sup\varnothing=-\infty$. Uniformly for $b,d$ in compact sets,
$$
\begin{aligned}
 D_T(b)&=F_2(b)+\frac1T\left(\frac{F_2''(b)}8-\frac{b^2 F_2'(b)}4\right)+O(T^{-2}),\\
 \Pr\{\sup Y_+\le b,\ \sup Y_-\le d\}
   &=D_T(b)D_T(d)-\frac{F_2'(b)F_2'(d)}{4T}+O(T^{-2}). \tag{3}
\end{aligned}
$$
The same marginal formula holds on the negative side. The sign is for two events both excluding points toward the gap.

In the question's coordinate $-y$ at the right edge, and its mirror at the left, the limit is the increasing spectrum of the Dirichlet stochastic Airy operator with noise coefficient $\sqrt2$. Indeed, the Gaussian unitary upper edge in the convention of [RRV, Theorem 1.1] has descending limit $\mathcal A$ by the Hermite kernel limit (see [G], the diagonal block convergence on half-lines, with Gaussian variables multiplied by $\sqrt 2$ to pass from weight $e^{-x^2}$ to $e^{-x^2/2}$). The theorem of [RRV] identifies its negatives with that spectrum. The analogous Gaussian bulk identification follows from [VV] with the intensity rescaled to one and the unitary sine-kernel limit [CK, (1.5)–(1.6)]. For each compact window at either edge the opposite sign of $\xi$ is eventually outside it. Thus the two theorems imply the requested vague convergence in law in both regimes for this value of $\beta$.

**Scope and method.** The first limit uses [CK]. The new analysis is of the moving windows in its limiting kernel, especially the joint expansion (2) and the corrections (3). The fixed-deformation large-gap formula of [XD, Theorem 5 and Remark 7] does not give the required moving, possibly asymmetric thresholds. The rank-one interaction has a precedent for the outermost GUE points [G]. Here the two edges come from a single Painlevé II process. We derive their interaction by following a parabola in the two variables of the Lax system, starting inside the gap. No uniform-in-$s$ estimate at finite $n$ or conjectural stochastic Dirac description is used. The case $\beta\ne2$ remains open in this work.

## 2. From factorial densities to laws

We give the analytic estimate used throughout. Let $E$ be a window or disjoint union of windows with Lebesgue measure, and $W>0$ with $\int_E W^2<\infty$. Measure a kernel $M$ by $\sup |M(y,v)|/[W(y)W(v)]$, including the diagonal. If this norm is at most $C$, then
$$
 |\rho_m(z_1,\ldots,z_m)|=\left|\det[M(z_i,z_j)]_{i,j=1}^m\right|
 \le m^{m/2}C^m\prod_i W(z_i)^2. \tag{4}
$$
This follows by factoring the weights from rows and columns and using Hadamard's inequality. For a finite point process with these factorial densities its law evaluated at any bounded measurable $H$ is
$$
 \mathscr P(M)[H]=\sum_{m\ge0}\frac1{m!}
 \int_{E^m}\rho_m(\mathbf z)
 \sum_{S\subseteq\{1,\ldots,m\}}(-1)^{m-|S|}
     H\left(\sum_{i\in S}\delta_{z_i}\right)d\mathbf z . \tag{5}
$$
Indeed for a given finite configuration, sum the inner differences over all its subsets and use inclusion-exclusion. The factorial moment formula and (4) justify expectation, since $\sum m^{m/2}(2C\int W^2)^m/m!$ converges (the empty term is one). Finite expected count already implies finiteness almost surely.

Each term defines a signed or complex measure even for a general kernel. The sum is an entire map in kernel norm with values in measures in variation norm. For example each homogeneous polynomial is continuous by row multilinearity and (4), and the series converges uniformly on every ball. Thus bounded kernel errors of size $\delta$ give $O(\delta)$ errors on bounded balls, by expanding one row at a time. Finite-order power expansions pass through (5) with the same remainder order, by Taylor expansion on a ball or the same multilinearity. For a block diagonal kernel (5) factors as a tensor product, by splitting the variables between the two components.

On bounded windows, uniform convergence of kernels of determinantal point processes therefore implies convergence of their laws in variation. The resulting probability laws are consistent on increasing windows and give a locally finite process by restriction and extension. Their factorial densities are the limiting determinants, for example by (4) and uniform exponential moments of local counts. This also gives vague convergence by the compactly supported Laplace functionals.

## 3. Exact unitary input and its normalization

Change variables $\lambda=\sqrt c\,z_0$ for all sufficiently large $n$. The potential becomes $V(z_0)=z_0^4/4-z_0^2$ with multiplier $N=nc^2$, and $n^{2/3}(n/N-1)\to-s$. The critical density is $z_0^2\sqrt{4-z_0^2}/(2\pi)$ on $[-2,2]$ [CK, §1]. Its second derivative at zero is $2/\pi$, and the arcsine density of the interval there is $1/(2\pi)$. The growth, analyticity and quadratic-zero hypotheses of [CK, Theorem 2.1] hold. The constant in its (2.4) is $1/4$ and the deformation in (2.5) is $t=-s/a$. Since $\sqrt c\to1$, local uniform convergence in that theorem and §2 identify $\Pi_s$ with the following kernel in the variable $z=\xi/a^2$ (with respect to $dz$)
$$
 {\cal K}_t(z,z')=\frac{\det[\Phi(z,t),\Phi(z',t)]}{\pi(z-z')}. \tag{6}
$$
The multiplier $N$ here is just a positive real weight parameter. In a new coordinate we always include the square roots of the absolute Jacobians in the two arguments.

We use the real form [CK, (1.13)–(1.16)]. Define
$$
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 Z=\operatorname{diag}(1,-1),\quad
 X=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
With $q''=tq+2q^3$ the Hastings–McLeod solution $q(t)\sim A(t)$ at $+\infty$, the real column $\Phi$ obeys
$$
 \Phi_z=[4zq Z+(4z^2+t+2q^2)J+2q' X]\Phi,\qquad
 \Phi_t=(qZ+zJ)\Phi . \tag{7}
$$
Its first component is even in $z$, the second odd. Its norm tends to one as $z\to+\infty$ for each fixed $t$ by [CK]. We may change the common sign in (6).

We justify the constant at the origin. By parity and the $t$ equation,
$\Phi(0,t)=(C\exp(-\int_t^\infty q),0)^{\mathsf t}$ for a nonzero constant $C$, chosen positive. At $+\infty$, $q,q'$ decay exponentially in $t^{3/2}$ by the Airy asymptotic and integration of $q''=tq+2q^3$ (the derivative limit must be zero). For fixed $z$, rotation by $\exp[-J(4z^3/3+tz)]$ in the $z$ equation leaves a perturbation of norm at most $4|zq|+2q^2+2|q'|$. Integrating on the fixed interval between $0$ and $z$ gives $\|\Phi(z,t)\|\to C$ as $t\to+\infty$. Meanwhile $|\partial_t\log\|\Phi(z,t)\||\le |q(t)|$ for every $z$. Hence at every fixed $t$ the norm lies between $C\exp(\pm\int_t^\infty |q|)$. Take $z\to+\infty$, then $t\to+\infty$, to obtain $C=1$.

For $s=-L$, $z=2\pi u/(a^2L)$, $t=L/a$. The same rotation estimate, now on bounded $u$ intervals, gives
$\Phi=(\cos\theta_L,-\sin\theta_L)^{\mathsf t}+O(e^{-c_0 L^{3/2}})$ in $C^1$ in $u$, reducing $c_0$ if necessary. Indeed $\partial_u\theta_L$ is bounded there and the rotated error equation has exponentially small coefficients. Substitute into (6). The determinant error vanishes on the diagonal, so the mean value theorem controls its divided difference. This proves (1), including the diagonal. Taylor expansion in $L^{-3}$ and (5) prove Theorem 1.

## 4. Transport from the gap center

Write $p(U)=a q(-aU)$. Then $p''=2(p^2-U)p$, and with $H(U)=p(U)^2-U$ one has, as $U\to+\infty$,
$$
 p(U)=\sqrt U\left(1-\frac1{16U^3}+O(U^{-6})\right),\quad
 p'(U)=\frac1{2\sqrt U}+O(U^{-7/2}),\qquad
 H(U)=-\frac1{8U^2}+O(U^{-5}). \tag{8}
$$
Here and below a prime on $p$ means differentiation in its own argument. We detail why expansions to any fixed order are available. The leading equivalent $p\sim\sqrt U$ follows from [BD, (11)]. Seek $P_N=\sqrt U\sum_{j=0}^N c_jU^{-3j}$, $c_0=1$. For $j\ge1$, equate
$$
 (1/2-3(j-1))(-1/2-3(j-1))c_{j-1}
  =4c_j+2\!\!\sum_{\substack{k+\ell+m=j\\0\le k,\ell,m<j}} c_kc_\ell c_m. \tag{9}
$$
The residual $R=P_N''-2(P_N^2-U)P_N$ is $O(U^{3/2-3(N+1)})$. For $e=p-P_N$,
$$
 -e''+V e=R,\qquad V=2(p^2+pP_N+P_N^2-U)\sim4U .
$$
On a sufficiently far half-line $C U^{1/2-3(N+1)}$ is a positive supersolution for $|R|$ and dominates $|e|$ at the finite endpoint for $C$ large. Adding $\epsilon U$ gives domination also at infinity because $e=o(\sqrt U)$. Apply the elementary maximum principle to both signs and let $\epsilon\downarrow0$. This proves $e=O(U^{1/2-3(N+1)})$. The differential equation gives $e''=O(U^{3/2-3(N+1)})$, which is integrable, and $e'\to0$. Applying this last bound one truncation further and integrating from infinity proves the termwise first derivative expansion at order $N$. The equation itself then gives the second derivative expansion to arbitrary order. In particular (8) and the differentiated bounds used below follow with remainders.

For $w\ge0$ follow the curve
$$
 z=w/a,\qquad t=-a(w^2+x),\qquad U=w^2+x .
$$
Write $F=(\Phi_1-\Phi_2)/\sqrt2$, $G=(\Phi_1+\Phi_2)/\sqrt2$ on this curve. This rotation has determinant one. The terms containing $4zq$ and $4z^2$ in (7) cancel against the motion of $t$. The two exact systems, with $p,p',H$ evaluated at $U$, are
$$
 \begin{array}{ll}
 F_w=p' F+H G,& G_w=-H F-p'G,\\
 F_x=-(p+w)G,& G_x=-(p-w)F .
 \end{array} \tag{10}
$$
The first row holds at fixed $x$ and the second at fixed $w$. In particular, for $w>0$ put
$$
 f=\frac{F}{\sqrt{2\pi w}},\qquad g=-\sqrt{\frac{2w}{\pi}}\,G,\qquad
 V_*=(f,g)^{\mathsf t}.
$$
Then
$$
 \partial_w V_*=M V_*,\quad
 M=\begin{pmatrix}
 p'-1/(2w)&-H/(2w)\\
 2wH&-p'+1/(2w)
 \end{pmatrix},\qquad
 f_x=\frac{p+w}{2w}g,\quad g_x=2w(p-w)f. \tag{11}
$$
By (8), $M=O(w^{-3})$ for large $w$ locally uniformly in $x$. Integrating (11) from a fixed positive $w$ and using Gronwall gives boundedness and a locally uniform limit $V_\infty(x)$ as $w\to\infty$. The $x$ equations give locally uniform convergence of the derivatives to $(g_\infty, x f_\infty)^{\mathsf t}$. Thus $f_\infty''=x f_\infty$. The choice of the solution, including its amplitude, matters for the kernel.

At $w=0$, §3 and [BD, Corollary 1.2, (14)] give
$$
 F(0,x)=G(0,x)=\frac1{\sqrt2}\exp\!\left(-\int_{-ax}^\infty q(t)\,dt\right)
   =\frac12 e^{-2x^{3/2}/3}(1+O(x^{-3/2})) \quad(x\to+\infty). \tag{12}
$$
Indeed the regularized total integral contributes $(\log 2)/2$, the square-root part contributes $2x^{3/2}/3$, and the subtracted tail is $O(x^{-3/2})$ by (8).

For large $x>0$ let
$$
 j(w,x)=\tfrac12\operatorname{arsinh}(w/\sqrt x),\qquad
 e^{2j}=(w+\sqrt{w^2+x})/\sqrt x .
$$
The column $(e^{-j}F,e^jG)^{\mathsf t}$ has coefficient matrix with diagonal entries $\pm(p'-1/(2\sqrt U))$ and off-diagonal entries $H e^{-2j},-H e^{2j}$. Its norm integrates over $0\le w<\infty$ to $O(x^{-3/2})$, since the entries are bounded by a constant times
$U^{-7/2}+U^{-2}(1+w/\sqrt x)$. Substitute $w=\sqrt x\,r$ to see the bound. By the integral equation both components equal $F(0,x)(1+O(x^{-3/2}))$ uniformly in $w$. As $w\to\infty$ we have $e^j/\sqrt{2w}\to x^{-1/4}$. Hence
$$
 f_\infty(x)=\frac{e^{-2x^{3/2}/3}}{2\sqrt\pi\,x^{1/4}}
       (1+O(x^{-3/2})).
$$
The decaying Airy solution with this normalization is unique [Ai]. We have proved
$$
 V_\infty=(A,B)^{\mathsf t}. \tag{13}
$$
We retain the bound, uniform in $w\ge0$ for large $x$,
$$
 |F|\le C e^j e^{-2x^{3/2}/3},\qquad
 |G|\le C e^{-j}e^{-2x^{3/2}/3}. \tag{14}
$$

## 5. Expansion with a uniform remainder

We record the details needed to pass from (13) to an expansion on a whole half-line. Throughout, $x_+=\max(x,0)$, and the constants may depend on a fixed lower bound for $x$ and the truncation order. In estimates $P$ denotes a polynomial with nonnegative coefficients which can change at each occurrence.

For $w$ large and $x$ between a fixed lower bound and $w^2$, expansion of (11) gives
$$
 M=\sum_{j=1}^N M_j(x)w^{-2j-1}
    +O\!\left(P(x_+)w^{-2N-3}\right),\qquad
 M_1=\begin{pmatrix}-x/4&0\\-1/4&x/4\end{pmatrix}. \tag{15}
$$
The entries of $M_j$ are polynomials. The error bound holds also after one $x$ derivative. To see this, use (9) to any required order and Taylor expand the powers of $1+x/w^2$ on $[1/2,2]$. The derivative remainders follow by the derivative estimates after (9). The zeroth-order bound for $M$ and $\partial_x M$ may be taken to be $C(1+x_+)w^{-3}$ by (8) and the mean value theorem.

Define $V_0=(A,B)^{\mathsf t}$ and
$$
 V_j=-\frac{1}{2j}\sum_{k=1}^j M_k V_{j-k}.
 \tag{16}
$$
We claim
$$
 V_*=\sum_{j=0}^N w^{-2j}V_j(x)
  +O\!\left(w^{-2N-2} P(x_+)e^{-2x_+^{3/2}/3}\right). \tag{17}
$$
The same estimate holds for the $x$ derivative of the error, and its $w$ derivative gains $w^{-1}$. Indeed the $V_j$ and their derivatives are polynomial combinations of $A,B$, with the indicated decay by [Ai]. Substitution of the finite sum into (11) leaves residual bounded by $w^{-2N-3}P(x_+)e^{-2x_+^{3/2}/3}$, also after one $x$ derivative. The error vanishes at infinity by (13). Integrate its inhomogeneous linear equation backwards from infinity at fixed $x$. On the entire integration ray $r\ge w$ the expansion is valid and $\int_w^\infty\|M(r,x)\|dr\le C(1+x_+)/w^2$ is bounded. The variation of constants bound gives (17). For the differentiated equation the extra forcing is $(\partial_x M)$ times the error and the derivative at infinity is known from (11)–(13). The $w$ derivative bound follows directly from the equation. This also proves (17) for order zero. In particular,
$$
 V_1=\tfrac18(xA,\ A-xB)^{\mathsf t}. \tag{18}
$$

Return to fixed $t=-aT$. For $0\le w=|\xi|/a$ we have
$$
 y=2\sqrt T(\sqrt T-w),\qquad
 w=w_y=\sqrt T(1-y/(2T)),\qquad x=x_y=T-w_y^2=y-y^2/(4T).
 \tag{19}
$$
For $y\le2T$ define
$$
 h(y)=F(w_y,x_y)/\sqrt{2\pi\sqrt T},\qquad
 k(y)=-\sqrt{2\sqrt T/\pi}\,G(w_y,x_y).
$$
Equivalently $h=\sqrt{w_y/\sqrt T}\,f$, $k=\sqrt{\sqrt T/w_y}\,g$ for $w_y>0$. Parity in §3 interchanges $F,G$ under reflection. Thus the two diagonal blocks of the joint kernel in the $y$ variable are restrictions of $D$, and the two off-diagonal blocks are restrictions of $C$ and its transpose, where
$$
 \begin{aligned}
 D(y,v)&=\frac{h(y)k(v)-k(y)h(v)}{y-v},\\
 C(y,v)&=\frac{h(y)h(v)-k(y)k(v)/(4T)}
                {2\sqrt T(1-(y+v)/(4T))}.
 \end{aligned} \tag{20}
$$
In fact the cross determinant in (6) is $F(w_y,x_y)F(w_v,x_v)-G(w_y,x_y)G(w_v,x_v)$ and the Jacobian yields denominator $2\pi\sqrt T(w_y+w_v)$. Define kernels to be zero if either argument is at or above $2T$, an irrelevant endpoint of zero mass.

Fix $b_0\le\min(b,d,0)$. On $b_0\le y\le T/2$ we have $w_y\ge3\sqrt T/4$, $x_y\le w_y^2$, and $x_y\ge7y/8$ for $y\ge0$. Equations (17)–(19) give expansions of $h,k$ to order $N$ in $T^{-1}$ with error and first $y$ derivative bounded by
$C_N T^{-N-1}P(y_+)e^{-c y_+^{3/2}}$ for some $c>0$. Indeed the expansions use ordinary Taylor remainders in $y/(2T)$ and in the displacement $-y^2/(4T)$. Throughout the latter segment every Airy derivative is bounded by a polynomial times this exponential. For derivatives of the remainder in (17) use $w_y'=-1/(2\sqrt T)$, $x_y'=1-y/(2T)$. Explicitly,
$$
 \begin{aligned}
 h(y)&=A(y)+T^{-1}\left[-yA(y)/8-y^2B(y)/4\right]+\cdots,\\
 k(y)&=B(y)+T^{-1}\left[(1/8-y^3/4)A(y)+yB(y)/8\right]+\cdots .
 \end{aligned} \tag{21}
$$

It follows that, **in the kernel norm of §2** with $W(y)=e^{-\eta y_+^{3/2}}$ for sufficiently small fixed $\eta>0$,
$$
 \begin{aligned}
 D&=K+\sum_{j=1}^N T^{-j}D_j+O(T^{-N-1}),\\
 C&=\frac{1}{2\sqrt T}\left(A\otimes A+\sum_{j=1}^N T^{-j}C_j\right)
       +O(T^{-N-3/2}).
 \end{aligned} \tag{22}
$$
Here $(u\otimes v)(y,z)=u(y)v(z)$ for functions. The coefficients are obtained by (15)–(21) at fixed arguments. In particular
$$
 D_1(y,v)=\frac{y^2+yv+v^2}{4}A(y)A(v)
  -\frac{y+v}{4}B(y)B(v)
  -\frac{A(y)B(v)+B(y)A(v)}8. \tag{23}
$$

For clarity we verify the norm assertion. In the square with both coordinates at most $T/2$, the geometric expansion in $C$ has denominator bounded away from zero. For $D$ use the separate estimates on the numerator if $|y-v|\ge1$, and otherwise its vanishing on the diagonal and the derivative estimate along the intervening segment. Polynomials and the change of exponential weight over distance at most one are absorbed by decreasing the exponent constant. This also bounds each coefficient on the entire half-line square.

If $T/2\le y<2T$, then $x_y\ge 7T/16$ and $w_y/\sqrt{x_y}$ is bounded. By (14), $h,k$ and their first $y$ derivatives are bounded by a power of $T$ times $e^{-c' T^{3/2}}$ for some $c'>0$. For the derivatives use (10) at $U=T$ without dividing by $w_y$. Thus the diagonal $D(y,y)$ has such a bound. The full kernel is positive semidefinite by its finite-ensemble origin and the locally uniform limit (6). Its entries are bounded by the geometric mean of the respective diagonal values. This handles all pairs with at least one argument in the tail, even where the denominator of $C$ approaches zero. After division by the two weights these bounds still beat every inverse power of $T$, for small enough $\eta$, since $y\le2T$ on the support. The expanded coefficients themselves have exponentially small weighted tails there and beyond $2T$. This proves (22).

**Finite rank at every positive order.** The assertion for the cross block follows immediately by expanding its denominator. For the diagonal block the divided difference needs an additional cancellation. Write the formal series in (17) as $S(w,x)(A(x),B(x))^{\mathsf t}$ by taking the matrix recursion (16) with initial value $I$. Thus $\partial_w S=M S$ formally, with the series for $M$ from (15). Since $\operatorname{tr}M=0$, $\det S=1$ as a formal series, by differentiation and the constant term. The change from the Airy column at $y$ to the one at $x_y$ is also a matrix of determinant one. Indeed its Taylor series is the transition matrix of the traceless system with rows $(0,1)$ and $(x,0)$, initialized at $x=y$. Its coefficients in $T^{-1}$ are polynomials in $y$ by repeated differentiation. The final diagonal rescaling from $f,g$ to $h,k$ has determinant one too.

The product gives a formal matrix $R(y)$ in $T^{-1}$ with polynomial coefficients, constant term $I$, and determinant one, taking $(A(y),B(y))^{\mathsf t}$ to the series for $(h(y),k(y))^{\mathsf t}$. Hence $R(y)^{\mathsf t}J R(v)-J$ vanishes at $v=y$ coefficient by coefficient. Each entry of each polynomial coefficient is divisible by $y-v$. Substitution into (20) leaves every $D_j$, $j\ge1$, a finite sum of separated polynomial multiples of Airy functions and their derivatives. These factors belong to $L^2$ on the half-lines. This proves the stated finite-rank property without assuming that the asymptotic series converges.

## 6. Dependence and the marginal correction

By (22) and (5) we can expand in $\epsilon=T^{-1/2}$. Conjugating the two-component kernel by $\operatorname{diag}(1,-1)$ changes the signs of the off-diagonal blocks without changing any principal determinant. In the truncated power series this is $\epsilon\mapsto-\epsilon$, so only even powers occur in the law. Using (22) through order $N$ gives remainder $O_{\rm var}(T^{-N-1})$ after order $N$. The leading law is the tensor product stated in Theorem 2.

The family $K_r(y,v)=K(y+r,v+r)$ is twice differentiable, indeed smooth, in the weighted kernel norm on each half-line by [Ai] and the integral representation. In particular
$$
 \dot K_0=-A\otimes A,\qquad
 \ddot K_0=-(A\otimes B+B\otimes A). \tag{24}
$$
Thus (5) gives $\nu_b=\mathscr P_b'(K)[-A\otimes A]$, where subscript $b$ specifies the window. The notation $\mathscr P_b'(K)[L]$ means the first variation of the measure in direction $L$.

We compute the order $\epsilon^2$ term left after subtracting the product of the **actual** marginals. Contributions from the diagonal blocks cancel, and only the leading cross blocks matter. For any two square matrices $P,Q$ and columns $u,v$ of the corresponding sizes,
$$
 \det\begin{pmatrix} P&\tau uv^{\mathsf t}\\
                   \tau vu^{\mathsf t}& Q\end{pmatrix}
 =\det P\det Q
   -\tau^2\big(u^{\mathsf t}\operatorname{adj}(P)u\big)
           \big(v^{\mathsf t}\operatorname{adj}(Q)v\big). \tag{25}
$$
This follows by taking a Schur complement for invertible blocks, then polynomial continuity. When a block has size zero the correction is zero. Each adjugate contraction is the negative of the determinant derivative in the direction $-uu^{\mathsf t}$ or $-vv^{\mathsf t}$. Take the blocks of $K$ on the two point lists, the columns of values of $A$, and $\tau=\epsilon/2$. By (24)–(25) the signed factorial-density correction is $-\epsilon^2/4$ times the product of the translation derivatives of the two densities. Splitting the subset sum in (5) over the two components gives the same tensor product of signed laws. In detail, grouping $m$ variables into $i$ and $m-i$ gives factor $1/(i!(m-i)!)$, and each subset is a pair of subsets with the product of their signs. The uniform summability in §2 justifies all coefficient extractions. This proves (2).

The variation rate is sharp. For instance $\nu_b$ evaluated at the empty event is $F_2'(b)>0$ from the Tracy–Widom identity [TW, BD]
$$
 F_2(b)=\exp\left(-\int_b^\infty (r-b)q(r)^2\,dr\right).
$$
This empty-event evaluation on both sides proves the second line of (3).

For the first line decompose (23). Put $\delta(y)=-y^2/4$. Define
$$
 L_\delta(y,v)=
 [\delta(y)\partial_y+\delta(v)\partial_v+
       (\delta'(y)+\delta'(v))/2]K(y,v).
$$
The Airy equation or direct differentiation yields
$$
 D_1=L_\delta+\tfrac18\ddot K_0. \tag{26}
$$
Indeed the derivatives of the denominator and of the Jacobian cancel since $(\delta(y)-\delta(v))/(y-v)=(\delta'(y)+\delta'(v))/2$. Differentiation of the numerator then gives exactly the first two terms of (23).

Let $\mathscr E_b$ denote (5) at the indicator of the empty event. The variation $\mathscr E_b'(K)[L_\delta]$ equals $\delta(b)F_2'(b)$. To see this first multiply $\delta$ by a smooth cutoff equal to one up to $R$ and zero after $2R$, with derivative bounded by $C/R$ for large $R$. Denote the result by $\delta_R$. The pullback of $K$ on $[b,\infty)$ by $y\mapsto y+\lambda\delta_R(y)$, including both square-root Jacobians, has derivative $L_{\delta_R}$ at zero. For small $|\lambda|$ at fixed $R$ the map is increasing onto $[b+\lambda\delta_R(b),\infty)$, so its empty probability is $F_2(b+\lambda\delta_R(b))$. As $R\to\infty$, $L_{\delta_R}\to L_\delta$ in the weighted norm, by exponential decay of $K$ and its derivatives from the Airy integral. This proves the variation formula.

Finally $\mathscr E_b''(K)[\dot K_0,\dot K_0]=0$ because every finite determinant is affine in a rank-one perturbation. Differentiating $\mathscr E_b(K_r)=F_2(b+r)$ twice gives $\mathscr E_b'(K)[\ddot K_0]=F_2''(b)$. Combining (22) and (26) gives the first line of (3). All variation estimates are uniform upon restricting a common pair of half-lines to larger thresholds, which gives the stated compact uniformity. This completes the proof.

## 7. Public references and verification boundary

- [CK] [Universality of the double scaling limit in random matrix models](https://arxiv.org/pdf/math-ph/0501074), §1 and Theorem 2.1. This fixes both the Lax-pair convention and the spatial and deformation constants.
- [BD] [Asymptotics of Tracy–Widom distributions and the total integral of a Painlevé II function](https://arxiv.org/pdf/0704.3636), equations (1)–(4), (8), (11), (14). The total-integral constant is essential in (12).
- [Ai] [DLMF §9.7, Airy asymptotics](https://dlmf.nist.gov/9.7), especially (9.7.5)–(9.7.8).
- [TW] [Level-spacing distributions and the Airy kernel](https://arxiv.org/abs/hep-th/9211141).
- [G] [Asymptotic independence of the extreme eigenvalues of GUE](https://arxiv.org/pdf/0902.3870), especially the Hermite kernel analysis on pp. 4–5.
- [RRV] [Beta ensembles, stochastic Airy spectrum, and a diffusion](https://arxiv.org/pdf/math/0607331), Theorem 1.1 and the boundary condition preceding it.
- [VV] [Continuum limits of random matrices and the Brownian carousel](https://arxiv.org/abs/0712.2000).
- [XD] [Tracy–Widom distributions in critical unitary random matrix ensembles and the coupled Painlevé II system](https://arxiv.org/pdf/1708.06113), Theorem 5 and Remark 7.
- For the general-$\beta$ question and the proposed canonical system see [Oberwolfach Report 24/2026](https://ems.press/content/serial-article-files/54363#page=67). Its candidate is not an assumption of either theorem here.

The accompanying exact-arithmetic program tests the algebraic reductions and coefficient computations. The cited analytic theorems, the estimates establishing convergence and the passage to probability measures are mathematical arguments in this document. No finite computation certifies those limiting steps.

