# Boundary doubling from one scale of small slope and from summable errors in star-shapedness

**PC-4749 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Let $\Omega\subset\mathbb R^d$, $d\ge2$, be a Lipschitz domain (connected), $B$ an open ball centered on $\partial\Omega$ and $h\in C(\overline\Omega)$ a nonzero real harmonic function in $\Omega$ with zero values on $\partial\Omega\cap B$. Write
$$
 H_p(r)=\int_{\Omega\cap B(p,r)}h^2,\qquad
 N_p(r)=\log\frac{H_p(2r)}{H_p(r)},\qquad
 K=\partial\Omega\cap\overline{\tfrac14 B}.
$$
All logs are natural unless a base is displayed. We work locally in $B$. The desired conclusion is
$$
 \sup_{p\in K,\ 0<r<r_*}N_p(r)<\infty
 \tag{1}
$$
for some $r_*>0$. A graph chart of radius $R$ at $p$ means orthonormal coordinates centered at $p$ with $\overline{B(p,R)}\subset B$ and $\Omega\cap B(p,R)=\{x_d>f(x')\}\cap B(p,R)$ for a Lipschitz function $f$ on the horizontal disk $B'_R$ with $f(0)=0$. The slope is $\operatorname{Lip}(f;B'_R)$.

**Theorem A (one scale suffices).** In any dimension put
$$
 Q_p(R)=\log\frac{H_p(R)}{H_p(R/32)}.
$$
If a chart of radius $R$ has slope $\delta$ with
$$
 56\delta\,(d+25+Q_p(R))<1 ,
 \tag{2}
$$
then for $0<r\le R/64$,
$$
 N_p(r)\le16(d+25+Q_p(R)).
 \tag{3}
$$
The small-scale boundedness holds uniformly for centers in a relative neighborhood of $p$, possibly with a smaller starting radius and larger bound. There is no requirement on the rate of flattening at subsequent scales.

**Theorem B (a non-Dini class).** At each $p\in K$ take one chart, let $R_j=2^{-j}R_0$ with $R_0$ the chart radius and let $\delta_j$ be the slope on $B'_{R_j}$ in these fixed coordinates. The chart and $R_0$ can depend on $p$. A sufficient hypothesis for (1) is that at each $p$
$$
 \liminf_{n\to\infty}\ \delta_n
       \exp\left(48\sum_{j=0}^n\delta_j\right)=0 .
 \tag{4}
$$
In particular, it suffices that $\limsup_{n\to\infty} n\delta_n<1/48$ at every point. This includes inverse-logarithmic decay with a small coefficient. Even the series of one-sided errors used below can diverge in this example class.

**Theorem C (rough graphs of arbitrary slope).** A different sufficient condition for (1) is local uniform summability of the positive errors
$$
 E(p,s)=\frac1s\mathop{\mathrm{ess\,sup}}_{|y-a|<s}
  [f(y)-f(a)-\nabla f(y)\cdot(y-a)]_+,\qquad p=(a,f(a)).
 \tag{5}
$$
Precisely, cover $K$ by finitely many compact pieces in graph charts, with a common $r_0>0$ on each piece small enough that the charts apply on $B(p,4r_0)$ and $B'(a,4r_0)$ with margin, and the physical balls have closures inside $B$. Require, on each piece,
$$
 \sup_p\sum_{j\ge0} E(p,4r_0\,2^{-j})<\infty .
 \tag{6}
$$
The supremum is **outside** the sum. In particular, one can add to a convex Lipschitz graph an arbitrary finite-mass superposition of downward absolute values of affine functions with unit slopes. This allows dense reentrant creases. Section 5 gives a quantitative estimate and further examples.

**Theorem D (plane).** In $d=2$, (1) holds on every Lipschitz domain.

These statements concern the actual ball integrals, with no normalization or surface measure substituted. They also exclude infinite-order vanishing in all these classes. Indeed, iterating a uniform bound $N\le M$ gives $H_p(r)\ge c r^{M/\log 2}$ for small $r$, using a positive uniform lower bound at a fixed radius. The function $(p,r)\mapsto H_p(r)$ is continuous for positive local radii by dominated convergence and is positive at boundary and interior centers by interior unique continuation.

### Relation to earlier work

The shifted-center argument of [1, Lemmas 3–4] gives a small loss at each scale. We track this loss explicitly. The new step in Theorems A and B is to stop the iteration as soon as a power weight avoiding the spherical spectrum can dominate the measured growth and still absorb the flattened coefficient error. This uses one fixed weight for **all** inner cutoffs. The conical-point dichotomy of [2, Theorem 1.3] for a spherical ratio allows an infinite limit. Our condition (4) rules out growth to infinity and gives neighborhood control for the ball index.

The star-shaped propagation in [3, §§2–4] is for polytopes. Theorem C bounds the loss from changing centers by a series measured separately at each base point. No finite list of faces is used. The plane argument in §6 is included to settle the suggested first step. It uses classical conformal tools related to [4, §6.3] and [5]. The main advances claimed here are the all-dimensional criteria.

## 2. A weighted estimate on a flattened ball

We first record why energy arguments are legitimate. On compact subballs of $B$, the zero extension of $h$ is in $H^1_{\rm loc}$. Indeed, test with $\eta^2\operatorname{sgn}(h)(|h|-\epsilon)_+$ for a smooth cutoff $\eta$ inside $B$. For fixed $\epsilon>0$ the truncated function vanishes near the physical boundary on the support of $\eta$. Cauchy–Schwarz gives
$$
 \int_{\{|h|>\epsilon\}}\eta^2|\nabla h|^2
 \le 4\int_\Omega h^2|\nabla\eta|^2 .
$$
Weak compactness of the zero-extended truncations proves the claim. The trace is zero there, and local tests of zero trace follow by density on Lipschitz graphs. We use $H^1$ for the first-order $L^2$ Sobolev space.

Let $v$ be a weak solution of $\operatorname{div}(A\nabla v)=0$ on $B_{4S}$ about the origin, with real symmetric measurable $A$, $\tfrac12 I\le A\le 2I$, $\|I-A\|_\infty=\epsilon$ in operator norm. Denote $V(b)=\int_{B_b}v^2$. Take
$$
 \tau\in\mathbb Z+\tfrac12,\qquad \tau\ge d,\qquad
 28\tau\epsilon\le1,\qquad \beta=\tau+d/2 .
$$
For $0<s\le S/16$ let $\chi$ be the radial cutoff that equals one on $[s,S]$, zero outside $[s/2,2S]$, and is linear in radius on the two gaps. With $\rho=|x|$, we claim
$$
 I_\chi:=\int \rho^{-2\beta}|\chi v|^2\,dx
 \le 2^{20}\left[(s/2)^{-2\beta}V(2s)+S^{-2\beta}V(4S)\right].
 \tag{7}
$$

### 2.1. The inverse estimate and the half-integer gap

Set $t=\log\rho$, $\theta=x/\rho$, $u=\chi v$, $w=e^{-\tau t}u$. On the cylinder $\mathbb R\times\mathbb S^{d-1}$ with measure $dt\,d\theta$, put
$$
 \|w\|_\tau^2=\int (|\partial_t w|^2+|\nabla_\theta w|^2+\tau^2|w|^2).
$$
For compactly supported smooth cylinder tests $\phi$, take $\psi=e^{-(\tau+d-2)t}\phi$. Then
$$
 \frac{\|w\|_\tau}{7\tau}
 \le \sup_{\|\phi\|_\tau=1}
        \left|\int_{\mathbb R^d}\nabla u\cdot\overline{\nabla\psi}\,dx\right| .
 \tag{8}
$$
To prove this, the pairing in the supremum is that of
$-[(\partial_t+\tau)(\partial_t+\tau+d-2)+\Delta_{\mathbb S^{d-1}}]w$ with $\phi$, by polar coordinates and integration by parts. Fourier transformation in $t$ and spherical harmonics of degree $k\ge0$ give the multiplier, up to sign,
$$
 P=(i\xi+\tau-k)(i\xi+\tau+k+d-2),\qquad
 M^2=\xi^2+\tau^2+k(k+d-2)
$$
where $M$ is the multiplier for the norm. The second factor of $P$ has modulus at least $M$. Also
$$
 \tau+k+d-2\le |k-\tau|+3\tau
 \le 7\tau|k-\tau|,
$$
using $|k-\tau|\ge1/2$ and $\tau\ge1$. Hence $M\le7\tau|i\xi+\tau-k|$. Thus $|P|\ge M^2/(7\tau)$. Plancherel and Hilbert space duality give (8), since the dual norm of the multiplier output is the $L^2$ norm of $P\widehat w/M$, with summation over spherical modes. Density gives the same estimate for compactly supported $H^1$ functions on the cylinder.

### 2.2. Absorption and the two cutoff errors

In cylinder variables write $D=(\partial_t,\nabla_\theta)$ in radial and tangential components. Then
$$
 \|e^{-\tau t}Du\|_2=\|w\|_\tau,\qquad
 \|e^{(\tau+d-2)t}D\psi\|_2\le 2\|\phi\|_\tau .
$$
The cross terms integrate to zero, and $\tau+d-2\le2\tau$. Here a Euclidean gradient is $\rho^{-1}D$ in the polar orthonormal frame, so the measure factor in a paired gradient integral is $e^{(d-2)t}$, which cancels the two exponential weights. Use the weak equation with $\chi\psi$ (complex conjugation understood) to write
$$
 \int\nabla u\cdot\nabla\psi=
 \int (I-A)\nabla u\cdot\nabla\psi
 +\int v A\nabla\chi\cdot\nabla\psi
 -\int \psi A\nabla v\cdot\nabla\chi .
$$
For $J=[s/2,s]\cup[S,2S]$, set
$U=\|1_J e^{-\tau t}v\|_2$ and $W=\|1_J e^{-\tau t}Dv\|_2$ in cylinder measure, where $1_J$ restricts $\rho$. Using $|D\chi|\le2$ and $\|\phi\|_2\le\tau^{-1}\|\phi\|_\tau$ yields
$$
 \frac{\|w\|_\tau}{7\tau}\le
 2\epsilon\|w\|_\tau+8U+4W/\tau .
$$
Since $28\tau\epsilon\le1$ and $I_\chi^{1/2}=\|w\|_2$, this implies
$I_\chi^{1/2}\le14(8U+4W/\tau)$.

Write $X=(s/2)^{-2\beta}V(2s)$, $Y=S^{-2\beta}V(4S)$. We have $U^2\le X+Y$. For $b=s,2S$, Caccioppoli gives
$$
 \int_{B_b}|\nabla v|^2\le64 b^{-2} V(2b).
$$
Indeed test with $\eta^2 v$, $\eta=1$ on $B_b$, supported up to $2b$, $|\nabla\eta|\le 1/b$, and use $\tfrac12\|\eta\nabla v\|_2^2\le4\|\eta\nabla v\|_2\|v\nabla\eta\|_2$. One can take outer radii increasing to $2b$ if necessary. Since $|Dv|=\rho|\nabla v|$, we get $W^2\le64(X+Y)$. The inequality $[14(8+32)]^2\le 2^{20}$ finishes (7). No derivatives of $A$ enter.

## 3. Proof of Theorem A

Work at $p=0$. Let $Q=Q_p(R)$ and choose the least half-integer $\tau\ge d+24+Q$. Hence $\tau<d+25+Q$. By (2), $\delta\le1/16$. Flatten by
$$
 F(y',y_d)=(y',y_d+f(y')),\qquad S=R/8 .
$$
This shear has determinant one and $(1-\delta)|y|\le|F(y)|\le(1+\delta)|y|$. In the upper half of $B_{4S}$ take $v=h\circ F$, and extend oddly. The coefficient on the upper half is
$$
 A=(DF)^{-1}(DF)^{-T}
 =\begin{pmatrix}I&-\nabla f\\-(\nabla f)^T&1+|\nabla f|^2\end{pmatrix},
$$
with the gradient written as a column. Below the plane use $J A(Jy) J$ with $J=\operatorname{diag}(1,\ldots,1,-1)$. The trace statement in §2 and the change of variables give an $H^1$ weak solution on the full ball. Indeed, an arbitrary test on the two halves reduces on the upper half to its difference with its reflection, a test of zero trace. We have $\epsilon\le\delta+\delta^2\le2\delta$, so all coefficient hypotheses of (7) hold.

For $b\le4S$, $F(B_b)$ contains $B_{(1-\delta)b}$, since the inverse shear moves a point $x$ by at most $\delta|x|$. Also $F(B_b)\subset B_{(1+\delta)b}$. Its upper-half image is its intersection with $\Omega$. Thus
$$
 2H_p((1-\delta)b)\le V(b)\le2H_p((1+\delta)b).
 \tag{9}
$$
In particular $V(4S)\le e^Q V(S/2)$ because $(1+\delta)4S\le R$ and $(1-\delta)S/2\ge R/32$. For $s\le b\le S$ we have
$$
 b^{-2\beta} V(b)\le I_\chi+X ,
 \tag{10}
$$
by separating $B_s$ from the annulus on which $\chi=1$. Apply (10) at $S/2$ to find $Y\le e^Q 2^{-2\beta}(I_\chi+X)$. Since $\log 2>1/2$,
$$
 2^{20}e^Q 2^{-2\beta}\le 2^{20+2Q-2\tau}\le\tfrac12 .
$$
Consequently (7) gives $I_\chi+X\le2(2^{20}+1)X$. Applying (10) a second time, at $8s$, gives
$$
 V(8s)\le 2^{22}16^{2\beta}V(2s).
 \tag{11}
$$
For $r\le R/64$, set $s=r/3\le S/16$. We have $(1-\delta)8s\ge2r$, $(1+\delta)2s\le r$. Equations (9) and (11) show
$$
 N_p(r)\le (22+8\beta)\log 2\le16\tau ,
$$
since $\beta\le 3\tau/2$ and $\tau\ge 26$. This proves (3).

For neighboring graph points first decrease $R$ slightly so that (2) still holds with the same upper bound $\delta$ on slope, by continuity of $Q_p$. For all centers sufficiently close, the smaller disks and balls fit in the original chart. Translating the coordinates keeps the slope bound and continuity keeps (2) strict with $Q$ uniformly bounded. This proves the neighborhood assertion.

## 4. Star-shaped comparison and proof of Theorem B

Here we give the geometric inequalities, including a variational justification for rough graphs. They will also be used in Theorem C.

### 4.1. Logarithmic convexity

Suppose $z$ is an interior center and in $B(z,T)$ the graph domain is star-shaped with respect to $z$, meaning that segments from interior points to $z$ stay inside. The ball is inside the zero-data patch in the sense $B(z,T)\subset B$. Then
$$
 \log H_z(b)\ \text{is convex in }\log b,\qquad 0<b<T .
 \tag{12}
$$
This holds also for interior balls. For completeness let $u$ denote the zero extension, $D(b)=\int_{B(z,b)}|\nabla u|^2$, $J(b)=\int_{\partial B(z,b)}u^2$. Testing with $u$ times a radial cutoff and differentiating in polar coordinates gives for a.e. $b$
$$
 D(b)=\int_{\partial B(z,b)}u u_\rho,\qquad
 J'(b)=\frac{d-1}{b}J(b)+2D(b).
$$
The functions are locally absolutely continuous for $b>0$. If $J(b)=0$ the maximum principle on the truncated domain gives $u=0$ there, impossible by nontriviality. Here we use continuity and the zero boundary data.

For a smooth nonnegative radial cutoff $\eta(\rho)$ supported in the ball, constant near zero, use the inward diffeomorphism
$T_t(y)=z+(1-t\eta(|y-z|))(y-z)$ for small $t>0$. The competitor $u\circ T_t^{-1}$ still vanishes outside the domain by star-shapedness. Its difference with $u$ is compactly supported in the ball and has zero physical trace, hence is an admissible variation. The Dirichlet energy cannot decrease. Differentiation at $0+$ after change of variables gives
$$
 0\le\int[-(d-2)\eta|\nabla u|^2
             -\rho\eta'|\nabla u|^2+2\rho\eta' u_\rho^2].
$$
Indeed, for a deformation with velocity $X$ the integrand is
$\operatorname{div}X|\nabla u|^2-2\nabla u\cdot DX\nabla u$, here $X(y)=-\eta(|y-z|)(y-z)$. Approximating the indicator of $[0,b]$ from outside gives
$bD'(b)\ge(d-2)D(b)+2b\int_{\partial B(z,b)}u_\rho^2$ at Lebesgue radii. Thus $(bD/J)'\ge0$ by Cauchy–Schwarz. The displayed formula for $J'$ gives log convexity of $J$ in log radius. Integration in $H_z(b)=b\int_0^1 J(tb)\,dt$ and Hölder give (12). Endpoint inequalities follow by continuity whenever the energies there are finite.

### 4.2. Measuring the required shift

Translate a base point $p$ to zero. If $b>0$ and $b\ge sE(p,s)$, the graph satisfies
$$
 f(y)-\nabla f(y)\cdot y\le b\quad\text{a.e. on }B'_s.
$$
Every ball centered at $z=p+b e_d$ of radius at most $s$ lying in the chart has star-shaped domain intersection. In fact on almost every ray of unit direction $\theta$ the function $(f(t\theta)-b)/t$ is nondecreasing in $0<t<s$ by differentiation and absolute continuity on compact subintervals. Continuity extends the comparison to all rays. Equivalently
$f(\lambda y)\le(1-\lambda)b+\lambda f(y)$ for $0<\lambda<1$, proving the segment condition. For one horizontal dimension the same argument holds separately on the two rays.

Take $s=4r$, $t=4E(p,4r)\le1/8$, $z=p+tr e_d$. For $t=0$ one uses a positive lift tending to zero. The ball of radius $(4-t)r$ about $z$ fits inside $B(p,4r)$. Applying (12) at radii $(1-t)r,(2+t)r,(4-t)r$ and using ball inclusions gives
$$
 N_p(r)\le
 \frac{\log((2+t)/(1-t))}{\log((4-t)/(2+t))}
 N_p(2r)\le e^{6t}N_p(2r).
 \tag{13}
$$
Indeed the first log is at most $\log2+2t$ and the second at least $\log2-t$ by bounding their derivatives. The second is at least $1/2$ since $\log2\ge2/3$. The ratio is therefore at most $1+6t$. These constants are deliberately loose.

### 4.3. Stopping the growth iteration

Under (4) the nonincreasing slopes tend to zero. Discard a finite initial segment so that $\delta_0\le 1/64$. This preserves (4). Since $E(p,R_j)\le2\delta_j$, (13) at $r=R_j/4$ gives
$$
 N_p(R_j/4)\le e^{48\delta_j}N_p(R_j/2).
$$
For $n\ge1$, $Q_p(R_n)=\sum_{i=1}^5 N_p(R_{n+i})$. Each term is bounded by iterating from $j=0$ through $j=n+i-2\le n+3$. Hence
$$
 Q_p(R_n)\le5N_p(R_0/2)
    \exp\left(48\sum_{j=0}^{n+3}\delta_j\right).
$$
The three extra terms in the exponent are bounded by $144\delta_n$ in total. By (4), $\delta_n(d+25+Q_p(R_n))$ has liminf zero. At some finite scale Theorem A applies. Its neighborhood assertion and compactness of $K$ prove (1). If eventually $\delta_n\le a/(n+1)$ with $48a<1$, the left expression inside the liminf in (4) is $O((n+1)^{48a-1})$, as required.

One consequence is a necessary growth test for failure on a $C^1$ patch. If (1) fails, compactness and A give a single $p\in K$ where (2) fails at **every** sufficiently small radius in tangent coordinates. Thus
$Q_p(R)\ge 1/(56\delta(R))-d-25$ with $\delta(R)>0$ the tangent-chart slope. In particular $Q_p(R)\to\infty$, so iteration in factors of $32$ gives faster than any power decay of $H_p$ at this one point.

**Example beyond Dini regularity.** Locally take $f(y)=g(y_1)$ with
$$
 g(t)=\frac{t\sin\ell}{512\ell},\qquad \ell=\log(1/|t|),\quad
 0<|t|<e^{-2},\qquad g(0)=0 .
$$
Then $512g'(t)=(\sin\ell-\cos\ell)/\ell+\sin\ell/\ell^2$ and $g'(0)=0$. On the ridge $y_1=0$, $\delta_n\le3/[512(\log(1/R_0)+n\log2)]$. Off the ridge the boundary is smooth, so tangent coordinates there have $\delta_n=O(2^{-n})$. Thus Theorem B applies on compact subpatches. At $t_m=e^{-2\pi m}$ the derivative has magnitude $1/(512\cdot2\pi m)$, implying divergence of the Dini integral of the gradient modulus by integration on $[t_m,t_{m-1}]$. The defect numerator at base point zero and $y=t_m e_1$ is $t_m/(512\cdot2\pi m)$. For each large $m$ choose a dyadic radius in $(t_m,2t_m]$. These radii are distinct and the essential supremum captures the indicated value by continuity near $y$. Hence even (6) fails in this chart. The graph is nonconvex, as its derivative oscillates in sign on the positive half-axis.

## 5. Arbitrary slopes and dense creases

We prove Theorem C. The issue in applying (13) is that some shifts might be larger than the target radius. Their number along any one sequence is controlled by (6), but their locations can depend on $p$ and occur at arbitrarily small radii. We cross each such run by interior comparisons.

### 5.1. A quantitative bound

Fix a compact piece and a chart with Lipschitz constant $L$. Write $r_j=r_0\,2^{-j}$, $g_j=E(p,4r_j)$, $N_j=N_p(r_j)$, including $N_{-1}=N_p(2r_0)$. Put
$$
 z_j=p+\tfrac14r_j e_d,\quad b_j=\frac{r_j}{32(1+L)},\quad
 P_{\rm init}=\log\frac{H_p(4r_0)}{H_{z_0}(b_0)}.
$$
In particular $P_{\rm init}$ dominates $N_{-1}$ and $N_0$, and is bounded on the compact piece by continuity and positivity. We will prove for $j\ge0$
$$
 N_j\le P_{\rm init}\exp\left(C_L\sum_{k=0}^j g_k\right).
 \tag{14}
$$
Call $i$ good when $g_i\le1/32$. For good $i$ equation (13) gives $N_i\le e^{24g_i}N_{i-1}$. We also have
$$
 \log\frac{H_p(4r_i)}{H_{z_i}(b_i)}
 \le C_0(N_i+N_{i-1}),\qquad
 C_0=1+\log_2(48(1+L)).
 \tag{15}
$$
Indeed $4r_i g_i\le r_i/8$, so (12) holds at $z_i$ up to radius $3r_i$. In (12) take $b_i,3r_i/2,3r_i$. The middle ball contains $B(p,r_i)$ and the outer ball lies inside $B(p,4r_i)$. This yields (15) by comparing the consecutive secant slopes and adding the remaining outer ratio.

For any fixed $i\ge0$ set $M=H_p(4r_i)$ and $P_k=\log(M/H_{z_k}(b_k))$ for $k\ge i$ (a fresh sequence for this comparison). Then
$$
 N_k\le P_k,\qquad
 P_{k+1}\le A_L P_k,\qquad A_L=2^{1+\lceil 8(1+L)\rceil}.
 \tag{16}
$$
The first claim uses $B(z_k,b_k)\subset B(p,r_k)$. To see the second, first shrink the radius at $z_k$ to $b_{k+1}=b_k/2$. By (12) at the three radii $b_k/2,b_k,2b_k$, the log ratio to $M$ grows by at most a factor two. Now move down the vertical segment of length $r_k/8$ to $z_{k+1}$ in at most $\lceil 8(1+L)\rceil$ steps of length at most $b_{k+1}$. At any new center $z$ on the segment the ball of radius $4b_{k+1}$ is interior. Indeed, the height above $f(a)$ is at least $r_k/8$ and $(1+L)4b_{k+1}=r_k/16$. These balls all lie in $B(p,4r_i)$. The ball at the previous center of radius $b_{k+1}$ fits in $B(z,2b_{k+1})$. Thus the three radii $b_{k+1},2b_{k+1},4b_{k+1}$ at $z$ give another factor at most two per step, proving (16).

Take
$$
 C_L=\max\{24,\ 32\log(2C_0 A_L)\}.
$$
Induct on $j$, using the initial bound for $j=0$. At good indices use (13). At a bad $j$ let $i$ be the most recent good index before $j$, if one exists. Equations (15)–(16) give
$$
 N_j\le 2 C_0 A_L^{j-i}\,
 P_{\rm init}\exp\left(C_L\sum_{k=0}^i g_k\right).
$$
Here both $N_{i-1}$ and $N_i$ obey the bound through $i$, including $i=0$. Since $j-i\ge1$ and each intervening bad index costs $g_k>1/32$, the extra factor is absorbed. In the absence of any good index through $j$, use (16) from zero to get $N_j\le A_L^j P_{\rm init}$, also sufficient. This proves (14).

If $r_j/2<r\le r_j$, then $N_p(r)\le N_j+N_{j+1}$ by inclusion. This proves C on taking the uniform bound (6). In particular a **single** finite series at $p$ suffices for doubling at that center, even without (6) elsewhere.

### 5.2. Graphs meeting the criterion

Take, in a common chart,
$$
 f(y)=c(y)+q(y)-\int
 \big(|\theta\cdot y-t|-|t|\big)\,d\mu(\theta,t)
 \tag{17}
$$
with $c$ convex Lipschitz, $q$ of class $C^{1,\mathrm{Dini}}$, and $\mu$ a finite positive measure on $\mathbb S^{d-2}\times\mathbb R$. The subtraction removes any first moment condition. For almost every $y$, the $\mu$-mass of hyperplanes through $y$ is zero by Fubini, and the integral differentiates by dominated convergence. Convexity gives nonpositive defect numerator for $c$. For $q$ the upper bound is $s\omega(s)$ with $\omega$ the gradient modulus on the chart. A single negative absolute value contributes zero if $a,y$ are on the same side of its plane and $2b$ if on opposite sides, where $b=|\theta\cdot a-t|$. It contributes zero when $b=0$. Consequently
$$
 E(p,s)\le\omega(s)+\int 2(b/s)1_{\{0<b\le s\}}\,d\mu .
$$
For fixed $b>0$ the sum of $2b/s$ over decreasing dyadic $s\ge b$ is at most $4$. Tonelli gives (6) with bound $\sum_j\omega(4r_j)+4\mu(\mathbb S^{d-2}\times\mathbb R)$, independent of where the creases lie. In particular one may take
$f(y)=-\sum_{m\ge1}2^{-m}|y_1-t_m|$ with distinct $t_m$ dense in $(-1,1)$. Along each plane $y_1=t_m$ the slope jumps down by $2^{1-m}$, since all other terms are differentiable there with summably bounded slopes. Every open subpatch in that strip contains a reentrant crease. Already one such crease in the interior of a piece makes the sum of the separate suprema over centers diverge, by choosing $b=s/2$ at each scale. Multiplication by a positive constant permits arbitrarily small or large slopes.

The argument also allows a superposition of circular cones. One can subtract
$\int (|y-z|-|z|)\,d\nu(z)$ with any finite positive measure $\nu$ on the base. For $b=|a-z|$ and $y\ne z$ the defect of $-|y-z|$ is
$$
 b-\frac{y-z}{|y-z|}\cdot(a-z).
$$
It is at most $2b$ and vanishes at $b=0$. For $s<b/2$ it is at most $2s^2/b$, since the distance between the two unit directions is at most $2|y-a|/b$ and $1-u\cdot v=|u-v|^2/2$ for unit vectors. Thus the dyadic sum after division by $s$ is at most $8+2=10$ per vertex. The same integration argument applies.

## 6. Proof of Theorem D

We include a distortion argument to specify precisely what control of the conformal change of scale is needed. No boundary derivative bound for the conformal map is required.

Work on a compact piece of a planar graph patch, with room to spare on all sides. Extend the Lipschitz function to the entire line with the same Lipschitz bound $L$, and let $D$ be the resulting epigraph. The graph together with infinity is a Jordan curve on the sphere. By the Riemann mapping and Carathéodory boundary extension theorems there is a conformal map $G:D\to\mathbb H$ extending homeomorphically to the closures on the sphere, normalized by $G(\infty)=\infty$. Extend to the lower side by
$$
 G(x,y)=\overline{G(x,2f(x)-y)}\qquad (y<f(x)).
$$
This is a homeomorphism of the plane. For $p$ on the graph, $t=G(p)$ and $a>0$, let
$$
 m=\min_{|q-p|=a}|G(q)-t|,\qquad
 M=\max_{|q-p|=4a}|G(q)-t|.
$$
We claim that $M\le C(L)m$.

Indeed assume $M>m$. Pull back by $G$ the function
$\min(1,\max(0,\log(|w-t|/m)/\log(M/m)))$ (value zero at $t$), obtaining $U$. On $D$ its Dirichlet energy is at most $2\pi/\log(M/m)$ by conformal invariance. On the other side $U$ is the reflection of its restriction to $D$ by a bi-Lipschitz map of absolute Jacobian one and bounded derivative depending only on $L$. Thus
$$
 \int_{\mathbb R^2}|\nabla U|^2\le C(L)/\log(M/m).
$$
The continuous matching traces give $U\in H^1_{\rm loc}$ across the graph, by Sobolev gluing on Lipschitz graphs.

After rescaling $p=0$, $a=1$ the energy is unchanged. The inverse image of the segment from $t$ to an attaining image for $m$ connects the center to radius $1$ in $\{U=0\}$. The inverse image of the outward ray from an attaining image for $M$ in direction away from $t$ connects radius $4$ to infinity in $\{U=1\}$. On almost every circle of radii in $[1/2,1]$, the continuous restriction of $U$ is $H^1$ and has a zero. Hence
$\int_0^{2\pi}|U|^2\,d\theta\le(2\pi)^2\int_0^{2\pi}|\partial_\theta U|^2\,d\theta$ there by the fundamental theorem of calculus. On $[4,8]$ the same holds for $1-U$. Integration bounds the squared $L^2$ norm of $U$ on the first annulus and of $1-U$ on the second by a universal multiple of the energy on $B_8$. The ordinary Poincaré inequality on $B_8$ also controls $\|U-U_{B_8}\|_2^2$ by that energy. The two annuli have fixed positive areas, so $|U_{B_8}|^2+|1-U_{B_8}|^2\ge1/2$ forces a positive lower energy bound. This proves the claim.

On the upper side near the compact real image of the patch piece let $v=h\circ G^{-1}$ and extend oddly across the real axis. This is harmonic by the zero-data reflection principle and nontrivial by unique continuation. There is a fixed radius $b>0$ such that all disks $B(t,2b)$ about these image centers lie in its region of harmonicity. For each fixed $A\ge1$,
$$
 \sup_{B(t,A\rho)} |v|\le C_A\sup_{B(t,\rho)}|v|
 \qquad (2A\rho\le b).
 \tag{18}
$$
In fact for $V_t(u)=\int_{B(t,u)}v^2$, (12) bounds the ratio $V_t(2A\rho)/V_t(\rho)$ by
$(V_t(2b)/V_t(b))^{\log_2(2A)}$, uniformly finite by compactness. The mean value inequality for $v^2$ on disks of radius $A\rho$ and the trivial bound on $V_t(\rho)$ give (18).

Take $a=r/2$ in the distortion claim. By the homeomorphism property,
$B(t,m)\subset G(B(p,r/2))$ and $G(B(p,2r))\subset B(t,M)$. For small $r$ uniformly on the compact piece, $2C(L)m\le b$ by uniform continuity (enlarge $C(L)$ to at least one). By oddness the absolute supremum on a real-centered disk equals its upper-half supremum. Using (18) at $\rho=m$ therefore gives
$$
 \sup_{\Omega\cap B(p,2r)}|h|\le C\sup_{\Omega\cap B(p,r/2)}|h|.
$$
Finally the extension by zero of $h^2$ is subharmonic in the patch. For instance test harmonicity with $h\varphi$ of zero trace to obtain $\Delta(h^2)=2\,1_\Omega|\nabla h|^2$ distributionally for the extension. Thus $\sup_{\Omega\cap B(p,r/2)} h^2\le 4H_p(r)/(\pi r^2)$. Multiplying by the area of $B(p,2r)$ gives $H_p(2r)\le16C^2H_p(r)$. A finite covering proves (1).

## 7. Scope and references

For $d\ge3$ a fixed small Lipschitz constant alone does not imply (2) for an arbitrary solution or the summability in (6). The conditional estimate (3) cannot simply be iterated with an unknown starting growth. Neither all $C^1$ domains nor all small-slope Lipschitz domains are settled here. The result is partial.

The arguments use standard facts of harmonic analysis and Sobolev theory, including Plancherel, the spherical harmonic spectrum, the trace and density theorems for Lipschitz graphs, and the classical planar mapping theorems identified in §6. The following papers locate the comparison results used for context. The estimates above are proved directly.

1. [The sharp upper bound for the area of the nodal sets of Dirichlet Laplace eigenfunctions](https://arxiv.org/pdf/2104.09012), §3.2, especially the shifted balls in Lemma 4.
2. [Asymptotic expansions for harmonic functions at conical boundary points](https://arxiv.org/pdf/2307.10517), Theorem 1.3 and the paragraph following it.
3. [The sharp estimate of nodal sets for Dirichlet Laplace eigenfunctions in polytopes](https://arxiv.org/pdf/2403.00279), Lemmas 2.3, 2.4 and 4.1.
4. [Size of the zero set of solutions of elliptic PDEs near the boundary of Lipschitz domains with small Lipschitz constant](https://arxiv.org/pdf/2201.12307), Corollary 1.8 and §6.3.
5. [Boundary unique continuation in planar domains by conformal mapping](https://arxiv.org/pdf/2405.04388), §1 and the conformal reflection argument.

