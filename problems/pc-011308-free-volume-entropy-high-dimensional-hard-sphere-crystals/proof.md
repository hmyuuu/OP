# How many neighbors does a bounded hard-sphere free-volume constant require?

**PC-11308 · Partial Result**

## 1. Statement and scope

Use natural logarithms. Assume $0<x_m(d)<1$. Write $t=x^{1/d}$, $e=1-t$ (the gap), $e_m=1-x_m^{1/d}$, and define the effective radius coefficient

$$
 L_d(e)=\exp\!\left(\frac{s_d(x)-s_0(d)+\log x}{d}\right)/e,
 \qquad s_d(x)=\lim_{N\to\infty}N^{-1}\log Q_N.
$$

Here $V_d$ is the volume of the Euclidean unit ball in dimension $d$, $\sigma$ is the sphere diameter, $\Lambda$ is the thermal de Broglie wavelength, $x=\rho/\rho_{\rm cp}$, and $s_0=1+\log V_d-d\log(\Lambda/\sigma)$. Thus the assumed expansion $s_d-s_0=-\log x+d\log(a_d e)+o(1)$ gives $L_d(0+)=a_d$ at **fixed** $d$. The proposed uniform estimate is exactly

$$
 \sup_{0<e\le e_m}\frac{|\log L_d(e)-\log a_d|}{1+|\log e|}\longrightarrow0. \tag{U}
$$

The estimates below use the following assumptions.

* The classical canonical integral in a cube of volume $N/\rho$ is the integral of the indicator of all separations at least $\sigma$, divided by $N!\Lambda^{dN}$. A wall margin $\sigma/2$ is allowed. The thermodynamic limit at the densities considered exists, and on the stable branch the crystal has this equilibrium value. A restricted basin with an independently imposed localization rule need not obey the bounds.
* In units of $\sigma$, there are finite sets $P_M$ of $M\to\infty$ sites at distances at least one in cubes of sides $b_M$, with $M/b_M^d\to\rho_*=\rho_{\rm cp}\sigma^d>0$. Subsequences suffice. This follows by cutting cubes from any close packing of the stated density. We use neither periodicity nor uniqueness nor optimality among lattices.
* Only statements about $a_d$ assume the card's fixed-dimensional close-packing expansion. We make no fluid equation-of-state or differentiability assumption.

### Main bounds

Set $B=1.3204$, $D=10^9$. For $A>1/2$, $0\le e<1$, define $z_+=\max(z,0)$ and

$$
 \begin{aligned}
 G(e,A,u)&=4(1-u)\left[(1-e)^2u-
   \frac{[2-e(1+4A^2u)]_+^2}{16A^2}\right],\\
 F(e,A)&=\sqrt{\max_{0\le u\le1} G(e,A,u)},\qquad
 p(A)=1-\frac{1}{4A^2}.
 \end{aligned} \tag{1}
$$

The maximum is nonnegative since $G(e,A,1)=0$.

**Theorem 1 (equilibrium lower bound).** For every $d\ge D$ and every $0<e<1$ on the branch,

$$
 Ae<1/2,\qquad BF(e,A)\le1
 \quad\Longrightarrow\quad
 L_d(e)\ \ge\ A\exp[-(1+2/d)/d]. \tag{2}
$$

In particular $a_d>1.015$ for $d\ge D$, and
$\liminf_d a_d\ge 1/(2\sqrt{1-1/B})$.
These lower bounds require no assumption of uniformity. The large $D$ is a sufficient threshold chosen to make the constants explicit with elementary estimates. It gives no prediction for the onset of asymptotic behavior.

The following parameter pairs satisfy the two hypotheses in (2) at the listed gaps, with the zero entry interpreted by continuity. Each row works for all gaps at least the listed $e_0$ with $Ae<1/2$. The first row includes arbitrarily small positive gaps.

| $e_0$ | $A$ |
|---:|---:|
| 0 | 1.01501 |
| 0.01 | 1.023 |
| 0.05 | 1.0598 |
| 0.10 | 1.1194 |
| 0.15 | 1.2056 |
| 0.20 | 1.355 |
| 0.22 | 1.4645 |
| 0.23 | 1.552 |
| 0.24 | 1.721 |
| 0.242 | 1.807 |

For any positive row reached by $e_m$ along a subsequence, (U) requires $\liminf a_d\ge A$ on that subsequence. For instance, if $x_m\le(4/5)^d$ and $a_d\le1.30$ along a subsequence, the signed entropy error at $x=(4/5)^d$ is at least $d\log(1.355/1.30)-1-2/d$. This would disprove (U) even though $a_d$ could be bounded.

For the next statements, write $P_M=\{v_1,\ldots,v_M\}$, $s_{ij}=|v_i-v_j|$, and count **ordered** neighbors. Define

$$
 Z_d=\lim_{h\downarrow0}\liminf_{M\to\infty}\frac1M
       \#\{i\ne j:s_{ij}\le 1+h\},\qquad
 W_d(S)=\liminf_{M\to\infty}\frac1M
       \sum_{i\ne j:\ s_{ij}\le S}s_{ij}^{3-d}. \tag{3}
$$

The outer limit exists by monotonicity. At fixed $d$ these counts per site are uniformly bounded for bounded $S$ by disjoint half-balls. For a periodic packing and ordinary growing cubes, $Z_d$ is the mean contact degree in a period, since there is a gap to the next distance and the boundary fraction vanishes.

**Theorem 2 (necessary growth of contacts and near neighbors).** All limits can be taken on any infinite subsequence.

1. If $\limsup a_d\le a<\infty$, then

   $$
         \liminf Z_d^{1/d}\ge p(a)^{-1}>1. \tag{4}
   $$

   In particular, subexponential mean contact counts force $a_d\to\infty$. The condition applies to **every** available sequence of reference sets, even a competing structure with the same limiting density.
2. If (U) also holds and $0<e\le e_m(d)$ is fixed along the subsequence with $ae<1/2$, then, for every $1-e+2ae<S\le2$,

   $$
       \liminf W_d(S)^{1/d}\ge \frac1{F(e,a)}
       \ \ge\ \frac{1}{\sqrt{1-e}\,p(a)}. \tag{5}
   $$

   Here the geometric discount $s_{ij}^{3-d}$ removes exponential growth from ordinary radial volume. The required rate in (5) strictly exceeds the threshold in (4). The two observables differ.
3. If $Z_d/d\to\infty$ with $\log(Z_d/d)=o(d)$, then

   $$
       a_d\ \ge\ (1-o(1))\frac{\sqrt d}{2\sqrt{\log(Z_d/d)}}. \tag{6}
   $$

   If $Z_d=O(d)$, then $a_d=\Omega(\sqrt d)$. In particular, when $Z_d\le d^{C}$ for a fixed $C$, (U) alone forces $e_m\le d^{-1/2+o(1)}$, provided $\rho_* V_d\ge \exp[-O(d)]$.
4. Bounded $a_d$ also forces the fraction of sites of subexponential contact degree to vanish, in the precise sense below. For example, even if the mean is exponentially large, a fixed positive fraction with polynomial degree would rule out bounded $a_d$.

These results separate a structural obstruction at close packing from the extra constraint at finite compression. The density proviso in part 3 holds for a globally densest packing. A maximal separated set in a cube covers the cube by unit balls. Repeating the cube with unit gaps and letting its side grow gives $\rho_* V_d\ge1$ for the optimal density.

**Corollary (melting constraint).** Write $B_0=1.320395$. Under (U), along any subsequence with $\limsup a_d\le a<\infty$, one has

$$
 \min\{\limsup e_m,\,1/(2a)\}\le 1-\frac1{B_0^2p(a)^2}.
$$

In particular, if $a_d\to 1/(2\sqrt{1-1/B_0})$, then (U) requires $e_m\to0$, or equivalently $-\log x_m=o(d)$. In fact the close-packing lower bound $\liminf a_d\ge 1/(2\sqrt{1-1/B_0})$ holds independently of (U).

To see this, use (16) below to bound $\limsup W_d(2)^{1/d}\le B_0$. Also $Z_d\le W_d(2)$ for $d>3$, since the mean count through $1+h$ is bounded by $(1+h)^{d-3}$ times the weighted mean through 2 for $0<h<1$. Apply (4) on a subsequence approaching any finite lower limit of $a_d$. For any positive $e$ strictly below the minimum on the left, pass to a further subsequence reaching that gap and apply (5) with $S=2$. Rearranging gives $e\le 1-1/(B_0^2p(a)^2)$. The endpoint follows by continuity, including a zero minimum by the close-packing bound.

## 2. From displacements to entropy

Pad the reference cube by 2 on every face. Rescale it to the target volume, using physical length per reference unit $\sigma/t_M$, where

$$
 t_M=t\left(\rho_*(b_M+4)^d/M\right)^{1/d}\longrightarrow t .
$$

The exclusion diameter in reference units is $t_M$. For large $M$, $0<t_M<1$. Put $e_M=1-t_M$. Displace each site by an independent uniform vector in a ball of radius $A_i e_M<1/2$. Let $P_{\rm ok}$ be the probability of no overlaps. The balls used for the assignments have disjoint interiors and leave adequate room at the walls. All $M!$ label assignments therefore contribute disjointly up to null sets, cancelling the factorial exactly. In particular

$$
 \frac{\log Q_M}{M}\ge
 \log V_d+d\log(\sigma/\Lambda)-d\log t_M+d\log e_M
 +\frac dM\sum_i\log A_i+\frac{\log P_{\rm ok}}M . \tag{7}
$$

Thus a lower bound on the last two terms divided by $d$ passes to $\log L_d(e)$ with the additional term $-1/d$. The same calculation works for any measurable set of joint displacements contained in the product of disjoint assignment balls, using its actual volume. If only $N$ out of $M$ sites are used, replace $M$ by $N$ in the scale and integral, keeping the original padded cube. In that case retain $+\log(e_M/e)+\log(t/t_M)$ when taking the limit if $N/M\not\to1$.

We will use this elementary probability estimate (the product form of the local lemma). For a finite family of events depending on independent variables, each using one or two variables, suppose that the sum of event probabilities incident to each variable is at most $\delta\le1/8$. Then for $N$ variables,

$$
 \log P_{\rm ok}\ge-4\sum_j P(E_j)\ge-4N\delta.
 \tag{8}
$$

If all events involve two variables, the last bound improves to $-2N\delta$.

Indeed, set $y_j=2P(E_j)$, omit zero-probability events, and join events sharing a variable. The product of $1-y_k$ over neighbors of $j$ is at least $1-4\delta\ge1/2$. Conditional on avoiding any set of other events, the probability of $E_j$ is at most $y_j$. Prove this by induction on the set size, first conditioning on nonneighbors (which leaves the numerator probability unchanged), then dividing by the probability of avoiding the neighbors given avoidance of the nonneighbors. Exposing those neighbors successively bounds the denominator below by their product of $1-y_k$ by the induction hypothesis. The empty set starts the induction, and the same successive products ensure all conditioning probabilities are positive. Multiplying the resulting avoidance bounds and using $\log(1-y)\ge-2y$ for $0\le y\le1/2$ proves (8).

## 3. A two-particle bound retaining curvature

Work in reference units and temporarily write $t=1-e$ for the actual exclusion diameter. Take $R=Ae<1/2$, and $d\ge4$. For two sites at distance $s\ge1$ let $q_s$ be the probability of overlap after independent uniform ball moves of radius $R$. Then

$$
 q_s=0\quad(s\ge t+2R),\qquad
 q_s\le 8d^2 \left(\frac{F(e,A)}s\right)^{d-3}. \tag{9}
$$

To prove this, the difference $w$ of the moves has density at most
$(1-|w|^2/(4R^2))^{d/2}/(V_dR^d)$ on $|w|\le2R$. Its density is the intersection volume of two balls divided by their squared volume, and the intersection lies in the ball of the indicated smaller radius about the midpoint, by the parallelogram identity. Put $r=|w|/R$ and $u=r^2/4$. A collision requires a directional cosine greater than
$c=(s^2+R^2r^2-t^2)/(2sRr)>0$.
For $0<c<1$ the angular fraction is at most $d(1-c^2)^{(d-3)/2}$. The cosine has density proportional to $(1-v^2)^{(d-3)/2}$ by spherical slicing, with normalizer at most $d$ by integrating on $[-1/d,1/d]$ (there the power is at least $1/2$). The fraction vanishes for $c\ge1$.

The squared exponential factor after multiplying by $s$ is

$$
 \begin{aligned}
 s^2 r^2(1-u)(1-c^2)
 &= (1-u)\left[4ut^2-\frac{(s^2-t^2-4R^2u)^2}{4R^2}\right]\\
 &\le G(e,A,u).
 \end{aligned} \tag{10}
$$

The inequality follows by minimizing the squared term over $s^2\ge1$. It retains the transverse displacement in the true exclusion condition. In the radial integral $d r^{d-1}(1-u)^{d/2}\,dr$ times the angular bound, taking out the $(d-3)$-rd power leaves $d^2r^2(1-u)^{3/2}$ integrated over $0\le r\le2$, at most $8d^2$. This proves (9).

For later use, $F$ is continuous by compactness, $F(0,A)=p(A)$, and

$$
 F(e,A)\le \sqrt{1-e}\,p(A). \tag{11}
$$

In fact set $y=4A^2u-1$. While $2-e(1+4A^2u)\ge0$, (1) equals

$$
 G=(1-u)\left[(1-e)(4u-A^{-2})-\frac{e^2y^2}{4A^2}\right].
 \tag{12}
$$

Otherwise $e(1+4A^2u)>2$ implies $4eu>A^{-2}$, giving $4(1-e)^2u\le(1-e)(4u-A^{-2})$. The maximum of $(1-u)(4u-A^{-2})$ is $p(A)^2$, by completing the square. Moreover $G_+$ is nonincreasing in $e$ for fixed $A,u$. In (12) a positive value requires $y>0$, and after the switch the expression is $4u(1-u)(1-e)^2$. This proves the claimed extension of each table row.

**Sharpness for one pair.** For fixed $e>0,A>1/2,Ae<1/2$, the exact exponential rate satisfies

$$
     \lim_{d\to\infty}\left(\sup_{s\ge1}s^{d-3} q_s\right)^{1/d}=F(e,A).
$$

The upper bound follows from (9). Choose a maximizing $u$ in (1). The maximum is positive by (12) just above $4A^2u=1$, so $0<u<1$. Take $s=\sqrt{\max(1,t^2+4R^2u)}$, the minimizer in (10), and $r=2\sqrt u$. Then $0<c<1$. The radial density estimate used in (9) is exponentially sharp here. In units of $R$, the intersection lens at separation $r'$ near $r$ contains a cylinder of axial half-length $\epsilon>0$ and transverse radius $\sqrt{1-(r'/2+\epsilon)^2}$. Its volume divided by $V_d$ is at least $\epsilon[1-(r'/2+\epsilon)^2]^{(d-1)/2}$, since $V_d\le2V_{d-1}$. Use a fixed small interval of $r'$ about $r$ and a fixed interval of cosines just above the largest $c(r')$ there and below 1. The cosine normalizer is at least $1/2$ for $d\ge4$. Bounding the radial power, cylinder factor and angular power by their minima on these intervals, taking $d$-th roots, then shrinking the intervals to $r,c$ and sending $\epsilon\downarrow0$ gives the lower rate $sr\sqrt{(1-u)(1-c^2)}=F(e,A)$.

At contact $s=1$, replacing the curved test by the tangent test would instead give collision rate $p(A)$ at every gap. Indeed the inward projections in units of $R$ must sum to more than $1/A$. The projection bound in Section 6 gives the upper rate and integrating both coordinates just above $1/(2A)$ gives the lower rate. Thus (11) reflects a strict change in an exact pair rate. The many-particle estimate remains one-sided.

## 4. A uniform bound on neighbors

We include the spherical-code argument to specify finite constants. It uses the classical spectral method for linear programming bounds. Set

$$
 B_0=1.320395,\quad r_0=24/25,\quad
 c_0=1-1/(2r_0^2)=527/1152,\quad
 \alpha=62290/10^6,\quad \beta=62288/10^6.
$$

For $d\ge D$, the number $n(s)$ of unit-separated points in any ball of radius $s\ge1$ in $\mathbb R^d$ satisfies

$$
                  n(s)\le 4\cdot10^6 d (B_0 s)^d. \tag{13}
$$

**Cap reduction.** Lift the points $v$, measured from the ball center, to $(v,\sqrt{s^2-|v|^2})$ on the sphere of radius $s$ in $\mathbb R^{d+1}$. Distances can only increase. A random cap of half-angle $\arcsin(r_0/s)$ contains in expectation at least $n(s)(r_0/s)^d/(2d)$ points. Indeed its measure is the ratio of integrals of $\sin^{d-1}\theta$ over the cap angle and over $[0,\pi]$. The denominator is at most 2, and inserting $\cos\theta$ in the numerator gives $(r_0/s)^d/d$. The cap lies in the ball of radius $r_0$ centered on its axis at distance $\sqrt{s^2-r_0^2}$ from the origin. Project radially about that center to unit directions. The center cannot itself be a point of a multi-point cap. If the radial lengths are $a,b\in(0,r_0]$, the cosine between two directions is at most $(a^2+b^2-1)/(2ab)\le c_0$. The fraction increases in either length since both lengths are below one.

We show that in dimension $n=d+1$ such a unit code has size at most $2\cdot10^6 (B_0 r_0)^d$. This suffices for (13).

**Polynomial kernels.** Use the uniform probability measure on the unit sphere in $\mathbb R^n$. Let $\mathcal H_i$ be the part of the restrictions of polynomials of degree at most $i$ orthogonal to all lower degrees. Its dimension is

$$
 h_i={n+i-1\choose i}-{n+i-3\choose i-2},
$$

where negative lower indices give zero. Indeed, the polynomials vanishing on the sphere are multiples of $|v|^2-1$. Division in the last coordinate leaves a remainder linear in that coordinate which vanishes for both signs over the open unit ball in the other coordinates. Subtract the resulting dimensions at two successive degrees.

Sum $f(v)f(w)$ over an orthonormal basis of $\mathcal H_i$. This kernel is basis independent, positive semidefinite, rotation invariant, and has constant diagonal $h_i$ by integration. It is a polynomial in $z=v\cdot w$ of degree at most $i$. To see this, fix $v$ on the first axis and evaluate at $(z,\pm\sqrt{1-z^2},0,\ldots)$, averaging the two signs. Divide the kernel by $\sqrt{h_i}$ and call the resulting polynomial $P_i(z)$. For fixed $v$, integrating in $w$ shows that these polynomials are orthonormal for the cosine distribution, with $P_i(1)=\sqrt{h_i}$. Their degrees are exactly $i$ by orthogonality and dimension. Their parity follows from symmetry of the distribution. Hence

$$
 zP_i=b_iP_{i+1}+b_{i-1}P_{i-1},\qquad
 b_i=\sqrt{\frac{(i+1)(n+i-2)}{(n+2i-2)(n+2i)}},\quad b_{-1}=0 .
 \tag{14}
$$

Indeed multiplication by $z$ is symmetric, lower terms vanish by orthogonality, and the diagonal vanishes by parity. Evaluation at 1 determines $b_i$ recursively. Substitution of $h_i$ gives $b_i\sqrt{h_{i+1}/h_i}=(n+i-2)/(n+2i-2)$ and $b_{i-1}\sqrt{h_{i-1}/h_i}=i/(n+2i-2)$, verifying the recursion.

**Spectral estimate.** Truncate this tridiagonal matrix to $0,\ldots,m$ with $m=\lfloor\alpha d\rfloor$. Its largest eigenvalue $\lambda$ has a nonnegative unit eigenvector $v$, since taking absolute values cannot decrease the Rayleigh quotient. On the last 1000 indices, all internal edges have $i\ge\beta d$. From (14),

$$
 b_i^2=\frac{i(i+d)+d-1}{(2i+d)^2-1}
 \ge \frac{\beta(1+\beta)}{(1+2\beta)^2},
$$

using monotonicity of $w(1+w)/(1+2w)^2$ for $w\ge0$. Test with the positive sine vector $\sin(j\pi/1001)$, $1\le j\le1000$, supported there. The sine addition formula gives

$$
 \lambda\ge\frac{2\sqrt{\beta(1+\beta)}}{1+2\beta}
              (1-5/10^6)>c_0+10^{-6}.
 \tag{15}
$$

Here $\cos(\pi/1001)\ge1-\pi^2/(2\cdot1001^2)>1-5/10^6$, using $\pi^2<10$ (also certified below).

Put $Q=\sum_{i=0}^m v_iP_i$. Then

$$
 (z-c_0)Q^2=(\lambda-c_0)Q^2+b_m v_m QP_{m+1}.
$$

Both product kernels on the right are positive semidefinite, by tensoring their Gram vectors. For a code of size $K$, the sum of $Q^2$ over ordered pairs including the diagonal is at least $K^2$. Indeed for a Gram representation $Q(v\cdot w)^2=\langle H(v),H(w)\rangle$, the spherical mean of $H$ has inner product 1 with each $H(v)$ by orthonormality, hence has norm 1. Apply Cauchy–Schwarz to the code sum against this mean. The left side has nonpositive off-diagonal entries. Thus

$$
 (\lambda-c_0)K^2\le K(1-c_0)Q(1)^2
 \le K\sum_{i\le m}h_i\le K{d+1+m\choose m}.
$$

Finally ${d+1+m\choose m}\le2{d+m\choose m}\le2\exp[dH(\alpha)]$, where
$H(w)=(1+w)\log(1+w)-w\log w$.
This follows from the binomial theorem with success probability $m/(d+m)$ and monotonicity of $H$. The strict inequality $H(\alpha)<\log(B_0 r_0)$ is checked with rational log bounds in Section 8. This proves (13).

## 5. Proof of Theorem 1

For each site let $n_i(s)$ count its other neighbors through distance $s$. Summing $v^{3-d}=2^{3-d}+(d-3)\int_v^2 s^{2-d}\,ds$ for $1\le v\le2$ and using (13) gives

$$
 \sum_{j\ne i:\ s_{ij}\le2}s_{ij}^{3-d}
 \le 4\cdot10^6 d B_0^d\left(8+(d-3)\int_1^2s^2\,ds\right)
 \le 16\cdot10^6 d^2 B_0^d. \tag{16}
$$

This step avoids any loss exponential in $d$ from shell discretization.

By (9) the sum of collision probabilities at any one vertex is at most

$$
 128\cdot10^6 d^4 B_0^3(B_0 F(e_M,A))^{d-3}.
$$

At $e_M=e$ satisfying (2) this is strictly below $1/d$. In detail, $B_0/B<1-3\cdot10^{-6}$ and

$$
 \log(128\cdot10^6 B_0^3)+5\log d-3\cdot10^{-6}(d-3)<0
$$

at $D$, with negative derivative thereafter. By continuity at fixed $d,e$, the strict load and radius bounds persist for sufficiently large $M$, including when $BF(e,A)=1$. Equations (8) and (7) now give (2). In particular no limit in $d$ has been taken inside a thermodynamic integral.

For the close-packing claim take $e\downarrow0$ in (2), first with the initial row of the table and then with $A=1/(2\sqrt{1-1/B})$, using (11). Since $1.01501[1-(1+2/D)/D]>1.015$, this gives both assertions. A closed-form weaker alternative to the table, from (11), permits

$$
 A\le \frac{1}{2\sqrt{1-1/(B\sqrt{1-e})}}
$$

when $B\sqrt{1-e}>1$, still requiring $Ae<1/2$. The sharper table uses (1) itself. The implications for (U) follow by taking a fixed gap, for which its denominator is constant.

## 6. Proof of Theorem 2, parts 1, 2 and 4

### Close packing with a mean degree constraint

We first show that for fixed $A>1/2$,

$$
 \limsup_d Z_d^{1/d}p(A)<1\quad\Longrightarrow\quad\liminf_d a_d\ge A.
 \tag{17}
$$

This requires care with high-degree sites. A maximum-degree assumption would not give (4).

At fixed $d$ take $h>0$ and a subsequence of sets for which the mean degree through $1+h$ is at most $Z_d+1$. Such a choice follows from (3). Put $T=d^2(Z_d+1)$. At most a fraction $1/d^2$ have degree above $T$. Give these exceptional sites radius $e_M/4$, and all others radius $Ae_M$. For all sufficiently small fixed $e>0$ and then sufficiently large $M$, both $Ae_M<1/2$ and $(2A-1)e_M<h$. All possible collisions are then on the counted graph.

Condition arbitrarily on the displacements of the exceptional sites. They cannot collide with one another. A collision between an ordinary and an exceptional site requires the ordinary displacement in units of $e_M$ to have projection at least $3/4$ toward the other site. Between two ordinary sites the sum of the two inward projections must be at least 1. These necessary conditions follow by projecting the final separation on the initial line of centers, since $s_{ij}-t_M\ge e_M$.

For a uniform unit ball vector the coordinate density is proportional to $(1-v^2)^{(d-1)/2}$, with normalizer at most $d$ for $d\ge4$, again by integration on $[-1/d,1/d]$. Thus a mixed event has probability at most $d\,p(A)^{d-1}$, since

$$
       (1-9/(16A^2))_+\le p(A)^2 .
$$

For two ordinary sites use $(1-v^2)(1-w^2)\le[1-(v+w)^2/4]^2$ on $[-1,1]^2$, by the arithmetic-geometric mean and $v^2+w^2\ge(v+w)^2/2$. On $v+w\ge1/A$ this is at most $p(A)^2$. Integrating over the square gives probability at most $4d^2 p(A)^{d-1}$.

Each remaining variable therefore has incident load at most $\delta_d=4d^2 T p(A)^{d-1}$, exponentially small under (17)'s hypothesis. The conditional bound (8) holds uniformly, so it holds after averaging the exceptional moves. Now (7) followed by the fixed-$d$ close-packing limit gives, for all sufficiently large $d$,

$$
 \log a_d\ge\log A-d^{-2}\log(4A)-(1+4\delta_d)/d .
$$

This proves (17). If (4) failed, choose a subsequence on which $\limsup Z_d^{1/d}<1/p(a)$, then $A>a$ close enough to preserve the strict inequality with $p(A)$. Equation (17) contradicts $\limsup a_d\le a$. Taking arbitrary fixed $A$ proves divergence when $\limsup Z_d^{1/d}\le1$.

### How many sites can have few contacts?

Let $H_d\ge0$ be any cutoff with $\log(1+H_d)=o(d)$. Write $z_i(h)=\#\{j\ne i:s_{ij}\le1+h\}$ and

$$
 f_d=\lim_{h\downarrow0}\limsup_{M\to\infty}
       M^{-1}\#\{i:z_i(h)\le H_d\}.
$$

Define $\ell_d=\log(d^6(1+H_d))$ and $A_*=\sqrt{(d-1)/(4\ell_d)}$. For large $d$, $A_*>1/2$. Repeat the exceptional-site argument with threshold $H_d$ and ordinary radius $A_* e_M$. The load is at most $4d^2 H_d p(A_*)^{d-1}\le4/d^4$ since $1-z\le\exp(-z)$. For each $d$ choose $h$ and then a subsequence giving ordinary fraction at least $f_d-\xi$, for any $\xi>0$. From (7)–(8), followed by $e\downarrow0$ and $\xi\downarrow0$,

$$
     a_d\ge \tfrac14(4A_*)^{f_d}\exp[-(1+16/d^4)/d].
$$

Since $A_*\to\infty$, bounded $a_d$ forces $f_d\to0$. For polynomial cutoffs it forces $f_d=O(1/\log d)$. This proves part 4.

### Fixed positive gap with an average over shells

Fix $e>0$, $A>1/2$, $Ae<1/2$, and $t+2Ae<S\le2$. We prove the implication

$$
  \limsup_d W_d(S)^{1/d} F(e,A)<1
      \quad\Longrightarrow\quad \liminf_d L_d(e)\ge A . \tag{18}
$$

For this estimate we can omit a vanishing fraction of sites and correct the physical scale. This is why $e$ is held positive here.

For each fixed $d$ take a subsequence where the average in (3) is at most $W_d(S)+1$. Discard the $\lceil M/d^2\rceil$ sites of highest individual weighted sum. For each remaining site the sum is at most $d^2(W_d(S)+1)$. With $N=M-\lceil M/d^2\rceil$ use the rescaling after (7) at the **original target density**, so

$$
 t_M\to t'_d=t(1-d^{-2})^{-1/d}, \qquad e'_d=1-t'_d\to e .
$$

For large $d$, $e'_d>0$. For large $M$ all potential collisions are within $S$ and $Ae_M<1/2$. By (9) the load is at most
$8d^4(W_d(S)+1) F(e_M,A)^{d-3}$.
Since $F(e,A)<1$ by (11), the strict hypothesis in (18) still holds with $W_d+1$, and continuity allows replacement of $e$ by $e'_d$ in the exponential rate. Thus for all sufficiently large $d$ the load is below $1/d$ for sufficiently large $M$. Applying (7)–(8) gives

$$
 \log L_d(e)\ge \log A+\log(e'_d/e)+\log(t/t'_d)-(1+2/d)/d.
$$

This proves (18). If (5) failed at its first inequality, pass to a violating subsequence, increase $a$ slightly to $A$ so that the strict radius, cutoff and rate inequalities still hold, and use (18). This contradicts (U) and $\limsup a_d\le a$. The second inequality is (11). The denominator $F(e,a)$ is positive, as is seen by taking $4a^2u$ slightly above 1 in (12).

## 7. Quantitative sparse-contact bound

We give a second volume argument to resolve degrees of order $d$ without losing a factor $\sqrt{\log d}$. It also allows all the contact projections to be dependent.

**Gaussian slab inequality.** Under a centered isotropic Gaussian measure (scalar covariance times identity), the probability of an intersection of symmetric slabs through the origin is at least the product of the individual probabilities. Here is a proof for the finite family we need. For a convex centrally symmetric intersection $C$ of previous slabs, slice along the unit normal of the next slab at coordinate $z$. The Gaussian measure in the transverse variables of this slice is even and nonincreasing in $|z|$. To see this, first intersect with any transverse ball centered at zero, applied as a cylinder. The sections at $\pm z$ have equal volume. Their appropriate convex combination is contained in the section at every intermediate coordinate and has at least the same volume. Integrate over ball radii by writing the transverse Gaussian density as the integral of indicators of its superlevel balls. Finally two nonincreasing functions of the same variable $|z|$ have nonnegative covariance, by integrating the product of their differences at two independent copies. Apply this to the section measure and the new slab indicator, then induct.

For completeness, the volume fact just used follows from the multiplicative Brunn–Minkowski inequality for compact convex sets $C_1,C_2$ in dimension $k$,

$$
 |(1-\theta)C_1+\theta C_2|\ge |C_1|^{1-\theta}|C_2|^\theta,\quad 0<\theta<1 .
$$

For intervals this is weighted arithmetic-geometric mean. For positive volumes $V_i$, slice by the first coordinate and denote the slice volumes by $f_i$. Match the two quantiles $z_i(q)$ of the densities $f_i/V_i$, $0<q<1$. On the interior of the projection interval the slice volumes are positive and continuous (by the induction inequality applied to slices of the same body, their logarithms are concave there). Hence $z_i'=V_i/f_i(z_i)$. At $z=(1-\theta)z_1+\theta z_2$ the new slice volume is at least $f_1(z_1)^{1-\theta} f_2(z_2)^\theta$ by induction. Multiply by $z'\ge(z_1')^{1-\theta}(z_2')^\theta$ and integrate over $q$ to obtain the claim. Zero volumes are trivial. This proves the ingredient of the slab argument without an external correlation theorem.

**Application.** Write $q=Z_d/d$. Let $b>0$, $0<\eta<1$, $P_b=\Pr\{|N(0,2b^2)|\le1\}$, and

$$
     \tau=-\tfrac q2\log P_b,\qquad J(\eta)=\tfrac12[-\eta-\log(1-\eta)].
$$

If $\tau<J(\eta)$, then

$$
 a_d\ge \frac{\sqrt{2\pi}\,b}{V_d^{1/d}}
       \exp[(1-\eta)/2-\tau-1/d]
 \ \ge\ b\sqrt d\,\exp[-\eta/2-\tau-1/d]. \tag{19}
$$

Indeed, for any small $\xi>0$ use (3) to select $h>0$ and infinitely many reference sets of mean degree at most $Z_d+\xi$ through $1+h$. With $m=dM$ scalar coordinates let $Y_i$ be independent Gaussian vectors of covariance $b^2 I_d$. Require all coordinates bounded in absolute value by $K$, and require on each counted unordered edge

$$
 \left|\left\langle Y_i-Y_j,(v_i-v_j)/s_{ij}\right\rangle\right|\le 1 .
$$

The Gaussian slab inequality gives probability at least $\exp(-m\tau')$ with
$\tau'=-(Z_d+\xi)\log P_b/(2d)-\log\Pr\{|N(0,b^2)|\le K\}$.
Take $\xi$ small and $K$ large so $\tau'<J(\eta)$. The probability of $\sum_i |Y_i|^2<(1-\eta)b^2m$ is at most $\exp[-m J(\eta)]$, by applying Markov's inequality to the negative exponential of the normalized sum with parameter $\eta/[2(1-\eta)]$, using the one-dimensional Gaussian integral. Removing that inner ball leaves at least half the slab probability lower bound for large $M$. On the remainder the joint density is at most $(\sqrt{2\pi}b)^{-m}\exp[-m(1-\eta)/2]$. Division gives a Lebesgue volume lower bound.

Use $e_M Y_i$ as the moves. At fixed $d,h,K$, for sufficiently small $e$ and large $M$, $2e_M K\sqrt d<\min(h,1)$. The coordinate bounds keep assignments disjoint and uncounted pairs safe. For counted pairs the projected final distance is at least $s_{ij}-e_M\ge t_M$. Insert the volume just obtained, multiplied by $e_M^m$, in the assignment calculation (7). Take $M\to\infty$, then $e\downarrow0$, then $\xi\downarrow0,\ K\to\infty$. This proves the first bound in (19). Integrating $\exp[-d|v|^2/2]$ over the unit ball and comparing with the whole space gives $V_d^{1/d}\le\sqrt{2\pi\exp(1)/d}$, proving the second.

The usual exponential Markov bound for a normal variable, by completing the square, gives $1-P_b\le2\exp[-1/(4b^2)]$. For bounded $q$, take $\eta=1/2$ and $b$ a sufficiently small positive constant. For $q\to\infty$, put $l=\log q$, $b=1/(2\sqrt{l+2\log l})$, $\eta=4/\sqrt l$ for large $l$. Then $\tau\le2/l^2<J(\eta)$, since $J(\eta)\ge\eta^2/4$. This proves (6). More generally taking $b=1/(2\sqrt{\log(128(1+q))})$ and $\eta=1/2$ gives $\tau\le1/64<J(1/2)$ for all $q$, hence a constant times $\sqrt{d/\log(128(1+q))}$.

Lastly the ideal gas bound $Q_N\le (N/\rho)^N/(N!\Lambda^{dN})$ and $\log N!=N\log N-N+o(N)$ (integral comparison) give

$$
 L_d(e)\le (\rho_*V_d)^{-1/d}/e. \tag{20}
$$

If $Z_d\le d^C$, the preceding lower bound gives $\log a_d\ge(\tfrac12-o(1))\log d$. For $w=|\log e_m|$, (U) and (20) imply $(\tfrac12-o(1))\log d\le w+O(1)+o(1)(1+w)$ under the density proviso. Thus $w\ge(\tfrac12-o(1))\log d$, as claimed.

## 8. Verification, context and remaining gap

### Finite certificates

The accompanying verifier uses integer and rational arithmetic throughout. The following details specify the numerical steps of the proof.

* For (15), the positive integral of $x^4(1-x)^4/(1+x^2)$ from 0 to 1 equals $22/7-\pi$ by division, giving $\pi^2<10$. After the cosine bound both sides of (15) are positive, so their squares can be compared exactly.
* For the code exponent and load, reduce each log argument to $2^k x$ with $1\le x\le2$. Put $z=(x-1)/(x+1)$. Integrating a geometric series gives the lower sum $2\sum_{j=0}^{39}z^{2j+1}/(2j+1)$ for $\log x$ with error in $[0,2z^{81}/(81(1-z^2))]$. Apply the same rule to $\log 2$, reversing bounds for a negative multiplier. The certified slack $\log(B_0 r_0)-H(\alpha)$ exceeds $37/10^7$.
* For the table, split $[0,1]$ at the zero of $2-e(1+4A^2u)$ if interior. On either side $1-B^2G$ has degree at most three. On any rescaled subinterval its cubic Bernstein coefficients $a,b,c,d'$ give a lower bound by their minimum, since their basis functions are nonnegative and sum to one. The endpoints give $a,d'$. The values at $1/3,2/3$, multiplied by 27, give $8a+12b+6c+d'$ and $a+6b+12c+8d'$. Bisect until all coefficients are positive. All ten rows terminate at depth at most eight. This certifies entire intervals of $u$.
* Cleared polynomial identities are checked on Cartesian grids with more distinct points than the separate degrees. The recurrence check includes finite binomial examples. The remaining checks include the local probability margins, Gaussian tail constants and finite normalization loss. Each of eleven mutations must fail at its intended check. Any surviving mutation, wrong rejection or failed positive check aborts the run.

The verifier certifies finite algebra and inequalities. The geometric arguments, probability comparisons and limit passages are mathematical proofs for expert review.

### Relationship to earlier work

The [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011308/) concerns the equilibrium solid. [Three simple scenarios for high-dimensional sphere packings, Section III A and Eq. (7)](https://arxiv.org/pdf/2109.03063) motivates the free-volume ansatz and discusses lower bounds by independently shrinking cells. [On the hard sphere model and sphere packings in high dimensions](https://arxiv.org/abs/1707.00476) studies entropy via random hard-sphere configurations at prescribed density scales. The comparison here starts from **any** sequence attaining the specified close-packing density. It controls the volume lost to simultaneous collisions, including a curvature term that survives at the exponential scale. It converts this control into necessary conditions on the contact distribution and the weighted number of neighbors on the stable branch.

The geometry in Section 4 uses established ideas from [Sphere packing bounds via spherical codes, Section 2](https://arxiv.org/pdf/1212.5966) and [Spectral approach to linear programming bounds on codes, Section on spherical codes](https://arxiv.org/pdf/cs/0512025). No improvement of the classical code exponent is claimed. The local lemma, Gaussian slab inequality and volume comparison have been derived here in the forms needed. Apart from the explicit hypotheses of Section 1, the background used is elementary real analysis and integration (including slicing, changes of variables and the Gaussian integral), finite-dimensional linear algebra (including the symmetric matrix variational principle), elementary probability and calculus. No high-dimensional phase diagram, packing conjecture or numerical simulation is used as a theorem.

### Open gap

There is no proof here that actual stable close packings have subexponential contact counts or violate the shell constraints. There is also no upper bound here matching (2) for the unrestricted integral. The ideal-gas estimate (20) permits a factor of order $1/e$ at small gaps. The exact pair rate controls a trial distribution, while the true integral includes all displacement patterns and competing configurations. Its leading correction could therefore be larger. Neither a dimension-independent upper bound on $a_d$ nor a decision of (U) for the physical stable branch follows. The conditional contradictions require geometric or coexistence information which the card does not supply.
