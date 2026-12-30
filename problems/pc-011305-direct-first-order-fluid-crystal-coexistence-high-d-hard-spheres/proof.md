# Fluid thermodynamics and a necessary fluctuation condition for hard-sphere coexistence

**PC-11305 · Partial Result**

## 1. Results

Use the exclusion distance as unit of length and normalize Lebesgue measure
so that the unit ball has volume one. Thus the measure is ordinary volume
divided by the ordinary unit ball volume. Write
$$
 B=B(0,1),\quad K=1_B,\quad v=K*K,\quad
 T=K^{*3}(0),\quad R=K^{*4}(0)=\int v^2.
$$
All spatial integrals and convolutions use this measure. Contact conventions on
null sets do not affect the results. The spheres have radius $1/2$.
The intensity $r$ is $2^d$ times the packing fraction. The activity
$z$ uses the same volume convention. In units with thermal energy one,
the chemical potential is $\log z$ up to the choice of reference.
Let $p$ be log grand partition function per unit volume and $f$ be
**minus** log canonical partition function per unit volume, both in the
thermodynamic limit. Both partition functions include the factor $1/n!$.
Explicitly, in expanding cubes $\Lambda$, $V=|\Lambda|$, write
$$
 Z_n(\Lambda)=\frac1{n!}\int_{\Lambda^n}
    \prod_{i<j}(1-K(x_i-x_j))\,dx_1\cdots dx_n,\qquad Z_0=1,
$$
$$
 p(z)=\lim_{V\to\infty} V^{-1}\log\sum_{n\ge0}z^n Z_n(\Lambda),
 \qquad f(r)=-\lim_{V\to\infty} V^{-1}\log Z_{\lfloor rV\rfloor}(\Lambda).
$$
The order of limits throughout is infinite volume first at fixed $d$,
then large $d$. All logs are natural.

Let $S$ be the reciprocal of the magnitude of the negative spectral
minimum of convolution by $K$ on $L^2$. Put
$$
 a=(1-\log 2)/2,\qquad z_*=(1-e^{-0.001d})S,
 \qquad W(x)e^{W(x)}=x,\quad W(x)\ge0\quad(x\ge0).
$$

**Theorem 1 (fluid range and equation of state).** For all sufficiently
large $d$, the unique Gibbs fluid and analytic, strictly convex canonical
free energy extend at least through the scaled density
$$
 W(S)-e^{-0.0009d}
 =a d+2^{-2/3}\alpha_1 d^{1/3}-\tfrac56\log d+O(1),
 \tag{1}
$$
where $-\alpha_1$ is the first negative Airy zero. In fact, uniformly for
$0<z\le z_*$, with $r=r(z)$, one has
$$
\begin{aligned}
 \log z &= \log r+r+\tfrac12 T r^2-\tfrac12 R r^3+O(e^{-0.273d}),\\
 f(r)&= r(\log r-1)+\tfrac12r^2+\tfrac16 T r^3-\tfrac18 R r^4
                +O(r e^{-0.273d}),\\
 p(z)&= r+\tfrac12r^2+\tfrac13 T r^3-\tfrac38 R r^4
                +O(r e^{-0.273d}).
\end{aligned} \tag{2}
$$
Here $T^{1/d}\to\sqrt{3/4}$ and $R^{1/d}\to\sqrt{16/27}$.
The four-cycle term is resolved on the scale $r\asymp d$.
This is a uniform asymptotic result. We make no assertion that the
four-cycle is the entire fourth virial coefficient at fixed dimension,
or that an infinite virial series converges here.

In particular, any first coexistence with a distinct higher density must
have its low-density endpoint above the guaranteed interval in (1).
A separate Gibbs phase also cannot occur inside this interval. The
leading constant $a=0.15342\ldots$ exceeds
$\log(2/\sqrt3)=0.14384\ldots$ in [G, Corollary 1.10]. The activity
criterion itself is unchanged. For a concrete example, at $d=20000$
and $z=(233/200)^d$ we prove $3046<r<3047$ and
$|\log(z/r)-r|<10^{-260}$ without asymptotic error constants.

**Theorem 2 (test for possible coexistence beyond that range).**
Fix $0\le b<\log\sqrt2$, let $0<z\le e^{bd}$, and set
$$
 q_b=\sqrt{e^{2b}(1-e^{2b}/4)}<1 .
$$
For **every stationary grand canonical Gibbs state**, without a mixing
assumption,
$$
 r\ge W(z)-O_b((1+d)^2 q_b^d). \tag{3}
$$
Consider a state with $r\le Md$ for fixed $M$. Let
$A_x(X)=1\{X\cap B(x,1)=\varnothing\}$ and
$Q=z\int_B A_x\,dx$. Under the state reweighted proportionally to
$(1-s)^{N_B}$, $0\le s\le1$, denote variance by
$\operatorname{Var}_s$. At $s=1$ this means conditioning on an empty
ball. Then
$$
 \mathcal V:=\int_0^1(1-s)\operatorname{Var}_s Q\,ds
 =r+\log r-\log z+O_{b,M}((1+d)^2q_b^d). \tag{4}
$$
Consequently, two such equilibrium states at common activity with
$r_+>r_-$ must satisfy
$$
 \mathcal V_+-\mathcal V_- =
 r_+-r_-+\log(r_+/r_-)+O_{b,M}((1+d)^2q_b^d). \tag{5}
$$
A periodic crystal can be averaged over its translation cell to apply
this statement. The variances then include the randomness of the origin.

**Theorem 3 (a local obstruction without a density ceiling).**
Suppose $0\le b<0.1825$ and $0<z\le e^{bd}$.
For any two stationary Gibbs laws at this activity, a gap
$r_+-r_-\ge d^{-k}$ with fixed $k\ge0$ forces an exponentially
small birth-death Rayleigh quotient in the **original upper state**.
One of two explicit observables supported within distance two of the
origin has quotient at most
$$
 O_{b,k}((1+d)^{2+2k})
 \exp[-d(0.251-\tfrac{11}{8} b)] .
$$
This includes a range of activities above $S$, with no assumption
that the denser state has $r=O(d)$. There is no spatial averaging
over growing boxes in the test observable. For a crystal, the original
law in this assertion means its stationary translation average before
applying any local weight.

These theorems do not require existence of a crystal. The first uses a
known uniqueness theorem. The other two give necessary conditions even
when uniqueness is unavailable. The identity of the first new phase
remains open.

## 2. Inputs and thermodynamic conventions

A Gibbs state here satisfies the Dobrushin–Lanford–Ruelle conditional
law. In any bounded window, given the exterior packing, the weights are
$z^n/n!$ times product volume on the compatible packings. A
configuration-independent positive choice of reference for chemical
potential is immaterial if used consistently. The empty-window
probability is at least $e^{-z|\Lambda|}$ by comparison of its
conditional partition function with the ideal gas. Local counts are
bounded at fixed dimension by disjointness of balls of radius $1/2$.

We call equilibrium phases Gibbs phases at the imposed activity.
In the unique regime translation and rotation invariance follow by
uniqueness and symmetry. We use “fluid” in the sense of this unique
mixing regime with analytic thermodynamic functions. A canonical
coexistence interval means two densities attaining the same supporting
line with slope $\log z$ and intercept $-p(z)$.

We use the following external results.

* [G] [Uniqueness, analyticity and mixing for Gibbs point processes via spectral gaps](https://arxiv.org/pdf/2606.28009v1),
  Theorems 1.1, 1.7, 1.9, 1.12, Proposition 7.1 and its proof,
  Section 8.1 and Appendix A. For a nonnegative exponentially decaying
  interaction (decay measured on $1-e^{-\phi}$), the subthreshold
  gas is unique, has strong spatial mixing, and has analytic pressure.
  Here $1-e^{-\phi}=K$ has bounded support. For $0<z<S$,
  $r=zp'(z)$ is analytic with positive derivative and
  $f(r)=r\log z-p(z)$. In particular $f'(r)=\log z$.
  These statements use a spectral threshold defined by the bottom of
  the convolution spectrum. In [G]'s unit-particle-volume convention
  the activity and intensity must be multiplied by $2^d$ to obtain ours.
  Pressure is divided by the new volume and the canonical integral uses
  the new product measure, accounting for the linear change of reference
  in $f$. Equivalently apply the theorems after a coordinate dilation
  giving exclusion volume one.
* The finite-volume Poincaré criterion in [G, Theorem 1.12] gives,
  for every activity field $0\le\lambda(x)\le z<S$ and bounded local
  observable $F$,
  $$
    \operatorname{Var}F\le (1-z/S)^{-1}\mathcal D_\lambda(F),\qquad
    \mathcal D_\lambda(F)=E\int\lambda(y)A_y(X)
        [F(X\cup\{y\})-F(X)]^2dy . \tag{6}
  $$
  Indeed the interaction quadratic form on $\sqrt\lambda\,g$ is bounded
  below by $-\|\sqrt\lambda\,g\|_2^2/S\ge-(z/S)\|g\|_2^2$.
  The insertion form of the Dirichlet integral follows by matching
  configurations before and after a birth. To pass to infinite volume
  in (6) for the local tilts used below, first take expanding free boxes
  in the uniform gas. Strong spatial mixing gives total variation
  convergence on each fixed window, by conditioning the infinite gas on
  the exterior and observing that its boundary activity change is confined
  to a strip of width one. The same argument away from the boundary,
  followed by volume averaging, identifies its intensity with $zp'(z)$.
  Multiplying by a bounded local weight with positive expectation
  preserves local convergence after normalization. Both sides of (6)
  depend on bounded local observables since the interaction is of finite
  range. Thus (6) applies also at a tilt setting activity zero on a bounded
  set. We use (6) only for the fluid theorem.
* We use the sharp Young convolution inequality in Euclidean space,
  e.g. [Closure properties of solutions to heat inequalities](https://arxiv.org/abs/0806.2086).
  For $1<p_i<\infty$, $\sum_{i=1}^n 1/p_i=n-1$, the sup norm of
  the convolution is bounded by
  $\prod_i C_{p_i}^{d}\|u_i\|_{p_i}$, where
  $C_p^2=p^{1/p}/(p')^{1/p'}$, $1/p+1/p'=1$.
  Rescaling the volume measure cancels on both sides. For equal
  exponents $n/(n-1)$ the factor is
  $$
    H_n=\left(\frac{n^{n-2}}{(n-1)^{n-1}}\right)^{d/2}. \tag{7}
  $$
* We use Stirling's formula, the ordinary Euclidean volume formula for
  balls, and standard integration and calculus. The special-function
  inputs for translating $S$ and bounding it at one finite dimension
  are specified in Section 8.

For context, [Three simple scenarios for high-dimensional sphere packings](https://arxiv.org/abs/2109.03063)
poses the phase question and uses fluid and crystal entropy assumptions.
The local uncovered-set methods in [On the hard sphere model and sphere packings in high dimensions](https://arxiv.org/abs/1707.00476)
and [New lower bounds on kissing numbers and spherical codes in high dimensions](https://arxiv.org/abs/2111.01255),
especially Section 3 of the latter, are relevant to the one-sided
density estimate. We claim no priority for the idea of estimating a
local available volume or for the virial diagrams. Here the set of
insertions is tested against **all** particles, including those in the
window. We use its variance along a field interpolation to get a
two-sided thermodynamic estimate and a coexistence constraint.

## 3. Varying a local activity

For a measurable compactly supported $0\le h\le1$, define
$$
 L(h)=-\log E\prod_{x\in X}(1-h(x)),\qquad
 E_s F=\frac{E[F\prod_{x\in X}(1-sh(x))]}{E\prod_{x\in X}(1-sh(x))},
 \qquad w=1-sh .
$$
The tilted conditional law has activity $zw$. Write
$$
 Q_h=z\int h(x)A_x\,dx,\quad m(s)=E_s Q_h,\quad V(s)=\operatorname{Var}_s Q_h,
 \qquad
 C(s)=z^2 E_s\iint h(x)h(u)K(x-u)A_x A_u\,dx\,du .
$$
In a conditional partition function, designating one particle in a sum
over particles cancels one factor of the factorial. Integrating over its
location last yields the insertion formula
$$
 E_s\sum_{x\in X}G(x,X\setminus\{x\})
 =E_s\int zw(x)A_x G(x,X)\,dx. \tag{8}
$$
This holds for bounded local integrands of bounded spatial support by
conditioning on a window containing that support. Iteration is permitted.
In the stationary untilted law, $z E A_x=r$, and
$L(K)=\log(z/r)$.

Differentiate the bounded-degree weight polynomial, using (8) for the
one designated point. For $s<1$, the factor $h(x)/w(x)$ from
differentiation cancels $w(x)$ in (8). Since insertion at $x$
changes $Q_h$ by $-z\int h(u)K(x-u)A_u\,du$, this gives
$$
 \frac{d}{ds} L(sh)=m(s),\qquad
 m'(s)=C(s)-V(s),\qquad m(0)=r\int h . \tag{9}
$$
In detail, the differentiated numerator divided by the normalizer in
$m$ is $-E_s Q_h^2+C(s)$, and the denominator contributes
$+m(s)^2$. Positivity from the empty window extends the identities
to the endpoints by continuity. In particular
$$
 L(h)=m(0)+\int_0^1(1-s)[C(s)-V(s)]\,ds. \tag{10}
$$

For the random function $u=h A$ we have $0\le u\le1$ and
$\int u=Q_h/z$. The integrand before expectation in $C$ is bounded
by sharp Young with reciprocal exponents $(1-t,2t,1-t)$,
$0<t<1/2$, applied to $u,K,\widetilde u$ with reflection as
needed. The bound is
$$
 z^{2t}(C_{1/(1-t)}^2 C_{1/(2t)})^d Q_h^{2-2t}.
 \tag{11}
$$
Also, writing $D_s$ for the insertion integral in (6) at activity $zw$,
without yet assuming a variance bound, we have
$$
 D_s(Q_h)\le z^3 E_s\int (K*u)^2
 \le H_4 z^{3/2} E_s Q_h^{3/2}. \tag{12}
$$
The first inequality drops $w A\le1$, and the second uses (7) for
two copies of $K$ and two of $u$, reflected where necessary.

## 4. A bound without uniqueness and the fluctuation obstruction

Set $h=K$, $A=e^{2b}$ and $t=(2-A)/(4-A)$, so $0<t\le1/3$.
The logarithm of the coefficient of $Q^{2-2t}$ in (11), divided by $d$,
is at most
$$
 -(1-t)\log(1-t)-t\log2+(\tfrac12-t)\log(1-2t)+2bt
 =\log q_b .
$$
Thus with $c=q_b^d$, using $x^{2-2t}\le1+x^2$ for $x\ge0$,
$$
 C\le c(1+m^2+V),\qquad m'\le c(1+m)^2-(1-c)V .
$$
If $c(1+r)\le1/2$, integration of the differential inequality for
$1/(1+m)$ gives
$$
 1+m(s)\le \frac{1+r}{1-sc(1+r)},\qquad
 L(K)\le r+2c(1+r)^2 . \tag{13}
$$
For (3) it suffices to consider $r<W(z)\le \log(1+z)=O_b(1+d)$.
The inequality for $W$ follows from $1+x e^x\ge e^x$ for $x\ge0$.
Now (13) applies for large $d$, and $x+\log x$ has derivative at
least one. This proves (3).

If $r\le Md$, (13) gives $1+m\le2(1+r)$. By (10)
$$
 0\le\mathcal V=r-L(K)+\int_0^1(1-s)C(s)\,ds
 \le r+2c(1+r)^2+c\mathcal V .
$$
In particular $\mathcal V=O(1+r)$ and the integral of the conflict term
is $O(c(1+r)^2)$. This proves (4) and (5). All constants here can be
chosen uniformly over the states in question.

As an intermediate consequence, assume both densities are at most
$Md$ and the gap is at least $d^{-k}$. Then (5) implies
$\mathcal V_+\ge d^{-k}/2$ for large $d$. Since the weight integrates
to $1/2$, some $s$ has $V_+(s)\ge d^{-k}$. For this $s$,
(12) and (13) give
$$
 \frac{D_s(Q)}{\operatorname{Var}_s Q}
 \le O_M((1+d)^{2+k})\exp\left[-d\left(
 \tfrac12\log(27/16)-\tfrac32 b\right)\right]. \tag{14}
$$
Here $D_s$ uses the upper state. This first argument gives a test
in a reweighted law. We next remove the reweighting in the conclusion.

### 4.1. Proof of Theorem 3 in the original Gibbs state

Work in the upper law and write $r=r_+$, $L=L(K)$,
$\delta=d^{-k}\le1$. As $r\ge\delta$, $L=\log(z/r)\le bd+k\log d\le d/2$ for large $d$. Moreover $r-L\ge\delta/2$.
Indeed if $r_-\le d$, (13) for the lower state implies
$r_-+\log r_--\log z\ge-2q_b^d(1+d)^2$, and the function
$x+\log x$ has derivative at least one. If $r_->d$ the claim
follows from $L\le d/2$.

The quotient of a nonconstant observable $G$ is
$D_0(G)/\operatorname{Var}_0 G$. To improve (12) use sharp Young
with reciprocal exponents $13/16,13/16$ for the two copies of
$u$ and $11/16,11/16$ for $K$. Whenever $0\le u\le1$ is
integrable, this gives
$$
 z^3\int (K*u)^2\le J_d z^{11/8}(z\int u)^{13/8},\qquad
 J_d=(C_{16/13}^2 C_{16/11}^2)^d\le e^{-0.251d}.
$$
Indeed $J_d^{16/d}=3^3 5^5 16^{16}/(13^{13}11^{11})$.
The exponent $0.251-(11/8)b$ is positive in the stated range.

If $V(0)\ge\delta^2(1+r)^2/[128(1+d)^2]$, choose $G=Q$.
The improved (12) and $E Q^{13/8}\le1+r^2+V(0)$ give the claimed
bound directly. Otherwise,
take the exterior configuration $\xi=X\setminus B$ and define
$$
 T_\xi=\{x\in B:\xi\cap B(x,1)=\varnothing\},\qquad
 u_\xi=z|T_\xi|,\qquad H(\xi)=\log Z(T_\xi),\qquad
 G=F(\xi)=e^{-H(\xi)/2}.
$$
Here $Z(T)$ is the grand partition function at $z$ for centers
restricted to $T$, with empty exterior. In this subsection $T_\xi$
is a set, distinct from the triangle integral $T$. By the conditional
law, $F^2$ is the conditional probability of an empty ball, and
$E F^2=e^{-L}$. Both $Q$ and $F$ depend only on the restriction
to $B(0,2)$.

We record a uniform estimate with $D=2$,
$$
 H(\xi)\ge\min(u_\xi,Dd)-\epsilon_d,\qquad
 \epsilon_d=q_b^d(1+D^2d^2) . \tag{14a}
$$
Indeed, restrict to a measurable subset of $T_\xi$ of volume
$v_0/z$, with $v_0=\min(u_\xi,Dd)$, possible by nonatomicity.
Under the Poisson law on this subset of mean $v_0$, the expected
number of unordered conflicting pairs is at most
$q_b^d(1+v_0^2)/2$ by (11) with the subset indicator in place
of $u$. The expectation formula follows by conditioning on the
Poisson count and using its second factorial moment $v_0^2$.
Its partition function is $e^{v_0}$ times the probability of no
conflict. Apply the union bound and $\log(1-x)\ge-2x$ for
$0\le x\le1/2$ to obtain (14a) for large $d$.

By Chebyshev's inequality, with probability at least $1/2$,
$u_\xi\ge Q\ge r-\delta(1+r)/(8(1+d))$.
For $r\le d$ this is at least $r-\delta/8$, and for $r>d$
it is at least $7d/8$. Thus (14a), $r-L\ge\delta/2$ and
$L\le d/2$ give $H\ge L+\delta/4$ on the event for large $d$.
On this event $F\le e^{-\delta/8}\sqrt{EF^2}$.
Since $1-e^{-\delta/8}\ge\delta/16$ for $0<\delta\le1$, and
$E(F-\sqrt{EF^2})^2=2\sqrt{EF^2}(\sqrt{EF^2}-EF)\le2\operatorname{Var}F$, we have
$$
 \operatorname{Var} F\ge \delta^2 e^{-L}/1024 . \tag{14b}
$$

For the energy, insert at $y\notin B$ compatible with $\xi$.
Let $\Delta=H(\xi)-H(\xi\cup\{y\})$.
The conditional probability of compatibility with the interior points
is exactly $e^{-\Delta}$, by the ratio of partition functions.
Moreover
$$
 0\le\Delta\le z |T_\xi\cap B(y,1)|.
$$
Indeed the lost region can contribute at most its ideal gas partition
function as a multiplicative factor if its constraints are dropped.
Inserting inside $B$ leaves $F$ unchanged. For exterior insertions
the factor $e^{-\Delta}$ cancels the growth of the squared increment,
$$
 e^{-\Delta}\big(F(\xi\cup\{y\})-F(\xi)\big)^2
 = e^{-H(\xi)}(1-e^{-\Delta/2})^2
 \le e^{-H(\xi)}\Delta^2/4 .
$$
Now drop exterior compatibility after the bound, extend the integral
over all $y$, and use the improved four-factor Young estimate with
$u=1_{T_\xi}$.
This yields
$$
 D_0(F)\le\tfrac14 J_d z^{11/8}E[e^{-H}u_\xi^{13/8}]
 \le\tfrac14 J_d z^{11/8} e^{-L}((Dd)^{13/8}+1).
 \tag{14c}
$$
For the last inequality, on $u_\xi\le Dd$ use $E e^{-H}=e^{-L}$.
On its complement use (14a), $u_\xi\le z$, and
$L\le d/2$, so $e^{L-Dd+\epsilon_d} z^{13/8}\le1$ for large $d$.
Division by (14b) proves the asserted bound. This argument concerns
the reversible birth-death form (6) with no reliance on a spectral
gap theorem or on a model for actual mechanical dynamics.

## 5. Two-sided control in the unique fluid

Throughout Sections 5–7 take $z\le z_*$, $z>0$. By [G, Proposition 1.2],
$\log S/d\to a<0.154$. For large $d$ we have $z\le e^{0.154d}$
and $(1-z/S)^{-1}\le e^{0.001d}$.
For later use, a finite-dimensional version of the next step takes any
$z<S$ and any $g\ge (1-z/S)^{-1}$. Put
$$
 A_0=g H_4 z^{3/2},\qquad C_0=H_3 z^{2/3},\qquad
 B_0=\frac{A_0+C_0}{1-A_0}\quad (A_0<1).
$$
Equations (6), (11) with $t=1/3$, and (12) imply
$$
 V\le A_0(1+m^2+V),\quad C\le C_0(1+m^2+V),\quad
 |m'|\le B_0(1+m)^2 .
$$
Consequently, with $u_0=r\int h$,
$$
 \frac{1+u_0}{1+B_0(1+u_0)}-1\le L(h),\qquad
 L(h)\le \frac{1+u_0}{1-B_0(1+u_0)}-1 \tag{15}
$$
where only the upper bound needs $B_0(1+u_0)<1$. This follows by
bounding the change of $1/(1+m(s))$ by $sB_0$ and then using (9).

We use $\mathcal E_c$ for an error bounded in absolute value by
$C(1+d)^J e^{-cd}$, with fixed $C,J$, uniformly in activity and tilt.
Constants may also depend on a fixed number of balls when specified.
From (7),
$$
 H_3\le e^{-0.1438d},\quad H_4\le e^{-0.2616d},\quad
 H_6\le e^{-0.439d}.
$$
Taking $g=e^{0.001d}$ gives $B_0\le e^{-0.029d}$ eventually, since
$0.2616-1.5(0.154)-0.001=0.0296$.
For $h=K$, if $r\ge0.155d$ then the increasing lower bound in (15)
is at least $0.155d-o(1)$, whereas $L(K)=\log(z/r)\le0.154d$
for large $d$, a contradiction. We conclude that
$$
 r<0.155d,\qquad L(h)=r\int h+\mathcal E_{0.029}
       \quad\text{for }\int h=O(1). \tag{16}
$$
In particular $|r-W(z)|\le O((1+d)^2e^{-0.029d})$.
As $dW/d\log z=W/(1+W)<1$, at $z_*$ this gives
$r(z_*)>W(S)-e^{-0.0009d}$ eventually. All smaller positive densities
are reached by strict increase, continuity and $r\le z$. The
thermodynamic inputs in Section 2 give analyticity and
$f''(r)=1/(zr'(z))>0$. Thus the slope of any supporting line at
such an interior density must be its unique $\log z$. If this line
touched the canonical graph at two densities, both densities would be
subgradients of pressure as a function of $\log z$, contradicting
differentiability. Indeed the single corresponding canonical summand
gives $p(e^u)\ge u r-f(r)$ for every $u$, with equality at a
thermodynamic contact. This proves the exclusion claim, with a strict
margin at the displayed endpoint.

Another consequence is uniform decorrelation
even for growing tuples of test points. For any $n\le e^{0.01d}$ test points
at pair distances at least one, their factorial correlation density
divided by $r^n$ is $1+O(e^{-0.008d})$, using the insertion version
away from contact. In fact (8) gives $z^n e^{-L(1_U)}$ for their
factorial density, where $U$ is the union of their exclusion balls.
The error in (15) for this union is at most
$2B_0(1+rn)^2$, and $0\le n-|U|\le \binom n2(3/4)^{d/2}$ by
the intersection bound below. Combining these estimates with (16)
proves the assertion. It does not give control of arbitrary macroscopic
configurations in the thermodynamic limit.

## 6. Estimating joint insertion probabilities

We now bound two contributions in (10) to different accuracies.
For the rest of this section assume $h$ is supported in the union of
a fixed number of unit balls with centers called anchors. They may
overlap or coincide. For $k=1,2,3$ and arbitrary locations $x_i$,
write $U=\bigcup_i B(x_i,1)$ and
$$
 M_k(x_1,\ldots,x_k)
   =\frac{z^k}{r^k}E_s\prod_{i=1}^k A_{x_i}.
$$
This includes incompatible locations. A quotient of the two tilted
normalizers gives
$$
 \log M_k=k L(K)-L(sh+w1_U)+L(sh)
          =r\left(k-\int_U w\right)+\mathcal E_{0.029} . \tag{17}
$$
The identity uses $1-sh-w1_U=w1_{U^c}$, and (16) applies to all
three fields. No division by a small probability is estimated additively.

The lens of two unit balls at distance $l\le2$ lies in a midpoint
ball of radius $\sqrt{1-l^2/4}$ by the parallelogram identity. Thus
$v(l)\le(1-l^2/4)^{d/2}$, with zero beyond 2. Add the $x_i$ in
order. Call a step bad if its location is within $1/2$ of an anchor
or an earlier $x_j$. In the deficit $k-\int_U w$ each bad step
costs at most one. Each other step costs at most a fixed multiple
of $(15/16)^{d/2}\le e^{-0.032d}$, by summing overlap volumes.
If there are $j$ bad steps, (17) yields
$$
 |M_k-1|\le O(e^{-0.028d})\quad(j=0),\qquad
 M_k+1\le O(e^{0.155jd})\quad(j>0). \tag{18}
$$

Here is the integration rule for (18). Let a fixed product $P$
of factors $K(x-u)$ describe a graph on anchors and integration
variables, with every variable linked by a path to some anchor.
Variables in $M_k$ are distinct graph vertices, and extra integration
variables may occur. For $0\le F\le P$,
$$
 \int F |M_k-1|
 \le O(e^{-0.028d})\int F+O(e^{-0.53d}). \tag{19}
$$
To see this, assign each bad step a witnessing predecessor or anchor
and adjoin a radius-$1/2$ constraint on that pair. Contract the
anchors to a root for the graph argument only. The added edges form
a forest, since each points to an earlier vertex with at most one
outgoing edge per step. Extend it to a spanning tree using original
edges and discard the remaining constraints. On undoing the root
contraction this is a union of trees each with one fixed anchor.
Leaf integration gives $2^{-jd}$, as ordinary edges have integral
one. There are boundedly many choices and
$\log 2-0.155>0.53$. This proves (19), also for a bounded sum of
such majorants by partitioning or summation. The same proof bounds
the bad part alone by $O(e^{-0.53d})$ with $M_k+1$.

**Improving (16) for fixed unions.** The integrand of $C/r^2$
is $h(x)h(u)K(x-u)M_2(x,u)$. With $M_2$ removed, the integral
is at most a constant times $H_3$ by (7) after replacing the two
$h$'s by sums of ball indicators. Similarly,
$$
 D_s(Q_h)=r^3\iiint
 w(y)h(x)h(u)K(x-y)K(u-y) M_3(y,x,u)\,dy\,dx\,du . \tag{20}
$$
With $M_3$ removed the upper bound is a constant times $r^3 H_4$.
The two paths between anchors in these estimates may begin and end
at the same anchor, and (7) bounds the convolution at any displacement.
Now (19), (6) and (10) imply
$$
 C=r^2\mathcal E_{0.1438},\qquad
 V=r^3\mathcal E_{0.2606},\qquad
 L(h)=r\int h+\mathcal E_{0.143} . \tag{21}
$$
All bounds are uniform in the anchor locations. This upgrades the error
in (17) to $\mathcal E_{0.143}$, since adding at most three balls
preserves the fixed-union hypothesis.

**The conflict term for one ball.** Take $h=K$ and the origin as
the only anchor. Now $C/r^2$ is integrated on the triangle with weight
$K(x)K(u)K(x-u)$. On good tuples
$$
 |M_2-1|\le O(1)\,r[v(x)+v(u)+v(x-u)]+\mathcal E_{0.143}
$$
by (17) and (21), since the log is uniformly small there.
Each lens factor integrated against the triangle gives
$J=\int K v^2$, by symmetry or a linear change of variables.
The radial integral satisfies
$$
 J\le d\int_0^1 l^{d-1}(1-l^2/4)^d dl
 \le d(3/4)^{d-1}=\mathcal E_{0.287}.
 \tag{22}
$$
Indeed $l(1-l^2/4)$ is increasing up to 1. The bad part is bounded
as in (19), and $T\le H_3$. We obtain
$$
 C(s)=r^2(T+\mathcal E_{0.286}). \tag{23}
$$

## 7. Fluctuations at four-cycle accuracy

Continue with $h=K$, $Q=Q_K$ and $w=1-sK$. Approximate the
fluctuations of $Q$ by the negative of a weighted particle count.
Set
$$
 l(y)=r v(y),\qquad Y=\sum_{y\in X}l(y),\qquad
 U_l=z\int w(y)l(y)A_y\,dy .
$$
These observables only inspect a bounded spatial window. Define
$$
 P(y,x,u)=K(x)K(x-y)K(u)K(u-y),\qquad
 \iiint P=R .
$$
Insertion at $y$ adds $r v(y)-z\int K(x)K(x-y)A_x\,dx$ to
$Q+Y$. Expanding its square in the Dirichlet form gives exactly
$$
 D_s(Q+Y)=r^3\iiint w(y)P(y,x,u)
 [M_3(y,x,u)-2M_2(y,x)+M_1(y)]\,dy\,dx\,du . \tag{24}
$$
Indeed a missing $A_u$ in the cross term corresponds to one
factor $v(y)=\int K(u)K(u-y)\,du$. The constants cancel. Equations
(19), (6) and $R\le H_4$ give
$$
 \operatorname{Var}_s(Q+Y)=r^3\mathcal E_{0.2886},\qquad
 \operatorname{Var}_s Y=r^3\mathcal E_{0.2606}. \tag{25}
$$
For the second bound use (6) with just the last term of (24).
Thus Cauchy–Schwarz applied to $Q=(Q+Y)-Y$ gives
$$
 V=\operatorname{Var}_s Y+r^3\mathcal E_{0.2746}. \tag{26}
$$

To evaluate the count variance more precisely, apply (8) to $Y^2$,
separating the designated point's own weight. This yields
$$
 \operatorname{Var}_s Y
   =D_s(Y)+\operatorname{Cov}_s(Y,U_l),\qquad
 D_s(Y)=r^3\int w(y)v(y)^2 M_1(y)\,dy .
$$
The integral equals $R+\mathcal E_{0.287}$, since removing $M_1$
costs $O(e^{-0.028d})R+O(e^{-0.53d})$ by (19) and removing $w$
costs at most $J$. For the covariance, the insertion increment of
$U_l$ at $y$ is $-z\int w(x) l(x)K(x-y) A_x\,dx$. Hence
$$
 D_s(U_l)\le
 r^5\iiint v(x)v(u)K(x-y)K(u-y)M_3(y,x,u)\,dx\,dy\,du .
$$
After expanding each $v$ as a double convolution of ball indicators
(i.e. $K*K$), the unweighted graph is a six-cycle through the origin.
Its integral is $K^{*6}(0)\le H_6$. Formula (19) allows these two
extra variables, giving
$\operatorname{Var}_s U_l=r^5\mathcal E_{0.438}$ by (6).
The covariance is $r^4\mathcal E_{0.3493}$ by (25).
Using $r<0.155d$ and (26) we obtain
$$
 V(s)=r^3(R+\mathcal E_{0.2746}) . \tag{27}
$$

Equations (10), (23) and (27) prove the chemical potential formula
in (2), since $\int_0^1(1-s)\,ds=1/2$ and the polynomial losses fit
inside the slack from $0.2746$ to $0.273$. Integration of
$f'=\log z$ from zero proves the formula for $f$. The normalization
$f(0+)=0$ follows from $0\le p(z)\le z$, $r\le z$ and the
canonical identity. Finally $p=r\log z-f$ gives the last line.
This passage does not differentiate an error estimate.

For completeness, the exponents of $T$ and $R$ are sharp. For
fixed $0<l<2$, the intersection of the two balls contains the
midpoint slab of half-thickness $1/d$ and transverse radius
$\sqrt{1-(l/2+1/d)^2}$ for large $d$. By the ball volume formula
and Stirling, the ratio of ordinary unit-ball volumes in dimensions
$d-1,d$ has log $O(\log d)$. Together with the lens upper bound,
this gives $v(l)^{1/d}\to\sqrt{1-l^2/4}$, with the same limit if
the distance tends to $l$. As $T=\int K v$, integrate over
$1-1/d\le l\le1$ for a lower bound. For $R=\int v^2$ use
$2/\sqrt3-1/d\le l\le 2/\sqrt3$, where the exponential base is
$(2/\sqrt3)(1-1/3)=\sqrt{16/27}$. In each case the slab bound at the
upper endpoint applies to the whole shell, and the shell volume to
power $1/d$ tends to that endpoint. The matching upper bounds follow
from (7). Since $\tfrac12\log(27/16)<0.273$, (2) resolves both
corrections on linear density scales.

## 8. The spectral scale and one finite certificate

Write $\nu=d/2$ and $j=j_{\nu+1,1}$, the first positive zero of
$J_{\nu+1}$. By [G, Lemma 8.2], the exact threshold satisfies
$$
 S^{-1}=2^\nu\Gamma(\nu+1)j^{-\nu}|J_\nu(j)|.
$$
To derive the correction independently, use the fixed-index,
large-order Bessel expansions [DLMF 10.21.32 and 10.21.34](https://dlmf.nist.gov/10.21#vii)
with index one and order $m=\nu+1$. They give
$$
 j=m+2^{-1/3}\alpha_1 m^{1/3}+O(m^{-1/3}),\qquad
 |J'_m(j)|=\Theta(m^{-2/3}).
$$
At this zero [DLMF 10.6.2](https://dlmf.nist.gov/10.6.E2) gives
$J_\nu(j)=J'_m(j)$. Hence
$\nu\log(j/\nu)=2^{-1/3}\alpha_1\nu^{1/3}+1+O(\nu^{-1/3})$.
Together with Stirling this gives
$$
 \log S=\nu(1-\log2)+2^{-1/3}\alpha_1\nu^{1/3}
              +\tfrac16\log\nu+O(1).
$$
Here $2^{-1/3}\nu^{1/3}=2^{-2/3}d^{1/3}$.
This agrees with the order-variable estimate in [G, Lemma A.2].
The displayed Airy multiplier in the dimension-variable formula
[G, (75)] in v1 appears inconsistent with that substitution.
We do not use (75).
Using $W(S)+\log W(S)=\log S$ gives (1).

For the finite example we only use the first, exact formula for $S$.
For integer $n\ge1$, $|J_n(x)|\le1$ by the integer-order cosine
integral [DLMF 10.9.2](https://dlmf.nist.gov/10.9.E2). The Bessel
equation and the positive leading term at zero
([DLMF 10.2.1–2](https://dlmf.nist.gov/10.2)) imply that
$u(x)=\sqrt x\,J_n(x)$ starts positive and increasing and satisfies
$u''=((n^2-1/4)/x^2-1)u$. It cannot first vanish before
$\sqrt{n^2-1/4}$ since it is convex and increasing while positive in
that interval. With $n=\nu+1$, this gives $j>\nu-1$. At $d=20000$,
$\nu=10000$, $z=(233/200)^d$, the verifier checks
$$
 z\,\nu! (2/(\nu-1))^\nu<1/2,\qquad
 A_0=2H_4z^{3/2}<10^{-278},\qquad
 C_0=H_3z^{2/3}<10^{-278}.
$$
Thus $z/S<1/2$, $g=2$ is admissible and $B_0<10^{-277}$.
For $r\le3046$ the increasing upper expression in (15) for $K$
is smaller than $\log(z/3046)$, which is a lower bound on $L(K)$.
For $r\ge3047$ the increasing lower expression exceeds
$\log(z/3047)$, an upper bound on $L(K)$. These strict comparisons
are verified with rational log enclosures. Within this bracket the
error in (15) is at most $2\cdot10^{-277}(3048)^2<10^{-260}$.
This is an explicit instance of the two-sided bound, without using the
unspecified large-$d$ onset in (2).

## 9. Verification scope and remaining question

The accompanying program checks the exponent inequalities, finite
certificate, coefficient algebra, and the graph and insertion identities
on explicitly specified finite objects. For $x\in[1,2]$ it encloses
$\log x$ by the first 32 terms of the series for $2\operatorname{arctanh} t$,
$t=(x-1)/(x+1)$, plus a remainder between zero and
$2t^{65}/(65(1-t^2))$. Powers of two reduce larger inputs to this
interval. All arithmetic is integral or rational.

The finite tests use all 64 simple graphs on four labeled sites. A
particle excludes its own site and all neighboring sites. Weights of
independent sets are products of site activities. The tests compare
direct differentiation of these weights to (9), and insertion sums to
the identities used in Section 7. A separate enumeration over every
nontrivial interior set, exterior configuration and admissible exterior
birth tests the partition ratio used for (14c). These graph tests check
the algebra only. No discretization limit is taken. The continuum
argument, limiting estimates and external theorems require mathematical
review.

The bound (1) is a lower bound on the guaranteed fluid range. The loss
of the Poincaré estimate as $z$ reaches $S$ is a limitation of this
proof. It does not imply a physical transition there. Beyond that
criterion, (4) permits an excess of the density over $W(z)$ through
large local fluctuations. No argument here excludes that excess or
compares all competing equilibrium free energies. Even assuming a
high-density crystal, we have not shown whether the first transition is
first order, whether it is into that crystal, or whether a distinct phase
intervenes.
