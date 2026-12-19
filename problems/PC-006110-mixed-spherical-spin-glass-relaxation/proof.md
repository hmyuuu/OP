# PC-6110 — Lower bounds on the energy tail of spherical gradient flow

## Result and scope

Write $`w_p=\lambda,\ w_s=1-\lambda`$, $a=f'(1)$, $b=f''(1)$,
$d=\sqrt b$, and $D(t)=E(t)-E_\infty$. Time is in the normalization
of the question. The radial reaction is
$`\mu(t)=-\lim_N {\mathbb E}[\sigma_t\cdot\nabla H_N(\sigma_t)/N]`$
using the homogeneous polynomial extension, and
$`A(t)=\int_0^t(2d-\mu(u))\,du`$. In particular $`b>a`$ in every
mixture in the question. Constants below can depend on the mixture.

**Theorem.** In the stated order of limits the following bounds hold.

1. At every sufficiently large $t$, with $L(t)=1+\log(2+t)+\max(0,A(t))$,

```math
   D(t)\ \ge\ \frac{c}{t^{3/2} L(t)^{5/2}}
   \ \ge\ \frac{c'}{t^3\log^{3/2}(2+t)}.                              \tag{1}
```

   In addition,

```math
   \limsup_{t\to\infty} t^{3/2}\sqrt{\log(2+t)}\,D(t)>0.               \tag{2}
```

   In particular a power law $D(t)=t^{-\alpha+o(1)}$ requires
   $\alpha\le 3/2$. If $\mu(t)\le 2d$ eventually, (2) holds even
   **without** the square root of the logarithm.
2. If $D(t)=O(t^{-\alpha})$, $`\alpha>1`$, the limiting correlation
   $C(t,0)$ converges to a **strictly positive** number. In particular,
   loss of memory even along a subsequence implies $\alpha\le1$ for a
   power law.
3. For every interval $[u,u+T]$, $T\ge2$, put $Q=E(u)-E(u+T)$.
   Then

```math
    A(u+T)-A(u)\le C_*\big[\log(2+T)+
        T^{3/5} Q^{2/5}\log^{3/5}(2+T)\big].                          \tag{3}
```

   In the opposite direction $A(t)\ge (3/2)\log(2+t)-O(1)$ for all
   mixtures here. Thus $\mu(t)$ has Cesàro limit $2d$. If
   $2d-\mu(t)\sim B t^{-\beta}$ with $`B>0,\ \beta<1`$, then

```math
   E(t)-E(2t)\ \ge\ c_B\,t^{1-5\beta/2}/\log^{3/2}(2+t).             \tag{4}
```

   Consequently simultaneous powers require $\beta\ge 2(1+\alpha)/5$.
   For $\beta=1$ this last inequality follows from (2) and one
   must have $B\ge3/2$. A reaction deficit integrable at infinity,
   in particular $`\beta>1`$, is impossible.

4. A test for **slow** powers requires no assumption on the radial
   exponent. Let $E_k$ be the contribution to $E$ of degree $k$,
   including its mixture weight, $E_{k,\mathrm{av}}$ its limiting
   time average, and $`\langle Y\rangle_t=t^{-1}\int_t^{2t}Y(v)\,dv`$.
   If $D(t)\sim c t^{-\alpha}$ with $`0<\alpha<2/3`$, then

```math
    \frac{(\langle E_p\rangle_t-E_{p,\mathrm{av}},
            \langle E_s\rangle_t-E_{s,\mathrm{av}})}
         {\langle D\rangle_t}
      \ \longrightarrow\ \left(\frac{s}{s-p},-\frac{p}{s-p}\right).
                                                                    \tag{S}
```

   Thus the higher-order energy must undershoot its limiting time
   average on late windows. For 3+9 the ratios are $3/2,-1/2$.
   Section 8 gives a necessary test using differences of
   windows, so no unknown limiting energies are needed.

These are necessary conditions. I have not determined the leading exponent
or even proved existence of a power. No assumption about the long-time
aging ansatz, marginality, an extrapolated energy, or differentiating a
power law is used in (1)–(3).

## 1. A deterministic representation, including the fixed-time limit

We give the limit argument since using a formal asymptotic dynamical
equation here could change the scope of the bounds. Set
$`h_N(z)=-H_N(\sqrt N z)/N`$ on the unit sphere and extend polynomially
with independent homogeneous parts. Thus its covariance is
$f(z\cdot z')/N$, and the dynamics is spherical **ascent** of $h_N$.
The restriction of this Gaussian polynomial has the required law.
By rotational invariance take the initial vector fixed, since the
uniform start is independent of the Hamiltonian.

Use the real Hilbert space of square summable coefficients on finite
rooted trees. A tree is a leaf $e$, or a root of type $`k\in\{p,s\}`$
with $k-1$ ordered child trees. Work in the closed subspace $\mathcal H$
symmetric under permutations of children at every vertex. Equivalently
it has one orthonormal vector per unordered tree, the normalized sum of
its distinct ordered representatives. Put

```math
 F(x)=\bigoplus_{k\in\{p,s\}}\sqrt{k w_k}\,x^{\otimes(k-1)},\qquad
 h(x)=\langle x,F(x)\rangle .
```

The components are placed at the indicated roots, with zero leaf
component. In particular

```math
 \langle F(x),F(y)\rangle=f'(\langle x,y\rangle),\quad
 F'(x)^* F(y)= f''(\langle x,y\rangle)y,\qquad F'(x)^* e=0.          \tag{5}
```

All polynomial derivatives are bounded on bounded balls. The limit
trajectory on the unit sphere is

```math
 x_0=e,\quad \dot x_t=F(x_t)+F'(x_t)^*x_t-\mu(t)x_t,\qquad
 \mu(t)=\langle x_t,\nabla h(x_t)\rangle .                          \tag{6}
```

Local existence and uniqueness follow by Picard iteration. The norm
is preserved by the scalar equation for $`\|x_t\|^2-1`$, which gives
global existence. Nonnegative coordinates are preserved, for example
by forward Euler steps on any fixed horizon with step sufficiently small,
since the two unprojected terms have nonnegative coefficients.

Here are details justifying the representation. Let $V_j$ be the finite
span of trees of height at most $j$, leaf height zero, $V_{-1}=0$.
For every fixed $j$ we can construct nested isometries $`U_j:V_j\to\mathbb R^N`$ such that, uniformly on the unit ball of $V_j$, in
probability,

```math
 h_N(U_j z)=h(z)+o(1),\qquad
 \nabla h_N(U_j z)=U_{j+1}\nabla h(z)+o(1)
                                                                    \tag{7}
```

in scalar and Euclidean norm respectively. The initial isometry maps
$e$ to the initial vector. Here and below we take $N$ larger than the dimension of the last
fixed space used. The following exposure proves (7).

* In orthonormal coordinates the degree $k$ coefficient of the
  monomial of multi-index $\nu$ is an independent centered normal of
  variance $w_k {k\choose\nu}/N$, by the covariance polynomial.
  At stage $j$ reveal all coefficients with at most one index outside
  $`U_j V_j`$, counting multiplicities. After each exposure the
  unrevealed part with at least two outside indices is an independent
  Gaussian tensor with the same coordinate rule on those blocks. This
  holds conditionally after changing the outside frame using the revealed
  data, by orthogonal invariance on that complement. In particular when
  enlarging the span, first rotate the old complement to put the new
  directions first, then expose the new blocks. This proves the
  conditional assertion inductively without treating the chosen frame
  as independent of the entire polynomial.
* For the gradient outside $`U_j V_j`$, input monomials using only
  $V_{j-1}$ have zero residual, since their vectors were included at the
  preceding stage. For each new multiset $\gamma$ of $k-1$ inputs from
  the tree basis of $V_j$, including at least one of exact height $j$,
  the outside vector has independent entries of variance
  $k w_k {k-1\choose\gamma}/N$. Indeed the outside index and the new
  input give at least two indices outside the preceding span. These
  vectors for different multisets and degrees are conditionally independent.
  Their finite Gram matrix converges in probability to the diagonal of
  the indicated variances multiplied by $N$, by the elementary Gaussian
  second and fourth moments. Orthonormalize them, using positive diagonal
  signs, to define $U_{j+1}$ on the new roots. Their limiting lengths are
  precisely the coefficients in the symmetric tensor basis in $F$.
* The restricted polynomial on $`U_j V_j`$ consists of the preceding
  restriction, its linear term in the newly added directions given by
  the preceding outside vectors, and coefficients with at least two new
  directions. The last are $o(1)$ by the conditional variance rule and
  fixed dimension. The first two terms converge coefficientwise to
  $\langle z,F(z)\rangle$ restricted to $V_j$, because the children
  of a root of height $j$ have height at most $j-1$. At $j=0$ the
  restriction is $o(1)$. Differentiating in the fixed finite-dimensional
  span gives the inside gradient, and the previous bullet gives its
  outside part. This proves (7).

For clarity, discretization errors can be bounded uniformly in $N$.
For each homogeneous part its symmetric $k$-linear form at any fixed
tuple of unit vectors has variance at most $w_k/N$, by symmetrizing
an independent Gaussian array. Take a $1/(2k)$-net of the unit sphere
of size at most $(1+4k)^N$ by disjoint ball packing. Telescoping one
argument at a time bounds the multilinear norm by twice the maximum
over net tuples. A union bound and the Gaussian tail give a constant
bound with probability tending to one and uniformly bounded moments
of every fixed order. This bounds the vector field and its Lipschitz
constant on the ball of radius two. For fixed time, forward Euler has
error $O(\text{step})$ there, by iterating the one-step error inequality
$`e_{i+1}\le(1+C\delta)e_i+C\delta^2`$ up to first exit, which also
prevents exit for small step. The same holds for (6). For a fixed number
of steps (7) compares the iterates inductively, since one step raises
height by at most one, and the Lipschitz estimate absorbs $o(1)$
errors outside the span. The coefficient bounds in (7) work on any
fixed ball by homogeneity. Sending $N$ to infinity first and then
the step to zero proves the fixed-time limits, with uniform integrability
from the moment bounds. Thus

```math
 E(t)=-h(x_t),\quad C(t,u)=\langle x_t,x_u\rangle\in[0,1],\quad
 E(u)-E(t)=\int_u^t\|\dot x_v\|^2\,dv\quad (u\le t).                 \tag{8}
```

The same argument identifies $\mu$. Since $|h|\le\sqrt a$, the
tail $D$ exists, and
$`1-C(t,u)\le (t-u)[E(u)-E(t)]/2`$.

## 2. Response and a bound from one marked pair

For $t\ge u$ define $R(u,u)=1$ and

```math
 \partial_t R(t,u)=-\mu(t)R(t,u)+
 \int_u^t f''(C(t,v))R(t,v)R(v,u)\,dv .
```

Write $R(t,u)=\exp(A(t)-A(u))K(t,u)$. The equation for $K$
has the constant damping $2d$. Its series is $e^{-2d(t-u)}$
times the sum over all noncrossing perfect matchings of ordered points
$`u<t_1<\cdots<t_{2j}<t`$, integrated on this simplex, with one factor
$`f''(C(t_i,t_l))`$ per pair. Include the empty matching. Indeed
differentiating the simplex at its last point leaves two independent
matchings inside and before the last pair. The series converges absolutely
on compact intervals by comparison with the constant weight $b$.
In particular all terms are nonnegative. Concatenating two matchings
shows $`R(t,0)\ge R(t,u)R(u,0)>0`$.

We have the exact identity

```math
 x_t=R(t,0)e+\int_0^t R(t,u)F(x_u)\,du.                              \tag{9}
```

In fact call the right side $y_t$. Its derivative is
$`-\mu y_t+F(x_t)+\int_0^t f''(C(t,u))R(t,u)y_u\,du`$.
By (5) the same integral with $x_u$ equals $`F'(x_t)^*y_t`$.
Subtract (6) and apply the integral Gronwall inequality to the
running supremum of $`\|y-x\|`$ on any compact interval. In particular
$R(t,0)=C(t,0)\le1$.

Let $r(l)$ be the constant-weight version of $K$. Then

```math
 0<K(t,u)\le r(t-u),\qquad
 r(l)=\int_{-2d}^{2d} e^{-(2d-z)l}\frac{\sqrt{4b-z^2}}{2\pi b}\,dz,
 \qquad r(l)\asymp(1+l)^{-3/2}.                                    \tag{10}
```

The integral formula follows by expansion, since substitution
$z=2d\cos\theta$ and integration by parts give even moments
$b^j{2j\choose j}/(j+1)$ and zero odd moments. The matching counts
satisfy the Catalan recurrence by pairing the last point, giving these
same coefficients after division by $(2j)!$. The two-sided estimate
follows by integrating the square root at the upper edge. The Laplace
transform of $g=d r$ is

```math
 \widehat g(z)=\frac{2d+z-\sqrt{z(4d+z)}}{2d},\qquad z\ge0.         \tag{11}
```

Indeed $`r'=-2dr+b\,r*r,\ r(0)=1`$, and the smaller root vanishes
at infinity. Thus $g$ is a probability density, and
$\widehat g(z)\le e^{-c_0\sqrt z}$ for $0\le z\le1$.

One useful consequence is a logarithmic lower bound on $A$.
Put $W(t)=e^{-A(t)}$. Taking norms in (9) gives
$`W(t)\le r(t)+\sqrt a\,(r*W)(t)`$.
Write $`\rho=\sqrt a/d<1`$. Iterating gives

```math
 W(t)\le d^{-1}\sum_{j\ge1}\rho^{j-1}g^{*j}(t)\le C_*(1+t)^{-3/2}.
```

The remainder tends to zero on any compact interval by boundedness
there and the geometric factor. In a convolution at least one of the
$j$ variables is at least $t/j$. Bound its density by
$`C_*j^{3/2}(1+t)^{-3/2}`$ using (10), integrate out the other
probability densities and sum over the $j$ choices. This proves the
second inequality and hence $A(t)\ge(3/2)\log(2+t)-O(1)$.

For a lag $l=t-u$ the following estimate is fundamental:

```math
 0\le r(l)-K(t,u)\le C_*[E(u)-E(t)].                               \tag{12}
```

To see this, normalize the constant-weight matching series to a
probability. For any function $J(v,w)$ of one pair, its expected
sum over pairs multiplied by $r(l)$ equals

```math
 b\int_{u<v<w<t} J(v,w)\, r(w-v)r(l-w+v)\,dv\,dw.                  \tag{13}
```

Deleting the marked pair leaves an interior matching and an exterior
matching on the interval with the interior removed and the two pieces
joined. Exterior pairs may span the deletion. This accounts for the
second factor at the *combined* exterior length. With
$`J=1-f''(C)/b\le C_*(1-C)`$, the union bound for products in
$[0,1]$ gives (12), since the integral is bounded by a constant
times the energy drop times
$`\int_0^l y(l-y)r(y)r(l-y)\,dy\le C_*\int_0^l [y(l-y)]^{-1/2}dy`$.
Also, if $`l[E(u)-E(t)]\le1`$, then $C\ge1/2$ throughout the
interval. On this range $`-\log(f''(C)/b)\le C_*(1-C)`$.
Jensen's inequality for the exponential and (13) therefore give

```math
 -\log K(t,u)\le C_*[\log(2+l)+(1+l)^{3/2}(E(u)-E(t))].           \tag{14}
```

## 3. Radial reaction and energy loss

For $l=t-u$ with $`l[E(u)-E(t)]\le1`$, the right side of (14)
also bounds $A(t)-A(u)$ up to a constant factor. For $`l<1`$ use
boundedness of $\mu$. Otherwise take the inner product of (9) with
$F(x_u)$. Positivity and $C(v,u)\ge1/2$ on $[u,u+1]$ give

```math
 \sqrt a\ge f'(1/2)\int_u^{u+1} e^{A(t)-A(v)}K(t,v)\,dv .
```

Apply (14) for each $v$ there and use $`|A(v)-A(u)|\le C_*`$.


To prove (3), write $J=\log(2+T)$ and choose
$H=\min(T,(TJ/Q)^{2/5})$, taking $H=T$ if $Q=0$.
It suffices to treat large $T$, so $H\ge1$. Partition successively
until length $H$, length times energy drop one, or the interval end,
whichever comes first. At most $T/H$ full lengths occur. The number
of pieces ending by the product criterion is at most $\sqrt{TQ}$
by Cauchy–Schwarz on the square roots of length times drop. Hence the
increment is at most

```math
 C_*[(1+T/H+\sqrt{TQ})J+H^{3/2}Q].
```

Substitution proves (3), since $Q\le \sqrt a$ and
$T^{-1/10}\log^{2/5}(2+T)$ is bounded. Using the lower bound on
$A$ proves the Cesàro claim, and applying (3) to $[t,2t]$ proves
(4). In particular

```math
 L(t)\le C_* t^{3/5}\log^{3/5}(2+t)\qquad(t\ge2).                  \tag{15}
```

There is also pointwise control from one side. Since $\mu$ is a
Lipschitz function of $x$ on the unit ball, over $[t,t+T]$ its
oscillation is at most $`C_*\sqrt{T D(t)}`$. Equation (3), first
as $t\to\infty$ and then $T\to\infty$, gives
$\liminf \mu(t)\ge 2d$, hence equality by the Cesàro limit.
In particular the absolute deviation from $2d$ also has vanishing
time average. Indeed the negative part of $\mu-2d$ tends to zero
and the signed average tends to zero.

## 4. Upper bound on the mass at large tree heights

Let $P_j$ project onto heights at least $j$, and put
$`q_j(t)=\|P_jx_t\|`$, $q_0=1$. The tensor structure gives for
any unit $x$

```math
 \|P_j F(x)\|^2=a-f'(1-\|P_{j-1}x\|^2)\quad(j\ge1).
```

Define the increasing function
$\Phi(y)=d^{-1}\sqrt{a-f'(1-y^2)}$ on $[0,1]$. Taylor expansion
at zero and convexity of $f'$ give
$`y-C_* y^3\le\Phi(y)\le y`$.
Taking projected norms in (9) gives
$`W q_j\le g*(W q_{j-1})`$. Iteration, the uniform bound on $W$,
and (11) yield for $`0<z\le1`$

```math
 q_j(t)\le C_* \exp(A(t)+zt-c_0j\sqrt z).                          \tag{16}
```

In particular, for large $t$ let

```math
 n=\left\lceil K_0\sqrt{t L(t)}\right\rceil .
```

With $z=L(t)/t\le1$ by (15), choose the fixed $K_0$ large enough
to give $`q_n(t)\le C_*(2+t)^{-3}`$. In particular this is
$o(n^{-1/2})$.

## 5. A small future energy drop forces a tall tree component

Here all numerical constants can be chosen in the order indicated.
Fix a small $`\kappa>0`$, a large $M\ge1$, and finally a small
$`\epsilon>0`$, all independent of $t$. Put $m=Mn$ and
$S=C_1 L(t)m^2$, with $C_1$ a sufficiently large fixed constant.
Suppose

```math
 D(t)\le\epsilon/[L(t)m^3].                                        \tag{17}
```

Let $v$ maximize $A(u)+(u-t)/m^2$ on $[t,t+S]$.
On $[t,t+m^2]$ we have $m^2D(t)\le1$. Equation (14) and the
argument in Section 3 bound the rise of $A$ above $A(t)$ there by
$`C_*[\log(2+m^2)+(1+m^2)^{3/2}D(t)]`$. This is at most $C_2 L(t)$
for large $t$ (with $M$ fixed, $\log M\le\log t$ eventually).
Since $A(t)\le L(t)$ and $`A(t+S)\ge-C_*`$, the value at $t+S$
exceeds the maximum on the first $m^2$ units for fixed sufficiently
large $C_1$, independently of $M$ and $\epsilon\le1$.
We have $v\ge t+m^2$ and
$A(v)-A(v-l)\ge-l/m^2$ for $0\le l\le m^2$.

Consequently, in (9) at $v$ the recent response can be bounded
below by

```math
 k(l)=e^{-l/m^2}\max(0,r(l)-C_*D(t)),\qquad 0\le l\le m^2 .
```

By (10)–(12),

```math
 \int_0^{m^2} k(l)\,dl\ge 1/d-C_3/m .
```

Indeed the removed tail and damping cost $O(1/m)$, and
$m^2D(t)\le1/m$. In replacing $F(x_{v-l})$ in this lower
integral by $F(x_v)$ the norm error is at most

```math
 C_*\int_0^{m^2} r(l)\int_0^l\|\dot x_{v-y}\|\,dy\,dl
 \le C_*\sqrt{D(t)\log(2+m)}
 \le C_4\sqrt{\epsilon}\,m^{-3/2}.                                 \tag{18}
```

Here the integrated kernel above $y$ is $O((1+y)^{-1/2})$, so
Cauchy–Schwarz gives just a square root of a logarithm. All omitted
terms in (9) are coordinatewise nonnegative, and $P_j$ is a
coordinate projection. Thus for **every** $j\ge1$ at this same time,

```math
 q_j(v)\ge(1-C_5/m)\Phi(q_{j-1}(v))-C_4\sqrt{\epsilon}\,m^{-3/2}.    \tag{19}
```

For $0\le j\le n$ use the comparison sequence
$z_j=(2-j/n)\kappa/\sqrt n$.
The decrement is $\kappa/n^{3/2}$. At $z_{j-1}$ the total loss
on the right of (19) relative to $z_{j-1}$ is bounded by

```math
 n^{-3/2}\big[8C_*\kappa^3+2C_5\kappa/M+
                   C_4\sqrt\epsilon/M^{3/2}\big].
```

Choose $\kappa,M,\epsilon$ in order to make each term in brackets
at most $\kappa/3$. Monotonicity and $q_0=1$ prove inductively
$q_n(v)\ge\kappa/\sqrt n$. But (8) and (17) give
$`\|x_v-x_t\|\le\sqrt{SD(t)}\le\sqrt{C_1\epsilon/m}`$.
Decreasing $\epsilon$ one last time contradicts (16) at $t$.
Thus (17) is impossible. This proves the first bound in (1), and (15)
proves the second.

## 6. The power obstruction and the role of memory

Suppose $D(t)=O(t^{-\alpha})$ with $`\alpha>1`$. The path has
a strong limit $`x_*`$ in $\mathcal H$, with
$`\|x_t-x_*\|\le C_* t^{(1-\alpha)/2}`$, by adding
$\sqrt{2^j t D(2^j t)}$ over dyadic intervals using (8).
If its leaf coefficient is zero, $R(t,0)\to0$, so on every fixed
compact interval of $u$, $R(t,u)\to0$ uniformly by concatenation
and the positive minimum of $R(u,0)$. For sufficiently large $U$
the integral $`\int_U^t R(t,u)\,du`$ is bounded uniformly, by testing
(9) against $`F(x_*)`$ and using $`f'(\langle x_u,x_*\rangle)\ge f'(1/2)>0`$. Since $`F(x_u)\to F(x_*)`$, (9) places $`x_*`$ on the
ray generated by $`F(x_*)`$ (take $U$ arbitrarily large).
This is impossible for a unit vector. Induction from a zero leaf
coefficient would make every finite tree coefficient zero. Thus
$`C(t,0)\to c_*>0`$.

The same strong limit necessarily has a heavy height tail. The Cesàro
result and continuity of the reaction in (6) imply $\mu(t)\to2d$.
On bounded lags $l$, (12) now gives $R(t,t-l)\to r(l)$ uniformly.
Keeping just a fixed recent interval in (9), passing to the limit
coordinatewise, then increasing that interval, yields

```math
 x_*\ge d^{-1}F(x_*)\qquad\text{coordinatewise}.
```

Hence $`q_j^*=\|P_j x_*\|\ge\Phi(q_{j-1}^*)`$, so
$`q_j^*\ge c/\sqrt{1+j}`$. For example
$\Phi(y)^{-2}-y^{-2}$ is bounded above on $`0<y\le1`$ by the
Taylor expansion and positivity, and one can iterate the inequality.

To obtain (2), assume $D(t)=O((1+t)^{-3/2})$, since otherwise (2)
is automatic. We first show $`A(t)\le C_*\log(2+t)`$. The strong
limit just proved has positive leaf coefficient, so $C(t,0)$ is
bounded below by a positive constant globally, using continuity and
$`R(t,0)>0`$. Thus $C(v,w)$ also has a positive uniform lower bound
by coordinatewise positivity. The logarithmic Jensen estimate in
Section 2 applies with $`-\log(f''(C)/b)\le C_*(1-C)`$ on this
entire range. For $`y>0`$ we have

```math
 1-C(s+y,s)\le C_* \min\{y(1+s)^{-3/2},(1+s)^{-1/2}\}.
```

The second bound follows from the distance to $`x_*`$.
In (13), divided by $r(t)$ on $[0,t]$, first take $`y=w-v\le t/2`$. Then $`r(t-y)/r(t)\le C_*`$, and the integral of the last
minimum over $s=v\ge0$ is $O(\sqrt{1+y})$, by splitting at
$s=y$. Integration against $r(y)$ costs $O(\log(2+t))$.
For $`y>t/2`$, use $`r(y)/r(t)\le C_*`$ and integrate
$(1+s)^{-1/2}$ up to $t-y$, which costs $O(\sqrt{1+t-y})$.
The remaining integral gives the same logarithm. Thus
$`-\log K(t,0)\le C_*\log(2+t)`$. As $R(t,0)\le1$ this bounds
$A(t)$ from above.

Now (16) gives $q_n(t)=o(n^{-1/2})$ for
$n=\lceil K_0\sqrt{tL(t)}\rceil=O(\sqrt{t\log(2+t)})$.
Comparing to $`q_n^*`$ proves

```math
 \|x_t-x_*\|\ge c(t\log(2+t))^{-1/4}.
```

If $D(t)=o(t^{-3/2}/\sqrt{\log(2+t)})$, the dyadic sum at the
start of this section gives little-oh of this same bound, a
contradiction. This completes (2).

## 7. Removing the logarithm under a sign condition

Suppose $\mu(t)\le 2d$ eventually and $D(t)=o(t^{-3/2})$.
The preceding section gives $`A(t)\le C_*\log(2+t)`$, so $W$
is bounded below by an inverse polynomial, and the sign assumption
makes it eventually nonincreasing.

Fix a positive integer $J$. Write $`T_n=4^n,\ j_n=J2^n`$,
$`I_n=[T_{n-1},T_n]`$, $`w_n=\int_{I_n}W(t)\,dt`$, and
$`M_n=\int_0^{T_n}W(t)q_{j_n}(t)\,dt`$.
For all sufficiently large $n$, $`w_n\le4w_{n-1}`$. Also,
on $I_n$ and $I_{n-1}$, the quantities $q_j(t)$ for
$`j=j_n,j_{n-1}`$ lie between $`q_j^*/2`$ and $`2q_j^*`$.
Indeed $`\|x_t-x_*\|=o(t^{-1/4})`$ by the dyadic sum, whereas
$`q_j^*\ge c/\sqrt{1+j}`$ and $J$ is fixed.

Iterating the convolution bound from Section 4 through $j_n/2$
steps, integrating in time and using positivity gives

```math
 \begin{aligned}
 M_n
 &\le \left(\int_0^{T_n} g^{*(j_n/2)}(u)\,du\right)
             \int_0^{T_n}W(t)q_{j_{n-1}}(t)\,dt\\
 &\le e^{1-c_0 J/2}\big(M_{n-1}+2w_n q_{j_{n-1}}^*\big)
 \le 17 e^{1-c_0 J/2} M_{n-1}.
 \end{aligned}
```

Here (11) was used at $z=1/T_n$, followed by
$`M_{n-1}\ge w_{n-1}q_{j_{n-1}}^*/2`$.
On the other hand $`M_n\ge w_n q_{j_n}^*/2\ge c_J 4^{-C n}`$
for an exponent $C$ independent of $J$ by the polynomial bound
on $W$. Choosing $J$ so large that the geometric ratio in the
upper bound is smaller than $4^{-C}$ contradicts this. This proves
the sign-conditional strengthening. The sign was only used to bound
$`w_n/w_{n-1}`$ from above.

## 8. Implications for the proposed 3+9 crossover

For $p=3,\ s=9,\ \lambda=1/2$ we have $a=6,\ b=39$ and
$f'''(1)=255$. The theorem gives the following test for any
proposed long-time fit with positive amplitudes for the energy gap
and the radial deficit.

| Candidate energy behavior | Necessary behavior of the reaction deficit if it is a power |
|---|---|
| $`D\sim c\,t^{-1/2}`$ | $3/5\le\beta\le1$ |
| $`D\sim c\,t^{-2/3}`$ | $2/3\le\beta\le1$ |
| $`D\sim c\,t^{-\alpha},\ \alpha>1`$ | $2(1+\alpha)/5\le\beta\le1$ and persistent initial correlation |

In particular, if the two deficits have the **same** exponent, then
$2/3\le\alpha=\beta\le1$. A common $1/2$ exponent is excluded.
A $1/2$ exponent for the energy alone is still possible. In a mixture
$`h=h_p+h_s`$ but $`\mu=p h_p+s h_s`$, with $h_k$ the separate
root contributions. Identifying their rates would require another
argument. For comparison, in a pure degree $`k>2`$ model the proof
also applies with just that type of root, and $\mu=kh$ forces equal
exponents by the Cesàro limit. This gives the lower bound $2/3$ on
a pure energy exponent, without proving equality.

**Proof of (S) and an offset-free test.** The exposure in Section 1
applies separately to each homogeneous part. With $`E_k=-h_k`$ and
$\delta=2d-\mu$, solving the two linear equations for the component
energies gives the exact identities

```math
 E_p=\frac{s E+\mu}{s-p},\qquad E_s=\frac{-p E-\mu}{s-p}.
```

The same formulas at $E_\infty,2d$ define their limiting Cesàro
averages by (3). Suppose $`0<\alpha<2/3`$ and $D(t)\sim c t^{-\alpha}$.
On $[v,2v]$ equation (3) bounds the increment of $A$ above by
$O(v^\gamma\log^{3/5}(2+v))$ with $`\gamma=(3-2\alpha)/5>0`$.
Summing backwards over dyadic intervals to a bounded start time and
using the lower bound on $A$ proves the same bound for $|A(t)|$.
It follows that

```math
 |\langle\delta\rangle_t|\le
 C_* t^{-2(1+\alpha)/5}\log^{3/5}(2+t)=o(t^{-\alpha}).
```

This is a signed average. Substitution gives (S), since
$`\langle D\rangle_t\sim c t^{-\alpha}\int_1^2 u^{-\alpha}\,du`$.
In particular define $`\Delta_t Y=\langle Y\rangle_t-\langle Y\rangle_{2t}`$. Differencing the asymptotics preserves the ratios in
(S), because $`1-2^{-\alpha}>0`$. For a true 3+9 half-power law one
must therefore observe

```math
 \frac{\Delta_t E_3}{\Delta_t E}\to\frac32,\qquad
 \frac{\Delta_t E_9}{\Delta_t E}\to-\frac12,\qquad
 \frac{\Delta_{2t} E}{\Delta_t E}\to\frac1{\sqrt2}.
```

The first two limits hold for all powers strictly between zero and
$2/3$. Their errors are $O(t^{-(2-3\alpha)/5}\log^{3/5}(2+t))$,
because the exact component identities leave only a constant times
$`\Delta_t\delta/\Delta_t E`$. At $\alpha=1/2$ the polynomial
factor is just $t^{-1/10}$, so this bound permits slow convergence
of the ratios. It supplies no error rate for the third limit.

In any mixture eventual nonincrease of the higher-order
energy alone would rule out that entire range. I have not assumed
or proved such monotonicity. The component difference test can also
be evaluated from the total energy and the reaction.

For individual sample times,
$D(t)\sim c t^{-\alpha}$, $`\alpha>0`$, implies

```math
 \frac{E(2t)-E(4t)}{E(t)-E(2t)}\ \longrightarrow\ 2^{-\alpha}.
```

This follows by subtraction. An early ratio near $1/\sqrt2$
only describes that window. The bounds above neither select a slower
power nor exclude non-power-law relaxation.

* [Lang, Citro, Leuzzi and Ricci-Tersenghi, DYNAMITE, Fig. 8 and §4.3](https://arxiv.org/abs/2604.06309)
  report the early $1/2$ behavior and its slowdown. Their discussion
  leaves the mixed decay exponent for future work.
* [Folena and Zamponi, SciPost Phys. 15, 109 (2023)](https://doi.org/10.21468/SciPostPhys.15.3.109)
  use finite-order series and numerical extrapolation. In the
  [arXiv version, Tables I–II and Appendix B](https://arxiv.org/abs/2303.00026)
  the 3+9 row uses $\lambda=0.781$, with an overall factor $1/2$
  in the covariance. The different mixture weight matters. Multiplying
  $f$ by a positive constant $c$ just sends $E(t)$ to
  $\sqrt c E(\sqrt c t)$ by scaling the Hamiltonian.
* [Lang et al., Aging Phase Diagram and Exact Asymptotic Energies, Fig. 2 and Eqs. (9), (13)](https://arxiv.org/abs/2608.20623)
  assign 3+9 to the one-step branch. Their prescription in the
  question's normalization gives $X=d/a-1/d$ and
  $E_\infty^{\rm branch}=-a/d-X=-23/(2\sqrt{39})$. This is a
  reference under their asymptotic assumptions. My proof uses neither
  that value nor the one-step selection and does not establish either.

The [PC-6110 entry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6110)
suggests extending the numerical integration. This partial result gives
analytical restrictions in the thermodynamic limit. It supplies no new
long-time numerical run, no proof of weak memory, and no complete
mixture-dependent law. The comparison is to the supplied problem and
its cited papers. I could not verify a separate proposal issue.

## Verification scope

Run the accompanying verifier with ordinary Python 3. It uses rational
arithmetic and explicit failures, with optimizations disabled. It
enumerates marked noncrossing matchings through nine pairs, checks
the height polynomial inequalities for the half mixture in a Bernstein
basis (nonnegative coefficients suffice since the basis is nonnegative),
and compares the tree ODE with a bivariate response series for two
mixtures. It deliberately tests a missing class of exterior matchings
and a wrong memory factor.

For the series check, a tree with $m$ internal vertices first appears
at order at least $m$. This follows by induction on Taylor order in
(6). The birth term multiplies the children and is integrated once.
A contraction from a parent of size $r$ to a child of size $m$
starts, after integration, at order at least $2r-m$, including
the other children. A size- $r$ term in the scalar energy or reaction
starts at order $2r-1$. Thus omitting trees of size five and above
cannot change those scalars through order eight. More explicitly the
error in a retained size- $m$ coordinate starts at order at least
$10-m$. Induct on Taylor order using the same rules, since an error
from one child in a birth product gains at least one order, and an
error from a size- $r$ parent gains $r-m$ orders on contraction.
An error in another child of a contraction also carries the parent
factor. The scalar projection term respects these bounds by the
product rule. Consequently two-time inner products through total
order eight are exact. The verifier also checks the algebra of the
component ratios. These tests check finite identities only.
The limit arguments are analytical and have not been formalized in Lean.

**STATUS: PARTIAL**
