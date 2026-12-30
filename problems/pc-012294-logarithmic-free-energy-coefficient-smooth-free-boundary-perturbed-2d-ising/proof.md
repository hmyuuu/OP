# A smooth free boundary with simultaneous lattice crossings

**PC-12294 · Proposed Full Solution (negative answer)**

## 1. Statement and scope

Put $t=1/a$, so that the integer sites are $A_t=\mathbb Z^2\cap t\Omega$.
Use unordered bonds once, with both endpoints retained, in the zero-field model
$$
 P_s(A)=\log\sum_{\sigma\in\{-1,1\}^A}
 \exp\left(s\sum_{\{i,j\}\subset A} J_{j-i}\sigma_i\sigma_j\right),
 \qquad
 J_v=\begin{cases}
 1 & |v|_2=1,\\
 \lambda & |v|_2=\sqrt2,\\
 0 & \text{otherwise}.
 \end{cases}
$$
Here $P_s$ denotes **log partition function**. Write $p_s$ for its thermodynamic
limit per site in squares, $Q_s(t)=P_s(A_t)-p_s|A_t|$, and $s_c$ for the
onset of spontaneous magnetization, i.e.
$s_c=s_c(\lambda)=\inf\{s\ge0:m^+(s)>0\}$ with all exterior spins
fixed to plus in the infinite-volume limit. This choice of diagonal bonds is a
finite-range ferromagnetic perturbation with all the specified symmetries.

**Theorem.** There is a single bounded $C^\infty$ Jordan domain, simply
connected and of Euler characteristic one, with the following properties.

1. For every $0\le\lambda\le 1/128$, at $s=s_c$ and for **every** real
   constant $B$,
   $$
      \limsup_{t\to\infty}\frac{|Q_s(t)-Bt|}{\log t}=+\infty.       \tag{1}
   $$
   In fact this holds at every fixed finite $s\ge 1/8$.
2. The limit $b=\lim_{t\to\infty}Q_{s_c}(t)/t$ exists for this domain
   whenever the critical infinite-volume plus magnetization vanishes.
   This includes the nearest-neighbor model by classical results. It also
   includes all sufficiently small **positive** $\lambda$ on invoking the
   bulk spin theorem specified in Section 7. That extension of the
   surface-limit assertion uses a recent preprint. Part 1 has no such dependency.
3. The same domain gives a counterexample **with** a surface limit for
   arbitrarily weak nonzero attractive pair and four-spin perturbations,
   using published planar Ising theorems alone for the critical inputs
   (Section 10). This additional family uses a signed four-spin coefficient.

Consequently there is no universal finite coefficient, with either sign,
under the stated hypotheses. The obstruction concerns the specified
site selection and subtraction. No inference about the sign of an anomaly
for a continuum regularization is needed. Section 8 also gives a version
with reciprocal integer meshes.

## 2. An explicit smooth domain

Use the compact countable set
$$
 E=\{0\}\cup\bigcup_{k\ge2}
   \{2m/9^k:1\le m\le 3^k,\ m\in\mathbb Z\}\subset[0,2/9].
$$
Its only accumulation point is zero. Set $E'=E\cup\{-1/2,1/2\}$.
On $[-1/2,1/2]$ set $h=0$ on $E'$, and on every complementary
interval $(u,v)$ set
$$
 h(x)=\exp\{-1/[(x-u)(v-x)]\}.
$$
For $1/2<|x|\le1$ put
$$
 r(x)=\sqrt{1-x^2},\qquad
 h(x)=(2-r(x))\theta(4|x|-2),\qquad
 \theta(z)=\frac{\rho(z)}{\rho(z)+\rho(1-z)},\qquad
 \rho(z)=\begin{cases}e^{-1/z}& z>0,\\0& z\le0.\end{cases}
$$
Use $r(x)=\sqrt{1-x^2}$ also in the central interval. With $c=\sqrt[3]2$,
take
$$
 \Omega=\{(x,y):-1<x<1,\quad
       1-c(h(x)+2r(x))< y < 1-ch(x)\}.                         \tag{2}
$$

Here are three facts about (2).

**Smoothness.** On a gap let $w=(x-u)(v-x)$. Its first two derivatives
are bounded uniformly and higher ones vanish. Each fixed derivative of
$h$ is bounded by a constant times $(1+w^{-M})e^{-1/w}$ for some
$M$. Since $w\le\operatorname{dist}(x,E')$, these derivatives decay
faster than every power of the distance to $E'$. Extending them by zero
on $E'$ gives successive derivatives there by the difference quotient,
including at the accumulation point. The cutoff matches all jets at
$|x|=1/2,3/4$. For $|x|\ge3/4$ the two graphs are
$1-2c\pm c\sqrt{1-x^2}$, joining along an ellipse at its two ends.
The vertical sections have positive length for $|x|<1$, giving a smooth
simple closed curve bounding a topological disk.

**Tangent directions.** Every fixed tangent direction occurs on a set
of arclength zero. Indeed, except for countably many points the boundary
consists of countably many real analytic arcs with no affine subarc.
On each central gap the upper graph is nonconstant and flat to all orders
relative to height 1 at the ends. The lower graph has nonzero limiting
second derivative there since $r''\ne0$. The same arguments at
$|x|=1/2$ apply to the transition arcs. The remaining arcs are elliptic.
Analyticity now gives the assertion by isolated zeros of the slope
equation, treating the vertical endpoints separately.

**Rational points.** The boundary points having both coordinates rational
are precisely
$$
                       (x,1),\qquad x\in E'.                    \tag{3}
$$
For rational $x$, the field $\mathbb Q(r(x))$ has degree at most two,
whereas $c$ has degree three. Thus a nonzero element of that field times
$c$ cannot be rational. This handles $E'$, the outer ellipse including
its ends, and the transition when $4|x|-2=1/2$.
On a central gap at a rational argument, $h$ is the exponential of a
nonzero rational since the endpoints are rational. It is transcendental
by the transcendence of $e$. On the open transition with rational
$z=4|x|-2\ne 1/2$, the factor
$\theta(z)=1/(1+\exp(1/z-1/(1-z)))$ is likewise transcendental.
The nonzero algebraic factors and algebraic shifts in (2) preserve
transcendence in these cases. This proves (3).

## 3. The jump in the bulk-subtracted quantity

Fix $n=9^k$, $k\ge2$. By (3) the only integer sites on $n\partial\Omega$
are
$$
       D_k=\{(i,n):i/n\in E,\ i\in\mathbb Z\}.
$$
The extra two points in $E'$ are missed because $n$ is odd. All these
columns are even, as every point of $E$ has even numerator and odd
denominator in reduced form (including zero). There are at least $3^k$
such sites. More precisely,
$$
 M_k=|D_k|=1+3^k+\sum_{\ell=2}^{k-1}(3^\ell-3^{\ell-1})
          =3^k+3^{k-1}-2.                                     \tag{4}
$$
Later levels that hit this grid lie in the level $k$ list because of
their parity and smaller extent. Level $\ell<k$ contributes the points
above $2/3^{\ell+1}$ up to $2/3^\ell$, since its smaller points are
already on the next list.

At each hit the point $(i/t,n/t)$ crosses the upper graph from outside
to inside as $t$ increases through $n$. In fact the derivative of
$1-ch(i/t)-n/t$ there is $1/n>0$. The site directly below is strictly
inside at $n$, the one above is outside, and both horizontal neighbors
are strictly outside by parity and the upper bound 1 on height. Only
finitely many lattice sites can be relevant on $[n-1,n+1]$. All other
memberships are constant in some neighborhood of $n$ by continuity.
Thus there are two open intervals abutting $n$ on which the two site
sets are fixed, say $A^-$ and $A^+=A^-\sqcup D_k$. No convention for
a tie is used. In particular the added sites each have exactly one
nearest neighbor and have no mutual bonds of either kind.

For positive couplings the even-subgraph expansion gives
$$
              p_s\ge \log 2+2\log\cosh s.                      \tag{5}
$$
Indeed the empty graph alone after expanding
$e^{K\sigma_i\sigma_j}=\cosh K(1+\tanh K\,\sigma_i\sigma_j)$
gives the bound in squares, with two nearest-neighbor bonds per site
in the limit. The pressure exists also by the argument in Section 5.
Summing each new spin conditional on the old spins gives a factor
$2\cosh(s\sigma_{\rm below}+s\lambda\sum_{\rm diag}\sigma_j)$,
at most $2\cosh(s)\exp(4s\lambda)$, using $|(\log\cosh)'|\le1$.
Four is a conservative bound on the number of diagonal neighbors.
Consequently for $t_\pm=n\pm\epsilon_k$ in the respective intervals,
$$
 Q_s(t_+)-Q_s(t_-)\le -M_k(\log\cosh s-4s\lambda)
                        \le -\delta M_k,\qquad
 \delta=1/129-1/256>0.                                        \tag{6}
$$
The last inequality for $s\ge1/8$ uses monotonicity of
$(\log\cosh s)/s$ by convexity, and
$\log\cosh(1/8)\ge\log(1+1/128)\ge1/129$.
In particular (6) uses the **actual change** $M_k$ in site count.

Take $0<\epsilon_k<n^{-2}$ small enough as above. The larger of
$|Q_s(t_\pm)-Bt_\pm|$ is at least
$(\delta M_k-2|B|n^{-2})/2$. This proves (1) since
$3^k/\log(9^k)\to\infty$. The crossing can be arbitrarily narrow.
The question takes a limit over meshes and imposes no lower bound on
their separation.

For completeness $s_c\ge1/8$. In the plus state the conditional mean
of a spin is $\tanh(s\sum J_v\sigma_{i+v})$. Couple plus and minus
states in order, as justified in Section 5. Translation invariance,
spin reversal and the Lipschitz constant one of tanh give
$2m^+\le s(4+4\lambda)2m^+$, forcing zero magnetization for
$s\le1/8$. The threshold is finite by monotonicity compared with
nearest neighbors. This finishes the proof of part 1.

## 4. Boundary pattern counts

We prove the geometric input needed for existence of $b$. Let $U,V$
be finite disjoint nonempty sets of integer offsets. Count anchors
$z\in\mathbb Z^2$ with $z+U\subset A_t$ and $(z+V)\cap A_t=\varnothing$.
Call their number $L_t(U,V)$. For a smooth Jordan curve with the
tangent property in Section 2 and outward unit normal $\nu$,
$$
 \frac{L_t(U,V)}t\ \longrightarrow \int_{\partial\Omega}
 \left[\min_{v\in V}\nu\cdot v-\max_{u\in U}\nu\cdot u\right]_+
 \,d\ell .                                                    \tag{7}
$$

Here are details to account for grid alignment. Each anchor is within
a fixed distance of the scaled curve since a segment from a black
(inside) to a white (outside) site meets the boundary. A radius $R\ge1$
tube about a scaled arc of unscaled length $l$ contains at most
$C(tlR+R^2)$ integer sites, by covering the arc with
$O(1+tl/R)$ disks of radius $2R$ and enlarging these disks for the tube.
The finite collection of directions giving equal projections of any two
distinct offsets has a closed null preimage on the curve. Cover it by
finitely many open arcs of total length below any prescribed $\eta>0$.
Their contribution divided by $t$ is $O_{U,V}(\eta)+o(1)$.
Partition the remaining compact arcs into finitely many graph pieces,
permuting and reflecting the coordinate axes so the domain is locally
below $y=f(x)$, $x\in[\alpha,\gamma]$, with a slightly larger chart.
These operations preserve the integer grid. One may assign anchors by
nearest boundary point and use the columns $i/t\in[\alpha,\gamma]$
in the local strip instead. The two assignments differ by $O(1)$
sites per endpoint, since the strip width in lattice units is fixed and
the graph has bounded slope. The nearest projection is unique in a
sufficiently thin tube of a compact smooth embedded curve.

In each such column use the thresholds
$$
    H_w(i)=t f((i+w_1)/t)-w_2
           =t f(i/t)+f'(i/t)w_1-w_2+o(1).
$$
The error is uniform. The order is fixed for all large $t$, by strict
separation of the projections. The inside conditions on row $j$
are $j<H_u(i)$, the outside conditions $j\ge H_v(i)$.
If the interval is empty the count is zero. Otherwise let $u$ minimize
the inside thresholds and $v$ maximize the outside thresholds.
The count is exactly
$$
 \lceil t f((i+u_1)/t)\rceil-\lceil t f((i+v_1)/t)\rceil-u_2+v_2 .
$$
When summed over consecutive columns the rounding errors cancel except
at a bounded number of endpoints, because they are two integer shifts
of the same sequence. Dividing by $t$ now gives the integral of
$f'(x)(u_1-v_1)-u_2+v_2$ by Riemann sums. This is (7) on the piece,
using $\nu=(-f',1)/\sqrt{1+f'^2}$. Let $\eta\downarrow0$.
The same proof uses floors if ties are retained. In particular any
fixed-radius function of the site mask vanishing on both constant
patterns has a sum divided by $t$ with a finite limit.

## 5. Thermodynamic and local estimates

We give details of the surface-limit argument. This also distinguishes
the obstruction in (1) from nonexistence of the leading surface term.

**Monotonicity and comparison.** For a finite Ising system with nonnegative
couplings and fields, every spin monomial has nonnegative expectation,
and its expectation is increasing in the couplings and fields (weak
inequalities throughout). The first fact follows by expansion in the
couplings and fields. For the second, differentiate to obtain a covariance
of two monomials. Twice the covariance is the expectation in two independent
copies of the product of their two monomial differences. In the variables
$U_i=(\sigma_i+\sigma_i')/2,\ V_i=(\sigma_i-\sigma_i')/2$, each difference
has nonnegative polynomial coefficients. So does the power series of the
joint weight, since the bond terms are $2K_{ij}(U_iU_j+V_iV_j)$ and the
fields are $2h_iU_i$. Summing each monomial over the four choices
$(\pm1,0),(0,\pm1)$ at each site gives zero or a positive number. This
proves the required Griffiths inequalities, including comparison of free
volumes by adding independent spins first.

For fixed ferromagnetic couplings, increasing any boundary spins or fields
orders the measures stochastically. Indeed single-site heat-bath updates
have increasing plus probabilities, so common uniform variates preserve
order and finite-volume equilibrium follows by irreducibility and
aperiodicity with random site choices. Thus plus and minus boundary limits
exist by nesting and bound all Gibbs states. They are translation invariant
for the full homogeneous system, with ordered couplings of the two laws
obtained by subsequential limits. If the plus magnetization $m^+(s)$
vanishes, the two states agree, by spin reversal and the ordered coupling.

We will repeatedly use a local consequence. Write $B_R(i)$ for an
integer sup-norm ball. Consider any finite or infinite system with
zero fields, bonds between 0 and $sJ$, with missing sites represented
by independent spins. Compare its two-spin expectation on $i,j$
with that in its restriction to $B_R(i)$ with free boundary,
$\|i-j\|_\infty\le1,\ R\ge2$. Conditional on the exterior the inside
law and the free restriction can be sandwiched in a common coupling
between the same all-plus and all-minus boundary laws for the restricted
interactions. Use the ordered update construction, with both intermediate
chains run between the extremes. The probability of disagreement of the
extremes at a site equals its plus magnetization. This is bounded by the
homogeneous plus magnetization there in the box, by the preceding
coupling and field monotonicity, then by that in a centered box of
radius $R-1$ by nesting. Consequently the difference of the product
expectations is at most
$$
      4m^+_{R-1}(s),\qquad
      m^+_r(s)=\langle\sigma_0\rangle^+_{B_r(0),s}.              \tag{8}
$$
This is uniform over all patterns of weakened bonds. In particular
$m^+_r(s_c)\downarrow0$ if $m^+(s_c)=0$.

**Subcritical rate.** We use the finite-range Ising sharpness theorem
[1, Theorem 2.1(3)] in the following form. For a nonnegative
translation-invariant finite-range pair interaction on the square
lattice, at $s<s_c$ the infinite-volume zero-field two-spin function
is bounded by $C_s e^{-\kappa_s\|x-y\|_\infty}$ with $\kappa_s>0$.
Here the threshold is defined by plus magnetization. Equivalently one
uses the state obtained by taking positive field down to zero in
infinite volume. To see this equivalence, one can take any sequence of
positive fields decreasing to zero at differentiability points of the
convex infinite-volume pressure in the field. At such points the
translation-invariant plus and minus boundary limits have the same
magnetization, by the finite-volume derivative squeeze between secant
slopes and the boundary-order bound on differences of log partition
functions. Hence they agree by ordering. Their limit dominates the
zero-field plus state by monotonicity and is dominated by it by fixing
a finite plus box before sending the fields to zero. Existence of the
pressure with field follows, for example, by tiling a large square by
squares of side $L$, dropping bonds between them at cost $O(1/L)$
per site and discarding a vanishing fraction of leftover sites.
For $s<s_c$ the zero-field state is unique. All finite free
two-spin correlations at smaller nonnegative strengths are bounded by these
two-spin functions.

For clarity, exponential decay also bounds $m_r^+(s)$ exponentially.
In a zero-field finite free box write $\sigma_S=\prod_{j\in S}\sigma_j$.
For odd $S$ on the inner boundary, disjoint from 0,
$$
 \langle\sigma_0\sigma_S\rangle
 \le\sum_{x\in S}\langle\sigma_0\sigma_x\rangle
                    \langle\sigma_{S\setminus\{x\}}\rangle .     \tag{9}
$$
In the even-subgraph expansion a monomial numerator sums products of
$\tanh K_e$ over bond sets with prescribed odd-degree set. Multiply
the numerator on the left by the empty-source denominator. In each
pair of bond sets the symmetric difference has odd set
$\{0\}\cup S$, so 0 connects therein to some $x\in S$.
Choose such an $x$ and path deterministically from that difference.
Exchange edge ownership along the path. This preserves weight and the
symmetric difference and is invertible on its image. The two odd sets
are now $S\setminus\{x\}$ and $\{0,x\}$, proving (9).
Expand the plus boundary fields $h_x\ge0$ as factors
$1+\tanh(h_x)\sigma_x$, with common constants canceled. Apply (9)
in the numerator and bound the remaining even sums by the denominator.
This yields
$$
        m_r^+(s)\le\sum_{x:h_x>0}\tanh(h_x)
                         \langle\sigma_0\sigma_x\rangle^{\rm free}_{B_r,s}.
$$
The sum has $O(r)$ terms at distance $r$. Absorbing this polynomial
factor, (8) decays exponentially uniformly for strengths up to any
fixed $s<s_c$.

**Pressure deficit.** Let $g_A(i,j;u)$ be the free pair expectation
and $g_\infty(v;u)$ its full-lattice free limit at displacement $v$.
The latter exists by monotonicity. For $i\in A$ put
$$
 e_A(i;u)=\tfrac12\sum_{v:i+v\in A}J_v g_A(i,i+v;u),\qquad
 e_\infty(u)=\tfrac12\sum_v J_v g_\infty(v;u).
$$
In growing squares the mean of $e_A$ tends to $e_\infty$ at each
$u$, by comparison at interior sites with arbitrary fixed boxes and
then exhaustion. Differentiating the finite log partition function
and integrating from 0, bounded convergence gives
$$
 p_s=\log 2+\int_0^s e_\infty(u)\,du,\qquad
 d_s(A):=p_s|A|-P_s(A)
 =\sum_{i\in A}\int_0^s(e_\infty(u)-e_A(i;u))\,du.              \tag{10}
$$
All site deficits in (10) are nonnegative. No critical differentiability
of the pressure is being assumed.

For $s<s_c$, the integral at $i$ is $O_s(e^{-\kappa R})$ when
$B_R(i)\subset A$, by applying (8) to both systems. For a fixed
$L\ge2$, form a local approximation to (10) by setting this integral
to zero if $B_L(i)\subset A$, and otherwise using $A\cap B_L(i)$
in place of $A$ in $e_A$. Set the summand to zero off $A$.
This is a fixed-radius function of the mask vanishing on constant
patterns. For $A_t$, the error in the boundary layer is at most
$C_s(tL+L^2)e^{-\kappa L}$ by (8) and the tube bound.
For sites with maximal contained box radius $r\ge L$, a missing
site is at distance $r+1$, giving the further error bound
$$
   C_s\sum_{r\ge L}\big(t(r+1)+(r+1)^2\big)e^{-\kappa r}.
$$
After division by $t\ge1$ both errors tend uniformly to zero as
$L\to\infty$. By (7) the local sums divided by $t$ converge for each
$L$. Thus $d_s(A_t)/t$ has a finite limit for every $s<s_c$.

## 6. Passing to criticality by cutting bonds

Suppose $m^+(s_c)=0$. To avoid multiplying a slow critical mixing rate by
a volume, we compare **increments** of (10) to increments of a boundary
quantity. For finite $A$ in a larger box $D$, define
$$
 W_s^D(A)=P_s(D)-P_s(A)-P_s(D\setminus A).
$$
Let $C(A)$ be the unordered positive-weight bonds from $A$ to its
complement in the full lattice. Take $D$ large enough to contain them.
For $0\le w\le s$, differentiation gives
$$
 W_s^D(A)-W_w^D(A)
 \ \ge\ \int_w^s\sum_{i\in A}(e_D(i;u)-e_A(i;u))\,du .
$$
Indeed the omitted terms have roots outside $A$ and are nonnegative
by free correlation monotonicity. On the other hand, interpolating
only the crossing bonds from 0 to their actual values gives
$$
 W_s^D(A)=s\sum_{\{i,j\}\in C(A)}J_{j-i}
     \int_0^1 g_{D,A,q}(i,j;s)\,dq,
$$
where $q$ multiplies exactly the crossing couplings. The free limit in
$D$ exists for every such correlation by monotonicity. Denote the
resulting cost by $W_s(A)$. Taking $D\uparrow\mathbb Z^2$ for fixed
$A$ gives
$$
       0\le d_s(A)-d_w(A)\le W_s(A)-W_w(A).                     \tag{11}
$$

With $s=s_c$, the integrands at $w$ tend as $w\uparrow s_c$ to
those at $s_c$ **uniformly** in the set $A$, the crossing bond and
$q$. In fact their free box approximations have errors at most
$4m^+_{R-1}(s_c)$ by (8), even for the weakened interactions.
For fixed radius the approximations are uniformly continuous in the
strength on $[0,s_c]$, by finitely many masks up to translation and
continuity of finite spin sums on a compact parameter set including
$0\le q\le1$. First take the radius large and then $w$ close to
$s_c$. Including the prefactor, (11) yields
$$
       0\le d_{s_c}(A)-d_w(A)
         \le \varepsilon(w)\sum_{\{i,j\}\in C(A)}J_{j-i},
       \qquad \varepsilon(w)\longrightarrow0.                  \tag{12}
$$
The sum for $A_t$ is $O(t)$ by the tube bound. Hence
$d_{s_c}(A_t)/t$ is uniformly approximable, for $t\ge1$, by functions
with finite limits at infinity. Its limit exists, and its negative is
precisely the $b$ asked for. This establishes the surface assertion
under the stated magnetization hypothesis.

## 7. Inputs at the critical point

* At $\lambda=0$ we use the classical square-lattice critical point
  $s_c=\tfrac12\log(1+\sqrt2)$ and zero critical plus magnetization.
  For example, the latter follows directly by comparison with the
  finite-domain plus one-point bound of [2, Theorem 1.2] at the center
  of a disk, which is $O(R^{-1/8})$ for lattice radius $R$.
  Fixing the boundary layer to plus only increases that expectation.
  This gives a counterexample with a proved surface limit using only
  established Ising results. The same applies if a small nonzero
  perturbation just changes the strength of every nearest-neighbor bond,
  by rescaling inverse temperature.
* For a genuinely different bond set, use [3, Theorem 1.1] as an
  **external preprint input**. The [repository's caveat](https://github.com/openai/math#readme)
  describes the preliminary verification status of this collection.
  We have not independently verified the preprint proof. The exact consequences used are these.
  For unit nearest-neighbor coupling and a sufficiently small fixed
  multiple of the square-symmetric diagonal pair potential, there is
  a positive strength $s_*$ at which the plus one-point function
  at the center of a disk of lattice radius $R$ is $O(R^{-1/8})$
  and the plane periodic-limit two-point function at displacement
  $(R,0)$ is asymptotic to a positive constant times $R^{-1/4}$
  along integer $R$. The potential is 1 on each unordered diagonal
  pair and 0 on other sets, so it is an even finite-range potential
  of the required symmetry. The plus boundary in [3] keeps interactions
  meeting the disk and fixes outside spins. Neither of the two spin
  statements concerns a free-energy expansion.

  The first estimate bounds the infinite plus magnetization from
  above, hence $m^+(s_*)=0$. Thus $s_*\le s_c$ by monotonicity.
  If $s_*<s_c$, every periodic subsequential state would equal the
  unique zero-field state, since finite range gives the Gibbs conditional
  laws in the limit and the two extremal bounds agree. The second
  estimate would contradict [1]. Therefore $s_*=s_c$. This identifies
  the temperature without assuming equality of two candidate definitions
  of criticality. Take $0<\lambda<\min(1/128,\lambda_0)$, where
  $\lambda_0>0$ is the existence radius in [3]. No numerical lower
  bound on this radius is claimed.

Even if [3] is set aside, (1) for positive diagonal coupling is
unconditional and excludes the claimed logarithmic limit for any
proposed $b$. In that case the separate proof of existence of $b$
for positive diagonal coupling here requires the hypothesis in Section 6.
There is no such dependency on [3] in the nearest-neighbor example.

## 8. A restriction to reciprocal integer meshes

Although (1) already disproves the limit as posed, one may also obtain
a fixed smooth example under the additional convention $a=1/N$.
Fix a model for which $b$ was established. For $d\in(1,2)$ the
domain $d\Omega$ has surface constant $db$ and its residual at
$1/N$ is $Q_{s_c}(Nd)-bNd$. For each integer $j\ge2$, take
the union over $N\ge j$ of the interiors in $(1,2)$ of
$$
   \{d: |Q_{s_c}(Nd)-bNd|>j\log N\}.
$$
This open set is dense. In any given open subinterval, choose an
interior point $d_0$, then $N$ nearest to $9^k/d_0$. Both
$t_\pm/N$ from Section 3 lie in the subinterval for all sufficiently
large $k$. At least one satisfies the strict inequality by (6) and
lies in the interior because the site set is locally constant there.
By the Baire category theorem the intersection over $j$ is dense.
Any one dilation in this intersection suffices. The argument can even
be intersected over a countable list of models with established $b$.

## 9. Dependencies and scope of Sections 1–8

The Ising inputs for the pair model are listed below. We also used the standard
transcendence theorem for $e$, the tubular neighborhood theorem for
compact smooth embedded curves, elementary real analysis, and the
Baire category theorem in Section 8. The bounds on $s_c$ only need
ferromagnetic comparison and finiteness of the nearest-neighbor
threshold. The proof does not assume a continuum anomaly or a rate
for critical boundary mixing. It leaves open a coefficient for a disk,
a curvature-restricted class, or a different subtraction that tracks
microscopic boundary geometry. Those additional restrictions do not
occur in the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012294/).
The motivation in [the ICM survey, Section 5, equation (5.2)](https://arxiv.org/abs/2110.09372)
is distinct from the lattice estimates proved here.

1. [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model, Theorem 2.1](https://arxiv.org/abs/1502.03050).
2. [Conformal invariance of spin correlations in the planar Ising model, Theorem 1.2](https://arxiv.org/abs/1202.2838). See also [The critical temperature for the Ising model on planar doubly periodic graphs](https://arxiv.org/abs/1209.0951).
3. [Conformal universality of bulk Ising correlations under weak interactions, Theorem 1.1, September 2026 preprint](https://www.alphaxiv.org/abs/2612.openai-conformal-universality-of-bulk-ising-correlations-under-weak-interactions.pdf). [Source repository](https://github.com/openai/math/tree/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026).

## 10. Independent nonzero perturbations from a planar model

This section supplies a second route to a genuinely perturbed example
with a surface limit, independent of [3]. It uses a weak **even multispin**
perturbation, as in the class of potentials in Section 2 of the ICM
survey. Its spin law is ferromagnetic in the sense of attractiveness
(the FKG lattice condition). Its four-spin coefficient is negative.
For the more restrictive convention of nonnegative pair couplings
only, Sections 1–8 apply directly.

### 10.1 The potential

On an auxiliary planar graph put a center in each elementary square
and join it to the four corners, keeping all nearest-neighbor bonds.
Give the old bonds strength 1 and the spokes strength $\eta>0$.
Let $B$ be its critical inverse temperature and $K=B\eta$.
For $0<\eta<1$, $1/8\le B\le s_c(0)$, by the same contraction
as in Section 3 (use the maximum over the two types of sites) and
comparison with the square lattice. We use two established planar
results for this locally finite doubly periodic graph with triangular
faces and strictly positive periodic weights.

* [On the double random current nesting field, Theorem 1.5](https://arxiv.org/abs/1712.02305)
  gives zero spontaneous magnetization at criticality.
* [The critical temperature for the Ising model on planar doubly periodic graphs, Theorem 4.4(i)](https://arxiv.org/abs/1209.0951)
  gives exponential decay below criticality. Indeed at a strictly
  subcritical point, sufficiently nearby weights are dominated by a
  slightly larger still subcritical multiple of the original weights.

For four corner spins $s_i=\pm1$, write
$$
 \log\cosh(K\textstyle\sum_i s_i)
   =C+u\sum_{i<j}s_i s_j+v\prod_i s_i.                        \tag{13}
$$
Here
$$
 A=\cosh(2K),\quad u=\tfrac18\log(2A^2-1),\quad
 v=u-\tfrac12\log A,\quad C=2u-v.
$$
These identities follow by checking the three possible absolute spin
sums $0,2,4$. In particular $-u<v<0$, since
$A^2<2A^2-1<A^4$ for $A>1$.

On the **original** square lattice use exponent coefficients
$B+2u$ on each nearest-neighbor pair, $u$ on each diagonal pair
and $v$ on each full elementary square, all multiplied by an inverse
temperature parameter $\tau$. In free volumes retain each monomial
exactly when its support is present. Dividing the coefficients by $B$
and multiplying $\tau$ by $B$ restores the unit reference interaction.
The perturbation is nonzero, is invariant under all required symmetries
and tends to zero in strength with $\eta$. Each mixed spin difference
of the exponent is nonnegative. For example the coefficient of a
diagonal pair conditional on the other two spins is at least $u-|v|$,
and the analogous nearest-neighbor lower bound is $B+2u-2|v|$,
before multiplication by $\tau$. Thus the ordered update argument
applies to this attractive model, including in free volumes.

### 10.2 Checking the critical temperature along the fixed interaction

At $\tau=1$ summing the center spin, with probability weight $1/2$
per sign before adding interactions, gives (13). With plus exterior
spins on the original lattice this is the planar plus system with all
centers of faces touching the region summed. Any terms only on the
fixed exterior are constant. Hence the infinite plus magnetization is
zero. We next verify that this is indeed the threshold when **all**
the original coefficients are multiplied by $\tau$.

First take $\tau\ge4/5$ and put $\cosh(2K_\tau)=A^\tau$,
$K_\tau>0$. In the plus volume, keep the old bonds at $\tau B$.
On each touching square the intended factor is
$\cosh(K\sum s_i)^\tau$, up to constants. The planar star with
individual coupling $K_\tau$ gives the same factor at sums 0 and
$\pm2$. At sums $\pm4$ the desired additive correction to the
factor is
$$
       D=(2A^2-1)^\tau-2A^{2\tau}+1 .
$$
By midpoint concavity or convexity of $z^\tau$, $D\le0$ below 1
and $D\ge0$ above 1.

Expand each planar bond as
$e^{Lss'}=e^{-L}(1+(e^{2L}-1){\bf1}_{s=s'})$.
Selecting all four spokes and summing the center with normalized weight
gives the all-equal indicator times
$a_4=e^{-4K_\tau}(e^{2K_\tau}-1)^4/2=2(A^\tau-1)^2$.
Consequently it suffices to multiply the bond configuration weight by
$1+D/a_4$ on every fully selected star. These factors are nonnegative.
Indeed, for $4/5\le\tau\le1$,
$$
 a_4+D=(2A^2-1)^\tau-4A^\tau+3
$$
vanishes at $A=1$ and has nonnegative derivative for $A\ge1$.
After dividing the derivative by $4\tau$ this amounts to
$A^{2-\tau}\ge(2A^2-1)^{1-\tau}$, which follows from
$A^4\ge2A^2-1$ and $2-\tau\ge4(1-\tau)$.
For $\tau>1$ positivity is immediate.

In the unmodified expansion the selected bonds have weight proportional
to the product of their activities times $2^{k}$, where $k$ counts
components disjoint from fixed spins. The mean of a spin is the
probability it connects to a fixed spin, by summing independent colors
on the other components. This remains true under the multipliers.
The unmodified bond law is positively associated by the finite FKG
inequality (a positive log-supermodular mass on a Boolean lattice
has nonnegative covariance for increasing functions). Indeed wire
the fixed vertices together. The component count is supermodular
because the dimension of the span of the selected edge incidence
vectors is submodular and equals the number of vertices minus the
number of components. For completeness, association follows by
induction on the number of bonds. Conditioning on one bit preserves
log-supermodularity. The likelihood ratio of the two conditional
masses (bit 1 against bit 0) is increasing by the lattice inequality,
so inductive association in the bit-0 law orders the conditional
expectations of any increasing function. Decompose covariance into
mean conditional covariance and covariance of the conditional means.
Both are nonnegative by induction and the one-bit inequality.

For $4/5\le\tau<1$ the multiplier is decreasing in
the selected bond set, so reweighting can only decrease the probability
of connection to a fixed spin. Both $\tau B,K_\tau$ are strictly
smaller than $B,K$, so a common subcritical multiple dominates the
planar comparison model. For $\tau>1$ reweighting can only increase
the probability, and the comparison model dominates a common
supercritical multiple. Taking increasing volumes proves zero magnetization on
$[4/5,1]$ and positive magnetization above 1.

For $0\le\tau\le4/5$ use a finite-box contraction. At $\eta=0$,
uniformly for nearest-neighbor strengths in $[0,4s_c(0)/5]$,
the origin plus magnetization in a radius $R$ square decays
exponentially by Section 5. Choose $R$ such that this bound times
the number of sites in the outer shell $B_{R+1}\setminus B_R$ is
less than $1/2$. By continuity of finite sums uniformly over this
compact range, for small $\eta>0$ the corresponding product for the
perturbed box is less than 1, since $\tau B$ lies in that range
and $u,v\to0$. Couple the infinite plus and minus states in order.
Each shell spin disagrees with probability $m^+$. If the shells
agree the conditional origin means agree, and otherwise their
difference is at most twice the box plus magnetization by
attractiveness. Taking expectations and the union bound gives
$2m^+\le 2m^+|B_{R+1}\setminus B_R|m_R^+$, forcing zero.
This verifies the claimed threshold without assuming temperature
monotonicity for signed multispin coefficients.

### 10.3 The actual free-volume surface limit

First retain the planar graph by cells indexed by $A_t$, each cell
consisting of the original site and the center of its northeast square.
Give every center its normalized measure (subtract $\log 2$ per
center in the log partition function). The argument of Sections 5–6
applies with the following cell interpretation. Sum the two
root energies in each cell, use box radii in cell indices, and take
the maximum of the two plus magnetizations for (8). Bonds have cell
range at most one. The two planar inputs above supply (8) tending to
zero at criticality and the subcritical estimate via (9) for either
root. The initial pressure per cell is $\log 2$ with this normalization.
The cut calculation counts each bond half at each endpoint as before.
Consequently the planar log partition function at $B$, less its
bulk pressure per cell times $|A_t|$, divided by $t$, has a limit.

To implement precisely the stated free monomials, consider every
square with $q$ retained corners. For $q=4$ use the original star
and subtract $C$ from its log factor. For $q=2,3$ the surviving
face contribution is $u$ times the sum of the corner pair products
on that subset. Use a normalized star with uniform coupling $L_q$
to those corners, subtracting the constant term of its log factor.
Indeed the respective coefficients on each pair in the log factors are
$$
  u_2(L)=\tfrac12\log\cosh(2L),\qquad
  u_3(L)=\tfrac14\log(\cosh(3L)/\cosh L).
$$
They start at zero and both exceed $u$ at $K$ by
$A^4>2A^2-1$ and $(2A-1)^2>2A^2-1$, respectively. Thus one
can choose $0<L_q<K$. Use no spokes for $q\le1$. Summing these
face contributions counts each surviving nearest pair twice and
each diagonal once, with exactly the required full-square terms.

The subtracted constants equal $C|A_t|$ plus a sum of fixed mixed
mask terms, since subtracting $C$ times the southwest corner
indicator from the per-face constant leaves zero on both uniform
patterns. The latter sum divided by $t$ converges by (7).
The spoke adjustments relative to the cell model occur only at mixed
faces. Add any missing centers as independent normalized spins and
interpolate linearly between the two spoke lists. The change in
log partition function is the integral over the interpolation parameter
of the sum of each changed coupling difference times its pair
expectation. All bonds stay between zero and their planar critical
values. By (8) the local box approximation to this integral has error
at most $O(t)$ times a quantity tending to zero with the radius,
uniformly in the interpolation parameter. For a fixed radius it is
a sum of local mixed mask functions, hence has a limit after division
by $t$. Thus the change divided by $t$ has a limit as well.
In large squares these same changes and the mixed constants are of
boundary order, so the original pressure per site is exactly the
normalized planar pressure per cell minus $C$. This proves existence
of $b$ with the required free prescription.

### 10.4 The jump survives

At $\tau=1$ the pressure on original sites is at least
$\log 2+2\log\cosh B-|v|$, by dropping the four-spin term at this
worst-case cost and using the positive pair expansion. At a crossing
no complete square containing a new site can occur, because neither
horizontal neighbor is present. Each added spin therefore contributes
at most $\log(2\cosh B)+6u$ to the log partition function by the
one-neighbor argument. The loss after bulk subtraction per addition
is at least $\log\cosh B-6u-|v|$, strictly positive for sufficiently
small $\eta>0$ since $B\ge1/8$ and $u,v\to0$. This proves (1)
for this family at its critical point with the proved surface constant.

## 11. Reproducible finite certificates

The proof above does not rely on numerical extrapolation. The accompanying
standard-library program checks finite consequences and deliberately
corrupts ten of them. Here are details of the mesh witness so that its
very small displacement can be audited without arbitrary-precision
transcendental functions.

Take $n=81,\ p=100000000,\ \epsilon=2^{-p}$. For $|i|\le80$ the
scaled upper and lower heights are
$$
 U_i(t)=t-cth(i/t),\qquad L_i(t)=U_i(t)-2c\sqrt{t^2-i^2}.
$$
At $t=n$, rational interval arithmetic encloses the heights. An
integer square root brackets $r$, and cubing verifies a bracket for
$c$. The omitted peaks beyond level 5 are at most $2/3^6<4/9^3<1/n$.
$4/9^3$ is already a listed peak, so the adjacent gap endpoints
for every nonpeak grid argument in the central interval are known.
For $0\le q<64$, the code encloses $e^{-q}$ by reciprocating the
positive Taylor sum through order 256 for $e^q$ with a geometric
remainder starting at term 257, ratio at most $q/258$. For $q\ge64$
it uses $[0,2^{-64}]$. A separate strict lower bound for central
nonhits is $e^{-q}>2^{-2\lceil q\rceil}$ for $q>0$.

On $|t-n|\le1/4,\ |i|\le80$, the derivatives of both heights
have absolute value below $2^{11}$. Indeed in central gaps
$|h'|\le2$ by $e^u\ge u^2/2$. For $0<z\le1/2$,
$\theta'(z)\le e^2e^{-1/z}(z^{-2}+4)\le54$, and symmetry
handles the other half. Hence $|h'|\le 2+8\cdot54$ in the transition.
On the outer ellipse $|r'(i/t)|=|i|/\sqrt{t^2-i^2}<81$.
Using $c<2,\ h\le2$ gives the asserted derivative bound.
Ordinary rounding decisions have checked clearance $2^{-60}$.
If a nonpeak central upper bracket touches $n$ or gets too close,
the strict lower bound above on $h$ suffices since the largest
relevant $q$ is 43046721 and $2\lceil q\rceil+11<p$.
For a peak, $U_i(n-\epsilon)<n$ and
$U_i(n+\epsilon)>n$, since the displaced argument is at distance at
most $\epsilon$ from the peak and $h\le 2\epsilon^2$ there.
The only possible additional columns, $i=\pm81$, have endpoints
moving by at most $128\sqrt{\epsilon}$ from $n(1-2c)$ on the
right side, which is smaller than the checked integer clearance.
The verifier compares exponents directly. It obtains 25924 and
25934 sites and checks adjacency of every added site.

For the pair model the finite spin check uses a $3\times2$ rectangle
with integer bond weights $151^w,150^w$ for agreement and disagreement,
where $w=128$ for nearest neighbors and 1 on diagonals. These weights
are proportional to the Boltzmann weights for $s=64\log(151/150)$
and $\lambda=1/128$. This test point need not be critical. The code
compares enumeration with the even-subgraph sum, checks the rooted
derivative split in Section 6 on all 62 nontrivial ordered cuts,
and independently sums two extra spins. For (13) it takes $e^K=101/100$,
uses eighth powers of the positive factors to remove fractional powers,
and enumerates the selected spokes for every corner assignment. The
program does not verify infinite-volume theorems or certify the preprint.
