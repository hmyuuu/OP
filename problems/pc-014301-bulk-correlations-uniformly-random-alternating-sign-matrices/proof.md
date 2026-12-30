# Bulk windows of uniform alternating sign matrices

**PC-014301 · Partial Result**

## 1. Statements

Use indices \(1,\ldots,n\) and put
\[
 H(i,j)=\sum_{u\le i,v\le j}A_{uv},\qquad 0\le i,j\le n .
\]
An admissible height has positive-coordinate increments in \(\{0,1\}\).
The ASM boundary is \(H(i,j)=\min(i,j)\) on the perimeter. The two
families of increments are partial row and column sums. Thus alternation
gives admissibility, and taking mixed differences gives the inverse map,
including the correct first and last signs. Each cell is indexed by its
upper coordinate corner \((i,j)\). Its four increments give one of six
types. Two have mixed difference \(+1,-1\), respectively. A zero entry
allows four types. We work with the full increment law.

Write \(c\) for the corner-sum limit shape specified below. The open
liquid region consists of points of \((0,1)^2\) for which
\[
 X^2+Y^2-XY-X-Y+1/4<0,\qquad
 X=\min(x,1-x),\quad Y=\min(y,1-y).
\]
For an interior slope \(q\in(0,1)^2\) let \(\mu_q\) be the unique
stationary maximum-entropy gradient law with that mean increment pair.
Sections 3 and 8 give precise definitions and finite ways of evaluating
it. Let \(Q_R(a)=a+[-R,R]^2\), with lattice points understood for discrete
objects. A box of cells can use the \(4R^2\) cells of this square. Changing
a bounded number of perimeter layers does not affect the limits.

**Theorem 1 (arbitrarily slowly growing windows).** Suppose \(a_n/n\to z\)
in the open liquid region, \(r=r_n\to\infty,\ r/n\to0\), and \(W_n\)
is the box of cells of \(Q_r(a_n)\). Put \(q=\nabla c(z)\). For every
fixed finite increment patch \(D\), let \(P_{n,u}\) be the law of the
patch at \(u\), and let \(\widehat P_n\) be its empirical distribution over
\(u\in W_n\) in one sample. Then
\[
 \Pr(\|\widehat P_n-\mu_q|_D\|_{\rm TV}>\epsilon)
       \le C_\epsilon\exp(-c_\epsilon r^2),\qquad
 \frac{1}{|W_n|}\sum_{u\in W_n}\|P_{n,u}-\mu_q|_D\|_{\rm TV}\ \longrightarrow 0.
 \tag{1}
\]
The first estimate holds eventually for each fixed \(\epsilon>0\).
In the second assertion one may even replace each summand by the
expected TV distance for the law **conditional on all exterior gradients**
outside a square of radius \(L_n\to\infty\) about \(u\). Use the edges
with both endpoints outside the open square, including its perimeter.
Consequently a fixed number of well separated patches at good anchors
have product limits, as made precise in Section 8. This is a density-one
statement about individual probabilities within *every* such window.

**Theorem 2 (prescribed anchors).** For every such deterministic \(a_n\)
and any patch possible in a whole-plane admissible height, its probability
at \(a_n\) has strictly positive liminf. Every subsequential local limit
at \(a_n\) is a gradient Gibbs law with approximate slope \(q\). More
precisely, in any such limit, a height representative \(h\) satisfies
for some \(\beta,b,C>0\) and all sufficiently large \(R\)
\[
 \Pr\left(\max_{v\in Q_R(0)}
 |h(v)-h(0)-q\cdot v|>C R^{1-\beta}\right)
 \le C e^{-b R^{\,2-1/16}} .                                      \tag{2}
\]

**Theorem 3 (central density).** At \(z=(1/2,1/2)\) the limiting
nonzero frequency in (1) is
\[
 p=\frac{3\sqrt3}{2}-\frac{\sqrt3}{\pi}-\frac53
   =0.380080649264857\ldots .                                     \tag{3}
\]
Each sign has frequency \(p/2\), and each zero type has frequency
\((1-p)/4\). For the box centered at
\((\lfloor n/2\rfloor,\lfloor n/2\rfloor)\) the expected nonzero
frequency differs from \(p\) by at most
\(C[(r/n)^\gamma+r^{-\gamma}]\) for some \(\gamma>0\).
These constants in the estimates are existential.

The proof uses a power-error entropy estimate uniform even for almost
saturated boundary data, then an improvement of affine approximation
down to any diverging scale. A macroscopic profile theorem by itself
would allow defects in arbitrary submacroscopic windows.

**Scope.** Section 2 computes every prescribed finite correlation.
The limits in (1) do not assert convergence at every deterministic
anchor. In particular (3) is not proved here for the single middle
entry. Section 10 isolates the remaining uniqueness question.

## 2. Exact finite formulas

Use a mask \(b_j=H(i-1,j)-H(i-1,j-1)\) before row \(i\). Scan
\(j=1,\ldots,n\) with a carry \(l=H(i,j-1)-H(i-1,j-1)\), initially
zero. Replace bit \(b=b_j\) by \(d\) and the carry by \(s\), using the
local matrix
\[
 M_{ij}[(l,b),(s,d)]
 ={\bf1}\{s-l=d-b\}\,w_{ij}(l,b,s,d),\qquad l,b,s,d\in\{0,1\}.
 \tag{4}
\]
Require carry 1 at row end and reset for the next row. Start at mask
zero and end at mask all ones. Let \(Z(w)\) be this product contracted
between those states, with unscanned bits left unchanged. The answer
is \(Z(w)/Z(1)\), with indicator weights for the specified types or
values \(d-b\), intersecting restrictions at coincident sites.
Polynomial weights give generating functions. Indeed each legal path
recovers exactly one height by its partial sums, and conversely. The
scan takes \(O(n^2 2^n)\) arithmetic operations and \(O(2^n)\) storage
for numerical weights. Forward and backward products give all one-site
marginals in the same time if intermediate vectors are saved. For
example for odd \(n\), inserting \({\bf1}_{d\ne b}\) only at
\(((n+1)/2,(n+1)/2)\) computes the exact central probability. This
transfer computation is elementary. Our asymptotic use of the same
counts is through the entropy of fillings of cut-out squares.

## 3. Inputs and slope regularity

### 3.1. External results used

All logs are natural. Gradients are heights modulo a single additive
integer, with the sigma field generated by edge differences. Their
space on the plane is a closed finite-alphabet shift (the circulation
around each cell vanishes). The specific entropy of a stationary law
is the limit of the entropy on a square divided by its area. It equals
the infimum of normalized block entropies using the two outgoing
increments at each site, by tiling a large square with fixed smaller
ones. Keeping only internal edges costs \(O(\text{side})\) bits.
Thus specific entropy is upper semicontinuous. Denote its maximum
at mean \(q\) by \(e(q)\). Compactness gives attainment, and a
randomly shifted rounded plane realizes every slope in \([0,1]^2\).
Entropy is affine under ergodic decomposition (the standard
ergodic-decomposition theorem for entropy of a finite-alphabet
stationary field). For clarity, this affinity also follows by writing
the rate as the entropy of the origin conditioned on its lexicographic
past, by the chain rule on large squares. The invariant sigma field is
contained in the completed past, since invariant events can be
approximated in probability by cylinders and shifted arbitrarily far
into the past. Conditioning additionally on that field therefore
leaves the rate unchanged, and finite-past conditional entropies
converge by bounded martingale convergence.

We use the following results, with their mathematical content specified
here. The first is a recent preprint, so the results are subject to
the validity of its stated theorems.

* [B, The limit shape of uniform alternating sign matrices](https://arxiv.org/pdf/2612.02173),
  Theorem 1.1, Definition 2.5, Theorem 2.6, Lemmas 3.2, 3.3, 5.1,
  5.2, 6.6 and 6.8,
  Theorems 5.6 and 8.2, Corollaries 6.7 and 8.3, and Proposition 9.1.
  The entropy is continuous and concave on the slope square and
  strictly concave inside. The bilinearly interpolated \(H/n\) in
  unit coordinates differs uniformly from \(c\) by more than any
  fixed positive tolerance with probability at most
  \(\exp(-b n^2)\) eventually, for some \(b>0\). The analytic and
  supporting-plane identities used from B are detailed below.
  The variational input in B is from
  [Macroscopic behavior of Lipschitz random surfaces](https://arxiv.org/abs/2004.15025).
* [S, Random Surfaces](https://arxiv.org/pdf/math/0304049),
  Theorem 9.1.1 and the minimal-gradient-phase formulation in Chapters
  6 and 8. For a scalar integer simply attractive nearest-neighbor
  model in dimension two, at every interior slope the ergodic minimal
  gradient phase is unique and extremal among gradient Gibbs laws.
  Here take the full translation lattice and potential zero on
  \([0,1]\), infinite off it for a positive-coordinate difference
  (reverse it for the reverse edge). This is convex, with bounded
  allowed interval. A constant on the allowed interval can be added
  without changing the laws. The finite-energy slope square is exactly
  \([0,1]^2\). Specific free energy is minus specific entropy up to
  the constant. Strict concavity and affinity force every ergodic
  component of an interior maximizer to have the same slope and
  maximize there. Indeed any nontrivial split by component mean would
  give a nonconstant equality segment through an interior point.
  Thus S gives the asserted unique maximizer \(\mu_q\) and its
  extremality. Gibbs means that given the exterior gradients the
  interior heights are uniform subject to the perimeter, reconstructed
  up to a constant. Extremality implies a trivial gradient tail, since
  conditioning on a nontrivial tail event would split the law into
  two Gibbs laws. No uniqueness for nonstationary laws is assumed.
* [F, On the six-vertex model's free energy](https://arxiv.org/pdf/2012.11675),
  Theorem 1, equations (2), (5), (6), in the periodic zero-field
  specialization stated in Section 9.

We also use standard analysis and probability results including
Jensen's inequality, the Poincaré inequality on disks, compactness
by equicontinuity, restriction of Lipschitz functions to circles,
the Poisson formula and interior derivative estimates for harmonic
functions, reverse martingale convergence, and the bounded-increment
Azuma inequality. The finite-size estimates and the use of ellipticity
below are derived here.

Here is a direct justification of the Gibbs step in applying S.
If a stationary entropy maximizer failed the uniform conditional
rule on some square, its mean conditional entropy given the exterior
would be strictly smaller than the expected log number of fillings.
By conditioning first on the perimeter and then on increasing finite
exterior collars, a positive gap already holds for one finite collar.
Place copies of the square on a periodic grid spaced far enough that
each collar misses every other interior. Resample all interiors
independently and uniformly given the rest, and randomize the grid
origin. This preserves stationarity and mean slope. For the latter
point the height change at a site is a bounded stationary field,
zero outside the interiors, whose increments have zero expectation.
For a fixed grid phase take a large box made of complete grid cells
containing their collars. The unchanged connected exterior within
that box together with the interior fillings encodes all gradients.
Given this exterior the original joint conditional entropy of the
interiors is at most the sum of their entropies given their respective
collars. After resampling it is the sum of the expected log counts.
Hence the entropy increases by a fixed amount per grid cell. Moving
the large box by a bounded offset costs only perimeter order, and
mixing phases cannot lower the average entropy. This contradicts
maximality. Square resampling implies the rule on arbitrary finite
subsets by further conditioning.

### 3.2. The precise analytic inputs from B

Set \(\alpha=\pi/3\), \(I=[-B,B]\), and
\[
 k(t)=\frac{\sqrt3}{2\pi(1+2\cosh t)},\quad
 \ell(t)=\frac{\sqrt3}{4\pi\cosh(t/2)(2\cosh(t/2)+\sqrt3)} .
\]
Let \(K\) be convolution with \(k\) restricted to \(I\),
\(D=(1-K)^{-1}\), \(Z=(D1)(B)\) and
\[
 P(B,v)=\int_I D[\ell(\cdot+iv)](t)\,dt,\qquad
 \sigma(B,v)=\int_I D[k(\cdot+iv)](t)\,dt .
\]
These are real analytic for \(B>0\), respectively \(|v|<\pi\)
and \(|v|<2\alpha\), and even in \(v\). Put
\[
 v=\theta-\alpha,\quad w=\theta+\alpha,\quad
 s=\sigma(B,v),\quad t=\sigma(B,w),\quad
 \Phi_z=xs+yt-P(B,\theta).
\]
In the liquid part of the open lower coordinate quarter \(x,y<1/2\),
the unique stationary pair for \(\Phi_z\), \(B>0,|\theta|<\alpha\),
is smooth in \(z\). There \(c=\Phi_z\) at the pair, and
\(\nabla c=(s,t)\). In that quarter \(c=0\) in the frozen part.
On the midlines \(c(x,1/2)=x/2,\ c(1/2,y)=y/2\), and the reflections
are \(c(1-x,y)=y-c(x,y)\), \(c(x,1-y)=x-c(x,y)\).

In this strip of parameters B gives \(s,t\le 1/2\) and
\[
 g=(J(B,w),-J(B,v))\in\partial^+ e(s,t),\quad
 dJ=\omega(-\sigma_v\,dB+\sigma_B\,dv),\quad
 \omega=\pi/Z^2,\quad J(B,0)=0,                                      \tag{5}
\]
where \(\partial^+\) denotes a concave supergradient. Also
\[
 (\sigma_B,\sigma_v)=2Z(\Re U_v,-\Im U_v),\qquad
 U_v=(D[k(\cdot+iv)])(B).                                           \tag{6}
\]
For \(|v|\le\alpha\), \(\sigma_B>0\) and \(\sigma\) ranges from 0 to
\(1/2\) as \(B\) goes from 0 to infinity. Each of \(s,t,P(B,\theta)\)
solves \({\rm div}(\omega\nabla f)=0\) in the parameter strip.
The entropy is unchanged by complementing either slope coordinate
or exchanging them, also clear by lattice reflections and transpose
(with the appropriate linear height correction).

### 3.3. Ellipticity, including the balanced slope

We prove that \(e\) is \(C^2\) with negative definite Hessian throughout
\((0,1)^2\). This needs more than strict concavity.

First record endpoint facts. With \(a=3/4\) put
\(W(x)=3\,{\rm sech}(ax)/(8\pi)\). On the whole line \(W-k*W=k\).
with transform \(\int e^{-i\xi x}f(x)\,dx\) the transforms are
\(\widehat k=\sinh u/\sinh(3u)\), \(u=\pi\xi/3\), and
\(\widehat W=1/(2\cosh(2u))\) by the hyperbolic Fourier integral in
B, Lemma 5.2. Translation and analytic continuation allow \(W(x+iv)\)
with source \(k(x+iv)\) for \(|v|<2\alpha\).
Writing \(T_v(y)=\int_{\mathbb R\setminus I} k(y-x)W(x+iv)\,dx\)
gives
\[
 U_v=W(B+iv)-(DT_v)(B),\qquad
 \sigma(B,v)=\tfrac12-\int_{\mathbb R\setminus I}
 \left(1+\int_I (D1)(y)k(y-x)\,dy\right) W(x+iv)\,dx.               \tag{7}
\]
Indeed \(\int W(x+iv)\,dx=1/2\), and \(D\) is self-adjoint on real
functions. These formulas extend real analytically through
\(v=\pm2\alpha\) at each \(B>0\). The tail stays away from the poles,
and rescaling \(I\) to a fixed interval gives analytic dependence
of the inverse by the local Neumann series. We have \(1\le D1\le3/2\)
since \(\int k=1/3\). At \(2\alpha\) the real part of the tail is
zero, with strictly negative \(v\)-derivative, by the formula for
\({\rm sech}\). Thus \(\sigma(B,2\alpha)=1/2,\ \sigma_v(B,2\alpha)>0\).
For \(0<v<2\alpha\), the imaginary part of \(k(x+iv)\) is odd and
strictly negative for \(x>0\). This sign persists under \(D\) by
the Neumann expansion, since \(k(x-y)\ge k(x+y)\) for \(x,y>0\).
Hence \(\sigma_v>0\) there, and \(s,t\) are strictly positive and
strictly below \(1/2\) in the open strip. Formula (5) extends \(J\)
to the endpoints by integrating \(J_v=\omega\sigma_B\).

Let \(A\) be the Jacobian with rows \(\nabla s,\nabla t\) in coordinates
\((B,\theta)\). For a parameter displacement \(d\), (5) gives
\[
  (Ad)\cdot (Dg\,d)=-\omega\det(A)|d|^2 .
\]
Here \(Dg\) denotes the ordinary Jacobian. Monotonicity of
supergradients gives \(\det A\ge0\). In fact the determinant is
positive. At \(\theta=0\) this follows from the signs just proved.
At any hypothetical zero at least one row is nonzero, by the
\(|v|\le\alpha\) or \(|w|\le\alpha\) bound. A nonzero linear combination
of the two functions then has vanishing gradient there, and is
nonconstant by the determinant at \(\theta=0\). Its first nonconstant
homogeneous Taylor term is harmonic by the conductivity equation
and has degree at least two. The determinant with the nonzero row
has leading term a nonzero directional derivative of this harmonic
polynomial, changing sign on a circle. This contradicts nonnegativity.
At \(\theta=\alpha\) the rows are \((\sigma_B(B,0),0)\) and
\((0,\sigma_v(B,2\alpha))\), with the corresponding reflected fact
at \(-\alpha\).

The map covers the whole lower open slope quarter. For \(s\) fixed
in \((0,1/2)\) and \(0\le\theta\le\alpha\), solve the first coordinate
for \(B\) by (6) and the range assertion. The second coordinate
increases from \(s\) to \(1/2\) by the determinant. Swap coordinates
to cover the other half. In any such local chart the continuous
selection \(g\) of supergradients equals \(\nabla e\) by squeezing
difference quotients between supergradients at their endpoints.
The same quadratic identity now gives
\[
 -D^2e=\omega\det(A)\, A^{-T} A^{-1}.                               \tag{8}
\]
Along the seam \(t=1/2,\ s<1/2\), the normal derivative vanishes
by \(J(B,0)=0\), and the limiting Hessian is diagonal. Thus reflection
gives a \(C^2\) extension, also on the other seams away from the center.

As \(B\to\infty\), (7) gives uniformly for \(|v|\le2\alpha\)
\[
 U_v=\tfrac{3}{4\pi}e^{-aB}\big(d_B e^{-iav}+o(1)\big),
 \qquad 1/2\le d_B\le1 .
\]
Indeed on the right tail the exponential approximation to \(W\)
has relative error \(O(e^{-2aB})\). The contribution subtracted from
its leading coefficient is real times the same phase, between 0 and
\(\|D\|_\infty\int k\le1/2\). The left tail is negligible at the
right endpoint. After dividing by \(e^{-aB}\), each fixed term of
the Neumann series is bounded by a constant times the integral of a
fixed convolution power of \(k\) over distances at least \(2B\).
The remaining series is uniformly geometric. Also \(Z\) has a finite
positive limit, by translating the right endpoint to zero and using
monotone convergence in the positive Neumann series on \([-2B,0]\).
Since \(a(w-v)=\pi/2\), the two rows of \(A\), divided by their common
leading length, approach an orthonormal pair uniformly. Approaching
the central slope forces \(B\to\infty\) by the range assertion and
compactness for the coordinate with argument of modulus at most
\(\alpha\). Thus (8) tends to \(\omega(\infty)\,{\rm Id}\) for
\(-D^2e\). The gradient tends to zero by integrating \(J_v\) and
using (6). Continuity of \(e\) and integration along segments to the
center give the claimed \(C^2\) regularity there as well.

### 3.4. Spatial midlines

For completeness we verify differentiability where the four spatial
charts meet. Fix a point \(z\) on a midline in the open square and
in the closure of the lower quarter. Consider the cluster set of
\((s,t)\) from that quarter. It is connected as the intersection of
nested compact connected image closures of small quarter neighborhoods.
For parameters tending to finite \(B>0\), including the angular
endpoints, every limiting pair of parameters is critical for \(\Phi_z\).
There are only countably many such points. Indeed the analytic
extension from (7) satisfies the same elliptic equation locally, and
a nonconstant analytic solution has isolated critical points by the
leading harmonic term argument (in two dimensions the leading
gradient is nonzero on the unit circle). Nonconstancy follows, for
example, from B (5.3), whose numerator
\(1-(2-x-y)\cos(\theta/2)/\sqrt3-(x-y)\sin(\theta/2)\)
cannot vanish identically. For \(B\to\infty\) the only limiting slope
is the balanced one by (7).

We rule out \(B\to0\). In the open angular interval this would give
\(c(z)=0\), contrary to the midline values. At \(\theta\to\alpha\)
we have \(s,P\to0\), so \(c(z)=y\lim t\) along any converging slope
subsequence. Since \(t\le1/2\) and \(c(z)\ge y/2>0\), necessarily
\(t\to1/2\). Write \(d=\alpha-\theta>0\). The simple pole expansion
\[
 k(x+i(2\alpha-d))=\frac{1}{2\pi(d+ix)}+O(1)
\]
and \(D1=1+O(B)\) give \(t=\pi^{-1}\arctan(B/d)+O(B)\)
by integrating the real part. Thus \(d=o(B)\). By the odd-sign
argument for (6), \(-\Im U_w\ge-\Im k(B+iw)\), which now diverges
like \(1/(2\pi B)\). This contradicts
\(x s_\theta+y t_\theta=P_\theta\), whose other derivatives remain
bounded. Interchanging coordinates covers the other endpoint.

The connected countable cluster set is therefore a singleton with
coordinates strictly interior. Integrating along segments up to the
line shows that these one-sided gradient limits give the derivatives
along the line, in particular the tangential derivative is \(1/2\).
At the center both components are \(1/2\) by the two traces.
Reflection therefore matches the gradients across each seam. This
proves that \(c\) is differentiable with interior slope throughout the
stated region.

## 4. A uniform finite-box entropy estimate

Here and below constants in \(O(\cdot)\) may change between estimates.
A real admissible function has coordinate derivatives in \([0,1]\)
almost everywhere and is Lipschitz. Equivalently,
\[
 f(y)-f(x)\le d(x,y)=\sum_i(y_i-x_i)_+ .
\]
This follows by integration on coordinate segments (with extension
by continuity from almost every line). Data on a subset satisfying
these inequalities extend by \(\inf_x(f(x)+d(x,y))\), integral on
lattice sites for integer lattice data. Minima, maxima, bilinear
interpolation of admissible lattice values, and common-offset
flooring on the lattice preserve admissibility.

### 4.1. Concavity of the interpolated count

Let \(F_m(b)\) be log number of fillings of \([0,m]^2\) with given
admissible integer perimeter \(b\), and for real perimeter values on
the lattice define
\[
 \bar F_m(b)=\int_0^1 F_m(\lfloor b+u\rfloor)\,du .
\]
This is concave. First \(F_m(b)+F_m(c)\le F_m(b\wedge c)+F_m(b\vee c)\).
For a pair of fillings, swap the two heights on each connected
component of strict inequality of the first over the second meeting
the perimeter. Differences change by at most one per edge, so the
swap preserves admissibility. The inverse identifies the swapped
components from the set of unequal sites and the original perimeter
labels. This gives the inequality by injection. Constant integer
shifts leave counts unchanged.

Here are details of Jensen's inequality. For a finite equally weighted
list of integral perimeters, replace any pair \(b,c\) by
\(b\wedge(c+1),(b-1)\vee c\) if some coordinate has \(b_i-c_i\ge2\).
The sum is preserved and total \(F_m\) cannot decrease. The sum of
squares strictly decreases, since coordinates with difference at
least two move one unit together and all others stay put. Repeating
in either order leaves range at most one at every site. Now sort
the list by a fixed compare-exchange sorting network acting by
coordinatewise min and max. This again cannot decrease total \(F_m\).
The resulting chain realizes exactly common-offset rounding of the
mean. Rational weights follow by repetitions and real weights by
continuity of \(\bar F_m\) (bounded counts locally and almost-everywhere
continuity of the rounded integrand). Applying this to mixtures of
rounded real perimeters proves concavity.

### 4.2. Local estimates

For an affine plane \(l\) of slope \(p\), uniformly in the slope,
\[
 m^2 e(p)-C m\le\bar F_m(l)\le m^2 e(p).                            \tag{9}
\]
For the lower bound restrict a stationary maximizer to the block.
The \(m^2\) outgoing increment pairs at the lower \(m\times m\)
sites have joint entropy at least \(m^2 e(p)\). The pinned perimeter
costs at most \(4m\log 2\), and the remaining conditional entropy
is bounded by the mean log count, at most \(\bar F_m(l)\) by
concavity. For the upper bound choose a common uniform floor offset
for a plane on the whole lattice, and a uniform grid origin modulo
\(m\). Keep the rounded values on grid lines and fill each square
independently and uniformly. The gradient law is stationary since
translations shift the offset modulo one. Its mean slope is \(p\)
by telescoping (height deviations from the plane are bounded by
\(O(m)\)). Conditional entropy on complete squares gives the upper
bound on \(\bar F_m\) via the definition of \(e\).

Write \(H_2(t)=-t\log t-(1-t)\log(1-t)\) with the endpoint conventions.
We have \(0\le e(p)\le\min_i H_2(p_i)\) by encoding one family of
increments and a transverse side. Thus \(e(p)\le C\sqrt{\operatorname{dist}
(p,\partial[0,1]^2)}\). Concavity gives the modulus
\(|e(p)-e(p')|\le C|p-p'|^{1/4}\). Indeed at separation \(h\) use
the boundary bound within \(2\sqrt h\) of a side, and elsewhere
bound the secant by \(C/\sqrt h\) using the available segment
extensions.

For any fixed \(K_0\), if integer data \(b\) differ from \(l\) by
at most \(K_0\) on the perimeter, then
\[
 |m^{-2}F_m(b)-e(p)|\le C(K_0)m^{-1/4}.                            \tag{10}
\]
If the slope has margin at least \(m^{-1/2}\) from every side, use
a collar of width \(\lceil(K_0+2)\sqrt m\rceil\). Between the two
perimeters all directed inequalities hold by the plane's margin
times distance. Any filling of the original square embeds in one
with any rounded plane boundary on the enlarged square. Conversely
any filling with rounded plane data on the shrunken square extends
to the original perimeter. Only the two perimeters need checking,
since paths between the inside and outside cross the inner perimeter.
Average the two bounds using (9). For small margin encode all
increments parallel to the nearly saturated direction. Their average
is within \(2K_0/m\) of that coordinate by telescoping, and the
perpendicular side is fixed. Binary entropy and the boundary bound
give (10). Increasing constants handles small \(m\). The same bound
holds for \(\bar F_m\) with real data by rounding.

### 4.3. Smoothing and the entropy budget

On a square \(S=[0,N]^2\) write \(\mathcal E(f)=\int_S e(\nabla f)\).
Use the same notation after rescaling, with the domain indicated if
necessary. If \(b\) is an admissible integer perimeter, interpolate
it linearly on edges. The following estimates are uniform in \(b\).

1. For any admissible \(v\) with boundary \(b\),
   \(F_N(b)\ge\mathcal E(v)-C N^{2-1/16}\).
2. For any probability law on fillings with that boundary, let \(f\)
   be the bilinear interpolation of its mean height. Extend \(f\)
   admissibly to the plane and convolve with a smooth nonnegative
   unit-mass kernel supported in a ball of radius \(h=N^{1/2}\)
   obtained by dilation of a fixed kernel. Call the result \(w\).
   The entropy of the law is at most
   \(\mathcal E(w)+C N^{2-1/16}\).

To prove the second estimate, set \(m=\lfloor N^{1/4}\rfloor\).
Partition into complete grid squares of side \(m\) and a border.
Encoding the grid and border costs \(O(N^2/m+Nm)\) bits by their
edges (one can include the fixed perimeter to ensure connectivity).
Conditionally, entropy is at most the sum of log counts on the
complete squares. Apply Jensen to each count and average over all
grid origins. This bounds entropy, apart from the stated cost, by
\[
 m^{-2}\sum_{z\in\{0,\ldots,N-m\}^2}
                 \bar F_m(f(z+\cdot)|_{\partial[0,m]^2}).
\]
For origins at distance \(>2h+2m\) from the boundary replace \(f\)
by \(w\) in this sum. More precisely, the sum for \(w\) over those
origins is at least the sum for \(f\) over origins at distance
\(>4h+4m\). Indeed convolution at lattice sites is a common convex
combination of integer translates by bilinear interpolation. Jensen
and nonnegativity give the assertion after reindexing. The omitted
strip costs \(O(N(h+m))\) since counts have log \(O(m^2)\).
We have \(\|D^2 w\|_\infty\le C/h\) by differentiating the kernel
once against the bounded gradient. On each block the tangent plane
error is \(O(m^2/h)=O(1)\). By (10) each normalized term is at most
\(e(\nabla w(z))+O(m^{-1/4})\). Replacing the sum by the integral
costs \(O(N^2 h^{-1/4}+N(h+m))\) by the modulus. This proves 2.

For 1 smooth an admissible extension of \(v\) in exactly the same
way to obtain \(u\). Jensen gives
\(\mathcal E(u)\ge\mathcal E(v)-O(Nh)\), and \(|u-v|\le C h\).
The following clipping argument handles perimeter constraints.
The upper and lower envelopes of the boundary at \((x,y)\) are
\[
 U=\min\{b(0,y)+x,b(N,y),b(x,0)+y,b(x,N)\},
\quad
 L=\max\{b(0,y),b(N,y)+x-N,b(x,0),b(x,N)+y-N\}.
\]
They result from the directed extension inequalities by minimizing
or maximizing separately on each side. Clip \(u\) into \([L,U]\).
The result is admissible and equals \(b\) on the boundary.

Here is the cost of dropping every tile that touches a clipping
point. For any one upper candidate \(T\), \(T-u\ge-Ch\) and along
each normal section this gap is monotone, with absolute derivative
one of \(u_i,1-u_i\), where \(u_i=\partial_i u\). On the part where
the gap is at most \(C'm\), the integral of that absolute derivative
is bounded by \(Ch+C'm\) on each section. Thus the integral of
\(e(\nabla u)\) over this set is \(O(N^2\sqrt{(h+m)/N})\) by
the binary bound and Cauchy-Schwarz. The same holds for the four
lower candidates. A tile touching a clipping point belongs to one
such set in its entirety, by Lipschitz continuity with \(C'\)
large enough.

Prescribe the floor of the clipped function on all grid lines and
on the border. Fill the complete tiles independently. Dropped tiles
have at least one filling. On the other tiles (10) and the variation
\(O(m/h)\) of the gradient give a log count at least the integral
of \(e(\nabla u)\) on the tile minus \(O(m^2 m^{-1/4})\).
Together these estimates give 1. We will also use that for **any**
admissible function with boundary within \(Ch\) of \(b\), clipping
to \([L,U]\) reduces its entropy integral by at most
\(O(N^2\sqrt{h/N})\). The same section proof applies directly on
the changed sets, with no tile enlargement. Gradients agree almost
everywhere on the unchanged set by locality of weak derivatives.

### 4.4. A sample is close to an approximate maximizer

Group the fillings by their values on a net with mesh
\(\lfloor\sqrt N\rfloor\) including the perimeter corners. There
are at most \(\exp(CN\log(N+1))\) classes, since the pinned range
has length \(O(N)\). Discard classes of probability less than
\(\exp(-C' N\log(N+1)-\lambda N^2)\) for \(C'\) large.
Under the uniform law this costs at most \(\exp(-\lambda N^2)\).
On each remaining class apply 2 to the uniform conditional law.
Its entropy is at least \(F_N(b)-C'N\log(N+1)-\lambda N^2\).
Its smoothed mean \(w\) differs uniformly from every member by
\(O(\sqrt N)\) by the net and Lipschitz bound. For any competitor
with boundary \(w\), clip it to boundary \(b\) and apply 1 and
the last observation of Section 4.3. Scaling space and height by
\(N\) gives, with the same exceptional probability,
\[
 \|H_{\rm scaled}-w_{\rm scaled}\|_\infty\le C N^{-1/2},\qquad
 \mathcal E(w_{\rm scaled})\ge
 \sup_{v|_{\partial}=w_{\rm scaled}|_{\partial}}\mathcal E(v)
                   -C N^{-1/16}-\lambda .                          \tag{11}
\]
Here competitors are admissible. We can equivalently use \(Q_1(0)\)
and scale by the radius \(R=N/2\), changing absolute constants.
The estimates apply inside any deterministic square of an ASM,
conditionally on its exterior, because the conditional law is uniform.

## 5. Improvement of affine approximation

Fix a compact set of slopes in the interior, with a slightly larger
compact neighborhood there. Throughout, slopes used for affine
approximations stay in this neighborhood. For such \(p\) define
\[
 B_p(d)=e(p)+\nabla e(p)\cdot d-e(p+d).
\]
Uniformly for \(p+d\) in the closed slope square,
\(c_1|d|^2\le B_p(d)\le c_2|d|^2\). This follows locally from (8),
then by compactness and concavity along rays. With fixed boundary
the integral of the linear part is fixed. An entropy maximizer up
to error \(\tau\) thus minimizes \(\int B_p(\nabla w-p)\) up to
the same error.

We give the compactness argument in detail. Suppose on \(Q_1(0)\)
\[
 \|w-l\|_\infty\le 2\delta,\quad \nabla l=p,\quad
 \tau\le\delta^6,\qquad \delta\downarrow0 .
\]
For \(u=(w-l)/\delta\) we claim local uniform subsequential convergence
to a solution of the constant-coefficient equation
\({\rm tr}(M D^2u_*)=0,\ M=-D^2e(p_*)\), along \(p\to p_*\).

First clip \(w\) between \(l\pm 4\delta\psi\) with a Lipschitz cutoff
\(0\le\psi\le1\), zero on \(Q_{3/4}\) and one near the boundary.
Both obstacles are admissible for small \(\delta\) by the slope
margin. On the changed set the competitor costs \(O(\delta^2)\)
per unit area, and in the inner square it is affine. Cancelling
unchanged areas gives \(\int_{Q_{3/4}}|\nabla u|^2\le C\).

Next, on any closed disk inside \(Q_{3/4}\), truncate \(u\) above
its boundary maximum, leaving the exterior unchanged. In height
variables this takes a minimum with a parallel plane and is admissible.
The discarded positive part has gradient squared integral at most
\(C\tau/\delta^2\). Its squared \(L^2\) norm is bounded by the same
quantity times a fixed constant by Poincaré, after extension by zero.
A peak of height \(b>0\) forces a disk of radius \(c b\delta\)
above \(b/2\) by the \(C/\delta\) Lipschitz bound. Thus the excess
over the boundary maximum is at most \(C(\tau/\delta^4)^{1/4}\),
and likewise for a minimum. Between radii \(d\) and \(\sqrt d\)
around a point of \(Q_{1/2}\), for small \(d\), some circle has
oscillation at most \(C/\sqrt{|\log d|}\). Indeed squared oscillation
is bounded by \(2\pi r\int_{\partial B_r}|\nabla u|^2\), so integrate
against \(dr/r\). The preceding maximum bound gives equicontinuity
in the limit, hence subsequential uniform convergence on \(Q_{1/2}\).

To identify the equation, suppose a smooth test function \(\phi\)
touches \(u_*\) from above at a point inside \(Q_{1/2}\), with
\({\rm tr}(M D^2\phi)<0\) there. Add a tiny positive quadratic to
make contact strict and choose a small disk with strict negativity
throughout. Lower the test by a small constant so that \(u\) lies
below it on the circle but exceeds it by a fixed amount in a smaller
disk along the subsequence. Replace \(w\) inside by its minimum with
\(l+\delta\phi\), using the shifted test. The latter plane perturbation
is admissible. Convexity at \(\delta\nabla\phi\) bounds the energy
saved from below by
\[
 \int DB_p(\delta\nabla\phi)\cdot\delta\nabla(u-\phi)_+
 =-\delta^2\int {\rm tr}\big((-D^2e(p+\delta\nabla\phi))D^2\phi\big)
                                      (u-\phi)_+ .
\]
This is at least a positive constant times \(\delta^2\), impossible.
Lower tests obey the reverse inequality by truncating from below.
These test inequalities imply harmonicity after a linear change
of variables. On any transformed disk compare with the harmonic
extension of the trace plus or minus a small multiple of radius
squared minus squared distance to the center. An interior violation
would give a forbidden test after a constant shift. Let the multiple
tend to zero.

Interior harmonic estimates now give uniform bounds on the first
two derivatives of \(u_*\) near 0 since \(|u_*|\le2\) and the
ellipticity constants are uniform. Choose \(\rho\in(0,1/8)\) small
enough that the Taylor error on \(Q_\rho\) is at most \(\rho/16\).
By contradiction using the just proved compactness, for some
\(\delta_*>0\) whenever \(0<\delta\le\delta_*\), \(w\) as above
admits a plane of slope within \(C\delta\) of \(p\) with error at
most \(\rho\delta/8\) on \(Q_\rho\).

In particular, writing
\[
 E_R(H,p)=R^{-1}\inf_b\sup_{x\in Q_R(a)}
        |H(x)-b-p\cdot(x-a)|,
\]
(11) has the following consequence. Except on an event of conditional
probability at most \(e^{-\lambda R^2}\), simultaneously for admissible
choices of \(p,\delta\) with
\[
 E_R(H,p)\le\delta\le\delta_* ,\qquad
 \delta\ge K(R^{-1/96}+\lambda^{1/6}),                              \tag{12}
\]
there is \(p'\) with \(|p'-p|\le C\delta\) and
\(E_{\lfloor\rho R\rfloor}(H,p')\le\delta/2\). Indeed the smoothed
error is bounded by \(2\delta\), its deficit by \(\delta^6\), and
the \(O(R^{-1/2})\) distance back to \(H\) is at most
\(\rho\delta/8\) for large \(K,R\). Rounding the radius then costs
at most a factor two. The same good event works for all planes
because (11) concerns the entire sample.

## 6. Iteration and limits at deterministic sites

Fix \(z,q,a_n\) as in Theorem 1. For any sufficiently small fixed
\(\delta_0>0\) we can start with \(R_0=\lfloor c_0 n\rfloor\)
and \(E_{R_0}(H,q)\le\delta_0\) except with probability
\(\exp(-b_0 n^2)\), by differentiability at \(z\) and B. Here \(c_0\)
is chosen small depending on \(\delta_0,z\) and \(a_n/n-z=o(1)\).
For a target \(r\le R_0\), use \(R_{i+1}=\lfloor\rho R_i\rfloor\)
until the last \(R_j\ge r\), then restrict to radius \(r\), losing
at most \(2/\rho\) in normalized error. At each step use (12) with
the larger of the previous output error and the lower threshold.
Consequently the sum of input errors, including an upper bound
for the final output, is at most
\[
 C\left(\delta_0+r^{-1/96}+\sum_{i<j}\lambda_i^{1/6}\right).         \tag{13}
\]
This follows by summing the geometric recursion. The same bound,
with a new constant, controls total slope drift and \(E_r(H,q)\).
By taking this expression small, induction keeps all slopes in the
chosen compact neighborhood and all errors under \(\delta_*\).
In the case of no step use the initial error directly.

For fixed tolerance \(\eta>0\), first take \(\delta_0\) small, then
\(\lambda_i=\lambda_* r/R_i\) with \(\lambda_*>0\) sufficiently small.
The sum of sixth roots is \(O(\lambda_*^{1/6})\) and the failure
probabilities sum to at most \(C\exp(-b r^2)\) by geometric growth
backwards. Therefore
\[
 \Pr(E_r(H,q)>\eta)\le C_\eta\exp(-b_\eta r^2)                       \tag{14}
\]
for every diverging \(r=o(n)\), eventually. We only union bound
over deterministic boxes, never condition on success at larger scales.

For (2), use \(\lambda_i=R_i^{-1/16}\). The sum in (13) is now
\(O(r^{-1/96})\) in addition to the initial term, and the sum of
failure probabilities is at most \(C\exp(-b r^{2-1/16})\) with
constants independent of \(\delta_0\). Hold \(r=R\) sufficiently
large fixed, let \(n\to\infty\), then \(\delta_0\to0\). The initial
failure probability vanishes for each fixed \(\delta_0\).
On a finite patch all gradient events are clopen. Subtracting the
height at the origin costs at most a factor two, proving (2) with
\(\beta=1/96\). The Gibbs property passes to every subsequential
limit by testing the conditional filling rule against exterior
cylinders. The finite kernel depends only on perimeter differences.

To see strict positivity at prescribed sites, choose a large fixed
square where the boundary has small normalized error from the plane
with probability at least \(1/2\) eventually, by the same argument.
Pin a whole-plane realization of the requested patch on a fixed
inner square and shift it by an integer to match the plane intercept
within one at its center. All cross inequalities to the perimeter
hold when \(R\) is large and the boundary error is less than a
quarter of the slope margin times \(R\). This follows from the
margin times the distance, as in (10). There is at least one filling
with the patch and at most \(2^{(2R+1)^2}\) fillings, by encoding a
spanning tree. This proves Theorem 2.


## 7. A quantitative version at the center

Let \(a=(\lfloor n/2\rfloor,\lfloor n/2\rfloor)\), \(p_0=(1/2,1/2)\).
For some \(C,b,\nu>0\) we claim, for large \(r\le c_0 n\),
\[
 \Pr\left(E_r(H,p_0)>C((r/n)^\nu+r^{-\nu})\right)
                   \le C\exp(-b r^{1/3}).                         \tag{15}
\]
We detail the symmetry argument since symmetry in law alone would
not control the slope selected by an individual sample.

We first have
\[
 \Pr(\|H-\mathbb E H\|_\infty> n^{2/3})\le C\exp(-b n^{1/3}).
\]
To prove this expose heights along a shortest path from the boundary
to a given vertex. The next height has at most two values differing
by one. The two conditional expectations at the target are ordered
and differ by at most one. Indeed for ordered fixed heights on the
same exposed set, the expected height at each vertex increases
weakly with the data. Draw an independent pair, the first sample
with smaller data and the second with larger data. To compare
expectations at a vertex, swap only the component of unequal sites containing that
vertex on the event of a strict excess there. This is an injection
into pairs with strict deficit of the same size, since the component
of unequal sites is preserved and misses the fixed set. This proves
the desired expectation ordering. Comparing also with the smaller
data shifted up by one gives the upper bound. Azuma on the path
and a union bound prove the display.

The half-turn sends \(H(i,j)\) in law to
\(i+j-n+H(n-i,n-j)\). Hence the expected height minus \(p_0\cdot x\)
is even about the true center. On the concentration event the
sample residual at opposite points of \(Q_R(a)\) differs by at
most \(2n^{2/3}+O(1)\), allowing for rounding. If approximated by
a tilted plane with normalized error \(d\) on this square, averaging
opposite values gives an approximation with slope \(p_0\) and error
at most \(d+C n^{2/3}/R\).

Start (12) as in Section 6 with small fixed initial tolerance and
\(\lambda_i=R_i^{-1/16}\). While \(R_i\ge n^{3/4}\), reset the slope
to \(p_0\) on the output square whenever its radius is still at least
\(n^{3/4}\). The recursion for the errors with slope \(p_0\) is then
\[
 d_{i+1}\le d_i/2+C R_i^{-1/96}+C n^{2/3}/R_{i+1}.
\]
Thus \(d_i\le C((R_i/n)^\kappa+R_i^{-1/96}+n^{2/3}/R_i)\)
where \(\kappa=\log 2/\log(2/\rho)\), using
\(R_{i+1}\ge(\rho/2)R_i\). The last term is at most \(R_i^{-1/9}\)
on these scales. At the last such radius, comparable to \(n^{3/4}\)
if continuing further, the error is \(O(n^{-\kappa'})\) for some
\(\kappa'>0\). From that radius down, (13) bounds the error relative
to \(p_0\) by \(C(n^{-\kappa'}+r^{-1/96})\). All input errors can
be kept within (12) by the choice of initial tolerance and large
minimum radius. Restricting from the last radius to \(r\) as before
and summing the failure probabilities proves (15), reducing \(\nu\)
if necessary.

## 8. From affine boxes to local probabilities

For a square of side \(m\) whose perimeter is within \(\eta m\) of
a plane of fixed interior slope \(q\), the collar proof of (10)
gives
\[
 |F_m(b)/m^2-e(q)|\le C_q(\eta+1/m)                                \tag{16}
\]
for small \(\eta\). Use collar width
\(\lceil(\eta m+2)/{\rm dist}(q,\partial[0,1]^2)\rceil\).
Consider any sequence of such squares with \(m\to\infty\) and
\(\eta\to0\). Even restricting to a subset of fillings of probability
\(\exp(-o(m^2))\), the uniform law there has entropy at least
\(m^2(e(q)-o(1))\).

Translate that law to a uniformly sampled cell of the square.
For this purpose extend each sample admissibly to the plane.
Every subsequential limit of the resulting gradient laws is
stationary by the perimeter-to-area ratio. Its mean is \(q\) by
telescoping. For any fixed \(k\), encode a filling by the outgoing
increment pairs at the lower \(m\times m\) sites and \(O(m)\)
perimeter bits. Tiling these sites by \(k\times k\) blocks, averaging
over offsets, and using concavity of Shannon entropy shows
\[
 \frac{\text{entropy of the filling}}{m^2}\le
 \frac{\text{entropy of a randomly translated }k\times k
        \text{ block of pairs}}{k^2}+O(k/m).
\]
The random origin here can be the lower corners of the cells,
with a fixed translation relative to cell indices. To see the
inequality, each complete block origin occurs once over \(k^2\)
offsets, the border costs \(O(km)\) bits, and including missing
block entropies only increases the sum before Jensen. Passing to
the limit and then taking the infimum over \(k\) proves that the
limit has entropy at least \(e(q)\), hence is \(\mu_q\).

In particular for any finite patch and tolerance, there exist
\(\eta,b>0\) such that the empirical law in every sufficiently
large such box with error at most \(\eta m\) deviates by more than
the tolerance with probability at most \(\exp(-b m^2)\).
Otherwise take both \(\eta,b\) tending to zero and \(m\to\infty\).
By choosing one of finitely many patch events and a direction of
deviation we could condition on a set of cost \(o(m^2)\) in negative
log probability on which its empirical frequency is bounded strictly
to one side of the proposed limit. This contradicts the random
translate conclusion. Patches touching the outside affect only
\(O(1/m)\) of the frequencies. Apply this result conditionally on
the perimeter, using (14) for its closeness, to obtain the first
part of (1).

For the stronger assertion let \(K_L\) be the conditional distribution
of \(D\) under uniform filling inside \(Q_L\) given the perimeter,
for \(L\) containing the patch in its interior. This is a cylinder
function of the gradients. Under \(\mu_q\), the reverse martingale
theorem and tail triviality imply
\[
 \mathbb E_{\mu_q}\|K_L-\mu_q|_D\|_{\rm TV}\to0 .
\]
For fixed \(L\), the average of the analogous expectations in
the ASM window converges to the left side by the first part of
(1). Conditioning only on gradients exterior to a larger radius
can only decrease the expected distance, by Jensen and the tower
property. This proves (1) with any diverging conditioning radii and
then without conditioning. In particular, by Markov's inequality,
one can discard a deterministic vanishing fraction of anchors in
each window so that the remaining expected conditional distances
tend uniformly to zero. For any fixed number of these good anchors
(possibly in different such windows) whose patches lie outside one
another's conditioning squares, their joint law tends in TV to
the product of their respective limiting marginals. Successively
condition one patch on the others, using the triangle inequality
and the bound by its expected exterior distance. Radii may be taken
to diverge slower than any given diverging separation lower bound.
Nearby prescribed offsets are instead included together in \(D\).

**Finite evaluation of the limiting patch law.** One formula is to
average the finite uniform filling probabilities over all translates
in the square with perimeter \(\lfloor q\cdot x\rfloor\), and take
the side to infinity. This converges by (16) and the preceding entropy
proof. Counts use (4) with initial, final and side increments from
the perimeter. There is also a converging enclosure procedure for
computable interior \(q\), although it can be expensive. We include
details so the characterization by a maximizing law is unambiguous
as a way of computing correlations.

For side \(m\), consider probability vectors on locally admissible
\(m\times m\) arrays of outgoing pairs. For a finite formulation
use real probability variables, all equalities of marginals under
translations within the block, and mean constraints within \(1/m\)
of rational approximations to \(q\) accurate to \(1/(2m)\). Impose
entropy at least \(k^2 L_m\) on each \(k\times k\) marginal, \(k\le m\),
where \(L_m\to e(q)\) are certified lower bounds. Such bounds follow
from (9) with slope \(p_m\) a rational interior approximation to \(q\)
within \(1/m\) in each coordinate. Subtract an upper bound for
\(|e(p_m)-e(q)|\), for example \(2\log(2)/(m d)\) when both points
have margin at least a certified \(d>0\), by extending the line
segment by \(d/2\) in sup norm and using \(0\le e\le\log 2\).
Round the log counts downward within \(1/m\) after normalization
using the convergent series for \(\log x=2\,{\rm arctanh}((x-1)/(x+1))\)
and a geometric tail bound. For small \(m\) one may simply use zero.

For fully rational outer polytopes replace each entropy by the sum
of piecewise linear upper bounds to \(-x\log x\). Take the minimum
of finitely many tangents at positive rationals with their log
coefficients rounded upwards in \(-\log x\), to uniform error
at most \(1/(m4^{m^2})\) per term. This is effective since the
tangent defect at \(x\) from the tangent at \(y>0\) is
\(x\log(x/y)-x+y\le(x-y)^2/y\), also valid at zero. Use a uniform
mesh on \((0,1]\) including the first positive mesh point and
round with half the error budget. A lower bound on a sum of minima
is a finite list of linear inequalities. Optimize the target event
in both directions. The true marginal is feasible. Any limiting
subsequence of optimizers has, by diagonal extraction on centered
subblocks, a stationary whole-plane gradient law of mean \(q\)
with entropy rate at least \(e(q)\). Local admissibility suffices
because every fixed cell eventually lies inside the arrays.
Uniqueness forces both endpoints to converge to the same probability.
No rate of convergence of these polytopes is required.

## 9. Closed central value and rate

For \(a=b=1,\ c_{\rm weight}=e^u=2\cos(\zeta/2)\), near \(u=0\),
F gives the per-site log partition function on tori as
\[
 f(u)=\int_0^\infty
       \frac{\tanh(\zeta t)\sinh((\pi-\zeta)t)}
       {t\sinh(\pi t)}\,dt .                                        \tag{17}
\]
Here F's angular parameter is \(\pi/2\). The two \(c\)-vertices are
the mixed differences \(\pm1\), so the variable dual to \(u\) is
the nonzero count. Equivalently the arrows from the two gradient
bits on opposite sides both reverse precisely for these vertices.
The formula is twice differentiable with bounded second derivative
near zero by the Taylor expansions at zero and exponential decay
times a polynomial at infinity, uniformly for \(\zeta\) in a small
compact interval about \(2\pi/3\).

We justify the use of periodic pressure for a window with its own
boundary. First \(f(0)=e(p_0)\). Indeed, fill an even square with
perimeter \(\lfloor p_0\cdot x\rfloor\). Repeating independent copies
gives legal torus configurations on multiples of its side because
opposite perimeter increments agree. Hence (9)–(10) give
\(f(0)\ge e(p_0)\), taking both torus sides large through multiples.
For the reverse bound take uniform tori tending in both dimensions
to infinity with entropy density tending to \(f(0)\) (a diagonal
sequence suffices for the iterated limit). Each is a stationary
gradient law on periodic increments lifted to the plane, allowing
height winding. Local height integration is possible by the ice rule.
The block entropy upper bound of Section 8 on the tori gives a
subsequential limiting law of rate at least \(f(0)\). Its slope has
entropy at most \(e(p_0)\) by concavity and both reflections.

If \(b\) on a square of side \(m\) is within \(\eta m\) of a balanced
plane, embed it by a collar as in (16) into an even square of side
\(M=m+O(\eta m+1)\) with rounded balanced perimeter. Use equal
collars on all sides for even \(m\), the case here. Fill the collar
in one fixed way for this boundary, independent of the interior.
This is possible by directed extension. Repeating on tori, with
the collar weight bounded below by \(\exp(-|u|(M^2-m^2))\) per
copy, gives for the count \(T\) of nonzero cells inside
\[
 m^{-2}\log\mathbb E_b e^{uT}
 \le f(u)-f(0)+C(\eta+m^{-1})                                    \tag{18}
\]
by (16), uniformly near zero. The repetition inequality holds for
each pair of multiples and hence for F's iterated limit.
For \(p=f'(0)\), exponential Markov with \(u\) of either sign
proportional to a deviation \(d\in(0,1]\) gives
\[
 \Pr_b(|T/m^2-p|>d)
 \le 2\exp\{m^2(C(\eta+1/m)-c d^2)\}.
\]
Here \(0\le p\le1\) also follows by the Lipschitz and monotone
pressure bounds. Equation (14) and (1) identify \(p\) with
\(\mu_{p_0}(A\ne0)\). For centered boxes take \(\eta\) from (15)
and integrate the tail above a sufficiently large constant times
\(\sqrt{\eta+1/m}\), bounding smaller deviations trivially. This
gives the asserted power error for the expected density. If \(r/n\)
is too large for the collar argument the estimate follows by
enlarging its constant.

Finally \(d\zeta/du=-2/\sqrt3\) at zero. Substituting \(x=\pi t/3\)
and then \(y=\tanh x\) into the differentiated integral gives
\[
\begin{aligned}
 p&=\frac{6}{\pi\sqrt3}\int_0^\infty
 \frac{\tanh(2x)\cosh x-{\rm sech}^2(2x)\sinh x}{\sinh(3x)}\,dx\\
 &=\frac{6}{\pi\sqrt3}\int_0^1
 \frac{1+4y^2-y^4}{(1+y^2)^2(3+y^2)}\,dy\\
 &=\frac{6}{\pi\sqrt3}\int_0^1
 \left(\frac4{1+y^2}-\frac2{(1+y^2)^2}-\frac5{3+y^2}\right)\,dy\\
 &=\frac{6}{\pi\sqrt3}\left(\frac{3\pi}{4}-\frac12
                                      -\frac{5\pi}{6\sqrt3}\right).
\end{aligned}
\]
This simplifies to (3). Stationarity gives mean mixed difference
zero, so the two signs have equal probabilities. Lattice reflections
preserve \(\mu_{p_0}\) by uniqueness, independently complementing
the two bits of a zero type, so the four zero probabilities are
equal. This proves Theorem 3.

## 10. Open step and verification boundary

A sufficient further theorem would be uniqueness among **all**
gradient Gibbs laws satisfying (2) for the given slope. Indeed every
pointed subsequential limit would then coincide with the stationary
law, which can also be obtained by averaging over good sites.
Equivalently for this implication one could just prove stationarity
of every pointed limit. In the stationary case (2) gives the
component slopes, and conditioning on flat perimeters as in (16)
gives maximal entropy. This issue is related to S, Section 10.1.4,
Conjecture 10.1.1. Neither the spatial average in (1) nor the
positive liminf in Theorem 2 excludes sparse exceptional anchors.

The companion verifier tests the transfer rule against independent
finite enumeration, the boundary-count inequalities on small blocks,
and the exact central constant calculation. The totals use
\(\prod_{k=0}^{n-1}(3k+1)!/(n+k)!\) from the
[ASM enumeration theorem, Theorem 1](https://arxiv.org/pdf/math/9712207)
as a separate benchmark. The balanced tests use F's value
\(f(0)=\tfrac32\log(4/3)\). For the integral in (3) the verifier
expands the denominator reciprocal in powers of \(z=1-y^2\).
The moments \(I_j=\int_0^1(1-y^2)^j\,dy\) satisfy
\(I_0=1,\ I_j=2j I_{j-1}/(2j+1)\) by integration by parts.
The geometric remainder and the alternating arctangent remainder
are both bounded in rational arithmetic, with
\(\pi=16\arctan(1/5)-4\arctan(1/239)\) by the tangent addition law.
The verifier has no role as a
proof of the external theorems, the analytic estimates, or convergence
as the side tends to infinity.

