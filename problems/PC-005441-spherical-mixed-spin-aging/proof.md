# A one-sided variational principle for the zero-temperature response

## Result and scope

Write $G=f'$, $A=f''$, $r=\sqrt{A(1)}$, $\alpha=A^{-1/2}$. We use
$`f(q)=\sum_k b_k q^k`$, in particular $b_p=\lambda/2$,
$b_s=(1-\lambda)/2$. The results below apply to finite mixtures with
$`k\ge2,\ b_k>0`$ on the included orders, and at least one order above two.
The initial condition is uniform and independent. Time limits always follow
the large dimension limit.

Here is the static prescription. Find a positive continuous, nonincreasing,
concave function $h$ on $[0,1]$ with

```math
 h(1)=1/r,\qquad
 D(q)=G(q)-\int_0^q h(v)^{-2}\,dv\le0,\qquad D(1)=0,\qquad
 \int_{(0,1)}(-D)\,d(-h')=0.                                      \tag{1}
```

Here $d(-h')$ is the positive curvature measure, allowing corners.
Predict $\chi(q)=h(q)$ on the aging curve and

```math
 e_\infty=-\int_0^1 A(q)h(q)\,dq.                                  \tag{2}
```

In particular $h(1)$ is the left limit. The actual equal-time response is
zero. This is a variational inequality with an explicit scalar maximization
algorithm below. It uses the first variation density $A-h^{-2}$ of twice
the functional in the question. Its **primitive** must have one sign and
vanish on curvature. There is no fit or modification of the reciprocal.
One can equivalently minimize $`\int(-D)\,d(-h')`$ subject to the other
constraints, allowing infinite cost. The minimum is zero.

**Static theorem.** There is exactly one solution of (1). For the decimal
weights in the question, interpreted exactly, the predictions are as follows.
The displayed entries are approximate.

| $p,s,\lambda$ | breakpoint $a$ | $h(1)$ | $X_+=-h'(1^-)$ | $e_\infty$ | single-line energy |
|---|---:|---:|---:|---:|---:|
| $2,9,.857$ | .608690297 | .408078293 | 1.492001494 | −1.160657302 | −1.224846861 |
| $3,12,.829$ | .640606874 | .269454677 | 1.369064233 | −1.293613768 | −1.294424917 |

On $[a,1]$ both have $h(q)=1/r+X_+(1-q)$. Thus **the predicted
curvature on $`0.8<q<1`$ is zero**. Below $a$ the first has $h=\alpha$
and the second has $h(q)=\alpha(a)+X_-(a-q)$, $X_-\simeq1.346703502$.
The example certificates are in §3.

**Conditional dynamical theorem.** The prescription is forced by the
finite-time equations under the following hypotheses. They specify
precisely the unresolved part of the answer. Put

```math
 Y(t,u)=\int_u^t R(t,v)\,dv,\quad B_t=Y(t,0),\qquad
 Q_t(Y(t,u))=C(t,u).
```

The inverse in this definition exists for every positive time because $`R>0`$.

* $`B_t\to B<\infty`$ and $Q_t$ converges in $L^1$ to a nonincreasing
  concave function $Q$ on $[0,B]$. Use zero extension for the varying
  domains and one-sided limits at the endpoints. This is convergence in
  the response coordinate. A horizontal segment of $Q$ at 1 is allowed.
* $\liminf_{t\to\infty} C(t,0)=0$.

Under the first hypothesis, the second can equivalently be replaced by
$Q(B)=0$. One implication is proved in §2. For the other, a strictly
positive liminf would give a uniform positive lower bound on $R(t,0)$
by positivity and continuity. Then (11) and coordinate positivity give
$C(t,u)\ge R(t,0)R(u,0)$ uniformly bounded away from zero, contradicting
the endpoint of the continuous limiting curve.

Under the two hypotheses, $\mu(t)\to2r$, $Q$ is 1 up to $1/r$, and thereafter is the
inverse of the unique $h$ in (1), down to overlap zero. The energy
converges to (2). The conclusion identifies the limiting curve in the
stated integral sense. Pointwise convergence at every interior response
coordinate follows if the finite curves are also nonincreasing in that
coordinate. The theorem needs no triangle law, prescribed separation of
time scales, plateau ansatz, or energy selection among aging solutions.

**Unconditional bound.** For the specified order of limits, the energy
has a limit. At every finite $t$, with $`I(z)=\int_0^z\sqrt{A(q)}\,dq`$,

```math
 e(t)\ \ge\ -I(1)+\tfrac12 I\big(C(t,0)^2\big).                       \tag{3}
```

This covers odd interaction orders. The constant $-I(1)$ is sharp over
the whole deterministic Hilbert sphere representing the quench, even
among asymptotically stationary vectors with radial reaction tending to
$2r$. Attainment along the actual flow is a different question.
In particular the single-line prediction in the first example is ruled
out even without either long-time hypothesis. Section 4 derives the
finite-time representation, and §5 proves the bound and sharpness.

**Unconditional high-overlap theorem.** Section 6 proves
$\mu(t)\to2r$ and

```math
 \lim_{\delta\downarrow0}\ \limsup_{t\to\infty}
 \int_{\{0\le v\le t:\ C(t,v)\ge1-\delta\}}R(t,v)\,dv
 =1/r ,
```

also with liminf. The excess is bounded above by $O_f(\delta^{1/3})$
after the time limit. Thus the marginal intercept holds independently
of the predicted straight branch. The result includes the whole response
near overlap one, beyond the fixed-lag window.

### Relation to the sources

[Folena and Zamponi, SciPost Phys. 15, 109 (2023)](https://doi.org/10.21468/SciPostPhys.15.3.109),
[arXiv version](https://arxiv.org/abs/2303.00026), Table I, Eqs. (16)–(17)
and Figs. 9–10, give the mixtures, evolution and finite-time comparison.
The apparent bending out to $t=1500$ and the possibility of persistent
memory matter here. The second dynamical hypothesis is a genuine restriction.

[Lang, Citro, Leuzzi and Ricci-Tersenghi, arXiv:2608.20623v1](https://arxiv.org/abs/2608.20623v1),
Eqs. (6)–(14), Table I and End Matter, already give the marginal endpoint
formulas, continuous and plateau branches, and energy formula in an
asymptotic aging theory. Their covariance polynomial is twice ours.
For the same overlaps one must multiply their response and slopes by
$\sqrt2$ and divide their energies by $\sqrt2$. The branch types and
energies here are consistent with that theory. Their Fig. 4 uses other
weights or orders. The contributions here are the one-sided selection
condition with uniqueness, a derivation by first crossings and a sum rule
directly from finite-time dynamics under the stated hypotheses, and separate
energy and response bounds applying even if those hypotheses fail. The latter concerns
this flow, with no claim of hardness for arbitrary algorithms. For context
see the even-mixture result of [Huang and Sellke](https://arxiv.org/abs/2110.07847)
and the discussion around Eq. (14) of Lang et al.

## 1. Selection and uniqueness by scalar maximization

At a contact $`b>0`$ where $D(b)=0$, necessarily $h(b)=\alpha(b)$
by differentiation for interior $b$, and by the endpoint condition for 1.
For $`0\le u<b`$ set

```math
 m(b,u)=\frac{1}{\alpha(b)[G(b)-G(u)]}-\frac{\alpha(b)}{b-u},
 \qquad m(b,b)=\beta(b):=-\alpha'(b),\qquad
 M(b)=\max_{0\le u\le b} m(b,u).                                    \tag{4}
```

Taylor expansion gives the stated continuous extension for $`b>0`$.
For $\ell(q)=\alpha(b)+X(b-q)$, $X\ge0$, the test

```math
 \int_u^b \ell^{-2}=\frac{b-u}{\alpha(b)\ell(u)}
 \le G(b)-G(u)
```

is precisely $X\ge m(b,u)$. Thus $M(b)$ is the least admissible
slope magnitude for a line tested all the way to 0.

Here is why the test is compulsory. At a contact, the left tangent to the
concave $h$ majorizes it, and
$\int_u^b h^{-2}\le G(b)-G(u)$ by (1). Hence $-h'(b^-)\ge M(b)$.
If there is a gap in contacts immediately on the left, $h$ is affine
there by complementarity. At the next contact $`a<b`$, possibly 0, its
line gives equality in the test, so the slope magnitude is $M(b)$.
If contacts accumulate from the left, the secant slopes through them
give $-h'(b^-)=\beta(b)=M(b)$. This also proves finiteness even at 1.
Whenever $`u<b`$ attains the maximum, equality throughout
$`\int_u^b\ell^{-2}\le\int_u^b h^{-2}\le G(b)-G(u)`$ forces $h=\ell$
on $[u,b]$. These arguments treat arbitrary curvature measures.

**Construction.** Start with $b=1$.

1. If some maximizer lies strictly to the left, take the smallest one $a$.
   Draw that line from $b$ down to $a$. If $a=0$ finish. Otherwise
   restart at $a$.
2. If the only maximizer is $b$, continue on $\alpha$ to the left
   while the maximizer remains uniquely diagonal. At the left edge restart
   if positive, or finish at zero.

For completeness we justify existence, continuation and termination. In the
first case the line gives the obstacle inequality on the interval and equality
at its ends, measured backwards from $b$. At a positive $a$ the equality
is an interior extremum of the test on $`[0,b)`$, so
$\ell(a)=\alpha(a)$. Subtracting the equality on $[a,b]$ from the
test for $`u<a`$ gives $M(a)\le M(b)$, as needed for concavity.

The zeros of $\alpha''$ on $(0,1)$ are finite because its sign is the
sign of $3(A')^2-2AA''$, a nonzero polynomial by its highest term.
In particular there is no affine interval of $\alpha$. On the immediate
left of a uniquely diagonal point, $\alpha$ must be strictly concave.
Indeed on a strictly convex piece its tangent would be below $\alpha$
and fail the integral test locally. Strict concavity makes the tangent
test strict for all sufficiently nearby $`u<b`$, also for nearby smaller
base points. Strictness for more distant $u$ persists by compactness.
Thus continuation is possible. On a diagonal interval the construction is
forced, since any open gap of contacts starting from a contact in this
interval would require an off-diagonal maximizer. More explicitly, if
$`D(q)<0`$ there, the right endpoint of its component up to the starting
$b$ would give that contradiction. At a positive left edge, continuity
of $M$ gives $M=\beta$, and left continuation would be possible again
unless there is a distinct maximizer. If continuation reaches 0,
$\alpha$ is finite there because $A(0)=0$ would make $\alpha$
strictly convex near 0.

Every line step with $`a>0`$ contains an interior sign change of
$\alpha''$. Otherwise the chord through its two contact values is
strictly to one side of $\alpha$ in the interior, contrary to equality
of the integrals of the inverse squares. The steps have disjoint interiors,
so only finitely many are possible. Consecutive pieces have the required
slope ordering by the preceding test and by continuity at the end of a
diagonal interval. The resulting function has all the contacts and
inequalities of (1), since each complete piece has zero integral of
$A-h^{-2}$, and the line test gives $D\le0$ inside each piece.
This proves existence and uniqueness.

In particular a strict inequality $`M(1)>\beta(1)`$ certifies a straight
upper interval. The distinction from ordinary static minimization is
testable. If there is a gap of contacts, the feasible variation
$h+\epsilon(h-h(1))$ for positive $\epsilon$ preserves concavity,
monotonicity and the marginal endpoint. The derivative of twice the usual
functional along it is
$`\int D'(h-h(1))=\int D X<0`$, where $X=-h'$ and the line on the
gap has positive slope magnitude by (4). Thus the solution in either
example would allow a strict decrease of the ordinary functional even
with the top value fixed. The extra constraint in (1) matters.

## 2. Derivation from the quench under the two limit hypotheses

We use the finite-time identities derived in §4. In particular $0\le C\le1$,
$R(t,t)=1$, $`R(t,u)>0`$, $C(t,0)=R(t,0)$, and

```math
\begin{split}
 \partial_t R(t,u)&=-\mu(t)R(t,u)
 +\int_u^t A(C(t,v))R(t,v)R(v,u)\,dv,\\
 \mu(t)&=\int_0^t [G(C(t,v))+C(t,v)A(C(t,v))]R(t,v)\,dv,\\
 -e(t)&=\int_0^t G(C(t,v))R(t,v)\,dv .
\end{split}                                                        \tag{5}
```

The speed goes to zero, so $C(t,t-v)\to1$ uniformly for bounded lags.
The multiplier is bounded. The first equation gives
$R(t,u)\ge\exp(-\int_u^t\mu)$. Consequently $`B>0`$ and $Q=1$
on some initial interval of positive length. The integral convergence gives

```math
 m:=\lim\mu(t)=\int_0^B (G(Q)+Q A(Q))\,dy,\quad
 -e_\infty=\int_0^B G(Q)\,dy .
```

### A first-crossing inequality

Integrating the response equation gives the exact identity

```math
 \partial_t Y(t,u)=1-\mu(t)Y(t,u)
  +\int_u^t A(C(t,v))R(t,v)Y(v,u)\,dv.                             \tag{6}
```

For $u\le v\le t$, $R(t,u)\ge R(t,v)R(v,u)$. Indeed on restarting
the first equation of (5) at $v$, the terms from before $v$ give a
nonnegative forcing, and the causal propagator is nonnegative. Hence on
a sequence where $R(t,0)\to0$, $R(t,v)\to0$ uniformly for $v$ in
each fixed compact interval, by division by $`R(v,0)>0`$.
For every fixed $u$ this gives $Y(t,u)\to B$ on that sequence.

Fix $`0<y<B`$. For arbitrarily large $u$, take the first $t$ with
$Y(t,u)=y$. Its partial time derivative is nonnegative, and $Y(v,u)\le y$
throughout (6). Pass to the limit after changing variables in its integral.
We obtain

```math
 L(y):=\frac1y-m+\int_0^y A(Q(z))\,dz\ \ge0.                         \tag{7}
```

There is equality at $B$. To see this, $B'_t\to0$ because $B_t$
converges and $B''_t$ is bounded. Indeed
$`\int_0^t|\partial_t R(t,v)|\,dv\le |\mu(t)|B_t+A(1)\sup_s B_s^2`$,
and $\partial_t C$ is bounded by the speed. Differentiating (5) for
$\mu$ and (6) for $u=0$ now gives the asserted bound. A nonvanishing
derivative along a sequence would force changes of fixed size on intervals
of fixed length. In (6) at $u=0$ along the memory-vanishing sequence,
replace $B_v$ by $B$, using the compact-interval estimate above and
uniform closeness at large $v$. This proves $L(B)=0$.

### The sum rule forces contact

Let $d$ be the length of the top flat part of $Q$, and $q_0=Q(B)$.
If $Q\equiv1$, equality at $B$ implies $`B=1/\sqrt{G(1)}>1/r`$.
Then $`L(1/r)=2r-1/B-A(1)B<0`$, impossible. Hence $`0<d<B`$.
Concavity makes $Q$ strictly decreasing after $d$.
Its inverse $h$, extended by $B$ below $q_0$ and $h(1)=d$, is
concave and nonincreasing (invert the chord inequality). Write
$X=-h'$, with a nondecreasing version. The continuous concave function
is absolutely continuous, and $`X>0`$ in $(q_0,1)$.
The image of $dy$ by $Q$ is $`d\,\delta_1+X(q)\,dq`$.
Integration by parts gives (2), since $G(0)=0$. With $J(q)=L(h(q))$,

```math
 J\ge0,\quad J(q_0)=0,\quad
 J'=-X(A-h^{-2}),\quad J(1)=1/d-m+d A(1).
```

The radial equation and $(q/h)'=(h+qX)/h^2$ give

```math
 \int_0^1(h+qX)(A-h^{-2})\,dq=-J(1).                               \tag{8}
```

Below $q_0$ the integral equals $`T=B G(q_0)-q_0/B\le0`$, strictly
negative if $`q_0>0`$, since $L'(B^-)=A(q_0)-B^{-2}\le0$ and $A$
is strictly increasing.

On $(q_0,1)$ put $W=q+h/X$. In the Stieltjes sense
$`dW=h\,d(1/X)\le0`$, and $W(1^-)\ge1$. Integrate $-WJ'$ by parts
in (8). The lower boundary vanishes since
$|J(q)|\le K(q-q_0)X(q)$ for a fixed $K$ by monotonicity.
Taking interior limits gives

```math
 0=T+(1-W(1^-))J(1)+\int_{(q_0,1)} J\,dW .
```

Every term is nonpositive. Thus $q_0=0$ and $J=0$ on the support
of $dX$ in the interior. Also $J(1)=0$, either directly or because
$W(1^-)=1$ implies $X(1^-)=\infty$, so the support accumulates at 1.
Now $L$ has an interior minimum at $d$, whence $A(1)=1/d^2$
and $m=2r$. Finally, integrating $-J'/X$ from 0 to $`q<1`$ gives
$D(q)=-J(q)/X(q)$ at continuity points, since $`J\,d(1/X)=0`$
and $J/X\to0$ at 0. At jumps both traces give zero. Taking the limit
at 1 gives $D(1)=0$. This proves all of (1). No derivative of a
putative limiting three-time composition law has been taken.


## 3. Reproducible example certificates

A common upper line with interior contact $a$ has to satisfy

```math
 [G(1)-G(a)]^2=(1-a)^2 A(a)A(1),\qquad
 X_+=\frac{\alpha(a)-\alpha(1)}{1-a}.
```

Use the root in $(.60,.61)$ for $2+9$ and in $(.64,.65)$ for
$3+12$. The verifier checks opposite signs and bisects with rationals.
Existence suffices because we verify (1) on the whole interval and have
proved uniqueness of the function. The second example uses
$X_-=\sqrt{A(a)}/G(a)-\alpha(a)/a$, giving equality at zero.
For the first, $\alpha$ is concave on $[0,a]$ since
$`A=c_0+c_7q^7`$ and $`12c_0-9c_7 a^7>0`$. Both slope jumps are strictly
upward in $X$.

For a line with endpoints $l,u$ the tested polynomial is

```math
 P(q)=(G(q)-G(l))h(l)h(q)-(q-l).
```

Its sign is the sign of $D$ on the piece. At the ends $P=0$
by the integral equalities, with no sign ambiguity from squaring because
$G$ increases. At each positive endpoint $P'=0$ because $D'=0$.
In the coordinate $t=(q-l)/(u-l)$, a degree- $n$ polynomial
$\sum b_i t^i$ has Bernstein coefficients
$`\sum_{i\le j} b_i {j\choose i}/{n\choose i}`$ at index $j$, by the
binomial theorem. Endpoint zeros of multiplicity two give two vanishing
coefficients there. All remaining coefficients have strictly negative
upper bounds in the verifier, proving strict negativity in the interior.
This excludes spurious selections from the squared equation.

The depth $-e_\infty$ is

```math
 G(1)/r+X_+[f(1)-f(a)]+
 \begin{cases}
 I(a)-G(a)\alpha(a)&(2+9),\\
 X_- f(a)&(3+12).
 \end{cases}
```

The single-line comparator uses $X=r/G(1)-1/r$ on the entire interval.
Its violation $`D>0`$ at respectively $1/2$ and $16/25$ provides
two negative controls. The predicted gaps above $-I(1)$ lie in
$[.0021547496,.0021547497]$ and $[.0037961854,.0037961855]$.
Equation (3) alone excludes the $2+9$ single line. For $3+12$
the obstruction used here is the conditional inequality (1).

`verify_all.py` uses rational intervals and integer square roots.
For $I$ the second example substitutes $q=t^2$, giving
$`2t^2\sqrt{c_1+c_{10}t^{18}}`$. Derivative bounds for the square root
$g$ follow by differentiating $g^2$ through order four and isolating
$2g g^{(j)}$. The composite Simpson error used is at most
$U^5\sup|F^{(4)}|/(180n^4)$ for the integrand $F$ on $[0,U]$
with even $n$ subintervals. Indeed on one panel of half-width $w$,
integrate the cubic Hermite interpolant matching the values at the ends
and the value and derivative at the center. Its integral is Simpson's
rule, and the pointwise remainder is bounded by
$`\sup|F^{(4)}|\,t^2(w^2-t^2)/24`$ in centered coordinates by repeated
Rolle's theorem. Sum the panel bounds. The verifier also encloses
root-rounding errors and the short integral over the breakpoint bracket.

## 4. Finite-time reduction from the Gaussian sphere

Here is a derivation to specify which solution of the finite-time equations
is involved and to justify the geometric bound. Work on the unit sphere,
with objective $F_N(x)=-H(\sqrt N x)/N$ to maximize. Its covariance is
$f(\langle x,y\rangle)/N$. Use the homogeneous extension of each order.
Any extension gives the same tangential flow.

### 4.1 The deterministic space

Let $\mathcal H$ have orthonormal basis all finite rooted trees with
one leaf type $o$, and permitted internal vertices of type $k$ with
$k-1$ unordered children. For a field response allow a second leaf $w$.
Equivalently these are leaf directions plus the orthogonal direct sum of
the symmetric tensor powers ${\rm Sym}^{k-1}\mathcal H$, by adjoining
a root. Define

```math
 S(x)=\bigoplus_k\sqrt{k b_k}\,x^{\otimes(k-1)},\quad
 F(x)=\langle x,S(x)\rangle,\quad D_x=DS(x).
```

The symmetric tensor norm is inherited from the full Hilbert tensor power.
Thus

```math
 \langle S(x),S(y)\rangle=G(\langle x,y\rangle),\qquad
 D_x^* S(y)=A(\langle x,y\rangle)y,\qquad D_x^* o=D_x^*w=0.           \tag{9}
```

Consider

```math
 \dot x=S(x)+D_x^*x-\mu x,\qquad
 \mu=\langle x,S(x)+D_x^*x\rangle,\qquad x(0)=o.                    \tag{10}
```

Polynomials and their derivatives are bounded on bounded balls. The flow
exists uniquely for all positive times by local Lipschitz continuity and
preservation of norm one. Its coordinates stay nonnegative since the
unprojected gradient has nonnegative coefficients (also by explicit Euler
steps with sufficiently small step on bounded balls). It uses only the
first leaf type. The objective increases at rate $`\|\dot x\|^2`$, is
bounded by $\sqrt{G(1)}$, and $\ddot x$ is bounded. Thus the speed
goes to zero by uniform continuity and square integrability.

### 4.2 Why this is the fixed-time large- $N$ flow

We give details of the finite exploration argument. Realize $F_N$ as
$`\sum_k T_k(x,\ldots,x)`$ for independent symmetric Gaussian tensors.
In any fixed orthonormal frame their entries indexed by distinct multisets
are independent, and the variance of an entry with multiplicities $m_i$
is $`b_k\prod_i m_i!/(Nk!)`$, by polarization of the covariance.
Start the frame with the uniform initial vector and, if needed, an
independent uniform orthogonal direction. By isotropy one may condition on
this frame.

Order the multisets $J$ of $k-1$ existing indices first by largest
index, then by a fixed order on the finite ties including the type $k$.
Process the next multiset by exposing the whole vector
$`V_J=kT_k(\,\cdot\,,e_J)`$, where $e_J$ lists the indicated basis
vectors. Adjoin its normalized projection orthogonal to all current
directions as the new basis vector with label $P(J)$, the corresponding
parent tree. Each parent is later than all its children. Every fixed
finite tree occurs after finitely many steps. Only a fixed finite prefix
is ever needed before taking $N\to\infty$.

For clarity, after each exposure the unobserved entries in a frame extending
the constructed directions are still independent with the original
variances, except for the entries already determined by symmetry.
Indeed a revealed fiber fixes exactly the entries whose multiset contains
its queried tuple. Before aligning the residual vector, the remaining
entries are independent of those observations. The subspace fixed by
the observations and its orthogonal complement in the symmetric tensor
space are invariant under rotations fixing the current directions. The
residual Gaussian is isotropic in that tensor norm. Thus aligning the
new axis by such a rotation depending only on the observations preserves
the conditional law on the remaining subspace. This proves the claim
by induction.

With $m_i$ now the multiplicities in $J$, each unused coordinate of
$V_J$ is fresh, since no earlier query could use that coordinate and
the only tuple omitting it is $J$. Its variance is $\gamma_J^2/N$,
where

```math
 \gamma_J^2=k b_k\,\frac{\prod_i m_i!}{(k-1)!}.
```

The norm of this residual tends in probability to $\gamma_J$ by the
variance of a sum of squares. A fresh coordinate along any already
constructed axis is $o_{\mathbb P}(1)$. A previously determined entry
is read off from its earliest queried fiber, giving a nonvanishing limit
only for that fiber's new parent coordinate. In particular the only
limiting nonzero tensor entries are
$`kT_k(e_{P(J)},e_J)\to\gamma_J`$ and permutations. The tuple $J$
is indeed the earliest for this entry, since every other tuple contains
its later parent. These statements hold jointly for every fixed prefix.

For the polynomial on finitely many axes, the coefficient of
$`x_{P(J)}\prod_i x_i^{m_i}`$ therefore tends to

```math
 \frac{k!}{\prod_i m_i!}\frac{\gamma_J}{k}
 =\sqrt{k b_k}\sqrt{\frac{(k-1)!}{\prod_i m_i!}},
```

exactly the symmetric tensor coefficient in $F$. This convergence also
holds for **vector** gradients with finitely supported inputs and their
directional derivatives. Expose all the finitely many required child tuples.
The whole output is then in the exposed span, and differentiation in
already included input directions uses the same fibers.

Here are the approximation details for passing from polynomials to the flow.
For each $k$, the multilinear norm of $T_k$ is bounded by a fixed
constant with probability tending to one. Indeed on a $1/(2k)$-net
of each unit sphere of cardinality at most $(1+4k)^N$ by ball packing,
each evaluation has variance at most $b_k/N$ by symmetrization.
A union bound and the Gaussian tail bound give the claim on the product
net, and changing arguments one at a time costs at most half the norm.
The same estimate gives a Gaussian tail $\le c\exp(-c' N u^2)$
for sufficiently large norm thresholds $u$, with fixed positive constants.
It follows that on the high probability event the projected vector fields
and their first two derivatives on a ball of radius 2 have dimension-free
bounds. This holds also for the deterministic field.

For a fixed time interval, explicit Euler approximations from the initial
axes with fixed sufficiently fine mesh thus have uniform error $O(\Delta t)$.
Indeed the local error is $O(\Delta t^2)$, and errors propagate by a
factor at most $1+K\Delta t$, keeping the approximation in the ball.
The same reasoning works for the linearized flow with bounded initial
vectors, whose norms are bounded by an exponential in time. At each
fixed mesh step the support uses only finitely many axes by the preceding
exploration. Induction gives convergence in probability of the Euler
coefficients to those in the tree space. Letting the mesh size decrease
proves the fixed-time limits of objective, correlations and linearized
matrix elements. If taking expectations, the exceptional events are
harmless by the displayed norm tail and the exponential bound on the
linearized flow on the unit sphere.

In particular the per-spin trace response is represented by an impulse
along $w$ at time $u$, followed by testing against $w$ at $t$.
In the original variables the $\sqrt N$ factors for input and output
cancel. Conditional on the original dynamics, a uniform direction in the
initial orthogonal complement averages its quadratic form to the normalized
trace there, differing from the full normalized trace by $O(1/N)$
times the operator norm. The conditional variance is $O(1/N)$ times
the squared norm, by the uniform sphere fourth moment
$`\mathbb E v_i v_j v_k v_l=(\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/[d(d+2)]`$ in dimension $d$, from rotational
symmetry and $`\|v\|=1`$. Thus the same limit holds for the trace.
The impulse is projected onto the tangent space at $u$, which leaves
the second leaf unchanged in the limit.

### 4.3 Response and correlations

Let $C(t,v)=\langle x(t),x(v)\rangle$ and $`D_t=D_{x(t)}`$.
The linearized solution from $w$ stays in the subspace of trees with
exactly one $w$ leaf. It satisfies
$`\dot z=(-\mu+D_t+D_t^*)z`$, $z(u)=w$. The multiplier variation
vanishes by orthogonality and
$`\langle x,D^2S(x)[z,\cdot]\rangle=0`$ by the marked leaf.
On this subspace $`D_t^*D_v=A(C(t,v))\,{\rm Id}`$, by differentiating
(9) in the second input. Define $R(t,u)=\langle w,z(t)\rangle$
with the indicated start time $u$.

To see the closed equation directly, solve the first equation of (5)
with $R(u,u)=1$ using the given $C,\mu$, temporarily denoting the
solution by $K(t,u)$. Removing the factor
$\exp(-\int_u^t\mu)$ gives a nonnegative Volterra iteration dominated by
$\sum_{n\ge0}A(1)^n(t-u)^{2n}/(n!(n+1)!)$.
Indeed for constant kernel $A(1)$ the coefficients in powers
$(t-u)^{2n}/(2n)!$ satisfy the Catalan convolution by integration.
This yields a continuous strictly positive solution by monotone iteration
or the convergent iterated series. Now

```math
 z(t)=K(t,u)w+\int_u^t K(t,v)D_v z(v)\,dv
```

has a unique continuous solution by successive substitution on compact
intervals. Differentiating it gives the linearized equation because
$`D_t^*z(t)=\int_u^t K(t,v)A(C(t,v))z(v)\,dv`$.
Taking the leaf coordinate gives $K=R$. Similarly

```math
 x(t)=R(t,0)o+\int_0^t R(t,v)S(x(v))\,dv.                            \tag{11}
```

Indeed call the right side $b(t)$. It obeys
$`\dot b=-\mu b+S(x)+\int_0^t A(C(t,v))R(t,v)b(v)\,dv`$
and $`D_t^*b=\int_0^t A(C(t,v))R(t,v)x(v)\,dv`$.
Subtract (10) and use uniqueness of the homogeneous linear Volterra
equation for $b-x$ with zero initial value, by the integral Gronwall
bound on compact intervals. Taking scalar products with $o,S(x(t))$
and $D_t x(t)$ proves the remaining formulas of (5) and $C(t,0)=R(t,0)$.
This establishes the claimed finite-time identities from the quench.

## 5. A geometric bound independent of aging assumptions

Take any unit vector $x$ in the one-leaf space. Let $x_j$ be its
projection on trees of height at most $j$, with the leaf at height 0.
Set $`x_{-1}=0,\ q_j=\|x_j\|^2`$. The height- $j$ part of $S(x)$,
for $j\ge1$, equals $`S(x_{j-1})-S(x_{j-2})`$, with the second term
zero for $j=1$. Orthogonality gives

```math
 F(x)\le\sum_{j\ge1}
 \sqrt{(q_j-q_{j-1})(G(q_{j-1})-G(q_{j-2}))}.
```

Each summand is at most

```math
 \tfrac12\left((q_j-q_{j-1})\sqrt{A(q_{j-1})}
   +\frac{G(q_{j-1})-G(q_{j-2})}{\sqrt{A(q_{j-1})}}\right)
 \le \tfrac12\big[I(q_j)-I(q_{j-2})\big] .
```

The last step uses monotonicity of $A$ on both adjacent intervals.
When the denominator vanishes the original summand is zero, so the
last bound still holds. Summation and $q_j\to1$ yield
$F(x)\le I(1)-I(q_0)/2$. Taking $x=x(t)$ proves (3), and the
monotonicity of $F(x(t))$ proves existence of the energy limit.
In particular saturation along the flow would imply loss of initial memory.

Here is sharpness even with a marginal radial constraint. For each integer
$n\ge2$, set $`\delta=1/n,\ x_{-1}=0,\ x_0=\sqrt\delta\,o`$.
For $`1\le j<n`$ define

```math
 w_j^2=\frac{G(j\delta)-G((j-1)\delta)}{\delta},\quad w_j>0,\qquad
 x_j=x_{j-1}+\frac{S(x_{j-1})-S(x_{j-2})}{w_j}.
```

Each increment at height $j$ has norm $\sqrt\delta$ by induction,
so $x=x_{n-1}$ is unit and $`F(x)=\sum_{j=1}^{n-1}\delta w_j\to I(1)`$.

To check stationarity put $`v_i=x_i-x_{i-1}`$, $r_i=\sqrt{A(i\delta)}$.
Then $`S(x)=\sum_{i=1}^{n-1} w_i v_i`$ plus a last orthogonal term of
norm $\le r\sqrt\delta$. From (9),

```math
 D_x^*x=\sum_{j=1}^{n-1}
 \frac{r_j^2 x_{j-1}-r_{j-1}^2 x_{j-2}}{w_j}.
```

The coefficient of $v_i$ for $`0\le i<n-1`$ is

```math
 r_{i+1}^2/w_{i+1}+\sum_{j=i+2}^{n-1}(r_j^2-r_{j-1}^2)/w_j .
```

For $`i\delta\ge\epsilon>0`$, this converges uniformly in those indices to
$`r_i+2(r-r_i)`$ in the sense of vanishing difference, since
$`r_{j-1}\le w_j\le r_j`$ and the sum telescopes after replacing
$`(r_j+r_{j-1})/w_j`$ by 2. The coefficients are uniformly bounded also
near zero. In fact $A(t)$ is comparable to $t^m$ on $[0,1]$ for
the smallest power $m$ in it, giving $`r_j/w_j`$ uniformly bounded
by integrating over the right half of each mesh cell. Orthogonality,
$`\|v_i\|^2=\delta`$, and then $\epsilon\downarrow0$ prove
$`\|\nabla F(x)-2rx\|\to0`$, including the single exceptional final index.
Thus marginal approximate stationarity by itself allows the algorithmic
energy. It cannot explain a positive gap such as either conditional
prediction without further selection information.

## 6. Unconditional marginality and concentration of the top response

This section needs neither inverse-curve hypothesis. In fact the radial
statement holds for any sequence of nonnegative unit tree vectors with
vanishing projected gradient. For the dynamics the required properties
follow from (10).

### 6.1 The radial reaction

At a unit vector $x$ write $T=D_x$, $g=G(1)$ and $a'=A'(1)$.
Differentiating (9) gives

```math
 T^*T=r^2\,{\rm Id}+a' x\otimes x,\qquad T^*S(x)=r^2x.
```

Here $x\otimes x$ denotes the rank-one orthogonal projection. Two facts
are important. The operators are uniformly bounded, and $T$ applied to a
tree of height $j$ has support in heights strictly above $j$. Indeed each
term adds a root with that tree as one child.

For any fixed real $`\lambda>r`$, $`\lambda\,{\rm Id}-T`$ has a bounded
inverse **uniformly in $x$**. Choose $`\eta>0`$ so small that
$`\sqrt{r^2+a'\eta}<\lambda`$. Split the ordered heights into consecutive
blocks so that each block has squared $x$-mass at most $\eta$ or is a
singleton. There is a uniform finite bound on the number of blocks. Isolate
each height of mass above $\eta/2$, and in each remaining string group
heights until the mass first reaches $\eta/2$, allowing a last short
block or infinite tail. For a block projection $P$ with small mass,
$`\|PTP\|\le\sqrt{r^2+a'\eta}`$ by the rank-one identity. Singleton
diagonal blocks are zero. Thus the diagonal blocks of $`\lambda\,{\rm Id}-T`$
have uniformly bounded inverses by geometric series, and its strict block
lower triangle has bounded norm. After diagonal inversion the strict
triangle is nilpotent of uniformly bounded index. A finite geometric
series proves the claim, also for the adjoint.

Pass to any sequence with vanishing projected gradient and $\mu\to m$.
Then $`T^* x=m x-S(x)+o(1)`$ in norm. If $`m>2r`$, take the larger root
$`\lambda>r`$ of $\lambda^2-m\lambda+r^2=0$. We have

```math
 (T^*-\lambda\,{\rm Id})(\lambda x-S(x))=o(1),
```

contradicting uniform invertibility since $`\|\lambda x-S(x)\|\ge \lambda-\sqrt g>0`$. To rule out $`m<2r`$, take a subsequence on which
$F(x)$ also converges. For each fixed integer $j\ge0$ the numbers
$`\langle x,(T^*)^j x\rangle/r^j`$ have limits $u_j$ satisfying

```math
 u_0=1,\qquad u_1=(m-\lim F(x))/r,\qquad
 u_{j+2}=(m/r)u_{j+1}-u_j.
```

This follows by applying bounded powers to the approximate identity and
using $`T^*S(x)=r^2 x`$. All $u_j\ge0$ by coordinate positivity.
If $`m/r<2`$, the first differences are nonincreasing and drop by
$(2-m/r)u_{j+1}$ at each step. A negative difference would force
eventual negativity, and if all were nonnegative the drops would be at
least $`2-m/r>0`$. This is impossible. We have proved

```math
 \lim_{t\to\infty}\mu(t)=2r,\qquad
 u_j=1+j b,\qquad b=1+e_\infty/r\ge 1-\sqrt g/r>0                  \tag{12}
```

for the orbit, without any assumption on $Y$.

### 6.2 All response mass approaching overlap one

For $`0<\delta<1`$ define

```math
 M_t(\delta)=\int_0^t {\bf1}_{\{C(t,v)\ge1-\delta\}}R(t,v)\,dv.
```

This includes all visits to that range, even for a curve with reversals.
We prove

```math
 \frac1r\le\liminf_{t\to\infty} M_t(\delta)
 \le\limsup_{t\to\infty} M_t(\delta)
 \le\frac1r+O_f(\delta^{1/3})\quad(\delta\downarrow0).             \tag{13}
```

In particular the two iterated endpoint limits are exactly $1/r$.
The cumulative response up to the first exit from this
range (or to time zero if there is no exit), scanning backwards from $t$, also obeys (13), since it contains
every fixed lag window eventually and is bounded by $M_t$.

For the lower bound take fixed lags $v\in[0,L]$. In the positive
Volterra expansion in §4.3, $\mu\to2r$ and $C\to1$ uniformly on this
window. Domination by the constant-kernel series gives the limiting
response at lag $v$

```math
 e^{-2rv}\sum_{j\ge0}\frac{r^{2j}v^{2j}}{j!(j+1)!}.
```

Its integral up to infinity is $1/r$, by termwise integration and
$\sum_{j\ge0}{2j\choose j}4^{-j}/(j+1)=2$, obtained by integrating
$(1-z)^{-1/2}$ from 0 to 1. Send $L$ to infinity after $t$.

For the upper bound put $x=x(t)$, $T=D_x$ as above. By (11), applying
$`T^*`$ and testing against $T^j x$ gives

```math
 \langle x,(T^*)^{j+1}x\rangle
 =\int_0^t A(C(t,v))R(t,v)\langle T^j x,x(v)\rangle\,dv .
```

The integrand is nonnegative. On the range defining $M_t$ the final
factor is at least $`\langle T^j x,x\rangle-\sqrt{2\delta}\|T^j x\|`$.
By the rank-one identity,

```math
 N_j^2:=\lim_t\|T^j x\|^2/r^{2j}
 =1+\frac{a'}{r^2}\sum_{i<j}u_i^2\le (1+j a'/r^2)u_j^2 .
```

For any fixed $j\ge1$ with $`\sqrt{2\delta(1+j a'/r^2)}<1`$, it follows
that

```math
 \limsup_t M_t(\delta)
 \le \frac{r}{A(1-\delta)}\frac{u_{j+1}}{u_j-\sqrt{2\delta}N_j}
 \le \frac{r}{A(1-\delta)}
       \frac{1+1/j}{1-\sqrt{2\delta(1+j a'/r^2)}}.                   \tag{14}
```

Choose $j=\lceil\delta^{-1/3}\rceil$ before the time limit. This proves
(13) and rules out additional response mass collapsing onto 1 at diverging
lags. It leaves the behavior at fixed positive distance below 1 unresolved
without the hypotheses in §2.

A further unconditional consequence for a genuine two-order mixture is

```math
 -I(1)\le e_\infty<-\frac{2r\,G(1)}{A(1)+G(1)} .
```

Indeed $H(q)=1+qA(q)/G(q)$ for $`q>0`$ is the weighted average of the
orders $k$ with weights $k b_k q^{k-1}$, strictly increasing, and
extends continuously to zero. By (5) the radial integral is the integral of
$H$ against $`G(C)R\,dv`$. Hence the depth is at least $2r/H(1)$.
Equality would concentrate that entire positive weighted mass at 1, where
(13) allows at most $`G(1)/r<2r/H(1)`$. This proves strictness.

For explicit bounds let $U$ be the last expression in (14) at
$j=10,\ \delta=10^{-4}$, and $H_0=H(1-\delta)$. Splitting (5) at
that overlap and applying (14) gives

```math
 2r\le -H_0 e_\infty+(H(1)-H_0)G(1)U .
```

Together with (3) this gives the unconditional enclosures
$[-1.1628120517,-.9798655853]$ and
$[-1.2974099536,-1.0501100636]$, respectively. The final two
numerical bounds per example in the verifier are $U$ and the resulting
upper bound on energy. All numerical checks concern the formulas and
certificates, independent of any simulation.

## What remains open here

The static variational problem and its conditional link to the quench are
proved above. Establishing convergence to a concave inverse curve with finite
total response, and excluding a strictly positive limiting lower bound on
the initial overlap for the two mixtures, remain open in this analysis.
Consequently the table gives falsifiable predictions, with no unconditional
claim that the simulated curvature disappears or that either tabulated
energy is attained by the quench.

