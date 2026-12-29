# Counting all the modes near a bouncing-ball energy

**PC-6797 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statements

Write $R=\pi/2$, $L=Rt$, $1\le t\le2$. The Dirichlet stadium consists of
$(-L,L)\times(-R,R)$ with a half disk of radius $R$ at either end. Count
eigenvalues $E_j(t)$ with multiplicity, including both endpoints in
$C_t(n,a)=\#\{j:|E_j(t)-n^2|\le a\}$. All constants below are independent of
the stadium in this range unless indicated.

**Theorem 1 (local first moment).** There are absolute $K,n_0$ such that for every
interval $I\subset[1,2]$, $n\ge n_0$ and $0<a\le\sqrt n$,

$$
 \int_I C_t(n,a)\,dt\le K\max(1,a)
      \left(|I|+\frac{1+\log n}{n}\right).                       \tag{1}
$$

The same estimate holds for a center $\lambda$ with
$|\sqrt\lambda-n|\le1/2$, uniformly in that center (§3, last paragraph).
In particular there is one absolute $K_1$ such that
$\liminf_n C_t(n,a)\le K_1\max(1,a)$ simultaneously for all $a>0$
on a set of full Lebesgue measure which contains a dense $G_\delta$.
One can restrict $n$ in this assertion to any **preassigned** infinite set,
allowing the good set of parameters to depend on it.

**Theorem 2 (size of the exceptional set).** For any fixed $\beta\ge0$ put
$g_\beta(r)=r(\log(1/r))^\beta$ for sufficiently small $r>0$.
The set of $t$ for which the card fails for some $a>0$ has zero
Hausdorff $g_\beta$ measure for every such $\beta$. In fact, along
$n_k=2^{3^k}$, outside a set of zero $g_\beta$ measure, for every $a>0$ a
bound $K_\beta\max(1,a)$ holds on a set of indices $k$ of lower density at
least $1/2$. The constant may depend on $\beta$. This gauge conclusion
does not give a dimension strictly below one.

Here is a refinement that describes the actual counts on the energy scale of the question.
Use $s=E-n^2$ and define locally finite measures on $[1,2]\times\mathbb R$ by

$$
 \mu_n= dt\sum_j\delta_{E_j(t)-n^2}(ds),\qquad
 \Lambda=dt\sum_{k\ge1}\delta_{\nu_k(t)}(ds),\qquad \nu_k(t)=k^2/t^2 .
$$

**Theorem 3 (rectangle levels and the remaining count).** Every subsequential
vague limit has the form

$$
              \mu=\Lambda+F(t,s)\,dt\,ds,\qquad
              \frac{\pi t}{8}\le F(t,s)\le K_2\quad\text{a.e.}    \tag{2}
$$

Here $K_2$ is absolute. Limits exist along subsequences. For instance for
$0<a<1/4$, the limsup of the left side of (1) is at most $2K_2a|I|$.
Consequently for some fixed absolute $a_*>0$, almost every $t$ has
infinitely many **empty** windows of half-width $a_*$ at $n^2$.
There is also a deterministic subsequence $n_i$ with the following property
for almost every $t$. For each positive integer $k$, eventually the closed
interval of radius $2^{-i}$ about $n_i^2+\nu_k(t)$ contains exactly one
eigenvalue, simple in the **full** stadium. Its real unit eigenfunction,
up to sign, converges in $L^2$ distance to the corresponding normalized
Dirichlet rectangle mode extended by zero. The interval of radius $2^{-i}$
about $n_i^2$ itself is eventually empty. The starting index may depend on $t,k$.

**Boundary of the result.** These estimates leave open the possibility
of an exceptional individual $t$, including either endpoint. No counterexample is obtained.
The constant in (1) is existential. A shrinking parameter interval on which
a single large count persists by continuity can be much shorter than the
error scale in (1).

### Precedents and dependencies

The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006797/)
asks for every prescribed $t$. In [the original paper, §4, (9)–(13)](https://arxiv.org/pdf/0807.0666)
the speed argument for counts is applied on subsets of $Z_2$. The other case
$Z_1$ gives a conclusion about eigenfunctions by a different argument.
See also [the 2026 dichotomy, Proposition 2.1](https://arxiv.org/pdf/2606.02426).
[The horizontal stretch argument, §§1, 3–7](https://arxiv.org/pdf/2609.36501)
uses a complex parameter and positivity for a family including elliptical caps.

A particularly relevant, publicly available precursor is [Physics Commons
issue 9442](https://github.com/OpenRSI-Foundation/physics-commons/issues/9442),
for a different question, PC-7256. It is marked AI-checked in the tracker.
The following references point to its pinned proof modules.

* [P, §2](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/PROOF-7256.md)
  uses the complex straight length for a single threshold response.
* [O, §§1–5](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/OBSERVATION-7256.md)
  gives the local cap observation lemma used for (1).
* [J, §§2–3](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/JUNCTION-7256.md)
  supplies the scaled return argument.
* [G, lemma and §§1–5](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/GUIDE-7256.md)
  gives a threshold estimate for a semi-infinite guide.

Appendices A and B give the observation and return arguments needed here,
crediting O and J. In particular we give a fixed-scale angular transport
proof via a projected anticommutator, and remove the threshold coefficient
before taking a junction limit. Theorems 1–2 require neither J nor G.
**Theorem 3 uses the guide lemma from G**, stated in §6. Appendix C
derives it using standard interior semiclassical propagation and smooth
transverse Dirichlet reflection and identifies the precise reflection input.
The cited submission is a public proof subject to further review.
Standard background used here includes the spectral theorem for
compact-resolvent forms, Sobolev traces and Dirichlet regularity, Weyl's
leading law, harmonic measure, and the elementary Weyl operator calculus
(including the Calderón–Vaillancourt bound). No statistical hypothesis is made.

The step leading to (1) is to put the source on a *movable interior section*,
sum **all** incident channels using a different harmonic averaging radius
for each one, and keep the closed channels only at distances where their
sum is integrable. An estimate for a single threshold mode cannot by itself
bound the count. No positive lower bound on individual spectral speeds is required.

## 2. Observing eigenfunctions and evaluating a channel

Reflect at the vertical midline and translate the right half to
$(-L,0)\times Y$ with a fixed cap $D_+$ in $x>0$, $Y=(-R,R)$.
Use condition $B=D$ or $N$ at $-L$ and Dirichlet on the exterior walls.
Unit normalization in the half domain and reflection with a factor
$1/\sqrt2$ identify the two spectral lists with the full one, including
coincidences. In the rectangular part use

$$
 e_m(y)=\sqrt{2/\pi}\sin(m(y+R)),\quad
 f_m(x)=\int_Y u(x,y)e_m(y)\,dy,\quad f_m''=(m^2-E)f_m .
$$

Write $d=R/2$. The local observation estimate of O, proved in the needed
form in Appendix A, gives, for $E$ in the window of (1) and $n$ large,

$$
 \|u\|^2\le C\int_{1/\sqrt n}^{d}\sum_{m\ge1}|f_m(-r)|^2\,dr.     \tag{3}
$$

Indeed take $h=E^{-1/2}$, $c=2$ in O, so $2\sqrt h\ge1/\sqrt n$.
This covers $x>-d/2$. To cover the remaining rectangle, compare its mass
mode by mode with the fixed cell $-d/2<x<-d/4$. For positive $m^2-E$
the absolute values of both end-adapted hyperbolic solutions increase with
$x$. For bounded $E-m^2\ge0$ use compactness with the solutions
$\cos(q(x+L)),\sin(q(x+L))/q$ including $q=0$. Each has strictly positive
cell norm. For $q=\sqrt{E-m^2}$ large the integral of the squared sine or
cosine on an interval of length $l$ is $l/2+O(1/q)$. This also proves
the comparison of the entire rectangular norm to the cell norm for $m<n$
and $E=n^2+O(1)$.

For $0\le r\le d$ fix the part to the right of $-r$ and attach a rectangle
of length $w$ on the left. At physical lengths $w=L-r$. Set
$z=n^2+b+iA$, $A>0$, and put

$$
 q_m=\sqrt{z-m^2}=p_m+i k_m,\quad p_m,k_m>0,\quad 2p_m k_m=A.
$$

For complex $w$ the derivative at the right end of the attached rectangle
for unit boundary value is continued as

$$
 T_m^D=q_m\cot(q_m w),\qquad T_m^N=-q_m\tan(q_m w).
$$

Writing $q_m w=u+iv$ and $\sigma=1$ for $D$, $-1$ for $N$, we have

$$
 D_m:=-\operatorname{Im}T_m
   =\frac{p_m\sinh(2v)-\sigma k_m\sin(2u)}
          {\cosh(2v)-\sigma\cos(2u)}.                           \tag{4}
$$

The label $D_m$ denotes a positive weight where established below, in either
sector. On the physical line positivity also follows by integrating the
one-dimensional energy identity, $D_m=A\int_0^w |v_m|^2$ for the unit-end
solution $v_m$.

Use $\operatorname{Re}w\in[R/4,3R]$, $0\le\operatorname{Im}w\le1/8$.
For $b=0$, $1\le A\le\sqrt n$, $n\ge256$, we have

* For $m<n$, $p_m\ge\sqrt{n^2-m^2}\ge16$, $k_m\le1/2$.
  Since $v\ge(3/8) k_m$, $p_m\sinh(2v)\ge2k_m$.
  Thus $D_m\ge(p_m/2)\tanh v$, in particular $D_m\ge p_m/4$
  if $\operatorname{Im}w\ge1/p_m$.
* For $m>n$, $k_m\ge\sqrt{m^2-n^2}\ge16$ and
  $\sinh(3k_m/4)\ge4k_m^2$ by the fifth Taylor term. Thus again
  $D_m\ge(p_m/2)\tanh v\ge p_m/4$.
* At $m=n$, $p_m=k_m=\sqrt{A/2}$ and $0\le u\le v$, $v\ge1/4$.
  Consequently $D_m\ge c_0p_m$ since
  $(\sinh(2v)-2v)/(\cosh(2v)+1)$ has positive infimum there.

For fixed $b\in\mathbb R$, $A>0$, the first two arguments apply for large $n$
with the same $p_m/4$ bounds at the indicated heights. Indeed for $m>n$
use $\sinh(3k_m/4)\ge 4 k_m^2/A$ eventually. For $m=n$ positivity extends
from the real compact interval to a strip of some height $h(b,A)>0$
by continuity. This height can shrink, but $2/p_m$ for all $m<n$ eventually
fits. These statements are uniform for $b$ in a compact set at fixed $A$.

For an incident index $l$ let $U$ solve on the fixed right part, with
Dirichlet condition off the new cut and trace $g$ on the cut,

$$
 \int(\nabla U\cdot\nabla\bar V-z U\bar V)
             +\sum_m T_m g_m\bar V_m=\bar V_l .                 \tag{5}
$$

Here $V_m$ denotes a trace coefficient. The trace has
$\sum m |g_m|^2<\infty$ by the zero-extension $H^{1/2}_{00}(Y)$ trace
characterization, equivalently by odd reflection and sine series. For
fixed $z$, $T_m=m+O_z(1/m)$ locally uniformly in the stated strip, by the
exponential formulas for the two trigonometric functions. Replacing
$-z,T_m$ by $1,m$ gives a coercive form. The difference is compact by
interior compactness and norm truncation of the diagonal difference.
Testing (5) by $U$ gives, with $G_l(w;r)=g_l$,

$$
       A\|U\|^2+\sum D_m|g_m|^2=\operatorname{Im}G_l,\qquad
       |G_l|\le 1/D_l.                                         \tag{6}
$$

The same identity without the source proves uniqueness, hence invertibility
by Fredholm theory. The subtracted forms are locally uniform limits of
holomorphic forms, so the inverse is holomorphic inside and continuous on
the base. In particular the imaginary part is nonnegative harmonic.

At real lengths (5) simply eliminates the left rectangle from the
resolvent applied to $e_l\delta_{x=-r}$. The source is in the form dual.
Testing the full solution or expanding in an orthonormal eigenbasis gives

$$
 \operatorname{Im}G_l(L-r;r)
     =\sum_j\frac{A\,|f_{jl}(-r)|^2}{(E_j-n^2-b)^2+A^2}.         \tag{7}
$$

In particular the sum of squared coefficients over the closed window of
radius $A$ is at most $2A\operatorname{Im}G_l$. These formulas count every
basis vector. Measurability follows, for example, by identifying the forms
by a smooth change of length supported inside the straight part, using
spectral projections and pointwise approximation of interval indicators.
All sums of nonnegative terms can be integrated by Tonelli.

## 3. Summing the channels

For $m<n$ use upper half disks centered on the real interval $RI-r$
with radii $\rho_m=2/p_m$. Their poles at height $\rho_m/2$ have
$\operatorname{Im}G_m\le4/p_m$. On the middle half of a diameter, harmonic
measure at that pole has density at least $1/(2\pi\rho_m)$. In coordinates
centered at the disk center the density is

$$
 \frac1\pi\left(\frac{\rho_m/2}{x^2+\rho_m^2/4}
              -\frac{2\rho_m}{x^2+4\rho_m^2}\right)
$$

by inversion in the circle and reflection in the diameter. Nonnegativity
allows the rest of the boundary to be discarded. Cover the interval by
at most $1+R|I|/\rho_m$ pieces of length at most $\rho_m$, using their
midpoints. The bounds in §2 apply throughout each disk. It follows that

$$
 \int_I\operatorname{Im}G_m(Rt-r;r)\,dt
               \le C\left(\frac{|I|}{p_m}+\frac1{p_m^2}\right). \tag{8}
$$

For $b=0$ use $p_m^2\ge n(n-m)$. For fixed $b$ this holds with factor
$1/2$ eventually. The sums of the reciprocals of $p_m$ and $p_m^2$ are
therefore at most $C$ and $C(1+\log n)/n$, respectively, by integral comparison.

For (1) set $b=0$, $A=\max(1,a)$. Equations (7)–(8) already give the
required bound for the part of (3) below $n$. For index $n$ use the real
bound in (6) to get $O(\sqrt A)$ per parameter per unit length.
For $m>n$ put $\Delta=m^2-n^2$. At $r=0$, (6)–(7) give
$\sum_{\rm window}|f_{jm}(0)|^2\le 8A/p_m=16 k_m$, and $k_m\le2\sqrt\Delta$.
In the rectangle the ratio to the value at zero is

$$
 \frac{e^{-\kappa r}\mp e^{-\kappa(2L-r)}}{1\mp e^{-2\kappa L}},
 \qquad \kappa=\sqrt{m^2-E_j}\ge\sqrt\Delta/2 ,
$$

with minus for $D$ and plus for $N$. Its modulus is at most $4e^{-\kappa r}$.
Thus the integral from $1/\sqrt n$ to $d$ after summing the window is
$O(e^{-\sqrt{\Delta/n}})$ per closed channel. Since
$\sum_{j\ge1}e^{-\sqrt j}\le\int_0^\infty e^{-\sqrt x}\,dx=2$, their total
is $O(1)$ pointwise in $t$. This is where the distance of the observation
strip from the junction matters. Sum (3) over the two orthonormal lists
to obtain (1).

For later use let $P_{j,<}$ and $P_{j,=}$ be the squared rectangular norms
of the modes $m<n$ and $m=n$ of a normalized half-domain eigenfunction.
For the lower modes alone the estimate is proportional to the half-width
even below unit width. For fixed $b\in\mathbb R$, $A>0$, all $n\ge n_0(b,A)$,

$$
 \int_I\sum_{|E_j-n^2-b|\le A} P_{j,<}\,dt
     \le C A\left(|I|+\frac{1+\log n}{n}\right).               \tag{9}
$$

In fact integrate (8) just over the fixed cell in §2 and use its
oscillatory comparison and (7). The constant $C$ is absolute, including
as $A\downarrow0$ after taking the large $n$ limit. Both sectors are
included here and below unless specified.

**Uniformity for general centers.** Take $b=\lambda-n^2$ with
$|\sqrt\lambda-n|\le1/2$ and $A=\max(1,a)\le\sqrt n$. For $m<n$ now
$p_m^2\ge n(n-m)/2$ for all large $n$ and for $m>n$ one has
$k_m^2\ge m^2-\lambda\ge n(m-n)$.
The same proofs work for these channels with
$\Delta=m^2-\lambda$ on the closed side. For clarity, positivity in
the half disks also requires checking $m=n$. Write $p=p_n,k=k_n$.
If $k\ge16$, the evanescent estimate of §2 gives $D_n\ge p/4$.
If $p\ge16$, the propagating estimate $D_n\ge(p/2)\tanh v$ follows
directly from $v\ge3k/8$, without an upper bound on $k$. On real lengths
this is bounded below absolutely because $pk=A/2\ge1/2$ and
$\tanh v\ge c\min(v,1)$. When both are at most 16 use positivity on
the compact real base with $pk\ge1/2$ and continue to a uniform positive
height, sufficient for (8) for large $n$. Thus the central channel costs
$O(A)$ on the observation strip except possibly when $k\ge16$ and $p<1$.
In this last case $\lambda+A-n^2=p^2-k^2+2pk\le-k^2/2$, so the bound
$16k$ on the summed squared interface values integrates to $O(1)$ by
hyperbolic decay with $\kappa\ge k/2$. This proves the stated extension
of (1).

## 4. Parameter sets and the role of the error scale

For $1\le t\le u\le2$, Minkowski addition of a radius-$R$ disk to the
central segment gives the inclusions
$S_t\subset S_u\subset (u/t)S_t$. Therefore

$$
       (t/u)^2 E_j(t)\le E_j(u)\le E_j(t).                    \tag{10}
$$

Counts of closed windows are upper semicontinuous, since for fixed $n,a$
only finitely many indices can contribute by comparison with $S_2$.

For any preassigned sequence of distinct centers, Fatou on every interval
in (1) and differentiation of integrals give the claimed almost-everywhere
bound for a fixed $a$. For $a=1,2,4,\ldots$ intersect the good sets and
round up to handle all widths. The set of parameters with infinitely many
counts at most a given integer is a $G_\delta$ by upper semicontinuity.
This proves the category assertion as well. Applying the same Fatou
argument to initial-segment averages gives, almost everywhere, upper
density at least $1/2$ of indices with count at most $2K\max(1,a)$ for
each fixed $a$ (use the liminf of the averages).

To see the finer bound, use dyadic cells of length $r_k=n_k^{-2}$,
$n_k=2^{3^k}$. A cell that meets $\{C_t(n_k,a)>M\}$ lies entirely
in $\{C_t(n_k,a+8)>M\}$ for all sufficiently large $k$ at fixed $a$.
Indeed (10) moves each energy in the original window by at most
$(2r_k+r_k^2)(n_k^2+a)\le8$. Boundary points can be assigned by half-open
cells, closing them for covers. Within any parent at level $k-1$ the
proportion of these marked children is bounded by

$$
 q=\frac{C_1\max(1,a)}{M},
$$

by (1) at $a+8$, since $(1+\log n_k)/(n_k r_{k-1})\to0$.
No independence of eigenvalues or of events is used.

Begin after a fixed sufficiently large level $k_0$. Over the next $l$ levels
the set marked at all members of any specified list of $j$ levels has
length at most $q^j$ by conditioning on parent cells. Thus the points
marked at least $l/2$ times are covered by at most
$r_{k_0+l}^{-1}2^l q^{l/2}$ last-level cells if $q<1$. The $g_\beta$ cost
is at most a constant depending on the starting level and $\beta$ times
$(2\sqrt q\,3^\beta)^l$. Choose $M$ a sufficiently large multiple of
$\max(1,a)$ to make the base strictly below one. Summing from arbitrarily
late levels proves the limsup set has zero gauge measure. Rounding widths
as above proves Theorem 2. The same proof works with the first center
chosen later. Its use of the specific growth of $n_k$ is separate from the
arbitrary-subsequence assertion of Theorem 1.

For the overlap consequence choose a unit horizontal cutoff
$\chi\in C_c^\infty((-R,R))$ and $a>\|\chi''\|_2$.
The residual of $\chi e_n$ has norm $\|\chi''\|_2$. Whenever the count is
at most $M$, some unit eigenfunction in the window has squared overlap
at least $(1-\|\chi''\|_2^2/a^2)/M$ by the spectral theorem.

## 5. When the lower channels have small mass

The rest of the paper refines (1). Use an eigenbasis of definite reflection
parities in both axes. For every finite $B_0$ and every $\epsilon>0$ there
exist $\gamma>0,N$ such that

$$
 |E_j-n^2|\le B_0,\quad n\ge N,\quad P_{j,<}<\gamma
           \quad\Longrightarrow\quad P_{j,=}\ge1-\epsilon.     \tag{11}
$$

Here is the proof, including the issue of mass on the junction scale.
Suppose instead that $P_{j,<}\to0$ and $1-P_{j,=}\ge\epsilon$ along a
sequence. Write $h=1/n$. The threshold coefficient and its first two
derivatives are uniformly bounded by the fixed-parameter ODE and its
$L^2$ bound. Put $\delta=h^{1/4}$. Remove from the eigenfunction
$\chi(x/\delta)f_n(x)e_n(y)$, where $\chi=0$ on $[-1,\infty)$ and
$\chi=1$ on $(-\infty,-2]$. The subtracted term is zero in the cap.
The remaining norm is bounded below by $\sqrt\epsilon$ by orthogonality.
The new scaled residual for $-h^2\Delta-1$ is
$O(h^2(1+\delta^{-2}))=o(h)$. All surviving threshold mass on the
rectangle is $O(\delta)$.

For $m=n+j>n$ the hyperbolic formula in §3 and normalization give

$$
 f_m(x)=a_m(e^{\kappa_m x}\mp e^{-\kappa_m(2L+x)}),\quad
 |a_m|\le C\sqrt{\kappa_m}\|f_m\|,\quad
 \kappa_m=\sqrt{m^2-E},\quad \kappa_m\sqrt h\ge c\sqrt j.       \tag{12}
$$

The coefficient bound follows by integrating on $[-1/\kappa_m,0]$,
where the reflected term is exponentially small. Thus total squared mass
of these modes for $x<-K\sqrt h$ is at most $Ce^{-cK}$. Cut the remainder
off smoothly to zero near $x=-d$, leaving $x\ge-d/2$ unchanged, and
normalize. The transition strip has $o(1)$ mass even after slight
enlargement. Testing its equation against a squared cutoff times the
field shows $o(1)$ scaled gradient norm there. This second cutoff costs
$o(h)$ in residual. Denote the resulting unit field by $w_h$. It satisfies
the hypotheses of Appendix A, including its left-tail condition. That
appendix forces a nonzero weak limit in at least one of the two demodulated
waves at scale $\sqrt h$. Appendix B rules it out using (12). This proves
(11) for both end conditions. In particular (11) concerns the whole
rectangular coefficient, excluding both cap mass and evanescent mass.

## 6. The threshold trace

Here we use precisely the following input from G. Attach the **infinite**
strip $(-\infty,0)\times Y$ to $D_+$ with Dirichlet walls. For
$z=n^2+i$, solve the resolvent equation with source $e_n\delta_{x=0}$.
If $g^\infty$ is its trace at zero, then $g_n^\infty\to0$. This is
the sole special external estimate in this refinement. The geometry,
normalization and complex shift are those of G. We give the transfer
because both end conditions are essential for full counts.

The infinite strip corresponds in (5) at $r=0$ to $T_m^\infty=-iq_m$ by
decay toward $-\infty$. Its energy identity gives
$\sum p_m|g_m^\infty|^2\le\operatorname{Im}g_n^\infty$. For fixed interior
$w$ in the strip of §2, $\operatorname{Im}(q_m w)\ge c_w(p_m+k_m)$.
Hence in either sector

$$
 |T_m+iq_m|\le C_w|q_m|e^{-c_w(p_m+k_m)}\quad(m\ne n),
 \qquad |T_n+iq_n|\le C_w .
$$

Use the two solutions as conjugate tests for each other, subtract the
bilinear identities and take absolute values. This bounds
$|G_n(w;0)-g_n^\infty|$ by $\sum_m |T_m+iq_m||g_m g_m^\infty|$.
The $n$ term tends to zero by (6). For the rest, $D_m\ge p_m/4$
eventually, $1/p_m=2k_m$, and $p_m+k_m\ge\sqrt n$.
Weighted Cauchy–Schwarz and (6) give $o(1)$. Thus $G_n(w;0)\to0$.
Use a fixed finite covering by the half disks of §3 with radii $1/8$ and
poles of height $1/16$. Positivity and (7) give

$$
 H_n(t):=\sum_{B=D,N}\operatorname{Im}G_n^B(Rt;0),\qquad
          \int_1^2 H_n(t)\,dt\longrightarrow0,\qquad
 \sum_{|E_j-n^2|\le B_0}|f_{jn}(0)|^2\le(1+B_0^2)H_n(t).        \tag{13}
$$

In the half rectangle let $\phi_k(x)$ be the normalized eigenfunctions of
$-\partial_x^2$ with condition $B$ at $-L$ and Dirichlet at zero. They
have eigenvalues $\nu_k(t)$, with even $k$ for $D$ and odd $k$ for $N$.
Use $v_k=\phi_k e_n$ extended by zero. The appropriate parity sector is
understood. For $s_j=E_j-n^2$, integration by parts gives

$$
 (s_j-\nu_k)\langle u_j,v_k\rangle=\phi_k'(0)\overline{f_{jn}(0)},
 \qquad |\phi_k'(0)|^2=2\nu_k/L.                               \tag{14}
$$

The pairing is conjugate-linear in its first slot. Parseval on the rectangle
sums the squared overlaps over $k$ to $P_{j,=}$. For a fixed bounded closed
energy interval $J$ and $0<\eta\le1$, let
$K_t(J)=\#\{k\ge1:\nu_k(t)\in J\}$ and let $J^{+\eta}$ be its closed
$\eta$-enlargement, $J^{-\eta}$ its closed inner interval trimmed by
$\eta$ at both ends (empty if too short). Then uniformly in $t$,

$$
 \begin{split}
 \sum_{s_j\in J}P_{j,=}&\le K_t(J^{+\eta})+C_{J,\eta}H_n(t),\\
 \#\{j:s_j\in J\}&\ge K_t(J^{-\eta})-C_{J,\eta}H_n(t).
 \end{split}                                                   \tag{15}
$$

For the first line use Bessel for the nearby $k$ and (14) for the others.
The squared derivative divided by the squared gap is $O(k^{-2})$ for
large $k$ and bounded on the remaining separated terms. For the second,
for each included $k$ the squared projection loss outside $J$ is controlled
by (7) at the threshold and (14), using
$(1+s_j^2)/(s_j-\nu_k)^2\le C_{J,\eta}$ there. Sum over the orthonormal
$v_k$. All these estimates apply to intervals depending on $t$ in a fixed
compact range with the same positive gap.

## 7. Identifying the limiting measure

By (11), for any $0<\epsilon<1$ and $s_j$ in a fixed compact range,

$$
             1\le (1-\epsilon)^{-1}P_{j,=}+\gamma^{-1}P_{j,<}. \tag{16}
$$

For $\epsilon=1/2$ one may use an **absolute** $\gamma$ for the part away
from the ladder by the following observation. In proving (11), if the
parameters $B_0$ vary through arbitrarily large fixed values, uniformity of
$\gamma$ is needed only in the sense that $N$ may depend on $B_0$. If
it failed, take $P_{j,<}<1/i$, $1-P_{j,=}>1/2$ with $|s_j|\le B_i$ for
arbitrarily large $n$ at each fixed $i$. Choose $n$ so large that
$B_i/n\le1/i$, that the threshold mass left after the first cutoff is
$\le1/i$, and that the scaled residual divided by $h$ is $\le1/i$ globally. This is possible by the fixed-$B_i$ bounds in §5. Formula
(12) and its fixed-$j$ limits in Appendix B only need $s_j/n\to0$.
The same contradiction applies. This supplies the stated uniformity.

The local bound (1) gives vague subsequential compactness by exhaustion.
For an interval $I$ and a bounded nondegenerate interval $J$, (9), (13),
(15), (16) give in the limit, first allowing fixed $\eta$, then letting it
decrease to zero,

$$
 \Lambda(I\times J)\le \mu(I\times J)
 \le (1-\epsilon)^{-1}\Lambda(I\times J)
             +C\gamma^{-1}|I||J|.                               \tag{17}
$$

To justify the passage, first take closed rectangles with $\mu$-null
relative boundary. There are dense endpoint choices by local finiteness.
The ladder graphs have zero measure at each fixed energy or fixed parameter,
since each $\nu_k$ is strictly monotone. The inequalities extend as measure
inequalities by partitions on these dense grids and regularity, working in
each bounded energy range. In particular $\mu\ge\Lambda$, and off the union
of graphs the upper bound at $\epsilon=1/2$ is an absolute multiple of
Lebesgue measure. On the union of graphs the product measure vanishes.
Letting $\epsilon\downarrow0$ there forces equality with $\Lambda$.

For the lower bound on the remaining density one needs only (10) and
the leading Weyl law. Write $\alpha(t)=|S_t|/(4\pi)$, so
$\alpha'(t)=\pi/4$. For any finite interval $J$ and $1\le u<v\le2$,

$$
 \int_u^v\sum_{s_j\in J}\frac{-E_j'(t)}{n^2}\,dt
 =\int_J\frac{N_v(n^2+s)-N_u(n^2+s)}{n^2}\,ds
 \longrightarrow |J|(\alpha(v)-\alpha(u)).                    \tag{18}
$$

Here $N_t$ counts energies up to its argument. The identity follows by
integrating the clipped absolutely continuous monotone eigenvalues and
then summing. Endpoints do not affect the integral, even on level sets
where the derivative vanishes a.e. The Weyl convergence at fixed $u,v$
is uniform for bounded $s$ by squeezing. Equation (10) gives
$0\le-E_j'(t)\le 2E_j(t)/t$ a.e. Hence as measures
$(\pi/4)\,dt\,ds\le(2/t)\mu$ by passage on continuity rectangles.
Off the graphs this says $F\ge \pi t/8$ a.e., completing (2).
The small-window assertion follows from subsequential compactness and
the absence of any ladder graph in the indicated closed window. Choose
$0<a_*<1/4$ so that $2K_2a_*<1$. Fatou on every parameter interval
followed by differentiation bounds the liminf by a number strictly below
one a.e. Since counts are nonnegative integers, this proves the fixed-width
empty-window consequence.

## 8. Isolating individual eigenfunctions

Use the finitely many curves $b(t)=0,\nu_1(t),\ldots,\nu_i(t)$ at stage $i$
and set $r_i=2^{-i}$. For any one of these curves and fixed $i$, partition
$[1,2]$ into finitely many intervals of oscillation $\le r_i$ for $b$.
Use (9) with center a value of the curve on each piece and radius $2r_i$.
The sum of the lengths is one. The error disappears as $n\to\infty$
at fixed partition. Thus

$$
 \limsup_n\int_1^2\sum_{|s_j-b(t)|\le r_i}P_{j,<}\,dt\le C r_i
$$

with absolute $C$. By (13) choose increasing $n_i$ so the sum of these
integrals over the $i+1$ curves is at most $(C+1)(i+1)r_i$ and
$\int H_{n_i}\le 2^{-4i}$. They may be taken from any prescribed infinite
set. By summability, a.e. in $t$ the indicated lower-channel sums tend to
zero and $r_i^{-2}H_{n_i}(t)\to0$. Fix such a $t$.

For fixed $k$ the squared projection loss of $v_k$ outside its moving
window is at most $C_k r_i^{-2}H_{n_i}(t)$ by (14). Hence it tends to zero.
For either this window or the one about zero, (11) shows that every unit
vector of the chosen parity eigenbasis counted in it has $P_{j,=}=1-o(1)$
uniformly among those vectors. In (15) take a fixed enlargement $1/16$.
The first line has uniform error $o(1)$ for each fixed curve, since its
energy range is bounded. The enlarged window eventually contains just
the corresponding ladder level, or none about zero, since $\nu_1\ge1/4$
and consecutive gaps are at least $3/4$. This gives count at most one,
or zero respectively. The nonzero projection proves existence in the
first case. Its norm tends to one, proving the claimed norm convergence
by choosing the sign. Reflection restores the full stadium. This finishes
Theorem 3.

## Appendix A. Cap observation at the square-root scale

We give details of the angular argument to make explicit the analytic
scope of the proof. The strategy of locating the horizontal direction,
testing a flattened boundary, and separating signs is due to O.
Here we work at Weyl parameter one on the dilated line throughout the
angular transport step. This avoids a long-time or a critical symbol
class Egorov theorem.

### A1. Localization and waves

Work on the right cap with an adjacent fixed length $d$. Consider a
sequence $h\downarrow0$ of unit Dirichlet fields $w=w_h$ vanishing near
the left end, satisfying

$$
 \|(-h^2\Delta-1)w\|=o(h),\qquad
 \lim_{K\to\infty}\limsup_{h\downarrow0}
       \int_{x<-K\sqrt h}|w|^2=0.                               \tag{19}
$$

We prove that some subsequence has a **nonzero** weak limit for at least
one of

$$
 h^{1/4}e^{-i\sigma y/h}w(\sqrt h X,y),\qquad \sigma=\pm1,        \tag{20}
$$

on $\mathbb R_X\times(-R,R)$, with zero extension in $X$. Local regularity
at the wall is $H^2$ by the $C^{1,1}$ Dirichlet estimate. Smooth fixed
multipliers $Z\cdot\nabla+\operatorname{div} Z/2$ give by integration by parts

$$
 \int_{\partial} (Z\cdot\nu)|h\partial_\nu w|^2
 =2\operatorname{Re}\int\sum_{ij}\partial_iZ_j
       (h\partial_i\bar w)(h\partial_j w)+o(1).                 \tag{21}
$$

Indeed $\|h\nabla w\|^2=1+o(1)$, the residual costs $o(h)O(h^{-1})$,
and the divergence correction of order $h^2$ is negligible. Scaled
energy and mass tested by any fixed smooth weight differ by $o(1)$ by
testing the equation. Taking $Z=(1,0)$ gives vanishing $\nu_x$-weighted
arc flux. With $Z=(x,0)$ get $\|h\partial_xw\|\to0$.
Taking $Z=(0,\chi(x)y)$ with $\chi$ supported away from zero on the cap
then excludes vertical energy there since $\nu_x=x/R$ on the arc.
By (19) all mass and energy consequently approach $x=0$.
The total scaled boundary flux is bounded by (21) with $Z=(x,y)$ since
its normal component is $R$ on the walls in question. A vertical field
$(0,f(y))$ with nonnegative derivative, derivative one near $|y|\ge R-2\delta$
and $|f|\le C\delta$, now gives

$$
 \limsup_h\int_{|y|>R-\delta}(|w|^2+|h\nabla w|^2)\le C\delta.  \tag{22}
$$

For the mass bound use a smooth majorant in the doubled collar and take
$h\to0$ first.

Use $D_x=-i\partial_x$. On any compact interior $y$ interval containing
zero, cut off $x$ near zero inside the domain, extending to the line.
The new residual is $o(h)$ since the cutoff derivatives are away from
the concentration. Smoothly cut the horizontal frequency to
$|hD_x|\le1/2$, retaining a neighborhood of zero. This loses $o(1)$ in
norm by the horizontal energy bound, and $o(1)$ in scaled vertical
derivative on smaller intervals by testing the omitted part's equation.
With $Q(\xi)=\sqrt{1-\xi^2}$ on this band, the half sums of the result
$v$ and $\sigma Q(hD_x)^{-1}hD_y v$ satisfy
$(hD_y-\sigma Q(hD_x))v_\sigma=o(h)$. The variation-of-constants formula
for the unitary groups gives in interior spacetime $L^2$

$$
 w=w_++w_-+o(1),\quad hD_yw=w_+-w_-+o(1),\qquad
 w_\sigma=e^{i\sigma y Q(hD_x)/h}f_{\sigma,h}.                 \tag{23}
$$

The initial norms are bounded by the spacetime bounds and unitarity.
Constructions on nested intervals have initial values differing by
$o(1)$ from the common construction near zero, by the same argument.
The data concentrate at $hD_x=0$ since the band projectors commute
with the groups and the preceding argument works with arbitrarily small
bands. Hence $Q$ acts as $1+o(1)$ on the waves as used in (23).

Against any uniformly bounded horizontal multiplication independent of
$y$, after a smooth compact interior $y$ integration, the cross term is
$o(1)$ by integrating $hD_y$ by parts and using
$(hD_y-\sigma)w_\sigma=o(1)$. This gives the left-tail bound (19) for
each wave on compact intervals, concentration at $x=0$ in spacetime, and
$2R\sum_\sigma\|f_{\sigma,h}\|^2\to1$ by (22).

Dilate to $X=x/\sqrt h$ by the unitary scaling in (20) and strip the scalar
oscillations from each wave. The resulting functions are

$$
 F_{\sigma,h}(y)=e^{i\sigma y(Q_h-1)/h}F_{\sigma,h}(0),
 \qquad Q_h=\sqrt{1-hD_X^2}\quad (|\sqrt h D_X|\le1/2).
$$

On fixed vectors the band-projected groups converge strongly by Fourier
transformation to $e^{-i\sigma yD_X^2/2}$. Pass to weak limits at zero.
At every fixed $y$ the weak limits are therefore
$F_\sigma(y)=e^{-i\sigma yD_X^2/2}F_\sigma(0)$. They are also the weak
limits in (20) because the other sign disappears by integration by parts
in $y$ as above. These assertions first hold on compact interior intervals,
then on the full open strip by density and boundedness.

### A2. Transport at infinity on the dilated phase plane

Suppose both weak limits are zero. For a smooth function $a$ on the
direction circle, let $A_a$ be its Weyl operator at parameter one,
using its degree-zero extension in $(X,P)$ cut off smoothly to zero in
the unit disk and unchanged outside radius two. Our convention has kernel
$(2\pi)^{-1}\int e^{i(X-X')P}a((X+X')/2,P)\,dP$ with the cutoff understood.
Changing a symbol on a compact set by a smooth function makes only a
Hilbert–Schmidt difference. These operators are bounded by the
Calderón–Vaillancourt theorem. Their expectations on bounded weakly null
vectors can equally be computed, up to $o(1)$, by integrating the angular
function against

$$
 \frac1{2\pi}|\langle \pi^{-1/4}e^{-(\,\cdot-X)^2/2+iP(\cdot)},F\rangle|^2
       \,dX\,dP.                                               \tag{24}
$$

Indeed integration of the kernels gives Weyl quantization of the symbol
convolved with $\pi^{-1}e^{-|z|^2}$ on the phase plane. The symbol
difference and all its derivatives vanish at infinity by the positive
order derivative decay $O(\langle z\rangle^{-j})$, $j\ge1$. It gives a
compact operator by cutoff, the operator norm bound and Hilbert–Schmidt
approximation. The bounded disks themselves have $o(1)$ mass by weak
nullity and dominated convergence. Plancherel gives total mass $\|F\|^2$
and the position marginal is the Gaussian smoothing of $|F|^2$.

Pass to a subsequence on which the angular pushforwards at $y=0$ tend
weakly to measures $\mu_\sigma$ on the circle. At time $y$ the limiting
expectation is

$$
      \int a(X+\sigma yP,P)\,d\mu_\sigma(X,P),                 \tag{25}
$$

where degree zero is understood. Here is a direct verification. Let $\Pi$
project onto the indicated band and let $A=A_a$. The commutator
$i[D_X^2,A]$ is exactly the Weyl operator with symbol $2P\partial_X a$
including differentiation of the cutoff. It is bounded by the same
operator norm theorem. On the band, $B_h=\Pi[Q_h,A]\Pi/h$ (with
compression of $A$) satisfies

$$
         Q_hB_h+B_hQ_h=-\Pi[D_X^2,A]\Pi .
$$

The solution has uniformly bounded norm by integration of
$e^{-sQ_h}(-\Pi[D_X^2,A]\Pi)e^{-sQ_h}$ from zero to infinity, since
$Q_h\ge\sqrt3/2$ there. Taking expectations, each outer $Q_h$ can be
replaced by one at cost $o(1)$ since $(Q_h-1)F_{\sigma,h}=o(1)$ uniformly.
The derivative of the expectation for the group is thus the expectation
of $\sigma i[D_X^2,A]/2$ up to $o(1)$. To integrate up to time $y$, use at
time $\tau$ the test $a(X+\sigma(y-\tau)P,P)$ cut off at the origin.
Its time derivative cancels the transport term except for a compactly
supported symbol. The bounds are uniform on bounded time intervals,
and compact errors integrate to $o(1)$ by pointwise weak nullity.
This proves (25). The projected commutator calculation can first be
made on band-limited smooth data and extended by boundedness.

By (19), (23) and the position marginal in (24), (25) forces

$$
                 \operatorname{supp}\mu_\sigma
                        \subset\{X\ge R|P|\}.                  \tag{26}
$$

In detail, a direction sector strictly in $X<0$ outside radius $K$
has $X<-cK$ for some $c>0$. Integrate against a nonnegative interior
time cutoff, use the left-tail bound and the Gaussian tail, and let
$K\to\infty$. Disks disappear first with $h\to0$. By continuity of
the transported angular tests, $X+\sigma yP\ge0$ on the support for
every $|y|<R$. This is (26).

### A3. Flux near a curved wall

On $x>0$ use $s=X^2/2=x^2/(2h)$, $y=bY$, $b=(1-2hs/R^2)^{1/2}$.
Restrict to $hs<s_0<R^2/4$. With $J=b\sqrt{h/(2s)}$, $V=J^{1/2}w$,
$D_s=-i\partial_s$, $D=hD_Y$, $\alpha=(R^2-2hs)^{-1}$,
$j=(\log J)'/2$ (prime in $s$), the scaled energy is

$$
 \int 2hs\,|(D_s+\alpha YD+ij)V|^2+b^{-2}|DV|^2\,ds\,dY .      \tag{27}
$$

This follows from $\partial_x=(x/h)(\partial_s+h\alpha Y\partial_Y)$
at fixed $y$. Choose $\chi_h(s)=\chi_1(s)\chi_0(hs)$, with smooth
$\chi_1$ zero on $s\le1$, one on $s\ge2$, and $\chi_0$ one near zero
and supported inside the upper patch limit. For real
$\phi\in C_c^\infty(\mathbb R)$ take the bounded self-adjoint operator
$A=\chi_h\phi(D_s)\chi_h$ on the full line. For a top collar let
$\eta(Y)$ rise smoothly from zero to one between $R-2\delta$ and
$R-\delta$, $|\eta'|\le C/\delta$. The reversed construction at the bottom
is also used. We claim

$$
 \limsup_h\left|\int\eta'(Y)\operatorname{Re}\langle AV,DV\rangle_s\,dY\right|
                   \le C_\phi\delta.                          \tag{28}
$$

Use $\eta AV$ as form test in (27), which respects Dirichlet conditions,
take imaginary parts and divide by $h$. The residual costs $o(1)$.
The derivative on $\eta$ gives the indicated current with $DV$ replaced by
$2hs\alpha YD_sV+(b^{-2}+2hs\alpha^2Y^2)DV$. The difference vanishes in
the pairing for fixed $\delta$, since $DV$ concentrates at $hs=0$ and
$\sqrt{hs}D_sV$ is bounded on $s\ge1$ by (27) and $j=O(1/s)$.
In fact $hsD_sV\to0$ by energy concentration there.

For clarity the remaining imaginary parts are bounded after division by $h$
by $C_\phi$ times the integral of $|V|^2+|DV|^2$ in this collar and patch.
To see this, expand (27). The scalar potential
$\partial_s(2hsj)+h\partial_Y(2hs\alpha Yj)+2hsj^2$ is $O(h)$ on $s\ge1$.
For the other terms move outer vertical derivatives into the form pairing.
Use the commutators of $A$ with $D_s(2hs)D_s$, $(2hs\alpha)D_s$ and its
adjoint, and $b^{-2}+2hs\alpha^2Y^2$. Their norms are $O(h)$.
Indeed the kernel is $\chi_h(s)K(s-s')\chi_h(s')$, $K$ the inverse
Fourier kernel of $\phi$. Moving right derivatives to this kernel, the
highest derivatives on $K$ have coefficient differences $O(h|s-s'|)$.
Coefficient derivatives cost $O(h)$, and the cutoff terms use bounded
$s\chi_h'$, $s\chi_h''$, $\chi_h'$. Each kernel is bounded by
$Ch(1+|s-s'|)^{-2}$, which suffices by the integral norm test.
This proves the asserted bound. Its limsup is $O(\delta)$ by (22) and
concentration at $hs=0$ where $b\to1$. This proves (28).

### A4. Pulling the flux back to the waves

In the support of $\eta'$ insert (23), using $DV=b hD_yw$ with the
unitary Jacobian understood. The factors $b$ tend to one on the mass.
The cross terms cancel in the real part by self-adjointness. For each
sign the limit of the unsigned expectation in (28) is

$$
 \int \eta'(y)\int
       \Phi_{\sigma,y}(X+\sigma yP,P)\,d\mu_\sigma\,dy,\qquad
 \Phi_{\sigma,y}(X,P)=
 \begin{cases}
 \phi(P/X-\sigma y/R^2),& X>0,\\
 0,& X\le0.
 \end{cases}                                                  \tag{29}
$$

This is smooth on the circle by compact frequency support. We verify
the change of variables to address the nonuniform physical scale.

In the kernel pairing take $y=b(s)Y$ at the first point. For
$t'=s-s'$ bounded the second height is $y'=yb(s')/b(s)$ and
$(y'-y)/h=yt'/R^2+o(1)$ on the concentrating mass. After the scalar
phase has been removed the two heights can be identified at cost $o(1)$
in the integrated pairing. Indeed the fundamental theorem of calculus
on the segment gives a bound $C_M\|(hD_y-\sigma)w_\sigma\|$ on a slightly
larger interior interval for $|t'|\le M$, using the bounded height
Jacobians and translation in $s$ with the unitary horizontal weight.
The phase error is $O_M(hs+hs')$ and tends to zero there by concentration.
The same applies to the remaining $b$ factors and the argument of
$\eta'$. Terms with $|t'|>M$ are bounded by
$C_\delta\int_{|t'|>M}|K(t')|\,dt'$ by Cauchy–Schwarz.
The outer cutoff $\chi_0(hs)$ can now be removed in the wave expectation
by concentration in spacetime.

At a common $y$ the kernel on the dilated horizontal line is thus, for
$X,X'>0$ and zero otherwise,

$$
 \sqrt{XX'}\,\chi_1(X^2/2)\chi_1(X'^2/2)
           K(MZ)e^{i\sigma yMZ/R^2},
 \quad M=(X+X')/2,\quad Z=X-X'.
$$

The Weyl kernel for $\Phi_{\sigma,y}$ cut off by $\chi_1(X^2/2)^2$
on $X>0$ has the same expression with amplitude
$1_{M>0}M\chi_1(M^2/2)^2$. Their difference is Hilbert–Schmidt.
For bounded $M$ both vanish for small enough $M$ and the tails are
square integrable by rapid decay. For large $M$ and $|Z|\le M$ the
amplitude error is $O(Z^2/M)$ by the square root formula, and for
$|Z|>M$ it is $O(M)$. Squaring and substituting $u=MZ$ gives a convergent
integral in $M$ in both cases. The angular cutoff used here differs from
the radial one only on a bounded set on the support $|P|\le C X$.
Weak nullity, bounded convergence in $y$, and (25) now give (29).

Let $\delta\downarrow0$ in (28). At either $y_0=R,-R$ this gives
$\sum_\sigma\sigma\int\Phi_{\sigma,y_0}(X+\sigma y_0P,P)d\mu_\sigma=0$.
On (26), $X>0$ and the denominator $X+\sigma y_0P$ is nonnegative.
For strictly positive denominator the argument of $\phi$ is

$$
        \frac{P}{X+\sigma y_0P}-\frac{\sigma y_0}{R^2}
                =-\frac{\sigma y_0 X}{R^2(X+\sigma y_0P)} .
$$

The two signs occupy disjoint open half-lines. Nonnegative tests supported
in each half-line force each measure to be supported on the zero denominator.
The two ends impose incompatible zero denominators. This contradicts
$\sum\mu_\sigma(S^1)=1/(2R)$ and proves the nonzero-limit assertion.

### A5. Recovering the observation inequality

If O's estimate
$\int_{x>-d/2}|u|^2\le C\int_{-d<x<-c\sqrt h}|u|^2$
failed for homogeneous solutions $(-h^2\Delta-1)u=0$ with Dirichlet
walls, normalize the left side to one along a failing sequence. Cut off
near $-d$ as in §5. The transition lies strictly in the observed part,
so the squared-cutoff energy estimate gives (19) after normalization.
But now the limits in (20) vanish for $X<-c$ at every interior time by
continuity. Each is a free Schrödinger solution. A free solution supported
on that half-line complement at two distinct times is zero. Indeed the
free kernel at a positive time writes it, up to dilation and phases, as
the Fourier transform of a quadratically modulated initial datum. The
Fourier transform of a half-line supported $L^2$ function cannot vanish
on an open interval unless the function vanishes. After translation the
Fourier–Laplace transform is holomorphic in a half-plane with $L^2$
boundary convergence by Plancherel. Extending by zero across a zero
interval solves the Cauchy–Riemann equation distributionally there, hence
gives the zero analytic continuation. This contradicts A1–A4. The
estimate used in (3) follows, without requiring any condition at $-d$.

## Appendix B. Excluding a nonzero scaled return in §5

This implements the argument of J for the threshold-subtracted fields,
including the Neumann end sector. Pass to a subsequence fixing the parity
of $n$ and the $y$-reflection sign $\epsilon_y$. With the notation of A1,
$F_-(y)=\epsilon_y F_+(-y)$. The demodulated limits extend continuously
to the endpoints by their free evolution. They satisfy

$$
         F_-(R)=-(-1)^n e^{-iX_+^2/R}F_+(R),\qquad
                    X_+=\max(0,X).                            \tag{30}
$$

Indeed the scaled upper wall on any compact $X$ interval is
$b_h(X)=\sqrt{R^2-h X_+^2}$. Test the scaled equation against
$e^{iy/h}\psi_++e^{-iy/h}\psi_{-,h}$, where $\psi_+$ is smooth, compactly
supported in $X$ near the top in $y$, arbitrary at the top, and
$\psi_{-,h}=-e^{2ib_h/h}\psi_+$. This test vanishes on the wall. Since
$2(b_h-R)/h\to-X_+^2/R$ in local $W^{2,\infty}$, the amplitudes converge
through two weak derivatives in $L^2$ on the support. Transfer the operator
$-h\partial_X^2-h^2\partial_y^2-1$ to the test and divide by $h$.
The residual tends to zero. Using the zero extension and weak convergence
gives

$$
 \sum_{\sigma=\pm1}\int_{-R}^R
  \langle F_\sigma(y),(-\partial_X^2-2i\sigma\partial_y)
                        \psi_\sigma(y)\rangle\,dy=0.
$$

Integration by parts using the free equation leaves only the endpoint
pairings $\langle F_+(R),\psi_+(R)\rangle=\langle F_-(R),\psi_-(R)\rangle$,
giving (30) without interchanging a trace and a weak limit.

With $f=F_+(-R)$, $U=e^{-iR D_X^2}$, this is

$$
                   f=c e^{-iX_+^2/R}Uf,\qquad |c|=1.           \tag{31}
$$

Both endpoint states have exponentially decaying left tails. To verify
this, (12) bounds $h^{1/4}|a_{n+j}|\le C(1+j)^{1/2}$, absorbing the bounded
normalization factor. For any fixed compact interval in $X<-1$ the
spatial cutoff near $-d$ eventually equals one, and the threshold has
been subtracted except for a term vanishing in norm. The lower modes
vanish in norm by hypothesis. For every fixed $j$ the reflected exponential
vanishes, $\sqrt h\,\kappa_{n+j}\to\sqrt{2j}$, and after demodulation
only the positive frequency of the sine survives weakly. Diagonally
extract the coefficients. Thus on $X<-1$,

$$
       F_+(X,y)=\sum_{j\ge1} c_j e^{\sqrt{2j}X+ijy},
                \qquad |c_j|\le C(1+j)^{1/2}.
$$

The uniform tail majorant before passage is
$C\sum_j(1+j)^{1/2} e^{-c'\sqrt j |X|}$ there, since the reflected term
is no larger than the direct one in the rectangle. It is exponentially
decaying in $|X|$ and summable in $L^2$ on this half-line. The limit
series is continuous in $y$ in that norm, so the assertion extends to
the two endpoints.

For completeness, justify the momentum test on (31) before using it.
Write $g(X)=e^{iX^2/(4R)}f(X)$,
$H(X)=\widehat g(X/(2R))$ with the unitary Fourier transform of phase
$-iX\xi$. The free kernel gives $Uf=c_1e^{iX^2/(4R)}H$,
$|c_1|=(2R)^{-1/2}$. Hence $g,\widehat g$ have exponential left tails
and $\widehat H(\eta)=2R g(-2R\eta)$ has an exponential right tail.
On $X>0$, (31) gives $g=c_2e^{-iX^2/(2R)}H$.
In the pairing for $\int\chi(X/N)|g|^2$, take a smooth nonnegative
cutoff supported in $(1/2,3)$ equal to one on $[1,2]$ and substitute
this expression in the second slot. At exponential cost discard
$\xi<-bN$ from $g$ and $\eta>bN$ from $H$, where $b=1/(8R)$.
The remaining kernel has phase $(\eta-\xi)X-X^2/(2R)$ with derivative
of modulus at least $N/(4R)+(\xi+bN)+(bN-\eta)$. Scaling $X=Nz$
and integrating by parts $l$ times bounds it by

$$
          C_l N\{N[N+(\xi+bN)+(bN-\eta)]\}^{-l}.
$$

Its Hilbert–Schmidt norm is $O_l(N^{2-2l})$ for $l>1$ by integrating
over the two nonnegative offsets. Thus $g$ has all spatial moments by
dyadic summation, and all frequency moments by
$|\widehat g(X/(2R))|=\sqrt{2R}|g(X)|$. In particular $f\in H^1$ and
$Xf\in L^2$. Taking the expectation of $D_X$ in (31), the free part
preserves it while the phase changes it by
$-(2/R)\int X_+|Uf|^2$. Hence $Uf$ vanishes for positive $X$, reducing
(31) to $f=cUf$. The Fourier multiplier $e^{-iR\xi^2}$ has level
sets of measure zero. Thus $f=0$ and both limits vanish, contradicting
Appendix A. This completes (11).

## Appendix C. Checking the guide input of §6

For transparency we give a derivation of the lemma from G used for
Theorem 3. The rotation and two comparison solutions here are from G.
We use standard interior semiclassical defect-measure propagation for
locally bounded $L^2$ solutions with $o(h)$ scaled residual and ordinary
transverse Dirichlet reflection on a smooth boundary patch with local
scaled $H^1$ bounds. Only a normal impact strictly inside the arc is
needed. The precise local reflection argument is also given in
[G, §4, local verification](https://github.com/bochencs/pc7256-bunimovich-stadium-rectangle-scarring/blob/b2c10e98e66a5647dbaec6ee3356191acbb9a978/GUIDE-7256.md).
These propagation results, like the standard operator norm and trace
theorems above, are external background.

### C1. Resolvent and arc estimates

Drop the superscript $\infty$, write $u$ for the guide solution,
$Q=\operatorname{diag}(q_m)$, $P=\operatorname{Re} Q$ and use $z=n^2+i$.
The field on the left is $\sum_m g_m e^{-iq_m x}e_m(y)$, so its squared
norm is $\sum p_m|g_m|^2$. The whole squared norm equals
$\operatorname{Im}g_n$ by (6) with the strip restored. Since $p_n=1/\sqrt2$
this bounds both the norm and $|g_n|$ absolutely. The gradient norm is
$O(n)$ by the real part. The inward horizontal derivative on the right is
$d=-iQg-e_n$ by the jump condition. Local $H^2$ regularity on each side
follows by first subtracting the left-strip function
$e_n\sin(q_n x)/q_n$ cut off away from zero and extended by zero on the
right. This cancels the interface source.

Set $B=\int_{\rm arc}\nu_x|\partial_\nu u|^2$, $D=\|u_x\|_{D_+}$.
Multiplication on the cap by $2\partial_x\bar u$ and $2x\partial_x\bar u$,
taking real parts, gives

$$
 \begin{split}
 B&=\|d\|^2+\sum_m(n^2-m^2)|g_m|^2+O(D)
   =2\sum_m p_m^2|g_m|^2+O(1+D),\\
 2D^2+\sum k_m|g_m|^2&\le RB+O(1+D).
 \end{split}
$$

For the first line the diameter terms are
$\|d\|^2-\|g_y\|^2+n^2\|g\|^2$. For the second, the multiplier vanishes
there and the energy difference on the cap is
$-\operatorname{Re}\int d\bar g=-\sum k_m|g_m|^2+\operatorname{Re}g_n$.
The imaginary shift costs $O(D)$ in both. Since $p_m\le n+1$ these bounds
give $B+D^2=O(n)$. The multiplier $x^2(y\partial_y+1/2)$ similarly gives
$\|xu_y\|^2=O(n)$ on the cap. Indeed the arc weight is bounded by $C\nu_x$,
the mixed derivative is bounded by $C D\|xu_y\|$, and lower terms cost
$O(1+\|xu_y\|)$. Test by $x^2\bar u$ to conclude
$n^2\|xu\|^2=O(n)$ as well.

For $m>n$ put $\kappa=-iq_m$. Use $e^{-\kappa x}e_m$ in the bilinear
Green identity on the cap. The diameter contributes $2\kappa g_m$ up
to sign. On the arc $|e_m|\le C m x^2$, by its endpoint zeros, and
$\int_{\rm arc} e^{-2k_m x}x^3\,ds\le C k_m^{-4}$ by separating $x<R/2$
from the rest. Weighted Cauchy–Schwarz gives
$|g_m|\le C\sqrt B\,m/k_m^3$. Thus

$$
 \sum_{m>n}|g_m|^2\le CB/n,\qquad
 \sum_{m>n}|q_mg_m|^2\le CB.
$$

Indeed $k_{n+j}^2\ge nj$ up to $j=n$, and $k_m\ge c m$ beyond $2n$.
Combining with the propagating bound gives $\|g\|=O(1)$,
$\|Qg\|=O(\sqrt n)$, $\|g_y\|=O(n)$.

### C2. Outgoing propagation

Put $c=Qg$, $M=y^2$ as a multiplication operator. The rotation
$v=xu_y-yu_x$ solves the homogeneous equation on the cap and vanishes
on the arc. Its diameter data are $-yd$ and $v_x=g_y+yQ^2g$.
Thus $0\le\|v\|^2=\operatorname{Im}\int v_x\bar v$ on the diameter.
Here the normal derivative identity is weak, first on the open diameter,
then by density against $H^{1/2}_{00}(Y)$. The trace $-yd$ belongs to that
space since $v\in H^1$ vanishes on the arc. So does $d$ by dividing near
the endpoints and using interior trace regularity. This justifies sine
truncation of the pairings. Substituting $d=-ic-e_n$, the leading term is
$-\operatorname{Re}\langle c,M Q c\rangle$. The $g_y$ pairing is
$O(n^{3/2})$, and moving $Q^2$ onto $y^2e_n$ in the other error costs
$O(n)$ by two differentiations. It follows that

$$
       \|yP^{1/2}c\|^2\le C n^{3/2}.                            \tag{32}
$$

To see the symmetrization explicitly, the matrix difference between
the Hermitian part of $M Q$ and $P^{1/2} M P^{1/2}$ is
$M_{ml}[(\sqrt{p_m}-\sqrt{p_l})^2+i(k_l-k_m)]/2$.
For $m\ne l$, $M_{ml}=b_{m-l}-b_{m+l}$ with
$b_j=(1+(-1)^j)/j^2$ by cosine integration. Moreover
$|p_m-p_l|+|(k_m-m)-(k_l-l)|\le C\sqrt{n|m-l|}$.
Below $2n$ this follows from
$|q_m-q_l|^2\le |q_m^2-q_l^2|$ in the first quadrant. Above $2n$ use
bounded derivatives and an $O(n)$ bound for $p_m,k_m-m$, splitting at
$2n$ if needed. These terms have operator norm $O(\sqrt n)$ by row
and column sums. The remaining $(l-m)M_{ml}$ is bounded by the discrete
Hilbert transform on the two parity classes for the difference term
(the bounded sawtooth Fourier multiplier), and by Schur's test with
weights $m^{-1/2}$ on $C/(m+l)$ for the sum term. Since $\|c\|^2=O(n)$
this proves (32).

We detail why $\sum_{m<n}|c_m|^2=o(n)$. Otherwise with $h=1/n$ a smooth
even transverse cutoff $\chi(m/n)$ supported strictly in $|m/n|<1$
retains a positive lower bound for $\|b_h\|$, where
$b_h=\sqrt h\sum_{m<n}\chi(m/n)c_m e_m$. Indeed $p_m\le\epsilon n$
contributes at most $C\epsilon n$ to the sum below threshold.
The function $b_h$ concentrates at $y=0$ by (32). More explicitly it
is a uniformly smooth frequency multiplier $\chi(m/n)(p_m/n)^{-1/2}$
applied to $P^{1/2}c/n$, a bounded vector concentrating at zero.
After odd extension at the walls, smooth position cutoffs commute with
this multiplier up to $O(h)$ by the Fourier series and mean value theorem.
On the extended circle the only additional possible mass is the reflected
copy of the center.

Consider $Z_h=\sqrt h\,u_x$ on the cap and a fixed short strip. It is
locally bounded in $L^2$ by C1 and the explicit strip series. At the open
interface the source-removing correction from C1 changes this field
by $O(\sqrt h)$ locally, so its interior measure propagates across the
interface on straight lines. On a small fixed negative $x$ interval
the transverse cutoff of $Z_h$ is, modulo $o(1)$ in $L^2$,

$$
               -i\exp(-ix\sqrt{1-(hD_y)^2}/h)b_h .
$$

This follows by expanding $q_m/n$ on the cutoff support with error
$O(h^2)$. Conjugating each smooth position Fourier mode by this multiplier
and Taylor expanding the phase transports $y=0$ to
$y=-x\eta/\sqrt{1-\eta^2}$, where $\eta$ is the transverse momentum.
The interval can be taken short enough that no ray from this support
reaches a wall and the reflected copy stays outside $Y$. Thus a positive
interior measure persists on outgoing rays through the disk center,
with $\xi_x=-\sqrt{1-\eta^2}$ bounded away from zero. The localized
cutoff agrees with the ordinary interior multiplier there by decay of
its kernel, so these are points of support of the full measure. There is
no incoming support in the strip at $\xi_x>0$. On compact negative
intervals the evanescent terms decay exponentially and the other terms
have nonpositive horizontal phase slope. A smooth local positive-frequency
test away from zero kills the latter to arbitrary order by integration by
parts, using bounded $k_m$ for $m\le n$ and the bound on $\|c\|$.

Follow an outgoing ray backwards across the open diameter. In $x>\delta>0$
the field $u/\sqrt h$ is locally bounded in scaled $H^1$ up to the arc
by C1, and its interior measure times $\xi_x^2$ is the measure of $Z_h$.
Its scaled residual is $ih^2$ times the field. The ray hits the arc
normally, away from the junction, and Dirichlet reflection returns it
along the reverse radius. Since $\xi_x$ stays nonzero, straight propagation
back across the center would give incoming support in the strip. This
contradiction proves the claimed $o(n)$ bound.

### C3. Isolating the threshold

The identities of C1 now give $B=o(n)$, $\|d\|=o(\sqrt n)$ and
$\|g-g_ne_n\|=o(1)$. For the last use $p_m\ge\sqrt n$ for $m<n$ and
the summed evanescent estimate for $m>n$. Put

$$
 v_*=\sum_{a=1/2,\,3/2}e^{-\zeta_a x}\sin((n+a)(y+R)),\qquad
          \zeta_a=\sqrt{(n+a)^2-z},\quad\operatorname{Re}\zeta_a>0.
$$

On the arc $\int|v_*|^2/\nu_x\le C$ because the endpoint values cancel
and near $x=0$ the sum is bounded by
$Ce^{-c\sqrt n x}(\sqrt n x+n x^2)$. Green's bilinear identity bounds
the diameter pairing $\int(d v_*-g\partial_x v_*)$ in modulus by
$C\sqrt B=o(\sqrt n)$. Divide by $\sqrt n$. Only the $g_n$ contribution
can remain, and its coefficient tends by sine integration to
$\sqrt{2/\pi}\sum_a\sqrt{2a}\sin(\pi a)/(2a)
=\sqrt{2/\pi}(1-1/\sqrt3)\ne0$. Hence $g_n\to0$, the input of §6.

## Verification scope

The accompanying script checks algebraic and quantitative parts, including
the two end impedances, a finite complex form with an interface source,
the diameter kernel, tail and channel majorants, counting inequalities,
the parent-cell argument, and identities used in the angular and return
steps. The infinite-dimensional estimates, compactness, and guide
lemma are mathematical parts of the proof. No finite sample of stadium
spectra would certify the stated quantifiers.

For the low-energy checks in the script, the rectangles of height $\pi$
and widths $\pi t$ and $\pi(t+1)$ respectively lie inside and contain
the stadium. Min-max bounds the first eigenvalue between
$1+1/(t+1)^2$ and $1+1/t^2$ and the second from below by
$1+4/(t+1)^2$. They certify $C_t(1,a)=1$ for the three rational
$(t,a)$ pairs $(3/2,1/2),(7/4,2/5),(2,1/3)$. They serve only as checks
of the geometry, energy convention and counting rule.
