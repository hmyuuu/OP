# A sharp five-setting theorem under a Gaussian hypothesis, and a rate for four Haar bases

**PC-90388 · Partial solution.** The unrestricted minimum remains between
three and five. I prove a matching lower and upper bound of five for a
class of deterministic, surjective systems. I also give a polynomial rate,
a packing of witnesses, and a bound on the volume of exceptional finite
quartets. None of the lower bounds here rules out all unrestricted triples
or quartets.

## Results and comparison

Work on a nonatomic standard probability space, with a common separable
infinite-dimensional complex Hilbert input $H$. A setting is a surjective
complex-linear isometry onto a scalar $L^2$. Output spaces may be separate
copies. They can all be identified with $L^2(\mathbb R)$ by
modulus-preserving isometries. For instance, use binary digit interlacing
for countable products of independent uniforms, inverse distribution
functions for real Gaussian coordinates, and $`f\mapsto\sqrt{F'}\,f\circ F`$
for a smooth increasing probability coordinate $F:\mathbb R\to(0,1)$.
An arbitrary common unitary identification works on the input. Thus the
positive example uses settings exactly of the kind requested.

Write $`d(x,y)=\min_{|\omega|=1}\|x-\omega y\|`$ and
$`h_j(x,y)=\|\,|U_jx|-|U_jy|\,\|_2`$. Stability means $`d\le C\max_j h_j`$
on **all** vectors. A standard complex Gaussian has density
$\pi^{-1}e^{-|z|^2}$.

**Theorem 1 (deterministic systems).** Consider systems admitting closed
input subspaces $E_j$, with projections $P_j$, satisfying both conditions below.

1. $`P_jP_l`$ is compact whenever $j\ne l$.
2. For every orthonormal sequence $v_a$ in $`F_j=E_j^\perp`$, the laws of
   $`U_jv_a`$ in the output probability space converge weakly to the standard
   complex Gaussian law.

The least number of stable settings in this class is **five**.
In fact for $2\le m\le4$ there are orthonormal pairs with $\max h_j$
arbitrarily small, even in the orthogonal complement of any prescribed
finite-dimensional input space. The example for five has mutually
orthogonal $E_j$ summing to $H$, and on $F_j$ every unit vector has
*exactly* the Gaussian law.

In particular, even arbitrary unitary completions of Gaussian embeddings
on the $F_j$ cannot work with four settings if the exceptional spaces
meet condition 1. The obstruction persists under compact perturbations
that remain unitary, since a compact operator sends an orthonormal
sequence to a norm-null sequence. It also covers examples outside the concentration
obstruction of the proposal. Indeed in the exact Gaussian, orthogonal
case, suppose a sequence of unit inputs concentrates at $j$, meaning
that the images have vanishing norm outside sets of vanishing measure.
Then the inputs have distance tending to zero from $E_j$. To see this,
test each image against all unit vectors in
$`U_j F_j`$. On a set of measure $p$ these test vectors have restricted
norm at most $(2p)^{1/4}$ by their fourth moment. Off that set use the
leakage norm. Consequently no pair concentrates. The construction in
Section 4 also produces such systems with four settings.

**Theorem 2 (quantitative finite obstruction).** For four independent Haar
unitaries on $\mathbb C^n$ put

```math
 B_k=\min_{(x_1,y_1,\ldots,x_k,y_k)\ {\rm orthonormal}}
        \frac1k\sum_{b=1}^k\max_{j\le4}h_j(x_b,y_b).
```

Thus $`B_1=D_n`$ in the proposal. For integers $R\ge2$, $k\ge1$ and
$n\ge 2^{54} k R^3$,

```math
 \mathbb E B_k\le 11/R,\qquad
 \Pr\{B_k>12/R\}\le \exp(-nk/(8R^2)).                         \tag{1}
```

Constants are deliberately loose. In particular $D_n=O(n^{-1/3})$
almost surely under any coupling across dimensions. For each fixed
$`\delta>0`$ the probability of $D_n\ge\delta$ is at most
$\exp(-c_\delta n^2)$ for large $n$, with $c_\delta$ of order
$\delta^5$ for small $\delta$ as a valid choice. On the good event in
(1), **every** replacement by unitaries $V_j$ satisfies

```math
 D_n(V)\le 12/R+
   \left((2/k)\sum_j\|V_j-U_j\|_{\rm HS}^2\right)^{1/2}.       \tag{2}
```

In particular, adaptive changes of total rank $o(n)$ cannot restore
dimension-independent stability almost surely.

**Background and credit.** [Liehr, Omer, Pineau and Taylor,
Definition 2, Theorem 2, Propositions 4–6 and Appendix F](https://arxiv.org/pdf/2612.01251v1)
give the unrestricted endpoints, a five-basis net estimate and a limit
construction. [Zhang and Cui, pinned proposal, Sections 3–11](https://github.com/DelicateNorman/four-haar-bases/blob/c9b4d65794e42c45900d38006981fedbbba46d0e/proof.md)
supply the scalar equalization idea and adaptive exposure for four Haar
bases. They prove vanishing for fixed-round bounds followed by a limit in
the round count, and failure in typical one-vector limits. Their
Sections 12–13 give a separate concentration test. I rederive the scalar
step and the finite five-basis input below. The additions are the
deterministic obstruction including its asymptotic form, the matching
construction in that class, a tapered recursion, and quantitative control
of growing lists of columns. The finite volume estimate still allows
exceptional matrices. It makes no assertion about limits obtained from
rare choices. The two hypotheses of Theorem 1 have not been deduced from
stability.

## 1. Scalar equalization with a uniform moment bound

Throughout Sections 1–3 let $`s=m-1\in\{1,2,3\}`$. At one output let
$`a=(a_1,a_2)`$ be a past equal-modulus pair of radius $A$, initially zero,
whose law is invariant under the two independent phase rotations. Let
$`Z_1,Z_2`$ be fresh independent standard complex Gaussians and take a
fresh fair sign. We want a new equal-modulus pair

```math
 a'=a+Z+W,\qquad
 \mathbb E(W_i\mid{\rm past})=0,\quad
 \mathbb E(|W_i|^2\mid{\rm past})=1/s,\quad
 \mathbb E(W_i\overline{Z_i}\mid{\rm past})=0 .               \tag{3}
```

Here the past excludes the fresh sign and Gaussians.

First work in coordinates in which both old entries are $A$. For
independent standard $g,h$, set $X=r+g,Y=r+h$, $r\ge0$, and define

```math
 P=\tfrac12(|X|+|Y|)\mathrm{ph}X,\quad
 Q=\tfrac12(|X|+|Y|)\mathrm{ph}Y,\qquad
 \mathrm{ph}z=z/|z|\ (z\ne0),\quad\mathrm{ph}0=1.
```

Put $L=\mathbb E|X|$, $u=\mathbb EP$, $B=\mathbb E P\bar g$,
$J=\mathbb E|P|^2$, $V=J-u^2$. These are real and continuous by symmetry
and local dominated convergence. Independence, differentiation of $L$
by bounded difference quotients and $P\bar X+Q\bar Y=|P|^2+|Q|^2$ give

```math
 u=(r+LL')/2,\quad J=(1+r^2+L^2)/2,\quad B=J-ru.
```

Even convexity gives $u\ge r/2$. We use
$\mathrm{Var}|X|\le1/2$. For a short proof take independent real
standard Gaussian vectors $G,H$ in two dimensions and
$f(v)=|(r,0)+v/\sqrt2|$. The derivative of
$\mathbb E f(G) f(tG+\sqrt{1-t^2}H)$ for $`0<t<1`$ is
$\mathbb E\nabla f(G)\cdot\nabla f(tG+\sqrt{1-t^2}H)$ by integration by
parts in both vectors. Apply this first with the squared distance under
the square root increased by $`\epsilon>0`$. The gradient norm is at most
$1/\sqrt2$, so integration from 0 to 1 and passage to the limit give
the variance claim.

It follows that

```math
 2B-V=(r-u)^2+(1+L^2-r^2)/2\ge3/4,\qquad
 B^2\le V\le2B-3/4\le(4/3)B^2 .
```

Here the first bound on $V$ is Cauchy–Schwarz after centering. In
particular $1/2\le B\le3/2$. Choose the first $r$ with $u/B=A$.
This exists since the ratio starts at zero and is at least $r/3$, and
is Borel since hitting by time $b$ means the running maximum on $[0,b]$
is at least $A$. With $\lambda=1/B$, set

```math
 c^2=(A^2+1+1/s)/(\lambda^2J)-1,\qquad
 (D_1,D_2)=\lambda(1+c\eta)(P,Q),
```

where $c\ge0$ and $\eta$ is the sign. Since
$\lambda^2J=A^2+V/B^2\in[A^2+1,A^2+4/3]$,
$0\le c\le1$, $cA\le1$. Thus $\mathbb E D_1=A$,
$\mathbb E D_1\bar g=1$ and $\mathbb E|D_1|^2=A^2+1+1/s$, and likewise
for the second entry. Use $`g=\overline{\mathrm{ph}a_1}Z_1`$,
$`h=\overline{\mathrm{ph}a_2}Z_2`$ and rotate $D_i$ back by
$\mathrm{ph}a_i$ to obtain $a'_i$. Subtracting $`a_i+Z_i`$ proves
(3). The joint construction respects independent phase rotations, also
when $A=0$ since then $r=0$. Consequently the two corrections are
orthogonal in complex $L^2$, and each is orthogonal to the other
innovation as well. If $Z$ is the sum of $s$ independent Gaussian
pairs divided by $\sqrt s$, each constituent is its regression
$Z/\sqrt s$ plus a Gaussian remainder independent of $Z$, the past
and the sign. Thus the correction is orthogonal to all the constituents.

We will need a bound independent of the size of the past. For
$T=|g|+|h|$, $|P-r|\le3T/2$ follows by comparing $P$ to $X$.
Hence $|P-u|\le3(T+2)/2$, and

```math
 |D_1-A-g|\le\lambda(1+c)|P-u|+cA+|g|\le 8(T+2).
```

This gives, conditionally on the past,
$`\mathbb E|\sqrt s W_i|^4\le16^4\cdot27(16+2+2)<2^{26}`$.

**Sharpness of the scalar cost.** The value $1/3$ per channel cannot
be reduced uniformly in $A$ in this moment-matching step. To see this,
suppose $G=(g,h)$ and $Y=G+W$ with
$`\mathbb E W_i\overline{G_i}=0`$ and $`|A+Y_1|=|A+Y_2|`$ pointwise.
Along any $A\to\infty$ on which $\mathbb E|W|^2$ stays bounded,
$`\mathbb E|\mathrm{Re}(Y_1-Y_2)|\le\mathbb E|Y|^2/(2A)`$.
In the real Hilbert space of square-integrable complex pairs set
$`N_0=(r_0,-r_0)`$ with $r_0=\mathrm{Re}(g-h)/2$.
Then $`\langle Y,N_0\rangle_{\mathbb R}\to0`$ by truncating $r_0$ and
using the uniform second moment bound on the tail. The orthogonal
projection $N_0$ of $G$ onto real antisymmetric pairs has squared norm
$1/2$. Thus

```math
 2=\langle Y,G\rangle_{\mathbb R}
 \le\sqrt{3/2}\,\|Y\|+o(1),
 \qquad \liminf_{A\to\infty}\mathbb E|W|^2\ge 4/(3/2)-2=2/3.
```

For the liminf it suffices to consider bounded subsequences as above.
In particular a variance budget of $1/4$ in each channel for five
settings cannot work uniformly under these scalar constraints.

## 2. A taper with zero endpoints

Fix an integer $R\ge2$. Use a pair of input columns $f_{q,j}$ for each $0\le q\le R$ and each
setting $j$. All columns are to be orthonormal. At output $j$ the ideal
images of the columns labelled by $l\ne j$ are independent standard
Gaussian pairs $G_{q,l}$, independent of a supply of signs at that
output. Write

```math
 Z_q=s^{-1/2}\sum_{l\ne j}G_{q,l}.
```

Set $w_q=q(R-q)$ and $a_0=0$. For $`1\le q<R`$ apply (3) to
$`a_{q-1}/w_q`$ and $Z_{q-1}$, store its unscaled correction $W_q$ and put

```math
 a_q=a_{q-1}+w_q(Z_{q-1}+W_q).
```

For $q=R$ take a dummy unscaled correction by applying (3) to zero
and $Z_{R-1}$ and put $`a_R=a_{R-1}`$. For $1\le q\le R$
the ideal local image of $f_{q,j}$ is $\sqrt s W_q$. The initial
local pair will have zero weight. At each setting the columns with
positive round numbers are orthonormal in the probability law, jointly
with all incoming Gaussian columns. This follows from (3), regression
and independence of future inputs.

Use the two columns of

```math
 X=\frac{\sum_{q=0}^R\sum_{j=1}^m w_q f_{q,j}/\sqrt s}{N},
 \qquad N^2=(m/s)\sum_{q=0}^R w_q^2 .
```

Both endpoints vanish. The use of the *scaled* recursion above makes
the ideal image exactly

```math
 N^{-1}\left(a_R+\sum_{q=1}^R(w_{q-1}-w_q)Z_{q-1}\right).
```

Each error column has squared norm $\sum(\Delta w)^2/N^2$ in the law.
By the triangle inequality the amplitude distance is at most

```math
 \frac{2\sqrt{\sum(\Delta w)^2}}{N}
 =\sqrt{\frac{40s}{m(R^2+1)}}\le\frac{\sqrt{30}}R .           \tag{4}
```

Indeed $\sum(\Delta w)^2=(R^3-R)/3$ and
$\sum w_q^2=(R^5-R)/30$ by summing powers. The proposal's
bound $(1+4R/3)^{-1/2}$ treats a fixed number of rounds. The taper
improves the order of the ideal bound by a factor $R^{-1/2}$, and
Section 5 controls the actual errors as the number of rounds grows.
The order $1/R$ is optimal for this particular bound with zero
endpoints, since $w_q^2\le q\sum(\Delta w)^2$ by telescoping and
Cauchy–Schwarz. This observation is about the error estimate, with
no claim of an optimal rate for $D_n$.

## 3. Deterministic lower bound

The issue is to make a correction at $j$ arrive as new Gaussian noise
everywhere else. We first make the hypothesis exact on sequences, then
deal with the possibility that there is no spare common input direction.

### 3.1. A Hilbert space of sequences

Fix a free ultrafilter $\mathcal U$ on the positive integers. It can be
obtained by extending the cofinite filter to a maximal proper filter by
Zorn's lemma. We use only that bounded scalar sequences have limits
along it (compactness of a closed disk and uniqueness by disjoint
neighborhoods), and finitely many conditions holding along it hold
simultaneously on an infinite set.

Take bounded sequences in $H$ weakly tending to zero along $\mathcal U$,
use the ultralimit inner product, quotient by vectors of zero seminorm,
and call the space $K$. In fact the quotient is complete. To see this, for a Cauchy sequence
choose a subsequence with successive distances below $2^{-r}$ at
step $r$. On nested filter sets at step $r$ require the first $r$
successive distances of the representatives to be below $2^{1-i}$
at each step $i\le r$, and require the index to be at least $r$.
Use the last available representative in that chain at each index,
starting with the first when no condition holds. The summable distances
give boundedness and convergence in the quotient. Testing against each
fixed vector gives weak ultralimit zero by the same tail bound.

Projections act coordinatewise. Write $`\mathcal E_j,\mathcal F_j`$
for the ranges of $`P_j,I-P_j`$ on $K$. Compact operators act as zero
by finite-rank approximation. Hence the $\mathcal E_j$ are mutually
orthogonal. Also $K\ne0$ by taking an orthonormal sequence. For vectors
$u,v$ in $K$ write $`h_j^*(u,v)`$ for the ultralimit of their amplitude
distance. This is well defined and 1-Lipschitz in each argument.
Any finite list of strict inequalities for these distances and inner
products can be transferred to representatives in $H$.

### 3.2. Pulling back nonlinear Gaussian functions

For each $j$ let $G_j(v)$ be the complex-linear Gaussian family indexed
by $v\in\mathcal F_j$, with independent standard entries on orthonormal
lists. It can be defined by assigning independent standard coordinates
on an orthonormal basis and taking $L^2$ sums. Only countably many
coordinates at a time are needed. Write $`L^2_0(G_j)`$ for the centered
square-integrable functions of this family. We claim there is a
complex-linear isometry

```math
 T_j:L^2_0(G_j)\longrightarrow K,\qquad
 T_j G_j(v)=v,\qquad
 h_j^*(T_j f,T_j g)=\|\,|f|-|g|\,\|_2.                       \tag{5}
```

In particular a centered function orthogonal to all the linear
Gaussian coordinates pulls back into $\mathcal E_j$.

Here are details that justify the nonlinear assertion from the
one-dimensional hypothesis. An orthonormal tuple in $\mathcal F_j$ can
be represented by tuples in $F_j$ orthonormal at each index, by
Gram–Schmidt on a filter set and arbitrary orthonormal completion
elsewhere. Its output tuple has the independent standard Gaussian law
in the weak limit along $\mathcal U$. More precisely, for a bounded
continuous function $b$ on the tuple, $b$ of that output converges
weakly in $L^2$ along $\mathcal U$ to the constant $\mathbb E b(G)$.

To prove this last statement, suppose that the scalar test against a
fixed $L^2$ function fails by a positive amount on a filter set.
From there select a sequence of tuples whose concatenation can be
orthonormalized in $F_j$ with tuple errors tending to zero. At step $r$
make the projections of the new tuple onto the finite previous span
smaller than $2^{-r}$ times an arbitrarily small fixed constant, using
weak ultralimit zero, then orthonormalize. For the resulting disjoint
orthonormal blocks, every normalized complex linear combination with
fixed coefficients across one block has the Gaussian limit by
condition 2. By taking real parts this gives convergence of the joint
laws, by the characteristic function criterion. The same argument
works on any sequence of disjoint pairs of blocks. Thus the centered
$b$ values have bounded $L^2$ norms and their mutual inner products
tend to zero as the smaller of two distinct indices grows. Otherwise
one could select disjoint violating pairs. They tend weakly to zero,
since from any subsequence violating a scalar test one can select a
further subsequence with real parts of the rotated test uniformly
positive, whereas the norms of its Cesàro averages tend to zero by
expanding their squares. Replacing the blocks by the original ones
changes $b$ by $o(1)$ in $L^2$, by tightness, uniform continuity on
compact sets and boundedness. This contradicts the failed test.

For a bounded continuous centered function of a finite orthonormal
Gaussian tuple, take the corresponding output functions just described
and apply $`U_j^*`$ coordinatewise. This gives a vector in $K$. Joint
convergence on the span of any two tuples shows that inner products
and the amplitude distances in (5) agree with their Gaussian values.
In using a basis of that span the representatives differ from the
appropriate linear combinations by norm tending to zero along the
filter, which is harmless by the same bounded continuity argument.
Consequently the definition is consistent and linear. Density gives
(5) on the centered space. For the identity on linear coordinates,
truncate with continuous radial cutoffs and use convergence of second
moments. Indeed the input norm squares and the limiting Gaussian
second moments are both one, so the tails vanish in the iterated
limit by testing bounded continuous truncations of $|z|^2$.

Every $\mathcal E_j$ is infinite dimensional. If $\mathcal F_j\ne0$,
powers of the phase of one coordinate of orders $2,3,\ldots$ are
centered orthonormal functions perpendicular to all linear coordinates,
so (5) proves this. If $\mathcal F_j=0$, use that $K$ is infinite
dimensional, as witnessed by disjoint infinite subsequences of a basis.
In particular for $m\ge2$ each $\mathcal F_j$ contains another infinite
$\mathcal E_l$.

### 3.3. Constructing the columns even with no spare summand

Fix $R$. Choose a unit $`e_j\in\mathcal E_{j+1}\subset\mathcal F_j`$
with indices cyclic, and reserve all $e_j$. Write
$`S_j=G_j(e_j)`$. Its uniform phase provides independent fair signs from
successive binary digits. At output $j$ these are independent of all
incoming columns perpendicular to $e_j$.

Use an auxiliary integer $b\to\infty$ **inside $K$**. At round zero
the ideal local seed pair is

```math
 (\mathrm{ph}(S_j)^{2b+2},\mathrm{ph}(S_j)^{2b+3}).
```

Its pullback belongs to $\mathcal E_j$, is orthonormal and tends weakly
to zero as $b$ grows, by Bessel's inequality. Project away the reserved
directions and orthonormalize. The changes tend to zero. Denote these
actual columns by $f_{0,j}$. They are still in $\mathcal E_j$ since
each reserved vector belongs to one summand.

Inductively the earlier actual columns belong to their indicated
summands, are orthonormal, avoid the reserves and tend weakly to zero
as $b\to\infty$. Use $`G_j(f_{p,l})`$ for the incoming columns with
$l\ne j$ and $`p<q`$. These are exactly independent standard Gaussians
at $j$. Construct the local ideal $\sqrt s W_q$ of Section 2. It is
centered and orthogonal to every linear coordinate of $G_j$. For the
ones used as incoming variables this follows from Section 1. For $S_j$
it follows because conditional on $S_j$ the independent channel phase
symmetry still holds, so the conditional means vanish. The other
orthogonal coordinates are independent. Its pullback is therefore in
$\mathcal E_j$. The local ideal pairs through this round, including
the seed, are orthonormal by (3) and the same conditional symmetry.

We check weak convergence of each new pullback to zero. In a Gaussian
family, let an orthonormal tuple of directions perpendicular to a fixed
$e$ tend weakly to zero, component by component. A fixed square-integrable
function of its Gaussian tuple and $G(e)$ with conditional mean zero
given $G(e)$ tends weakly to zero in Gaussian $L^2$. Indeed the joint
law with any fixed finite list of Gaussian coordinates tends to the law
in which the moving tuple is independent of the fixed list and $G(e)$,
since the cross covariances tend to zero. Test first with bounded
continuous functions and then approximate in $L^2$ on the fixed
marginal laws of the two groups, including $G(e)$ in the moving
function. The limiting inner product vanishes by conditional centering.
Density and the isometry give the claim also against arbitrary vectors
in $K$. This applies here because the incoming tuple has fixed length
for fixed $q$, and its scalar rule, including the sign digits, is
independent of $b$.

Project the new pullback off the reserves and the earlier actual local
columns and orthonormalize. The errors tend to zero, since the reserves
are fixed and the earlier actual columns differ by $o(1)$ from the
orthogonal ideal list. This proves the induction. All operations are
well defined for sufficiently large $b$ at each of the finitely many
rounds.

Take the normalized pair in Section 2. At setting $j$ replace its
local columns by the ideal pullbacks. This changes each vector by
$o(1)$ in $K$ for fixed $R$, and all incoming columns satisfy (5)
exactly. The two ideal sums are centered, so (4) and (5) give
$`\max h_j^*\le\sqrt{30}/R+o(1)`$. First choose $R$ large, then $b$
large. Representatives give arbitrarily close to orthonormal pairs
in $H$ with these bounds up to arbitrarily small error, and arbitrarily
small projections onto any fixed finite-dimensional space. Projecting
away that space and applying Gram–Schmidt preserves the bounds up to
an error tending to zero. The resulting orthonormal pairs have $d=\sqrt2$.
Dividing both vectors by $\sqrt2$ gives the requested normalization
$d=1$. This proves the obstruction for $2\le m\le4$.

For completeness, the unrestricted two-setting lower bound from the
source follows by a short averaging argument. In each of the two
output spaces take $N$ unit functions on mutually disjoint sets.
Pull them back to lists $`u_i,v_l`$ respectively. For independent uniform
indices $i,l$, the expected squared norm of $`U_1v_l`$ on the support of
$`U_1u_i`$ is at most $1/N$, and the corresponding bound holds with roles
reversed at setting two. Choose indices with the sum at most $2/N$.
Then $`|\langle u_i,v_l\rangle|\le\sqrt{2/N}`$. The vectors
$`(u_i\pm v_l)/\sqrt2`$ have phase distance tending to $\sqrt2$ and
both amplitude distances tend to zero by
$\big||z+w|-|z-w|\big|\le2\min(|z|,|w|)$. Repetition covers a singleton.
This completes the lower half of Theorem 1 and recovers the
unrestricted lower endpoint.

## 4. A surjective five-setting example in the class

### 4.1. A finite input estimate

For completeness, let $t=2^{-100}$ and $n\ge 60$. Five independent
Haar matrices have, with probability greater than $1/2$, maximum
amplitude distance at least $t$ on every orthonormal pair.

Indeed, condition on the first image of a fixed pair. The second is
uniform on a real unit sphere of dimension $2n-3$ in its complex
orthogonal complement. If the amplitude distance is at most $2t$, it
is within $2t$ of the torus of fixed first-image moduli. Gridding each
phase gives a $t$-net of size at most $(8/t)^n$. A ball of radius $3t$
with arbitrary center meeting this sphere cuts out a set of normalized
area at most $(12t)^{2n-3}$. Center a ball of radius $6t$ at a point
of the intersection and project this cap onto its tangent plane. The
area factor is at most 2 since the cap lies where the axial coordinate
exceeds $1/2$, and the whole sphere has area at least the volume of a
unit ball in that plane. This proves the bound. A $t/2$-net of the
orthonormal pairs in the product Euclidean metric with centers in the
set has size at most $(8/t)^{4n}$ by packing disjoint balls of radius
$t/4$ inside radius $\sqrt2+t/4$. The amplitude distances change by
at most $\sqrt2$ times the product distance. A union bound gives failure
probability at most

```math
 (8/t)^{4n}\big[(8/t)^n(12t)^{2n-3}\big]^5
 \le 2^{67n} t^{n-15}<1/2 .
```

### 4.2. Ordered columns

Take an input orthonormal basis indexed by positive integers and assign
each index a label in $1,\ldots,m$ cyclically. At output $j$ use a
product space with one independent standard complex Gaussian coordinate
$g_i$ for every index $i$ not labelled $j$. Map such a basis vector
to $g_i$. At indices labelled $j$ assign successively an orthonormal
basis of the complement of the closed complex linear span of these
coordinates, using only coordinates with **earlier** indices at each
assignment.

Here are precise scheduling details. Include an additional independent
uniform variable in every output product, available from the start.
Use a countable dense list of bounded cylinder functions including
the constant and all integer Fourier characters of this uniform variable.
For example, also include rational complex simple functions on finite
unions of rectangles with rational endpoints in finite coordinate lists. Project each off
the Gaussian linear span, which uses only coordinates on which it
depends. The projected list has dense span in the complement. At a local
slot take the first available projected function whose residual off
the earlier local columns is nonzero and normalize that residual.
The Fourier characters ensure infinitely many
linearly independent options at every slot. Each projected list entry
eventually belongs to the assigned span, by induction over the list
once its coordinates are available. This proves completeness and surjectivity.
The $E_j$ spanned by indices labelled $j$ are mutually orthogonal and
the Gaussian property holds on their complements.

We show that for $m=5$ this deterministic construction inherits the
finite estimate. Fix any finite initial list. Make independent samples
of $n$ rows from the ideal output laws. At each setting use empirical
inner product $`n^{-1}\sum\bar z_i w_i`$. Construct the common input
columns adaptively in ordinary Euclidean norm. For the next label $j$,
the desired local column is known from past raw Gaussian samples and
the auxiliary variables. Project off the actual previous scaled output
columns at $j$ and normalize in empirical norm. Prescribe this column
divided by $\sqrt n$ as the image of the next input, sampling its
preimage uniformly on the unit sphere of the input complement. At every
other setting generate its scaled image by projecting and normalizing
the fresh raw Gaussian column there. In case of a zero residual take
any measurable unit column in the complement.

This is deferred sampling of independent Haar matrices. Conditional
on the history, each unused restriction is an independent uniform
isometry between the respective complements. A specified output has
uniform preimage by right invariance. Conditional on that preimage,
the other images are uniform by left invariance, as given by the
projected Gaussians. The stabilizers of the added vectors leave
independent uniform completions. In particular one may retain the
raw Gaussian columns used to sample previously exposed images. Given
these columns, the unexposed completions are still sampled independently.
Fresh raw Gaussian columns are drawn only at their own forward steps.
The separate uniform variables are sampled independently in advance.
These observations prove the sampling rule
inductively, including if the unused parts are completed at the end.

For a fixed list, as $n$ grows, the ideal empirical Gram matrices tend to identity
by the law of large numbers. The actual scaled columns are exactly
the ordered Gram–Schmidt outputs of those lists when full rank, so
their empirical errors tend to zero. For any fixed orthonormal pair of
coefficient vectors on this list the measured distances converge in
probability to the deterministic distances, by the same law of large
numbers and the modulus Lipschitz inequality. If the deterministic
maximum were below $t$, the finite estimate would fail with probability
tending to one, since it holds simultaneously for all pairs including
the adaptive ones. Thus the maximum is at least $t$. Density and
orthonormalization give this for every orthonormal pair in $H$.

### 4.3. Extension to arbitrary vectors

For $x,y$ write $`xx^*-yy^*=a uu^*-b vv^*`$ after possibly swapping the
inputs, where $a\ge b\ge0$ and $u,v$ are orthonormal. The operator
has at most one eigenvalue of each sign, by restriction to the
orthogonal complements of $x$ and $y$. Zero coefficients are allowed.
At a setting witnessing $h_j(u,v)\ge t$, the $L^1$ distance of their
squared moduli is at least $t^2$. The output intensity difference for
$x,y$ is $`a|U_ju|^2-b|U_jv|^2`$ by expansion in their finite span.
Its $L^1$ norm is at least
$\max(a-b,bt^2-(a-b))\ge (a+b)t^2/(4+t^2)$, and at most
$`(\|x\|+\|y\|)h_j(x,y)`$ by Cauchy–Schwarz. Finally,

```math
 (a+b)^2=(\|x\|^2+\|y\|^2)^2-4|\langle x,y\rangle|^2
 \ge d(x,y)^2(\|x\|+\|y\|)^2/2,
```

by taking the trace and the trace of the square and factoring.
Thus $C=\sqrt2(4+t^2)/t^2$ works, including the trivial zero case.
This completes Theorem 1.

## 5. Growing lists for four Haar bases

### 5.1. Block sampling and fourth moments

Use $m=4$ and run $k$ independent ideal lists from Section 2, called
blocks. Each block has $d_0=8(R+1)\le12R$ columns. Process entire
blocks successively, and inside each process rounds in order, then
labels, then the two individual columns. The ideal local seed at round
zero is now just an independent standard Gaussian pair. Use independent
signs, independent rows and independent raw arrays across settings.
The local column at a positive round is calculated solely from earlier
raw incoming columns and the sign supply, so Section 4.2 applies
verbatim. The initial local seeds are sampled independently of the
incoming columns. On the input side all $kd_0$ columns are orthonormal,
even if the rule for a zero residual is used. Each block gives a pair
with deterministic unit coefficient vectors from the taper, and the
$k$ pairs are jointly orthonormal.

At a fixed output let $z$ be a single row of one ideal block. It has
mean zero and $`\mathbb E z^*z=I`$. We claim

```math
 \mathbb E|zv|^4\le 2^{35}\|v\|^4                              \tag{6}
```

for every fixed coefficient vector. For this calculation only, group
the seed separately and group the six incoming columns at time $q$
with the two local corrections at time $q+1$, leaving the final six
incoming columns as a last group. These successive row groups are
conditionally centered by (3), revealing the signs as needed. Each
group has conditional fourth moment of its Euclidean norm at most
$`M=8^2\,2^{26}=2^{32}`$ by Section 1. Its contribution $D$ has
conditional fourth moment at most $M b^4$ where $b$ is the length
of its coefficient subvector. For a preceding partial sum $S$,

```math
 |S+D|^4\le |S|^4+4|S|^2\mathrm{Re}(\bar S D)
                   +8|S|^2|D|^2+3|D|^4 .
```

This follows by expansion and $4|S||D|^3\le2|S|^2|D|^2+2|D|^4$.
Conditional centering kills the linear term. The second moment of
$S$ is at most $\sqrt M$ times the sum of earlier $b^2$ by orthogonality
of increments. Summing gives at most $7M(\sum b^2)^2$, proving (6).

### 5.2. Ordered Gram–Schmidt in a prescribed direction

Condition on all previous blocks. At this setting let $P$ project
off their actual images, of total dimension $p$, and put
$\alpha=1-p/n\ge1/2$. Let $Y$ be the $n$ by $d_0$ raw ideal block
matrix, independent of this history, with iid rows $z$. The scaled
actual images divided by $\sqrt n$ form an ordinary orthonormal matrix
$Q$, obtained by ordered Gram–Schmidt on $PY$ whenever this has full
column rank. Put

```math
 A=PY/\sqrt{n\alpha},\qquad \Delta=A^*A-I,\quad
 x=\|\Delta\|_{\rm F}.
```

Here $`\|\cdot\|_{\rm F}`$ is the Frobenius norm. For fixed unit $u,v$,

```math
 \mathbb E|u^*\Delta v|^2\le 2^{38}/n.                        \tag{7}
```

Indeed the centered diagonal terms of $`(Yu)^*P(Yv)`$ have variance
at most $2^{35}\sum |P_{ii}|^2$ by (6). They are uncorrelated with
the off-diagonal terms by row independence and zero means. For the
off-diagonal sum only equal or reversed ordered index pairs survive
when squaring in absolute value. Each corresponding moment is at most
one in modulus by isotropy and Cauchy–Schwarz. Thus its variance is
at most $`2\sum_{i\ne l}|P_{il}|^2`$. Use $`\|P\|_{\rm F}^2\le n`$
and divide by $(n\alpha)^2$. The expectation before centering is
$`n\alpha u^*v`$.

Let $L$ retain the strict upper triangle and half the diagonal.
It is contractive in Frobenius norm. For any fixed unit $v$,

```math
 \mathbb E x^2\le 2^{38} d_0^2/n,\qquad
 \mathbb E\|L(\Delta)v\|^2\le 2^{38}d_0/n .                  \tag{8}
```

For the second inequality apply (7) separately to each row with $u$
the corresponding basis vector and $v$ truncated to that row's upper
tail, halving its diagonal entry. Using (8) on the actual coefficient
vector saves a factor $d_0$ in this leading variance.

On $x\le1/8$, write $A=Q(I+T)$ with $T$ upper triangular and real
diagonal, using positive normalizations. Then

```math
 T=L(\Delta)-L(T^*T),\qquad \|T\|_{\rm F}\le2x .
```

For the bound vary the Gram matrix from $I$ to $I+\Delta$ on a straight
line. Its positive-diagonal triangular factor is continuous by the
successive square-root and division formulas. Its deviation $y$ in
Frobenius norm satisfies $y\le x+y^2$, starts at zero, and cannot
reach $1/2$. Therefore $y\le2x$. It follows that
$`\|(Q-A)v\|\le\|L(\Delta)v\|+4x^2`$ on this event.
On the complementary event the trivial bound $1+\sqrt{1+x}\le200x^2$
suffices, including the rank-deficient case. Further,

```math
 \mathbb E\|(A-Y/\sqrt n)v\|
 \le (1-\sqrt\alpha)+\sqrt{p/n}\le2\sqrt{p/n},
```

by the orthogonal split into $P$ and $I-P$, isotropy and row
independence. Combining gives

```math
 \mathbb E\|(Q-Y/\sqrt n)v\|
 \le 2^{19}\sqrt{d_0/n}+2^{46}d_0^2/n+2\sqrt{p/n}
 \le \frac{5}{8R}.                                          \tag{9}
```

For the last step use $n\ge2^{54}kR^3$, $p\le12kR$, $d_0\le12R$.
The three coefficients after multiplying by $R$ are bounded by
$4/256$, $144/256$, and $8/2^{27}$ respectively. The estimates hold
conditionally for every previous history.

### 5.3. Assembling the expected error

In the ideal image of each tapered pair the two residual columns in
Section 2 are, marginally, iid down the rows with standard complex
Gaussian law multiplied by
$\sigma=\sqrt{\sum(\Delta w)^2}/N$. For each channel, the squared
empirical norm divided by $\sigma^2$ has mean 1 and variance $1/n$.
The expected maximum of the four corresponding empirical norms is
at most $\sigma(1+2/\sqrt n)$ since $|\sqrt a-1|\le|a-1|$ and the
maximum absolute deviation is bounded by the Euclidean norm of the
four deviations. Thus the expected maximum ideal amplitude error is
at most $\sqrt{30}(1+2/\sqrt n)/R\le6/R$. Passing to the actual images
costs at most the sum of the errors (9) over eight columns across
the settings, at most $5/R$ in expectation. Average over blocks.
Since $B_k$ is a minimum this proves the first bound in (1).

## 6. Concentration, volume and perturbations

For fixed orthonormal pairs, the change in a single maximum distance is
at most $`\max_j(\|(U_j-V_j)x_b\|+\|(U_j-V_j)y_b\|)`$. Cauchy–Schwarz
over the two columns and then the $k$ pairs shows that $B_k$ is
$\sqrt{2/k}$-Lipschitz for the product Hilbert–Schmidt distance,
by orthonormality and taking minima. Also $`D_n\le B_k`$. This gives
(2) deterministically on the good event.

For clarity, here is a proof of the needed concentration estimate.
A real function $f$ invariant under scalar phases of the four matrices
and $L_0$-Lipschitz for this metric satisfies

```math
 \Pr(f-\mathbb E f\ge a)\le\exp(-na^2/(4L_0^2)),\quad a>0.    \tag{10}
```

It suffices to work on $SU(n)^4$, since adjoining independent uniform
scalar phases to Haar special unitaries gives Haar unitaries by
invariance. Use an orthonormal real basis of the product of traceless
skew-Hermitian Lie algebras for the Hilbert–Schmidt inner product.
Let $X_i$ be the corresponding left-invariant derivatives,
$\mathcal L=\sum X_i^2$ and $`\Gamma(f,g)=\sum X_i f\, X_i g`$,
$\Gamma(f)=\Gamma(f,f)$. Haar integration gives integration by parts,
$\int f\mathcal L g=-\int\Gamma(f,g)$. The sum of squares commutes
with every $X_i$ because conjugation rotates the orthonormal basis.
Consequently

```math
 \tfrac12\mathcal L\Gamma(f)-\Gamma(f,\mathcal L f)
 =\sum_{i,l}(X_iX_l f)^2
 \ge\tfrac14\sum_{i,l}([X_i,X_l]f)^2
 =\tfrac n2\Gamma(f).                                       \tag{11}
```

For the last equality represent the gradient in the Lie algebra by
$D$. Invariance of the inner product converts the bracket sum to
$`\sum_i\|[D,X_i]\|_{\rm HS}^2`$. Diagonalize $D$ in each factor, with
entries $i\lambda_a$ and $\sum\lambda_a=0$. Each unordered pair of
indices contributes $`2(\lambda_a-\lambda_b)^2`$ from its two real
off-diagonal directions. The sum is $2n\sum\lambda_a^2$.

For a strictly positive real polynomial $h$ in matrix coordinates
and conjugates consider $h_t=\exp(t\mathcal L)h$ on polynomials of
bounded degree. This is a finite-dimensional matrix exponential since
each derivative preserves the degree bound. It preserves the integral
and the lower bound of $h$ by the minimum principle (apply it to
$h_t+\epsilon t$ at a space-time minimum, then let $\epsilon$ decrease
to zero). It tends uniformly to the constant $\int h$ by self-adjointness
and nonpositivity on this finite space. The kernel consists of constants
by integration by parts and connectedness, which also follows by
diagonalizing special unitaries and choosing angles with sum zero.

Write $u=\log h_t$ and $I(t)=\int h_t\Gamma(u)$. Differentiation
gives $`(\int h_t\log h_t)'=-I(t)`$ and

```math
 I'(t)=-2\int h_t\big[\tfrac12\mathcal L\Gamma(u)
                         -\Gamma(u,\mathcal L u)\big]\le-nI(t).
```

Indeed $\partial_t u=\mathcal L u+\Gamma(u)$, and
$`\int h_t\Gamma(u,\Gamma(u))=-\int h_t\mathcal L\Gamma(u)`$.
Integration in time gives
$\int h\log h-(\int h)\log(\int h)\le n^{-1}\int\Gamma(h)/h$.
Apply this to $h=e^{\lambda f}$ first for polynomial $f$ by using
uniformly convergent exponential series with their first derivatives.
Since $\Gamma(f)\le L_0^2$, the log moment generating function
$\psi(\lambda)=\log\int e^{\lambda f}$ satisfies
$\lambda\psi'-\psi\le\lambda^2 L_0^2/n$. Integrating the derivative of
$\psi/\lambda$ for $`\lambda>0`$ and optimizing the exponential Markov
bound gives (10). General Lipschitz $f$ can be uniformly approximated
with the same Lipschitz bound by averages of right translates using
the probability kernels proportional to
$`(1+\sum_j\mathrm{Re}\mathrm{tr}(g_j)/(4n))^l`$.
These concentrate at the identity by the strict maximum there.
Changing variables in the integral shows each average is a polynomial
in the argument and conjugates. Passing the moment bound to the limit
finishes the proof of (10).

Apply (10) to $B_k$ with $a=1/R$ to get (1). For the almost sure
rate take $k=1$ and $R=\lfloor(n/2^{54})^{1/3}\rfloor$, and sum the
tail bounds. For a fixed $\delta$ take $R=\max(2,\lceil24/\delta\rceil)$
and $k=\lfloor n/(2^{54}R^3)\rfloor$. For sufficiently large $n$ this
gives failure probability at most $\exp[-n^2/(2^{58}R^5)]$.
For changes of total rank $r$, the sum of squared Hilbert–Schmidt
norms in (2) is at most $4r$. Intersect the almost sure eventual
success events for each fixed integer $R\ge2$, use $r=o(n)$ and
then send $R$ to infinity. This proves all assertions of Theorem 2.

The volume scale has a simple limitation. If a quartet with
$D_n\ge2\delta$ exists at some dimension, all quartets within
$\delta/2$ in the maximum operator norm have $D_n\ge\delta$ by the
two triangle inequalities. A maximal separated set at radius $\delta/2$
in the product unitary group has size at most
$(1+4/\delta)^{8n^2}$ by packing in the real vector space of four
complex matrices with that norm. Its balls cover the group and have
equal Haar measure by invariance. Hence in such a dimension the
probability of $D_n\ge\delta$ is at least
$(1+4/\delta)^{-8n^2}$. The exponential power of $n$ in the upper
bound therefore permits even a uniformly good exceptional sequence.

## 7. Verification and scope

Run `python3 verify_all.py` in this directory. The accompanying output
is the program's stdout. The verifier checks algebraic identities,
bounds on constants, triangular factor calculations, and the indexing
of the tapered construction with exact arithmetic. It deliberately
rejects a budget below the scalar bound, a shifted innovation weight,
and a missing half-diagonal in the triangular extraction.

The finite indexing check has a transparent law. For one channel at
each of four steps choose a uniform sign and a uniform slot among the
three incoming entries and the one local correction. Put twice the
signed unit direction in that slot and zero elsewhere. Use direction
one at the first and dummy steps and the unit tangent to the previous
equalized value at steps two and three. With weights $(0,3,4,3,0)$
the partial radii before those two steps are 6 and 10 in units with
the common $1/\sqrt3$ removed. Thus rational real and imaginary
coordinates suffice. Each row group is conditionally centered with
identity Gram, and two independent channels give identical equalized
radii. The program exhausts all $8^4$ one-channel rows and uses the
product law to bound the final squared amplitude distance by integer
square roots. This discrete test uses dependent slots. Its role is to
check the column bookkeeping, with the Gaussian and Haar arguments
and limit passages proved separately in the text.

The conditional minimum of five in Theorem 1 and the
finite rate in Theorem 2 leave open whether a specially designed
unrestricted triple or quartet on $L^2(\mathbb R)$ is stable.
