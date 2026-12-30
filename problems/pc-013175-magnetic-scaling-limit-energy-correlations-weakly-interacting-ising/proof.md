# From a planar vacuum to magnetic energy cumulants on a flat Ising cylinder

**PC-13175 · Partial Result**

## 1. Result and conventions

Write $D=(\mathbb R/P\mathbb Z)\times(0,H)$, with $P,H>0$.
There are $M$ columns, $N$ spins per column, $aM\to P,\ aN\to H$,
and no bonds across the two ends. Take $M$ even as in the question.
In this paper the two unperturbed couplings are **equal** to $J>0$.
Take any fixed, translation and square-dihedral invariant, finite-range
potential $V$ on nonempty even sets. In addition to the nearest-neighbor
term, the zero-field log weight contains
$\beta\lambda\sum_A V(A)\sigma_A$, with unordered sets counted once,
$\sigma_A=\prod_{u\in A}\sigma_u$. Use all horizontal translates modulo
$M$ of each shape and keep only sets inside the height interval.
There is no positivity requirement on $V$. Use the massless zero-field
branch $\beta_c(\lambda)$ specified below. The magnetic log weight is
$h a^{15/8}\sum_z\sigma_z$, without another factor of $\beta$.

**Theorem.** Subject to the external results in §2, for all sufficiently
small real $|\lambda|$ (depending on $J,V$), all fixed real $h$, and
all $m\ge2$, the limit in the question is
$$
 Z_e(\lambda)^m
 \sum_{\pi\in\mathcal P([m])}
 (-1)^{|\pi|-1}(|\pi|-1)!
 \prod_{B\in\pi}\frac{F_B(h Z_\sigma(\lambda))}
                         {F_\varnothing(h Z_\sigma(\lambda))}.
 \tag{1}
$$
Here $\mathcal P$ denotes set partitions. The limit holds for arbitrary
approximating bonds at distinct interior points, even with varying directions.
The two real amplitudes are the **zero-field plane** one-source coefficients
of [U, Proposition 7.1], both 1 at zero perturbation. For example, the
covariance is $Z_e^2(F_{12}F_\varnothing-F_1F_2)/F_\varnothing^2$
at the indicated argument. In particular this includes nonzero signed
plaquette interactions and both-diagonal pair perturbations.

Define
$$
 F_B(t)=\sum_{n\ge0}\frac{t^n}{n!}
   \int_{D^n} C_D(y_B;x_1,\ldots,x_n)\,d^2x_1\cdots d^2x_n.       \tag{2}
$$
The first entries are energies and the second entries are spins. Use the
empty correlation 1. Sections 3–5 give a prescription for $C_D$ using
only **planar** primary correlations and a convergent trace. It equals the
limit at the critical nearest-neighbor coupling $K=\tfrac12\log(1+\sqrt2)$
with insertions
$$
     E_b=a^{-1}(\sigma_u\sigma_v-1/\sqrt2),\qquad
     S_z=a^{-1/8}\sigma_z.                                      \tag{3}
$$
Equation (2) is entire, and its denominator in (1) is at least 1 for real
arguments. No continuum magnetic field at a single point has to be defined.
Adding a constant to any one variable in a joint cumulant of order at least
two leaves it unchanged, by the logarithmic generating function. This
explains the freedom of centering in (3) and later in the proof.

The new steps here are the reconstruction on the flat periodic lattice,
control of the integrated reference series, and transport of a spatially
summed relevant field through the local zero-field transformation. A
conformal map of the cylinder to a planar annulus by itself gives no theorem
on the image mesh. Also, convergence for fixed separated lists alone does
not justify exponential tilting with microscopic energies.

## 2. Inputs and their scope

The following are external mathematical inputs. The assumption concerning
the recent preprint [U] is material, including for the conditional estimate
used in the nearest-neighbor argument. No validation of that preprint by
a finite computation is claimed.

* [C] [Correlations of primary fields in the critical Ising model](https://arxiv.org/abs/2103.10263),
  Theorems 1.1–1.3, (1.8) and Definitions 3.1–3.2. We use convergence of
  critical square-grid spin and plane-centered bond correlations in bounded
  planar rectangles with free boundary, and one-point limits in a plus disk.
  This is locally uniform off collisions, conformally covariant and
  independent of bond direction. In (3) the continuum spin multiplier is
  $c_s=2^{-1/16} C_\sigma$, the energy multiplier is $1/\pi$.
  Indeed their mesh is $a/\sqrt2$, their energy is $\sqrt2$ times the
  unscaled difference, and $C_\varepsilon=2/\pi$. We use the critical
  plane bond mean $1/\sqrt2$.
* [B] [Bosonization of primary fields for the critical Ising model](https://arxiv.org/abs/2312.02960),
  Theorem 1.1 and the free boundary shift, equivalently [U, (2.8)].
  The all-free half-plane spin square is written in §4.
* [R] [Connection probabilities and RSW-type bounds for the FK Ising model](https://arxiv.org/abs/0912.4253).
  We use the uniform positive probability of a critical FK-Ising crossing
  of a rectangle of bounded aspect ratio with free boundary conditions.
  We use also FK monotonicity in wirings, the spatial Markov property and
  the Edwards–Sokal representation. These apply here only to the critical
  nearest-neighbor reference. In that representation an edge has parameter
  $1-e^{-2K}$, the cluster weight is 2 and the free clusters receive
  independent fair signs. Expanding each edge weight as a constant times
  $1-p+p\,1_{\sigma_u=\sigma_v}$ gives the representation and the
  conditional wiring rule. An edge's conditional open probability is $p$
  for connected endpoints and $p/(2-p)$ otherwise, giving monotonicity
  by ordered heat-bath coupling.
* [U] [Conformal universality of bulk Ising correlations under weak interactions](https://github.com/openai/math/tree/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026)
  (September 23, 2026 preprint). The substantive estimates we assume
  from it are the uniform critical **reference** estimates in
  [Propositions 4.1 and 4.6](https://github.com/openai/math/blob/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/build/sections/radial.tex).
  For reproducibility we include the deduction of the plane trajectory
  and linear source limits following its Lemma 5.3 and Propositions 5.4,
  6.2 and 7.1. We take the
  critical temperature to mean that branch, characterized there by
  massless plane correlations, with $\beta_c(0)=K/J$. We do not assume
  uniqueness among all possible definitions of a transition for signed
  interactions. The local expansion below follows [U, §5]. We give
  estimates and the cylinder argument explicitly. We do not assume any
  cylinder or nonzero-field conclusion from [U].

We use elementary finite-dimensional spectral theory, the Perron theorem,
ordinary complex and real analysis (including normalized conformal map
convergence under kernel exhaustion), and Hilbert space trace and
compactness facts. All metric distances in lattice estimates may use the
max norm with the shorter periodic distance horizontally.

### Conditional bound in the reference model

For a square of integer radius $R$ let $P_R$ mean conditioning on its
perimeter, retaining the physical free edge if present. In a bulk square,
for a bounded function $f$ in a concentric square of radius $s$, write
$m(f)$ for its critical plane mean and $d_R(f)$ for its expectation
in a plus disk of radius $4R$ minus $m(f)$. The part of [U, Prop. 4.1]
used here is
$$
 \|P_R f-m(f)\|_\infty\le C|d_R(f)|+C(s/R)^b\|f\|_\infty,
 \qquad b=2\ \text{(even)},\quad 9/8\ \text{(odd)}.
$$
This holds for each sufficiently large fixed ratio $R/s$ and all
sufficiently large $s$, also along ratios tending to that ratio, with
$C$ independent of the large ratio. By [C], the disk responses of a
central spin and an incident bond are $O(R^{-d})$, for $d=1/8,1$
respectively. For either observable $X$, apply the bound to
$f=P_s X-m(X)$. The tower property in the plane, disk and larger
square preserves the response and gives, with $s=\lfloor R/B\rfloor$,
$$
 R^d\|P_R X-m(X)\|_\infty\le C'+C(s/R)^{b-d}
             s^d\|P_s X-m(X)\|_\infty .
$$
Fix $B$ large and iterate down to a bounded scale. Thus
$$
              \|P_R X-m(X)\|_\infty\le C R^{-d}.                 \tag{4}
$$
The supremum includes every assignment on the cut. This is stronger
than a one-point estimate with a homogeneous boundary.

For separated insertions in any locally flat reference geometry, condition
on disjoint squares about them, with radii less than a quarter of the
nearest other insertion, edge or injectivity distance. The Markov property
and (4) bound the rescaled correlation by a product of inverse physical
radii to the respective dimensions, times $C$ per point. At separations
of order $a$, leave the affected factors unconditioned and use their
trivial sup norms with radii capped below by $a$. Concretely one may
take a tenth of the minimum distances, omit squares of radius less than
three lattice steps and round down the rest. Omitted supports then stay
outside all retained interiors. Use bond endpoints as anchors and adjust
absolute constants for one-step offsets. This also covers repeated spin
sites. Single insertions have a fixed upper cutoff for the radius.

## 3. Strip limits and the finite transfer spectrum

Use the horizontal coordinate as time. On the infinite strip of height
$aN$ the zero-field reference limits for separated bulk lists are the
free planar ones on $0<\operatorname{Im}w<H$, with multipliers (3).
Here are details of the exhaustion. Compare a free rectangle to any
longer free rectangle. On its internal edges the longer law is a mixture
over wirings of the two time ends, with no connections between ends
through the exterior. Couple these laws in increasing order. In successive
disjoint slabs of width comparable to $N$ from the left, look for a
bottom-to-top primal crossing of the smaller configuration, stopping
at the leftmost such crossing. One may reveal edges in a slab from its
left side, tracing the boundary of the dual cluster accessible from the
left (with a dual exterior vertex on that side). If the cluster misses
the right side, the open separating chain is known and no edges strictly
to its right need be inspected. This is planar crossing duality, or
equivalently the leftmost crossing is determined by itself and edges
to its left. Reveal the same edges by shared uniforms for the two
conditional open probabilities. In either law the exposed chain wires
itself and screens all previous wirings. Do the reversed exploration from
the right. With both chains present the middle has identical wirings in
the two systems, including the absence of any external connection between
the chains. Sample it and its cluster signs identically. By [R] and
monotonicity the chance of failure with $k$ disjoint slabs on each
side is at most $2(1-c)^k$, uniformly in mesh. This couples the spin
laws on the central window. To compare **rescaled** products, first
replace each by its conditional expectation inside a fixed disjoint
physical square by (4). The product on their contours is uniformly
bounded. Thus the error is $O((1-c)^k)$ for any fixed separated list.
At fixed mesh the infinite-length limit is the Perron vacuum by strict
positivity. At fixed rectangle size apply [C], then exhaust the strip.
Conformal covariance and convergence of the normalized rectangle maps
and their derivatives give the claim. In particular the map to the upper
half-plane can be taken as $w\mapsto e^{\pi w/H}$.

Let $X_j,Y_j,Z_j$ be the usual Pauli matrices on the $j$-th spin,
with $Z$ diagonal in the spin basis. Up to an irrelevant scalar the
symmetric column transfer is
$$
 T=A^{1/2}BA^{1/2},\qquad
 A=\exp(K\sum_{j<N} Z_j Z_{j+1}),\qquad B=\exp(K\sum_{j=1}^N X_j).
$$
Indeed $\tanh K=e^{-2K}$. Write $T_0=T/\|T\|$ and $\Omega_a$
for the unit positive Perron vector. Vertical bonds and spins are diagonal
insertions. For a horizontal bond at level $j$, replace the transfer
across that edge by $Z_j T_0 Z_j$, with centering a multiple of $T_0$.
Multiple factors on the same column transition are implemented by
multiplying the kernel by their product on the two columns. This works
also for lists with coincident times. Each ordinary time step contributes
one normalized transfer, whether decorated or not.

**Spectrum.** Index an eigenbasis of $T_0$ by subsets of
$\{0,\ldots,N-1\}$. Its eigenvalues are
$$
 \exp(-\sum_{k\in I}\gamma_k),\qquad
 \cosh\gamma_k=2-\cos\theta_k,\qquad
 N\theta_k+\arctan(\sqrt2\tan(\theta_k/2))=(k+\tfrac12)\pi.       \tag{5}
$$
To see this, put
$g_{2j-1}=X_1\cdots X_{j-1}Z_j,\ g_{2j}=X_1\cdots X_{j-1}Y_j$.
They anticommute in distinct indices and square to 1. The consecutive
bilinears $i g_l g_{l+1}$ give alternately $X_j,Z_jZ_{j+1}$.
In the ordered basis $(g_1,i g_2,g_3,i g_4,\ldots)$, conjugation by
$B$ acts on within-site pairs by the symmetric block
$\left(\begin{smallmatrix}c&-1\\-1&c\end{smallmatrix}\right)$
where $c=\sqrt2=\cosh(2K)$. Conjugation by $A$ has off-diagonal
$+1$ on successive between-site pairs and fixes the two ends. This
follows by expanding the exponential of each involution. Use column
coefficients and denote these matrices by $S_B,S_A$.
The eigenproblem reduces to $S_B v=\ell S_A^{-1}v$ by similarity.
For $\ell>1$, put $d=c(\ell-1),\ r=c-1$. With entries $(u_j,v_j)$
it becomes
$$
 \binom{u_{j+1}}{v_j}=Q\binom{u_j}{v_{j-1}},\quad
 Q=\begin{pmatrix}(1-d^2)/\ell&d\\-d&\ell\end{pmatrix},
 \quad v_0=r u_1,\quad u_{N+1}=r v_N .
$$
For example $v_j=\ell v_{j-1}-d u_j$, and the end conditions replace
the two missing diagonal $c$'s by 1. Now $\det Q=1$ and half the
trace is $2-(\ell+\ell^{-1})/2=\cos\theta$. Using the two-term power
recursion,
$$
 (1,-r)Q^N(1,r)^t/(1-r^2)
   =\cos(N\theta)-\sqrt2\tan(\theta/2)\sin(N\theta).
$$
The $N$ roots in (5) are simple by strict increase of the phase.
Adjoints of the conjugation eigenoperators give the reciprocal roots,
accounting for the full $2N$ dimensions. Normalize the eigenoperators
$b_k$ of eigenvalues $e^{\gamma_k}$ so
$\{b_k,b_k^\dagger\}=1$, possible because this anticommutator is twice
the squared coefficient norm in the original $g$'s. Every other
anticommutator except the reversed pairs is zero since it is scalar
and the eigenvalues do not multiply to one. Each $b_k$ kills the
Perron vector since it would increase its eigenvalue. Applying subsets
of the adjoints to this vector gives $2^N$ orthonormal vectors by the
anticommutators, proving (5).

Set $\alpha=\pi/H,\ q_k=\alpha(k+1/2)$. For fixed $k$,
$\gamma_k/a\to q_k$. Uniformly $\gamma_k/a\ge c_0(k+1/2)$
for small mesh, since the added phase divided by $\theta$ is bounded
on $(0,\pi)$ and $\operatorname{arcosh}(2-\cos\theta)/\theta$
has a positive lower bound. Embed the basis into $\mathcal F=\ell^2$
of all finite subsets of $\mathbb N_0$, with vacuum the empty set.
Extend operators by zero off the finite space. For $a l\to t>0$,
$$
 T_0^l\longrightarrow D_t,\qquad
 D_t(I,I)=\exp(-t\sum_{k\in I}q_k)                              \tag{6}
$$
in trace norm by the summable product majorant
$\prod_{k\ge0}(1+e^{-c_0 t(k+1/2)/2})$.

## 4. Closing the strip into a cylinder

There is a possible obstruction to taking a trace from planar data.
A subspace orthogonal to all states made by bulk insertions on the
vacuum would be invisible in the strip. We prove completeness here.

Take the span of formal strip words $W$, including the empty word.
A nonempty word consists of rescaled bulk spins (3) at distinct points
at positive time distances behind a cut at time zero. It denotes the
vector obtained by propagating from the vacuum through those spins to
the cut. Define its Gram form against another word by reflecting the
second word across the cut and taking the free strip correlation from
§3. Quotient null vectors and complete to a Hilbert space $\mathcal K$.
The form is positive by the lattice Gram limits. Moving a word $t>0$
farther from the cut acts by a symmetric contraction $U_t$ by (6)
and the same limits. Rounding times is harmless because the Gram limits
apply to arbitrary approximations, including two approximations of the
same word on opposite sides of the cut.

In the embeddings (6) the lattice word vectors are precompact. Indeed,
remove half their last empty time interval. The resulting norms are
bounded by the reflected rectangle-exhaustion limits in §3. Reinstating
the interval applies an operator converging in norm to a compact one.
Use a countable dense list of words (rational coordinates suffice by
continuity of reflected correlations) and diagonal extraction along
any mesh subsequence. This gives an isometry $J:\mathcal K\to\mathcal F$
intertwining $U_t$ with $D_t$. For arbitrary words use approximation
in Gram norm, whose error is the limit of the lattice norm errors.
This also proves the intertwining for arbitrary shifts.

**Boundary states made from bulk words.** In upper half-plane
coordinates $z_i=x_i+i y_i$ the continuum spin correlation with
plane two-point normalization $|z-z'|^{-1/4}$ has square, for even $n$,
$$
 (-1)^{n/2}2^{-n/2}\prod_i(2y_i)^{-1/4}
 \sum_{\mu_i=\pm1}\left(\prod_i\mu_i\right)
 \exp\!\left(\tfrac12\sum_{i<j}\mu_i\mu_j
   \log\left|\frac{z_i-z_j}{z_i-\bar z_j}\right|\right).         \tag{7}
$$
Odd correlations vanish. At distinct limiting real coordinates the
coefficient of $\mu_i\mu_j$ in the exponent is
$-y_i y_j/((x_i-x_j)^2)+o(y_i y_j)$.
The sign sum keeps precisely graphs of odd degree at each vertex.
After division by $\prod y_i$ only matchings survive. This holds
for unequal rates of approach by absolute Taylor convergence, since
each vertex contributes at least one height. Thus after dividing each
spin by $2^{1/8}y_i^{3/8}$ the limiting square is
$\sum_{\text{pairings}}\prod_{ij}(x_j-x_i)^{-2}$.

This equals the square of the Pfaffian with entries $1/(x_j-x_i)$
for $i<j$ and increasing $x_i$. Indeed the double pole coefficient
at a collision is the smaller Pfaffian square, and its simple pole
coefficient is zero. The regular part of the Pfaffian there vanishes
by antisymmetry after removing its pole term, which is independent
of the colliding coordinates except through their difference. Induction
removes all poles of the difference, and decay in one variable gives
zero. The Pfaffian is positive on the ordered chamber by nonvanishing
and the adjacent-pair collision limit. Free spin products have the
positive sign by the cluster representation.

Map back to the strip. For each spin at height $u$ divide the word
by $c_s 2^{1/8}u^{3/8}$ and let $u\downarrow0$, with the times in
each word distinct. Because (7) works also for mixed heights in two
reflected words, the norm of a difference tends to zero. Hence these
are actual limiting vectors of $\mathcal K$. For the ordered times
of the reflected product their Gram formula is a Pfaffian with
positive upper entries at time gaps $s>0$
$$
       K_b(s)=\frac{\alpha}{2\sinh(\alpha s/2)}
              =\alpha\sum_{k\ge0}e^{-s q_k}.                    \tag{8}
$$
The factor comes from the square root of each boundary derivative of
the exponential map. This argument never uses lattice convergence with
points placed on a free edge.

**Completeness.** Realize $\mathcal F$ as the exterior space over
$\ell^2(\mathbb N_0)$. Write $v(t)_k=\sqrt\alpha\,e^{-tq_k}$.
For a word with distances $0<t_1<\cdots<t_l$ from the cut form
a vector as follows. Sum over partial pairings within the word, with
factor $K_b(t_j-t_i)$ for each pair $i<j$, wedging the $v(t_i)$
of unpaired indices in their original order. Use the sign of the
permutation listing the pairs first (each smaller index first), then
the remaining indices in order. This rule gives exactly the reflected
Gram Pfaffians. For clarity, in the full chronological list the
left word is reversed and the right word is forward. Taking internal
pairs out on each side gives the indicated signs, since reversal
changes neither the parity of the number of intervening indices
at a removal nor the pair weights. With $k$ unpaired indices on each
side, the signed sum of all cross pairings is
$(-1)^{k(k-1)/2}$ times the determinant of the cross matrix in
chronological order. Reversing the left rows cancels this sign.
The resulting entries are $K_b(t_i+t'_j)=\langle v(t_i),v(t'_j)\rangle$,
as required by the wedge inner product.

By induction on length, the span contains every such pure wedge,
since the fully unpaired term has coefficient one. The $v(t)$ span
densely by uniqueness of a power series in $e^{-\alpha t}$.
Wedges of distinct times therefore give a dense span in exterior
space. Shifting a word fixes the internal factors and applies $D_s$
to the wedge. Consequently $\mathcal K$ contains a closed invariant
subspace equivalent to the **whole** $(\mathcal F,D_s)$. Its image
under $J$ must exhaust each eigenspace of $D_1$, because each is
finite dimensional and the multiplicities already agree. Those
eigenspaces span $\mathcal F$. Thus $J$ is onto, with no invisible
states.

**Trace prescription.** Cut the circle in an empty time interval, and
set aside an empty length $s>0$ there, leaving positive empty buffers
at both ends of the remaining interval. Let $A_a$ be the normalized
transfer through that remaining interval with the prescribed list of
energies and spins (3), with the reserved number of columns $l$
chosen so $al\to s$. For $U,V$ strip words, define
$\langle U,\mathcal A V\rangle$ by the strip correlation obtained by
placing $V$ before the interval and the reflected $U$ after it,
with the given list inside. This prescription uses [C] with the strip
exhaustion and completely determines a bounded operator on $\mathcal K$.

Indeed $\operatorname{Tr}(A_a^* A_a)$ is the zero-field doubled-interval
cylinder correlation with the reflected list times the trace of the
corresponding undecorated normalized power. The marked points on this
doubled cylinder are separated because of the buffers, so (4) and (6)
give a uniform bound. In particular $\|A_a\|$ is bounded. Strip limits
prove the claimed bounded form and convergence of its word matrix
elements. Along the extraction above this gives weak operator
convergence to $J\mathcal A J^*$ on the **entire** space. Hence
$$
             C_D(y_B;x)=
      \frac{\operatorname{Tr}_{\mathcal K}(U_s\mathcal A)}
           {\operatorname{Tr}_{\mathcal K} U_P}.                 \tag{9}
$$
For the numerator, approximate $D_s$ in trace norm by finite rank
operators and use (6) and the uniform operator bound. The lattice
normalized trace is exactly the periodic Gibbs expectation. The
right hand side does not depend on extraction or basis. Every
subsequence has this limit. The same argument permits moving lattice
points, arbitrary coinciding time coordinates at distinct spatial
positions, and either bond orientation. It proves local uniform
convergence by compactness (continuity follows also by diagonal
approximation). This establishes (9) without prescribing a spin
structure on an annulus.

## 5. Integrating the magnetic perturbation in the reference system

All sums below are with site measure $a^2$, including at the free
ends. Let $b=|B|$ and set $p=15/8$. The $n$-th raw derivative
of the reference tilted numerator at zero is
$$
 \mathbb E_0\!\left[\prod_{i\in B}E_i\,(a^p\sum_z\sigma_z)^n\right]
       = \int\mathbb E_0[\prod_{i\in B}E_i\prod_{j=1}^n S_{x_j}]
                 \prod_j d\mu_a(x_j).
$$
This includes tuples with repeated sites. We prove an absolute bound
for the integral of the absolute correlation, uniform in the mesh,
$$
                  C_B C^{n}(1+n)^b(1+n+b)^{n/4}.               \tag{10}
$$
Constants may depend on the cylinder and the separated marks.

By (4) bound the integrand by $C_B C^n W V$.
Here $W=\prod_j d_j^{-1/8}$, where $d_j$ is the distance to
the nearest other spin, marked energy anchor, or free end, capped
above by a small fixed constant and below by $a$. For
$V=\prod_{i\in B} d_i'^{-1}$ use the distance to the nearest spin,
with the same bottom cutoff and a fixed upper cutoff so the balls
around energies are disjoint and interior. These definitions absorb
rounding and one-step changes into constants.

In $V^{3/2}$ bound each maximum by a constant plus a sum over
spins inside its ball of capped distance to the power $-3/2$.
Nonzero terms choose distinct indices. The one-point integrals are
uniformly bounded, since two-dimensional shells have mass $O(r^2)$
for $r\ge a$. Thus $\|V\|_{3/2}\le C_B C^n(1+n)^b$.
For $W^4$, bound each inverse square-root distance by the sum over
its possible targets and a constant. There are at most
$(C+n+b)^n$ terms. In the directed graph of an assignment each
variable points to one target or a terminal weight. Integrate incoming
leaves first. Each integration costs a constant, also for a terminal
boundary factor since the boundary strip has mass $O(r)$.
A remaining directed cycle costs at most a constant per vertex.
Integrate one vertex with both incident factors by Cauchy–Schwarz
(the squared kernel has exponent 1), then integrate the resulting
paths. This includes two-cycles. Hence
$\|W\|_4\le C^n(C+n+b)^{n/4}$. Hölder with a third factor of
exponent 12 proves (10). For an indicator of a bad set it gives the
same bound times its measure to the power $1/12$, up to fixed
exponential volume factors. At fixed $n$ the upper limiting measure
of the collision or boundary strips tends to zero with their width.
This proves convergence of each coefficient by (9) and ordinary
Riemann sums on the complement. The bounds hold also in the continuum.
After division by $n!$, (10) gives local uniform absolute convergence
for all complex $t$. The empty-mark denominator is at least 1 for
real $t$ by Jensen and spin flip. This proves (1) at $\lambda=0$
by the moment-cumulant identity.

## 6. Local transformation and estimates for the interacting problem

We now compare **finite lattices** at magnetic strengths $h$ and
$h Z_\sigma$. This avoids requiring any summability in the number of
separated interacting spin insertions. We give details of the estimates
because a bound losing a fixed power at each scale on the linear
magnetic term would change the limit.

The transfer matrices of §§3–4 are no longer used. In §§6–9 the symbols
$T_j$ and $D_j$ denote linear maps on interactions. Use lattice units
until a factor $a$ is displayed. Fix a sufficiently
large integer $L$ and then a sufficiently large $r_0$, and set
$r_j=r_0 L^j$. The symbols $r,R$ in a step mean $r_j,Lr_j$.
Always stop before $r_j$ exceeds a small fixed fraction of
$\min(M,N)$. We use the carrier convention of [U, §5]. An interaction
is a list of functions $f_{A,z}$, anchored at $z\in A$, with finite
connected ambient carriers $A$ containing their supports. Use the
ambient plane, or horizontally periodic infinite lattice for a cylinder.
Carriers may go beyond the free ends. Only available spins are used.
Choose microscopic carriers by bounding rectangles, sharing anchors
symmetrically, and split a nearest-neighbor term equally between
endpoints. The physical free prescription deletes terms crossing the ends.
Anchor choices stay in the spin region for surviving terms. For marked
terms use the marked site as anchor, or the first such site for several
labels. The projection $\pi$ subtracts the independent fair-spin mean
on the available variables. Keep removed constants separately. Define
$$
 n_r(A)=|A+B_r|/r^2,\qquad
 \|f\|_r=\sup_x\sum_{A\cap B_r(x)\ne\varnothing,z}
                  e^{n_r(A)}\|f_{A,z}\|_\infty,\qquad
 |u|_r=\sum_{A,z} e^{n_r(A)}\|u_{A,z}\|_\infty.                  \tag{11}
$$
Here $B_r$ is a max-norm lattice ball. The first norm is for
backgrounds, the second for a fixed marked label set. Its carrier
contains all its labels. A superscript $+$ on a norm doubles the
exponent in its weight. Coincident indices are combined before taking
norms. We use nilpotent commuting labels $t_i^2=0$ to retain each
prescribed source at most once, always separately from the real field.

A carrier is short if $n_r(A)\le M_*=\lceil(\log L)^2\rceil$.
For a short occurrence use the reference conditional average
$P_{R,z} f$ on $B_R(z)$ when isolated, and for a long occurrence
keep $f$ on $A$. On expanding the exponential in ordered lists with
$1/k!$, join occurrences whose $A+B_{2R}$ intersect. Only isolated
occurrences undergo the preceding rule. All other factors are unchanged.
Take the pointwise logarithm of this new series. At order at least two
assign the union $Q$ of the enlarged carriers to each connected
coefficient and distribute the anchor over the input anchors equally,
unless marked. Project by $\pi$ and record the scalar. Denote the
nonscalar map by $\mathcal R_j$ and its linearization at zero by
$T_j=D\mathcal R_j(0)$.
Thus $T_j$ is the isolated rule followed by projection. At order one
use $Q=A+B_{2R}$ only for estimates. Start with a preliminary step
to $r_0$ averaging every microscopic singleton, using protective
radius $2r_0$. These choices also fix the plane map below.

Here are the estimates needed for this map.
For a fixed large $L$ it is analytic in a uniform small ball in
(11), with bounded Taylor coefficients of order $k$ by $C_L^k$
in multilinear norm, including the enhanced output weight $e^{2 n_R(Q)}$
in absolute list sums. With at least one marked argument use total
output norm, total input norm on marked arguments, rooted norm on
others. The bound includes marked scalar increments with their
generating carriers. Restricting to test diameters at least $d$ gains
$C e^{-c d/R}$ in the ordinary norms. In particular
$$
 \|D\mathcal R_j(g)-T_j\|\le C_L\|g\|_r,\qquad
 \|T_j\|_{\rm rooted}\le C_* L^2,\qquad
 \|T_j\|_{\rm marked}\le C_* ,                                 \tag{12}
$$
where $C_*$ is absolute, and the derivative difference holds also
on marked arguments. The preliminary step has fixed constants depending
also on the microscopic range and $r_0$.

For justification, connectedness gives
$\operatorname{diam} A\le C r n_r(A)$ by packing separated boxes
along a path. A maximal $R$-separated subset of $A$ covers it by
$R$-balls. If there is more than one center, a path out of each
disjoint radius $R/3$ ball contributes at least $c Rr$ sites of
the $r$-thickening, using disjoint balls of slightly smaller radius.
Consequently
$n_R(A+B_{2R})\le C(1+n_r(A)/L)$.
These arguments hold in the periodic metric since all packing radii
fit in charts, even for a winding carrier. A short carrier fits in the
cutting square. Its output has bounded weight. A long singleton costs
at most $C e^{-M_*/2}$ relative to its input weight. Covering an
enlarged rooted block by $O(L^2)$ input blocks and using the
sup-norm contraction before projection proves the last two bounds
of (12).

For completeness the logarithm coefficient on $k$ labeled occurrences
with contact graph $G$ is bounded by $2^{k-1}\tau(G)\prod\|f_i\|_\infty$
where $\tau$ counts spanning trees. Indeed the transformed weight
factors over connected components. In square-free variables it is a
gas of connected blocks with exclusion by contact or overlap. Expanding
the product of exclusions as $1-1_{\rm incompatible}$ and factoring
graphs into connected components shows that the logarithm sums connected
graphs on blocks with alternating signs. In a fixed contact quotient
the absolute alternating sum is at most its tree count. Order the
edges strictly and group connected graphs by greedy spanning tree.
The possible extra edges are freely chosen among edges later than
all tree edges on the corresponding path, so the alternating sum per
tree is 0 or has modulus 1. Lift each quotient tree by choosing original
contact edges and an internal tree for each block. The resulting tree
with internal edges distinguished recovers the partition and the
choices, giving the factor $2^{k-1}$.

Paying $2 n_R(Q)$ costs at most $C k+(C/L)\sum n_r(A_i)$.
Root the tree at a mark or at an occurrence near the output norm block.
Possible children of $A$ meet $A+B_{5R}$, covered by
$C_L(1+n_r(A))$ input blocks by a maximal $r$-packing.
For $b$ children the remaining weight pays this polynomial by
$(1+x)^b e^{-x/2}\le C^{b+1} b!$.
Ordering children absorbs these factorials, and the number of rooted
ordered trees on $k$ labeled vertices is at most $4^k k!$.
Division by $k!$ gives the asserted analytic bounds, with projection
costing at most 2. Polarization or distributing a fixed number of
labels changes only the constants. One reserved weight gives the
diameter gain. For a finite-range preliminary step the same proof
uses bounded microscopic input sizes. In finite volume isolated interiors
are conditionally independent given their cuts and exterior, and the
other factors lie outside. Each term therefore has unchanged reference
integral. The convergent logarithm and its scalar reconstruct that
integral exactly. Absolute locally rooted sums define the plane and
infinite-strip maps without taking a logarithm of an infinite partition
function.

## 7. Zero-field estimates up to a small macroscopic scale

Choose $L$ sufficiently large for all strict inequalities below, then
$r_0$ as in [U]. All uses of the local reference estimates have **fixed**
scale ratios. We record exactly the plane information used. With
microscopic interaction relative to $K$ given by the coupling change
$\beta_c J-K$ and $\beta_c\lambda V$, the plane list $g_j$
after preliminary and successive steps satisfies
$$
 \|g_j\|_{r_j}\le C|\lambda|\gamma_0^j,\qquad 0<\gamma_0<1.
$$
For a single spin or bond $X$, put $d=1/8$ or $1$. Insert
$t X$ at its site, apply the preliminary transformation and multiply
its nonscalar linear coefficient by $r_0^d$. At subsequent steps use
$L^d D\mathcal R_j(g_j)$ with the **marked** anchor convention.
The resulting plane list is
$$
 u_j^X=Z_X v_j^d+o(1)\ \text{in }|\cdot|_{r_j},\qquad
 v_j^d=r_j^d\,\pi P_{r_j,z} O_d(z),                              \tag{13}
$$
on the single carrier $B_{r_j}(z)$ for $v_j^d$. Here $O_{1/8}$
is the spin, $O_1$ the average of the four incident bond products.
The lists are uniformly bounded. These are the plane estimates from
[U, (6.5), (7.4), Lemma 5.3]. In particular the averaged bond has
no extra factor of two. The same $Z_e$ applies to any one incident
bond. The temperature and the amplitudes are analytic near zero. This
is the step that uses square symmetry of the perturbation. We choose
consistent microscopic carriers and anchors with this construction.
At zero coupling (13) has $Z_X=1$.

### Deduction of the plane inputs

For clarity we give the argument of [U] specifying the temperature
and the role of rotational symmetry. Besides §2, [U, Prop. 4.1] gives
$|d_R(f)|\le C(s/R)^d\|f\|_\infty$ in each parity, with $d=1$
for even functions and $1/8$ for odd ones, and improves $b$ in
§2 to 3 for even quarter-turn invariant functions. Use also the nonzero
central plus-disk limits $R^d d_R(O_d)\to\kappa_d\ne0$ of [C]
(equivalently [U, Lemma 4.5]). By (4), $\|v_j^d\|_\infty\le C$.
Its response to the disk of radius $4R$ is $r^d d_R(O_d)$ by
nested conditioning, so $|d_R(v_j^d)|\asymp(r/R)^d$ for $R\ge r$.
Taking $R=r$ bounds its norm below. All constants are independent
of large $L$. For homogeneous backgrounds use the list $v_j$
with $r^{-2}v_j^1(z)$ at each anchor. Its rooted norm is comparable
to 1 by counting anchors. In marked norms each single line vector
also has norm comparable to 1. By the tower property modulo constants,
$$
       T_j v_j=L v_{j+1},\qquad L^d T_j v_j^d=v_{j+1}^d .
$$

Restrict homogeneous inputs to translation and square invariant
even lists. For an input of unit norm, sum its short terms at a common
anchor into $f$ supported in $B_s$ with $s=C M_* r$. In the
homogeneous case multiply this sum by $r^2$. Its sup norm is bounded
in either case, since the rooted sum includes every term anchored
in an $r$-ball. The short sum has the required parity and in the
homogeneous case quarter-turn symmetry around its anchor. Subtract
$v_j^d\,d_R(f)/d_R(v_j^d)$, with $d=1$ for backgrounds. The
coefficient has magnitude at most $C M_*^d$. All short terms at
this anchor have the same output carrier. The adjusted sum has zero
disk response, so its averaged and projected sup norm is at most
$C(1+M_*^d)(C M_*/L)^b$. In the output norm multiply by
$O(L^2)$ for homogeneous lists (undo the factor $r^2$ and count
anchors), or $L^d$ for normalized marks. Respectively $b=3$
or $b>d$, giving a bound tending to zero with $L$. The long
terms obey the same conclusion by §6. This estimate holds for every
representative modulo the input line since the line maps into the
next line. Thus the quotient contracts arbitrarily strongly.

Use uniformly bounded projections onto the lines, obtained by
norming functionals (Hahn–Banach), averaging over rotations for
even marked lists. Extend the real splittings to complex scalars.
The complementary norm is equivalent to the quotient norm with a
uniform factor. The linear operators in these coordinates are upper
triangular with diagonal entries $L,D_j$ for backgrounds and
$1,D_j^{(d)}$ for scaled marks. Lower blocks have norms at most a
prescribed $\rho<1$, and upper right blocks are bounded by $C_L$.

For homogeneous coordinates $(t_j,w_j)$ write the recurrence as
$$
 t_{j+1}=L t_j+B_j' w_j+f_j^1,\qquad
 w_{j+1}=D_j w_j+f_j^2 ,
$$
where $B_j'$ is the upper right block and $f_j$ is the analytic
quadratic remainder from (12). Choose $\rho<\gamma_0<1$ and use
the supremum sequence norm weighted by $\gamma_0^{-j}$.
For prescribed forcing and initial $w_0$, solve the second equation
forward, then set
$$
 t_j=-\sum_{i\ge j} L^{j-1-i}(B_i' w_i+f_i^1).
$$
The solution is unique in this space by iteration. The forward
forcing costs at most $1/(\gamma_0-\rho)$ in norm and the backward
sum costs at most $1/(L-\gamma_0)$ times its input norm. Substituting
the nonlinear forcing thus contracts a small ball of radius a fixed
multiple of $\|w_0\|$, since the remainder's Lipschitz factor
on a ball of radius $s$ is $O_L(s)$. Uniform analytic iteration
gives $t_0=\psi(w_0)$, analytic near 0 with $\psi(0)=0$.
In the preliminary list the $\beta$-derivative at $(K/J,0)$
is exactly $2J r_0 v_0$. Indeed the endpoint splitting gives twice
the incident average at each anchor, and the preliminary average
is linear at zero. Hence the equation $t_0-\psi(w_0)=0$ has
$\beta$-derivative $2Jr_0\ne0$. The analytic implicit function
theorem gives the desired branch and the bound on $g_j$.

Finally the scaled marked operators differ from the triangular
zero-background ones by $O_L(|\lambda|\gamma_0^j)$. Products
of the latter are uniformly bounded by summing the contracting
lower-block products in the upper right entry. Expanding the
perturbed products gives a uniform bound of the form
$C_L\prod_j(1+C_L|\lambda|\gamma_0^j)$.
Thus marked iterates are bounded. Their complementary components
are summable by the forward recurrence with summable forcing, and
the line coefficient has summable increments. This gives (13),
locally uniformly in the complex coupling, hence analytically.
For the incident average the initial source is the average of the
four separate bond sources, taken with the same marked endpoint.
Rotation invariance gives equal limiting line coefficients. At zero
coupling the averaged source and the spin source follow their line
vectors exactly, proving the asserted normalization.

### Cylinder background

Let $G_j$ denote the cylinder zero-field nonscalar background. We claim
$$
                 \|G_j\|_{r_j}\le C|\lambda|\gamma^j,
          \qquad \gamma_0<\gamma<1.                             \tag{14}
$$
First work on the infinite horizontal strip of $N$ rows. Restrict
$g_j$ to carriers whose one-step neighborhoods are in the strip.
The difference of the strip list from this restriction is a family
touching the free edge (within one step). Indeed an intact short output
uses exactly a plane kernel, a long singleton uses no kernel, and every
nonlinear carrier contains all the neighborhoods used to produce it.
The projection on an intact carrier agrees as well. Edge discrepancies
retain edge contact because an output contains its input carriers.
This applies from the preliminary step, with initial error $O(|\lambda|)$.

The linear map contracts an even edge family by any prescribed
$\rho>0$ after choosing $L$ large. The remaining reference input
[U, Prop. 4.6] is that, for a flat free edge and an even function in
$B_s(z)$ whose center is within $O(s)$ of that edge,
$\inf_c\|P_{R,z} f-c\|_\infty\le C(s/R)^2\|f\|_\infty$, for a
large fixed ratio and sufficiently large $s$. In our geometry the
window agrees locally with a flat half-plane. Take $s=C M_* r$.
Short anchors contributing to one output block are in a band of
length $O(R)$ and width $O(M_*r)$, covered by $C L(1+M_*)$
input blocks. Thus their norm factor after projection is at most
$C L(1+M_*)(C M_*/L)^2$. Long carriers cost at most
$C L^2 e^{-M_*/2}$. Both tend to zero. Choose $\rho<\gamma$.
By (12), if the error norm is $b_j$,
$$
 b_{j+1}\le \rho b_j+C_L\|g_j\|_{r_j}
             +C_L(\|g_j\|_{r_j}+b_j)b_j.
$$
The middle term bounds the entire leakage from the plane restriction.
Absorb the last factor into $(\gamma-\rho)b_j/2$ on a small ball.
Induction gives $b_j\le C|\lambda|\gamma^j$ after shrinking the
coupling interval. All scales considered fit the required edge windows.

Now project the strip list horizontally, retaining diameters less
than $M/100$ and one lift per anchor modulo $M$. This is bounded in
rooted norm by chart comparison. A connected test union of diameter
less than $M/200$ lifts uniquely once an anchor lift is fixed, with
identical contacts, kernels and weights. A discrepancy in projection
versus transformation requires at least a fixed fraction of $M$
in test diameter on one of the two sides, including discarded inputs,
discarded outputs and winding unions. For example a periodic union of
small diameter lies in a ball isometric to its plane lift, so winding
cannot occur there. For the projected output estimate one can root
at a lift of the output block, since retained output carriers are
small. The enhanced estimate in §6 bounds the error per step by
$C|\lambda|\gamma^j e^{-c M/R}$, and initially by
$C|\lambda| e^{-c M/r_0}$. With a local Lipschitz constant $K_0$
propagation to step $j$ costs at most
$$
 C|\lambda|\gamma^j\sum_{l=0}^j
       (K_0/\gamma)^l e^{-c(M/r_j)L^l}
 \le C'|\lambda|\gamma^j e^{-c' M/r_j}.
$$
For $M/r_j$ bounded below this follows by reserving half the
exponential. The small-ball induction closes by reducing $|\lambda|$.
This proves (14) and, in particular, separates the periodic error
from the physical-edge error.

### Single marks, including near-edge spins

Use $U_j^X(z)$ for the cylinder analogue of (13) with $G_j$.
Put $b(z)=\min(1+\operatorname{dist}(z,\text{end rows}),M/4)$
in lattice units. There is a fixed large $B_0$ such that for
$b(z)\ge B_0 r_j$,
$$
 |U_j^X(z)|_{r_j}^+\le C,\qquad
 |U_j^X(z)-Z_X v_j^d(z)|_{r_j}=o(1)\quad(j\to\infty)             \tag{15}
$$
uniformly along all admissible domains and such sites. For the
second claim we detail why a fixed separation ratio suffices.

Use as trial list the projection of $u_j^X$ keeping only carriers of
diameter below $M/100$ with intact one-step neighborhood. For a step
ending at $R\le b(z)/B_0$, the difference from applying the true
operator to this trial has ordinary marked norm at most
$$
               C e^{-c b(z)/R}
                 \big(|\lambda|\gamma^j+|u_j^X-Z_X v_j^d|_{r_j}\big).
                                                                    \tag{16}
$$
Indeed the zero-background linear rule agrees exactly on $v_j^d$.
For its remainder an exception must touch an end or exceed the
periodic chart cutoff, so the connected test carrier containing $z$
has the indicated size. The nonlinear derivative terms contain at
least one background. In lifting these terms the intact strip
coefficients agree with the plane ones. Any edge term forces the
same large diameter, and the strip-to-periodic error just proved
already has the required exponential. Apply (12) and the reserved
weight to these terms. This proves (16), with the fixed $L^d$
absorbed in the constant. Preliminary errors are $O(e^{-c b(z)/r_0})$.
Iterating with a uniform Lipschitz factor $K_1$ gives a bounded
sum with majorant $C K_1^l e^{-c B_0 L^l}$ for $l$ steps back.
For fixed $l$ the factor in parentheses tends to zero. Dominated
convergence and (13) prove the ordinary assertion and boundedness.
One more use of the enhanced output estimate on the last step
proves the first assertion, including the preliminary case separately.

For all sites we use the following weaker spin bound with
$d=1/8$ and $\eta=1/8$.
$$
 |U_j^\sigma(z)|_{r_j}^+\le
             C\max\{1,(r_j/b(z))^{d+\eta}\}.                    \tag{17}
$$
Beyond the last scale covered by (15), the unnormalized marked
derivative has norm at most $C_*+C_L\|G_i\|\le L^\eta$ by
(12), choosing $L$ large and then the coupling small. Each normalized
step therefore costs $L^{d+\eta}$. Where there is no such scale
start from the uniform preliminary bound. The last step may use an
extra fixed constant for the enhanced weight. Since the last covered
radius is comparable to $b(z)$ up to fixed factors if it precedes
$j$, this gives (17). In particular no boundary spin exponent for
the interacting model has been assumed.

## 8. Summed magnetic fields

In this section compare two flows on the **same lattice**. The first
has interaction $\lambda$, field $h$, and the second has zero
interaction and field $Z_\sigma h$. Use a bar for the latter, with
$\bar G_j=0$. Subtraction always refers to lists in the common
reference coordinates. Scalar backgrounds will cancel.

There is an anchor detail in using a homogeneous source. Give each
term carrying a magnetic insertion a separate type. Keep a background
$G_j$ of terms without such insertions and a list $W_j$ of all
terms with at least one. In connected coefficients with this type
present distribute the output anchor over the **magnetic input anchors**
only. An explicit energy label always takes priority over either type.
One can equivalently sum the two-color expansion and set its colors
equal after the last step. The expansion preserves the integral with
these choices because the choice of output anchor changes no immediate
function and subsequent isolated replacements are exact for any such
anchor. The estimates of §6 apply with the sum of the two norms.
Thus the linear magnetic term really propagates with the marked rule
of (13), even though its sum is estimated in rooted norm. For the
field-dependent map $\Phi_j(G,W)$ returning the next $W$, write
$$
 \Phi_j(G,W)=A_j(G)W+N_j(G,W),\qquad
 \|A_j(G)-T_j\|\le C_L\|G\|,\qquad
 \|N_j(G,W)\|\le C_L\|W\|^2.                                   \tag{18}
$$
The derivative in $W$ of $N_j$ is $O_L(\|W\|)$, that in $G$
is $O_L(\|W\|^2)$, as follows by the same absolute series. Norms
in step estimates always have the input and output radii from §6.

Put $x_j=(ar_j)^p$, with $p=2-d=15/8$. Denote the part linear
in $h$ (including the factor $h$) by $B_j$. Precisely,
$$
 B_j=h a^p r_j^{-d}\sum_z U_j^\sigma(z),\qquad
 \bar B_j=h Z_\sigma a^p r_j^{-d}\sum_z\bar U_j^\sigma(z).        \tag{19}
$$
The marked site becomes the anchor on removing its label. We prove
$$
 \|B_j\|+\|\bar B_j\|\le C_h x_j,\qquad
                      \|B_j-\bar B_j\|=o(x_j).                 \tag{20}
$$
All little-oh statements hereafter are along $j\to\infty$ with
$r_j$ inside the stopping range, including when $ar_j\to0$.

For a root $y$, a contributing carrier from $z$ must have
diameter at least $\operatorname{dist}(y,z)-r_j$, yielding
$C e^{-c\operatorname{dist}(y,z)/r_j}$ from the enhanced norm.
In a block of radius $r=r_j$, the sum of the weights on the
right of (17) is $O(r^2)$. For the portion with $b(z)<\delta r$,
$0<\delta<1$, it is $O(r^2\delta^{1-d-\eta})$ by
$C r\sum_{1\le u<\delta r}(r/u)^{d+\eta}$ at each end.
The inessential possibility $b=M/4$ is outside this portion.
Summing blocks with the exponential factor proves the bound and makes
this thin band negligible uniformly. For $b(z)\ge\delta r_j$
go back a fixed $l$ steps so $B_0 L^{-l}\le\delta$. At $j-l$,
(15) compares the two normalized spin lists up to $o(1)$ after
multiplication of the reference by $Z_\sigma$. For the last $l$
steps the derivative maps differ by $O_L(\|G_i\|)\to0$ by (12),
and all the relevant norms are bounded with $\delta$ fixed. Hence
the difference remains $o(1)$. Use ordinary norms within a fixed
multiple of $r_j$ of $y$, then (17) and the exponential for the
far tail. Taking $\delta\downarrow0$ proves (20). This treatment is
needed even though no output energy is at an end.

**Nonlinear control.** Choose $L$ so large that $C_*L^2+2<L^{2p}$
and $L(C_*+2)<L^p$, in addition to the earlier choices. Decrease the
coupling interval so the background contribution to each derivative
bound in (12), (18) is at most 1. Choose a sufficiently small physical
stopping radius $\epsilon>0$, depending also on $h$, and impose
$ar_j\le\epsilon$. Then
$$
 \|W_j-B_j\|+\|\bar W_j-\bar B_j\|\le C_h x_j^2,\qquad
                  \|W_j-\bar W_j\|=o(x_j).                     \tag{21}
$$
Indeed the preliminary remainder is $O_h(x_0^2)$ by finite-range
analyticity. For $R_j^{\rm mag}=W_j-B_j$ the recursion is
$$
 R_{j+1}^{\rm mag}= A_j(G_j)R_j^{\rm mag}+N_j(G_j,W_j).
$$
If $\|W_j\|\le (C_h+1)x_j$ with $C_h$ from (20), dividing by
$x_{j+1}^2=L^{2p}x_j^2$ gives a contraction plus a fixed constant.
Choose a uniform bound on the quotient, then $\epsilon$ so its
product with $x_j$ is at most 1 and the expansions remain in their
analytic balls. This proves the bound by induction for both flows.
Subtract the two recursions and divide by $x_{j+1}^2$. The difference
of $A_j$'s costs $O_L(\|G_j\|)$ times a bounded quotient. For
the nonlinear difference use
$$
 C_{L,h}\big(x_j^2\|G_j\|
       +x_j\|B_j-\bar B_j\|+x_j\|R_j^{\rm mag}-\bar R_j^{\rm mag}\|\big).
$$
By reducing $\epsilon$ the last term leaves the quotient multiplier
strictly below 1. All other normalized forcing tends to zero by (14)
and (20). A bounded sequence satisfying this inequality tends to zero
by the geometric sum, also for triangular arrays by splitting off a
fixed number of final steps. This proves (21). No smallness of $h$
is needed at the physical circumference scale.

## 9. Transporting energy insertions and taking the limit

Use labels $t_i$ for the uncentered bond products $X_i$.
In the barred flow use $Z_e X_i$ as the microscopic source at exactly
the same bond. At scale $j$ label set $S\ne\varnothing$ has
nonscalar coefficient $V_j^S$ and accumulated scalar $c_j^S$.
Scale both by $r_0^{|S|}$ at the preliminary step and rescale by
$L^{|S|}$ after each further step, including previously extracted
scalars. Thus, writing $t_S=\prod_{i\in S}t_i$,
$$
 \log\mathbb E_{\lambda,h} e^{r_j\sum_i t_i X_i}
   = \sum_S c_j^S t_S+
      \log\mathbb E_{\nu_j}\exp\big(\sum_S t_S V_j^S\big),        \tag{22}
$$
where lists inside expectations are summed as functions, and $\nu_j$
is the reference probability tilted by the nonscalar $G_j+W_j$.
This follows by the integral identity in §6 and the substitution
$t_i\mapsto L t_i$ at each step. All terms with an explicit energy
label can be combined regardless of magnetic type because their
anchor is always determined by the energy labels. Scalars are never
reinserted. We may discard singleton scalars on both sides when taking
coefficients of degree at least two.

Stop at the last $k$ with $ar_k\le\epsilon$. Take $\epsilon$
also sufficiently small that throughout this range the windows in
§7 fit, the marks have $b(z_i)\ge B_0 r_j$, and their pairwise
lattice distances are at least $D_0\ge c/a$ with $D_0/r_k$
large. Here $D_0$ can be taken as the minimum of those distances.
All are possible by interior separation, choosing the fixed radius
before sending $a$ to zero. Then $k\to\infty$ and
$\epsilon/L<ar_k\le\epsilon$.

**Singletons.** For a singleton let $U_j$ be its zero-field list
in §7, with the corresponding factor $Z_e$ in the barred model.
It is bounded and $|U_j-\bar U_j|=o(1)$ by (15).
Let $D_j(G,W)$ be the nonscalar one-label map, including multiplication
by $L$. By §6 it has norm at most $L(C_*+2)<L^p$ in the chosen
small balls (reduce $\epsilon$ if needed). The difference
$E_j(G,W)=D_j(G,W)-D_j(G,0)$ has norm $O_L(\|W\|)$, with
difference between the two flows bounded by
$C_L(\|W-\bar W\|+\|\bar W\|\,\|G\|)$ by analyticity. Put
$Y_j=V_j^{\{i\}}-U_j$. Then
$$
 Y_{j+1}=D_j(G_j,W_j)Y_j+E_j(G_j,W_j)U_j.
$$
Initially $|Y_0|=O_h(x_0)$. Division by $x_{j+1}$ yields
$|Y_j|=O_h(x_j)$. In the difference recursion the changes of
$D_j$ are $o(1)$, those of $E_j$ are $o(x_j)$ by (21), and
the change of $U_j$ is $o(1)$. The same strict contraction gives
$|Y_j-\bar Y_j|=o(x_j)$. This proves boundedness and $o(1)$
comparison of the field-dependent singleton lists. The estimate
specifically uses $15/8>1$.

**Several labels.** For every fixed $|S|\ge2$,
$$
 |V_j^S|_{r_j}+|c_j^S|\le C_S e^{-c_S D_0/r_j},\qquad
 |V_j^S-\bar V_j^S|_{r_j}+|c_j^S-\bar c_j^S|=o(1),             \tag{23}
$$
and the first bound holds also for the barred flow. Constants for the
sources may depend on $m$. To prove this, order subsets by size.
The update is linear in the old $S$-list and adds a polynomial in
proper nonempty sublists with coefficient operators analytic in the
small backgrounds. This follows by expanding over partitions of the
distinct labels in the connected series. The old scalar of that set
is multiplied by $L^{|S|}$ only. The marked estimates in §6
give bounded coefficients and bounded derivatives for the polynomial
on bounded sublists, without a volume factor. For a term assembled
from proper sublists, its connected test union contains the marks of
$S$, hence its diameter is at least $D_0$. This gives the reserved
exponential also for the scalar increment. Thus if $b_j^S$ is the
sum of the two norms in the first bound,
$$
 b_{j+1}^S\le K_S b_j^S+C_S e^{-c D_0/r_{j+1}},
 \qquad b_0^S\le C_S e^{-c D_0/r_0}.
$$
The initial bound uses the preliminary expansion. Iteration as in §7
gives the first bound, closing the size induction. To compare, start
$l$ steps before $j$, with $l$ fixed. The old difference propagated
through its own linear and scalar update costs at most
$2 C_S K_S^l e^{-c_S (D_0/r_j)L^l}$. At each of the last $l$
steps all other differences are $o(1)$ by the lower-order comparison,
(14), (21) and bounded derivatives. Take the upper limit first and
then $l\to\infty$. This proves (23). In particular a finite
exponential in the final separation ratio was **not** treated as
an error vanishing with the mesh.

At scale $k$, $O_{P,H,\epsilon,L}(1)$ rooted blocks cover all
anchors. By (14), (21) the two residual background functions thus
differ in sup norm by $o(1)$. Their normalized real laws on the
same reference spins have total variation distance $o(1)$, by
bounding the density ratio between $e^{\pm 2\|\mathrm{difference}\|_\infty}$.
All nonscalar marked functions are bounded and agree up to $o(1)$.
Extraction in the second logarithm of (22) uses only a finite polynomial
in their expectations and product expectations. With (23), the full
degree-$m$ coefficients in (22) therefore differ by $o(1)$.
Dividing by $(ar_k)^m$, which stays bounded away from zero, proves
$$
 a^{-m}\kappa_{\lambda,h}(X_1,\ldots,X_m)
 -Z_e^m a^{-m}\kappa_{0,Z_\sigma h}(X_1,\ldots,X_m)\longrightarrow0 .
$$
Expansion of the reference logarithm gives the set-partition weights
in (1). Section 5 completes the proof.

## 10. Scope and remaining gap

The allowed perturbations in this result include finite-range
nonplanar and multispin interactions, but require equal base couplings
and all square symmetries. In particular the proof gives no general
theorem for a single preferred diagonal or unequal horizontal and
vertical couplings. In the homogeneous plane step of [U], summing a
local remainder over a block costs two powers of scale ratio. The
improved remainder exponent 3 there uses quarter-turn symmetry.
An exponent 2 for a general even function fails to give that contraction.
A general solution would need control of the surviving metric
deformations, the critical trajectory and normalized marked directions,
as well as the corresponding reference cylinder. The zero-field
[energy theorem on a cylinder](https://arxiv.org/abs/2006.04458)
alone does not provide the summed spin estimates. We make no claim
that arbitrary signed potentials have a unique thermodynamic critical
point beyond the massless branch convention of §2. The external
preprint estimates remain explicit dependencies, not results verified
by the script.

## 11. What finite verification can check

The accompanying program tests the secular equation via polynomial
identities in a quadratic number field, the spectral power sums against
an independently enumerated transfer matrix, the boundary Pfaffian
and exterior-space signs, the powers in the estimates, and the cumulant
and tilt algebra by exact finite-cylinder enumeration. It also tests the
connected-list transformation against direct summation. The finite
examples test identities used in the proof. They cannot certify a
scaling limit, the estimates imported from [U], or the missing
anisotropic case.
