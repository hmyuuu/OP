# A monitored dual-unitary chain with a drift transition at fixed $q=4$

## Result and scope

For [Physics Commons PC-4566](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4566)
([catalogue](https://doi.org/10.5281/zenodo.25305118)), take a constant $`0<c<1/2`$.
The construction below uses a fixed product input, a first monitored layer and a
period-two monitored bulk. Every layer uses independent Bernoulli $p$ decisions
on **all** its disjoint nearest-neighbor bonds, including the first layer.
The input, unitary gates and projective resolutions are independent of $p$.
There is no feedback or postselection. Every outcome projector spreads to
unbounded Pauli weight under the subsequent unitary layers.

Let $S_\ell$ be the mean von Neumann entropy in bits of a contiguous interval
of $\ell$ sites, averaging over locations of measurements and their Born
outcomes. Take the infinite-chain limit first, then the long-time limit at
fixed $\ell$. We average the two origins modulo two, equivalently choosing
the origin of the brickwork by a fair coin. The two individual origins give
the same scaling, with the usual possible bounded staggering of a brickwork
circuit. Put

```math
 a=1-p/2,\qquad b=1-c,\qquad \delta=a-b=c-p/2.
```

Then $p_c=2c$. In particular $c=1/4$ gives $p_c=1/2$.
The following formulas concern $`0<p\le1`$.

```math
\begin{array}{ll}
 p<p_c: & S_\ell=\dfrac{(1-p)\delta^2}{a}\,\ell+O(1),\\[4pt]
 p=p_c: & S_\ell\sim
 2\sqrt{2/\pi}\displaystyle\sum_{u\in\{1-c,c\}}
 u\sqrt{\dfrac{1-p_c u}{p_c u}}\,\sqrt{\ell},\\[6pt]
 p>p_c: & S_\ell\ \text{converges to a finite constant.}
\end{array}
```

We also obtain an exact length exponent $2$ from the exponential tail of
the entropy's discrete curvature, and a quadratic onset of entropy density.
The unmonitored endpoint is volume law too.

A feature of this example is essential to its interpretation. A local
measurement in the first layer changes the density of a conserved moving
label. The bulk turns the imbalance of two such densities into a bias of
entanglement paths. The transition is along the common-rate line specified
above. If the first-layer rate is held fixed independently, varying the
strictly positive bulk rate alone does not reverse this bias. This is a
solvable, initial-condition-dependent family with degenerate projectors.
It makes no prediction for the critical point or conformal data of generic
random dual-unitary gates with single-site Pauli measurements.

## 1. Circuit

A site has a flag $F$ and a data qubit $D$, in that order. Write $0$
for flag $+$ and $1$ for flag $-$, distinct from data states
$|+\rangle_X=(|0\rangle+|1\rangle)/\sqrt 2$. The bulk gate is

```math
 W|f,x\rangle |g,y\rangle=(-1)^{xy}|g,y\rangle |f,x\rangle .
```

The data undergo a fermionic SWAP and the flags an ordinary SWAP. This
is a monomial unitary in both directions. For input labels $A,B$ and
outputs $C,D$ its nonzero entries require $C=B,D=A$, so each pair
$(A,C)$ fixes exactly one $(B,D)$ with unit modulus and conversely.
One-site unitaries on any leg preserve both unitarities, being local
unitaries or their transposes on the two matrix factorizations.

**First layer.** On bond $(2i,2i+1)$ start with the left and right sites in

```math
 |0\rangle_F |+\rangle_{X,D},\qquad
 \sqrt c\,|0\rangle_F |+\rangle_{X,D}+
 \sqrt{1-c}\,|1\rangle_F|0\rangle_D
```

respectively. Apply $W$ followed by a Hadamard on the right output data
qubit, as one dual-unitary gate. Call the outputs $`L_i,R_i`$, in spatial
order. The state has $F_R=0$ and the remaining registers are

```math
 \sqrt c\,|0\rangle_{F_L}|\Phi^+\rangle_{D_L D_R}
 +\sqrt{1-c}\,|1\rangle_{F_L}|00\rangle_{D_L D_R}.
```

Indeed the right data bit after the Hadamard copies the left data bit.
With probability $p$ projectively read $F_L$ in $Z$ and the pair
$`(F_R,D_R)`$ in the Bell basis, as a single eight-outcome measurement
with identity on $D_L$. Use the Bell kets and projectors

```math
 |B_{rs}\rangle=2^{-1/2}\sum_{x=0}^1(-1)^{sx}|x,x\oplus r\rangle,
 \qquad B_{rs}=|B_{rs}\rangle\langle B_{rs}|.
```

Here $|\Phi^+\rangle=|B_{00}\rangle$.

**Bulk.** For layers $k=1,\ldots,t$ use the alternating brickwork beginning
with bonds $(2i+1,2i+2)$. Ray $R_i$ meets $L_{i+k}$ in layer $k$.
Apply $W$, then, independently with probability $p$, the following
pair measurement. Let $E$ be the $R$ output for odd $k$ and the $L$
output for even $k$, and $G$ the other output. In tensor order
$`F_E,F_G,(D_L,D_R)`$, write $e_f=|f\rangle\langle f|$. The projectors are

```math
 \begin{split}
 P_{f,00}&=e_f\otimes
       (e_f\otimes I_4+e_{1-f}\otimes B_{00}),\\
 P_{f,rs}&=e_f\otimes e_{1-f}\otimes B_{rs},\qquad (r,s)\ne(0,0).
 \end{split}
```

They are orthogonal and sum to identity. Each measurement reveals $F_E$.
This is a fixed Lüders measurement, with the coherent sum in $P_{f,00}$.
For fixed flags the data are Bell measured if flags differ and pass through
if equal. We justify using fixed flags in the entropy calculation in §5.

**Spreading.** Under conjugation by $W$, a data $X$ or $Y$ moves with
its ray and deposits $Z$ on the ray it crosses. Data $Z$'s move without
depositing anything. The same transport without deposits holds for all
flag Paulis. Each bulk projector contains a nonzero data $XX$ Pauli
component from its Bell summand, for example in its flag-identity component.
The two output rays fly apart. After $s$ more unitary layers the component
has nontrivial data support on both fronts and on the $2s$ distinct
counterpropagating rays encountered, filling the $2s+2$ sites.
Each first-layer projector contains $`X_{F_R}X_{D_R}`$ with a nonzero
coefficient and likewise develops at least $s+1$ sites of support.
Conjugation permutes the Pauli basis up to signs, so there is no cancellation.
This is spreading of the measured projectors themselves. Even restricted to
the opposite-flag sectors the Bell operators spread. The model retains
ballistic diagonal observables and does not require chaotic scrambling.

## 2. Resolving flags and counting entropy

Temporarily refine the record by reading **all** final flags in $Z$.
Moving these projectors back along the rays through the diagonal-in-flags
bulk measurements and through $W$ is exact. Thus for this refinement we
can resolve all flags immediately after the first layer. Summing over
subsequent Born outcomes leaves their initial distribution unchanged.

Within one cell the $L$ flag is positive with probability $c$ whether
the first measurement fires or not. Without a measurement the $R$ flag
is positive. With one, a Bell ket on $`(F_R,D_R)`$ gives a fair $R$ flag
on refinement, independently of the $L$ flag. The initial $F_R=0$
makes the Bell bra select one definite value of $D_R$, hence also of
$D_L$. Reading $F_R$ on the outgoing Bell ket fixes the new $D_R$.
Consequently

* all individual ray flags are independent, with positive probabilities
  $a$ on $R$ and $c$ on $L$,
* a bottom data Bell link occurs precisely for an unmeasured first bond
  with positive $L$ flag, with probability $w=c(1-p)$. Its two flags
  are positive,
* otherwise both bottom data qubits are definite computational states.
  Given a positive $R$ (respectively $L$) the bottom link probability
  is $w/a$ (respectively $w/c$).

The data can be treated by a matching argument even though $W$ generates
phases between crossing pairs. Here are details, also keeping track of which
local outcomes determine a reduced state. Work on a finite open chain with
idle unmatched ends, and introduce the data Majorana operators

```math
 \gamma_{j,1}=\Big(\prod_{m<j} Z_m\Big)X_j,\qquad
 \gamma_{j,2}=\Big(\prod_{m<j} Z_m\Big)Y_j .
```

They square to identity and anticommute at unequal indices by the Pauli
relations. With resolved flags the data state is stabilized by a perfect
matching of the Majoranas, each matched pair having a specified eigenvalue
of $`i\gamma_u\gamma_v`$ for a chosen order of $u,v$. On-site matching
gives $-Z_j$. Between adjacent sites $j,j+1$ the bilinears using
indices $2,1$ and $1,2$ give $`-X_jX_{j+1}`$ and $`Y_jY_{j+1}`$,
respectively, which resolve the Bell basis. This proves the assertion
initially. Direct Pauli conjugation shows the data part of $W$ swaps
the two sites' Majoranas, preserving their second indices.

When measuring $`i\gamma_u\gamma_v`$, a preexisting match gives a determined
answer. Otherwise the new matches are $u,v$ and their former partners
$u',v'$. The old two stabilizers anticommute individually with the
measurement, and their product commutes. Multiplying that product by the
measured signed bilinear gives the signed match of $u',v'$. The other
matches are unchanged. Taking the two commuting bilinears for a Bell
measurement proves the following path rule. At a Bell event connect the
two incoming data legs to one another and the two outgoing legs to one
another. Otherwise let them cross following the swap. At the bottom join
linked partners and stop a path at a definite $Z$ site. Each data path
carries two Majorana lines. Two distinct connected top sites share two
matches, and a path stopping at a definite bottom site pairs its two lines
back into an on-site match at the top. This follows by concatenating the
two one-to-one line connections at each turn. In particular signs of top
bilinears are determined by the local signed connections along their own
paths alone, by the multiplication rule above. Closed components only
constrain which records have nonzero probability.

For a contiguous interval every product of matching stabilizers lies
entirely inside it exactly when every selected Majorana lies inside.
Indeed the leftmost and rightmost occupied sites of a nonempty even
monomial are in its Pauli support, and the Jordan-Wigner prefixes cancel
outside them. Tracing the stabilizer projector
$`\prod_j (I+g_j)/2`$ over the complement therefore keeps just the internal
matches. If there are $m$ such matches, the reduced state is a normalized
projector of rank $2^{\ell-m}$, since the disjoint bilinears are independent
and every nonidentity product is traceless. Thus the entropy is the number
of sites in the interval paired to sites outside it. This count is independent
of data outcomes, including their signs. Using ordinary unsigned swaps
without proving that the crossing phases are harmless would miss the
operator spreading in this calculation.

## 3. One path is a persistent walk

Start at a top $R$ site and trace into the past. At a swap the path
moves left and continues down an $R$ ray. At a Bell event it moves left
and heads up an $L$ ray. The latter can again turn down at the next
Bell event it encounters. The whole path moves strictly left, including
the bottom link if used. A path from a top $L$ site moves strictly right.

More explicitly, index the bulk vertices by $(i,j)$ where $`R_i,L_j`$
meet and $1\le j-i\le t$. A leftward path leaving a vertex downwards
goes to $(i,j-1)$, and one leaving upwards goes to $(i-1,j)$.
In the first case it tests a fresh $L$ flag there, in the second a
fresh $R$ flag. All flags of distinct rays are independent, including
within a bottom cell. All tested measurement coins are fresh. We test
only the flag of the encountered ray, never its bottom-link information
until the path reaches the bottom. The rightward construction follows
by reflection, interchanging $R,L$. This exploration uses the marginal
law after summing over quantum outcomes. Independence of different paths
is unnecessary.

There are two classes of opposite flags. Index them by the kind of
positive ray on which the walk can start, and let $u$ be the density of
that kind and $v$ the density of the opposite negative kind.

```math
\begin{array}{c|cc|cc}
 i &\text{positive}&\text{negative}&u_i&v_i\\ \hline
 1 &R+&L-& a & b\\
 2 &L+&R-& c &1-a
\end{array}
\qquad u_i-v_i=\delta .
```

For a positive start set $\alpha=pv,\ \beta=pu$. Begin at height
$h=0$ with incoming direction $D$ (down). At every vertex the next
direction has transition matrix in order $D,U$

```math
 T=\begin{pmatrix}1-\alpha&\alpha\\ \beta&1-\beta\end{pmatrix}.
```

Increase $h$ by one on leaving down and decrease it by one on leaving up.
The top exit is $h=-1$, the bottom exit $h=t$, because the first
vertex is in layer $t$. A negative start swaps $\alpha,\beta$.
Each vertex accounts for one unit of spatial displacement. In fact a
vertex in layer $k$ has center $2i+k+1/2$. Consecutive centers differ
by one horizontally, with half a step at entry and exit. A return at
step $2n+1$ thus pairs sites at distance $2n+1$.

Write $H_{i,t}$ for the probability of bottom exit before top exit
from a positive start of class $i$. A negative start reaching bottom
terminates at a single. For a positive start, the other flag in the
exit cell is still untested. For example, descending $R_i$ to the
bottom has so far tested only $L_j$ with $`j>i`$, and only $R_k$
with $k\ge i$. Thus a bottom link is available with probability
$w/u_i$, conditional on arrival. Crossing it puts the path on a
positive ray of the other class, now traveling up. In the leftward
example, from $L_i$ the next $R$ tested is $R_{i-1}$, and all
subsequently encountered ray indices are below $i$. All new flags
and coins are fresh. Reflecting height, this second segment has top
exit probability $H_{3-i,t}$. If it returns to the bottom it does
so on a negative ray and stops. There cannot be a second bottom link.
For either orientation of the starting site, the unconditional probability
of a top partner via the bottom is therefore

```math
 d_t=wH_{1,t} H_{2,t}.
```

Its distance is at least $2t+1$.

### Exit estimates and the first-return law

Here and below $`0<p\le1`$, so $`0<\alpha,\beta<1`$ for every class.
An exit from a finite strip occurs almost surely and its expected number
of steps is $O_{p,c}((t+1)^2)$. For an elementary proof let
$\sigma_n=+1,-1$ encode $D,U$, $K=1-\alpha-\beta$ and
$m=(\beta-\alpha)/(\alpha+\beta)$. The process
$`Y_n=h_n+K \sigma_n/(1-K)`$ has constant conditional mean increment $m$,
since $`\mathbb E[\sigma_{n+1}\mid \sigma_n]=\beta-\alpha+K \sigma_n`$.
Stop at exit or after $N$ steps. For $m\ne0$, summing conditional
expectations and bounding the stopped height gives mean stopped time
$O_{p,c}(t+1)$. For $m=0$ the conditional variance of the increment
is bounded below by
$`4\min(\alpha(1-\alpha),\beta(1-\beta))/(1-K)^2>0`$.
Summing the expected increments of $Y_n^2$ gives the quadratic bound.
Now let $N$ increase. This proof applies also after exchanging directions
or reflecting the strip.

There is also a direct formula for penetration through the strip. Let
$`D_h,U_h`$ be the bottom hitting probabilities with incoming direction
$D,U$ respectively, with $`D_t=1,\ U_{-1}=0`$. For $`0\le h<t`$,

```math
 \binom{D_h}{U_h}=T\binom{D_{h+1}}{U_{h-1}}.
```

Writing $`J_h=D_h-U_{h-1}`$ gives
$`J_{h+1}=(1-\beta)J_h/(1-\alpha)`$ and
$`D_{h+1}-D_h=\alpha J_h/(1-\alpha)`$. Since $`J_0=D_0`$, summing gives

```math
 H_{i,t}=D_0=
 \left[1+\frac{\alpha}{1-\alpha}\sum_{j=0}^{t-1}
 \left(\frac{1-\beta}{1-\alpha}\right)^j\right]^{-1}.
```

In particular at balance $H_{i,t}=(1-\alpha)/(1-\alpha+t\alpha)$.
For both classes together this gives $d_t$ of order $t^{-2}$ at
criticality, even though at every fixed positive imbalance it has a
nonzero limit. This concerns the refined paths through the bottom.

On a half-line, let $f_n(\alpha,\beta)$ denote the probability of first
exiting at the top on step $2n+1$, with incoming $D$. Let $F(z)$
be its series in $z^n$, and $G(z)$ the analogous series with incoming
$U$. A first step down requires a return to the starting level (from
one lower level with incoming $D$), followed by another exit attempt
with incoming $U$. Consequently

```math
 F=\alpha+(1-\alpha)zFG,\quad G=1-\beta+\beta zFG,\qquad
 F=\alpha+KzF+\beta zF^2.
```

In particular, defining $A=(1-\alpha)(1-\beta)$, $B=\alpha\beta$,
$\lambda=(\sqrt A+\sqrt B)^2$, $\mu=(\sqrt A-\sqrt B)^2$, one has

```math
 F(z)=\frac{1-Kz-\sqrt{(1-\lambda z)(1-\mu z)}}{2\beta z},
 \qquad F(1)=\min(1,\alpha/\beta).
 \tag{1}
```

The branch is fixed by $F(0)=\alpha$, and evaluation at one is by
monotone convergence. As $t$ grows, the event of returning to the top
before hitting the bottom increases to the event of a finite return.
Hence

```math
 H_{i,t}\longrightarrow H_i=(1-v_i/u_i)_+,\qquad
 d_t\longrightarrow d=wH_1H_2=(1-p)(\delta_+)^2/a .
 \tag{2}
```

## 4. Interval law and critical scaling for the refinement

For a finite strip the probability of a first top return at step $2n+1$
before bottom exit increases to $f_n$. Equation (1) gives
$`u f_n(pv,pu)=v f_n(pu,pv)`$, as $\beta F$ is symmetric in the two
transition probabilities. Thus an $R$ endpoint has the same limiting
unconditional weights of finite top returns to its left as an $L$
endpoint has to its right, namely
$`g_n=\sum_{i=1}^2 u_i f_n(pv_i,pu_i)`$.
For distance $r$, exactly $\min(r,\ell)$ sites would leave the
interval going left, and as many going right. Each orientation has
probability $1/2$ under the origin average. Bottom-mediated partners
are outside for $2t+1\ge\ell$. By monotone convergence for the finite
returns and (2) for the bottom contribution, the limiting entropy is

```math
 \boxed{\displaystyle S_\ell=\ell d+
     \sum_{n\ge0}\min(2n+1,\ell)\,g_n .}
 \tag{3}
```

At fixed staggering one counts left-moving and right-moving searches on
alternating sites. The error relative to (3) is at most $`\sum_n g_n\le1`$
for either staggering. All statements on growth can equivalently be taken
stroboscopically. In the area phase the staggered sums also saturate along
each fixed parity of interval length.

For completeness we extract the coefficients of (1) without assumptions
about a scaling limit. For $n\ge1$,

```math
 f_n=\frac{1}{2\pi\beta}
       \int_\mu^\lambda x^{n-1}\sqrt{(\lambda-x)(x-\mu)}\,dx
 \ \sim\ C(\alpha,\beta)\lambda^n n^{-3/2},\qquad
 C=\frac{\sqrt{\lambda(\lambda-\mu)}}{4\beta\sqrt{\pi}} .
 \tag{4}
```

To verify the integral, put $M=(\lambda+\mu)/2,\ R=(\lambda-\mu)/2$.
After $x=M+R\cos\theta$, the integral of the square root divided by
$y-x$, $`y>\lambda`$, is
$\pi(y-M-\sqrt{(y-\lambda)(y-\mu)})$.
This follows by dividing $R^2\sin^2\theta$ by $y-M-R\cos\theta$
and integrating the reciprocal via $\tan(\theta/2)$.
Set $y=1/z$ and divide by $2\pi\beta$ to get $F(z)-\alpha$.
For the asymptotic use $x=\lambda(1-s/n)$. After taking out
$\lambda^{n+1/2} n^{-3/2}$, the integrand extended by zero is bounded for
$n\ge2$ by $\sqrt{\lambda-\mu}\sqrt{s}e^{-s/2}$, and the limiting
integral is $\sqrt{\lambda-\mu}\sqrt{\pi}/2$.

For unequal rates

```math
 1-\lambda=\frac{(\alpha-\beta)^2}
 {(\sqrt{\alpha(1-\beta)}+\sqrt{\beta(1-\alpha)})^2}>0 .
 \tag{5}
```

Thus the sum in (3) tends to a constant off criticality. On the area
side the constant is explicitly

```math
 \sum_{i=1}^2 u_i\left(1+
 \frac{2(1-pv_i)}{p(v_i-u_i)}\right),
```

since differentiating the quadratic at $F(1)=1$ gives
$F'(1)=(1-\alpha)/(\alpha-\beta)$. On the volume side (2) gives the
positive slope. The entropy itself detects the exponential scale.
With $S_0=0$, $`2S_r-S_{r-1}-S_{r+1}`$ equals $g_n$ at $r=2n+1$
and vanishes at even $r$. Define the length by the inverse exponential
decay rate on the odd subsequence. By (4) it is
$`\xi=-2/\log\max_i\lambda_i`$, with the rates of class $i$ used in
$\lambda_i$. Equation (5) gives $\xi\asymp |p-p_c|^{-2}$, since
$\alpha-\beta=-p\delta$ and both critical rates lie strictly between
zero and one. This is an entropy length, without any identification with
the two-point function of a particular spin.

At $p=2c$, both classes are balanced. In each,
$\alpha=\beta=s=p_c u,\ \lambda=1$, and
$C=\sqrt{(1-s)/s}/(2\sqrt{\pi})$. The linear term vanishes. Splitting
the sum at $n=\lfloor(\ell-1)/2\rfloor$, the two parts of
$\sum_{n\ge1}\min(2n+1,\ell)n^{-3/2}$ each give
$2\sqrt{2\ell}+o(\sqrt{\ell})$ by integral comparison. Replacing the
tail by (4) incurs relative error tending to zero, as any fixed initial
segment is bounded. This proves the stated critical coefficient and
exponent for the whole family.

## 5. The actual record and order of limits

The refinement in §2 cannot simply be assumed to preserve entanglement.
We show that for each fixed interval the true and refined averages
differ by $o(1)$ as $t\to\infty$, uniformly once the boundaries
are sufficiently far away.

Take the spatial window extending $M_t=(t+1)^4$ sites on each side
of the interval. For the flag test include all rays touching this window
or either adjacent site at times $0,\ldots,t$. This includes the other
site of every bond needed to decide whether a path leaves the window,
including at the bottom. There are $O(M_t+t+\ell)$ rays and we take the ends
far enough away that they do not reflect. Each such flag is explicitly
revealed whenever its ray is on the designated side $E$ of a measured
bond. The probability any of them fails to be so revealed is at most

```math
 O(M_t+t+\ell)\,(1-p)^{\lfloor t/2\rfloor}.
```

This estimate uses only the independent measurement decisions, with no
assumption about outcome independence. Under the refined law, by §3
the probability any data path from the interval leaves the window is
$`O_{p,c}(\ell(t+1)^2/M_t)`$ by Markov's inequality. There are at most
two strip segments per path, and one bottom link. The bound applies up
to first departure, since the local exploration couples to that on
an infinite strip.

If the flags are revealed, the event that all these paths close within
the window is decidable from the **actual** record. At unequal flags
even the joint outcome $P_{f,00}$ specifies a definite Bell outcome.
The first-layer record and known flags also specify the bottom
connections and signs. On the good event every refinement compatible
with that record has the same interval flags, internal Majorana
matches and signs by §2. All give the very same reduced state.
Moreover any two different refinements then differ on a flag in the
complement at the final time, so taking the partial trace kills the
cross terms. The unrefined reduced state equals that common state.
Both entropies are bounded by $2\ell$ bits even on the exceptional
event. Multiplying this bound by the sum of the two failure bounds
proves the required convergence. In particular (3) is for the
Born-weighted mean of conditional pure-state entropies.

Here are details ensuring that the inner, infinite-chain limit is
well defined. For fixed $t$ and $`p<1`$, on either side of a fixed
interval there is almost surely a strip wider than $4(t+2)$ with
no measurements in any layer, including the preparation. Disjoint
candidate strips separated by a few sites give independent trials
with positive probability. In computing expectations of interval
observables with the record projectors inserted, propagate backwards
through the circuit. Inside and exterior insertions across such a strip
have disjoint backward cones, since each layer enlarges support by
at most one site on either side. Unitary gates away from these cones
cancel. The product input factors the expectation, so exterior record
factors cancel in the conditional state. Equivalently the marginal
law and normalized interval state for the enclosed record stabilize
once both strips and their cones fit. The entropy bound controls the
probability that a strip has not yet been found. For $p=1,\ t\ge2$,
both flag orientations away from the ends are read with certainty in the bulk. The
finite-strip exit estimate with a growing window gives convergence
of the matching count at fixed $t$. Only $t\ge2$ is needed for
the outer limit.

At $p=0$ no refinement is needed. After preparation each pair is a
Schmidt pair with weights $1-c/2,c/2$, with a common data bit on the
two sites and orthogonal states of each endpoint for its two values.
The gates thereafter only transport endpoints and add phases in those
bits. At $2t+1\ge\ell$, each endpoint in the interval has its mate
outside. Tracing those mates removes every off-diagonal element in
the endpoint basis and the diagonal law is the product of the initial
weights. Hence $`S_\ell=\ell h_2(c/2)`$, where $h_2$ is binary entropy.
The $p\downarrow0$ and long-time limits need not commute.

## 6. Relation to the sources and reproducibility

[Bertini, Claeys and Prosen, Rev. Mod. Phys. 98, 025001](https://doi.org/10.1103/yx73-dk86)
([preprint](https://arxiv.org/abs/2505.11489), discussion immediately before
“Operator dynamics”) distinguish numerical transitions from solvable dynamics
with restricted spreading. [Claeys, Henry, Vicary and Lamacraft, Phys. Rev.
Research 4, 043212](https://doi.org/10.1103/PhysRevResearch.4.043212)
([preprint](https://arxiv.org/abs/2207.00025), Eqs. 21–23) obtain a
rate-reflection symmetry and square-root scaling throughout $`0<p<1`$
for their restricted Bell construction. Here the gate on the measurement
fronts gives growing Pauli strings, and a positive and a negative ray
are generally encountered at different rates. This breaks the balance
of the first-return process. Its square-root law survives at a single
interior rate. The two signs of the imbalance have different physical
effects because only positive rays can carry a bottom link. The model
would lose its volume term if those links were removed.

[Kumar et al., Phys. Rev. B 109, 014303](https://doi.org/10.1103/PhysRevB.109.014303)
([preprint](https://arxiv.org/abs/2310.03078), Secs. IV–V) analyze random
dual Clifford and dual Haar ensembles numerically. The present existence
result uses neither ensemble. In particular the universal properties
proved here concern this whole one-parameter family, with no claim of
stability to generic perturbations. The first measured layer and the
choice of order of limits are part of the result. The linked problem
statement asks for a family and does not impose identical measurement
bases in all layers, rank-one measurements, or loss of initial memory.

Run `python3 -B verify_all.py` with standard Python 3.8 or later. It uses
integer amplitudes and rational probabilities. The four-site test uses
$c=1/3$, the first bond layer and three open-chain bulk layers. It
enumerates measurement patterns and nonzero outcomes, verifies the flag
marginals and checks every proper interval's reduced Gram matrix against
the predicted flat spectrum for each refinement. Where exterior flags
remain coherent and the relevant paths are fully resolved, it also compares
the actual and refined density matrices directly. A separate brickwork
enumeration tests returns up to distance seven, including the bottom link.
Further checks use rational absorbing-chain solves and first-return
coefficients. Negative controls remove dual unitarity, spreading or
measurement completeness. These are finite checks of the construction.
The asymptotics and limit arguments are proved above.
