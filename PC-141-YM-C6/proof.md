# A shrinking energy window for the 4D SU(2) Wilson plaquette

**Open block · Physics Commons PC-141 / YM-C6 — 4D SU(2) plaquette correlation length at weak coupling.**

**Route A — fixed-lattice reflection positivity and transfer-matrix bounds.** Keep the lattice spacing at one. At the time-reflection cut, retain the constant and four-link quaternion terms of the Wilson kernel to bound the centered one-step covariance from below. Then use link integration by parts and the cubical Hodge identity to control finite differences of the covariance. At separations $n,2n,4n$, positivity turns those estimates into a lower bound on the spectral weight in a shrinking interval of strictly positive lattice energies. The verifier checks the finite algebra and rational inequalities. The infinite-volume argument is given below.

**Partial result.** The plaquette mass is finite and tends to zero as the Wilson coupling parameter $\beta_W$ grows. Strict positivity of that mass at each fixed sufficiently large $\beta_W$ remains open. All limits here concern the Wilson lattice model at fixed spacing.

## 1. Statement

Use unit lattice spacing on $\mathbb Z^4$, time direction 0, and positive links with reverse links given by inversion. Write $`P_p=\frac12\mathrm{ReTr}U_p`$ for the defining plaquette. Count each elementary square once. The weight relative to product Haar probability is proportional to

```math
 \exp\{\beta\textstyle\sum_p P_p\},\qquad \beta=\beta_W=2b
```

in the collection's YM-A1 convention. Let $P_t$ be the translate by $t$ time steps of the spatial 12 plaquette at the origin. In the state under consideration put

```math
 C_b(t)=\mathrm{Cov}(P_0,P_t)
       =\int_{[0,1]}\lambda^t\,d\nu(\lambda),\qquad t=0,1,\ldots.
```

All centerings are in that state. The unnormalized real trace multiplies $C_b$ and $\nu$ by four and leaves the rate unchanged.

**Theorem.** Take any infinite-volume translation-invariant Wilson Gibbs law with this positive moment representation. This includes periodic-box limits and almost every component of each such limit under the full translation group, with the measure recentered in each component. For $\beta\ge1$,

```math
 \beta^2 C_b(0)\le10^6 .
```

For periodic limits and almost every translation-ergodic component, Section 2 also proves
$`C_b(1)\ge\beta^4 e^{-28\beta}/[16(64+\beta^4)]`$ for **all** $`\beta>0`$.
For every integer $n\ge100$ with $\beta\ge10^{120}n^{20}$,

```math
 \boxed{\displaystyle
 \beta^2 \nu\big([2^{-18/n},2^{-1/n}]\big)\ \ge\ 10^{-6} n^{-8},
 \qquad \beta^2 C_b(n)\ge n^{-8}/200 .}                         \tag{1}
```

In particular, at all $\beta\ge10^{160}$ the one-step pairing is positive and

```math
 0\le m_P(b)=-\lim_{t\to\infty}t^{-1}\log C_b(t)
 \le \frac{18\log 2}{\lfloor\beta^{1/20}/10^6\rfloor}.
                                                               \tag{2}
```

Thus $m_P(b)\to0$ uniformly in the indicated states. The constants give a sufficient asymptotic range only. The bound in (1) excludes both the zero eigenvalue and any atom at the vacuum eigenvalue as explanations for the detected signal. It allows arbitrarily low energies and does not imply exponential decay. We make no assertion of thermodynamic uniqueness, purity of any direct periodic limit, a physical-scale mass or a solution of the parent problem.

We also obtain the sharp ordered limit
$`\lim_{t\to\infty}t^8\lim_{\beta\to\infty}\beta^2 C_b(t)=3/(2\pi^4)`$.
Section 9 gives the corresponding uniform absolute error for the leading covariance. Sections 2–8 prove (1)–(2) independently.

**Proof idea.** In a frame obtained by transport along the time line, three differences of one curvature insertion admit a quantitative integration-by-parts identity. The differences make the required inverse Laplacian summable with one distance weight. The identity controls a fourth cumulant after differencing, without assuming a Gaussian infinite-volume law. In the plaquette covariance an unknown nearly constant part of the two-point function then produces a second power law alongside the squared Maxwell kernel. Testing at three scales controls this term by positivity and locates spectral weight in a finite energy interval.

## 2. States and the positive moment representation

A Wilson Gibbs law means that conditionally on the other links, any finite set has the indicated Haar density using all plaquettes meeting that set. Periodic laws have subsequential local limits by compactness, with all periods tending to infinity. Here and throughout, local convergence is tested on fixed finite link sets. The finite conditional formula on continuous local tests passes to these limits because its kernel is continuous and local. They are translation invariant. The same formula applied to the star of a vertex gives invariance under a gauge rotation there, including for any Gibbs law used below.

Here are details establishing the moment assertion even for mixtures. It suffices to use the process of spatial links on successive slices. In a finite spatial torus write $u,v$ for slice configurations. Let $`V(u)=\exp[(\beta/2)\sum_{p\text{ spatial}}P_p(u)]`$, and put

```math
 K_0(u,v)=\prod_e e^{\beta\,u_e\cdot v_e},
```

using unit quaternions and the real Euclidean dot product. This is a positive kernel by the exponential series of tensor powers. It commutes with simultaneous spatial gauge rotations since these act orthogonally. Integrating the intervening temporal links averages $v$ over its local gauge group, since the temporal plaquettes compare $u_e$ to $`g_x v_e g_y^{-1}`$ on $e=xy$. Thus the slice operator is $L=V K_0 \Pi V$, where $\Pi$ is the orthogonal gauge average. It is positive, selfadjoint and has a bounded continuous kernel. The slice density around the time circle is the cyclic product of these kernels, up to normalization.

For either time reflection, through a slice or between slices, this gives
$\mathbb E[\overline{F\circ\theta}F]\ge0$ for tests on one half. Indeed, at each fixed slice integrate the common configuration, and at each cut link between slices split the positive kernel as an inner product of feature vectors. Such vectors follow directly by projecting the tensor-power features onto the invariant subspace and multiplying by $V$. The two reflected half integrals then give a squared norm. The opposite cut may be of the other type for an odd period. This proves both inequalities for all local half-space slice tests in the limit. Reflection invariance passes as well.

Disintegrate the **full** link law over its translation-invariant sigma field $\mathcal I$. We use the usual ergodic decomposition and $L^2$ mean ergodic theorem for lattice translations on a compact metrizable product. For clarity, averages over cubes converge to the invariant projection by telescoping on translation differences and density in the orthogonal complement of the invariants. Translating the averaging cube arbitrarily preserves this convergence in norm. In particular bounded invariant functions can be approximated in $L^2$ by uniformly bounded local tests supported away from any fixed finite set, by first approximating locally and then averaging far away. Multiplying the Gibbs identities by these tests proves the conditional Gibbs identities. A countable dense set of continuous local tests suffices to make them simultaneous. To see explicitly why the conditional laws are ergodic, take a countable uniformly dense local family. Its cube averages converge in the original $L^2$ to the conditional means. Choose a common subsequence with summable squared errors for each family member by a diagonal choice. Disintegration gives the same convergence along it in almost every conditional $L^2$, now to constants. Conditional laws are translation invariant by testing against invariant events. The same mean ergodic argument in each such law therefore makes the invariant projection constant on a dense family and hence on all of $L^2$. Here we use only standard conditional probabilities on compact metric spaces.

One subtlety is that the invariant multiplier might involve temporal links. For the following argument one can use the full half-space reflection inequality, which follows by the same cut proof. At a between-slice cut the temporal links on the cut occur only in its temporal plaquettes and are integrated out as above. Away from the cuts the temporal links stay in their own half, with inverses on reflection. At a slice cut only the spatial links of the slice are shared. Thus the two half integrals remain conjugates. Tests avoid crossing a cut.

Each time reflection normalizes the translation group, so it preserves the invariant subspace. For either reflection, approximate a bounded invariant function $w$ by uniformly bounded local averages entirely in the positive half. The inequality gives $\langle w\circ\theta,w\rangle\ge0$. Reflection acts on the invariant subspace as a selfadjoint involution, so there it is the identity. Applying the same approximation to the multiplier in $wF$ gives
$\mathbb E[|w|^2\overline{F\circ\theta}F]\ge0$.
This proves reflection positivity in almost every component. Reflection invariance follows by conditioning too. Use countably many tests and continuity as before. This treats translation-ergodic components, without identifying them with individual subsequences of periodic boxes or claiming extremality for the full Gibbs specification.

In any of these states the matrices $(C_b(i+j))$ and $(C_b(i+j+1))$ for $i,j\ge0$ are positive semidefinite by the two reflections on centered plaquettes. To see the measure assertion directly, use the first matrix as the inner product on polynomials in $x$ and the second for positivity of multiplication by $x$. For each polynomial $p$, the bounded sequence $`a_j=\|x^jp\|^2`$ satisfies $`a_{j+1}^2\le a_j a_{j+2}`$ by Cauchy–Schwarz. Hence $`a_1\le a_0`$ (including the null case), since a strict increase would force unbounded growth. Multiplication thus gives a positive selfadjoint contraction on the quotient completion. Its spectral measure for the constant polynomial $1$ is $\nu$.

### A separate one-step bound at all positive couplings

For a direct periodic limit and almost every translation-ergodic component of it, we also have

```math
 C_b(1)\ \ge\ \frac{\beta^4 e^{-28\beta}}{16(64+\beta^4)}
 \quad(\beta>0).                                               \tag{2a}
```

Here we use the specific kernel at the reflection cut. Fix a real $m\in[-1,1]$ and let $f=P-m$ on the four spatial edges of our plaquette. Write $`K_0=K_p K_{\rm rest}`$, splitting off precisely those edges. In the order of positive semidefinite kernels,

```math
 K_p(u,v)\succeq \kappa f(u)f(v),\qquad
 \kappa=\frac{\beta^4}{64+\beta^4}.
```

Indeed the exponential expansion contains the constant feature and all tensor features $`\beta^2\prod_{e\in p}u_{e,i_e}`$ with one quaternion coordinate per edge. All remaining features still form a positive kernel. The scalar part of the oriented product has 64 monomials with coefficient $\pm1$. Choosing the first three basis units fixes the unique fourth yielding a real product. Inversions only change signs. Thus the squared norm of the feature coefficient vector for $f$ is $m^2+64/\beta^4\le\kappa^{-1}$. Apply Cauchy–Schwarz to any linear combination of feature vectors.

Multiply this kernel inequality by $K_{\rm rest}$ using tensor products, then average independently over the vertex gauge groups at both endpoints of the cut. Independent averaging on the two variables preserves positive semidefiniteness by averaging feature vectors. Denote the averaged kernels by bars. Since $f$ is gauge invariant,

```math
 \overline K_0(u,v)\succeq\kappa f(u)f(v)\overline K_{\rm rest}(u,v),
 \qquad
 \overline K_{\rm rest}(u,v)\ge e^{-4\beta}\overline K_0(u,v)
 \quad\text{pointwise}.
```

The doubly averaged full kernel is the same as the singly averaged one from the temporal links by simultaneous invariance. The pointwise comparison follows from $K_p\le e^{4\beta}$ before averaging.

Reflect between times 0 and 1. In finite periodic volume take a bounded nonnegative local multiplier $W$ in the positive half, avoiding the cut links. Apply the cut proof to $W f_1$, where $`f_t=P_t-m`$. Replace the kernel at this cut by the rank-one term times the averaged remaining kernel. The difference gives a nonnegative integral, since the other cut still supplies an inner product or a shared slice. The two additional factors of $f$ now make both plaquette insertions squares. All factors in the integral are pointwise nonnegative, so the second comparison yields

```math
 \mathbb E[(W\circ\theta)W f_0 f_1]
 \ge \kappa e^{-4\beta}\mathbb E[(W\circ\theta)W f_0^2 f_1^2].
```

Take the periodic limit for fixed continuous local $W$. Approximate the indicator of any invariant event in $L^2$ by such $W$ in $[0,1]$ as above. The reflected indicator agrees almost surely. This gives the conditional inequality for rational $m$, hence simultaneously for all $m$ by continuity. Set $m$ equal to the corresponding state mean. The unconditional version uses $W=1$.

Finally, condition on all but one edge from each of the two plaquettes. At most twelve incident plaquettes vary, so the two-link conditional density relative to product Haar is at least $e^{-24\beta}$. Under product Haar the two values of $P$ are independent scalar coordinates of uniform unit quaternions, each of mean zero and variance $1/4$. Their shifted squares therefore have product expectation at least $1/16$. This proves (2a). In particular the rate is finite for these states at every positive coupling, even where the large- $\beta$ argument is inapplicable.

## 3. A uniform local moment bound

Set $r=\beta^{-1/2}$, $`A_p=\beta(1-P_p)`$ and $`S=\sum_p A_p`$ in finite volume. We prove for every translation-invariant Gibbs law and every orientation that

```math
 \Pr(A_p\ge u)\le\min(1,e^{80-u/8})\quad(u\ge0),\qquad
 \|A_p\|_8\le1000,\quad \|\sqrt\beta\,|U_p-1|\|_{16}\le40.       \tag{3}
```

The norms are probability norms and $|\cdot|$ is quaternion length. We give the details because the argument needs bounds in components without assuming their spatial symmetries.

Use even hypercubic tori of side $L\ge4$, $V=L^4$, as comparison measures. Write $Z_\beta=\int e^{-S}$. Fix a spanning tree to the identity. This leaves independent Haar integration on every other link for gauge-invariant integrands, by conditioning on tree links and changing variables on the rest. A Haar quaternion has polar density $(2/\pi)\sin^2\theta$ on $[0,\pi]$. The probability of $\theta\le r$ is at least $r^3/100$ by $\sin\theta\ge\theta/2$ there. On this event for all $3V+1$ remaining links every plaquette has $A_p\le8$ by telescoping its four factors. Thus

```math
 Z_\beta\ge e^{-48V}(r^3/100)^{3V+1}.
```

For $Z_{\beta/2}$ drop wrapping interactions and links. In the free grid use as tree all direction-0 edges, then all direction-1 edges at $x_0=0$, and so on, each successive direction on the face where earlier coordinates vanish. It is a tree by the unique descent to the origin. For each non-tree edge in direction $j$ choose the first $`i<j`$ with $`x_i>0`$ at its base. Retain the $ij$ plaquette joining that edge to its parallel predecessor at $x-e_i$. Both $i$-edges are tree links. These chains terminate at tree links since each step decreases the coordinate sum. Integrating from the leaves gives one factor per non-tree edge, at most

```math
 \frac2\pi\int_0^\infty\theta^2 e^{-\beta\theta^2/\pi^2}d\theta
 \le 100r^3
```

by $1-\cos\theta\ge2\theta^2/\pi^2$ on $[0,\pi]$. The count is $3V-4L^3+1$. In particular at fixed $\beta$,

```math
 \limsup_{L\to\infty}V^{-1}\log(Z_{\beta/2}/Z_\beta)
 \le48+6\log100<78 .                                          \tag{4}
```

Mark one specified face of a unit four-cell by the event $A_p\ge u$. Propagate the face choice by reflections in integer coordinate planes to every cell. In the two transverse coordinates the choice of lower or upper face alternates with parity. Any plaquette occurs at most four times. For a subset of $m$ cells the probability that all its marks occur is at most $`p_*^{m/V}`$, where $`p_*`$ is the probability that all $V$ marks occur.

Here is a proof of this chessboard inequality. Site-plane reflections in any direction satisfy Cauchy–Schwarz by conditioning on both fixed planes. The interactions split between the two halves, with shared links on the planes. The reflected pattern matches the propagated face rule. First add a positive constant to each indicator, interpreting probabilities as product integrals. Maximize the integral divided by the all-mark integral to power $m/V$ over binary patterns. Among maximizers maximize the number of adjacent cell pairs with equal labels. If a cut separates unequal neighbors, duplicate either half by reflection. The geometric mean of the new normalized values bounds the old one from above, and so both are maximizers. On average the interior equal-pair count is unchanged and all cut pairs now agree, a contradiction. Constant patterns give normalized value one. Take the added constant to zero.

On the all-mark event $S\ge uV/4$, so $`p_*\le e^{-uV/8}Z_{\beta/2}/Z_\beta`$. Let $N$ count marks on the $(L-1)^4$ cells entirely in the unwrapped grid. Expanding the exponential by subsets gives
$`\mathbb E_{\rm tor} e^N\le(1+(e-1)p_*^{1/V})^{(L-1)^4}`$.
For any exterior configuration the Gibbs density on internal grid links and the periodic marginal there differ by a factor bounded above by $\exp(O(\beta L^3))$. To see this, remove all plaquettes except those internal to the grid in both densities, using $0\le A_p\le2\beta$ for each removed interaction touching the grid or seam, and bound the normalizations the same way. This comparison also holds after averaging over the exterior. Jensen's inequality and translation invariance give

```math
 \Pr(A_p\ge u)=\frac{\mathbb E N}{(L-1)^4}
 \le O(\beta/L)+\log(1+(e-1)p_*^{1/V}).
```

Take $L\to\infty$ at fixed $\beta$ and use (4) with $\log(1+y)\le y$ and $`e-1<e^2`$. This proves the tail in (3). Domination by $640+8X$ for $X$ exponential of mean one gives $`\|A_p\|_8\le640+8(8!)^{1/8}\le704`$. Now $`\beta|U_p-1|^2=2A_p`$, giving the last bound. In particular $\beta^2 C_b(0)\le10^6$.


## 4. Transported curvature and a local identity

Identify $SU(2)$ with unit quaternions, with scalar part $P$ and imaginary part in $\mathbb R^3$. Fix a root on the time axis. Let $R_x$ be transport from the root to $x$ along the coordinate path in order $0,1,2,3$, using signed steps. In this section $|x|_1$ is measured from the root and $`w_x=1+|x|_1`$. Set

```math
 W_e=R_x U_e R_{x+e_i}^{-1},\quad e=(x,i),\qquad
 F_{ij}(x)=r^{-1}\mathrm{Im}(R_x U_{ij}(x) R_x^{-1}),\quad i<j .
```

The loop goes first in direction $i$ then $j$. Each $F$ has $L^{16}$ norm at most 40. Also

```math
 \|W_e-1\|_{16}\le 40r |x|_1.                                 \tag{5}
```

Indeed commute the last step of the path to $x$ followed by $e$ left through later directions, then combine or cancel it in direction $i$. Each interchange changes the transport by the length of a plaquette minus the identity, including for reversed steps. Use (3) and the triangle inequality. For a reversed edge the same length bound uses its positive base.

Write $d$ for the cubical coboundary, using forward coordinate differences and antisymmetrization, and $`d^*`$ for its counting-measure adjoint. Thus $`(da)_{ij}=\partial_i a_j-\partial_j a_i`$ with $`\partial_i f(x)=f(x+e_i)-f(x)`$. Let $\sigma_{pe}$ be the boundary sign of edge $e$ in $p$, zero off the boundary. For a color $a$ let $I_a$ be the corresponding imaginary unit and let $D_e^a$ vary $U_e$ by left multiplication with
$`\exp(sr R_x^{-1} I_a R_x)`$, differentiating at $s=0$. If the path to $x$ traverses $e$, it must end in $e^{-1}$, and writing $`R_x=B U_e^{-1}`$ makes the variation exactly right multiplication by $\exp(sr B^{-1}I_a B)$. Otherwise the axis is independent of $U_e$. Haar integration in the single-link conditional law therefore gives

```math
 \mathbb E[(D_e^a S)H]=\mathbb E[D_e^a H] .                     \tag{6}
```

Here the action derivative uses only the six incident plaquettes. All differentiated tests are smooth finite-link functions. No differentiation of an infinite action is used.

We record estimates with slack. For an edge or cube based at $x$, and any plaquette $p$,

```math
 \begin{aligned}
 \|D_e^a S-(d^*F^a)_e\|_8 &\le 10^6 r w_x,\\
 \|D_e^a F_p^c-\sigma_{pe}\delta_{ac}\|_8 &\le 2000 r w_x,\\
 \|(dF^a)_{ijk}(x)\|_8 &\le 10^6 r w_x.                         \tag{7}
 \end{aligned}
```

For the first two, hold the outer frame of $p$ fixed while differentiating its loop. For $e$ on the boundary the derivative inserts $`r\sigma_{pe} I_a`$ before the transported loop, conjugated by the transported prefix ending at the positive base of $e$. For a reversed occurrence use the prefix through the reversed step, by differentiating the inverse. This prefix is a product of at most four $W$'s or inverses, with positive bases within distance two of $x$. Conjugating $I_a$ therefore changes it in $L^{16}$ by at most $`2\cdot4\cdot3\cdot40r w_x\le1000r w_x`$, by (5). Taking minus the scalar part in the action differentiates to $\sigma_{pe}$ times the dot product of this rotated axis with $F_p$. Summing gives the first bound. In the imaginary part for $F_p$, replacing the loop by the identity costs at most $40r$ after cancellation of the factors $r,r^{-1}$. Differentiation of the outer frame costs at most $2r|F_p|$ pointwise since its path crosses the edge at most once. These estimates include nonincident edges.

For closedness, compare paths across an $ijk$ cube in the cyclic sequence of direction orders

```math
 ijk,\ jik,\ jki,\ kji,\ kij,\ ikj,\ ijk .
```

Multiply each path transport by the inverse of the next. These six products multiply to one in that order. Each is a face loop or its inverse based via the common prefix of length zero or one. Stripping off the common prefixes gives signed faces
$`+ij(x),+ik(x+e_j),+jk(x),-ij(x+e_k),-ik(x),-jk(x+e_i)`$,
whose field sum in the prescribed frames is $-dF$. Each prefix-frame correction is conjugation by at most one transported link. For unit quaternions $Q_l$,

```math
 \left|\prod_l Q_l-1-\sum_l(Q_l-1)\right|
 \le\sum_{l<j}|Q_l-1|\,|Q_j-1|
```

by telescoping. After transport to the root and division by $r$, this costs at most $15\cdot40^2 r$ in $L^8$. Changing the six prefix frames to the prescribed frames costs at most $6\cdot1000\cdot40r w_x$. This proves (7).

Let $H$ be a product of one or three scalar field components $`F_{p_l}^{c_l}`$ in this common frame, and let $H_{\hat l}$ omit the indicated factor. Equations (6)–(7), the product rule and Hölder give

```math
 \begin{aligned}
 \left|\mathbb E[(d^*F^a)_e H]-
 \sum_l \sigma_{p_l e}\delta_{a c_l}\mathbb E H_{\hat l}\right|
  &\le10^{11}r w_x,\\
 |\mathbb E[(dF^a)_{ijk}(x)H]|&\le10^{11}r w_x.                 \tag{8}
 \end{aligned}
```

Indeed $`10^6\,40^3+3\cdot2000\,40^2<10^{11}`$. These bounds are independent of the locations of the other insertions.

## 5. Summable inverse for a third difference

Let $T_h$ shift a scalar time argument forward by $h$ and $`\Delta_h=1-T_h`$. For an integer $h\ge1$ let $f$ put weights $1,-3,3,-1$ on the four faces of orientation $12$ at times $0,h,2h,3h$ relative to the root, zero elsewhere. We require

```math
 f=dg+d^*l,\qquad
 \sum_{x}w_x\left(\sum_i|g_i(x)|+\sum_{i<j<k}|l_{ijk}(x)|\right)
 \le2500 h^2.                                                  \tag{9}
```

On cochains the operator $`\mathcal L=dd^*+d^*d`$ is the componentwise positive lattice Laplacian $`\sum_i\partial_i^*\partial_i`$, by cancellation of the mixed terms. Put

```math
 g=\int_0^\infty d^* e^{-s\mathcal L} f\,ds,\qquad
 l=\int_0^\infty d e^{-s\mathcal L} f\,ds .
```

There are four nonzero component slots, each a first coordinate difference of the heat kernel against the stencil.

For the estimates, the scalar kernel $p_s$ is the law of a vector with independent coordinates $`N_i^+-N_i^-`$ for independent Poisson variables of mean $s$, as is seen by Fourier transformation. A unit difference of either sign has $\ell^1$ norm at most $s^{-1/2}$ and absolute first moment with weight $|x|_1$ at most 6. Indeed the signed difference is the pushforward of the weight $\pm(N_i^\pm/s-1)$ against the Poisson law, by shifting the summation index. Use Cauchy–Schwarz with $`\mathbb E |X|_1^2\le4\mathbb E|X|_2^2=32s`$. For $`0<s\le h^2`$ the contribution per slot is bounded by

```math
 8\int_0^{h^2}((1+3h)s^{-1/2}+6)\,ds\le112h^2 .
```

For $s\ge h^2$ expand each long difference into $h$ translated unit differences. For each of $h^3$ terms put the four unit differences on four convolution factors $p_{s/4}$. For convolutions the absolute first moment is bounded by summing the cost on each factor times the other norms, by $`|x+y|_1\le|x|_1+|y|_1`$. Including translations of at most $3h$ gives at most

```math
 h^3\int_{h^2}^\infty
  \big((1+3h)16s^{-2}+4\cdot6\cdot8 s^{-3/2}\big)\,ds
 \le448h^2
```

per slot. The total is at most $4(112+448)h^2=2240h^2$. Integrating $\mathcal L e^{-s\mathcal L}f$ now proves the identity, since $e^{-s\mathcal L}f\to0$ pointwise by Fourier dominated convergence.


Let $F_t$ denote the transported $12$ field on the time axis. For joint moments on that line one can choose the root separately at the start of each differencing operation. Indeed, changing the root conjugates the entire tuple by the same possibly random transport because straight paths concatenate after cancellations. Each tuple law is invariant under simultaneous rotations by gauge invariance at its own root. Averaging any test over the rotation group makes it unchanged by the random conjugation, so the original expectations agree. Thus these moments are stationary and all one-point vectors vanish. For a scalar function $M$ of the time difference,

```math
 \mathbb E F_s^a F_t^c=\delta_{ac} M(t-s),\qquad M(-u)=M(u).
```

To evaluate the third difference at $u$, place the root at time $u$ and keep it fixed across all four stencil points. The preceding root argument identifies the resulting expectations with the same stationary moment function. Pair (9) with the field against $H$ on this line, keeping every other insertion fixed even at coincident locations. Explicitly,

```math
 \sum_p f_p\,\mathbb E[F_p^a H]=
 \sum_e g_e\,\mathbb E[(d^*F^a)_e H]
 +\sum_{c\ {\rm cube}} l_c\,\mathbb E[(dF^a)_c H].
```

Absolute summability and (3) justify summation by parts in expectation. In (8) the principal term is $`(dg)_{p_l}`$ for each matching color. By Fourier transformation the 12-to-12 multiplier of $`d d^*\mathcal L^{-1}`$ is $`(a_1+a_2)/\sum_{i=0}^3 a_i`$, where $`a_i=4\sin^2(k_i/2)`$. Indeed $`d^*`$ on a 12 input has just the two adjoint differences and applying $d$ in slot 12 squares their moduli. One may first integrate in $s$ up to a finite cutoff $S$, which adds the factor $1-e^{-S\sum a_i}$ to this bounded multiplier, and then use dominated convergence. The zero frequency is immaterial. Write

```math
 K(t)=\int_{[-\pi,\pi]^4}
 e^{itk_0}\frac{a_1+a_2}{\sum a_i}\,\frac{d^4 k}{(2\pi)^4}.
```

Equations (8)–(9) consequently give, with $\Delta_h$ acting on $u$ alone,

```math
 \left|\Delta_h^3\left(\mathbb E[F_u^a H]
 -\sum_l\delta_{a c_l}K(u-t_l)\mathbb E H_{\hat l}\right)\right|
 \le10^{15} r h^2 .                                            \tag{10}
```

No inverse acting on an undifferenced random field is needed.

## 6. Controlling the unknown part of the covariance

First, $R=M-K$ has $`\|R\|_\infty\le2000`$ and $`\|\Delta_h^3 R\|_\infty\le10^{15}rh^2`$ by (10). We will use

```math
 |R(t)-R(0)|\le10^{16}|t|\sqrt r.                              \tag{11}
```

For a signed step $h\ne0$, put $D=T_h-1$ and $B_h=(2D-D^2)/(2h)$. Since $T_{2h}-1=2D+D^2$,
$`B_{2h}-B_h=(-4D^3-D^4)/(4h)`$.
Thus $`\|(B_{2h}-B_h)R\|_\infty\le(3/2)10^{15}r|h|`$ also for negative steps by translation. Sum from $\pm1$ to $\pm H$ for $H$ the smallest dyadic integer at least $r^{-1/2}$. The sum costs at most $3\cdot10^{15}\sqrt r$ and the last derivative is bounded by $8000/H$. The average of $B_1 R(t)$ and $B_{-1}R(t+1)$ equals $R(t+1)-R(t)$ minus $(T_1-1)^3R(t-1)/4$. This proves (11) by telescoping.

For four scalar components $`X_i=F_{t_i}^{a_i}`$ let

```math
 U=\mathbb E\prod_{i=1}^4 X_i -
 \sum_{\text{three pairings }ij|kl}\mathbb E[X_iX_j]\mathbb E[X_kX_l].
```

Differencing any one time three times gives $`\|\Delta_h^3 U\|_\infty\le10^{19}rh^2`$. Indeed, (10) with three factors removes the kernel terms, and its one-factor version replaces them by actual two-point functions, costing at most $3\cdot40^2$ times the original error. For $U(0,0,t,t)$ with any fixed colors, the simultaneous shift of arguments 3 and 4 is $T^{(3)}T^{(4)}$. Expand the fifth power of

```math
 1-T^{(3)}T^{(4)}=(1-T^{(3)})+T^{(3)}(1-T^{(4)}).
```

Every term has at least three differences in one slot. The other two differences cost at most four in supremum norm, and the binomial coefficients sum to 32.

Put $`Y_t=|F_t|^2/2`$. Since $`|F_t|^2=\beta(1-P_t^2)`$, we have the exact identity
$`A_t=Y_t+A_t^2/(2\beta)`$. Thus $`\|A_t-Y_t\|_2\le5\cdot10^5 r^2`$ and replacing the covariance of $A$ by that of $Y$ costs at most $10^9 r^2$. The two crossing pairings for $`Y_0,Y_t`$ give $3M(t)^2/2$. The remaining nine cumulants have coefficient $1/4$ each. Explicitly, with the superscripts specifying the four colors,

```math
 \mathrm{Cov}(Y_0,Y_t)=\tfrac32 M(t)^2+
 \tfrac14\sum_{a,c=1}^3 U^{aacc}(0,0,t,t).
```

We conclude that

```math
 \left|\Delta_h^5\big(\beta^2 C_b(t)-\tfrac32 M(t)^2\big)\right|
 \le10^{23}rh^2,\qquad t\ge0,\quad h\ge1.                     \tag{12}
```

Here and below differences act on the displayed time argument at fixed step. Equation (12) controls the non-Gaussian remainder without setting it to zero.

## 7. The Maxwell kernel

For spatial momentum $k$ put $`z_i=2\sin(k_i/2)`$, $v=|z|_2$ and $\omega=2\mathrm{arsinh}(v/2)$. The elementary Fourier series of the geometric progression gives

```math
 K(t)=\int_{[-\pi,\pi]^3}
 \frac{z_1^2+z_2^2}{2\sinh\omega} e^{-|t|\omega}
 \,\frac{d^3 k}{(2\pi)^3}.
```

In fact $2\cosh\omega=2+v^2$ and summing the two-sided series in $e^{-\omega}$ inverts $2(\cosh\omega-\cos k_0)$. The exceptional point $v=0$ has zero measure. In particular $K$ and $K^2$ on nonnegative times are positive mixtures of decaying exponentials. Symmetry of the four coordinates gives $K(0)=1/2$.

We use the explicit estimates

```math
 \frac9{100}\le t^4 K(t)\le\frac{14}{100}\qquad(t\ge100).        \tag{13}
```

For $v\le1/2$ the Jacobian for $d^3k$ relative to $d^3z$ is between 1 and $(16/15)^{3/2}\le10/9$, and

```math
 \frac{32}{33}v\le\omega\le v,\qquad
 v\le\sinh\omega=v\sqrt{1+v^2/4}\le\frac{33}{32}v .
```

The first comparison follows by integrating $d\omega/dv=(1+v^2/4)^{-1/2}$. The radial integral of $`(z_1^2+z_2^2)e^{-tv}/(2v)`$ over $\mathbb R^3$ divided by $(2\pi)^3$ equals $1/(\pi^2t^4)$ by angular averaging and $\int_0^\infty x^3e^{-x}dx=6$. Its fraction outside $v\le1/2$ is at most $16 e^{-t/4}$ by halving the exponent. Thus the small ball contributes between

```math
 \frac{32}{33}\frac{1-16e^{-t/4}}{\pi^2}
 \quad\text{and}\quad
 \frac{10}{9}\left(\frac{33}{32}\right)^4\frac1{\pi^2}
```

to $t^4 K(t)$. On the complement $\omega\ge16/33$ and $`(z_1^2+z_2^2)/(2\sinh\omega)\le v/(2\sqrt{1+v^2/4})\le1`$. Its contribution is bounded by $t^4 e^{-16t/33}$, decreasing for $t\ge100$ and below $1/10000$ there. Using $`9<\pi^2<10`$ and $`e>2`$ gives (13).

With $s$ a positive integer let $`\mathcal D_s G=\sum_{i=0}^5(-1)^i\binom5i G((1+i)s)`$. For $s\ge100$ put

```math
 a_s=s^8\mathcal D_s(K^2),\qquad c_s=s^4\mathcal D_s K .
```

Then

```math
 .007\le a_s\le .02,\qquad .04\le c_s\le .14 .                 \tag{14}
```

For the upper bounds use $x(1-x)^5\le x$ on $[0,1]$ in the two exponential mixtures. For the lower bounds use (13) on the first term, subtracting only the odd-index terms at their upper bounds. All terminating decimals denote exact rationals.

## 8. Three scales and a spectral window

Fix $n$ as in (1), so $n^{10}r\le10^{-60}$. Define

```math
 D(s)=\beta^2\mathcal D_s C_b
     =\beta^2\int\lambda^s(1-\lambda^s)^5d\nu,\quad
 Q=2n^4 R(0),\qquad d_j=\tfrac23(jn)^8 D(jn)\quad(j=1,2,4).
```

In particular $d_j\ge0$. We claim

```math
 |d_j-a_{jn}-j^4 Q c_{jn}|\le .0001(1+|Q|).                   \tag{15}
```

By (11), at the arguments up to $24n$ we have
$n^4|R(t)-R(0)|\le\eta=24\cdot10^{16}\cdot10^{-30}$.
At the arguments used, $n^4 |K(t)|\le .14$. On replacing $M^2$ by $(K+R(0))^2$, the error after differencing and scaling by $(jn)^8$ is bounded by
$32\cdot4^8\eta(.28+|Q|+\eta)$.
The constant square drops out, and the mixed term is $j^4 Q c_{jn}$. Add at most $(2/3)10^{23}4^{10}10^{-60}$ by (12), proving (15).

If $`Q<0`$, nonnegativity of $d_4$ implies
$|Q|(256\cdot .04-.0001)\le .0201$.
Hence $Q\ge-.002$. Writing $Q_+=\max(Q,0)$ and using (14)–(15) gives

```math
 \begin{aligned}
  .006&\le d_1\le .0201+.1401 Q_+,\\
  d_2&\ge .0024+.639 Q_+,\\
  d_4&\le .0201+35.8401 Q_+ .
 \end{aligned}                                                   \tag{16}
```

For instance the lower intercept for $d_2$ uses $.007-16\cdot.14\cdot.002-.0001(1+.002)$. Consequently

```math
 D(n)\le2560D(2n),\quad D(4n)\le D(2n)/4,\quad
 D(2n)\ge\tfrac32\cdot .0024\,(2n)^{-8}.                       \tag{17}
```

The first two comparisons use $`d_1\le10d_2`$ and $`d_4\le64d_2`$. Also $`\beta^2 C_b(n)\ge D(n)\ge(3/2)\cdot.006\,n^{-8}`$.

To localize the weight, write $x=\lambda^n$. On $x\le2^{-18}$ the integrand for $D(2n)$ is the one for $D(n)$ times $x(1+x)^5\le32\cdot2^{-18}$. Hence at most $5/16$ of $D(2n)$ comes from here. On $x\ge1/2$ the integrand for $D(4n)$ is the one for $D(2n)$ times $`x^2(1+x^2)^5\ge(1/4)(5/4)^5>3/4`$. At most one third of $D(2n)$ comes from there. More than a third remains between the cuts. The integrand $x^2(1-x^2)^5$ is at most one, giving (1) by (17).

For $\beta\ge10^{160}$ take $n=\lfloor\beta^{1/20}/10^6\rfloor$. Equation (1) implies $`C_b(1)>0`$. For a finite positive measure with support supremum $`\rho>0`$, its $t$-th moment is at most its total mass times $\rho^t$ and at least $(\rho-\epsilon)^t$ times a positive mass for any $`0<\epsilon<\rho`$. Thus the root limit is $\rho$, proving (2). The infinite-time limit here is taken at each fixed coupling. No interchange with a weak-coupling expansion at infinite time is involved.

## 9. Sharp leading covariance

The spectral bound above does not need the value of the unknown constant $R(0)$. We now determine the leading amplitude independently of the scale comparison. Uniformly over the translation-invariant Gibbs laws in Section 1,

```math
 \boxed{\displaystyle
 \sup_{t\ge0}\left|\beta^2 C_b(t)-\tfrac32 K(t)^2\right|
 =O\!\left(\beta^{-1/80}(\log\beta)^{3/4}\right).}                \tag{18}
```

In particular $\beta^2 C_b(0)\to3/8$ and

```math
 \lim_{t\to\infty}t^8\lim_{\beta\to\infty}\beta^2 C_b(t)
 =\frac{3}{2\pi^4}.                                            \tag{19}
```

Here $t$ ranges over integers. This is an absolute error bound. It need not be small relative to the leading term at long times.

### 9.1. A pressure difference without evaluating a determinant

Write $Z_L^{\rm f}(q)$ for the free-grid integral on $L^4$ vertices with weight $`\exp(-q\sum_p(1-P_p))`$. Put $L=\lfloor\beta^{1/20}\rfloor$ and take $q=\alpha\beta$ with $1/2\le\alpha\le2$. All estimates below are uniform in this range as $\beta\to\infty$. Set

```math
 B=\beta^{-1/20}(\log\beta)^3,\quad
 m_L=3L^4-4L^3+1,\quad p_L(q)=L^{-4}\log Z_L^{\rm f}(q).
```

We first prove

```math
 p_L(\alpha\beta)-p_L(\beta)
 =-\frac{3m_L}{2L^4}\log\alpha+O(B).                            \tag{20}
```

Fix the free tree from Section 3. Set $`U_e=\exp(X_e/\sqrt q)`$ off the tree in imaginary quaternion coordinates, using the principal ball, and $X=0$ on the tree. The domain
$`\max_e |X_e|\le100L^3\log\beta=:J`$
is inside this chart for large $\beta$. On it the product Haar density is

```math
 (2\pi^2 q^{3/2})^{-m_L}\exp(O(m_L J^2/q))\,dX
```

by the radial factor $(\sin y/y)^2$ at $y=|X_e|/\sqrt q$. On one plaquette the product differs from $1+(dX)_p/\sqrt q$ by $O(J^2/q)$, by the exponential series with four factors. Since $`1-P_p=|U_p-1|^2/2`$, the scaled action differs from $|(dX)_p|^2/2$ by $O(J^3/\sqrt q)=O(B)$ per face. Also $J^2/q=O(B)$.

Both the original integral and the Gaussian integral can be restricted to this domain at negligible relative cost. In the original integral, if every face satisfies $\sqrt q|U_p-1|\le L^2\log\beta$, the predecessor chains in Section 3 give $\sqrt q |U_e-1|\le4L^3\log\beta$ for every edge by the triangle inequality. The principal angle is at most $\pi/2$ times chord length. Thus outside the domain the weight is at most $\exp(-L^4(\log\beta)^2/2)$. Meanwhile $Z_L^{\rm f}(q)\ge\exp(-O(L^4\log\beta))$ by restricting all links to angles at most $q^{-1/2}$.

For the Gaussian integral the same chains give $`\max|X_e|\le4L\max|(dX)_p|`$, proving injectivity on the tree-fixed space as well. Under density proportional to $`\exp(-\|dX\|^2/2)`$ the image $dX$ is a standard Gaussian on its linear range by a linear change of variables. Each scalar coordinate has variance at most one. A union bound on the at most $18L^4$ coordinates with threshold $L^2\log\beta/\sqrt3$ makes the omitted probability at most $36L^4\exp(-L^4(\log\beta)^2/6)$. This follows also by the exponential moment of a real standard normal. The logarithmic errors from both truncations divided by $L^4$ are $o(B)$. The domain and Gaussian integrand in the $X$ variables are common to both couplings, so the Gaussian integral cancels. Only the power $q^{-3m_L/2}$ contributes to (20) beyond the error.

For an arbitrarily large free grid of side $N$ divisible by $L$ we have

```math
 p_L(q)-O((\log\beta)/L)\le p_N(q)\le p_L(q).                   \tag{21}
```

Partition the vertices into disjoint $L$-blocks. Dropping the intervening plaquettes proves the upper bound. For the lower bound partition the unit quaternion sphere into at most $O(\beta^2)$ measurable sets of diameter at most $r$ using small ambient cubes. Bin all tangential edges on all boundary faces of one block, with no tree fixing. Some joint choice of bins carries at least $\exp(-O(L^3\log\beta))$ of its free probability, since there are $O(L^3)$ such edges. Use this same event in each block after reflecting its coordinates in directions with odd block index. Reflection preserves the free action and product Haar, reversing edges by inversion when needed. Thus on either side of a seam, corresponding tangential edges in the same direction differ by at most $r$. They map to the same reference edge with the same orientation, since the normal block parity flips and tangential parities agree.

Restrict all links crossing between blocks to angles at most $r$, costing at most $O(L^3\log\beta)$ in negative log probability per block. A plaquette crossing just one seam has two such links and two matched links, so $|U_p-1|\le3r$. A plaquette crossing two seams has four restricted links and $|U_p-1|\le4r$. There are $O(L^3)$ intervening plaquettes per block, each of scaled action $O(1)$. Multiplying these estimates proves (21).

Let $`E_\beta=\sum_{i<j}\mathbb E A_{ij}(0)`$ in any translation-invariant Gibbs state at $\beta$. For a fixed exterior use the conditional partition function of internal edges of the $N$-grid, including all faces touching them. Its log differs from $\log Z_N^{\rm f}(q)$ by $O(qN^3)$ uniformly in the exterior. At $\beta$ the derivative of its log is minus the conditional mean of the sum of $1-P_p$ over the included faces. Convexity between $\beta$ and $\alpha\beta$ by the tangent inequality, followed by averaging over the exterior at $\beta$, gives

```math
 p_N(\alpha\beta)-p_N(\beta)
 \ge-(\alpha-1)E_\beta-O(\beta/N).
```

Indeed each orientation has $N^4+O(N^3)$ internal faces and the remaining faces cost only the indicated boundary term. Send $N\to\infty$ through multiples at fixed $\beta$ using (21), then (20). Since $m_L/L^4=3+O(1/L)$,

```math
 -(\alpha-1)E_\beta\le-\tfrac92\log\alpha+O(B).
```

Taking $\alpha=1\pm\sqrt B$ yields

```math
 E_\beta=\tfrac92+O(\sqrt B).                                 \tag{22}
```

### 9.2. Eliminating the residual constants

For each orientation $p$ use a coordinate line perpendicular to it, relabeling the coordinate axes in Sections 4–7. This does not require rotation symmetry of the state. Write $`M_p,K,R_p`$ for the transported two-point function, its Maxwell kernel and their difference for this orientation. Each line process is stationary. Set $H=\lfloor\beta^{1/8}\rfloor$ and average a fixed color over $H$ successive sites. Its squared $L^2$ norm is

```math
 H^{-2}\sum_{i,j=0}^{H-1} M_p(i-j)
 = R_p(0)+O(H^{-1}+H\sqrt r)=R_p(0)+O(\beta^{-1/8}),           \tag{23}
```

by the summability in (13) and (11). In particular every $R_p(0)$ is bounded below by $-O(\beta^{-1/8})$. The identity for $A-Y$ in Section 6 gives
$`E_\beta=\frac32\sum_p M_p(0)+O(\beta^{-1})`$.
Since $K(0)=1/2$, (22) implies $`\sum_p R_p(0)=O(\sqrt B)`$. The six lower bounds therefore force each $R_p(0)=O(\sqrt B)$. Every average in (23) has $L^2$ norm $O(B^{1/4})$.

For the chosen time line, average the first argument of $M$ over any such interval, holding the other argument fixed. Cauchy–Schwarz bounds this average by $O(B^{1/4})$. The average of $K$ is $O(1/H)$ uniformly in the offset. By the uniform first-difference bound proved in (11) the average of $R$ differs from its initial value by $O(H\sqrt r)$. Hence $\sup|R|=O(B^{1/4})$.

Similarly the bounded cumulant $U$ of Section 6 has variation $O(H\sqrt r)$ over $H$ consecutive sites in its first argument by the dyadic proof of (11), using the third-difference bound for $U$ and $`\|U\|_\infty\le4\cdot40^4`$. Its average in that argument is $O(B^{1/4})$. For the four-point term pair the averaged field with the product of the three fixed fields by Cauchy–Schwarz and (3). In each subtracted term one pair contains the averaged field and the other pair is bounded. Thus $\sup|U|=O(B^{1/4})$ even at coincidences. Substitution in the undifferenced covariance decomposition in Section 6 proves (18).

Finally $t^4K(t)\to1/\pi^2$ by setting $z=y/t$ in the small ball of Section 7. After rescaling the integrand is bounded by a constant times $|y|e^{-32|y|/33}$ and the outer contribution vanishes exponentially. This proves (19).

### 9.3. Exact ordered limit for the spectral window

Let $\sigma$ be the measure in the energy variable $\omega$ given by pushing forward the spatial integral in Section 7 with the exponential removed. Then

```math
 \beta^2\nu\ \Longrightarrow\ \tfrac32
   \big(E\mapsto e^{-E}\big)_*(\sigma*\sigma).
```

Indeed (18) gives convergence for every monomial, including degree zero. Approximate continuous functions uniformly by polynomials on $[0,1]$ and use bounded total masses. The energy measure has no atoms, since fixing two momenta leaves only finitely many possible third coordinates for each value of $\omega$. Thus this convergence applies to each fixed window in (1).

For small $`\omega>0`$, the density of $\sigma$ is
$\omega^3(1+O(\omega^2))/(6\pi^2)$.
To see this, use spherical coordinates in $z$ from Section 7. The Jacobian from $k$ is $1+O(v^2)$ uniformly in angle, the angular mean of $`z_1^2+z_2^2`$ is $2v^2/3$, and $v=2\sinh(\omega/2)=\omega+O(\omega^3)$ with derivative $1+O(\omega^2)$. Including $4\pi v^2/(2\pi)^3$ and the factor $1/(2\sinh\omega)$ gives the stated density. Since $`\int_0^E u^3(E-u)^3\,du=E^7(3!)^2/7!`$, convolution and integration from $(\log2)/n$ to $(18\log2)/n$ yield

```math
 \lim_{n\to\infty} n^8 \lim_{\beta\to\infty}
 \beta^2\nu([2^{-18/n},2^{-1/n}])
 =\frac{3(18^8-1)(\log 2)^8}{2\cdot8!\,\pi^4}.                 \tag{24}
```

In particular the power $n^{-8}$ in both uniform lower bounds of (1) is sharp. Equations (19) and (24) use the indicated order of limits. They do not supply a lower bound on the mass or show that the exponent of $\beta$ in (2) is optimal.

## 10. Scope, comparison and sources

The 19 December 2026 collection snapshot of Physics Commons, PC-141, YM-C6 asks for a nonzero positive-transfer part, finite **strictly positive** plaquette rate at sufficiently large coupling, and vanishing of that rate as coupling grows. This proof establishes the nonzero part, finiteness and vanishing, including the quantitative two-sided location of some spectral weight in (1). It supplies no exclusion of support accumulating at 1. The all-coupling estimate (2a) also prevents the positive-transfer part from disappearing in the thermodynamic limit. The rate upper bound is compatible with massless behavior. A corresponding upper-bound argument for a continuous Abelian group would cause no conflict with a massless phase. The quaternion calculation is specific to the defining SU(2) model and the infinitesimal link argument is unavailable for a finite group.

* The collection's parent PC-141 is the four-dimensional continuum existence and mass-gap problem. Its accepted #693 concerns a conditional continuum spin-two implication and a strong-coupling link estimate. Accepted #1760 gives strong-coupling free-box estimates. Neither is an input here. Open challenges #4208 and #4220 discuss units, scaling and group comparisons. They give no competing estimate of (1) in the inspected threads. The other PC-141 solution issues found in the search addressed different blocks. This comparison is bounded by the records searched, with no claim of exhaustive priority.
* [S. Chatterjee, Yang–Mills for probabilists, Problem 5.1](https://arxiv.org/abs/1803.01950) asks a broader correlation-length question. We treat a single spatial orientation translated in time, allowing zero rate, with the stated Gibbs and positivity hypotheses.
* [H. Shen, R. Zhu and X. Zhu, A stochastic analysis approach to lattice Yang–Mills at strong coupling](https://arxiv.org/abs/2204.12737) gives strong-coupling estimates. Its regime and direction of mass control differ from (2).
* [M. Lüscher, Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories](https://doi.org/10.1007/BF01614090) is historical context for the transfer construction. Only the publisher's abstract and bibliographic record were available here. Section 2 supplies the positivity used in this proof.
* [S. Chatterjee, The leading term of the Yang–Mills free energy](https://arxiv.org/abs/1602.01222) provides context for weak-coupling free energy and tree gauge. Section 9 uses the same broad small-box and Gaussian strategy, with reflected boundary bins for the lower bound and a coupling ratio in which the Gaussian integral cancels. The estimates used here are derived for SU(2) in the text.

The accompanying program checks finite identities and the rational inequalities in this argument. The probabilistic, differential and limiting steps require mathematical review.

