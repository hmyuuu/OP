# Diffusive paths and local probabilities for three-dimensional periodic Lorentz gases with spherical scatterers

**Partial Result for [PC-015753](https://openrsi.foundation/openrsi-physics/commons/p/PC-015753/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Take a finite family of closed balls in the unit three-torus, with all lifts pairwise disjoint. Assume every straight line hits a ball interior, the finite-horizon convention of [S, §2]. Use unit speed, specular reflection, normalized collision measure for the map and normalized Liouville measure in cell zero for the flow. A cell is a translate of the half-open unit cube. Fix one lift of each ball, independently of how the cube cuts it.

Write $F$ for the collision map, $Q,p$ for the impact point in the chosen lift and outgoing velocity, $\mu$ for collision measure, and $\tau$ for flight time. Thus $d\mu$ is proportional to $(p\cdot n)\,dA(Q)\,d\omega(p)$ on outgoing states, with surface measures on the obstacles and velocity sphere and $n$ pointing into free space. Let $K\in\mathbb Z^3$ be the translation of the next ball from its chosen lift when starting from the chosen lift. Then
$$
  \kappa=\tau p=K+Q\circ F-Q,\qquad
  a=\mu(\tau),\qquad f=(K,\tau-a),\qquad S_n g=\sum_{j=0}^{n-1}g\circ F^j .
$$
The displacement and $K$ are centered by reversal and invariance. All these observables are bounded, and $0<\tau_-\le\tau\le\tau_+<\infty$. For centered $g$ put
$$
  V(g)=\mu(gg^t)+\sum_{j\ge1}\mu\big[g(g\circ F^j)^t+(g\circ F^j)g^t\big].
$$
Here $t$ on a vector denotes transpose. Write $V=V(K)=V(\kappa)$, $\Gamma=V(f)$, $D=V/a$, and $\phi_C$ for the probability density of $N(0,C)$.

**Theorem.** Subject to the external billiard results specified in §2, for every such table the following hold without a complexity bound.

1. $\Gamma$ is positive definite. The linear interpolants through $S_j f/\sqrt n$ at times $j/n$, $0\le j\le n$, converge in law on $C([0,1],\mathbb R^4)$ to Brownian motion with covariance $\Gamma$ at time one. Physical collision displacements have the corresponding three-dimensional limit with covariance $V$. The paths $(x(Ts)-x(0))/\sqrt T$ converge to Brownian motion with covariance $D$. The path conclusions extend to absolutely continuous initial laws.
2. For impact positions in physical cells, if $\Delta_n/\sqrt n\to y$, the probability of cell $\Delta_n$ at collision $n$ times $n^{3/2}$ tends to $\phi_V(y)$. This holds also when counting the first future collision as number one from a Liouville start.
3. At physical time $t$, if $\Delta_t/\sqrt t\to y$, the probability of cell $\Delta_t$ times $t^{3/2}$ tends to $\phi_D(y)$. The unit lattice cell has volume one. The accessible volume inside it has already been accounted for by probability normalization.

We prove a stronger joint local limit in §7, with the two endpoint states and a real time window. The argument also supplies a uniform local bound for atypical collision counts. No result here extends the underlying boundary estimates to nonspherical scatterers or higher dimensions. Those cases of both questions remain open in this work.

### Plan

We first derive the functional limit separately. For the local theorem we exclude measurable phase relations using two families of transverse wave fronts. The main estimate is cancellation of twisted standard families. The phase on one side of a coupling is copied to the other side anew at each collision. The total cost of correcting this copy is summable and can be made small. This is important for the real clock variable, for which the phases of paired flights need not agree exactly. At small frequency $u$, cancellation takes at most $C|u|^{-2}$ collisions. The resulting Fourier bound suffices for local inversion and summation over collision counts.

## 2. External inputs and conventions

[S] is [*Sinai billiards and the Lorentz gas in dimension three*, arXiv:2612.34990v1](https://arxiv.org/pdf/2612.34990v1). Numbering below is for that version. The original question is discussed in [*Diffusion in the Lorentz gas*, Open Problem 4](https://arxiv.org/abs/1402.7010). We use the mathematical results of [S] as external inputs, including the qualitative mixing input cited in its Remark 2.4 for the map on **every** cubic finite cover. Indeed scaling a torus of side $m$ by $1/m$ gives another table of the same type and conjugates the collision maps. If one takes only the conditional part of [S], include mixing on these tori as a hypothesis. We do not certify that input or the preprint's formalization.

We use the compact shifted section $X=\Sigma^\flat$ of [S, §9], at a fixed time $s_\flat=\tau_-/4$ after collision. We keep $F,\mu,Q,p$ for the conjugate map, probability and impact coordinates. All identities involving itineraries are on regular points up to null sets. In particular, the singular sets for any finite number of iterates have zero $\mu$-measure [S, Lemma 9.17]. Discontinuities of $K,\tau$ are confined to a closed null set. On a common branch (same last and next lifted obstacles), $K$ is constant and $\tau$ is uniformly $1/2$-Hölder. The reversal $R$ at impact changes $p$ to $-p+2(p\cdot n)n$, with $n$ the normal pointing into free space. It preserves $\mu$, $RFR=F^{-1}$, and
$$
                  K\circ RF=-K,\qquad \tau\circ RF=\tau .
$$
Throughout, $C$ denotes finite constants, allowed to change. We record the precise standard-family facts used, to distinguish them from the new arguments.

* A family is a countable probability mixture of the heirs of [S, Definition 9.1]. A piece has a bi-Lipschitz chart from a planar domain of diameter at most $2\delta$, a probability density within a factor two of uniform in that chart, and a boundary size $P$. The mass within chart distance $u$ of the boundary is at most $CuP$. The family average of $P$ is bounded by $W$, which is at most $1+\Lambda$ times that average. A standard family has $W\le B/\delta$, with $B\ge2C_0$. See [S, Definitions 4.8–4.9, Lemma 4.10, §9]. The probability on the section from a family $G$ is denoted by $\mu_G$. Copies of the same piece with separate labels are allowed.
* Under $j$ collisions the descendants represent exactly $F^j_*\mu_G$, with ancestry and the bound
  $$
             W(G_j)\le 2^{-\lfloor j/k_0\rfloor}W(G)+C_0/\delta . \tag{1}
  $$
  Backwards from any piece, points have common past branches back to the starting piece and their distances at lag $i$ are bounded by $C\nu^i$ times their present distance, $0<\nu<1$. Use [S, Lemma 9.13, (9.14), proof of Lemma 11.3]. Only *completed* flights are asserted to be common branches.
* Fix $0<\gamma<1/4$ as the exponent in [S]. A family with $W\le A/\delta$, weighted on its pieces by densities $d_i\in[\epsilon,1]$ of $\gamma$-Hölder seminorm at most $L$, total weighted mass $m$, becomes standard after normalization and at most
  $$
                   C(1+\log(AL/(\epsilon m))) \tag{2}
  $$
  collisions for $A,L\ge1$. This is [S, Lemma 10.2], converting time units to collisions. We use its proof, which reweights descendants without changing their ancestry. In particular, the phase in (3) still uses the original inverse branch after this change of positive density. One can choose a common integer multiple of the time unit $N_c$ from [S] above the logarithmic threshold when the bounds are uniform. Waiting another $k_0$ or more collisions preserves standardness by (1).
* $\mu$ is an integral of standard family probabilities. In [S, Lemma 10.9] take density one, push by its common waiting time, and use invariance. We need measurability only of the resulting probability kernels. Standard families converge weakly to $\mu$ uniformly under forward evolution [S, Proposition 10.8, Lemma 11.2]. Tests with discontinuities in a compact null set are allowed.
* [S, Proposition 11.1 and its proof, especially (11.7)–(11.9) and the uniform conclusion on p. 80] give absolute exponential convergence of the covariance series and the CLT uniformly over standard families for $f$. The same holds for a fixed linear projection. Uniformity extends to compact sets of Fourier arguments by tightness, or by the uniform second-moment bound obtained by summing the second estimate in (11.7) with past weight one. [S, Corollary 2.8] gives $V(\kappa)>0$. The telescoping bounded term $Q\circ F^n-Q$ and the $O(n)$ second moments give $V(K)=V(\kappa)$.
* We use the local parts of [S, Proposition 9.21 and its proof] and the persistent coupling of [S, Proposition 9.27, Lemmata 9.28–9.29]. We spell out the selection and the additional estimates needed for complex weights in §§5–6. Purely scalar exponential correlation decay would not provide these inputs.

Here and below a test or weight on the pieces may be specified separately on each labeled piece. Let $u=(\theta,b)\in[-\pi,\pi]^3\times[-L_0,L_0]$, for fixed finite $L_0$, and put
$$
   w_u=e^{i u\cdot f},\qquad T_u\sigma=F_*(w_u\sigma)
$$
on measures. A unit-modulus weight $Z$ on the initial pieces, of piecewise $\gamma$-Hölder seminorm at most $H'$, evolves on a descendant to
$$
       Z_j=(Z e^{iu\cdot S_j f})\circ F^{-j},\qquad
       [Z_j]_\gamma\le C\nu^{\gamma j} H'+C_{L_0}. \tag{3}
$$
Indeed the successive variations form a geometric series by the past-branch estimate. The same proof covers bounded time-dependent frequencies and gives a uniform bound for $[S_j f\circ F^{-j}]_\gamma$. Choose $H\ge 2C_{L_0}+2$ and a fixed minimum waiting time so that $H'\le H$ implies $[Z_j]_\gamma\le H$ after this time.

## 3. Path limits

First note a consequence of (2). If $d_i$ are complex weights with bounded suprema and bounded piecewise seminorms on a family of bounded $W$, then for fixed $v$
$$
 \int d\,e^{iv\cdot S_n f/\sqrt n}\,d\mu_G
     -\mu_G(d)e^{-v^t\Gamma v/2}\longrightarrow0                    \tag{4}
$$
uniformly over such weights and families (with fixed bounds). Split real and imaginary parts by adding and subtracting a positive constant larger than the suprema, apply (2) after scaling, and omit the bounded initial waiting time at a cost $O(n^{-1/2})$. Apply the uniform CLT. This also proves (4) for $v$ in compact sets.

For consecutive macroscopic collision intervals, evaluate the characteristic function starting with the **last** interval. The weight from all preceding intervals on the pieces at its start is bounded with bounded seminorm by (3), and (1) bounds $W$. Thus (4) removes the last interval with its Gaussian factor. Induction gives the finite-dimensional distributions of the asserted Brownian motion. The same argument includes a Lipschitz initial density. Approximation in $L^1(\mu)$ covers all absolutely continuous laws.

For tightness take a coordinate $g$ of $f$ and $g_i=g\circ F^i$. For $i\le j\le k\le l$,
$$
        |\mu(g_i g_j g_k g_l)|\le C\,\rho^{\max(j-i,l-k)},\quad 0<\rho<1. \tag{5}
$$
Indeed the first three factors, read on descendants at $k+1$, have bounded seminorm by backward contraction and branch regularity. Split this weight as in (4) and use (2) and the exponential estimate of [S, Lemma 11.2] for the final centered factor. Bounded gaps are absorbed in $C$. Reversing the $l+1$ flights gives the other gap by the reversal identities. For a sum of length $h$, summing (5) costs $O(h^2)$, since the two exterior gaps have summable joint weight and there are at most $h^2$ choices of the first index and middle gap. The vector fourth moment satisfies the same bound. For linear interpolation this gives a fourth moment at most $C|s-r|^2$ for normalized increments, using the deterministic slope bound $C\sqrt n$ for distances below $1/n$. The continuity tightness criterion applies. Absolute continuity transfers tightness by uniform absolute continuity of the integral.

The ergodic theorem gives uniform convergence of $S_{\lfloor Tv\rfloor}\tau/T$ to $av$ on bounded intervals (monotonicity suffices). Its counting inverse divided by $T$ converges uniformly to $s/a$, also after a bounded initial offset. The joint path result on any fixed bounded interval follows by rescaling the one on $[0,1]$. Compose with this clock and use continuity of the limiting paths. The two end flights and the choice of lift change displacement by a bounded amount. For Liouville starts the initial base distribution is $\tau\,d\mu/a$, as follows by the suspension formula in §8. This proves the path statements, with positivity of the extra clock direction established next.

The flow covariance also has the following Green–Kubo interpretation. In the stationary law (27) let $C_p(s)=\mathbb E[p(0)p(s)^t]$ for the physical velocity process. Then
$$
  D=\lim_{T\to\infty}\int_0^T(1-s/T)\,[C_p(s)+C_p(s)^t]\,ds .
$$
Indeed the integral is the second moment of the displacement divided by $T$, by integrating the two velocity times. For convergence of that moment we need uniform integrability at second order. For $N=2^m$, bound the maximum of $|S_jK|,\ j\le N$, by the sum over dyadic lengths $2^k\le N$ of the largest absolute block sum on the aligned grid of each length. By (5) the fourth norm at scale $k$ is at most $C[(N/2^k)2^{2k}]^{1/4}$. Their sum is $O(\sqrt N)$. Take the least dyadic $N\ge 2+T/\tau_-$. Use the bounded density $\tau/a$, the deterministic bound on the number of flights and the bounded displacement corrections to get a uniform fourth moment after rescaling. This establishes the triangularly weighted formula. Absolute integrability of the unweighted continuous-time correlation is not used or claimed.

## 4. Absence of measurable arithmetic obstructions

**Lemma.** If a measurable function $|h|=1$ and a constant $|\lambda|=1$ satisfy
$$
       h(Fx)=\lambda e^{i(\theta\cdot K(x)+b\tau(x))} h(x)
       \quad\text{a.e.},                                           \tag{6}
$$
then $b=0,\ \theta\in2\pi\mathbb Z^3,\ \lambda=1$.

We give details because testing (6) on periodic points without establishing regularity of $h$ would leave a gap.

### 4.1. Two kinds of local surfaces

In collision coordinates write $\alpha=p\cdot dQ$. In a surface chart $y$ with tangential covector $z_j=p\cdot\partial_j Q$, these are regular coordinates away from grazing, $\alpha=z\cdot dy$, and $R(y,z)=(y,-z)$. In particular $R^*\alpha=-\alpha$. The shift by $s_\flat$ preserves this one-form since $p\cdot dp=0$. Differentiating flight length gives
$$
                         d\tau=F^*\alpha-\alpha                       \tag{7}
$$
on each smooth branch, as reflection preserves tangential momentum.

Fix a nongrazing chart about some impact, chosen with geodesic base coordinates at its center. On a small interior disc of a descendant after at least one collision, the section surface has uniform $C^{1,\gamma}$ bounds on compact nongrazing regions. Indeed [S, (4.5), Lemmas 4.5–4.6 and the chart after Definition 9.1] give a front with Hölder curvature and bounded first derivatives, and the projection back to a transverse last collision is smooth there with bounded derivatives on compact sets. Its tangent plane in impact coordinates satisfies
$$
     \delta p = B^+ (I-pp^t)\delta Q,\qquad
     B^+=\mathcal R B^-\mathcal R+2\kappa_{\rm ball}\, c\,\Pi^*\Pi
           \quad\text{on }p^\perp,                                  \tag{8}
$$
where $\mathcal R$ is orthogonal reflection, $c=p\cdot n>0$, $\Pi=I-p n^t/c$, and $\kappa_{\rm ball}$ is the curvature of the ball. This is [S, (3.11), Lemmata 3.4–3.5, (9.1)] applied from the preceding shifted section. The incoming front has $0\le B^-\le(\tau_- -s_\flat)^{-1}I$ by free flight. Projection perpendicular to $p$ removes the change in time of impact. In particular $\Pi(I-pp^t)\delta Q=\delta Q$. Formula (8) bounds $|\delta p|$ by $C|\delta Q|$ on the chart, and
$$
                   \delta Q\cdot\delta p\ge 2\kappa_{\rm ball} c|\delta Q|^2 .
$$
Thus projection to $y$ has uniformly bounded inverse differential on the surface. Its local graph $z=z(y)$ has symmetric derivative, since (8) is symmetric on the projected vectors and the Hessian term from $Q(y)$ is symmetric. At the center of the base chart that term in $Dz$ is $-\kappa_{\rm ball}c$ times the surface metric. Shrinking the chart, $Dz\ge c_1 I$ for a fixed $c_1>0$, uniformly for these graphs. The reversed graphs have $Dz\le-c_1 I$. In particular the two kinds are transverse. Uniform graph radii on discs a fixed chart distance from their piece boundaries follow from the differential bounds, the bi-Lipschitz charts and the uniform Hölder modulus of their derivatives (apply the inverse function theorem on a small ball where the differential varies by less than half its minimum singular value).

### 4.2. Passing measurable phases to surface traces

We construct positive finite measures on compact families of discs of both kinds, with the following properties on each side.

* The center distribution is dominated by $\mu$ and misses arbitrarily little of $\mu$ in a fixed smaller chart.
* The integral of surface areas restricted to these discs, with respect to the disc distribution, is bounded as a measure by $C\mu$.
* A disc carries a continuous unit function $H_P$ agreeing with $h$ for area-a.e. point on almost every disc $P$, and
  $$
        H_P(y')/H_P(y)=\exp\left(ib\int_{y}^{y'}\alpha|_P\right).      \tag{9}
  $$
  The integral is along the surface. It is path independent on a graph disc by symmetry of $Dz$.

Here is the construction. Take a compact smaller chart region $E$ with positive measure, null boundary and positive distance to grazing and the chart edge. For the reversed construction work in $RE$ before reversing. For each large $n$ start with the representation of $\mu$ as an integral of standard families and take descendants at time $n$. Equivalently one may use finite mixtures that approximate the integrals needed at this $n$, as detailed below. Choose centers by descendant probability in $E$, omitting the layer of width $d$ at piece boundaries. By (1) and the layer estimate the omitted mass is at most $Cd$. At retained centers take graph discs over closed $y$-balls of a common small positive radius depending on $d,E$, lying inside the piece. The area on each such disc is bounded by $C$ times the probability on its whole piece restricted to the disc, by the chart and density bounds. Integrating over centers costs at most the full probability of each piece, so the averaged areas are dominated by $C$ times the full descendant law.

On such a disc the ratio from the exponential in the iterated (6) is precisely
$$
 \exp\left( ib\int_{\text{arc}}\alpha
               -ib\int_{F^{-n}(\text{arc})}\alpha \right)
$$
by (7) and the common past itinerary. For an arc over a straight segment the second integral is $O(\nu^n)$ by backward contraction, uniformly on the disc. Approximate $h$ in $L^1(\mu)$ by Lipschitz functions $h_j$ of modulus at most one with errors at most $2^{-j}$. Choose $n=n_j\to\infty$ so $\nu^{n_j}(1+\operatorname{Lip} h_j)\to0$. Replace $h(F^{-n}x)$ on the disc by $h_j$ at the preimage of the center. Its variation after approximation is bounded by $C\nu^n\operatorname{Lip} h_j$. Set the phase at the center by this value times the accumulated phase including $\lambda^n$, normalized to modulus one (use one at zero), and extend by (9). Normalization costs at most twice the error against a unit value. Thus the averaged area integral of $|H_P-h|$ tends to zero, by the area bound and invariance. The a.e. identity (6) is used only at area-typical points, never required at the center.

For clarity about the integration over families, at stage $j$ take a finite convex combination of starting standard probabilities approximating the following integrals of the kernel representation to error $2^{-j}$ each. Use the first $j$ of a countable dense set of continuous tests on $X$ after $F^n$, the functions $|h-h_l|\circ F^n$ for $l\le j$, and $|h-h_j|$ at the start. The exceptional sets of the iterated identity and singular itineraries of zero invariant measure have zero probability for almost every kernel used. Such a finite choice exists by approximation of the bounded finite-dimensional integral by convex combinations. Now there are only countably many pieces, on which the local graph construction varies measurably with the center (use the inverse branch at that center). The full endpoint laws tend weakly to $\mu$, with the required approximation errors. This implements the preceding estimates without a measurable selection of decompositions of the kernels.

Use centered graph coordinates and the center phase to take a weak subsequential limit of the disc measures in the compact closure in $C^1$ times the circle. Compactness follows from the uniform $C^{1,\gamma}$ bounds. The first two properties follow by testing continuous functions, using $\mu(\partial E)=0$ for centers. The prescription (9) is continuous in these data. For fixed $l$ the limiting averaged integral of $|H_P-h_l|$ is at most $C2^{-l}$ by the estimates just given. Area domination then gives the trace assertion upon letting $l\to\infty$. For the other side, $h\circ R$ satisfies (6) with $\lambda^{-1},\theta,-b$, by reversal. Push its discs by $R$, which reverses the sign of $\alpha$. This gives (9) with the original sign on both sides.

### 4.3. Intersections and the clock frequency

Choose $d$ so that the two center laws each miss less than $\mu(E)/4$ in $E$. Since both are dominated by $\mu|_E$, their supports share a center. Take support discs through this center. Restrict to small neighborhoods in the two disc spaces, normalize the measures, and denote them by $P_+$ and $P_-$. By transversality, every pair $U,S$ in the two supports has a unique local crossing $I(U,S)$ in the interior of both graphs, varying continuously, with a uniform margin to their edges. This follows also by solving $z_U(y)=z_S(y)$, whose derivative difference is positive definite. Area domination persists with a finite new constant.

For each fixed $U$, the distribution of $I(U,S)$ for random $S$ is absolutely continuous with bounded density relative to area on $U$. Indeed, if the intersection is in a ball of radius $r$, then $S$ has area at least $c_2 r^2$ in the doubled ball for small $r$. The mean area there is at most $Cr^4$ by domination and smoothness of volume. This bounds the crossing probability by $Cr^2$, giving the assertion by ball coverings. The same holds with roles exchanged. Fubini and the trace property therefore give
$$
                        H_U(I(U,S))=H_S(I(U,S))
$$
for product-a.e. pair, hence for **every** pair in the supports by continuity. This step avoids assuming that area-null exceptional sets on individual discs miss designated intersections.

If $b\ne0$, consider a quadrilateral of crossings from $U,U'$ and $S,S'$, traversed in alternating directions on the four discs. By (9) its circulation of $\alpha$ belongs to $(2\pi/b)\mathbb Z$. We show there are arbitrarily small nonzero circulations.

Here are details ensuring freedom to vary the neighboring discs. For a fixed $U$, push $P_-$ restricted to each member of a countable neighborhood basis of the negative disc space to the $y$-coordinates of the crossing. These measures are absolutely continuous by the preceding bound. For almost every $S$, for each basis neighborhood containing it, the crossing coordinate is a Lebesgue point of strictly positive density for that restricted measure. This follows by differentiation and countability. The statement also holds with roles exchanged, so fix a pair with both properties by Fubini (the densities can be read as limits of ball ratios). Put its crossing at $y=0$, and write $A=Dz_U(0)$, $B'=Dz_S(0)$.

Fix a unit vector $v$ in base coordinates. In neighborhoods shrinking to $S,U$ choose $S',U'$ giving $I(U,S')$ and $I(U',S)$ at respective base points $rv+o(r),rv+o(r)$, for a common sequence $r\downarrow0$. Indeed for each neighborhood pair and each fixed relative tolerance $\varepsilon>0$, the ball of radius $\varepsilon r$ about $rv$ has positive restricted mass on both sides for all sufficiently small $r$ by the Lebesgue point property. Let the tolerance tend to zero. Uniform invertibility of the difference derivative gives the fourth crossing at $O(r)$, and linearization gives $2rv+o(r)$. Explicitly the intercept shifts of $S'$ and $U'$ are $(A-B')rv+o(r)$ and $(B'-A)rv+o(r)$. Subtract the constant one-form $z_U(0)\cdot dy$, whose circulation is zero. In coordinates scaled by $r$ in both $y,z$, the four arcs over straight segments converge in $C^1$ to the parallelogram with successive first two edges $(v,Av)$ and $(v,B'v)$. The integral of $z\cdot dy$ divided by $r^2$ tends to $v^t(A-B')v>0$ for that orientation. This contradicts the discrete set of possible circulations. Hence $b=0$.

### 4.4. Lattice frequencies and the covariance

Now the traces are constant on each disc. The intersection identity forces a single common value for the two restricted families. This is an atom of $h_*\mu$ by area domination and positive total disc area. By ergodicity and (6), after dividing by that value, $h$ takes values almost surely in the countable subgroup generated by $\lambda,e^{i\theta_1},e^{i\theta_2},e^{i\theta_3}$. If this finitely generated abelian group is infinite it has a nonzero homomorphism to $\mathbb R$. Applying it gives a measurable finite real transfer with increment $c_0+c\cdot K$, using the images of the generators. Its partial sums are tight as differences of identically distributed variables. Division by $n$ forces $c_0=0$ by the ergodic theorem. Division by $\sqrt n$ forces $c=0$ by the nondegenerate displacement CLT, a contradiction. Thus the group is finite. On a cover of side a common multiple of the orders, $h(x)e^{-i\theta\cdot j}$, with $j$ the translation label, is a map eigenfunction with eigenvalue $\lambda$. Mixing forces it to be constant, proving the lemma.

Finally if some real combination $g=u\cdot f$ has zero variance rate, exponential summability gives $\sup_n\mu((S_ng)^2)<\infty$ by expanding the square and using $\sum j|\mu(g\,g\circ F^j)|<\infty$. A weak $L^2$ limit of the averages of $S_jg$, $1\le j\le N$, satisfies $H-H\circ F=g$ by telescoping and the mean ergodic theorem. Exponentiating a small nonzero multiple contradicts the lemma for $u\ne0$ (the centering gives a constant phase). This proves $\Gamma>0$.

## 5. Finding two portions with different phases

For fixed $L_0$ call a starting measure admissible if it is a standard family with a unit complex phase on each piece of seminorm at most $H$ as in (3). Its underlying probability is the family with phases removed. For $u\ne0$ let
$$
                  L(u)=\max(1,|u|^{-2}).
$$
Our goal, proved at the end of §6, is the bound
$$
     |(T_u^n\sigma)(g)|\le C\|g\|_{\rm Lip}\exp(-c n/L(u))             \tag{10}
$$
for every admissible $\sigma$. Constants may depend on $L_0$ and the table. The Lipschitz norm includes the supremum. No uniform large-$|b|$ estimate is needed.

### 5.1. A finite partition test

Given a finite partition into $\mu$-continuity sets $Q_l$, a minimum time $m_0$, and $\epsilon_0>0$, there is a constant $C_*$ so that for every admissible $\sigma$ one can find
$$
   m_0\le m\le C_* L(u),\qquad
   \sum_l |(T_u^m\sigma)(Q_l)|<\epsilon_0 .                          \tag{11}
$$
All partition boundaries here are compact null sets. For small $u$ take $m=\lceil B_1/|u|^2\rceil$. The unrestricted mass equals the initial mass times $\exp(-m u^t\Gamma u/2)$ up to a uniform $o(1)$ by (4). Take $B_1$ large. Each cell test asymptotically multiplies this answer by $\mu(Q_l)$. To see this, omit phases of the last $j=\lfloor m^{1/4}\rfloor$ flights at cost $O(j|u|)$. The weight at $m-j$ has bounded seminorm by (3). Split its real and imaginary parts as in (4), use (2), then uniform equidistribution for the remaining time. The preceding bounds prove (11) for all sufficiently small nonzero frequencies.

On a compact set of frequencies separated from zero, suppose there is no uniform upper time. Choose a sequence with no successful time through $2N$, $N\to\infty$, and $u_N\to u_*\ne0$ along a subsequence. At time $N$ the underlying probabilities tend to $\mu$. Passing to a weak subsequence, twisted measures converge to $h_0\mu$, $|h_0|\le1$, by domination on continuous tests. For each fixed $j\ge0$, at $N+j$ the weak limits tested on cells are $T_{u_*}^j(h_0\mu)$. Indeed the fixed future integrands have discontinuities in a $\mu$-null set, the frequency error is uniform, and the underlying positive probabilities converge weakly. The assertion for discontinuous tests follows by continuous approximation outside small neighborhoods of the closed singular and boundary sets, or the a.e.-continuity form of weak convergence applied to the positive and negative parts along subsequences.

On $L^2(\mu)$ the density action $U h=(w_{u_*}h)\circ F^{-1}$ is unitary with no eigenfunction, by §4 and ergodicity of $F$. For each $g\in L^2$, the Cesàro mean of $|\langle U^j h_0,g\rangle|^2$ tends to zero. Indeed apply the mean ergodic theorem to conjugation by $U$ on Hilbert–Schmidt operators, tested on the two rank-one squares. A nonzero invariant compact operator would give a nonzero compact positive commuting operator and hence a finite-dimensional $U$-invariant subspace by taking a positive-eigenvalue eigenspace of its modulus. The restriction of $U$ would then have an eigenvector. Thus some fixed $j$ works simultaneously for the finitely many cell indicators, contradicting failure through $2N$. This proves (11). It does not assume any rate of twisted mixing.

### 5.2. Local use of the first encounter construction

We detail how to choose the partition **before** (11), since the time $m$ in (11) depends on the phases. We work with underlying standard families and their descendants. Choose a small radius $\rho>0$ in the chart of an heir. The choice can be made arbitrarily small, depending on the desired variation $H(C\rho)^\gamma$. The geometric construction in the proof of [S, Proposition 9.21] has these properties.

* A bound $K_0$ can be fixed depending on $\rho$ and the table. Then the initial gap thresholds $\eta,e_*>0$ of [S, Definition 9.20] can be taken arbitrarily small. There are a fixed lookback $N$, a good set of $\mu$-measure at least $1/2$, and a finite partition of sufficiently small diameter by continuity sets. In a cell meeting the good set, any two regular points of descendants at the same time $m\ge N+k_0$ can serve as centers for the tent couplings below. Regularity is required separately on each labeled piece.
* The total underlying mass of points failing the piece conditions can be made at most $1/128$. To verify the constants, the proof of [S, Proposition 9.21] takes a compact set at positive distance from the past singular set $S_N$ losing at most $1/4$, and removes points too close to a forward tangency at the $N$ past positions, losing at most $1/4$. In that proof the sum of the required widths is $O(\rho+N(r_N^{1-\beta}+r_N^{2\beta}))$, with $r_N$ exponentially small in $N$ and $\beta=\gamma/(2+2\gamma)$. Uniform continuity of the past branches on the compact region then fixes the cell diameter. This is the set called $G$ there. The piece exceptions are chart boundary layers of widths $C_G\rho$ now and $C_G r_N^{1-\beta}$ at the ancestor $N$ steps back, and pieces of $P>P_0$. By (1) and ancestry their total mass is at most
  $$
             C(\rho+r_N^{1-\beta})(B+C_0)/\delta
                       +(B+C_0)/(\delta P_0).
  $$
  Choose $P_0$ large, $\rho$ small, then $N$ large. The extra fixed size cutoff can be included in $K_0$. The cell diameter can be further reduced arbitrarily, using for instance a finite ball cover with null boundaries followed by successive differences. The first-encounter geometry now follows from [S, Definition 9.11, Lemma 9.12 and the proof of Proposition 9.21]. In particular, all points within chart distance $\rho$ of the first center have partners on the second piece within $e_*^{2\beta}$ in section distance, with the prescribed gaps. The tent used below vanishes within $e_*^{2\beta}$ of the source piece boundary, taking $C_G>2$ and $e_*$ small. None of these steps uses the complex weights.

Take $m_0$ large enough for (3), the lookback and equidistribution of the underlying probabilities, so the union of cells meeting the good set has mass at least $7/16$. Use (11) with $\epsilon_0=1/128$. In the indicated union let $a_l$ denote the mass on regular points and $v_l$ its complex integral with evolved unit phases. Then $\sum a_l\ge7/16-1/128$, $\sum |v_l|\le 2/128$. The cells with $|v_l|>a_l/4$ have total regular mass at most $8/128$. Thus some cell has regular mass at least $1/(4J)$, $J$ the number of cells, and $|v_l|\le a_l/4$.

Normalize this regular portion. For two independent phases $Z,Z'$ from it, the expectation of $|Z-Z'|^2$ is at least $15/8$. Consequently the fraction of pairs at distance greater than $5/4$ is at least $(15/8-25/16)/(4-25/16)=5/39$, by the bound $4$ on the square. Partition the circle into finitely many arcs of chord diameter at most $1/16$. With $J_c$ arcs, some ordered pair of arcs contains mass at least $5/(39J_c^2)$ of these separated pairs. Each arc therefore has at least that much marginal probability, and **all** cross distances exceed one. Since the cell diameter was chosen small enough that (3) gives variation less than $1/2$ on each piece inside it, the two groups of pieces are disjoint. Denote them by $I,J'$, with piece probabilities $p_i,p_j$. Both sums of probabilities are bounded below uniformly. Choose one regular center per selected piece with phase in the corresponding arc.

For each $i,j$ across the groups use the initial fraction
$$
       q_{ij}(x)=d_0 p_j(1-d_i(x,x_i)/\rho)_+
$$
on piece $i$, where $d_i$ is its chart distance. Write $m_{ij}$ for its integral against piece probability. Then $c_\rho d_0p_j\le m_{ij}\le d_0p_j$. These are initial couplings of [S, Definition 9.20] for the following reasons. The tent's maximum to mass ratio is bounded by the uniform area estimate on the inner half-disc, its relative seminorm is bounded in terms of $\rho$, and the partner pushforward of the restricted first probability is at most $C_\rho$ times the second probability by [S, Lemma 9.19] and the two interior discs. Thus $K_0$ can be chosen independently of $\eta,e_*$, as above. Scaling the tent by $d_0p_j$ leaves these relative estimates unchanged. For $d_0>0$ sufficiently small the sum of fractions removed from each source and each target is at most $1/2$, the latter after multiplying each pushed fraction by $p_i/p_j$. Put
$$
                        M=\sum_{i,j}p_i m_{ij}\ge M_*>0 .            \tag{12}
$$
The lower bound is uniform in $u,\sigma$ for the fixed cutoff $L_0$. It may be very small. All later small error budgets will be proportional to $M$, so the size of the partition causes no circular choice.

## 6. Cancellation with a moving partner

### 6.1. Cost of returning to admissible measures

We call the sum of absolute scalar coefficients of an expansion into admissible measures its cost. These expansions are used only after a specified number of extra twisted iterates. We give two elementary rules.

* A positive piece density bounded above and below by positive constants, of bounded seminorm, multiplying a unit phase of bounded seminorm, on a family of bounded $W$, can be returned to admissible form at cost exactly its mass after a uniformly bounded wait. Use (2) on the density and (3) on the phase, including the twist over the wait. A scalar phase dependent on the piece is allowed. With a lower bound of size $n^{-A_1}$ and the other bounds fixed, the wait is $O(1+\log n)$.
* On a probability family of bounded $W$, suppose a complex piece density $h_k$ has
  $$
    \|h_k\|_\infty+[h_k]_\gamma\le C_2 e^{C_2 k},\qquad
                    \int|h_k|\le d r^k,\quad 0<r<1,\quad d>0.       \tag{13}
  $$
  After at most $C_3(1+k)$ iterates its cost is at most $3d r^k$. In fact split into the four signed nonnegative parts of real and imaginary components and add $d r^k/4$ to each, so offsets cancel. Their summed mass is at most $(\sqrt2+1)d r^k$. Apply (2) after division by a common upper bound, using the added offsets for the lower bounds on both normalized densities and masses before renormalizing the probability. Apply (3) with initial phase one. Here $C_3$ may depend on $d,r,C_2$. The same proof works for $k=0$ alone. Before the wait finishes the original total variation bound suffices on bounded tests. These rules respect scalar factors outside the family.

### 6.2. The paired evolution

Fix one ordered pair of §5, suppress its two indices, and take its two probability laws $\xi,\bar\xi$. Use $q_0=q_{ij}$, $m'=m_{ij}$. For $k\ge0$ write $\xi_k=F^k_*\xi,\ \bar\xi_k=F^k_*\bar\xi$. By [S, Proposition 9.27 and its construction] there are fractions $q_k,\bar q_k$ and partner maps $v_k$ with
$$
        (v_k)_*(q_k\xi_k)=\bar q_k\bar\xi_k,\qquad
        m_k=\xi_k(q_k),\quad m_0=m'.
$$
Here $m_0$ denotes paired mass locally. Both marginals at $k+1$ are dominated by their untwisted pushforwards from $k$, including the first step. The following bounds hold for constants fixed by the geometric choices, where $0<\lambda_0,\vartheta<1$ and $e_k=e_*\lambda_0^k$.
$$
 \begin{aligned}
  |v_k(x)-x|&\le e_k^{2\beta}\quad(q_k(x)>0),\\
  m_k-m_{k+1}&\le C_P(\eta+e_*^\beta)\vartheta^k m',\\
  \|q_k\|_\infty+\|\bar q_k\|_\infty&\le C m',\\
  [q_k]_\gamma+[\bar q_k]_\gamma&\le C e_k^{-2\beta\gamma}m'.
 \end{aligned} \tag{14}
$$
Use properties (A)–(D) in [S, Lemma 9.28] for the more precise distance and seminorm, and [S, Lemma 9.29] at $k=0$ as well because the tent vanishes near the piece boundary. The constant $C_P$ is independent of $\eta,e_*$ once $K_0$ is fixed. Here $\lambda_0$ is the fixed $\lambda_\circ$ used in [S, proof of Proposition 9.27].

Let $Z_0$ be the evolved phase on the source at the chosen encounter time, and $Z_k$ its subsequent twisted evolution by (3). On the target set
$$
           Y_k(v_k x)=Z_k(x)\quad(q_k(x)>0).
$$
Only $\bar q_kY_k$ will be used outside this set, with value zero there. The assignment is unambiguous by [S, property (B) of Lemma 9.28]. Two details about this assignment matter.

**Regularity on target pieces.** We have
$$
                  [\bar q_k Y_k]_\gamma\le C e_k^{-2\beta\gamma}m'. \tag{15}
$$
Here and in (14) seminorms are taken on each entire descendant piece, even if several different source pieces supply partners there. For the proof, use the last comparison in [S, proof of Lemma 9.29, (9.19)–(9.22)]. At $y,\tilde y$ on a target piece order the densities with $\bar q_k(y)\ge\bar q_k(\tilde y)$ and assume the former positive. Write $x=v_k^{-1}y$, $l=|y-\tilde y|$. If $C_4 l>e_k^{2\beta}$ the supremum bound suffices. If the source boundary distance of $x$ is at most $C_3' l$, the cutoff (9.22) and the bounded Jacobian ratio give $\bar q_k(y)\le C m'(l/e_k^{2\beta})^\gamma$, enough for both terms. Otherwise that proof finds a candidate $\tilde x$ in the **same source piece** within $Cl$ of $x$ having $\tilde y$ as geometric partner. If the corresponding source fraction is zero, (C) there bounds the fraction at $x$ by $Cm'(l/e_k^{2\beta})^\gamma$, again enough. If positive, uniqueness gives $\tilde x=v_k^{-1}\tilde y$. Now (14) and (3) prove (15). In particular no global smoothness of a partner map across different pieces is needed.

**One-step phase error.** For $w=Fx$ with $q_{k+1}(w)>0$, set $y'=v_{k+1}(w)$, $y=F^{-1}y'$. Then
$$
                   |Y_{k+1}(y')-w_u(y)Y_k(y)|\le C_{L_0} e_k^\zeta \tag{16}
$$
for some $\zeta>0$ independent of the small thresholds. Indeed [S, (9.15) and its proof using Lemma 9.22] give $y=v_k(\hat x)$ with $\hat x$ in the same source piece as $x$, $q_k(\hat x)>0$, $|\hat x-x|\le C e_k^{1-\beta}$. The surviving update has $x$ a good point of that pair in [S, Definition 9.6 and Definition 9.23]. Its next lifted ball agrees with that of $v_k(x)$, and the preimage $y$ is in the protected disc about $v_k(x)$ with this same next ball. This last inclusion also follows from [S, Lemma 9.8] giving distance $O(e_k^{1-\beta})$ after collision and the inverse length estimate on the protected disc used in Lemma 9.22. The last ball labels agree in nearby lifts by separation. Thus $K(x)=K(y)$. The flight times differ by at most $C e_k^\beta$ by the common-branch bound and $|x-y|\le C(e_k^{1-\beta}+e_k^{2\beta})$. Alternatively use the distance between impact positions at the two ends of each flight and the first line of (14) at the new end. Finally $Z_k(\hat x)-Z_k(x)=O(e_k^{\gamma(1-\beta)})$ by (3). This proves (16) with $\zeta=\min(\beta,\gamma(1-\beta))$.

Define the complex difference
$$
            D_k=Z_k q_k\xi_k-Y_k\bar q_k\bar\xi_k,\qquad
            E_k=T_u D_k-D_{k+1}.
$$
From the transport identity and (14),
$$
          |D_k(g)|\le m' e_k^{2\beta}\operatorname{Lip}g.            \tag{17}
$$
As a sum of *labeled* source and target densities at the next time, $E_k$ has total integrated absolute value at most
$$
       2(m_k-m_{k+1})+ C_{L_0}m'e_k^\zeta.                          \tag{18}
$$
On the source, the phase propagates exactly, and only removed mass contributes. On the target first remove the lost mass with the old propagated phase, then use (16) on the remaining mass. These densities divided by $m'$ have supremum and piecewise seminorm at most $C_2 e^{C_2 k}$ by (14)–(15), the one-step inverse estimate and branch regularity of $w_u$. For example the old target density on a new piece is $((\bar q_k Y_k)w_u)\circ F^{-1}$ relative to its descendant probability with the inherited weight. Each side has bounded family $W$ by (1) and the initial $P_0$ bound. One can combine the two sides with equal probability weights and double the two densities.

Write $r=\max(\vartheta,\lambda_0^\zeta)<1$. Given any small $d_1>0$, the right hand side of (18) is at most $m'd_1 r^k$ by choosing $\eta,e_*$ small after fixing $\rho,K_0$. Thus by (13) the correction at level $k+1$ can be returned to admissible measures at cost at most $3m'd_1 r^k$ after at most $C_3(1+k)$ further steps. Crucially, the relative cost, unlike the waiting time, can be made arbitrarily small in sum.

### 6.3. Accounting for the two initial phases

Let $\bar Z_0$ be the actual phase on the target piece at the encounter, and let $c'$ be the ratio of the target to source center phase. By the chord separation $|1+c'|\le\sqrt3<7/4$. The paired sum is exactly
$$
 \begin{aligned}
    Z_0 q_0\xi+\bar Z_0\bar q_0\bar\xi
       ={}&(1+c')Z_0 q_0\xi-c'D_0\\
         &+(\bar Z_0-c'Y_0)\bar q_0\bar\xi .
 \end{aligned} \tag{19}
$$
On the paired patch $|\bar Z_0-c'Y_0|\le d_2$ for any prescribed $d_2>0$, by (3), the tent radius and the partner distance, choosing $\rho$ small first and then $e_*$ and the cell diameter small. This is the only phase approximation at entry. By (15) and (13) applied after dividing the density by $m'$, the last term costs at most $3 d_2 m'$ after a bounded wait.

For the first term we need an almost mass-preserving positive decomposition even though the tent vanishes. Write $q_0=(q_0+\epsilon_1 m')-\epsilon_1 m'$ and use the first rule of §6.1, factoring out $m'$ and using (14). The cost is at most $(7/4)(1+2\epsilon_1)m'$. The middle term is handled exactly for $l$ further collisions by
$$
               T_u^lD_0=D_l+\sum_{k=0}^{l-1}T_u^{l-1-k}E_k .        \tag{20}
$$
In particular we never simply discard a small uniform error at a fixed time.

Choose $\epsilon_1=d_2=1/256$, then $\rho,K_0$, then $\eta,e_*$ small enough that $3d_1/(1-r)\le1/64$, and the remaining lookback, partition and times as above. The total return cost per paired sum in (19)–(20) is at most
$$
          m'\big[(7/4)(1+2/256)+3/256+1/64\big]< (15/8)m'.
$$
Here (17) is a terminal estimate, with no return cost. Restore the factors $p_i$ and sum over pairs. The unpaired mass $1-2M$ keeps its original piece phases. Its remaining densities lie between $1/2$ and one with uniformly bounded seminorm. Indeed sum (14) at $k=0$ using $m_{ij}\le d_0p_j$, with $p_i/p_j$ on the target, and use the fraction bounds in §5.2. It returns at cost $1-2M$ by the first rule of §6.1. The overall return cost is at most
$$
                         1-M/8\le 1-M_*/8 .                         \tag{21}
$$
All estimates are summable over countable labeled copies by the displayed mass bounds.

### 6.4. Exponential estimate

For precision, let $A_n$ be the supremum of the left side of (10) over admissible starts and $\|g\|_{\rm Lip}\le1$ at a fixed $u$. It is at most one. For each start, use its $m$ from (11). If $n\ge m$, the preceding identities give a sum of terms bounded by coefficients $a_j\ge0$ times $A_{n-m-t_j}$ whenever $t_j\le n-m$, plus a terminal bound $C e^{-c_4(n-m)}$. The delays $t_j$ after encounter are bounded for (19) and the unpaired part, and bounded by $C(1+k)$ for corrections from level $k$, including the $k+1$ collisions already elapsed. For the terminal bound use (17), and, for terms whose wait has not finished, the original absolute mass estimates from (18) and (19). The unfinished correction indices satisfy $C(1+k)>n-m$, so the geometric tail gives that bound, enlarging $C$ for bounded delays. The coefficients, including all prospective returns, satisfy (21) and $\sum a_j e^{c_5 t_j}\le C$ for some $c_5>0$. These assertions are uniform even when $m$ varies with the start.

Since $m\le C_*L(u)$, there is $c>0$ with $c<c_4$ and
$$
                 \sum_j a_j e^{c(m+t_j)/L(u)}\le1-M_*/16
$$
uniformly. Indeed for $0<c\le c_5$, convexity bounds the increase over the sum in (21) by $(c/c_5)\sum_j a_j(e^{c_5(C_*+t_j)}-1)$, which tends uniformly to zero. Induct on $n$ with the bound $A_n\le C_6 e^{-cn/L(u)}$. If $n<m$ the trivial bound suffices for $C_6\ge e^{cC_*}$. Otherwise, after multiplying by $e^{cn/L(u)}$, the terminal bound is at most $Ce^{cC_*}$, absorbed by increasing $C_6$ so that $C_6 M_*/16$ exceeds this number. The indices in every return are strictly smaller since $m\ge1$. This proves (10).

By (2)–(3) and the splitting argument of (4), (10) holds also for a fixed Lipschitz initial weight against $\mu$, with a changed constant. The uniform bound for admissible starts themselves will be needed below.

## 7. Joint local probabilities and a summable bound

Let $k_n\in\mathbb Z^3,\ s_n\in\mathbb R$, and assume
$$
              (k_n,s_n-na)/\sqrt n\longrightarrow (z,v).
$$
As measures on $X\times X\times\mathbb R$, we have vague convergence
$$
 n^2\int 1_{\{S_nK=k_n\}}\,
      \delta_{(x,F^nx,S_n\tau-s_n)}\,d\mu(x)
       \ \longrightarrow\ \phi_\Gamma(z,v)\,\mu\otimes\mu\otimes dr. \tag{22}
$$
For $k_n/\sqrt n\to z$, omitting the clock coordinate gives the following weak convergence on $X^2$.
$$
 n^{3/2}\int 1_{\{S_nK=k_n\}}\delta_{(x,F^nx)}\,d\mu(x)
       \ \longrightarrow\ \phi_V(z)\,\mu\otimes\mu .                \tag{23}
$$
In particular these formulas allow finite changes in the lattice target, including ones selected by endpoint continuity sets.

Here are details of the inversion. For fixed $v'\in\mathbb R^4$ and Lipschitz $A,B$,
$$
    \mu\left(A e^{iv'\cdot S_n f/\sqrt n} B\circ F^n\right)
             \to \mu(A)\mu(B)e^{-{v'}^t\Gamma v'/2}.
$$
Truncate the last $\lfloor n^{1/4}\rfloor$ terms of the phase and use the endpoint argument of §5.1 with the additional initial weight $A$, then (4). For a Schwartz test $h$ with compact Fourier support and $\widehat h(b)=\int h(r)e^{-ibr}dr$, the integral in (22) tested on $A B h$ is
$$
 \frac{n^2}{(2\pi)^4}
 \int_{[-\pi,\pi]^3\times\mathbb R}
     \widehat h(b)e^{-i(\theta\cdot k_n+b(s_n-na))}
     \mu\big(Ae^{iu\cdot S_n f} B\circ F^n\big)\,du.
$$
After $u=w/\sqrt n$ the Jacobian cancels $n^2$. On the fixed frequency box, $1/L(u)\ge c_{L_0}|u|^2$, so (10) supplies an integrable Gaussian majorant in $w$. The limit follows from normal Fourier inversion. Setting $b=0$ and using three-dimensional inversion proves (23).

For both $\mu$ and every unweighted standard family the same absolute estimate gives, uniformly in $k,s$, for fixed $C_7>0$,
$$
  \Pr\{S_n K=k,\ |S_n\tau-s|\le C_7\}\le C n^{-2}.                  \tag{24}
$$
For the real interval use a nonnegative band-limited Schwartz majorant, obtained by squaring the modulus of an inverse transform of a smooth compactly supported bump of positive integral, dilating at zero and multiplying by a constant. The bound on the Fourier integral also applies to an admissible complex start when tested with the band-limited function itself. By (24), the measures in (22) have uniformly bounded mass per unit interval. For $h\in C_c^\infty$, cut its Fourier transform off smoothly at increasing frequencies. The approximants converge in the Schwartz topology, in particular in $\sum_{j\in\mathbb Z}\sup_{[j,j+1]}|\cdot|$, which controls the integration error by (24). Uniform approximation on compact sets, with a cutoff in the real variable and finite sums of product tests, proves (22). Bounded compactly supported tests continuous almost everywhere for the limiting measure are allowed. The same arguments apply along arbitrary convergent choices of scaled targets, so on compact scaled sets the errors against a fixed such test are uniform by subsequence extraction.

### 7.1. A local bound far from the mean clock

For fixed $C_7$, under $\mu$ one has the improvement
$$
 \mu\{S_n K=k,\ |S_n\tau-s|\le C_7\}
 \le C n^{-2}\left(1+\frac{|s-na|^2}{n}\right)^{-1}.               \tag{25}
$$
We prove this explicitly, since the CLT alone gives insufficient control when summing (22).

Write $R_0=|s-na|$. Use (24) for $R_0\le \max(4C_7,\sqrt n,4)$. The probability is zero when $R_0>C'n$ for a sufficiently large fixed constant $C'$. In the remaining range split the flights into two halves of lengths $\lfloor n/2\rfloor,\lceil n/2\rceil$. One of the two absolute centered clock sums is at least $R_0/4$. Reversing all flights by $RF^n$ preserves the event with $k$ changed to $-k$ and puts the last half first. Hence it suffices to bound the contribution of a large first block of either length $j$.

Use the weight
$$
       d(x)= n^{-2}+\chi(|S_j(\tau-a)(x)|/R_0),
$$
where $\chi\in[0,1]$ is zero through $1/8$, one from $1/4$ onwards and linear between. Its mean is $O(n/R_0^2)$ by the second-moment estimate, including the added floor. On the descendants at time $j$ the density has bounded seminorm by the sum estimate after (3). For each starting standard family in the representation of $\mu$, write $m_G=\mu_G(d)$. The weighted prefix at time $j$ has phase $e^{iu\cdot S_j f}$ read backwards on each piece. By §6.1 the normalized twisted prefix returns to admissible form after a common $O(1+\log n)$ further steps, uniformly on the fixed frequency box for the interval majorant. Thus the absolute characteristic function of the whole weighted sum against that starting law is bounded by
$$
                          C m_G e^{-c n/L(u)}
$$
for large $n$, since at least $n/3$ flights remain. The time spent returning is included in the twist. Integrate the positive weights over the initial kernels and use precisely the majorant inversion of (24), obtaining $C n^{-2}\mu(d)$. This proves (25) after adjusting the constant for bounded $n$.

## 8. Physical cells and physical time

Define the bounded integer function
$$
       J(x,u)=\lfloor Q(x)+u p(x)\rfloor,\quad 0\le u\le \tau_+ ,
$$
with componentwise floor. At collisions the physical cell change in $n$ steps is
$$
                S_nK+J(F^n x,0)-J(x,0).                            \tag{26}
$$
Here one chooses the initial lift in the physical cell zero. The level sets of $J(\cdot,0)$ have null boundaries because each coordinate plane cuts a sphere in surface measure zero. Sum (23) over the finitely many endpoint values in (26), with the correspondingly shifted target. Their product probabilities sum to one, yielding the claimed map limit.

Liouville probability on cell zero is the image of
$$
                a^{-1}d\mu(x)\,du,\qquad 0\le u<\tau(x),             \tag{27}
$$
using the lift $Q(x)+up(x)-J(x,u)$. This follows by the flight-coordinate Jacobian $p\cdot n$ and normalization, or [S, §11.3]. From this start the $n$-th future impact has cell $S_nK+J(F^n x,0)-J(x,u)$. Apply (23) with the extra Lebesgue variable $u\in[0,\tau_+]$ and the condition $u<\tau(x)$. The endpoint factors now sum to $a$, canceled by (27). The boundary sets are null by Fubini, since $Q+up$ hits a cell face at isolated $u$ except for directions parallel to that face, of zero measure.

For flow time $t>\tau_+$, decompose by the number $n$ of impacts after the start. If $y'=F^n x$ and $r=S_n\tau-t$, the final age is $u-r$ and the contribution to cell $\Delta$ is
$$
 \frac1a\int d\mu(x)\int_0^{\tau_+}du\
  1_{\{u<\tau(x),\ 0\le u-r<\tau(y')\}}
  1_{\{S_nK=\Delta+J(x,u)-J(y',u-r)\}} .                          \tag{28}
$$
The integrand is taken as zero outside the age constraints. There are finitely many label pairs and $|r|\le\tau_+$. For $|n-t/a|\le A_0\sqrt t$ and $\Delta/\sqrt t\to y$, use (22) with $s_n=t$ and these finite target shifts, adjoining $du$. The age inequalities and cell labels have null discontinuity sets under $\mu\otimes\mu\otimes dr\,du$ by Fubini and regularity of the flight outside a null set. Changing from $r$ to the final age has absolute Jacobian one. Thus the integrated limiting weight summed over all label pairs, including $1/a$, is $a^2/a=a$. Uniformly on this central range (28) is
$$
          a n^{-2}\phi_\Gamma\left(\Delta/\sqrt n,(t-na)/\sqrt n\right)
                                      +o(n^{-2}).                  \tag{29}
$$

Only $n\asymp t$ can contribute by the two flight bounds. Outside the central range, (25) and the bounded age interval and finite shifts bound the sum by $C t^{-3/2}/A_0$ for $A_0\ge1$, by comparison with the integral of $(1+s^2)^{-1}$. Multiply the central sum by $t^{3/2}$ and set $w=(n-t/a)/\sqrt t$. The mesh is $t^{-1/2}$. Letting $t$ and then $A_0$ tend to infinity gives
$$
        a^3\int_{\mathbb R}\phi_\Gamma(\sqrt a\,y,-a^{3/2} w)\,dw
                =a^{3/2}\phi_V(\sqrt a\,y)=\phi_{V/a}(y).
$$
The first equality uses the spatial marginal of the joint Gaussian, so no independence of time and displacement was assumed. In fact the centered clock sum is unchanged and the translation sum negated by $RF^n$, which gives a zero cross block of $\Gamma$ directly. This completes the proof of the stated partial result.

## 9. Verification boundary

The proof is mathematical and depends on the cited preprint. The accompanying finite rational checks audit identities and inequalities used here, including phase accounting, signs, scaling and the need to integrate over the initial and final ages. They cannot certify the cited geometry, qualitative mixing, limit passages or the complete argument. The proposed extensions in §§3–8 require independent mathematical review. In particular the local argument uses the **piecewise construction** in [S, §9], including (9.15) and the boundary cutoff for the target density. A black-box CLT or a two-point correlation estimate cannot replace those steps.
