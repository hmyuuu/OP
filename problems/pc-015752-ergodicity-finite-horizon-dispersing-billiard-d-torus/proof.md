# Ergodicity from one-sided estimates on finite billiard trajectories

**PC-015752 · Proposed Full Solution · pending independent review**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and method

**Theorem.** Let \(Q\) be the free region of the flat \(d\)-torus, \(d\ge3\), with finitely many disjoint embedded compact strictly convex scatterers having \(C^3\) boundaries and positive definite second fundamental forms. Suppose free paths have bounded length. The unit speed specular billiard flow is ergodic for Liouville measure.

We use the bounded-length formulation in the [problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015752/). In particular there is a bound \(H\) on regular free flights. A transverse partial flight in the interior has the same bound by extension, or by approximation on any compact contact-free subsegment. Tangencies count as contacts. We allow arbitrarily small positive incidence cosines and do not assume a uniform bound on runs of nearly tangent collisions.

Here is the main idea. On a plane section let \(f\) be the indicator of an invariant set. For either time direction we construct an exceptional set \(E^\pm(r)\) outside of which one can vary the starting position by \(r\) while keeping the direction after any prescribed number of collisions fixed. We prove
\[
 \limsup_{r\downarrow0} r^{-1}\int_{E^\pm(r)}\phi\,dx
 \ \le\ \int\phi\,d\nu^\pm,\qquad \phi\ge0,                         \tag{1}
\]
for finite local measures carried by orbits with exactly one tangency, on the indicated side. A change of variables for pairs gives \( |Df|\le C(\nu^++\nu^-)\) in the sense of distributions and measures. At a future tangency, displacements along a past graph cost \(O(r)\) on the past side and only \(o(r)\) on the future side. Thus \(Df\) there annihilates a direction transverse to its supporting sheet. This forces \(Df=0\). The two time directions are interchangeable.

The order of the estimates matters. We measure the exceptional **centers** by tracing back from a single near tangency. We never need a tube estimate for the entire pullback singularity set. We prove the comparison of invariant labels using finite trajectories, so we do not assume an absolute continuity theorem for infinite stable leaves.

For context see [Open problem 3, §3.1](https://arxiv.org/pdf/1402.7010#page=5), [the local theorem, Conditions 4.1–4.2](https://www.renyi.hu/~bp/pub/sing.pdf), and [the complexity condition and optical formulas, §§1, 2.3–2.4](https://doi.org/10.1007/s00023-008-0389-1). We use no conditional billiard theorem from these works. External mathematical inputs are the pointwise ergodic theorem for a finite invariant measure, the inverse and implicit function theorems, ordinary change of variables, and standard integration, approximation and Radon measure facts. The derivative argument is given below.

## 2. Sections, regular paths and grazing coordinates

Work in Euclidean lifts. There is a gap \(g>0\) between distinct lifted bodies by periodicity and compact disjointness. Consecutive contacts are on distinct lifts by convexity. With \(n\) the normal pointing into the free region, \(K=Dn\) on the tangent space satisfies \(\kappa I\le K\le\kappa' I\) for \(\kappa>0\). Throughout, smoothness of a regular branch means the available \(C^2\) regularity. Constants denoted by \(C\) may change between estimates. They are independent of the number of collisions and the small radius unless otherwise specified.

Use a small plane with normal \(e\), direction space \(E=e^\perp\), and line coordinates
\[
 x=(q,p),\quad q\in E,\quad v=p+\sqrt{1-|p|^2}\,e,\quad p\in E.
\]
Translations of the base plane are understood. Stay away from \(|p|=1\). For the negative orientation use \(-v\), retaining the original coordinates of \(x\). All comparisons of slopes use these original coordinates. The section measure is \(dx=dq\,dp\). Indeed flux on any transversal is the absolute normal speed times area times angular measure, by the straight flow volume formula. Transport between transversals along a regular path preserves this measure. Reflection at fixed impact point is an angular isometry preserving absolute normal speed. In particular the collision map preserves the finite measure \(c\,dA\,d\omega\), where \(c\) is absolute normal speed, \(A\) is boundary area and \(\omega\) sphere area.

We work on a relatively compact open section box \(U\) with room to enlarge it slightly to \(U'\). Require that **at least one** of the two adjacent contacts be transverse, with fixed choice of side and \(c\ge c_*>0\) on \(U'\), and smooth up to that contact. Choose \(h>0\) so small that \(g>40h\) and the base points in \(U'\) are at distance \(>20h\) from all bodies. All initial partial flights are then at least \(20h\). A single free segment can cross the box at most \(M<\infty\) times, by \(H\), bounded diameter and the finite number of possible translates. We freely shrink \(U\) with this margin fixed.

Let \(Z=\{(a,u): a\in\partial Q,\ |u|=1,\ u\cdot n(a)=0\}\) and let \(d\sigma\) be smooth surface volume on this compact manifold. Write an oriented line near tangency as
\[
                 a+w n(a)+t u.                                      \tag{2}
\]
These are smooth local line coordinates \((\zeta,w)\), \(\zeta=(a,u)\in Z\), with \(t\) a flow parameter. In fact, for a nearby point and velocity, solve for the time when the signed distance to the surface is stationary. The second time derivative there at tangency is \(\langle Ku,u\rangle>0\). Normal projection gives \(a\) and signed distance gives \(w\). This gives uniform local bounds by compactness, using finitely many charts. Flux on the lines has density bounded above by a constant times \(d\sigma\,dw\) (use the volume formula with \(dt\)). A point and velocity within \(b\) of \(Z\) give \(|w|\le Cb\) and a change of time \(O(b)\) to stationarity for sufficiently small \(b\). At a transverse hit of small cosine \(c\), the time change is \(O(c)\) and \(|w|=O(c^2)\) by Taylor's formula.

A tangency ahead with earlier collisions transverse is a smooth hypersurface in ray space. At the grazing line the differential of \(w\) is the normal component of the varied position at the grazing time. The change in that time contributes zero. Regular preceding transport is locally invertible. Thus the union over first singular times has volume zero, in either time direction, by countable charts. Free paths, collision maps and any of their finite iterates can consequently be used off a common null set. The same argument applies on the collision section away from \(c=0\).

**Labels.** An invariant set has a measurable \(0,1\) label \(F\) on post-collision states, invariant a.e. under the collision map. Indeed in flight coordinates the flow is translation in the time variable. Integrating the invariance identity over time gives by Fubini a constant label a.e. along almost every flight, agreeing across the next contact by the same argument. Write \(F_+=F\) and \(F_-(a,u)=F(a,-R_a u)\) with \(R_a=I-2n(a)n(a)^t\), so a reversed post-collision velocity is converted to the original post-collision velocity. The map taking a section point to its \(j\)-th post-collision state in either orientation pushes \(dx|_{U'}\) to a measure bounded by \(M\) times collision measure, uniformly in \(j\). Inverting \(j-1\) steps leaves just the possible crossings on one flight. Thus pulling \(F_\pm\) back from any such state defines the same section label \(f\) a.e., since the forward and reversed descriptions agree on a common free flight. It represents the invariant set a.e. in the associated flow box, without restricting an ambient null set arbitrarily.

## 3. Linear optics and two tangencies

Represent a variation of a line at a point by \(J\), position variation projected orthogonally to the velocity, and \(V\), velocity variation. Free propagation over length \(\tau\) gives \((J+\tau V,V)\). At incidence with incoming unit velocity \(u\), write \(c=-u\cdot n>0\), \(R=I-2nn^t\), and set
\[
 P J=J-u\,\frac{n\cdot J}{n\cdot u},\qquad
 S=2c P^* K P\ \ge 2\kappa c I.
\]
Here \(P:u^\perp\to T_a\partial Q\) takes transverse displacement to actual impact displacement, so \(|PJ|\ge|J|\) and \(\|P\|\le 1/c\). The reflected data are
\[
                   (RJ,\ R(V+S J)).                                  \tag{3}
\]
Indeed differentiating \(u-2(u\cdot n)n\) gives the reflected velocity variation plus \(2c K P J-2(u\cdot K P J)n\), which equals \(R S J\). Projecting the common impact displacement onto the outgoing perpendicular gives \(RJ\).

For a pencil \(V=BJ\) with \(B\ge0\) symmetric, reflection adds \(S\) and conjugates by \(R\). Free propagation replaces the slope by
\[
       L_t(B)=B(I+tB)^{-1}=\tfrac1t[I-(I+tB)^{-1}],\qquad t>0.          \tag{4}
\]
The new position map is invertible. Starting instead from \(J=0\) and arbitrary \(V\), a first positive flight gives all \(J\)'s and slope \(I/t\). These observations work in both orientations.

**Simple tangencies have full surface measure in \(Z\).** At \((a,u)\in Z\) we can vary within \(Z\) with initial \(J=0\) and arbitrary \(V\perp u\). Take
\[
                \dot a=-u\,\frac{n\cdot V}{\langle Ku,u\rangle}.
\]
This satisfies the linearized tangency condition. At a subsequent tangency with only transverse reflections in between, the resulting position variations span the whole velocity perpendicular by (3)–(4), including for a direct flight. Thus the later grazing coordinate has nonzero differential on \(Z\). Such double contacts lie in a countable union of positive-codimension submanifolds of \(Z\), using the first further tangency and local continuations of the transverse prefix. Reverse the velocity for the past. Hence for \(\sigma\)-a.e. \(\zeta\) the ray through it has no other tangency in either direction, at any finite collision index. No assumption on a third tangency is needed.


## 4. Finite graphs and their size

In either orientation let \(a_0=q\), \(v_0\) the oriented initial velocity and \(a_i,v_i\) the impact and outgoing velocity at collision \(i\ge1\). Write \(\tau_i=|a_i-a_{i-1}|\), \(c_i=-n_i\cdot v_{i-1}\). Use consistent lifts. Put
\[
 b_i=\min\left\{b_0^*,\ 
    \min_{6h\le t\le\tau_i+h}
    \operatorname{dist}\big((a_{i-1}+t v_{i-1},v_{i-1}),Z\big)\right\},    \tag{5}
\]
with a fixed sufficiently small positive cap. The short extension is along the incoming straight line. On regular flights \(b_i>0\) by strict convexity and separation, and \(b_i\le C c_i^2\) by (2), evaluating at stationarity for small \(c_i\). In particular this detects both close misses and shallow hits.

For a center ray set \(W_0=1\) and
\[
 W_i=\max\left\{\prod_{l=1}^i(1+\alpha c_l),\ 1+\alpha i c_i\right\},
 \qquad \alpha=\kappa h,\quad i\ge1.
\]
Fix a large constant \(A\) as justified below. In each orientation let
\[
            E^\pm(r)=\bigcup_{i\ge1}\{b_i\le A r/W_{i-1}\}.             \tag{6}
\]
Ignore null singular orbits, or add them to both exceptional sets. These sets are measurable.

**Finite graph lemma.** For all sufficiently small \(r\), at a regular center outside \(E^\pm(r)\), for every \(N\ge1\) the level \(v_N=\mathrm{const}\) through the center has a smooth graph over \(|q'-q|<r\) in \(U'\), with the same ordered lifted bodies and no new collision through step \(N\). Its slope \(dp/dq\) is symmetric, with norm at most \(L\), nonpositive for \(+\) and nonnegative for \(-\). On the side with uniformly transverse adjacent contact the absolute slope is at least \(\gamma I\) in matrix order, for some \(\gamma>0\). All these constants are independent of \(N\). For a given \(N\) only the first \(N\) event exclusions in (6) are needed.

*Local graphs.* The differential of \(p\mapsto v_N\) at fixed \(q\) is invertible by the point-source pencil of §3. In addition, for fixed \(q\), ordered lifted bodies and terminal direction \(v_N\), there is at most one regular path. Its contact tuple minimizes the convex functional
\[
               \sum_{i=1}^N |a_i-a_{i-1}|-v_N\cdot a_N
\]
over the product of the solid bodies. At the proposed tuple the gradient in \(a_i\) is \(v_{i-1}-v_i=-2c_i n_i\). Its pairing with displacement into that body is strictly positive for every other point of the body by strict convexity. The supporting inequality proves unique minimality.

*Backward optics.* On this level let \(J_i,V_i\) be outgoing variations (at 0 the initial ones). We have \(V_i=-B_i J_i\), \(B_N=0\), and for \(i=N,\dots,1\)
\[
 D_i=R_i^t B_i R_i+S_i,\qquad
 J_{i-1}=(I+\tau_i D_i)R_i^t J_i,\qquad B_{i-1}=L_{\tau_i}(D_i).         \tag{7}
\]
In particular \(0\le B_{i-1}\le I/\tau_i\). At the section the slope is \(\mp P_0^* B_0 P_0\), where \(P_0\) is orthogonal projection \(E\to v_0^\perp\). Indeed \(J_0=P_0\dot q\) and \(\dot p=\pm P_0^*V_0\). If \(|v_0\cdot e|\ge a_*>0\) then \(|P_0\xi|\ge a_*|\xi|\) on \(E\). One may take \(L=1/h\) and \(\gamma=a_*^2(2\kappa c_*)/(1+2H\kappa c_*)\) by (4) and \(D_1\ge2\kappa c_* I\) on the chosen side.

Follow a radial lift with starting-position speed at most one, so \(|J_0|\le1\). As long as each cosine is at least half its center value and flights have length \(\ge h\), we have
\[
                       |J_i|\le 1/W_i,                               \tag{8}
\]
where all weights are at the center. The product follows from (7). For the linear bound start the backward propagation at \(i\) with \(D_i\ge\kappa c_i(\mathrm{center})I\). Ignoring later additions in the backward recursion gives a scalar lower bound on slope \(b/(1+tb)\) after distance \(t\), \(b=\kappa c_i(\mathrm{center})\), by order preservation of (4). The successive minimum position expansion factors telescope to at least \(1+b\sum_{l\le i}\tau_l\). This proves the other bound.

*Continuation.* Below, unmarked weights and cosines in estimates are center values. Since \(|V_{i-1}|\le |J_{i-1}|/h\) and the incoming transverse displacement at \(i\) has norm \(|J_i|\), (7) gives
\[
 |\dot a_i|\le 2/(c_i W_{i-1}),\qquad
 2\widehat c_i|\dot{\widehat c}_i|\le C/W_{i-1},                       \tag{9}
\]
where \(\widehat c_i\) is the moving cosine. Indeed \(|J_i|\le|J_{i-1}|\) directly from (7), even if the weights decrease. Thus \(\widehat c_i|\dot a_i|\le|J_{i-1}|\) and \(|\dot{\widehat c}_i|\le\kappa'|\dot a_i|+|V_{i-1}|\). By (5)–(6), \(r/W_{i-1}< C c_i^2/A\), so integrating the second estimate and taking \(A\) large gives a strict improvement on the half-cosine condition. Each actual contact displacement is at most \(2r/(c_i W_{i-1})\le C\sqrt{r/W_{i-1}}\). Both endpoints therefore move by less than \(h/4\) for small \(r\), and the length changes by less than \(h/2\).

The **line** of flight \(i\) moves by only \(C r/W_{i-1}\) in direction and transverse offset on bounded segments. To see the offset estimate, intersect with the fixed plane through the center start of that flight perpendicular to the center velocity. Its crossing lies a bounded signed time \(s\) from the moving start by the preceding bounds. Its derivative is the oblique projection along the moving velocity of \(J_{i-1}+sV_{i-1}\), with bounded projection norm. This proves the estimate without a factor \(1/c_{i-1}\).

If the first obstruction is an extra contact before an intended hit, it must be a tangency by continuity. It is at least \(g\) from a preceding collision, or at least \(20h\) from a section start. Its corresponding time along the center line is in \([6h,\tau_i+h]\) by the endpoint bounds and direction estimate, reducing \(r\) if needed. Hence \(b_i\le C r/W_{i-1}\), excluded by large \(A\). The intended hits cannot be lost by (9). More formally, at the supremum of a lift interval the velocities and positions have limits by (8)–(9) for fixed \(N\); the limiting transverse hits extend smoothly unless such an extra contact intervenes. The section stays in \(U'\) by the slope bound. The local inverse theorem and uniqueness for the lifted word glue the radial lifts to a smooth graph (near any lifted radius the compact radial path persists for nearby radii and directions by local inversion). This proves the lemma.

**Slope approximation.** On any regular prefix of length \(m\), changing the terminal condition \(B_m=0\) to any nonnegative slope changes \(B_0\) by a positive semidefinite matrix of norm at most \(1/\sum_{i\le m}\tau_i\). Indeed \(L_t\) is order preserving by (4), and
\[
       0\le L_t(C+bI)-L_t(C)\le \frac b{1+tb}I\quad(C\ge0)
\]
by diagonalization. Iterate from \(b=\infty\) using (7). In particular at any point regular forever on one side, the section slopes on that side converge. Given any tolerance, all sufficiently long finite graph slopes on that side at nearby regular points are within the tolerance of the limit at the point. First fix a long prefix, then use its smoothness. This conclusion holds even when the other time direction is singular.


## 5. Measuring the exceptional sets

We prove (1) for each orientation with \(\phi\in C_c(U)\), \(\phi\ge0\). We will obtain \(\nu^+\) carried by rays with one future tangency and otherwise regular past and future, and \(\nu^-\) with the sides exchanged.

For the event at \(i\) in (6), (2) and (5) give a line with
\[
  |w|\le D r/W_{i-1},\qquad
  a+w n(a)=a_{i-1}+s v_{i-1},\qquad 5h\le s\le\tau_i+2h              \tag{10}
\]
for a uniform \(D\) (in appropriate lifts). Mark the point \(b=a+w n(a)-3h u\) on this oriented line. It lies **inside** the current flight, at least \(2h\) after its start and at least \(h\) before its end. In particular the marked ray is reached by regular transport through \(i-1\) hits. The marked point stays in free space even at \(w=0\) by separation and strict convexity. For small \(|w|\) this holds uniformly by compactness.

Given \((\zeta,w)\), trace backwards from \(b\), starting with velocity \(-u\). Number the free intervals encountered \(i=1,2,\ldots\), so interval 1 runs from the mark to the first hit backwards. Let \(\mathcal X_i(\zeta,w)\) consist of crossings \(x\in\overline U\) on interval \(i\), read in the orientation **toward** the mark, and requiring at least \(2h\) before \(b\) on interval 1. For the negative estimate this means recording the negative of the velocity toward the mark as the original section velocity. Use only transverse intervening hits. We may stop at a singularity. Each interval has at most \(M\) crossings. Only the \(i-1\) regular hits from that crossing to the mark are used to compute \(W_{i-1}(x)\).

Change variables on each event to (2), with the mark just specified. By the flux formula, enlarging to all candidates and summing gives
\[
 \frac1r\int_{E^\pm(r)}\phi\,dx
 \le C\int_Z\int_{-D}^D
   \sum_{i\ge1}\ \sum_{x\in\mathcal X_i(\zeta,rt)}
       \phi(x)\,{\bf1}\{|t| W_{i-1}(x)\le D\}\,dt\,d\sigma(\zeta).       \tag{11}
\]
Here and below \(\phi\) extends by zero. For details, on fixed regular itineraries local line transport, followed by the inverse of (2) near a chosen stationary point, is a local diffeomorphism. In any such chart, writing \(X\) for the map back to the section, one has
\[
             X^*(dx)=\rho(\zeta,w)\,d\sigma\,dw,\qquad 0<\rho\le C
\]
as positive densities. Indeed the mark in (2) has \(t=-3h\), and adding a small time increment there gives the volume coordinates of §2. The same volume computed at the source is \(dx\) times the time increment. A change of the time origin depending on the ray has determinant one, and each intervening reflection preserves flux. Thus \(C\) comes entirely from (2), independently of the itinerary.

One can cover the corresponding pairs of source and marked coordinates by countably many inverse charts and disjointify in the space of pairs. Every event center has at least one such pair. At fixed marked data an inverse is specified by its crossing on the reconstructed flight. The choice of \(s\) in (10) is fixed by tracing from the crossing to the mark and then \(3h\) further. Chart overlaps can also be handled by a fixed finite factor on \(Z\). This gives (11) with no multiplicity from a decomposition into connected components. The crossing sums are measurable by these same charts. The substitution is \(w=rt\).

Two estimates justify passing to zero in this bound.

1. Order just the intervals having a candidate by increasing \(i\). For the \(k\)-th such interval,
   \[
                     W_{i-1}\ge (1+\alpha c_*)^{k-1}.                 \tag{12}
   \]
   Indeed list those \(k\) visited intervals from the source towards the mark. If the certified transverse side of the box is forward in this orientation, count the exit hits from the first \(k-1\) intervals. If it is backward, count the entry hits to the last \(k-1\). These are distinct intervening hits. Thus for \(0<|t|\le D\) the integrand sum is bounded by
   \[
     M\|\phi\|_\infty\left(1+\frac{\log(D/|t|)}{\log(1+\alpha c_*)}\right),
   \]
   integrable independently of \(r\). This counts returns to the box, irrespective of the number of collisions between them.

2. For \(\sigma\)-a.e. \(\zeta\) the entire past from the mark at \(w=0\) is regular by §3. In particular the first hit backwards has cosine \(c_{\rm prev}>0\), varying continuously for small \(w\). For \(i\ge2\) this is the hit indexed \(i-1\) in forward order. Hence at each such \(\zeta\) and \(t\ne0\), the term \(1+\alpha(i-1)c_{\rm prev}(w)\) in \(W_{i-1}\) bounds the contributing indices by a finite number independent of sufficiently small \(r\). This prevents mass from escaping to infinite index even when a fixed rank occurs arbitrarily far in the past.

For these fixed data all needed finite backward flights converge smoothly. Crossings carrying nonvanishing \(\phi\) limit to the specified crossings at \(w=0\), since the section angle is bounded below and we included its closure and the closed mark cutoff. For each finite flight there are only finitely many possible plane translates, each with at most one crossing. The weight inequalities are closed. Thus the pointwise limsup of the sum is bounded by the same sum at \(w=0\). Apply the integrable bound (12) and integrate \(t\). We can take
\[
 \nu^\pm =2CD\int_Z\sum_{i\ge1}\sum_{x\in\mathcal X_i(\zeta,0)\cap U}
                         \frac{\delta_x}{W_{i-1}(x)}\,d\sigma(\zeta),   \tag{13}
\]
omitting the null exceptional \(\zeta\)'s. Here \(\delta_x\) denotes unit point mass. By (12) the mass is at most \(2CD M\sigma(Z)(1+\alpha c_*)/(\alpha c_*)\). From the mark to \(a\) at \(w=0\) there is no intervening contact. Thus (13) has exactly the claimed concentration on simple tangencies, by §3. In particular the two measures are mutually singular. The word “carried” is measure theoretic throughout. The closures of the two sets may overlap.

## 6. A comparison of invariant labels on pairs

Write \(G_N^-(x)\) for the graph from the negative orientation at \(x\), and \(G_N^+(y)\) from the positive orientation at \(y\), on disks allowed by §4. We need the following precise assertion.

**Pair lemma.** Fix two sufficiently small positive radii \(r_-,r_+\). For almost every pair \(x\notin E^-(r_-)\), \(y\notin E^+(r_+)\) in \(U\) whose two graphs intersect in the open disks for every sufficiently large \(N\), we have \(f(x)=f(y)\).

The central issue is that the intersection depends on \(N\). The proof controls its distribution. We give details to avoid assuming that a null exceptional set misses a chosen intersection.

### 6.1. Typical centers and a determinant estimate

In the chosen orientation, almost all centers belong to a countable union of sets on each of which there are constants \(K_0\ge1,\lambda>0,\epsilon>0\), \(10\epsilon<\lambda\), such that
\[
   \prod_{j\le i}(1+\alpha c_j)\ge K_0^{-1}e^{\lambda i},
   \qquad c_i\ge K_0^{-1}e^{-\epsilon i}\qquad(i\ge1).                 \tag{14}
\]
For the first use the pointwise ergodic theorem on collision measure for the bounded function \(\log(1+\alpha c)>0\) a.e. Its conditional mean is positive a.e., since its integral on any positive-measure invariant set is positive. For the second, the measure of \(c<s\) is \(O(s^2)\) by angular integration. Use summability for each positive rational \(\epsilon\), then the bounded multiplicity of the section map in §2. Take rational rates and enlarge \(K_0\) for initial times. No ergodicity has been used.

Set \(J_N^{\rm ang}(x)=|\det D_p v_N(x)|\) at fixed \(q\), using angular volume at the target. For a center in a fixed set (14) and any point \(z\) on its graph in §4, uniformly in \(N\),
\[
 \left|\log\frac{J_N^{\rm ang}(z)}{J_N^{\rm ang}(x)}\right|\le C_0,
 \qquad |a_N(z)-a_N(x)|\le C_0 e^{-(\lambda-\epsilon)N}.              \tag{15}
\]
Constants here can depend on the set (14) and the box. The last inequality is (9) integrated along the radial path.

To prove the first inequality take the pencil starting with position fixed and arbitrary velocity variation. Let \(C_i\) be its incoming slope at \(i\). The position and velocity maps along it are invertible there. By (3)–(4)
\[
 C_1=I/\tau_1,\qquad
 C_{i+1}=R_i L_{\tau_{i+1}}(C_i+S_i)R_i^t,\qquad
 (iH)^{-1}I\le C_i\le h^{-1}I.
\]
The lower bound follows by dropping positive additions. The velocity variation at reflection is multiplied by \(R_i(I+S_i C_i^{-1})\). Consequently
\[
 \log J_N^{\rm ang}=-\log|v_0\cdot e|
       +\sum_{i=1}^N [\log\det(C_i+S_i)-\log\det C_i].                \tag{16}
\]
All matrices on perpendicular spaces use orthonormal frames.

Differentiate on the radial path parameterized as in (8). For each velocity along the path take a moving orthonormal perpendicular frame with derivative norm bounded by a dimensional constant times the velocity derivative, by parallel transport on the sphere along this path. All bounds below hold uniformly along the path. Equations (8)–(9), (14), and the half-cosine property give
\[
 |\dot v_{i-1}|+|\dot v_i|+|\dot a_i|+|\dot\tau_i|
       +\|\dot R_i\|+\|\dot S_i\|\le C_1' e^{-\beta i},
       \qquad \beta=\lambda-5\epsilon>0.                              \tag{17}
\]
Indeed \(|\dot v_j|\le |J_j|/h\) for \(j<N\) and \(\dot v_N=0\). Contact derivatives cost at most \(C e^{-(\lambda-\epsilon)i}\), and length derivatives use the two endpoints. The normal and shape operator have bounded first derivatives in local frames by \(C^3\) regularity (extend \(K\) by zero on the normal). Differentiating \(P\) costs at most \(C c_i(\mathrm{moving})^{-2}(|\dot a_i|+|\dot v_{i-1}|)\). In \(S_i\) even a bound with the third inverse power suffices. This proves (17), including frame changes.

For \(B\ge0\),
\[
 D L_t(B)[D]=(I+tB)^{-1}D(I+tB)^{-1},\qquad
 \partial_t L_t(B)=-L_t(B)^2.
\]
Thus with \(d_i=\|\dot C_i\|\) the recursion gives
\[
        d_{i+1}\le (1+\alpha c_i(\mathrm{center}))^{-2} d_i
                        + C_2' e^{-\beta i}.                          \tag{18}
\]
Here \(d_1\) is bounded, and the conjugation terms are bounded using \(\|L_t\|\le1/h\). In iterating (18), the product from \(j+1\) to \(i-1\) of the multipliers is at most
\[
 \min\{1,K_0^2 e^{-2\lambda(i-1)}(1+\alpha)^{2j}\}.
\]
Split at \(j=\theta(i-1)\) with \(0<\theta<1\) and \(\theta\log(1+\alpha)<\lambda/2\). Earlier terms have exponentially small multipliers and later terms exponentially small forcing. Hence \(d_i\le C_3' e^{-\beta' i}\) for some \(\beta'>0\). The derivative of each bracket in (16) is bounded by \((d-1)iH(2d_i+\|\dot S_i\|)\), summable uniformly. Integration proves (15).


### 6.2. The intersection distribution

Restrict each center to a set (14) for its own orientation. The two graphs, when they intersect, do so uniquely and transversely. On the intersection of their position disks, the derivative of the difference of the minus and plus graphs is symmetric and between \(\gamma I\) and \(2L I\) by §4. Write \(z=z_N(x,y)\) for their intersection. The map
\[
                 (x,y)\longmapsto(q_x,q_y,z)
\]
is locally smooth on the regular branches with interior intersection. The graphs on the relevant radial paths persist locally by the inverse theorem. One can therefore restrict ordinary local changes of variables to the measurable center sets. Equivalently, regular words and the inverse charts give countable Borel charts for the intersection condition.

It is injective on the pairs in question. The ordered lifted bodies from \(x\) in the past and from \(y\) in the future are determined by \(z\), since both graphs keep their words in common lifts from the box. The starting positions and terminal directions are now known, and §4 gives uniqueness. Denote by \(U_N(z),T_N(z)\) the section slopes of the negative and positive graphs at \(z\), respectively. The absolute inverse Jacobian is
\[
 \left|\det\frac{\partial(x,y)}{\partial(q_x,q_y,z)}\right|
 =
 \frac{J_{N,-}^{\rm ang}(z)J_{N,+}^{\rm ang}(z)}
      {J_{N,-}^{\rm ang}(x)J_{N,+}^{\rm ang}(y)}
       |\det(U_N(z)-T_N(z))|.                                        \tag{19}
\]
Indeed at fixed \(q_x,q_y\) the two terminal directions are \(v_{N,-}(z),v_{N,+}(z)\). Factoring their \(p\)-derivatives out of the stacked differential in \(z\) leaves block rows \((-U_N,I)\) and \((-T_N,I)\). On the center side the corresponding derivatives in \(p_x,p_y\) are block diagonal. This gives (19). The ratio is bounded by (15), and the determinant by \((2L)^{d-1}\). Integrating over the bounded \(q_x,q_y\) domains, the intersection distribution has density bounded independently of \(N\) with respect to \(dx\) in \(U'\).

### 6.3. Passing labels to the limit

Let \(P_N\) be the restricted pairs with an intersection at \(N\). The pushforwards of pair volume on \(P_N\) by each center and by \(z\) have bounded densities uniformly in \(N\). The same holds relative to collision measure after taking their \(N\)-th collision in the relevant orientation, by §2. In particular all a.e. label identities hold for a.e. such pair for each \(N\).

Approximate \(F_-\) in \(L^1\) of collision measure by a continuous function \(g\) on the compact closed collision section. Writing \(\omega_g\) for its modulus of continuity, we get
\[
 \int_{P_N}|f(x)-f(z_N)|\,dx\,dy
 \le C\|F_--g\|_1 + |U|^2\omega_g\big(C_0 e^{-(\lambda-\epsilon)N}\big).
\]
Indeed both labels can be evaluated at their \(N\)-th reversed collisions, where the densities just bounded control the two replacement errors. The two collision states have identical velocities and positions as close as in (15). The constants here can depend on both choices of (14), independently of \(g,N\). First send \(N\) to infinity for fixed \(g\), then the approximation error to zero. The positive orientation gives the same conclusion for \(|f(y)-f(z)|\). Consequently
\[
                   \int_{P_N}|f(x)-f(y)|\,dx\,dy\longrightarrow0.
\]
Fatou's lemma on the eventual-intersection set and a countable exhaustion by (14) prove the pair lemma. In particular no uniform distortion constant over **all** centers is required.

## 7. Directional derivatives of the invariant label

We spell out how to use the pair lemma without restricting its null set to a prescribed graph of pairs. All vector lengths below are Euclidean in the section coordinates. Fix \(K_1>4+4(1+L)/\gamma\).

**An intersection test.** Suppose the disks of the two graphs contain the closed ball of radius \(s\) around \(q_y\). If the minus graph at \(q_y\) differs from \(p_y\) by less than \(\gamma s\), there is an interior intersection. The difference field has derivative at least \(\gamma I\) and is a gradient on the ball by symmetry. Its potential attains a minimum in the interior, since the field has strictly outward radial component on the boundary. This proves the test.

For \(|y-x|\le t\), take both radii \(K_1t\) and \(s=K_1t/2\). The mismatch is at most \((1+L)t\). For small \(t>0\) the test and pair lemma give, for a.e. pair in this range,
\[
           |f(y)-f(x)|\le {\bf1}_{E^-(K_1t)}(x)+{\bf1}_{E^+(K_1t)}(y). \tag{20}
\]
In general, if this inequality holds with radii \(a t,b t\) for a.e. pair \(y=x+tw\), \(w\) in an open ball of directions and \(x\) locally in an open patch, then
\[
                |\partial_w f|\ \le\ a\nu^-+ b\nu^+                  \tag{21}
\]
on that patch for every such \(w\). To verify this, take a smooth compactly supported test \(\psi(x)\) and a ball \(B\) centered at \(w\) within the permitted directions. For each \(t>0\) the variables \((x,w')\mapsto(x,x+tw')\) preserve null sets in both directions. With normalized volume \(d\pi_B\) on the ball,
\[
 \int_B\!\int \psi(x)\frac{f(x+tw')-f(x)}{t}\,dx\,d\pi_B(w')
 =\int f(y)\int_B\frac{\psi(y-tw')-\psi(y)}t\,d\pi_B(w')\,dy
 \longrightarrow -\int f\,w\cdot\nabla\psi.
\]
Bound the absolute value on the left by (20) with the indicated radii. Apply (1) to \(|\psi|\) at scales \(at,bt\). In the translated term \(|\psi(y-tw')|\) can be replaced by \(|\psi(y)|\) with error tending to zero after division by \(t\), since the change is \(O(t)\) on a common compact set where \(E^+(bt)\) has volume \(O(t)\) by (1). This gives (21) by the measure representation of a functional bounded by \(\int|\psi|\,d(a\nu^-+b\nu^+)\). The same statement holds with the orientations exchanged and their respective costs exchanged.

Apply this to (20) with directions of length less than 1. Thus the distributional gradient \(Df\) is a finite vector measure locally with
\[
                       |Df|\le C(\nu^-+\nu^+).                        \tag{22}
\]
In particular it is carried by the two disjoint sets of simple tangencies. Each is contained in countably many smooth hypersurface patches as in §2, and the simple sets are Borel by finite regular branch conditions and countable intersections.

**A sharper estimate on a future sheet.** Let \(x_0\) have a single future tangency and regular past. Let \(U_\infty(x_0)\) be the limiting past slope from §4, and for a unit vector \(\xi\in E\) set
\[
                    w_0=(\xi,U_\infty(x_0)\xi).
\]
For each \(0<\eta<1\) there is a neighborhood \(V\) of \(x_0\) on which
\[
             |\partial_{w_0} f|\le K_1\nu^-+\eta\nu^+.                \tag{23}
\]
Here \(w_0\) is a **constant** vector. By slope approximation, shrink the neighborhood so that for all sufficiently large \(N\) the past slopes wherever defined are within \(\gamma\eta/16\) of \(U_\infty(x_0)\). Use an inner neighborhood for the centers, so short graph segments remain in the larger neighborhood by the slope bound. For \(y=x+tw'\), take \(w'=(\xi',p')\) close enough to \(w_0\) that \(|\xi'|<2\) and \(|p'-U_\infty(x_0)\xi'|<\gamma\eta/8\). Take radii \(K_1t,\eta t\), respectively. At good centers the past graph at \(q_y\) differs from \(p_y\) by at most \(\gamma\eta t/4\), by integrating its slope from \(q_x\). The ball with \(s=\eta t/2\) fits inside both disks. The intersection test therefore works for all sufficiently large \(N\). The pair lemma and (21) give (23).

At least one such \(w_0\) is transverse to the local future singularity sheet through \(x_0\). Indeed its whole graph space corresponds in transverse coordinates to \(V=BJ\) with \(B\ge0\) by (7) in reverse time and the invertibility of \(P_0\). The transverse positions at the future tangency span the entire perpendicular by (3)–(4), so the normal component there cannot vanish on this space. This is exactly the differential of the grazing coordinate. No angle bound uniform across all sheets is needed.

**Elimination of the derivative.** For any smooth hypersurface patch \(\Sigma\), the restriction \(Df|_\Sigma\) is normal to it. To see this take a smooth local defining function \(l\) and a \(C^1\) compactly supported vector field \(X\) tangent to its levels (the patches here are at least \(C^2\)). Test with \(X\chi(l/\delta)\), \(\chi\) smooth, compactly supported and \(\chi(0)=1\). The cutoff derivative drops out since \(X\cdot\nabla l=0\). The integral against \(f\,\operatorname{div}X\) with cutoff tends to zero by volume nullity of the sheet. On the measure side dominated convergence gives \(\int_\Sigma X\cdot dDf=0\). Local tangential frames multiplied by tests give the assertion.

Fix a future sheet patch with continuous unit normal \(n_\Sigma\). Retain the Borel subset of simple future points whose actual tangency is the one defining this patch, with the specified regular prefix. These subsets cover all simple future points, and \(\nu^-\) vanishes on them. At each such point choose a transverse \(w_0\) as above. Group the points according to a positive integer \(m\) for which some such direction satisfies \(|n_\Sigma(x_0)\cdot w_0|>2/m\). These sets are measurable using a countable dense set of \(\xi\)'s and the limiting slopes. For fixed \(m,\eta\), use (23) and shrink each neighborhood so the chosen constant direction has normal component of magnitude \(>1/m\) on the patch there. By normality,
\[
          |Df|\ \le\ m\eta\,\nu^+
\]
on the simple future subset in that neighborhood. A countable subcover and disjointification give this bound on the entire group for the same \(m,\eta\). Send \(\eta\) to zero and take the countable unions. Thus \(Df\) vanishes on the simple future set. Time reversal gives the same result on the simple past set. By (22), \(Df=0\) in the box. Hence \(f\) is constant a.e. there, as follows for instance by convolution on smaller balls and overlap.

## 8. From sections to the flow

In the interior phase space \(Q^\circ\times S^{d-1}\), take the open set of points having at least one transverse adjacent contact, with no earlier contact in that direction. Every point of this set has a local flow box of the kind used above, taking the plane normal along its velocity and shrinking. The label is constant a.e. on each such box by §7 and translation along flights.

The omitted set has both adjacent contacts tangent. In local interior line coordinates it is contained in a countable union of codimension-two smooth patches. Indeed for the two distinct signed times \(t_-<0<t_+\) the differentials of the respective grazing functions on free variations are
\[
              n_-\cdot(J+t_- V),\qquad n_+\cdot(J+t_+ V).
\]
These are independent because the map to the two transverse positions is invertible. The time coordinate of the flow box adds a free variable. Discrete lifts and local charts suffice even in the presence of further tangencies.

The interior phase space is connected. In the lift one may detour around each obstacle met by a compact path on a small exterior parallel surface, using the positive separation and connectedness of the surfaces. The velocity sphere is connected as well. Removing the above exceptional set leaves a connected full-volume open set. For detail, in a convex coordinate ball two points off the countable covering patches can be joined by two segments avoiding them. For either endpoint the forbidden intermediate points lie in a countable union of images of the patches times a scalar ray parameter, of dimension at most ambient dimension minus one, hence null by local Lipschitz parametrization. Chain overlapping balls and choose junction points off all patches. This gives a dense connected subset of the indicated open set, sufficient for connectedness.

Overlapping open flow boxes have positive-volume intersection, so their constants agree throughout this open set. Use a countable subcover. The remaining interior points and the collision boundary have Liouville measure zero. Every invariant set therefore has zero or full measure. \(\square\)

## Scope and reproducibility

This is a proposed proof of the unrestricted bounded-free-path assertion on the card. It proves no bound on the number of singularity components and makes no rate-of-mixing claim. The nonuniform rates in (14) enter only after fixing the two graph radii in the pair lemma. Applying such rates directly to the surface measure of a grazing set would require a different argument.

The accompanying exact computations test the reflection and transport formulas, slope comparisons, determinant change of variables and the summation mechanisms on finite data. These checks do not establish the measure limits, graph continuation or the universal theorem by computation. Those arguments are analytic and are presented for independent review above.

