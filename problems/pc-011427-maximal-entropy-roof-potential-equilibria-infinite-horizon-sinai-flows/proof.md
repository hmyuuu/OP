# Weighted flight words for planar periodic dispersing billiards

**Proposed Full Solution under a geometric entropy condition.** This is a research proof for expert review. Logarithms are natural. The verification program checks selected finite calculations, not the theorem.

## 1. Statement

Use the standard planar Sinai table in the question. In the cover there are finitely many translation classes of compact strictly convex bodies, with disjoint lifts, \(C^3\) boundaries and curvature in \([a,A]\), \(a>0\). There is at least one body. Write \(d\) for the minimum distance between distinct lifts. It is attained and is the minimum flight time, by the normal bouncing orbit of a closest pair. Count a tangency as a collision with unchanged velocity. Use the compact continuous flow with the reflection identification as in the question. No restriction on the number or multiplicity of corridors is needed.

Put \(H=h_{\rm top}(\Phi^1)\) and
\[
 P(t)=\sup_\mu (h_\mu(T)-t\mu(\tau)),\qquad g(t)=P(t)+td ,
\]
over invariant probabilities of finite mean flight. The following are sufficient ranges.

1. For every \(t>0\) the supremum is finite and attained. \(P\) is continuous and strictly decreasing, with its unique zero at \(H>0\).
2. On \(g(t)>0\) the equilibrium is unique, fully supported and Bernoulli. It has an exponential flight tail. Its suspension is Bernoulli. In particular the flow has a unique MME, Bernoulli, without a sparsity hypothesis.
3. On \(g(t)>\log 2\) the equilibrium is also adapted in the sense of the question. Thus **under \(Hd>\log 2\)** all requested properties hold on an open interval containing \(H\). This uses the worst possible grazing fraction one. Section 11 verifies a nonempty class, including the one-disk square lattice with radius \(1/10\). There is no claim of necessity, nor of adaptation in the remaining range.

### Inputs and relation to the literature

We use the following external results in their usual probability-space versions.

* For these tables the collision probability \(m=c\cos\varphi\,dr\,d\varphi\) is invariant and mixing, including with unbounded free paths. Only qualitative mixing is used. See N. Chernov, [*Decay of correlations and dispersing billiards*](https://doi.org/10.1023/A:1004581304939), J. Stat. Phys. 94 (1999), 513–556, in particular the infinite-horizon case. The flux formula for the mean also follows by integrating the unit-speed straight-flight coordinates, with Jacobian \(\cos\varphi\).
* We use the metric variational principle for continuous maps of compact metric spaces, entropy affinity and ergodic decomposition, the generating partition theorem for a finite-Shannon-entropy generator, the entropy addition formula over a factor, and Abramov's entropy formula for a measurable suspension with positive integrable roof. We also use Green's formula on piecewise Lipschitz graph domains, standard disintegration, martingale convergence, weak compactness for tight laws on Polish spaces, Birkhoff's theorem, and the chain rule and data processing for relative entropy. We give the tail and coupling arguments below.
* We use Ornstein's very weak Bernoulli criterion and increasing-factor theorem. A finite partition whose distant past conditions the future block laws to within arbitrarily small normalized Hamming coupling error on all but arbitrarily small mass, uniformly in block length, generates a Bernoulli factor. An increasing sequence of such factors generating the system gives Bernoullicity. We also use Ornstein's Bernoulli flow theorem (a Bernoulli nonzero time map suffices). For the flow formulation see Theorem 5.3 of [Ledrappier–Lima–Sarig](https://arxiv.org/abs/1504.00048) and the references there.

The starting problem is [Demers–Liverani, Problem 8.5](https://arxiv.org/abs/2606.10155). Relevant finite-horizon work includes [Baladi–Carrand–Demers](https://arxiv.org/abs/2209.00982), [Carrand](https://arxiv.org/abs/2208.14444), [Carrand on existence](https://arxiv.org/abs/2403.13626), and especially [Climenhaga–Day](https://arxiv.org/abs/2604.25881) on coding and counting. We do not invoke their finite-horizon conclusions for this table. The issues here include infinite local one-step complexity, loss of collisions under limits, and comparison of **weighted** sums. We use a length cutoff for local multiplicity, a two-end continuation argument for connecting curves, and an exponentially damped maximum bound that needs only one connection at a time.

## 2. Flight partitions and their geometry

Use counterclockwise arclength \(r\), the normal pointing out of the obstacle, and signed angle \(\varphi\) from that normal toward the positive tangent. All finite words below consist of **edges**, with the two endpoint collision charts included. Let \(\Lambda=1+2ad\). Constants in bounds may depend on the table and, in weighted estimates, on \(t\).

A boundary ray always meets a body again in finite positive time. An irrational direction is dense, and a rational direction returns to the starting point, possibly having met something sooner. This also holds in reverse. First contact with the closed obstacles is Borel, for example by testing compact time intervals away from zero. Reflection and reversal give a Borel invertible collision map.

### One step

Start on a fixed lift and specify the target lift. Split into connected open branches where both endpoints are transverse and the intervening segment is clear of all other closed obstacles. Further mark the open bins of a finite fine arclength grid at both ends. The resulting edge labels form a countable alphabet. Endpoints of bins and singular rays are temporarily omitted. Call the bi-infinite orbits avoiding all omissions ordinary. They have full \(m\)-measure, since one-step tangencies form countably many smooth arcs and \(m\) is invariant.

Here and below a decreasing band is an open strip over an interval of \(r\), between two continuous nonincreasing graphs, strictly separated on the interval. The boundaries may include the horizontal grazing edges. Except on these edges the graph slopes lie between \(-b\) and \(-a\), \(b=A+1/d\), in the almost-everywhere Lipschitz sense. The two graphs meet at an endpoint unless truncated by an arclength cut. Increasing bands use the opposite signs.

We detail the branch facts used in the proof.

* Before grid cuts, a one-step branch is a decreasing band and its image an increasing band. For a pair of bodies one can unwrap the arclength on either body in a common chart for the pair. Indeed at the back supporting point opposite a separating direction no outgoing ray to the other body is possible. A whole excluded arc can be taken of uniformly positive length. Use a closest-pair direction, with separating gap at least \(d\), and note that the ratio of the gap to the maximal distance between the bodies is bounded below by \(d/(d+2D)\), where \(D\) bounds body diameters. Continuity of normals with curvature at most \(A\) gives the arc. Choose all bins shorter than this excluded length. Each bin meets the usable chart in at most one interval.
* To see the band assertion, at a fixed launch point use the angular interval subtended by the target, clipped to outgoing directions. Remove the closed shadows of nearer obstacles on their overlaps with that interval. Only bodies within the maximal distance to the target matter. On an overlap the order of intersection cannot change because the bodies are disjoint. The endpoints of an unclipped shadow are the two tangent rays, varying smoothly. In outgoing coordinates their slopes are \(-\kappa-\cos\varphi/L\) for tangent distance \(L\), by differentiating the line at its contact normal. Thus the surviving open intervals have decreasing boundary graphs, with possible horizontal clipping.

  For clarity about connectivity, subdivide the launch chart at endpoint coincidences and clipping events. A coincidence comes from a common tangent of two bodies, or a tangent at the source itself. Two separated strictly convex bodies have at most four common supporting lines (the two outer and two inner tangents), and a line cuts the source boundary in at most two points. Thus the subdivision is finite, polynomial in the number of bodies considered. Across a subdivision point an interval of positive width persists locally at each of its interior rays. It cannot split or merge at an interior ray by the appearance or disappearance of a blocked interval of zero width. Indeed a nearer body's shadow has positive angular width and at a contact interior to the target cone its blocked side persists on that side by strict separation. Appearance at a clipping edge can only trim an end or create a new interval of initially zero width. Equivalently, at a common endpoint of blocked intervals a channel between them has width zero and is absent on that vertical line. This gives interval bands continued until pinching or clipping. Reversal proves the image statement. This argument also gives a polynomial upper bound in \(R+1\) on the total number of branches of minimum length at most \(R\), since the target and relevant bodies lie in a disk of radius \(R+O(1)\).
* On a branch the derivative, with \(c_i=\cos\varphi_i\), is
\[
 DT=-\frac1{c_1}
 \begin{pmatrix}
 \tau\kappa_0+c_0 & \tau\\
 \tau\kappa_0\kappa_1+\kappa_1 c_0+\kappa_0 c_1 & \tau\kappa_1+c_1
 \end{pmatrix}.                                                    \tag{1}
\]
Indeed the outgoing angle changes by \(d\varphi_0+\kappa_0 dr_0\). Projection transverse to the flight gives \(-c_1dr_1=c_0dr_0+\tau(d\varphi_0+\kappa_0dr_0)\), and reflection gives \(d\varphi_1=\kappa_1dr_1-(d\varphi_0+\kappa_0dr_0)\). In particular vectors with like coordinate signs (including axes) go to slopes in \([a,b]\). Their norm \(|d\varphi|+\kappa|dr|\) grows by at least \(1+2a\tau\). Reversal \((r,\varphi)\mapsto(r,-\varphi)\) gives the opposite assertion for inverse images of negative slopes.
* Restricting the initial band to a bin leaves a band. Its image is clipped by the images of vertical lines, increasing graphs by (1). For each final vertical fibre the preimage is a decreasing curve with strictly monotone initial arclength, so the clipped fibre is an interval. The same argument reverses to impose the final bin. In particular a branch and two bin indices specify at most one edge.

### Iteration

For a nonempty word \(w\) of \(n\) edges let \(D_w\) be the open set following it and \(E_w=T^nD_w\). They are respectively decreasing and increasing bands. Here are details of the induction. In the shared bin the intersection of an increasing and a decreasing band is connected if nonempty. The overlap in \(r\) is an interval cut by two opposite monotone inequalities comparing the lower graph of each to the other upper graph. Vertical fibres are intervals. Pulling this intersection back through the first word keeps connectedness. Each initial vertical fibre maps to an increasing graph, hence intersects the added decreasing band in an interval. The new upper and lower boundaries inside the old domain are preimages of the added boundaries, including any vertical ends, so have the asserted slopes by (1). At a change to an old boundary the graphs join continuously. More explicitly, on the open projection interval every interior point of a surviving vertical interval persists nearby, and any interior point of the old fibre strictly above or below the surviving closure violates an added inequality strictly, by transverse monotonicity. This gives continuity. The clipped graphs inherit the Lipschitz bounds by following the old graphs and the open intervals on which they are replaced (summing the bounds across disjoint intervals). A positive-width vertical end inside an old fibre is impossible by the same transversality.

For additional detail, along a vertical fibre oriented so the forward image increases, the tests for lying above the added lower graph and to the right of its left end reduce on the image chart to lower cutoffs (the old band already enforces the physical angle range). The added upper graph and right end give upper cutoffs. Each equality pulled back inside the old domain is locally a decreasing graph by the inverse cone estimate, including the pullback of a vertical end. At a corner one uses a maximum or minimum of the adjacent cutoffs. Thus where a boundary is new it is locally Lipschitz with the asserted slope bounds. The old lower boundary can only be replaced from above and the old upper from below. Apply the reversed argument to the image. This proves the assertion including possible horizontal clipping at grazing. Every nonempty open word has ordinary realizations.

For use below, there are constants \(C<\infty,\ \theta=\Lambda^{-1}<1\) such that on an \(n\)-word
\[
 {\rm diam}(T^iD_w)\le C(\theta^i+\theta^{n-i}),\qquad
 {\rm osc}_{D_w} S_n\tau\le C .                                    \tag{2}
\]
Indeed \((r_0,r_n)\) are injective smooth coordinates by the vertical-fibre description and (1). The open connected image has interval sections on both axes by reversal. Two of its points can be joined by an axis-parallel polygonal path monotone in both coordinates. To see this, start with any finite rectilinear path. Two consecutive oppositely directed horizontal runs with a vertical run between can be shortened to their common vertical line nearest the inner turn at which one horizontal run disappears, using interval sections. Merge adjacent runs and repeat in either direction.

On a path leg with \(r_n\) fixed, every intermediate vector going backward from the vertical has negative slope bounded as above, and the change at step \(i\) is bounded in norm by \(C\theta^i |dr_0|\). On the other legs use \(C\theta^{n-i}|dr_n|\). This proves the diameter estimate, and the length of each flight changes by at most the sum of its two endpoint displacements on the fixed lifts. Summation proves (2).

Also every vertical fibre of \(D_w\) has length at most \(C\theta^n\), by forward expansion of a vertical interval and bounded length of its monotone image. The reverse holds for \(E_w\).

Let \(X\) be the closure of ordinary codes in the discrete-alphabet two-sided product, with shift \(\sigma\). By (2) each code determines continuous coordinates \(x_i\) by limits. Its lengths \(\ell_i=\ell\circ\sigma^i\) are distances between consecutive recorded endpoints on the specified lifts. They have exponentially small oscillation on centered words by (2), even though \(\ell\) is unbounded. The segments obey reflection and avoid all interiors. They trace the physical trajectory, possibly omitting intermediate tangencies. We must control this omission.

## 3. Two local estimates

### 3.1. How many limiting records can one ray have?

For fixed initial \(x\), the number of \(n\)-words with \(x\in\overline{D_w}\) and limiting time at most \(R\) is bounded by \(C(1+R)^2\), uniformly in \(n,x\). Here the time is along a limiting realization, and we count a word only once. The same statement holds at the final end.

Here is a proof using transverse sections. The physical path from \(x\) up to \(R\) has at most \(1+R/d\) subsequent contacts. Fix the last recorded contact among these. In each open intervening leg put a short perpendicular section at its midpoint, also just before the initial and just after the last contact using the continued orbit. Nearby ordinary realizations pass through these sections in order, with exactly one contact near each transverse bounce and either a miss or a single hit near each tangent. This follows from strict convexity, continuous flight away from contacts, and continuity through tangencies. It also follows by taking limits separately on the finitely many recorded segments. Perturb the approximants inside their open words so that transverse offsets and direction differences at the sections are nonzero, as are displacements from all the reference contact arclengths at hits. These exclusions have empty interior by smooth invertibility on a fixed finite regular path.

Use the left normal of the directed reference path for offsets and the counterclockwise sign for angle differences. Call equal signs divergent, and opposite signs convergent. Along a free segment a divergent pair stays divergent. Through a transverse bounce a divergent pair stays divergent, both signs reversing. Indeed at incidence the boundary displacement in positive arclength has sign opposite the incoming offset and magnitude comparable to the offset extrapolated to the contact plane, since the incident normal component is negative. Reflection changes the angle difference to twice the normal-angle displacement minus the incoming angle difference. The outgoing transverse displacement has the sign of the arclength displacement. These strict sign statements hold for all sufficiently close approximants, by the transverse projection onto the incoming and outgoing normals (the corresponding coefficients tend to \(-c\) and \(c\), \(c>0\)).

At a tangency take the reference line horizontal and the body below it. Divergence with positive offset misses, with negative offset hits on the left of the contact. In the latter case the incoming slope is negative and the contact abscissa is negative. Its absolute value is at least a constant times \(\sqrt{|h|+|p|}\), with \(h,p\) the preceding offset and slope, by the quadratic boundary graph and positive distance to the section. Thus the positive boundary slope dominates the incoming slope in absolute value. The reflected direction has positive slope comparable to that boundary slope and the height at the next fixed section is positive, since contact depth is quadratic. This again gives divergence, with a determined side of contact and determined outgoing signs. Reflection of the picture deals with a body above. In reverse time the roles of convergence and divergence interchange.

Consequently the section list consists of a convergent prefix and a divergent suffix. From the signs at the last convergent section one reconstructs all earlier hits, misses and arclength sides by going backwards. From the first divergent section one reconstructs all later ones forwards. At most one intermediate contact is undecided, with a bounded number of options. This gives \(O(1+R)\) lists for each choice of last contact. The specified sides also fix grid choices.

For a given limiting segment, recorded target and side of the launch arclength there is at most one local uncut branch approaching the segment. Indeed use the finite shadow subdivision of Section 2 on that side. Two different intervals approaching the same angle would require a separating blocked interval shrinking to zero inside the target cone. Such an interval contains an entire intervening shadow of a nearer body, of width bounded below for this fixed finite configuration. This proves the count. The argument only uses arbitrarily small neighborhoods for each fixed path. For example at a missed tangent the signs on the two sections are obtained by straight propagation. At an actual hit the sign of the abscissa displacement specifies the arclength side because the reference tangent is horizontal. These determinations do not require any uniform lower bound for the nonzero angles along different paths.

Write \(q(w)=\exp(-t\inf_{D_w}S_n\tau)\), and use the same weight at the other end. It is submultiplicative, \(Z_n=\sum_{|w|=n}q(w)\le Z_1^n<\infty\) by the polynomial bound. By (2), grouping limiting times in intervals \([nd+j,nd+j+1)\) gives
\[
 \sup_x\sum_{x\in\overline{D_w},\,|w|=n}q(w)
 \le C_t(1+n)^2 e^{-tnd}.                                         \tag{3}
\]
For each fixed \(n\) we may replace point incidence by intersection with a ball of sufficiently small uniform radius \(\rho_n>0\), doubling the bound, also for \(E_w\). Indeed pass to a converging sequence of centers and use summability to discard all but finitely many words. We use no uniform lower bound on \(\rho_n\).

### 3.2. Long flights and the size of the one-step cuts

For large integer \(j\) there are \(O(1)\) uncut branches with lengths meeting \([j,j+1]\), and at both ends \(c_i\le C j^{-1/2}\). We give the geometric details so that the local growth argument below applies also to multiple tangencies.

By compactness any sequence of lengths tending to infinity has a subsequence whose initial ray limits on a line avoiding interiors forever. Its direction is rational. If the primitive period is \(p\), a fixed inscribed disk of radius \(r_*>0\) requires \(1/p\ge 2r_*\) by projection of the lattice, leaving finitely many directions. The initial body must be tangent by periodicity. In such coordinates write the limiting line as \(y=0\) with the source below, the flight moving right. For fixed direction the transverse projections of the bodies are a locally finite periodic collection of closed intervals. There must be an open gap immediately above zero. Indeed the nearby flight line has equation \(y=z+mx\) with \(m,z\to0\) and origin at the limiting tangency. To intersect the source it must satisfy \(z\le f(m)=\max_B(y-mx)\). To clear its next translate it needs \(z>f(m)-mp\), so \(m>0\). Here \(f(m)=O(m^2)\) and \(f(m)\ge0\). If an upper body starts at zero, a fixed forward translate beyond \(2p\) forces the line below its bottom support there, impossible for small positive \(m\). Thus a gap \((0,w)\) exists. This argument includes zero-width candidates.

Once beyond the first periods the line is inside the gap. It cannot proceed more than a bounded longitudinal distance beyond height \(w\), since a full repeat of a body with bottom at \(w\) then intersects it (use the bottom abscissa and a fixed short vertical interval inside the body there). Thus \(m\asymp 1/j\), and the target is an upper touching body with longitudinal coordinate \(j+O(1)\). In detail the line stays above zero after \(p\), and the eventual endpoint has height between \(w\) and \(w+O(m)\). Local finiteness modulo the period excludes all other upper bodies. These estimates hold uniformly by the subsequence argument, and give boundedly many candidate lifts per shell. The two depths from the supporting lines are \(O(m)\), giving the cosine estimates by positive curvature.

For completeness the number of channels per such lifted pair stays bounded. In the \((m,z)\) plane restrict to small positive slopes and lines meeting the source and target near the indicated supports. A line has to cut the source and target strictly, clear all intervening lower touches from above and upper touches from below. For each touching type it suffices to test its first intervening lower or last intervening upper translate, respectively, by the sign of the slope. These lists are fixed by the order of the touching abscissae, separated by a positive gap for each side. The other projections have a fixed margin.

More explicitly one can impose \(|z|<\epsilon,\ |z+mX-w|<\epsilon\), where \(X\) is the target touching abscissa, with \(\epsilon\) fixed sufficiently small. All contacts with touching bodies are then localized arbitrarily close in abscissa to their touches whenever the line is near the corresponding wall, by strict convexity. At heights inside the gap no body intervenes. Hence only the stated support inequalities matter, including translates near either endpoint. The lower bounds on \(z\) are the target bottom and the intervening top supports, the upper bounds the source top and intervening bottom supports, all evaluated for \(y-mx\).

The auxiliary windows can be dropped for the relevant region by imposing instead \(0<m<m_0\) and the support inequalities, which force \(-pm\le z\le O(m^2)\) and \(z+mX=w+O(m)\) by the neighboring repeats. Each comparison between two supports is monotone for small slopes, since derivatives are minus the touching abscissae at that slope, with fixed distinct order for supports being compared (opposite walls in these comparisons are far apart, or the two endpoints are compared, and same-wall contacts are separated). If two near-end supports compared across walls have coincident abscissae, their heights differ by a fixed amount there and the inequality is constant in truth for small slopes. Thus the admissible slopes form an interval, with interval intercept fibres. Lines determine source exit and target entry uniquely. This proves the asserted bound. Grid clipping only multiplies it by a fixed factor.

Let \(F^+\) denote the complement of the union of one-edge domains, including grid cuts. Along any increasing graph of slopes in \([a,b]\) in a chart, the arclength inside the \(\epsilon\)-neighborhood of \(F^+\) is at most \(C\epsilon^\alpha\) for some \(\alpha>0\). Indeed retain branches up to length \(J\). Their boundaries have polynomially many decreasing graphs, horizontal edges and vertical ends by Section 2, each costing \(O(\epsilon)\) by transversality. The other closures are in \(c_0\le C J^{-1/2}\), costing \(O(J^{-1/2}+\epsilon)\). These cover the remaining boundary by density of ordinary rays. Take \(J\) a sufficiently small inverse power of \(\epsilon\). This also proves the estimate for the smooth collision probability by slicing. Reverse for \(F^-\).

## 4. Variational principle and existence

For every invariant law on \(X\) with finite mean length the edge entropy is finite. Uniformly for bounded mean the edge-entropy tail vanishes. In fact put \(L(e)=\inf_{D_e}\tau\). On any tail of total mass \(u\), the log-sum inequality bounds its entropy contribution by
\[
 s\,\mathbb E[L\,1_{\rm tail}]+u\log(\textstyle\sum_e e^{-s L(e)}/u),
 \qquad s>0 .
\]
Take the tail outside a finite length cutoff, then let \(s\downarrow0\). This gives upper semicontinuity of entropy on bounded-mean families by first lumping the edge tail, using finite block entropies, then taking the infimum over block sizes. Such stationary families are tight by finite sublevel sets and a coordinatewise union bound. The mean length is lower semicontinuous by continuity and positivity.

Write \(p=\lim n^{-1}\log Z_n=\inf n^{-1}\log Z_n\), finite by submultiplicativity and the smooth finite-mean test law, using the log-sum bound below. Then
\[
 p=\max_{\eta}\big(h_\eta(\sigma)-t\eta(\ell)\big) .                 \tag{4}
\]
The upper bound follows by log-sum on \(n\)-words. For the reverse, assign mass \(q(w)/Z_n\) to one ordinary representative per word, obtaining \(\beta_n\), and average its first \(n\) shifts to \(\eta_n\). The entropy of the \(n\)-block under \(\beta_n\) minus \(tn\eta_n(\ell)\) is at least \(\log Z_n-O_t(1)\) by (2). It is at most \(n(\log Z_1(t/2)-(t/2)\eta_n(\ell))\) by subadditivity and log-sum, where \(Z_1(s)\) denotes the one-step sum at \(s\). Thus means are bounded.

For each fixed coordinate the few shifts outside the sampled block have total mass \(O(1/n)\), so the laws are tight and limits invariant.

For fixed block size \(k\), tile the sampled interval in all \(k\) phases and use entropy concavity. This bounds the normalized block entropy by \(H_{\eta_n}([0,k))/k+o(1)\) if exterior coordinates are controlled. To avoid using any exterior moments, first lump all but finitely many symbols, apply this inequality with boundary error \(2k\log(\#\text{lumped alphabet})/n\), and add the averaged one-symbol entropy tail bounded above. Passing to a subsequential limit, removing the lumping, then taking \(k\to\infty\) proves (4). Every such limit maximizes.

All the entropies used before lumping are finite for the sampled block. Indeed the block law has finite expected total length by the polynomial one-edge count, (2) and the exponential weight, first with \(n\) fixed. In the tiling argument the average tail loss is bounded by the tail entropy of the averaged time-zero marginal by concavity. Thus no uniform integrability of lengths is presumed.

We justify the comparison with the physical map. The set of collision states with two specified exceptional visits, each either grazing or on a vertical grid line, separated by a positive number of collisions, with no intervening exceptional visit, is countable. For the first exceptional curve, outgoing rays from a vertical or grazing line spread strictly. Until a singularity, (1) gives a strictly increasing image with slopes in \([a,b]\), including the horizontal grazing start by the one-sided formula with \(c_0=0\). The next grazing constraint is a decreasing tangent graph at launch, and the next grid constraint a decreasing preimage of a vertical. Thus intersections are isolated on each smooth piece, with countably many choices of lifts and intervals. At an initially grazing horizontal edge the first tangent constraint still has strictly negative slope. This argument includes consecutive exceptional times. Recurrence therefore makes every nonatomic invariant collision law ordinary almost surely. The coding there is an isomorphism by (2) and Borel inversion.

For an ergodic finite-mean law on \(X\), an exceptional physical contact, even an omitted one, of positive probability in the recorded half-open flight implies infinitely many such contacts by recurrence. The countability just proved, together with invertibility and the finite number of physical steps back to the initial recorded point, puts \(x_0\) in a countable set almost surely. In this case entropy is zero. Indeed condition the \(n\)-block on \(x_0\) belonging to a fixed finite set and \(S_n\ell\le Bn\), where \(B>\eta(\ell)\). By Section 3.1 there are only polynomially many words on this event. Its complement has arbitrarily small limiting mass by Birkhoff and enlarging the set. Apply the estimate to each finite lumping (the cost of the event flag is at most \(\log 2\)), then increase to the generator. In the other case the law codes an ordinary physical measure. This avoids assuming a semiconjugacy at grazings.

All zero-entropy competitors have value at most \(-td\), achieved physically by the closest-pair orbit. It follows by decomposition that \(P(t)=\max(p,-td)\), attained. When \(P(t)>-td\), \(P(t)=p\), and every maximizer on either side is ordinary. Convexity and finiteness give continuity, and \(P(t')\le P(t)-(t'-t)d\) for \(t'>t\).

The smooth collision law has positive entropy. For example an \(n\)-word has \(m\)-mass \(O(\theta^n)\) by its vertical thickness, so its entropy rate is at least \(\log\Lambda\).

The part of the flow with contacts is a Borel suspension, since once there is a contact there are infinitely many in both directions. Invariant probabilities there correspond to finite-mean collision probabilities by product with Lebesgue time and normalization. Indeed translation invariance gives the same transverse measure throughout each vertical fibre, first on strips shorter than \(d\), then by translation on all surviving strips. Transport across the roof gives invariance of that finite transverse measure, whose integral of the roof is one.

The contact-free part has zero entropy, being a restriction of straight torus motion with fixed velocity on each ergodic component. The variational principle can use flow-invariant laws since averaging a time-one invariant law over a unit interval preserves its entropy by affinity and conjugacy. Thus \(H>0\) is the supremum of \(h_\mu(T)/\mu(\tau)\) by Abramov. It is finite also by the one-symbol bound. Below \(H\) pressure is positive, above it strictly negative by \(d>0\), hence \(P(H)=0\). At zero pressure the maximizing laws and the flow MMEs correspond exactly.

Once the unique flow MME is known to be Bernoulli, it is also the only time-one MME even among time-one invariant laws. Indeed the averaged translates of any such law give that MME, and it is extreme for time one by ergodicity. Almost all the translates therefore coincide with it, which implies the assertion by flow invariance.

## 5. Crossing long curves

We prove the needed form of connection from elementary growth and mixing. In this section a positive curve is any graph with secant slopes in \([a,b]\), a negative curve its reverse. Use the norm in Section 2 for length, equivalent to graph arclength. Work in single bins, subdividing if necessary.

### Growth along a positive curve

Let \(U\) have length bounded below. For normalized length on \(U\), uniformly in \(k\ge0\),
\[
 \Pr_U\{ {\rm dist}(T^k x,F^+)<s\}\le C_U s^\alpha .               \tag{5}
\]
Constants are uniform given the lower length bound. We include a proof.

Split each edge at the **target** into horizontal strips by \(\pi/2-|\varphi|=i^{-2}\), \(i\ge i_0\), and one central strip. On a positive graph each such restriction is an interval by monotonicity, also for iterated words by successive cuts. The inverse length expansion of a refined edge is bounded by
\[
 B_e=\sup \frac{c_1}{c_1+2a\tau}\le\Lambda^{-1}.
\]
This follows from (1) in the indicated norm. The sum over refined edges is finite. Assign each original edge to the integer shell of its infimum (or an adjacent attained shell). All its lengths differ by at most a constant by the fixed endpoint lifts. For long shell \(j\) only \(i\ge c j^{1/4}\) occur, each costing at most \(C i^{-2}/j\), by Section 3.2. Short shells also sum.

For a fixed block length \(k\), the sum of products of \(B_e\) over refined words incident in closure at any point is at most \(C(1+k)\Lambda^{-k}\). To check this, every recorded target is transverse in a fixed refined word closure. Thus the forward path is determined, skipping all tangencies until the next transverse collision. If no such collision exists there is no word. For the \(k\) transverse hits the possible bin and strip sides are determined by divergence or backward divergence as in Section 3.1. At a transverse hit with a divergent incoming beam the outgoing \(\varphi\) displacement has the sign of the arclength displacement, by the reflection formula (subtract one normal displacement from the outgoing angle change). The reverse argument determines the strip side from the other end in a convergent stretch. There is at most one transition, with bounded choices there. Arbitrarily many intervening missed tangencies create no additional choice, since the signs persist on the entire straight leg. Include a bounded choice at launch. The one-sided branch argument in Section 3.1 applies unchanged. This proves the estimate, with a constant independent of \(k\). As in (3), summability promotes it to small balls with a factor two. Choose \(k\) large enough that this bound is less than \(1/2\), then fix the ball size.

Here is the distortion detail needed for iteration. On any piece with common refined itinerary of length \(n\), the Jacobian for curve length varies by a bounded ratio independent of \(n\), even for Lipschitz graphs, at points of differentiability throughout. Write \(u=d\varphi/dr\), \(B=\kappa+u\). The slope update and Jacobian are
\[
 u_1=\kappa_1+\frac{c_1}{\tau+c_0/B_0},
 \qquad J=1+2\kappa_1(\tau+c_0/B_0)/c_1 .
\]
Write \(\Delta_i\) for distance along the image curve between two points. Changing the slope first and then the other parameters bounds the update difference by \(C(\Delta_0+\Delta_1)\) plus \(|\Delta u_0|\) times at most
\[
 \frac{c_1 c_0}{(2a\tau+c_0)^2}
\]
using the first point's parameters. A product over \(l\) steps is bounded by \(C\Lambda^{-2(l-1)}\), by pairing the intermediate cosines squared with their own denominators and using \(2ad>0\) at the first end. This product estimate replaces any one-step contraction assertion. Hence \(\sum_{i<n}|\Delta u_i|\le C\), since \(\Delta_i\le C\theta^{n-i}\). The difference of \(\log J\) is at most \(C(|\Delta u_0|+\Delta_0+\Delta_1+|\Delta\log c_1|)\), and the last difference is \(O(\Delta_1^{1/3})\) by the strip width \(O(i^{-3})\) and cosine comparable to \(i^{-2}\) (take the smaller of \(C/i\) and \(Ci^2\Delta_1\)). Summation proves bounded distortion. Lipschitz changes along the curves on compact regular subintervals and exhaustion justify the length change of variables.

At multiples of \(k\) split each image additionally into pieces shorter than the ball size, with all but at most one per image of length bounded below by half that size. Track the sum of the suprema of the transported densities on the pieces, with initial bound given by the number of initial pieces divided by \(|U|\). The exceptional short pieces in each step contribute at most half the previous sum by the block bound. The others contribute at most a fixed constant times total mass, by distortion on the entire histories. In symbols, writing \(D_j\) for the sum at the \(j\)-th subdivision time, we have \(D_{j+1}\le D_j/2+C\). Each refined block contributes at most one short remainder per parent, since the graph pieces for a specified refined word are intervals. Boundaries of these intervals have zero curve length by transversality, including the pullbacks of the horizontal strip cuts. Thus the sum stays bounded. Intermediate times cost at most a fixed power of \(\sum B_e\). Applying the curve estimate of Section 3.2 gives (5).

### Connecting two graphs

For any positive and negative graphs \(U,V\) of lengths at least \(\delta>0\), and every sufficiently large \(N\) uniform for this class, some regular \(N\)-step image of \(U\) crosses \(V\) transversally in their interiors. For each such fixed \(N\) one can use a finite list of connecting words.

Here is the continuation argument. Work on central subarcs of uniformly positive length away from bin edges and grazing, possible by the slope bounds. For small \(s>0\) a set of positive \(m\)-measure lies within vertical translation \(s\) of the central subarc of \(U\) and satisfies
\[
 {\rm dist}(T^i x,F^+)>K s\theta^i\quad(i\ge0)
\]
for a chosen large fixed \(K\). In fact integrate (5) over parallel translates and sum a geometric series, taking \(s\) small after \(K\). Use the analogous set near \(V\) in reverse. These sets can serve nearby graphs with displacement allowance \(2s\), on slightly extended central arcs. Compactness of closed graphs of length at least \(\delta\) in the closed bins (uniform slope bounds and subsequences of endpoints) gives finite covers for both choices. By mixing we can take \(x\) in the first set and \(T^N x\) in the second for every sufficiently large \(N\), with ordinary itinerary.

Translate the two graphs vertically from passing through these points back to their prescribed locations. Continue the intersection on this itinerary. We spell out the uniform estimate ensuring continuation. For smooth graphs, with translations moving at speeds at most \(2s\) over the unit parameter interval, the infinitesimal displacement at step \(i\) satisfies
\[
 |v_i|\le C s(\theta^i+\theta^{N-i}).                              \tag{6}
\]
In fact at each step use the line propagated forward from the initial graph tangent and the line propagated backward from the terminal tangent. They are transverse with angle bounded below. At the initial end the coefficient in the backward line is \(O(s)\) by the translation condition, and at the final end the forward coefficient is \(O(s)\). Propagating the two contributions by (1) proves (6). Until halfway the initial margins keep every step in its forward branch. From halfway back the terminal margins keep it in its inverse branch. For the middle edge when \(N\) is odd use its initial forward margin. Thus for \(K\) larger than twice the uniform constants the continuation cannot reach a branch end. The endpoint shifts also stay inside the chosen arcs by taking \(s\) small. The implicit function theorem, compactness and these strict margins give continuation to the end.

For Lipschitz graphs approximate by smoothing with the same slope bounds, adjusting initial offsets through the given points. The limiting crossing is interior and transverse in the sense of opposite graph slopes. Such crossings persist under uniform perturbations of the graphs on the same finite branch by the intermediate value theorem. Compactness again gives the finite word list.

### Long bands

Say an end of a word is long if the corresponding \(D\) or \(E\) has diameter at least \(\delta\). As word lengths tend to infinity, any sequence with long final ends has a subsequence whose closed final bands converge to a positive graph of diameter at least \(\delta\). Indeed their vertical widths tend uniformly to zero, and the boundary graphs have uniform Lipschitz bounds. For the **lower** slope bound, join any two points by the paths used for (2). At the final time the legs with terminal arclength fixed have total length \(O(\theta^n)\), and the others have like monotone final arclength direction and slopes in \([a,b]\). Pass to the limit. Reverse for initial bands. Continuous midgraphs in the open bands converge on interior subintervals.

The crossing result therefore implies, for a fixed sufficiently large \(N\) and all sufficiently long word lengths \(n,m\), that each pair \(w,v\) of lengths \(n,m\) with long final and initial ends respectively admits \(wcv\) with \(c\) from a fixed finite list of \(N\)-words. Otherwise take a convergent countersequence and use persistence on the limiting graphs (shrink to an interior crossing, using uniform closeness and opposite signs on its two sides). One may use the finite list from a finite cover of the compact set of limit pairs.

## 6. A uniform weighted count

From now on suppose \(g(t)>0\), so \(p=P(t)\). Normalize by \(Q(w)=q(w)e^{-p|w|}\), \(A_n=\sum Q(w)\), \(A_0=1\). Thus \(A_n\ge1\) and \(A_n^{1/n}\to1\). Submultiplicativity holds, and a legal concatenation of two or three pieces has weight at least a constant times their product by (2).

Choose \(k\) large so that (3) in balls for normalized weights is less than \(\gamma<1\). Take \(\delta\) smaller than the corresponding radius. From a short final end the total relative weight of all \(k\)-step continuations is at most \(\gamma\), and similarly in reverse. Let \(B_n\) sum the words with long final end, \(C_n\) with long initial end. In building a word in \(k\)-blocks after a possible initial remainder, the last long prefix leaves a suffix with at most one unrestricted block followed by contractions. More precisely, if the last long prefix ends \(l\ge1\) blocks from the end, its contribution is at most \(B_{n-lk} A_k\gamma^{l-1}\). If no nonempty prefix on this mesh is long, allow the first nonempty prefix of length at most \(k\) unrestricted, then contract. Include the term \(B_n\). For a fixed threshold discard the initial terms of \(B_n,C_n\) below that threshold, absorbing their contributions into a bounded error. Specifically, for any fixed threshold \(n_0\), the last-prefix estimate gives
\[
 z^h A_h \le K_{n_0} + \left(1+\frac{A_k}{1-\gamma}\right)\sup_{j\ge n_0} z^j B_j
\]
for every \(h\) and \(0<z<1\), and the reversed bound holds with \(C_j\). For the retained terms, choosing \(n_0\) large enough, Section 5 gives
\(A_{n+N+m}\ge c B_n C_m\), since at fixed lengths the pair is recovered from the joined word, and the finite bridges have positive minimum weight.

For \(z\in[1/2,1)\) the sequence \(z^n A_n\) has a finite maximum \(M\). The preceding estimates show that unless \(M\) is bounded by a fixed constant, there are retained indices \(n,m\) with \(z^nB_n,z^m C_m\ge c_0 M\), since the convolution kernels have bounded sums and omitted terms are fixed. Then \(M\ge c2^{-N}c_0^2M^2\). Sending \(z\uparrow1\) gives
\[
                  1\le A_n\le C_* \quad(n\ge0).                   \tag{7}
\]

## 7. Joining the two halves of probability laws

Write \(\eta\) for any symbolic maximizer. Relative entropy of its \(n\)-block law against \(Q/A_n\) is at most \(\log C_*\) by substituting the weights and using \(H_n\ge n h_\eta\) and \(\mathbb E\inf S_n\ell\le n\eta(\ell)\). In particular this gives **uniform** absolute continuity of the maximizing block laws with respect to the reference block laws, by the binary relative entropy bound
\[
 \eta_n(B)\log(1/R_n(B))\le \log C_*+\log 2,\qquad R_n=Q/A_n .       \tag{8}
\]
Here \(\eta_n\) denotes the block marginal. Also the mutual information between past and future is finite. Indeed \(H_n-nh_\eta\le\log C_*+O_t(1)\) by the log-sum bound and (2). Thus mutual information of any two adjacent blocks is bounded by twice this quantity's uniform bound, and increasing the blocks gives
\[
                 \eta\ll\eta^-\otimes\eta^+,                       \tag{9}
\]
where the cut is just before edge zero. We use the analogous notation for any stationary law.

Take one maximizing limit \(\nu\) constructed in (4). For each fixed finite connector \(c\), including the empty one, let \(J_c(u,v)\) be the record consisting of past \(u\), connector \(c\) at time zero, and future \(v\) starting at time \(|c|\). Then, for **any** two maximizers \(\eta,\xi\),
\[
 (J_c)_*\big((\eta^-\otimes\xi^+)|_{\{J_c\in X\}}\big)\ll\nu .       \tag{10}
\]
To prove this, take a finite-window event \(B\) at the cut. If the measure on the left gives it mass \(\ge e>0\), truncate the past and future to any lengths \(i,j\) covering the window. The pairs with concatenation legal and in \(B\) have product marginal mass \(\ge e\). Their mass under \(R_i\otimes R_j\) is bounded below by a positive number depending only on \(e,C_*\), by the sum of the two relative entropy bounds. By (2), (7), concatenating assigns at least a fixed positive multiple of this mass under \(R_{i+|c|+j}\), depending also on \(c\). For each sufficiently large total length average over all cuts covering the window, losing a vanishing proportion. Pass to the same subsequence as in (4). This proves a uniform positive lower bound for \(\nu(B)\). Approximation in the sum of the two measures by finite-window events gives (10).

For an ordinary record the nested closed final bands of its past converge to a positive graph or a singleton by Section 5, the future to a negative graph or a singleton. These graphs depend measurably on the respective halves by nested compact intersection. For every ergodic maximizer, almost every recorded point is interior on both graphs. Indeed entropy is at least \(g(t)>0\). Conditional futures given the past are nonatomic. In fact the conditional probability of the actual next \(n\) symbols is the product of the successive one-symbol probabilities conditioned on the entire preceding past. By Birkhoff the normalized negative logarithm converges to the entropy rate by the chain rule and the finite-entropy generator. Thus the conditional probability of a single actual future is zero. Almost surely the conditional realizations are ordinary, uniquely coded by their point. The at most two endpoints therefore have zero conditional mass. Reverse time for the other assertion.

For almost every pair of halves from any two ergodic maximizers there is a legal \(J_c\) for some \(c\), in fact for all sufficiently large connector lengths, by Section 5 applied to their nondegenerate graphs and persistence for arbitrarily long finite bands. A transverse crossing of interiors also suffices with empty connector. By countability some fixed connector has positive product mass. By (10) this gives positive \(\nu\)-mass to records backward generic for the first law and forward generic for the second (use a countable cylinder family). For an invariant probability these two limits agree almost surely. Here backward genericity only tests the left half, since for a fixed cylinder all but finitely many backward tests use only that half. The corresponding observation holds on the right. Hence the ergodic maximizers agree, and decomposition proves uniqueness. Write \(\mu\) also for the unique coded law.

Every nonempty open word has positive mass. To see this, take a positive-measure past family and future family with nontrivial graphs. For any open word \(w\), take a small negative arc inside \(D_w\). From each of the past graphs some regular image crosses that arc, by Section 5. Take a small positive subarc of the image inside \(D_w\), map through \(w\), then connect that positive arc to the given future graph. The resulting crossing persists on finite bands, giving a legal connector containing \(w\). Countability and (10) give the claim. By (2) and density of ordinary points this implies full support on collision space. Moreover the averaged construction and (7), splitting at both ends of any interior block, give
\[
                 \mu([w])\le C_*^2 Q(w).                           \tag{11}
\]
This proves exponential flight tails by the polynomial branch count and (2).

## 8. Adaptation

Suppose \(g(t)>\log 2\). Choose \(\log 2<\beta<g(t)\). By (3) fix a block size \(k\) and a radius \(\rho>0\) such that the sum of \(Q\) for \(k\)-words starting in any ball of radius \(\rho\) is at most \(e^{-k\beta}\) (count words whose domains meet the ball).

We give a transverse bound uniform in the position of the ball. Within one edge with lengths at most \(L\ge 1\), points a distance \(s\) apart have images a distance at most \(C\sqrt{(1+L)s}\) apart for small \((1+L)s\). Indeed at the larger flight time the two straight lines are within \(C(1+L)s\). The earlier arrival, followed on its **unreflected** line to this time, need not be near its own entry point. Instead project the difference of the two entry points on the outward normal at the **later** entry. The earlier point equals the earlier ray extrapolated to the later time minus the time difference times its velocity. Its normal displacement is at least \(-C(1+L)s\) since the later incoming normal component is nonpositive and the velocities differ by \(O(s)\). Uniform strict convexity bounds the displacement above by minus a constant times squared chord length. This proves the bound including the angle by reflection.

Put \(s_n=\exp(-C_0(n+1)^2 2^n)\), and restrict to the next \(n\) lengths at most \(n^2\), costing \(O(n e^{-c n^2})\) by (11) for large \(n\). For any fixed \(C_1\), starting in a ball of radius \(C_1 s_n\), the possible positions after each common prefix of at most \(n\) steps still have diameter \(<\rho\), for all sufficiently large \(n\). Indeed the iterated square-root bound is at most \(C'(1+n^2)(2C_1s_n)^{2^{-i}}\). Thus the sum of \(Q\) of such \(n\)-words starting there is \(O(e^{-\beta n})\) by successive \(k\)-blocks and (7) for the remainder.

We need a bound near whole singular curves. A point within \(s_n\) of \(F^+\) in an edge of length at most \(n^2\) lies within \(s_n\) of its own domain boundary (or use \(2s_n\) in local charts). There are only polynomially many such boundary graphs including vertical ends. Inside each final band \(E_w\) of a past of length \(l\), the part within \(2s_n\) of each such graph has diameter \(O(s_n+\theta^l)\). Indeed the signed terminal displacement between any two points lies in the positive cone up to \(O(\theta^l)\) by the path argument of Section 5, transverse even to horizontal and vertical cuts. Work with the finitely many chart copies needed at seams. Take \(l\) with \(\theta^l\le s_n\). Applying (11) to the concatenated past and future, bounding \(Q(wv)\le Q(w)Q(v)\) and summing first over futures as above then over pasts by (7), we get
\[
 \mu\{{\rm dist}(x,F^+)<s_n\}\le {\rm poly}(n)e^{-\beta n}+O(n e^{-c n^2}).
\]
The reverse estimate follows identically, with reversed lengths and the reversed word weights (the same sums). Since \(|\log s_{n+1}|=O(n^2 2^n)\), the layer-cake integral of the negative log distance is finite. The requested singular set lies in \(F^+\cup F^-\), and the positive log part is bounded. This proves adaptation.

## 9. Tail events and the time shift around a rectangle

We provide the Bernoulli argument because a suspension of a Bernoulli map need not be Bernoulli. Throughout, use completed probability spaces, with ordinary Borel versions on full sets.

### Tail facts

For an invertible probability transformation \(F\) and a finite-entropy partition, its remote past means the intersection, over \(N\), of the sigma fields of names at times \(\le -N\). It has entropy zero and is contained in the remote future for a generating finite-entropy partition. More generally every zero-entropy factor is contained in the join of the remote futures of an increasing generating sequence of finite partitions. Here are details. For the first assertion work in the partition's process. Conditioning the one-symbol entropy on the full past and the past tail adds no information. The relative generator formula and entropy addition therefore give zero entropy for the tail.

For the second, for a zero-entropy factor \(\mathcal Z\), addition applied to the join of \(\mathcal Z\) with any partition process shows that its entropy rate given \(\mathcal Z\) equals the original rate. The conditional one-symbol entropy given the full future is thus unchanged by adding \(\mathcal Z\). By the chain rule this holds for each preceding finite block. Consequently the conditional expectation of any bounded \(\mathcal Z\)-function onto this process equals its expectation onto the names from \(N\) onwards, for every \(N\). Take the reverse martingale limit and then increase the processes. These arguments use the usual conditional generator formula, equivalently the chain rule for block entropies relative to an invariant sigma field.

For the base, every zero-entropy factor is trivial. A bounded function \(f\) of it is a function of the past and, for each \(k\ge0\), a function of the future starting at \(k\). By (10) these versions agree at \(J_c(u,v)\) for almost all independent halves whenever the join is legal, simultaneously for every finite \(c\). Thus for almost every two pasts and a common independent future, choose a sufficiently large common \(k\) with legal connectors for both, possible by Section 7. Their past values coincide since the future version at \(k\) sees the same \(v\). This proves the assertion.

### Time displacements

Use suspension notation \([x,s]\) for any real \(s\) above a base code \(x\), allowing reduction through the roof. For ordinary \(x,y\) sharing the future edges, points \([x,s]\) and \([y,s+D(x,y)]\) synchronize forward, with
\[
 D(x,y)=\lim_{n\to\infty}(S_n\ell(y)-S_n\ell(x)).
\]
For a shared past use the same formula with \(n\to-\infty\), with negative sums taken with a minus sign. Convergence has an exponential remainder by (2) applied to arbitrarily long common words. Along the common half-graph from \(x_0\) to \(y_0\),
\[
                         D(x,y)=-\int \sin\varphi\,dr .             \tag{12}
\]
Indeed the differential of a segment length is \(-\sin\varphi_0\,dr_0+\sin\varphi_1\,dr_1\) by orthogonal projection and reflection. Integrate the telescoping formula on the paths of Section 2 for the common word. At the remote end the endpoint arclength difference is bounded but need not tend to zero for just a finite word. Here it tends to zero by (2) on the infinite half, and the path has monotone endpoint arclength. At time zero the paths lie in the shrinking nested bands about the limiting graph and have monotone arclength coordinate. Their integrals converge to the graph integral by uniform continuity. This proves (12), with the same sign in reverse.

Any two distinct past graphs are disjoint at interior ordinary crossings in the following precise sense. Through an interior point of a past graph the whole backward record is regular in the past, including the grid values there. To verify this, go back one edge in its closure. The preceding point is unique and continuous because the reverse line meets the prescribed lift at its first intersection with that lift, continuous up to tangency. The same holds forward, giving injectivity. The image of a nontrivial subarc is a nontrivial subarc of the preceding positive graph by approximation with the finite bands. Thus interiors map to interiors. At every earlier step strict positive slope precludes a grid edge or grazing at an interior point, since the graph stays in one closed bin and in the physical angle range. An omitted intervening tangency is impossible there as well. On the earlier graph the tangent constraint has strictly negative slope, so on one side the line would pass through the intervening body interior, impossible for limits. Iterating proves the assertion. The reverse holds for future graphs. In particular any transverse interior intersection gives the ordinary joined point, and distinct half-graphs of the same orientation cannot cross or touch in their interiors.

Almost all ordinary codes are covered by countably many sets of the following type. In a small open box about the collision point the past graphs traverse from left to right and the future graphs from top to bottom, crossing one another in their interiors. One may use parallelograms with sides along central positive and negative directions, in coordinates making both cones have graph slopes of absolute value strictly below one relative to their respective axes (scale \(\varphi\) then rotate by \(45^\circ\)). Take small rational boxes in these coordinates with the point sufficiently near the center. Membership of each half in the family is measurable by the graph description. On each such product the joint measure is equivalent to the product of its half marginals restricted to those families, by (9),(10) with empty connector. Both marginals are nonatomic by the conditional entropy argument and its reverse.

### No zero-entropy obstruction in continuous time

Consider the time-one map of the suspension. Take increasing finite partitions generating its space by finite edge windows with finite lumpings and by successively finer finite height grids with growing cutoff, using \(0\le s<\ell(x)\). Use half-open intervals. For almost every point, all its samples at times \(j\in\mathbb Z\) of sufficiently large absolute value stay farther than \(e^{-\epsilon |j|}\) in vertical time from a roof crossing and from any fixed partition's height boundaries, for each rational \(\epsilon>0\). This follows by the product formula and Borel–Cantelli. Also the number of crossings grows linearly in each direction by Birkhoff for the ergodic base and finite mean. For such a point, a partner synchronized as above eventually has identical names for that partition in the indicated direction. At the corresponding collision indices the residual time error is exponentially small by (2). The boundary avoidance places both samples in the same flight and height cell, and the common half covers the window. This holds simultaneously for the sequence of partitions.

Let \(f\) be a bounded function of a zero-entropy invariant sigma field for the time-one map. By the tail facts in both directions it has versions equal on synchronized partners in a common full set. More explicitly use conditional expectations onto each finite partition process, take remote name versions for each direction and each cutoff, and pass to an almost surely convergent subsequence. By Fubini for almost every code \(x\) this full set contains \([x,s]\) for Lebesgue almost every real \(s\), using countably many reductions. Thus the functions \(f_x(s)=f([x,s])\) of real time agree up to translation by (12) for any pair of such codes sharing one half.

In each product box take two independent pasts and two independent futures. Almost surely all four corners belong to this good set of codes by equivalence. Going around the four sides, \(f_x\) at the first corner is invariant modulo null sets under translation by the signed sum of the displacements. By (12) and Green's formula its absolute value is the integral of \(\cos\varphi\,dr\,d\varphi\) over the curvilinear quadrilateral. The four Lipschitz arcs form a simple loop by interior disjointness and transverse monotonicity, with distinct graphs almost surely. Hence the period is nonzero. For almost every first corner there are such loops of arbitrarily small area. In the separable uniform topology of crossing graphs on the box, almost every sampled graph is in the support of its marginal. Use nearby independent graphs, nonatomicity and Fubini. Equivalently one may restrict to smaller closed interior crossing boxes about the point. Intersections vary continuously by the strict cone separation.

A bounded measurable function on the line with nonzero periods tending to zero is constant almost everywhere, by continuity of translations in local \(L^1\). Thus \(f_x\) is constant in time for almost every base code. These constants are invariant under the base shift by the suspension identification, hence constant by ergodicity. This proves triviality of the time-one zero-entropy factors.

## 10. Coupling future names

We finish the very weak Bernoulli check, including the effect of continuous height. We use total variation in the convention \(\sup_B |P(B)-Q(B)|\).

Here is a useful elementary observation. Let \(Y\) and \(Z\) have joint law absolutely continuous with respect to the product of their marginals. Let \(L_N\) be the entire past name from time \(-N\) backwards for some finite partition whose remote past is trivial. Suppose \(L_N\) agrees with a measurable function of \(Y\) with error probability tending to zero. Then
\[
 \|{\cal L}(L_N,Z)-{\cal L}(L_N)\otimes{\cal L}(Z)\|_{\rm TV}\to0.   \tag{13}
\]
Indeed approximate the joint density in \(L^1\) by a finite sum of bounded rectangle functions.

For each factor \(a(Y)\) in the sum, the signed law of \(L_N\) weighted by \(a(Y)\) differs in variation from its law times \(\mathbb E a\) by at most the \(L^1\) deviation of the conditional expectation given \(L_N\), tending to zero by reverse martingale convergence. The same holds for the approximating function of \(Y\) in place of \(L_N\), by the probability of disagreement. Push the finite sum through that function, then remove the density error and the disagreement. This proves (13). It applies to every finite subblock of these past names with the same variation bound.

For the base use \(Y=\) past and \(Z=\) future with a fixed finite past window adjoined. Absolute continuity follows from (9), since adjoining countably valued information preserves absolute continuity against the new product marginals (disintegrate over the common variable, or split into its countably many values). For each finite window partition with finite lumping, sufficiently remote names are functions of \(Y\) and all nonnegative names are functions of \(Z\) with a sufficiently long window. Triviality of the remote past was proved in Section 9. This gives even the weak Bernoulli condition, hence the base is Bernoulli.

For the suspension take a measurable reference code \(r(u)\) with past \(u\), ordinary for almost all pasts. Such a choice almost everywhere follows by sampling the conditional law using a uniform variable and fixing a good value by Fubini. With \(x=(u,v)\), use
\[
 Y=(u,s+D(x,r(u))),\qquad
 Z=(v,\ x_{[-l,0)},\ \lfloor s/\zeta\rfloor)
\]
for fixed \(l\) and \(\zeta>0\), taking the backward displacement. The joint law before adjoining the two countable entries to \(Z\) is absolutely continuous relative to \(\mu^-\otimes{\rm Leb}\otimes\mu^+\) by (9), the product height formula and translation in the height fibre. A joint density relative to a product of sigma-finite measures also gives absolute continuity relative to its own product marginals, by restricting to where marginal densities are positive. Thus the same assertion holds after adjoining the countable entries. The negative names of the reference point with the translated height agree eventually with those of the original sample by Section 9. In particular the error probability for the entire remote name tends to zero. Apply (13) to any one of the generating partitions there.

To see the required coupling explicitly, condition on a finite distant past block and couple its \(Z\)-law maximally to the unconditional \(Z\)-law, filling in the remaining coordinates by disintegration. Averaged over the past atoms, mismatch probability is at most (13). For matching \(Z\), at every nonnegative collision index \(i\) the elapsed times from the initial samples differ by at most \(\zeta+C\theta^l\) by (2) applied to the common infinite future extending \(l\) steps into the past. Therefore a nonnegative integer sample time has identical partition names unless the unconditional trajectory is within that time error of a roof crossing or height boundary, provided \(l\) covers the partition window. In detail, if the unconditional sample is strictly inside flight \(i\) by more than the error, the bounds on the start times for both \(i\) and \(i+1\) put the other sample inside flight \(i\) too. Their heights differ by at most the error. The unconditional probability of this exception is at most \(C_{\mathcal P}(\zeta+C\theta^l)\) by the product height formula and invariance, independently of the sample time. Thus the mean normalized Hamming error over any block length can be made arbitrarily small, first choosing \(l,\zeta\), then \(N\). Markov's inequality gives the very weak Bernoulli criterion for each length with uniform threshold. In fact the unconditional exception estimate holds for each past atom in this coupling, so the atoms with small \(Z\)-mismatch work simultaneously for all lengths. Section 1's criterion now proves Bernoullicity of time one and of the flow.

## 11. A certified infinite-horizon example

Place one disk of radius \(r=1/10\) per square lattice point. Then \(d=1-2r=4/5\) and horizontal open corridors exist. Explicitly for any integer \(j\ge2\), take the line \(y=r+mx\), \(m=(1-2r)/j\), from the exit of the disk at zero to the entry of the disk at \((j,1)\). The endpoint abscissae are \(0\) and \(j\). Indeed the other roots are \(-u\) and \(j+u\), where \(u=2rm/(1+m^2)\), and the radial dot products with \((1,m)\) at the chosen endpoints are \(rm,-rm\) respectively. The intermediate lower and upper centers have line distance at least \((r+m)/\sqrt{1+m^2}>r\), and centers beyond this range or in other rows are clear by horizontal or vertical separation. Thus transverse flight lengths are unbounded.

In fact any \(0<r<1/(2\sqrt2)\) works for the geometric coding below. Use steps between nearest lattice neighbors, with the sole restriction that the next step cannot repeat the preceding direction. Reversal is allowed. The two neighbor centers on either side of a vertex then have joining segment at distance at least \(1/\sqrt2\) from that vertex (distance one for reversal). Its radius-\(r\) tube misses the middle disk. Also the radius-\(r\) tube of a single step misses every other disk except the endpoint pair since all other centers are at distance at least one.

For each finite path minimize the sum of Euclidean lengths over vertices allowed in the corresponding closed disks, including ends. At every internal vertex the gradient is the incoming unit vector minus the outgoing one. It cannot vanish by the middle-disk separation just proved. Thus the minimizer is on the boundary and the gradient is a strictly negative multiple of the outward normal by constrained minimality. Equality of speeds gives transverse reflection, with the incoming normal component negative and the outgoing one positive. The flight segments between internal vertices are clear by convexity and the tube test. The normal components are uniformly bounded away from zero because the gradient norm has positive minimum on the finitely many compact feasible triples by the same separation.

Passing to limits along longer and longer windows realizes every bi-infinite step sequence. The space of such trajectories with the contact locations relative to the centers is compact and shift invariant (use the uniform angle bound), and the step sequence is recoverable from the physical collision record by lifting. Indeed the next lifted target is uniquely determined by the outgoing ray, and so is the full orbit by reversibility.

The uniform stationary step chain with three equiprobable successors has entropy \(\log 3\). It has an invariant lift to this compact trajectory space. To construct it, approximate the chain law by finite atomic laws, lift the atoms, pass to a weak limit and then average shifts. This lift has entropy at least \(\log 3\), also after identification with collision states.

Every \(n\)-edge segment of a limiting minimizing path has length at most \(n+2r\), by comparison with the center path keeping the two endpoints fixed, since each finite minimizer minimizes on every subinterval. Use the closed invariant subset satisfying these bounds in taking the lift. Thus the mean flight is at most one. Consequently
\[
 H\ge\log 3,\qquad Hd\ge (4/5)\log 3>\log 2\quad(3^4>2^5).
\]
For an explicit sufficient parameter interval here, \(g(t)\ge\log 3-t/5\), so adaptation holds for \(0<t<5\log(3/2)\), **as well as** on the open set \(g(t)>\log 2\) proved above which contains \(H\). The first numerical bound by itself need not locate \(H\). Since \(g\) is nonincreasing by the lower roof bound, the latter set is an interval.

## 12. Scope and checks

The proof is proposed for the conditional version of the question, with the stronger-than-sparse hypothesis only for adaptation. The unrestricted logarithmic integrability at the entropy root when \(Hd\le\log 2\), and the optimal extent of the parameter range, remain open here. No assertion about pressures at \(t=0\) is used.

The accompanying exact verifier checks the finite geometry and entropy comparisons in Section 11, differential identities and bounds used in Sections 2 and 5, and finite instances of the summability and contraction calculations. The countably infinite arguments, crossing and tail arguments, and external results require mathematical review. The tests are independent checks of calculations and detect deliberately corrupted inputs. They are not a formal proof.

