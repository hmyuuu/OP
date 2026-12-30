# Differential conductivity and grazing in a finite-horizon Lorentz gas

**Partial Result** for [Physics Commons PC-11432](https://openrsi.foundation/openrsi-physics/commons/p/PC-011432/).

## 1. Statement

Take a flat two-torus with finitely many disjoint closed scatterers with $C^5$ boundaries, strictly positive curvature, and disjoint strictly convex compact lifts (meaning the individual lifted obstacles). Assume **strict finite horizon**. Every straight ray from the free region, including its boundary, enters an obstacle interior within a common bounded length. This excludes even an infinite line of just tangencies. Use specular reflection, unit speed, and the free equations
$$
 \dot q=v,\qquad \dot v=E-(E\cdot v)v.
$$
A different fixed speed amounts to constant rescalings of time, field and current. All field balls below are centered at zero and can be shrunk. Constants are uniform on a sufficiently small closed ball in the interior of the regime used in the proof. Logs are natural.

**Theorem.** In this class the physical flow current satisfies
$$
 \boxed{\quad |J(F)-J(E)|\le C h(1+\log(1/h)),\qquad
         0<h=|F-E|<1/2 .\quad}                                      \tag{1}
$$
In particular it has every local Hölder exponent below one. The bound holds on each fixed direction as well, including for the longitudinal component. Away from zero, division by the field magnitude preserves this modulus on compact subintervals.

For nearby fields approaching equilibrium, §10 gives the additional estimate
$$
 |J(F)-J(E)-D(0)(F-E)|\le C h (|E|+|F|)(1+\log(1/h))^2.
$$
In particular the zero-field conductivity controls secants with both fields nonzero even when their separation is much smaller than either field, provided $(|E|+|F|)\log^2(1/h)\to0$.

There is a further reduction. We give explicit two-by-two matrices $P_{j,d}(E)$ in (18), determined by finite orbits meeting a single intermediate grazing obstacle. Here $j$ counts earlier flights and $d$ counts later flights, with the grazing flight counted separately. There are $K>1$, $b>0$, and a continuous matrix $U(E)$ such that for the $C^1$ approximants $J_N$ in (3),
$$
\begin{aligned}
 |J_N-J|&\le C e^{-bN},\\
 DJ_N&=U+\mathcal P_N+O(e^{-bN}),\\
 \mathcal P_N&=\sum_{\substack{j\ge1,\ d\ge0,\ j+d<N\\
                        j<K(d+1),\ d<K(j+1)}}P_{j,d},\\
 |P_{j,d}|&\le C|E|,\qquad |\mathcal P_N|\le C N .
\end{aligned} \tag{2}
$$
All estimates are uniform. Thus, for example, a locally uniform summable majorant for the retained terms would give $C^1$ response. Section 9 gives an exact criterion without absolute summability. The reduction is useful because the smooth pieces, the change of path weights inside them, and both ranges with a sufficiently large imbalance in collision counts can be handled unconditionally.

The general question is [Problem 8.9 of Demers and Liverani](https://arxiv.org/pdf/2606.10155#page=41). The [original numerical and symbolic study](https://arxiv.org/pdf/nlin/0002052) suggests possible singularities and discusses a Lipschitz conjecture. Equation (1) falls short of that conjecture by a logarithm. The use of conditioning at singularities has a precedent for Lozi maps in [Wormell](https://arxiv.org/abs/2206.09292). The formulas here are for the actual field increments of the billiard. We make no assumption of mixing conditional on a grazing event. Sections 2–6 suffice for (1) and the estimate in §10. Only the more detailed reduction (2) needs §§7–9.

## 2. Coordinates and the external dynamical input

Write $x=(r,\varphi)$ for postcollision coordinates, $r$ counterclockwise arclength about an obstacle, $\varphi$ the signed angle from its outward normal, $|\varphi|\le\pi/2$. Write $c=\cos\varphi$, $m=Z^{-1}c\,dr\,d\varphi$, $Z=2\sum|\partial O|$, $T=T_E$, and $I(r,\varphi)=(r,-\varphi)$. Then $ITI=T^{-1}$ off singularities. Write $\Delta(x)$ for the displacement in a lift and $\tau(x)$ for flight time. If $\mu=\mu_E$ is the physical collision probability (the Sinai–Ruelle–Bowen or SRB measure), put
$$
 \bar f=\mu(f),\quad a_N(f)=m(f\circ T^{N-1}),\quad
 J=\bar\Delta/\bar\tau,\qquad J_N=a_N(\Delta)/a_N(\tau),\quad N\ge1. \tag{3}
$$
The flow formula follows by summing displacements and times up to returns and applying the physical ergodic theorem. The incomplete flights are bounded. The collision basin lifts to a flow basin by the smooth flight coordinates off the grazing set.

Here are the non-elementary inputs used in the proof. We specify the versions to make the reliance on billiard results explicit.

* [DZ, arXiv version](https://arxiv.org/pdf/1210.1261), Theorems 2.2–2.3, 2.8–2.9, Lemma 3.2(b,d), §7.2–7.3, for the small-force class. We use the common cones, homogeneous curves and growth estimates described below.
* [DRZ, Fluctuation of the entropy production for the Lorentz gas under small external forces](https://faculty.fairfield.edu/mdemers/research/2018.06.29.entropy.revised3.pdf), Theorems 2.3–2.4, §3, Lemmas 4.5–4.6, with the spectral perturbation theorem of Keller and Liverani used there and in DZ. These give uniqueness of the SRB state and the two transfer estimates below. Physicality also follows from the [small-field steady-state theorem](https://arxiv.org/abs/chao-dyn/9302003).

Here the energy is speed squared. Off the unit shell one may use a smooth radial cutoff of $|v|^2 E-(E\cdot v)v$ equal to this force near unit speed. It is perpendicular to velocity, even in velocity, and small in every required force norm. The collision kick is zero. For small fields every free leg, even with tangencies ignored, has length in $[l,L]$ for some $l>0$. The upper bound follows by compactness and persistence of entry into an interior. Positive separation and the curvature lower bound give the lower bound. More explicitly, on any bounded flight region the straightening in §3 takes each obstacle to a strictly convex obstacle, excluding immediate return to the same lift. These observations check (A1)–(A4) of the cited small-force results, including reversibility. No uniformity over all tables is used.

Let $h_s\,dm=T^s_*m$, $h_0=1$. The flow divergence in $(q,\arg v)$ is $-E\cdot v$. Taking flux through the two sections and using specular reflection gives
$$
 J_m T=e^{-E\cdot\Delta},\qquad
 h_s(x)=\exp\left(E\cdot\sum_{i=1}^s\Delta(T^{-i}x)\right).          \tag{4}
$$
Use the following consequences of the cited results, with $C<\infty$, $0<\theta<1$ allowed to change.

1. On the anisotropic space $\mathcal B$ of DRZ with reference $m$, set
$$
 L_0 g=(g/J_m T)\circ T^{-1},\qquad L_1g=g\circ T^{-1}.
$$
These are their operators at $a=0,1$. In strong norm, writing $\mu$ also for its invariant vector,
$$
 \|L_0^s g-\mu\,g(1)\|_{\mathcal B}
 +\|L_1^s g-1\,\mu(g\circ I)\|_{\mathcal B}
 \le C\theta^s\|g\|_{\mathcal B}.                                  \tag{5}
$$
In the first term $g(1)$ means mass and the estimate holds for all $g\in\mathcal B$. The second estimate is stated for smooth densities $g$. The first projection follows by mass preservation, the second by $L_1 1=1$ and integrating $g\circ T^{-s}$ against $m$ using $I$. For uniform constants, the uniform Lasota–Yorke bounds and weak perturbation estimates at zero give a common resolvent bound on a circle of radius less than one enclosing the complementary spectrum, by Keller–Liverani. Integrating the resolvent on that circle gives (5). The weight at $a=1$ is included in DRZ. Smooth functions embed with norm controlled by $C\|g\|_{C^2}$, and smooth tests pair continuously. Multiplication by a $C^2$ function has operator norm at most $C\|g\|_{C^2}$ by DRZ Lemma 3.2 (or the defining test norms).
2. The weak norm bounds the integral on each short homogeneous stable graph against a $C^1$ test by a constant times its $C^1$ norm, using unweighted arclength. The graphs are decreasing, with absolute slopes bounded above and below, bounded second derivative and length at most $\delta_0$. Homogeneous means within one of the angular strips cut at $\pm(\pi/2-k^{-2})$ for integers $k\ge k_0$. In particular, on a graph in this class and all its subarcs the primitive in $dr$ of an error from (5) is bounded by $C\theta^s\|g\|_{\mathcal B}$. The arclength correction is a bounded $C^1$ test. For the finite piecewise smooth functions in this proof the integrals are ordinary traces where the graph crosses the jumps transversally. Indeed one may first use the bound for almost every small vertical translate by smooth approximation in $\mathcal B$, Fubini and testing against smooth transverse weights. Then pass to the graph by dominated convergence for the fixed finite iterate. One can shorten the graph first to stay inside a strip. We apply this argument to **differences of finite iterates** or a finite iterate minus a constant, with no trace of a singular distribution required.
3. Under forward iteration of a short homogeneous unstable curve $W$ cut at singularities, strip boundaries and the length cutoff at every step, write $V$ for the pieces after $s$ steps and $D_V$ for the inverse arclength Jacobian back to $W$. Then
$$
 \sum_V\sup_V D_V\le C,\qquad
 \sum_V(\sup_V D_V)^\sigma\le C^{s+1}                               \tag{6}
$$
for some $\sigma<1$. This is exactly the cited growth lemma of DZ applied after $I$, which is an arclength isometry. The unstable graphs are increasing with slopes bounded above and away from zero. We use the common constant slope cones of DZ (7.25) and Proposition 7.4. The cone and curvature bounds may be chosen with slack for the one-flight tangency graphs below. In detail, take the lower parameters for curvature and flight length in DZ smaller if needed, so the slope interval contains the compact range in (8) below in its interior. For the curvature parameter of the test curves use a sufficiently large fixed bound as in DZ §7.3.1, in particular the curvature estimate (7.37) for zero collision kick and its reversed version. All such choices precede the small length and strip cutoffs.

Only these fixed-field results are imported. They do not differentiate the invariant state in the field.

## 3. Flight geometry and probability estimates

Identify the plane with the complex numbers and write $e=E_x-iE_y$. Locally use the conformal coordinate
$$
 w(z)=(\exp(ez)-1)/e,\qquad w(z)=z\text{ at }e=0 .
$$
The angle of $w'(z)v$ is constant along a flight since $\dot{\arg v}=-\operatorname{Im}(ev)$. This is the usual [conformal straightening](https://arxiv.org/abs/nlin/0701024). Translate the origin to a nearby point whenever needed. Translation only changes the developed picture by a similarity. On patches of diameter bounded by a fixed multiple of $L$ plus obstacle diameters the normalized map is uniformly close to the identity in $C^5$ and injective for small fields. The derivative of the transformed normal angle with respect to original arclength is $k=\kappa+E\cdot n>k_*>0$, where $n$ is the outward normal and $\kappa$ original curvature. This proves the convexity assertion in §2.

For a lifted leg $i$ from $q_i$ to $q_{i+1}$ let $\alpha_i$ be its developed direction, $\ell_i$ developed length, $a_i=|w'(q_i)|/\ell_i$, $b_i=|w'(q_{i+1})|/\ell_i$. The latter two are bounded above and below by positive constants. Differentiating the chord angle by projecting the endpoint variation perpendicular to the chord gives at a regular history
$$
 d_r\alpha_i=-a_i c_i\,dr_i-b_i c_{i+1}\,dr_{i+1}.                 \tag{7}
$$
Here $d_r$ fixes the field and the chart. At the end the incoming normal component is $-c_{i+1}$. The displacement, flight time (integrate the inverse scale along the developed chord), ratios and local angle differences are smooth functions of the two positions and field with bounded derivatives through order three on the closures of these legs. For angle differences only, use a common fixed local origin on both adjacent legs. This prevents estimates involving the distance of a long orbit from the origin.

For any obstacle distinct from the endpoints that nearly touches the interior of a free chord, define $H$ as the minimum signed distance of the physical path to that obstacle, positive on a miss. Only use it near zero. There are boundedly many candidate lifts per leg. At a tangency the minimum is interior, a positive distance from the endpoints by separation, unique by developed convexity and nondegenerate by the curvature bound. Thus $H$ is smooth there, including for the formally continued free path on both sides. The same holds on a uniform small neighborhood by compactness. Minima tending to zero can only limit to such contacts on closed free legs. For cutoffs one may set the cutoff equal to one outside this neighborhood. The signed minimum for each given obstacle is intrinsic, so local definitions agree on the overlap where needed.

Using the initial state of the leg as coordinate, the equation $H=0$ is a graph. At tangency $|H_\varphi|$ is the developed distance to contact divided by the scale at contact, hence bounded away from zero. Moving the point of contact along its tangent contributes zero in the angle differential (7), so its slope is
$$
 V=\frac{d\varphi}{dr}=-k-a_t c,\qquad
 a_t=\frac{|w'(q)|}{\text{developed distance to contact}}.           \tag{8}
$$
The same uniformly negative slope bounds and bounded second derivatives hold on nearby level graphs. Compactness supplies a fixed finite cover by graph rectangles, including for the field variable. This also covers tangencies at the *next* obstacle when that contact is viewed along a continued free ray. A true impact with $c_{\rm next}<u$ lies within $C u^2$ in angle of one of these graphs for small $u$. Indeed signed distance is zero with derivative $-c_{\rm next}$ there, with second derivative bounded below nearby. Its continued minimum has magnitude $O(u^2)$, and the graph assertion follows by the implicit function theorem.

We record three probability estimates. All probabilities are for initial law $m$, at any time $s\ge0$.
$$
 \Pr(0<H_s<u\text{ for some intermediate obstacle})\le Cu,\qquad
 \Pr(c_s<u)\le Cu^2,\qquad
 \mathbb E[c_s^{-1}\mathbf1_{c_s<u}]\le Cu.                         \tag{9}
$$
To see this, foliate each initial strip by parallel line segments of a fixed unstable slope, subdividing to the length cutoff. Disintegrate $c\,dr\,d\varphi/Z$ by ordinary linear coordinates. The integral over the transverse parameters of the suprema of the (unnormalized) line densities is bounded. Each outer strip contributes $O(k^{-2})$ since each cylinder has bounded width and the segments need boundedly many cuts. By (6) this bound persists at time $s$ for the resulting family of unstable arcs. Each arc intersects a vertical tube of width $u$ about a decreasing graph in length $O(u)$ by transversality (use local lifted rectangles). Apply this to the two tube estimates just proved, using the preceding time for $c_s$ when $s>0$. At time zero integrate $c$ directly. Dyadic summation gives the last assertion.

We also need a bound on products. From (7), on an unstable graph of slope $V$,
$$
 dr_{i+1}/dr_i=-(V+k_i+a_i c_i)/(b_i c_{i+1}).
$$
Consequently for any block of $p$ steps and $0<u<1$,
$$
 \Pr\left(\prod_{i=s+1}^{s+p} c_i<u\right)
       \le C^{p+1} u^{1-\sigma}.                                    \tag{10}
$$
Indeed the inverse arclength derivative on that event is at most $C^p u$. Bound its power $1-\sigma$ by this estimate and integrate the remaining power on each image arc using (6) and bounded lengths. Use the above disintegration at time $s$.

## 4. Moving a history at fixed endpoints

Use a regular history of $N$ legs with all lifts specified. Locally prescribe $r_0,r_N$ and vary $E$ in a unit direction. A prime in this section and below denotes that variation. At the $N-1$ internal impacts set
$$
 R_i=2\nu_i+\pi-\alpha_{i-1}-\alpha_i=0\pmod {2\pi},
$$
where $\nu_i$ is the developed outward normal angle. Choose continuous angle branches locally. The internal Jacobian $A$ has entries
$$
 A_{ii}=2k_i+(b_{i-1}+a_i)c_i,\quad
 A_{i,i-1}=a_{i-1}c_{i-1},\quad A_{i,i+1}=b_i c_{i+1},               \tag{11}
$$
with endpoint columns omitted. Crucially the excess of the diagonal over the off-diagonal sum in each **column** is at least $2k_*$. With $D$ the diagonal, $B=(A-D)D^{-1}$ has column norm at most $\rho<1$ uniformly. Thus
$$
 A^{-1}=D^{-1}\sum_{p\ge0}(-B)^p,\qquad
 |(A^{-1})_{it}|\le C\rho^{|i-t|}.                                 \tag{12}
$$
The determinant is positive by homotopy from $D$. The implicit function theorem applies and $r'=-A^{-1}\partial_E R$ (applied to the chosen direction), with zero endpoint variations. Since the partial derivatives are bounded in local charts, all position, angle, $H$ and leg-time derivatives are uniformly bounded. In particular $|c_i'|\le C$ without a lower bound on $c_i$.

These formulas are local also in the following quantitative sense. Recompute the derivatives on a subhistory with its endpoints held fixed. At sites at least $m$ steps from any newly imposed end they change by at most $C\rho^m$ (up to changing constants). Subtraction of the two systems leaves forcing only at the end rows. For inverse entries with both indices local the same estimate follows by restricting a column of the full inverse. Original ends retained in the subhistory cause no error.

The initial measure in the coordinates $(r_0,r_N)$ has density
$$
 W=\frac{1}{Z}\frac{\prod_{i=0}^N c_i\ \prod_{i=0}^{N-1} b_i}{\det A}.
                                                                         \tag{13}
$$
In fact $|\partial_{r_N}\varphi_0|=b_0c_1 |(A^{-1})_{1,N-1}| b_{N-1} c_N$ for $N\ge2$, by (7) and (11). The corner cofactor supplies precisely the intervening upper diagonal product. For $N=1$ use (7) directly and the empty determinant one. The density is positive, so these are local coordinates on every regular sheet. Neither global injectivity nor constancy of the set of admissible words is needed.

Write
$$
 (\log W)'=\sum_{i=0}^N S_i,\quad
 S_i=\frac{c_i'}{c_i}
       +\mathbf1_{i<N}\frac{b_i'}{b_i}
       -\mathbf1_{0<i<N}\sum_{|t-i|\le1}(A^{-1})_{ti}A'_{it},       \tag{14}
$$
where only internal indices occur in the last sum. The bounds just proved give
$$
 |S_i|\le C(1+c_i^{-1}),\qquad
 |S_i-S_i^{[m]}|\le C\rho^m(1+c_i^{-1}).                            \tag{15}
$$
Here $[m]$ restricts to the window of radius $m\ge2$ about $i$, clipped at the actual endpoints. Jacobi's determinant identity gives (14), and derivatives of matrix entries involve only neighboring position derivatives. The derivative of a smooth function of the final leg has the analogous window estimate without the cosine denominator.

## 5. A finite shape derivative

For each $j,d\ge0$, let $N=j+1+d$. Consider the following integration domain $\Gamma_E$ in departure coordinates $x=(r,\varphi)$.

* Follow the free leg to its first **transverse** hit, ignoring an intermediate exact tangency. Require exactly one such tangency. Use each possible lift and side of contact once.
* At departure follow $j$ usual flights into the past by inversion. At arrival reflect normally by the specular rule and follow $d$ ordinary flights into the future. Discard additional grazings. Denote the resulting terminal-leg observable by $f_{\rm end}$, using the extended leg itself if $d=0$.
* On this history let $H'_{j,d}$ be the derivative of clearance for the touched obstacle computed as in §4 with the two ends of the **whole** history fixed, treating the extended leg as one chord. Thus it is a linear functional of the field direction. Use the measure
$$
 d\lambda_E=\frac{c(x)}{Z\,|H_\varphi(x)|}\,dr
$$
on the tangency graphs. Here the denominator is computed by varying the departure angle at fixed field and position. It differs from the derivative used in the numerator.

We detail the regularity of these integrations. Along a tangent family let $y$ denote its extended arrival state. By (7) and (8), with $a,b$ for the full leg,
$$
 \frac{dr_y}{dr}=\frac{(a_t-a)c(x)}{b c(y)},\qquad
 V_y=k_y+b c(y)+a c(x)\frac{dr}{dr_y}.                              \tag{16}
$$
In particular $a_t-a$ is bounded below by a positive constant since the obstacle at arrival is separated from the one touched. The arrival family is increasing, with slope bounded above and away from zero. Its second derivative is bounded as is also seen by reversing the extended leg and using (8). The past starts on a decreasing graph. Under time reversal it too is increasing. At an ordinary step, (7) gives the formula preceding (10) and $V_{\rm next}=k_{\rm next}+b c_{\rm next}+a c\,dr/dr_{\rm next}$, which stays positive for $V>0$.

Additional tangencies have zero graph length. For clarity, starting on a departing tangent graph, a second tangency farther along the same ray requires membership in a second graph (8) with different $a_t$. At $c>0$ the slopes are distinct. At any regular intervening reflection the continuing family is increasing by (16) and crosses the next decreasing tangency graphs transversally. The same argument works backwards using $I$. Graph endpoints on $c=0$ have zero length. These statements include the possible changes in which obstacle is first. We give a uniform count useful later. Use small lifted rectangles for tangency graphs. For two ordered candidate contacts on the same ray at an intersection, their distances differ by at least the separation of the obstacles. On a sufficiently small common neighborhood their order is fixed, hence at every interior zero of their graph difference its derivative has the same strict sign. There is at most one such zero per common graph interval there. To get a uniform finite cover take neighborhoods of the compact set of simultaneous contacts, including boundary contacts $c=0$, using the smooth extensions of both graphs. On the physical interval of each graph the restriction $|\varphi|<\pi/2$ cuts an interval by monotonicity. Thus the first split has uniformly bounded complexity. For later steps an increasing arc meets each decreasing graph at most once per lifted rectangle in which the graphs are defined over intervals (use full graph extensions). The total arclength in $r$ of an increasing arc of slope bounded below is bounded by $\pi/\inf V$, so there are boundedly many seam cuts. On each connected piece with regular itinerary, all the $r,\varphi$ coordinates on each side of the special flight are monotone along the family, with bounded variation per coordinate. Induction gives at most $C^{p+1}$ pieces for $p$ ordinary steps, with constants independent of $E$. Lengths and angular variations here concern actual collision coordinates, not the artificial homogeneity subdivisions.

For a bounded smooth leg function $f$ as in §3, define
$$
\begin{aligned}
 B_N(f)&=\mathbb E_m\left[f_{\rm end}'
       +(f_{\rm end}-a_N(f))\sum_{i=0}^N S_i\right],\\
 G_{j,d}(f)&=\int_{\Gamma_E} h_j(x)\,(f_{\rm end}-a_N(f))\,
                         H'_{j,d}\,d\lambda_E .
\end{aligned}
$$
In the first line all histories are ordinary. Products with a functional on the right denote outer products for vector $f$. We claim
$$
 Da_N(f)=B_N(f)+\sum_{j+d=N-1}G_{j,d}(f),\qquad
 |G_{j,d}(f)|\le C .                                                 \tag{17}
$$

**Proof of (17).** Choose a smooth increasing $\chi$ zero on $(-\infty,1]$ and one on $[2,\infty)$. In the ordinary history integral multiply by $\chi(c_i/\epsilon)$ at each vertex and $\chi(H/\epsilon)$ for each possible intermediate near miss of every flight. For fixed $N$ the product vanishes in a neighborhood of every boundary of the regular history manifold. Indeed a limiting failed leg either has an endpoint tangency or touches a third obstacle in its interior. The strict convexity and flight bounds exclude any other first failure. On the field ball with a little margin, for fixed $\epsilon$ the support is covered by finitely many regular endpoint charts by compactness. Differentiate in these charts, summing a smooth partition of unity. Its derivatives sum to zero because fixed-endpoint differentiation gives the same tangent vector on overlaps. The initial law becomes (13), giving the uncentered bulk expression by dominated convergence, using (9),(15). Derivatives of vertex cutoffs cost at most $C\epsilon^{-1}\Pr(c_i\le2\epsilon)=O(\epsilon)$.

For a differentiated clearance cutoff change variables **after differentiation** to the departure state $x=T^j x_0$. Its density is $h_j\,dm$. In each contact rectangle integrate in $(r,H)$, with a partition subordinate to the rectangles if necessary. The factor is now $\chi'(H/\epsilon)H'_{j,d}/\epsilon$. As $H=\epsilon u$ tends to zero from above, almost every admissible limiting history has the indicated single intermediate tangency and otherwise regular collisions. At such a point the continuation from the miss side is the extended chord, all other cutoffs tend to one, and all factors converge to their stated traces. For a candidate contact hidden behind an earlier transverse hit the contribution vanishes locally. The exceptional multiple contacts just discussed have zero length. For fixed $N$ the bound $h_j\le\exp(jL|E|)$ and $|H_\varphi|$ bounded below give domination in $(r,u)$ on $1\le u\le2$. Since $\int\chi'=1$, this gives the positive sign and measure in (17). There is no second face of equal weight from a recorded grazing vertex, by the vertex cutoff estimate. Uniformly in $N$ the contribution **per flight** is bounded by (9) before passage to the limit. The same argument with absolute values or just integrating the strip density yields
$$
                         \int_{\Gamma_E} h_j\,d\lambda_E\le C
                         \quad (j\ge0).
$$

These limits establish actual $C^1$ derivatives. In detail, first work without centering. For each fixed $N$ the uncut bulk is continuous by ordinary orbit continuation almost everywhere in initial data and uniform integrability from (9). The face integrals are continuous by the same contact rectangles parameterized by $r$ and $E$, the exclusion of multiple contacts at the limiting field, and the fixed-$N$ bound on $h_j$. Smooth chart weights supported inside the rectangles avoid artificial edge terms. The cutoff derivatives are bounded independently of $\epsilon$ by (9) for fixed $N$, so the fundamental theorem along every field segment passes to the limit. Finally subtract $a_N(f)$ times the derivative formula for the constant one, at the field in question. This proves (17).

## 6. The modulus and the matrices to be estimated

A single-leg $f$ equal to $\Delta$ or $\tau$ has a $C^2$ approximation $f_u$ using the preceding cutoffs at scale $u$ for one step, extended by zero. It has bounded sup norm, $C^2$ norm at most $C u^{-C}$, and absolute error bounded by a constant times one minus the cutoff product. The derivative bound follows by implicit differentiation at the hit, whose normal speed on the support is at least $u$, and smoothness of the clearance near a third contact. By (9) the expected error under $T_*^s m$ is $O(u)$ uniformly. The same bound holds under $\mu$ by (5) applied to one minus the smooth product, which equals one at discontinuities. Taking $u$ exponentially small with a sufficiently small exponent in (5) proves $|a_N(f)-\bar f|\le Ce^{-bN}$. This holds for the quotient by $\tau\ge l$.

Equations (9),(15),(17) give $|DJ_N|\le CN$. Integrate along the segment from $E$ to $F$ and take $N=\lceil b^{-1}\log(1/h)\rceil+1$ to obtain (1). This part of the proof does not use the more refined derivative analysis that follows.

For that analysis let $w_E=\Delta-J(E)\tau$ as a function on a flight, with zero collision mean. Define
$$
 \boxed{\displaystyle
 P_{j,d}(E)=\frac{1}{\bar\tau}
    \int_{\Gamma_E}(h_j-h_{j-1})(x)\,
             (w_E)_{\rm end}\ H'_{j,d}\,d\lambda_E,\qquad j\ge1 .}    \tag{18}
$$
The weight difference is $h_{j-1}(\exp(E\cdot\Delta(T^{-j}x))-1)$ by (4). This proves the bound $C|E|$ and identifies exactly where nonzero driving enters this part of the response. Every finite integral is continuous by the proof of (17).

## 7. Convergence of the ordinary part of the derivative

We prove $B_N(f)=B_\infty(f)+O(e^{-bN})$ with continuous limit, for $f=\Delta,\tau$. This step needs cancellation. Absolute estimates of the individual $S_i$ alone only give order $N$.

Here are details of the smooth approximation used in this step. On any block of at most $A_0 m$ flights ($A_0$ fixed, $m\ge2$ an integer), functions computed by the window formulas for one $S_i$, one final-leg derivative, or these multiplied by a bounded smooth leg function on the block, can be replaced by functions of its starting state with
$$
             \|\text{replacement}\|_{C^2}\le e^{C m},\qquad
             \mathbb E|\text{error}|\le Ce^{-b m}.                   \tag{19}
$$
The estimates hold uniformly for every starting law $T_*^s m$ and the unmultiplied replacements have uniformly bounded $L^1$ under those laws. To verify this use $\epsilon=e^{-D m}$, with $D$ sufficiently large, a cutoff on the **product** of all vertex cosines, and cutoffs on individual intermediate clearances as before. The probability of a discarded or transitional block is $O(e^{-b_0m})$ by (9),(10), separating off the starting cosine at threshold $\sqrt{2\epsilon}$. For a set of probability $p$, (9) gives $\mathbb E[\mathbf1_{\rm set}/c_i]\le C\sqrt p$ by splitting at $\sqrt p$. This handles the unbounded factor in (15).

For the norm estimate the one-step first and second derivatives of the collision coordinates on a branch are at most $C c_{\rm next}^{-C}$ by two implicit differentiations. Products of these bounds on any subblock are at most $e^{Cm}$ on the cutoff support. The chain rule for the second derivative sums at most $A_0m$ terms consisting of two first-derivative products before a single second derivative and one product afterwards. Thus all coordinates have $C^2$ bounds $e^{Cm}$ there. The same holds for (11)–(15) by differentiating the inverse by $dA^{-1}=-A^{-1}(dA)A^{-1}$ up to twice, using (12), bounded local geometry derivatives and $c_i\ge\epsilon$. The cutoff derivatives introduce only polynomial factors in $m,\epsilon^{-1}$ beyond these bounds. There is no summation of norms over branch labels since the cutoff formula vanishes near each singular boundary and the regular state selects just one branch. This proves (19).

Write $R_{N,i}=\mathbb E[(f_{\rm end}-a_N(f))S_i]$, and $t=N-i$. We first show $|R_{N,i}|\le C e^{-bt}$. Take a radius $m=\lfloor\eta t\rfloor$, handling bounded $t$ separately, with $\eta$ sufficiently small. Replace $S_i$ by its window then (19), a function $g$ at time $s=\max(0,i-m)$. The error is exponentially small in $m$ by (15),(9). Replace $f$ by its single-step cutoff with $u=e^{-m}$. The product error is $O(e^{-b m})$ by the set estimate following (19), using $|g|\le C(1+1/c_i)$ along the history because the replacement was by cutoffs. Replacing $a_N(f)$ by $\mu(f_u)$ costs at most $C(e^{-bN}+u)$ in the expectation. For the remaining centered expression apply (5) to $g h_s$ for $N-1-s$ steps and test against $f_u$. Its absolute value is at most
$$
 C \theta^{N-1-s}\|g\|_{C^2}\|f_u\|_{C^2}\le C\theta^{t-1}e^{Cm}.
$$
Here $\|h_s\|_{\mathcal B}$ is bounded by (5). Choosing $\eta$ small proves the assertion.

Next compare $N$ and $N+1$ at the same distance $t$ from the end. For $t\le m=\lfloor\eta N\rfloor$ restrict both histories to the last $2m+2$ flights. This changes the expected summands by $O(e^{-bm})$, since the new end on the left is at least $m$ away. Use $\bar f$ for the centering with exponentially small cost. After (19) the **same** test at the new start applies to both histories. Its expectations differ by at most $Ce^{Cm}\theta^{N-2m-2}$ by (5). The identical argument works for $\mathbb E f_{\rm end}'$ without the centering. Sum over at most $m+1$ recent sites and use the first estimate for all other sites. Decreasing $\eta$ as necessary, $|B_{N+1}-B_N|\le Ce^{-bN}$, proving the claim. Continuity follows from §5 and uniform convergence.

## 8. Bounds on the surface terms

For the estimates in this section fix the field when evaluating $w_E$. Write
$$
 Q_{j,d}=\bar\tau^{-1}\int_{\Gamma_E} h_j(x)
               (w_E)_{\rm end}\ H'_{j,d}\,d\lambda_E .
$$
We prove, for sufficiently large fixed $K$,
$$
\begin{array}{ll}
 |Q_{j,d}|+|P_{j,d}|\le Ce^{-bd}
       &\text{if } d\ge K(j+1),\\
 |P_{j,d}|\le Ce^{-bj}
       &\text{if } j\ge K(d+1),\\
 |Q_{j,d}-Q_{j-1,d}-P_{j,d}|\le Ce^{-bj}
       &\text{for all }j\ge1 .
\end{array}                                                        \tag{20}
$$
In the first line omit $P$ for $j=0$. The last estimate follows at once from §4 since the two histories use the same special leg with a changed left endpoint $j-1$ steps away. Integrate against $h_{j-1}$ using §5. In particular this estimate does not control the difference of densities, which is why (18) occurs.

We supply the trace argument for the first two estimates. On a graph of (8) with any subinterval $D$,
$$
 \left|\int_D (h_j-h_{j-1})c\,dr\right|\le Ce^{-bj}\qquad (j\ge1).
                                                                        \tag{21}
$$
This follows from (5), §2 item 2 applied on short homogeneous pieces. The unweighted $dr$ bound for primitives on each such piece is multiplied by $C\sup c$ using integration by parts, because the variation of $c$ there is at most $2\sup c$. Sum the $O(k^{-2})$ contributions over the outer strips, using monotonicity and a bounded number of length subdivisions per strip. All jumps of the finite densities are inverse singularities, transverse to these graphs by the ordinary slope formulas and time reversal. The same bound holds with an additional bounded variation weight $g$, at a cost of a factor $\|g\|_{\rm BV}=\sup|g|+\operatorname{Var}(g)$ by integration by parts on primitives.

On the extended arrival graphs of (16) there is a dual bound
$$
 \left|\int_D (w_E\circ T^s)(y)c(y)\,dr_y\right|\le Ce^{-bs}           \tag{22}
$$
for every subinterval. Indeed, for a smooth test $p$, apply (5) to $L_1^s(p\circ I)$ on the reversed stable graph, getting the estimate for $p\circ T^s-\mu(p)$ with extra factor $\|p\|_{C^2}$. Reversibility gives the stated time direction. The graph after reversal is itself a departure tangency graph. The same strip sum as for (21) is valid. To pass to $w_E$, use the one-step cutoff approximation of §6 and apply the smooth bound also to one minus its cutoff product. Its $\mu$-mean is $O(u)$, so the absolute integrated error is $O(u+e^{-bs}u^{-C})$. Taking $u$ exponentially small with a small exponent gives (22). We used $\mu(w_E)=0$. The BV extension holds as in (21).

For clarity about the smoothness needed on the integration curves, (21) tests **past** densities on a decreasing curve, whereas (22) tests **future** observations on an increasing one. The proofs do not apply (22) with a uniform constant to the full past density. That uniformity is the issue in the comparable range.

We detail how large the weights in these bounds can be. Recompute $H'_{j,d}$ using only $\min(m,j)$ earlier and $\min(m,d)$ later flights in addition to the special one. This changes it by $O(\rho^m)$ uniformly by (12), including on a skipped tangency, since all the recorded impacts are regular there. For any $p$ prescribed neighboring ordinary steps in total, two variation bounds suffice.
* The restricted $H'$ has sup plus variation at most $C^{p+1}$ on the graphs, when the window contains at most $p$ ordinary steps. One can use either departure or arrival arclength as parameter.
* The same bound applies to $h_p$ from $p$ past steps, to $w_E$ evaluated on a specified leg among $p$ steps, and to the smooth geometric factors below.

Indeed split into the at most $C^{p+1}$ intervals from §5. Each coordinate along the finite itinerary has bounded variation there by monotonicity. On each leg use local lifts with bounded differences for all geometric functions. Their derivatives in the endpoint positions are bounded, with no grazing denominators. The partial field derivatives of $R$ and the clearance have the same property. The variation of an inverse matrix in (12) is bounded by the variation of $A$ times a fixed constant in row norm, by the two-inverse identity and (12). Thus the variation of the restricted solution is at most polynomial in $p$ per interval, and (4) costs at most an exponential. Adding jumps costs at most another exponential. Graph splitting for past and future together just uses the union of the cuts. Undefined exceptional values can be assigned one-sided limits. For the conversion to arrival coordinates use
$$
 d\lambda_E=\frac{b}{Z\,|H_\varphi|\,(a_t-a)}\,c(y)\,dr_y .            \tag{23}
$$
The prefactor is bounded with bounded variation on each initial graph piece by separation, (16) and smooth dependence on both endpoints and contact. In departure coordinates the prefactor of $c(x)\,dr$ is already regular. Smooth partitions within the finite graph rectangles may equally be used.

Now suppose $j\ge K(d+1)$. Choose $m=\lfloor\eta j\rfloor$. Truncating $H'$ costs $C\rho^m$ by §5, using $h_j+h_{j-1}$ to dominate the absolute difference. Apply (21) with the other factors, costing $C^{m+d+1}e^{-bj}$. First choose $\eta$ small then $K$ large to get exponential decay. If $d\ge K(j+1)$, choose $m=\lfloor\eta d\rfloor$, truncate with the same error bound, and transfer to arrival coordinates by (23). The terminal observable is $w_E\circ T^{d-1}$ there. Equation (22) costs at most $C^{j+m+1}e^{-b(d-1)}$. This proves (20), enlarging constants for bounded indices.

## 9. Summing and the open condition

By the quotient rule, (17), §6 and §7,
$$
 DJ_N=B_*+\sum_{j+d=N-1}Q_{j,d}+O(e^{-bN}),\qquad
 B_*=\frac{B_\infty(\Delta)-J B_\infty(\tau)}{\bar\tau}.
$$
Replacing the quotient and centering coefficients by their limits costs only $O(Ne^{-bN})$, absorbed by reducing $b$. For each $d$ telescope from $Q_{0,d}$ up to $Q_{N-1-d,d}$. Let
$$
 R_{j,d}=Q_{j,d}-Q_{j-1,d}-P_{j,d}\quad(j\ge1).
$$
By (20), $|R_{j,d}|\le C e^{-b'(j+d)}$ everywhere. Indeed for $d\ge K(j+1)$ use the first line on all three terms, elsewhere use the last. The same exponential bound holds for $P$ outside the retained range and for $Q_{0,d}$. Set
$$
 U=B_*+\sum_{d\ge0}Q_{0,d}+\sum_{j\ge1,d\ge0}R_{j,d}
       +\sum_{\substack{j\ge1,d\ge0\\ j\ge K(d+1)\ \mathrm{or}\ d\ge K(j+1)}}P_{j,d}.
$$
The sums converge uniformly to continuous functions. Their omitted tails at $j+d\ge N$ are exponentially small. This proves (2), including the linear bound on $\mathcal P_N$ by $|DJ_N|\le CN$.

**Exact criterion.** Fix an interior field $E$ and choose $N(h)=\lceil 2 b^{-1}\log(1/h)\rceil+1$ with $b$ from (2). The requested Fréchet derivative exists if and only if there is a matrix $M$ such that
$$
 \lim_{h\downarrow0}\ \sup_{|u|=1}
 \left|\int_0^1\mathcal P_{N(h)}(E+thu)u\,dt-Mu\right|=0.            \tag{24}
$$
In that event $D(E)=U(E)+M$. This follows by integrating (2) on the segment and using $e^{-bN(h)}/h\to0$ and continuity of $U$. For longitudinal response take both signs of the prescribed direction and project onto the fixed axis. At zero, (18) bounds the integral by $ChN(h)^2$, so the obstruction disappears as expected from the established Ohm law.

**Remaining gap.** At nonzero $E$ the old-flight density increment in (18) is not zero. When both indices are large and comparable, each trace estimate can cost an exponentially growing variation in the other index. The argument proves neither convergence in (24) nor a failure of that convergence. It gives no sharpness assertion for (1), no almost-everywhere differentiability claim and no estimate for infinite horizon or flat points.

## 10. A two-field estimate near equilibrium

The same finite-history argument gives a stronger comparison for secants near zero. This also provides an independent identification of $U(0)$. Write $T=T_E$ and $\Delta=\Delta_E$ inside the following field-dependent expressions. Define $p(z)=\int_0^1 e^{-sz}\,ds$ and
$$
 M_n(E)=\int (\Delta\circ T^n)\otimes\Delta\,p(E\cdot\Delta)\,dm,
 \qquad A_N(E)=\tfrac12 M_0(E)+\sum_{n=1}^{N-1}M_n(E).
$$
The identity $\Delta\circ IT=-\Delta$ and (4) give $2m(\Delta)=m((1-J_mT)\Delta)$. For $n\ge1$,
$$
 a_{n+1}(\Delta)-a_n(\Delta)
   =m((1-J_mT)(\Delta\circ T^n))=M_n(E)E .
$$
This is a finite form of the Kawasaki identity, and $a_N(\Delta)=A_N(E)E$ exactly. The proof of (17) applies unchanged to the product of the first and last leg functions in $M_n$. Each factor has uniformly bounded derivative at fixed history endpoints by §4. Thus $\|DM_n\|\le C(n+1)$ and $\|DA_N\|\le CN^2$.

At zero, $m$ is invariant and $m(\Delta_0)=0$. Consequently $\|M_n(0)\|\le Ce^{-bn}$ by (5). Explicitly, replace both displacements by the one-leg smooth approximations of §6. The errors including their means are $O(u)$ by invariance and (9), and (5) bounds the centered smooth correlation by $Cu^{-C}\theta^n$. Choose $u$ exponentially small as before. Hence $A=\lim_N A_N(0)$ exists with an exponential tail.

Set $R=|F|+|E|$. Use $N$ of order $1+\log(1/h)$ large enough that both exponential tails, for $A_N(0)$ and for (3), are at most $Ch^2$. Then
$$
\begin{aligned}
 |\bar\Delta(F)-\bar\Delta(E)-A(F-E)|
 &\le Ch^2+\|A_N(F)-A\|h+\|A_N(F)-A_N(E)\|\,|E|\\
 &\le C R h (1+\log(1/h))^2 .
\end{aligned}
$$
Here $R\ge h$. Taking $E=0$ gives $|\bar\Delta(F)|\le C|F|$. Apply the modulus of §6 also to $1/\bar\tau$ using $\bar\tau\ge l$. In the quotient difference, the extra terms are bounded by $C h R(1+\log(1/h))$ because $s(1+\log(1/s))$ increases for $0<s<1$ and $|F|\le R$ (shrink the ball to $R<1$). This proves
$$
 |J(F)-J(E)-A(F-E)/\bar\tau(0)|
       \le C R h(1+\log(1/h))^2.                                     \tag{25}
$$
In particular $A/\bar\tau(0)=D(0)=U(0)$. The coefficient is the usual equilibrium Green–Kubo tensor. The quantitative comparison for **two** fields uses the derivative bound for the finite-history products. At fixed nonzero field the factor $R$ no longer tends to zero and (1) is the better asymptotic upper bound.

## 11. A consequence for changes of itinerary

Let $\mathcal L_{E,p}$ be the law under $\mu_E$ of the lifted obstacle labels in a block of $p$ flights, specifying the obstacle types and the relative lattice shifts of their chosen copies. No fundamental-cell cuts in orbit coordinates are needed. Then
$$
 \|\mathcal L_{F,p}-\mathcal L_{E,p}\|_{\rm TV}
 \le C h(p+1+\log(1/h)),\qquad p\ge1 .
$$
Indeed fix any event in these words. For the last $p$ flights in an ordinary $N$-flight history from $m$, its indicator is locally constant on each sheet, including under field variation. The cutoff proof of (17) therefore applies with zero interior observable derivative. On the miss side take the word of the extended chord. The bound $CN$ on the derivative is independent of the event, even if some of the words occur only at one of the two fields.

To pass to the stationary law take $k=p+\lceil\log(1/h)\rceil+2$. Approximate the indicator at the start of its block by the cutoff product in (19) times the indicator with window parameter $k$. Choose $D$ so the discarded probability is at most $Ch$ by (9),(10). This bound holds also under $\mu$ by testing the smooth complement of the product as in §6. The test has norm at most $e^{Ck}$ by the same proof as (19), uniformly over all events. Thus (5) gives error $O(h)$ at either field if $N-p$ is a sufficiently large constant times $k$, rounded up. Integrate the derivative bound and take the supremum over events. This argument controls the combined effect of changes in finite words without counting them one by one.

## 12. Scope of the arithmetic checks

The companion program checks the endpoint algebra against direct elimination, the density and logarithmic derivative, the cancellation in (23), and the finite triangular telescoping used in §9. It exercises a genuine axial orbit family and gives a rational certificate for a table satisfying the geometric hypothesis. The estimates for all histories, the cited dynamical theorems and the limiting arguments are mathematical parts of this proof, outside the scope of these finite checks.


**Concrete checks.** In the unit square torus take disks of radius $2/5$ at the integer points and $13/50$ at their translates by $(1/2,1/2)$. They are disjoint by the nearest-center distances $1$ and $1/\sqrt2$. Lines of irrational slope are dense modulo the lattice by the elementary irrational rotation theorem. In a primitive integer direction $(a,b)$ the perpendicular projections of the integer centers have spacing $1/\sqrt{a^2+b^2}$ by Bézout's identity. For a nonaxial direction this is at most $1/\sqrt2<4/5$, so a ray hits a large disk interior (the pattern repeats). In the axial directions the half-spaced rows cover since $2/5+13/50>1/2$. A finite subcover in initial position and direction gives the uniform horizon.

The horizontal normal orbit on the gap of length $1/5$ between neighboring large disks persists for horizontal field. At $|E_x|\le 1/100$ the two scale ratios in either direction are between $5-1/100$ and $5+1/100$ by $1+x\le e^x\le(1-x)^{-1}$ for $0\le x<1$. Also $k\ge5/2-1/100$. The column norm in (12) is thus bounded by $167/250$ for histories of arbitrary length on this orbit.

The horizontal flight at height $19/25$ from abscissa $8/25$ to $17/25$ grazes the small disk from above at its midpoint, with endpoint cosines $4/5$. Write $t=9/50$ for the half-length and $s=1/100$ for the horizontal field. For fixed endpoints, the derivative $Y$ of the path height with respect to the vertical field obeys $Y''+sY'=1$ in horizontal distance, $Y(0)=Y(2t)=0$, by linearizing the angle equation. The height at the minimum has derivative $Y(t)=-(t/s)\tanh(st/2)$. Varying only the departure angle instead gives $H_\varphi=(1-e^{-st})/s$ from the homogeneous equation with initial slope one. Thus the unnormalized clearance contribution $c H'/|H_\varphi|$ for vertical field variation is $-ct e^{st}/(1+e^{st})$. This is a local integrand before centering and before the factor $1/Z$. The calculation supplies no lower bound on a derivative of the steady current. The field used for this geometric test need not be below the unspecified spectral threshold.

For the matrix tests, independent rational first-order jets are used to allow nonsymmetric weights and very small positive cosines. The program propagates angular variations directly, and independently computes the inverse and determinant by rational elimination. The tests of the finite Kawasaki identity in §10 use reversible cyclic permutations with nonconstant reference weights $2^{u_i}$ and displacement component $u_i-u_{i+1}$ in field $(\log 2,0)$. These cycles check only the algebra of the Jacobian and the half weight at zero lag.

