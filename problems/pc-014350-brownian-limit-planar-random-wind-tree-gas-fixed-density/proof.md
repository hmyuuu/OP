# Hidden periodic orbits and escape bounds for a planar wind-tree gas

**Partial Result for [Physics Commons PC-14350](https://openrsi.foundation/openrsi-physics/commons/p/PC-014350/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Consider closed axis-parallel squares of side one. A change of length and time units handles any common side length. Use the sup norm for separation. Fix $d>1$ and require distances between centers to exceed $d$, giving a uniform gap $g=d-1$. Write $F$ for the event that the origin is free, and suppose $\mathbb P(F)>0$. Unless otherwise indicated, path probabilities condition on $F$. The starting velocity is fixed, of unit length, with both components nonzero. Let

$$
 M_T=\sup_{0\le t\le T}\|X(t)-X(0)\|_\infty,\qquad
 \tau_R=\inf\{t:\|X(t)-X(0)\|_\infty\ge R\}.
$$

A strip of width parameter $r$ consists of points at Euclidean distance at most $r$ from an entire line. For $\lambda>0$ let $P_0$ be the gas obtained from a homogeneous Poisson process of intensity $\lambda$ by keeping just those points with no other point at sup distance at most $d$ (Matérn type I with square exclusion region).

In Theorems 1 and 3 the law may depend on the chosen velocity. In §§1–8, $\mathbb P$ denotes the unconditioned obstacle law. We use $\mathbb P(\cdot\mid F)$ for the free-start law.

**Theorem 1 (indistinguishability on strips).** Fix an integer $k\ge1$, $0\le r<\infty$ and the velocity. There is a stationary, ergodic, finite-range dependent gas $P_*$ with the prescribed gap such that

* on **every** deterministic union of at most $k$ strips of width parameter $r$, the entire restricted center process has the same law as under $P_0$,
* for some finite $R$ and some $p>0$, the origin trajectory is periodic with $M_\infty<R$ with probability at least $p$.

In particular the requested annealed invariance principle fails, even along subsequences. The dependence range has an upper bound independent of $k,r,\lambda$. Each choice of $k,r$ can require a different law. The common intensity is $\lambda\exp(-4d^2\lambda)$. The construction can target any given countable set of velocities bounded away from the axes simultaneously, with the probability allowed to depend on the velocity.

**Theorem 2 (escape).** For any stationary gas as above, at most countably many absolute slopes can have positive probability of bounded forward motion. For each fixed velocity, if all local ordered factorial moment measures give zero mass to proper affine hyperplanes, then $M_\infty=\infty$ almost surely. This includes $P_0$. If on every bounded window the measures have $L^p$ densities for some $p>1$ (possibly depending on the window and order), then for each fixed $R>0$

$$
 \mathbb P(\tau_R>T\mid F)\le C_R(1+T)^{-\gamma_R}
 \quad\text{for some }\gamma_R>0.
$$

Explicit scales and exponents are given in §4. No arithmetic assumption on the direction is needed. In particular for $P_0$, almost surely for all sufficiently large $T$,

$$
 M_T\ \ge\ c\sqrt{\log\log T\,/\,\log\log\log T}
$$

with a deterministic $c>0$. This very weak lower bound concerns the running maximum. Yet for this same reference gas and every sufficiently large fixed $R$,

$$
 \mathbb P_{0}(\tau_R>T\mid F)\ \ge\ c_R/T \qquad (T\text{ large}).
$$

Thus even in the reference gas the first exit is almost surely finite with **infinite mean**. The lower bound is proved in §8.

**Theorem 3 (sharpness of the density distinction).** Given any positive function $b(T)\to0$, one can instead construct a gas $P_b$ with the same strip, separation, intensity and dependence conclusions as in Theorem 1 and with absolutely continuous factorial moment measures of **every** order. For a fixed finite $R$,

$$
 \mathbb P_{b}(\tau_R>T\mid F)\longrightarrow0,\qquad
 \mathbb P_{b}(\tau_R>T\mid F)\ge b(T)
 \quad\text{for all sufficiently large }T.
$$

One may even require local equivalence of the unconditioned center laws of $P_b$ and $P_0$ on every bounded set. Here equivalence means mutual absolute continuity.

**Theorem 4 (temporal mixing obstruction).** Consider the record of displacements within successive time blocks of a fixed length, with the position reset to zero at each block start. In $P_0$, for some block length, even a binary function of each such record has strong mixing coefficients bounded **below** by $c/(j\log j)$ at every sufficiently large integer lag $j$. For the full block records the lower bound improves to $c/j$. In particular neither series is summable. Among the locally equivalent examples of Theorem 3, the lower bound can instead decay arbitrarily slowly. These conclusions hold with the prescribed initial sign pair and also if the four sign pairs are randomized uniformly. Section 9 defines the coefficients precisely.

**Corollary (the first $k$ flights).** With $r\ge1$, even the joint law of the first $k$ free flights, including durations, collision points, hit centers and outgoing velocities, agrees exactly with $P_0$ for both constructions. This comparison holds for any fixed nonaxial probe direction, whether or not targeted. For a line of flight, round its signed normal offset to the nearest multiple of $1/4$ with deterministic ties. Every center that could be hit lies within $\sqrt{2}/2+1/8<1$ of the rounded line. The first strip also detects $F$. The choice of each later strip is a measurable function of earlier observations. Only countably many strips are possible, because the list of directions has four elements. For each fixed sequence of up to $k$ choices, the event of making those choices and any measurable test of the resulting record are determined by the restriction to their union. Partitioning over the sequences gives equality, also after conditioning on $F$. One can include a stop symbol for escape. In fact almost surely there is no infinite free flight in any of the four directions. To see this, use countably many parallel test lines at offsets in $\tfrac14\mathbb Z$. On each line, sample small discs of radius $1/8$ centered at widely spaced points extending to both infinities. Occupancies are independent with a common positive probability by finite dependence and intensity. Infinitely many occupied discs in each direction ensure that even a parallel ray shifted by $1/8$ must meet a square, since that square contains a disc of radius $1/2$.

In particular no finite list of correlation orders, even augmented by these full strip laws and a common bound on the dependence range, can distinguish permanent trapping from almost sure unboundedness in this class. Indeed the strip conclusion gives equality of factorial measures up to order $k$ for $r>0$, by covering products of small boxes. It also gives agreement for any prescribed finite observation horizon by taking $r$ large enough to contain the reachable ball enlarged for obstacle radii. These are statements about distributions, with no claim of a coupling agreeing on every strip at once.

For Theorem 1, take the closed ball of radius $\epsilon$ about the zero path in the uniform sup norm. For all large $T$ this ball has scaled path probability at least $p$. Any weak subsequential limit assigns it mass at least $p$, hence has an atom of mass at least $p$ at the zero path. Even endpoint convergence to a nonsingular Gaussian fails by the same argument. In Theorem 3 the lower bound for confinement tends to zero, so this contradiction no longer follows.

## 2. Finite scattering

Write $u=|v_x|,\ w=|v_y|,\ \nu=\min(u,w)$. Work in coordinates

$$
 (\xi,\eta)=(x/u,y/w),\quad \alpha=1/u,\quad\beta=1/w .
$$

The squares become rectangles of widths $\alpha,\beta$, velocities become $(s,t)\in\{\pm1\}^2$, and elapsed time is unchanged. Denote a scaled center by $(a_j,b_j)$. On a straight flight use

$$
 q=s\xi-t\eta .
$$

Reflection on a vertical or horizontal face respectively changes $q$ by

$$
 -2s a_j+\alpha,\qquad 2t b_j-\beta,                         \tag{1}
$$

using the signs before impact. A convex obstacle cannot be hit again immediately. Successive impacts are separated by at least $g$ units of time. A path meeting a corner is terminated. For any locally finite table the set of starting points meeting a corner in either time direction is area null, by unfolding each finite word into a line condition. Stationarity and spatial averaging transfer this null statement to the fixed free origin. Boundary starts are null by the same argument.

Take a finite table of $n\ge1$ obstacles. For each of the four input signs parameterize rays from infinity by $q$. Call an input singular if it hits a corner after finitely many ordinary collisions. There are at most $12n$ such inputs **in total**. Each terminal corner with its incoming signs has at most one backward regular history out to infinity. For each sign pair only three corners per rectangle can be first contacts on a flight.

**Finite beam lemma.** For a fixed pair of input signs the complementary intervals of the singular inputs each have a single finite regular scattering word, constant on the whole interval. A word of length $h>0$ on an interval of length $\ell$ satisfies

$$
                         h\ell\le 4n(\alpha+\beta).           \tag{2}
$$

Each finite endpoint of such an interval, also for a zero-length word, hits a corner after at most $h$ ordinary collisions.

To prove this, at an ordinary incoming impact use the face, signs and $q$ as coordinates. The total length of this disjoint union of intervals is $4n(\alpha+\beta)$, counting two signs of the tangential velocity per face. For each collision index, on each itinerary, the input map into this space is translation in $q$ by (1). The images over all indices and inputs are disjoint up to endpoints, since the backward history to infinity uniquely determines the input and the index. Thus the integral of the number of regular impacts over all inputs is at most this total length. In particular infinitely colliding regular inputs are null, and (2) holds on every interval of constant word.

Finite regular escape is open with locally constant word, as can be checked by following the ray through a box strictly enclosing the table and out through its exterior. At a finite endpoint of a maximal such interval, if the limiting input has no corner through the first $h+1$ contacts, it either escapes regularly with at most $h$ collisions or has at least $h+1$ ordinary contacts. The first case gives a neighborhood of constancy, the second persists under small perturbations. Both are impossible. Hence the endpoint is singular with the stated bound. The open intervals cover almost all inputs and their endpoints belong to a finite set. This proves the lemma, including the absence of residual infinite regular inputs from infinity. The two tails have zero collisions.

Call a positive-time path from a corner to a corner, regular in between, a connection. It may begin and end at the same corner. We next show that **without connections, all regular interior trajectories in the finite table escape**, with collision count at most the maximum $H_*$ of the scattering word lengths over all signs.

For fixed interior signs let $E$ be the open set of free starting points that escape regularly in at least one time direction. Scattering trajectories regular to both infinities are dense in $E$. Indeed, if one direction reaches infinity regularly this persists in a neighborhood. Varying the start there varies the corresponding infinity intercept by a nonconstant affine function, using time reversal if needed. Avoid the finitely many singular inputs and apply the lemma.

If a point is a limit of these two-sided scattering points, at least one direction from it has no corner, since two corner hits would give a connection. In that direction $H_*+1$ ordinary collisions would persist on nearby paths, which is impossible. Hence it escapes in that direction and lies in $E$. Thus $E$ is also relatively closed. The free interior is path connected, since a polygonal path can detour around finitely many disjoint slightly enlarged rectangles. As $E$ is nonempty it is the whole interior. Density and persistence again bound the number of collisions in any corner-free forward path by $H_*$. The empty table has the same conclusion with $H_*=0$.

## 3. The affine conditions and the close-ray estimate

For a flight word from a point $A$ to a point $B$, write

$$
 D_x=s_f B_\xi-s_0 A_\xi+2\sum_V s a_j-n_V\alpha,\qquad
 D_y=t_f B_\eta-t_0 A_\eta+2\sum_H t b_j-n_H\beta .            \tag{3}
$$

The sums use incoming signs and $n_V,n_H$ count the two types of reflection. Along a genuine trajectory both expressions equal elapsed time by telescoping the signed displacements. For corners $A,B$, $2(D_x-D_y)$ is an integer linear combination of all the scaled center coordinates and $\alpha,\beta$. For a connection its vector of center coefficients is nonzero. Otherwise the center terms vanish separately in each coordinate. A coordinate with at least one reflection then has displacement at most zero, since the two endpoint offsets contribute at most one side length. With no reflections, zero coefficients require both endpoints on the same rectangle, impossible for a positive straight free flight with nonzero components.

Consequently each connection imposes a proper affine equality in physical centers for a fixed velocity. For a fixed table it also specifies just one possible absolute slope per word, since the two physical unsigned accumulated coordinate lengths $uD_x,wD_y$ are strictly positive and independent of speed for the specified faces and corners. Their ratio $wD_y/(uD_x)$ has to equal $w/u$. For random placements, on every bounded window there are finitely many centers. Order them measurably. For each word and corner choice take the ratio of the two physical lengths when positive. Its subprobability law has countably many atoms. Taking a countable union over words, sizes and integer windows gives the exceptional slope assertion, once we localize as in §4.

Here is a quantitative fact needed to avoid any Diophantine condition on $\alpha/\beta$.

**Close-ray lemma.** Suppose two distinct singular inputs of the same signs, each with at most $H$ ordinary collisions, differ in intercept by $\delta<\min(1,g)/4$. Then some integer form in the scaled center coordinates and $\alpha,\beta$ has

* coefficients bounded in absolute value by $8H+8$, with at least one nonzero center coefficient,
* absolute value at most $2\delta$.

A direct subtraction of the two input expressions could lose all the center coefficients. Instead follow the closed interval of inputs through their common regular prefix, stopping on the first leg for which the next contact is not one common ordinary face throughout the interval. Such a leg exists because the endpoint rays terminate. The interval of current intercepts still has length $\delta$. On this leg some member makes a first contact at a corner $C$. In fact away from first corner contacts the next label, including escape, is locally constant. The previous launch, if present, is on one common open outgoing face.

In signed coordinates $(s\xi,t\eta)$, a rectangle with lower coordinates $a,b$ has visible corner intercepts

$$
 a-b-\beta,\quad a-b,\quad a+\alpha-b .
$$

If the current interval contains visible corner projections of two different rectangles, twice their difference already works. On the same rectangle their gaps are at least one. We can therefore assume the only visible corner projection in the interval is that of $C$. Choose an endpoint ray of current intercept $q'\ne q_C$. This ray must have an ordinary collision on the current leg. It cannot escape, since it is singular, and it cannot itself hit a corner here.

Let $r_1$ be the first signed horizontal coordinate of this ordinary contact, and $r_C=s C_\xi$. We claim $r_1\ge r_C-\delta$. For a rectangle intersected by the line of intercept $q$, the entry coordinate on the full line is

$$
                          \max(a,b+q).
$$

It is 1-Lipschitz on the projection interval. If the contact is on the rectangle of $C$, this proves the claim. Any other contacted rectangle intersects lines throughout the band, since neither silhouette endpoint is in it. It remains ahead of the launch throughout, as the launch varies continuously and stays on a disjoint previous obstacle, which itself cannot be the next obstacle. For launch from infinity this is automatic. Its entry on the line of $C$ is therefore at or after $r_C$. This proves the claim in both cases.

On the endpoint ray's line take the virtual start at signed horizontal coordinate $r_C$, with signed vertical coordinate $r_C-q'$. The first signed time to the contact may be negative but is at least $-\delta$. The rest of the word to the terminal corner $B$ takes at least $g$, since there is at least one ordinary collision. Telescoping (3) from the virtual start gives equal values at least $g-\delta$. Replacing the virtual start by $C$ changes only $D_y$, by at most $\delta$. Thus both values are positive and $|D_x-D_y|\le\delta$. At least one coordinate reflected, so the same sign argument as for a connection forces a nonzero center coefficient. Twice the difference has the asserted coefficient bound by (3). This proves the lemma.

## 4. From finite scattering to a random flight

For $\tau_R$ use only the centers in $Q=[-R-1,R+1]^2$. Before exit the dynamics agree exactly. Use a deterministic packing bound $N\ge1$ for their number, for instance $N=\lceil(2R+3)^2\rceil$ by disjoint unit squares. The ordered factorial moment measure of order $n$ integrates a function by taking the expected sum over ordered distinct $n$-tuples. Hyperplane nullity excludes all the connections of §3 by such a sum and countable union. The finite table then permits at most $H_*$ ordinary collisions, and each part of a straight segment within the box lasts at most $2\sqrt 2 R$. Hence

$$
                         \tau_R\le 2\sqrt 2 R(H_*+1)           \tag{4}
$$

for regular starts. Letting integer $R$ increase proves the qualitative conclusions of Theorem 2, including the countable exceptional set by the ratio argument.

Set

$$
 J=12N,\qquad D=2N+2,\qquad W=4N(\alpha+\beta),\qquad
 B>\max(2,4JW/\min(1,g)).
$$

For integer $B$ put

$$
 H_0=0,\quad H_{i+1}=B(H_i+1)^D,\quad
 S=1+D+\cdots+D^{J-1}.
$$

Thus $H_J+1\le (2B)^S$. Suppose $H_*>H_J$. In the input signs attaining this maximum, there are at most $J$ intervals with nonempty words, since there are at most $J$ endpoints and both tails have length-zero words. At least one interval has word length exceeding $H_J$. Hence for some $0\le i<J$ no word length lies in $(H_i,H_{i+1}]$.

Take a maximal consecutive block of intervals with lengths of words exceeding $H_{i+1}$, ignoring the singular inputs separating them. Its outer endpoints are distinct and at distance at most

$$
                            \delta_i=JW/H_{i+1}
$$

by (2). Both are adjacent on the outside to words of length at most $H_i$, so they are singular inputs with at most $H_i$ ordinary collisions. The close-ray lemma applies. For a fixed number $1\le n\le N$ of points this gives at most

$$
                       [17(H_i+1)]^D
$$

candidate integer forms, by counting coefficient vectors. Each has a physical center coordinate coefficient of magnitude at least one, so the volume of its slab of absolute value at most $2\delta_i$ in $Q^n$ is at most $4\delta_i(2R+2)^{2n-1}$ by slicing. The union over forms and scales has volume at most

$$
               V_n/B,\qquad V_n=4J^2W\,17^D(2R+2)^{2n-1}.     \tag{5}
$$

This count does not require bounding the number of combinatorial itineraries of length $H_i$.

On this fixed window take a common $p>1$ for orders through $N$, possible by finite volume, with $p=\infty$ allowed. Write $f_n$ for the factorial densities and $\theta=1-1/p$. The probability that the actual $n$ centers realize such a form is bounded by the expected number of ordered tuples in the union. Hölder's inequality and (4) now give

$$
 \mathbb P\{\tau_R>2\sqrt2 R(2B)^S\mid F\}
 \le \frac{\sum_{n=1}^N \|f_n\|_{L^p(Q^n)} V_n^\theta}
          {\mathbb P(F) B^\theta}.                             \tag{6}
$$

Taking the integer part of $(T/(2\sqrt2 R))^{1/S}/2$ for large $T$ gives $\gamma_R=\theta/S$.

For $P_0$, thinning can only decrease the factorial measures of the input Poisson process, whose order $n$ density is $\lambda^n$ by independent Poisson counts on disjoint sets. Thus in (6) the numerator for integer $R\ge2$ is bounded by $\exp(CN\log(N+1))$ with $C$ fixed for the law and direction. Choose $B$ of size $\exp(C'N\log(N+1))$ with $C'$ sufficiently large. The probabilities are summable in $R$. Since $\log S=O(N\log(N+1))$, the time thresholds are bounded above by

$$
                     T_R=\exp\exp(C'' R^2\log(R+1)).
$$

By the first Borel–Cantelli lemma, eventually $M_{T_R}\ge R$. Using $T_R\le T<T_{R+1}$ and monotonicity gives the stated running maximum bound. This proves the upper bounds in Theorem 2.

## 5. A long periodic word with one closing equation

It suffices first to construct for initial signs $(+,+)$. Fix even $m\ge2$ and let $L=32d/\nu$. In scaled coordinates set

$$
 c_i=L i^2/(8m),\quad C_i=(c_i,iL),\qquad
 \Delta_i=c_{i+1}-c_i,\quad 0<\Delta_i<L/4 \quad(0\le i<m).
$$

Use $n=2m+2$ target centers, denoted by $p_j$ in the following **cyclic label order**

$$
                 B,\ R_0,\ldots,R_{m-1},\ U,\ A_{m-1},\ldots,A_0 .
$$

Here $B,U$ are the lower and upper caps and $A_i$ is on the left. Their positions are

$$
\begin{aligned}
 p_B&=(0,-\beta/2), &p_U&=(c_m,mL+\beta/2),\\
 p_{R_i}&=\left((c_i+c_{i+1}+L+\alpha)/2,\ iL+(L+\Delta_i)/2\right),\\
 p_{A_i}&=\left((c_i+c_{i+1}-L-\alpha)/2,\ iL+(L-\Delta_i)/2\right).
\end{aligned}                                                   \tag{7}
$$

Translate the entire template by $-(L/8,L/8)$ so the initial point is the origin. In the geometry below use the original coordinates with the initial point $(L/8,L/8)$. Different rows, including caps, have vertical separation at least $3L/8$ in scaled coordinates. The two centers within a row have horizontal separation $L+\alpha$. Physical sup distances thus exceed $d$ with ample slack. Consecutive labels are at scaled sup distance below $2L$, uniformly in $m$.

The **flight order** differs from label order. Starting at $C_0$ with signs $(+,+)$, reach $C_{i+1}$ from $C_i$ by one bounce in row $i$, on the right for even $i$ and left for odd $i$. For a right bounce the two horizontal travel lengths are $(L+\Delta_i)/2,(L-\Delta_i)/2$, and for a left bounce these lengths reverse. The hit is at the midpoint of the inward face by (7). At $C_m$ the horizontal sign is positive since $m$ is even. Reflect on the upper cap, descend through the rows in reverse order bouncing on the unused side of each row, and reflect at $C_0$. Indeed the descending bounce on the right is reached from $C_{i+1}$ after $(L-\Delta_i)/2$, and on the left after $(L+\Delta_i)/2$. This returns to the starting signs and position in time $2mL$. The specified initial point lies on the first flight.

To check clearance, an arc in a row using the right face stays at $\xi\ge c_i$ and the unused left face lies at most at $c_i-3L/8$. For an arc using the left face, $\xi\le c_{i+1}$ and the unused right face is at least $c_{i+1}+3L/8$. All rectangles from other rows are vertically outside the row by at least $3L/8-\beta/2$, except for a cap at a row endpoint. Each cap is met only at its prescribed turn. In particular a whole flight between successive impacts stays more than two scaled sup units from every rectangle other than its two endpoint obstacles. For a cap in a traversed row that is not an endpoint of this flight, the flight lies at least $3L/8$ vertically from that cap. The first and last parts can be viewed together through the marked initial point.

Define vectors $\ell_{R_i}=(1,0),\ \ell_{A_i}=(-1,0),\ \ell_U=(0,-1),\ \ell_B=(0,1)$. For actual scaled centers $z'_j$ put

$$
                       e=\sum_j\ell_j\cdot(z'_j-p_j).
$$

The sum of the vectors is zero. By (1) the change in the bottom outgoing intercept over a circuit is exactly $-2e$. In particular the period condition has only one scalar equation. Returning to the same bottom face with the same signs and intercept fixes the impact position.

We give explicit tolerances to control small placement errors. Put $\varepsilon=1/(1000n)$ and assume $\|z'_j-p_j\|_\infty<\varepsilon$ for all labels. Assume no other obstacles near the path, for instance none with centers within scaled sup distance $4L$ of the bounding rectangle of the template and initial point. The initial line $\xi=\eta$ extends back to the displaced bottom face with its ideal $q=0$. If a circuit starts with intercept error at most $1/8$, then after any prefix the error is at most $1/8+2n\varepsilon$, by (1). The intended contact on the supporting line has normal coordinate error at most $\varepsilon$ and tangential error at most $1/8+(2n+1)\varepsilon$. Even adding the tangential center error this is less than $1/4$, inside every face. The computed flight times are positive since ideal consecutive contact times differ by at least $3L/8$. Linear interpolation between the computed contacts keeps each segment within one scaled sup unit of its ideal segment, proving clearance by the preceding estimates. At the two endpoint obstacles the outgoing and incoming half-planes ensure no earlier intersection. This verifies the entire prescribed word inductively, including the start on the first segment. Each full circuit lasts more than two time units.

Thus $e=0$ gives exact periodicity. More generally, for $T\ge1$,

$$
                      |e|\le 1/[64(T+2)]                       \tag{8}
$$

keeps the trajectory in a fixed bounded box through time $T$, since at most $\lceil T\rceil+1$ circuit starts need to be controlled, including the initial partial circuit, and the drift per circuit is $2|e|$. The box depends only on the template.

## 6. Why the dependence can be hidden from strips

Put

$$
 K=3+(r+2(d+1))/(\nu L).
$$

Choose an even $m$ sufficiently large that

$$
                     k(2+4K+12\sqrt{mK})<m.                  \tag{9}
$$

Even if each template point is moved within one scaled sup unit of a common translate of its target, the resulting set cannot lie in the sup-$(d+1)$ enlargement, in physical coordinates, of a union of $k$ strips of width parameter $r$.

Indeed, the enlarged strips in scaled coordinates are contained in strips of width parameter $(r+2(d+1))/\nu$, since the scaling has operator norm $1/\nu$. The right centers alone, with this perturbation, are within Euclidean distance $3L$ of the correspondingly translated $C_i$, $0\le i<m$. Dividing by $L$, a covering would cover the samples $(i^2/(8m),i)$ by $k$ strips of parameter $K$. For unit normal $(a,b)$ this requires

$$
                   |a i^2/(8m)+b i-h|\le K
$$

for the samples in a given strip. If $|a|<1/2$, the derivative in $i$ has absolute value greater than $1/2$ on $[0,m]$, giving at most $1+4K$ integers. Otherwise complete the square. The set is contained in at most two intervals of total length at most $2\sqrt{32mK}$, since the permitted squared distance from the vertex ranges over an interval of length at most $32mK$ intersected with the nonnegative axis. Counting integers gives the bound in (9), a contradiction.

## 7. A local rule on Poisson points

Use Poisson seeds of intensity $\lambda$ in physical coordinates. Independently give each seed a uniform label among the $n$ cyclic labels, and an independent uniform number $U_x$ on the circle $\mathbb R/\mathbb Z$. Below $z_x$ denotes its position in scaled coordinates. Use the translated targets $p_j$ from §5. Put $\rho=1/(10n)$. From a seed $x$ of label $j$, draw one arrow to a seed $y$ of the next label if one is available with

$$
           \|(z_y-z_x)-(p_{j+1}-p_j)\|_\infty<\rho.             \tag{10}
$$

Use the closest match, breaking ties by relative coordinates. Otherwise use no arrow. The graph uses only locations and labels. There is no need to decide whether a seed lies in a cycle.

Choose vectors $G_j$ by cumulative sums of the $\ell_j$'s starting with $B$, so $G_j-G_{j-1}=\ell_j$ cyclically and $\|G_j\|_1\le n$. For an arrow $x\to y$ let

$$
 A_x=G_j\cdot\big[(z_x-p_j)-(z_y-p_{j+1})\big],\qquad
 V_x=[U_x-U_y-A_x+Z_x],
                                                                    \tag{11}
$$

where brackets take the representative in $[-1/2,1/2)$. With no arrow use $V_x=[U_x+Z_x]$. For Theorem 1 all $Z_x=0$. For Theorem 3 only seeds of label $B$ receive independent noise $Z_x$, with distribution specified below. Move the seed to

$$
                            z'_x=z_x+\ell_j V_x
$$

in scaled coordinates and return to physical coordinates. Finally apply the same isolated-point thinning at distance $d$ as for $P_0$.

**Locality.** Physical displacement is at most $1/2$ in sup norm. Arrow searches extend less than $3L$ from a seed. The output in any region is determined by marked seeds within physical sup distance $d+1+3L$. Indeed all possible competing seeds before displacement are within $d+1/2$ of the region and their displacement uses only their own arrow searches. Consequently sets at sup distance greater than $2(d+1+3L)$ have independent restrictions. The rule commutes with translations, since (10) and (11) use differences. This gives stationarity and mixing under translations, first for events in bounded windows by independence and then for all events by approximation with such events. In particular it gives ergodicity.

**What a restricted observation sees.** Given the seed locations, labels and noises, on any finite set of vertices containing no complete directed cycle the $V_x$'s are independent uniform circle variables. A vertex with no incoming edge from this set has a fresh uniform $U_x$ occurring in just its own row. Integrate it out and continue on the smaller set. Such a vertex always exists in a finite acyclic directed graph. This argument allows arrows pointing outside the set and many arrows pointing to the same seed.

A directed cycle visits successive labels and contains at least $n$ vertices. A run of $n$ consecutive vertices starting at $B$ follows a translate of the template to within $n\rho<1$ by (10). By §6 the seeds in the physical sup-$(d+1)$ enlargement of any allowed strip union cannot contain a cycle. Hence, conditionally, their displacements have exactly the independent uniform law just proved, also on unbounded unions by finite-dimensional distributions. The observed thinned output depends only on these seeds and displacements. We can therefore replace the displacements for this observation by independent ones on **all** seeds, with the same axis and sign per label.

With that replacement the displaced process is homogeneous Poisson of intensity $\lambda$. For clarity, if $D_x$ is the independent physical displacement with its label averaged out, the Laplace functional at a nonnegative compactly supported test $f$ is

$$
 \exp\left\{-\lambda\int \mathbb E[1-e^{-f(x+D_x)}]\,dx\right\}
       =\exp\left\{-\lambda\int(1-e^{-f(x)})\,dx\right\}.
$$

The first expression follows by conditioning on the Poisson count in a bounding window and using independent uniform locations. Translation invariance of area gives the second. Thinning thus yields exactly $P_0$ on the observation. The same argument before thinning ensures simplicity almost surely, using countably many bounded patches covered by positive-width strips (one may always increase $r$ to at least one in the construction). For $r=0$ choose $m$ with (9) for $r=1$. The intensity formula follows from the probability $e^{-4d^2\lambda}$ of no other Poisson points in the exclusion square about a typical point, or by integrating over one distinguished point in the Poisson count expansion. The free probability is one minus this intensity by stationarity and disjoint unit squares. It is positive.

**A positive-probability cycle.** In a fixed bounded window require exactly one seed of the correct label within scaled sup distance $\delta_0=\varepsilon/(100n)$ of each target and no other seeds throughout the window. Take for the window the bounding rectangle from §5 enlarged by $10L$ in scaled sup norm. This clears the flight, arrow searches and thinning neighborhoods, including displacement from outside the window. In fact physical displacement $1/2$ and exclusion $d$ add at most $(d+1)/\nu<L$ in scaled sup norm. Require also that these $U_x$'s all be within $\varepsilon/100$ of $1/2$. This event $E_0$ has unconditioned probability

$$
 p_0=e^{-\lambda |\mathcal W|}\left(\lambda\,4uw\delta_0^2\,
                 \frac{1}{n}\,\frac{2\varepsilon}{100}\right)^n>0
$$

by independent Poisson counts, labels and marks, with $|\mathcal W|$ the physical area of the enlarged window. It makes exactly the intended cycle on those seeds. For $|Z_B|\le\varepsilon/100$, the bounds $|A_x|\le 2n\delta_0$ and (11) ensure no wrapping and actual target errors below $\varepsilon$. The points survive thinning by (7).

On this event, summing the $A_x$'s around the cycle gives exactly $\sum_j \ell_j\cdot(z_j-p_j)$ by the cyclic difference identity for $G_j$. Since the $U$ differences sum to zero and $\|\ell_j\|_2=1$,

$$
                e=\sum_j\ell_j\cdot(z'_j-p_j)=Z_B.             \tag{12}
$$

For zero noise this proves the single-direction assertion of Theorem 1. The event already implies a free origin, so conditioning cannot decrease this lower bound.

For other velocity signs reflect the template and its scaled axes correspondingly. For a countable family with a common positive lower bound on $\nu$, label seeds first by the targeted direction with strictly positive probabilities summing to one, then by its template label. Use arrows only within the same family member. Use the respective signed scaled coordinates in each rule. The search radii have a common bound, the cycle argument works for every member, and the independent displacement comparison still uses identically distributed physical marks. The event above for any one member still has positive probability, with the corresponding extra label probabilities included. This proves the simultaneous assertion.

## 8. Near resonance and exit-time moments

**The reference gas.** Use (7) with $m=2$ and the same cleared window as in §7. Sample the unmodified Poisson process in physical coordinates. Require one point in each scaled sup-$\varepsilon$ target box and none elsewhere in the window. The probability is a fixed positive constant. Conditional on this, the scaled errors are independent uniforms on these boxes, and all the chosen points survive thinning. Keep every scalar error except the vertical error of the bottom point within $\varepsilon/(4n)$, at another fixed positive cost. The sum of the other terms in $e$ then has absolute value below $\varepsilon/4$. The remaining scalar error is uniform on $(-\varepsilon,\varepsilon)$ with coefficient $+1$ in $e$. For $a(T)=1/[64(T+2)]<\varepsilon/2$, condition (8) has conditional probability $a(T)/\varepsilon$. This proves the claimed lower bound in Theorem 2 for any $R$ enclosing the confinement box strictly. The starts used here are free, and integrating the lower bound gives infinite mean. Equation (6) still gives some finite positive moment. This calculation also applies after reflection to change the initial signs.

**Removing exact resonances.**

Give the bottom labels independent absolutely continuous circle noise with a positive uniform component. For any fixed finite set of seeds, conditional on all locations and labels, the joint law of its $V_x$'s is now equivalent to product uniform measure. To see this, integrate off the vertices with no incoming edge from the set as in §7. The remaining graph consists of disjoint cycles, since outdegree is at most one. On a cycle all but one row have independent uniform values even given all noises, and the missing row is determined modulo one by their sum and the sum of the noises minus the corrections. That sum of noises minus the corrections has a density bounded below by a positive constant on the circle because each cycle includes a bottom label. Distinct remaining cycles use disjoint independent marks. This proves equivalence, including when a cycle visits multiple bottom labels.

In any bounded output window there are only finitely many relevant seeds before displacement, contained in a fixed enlarged window. Conditional equivalence for their displacements, integrated over locations and labels, implies equivalence of the observed thinned laws to the independent-displacement comparison, hence to $P_0$. Therefore all local factorial measures are absolutely continuous, since null sets for ordered tuples remain null under equivalent configuration laws. Theorem 2 gives almost sure escape.

With $a(T)=1/[64(T+2)]$ as above, choose increasing $T_j\to\infty$, $j\ge1$, with $a(T_1)<\varepsilon/100$ and

$$
                   \sup_{T\ge T_j} b(T)\le p_0\,2^{-j}.
$$

Use half uniform circle noise and for each $j\ge1$ add mass $2^{-j-1}$ uniformly distributed on $(0,a(T_{j+1}))$. These weights sum to one including the uniform part. For $T_j\le T<T_{j+1}$, the components with indices at least $j$ give probability at least $2^{-j}$ of noise within (8). Use this at the designated bottom of $E_0$, independently of that event. Equations (8) and (12) give the required lower bound after fixing $R$ strictly larger than the confinement box radius. This proves Theorem 3.

**Intermediate integrability.** For $1<p<\infty$ write $\theta=1-1/p$. For any $\theta<\kappa<1$ we can keep local $L^p$ factorial densities of every order while attaining a lower bound $cT^{-\kappa}$ in a fixed box. Use the same scheme with half uniform noise and half a density proportional to $z^{\kappa-1}$ on $(0,\varepsilon/100)$. The lower bound follows from $E_0$ and (8), (12). The noise density $f$ has finite $L^p$ norm $C$. To see that integrability survives observation, fix a bounded window and an enlargement containing all seeds that might be displaced into it or affect its thinning. Given locations and labels, let $N'$ count these seeds in the enlargement. The conditional displacement likelihood relative to independent circle marks has $L^p$ norm at most $C^{N'}$. Indeed each cycle contributes one shifted density of a sum of independent noises, of norm at most $C$ by averaging translations, and the other rows integrate as uniform marks. The joint likelihood with locations and labels included therefore has finite $p$-moment by the Poisson exponential moment of $N'$. Its conditional expectation given the output in the window is the likelihood $L'$ of that output relative to the reference law and remains in $L^p$ by Jensen's inequality. For a bounded test $\varphi$ on ordered $j$-tuples, the expectation of $L'\sum_{\ne}|\varphi|$ under the reference law is bounded by

$$
 \|L'\|_p\, M^{1/p}
 \left(\lambda^j\int |\varphi|^{p/(p-1)}\right)^{(p-1)/p},
$$

by Hölder on the joint measure of configurations and tuples. Here $M$ is a deterministic packing bound on the number of ordered tuples in the window. Duality gives $L^p$ factorial densities. This shows a limitation on possible improvements of the exponent in (6), without claiming its optimality.

**Implications for convergence rates.** In Theorem 3 the lower bound can be chosen $1/\log(2+T)$, forcing all positive moments of this particular exit time to diverge. There is also no rate tending to zero that bounds the distance to a nonsingular Brownian law in the bounded Lipschitz metric for every gas in this class, even with law-dependent constants and covariance. In detail, for a putative rate $h(T)\to0$ choose $b(T)=\max(h(T)^{1/4},T^{-1/8})$ for nonnegative $h$. The test $f_T(\omega)=(b(T)-\|\omega\|_\infty)_+/2$ has sup norm plus Lipschitz constant at most one eventually. Its scaled-path expectation is at least $b(T)^2/4$ for large $T$, since $R/\sqrt T\le b(T)/2$. For any fixed nonsingular Brownian covariance its expectation is $O(b(T)^3)$ by the bounded two-dimensional endpoint density. This gives a discrepancy larger than any constant times $h(T)$ eventually. It does not exclude qualitative convergence for $P_b$.

## 9. Spatial independence and temporal dependence

We first record why the uniform sign law is stationary for the increment process. Let $\mu$ sample the environment conditioned on $F$ and the four signs equally. The state observed at time $t$ is the environment shifted by minus the particle position, together with the current velocity. For a fixed table the map from initial position and signs to final position and signs preserves area times counting measure. Indeed off a null set of corner hits and endpoint impacts it partitions into countably many word pieces. On each piece the position map at fixed time is an isometry by unfolding. Time reversal gives the inverse almost everywhere. The same null statements apply at a fixed origin by stationarity.

For a bounded test of this observed state, integrate over free starts in a square $[-A,A]^2$, sum the signs, take expectation, and divide by $4(2A)^2\mathbb P(F)$. By translation invariance this equals its expectation at time $t$ from $\mu$. Change variables to the final state using area preservation. The transported domain contains all free states over $[-A+t,A-t]^2$ and lies over $[-A-t,A+t]^2$ up to null sets, for $A>t$, by unit speed in both directions. Replacing it by the original domain thus costs $O(t/A)$ for fixed $t$. Letting $A\to\infty$ proves invariance. The fixed initial signs have law dominated by $4\mu$, a domination also valid for later states.

Fix a confinement radius $R$ giving the lower bound in §8. By Theorem 2 in either $P_0$ or $P_b$, the probability under $\mu$ of staying within sup distance $2R$ of the start up to time $D_0$ tends to zero with $D_0$. Choose a fixed $D_0\ge1$ making it at most $1/8$. Define the binary process indexed by $i=0,1,\ldots$

$$
 Y_i=\mathbf{1}\left\{\sup_{0\le s\le D_0}
 \|X(iD_0+s)-X(iD_0)\|_\infty\le 2R\right\}.
$$

Every single probability of $Y_i=1$ is at most $1/2$ by the preceding domination. This process is stationary for uniform signs. For either initialization use

$$
 \alpha_Y(j)=\sup_{i\ge0}\ \sup_{A\in\sigma(Y_0,\ldots,Y_i),\,B\in\sigma(Y_{i+j},Y_{i+j+1},\ldots)}
          |\mathbb P(A\cap B)-\mathbb P(A)\mathbb P(B)| ,
$$

where the probabilities here use the chosen free-start law.

Test the variables with indices $0,j,\ldots,(m-1)j$. If $p_m$ is the probability they are all one, then $p_1\le1/2$ and

$$
 p_{m+1}\le p_m/2+\alpha_Y(j),\qquad
 \mathbb P(\tau_R>mjD_0)\le p_m\le 2^{-m}+2\alpha_Y(j).        \tag{13}
$$

Indeed global confinement forces every sampled block to stay within $2R$ of its own start. For $P_0$ the confinement probability is at least $c/(mjD_0)$ for large $j$, decreasing $c$ if needed for randomized signs. Take $m=\lceil 2\log_2 j\rceil$. The $2^{-m}$ term is negligible, giving the claimed nonsummable bound. The same conclusion holds for the full block records by inclusion of the binary event fields. The proof only uses a single future block in each mixing test.

For the full records $W_i=(X(iD_0+s)-X(iD_0))_{0\le s\le D_0}$, define $\alpha_W$ in the same manner. In $P_0$, consider the event of staying within $2R$ of the current start throughout $j$ consecutive blocks. It is determined by these records by concatenation. By (6) at radius $2R+1$, with the domination above, it has probability at most $Cj^{-\gamma}$ uniformly in the start index, for some $\gamma>0$. Take a **fixed** integer $a>1/\gamma$ and use $a$ such events starting at indices $0,2j,\ldots,2(a-1)j$. Their intersection has probability at most $(Cj^{-\gamma})^a+(a-1)\alpha_W(j)$ by successive separation, while confinement through $2ajD_0$ gives a lower bound $c/(2ajD_0)$. This proves the stronger $c'/j$ lower bound.

For any desired positive bound $h(j)\to0$, use Theorem 3 with

$$
 b(T)=32\sup_{l\ge\max(1,\lfloor\sqrt{T}\rfloor)}h(l)+T^{-1/4}
 \qquad(T\ge1,\ l\text{ integer}).
$$

After constructing this law, choose $D_0$ as before. Eventually $mjD_0\le j^2$ with the same choice of $m$. Thus the confinement probability in (13) is at least $b(mjD_0)/4$, also under randomized signs. It follows that $\alpha_Y(j)\ge h(j)$ eventually. The block length may depend on the constructed law. These bounds concern time series of the tracer, even though spatial observations of the gas have exact independence beyond a fixed distance. They exclude summable strong mixing of these records as a route to the limit. Weak convergence of the rescaled paths does not require that hypothesis.

## 10. Scope and prior work

The argument uses elementary Poisson calculus, integration, and basic probability facts (including Hölder, Borel–Cantelli and the closed-set bound for weak convergence). The finite scattering and geometric estimates were proved above. No ergodicity theorem for billiard flows, transport ansatz or simulation is used.

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014350/) points to a [survey of open billiards](https://arxiv.org/abs/1007.4166), the [kinetic and diffusive invariance principle](https://arxiv.org/abs/1912.02492) in a different scaling and dimension, and [fixed-density simulations](https://doi.org/10.1103/PhysRevE.106.024104). Periodic directions in [periodic wind-tree tables](https://arxiv.org/abs/0912.2891) and [Baire-generic minimality in aperiodic tables](https://arxiv.org/abs/1506.00814) concern other hypotheses. The claims of new progress here concern the hidden resonance with exact strip agreement at bounded dependence range, the quantitative fixed-window scattering estimate, the exit-time and temporal dependence bounds, and the arbitrarily slow locally equivalent examples. These claims are subject to expert review.

**Open boundary.** There is no positive invariance principle in this result. It leaves open the annealed Brownian limit for $P_0$. Escape from each fixed box gives neither diffusive growth nor tightness at scale $\sqrt T$, and says nothing decisive about repeated visits to previously explored regions. The infinite mean exit time in §8 is also compatible with weak convergence, which need not control expectations of unbounded exit times. The periodic counterexample is for prescribed directions. It does not contradict an almost-every-direction theorem or settle the case of a continuously sampled angle. Theorem 2 explains why a positive probability of confinement cannot obstruct such a theorem when the angle is independently sampled with a density.
