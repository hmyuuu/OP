# First branching and stationary tests for Galerkin trajectory selection

**PC-004399 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

For the autonomous three-dimensional no-slip problem with force in $V'$, we reduce Galerkin completeness to two tests. One examines only pairs of complete histories at their first split. The other compares extremal time averages of rational polynomials of finitely many **instantaneous** velocity coordinates. No time correlations enter the second test. If the first test passes but completeness fails, the backward limit set of **each** omitted history is uniformly distinguishable from old Galerkin solutions by one such polynomial on every interval of one viscous time. It carries an ergodic law with a lower tail of order $M^{-4}$ for the $V$ norm. Through each of its pasts there are continuum many translation-inequivalent histories running from that set toward the Galerkin kernel.

In particular, if just the Galerkin kernel is locally $V$-bounded along each of its histories, equality is equivalent to a liminf tail condition on ergodic laws of the full kernel. We also prove an alternative independent of the chosen basis. Under that tail condition, any failure of equality forces a common singular past accessible to every Galerkin scheme and, after each prescribed delay, divergence of a fourth-power integral from a single initial state for all bases. We do not assume an energy equality for generalized solutions, forward uniqueness, or a strong trace at an arbitrary cutting time. The tests are not established here for all forces.

## 1. Problem, notation and main theorem

Fix a smooth bounded three-dimensional domain, no-slip walls, $\nu>0$ and constant $g\in V'$. Use the standard solenoidal spaces $V\subset H\subset V'$, $|u|=\|u\|_H$, $\|u\|=\|\nabla u\|_2$, with the latter extended by infinity off $V$. Write $A$ for the positive Dirichlet Stokes operator, $\lambda_1$ for its smallest eigenvalue, and $B(u,v)$ for solenoidal convection, with trilinear form $b$. Fix **any** orthonormal Stokes eigenbasis and its first-$N$ projections $P_N$. Only exhaustion, spectral commutation and contractivity on the Hilbert scale will be used.

Let $K$ consist of all complete $H$-bounded, weakly continuous histories in $L^2_{\rm loc}(\mathbb R;V)$ solving
$$
 u'+\nu Au+B(u,u)=g,\qquad
 \tfrac12 (|u|^2)' + \nu\|u\|^2\le \langle g,u\rangle
 \tag{1}
$$
in distributions. Let $G$ be the set of local weak-star limits on $\mathbb R$ of Galerkin solutions
$$
 v'+\nu Av+P_NB(v,v)=P_Ng,\quad v=P_Nv,
$$
with $N\to\infty$, starting times tending to $-\infty$ and uniformly bounded starting norms in $H$. The topology uses weak-star $L^\infty H$ and weak $L^2 V$ on compact intervals. Write $S_su(t)=u(t+s)$, $G_0=\{v(0):v\in G\}$. We prove below that $G\subset K$ are compact invariant sets. On $K$ use any compatible metric $d$ of local uniform weak-$H$ convergence, and write $d(x,G)$ for distance to the set. This topology agrees here with the trajectory topology above.

Equality of the two **forward restrictions** is equivalent to $K=G$. Indeed, if the restrictions agree, for $x\in K$ match the entire future from $-j$ by a translate of a member of $G$. These matches converge to $x$ locally and $G$ is closed. This step makes no assertion of backward uniqueness.

Use the scales
$$
 F=\|g\|_{V'}/\nu,\qquad R=F/\sqrt{\lambda_1},\qquad
 L=1/(\nu\lambda_1).
$$
We take $F>0$. At $F=0$ the complete bound below gives only zero, which is Galerkin.

An **ordered first split** $(x,y)\in\mathcal B$ means $x,y\in K$, $x=y$ on $(-\infty,0]$, and they differ somewhere in $(0,h)$ for every $h>0$. Let $D$ be its first-coordinate projection. Interchanging coordinates is allowed. No closure is taken in $\mathcal B$.

For $p$ a rational polynomial of any finite number of initial basis coordinates, write $p(u)$ for its evaluation on a state. Define
$$
 J(p)=\limsup_{\substack{N\to\infty\\ T\to\infty}}
 \ \sup_{v(0)\in P_NH,\ |v(0)|\le 2R}
 \frac1T\int_0^T p(v(t))\,dt .
 \tag{2}
$$
Here $v$ is the exact finite system and both variables tend to infinity jointly, with no prescribed relation. Let $\mathcal I(X)$ denote translation-invariant Borel probability laws on an invariant compact family $X$.

**Theorem 1.** Equality for the fixed basis is equivalent to the conjunction of the following two tests.

* **(P) First splits.** With an empty supremum counted as zero,
$$
 \lim_{\delta\downarrow0}
 \sup_{\substack{(x,y)\in\mathcal B,\ t\ge0\\
                  \min(d(x,G),d(y,G))<\delta}}
 d(S_t x,G)=0 .
 \tag{3}
$$
* **(Q) Stationary measurements.** For every ergodic $\mu\in\mathcal I(K)$ and every $p$ as above,
$$
 \int_K p(x(0))\,d\mu(x)\le J(p).
 \tag{4}
$$

In (3) one can equivalently use only closeness of the **common past** to a Galerkin past, in the topology on $(-\infty,0]$. Test (Q) is equivalent to representation of each invariant law's one-time marginal by the one-time marginal of some law in $\mathcal I(G)$.

**Theorem 2.** Suppose (P) holds but $u\in K\setminus G$. Put $E=\alpha(u)$, the set of all limits of $S_{s_j}u$ for $s_j\to-\infty$. Then $E$ is nonempty, compact, invariant and disjoint from $G$.

1. A single rational polynomial $p$, with $0\le p\le1$ on the $2R$ ball, satisfies
$$
 \sup_{a\in G_0}p(a)\le 1/16,\qquad
 \inf_{x\in E,\ s\in\mathbb R}\frac1L\int_s^{s+L}p(x(t))\,dt
 \ \ge\ 105/128 .
 \tag{5}
$$
In particular $J(p)\le 1/16$. All sufficiently high truncations with initial bound $2R$ have $p(v(t))\le1/8$ at **every** sufficiently large age, uniformly in the initial state.
2. There is $W<\infty$ such that every $x\in E$ has a first split along it in each interval of length $W$. There is an ergodic law on $E$, and every $\mu\in\mathcal I(E)$ satisfies
$$
 \liminf_{M\to\infty} M^4\,\mu\{\|x(0)\|>M\}
 \ \ge\ \frac{\nu^3}{(32C)^4 W}>0 ,
 \tag{6}
$$
where $C$ is specified in Section 3. In particular the fourth moment is infinite.
3. Fix any $x\in E$. There are continuum many distinct translation orbits of $w\in K$ agreeing with $x$ for $t\le0$, with $\alpha(w)\subset E$ and $d(S_t w,G)\to0$ as $t\to\infty$. On one fixed future interval of length $L$, such extensions realize every mean of $p$ in $[1/4,3/4]$.

In fact the construction in parts 2 and 3 using a compact invariant $E$ disjoint from $G$ needs no stability for the recurrence of splits or the existence of connecting orbits. Saturation under continuation, defined below, suffices for the one-time polynomial.

**Corollary 3.** If $G\cap\overline D=\varnothing$, (P) is automatic, hence equality is equivalent to (Q). This separation holds in particular if every member of $G$ is locally essentially bounded in $V$ in time. Under this latter assumption, equality is also equivalent to
$$
 \liminf_{M\to\infty} M^4\,\mu\{\|x(0)\|>M\}=0
 \quad\text{for every ergodic }\mu\in\mathcal I(K).
 \tag{7}
$$
Consequently one basis satisfying the regularity assumption together with (7) suffices for equality for **all** bases. No regularity bound for the other bases is required as input.

The regularity premise in this corollary concerns complete limits only. Even for that premise, an argument which follows a solution up to its next singularity would leave open histories with singularities recurring arbitrarily far into the past. The measurement and tail conclusions address precisely this case.

**Theorem 4 (a test with a fixed delay, proved in Section 8).** Write $v_N^a$ for the finite solution from $P_Na$ at zero. All histories in $K$ are locally essentially bounded in $V$ if and only if (7) holds and there is **one** delay $T\ge0$ such that for every $a\in V$ with $|a|\le R$ and $\|a\|\le 2F$ there is a Stokes eigenbasis for which
$$
 \liminf_{N\to\infty}\int_T^{T+L}\|v_N^a(t)\|^4\,dt<\infty .
 \tag{8}
$$
The basis, subsequence and bound may all depend on $a$. These two hypotheses suffice for equality for every basis. Conversely, if (7) holds and equality fails even for one basis, then for **each** $T$ there is one such $a$ for which this integral tends to infinity for **every** basis. Moreover there is one common past, singular at its right endpoint, admitting a continuation in every basis's Galerkin kernel, even if the dimensions in each basis are constrained to any prescribed divergent subsequence. There is no claim that these continuations coincide.

## 2. Compactness, energy at a cut, and restarts

Write $e=|u|^2$. Young's inequality and Poincaré give
$$
 e'+\nu\|u\|^2\le\nu F^2,\qquad e'+e/L\le R^2/L .
 \tag{9}
$$
Integrate the second from Lebesgue times tending to $-\infty$ and use weak continuity to get $|u(t)|\le R$ everywhere on $K$. The first gives, for every $a$,
$$
 \int_a^{a+L}\|u(t)\|^2\,dt\le F^2L+R^2/\nu=2F^2L.
 \tag{10}
$$
For instance, approach the endpoints from outside by Lebesgue times. The analogous Galerkin bound from a start $s$ is $|v(t)|^2\le R^2+(|v(s)|^2-R^2)e^{-(t-s)/L}$.

Here are details of the topology used in the proof. Uniform energy bounds on enlarged compact intervals give uniform $L^{4/3}V'$ derivative bounds by
$\|B(u,u)\|_{V'}\le c |u|^{1/2}\|u\|^{3/2}$.
Thus each scalar Stokes coordinate is equicontinuous. Diagonal extraction gives local uniform convergence in $H_w$ on a bounded ball, which is metrizable. Uniform $L^2 V$ bounds control the squared $L^2 H$ tail after $m$ coordinates by the inverse of the least omitted eigenvalue times the squared $L^2 V$ bound. That eigenvalue tends to infinity even for an unordered basis. Hence convergence is strong in $L^2 H$ and, after extraction, strong in $H$ almost everywhere. Weak energy-space limits are determined by the same coordinates. Conversely, convergence in the energy-space topology on these families forces this local uniform weak convergence by compactness and uniqueness of cluster points.

Testing with finitely many eigenvectors suffices to pass the equation to the limit, using strong $L^2 H$ convergence in the tensor product against their smooth gradients and then density in $V$. Strong $L^2 H$, weak $L^2 V$ and lower semicontinuity give (1). This proves compactness of $K$ and inclusion of all old Galerkin limits. The same arguments work on a half-line from bounded data. The set $G$ is nonempty by extraction from zero starts at $-j$ with $N=j$, and both sets are invariant under every real shift. To see closedness of $G$, when approximating a sequence of its members on $[-j,j]$ choose from the $j$-th defining sequence a dimension at least $j$ and start so remote that at $-2j$ the norm is at most $2R$. Restrict to that later start, taking the approximation error below $1/j$ on $[-j,j]$ in the uniform weak metric. This diagonal procedure gives a defining sequence for the limit.

A useful consequence is the following uniform assertion. For any fixed bounded start ball, as dimension **and** age tend to infinity, every sequence of Galerkin paths centered at that age has a subsequence converging on compact windows to a member of $G$. This follows by translating the starts. In particular their center states tend uniformly in weak distance to $G_0$ in this joint limit.

### Energy bookkeeping

The function $e$ has one-sided essential limits at every time, since
$$
 e(t)-2\int_0^t(\langle g,u\rangle-\nu\|u\|^2)\,dr
$$
has a nonincreasing representative. Weak continuity gives
$e(t-)\ge e(t+)\ge |u(t)|^2$. Call $s$ good if $u(s)\in V$ and both limits equal $|u(s)|^2$. Almost every time is good. From a good time the integrated inequality holds to every later endpoint by lower semicontinuity, and the right trace is strong in $H$.

By a **restart at $s$** of a member $x\in K$ we mean leaving its past through $s$ unchanged and using any subsequential Galerkin limit from $P_Nx(s)$ on $[s,\infty)$. The limit on the right has the prescribed weak value and satisfies the energy inequality from $s$ by strong convergence of the initial data. In particular its right energy equals $|x(s)|^2$. Gluing is legitimate even if $s$ is not good. Weak continuity removes any jump in the equation, and the right energy is at most the left energy. The result is in $K$. More generally the same argument allows any right continuation satisfying the inequality from its initial value. We never infer such a right inequality at an arbitrary time of an arbitrary history.

For all these restarts $z$ one has
$$
 \sup_{x,s,z} d(S_{s+a}z,G)\longrightarrow 0
 \qquad (a\to\infty).
 \tag{11}
$$
Indeed for any purported countersequence $a_j\to\infty$ approximate the right part of its $j$-th restart on the window centered at age $a_j$ of radius $\min(j,a_j/2)$ by a defining Galerkin solution of dimension at least $j$ with weak uniform error below $1/j$. The old-limit assertion gives a subsequence centered on a member of $G$. This contradicts the countersequence by compactness of $K$. The proof also applies when the right part is a limit from varying bounded data and varying starting times converging to the cut, provided the glued history belongs to $K$.

## 3. Local control at a first split for a force in $V'$

We give details since replacing $g$ by an $H$-valued force in a higher energy estimate would change the problem. Fix $S$ with $\|v\|_6\le S\|v\|$ and take $C=S^{3/2}$. Set
$$
 \tau(M)=\frac{\nu^3}{(32 C(M+F))^4}.
 \tag{12}
$$
For $|h|\le1$, $\phi=A^{1/2}e^{-\nu At}h$ satisfies
$|\phi|\le(\nu t)^{-1/2}$ and $\|\phi\|\le(\nu t)^{-1}$ by spectral calculus. Hölder and interpolation give
$$
 |b(a,b,\phi)|\le S\|a\|\|b\|\,|\phi|^{1/2}(S\|\phi\|)^{1/2}.
$$
Thus $\|e^{-\nu At}B(a,b)\|\le C(\nu t)^{-3/4}\|a\|\|b\|$. The linear mild solution from $v_0$ is
$$
 e^{-\nu At}v_0+(I-e^{-\nu At})(\nu A)^{-1}g
$$
with norm in $V$ bounded by $r=M+F$ if $\|v_0\|\le M$. The integrated bilinear operator on $C([0,h];V)$ has norm at most $4C\nu^{-3/4}h^{1/4}$, using integrability at zero and strong semigroup continuity. At $h=\tau(M)$ this is $1/(8r)$. On the ball of radius $2r$ the mild map has image norm at most $3r/2$ and Lipschitz constant at most $1/2$.

The fixed point $v$ solves the equation in $V'$ (first test on modes), with $v'\in L^\infty V'$, hence has the energy identity by the Hilbert triple product rule. It is unique among solutions satisfying the inequality from that start. In detail, test the other solution $u$ against $v$ and combine the two energies. The product identity follows by projecting $v$ on finitely many modes, using convergence in $C V$ and of the projected derivatives in $L^2 V'$. With $w=u-v$ the resulting right side in the relative energy inequality is bounded by the integral of
$$
 |b(w,v,w)|\le c\|v\||w|^{1/2}\|w\|^{3/2}
 \le (\nu/2)\|w\|^2+c_\nu\|v\|^4 |w|^2 .
$$
Gronwall gives equality of the solutions. In particular each $K$-history is locally $V$-bounded on an open set of full measure. Indeed the right intervals from good times cover almost every time in their interiors by left density in the sets of good times with $\|u(s)\|\le n$, $n=1,2,\ldots$.

For a split at $b$ on a history $x$, almost every $s\in(b-\tau(M),b)$ satisfies
$$
 \|x(s)\|>M .
 \tag{13}
$$
Otherwise one could take a common good time with norm at most $M$ and force the pair to agree strictly past $b$.

**Persistence under limits.** If $x_j\to x$ in $K$, a subsequence converges strongly in $V$ for almost every time. To prove this, first extract strong $H$ convergence almost everywhere. On any open interval where $x$ is locally $V$-bounded, it has energy equality by the same product rule. On compact subintervals with endpoints in the full-measure set of strong $H$ convergence and common good times, the integrated inequalities give
$$
 \limsup_j\int_a^b\|x_j\|^2\le\int_a^b\|x\|^2
$$
by weak convergence of the force integrals and equality for $x$. This gives strong $L^2 V$ convergence there. A countable cover of the regular open set and diagonal extraction prove the assertion. In particular every $x\in\overline D$ satisfies $\|x(s)\|\ge M$ almost everywhere on $(-\tau(M),0)$ for each $M>0$. A locally $V$-bounded history cannot be in $\overline D$. This argument does not require that a pair of distinct branches stay distinct in the limit.

## 4. Why only first splits need to be tested

Say $G$ is **saturated under continuation** if a member of $K$ agreeing with a member of $G$ throughout $(-\infty,0]$ also belongs to $G$. Use Lyapunov stability in the compact space $K$, meaning that $d(x_j,G)\to0$ implies $d(S_{t_j}x_j,G)\to0$ for all $t_j\ge0$.

**Lemma 5.** (P) is equivalent to saturation plus Lyapunov stability.

*Proof.* Suppose (P) holds. If a continuation differs from the given $G$-history, the infimum of the times of disagreement is a finite first split, by weak continuity. Centering there, one branch is in $G$. Equation (3) at $t=0$ puts the other in $G$ too. Shift back to obtain saturation.

Suppose stability fails. Take $x_j\to y\in G$ after extraction, and $t_j\ge0$ with $d(S_{t_j}x_j,G)\ge\epsilon>0$. Necessarily $t_j\to\infty$ after extraction. Restart $x_j$ at zero, obtaining $z_j$. By (11), $d(S_{t_j}z_j,G)\to0$. On some fixed window $[-H,H]$ about $t_j$ the paths must therefore differ for all large $j$. Otherwise a subsequence agreeing on expanding windows gives equal cluster limits there. Thus there is a first split $b_j\in[0,t_j+H]$. Set
$$
 X_j=S_{b_j}x_j,\qquad Y_j=S_{b_j}z_j .
$$
If $b_j$ stays bounded, $d(X_j,G)\to0$ by invariance and continuity. If $b_j\to\infty$, $d(Y_j,G)\to0$ by (11). These cases suffice by subsequences. Condition (3) forces $d(S_{(t_j-b_j)_+}X_j,G)\to0$. When $t_j<b_j$ a shift back by at most $H$ preserves convergence to the invariant set, by compactness. In both cases there is a contradiction.

Conversely, if the common past of a sequence of splits approaches the set of $G$-pasts, every cluster limit of either branch agrees in the past with a member of $G$. Saturation places both limits in $G$, and stability gives the entire conclusion of (3). This also proves the past-only formulation, since closeness of either whole branch implies closeness of the common past. $\square$

The lemma isolates a possible transient obstruction. If (P) fails while saturation holds, there are splits with both branches approaching $G$ and escape times tending to infinity. Indeed the branch close to $G$ gives a common limiting past, saturation puts both limits in $G$, and bounded escape times are impossible. If additionally $D\cap G$ is empty, the two limits must be identical, since distinct continuations would split at some finite later time on $G$. Section 3 then forces a singular limit at the centering time even though the two branches coalesce locally.

Now suppose (P) holds and $u\notin G$. Its backward limit set $E$ is compact, nonempty and invariant by compactness and the shift group property. If $S_{s_j}u$ approached $G$ with $s_j\to-\infty$, stability applied for times $-s_j$ would put $u\in G$. Thus $E\cap G=\varnothing$.

## 5. One-time separation and the statistical test

First, for every continuous finite-coordinate polynomial we have
$$
 J(p)=\max_{\sigma\in\mathcal I(G)}\int p(x(0))\,d\sigma(x).
 \tag{14}
$$
For the upper bound, extend every Galerkin solution in (2) constantly before its start. All translates by nonnegative ages lie in a common relatively compact family for local uniform weak convergence on the $2R$ ball. The coordinate equicontinuity argument of Section 2 applies across the join since the extension is constant there. Take weak limits of the occupation probabilities of these translates over $[0,T]$ along a sequence approaching the limsup. They are invariant, since a fixed shift changes an average of a bounded continuous function by at most twice the function bound times the absolute shift divided by $T$. They are supported on $G$ by the joint old-limit assertion of Section 2. Indeed outside any open neighborhood of $G$ only a bounded initial stretch can contribute for large dimension. Evaluation at zero is continuous.

For the reverse bound, for each integer $T$ choose a member of $G$ whose average on $[0,T]$ is at least the integral for a given invariant law on $G$, using invariance and compactness. Approximate this particular segment by a defining Galerkin sequence to mean error at most $1/T$, at dimension at least $T$. Its state at zero has norm at most $2R$ once the original start is sufficiently remote by (9). Start the finite system there. This proves the reverse inequality. Compactness of invariant probabilities gives the maximum. In particular, no interchange with the infinite-time limit at fixed dimension is used.

Ergodic laws suffice for maximizing any continuous observable on a nonempty compact invariant set. For clarity, invariant probabilities exist by the same long-average compactness argument. The maximizing laws are a compact face, which has an extreme point by the extreme point theorem. An extreme invariant probability is ergodic, as restriction to a nontrivial invariant measurable set and its complement would give a convex decomposition. Consequently (4) tests all invariant laws. The one-time marginals from $\mathcal I(G)$ form a compact convex set of probabilities on the weak $R$ ball. Any probability outside is strictly separated by a continuous function, by separation in the weak topology of measures. Coordinate polynomials are uniformly dense on that ball by Stone–Weierstrass, and coefficients can be made rational by boundedness. Thus (14) proves the stated equivalence of (Q) with one-time representation.

### From disjoint histories to separated states

Let $E$ be any nonempty compact invariant subset of $K$ disjoint from $G$, and assume saturation. Define
$$
 A_E=\overline{\{x(s):x\in E,\ s\text{ good for }x,\ \|x(s)\|\le4F\}}^{\,H}.
$$
This is strongly compact by the compact embedding of $V$ in $H$, and nonempty by (10). We claim
$$
 A_E\cap G_0=\varnothing .
 \tag{15}
$$
Indeed shift good times to zero and suppose $x_j\in E$ have those good values converging strongly to $a=y(0)$ for $y\in G$. Extract $x_j\to x\in E$. Then $x(0)=a$ and the inequality from zero passes to the limit by strong convergence of the initial states, weak lower semicontinuity at each later endpoint and weak convergence of the force integrals. Glue the past of $y$ to the future of $x$. Section 2 justifies this even at an exceptional time for $y$. Saturation places the resulting history in $G$. Its large positive translates have exactly the same cluster limits as those of $x$, contradicting $E\cap G=\varnothing$. This proves (15). Dropping the good-time and compactness steps would leave an uncontrolled energy trace at the join.

The two sets in (15) are weakly compact. There exist $m$ and rational $\eta>0$ such that their first $m$ coordinate images have Euclidean distance at least $\eta$. Otherwise compactness along $m\to\infty$ gives a common state. Choose rational $R_0>2R$ and an integer $n$ with
$$
 n\eta^2\ge64mR_0^2 .
$$
For a coordinate vector $a$ in the cube $[-R_0,R_0]^m$ let $Z_i=-R_0+2R_0 K_i/n$ for independent binomials of size $n$ and parameters $(a_i+R_0)/(2R_0)$. Set
$$
 p(a)=\Pr\{\operatorname{dist}(Z,P_m G_0)\ge\eta/2\}.
 \tag{16}
$$
Here and below projections in Euclidean expressions are identified with coordinate vectors. This is a polynomial with rational coefficients. The selection of grid points only assigns zero or one to finitely many Bernstein coefficients. This existence proof requires no effective distance oracle for $G_0$. Since $\mathbb E Z=a$ and $\mathbb E|Z-a|^2\le mR_0^2/n$, the probability of a displacement of at least $\eta/2$ is at most $1/16$. Thus $p\le1/16$ on $G_0$ and $p\ge15/16$ on $A_E$.

By (10) the fraction of a length-$L$ window with $\|x(t)\|>4F$ is at most $1/8$. Good times have full measure. Hence the mean is at least $(7/8)(15/16)=105/128$. Equation (14) and, for individual aged states, the joint old-limit assertion prove all bounds in (5). Invariance and integration of this window bound give the same lower bound for every invariant law on $E$.

**Conclusion of Theorem 1.** If $K=G$, (P) is immediate and (Q) follows from (14). If (P) holds but equality fails, Lemma 5 supplies $E=\alpha(u)$ as above. Its ergodic law violates (4) by (5). $\square$

## 6. Frequency of splits and the cost in enstrophy

Let $E$ again be a compact invariant family disjoint from $G$. The following recurrence argument uses no saturation. Write $\Delta=d(E,G)>0$. Choose $A_0>0$ so that every restart at age $A_0$ is at distance less than $\Delta/3$ from $G$, using (11). Choose $H>0$ so agreement on $[-H,H]$ implies distance less than $\Delta/3$ in $K$. Increase $A_0$ if needed to exceed $H$, using (11) for all later ages. For $x\in E$ restart at any $s$. The two histories cannot agree through $s+A_0+H$ since their translates by $s+A_0$ would be too close. Their first split lies in $[s,s+W]$ with $W=A_0+H$.

With saturation we may alternatively take $W=A_1+L$, where $A_1$ is large enough that every restart has $p\le1/8$ from age $A_1$ on by (11) and (5). On that interval the original and restarted $p$-means differ by at least $89/128$. This gives observable divergence within bounded time, in addition to a first split.

For fixed $M>0$ there is a split in $[\tau(M),\tau(M)+W]$. By (13) the amount of time with norm above $M$ in $[0,\tau(M)+W]$ is at least $\tau(M)$. This is a statement for each $x$, so no measurable choice of split time is needed. The extended $V$ norm is Borel by spectral sums. Averaging in any invariant law on $E$ gives
$$
 \mu\{\|x(0)\|>M\}\ge\frac{\tau(M)}{W+\tau(M)} .
 \tag{17}
$$
This implies (6) and divergence of the fourth moment by integration of $4M^3$ times the tail probability.

**Proof of Corollary 3.** Compact disjointness of $G$ and $\overline D$ makes the supremum in (3) empty at small $\delta$. Section 3 proves this disjointness under the stated local regularity. If that regularity holds, it also implies a uniform bound on $\|x(0)\|$ for $x\in G$. Indeed, given a sequence in $G$ converging to $x\in G$, choose $M$ larger by one than an essential bound for $x$ on $[-1,1]$. On a subsequence there is strong $V$ convergence at a common good time in $(-\min(1,\tau(M)),0)$. The local bound $2(M+F)$ then holds through zero for the subsequence by Section 3. A sequence with norms tending to infinity is impossible. If $K=G$, (7) follows. If equality fails, (17) contradicts (7) for an ergodic law. Finally, when $K=G$ is regular, any history in $K$ agrees forward with its Galerkin restarts from good times for **any** basis. This follows by the same relative energy estimate on each compact interval with the given locally bounded history as comparison solution. Taking the good times to $-\infty$ and applying (11) places the history in each basis's kernel. $\square$

## 7. Continuum many exits with a prescribed past

We finish Theorem 2. Fix $x\in E$ and $A_1$ as above, and put $q=A_1+L$. For $0\le s\le q$ define a continuous weak path $w_{N,s}$ by using $P_Nx$ through $s$ and the dimension-$N$ solution from $P_Nx(s)$ thereafter. For fixed $N$ this depends continuously on $s$ on compact windows by finite-dimensional continuous dependence and continuity of $P_Nx$. The projection on the past avoids a jump in the approximating paths.

We record why any limit with $N_j\to\infty$, $s_j\to s$ belongs to $K$. Uniform energy-space and derivative bounds on the two pieces give the same compactness as in Section 2, since the values agree at the joins. The limit $w$ equals $x$ through $s$ and satisfies (1) strictly to its right. For $t>s$, the finite energy identity gives, after passage to the limit,
$$
 |w(t)|^2+2\nu\int_s^t\|w\|^2
 \le |x|^2(s-)+2\int_s^t\langle g,w\rangle .
 \tag{18}
$$
Here $|x|^2(s-)$ means the left essential limit of the squared norm. Indeed $\limsup_j |P_{N_j}x(s_j)|^2\le |x|^2(s-)$ by the one-sided energy bounds in Section 2, including at exceptional $s_j$. For the dissipation first restrict to $[s+\varepsilon,t]$ and then let $\varepsilon\downarrow0$. The force integral on a moving endpoint error tends to zero by Cauchy–Schwarz and the uniform $L^2 V$ bound. Thus the right energy at $s$ is at most the left energy. Weak continuity and the two distributional inequalities give the global equation and inequality. By the varying-start version of (11) this $w$ approaches $G$ under forward translation. Directly, for any ages tending to infinity one can approximate successively longer windows there by the right pieces with dimensions tending to infinity.

Consider the continuous scalar functions
$$
 f_N(s)=L^{-1}\int_{A_1}^{q} p(w_{N,s}(t))\,dt .
$$
At $s=0$ every cluster value is at most $1/8$ by the restart property. At $s=q$, for $N\ge m$ the value is at least $105/128$ since projection preserves the measured coordinates. For each $c\in[1/4,3/4]$ and all sufficiently large $N$, choose $s_N$ with $f_N(s_N)=c$. Extract a subsequence as above. Its limit $w$ has mean $c$ by uniform convergence of the measured coordinates, agrees with $x$ through zero and approaches $G$. Its negative translates have the same backward cluster set as those of $x$, contained in $E$. The different means give continuum many histories.

To count orbits, the past of $x$ cannot be constant, since a constant past is locally $V$-bounded and by (13) cannot have splits in every length-$W$ interval there. If one translation orbit furnished uncountably many matches to the past, the corresponding real shift parameters would have distinct pairs with positive differences $h_j\to0$. Comparing each pair gives $x(t)=x(t-h_j)$ for every $t\le0$. Iteration and weak continuity make the past constant. Thus each orbit contributes at most countably many histories. There are continuum many orbits, since $K$ is also compact metric.

For the assertion without saturation, replace the measured mean in this construction by a continuous function of a translated finite window. In detail, on the compact family of restrictions of $E$ and $G$ to $[-H,H]$ the two images are disjoint for large $H$ by compactness. On the ambient weak path space of that window use distance to the $G$ image divided by the sum of distances to the two images. It equals one on $E$ windows and zero on $G$ windows. Evaluate at age $A_1>H$ large enough that all restarts give values below $1/8$ there by (11), and now take $q=A_1+H$. At $s=q$ the projected windows tend uniformly weakly to the original window. The same intermediate value and compactness proof applies. This concludes Theorem 2. $\square$

## 8. A common singular past and the fixed-delay test

Call $b$ singular on $x$ when no neighborhood of $b$ has an essential $V$ bound. Let $\Sigma$ consist of the members of $K$ singular at zero. Exactly the proof of (13) gives, at **each singular time** $b$,
$$
 \|x(s)\|>M\quad\text{for almost every } b-\tau(M)<s<b .
 \tag{19}
$$
Indeed one good bounded start strictly inside would make a whole neighborhood regular. In particular the blowup is already seen from the left. Section 3 gives closedness of $\Sigma$ in $K$ by almost-everywhere strong $V$ convergence, applied to (19) for all positive integer $M$. The same argument applies to shifted times by joint continuity of translation.

Suppose (7) holds and some history $x$ has a singular time, translated to zero. Then there are arbitrarily long intervals of regularity in its negative half-line. Otherwise some $W$ makes every closed length-$W$ interval there meet the singular times. Every $y\in\alpha(x)$ then has a singular time in every such interval on the full line. Indeed, translate along a defining sequence, extract a cluster time in the interval and use closedness of $\Sigma$. Equation (19) now proves (17) for any invariant law on $\alpha(x)$, with a singular time replacing a split. An ergodic law there contradicts (7).

It follows that for each integer $j$ there is a singular $b_j\le0$ preceded by the regular interval $(b_j-j,b_j)$. Take a regular interval longer than $j$ and use the first singular time after it, which exists by closedness and the singular time at zero. After extraction $S_{b_j}x\to z\in\Sigma$.

**Universality of the past.** Fix any basis and any divergent subsequence of dimensions. Restart $x$ at a good $s_j\in(b_j-j,b_j-j/2)$ using just that subsequence. By the relative energy estimate the resulting $w_j$ agrees with $x$ up to $b_j$ inclusive. Indeed each compact interval from $s_j$ ending before $b_j$ has a $V$ bound, hence energy equality and weak–strong uniqueness there, and at $b_j$ weak continuity suffices. A subsequential limit of $S_{b_j}w_j$ belongs to the chosen Galerkin kernel by (11), whose diagonal proof works unchanged for the dimension subsequence. It agrees with $z$ on $(-\infty,0]$. Equation (19) makes this a singular past for every continuation. The limit $z$ was chosen before choosing a basis or subsequence.

**Failure of (8).** Given $T\ge0$, select one such regular interval longer than $T+L$ ending at a singular $b$. By (10) choose a good
$$
 s\in(b-T-L,b-T),\qquad \|x(s)\|\le2F .
$$
Put $a=x(s)$ and $d_*=b-s\in(T,T+L)$. For any basis every limit of the finite solutions from $P_Na$ agrees with $x(s+\cdot)$ on $[0,d_*)$, by the same comparison from a strong initial trace. By (19), for all large $M$ the time with norm above $M$ on $(T,d_*)$ is at least $\tau(M)$. More explicitly, for each sufficiently large $M\ge F$, the layer-cake integral over that shell satisfies
$$
 \int_M^{2M}4r^3\tau(r)\,dr
 \ \ge\ \frac{(2M)^4-M^4}{(3M)^4}\frac{\nu^3}{(32C)^4}
 =\frac5{27}\frac{\nu^3}{(32C)^4}.
$$
Summing over consecutive dyadic shells shows $x(s+\cdot)$ is not in $L^4(T,d_*;V)$. Any subsequence with bounded integrals in (8) would admit a weak $L^4 V$ limit there, necessarily the same history by compactness of the energy class. This contradiction proves divergence along the whole sequence. The initial state did not depend on the basis.

**Necessity of the test for a regular $K$.** If all of $K$ is regular, the uniform-bound argument in Section 6 with $K$ replacing $G$ gives (7). Fix one basis. There are finite $T,N_0,B_0$ such that all its finite systems of dimension $N\ge N_0$ from the $R$ ball satisfy $\|v(t)\|\le B_0$ for $t\ge T$. Otherwise choose dimensions and ages both tending to infinity with center norms tending to infinity. The centered paths converge on a subsequence to a regular member of $G$. As in Section 3, strong $H$ convergence at almost every endpoint and the energy identities give strong $L^2 V$ convergence on an interval containing $[-1,0]$, hence almost-everywhere strong $V$ convergence after extraction. Take $M$ larger than the limit's essential bound there and choose a convergence time in $(-\min(1,\tau(M)),0)$. The mild estimate in Section 3 applies equally to the projected system, by commutation and contraction of the projections. It bounds the center norms by $2(M+F)$ eventually, a contradiction. This proves (8) even with a common basis and bound. The converse follows from the preceding singular-interval argument. The last step of Corollary 3 gives equality for all bases in the regular case, completing Theorem 4. $\square$

## 9. Relation to prior results and scope

* [Attractors. Then and now, Example 4.19, Theorem 4.21, Remark 4.22 and Section 4.4](https://arxiv.org/pdf/2208.12101) gives the Galerkin kernel description and poses the comparison. Its connectedness argument uses a variable switching time. Section 7 uses that idea with a fixed infinite past, an observable gap and a required forward limit set.
* [The Kneser property of the weak solutions of the three dimensional Navier-Stokes equations](https://doi.org/10.3934/dcds.2010.28.161) studies connected attainability. Here the prescribed past and distinct translation orbits with specified limiting behavior are essential to the exit conclusion.
* [Topological properties of the weak global attractor of the three-dimensional Navier-Stokes equations](https://doi.org/10.3934/dcds.2010.27.1611) treats regular parts of the weak attractor. [Properties of stationary statistical solutions of the three-dimensional Navier-Stokes equations](https://arxiv.org/abs/1606.02174) studies stationary trajectory measures, regularity and recurrence. We use invariant laws on complete histories throughout. In particular (7) concerns the high-norm tail, which is stronger than being carried by states regular at the sampling time.
* [Numerical verification of regularity in the three-dimensional Navier-Stokes equations](https://arxiv.org/abs/math/0701268) investigates verification for bounded sets of initial conditions. Theorem 4 relates a delayed window, with a pointwise choice of truncation subsequence, to a tail condition for stationary laws. It supplies no finite stopping rule for checking (8).

The proposed advance is the first-split reduction combined with the instantaneous polynomial and enstrophy consequences for a missing backward limit set. Neither a first split alone nor a singularity alone proves strict inclusion. Condition (P) permits nonunique continuations if they stay in the required set and satisfy stability. Condition (Q) asks only for extremal stationary data, but ranges over all ergodic laws of the full problem. We have no proof that both pass unconditionally and no forcing for which either fails. The result addresses [PC-004399](https://openrsi.foundation/openrsi-physics/commons/p/PC-004399/) as a partial result.

The accompanying exact calculation checks quantitative implications of the estimates. Compactness, continuation, the measure argument and all assertions about the PDE are proved analytically above. No finite calculation here decides whether a missing history exists.

