# A common collision-free interval and the kinetic limit for retarded BLTP point charges

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claimed Full Solution** to [Physics Commons PC-8111](https://openrsi.foundation/openrsi-physics/commons/p/PC-008111/).

**Abstract.** We prove a short-time kinetic limit for dynamical point charges at fixed Bopp parameter. The exact force has a bounded directional discontinuity and an integrable inverse-distance comparison bound. An estimate on relative positions at several distinct times yields a summable upper bound on the probability of collision or loss of stability. It gives almost sure convergence of the empirical path measures, the two-time statistics and the normalized field stress. The proof uses the point-source balance law throughout.

## 1. Result

We use Gaussian units, $c=1$, three space dimensions, $\Box=\partial_t^2-\Delta$. Fix **any** $0<\kappa<\infty$, independent of $N$. Take finitely many species $a$, masses $m_a>0$, charge parameters $e_a$, and smooth compactly supported probability densities $f_a^0(x,p)$. The $e_a$ may have either sign. Write

$$
 v_a(p)=p/\sqrt{m_a^2+|p|^2},\qquad
 \lambda_a^N=N_a/N\longrightarrow\lambda_a>0,\quad N=\sum_a N_a,
 \quad d_N=\sum_a|\lambda_a^N-\lambda_a|.
$$

All particle data in row $N$ are independent with the indicated species laws. Independence between rows is unnecessary. In particular initial distinct labels have exactly factorized laws. The deterministic estimate (17) will also apply to any compactly supported approximating arrays throughout a common interval of collision-free existence.

* Particle $i$ of species $a(i)$ has physical charge $e_{a(i)}/\sqrt N$ and unscaled mass. Divide all physical fields and potentials by $\sqrt N$ to get the fields used below.
* Use the boosted static BLTP initial fields of each particle with its initial velocity. Equivalently, prescribe auxiliary straight lines up to time zero, with the retarded prescription of §2. One may add a fixed smooth free field in normalized units as specified there. No equation of motion is imposed at negative time.
* Use $W_1$ for the optimal mean distance, with the sum of Euclidean distances on products. For a species write $\mu_a^N(t)=N_a^{-1}\sum_{i\in a}\delta_{Z_i(t)}$, $Z_i=(X_i,P_i)$. Write $\nu_{ab}^N(t,s)$ for the probability measure of the ordered pairs $(Z_i(t),Z_j(s))$ with $i\in a,j\in b,i\ne j$, given equal weights.

**Theorem.** There is a deterministic $T>0$, independent of $N$, with the following properties.

**(i) Existence.** With failure probability $O(N^{-19/16})$ the exact particle and field problem of total local energy-momentum balance has a unique collision-free evolution through $[0,T]$ in the class of §2. Speeds stay in a fixed compact sub-ball of the light ball and accelerations are uniformly bounded. Almost surely this holds for **all sufficiently large** $N$.

**(ii) Kinetic limit.** The limit is the smooth solution on that interval of

$$
 \partial_t f_a+v_a\cdot\nabla_x f_a+
 e_a(E+v_a\times B)\cdot\nabla_p f_a=0,\qquad f_a(0)=f_a^0,
 \tag{1}
$$

$$
 \begin{aligned}
 \nabla\cdot D&=4\pi\rho, & \nabla\times H-\partial_t D&=4\pi j,\\
 \nabla\cdot B&=0, & \nabla\times E+\partial_t B&=0,\\
 (D,H)&=(1+\kappa^{-2}\Box)(E,B).
 \end{aligned}
 \tag{2}
$$

$$
 (\rho,j)=\sum_a\lambda_a e_a\int (1,v_a) f_a\,dp .
$$

Initial fields are the corresponding continuum superposition, including the same free field. Almost surely, uniformly for $t,s\in[0,T]$,

$$
 W_1(\mu_a^N(t), f_a(t))\to0,\qquad
 W_1(\nu_{ab}^N(t,s), f_a(t)\otimes f_b(s))\to0.
 \tag{3}
$$

We identify densities with their measures. The normalized fields $(E^N,B^N)$ converge locally uniformly with the representative in §2, and $(D^N,H^N)$ converge in $C([0,T];L^p_{\rm loc})$ for $1\le p<3/2$. The field stress per particle converges in $C([0,T];L^1_{\rm loc})$. There is convergence of the actual force terms in the empirical transport equations, including the self terms.

**(iii) Rate.** Let $\bar Z_i$ be the characteristic of (1) from the same initial point. For any fixed compact observation box $K$, with failure probability $O_K(N^{-19/16})$,

$$
 \max_i\|Z_i-\bar Z_i\|_\infty+
 \|(E^N,B^N)-(E,B)\|_{L^\infty([0,T]\times K)}
 \le C_K\big(d_N+\sqrt{\log N/N}\big).
 \tag{4}
$$

The field bound holds pointwise, even on the lines with the specified representative. Fixed finite collections of distinct labels of specified species therefore converge in law on path space to independent characteristics. On the exceptional rows one can give the random variables arbitrary measurable fallback values, or condition each row on existence through $T$, an asymptotically negligible change of law.

This answers the short-interval question with nonvanishing interaction. For example a single species with $e>0$ and an even, nonzero, isotropic momentum density times a radial spatial bump gives a strictly outward initial electric field near the outer edge of the bump (take zero free field). Indeed the boosted static electric field in §2 has positive projection onto the outward normal at an extreme boundary point for almost every source, and integration preserves continuity. No smallness of the initial density or separation of initial velocities is needed.

The key distinction in the proof is between controlling the force and ensuring that the point equations still exist. Bounded angular jumps allow weak–strong stability of retarded dynamics (§5). For existence we prove that a time integral of inverse distances stays small. On the set surviving up to any deterministic time, selected relative positions, even at different times, are small Lipschitz perturbations of the corresponding initial differences. This permits probability estimates directly on that set (§§6–7).

## 2. Fields and the force selected by balance

### 2.1. Prescription and finite history formula

For potentials $Y=(\phi,A)$ use $F(Y)=(-\nabla\phi-\partial_t A,\nabla\times A)$. For the source $J=(\rho,j)$ use Lorenz potentials

$$
 \Box M=4\pi J,\qquad(\Box+\kappa^2)U=4\pi J,\qquad
 F=F(M-U)=(E,B),\quad F(M)=(D,H).
 \tag{5}
$$

Each obeys $\partial_t\phi+\nabla\cdot A=0$. Thus $\Box(M-U)=\kappa^2 U$ and (2) follows, including

$$
 \kappa^2 U=(\nabla\cdot E,\nabla\times B-\partial_t E).
 \tag{6}
$$

Allowed free additions are a smooth finite-energy homogeneous Maxwell field added to $F(M)$, and a homogeneous Lorenz Klein–Gordon potential added to $U$, with smooth rapidly decreasing compatible data (for Maxwell, both fields divergence free). They give the corresponding addition $F_*$ to $F$. All may be zero. Only the Maxwell field of $M$ is needed.

For now take a unit charge on a $C^{1,1}$ curve $q$, velocity $u$, equal to $q_b(s)=a+ws$ for $s\le0$, with $|u|\le V<1$. Here $a$ denotes a position. Initially take the two boosted static potentials at mass $\ell=0,\kappa$, including their time derivatives, from

$$
 Y_{b,\ell}(t,x)=\gamma(1,w)\,e^{-\ell R}/R,\quad
 y=x-a-wt,\quad R^2=|y|^2+\gamma^2(w\cdot y)^2,\qquad
 \gamma=(1-|w|^2)^{-1/2}.
$$

These solve the respective wave equations for the straight line, by a Lorentz boost of the Coulomb and Yukawa solutions, or a linear change in $y$ stretching its parallel coordinate by $\gamma$. Add the forward zero-data response to the difference of currents from time zero. This difference is conserved across zero. These choices uniquely specify (5) as distributional Cauchy solutions.

For $t\ge0$ the retarded time $s=s_q(t,x)\le t$ solves

$$
 t-s=|x-q(s)| .
$$

The function on the left minus the right is strictly decreasing with slope in the difference-quotient sense at most $-(1-V)$, and tends to infinity at the past end. Write $s^+=\max(s,0)$. For $x\ne q(t)$ put $n=(x-q(s))/(t-s)$, $d=1-n\cdot u(s)$, and set

$$
 W[q](t,x)=\frac{\kappa^2}{2d}\,(n-u(s),\ u(s)\times n).
 \tag{7}
$$

Set $W[q](t,q(t))=0$ as a representative, to be justified by balance. Define

$$
 k(z)=\frac{\kappa J_1(\kappa\sqrt z)}{\sqrt z}
 =\sum_{l\ge0}\frac{(-1)^l\kappa^{2l+2}z^l}{2^{2l+1}l!(l+1)!},\qquad L(z)=-2k'(z).
$$

For integration variable $r$ put $h=t-r,\ b=x-q(r),\ z=h^2-|b|^2$, and

$$
 I[q](t,x)=\int_0^{s^+} L(z)\,(h u(r)-b,\ b\times u(r))\,dr .
$$

Then the unit field, denoted $\mathcal F[q]$, is

$$
 \begin{aligned}
 \mathcal F[q]&=W[q]+S[q],\\
 S[q]&=(G,w\times G)+I[q]-I[q_b],\\
 G&=\gamma y\left(\frac{1-(1+\kappa R)e^{-\kappa R}}{R^3}
                       -\frac{\kappa^2}{2R}\right).
 \end{aligned}\tag{8}
$$

The scalar in parentheses has removable value $-\kappa^3/3$ at zero.

Here is a derivation. The retarded inverse kernel for the difference in (5), with $4\pi$ included, is $\mathbf{1}_{h\ge |b|} k(z)$. Indeed in the cone $4zk''+8k'+\kappa^2 k=0$, and applying $\Box+\kappa^2$ to the cut kernel gives $4 k(0)\mathbf{1}_{h>0}\delta(z)$, i.e. $\kappa^2$ times the retarded wave kernel $\delta(h-|b|)/|b|$. This follows by differentiating the step in $z$ using $z\delta'=-\delta$, with no vertex term since the original kernel is bounded and cone sections have volume $O(h^3)$. Hence the correction to $M-U$ is the difference of $\int_0^{s^+}k(z)(1,u(r))\,dr$ for the two paths. Differentiating the upper end gives (7) when $s>0$, since $\partial_t s=1/d,\ \nabla_x s=-n/d$. Interior differentiation gives $I$. The two retarded times have the same sign and for negative times their boundary terms agree. The boosted straight field is

$$
 (E_b,w\times E_b),\qquad E_b=\gamma y\,[1-(1+\kappa R)e^{-\kappa R}]/R^3.
$$

For the straight path $(t-s_b)d_b=R/\gamma$, so the straight boundary electric term is $\gamma\kappa^2 y/(2R)$. Subtraction gives (8), including by continuity off the true line at a fictitious straight-line singularity. The potentials' correction integrals are locally Lipschitz, so these a.e. derivatives are distributional derivatives too. In the difference of integrals each upper limit is computed on its own path.

### 2.2. Bounds and the one-sided comparison

Work on fixed space and time boxes, $0\le t\le1$, with initial positions in a fixed ball. Bounds below can depend on these boxes, $V,\kappa$ and a common Lipschitz bound on velocities where indicated. From (7)–(8),

$$
 |\mathcal F[q]|+|S[q]|\le C_0
 \tag{9}
$$

**without** an acceleration bound. For two observations define $\delta$ to be the sum of the differences of observation times and positions in norm and the sup differences of source positions and velocities from zero to the later time. For equal times only the past through that time enters. With bounded accelerations,

$$
 |S[q](t,x)-S[q'](t',x')|\le C\delta,\qquad
 |\mathcal F[q](t,x)-\mathcal F[q'](t',x')|
 \le C\delta\left(1+\frac1{|x-q(t)|}\right)
 \quad (x\ne q(t)).
 \tag{10}
$$

In fact all retarded times here lie in a bounded interval since
$(1-V)(t-s)\le |x-q(t)|\le(1+V)(t-s)$.
The straight past differences there cost $C\delta$. The slope bound yields $|s-s'|\le C\delta$, and the Lipschitz bound on velocities then controls $u(s)-u'(s')$. The two finite integrals are Lipschitz by comparing endpoints and integrands on their common interval. The function $R$ is Lipschitz on the parameter box by its norm representation, and the subtracted radial scalar is smooth in $R\ge0$. For the angular part use $|b/|b|-b'/|b'||\le 2|b-b'|/|b|$ for nonzero vectors. When the second observation is on its line, $|x-q(t)|\le C\delta$ and boundedness suffices. In particular the denominator in (10) is needed on just **one** of the histories.

Near the line, putting $Y=x-q(t)$, the boundary term has the expansion

$$
 W[q](t,x)=\frac{\kappa^2\gamma_t}{2}
 \frac{(Y,u(t)\times Y)}{\sqrt{|Y|^2+\gamma_t^2(u(t)\cdot Y)^2}}
 +O(|Y|),\qquad \gamma_t=(1-|u(t)|^2)^{-1/2}.
 \tag{11}
$$

Indeed compare with the tangent line at $t$. The retarded delay is $O(|Y|)$, the path error there is $O(|Y|^2)$, hence so is the retarded time error. Unit directions and velocities differ by $O(|Y|)$. The straight formula now proves (11). In particular the leading angular term is odd in simultaneous spatial displacement.

### 2.3. Distributional stress and the diagonal force

We give the balance argument also for the possible acceleration jump at the preparation time. In this subsection use physical fields and physical charges $Q_i$. With $Y=(\phi,A),\ F(Y)=(D',H')$, define $\mathcal T_\ell(Y)$ by the following energy, momentum and momentum flux.

$$
 \begin{aligned}
 4\pi \mathcal E_\ell&=(|D'|^2+|H'|^2+\ell^2(\phi^2+|A|^2))/2,\\
 4\pi \Pi_\ell&=D'\times H'+\ell^2\phi A,\\
 4\pi T_\ell&=\tfrac12(|D'|^2+|H'|^2)\mathrm{Id}
 -D'\otimes D'-H'\otimes H'
 +\ell^2(A\otimes A+\tfrac12(\phi^2-|A|^2)\mathrm{Id}).
 \end{aligned}
$$

Use the BLTP tensor $\mathcal T_0(M)-\mathcal T_\kappa(U)$, **expanded before integration**. For instance, its momentum times $4\pi$ is

$$
 D\times B+E\times H-E\times B-
 \kappa^{-2}(\nabla\cdot E)(\nabla\times B-\partial_t E),
$$

by (6). Expansion likewise gives the energy and flux of [the microscopic formulation, (2.16), (2.29)–(2.30)](https://arxiv.org/abs/1910.11951), with the unit conversion. For smooth sources the divergence in time and space of this tensor equals

$$
 -(j\cdot E,\ \rho E+j\times B).
 \tag{12}
$$

Indeed $\nabla\cdot D'=4\pi\rho-\ell^2\phi,\ \nabla\times H'-\partial_t D'=4\pi j-\ell^2 A$. The mass contributions to the divergence times $4\pi$ are $-\ell^2(A\cdot D',\phi D'+A\times H')$ by the Lorenz condition, canceling the extra Maxwell terms. Subtract the two identities.

For a finite family of nonintersecting $C^{1,1}$ lines with a speed gap, $F$ is locally bounded, $F(M)$ is locally $L^1$, and $U$ locally $L^2$ in space-time. To see the latter bounds, for each line the wave potential is $(1,u(s))/((t-s)d)$, obtained from the wave kernel by the simple retarded root, also for the straight past. It is $O(1/r)$ for $r=|x-q(t)|$ near the line. Its derivatives are $O(r^{-2}+r^{-1})$ a.e. by the retarded derivatives and bounded acceleration. Here $|\partial n|\le C/r$ follows by differentiating its quotient, and differentiating $u(s)$ costs only $C$ away from exceptional times. The preimage of a null set of retarded times is null by $1/(1+V)\le\partial_t s\le1/(1-V)$ off the line. The derivatives have no line-supported term, as the boundary integral of the potential on a tube of radius $\epsilon$ is $O(\epsilon)$ on compact time intervals. The potential difference $M-U$ for each line is locally bounded from the construction in §2.1. These estimates prove the assertions. In the expanded tensor each field quadratic is a product of $F$ with $F(M)$ or $F$, and the mass terms are quadratic in $U$. All are locally integrable.

Convolve potentials, fields and currents in space with the same smooth compactly supported probability mollifier $\eta_\epsilon$. Apply (12) to the resulting fields. Spatial smoothing suffices, since the smoothed currents are continuous in time and the wave equations give the required second time derivatives of the smoothed potentials. The expanded tensors converge in $L^1_{\rm loc}$ by the strong local $L^1,L^2$ approximations above and bounded a.e. convergence of the smoothed $F$ against a fixed integrable factor. On the right, using a smooth compactly supported test and freezing it on each line costs $O(\epsilon)$ by (9). The field sampled for that line then has the form

$$
 \iint\eta(z)\eta(z') F(t,X_i(t)+\epsilon(z-z'))\,dz\,dz'.
$$

Every other field is continuous there. For its own field, (11) cancels under $z\leftrightarrow z'$, and (8) leaves $Q_i S[X_i](t,X_i(t))$. Bounded convergence applies in time. This proves that (12) for point charges has the same meaning as sampling (8) with (7) set to zero on its own line. The smoothing was only a proof of a distributional identity for prescribed lines.

The particle energy, momentum and flux measures have weights $\sqrt{m_i^2+|P_i|^2},P_i,P_i\otimes v_i$ at $X_i(t)$, where $m_i=m_{a(i)},\ v_i=v_{a(i)}(P_i)$. Their divergence has weights $(v_i\cdot\dot P_i,\dot P_i)$ for $\dot X_i=v_i$. Nonintersection separates these measures locally. Thus total balance is **equivalent** to the following equations on returning to normalized fields, with $e_i=e_{a(i)}$:

$$
 \begin{aligned}
 F^N(t,x)&=F_*(t,x)+\frac1N\sum_j e_j\mathcal F[X_j](t,x),\\
 \dot X_i&=v_i,\qquad
 \dot P_i=e_i\,\mathcal L_{v_i} F^N(t,X_i),\qquad
 \mathcal L_u(E,B)=E+u\times B .
 \end{aligned}
 \tag{13}
$$

The charge factor follows because $Q_i=e_i/\sqrt N$ and the physical field is $\sqrt N F^N$. In particular the self force has size at most $C/N$. Formula (12) applied to a single source also gives the self term by change of total sourced field momentum. Indeed outside the forward preparation cone the field is the boosted static one, with stress $O(|x|^{-4})$ at infinity, and a spatial cutoff can be removed. The momentum of the translated straight solution is constant. This recovers the corresponding subtracted momentum prescription. The derivation avoids a regularity assumption of smooth continuation through time zero. Compare the world-line formulation in [Radiation reaction in higher-order electrodynamics, Theorem 14](https://arxiv.org/abs/1902.06386).

## 3. Local particle dynamics before meetings

For estimates write the state as $(X_i,u_i)$ with $u_i=v_i$, using

$$
 \dot u_i=\frac{\sqrt{1-|u_i|^2}}{m_i}
 (\mathrm{Id}-u_i\otimes u_i)\dot P_i .
 \tag{14}
$$

The changes of variables in both directions are uniformly Lipschitz on any fixed speed ball strictly inside the light ball. Fix $V$ strictly between the maximum initial speed on the support boxes and one. For $t\le1$ positions stay in a common box as long as $|u_i|\le V$. By (9), (13)–(14), accelerations are then bounded by a fixed $A_0$ independent of $N$ and of distances. Take $T_0\le1$ so small that even with this bound there is a strict margin to $V$.

For distinct initial positions there is a unique local solution. In detail, on a short interval iterate continuous velocities with prescribed starting values and Lipschitz constant at most $A_0$, recovering positions by integration, and returning the integrals of (14) plus the initial velocities. Enlarge $A_0$ if needed before choosing $T_0$. With length small compared to the minimum initial separation, all trial paths are separated by at least half that minimum and obey the speed bound. The map preserves this complete set, is continuous in time in its output by (7)–(8), and has contraction constant at most the interval length times a finite Lipschitz constant by (10), using just $S$ for self. Restart with the past fixed. Any competing collision-free $C^{1,1}$ solution obeys the same a priori bounds by the first-exit argument. A finite endpoint at or before $T_0$ without continuation can only be a meeting, since positions and velocities have limits there and positive separation permits restart. Solutions on compact separated intervals depend continuously on initial data by the same comparisons and Gronwall. This gives measurability of the surviving sets and stopped estimates used below.

## 4. Smooth continuum and its history representation

We detail the short-time regularity input for these prepared data. In (5) take the initial superpositions against $\lambda_a e_a f_a^0$ plus the prescribed free data. The initial Maxwell fields $D,H$ belong to every spatial $H^k$, as do $U,\partial_t U$. In the straight kernels at zero, spatial derivatives can be passed to the smooth density by translation. The Maxwell fields have an integrable local $O(|y|^{-2})$ singularity and square-integrable decay at infinity. The massive potential and its time derivative have at worst this singularity and exponential decay, uniformly for initial momenta in the support. The constraints hold by superposition.

For clarity, evolve $D,H$ by Maxwell with current $j$, and $U$ by Klein–Gordon with source $4\pi(\rho,j)$, using $(D,H)-F(U)$ in (1). The transport field has zero phase divergence because $v_a$ is a momentum gradient. Hence the current is conserved, the Maxwell constraints propagate, and the Lorenz divergence of $U$ solves the homogeneous Klein–Gordon equation with zero data (its initial derivative uses the same initial charge as the straight preparation). This proves equivalence to (2) in this construction.

Here are local iteration details. Fix an enlarged compact momentum ball and integer $k\ge6$. Use the sum of norms

$$
 Y_k=\|(D,H,\partial_t U)\|_{H^k_x}+\|U\|_{H^{k+1}_x},\qquad
 B_k=\sum_a\|f_a\|_{H^k_{x,p}}.
$$

Iterate transport in the preceding fields and field equations with the preceding densities, always with the given initial data. One may start with the initial functions constant in time. Until the support leaves the ball, the estimates at step $n+1$ are

$$
 Y_k^{n+1}(t)\le C Y_k(0)+C\int_0^t B_k^n,\qquad
 B_k^{n+1}(t)\le B_k(0)\exp\left(C\int_0^t(1+Y_k^n)\right).
$$

The first estimate is the differentiated Maxwell and massive wave energy inequality with Cauchy–Schwarz in the momentum ball. For the second, commute phase derivatives with transport. With smooth cutoffs equal to one on the common support, the coefficient norm in $H^k(\mathbb R^6)$ is bounded by $C(1+Y_k^n)$. Positions stay in the unit enlargement of their initial box. The Sobolev product commutator bound is $C(\|\nabla b\|_\infty\|f\|_{H^k}+\|b\|_{H^k}\|\nabla f\|_\infty)$ for transport by $b$, and $H^k$ embeds in $W^{1,\infty}$ here. These inequalities close a fixed uniform bound on a short interval and keep momenta inside the ball by the force bound. Differences at level $k-1$ are bounded by $C\int_0^t$ of the preceding and current differences, by the algebra property and the uniform level $k$ bounds. Shortening time makes this a contraction in the sup time norm. The limit solves the equations uniquely. At higher orders the same commutator bound uses the already bounded first derivatives, giving a linear integral inequality for the higher norms of the current and preceding steps. Taking finite maxima over iterations and applying Gronwall gives smoothness on the same interval, with time regularity by the equations. This local argument suffices independently of longer time continuum theory (see [Propagation of moments and regularity](https://doi.org/10.1080/03605302.2025.2486764)).

Shorten $T_0$ if needed to stay on this interval with continuum speeds below $V$. With $\bar X_a(t;z),\bar P_a(t;z)$ the continuum characteristics from $z$, extend their positions by their initial tangent lines to negative time. The spatial probability marginals of each species have uniformly bounded densities, by bounded phase density and compact momentum support. In particular,

$$
 \sup_{t,x,a}\int \frac{f_a^0(z)\,dz}{|x-\bar X_a(t;z)|}<\infty .
 \tag{15}
$$

By transport, superposition and linear Cauchy uniqueness in (5),

$$
 F(t,x)= F_*(t,x)+\sum_a\lambda_a e_a
 \int \mathcal F[\bar X_a(\cdot;z)](t,x) f_a^0(z)\,dz .
 \tag{16}
$$

Indeed the superposed currents and initial data are the prescribed ones. Local integrability from §2 justifies distributional superposition, and (10), (15) give a continuous representative. Smoothness on the compact trajectory set gives uniformly bounded accelerations there, with a common modulus of continuity from the right at zero and on the entire forward interval.

## 5. Deterministic stability up to the lifetime

This step requires no probability or minimum-distance estimate. Take any initial arrays in the fixed support boxes and any collision-free interval $[0,t_0]\subset[0,T_0]$. Couple the empirical and smooth initial states optimally in each species for $W_1$, retaining the empirical label. Use the same couplings to pair their whole trajectories. Denote by $D(t)$ the sum over species of the expected supremum through time $t$ of paired state distances in position and velocity. Write $D_0=\sum_a W_1(\mu_a^N(0),f_a^0)$ in position and momentum.

For a target pair and an independently coupled source pair, apply (10) with the **continuum** entries on the denominator side. The numerator is bounded by $C$ times the sum of the two history errors. The continuum distance is nonzero almost everywhere under this product coupling at each fixed time. An equal empirical label on the two sides of the interaction causes no difficulty by the world-line convention in (10). Integrating the target-error term first in the source and the source-error term first in the target costs at most the bound (15) in each case. Comparing weights costs $C d_N$ by (9). The free field and the velocity factors in (13)–(14) are Lipschitz on the boxes. Thus

$$
 D(t)\le C D_0+C\int_0^t(D(r)+d_N)\,dr,\qquad
 D(t_0)\le C(D_0+d_N).
 \tag{17}
$$

The same argument bounds the sum of the mean absolute errors of the sampled momentum forces at each time by $C(D_0+d_N)$. In particular all such arrays with $D_0\to0$ propagate the desired convergence on any common interval of existence. Field convergence also follows on compact boxes. For a fixed target observation split the coupled sources at continuum distance $h\le1$. The near part costs $C h^3$, the rest $C D(t)/h$, plus the weight error. This already controls the true retarded field, without testing a weak pair limit against a light-cone distribution.

## 6. A stopped estimate for selected labels

The rest of the existence proof uses the product sampling. Put

$$
 r_{ij}=|X_j-X_i|,\qquad
 A(t)=\max_i\int_0^t \frac1N\sum_{j\ne i}r_{ij}(s)^{-1}\,ds .
$$

Crucially, the maximum is **outside** the time integral. Fix small $b>0,\ T\le T_0$ as below. Let $G_t$ be the event of collision-free existence through $t$ and $A(t)<b$. These measurable sets are nested decreasing. We only estimate events at times for which the sample belongs to $G_t$. No dynamics after a collision is used.

Take any two samples in $G_t$ with the same species assignment. Let $D_*$ be the largest over labels of the initial differences in position or velocity, taking the maximum of the two Euclidean norms, and $M_*$ the corresponding past supremum through $t$. By (10), with the first sample in the denominator, (13)–(14) give

$$
 |\dot u_i-\dot u_i'|(s)\le C M_*
 \left(1+\frac1N\sum_{j\ne i}r_{ij}(s)^{-1}\right).
$$

Self is compared using $S$. After integration, the deviations of both position and velocity differences from their respective initial differences are bounded by $C(T+b)M_*$, with $C\ge1$ also covering position integration. Fix $b$ and an upper bound for $T$ so that $C(T+b)\le1/16$. Then $M_*\le(16/15)D_*$, and each deviation is at most $D_*/15$. These are **two-sample** estimates on the surviving set, with no need to interpolate within it.

For a center $i$, distinct neighbors $j_1,\ldots,j_k\ne i$, deterministic times $t_l\le T$, $t_*=\max_l t_l$, and $R>0$, this implies

$$
 \mathbb P\left(G_{t_*},\ r_{i j_l}(t_l)\le R\ (1\le l\le k)\right)
 \le (C_1 R^3)^k .
 \tag{18}
$$

Indeed fix all unselected data, including the center's initial data, and fix all selected initial velocities. For two points of this slice satisfying the event, at each selected time the two relative positions differ by at most $2R$. The initial relative difference differs from that by at most $2D_*/15$, including the center's response. Thus $D_*\le 2R+2D_*/15$, so every selected initial position is in a ball of radius $3R$ about a representative from the slice when nonempty. The product volume bound is independent of $k$ except for its exponent. Integrate using the bounded joint densities in $(x,u)$ (compact speed support) and the finite velocity volume for each selected label. In fact the density in these variables is $f_a^0(x,m_a\gamma_u u)\,m_a^3\gamma_u^5$, where $\gamma_u=(1-|u|^2)^{-1/2}$. This uses Fubini on the original product law, never conditional independence after stopping.

For one neighbor we also need

$$
 \mathbb P\left(G_t,\ r_{ij}(t)\le R,\ |u_j(t)-u_i(t)|\le U_0\right)
 \le C_2 R^3 U_0^3 .
 \tag{19}
$$

Fix all initial data except the six coordinates of $j$. The relative position and relative velocity map at $t$ has an inverse on the surviving slice with Lipschitz constant at most $15/13$ in the maximum of the two Euclidean norms, by the same deviation bound. For the anisotropic target, cover the two balls' product by cubes of side $\epsilon$, at most $C(1+R/\epsilon)^3(1+U_0/\epsilon)^3$. Each inverse piece has diameter $O(\epsilon)$. Take $\epsilon\downarrow0$ and integrate the bounded density. This proves (19) even when the two radii have different orders.

## 7. Closing the stopping argument

Use three scales

$$
 R_N=N^{-15/16},\qquad U_N=N^{-7/16},\qquad l_N=N^{-2}.
$$

All the following assertions concern only times with $G_t$ true. A grid of mesh $r$ starting at zero detects any $r_{ij}(t)\le r$ at the preceding grid point with $r_{ij}\le3r$, by the speed bound. Membership in the corresponding grid survival event follows by nesting. This remains true for several different encounter times, using the latest of their preceding grid points for (18).

**Outer distances.** Take radii $r=2^k R_N$ from $R_N$ up to and including the first radius $\ge1$. At any surviving time, for every center, except on an event of probability $O(N^{-4})$, the number of neighbors in each such ball is at most

$$
 C_3 N r^3+32\log_2 N+1 .
 \tag{20}
$$

Indeed, for $m=\lceil C_3Nr^3+32\log_2 N\rceil\le N-1$, at a fixed grid time the union bound from (18) at radius $3r$ is

$$
 {N-1\choose m}(27 C_1 r^3)^m
 \le (27\mathrm{e} C_1 N r^3/m)^m\le 2^{-m}
$$

for $C_3\ge54\mathrm{e} C_1$. Larger $m$ gives an empty event. Summing over centers, grids and radii costs at most $C N R_N^{-1}(1+\log N)$. By summing (20) on shells $[r,2r)$ with the bound at $2r$, and adding at most 1 for distances $\ge1$, we obtain

$$
 \sup_{i,t:G_t}\frac1N\sum_{j\ne i:\ r_{ij}(t)\ge R_N}\frac1{r_{ij}(t)}
 \le C_4+C_4\frac{1+\log N}{N R_N}\le C_5
 \tag{21}
$$

for all sufficiently large $N$. Constants can be chosen using $T_0$, independently of subsequent shortening of $T$.

**Inner distances.** Exclude three further events.

**Minimum distance.** A pair comes within $l_N$. By (18) and the time grid this costs at most $C N^2 l_N^2=C N^{-2}$.

**Slow encounter.** A pair comes within $R_N$ with relative speed $\le U_N$. At the preceding grid point of mesh $R_N$ the relative speed is at most $U_N+2A_0R_N\le C U_N$. By (19) the probability is bounded by

$$
 C N^2 R_N^2 U_N^3=C N^{-19/16}.
$$

**Multiple encounters.** Some center has four distinct neighbors that ever come within $R_N$, possibly at four different times. Choose the five labels and the four preceding grid times. By (18) this costs at most

$$
 C N^5 R_N^{-4} R_N^{12}=C N^{-5/2}.
$$

On the complement, every center has at most three close partners over the entire surviving interval. For each such pair, partition $[0,T]$ into at most $C/U_N$ intervals of length at most $U_N/(4(1+A_0))$. In an interval with a surviving close time, project the relative position onto the relative velocity direction there. Throughout the surviving portion of that interval the projected derivative is at least $U_N/2$, since the relative acceleration is bounded by $2A_0$. For any $r\le R_N$ the time spent at separation at most $r$ is therefore at most $4r/U_N$ in that interval. Summing intervals, the occupation time is at most $C r/U_N^2$. Summing dyadic shells from $R_N$ down through $l_N$ gives

$$
 \sup_{i,t:G_t}\int_0^t\frac1N
 \sum_{j\ne i:\ r_{ij}(s)<R_N}r_{ij}(s)^{-1}\,ds
 \le C\,\frac{1+\log N}{N U_N^2}=o(1).
 \tag{22}
$$

In this argument the surviving times form an initial interval, so projection monotonicity is used on an interval, even if the close times themselves are disconnected.

Now choose the fixed $T>0$ small enough also that $C_5T\le b/4$. For large $N$, (21)–(22) imply $A(t)\le b/2$ at every surviving time. Initial coincidence has probability zero. At a putative first failure, the lower bound $l_N$ persists by continuity, so §3 permits continuation and $A$ is continuous there. This contradicts failure, including at $T$. Consequently

$$
 \mathbb P(G_T^c)\le C N^{-19/16}.
 \tag{23}
$$

This proves the common interval assertion by summability. The three scales enter only the event estimates. Equation (13) holds without alteration at every distance.

## 8. Quantitative coupling and the limit in the equations

To get (4), first use (16) to sample the field along independent continuum paths. Put

$$
 h_N=\sqrt{\log N/N},\qquad
 \bar F^N=F_*+N^{-1}\sum_j e_j\mathcal F[\bar X_j].
$$

On any fixed compact box containing all the target positions (enlarge it to include $K$), with failure probability $O_K(N^{-4})$,

$$
 \sup_{t,x}|\bar F^N(t,x)-F(t,x)|\le C_K(h_N+d_N).
 \tag{24}
$$

We give details to address the discontinuity. On a space-time grid of mesh $h_N$ covering the box, with $O_K(h_N^{-4})$ points, at each point apply the bounded independent variable inequality of Hoeffding to each component. By (9), the tail at $A h_N$ for the centered average is at most $2\exp(-c_K A^2 N h_N^2)$, so a fixed sufficiently large $A$ suffices. The mean differs from (16) by at most $C_K d_N$.

On the same grid, for radii $2^k h_N$ up to a fixed constant covering the box and positions, the number of continuum sample positions within radius $r$ is bounded by $C_K(N r^3+\log N)$ with the same failure order. At a fixed point the probability for any $m$ specified labels is $\le(C r^3)^m$ by bounded spatial densities and independence. Use the binomial estimate of (20) and sum over the grid and radii. Inflating the radius by a constant factor using the speed bound, then rounding up to the next dyadic radius, yields this bound at all observations for $r\ge h_N$ (larger radii are trivial). In particular

$$
 \frac1N\sum_{j:\ |x-\bar X_j(t)|\ge h_N}|x-\bar X_j(t)|^{-1}
 \le C_K\left(1+\frac{\log N}{N h_N}\right)
$$

by the shell sum of (21). Within distance $h_N$ the fraction is $O_K(h_N^3+\log N/N)$. For passage off the grid, use (9) for these close labels and (10) with the observation on the denominator side for the rest. Histories are unchanged and the observation displacement costs $C h_N$. The smooth field and free field are Lipschitz there. This proves (24).

Work now on $G_T$ and the event of (24) with its count bounds. Write $M$ for the maximum history error in position and velocity between true and continuum paths through $T$. In comparing (13) with (1) at a target label $i$, first compare $F^N(t,X_i)$ and $\bar F^N(t,\bar X_i)$ using the true distances in (10), with the self term compared by $S$. Then apply (24). The velocity factors in (14) are smooth on the speed ball. Integration as in §6 gives

$$
 M\le C(T+b)M+C_K T(h_N+d_N).
$$

Here the coefficient of $M$ needs only the fixed box of trajectories. At the outset use a common upper bound $C$ in §6 also for comparisons with continuum paths, whose speed and acceleration bounds are fixed before $T,b$ are chosen. Absorption gives $M\le C_K(h_N+d_N)$. Equivalently one can use just the trajectory box for this bound. At an arbitrary observation compare $F^N$ with $\bar F^N$ using the **continuum sample** positions in the denominator, splitting at $h_N$ as above. The cost is at most $C_K(M+h_N^3+\log N/N)$. Combining with (24) proves (4), converting velocities back to momenta. In particular even the individual momentum forces converge uniformly to those along their continuum paths by smoothness of $F$ and (13).

Almost surely the initial $W_1$ errors tend to zero. On compact supports apply bounded-variable concentration and Borel–Cantelli to a countable dense set of continuous tests, then use the compact-space characterization of $W_1$. Equation (23) and (17) give the one-time conclusion, indeed convergence of empirical path measures in the uniform metric. For $a=b$ use the exact identity

$$
 \nu_{aa}^N(t,s)=\frac{N_a}{N_a-1}\mu_a^N(t)\otimes\mu_a^N(s)
 -\frac{1}{N_a-1}\frac1{N_a}\sum_{i\in a}\delta_{(Z_i(t),Z_i(s))}.
 \tag{25}
$$

For $a\ne b$ the pair measure equals the empirical product. The common compact supports bound the $W_1$ cost of deleting the diagonal by $C/(N_a-1)$. Product couplings prove (3) uniformly on the time square. For fixed distinct labels, the independent reference laws and (4) prove the path-law assertion. Borel–Cantelli applied on a countable exhaustion by boxes gives almost sure local uniform field convergence.

Finally, each smooth compactly supported test $\psi(t,x,p)$ satisfies along the empirical measure

$$
 \left[\langle\mu_a^N,\psi\rangle\right]_0^T
 =\int_0^T\left\langle\mu_a^N,\partial_t\psi+v_a\cdot\nabla_x\psi+
 e_a\mathcal L_{v_a} F^N\cdot\nabla_p\psi\right\rangle\,dt .
$$

The diagonal term in the last pairing is $O_\psi(1/N)$ by (9). Either (17) with its force estimate or (4) and (3) passes the whole pairing to (1). The normalized currents in (5) are $\sum_a \lambda_a^N e_a \int(1,v_a)\mu_a^N(dp)$ as spatial measures. They converge weakly to the displayed sources in §1. The field law passes in distributions since derivatives of $F^N$ can be moved to tests. In particular $(D^N,H^N)=(1+\kappa^{-2}\Box)F^N\to (D,H)$. To see that the preparation is retained, extend to negative times using the straight paths and their free streaming continuum law. On each bounded negative-time box the straight formula and the same near/far coupling as in §5 apply, since free streaming preserves bounded phase density and compact momentum support. Thus the distributional passage can include time zero, and §4 identifies the Cauchy data. There is no assumption of continuity of retarded evaluation under weak pair convergence. This proves the kinetic closure.

## 9. Strong convergence of the field stress

For completeness we pass the balance law itself. Use the representatives obtained by differentiating the wave potential off each line and off its preparation cone, with arbitrary finite values on these spatial null sets. We work almost surely on the eventual good rows from (4). For a compact spatial box $K$, write $C_t L^p_x$ for $C([0,T];L^p(K))$. Let $\mathcal M[q]$ be the unit wave potential and $\mathcal U[q]$ the unit massive potential of §2.

First, the unit wave field $F(\mathcal M[q])$ has uniformly bounded spatial $L^{p'}(K)$ norm for every $1\le p'<3/2$, by the bound $C_K(r^{-2}+r^{-1})$ in §2.3. Similarly $\mathcal U[q]$ has bounded spatial $L^{q'}(K)$ norm for $1\le q'<3$. These bounds hold at every time for both families of paths. We use $p<p'<3/2$ and $2<q'<3$, with $p\ge1$.

Compare a true and a reference path of the same label. By (4), (13) and (14), the positions, velocities and forward accelerations converge to one another uniformly over all labels and times, using the right derivative at zero. Away from $|x-\bar X_i(t)|<\delta$ the two retarded times differ by $o(1)$ uniformly, and their delays are bounded below for large $N$. They have the same sign because the initial positions coincide. Except on the sphere $|x-X_i(0)|=t$, the retarded accelerations therefore differ by $o(1)$, using zero acceleration in the auxiliary past and the common forward modulus from §4. The derivatives of

$$
 \mathcal M[q]=\frac{(1,u(s))}{(t-s)(1-n\cdot u(s))}
$$

are smooth functions of the delay, direction, retarded velocity and retarded acceleration on this separated compact parameter set, by the formulas in §2.1. Thus their differences are $o(1)$ there. For $\mathcal U$ use the undifferentiated wave potential and subtract the bounded potential difference from §2.1, whose dependence is continuous uniformly by the same endpoint estimates as in (10). The omitted ball has volume $O(\delta^3)$. Hölder's inequality bounds its cost in the respective $L^p,L^2$ norms by $C\delta^{3(1/p-1/p')}$ and $C\delta^{3(1/2-1/q')}$. Sending $\delta$ to zero proves that replacing all true sources by the reference sources costs $o(1)$ in the indicated sup time norms after normalized summation.

For each species, the reference maps

$$
 (t,z)\longmapsto
 \left(F(\mathcal M[\bar X_a(\cdot;z)])(t),\quad
              \mathcal U[\bar X_a(\cdot;z)](t)\right)
 \ \in L^p(K)\times L^2(K)
$$

are continuous. Along any converging sequence of inputs the expressions converge pointwise off the limiting center and preparation sphere by the preceding formulas and continuous dependence of smooth characteristics, including forward acceleration. The higher integrability bounds give norm convergence by uniform integrability. The same argument at fixed label gives continuity in time for each true path, since (13) has continuous right side through the collision-free interval. On the compact reference parameter set continuity is uniform. Coupling initial empirical and smooth data as in §5 thus gives convergence of the reference sums to the corresponding integrals uniformly in time. Explicitly, pairs separated initially by more than $\epsilon$ cost $O(D_0/\epsilon)$ by bounded norms, and the others cost at most the common modulus at $\epsilon$. The free additions agree.

Consequently $(D^N,H^N)\to(D,H)$ in $C_t L^p_x$ and $U^N\to U$ in $C_t L^2_x$. Every expanded field tensor entry is quadratic in $U$, or a product of $F$ with $F$ or $(D,H)$. Use (4) and the last convergences to get $C_t L^1_x$ convergence of the normalized tensor, which is exactly the physical field tensor divided by $N$. The particle tensors divided by $N$ converge weakly by (3) and bounded momentum support. Thus local total balance passes without a residual measure. This finishes the proof.

## 10. Scope and relation to earlier work

The scaling and the kinetic target are those proposed in [Microscopic foundations of kinetic plasma theory](https://doi.org/10.1007/s10955-020-02519-x), also available [as a preprint](https://arxiv.org/abs/1910.11951). The question of an actual large-particle limit, including whether the Bopp parameter needs to vary, is discussed in [Hilbert's 6th problem: the relativistic version, §8.2](https://doi.org/10.1007/s10714-026-03590-7). The Green kernel and history structure are classical. See also [Green functions and propagation in the Bopp–Podolsky electrodynamics](https://arxiv.org/abs/2005.02874). For comparison, [A particle approximation for the relativistic Vlasov–Maxwell dynamics](https://arxiv.org/abs/1602.07251) treats an extended-charge approximation to a different field law.

The contribution claimed here is the common-interval point-source limit, in particular the surviving-set estimates (18)–(23) for unmodified dynamics combined with the retarded stability and force passage. By (23) and almost sure initial convergence one may also select a deterministic sequence of initial arrays for all sufficiently large sizes satisfying every conclusion. The proof does not assert uniform collision avoidance over all deterministic sequences specified only by a weak empirical limit. It does not give global time, a radiation-reaction correction at next order, or the subsequent Maxwell limit $\kappa\to\infty$. The constants, including the time of existence, may depend on the fixed $\kappa$.
