# Weak confinement in the discrete metric swarm

**PC-15894 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. What is proved

There is a dilute joint limit with a calculable, nonzero rate of appearance of interacting pairs even though the empirical cloud follows independent diffusion. Separately, for invariant laws we obtain bounds on how rarely interaction is possible, and a restriction on dynamical scaling even at finite density. The critical curve and the chaos exponents remain open. All stationary expectations below refer to ensemble laws, without assuming ergodicity of a simulated trajectory.

Use the three-dimensional update of [the review, Eq. (11)](https://arxiv.org/pdf/2602.10242), in units of one step and one step length. The interaction radius $a>0$ stays fixed, including $a=1$. Write $u_i$ for a unit velocity, $x_i$ for position, $A$ for a fixed symmetric positive definite matrix and $b_i=-\beta A x_i$. Given the present, independently sample
$$
 u_i^+\sim C_\alpha\left(n\left(\sum_{j:\,|x_j-x_i|<a}u_j+b_i\right)\right),
 \qquad x_i^+=x_i+u_i^+ .                                      \tag{1}
$$
Here $n(w)=w/|w|$ with any fixed unit choice at zero, and $C_\alpha(e)$ is uniform in **area** on the spherical cap of half-angle $0<\alpha<\pi$ about $e$. This specifies the noise law without assuming a convention converting the reported $\eta$ to a half-angle. The sum includes self. Replacing the sum by a local average with the same spring changes the relative force. A free particle below means a **self-only trapped** particle. With $\beta=0$ call it an untrapped flight. We keep the time step and the speed fixed throughout.

Set
$$
 m=(1+\cos\alpha)/2,\quad k=\frac{2m}{3(1-m)},\quad
 D=\frac{1+m}{3(1-m)},\quad \Sigma=\frac D{2k}A^{-1}.
$$
Write $B_a$ for the open radius-$a$ ball about zero. Let $\rho$ be the density of $\mathcal N(0,\Sigma)$, $\sigma$ uniform probability on the sphere. Define $e_a$ by starting **two independent untrapped flights** with independent headings of law $\sigma$ and relative position uniform by volume in $B_a$, independently of headings. It is the probability of no visit to $B_a$ by the relative position at any integer time $j\ge1$. Define
$$
 q_a=|B_a| e_a\int\rho^2
     =\frac{4\pi a^3}{3}\frac{e_a}{8\pi^{3/2}\sqrt{\det\Sigma}}.       \tag{2}
$$
Appendix A gives two-sided explicit bounds for this microscopic return factor. A continuum hitting prescription at radius $a$ would need an independent justification.

**Theorem 1 (encounters on the trap time scale).** Let $\beta\downarrow0$. Initialize (1) by independent draws from any one free invariant law $\pi_\beta$ (§2 proves existence). Write $H_N$ for the first time any two particles are within $a$, including time zero, and $J_N(t)$ for the number of distinct unordered pairs ever within $a$ by $\lfloor t/\beta\rfloor$. Then $0<e_a\le1$. If $N\to\infty$ and $N^2\sqrt{\beta}\to\ell<\infty$, for fixed $t>0$,
$$
 J_N(t)\ \Rightarrow\ {\rm Poisson}(\ell t q_a/2),\qquad
 \Pr(\beta H_N>t)\ \longrightarrow\ \exp(-\ell t q_a/2).              \tag{3}
$$
With probability tending to one the encountered pairs are disjoint. If $N^2\sqrt\beta\to\infty$, the survival probability tends to zero. For bounded $N^2\sqrt\beta$ the empirical law of the paths obtained by linear interpolation of $\sqrt\beta x_i(n)$ at times $s=n\beta$ on $[0,t]$ converges weakly in probability, as $N\to\infty$, to the stationary law of
$$
 dY=-kAY\,ds+\sqrt D\,dW.                                            \tag{4}
$$
At each deterministic snapshot in that window the polarization goes to zero in probability. The ratio of vertical to horizontal rms width for $A=\operatorname{diag}(1,1,1/2)$ in (4) is $\sqrt2$, and the encounter rate relative to $A=I$ is $1/\sqrt2$. Thus $\beta$ of order $N^{-4}$ is a first-encounter scale for this preparation. It is far into the dilute region.

**Theorem 2 (interacting stationary states).** For sufficiently small $\beta>0$ and every finite $N$ invariant laws of (1) exist. For any such law, $N\ge2$, let $p$ be the chance of at least one interacting pair at a snapshot. Constants in what follows may depend on $a,A,\alpha$ but are independent of $N,\beta$ and of the invariant law. We have
$$
 c\beta^{3/2}\le p,\qquad
 p\le C\exp(CN^3)\beta^{3/2}\quad\text{if }\alpha>\pi/2.              \tag{5}
$$
In the lower bound one can count only contacts incident on either of two predetermined labels. Thus the power is sharp at fixed $N$ for wide caps. For wide caps and $N^3=o(\log(1/\beta))$ the stationary probability of any contact on $[0,t/\beta]$ vanishes. Every fixed set of labels has independent stationary limits (4), and the empirical path and polarization conclusions above hold when $N\to\infty$. No uniqueness or exchangeability assumption on the interacting invariant laws is needed. The stationary upper bound holds for wide caps at every size. The growth condition makes the bound useful on the trap time scale. Equation (3) has its own wider noise range and preparation.

**Theorem 3 (density and susceptibility).** Section 9 proves an independent constraint for the centered correlation used on the card. At fixed nonzero noise, if the centered cloud is tight on length $L\to\infty$ in a stationary state, then $1+\chi\gtrsim N/L^2$. Changes of order one of any fixed smooth compactly supported density probe on that scale take at least order $L\sqrt{N/(1+\chi)}$ steps in mean square. This applies also in two dimensions. It distinguishes a density relaxation exponent from the velocity correlation exponent in the question.

**Theorem 4 (stationary velocity observables).** In the wide-cap joint stationary regime of Theorem 2, with $N\to\infty$, the polarization has order $N^{-1/2}$, the cumulative susceptibility tends to zero and the normalized velocity correlation at a fixed nonzero scaled wave vector converges to $m^j$ at lag $j$, uniformly in all nonnegative integer lags in absolute error. Thus the cloud radius can diverge while this correlation decays on a bounded step scale. Section 10 gives the definitions and the unnormalized limit.

## 2. Invariance and frozen angular dynamics

Take $\beta\|A\|<1/2$. For each fixed $N,\beta$ the function $r(x)=\sqrt{x^TAx}$ has bounded one-step increments. When $|x|$ exceeds a constant times $1+N/\beta$, the cap axis is uniformly close to $-Ax/|Ax|$. Since the conditional mean is $m$ times the axis, Taylor expansion gives mean increment of $r$ bounded above by a strictly negative constant there. Consequently for some $\theta>0$, $V=\exp(\theta r)$ satisfies $PV\le(1-c)V+B$ for the full transition $P$, with finite $B$ allowed to depend on $N,\beta$. This follows by the bounded second-order remainder for the exponential of a bounded increment. This proves tightness of the time averages and exponential integrability under any invariant probability. For the latter apply stationarity to $V\wedge M$ using concavity and the supergradient $\mathbf{1}_{V<M}$, then let $M$ increase.

The kernel on bounded continuous tests is continuous away from distance ties and zero input vectors. After one step the joint heading law is dominated by a constant (for fixed $N$) times $\sigma^{\otimes N}$. For a tie, condition on the old state and integrate two new headings. The distance of their translated difference has no atom at $a$, since the difference has a volume density. For zero inputs take a union over possible neighbor sets containing self. Fixing the other headings leaves a translate of $(I-\beta A)u_i^+$, with atomless law under the dominating measure. In both arguments the small-neighborhood probabilities tend uniformly to zero over translations, by compactness for bounded translations and bounded support otherwise. Hence time-average limits give no mass to the exceptional set (use open neighborhoods). Weak convergence on bounded almost-everywhere continuous tests and the telescoping identity give invariance. The same argument covers the free chain. We use the usual weak compactness and mapping theorems for probability measures on Polish spaces.

For a **constant** field $b$, let $P_b(u,dw)=C_\alpha(n(u+b))(dw)$. Write $\mu_b$ for its invariant law. We detail uniformity because pair separations can be small far from the origin.

* With $e=b/|b|$ (arbitrary at zero field), adding $b$ before normalization cannot increase angular distance to $e$, including the tie at $u=-e$. One can rotate the resulting axis toward $e$ by up to $\alpha/2$ and sample within $\alpha/16$ of that target with fixed positive probability. After a fixed number of successes the heading is within $\alpha/8$ of $e$ and can be kept there. The following transition dominates a fixed positive multiple of uniform measure on that small cap. This uniform minorization of a fixed power contracts oscillations geometrically by splitting off the common measure. It gives existence and uniqueness by total variation contraction, and a uniform bound on the inverse of $I-P_b$ modulo constants by summing powers. All rows and $\mu_b$ have uniformly bounded densities relative to $\sigma$.
* For bounded $f$,
$$
 |(P_b-P_c)f(u)|\le C\|f\|_\infty
   \min(1,|b-c|/|u+b|).
$$
Use the spherical strip swept by the cap edge and the normalization inequality, with the trivial bound at a tie. Uniformly in $b$, $\int |u+b|^{-1}d\sigma(u)\le1$ by direct polar integration. Thus $\mu_b$ is Lipschitz in total variation, by applying $\mu_c(P_c-P_b)$ to the bounded Poisson solution for $f-\mu_b f$.
* Call a uniformly bounded family regular here if its field differences are bounded by $C|b-c|(1+|u+b|^{-1})$, using the trivial bound at a tie. This property survives products, $P_b$, and solving
$$
 (I-P_b)h_b=f_b-\mu_b f_b,\qquad \sigma h_b=0.                     \tag{6}
$$
Indeed the difference equation with operator $I-P_c$ has a right side $g$ of $L^1(\sigma)$ norm $O(|b-c|)$ with the stated pointwise bound, by the preceding estimates. It is $\mu_c$-centered. After the first term $g$, $P_cg$ is uniformly $O(|b-c|)$ and the series tail converges geometrically. Subtracting the $\sigma$-mean preserves the estimate. In particular replacing $b$ by $b-\beta Aw$ in a regular function evaluated at a freshly sampled $w$ costs $O(\beta)$ in conditional absolute mean, even with the dependence on $w$.

Use $h_b$ from (6) for $f_b=P_b{\rm id}$, and put
$$
 V_b=\mu_b{\rm id},\quad K_b(u)={\rm Cov}_{P_b(u,\cdot)}(w+h_b(w)),
 \quad M_b=\mu_b K_b,\quad (I-P_b)g_b=K_b-M_b,\quad \sigma g_b=0.
$$
The matrix equation is entrywise. $V_b,M_b$ are uniformly Lipschitz, $h,K,g$ regular. $M_b$ is uniformly positive definite. In fact if a component along a unit vector had zero variance on average, $w+h_b(w)$ in that component would be constant on almost every row for starting headings in the small cap above. These rows share the small cap, so the constant is common there. By (6) the corresponding component of $h_b(u)=P_b({\rm id}+h_b)(u)-V_b$ is then constant almost everywhere on that cap, impossible for the component of $u$. Compactness gives a uniform bound on bounded fields. As $|b|\to\infty$ all rows converge uniformly in total variation to the cap about $e$ with moving $e$, the oscillation of $h_b$ tends to zero by the bounded inverse, and the cap covariance is positive definite.

Rotational symmetry gives $V_b$ parallel to $b$. Its component along $e$ is at least $c\min(|b|,1)$, since
$$
 (1-m)V_b=m\int[n(u+b)-u]\,d\mu_b(u).
$$
The integrand along $e$ is nonnegative and has the indicated lower bound off fixed small polar caps of combined $\mu_b$ mass below $1/2$, by differentiating in $|b|$ up to 1. At zero field $\mu_0=\sigma$. Expanding $n(u+b)=u+(I-uu^T)b+O(|b|^2)$ and using the Lipschitz estimate gives
$$
 V_b=kb+O(|b|^2),\qquad h_0(u)=m u/(1-m),\qquad M_0=D I.           \tag{7}
$$
The functions $K_0$ and $g_0$ are continuous in $u$ by row continuity and (6). For the last formula average the conditional covariance of $w/(1-m)$, using $\mathbb E[w|u]=mu$ and $\mathbb E ww^T=I/3$.

## 3. Diffusive limit and stationary tightness

Write $Z=x+h_b(u)$. Off contact its bounded increment has conditional mean $V_b+O(\beta)$ and conditional covariance $K_b(u)+O(\beta)$ by (6). For any fixed collection the innovations are conditionally independent. At steps incident on contacts these estimates can have bounded errors. On a horizon $t/\beta$, if the initial scaled positions are tight and the number of incident steps is $o_P(\beta^{-1/2})$, the scaled paths obey (4) in the limit along any subsequence with converging initial laws. The driving Brownian motions are independent of one another and of the limiting initial positions.

Here are the details. The martingale formed by centering the increments, scaled by $\sqrt\beta$, has bounded second maximal moment by the squared maximal inequality. $|V_b|\le C|b|$ and bounded $h$ give tight scaled path suprema by discrete Gronwall. Equation (7) now gives the integrated drift in (4) with vanishing uniform error on bounded scaled sets. For the predictable covariance, sum $\beta(K_b-M_b)$ using $g_b$ in (6). Boundary terms are $O(\beta)$, the centered martingale has maximal $L^2$ norm $O(\sqrt\beta)$, changing fields costs $O(\beta)$ in total mean and bad steps cost $O(\beta)$ each. Thus the bracket tends to $DsI$ uniformly in probability with zero cross blocks. Jumps are $O(\sqrt\beta)$ and bracket jumps $O(\beta)$. The [multidimensional martingale functional CLT, Theorem 2.1(ii)](https://arxiv.org/pdf/0712.1929) applies. The same argument under any bounded positive reweighting by a continuous function of the initial scaled positions with limiting mean positive proves the stated independence. The linear integral equation is continuous in the driving paths at continuous limits, by Gronwall.

For a stationary label let $p_i$ be its incident probability. Apply stationarity to $(1+Z^TAZ)^{j/2}$, $j\ge2$, writing $r=|x|$. The first-order term uses the lower bound on $V_b\cdot b/|b|$, the second-order error is $O_j((1+r)^{j-2})$, and replacing $Z$ by $x$ in the gradient costs the same. The error $O_j(\beta(1+r)^{j-1})$ is absorbed for $r$ large and $\beta$ small since $\beta/\min(\beta r,1)\le 1/r+\beta$. Hence
$$
 E[r^{j-1}\min(\beta r,1)]\le C_j E[(1+r)^{j-2}
                 +(1+r)^{j-1}\mathbf{1}_{\rm incident}].              \tag{8}
$$
For a free chain this gives bounded moments of $\sqrt\beta r$ of every fixed integer order. Indeed the estimate at $j+1$ controls $E[r^j;r>1/\beta]$ by $C_j E(1+r)^{j-1}$, and at $j$ controls the remaining $j$th moment by $C_j\beta^{-1} E(1+r)^{j-2}$. At $j=2$ absorb the linear moment by Cauchy and then induct. For an interacting label we only need tightness when its incident probability is small. Use the **first power** $(1+Z^TAZ)^{1/2}$ outside the scale $\beta^{-1/2}$ with a smooth cutoff. Take a convex nondecreasing function of this radius, flat up to $\beta^{-1/2}$, slope one after $2\beta^{-1/2}$ and second derivative bounded by $C\sqrt\beta$. Its Hessian in $Z$ is bounded by $C\sqrt\beta$. The same drift argument gives
$$
 E[\min(\beta r,1);\,r>C_0/\sqrt\beta]\le C(\sqrt\beta+p_i).
$$
On $r>K/\sqrt\beta$ with $K>C_0$ and $\beta<K^{-2}$ the integrand is at least $K\sqrt\beta$. Thus $p_i=O(\sqrt\beta)$ suffices for tightness. If $p_i=o(\sqrt\beta)$, the contact-count hypothesis follows by Markov's inequality. A stationary limit must have the unique stationary Gaussian law of (4), by its explicit linear solution, also jointly for any fixed number of such labels.

At a stationary snapshot for these labels the headings converge jointly to independent $\sigma$, independently of the scaled positions. Over a fixed $L$ steps the positions shift by at most $L\sqrt\beta$, the fields vanish in probability, and the chance of an incident step vanishes. Couple to $P_0$ using the row bound, then let $L$ increase using angular mixing. The same argument works for free stationary particles. All conclusions for labels with uniform bounds hold along arbitrary sequences of label choices. First and second empirical moments of bounded path tests then give the empirical-law assertion (use a countable convergence-determining class), and the two-heading estimate gives vanishing mean square polarization.

## 4. Barriers for visits

We give the estimates behind the powers of $\beta$. We use $\Delta$ for a one-step increment in drift formulas and for the spatial Laplacian in differential expressions, specifying the latter when needed. In this section particles move freely unless stated otherwise. For a pair write
$$
 R=Z_i-Z_j,\quad r=|x_i-x_j|,\quad M=M_{b_i}+M_{b_j},
 \quad G=g_{b_i}(u_i)+g_{b_j}(u_j),\quad v=V_{b_i}-V_{b_j}.
$$
For a single target $z$ use $R=Z_i-z,\ r=|x_i-z|$, with just the $i$ terms in $M,G,v$. Let $s=(R^TM^{-1}R)^{1/2}$. For large $r$ these lengths are comparable uniformly. For radial $f$ set
$$
 F=f(s)+\tfrac12 G:\nabla_R^2 f(s),\qquad B:C=\operatorname{tr}(B^TC).
$$
On shells where derivatives through order three satisfy $|f^{(j)}(s)|\le C_*s^{-1-j}$ for $1\le j\le3$, the one-step drift satisfies
$$
 E[\Delta F\mid{\cal F}]=
 v\cdot\nabla_R f+\tfrac12(f''+2f'/s)
 +O\left(r^{-4}+\beta/r+|v|^2/r^3\right).                           \tag{9}
$$
Here and below shell estimates include a bounded enlargement for the step and the $O(\beta)$ relative metric change. In detail, changing $M$ costs $O(\beta/r)$ in $f$ and $O(\beta/r^3)$ in the Hessian by uniform ellipticity. With $M$ frozen, Taylor's remainder is $O(r^{-4})$. The raw second moment is the sum of the $K$ terms plus $vv^T+O(\beta)$. In the correction, changing $R$ costs $O(r^{-4})$, and the mean increment of $G$ is $M-\sum K+O(\beta)$. This leaves $M:\nabla^2 f$, the ordinary three-dimensional Laplacian in $M^{-1/2}R$. The constants in the error depend on the derivative bounds and model only.

### 4.1. Pair estimates

For a pair $|v|\le C\min(1,\beta r)$. Take
$$
 f_\pm(s)=s^{-1}\ \pm B s^{-2}\ \pm L\beta s .
$$
Their half Laplacians are $\pm(Bs^{-4}+L\beta/s)$. First restrict to $s\ge 2B$ and $L\beta s^2\le1$. Derivative constants there are absolute. The drift contribution and all errors in (9) are bounded by $C(s^{-4}+\beta/s)$, with $C$ independent of $B,L$. Choose $B,L$ larger than this constant with slack. Thus for fixed large $r_0$ and fixed small $\delta_0>0$, whenever $r_0<r<\delta_0/\sqrt\beta$, the plus function has nonnegative drift and the minus function nonpositive drift. Both corrected functions are positive and comparable to $1/r$ there, by enlarging $r_0$ and shrinking $\delta_0$. The constants can include any fixed target radius within $r_0$.

For the upper estimate smoothly cut $f_-$ off to zero between $s=d/\sqrt\beta$ and $2d/\sqrt\beta$, with $d$ fixed sufficiently small. In and near the transition the drift is $O(\beta^{3/2})$ by (9). The corrected value there could have a negative part of size $C\beta^{3/2}$ from the Hessian, so add that constant everywhere. Multiply by a fixed constant large enough to give at least one on $r_0<r\le r_0+3$, and set the value to one for $r\le r_0$. Cap at one. Since $r$ changes by at most 2, every point below the cap uses the smooth formula before taking the next minimum. The result $U$ satisfies
$$
 0\le U\le1,\quad U=1\ (r\le r_0+2),\quad
 U\le C/(1+r)+C\beta^{3/2},\qquad PU\le U+C\beta^{3/2}.             \tag{10}
$$
We can also use $U\le C/(1+r)$ on the support of the cutoff and its constant floor elsewhere. At $\beta=0$ simply omit the cutoff and floor. Stopping at the first visit yields, for a free pair from any state,
$$
 \Pr(\exists\,0\le j\le T:\ r_j<a)\le C/(1+r)+C(T+1)\beta^{3/2}.     \tag{11}
$$
The same stopped argument only needs the free rule until the stopping time.

### 4.2. Uniform steering for a free pair

For fixed finite $R_*,D_*$, from $r\le R_*$ a free pair has a uniformly positive probability of ending beyond $D_*$ in a fixed number of steps. It also has such a probability of entering $B_a$ in a fixed number of steps. Here and in this paragraph take $\beta$ sufficiently small depending on the fixed distances. To see this, first bring both headings within $\alpha/8$ of a common $e$ by the steering in §2. Take $e$ along the first initial field, arbitrary if zero. Both fields stay within $O(\beta(R_*+T))$ of that field over any fixed $T$. For a field magnitude $\ge 1/4$ the two field directions stay close to $e$, and for smaller magnitudes normalization is uniformly stable relative to the initial field. Thus the angular reduction with slack still works, even at a cancellation in the large-field case. Once near $e$, every prescribed heading in a sufficiently small cap about $e$ is available with a uniform probability of tracking it to any fixed small tolerance, by the same estimates. Two fixed different headings there give separation. For approach, the sum of two unit vectors in that open cap fills a ball about the sum of two chosen nonparallel vectors, since their tangent planes span space. Differences of two such sums fill a ball about zero. Repeat sufficiently many two-step blocks to cancel the bounded separation after steering, with total tracking error less than $a/2$. Rotational invariance makes these constants uniform. Only a finite number of steps is required, fixed before decreasing $\beta$.

### 4.3. A single stationary small-ball estimate

For a free stationary particle, any fixed $R_*>0$ and all centers $z$,
$$
 \pi_\beta\{|x-z|\le R_*\}\le C_{R_*}\,(\sqrt\beta+\beta |z|)^3.       \tag{12}
$$
Put $\epsilon=\sqrt\beta+\beta |z|$, assuming it small since otherwise the assertion is trivial. For $r\le c/\epsilon$, $|v|\le C\epsilon$. Use (9) with
$$
 f(s)=s^{-1}-B s^{-2}-L\epsilon\log(\epsilon s).
$$
The half Laplacian is $-B s^{-4}-L\epsilon/(2s^2)$. On $s\ge 2B,\ L\epsilon s\le1$ derivative bounds are absolute and all remaining terms are bounded by $C(s^{-4}+\epsilon/s^2)$. Choose large $B,L$ and use the same cutoff construction at $s=d/\epsilon$, with $d$ small. Since $y|\log y|\to0$ this remains comparable to $1/r$ before cutoff. The resulting $U_z\le1$ equals one on the target ball, is bounded by $C/(1+r)+C\epsilon^3$ and satisfies $PU_z\le U_z+C\epsilon^3$.

From this ball one can reach $U_z<1/2$ in a fixed number $T_*$ of steps with probability at least $p_*>0$. Indeed over fixed times the field is uniformly small there, so steer toward a fixed direction and maintain it long enough to exceed a fixed large distance. These constants are chosen before restricting $\epsilon$ further. Hence
$$
 P^{T_*}U_z-U_z\le C T_*\epsilon^3-(p_*/2)\mathbf{1}_{|x-z|\le R_*}.
$$
Integration proves (12). This cap-and-escape argument will also work for a many-particle stationary upper bound.

## 5. Matching the microscopic stationary density

We need the local statement, uniformly for $\sqrt\beta z\to y$ in the sequential sense,
$$
 \beta^{-3/2}\pi_\beta\{(x-z,u)\in d(w,u)\}
 \ \xrightarrow{\rm vague}\ \rho(y)\,dw\,\sigma(du).                 \tag{13}
$$
This is a limit against compactly supported continuous tests. The same holds for bounded compact continuity sets. We include a proof since neither weak Gaussian convergence nor a fit of swarm size gives (13).

**Form of a limit.** By (12) all subsequential vague limits have uniformly bounded mass in every unit spatial ball, with the same bound for every fixed translate. Invariance passes to the untrapped flight by bounded jumps and uniform convergence of the rows on fixed translated compact sets. Such a locally bounded invariant measure $\lambda$ must be $c\,dw\,\sigma(du)$. Here is an elementary smoothing argument.

Over three steps at zero field, from each starting heading there is a positive subprobability of joint displacement and ending heading of the form
$p\,\phi(w-w_*)dw\,\nu(du')$, with common $p>0$ and a fixed smooth probability density $\phi$ supported in a small ball with $\int|\nabla\phi|^2/\phi<\infty$ (use a squared bump). Centers and final laws may depend on the starting heading. Indeed choose three interior successive headings with the first two nonparallel. The map to their total displacement and last heading has full rank by the two tangent planes. In local coordinates the change of variables with one spare coordinate integrated over a small interval gives a positive density lower bound on a product neighborhood, valid also for nearby starting headings. A finite cover yields the common constants and a measurable choice.

Split successive blocks by independent Bernoulli coins of parameter $p$. Conditional on the coins and the endpoint headings and the residual displacements on failed blocks, the successful blocks contribute independent translates of $\phi$, since absolute position does not affect future transitions. With $j$ successes the density of their sum has $L^1$ translation difference at shift $h$ bounded by $C |h|/\sqrt j$. Indeed its logarithmic derivative is the conditional expectation given the sum of the **average** of the $j$ individual logarithmic derivatives, by differentiating the convolution in each factor. Their means are zero, so Jensen and Cauchy give the derivative bound. For zero successes use total variation norm at most two. This error tends to zero after averaging the coins.

For the infinite measure, the following spatial envelope justifies the integration. The one-step cap density bound and invariance give
$\lambda(Q\times du)\le C\sigma(du)$ for every unit cube $Q$ by enlarging it by one. For each starting heading the evolved difference of a compact test and its translate is bounded pointwise by integrating the translated-density absolute difference against the spatial support indicator times the sup norm. Each translate of that support meets uniformly finitely many cubes. Summing the cube bounds and integrating over the displacement and heading kernels therefore costs at most a fixed multiple of the preceding $L^1$ error. Invariance proves equality on every translate. Translation-invariant locally finite measures are multiples of volume on each angular set, and angular invariance forces $\sigma$ by §2.

**Value of the constant.** It is convenient to shift the spatial coordinate by $h_b(u)$, which tends locally uniformly to $h_0(u)$ and leaves the limiting product unchanged. For the matching computation we may instead use $R=x-z+h_0(u)$ everywhere. Let $F(R)$ be smooth, equal to $1/|R|$ above radius two, and let $\psi$ be a smooth radial cutoff equal to one up to radius one and zero past two. Put $H(R)=F(R)\psi(\sqrt\beta R/\delta)$ for small fixed $\delta$. Test stationarity with
$$
 H(R)+\tfrac12 g_0(u):\nabla^2 H(R).                               \tag{14}
$$
Divide the expectation of its drift by $\beta^{3/2}$. Split by the initial $|R|$ into three parts.

1. On $|R|\le J$ for fixed $J>3$, the limit is $c$ times the integrated untrapped drift of (14) with $H=F$ against $dR\,d\sigma$. As $J\to\infty$ this integral without $c$ tends to $-2\pi D$. Indeed under uniform headings the increment
$\zeta=(w-mu)/(1-m)$ has mean zero and second moment $D I$. In the integral of $F(R+\zeta)-F(R)$ the first two Taylor terms integrate to $(D/2)\int_{B_J}\Delta F=-2\pi D$. The integrated third derivative at any bounded translate is $O(J^{-1})$ by the divergence theorem applied to the Hessian on the boundary. In the correction the unshifted part cancels by invariance of $\sigma$, and the shifted Hessian difference integrates to $O(J^{-1})$ by the same boundary estimate.
2. For $J<|R|<\delta/\sqrt\beta$ the uncut free drift is bounded by $C(|R|^{-4}+\sqrt\beta |R|^{-2})$, by Taylor expansion at zero field as in (9), with $|b|=O(\sqrt\beta)$ and $\Delta F=0$. In a bounded-width strip crossing the cutoff edge the same bound holds by smoothness (all cutoff derivatives vanish at the inner edge, and the third derivative bound suffices). Unit shells have scaled mass at most $C(1+|R|)^2$ by (12) and bounded $h_0$. The total is $O(1/J+\delta)$.
3. In the outer annulus write $w=\sqrt\beta R$, $f_\delta(w)=\psi(w/\delta)/|w|$. For fixed $\delta$ the scaled drift, after integration, tends to
$$
 \int_{\delta<|w|<2\delta}
 \rho(y+w)\left[-kA(y+w)\cdot\nabla f_\delta(w)
                  +(D/2)\Delta f_\delta(w)\right]dw .
$$
In fact the conditional mean increment of $R$ is $m(I-uu^T)b/(1-m)+O(|b|^2)$ by expansion. The second moment and corrector use the zero-field rows up to $O(\sqrt\beta)$ there. Apply the joint stationary weak limit of §3 and $\int uu^T d\sigma=I/3$. Bounded step strips beyond the outer edge give vanishing error by smoothness. The drift integral is $O(\delta)$ for bounded $y$. The Laplacian integrates to $4\pi$ by the inner flux, with uniformly bounded absolute integral by scaling, so this term tends to $2\pi D\rho(y)$ as $\delta\downarrow0$.

Sending $\beta$ to zero along the subsequence, then $J$ to infinity and $\delta$ to zero proves $c=\rho(y)$. The argument works for every moving center sequence on a scaled compact set, proving (13).

## 6. Counting encounters of independent stationary flights

Run independent free stationary paths for $T=\lfloor t/\beta\rfloor$ steps. Call the pair event at step $j$ $B_j$ for a particular pair. By (13), (12), the moment bounds and the heading conclusion of §3,
$$
 \beta^{-3/2}\Pr(B_0)\ \to\ |B_a|\int \rho^2.                       \tag{15}
$$
More precisely, conditioned on $B_0$, the first particle's scaled position, the relative position and both headings converge jointly to independent variables of laws $\rho^2/\int\rho^2$ by volume, uniform in $B_a$, and $\sigma,\sigma$. To see this disintegrate with respect to the first particle, center (13) on it, and use (12) to bound the scaled conditional probability by $C(1+|\sqrt\beta x_1|)^3$. This gives uniform integrability, and also tightness under the conditioning. The boundary sphere has zero volume.

For fixed $h$, conditional on $B_0$ the next $h$ steps converge to the untrapped experiment in (2) by coupling the small fields. Ties have zero probability. Late visits are negligible in the following iterated limit.
$$
 \lim_{h\to\infty}\limsup_{\beta\to0}
 \Pr(\exists\,h\le j\le T:B_j\mid B_0)=0.                           \tag{16}
$$
Indeed (11) at time $h$ bounds the inner limit superior by $C E_0[(1+r_h)^{-1}]$, where the subscript denotes the untrapped experiment. This tends to zero. In that experiment $R$ is a bounded-jump martingale with bracket per step tending in probability to $2D I$ by summing the $g_0$ equation as in §3. Thus the relative displacement divided by $\sqrt h$ has a nondegenerate Gaussian limit, implying escape from every fixed ball in probability. Together with (11) at zero field this also proves finitely many visits almost surely. To see **positive** probability of no return from the specified start, choose an open set of relative positions near the boundary and headings pointing in opposite outward directions. Track those directions for finitely many steps until the right side of (11) at zero field is below $1/2$, without any intervening return. This has strictly positive probability.

Decompose a hit by its **last** time. By stationarity,
$$
 p_T=\Pr\Big(\bigcup_{j=0}^T B_j\Big)
 =\Pr(B_0)\sum_{h=0}^T\Pr(B_1^c\cap\cdots\cap B_h^c\mid B_0)
 \sim t\sqrt\beta\,q_a .                                            \tag{17}
$$
For the average use the fixed-$h$ limit then (16), bounding the first finitely many summands separately. This accounts for rapid returns. The same formula with a bounded continuous test of time and scaled position at the last hit gives, conditionally on a hit, a uniform time on $[0,t]$ independent of a location of density $\rho^2/\int\rho^2$. The fixed-$h$ convergence is uniform over continuous time arguments on compact spatial sets by uniform continuity, so the sum becomes the corresponding Riemann integral. These conclusions also hold at the first hit. By a union bound over $j$ the probability of two visits at least $h$ apart is at most $(T+1)\Pr(B_0)$ times the conditional probability in (16), and displacement in a fixed number of steps is bounded.

The probability that two specified distinct pairs sharing a label both hit is $O(\beta)$. Condition on the entire path of the shared label. The two events are then independent, each with conditional probability at most
$$
 C\beta^{3/2}\sum_{j=0}^T (1+|\sqrt\beta x_j^{\rm shared}|)^3.
$$
The second moment of this bound is $O(\beta)$ by Cauchy and §3. Thus the probability of an overlap is $O(N^3\beta)$, vanishing in the bounded window. Disjoint pairs have independent events.

For completeness, if $S$ counts the free hit indicators $I_i$ indexed by unordered pairs and $S_i$ omits the entire neighborhood of pair $i$ (including itself, all pairs sharing a label), then $I_i$ is independent of $S_i$. For $0\le s\le1$ differentiate $G(s)=E s^S$. In each derivative term replace $s^{S-1}$ on $I_i=1$ by $s^{S_i}$ at cost at most the other neighboring indicators. Then replace $E s^{S_i}$ by $G(s)$ at cost at most the sum of neighborhood probabilities. Consequently
$$
 |G'(s)-(E S)G(s)|\le
 \sum_i\sum_{j\sim i, j\ne i} E I_i I_j+
 \sum_i\sum_{j\sim i} E I_i E I_j=O(N^3\beta).
$$
Integration from $G(1)=1$ and (17) give the Poisson limit, including the zero probability. For divergent $N^2\sqrt\beta$, restrict first to a subset of size $\lfloor K\beta^{-1/4}\rfloor$ and then let $K$ increase. The interacting first contact is identical under coupling up to that contact, proving the claimed survival laws.

## 7. Why the interacting count also has this limit

A free-path calculation alone need not work after the first hit. We prove the needed control in two steps.

**A pair continued in isolation.** Start two particles at distance at most $a$, with bounded scaled starting positions and arbitrary headings. Use their actual interacting rule, ignoring all other labels. Over $[0,t/\beta]$ the number of contact steps is tight and their scaled paths converge along converging initial positions to independent diffusions (4) from those positions. All statements are sequentially uniform over the stated compact sets.

Here is the escape argument for any fixed $\alpha>0$. Choose a fixed large $D_*$ making $C/(1+D_*)<1/4$ in (11). There exist $\epsilon>0$, a fixed integer $L_*$ and $p_*>0$ such that from a contact with both fields below $\epsilon$ in norm, the pair can be at distance above $D_*$ after $L_*$ steps with probability at least $p_*$. We give details since rows centered on nearly cancelling sums can point in quite different directions.

Take one unrestricted step. For any two axes, the probability that the sum of the two fresh headings has norm less than $\lambda$ is at most $C\lambda^2$, by conditioning on one and using the cap density bound. Choose $\lambda$ small. While separated steer both toward a fixed common direction as in §2 until both are within $\alpha/8$, or until the first contact after that unrestricted step. If already in contact after the first step, switch immediately to the common-direction construction below. At each steering step insist also on a sum of norm at least $\lambda$. This costs at most $C\lambda^2$ in conditional probability, less than half the fixed success bound for the steering patches by choosing $\lambda$ sufficiently small. For separated rows the small fields only change the axes by $O(\epsilon+\beta L_*)$. If contact intervenes, the two new axes before noise are both within $O((\epsilon+\beta L_*)/\lambda)$ of the direction of the current sum. At this point use that direction as a new common direction. If no contact intervenes use the fixed direction once both headings are near it.

In either case prescribe two headings symmetric about the common direction, each at angle $\alpha/8$ to it. Track them in small fixed patches for all remaining steps. They remain available for either neighbor decision. At contact the sum points near the common direction, and out of contact each self heading stays close to its own target. The relative displacement has projection at least $\sin(\alpha/8)$ per step along the difference of the targets. The preliminary stage has bounded length and displacement. Thus a fixed total length suffices even if the tracking stage starts early. Choose the preliminary steering duration and patches, then $\lambda$, the total length, and finally small enough $\epsilon,\beta$ to preserve the angular slack. Multiplying the finitely many conditional bounds proves the assertion.

Stop upon leaving the small-field region. At each contact before this stop, allow $L_*$ steps for a trial and look for the next contact at or after its end. Conditional on success the probability of another such contact before the horizon is at most $1/2$ by (11) for small $\beta$, since evolution until return is free. One may run the trial beyond the stop for this estimate, as an earlier stop only helps termination. Up to the stop, the number of trial blocks has a geometric tail with parameter at least $p_*/2$ (one final truncated block is harmless), and contacts cost at most $L_*$ steps per block. The stopped martingale and Gronwall argument of §3 now gives tight stopped scaled path suprema. Exiting would require a scaled position of order $\epsilon/\sqrt\beta$, so its probability vanishes. This proves the claim by §3, including independence of the two limiting innovations.

**Comparing the paths.** For each possible pair that hits in the free system use its free paths through first contact, then continue with the isolated interacting pair. These alternatives can all use the original independent random seeds by label and time, using a measurable cap sampler. Future seeds at first hit are fresh. Alternatives for disjoint pairs are independent before conditioning and remain independent when conditioned just on the two respective hit events. By §6 and the preceding paragraph, conditional on a given pair hitting, its post-hit scaled paths are tight and have the following limit. They start at its limiting first time and common location and run as two independent diffusions (4) thereafter. This follows by conditioning at first hit and sequential uniformity on compact sets, extending a path constantly before its start for convenience. One can generate an extra full horizon after a hit and then restrict it.

There are two possible extra contacts to exclude.

* A continued path meeting a third free path after the hit has total probability $o(1)$ over all choices. First discard the event that some hit pair's continued scaled path exceeds a fixed large bound $K$. Its probability is arbitrarily small for large $K$ by tightness and $\binom N2 p_T=O(1)$. For paths within the bound, conditioning just on the pair and using (12) for an independent third path costs $C_K(T+1)\beta^{3/2}$ per pair hit and third label. The union bound is $O_K(N^3\beta)$.
* Two disjoint hit pairs meeting after both have started their continuations have probability $o(1)$ over all choices. Conditional just on their two free hits, independent limits as above have almost surely no cross-pair coincidence on the common time interval. At its beginning the two positions have independent diffuse laws. Thereafter their difference is a nondegenerate three-dimensional linear diffusion. For example, stop at radius $K$ and use $e^{-Cs}/|Y_1-Y_2|$ up to radius $\delta$ for the difference. The Laplacian term is zero and the drift term is bounded above by $C/|Y_1-Y_2|$. The probability of reaching $\delta$ before the outer stop by time $t$ from nonzero separation $r$ is at most $e^{Ct}\delta/r$. Let $\delta$ decrease and then $K$ increase. Continuity and compactness now give strictly positive minimum limiting separation. The minimum on the overlapping interval is continuous in paths and start times. The conditional chance of coming within scaled distance $a\sqrt\beta$ tends to zero. Multiply by $O(N^4p_T^2)=O(1)$ and use the union bound.

On the complement of these exceptions and the free overlaps, assign the isolated continuations to the disjoint free hits and keep all other paths free. Step by step this is precisely (1), since no unassigned edge arises. Only a tight number of labels change paths. The free empirical path convergence follows by independence and §3, and the snapshot polarization follows from the corresponding free second moment. Changing a tight number of labels leaves both conclusions unchanged for bounded tests. This finishes Theorem 1.

## 8. Stationary contacts in the full model

**Lower bound.** Fix two labels and let $p_{12}$ count any contact incident to either. Suppose along some sequence $p_{12}=o(\beta^{3/2})$. Their joint scaled positions converge to independent stationary Gaussians, with independent uniform headings, by §3. Also for every fixed $R_*$,
$$
 \Pr(r\le R_*)\le C_{R_*}p_{12}.                                   \tag{18}
$$
Indeed §4.2 gives a fixed chance of a free pair contact within a fixed number of steps from that set. Until either label interacts the pair follows the free rule. An earlier third-label contact already counts. Apply stationarity and a union bound.

Take the **plus** function $F$ of §4.1, extended boundedly for small $r$ (a smooth modification in $s$ below a fixed constant suffices). Multiply the corrected expression by $\chi_\delta(\sqrt\beta R)=\psi(\sqrt\beta R/\delta)$, with the cutoff of §5 and $2\delta$ sufficiently below $\delta_0$. Denote this factor by $J$. The test is uniformly bounded. The stationary mean of its drift calculated using the free transition differs from zero by $O(p_{12})$, because only incident states change the one-step law. In
$$
 E[\Delta(JF)]=E[J\Delta F]+E[F\Delta J+\Delta F\Delta J]             \tag{19}
$$
use that free transition for increments and the actual stationary law initially. The first term is at least $-C p_{12}$ by (9), the sign choice, and (18) for the bounded exceptional region.

We compute the second term divided by $\beta^{3/2}$. Write $y=\sqrt\beta R$, $M_*=2D I$, $s_*(y)=|y|/\sqrt{2D}$ and
$$
 f_*(y)=1/s_*(y)+L s_*(y),\qquad
 \rho_*(y)=\text{density of }\mathcal N(0,2\Sigma).
$$
Its limit is
$$
 \int \rho_*(y)\left\{
 f_*(y)\left[-kAy\cdot\nabla\chi_\delta+
                    D\Delta\chi_\delta\right]
 +2D\nabla f_*(y)\cdot\nabla\chi_\delta\right\}dy .                  \tag{20}
$$
To verify this only the cutoff annulus and a bounded-step enlargement matter. $F/\sqrt\beta$ there tends in probability to $f_*$ evaluated at $y$ up to vanishing error. The conditional mean of $\Delta R$ divided by $\sqrt\beta$ is $-kAy+o_P(1)$ by (7) and tightness of each scaled position, and is uniformly bounded there by Lipschitz continuity in the field **difference**. The raw second moment is $K_{b_1}+K_{b_2}+O(\beta)$ on the annulus, which averages to $2D I$ against limiting position tests by §3. Taylor expansion of $\Delta J$ now gives the first part. For the cross term, $\Delta F$ equals its spatial linear term at frozen $M$ plus $O_\delta(\beta^{3/2})$ on the annulus, since changing $M$ costs $O(\beta/r)$ and the entire correction is $O(r^{-3})$. Its spatial gradient divided by $\beta$ converges there to $\nabla f_*$ with bounded errors tending to zero in probability. Multiplying by the linear term of $\Delta J$ gives the second part. These bounds justify passage under the expectation without a scaled moment assumption for the interacting pair.

As $\delta\downarrow0$ the drift contribution and the $L s_*$ contributions are $O(\delta^2)$. For the singular part the two diffusion terms combine into $D\sqrt{2D}\Delta(\chi_\delta/|y|)$ on the annulus. The integral there without the density is $4\pi D\sqrt{2D}$, with absolute integral uniformly bounded. Thus (20) tends to $4\pi D\sqrt{2D}\rho_*(0)>0$. Fix small $\delta$ to make (20) positive. This contradicts (19) and the assumed little-oh bound. Since the argument allowed arbitrary labels, laws and sizes along the sequence, the lower constant is uniform.

**Upper bound.** Form $\Psi=\min(1,\sum_{i<j}U_{ij})$ using (10) with $r_0>a$. If $\Psi<1$ all transitions are free. Otherwise $\Psi$ cannot increase. Therefore
$$
 P\Psi\le\Psi+C N^2\beta^{3/2}.                                     \tag{21}
$$
For $\alpha>\pi/2$ there are constants $c_0,p_0>0$ such that for any desired unit direction and any row axis, projection on that direction is at least $2c_0$ with probability at least $p_0$. This follows from a cap's reaching strictly into the opposite hemisphere and compactness. Thus any straight path of speed at most $c_0$ starting at a particle's position can be tracked to bounded error with conditional success probability at least $p_0$ per step. Choose the projection against the current tracking error. The squared error changes by at most $-2c_0|\mathrm{error}|+(1+c_0)^2$ on success, giving a uniform bound $B_0$ by induction.

Take $T=\lceil K N^2\rceil$ for a fixed large $K$. There exist targets in balls of radii $c_0 T$ about the respective starts with sum of inverse pair distances at most $C N^2/T$. Indeed choose independent uniform targets therein. Conditional on one target, integration of $1/|x-y|$ in the other ball is bounded after averaging by $C/T$ (split at distance $c_0T$). Some deterministic choice attains the average bound. For $K$ sufficiently large all distances exceed $4B_0$ and after tracking the sum is at most twice that bound. By (10), $\Psi\le1/2$ then, provided $C N^2\beta^{3/2}\le1/4$ after adjusting constants. Otherwise the desired upper bound is trivial with a larger constant. The simultaneous tracking probability is at least $p_0^{NT}$. Conditioning on each initial state is sufficient, since the resulting probability bound is uniform.

At a contact $\Psi=1$, so $P^T\Psi-\Psi\le-p_0^{NT}/2$ there. Elsewhere use the iterated (21). Stationarity yields $p\le 2CT N^2\beta^{3/2}p_0^{-NT}$, proving (5). In the stated growth regime this is $\beta^{3/2-o(1)}$. A union bound over the horizon and §3 give all remaining stationary claims.

## 9. A constraint on the proposed critical scaling

This argument does not require diluteness, Gaussian statistics or wide caps. Work in dimension $d=2$ or $3$ with a fixed unit step and any time-stationary law. For the lower bound on susceptibility assume independent fresh noise with each conditional velocity mean of norm at most $m<1$, as for a fixed positive cap angle or a planar uniform arc of positive width. Center positions and velocities at each time, writing $X_i=x_i-\bar x$, $w_i=u_i-\bar u$, $s^2=N^{-1}\sum|w_i|^2=1-|\bar u|^2$, $v_i=w_i/s$ (take zero at $s=0$). Use exactly the cumulative convention of [the review, Eqs. (2) and (4)](https://arxiv.org/pdf/2602.10242),
$$
 Q(r)=E\frac1N\sum_{i\ne j}v_i\cdot v_j\,\mathbf{1}_{|X_i-X_j|<r},
 \qquad \chi=\sup_r Q(r).
$$
The supremum is **outside** the stationary expectation. In particular $\chi\le N-1$ by Cauchy. Suppose $X_i/L$ for a uniformly sampled particle is tight along a sequence, $L\to\infty$.

For any smooth compactly supported vector test $g$, there is a constant $C_g$ such that
$$
 E\left|\frac1N\sum_i w_i\cdot g(X_i/L)\right|^2
 \le C_g(1+\chi)/N.                                                  \tag{22}
$$
To see this first use the vector measure $\mu=N^{-1}\sum_i v_i\delta_{X_i/L}$. For a nonnegative smooth radial decreasing bump $b$ of integral one and $b_h(y)=h^{-d}b(y/h)$, $b_h*b_h$ is radial nonincreasing by layer cake and the monotonicity of ball intersection volume with separation (slice along the line of centers). Expanding the square and writing this kernel as a positive mixture of distance cutoffs gives
$$
 E\|b_h*\mu\|_2^2\le (b_h*b_h)(0)(1+\chi)/N .
$$
The one accounts for the diagonal. To remove smoothing, use Fourier transform $\widehat f(q)=\int e^{-iq\cdot y} f(y)dy$. Since $|\widehat b|$ is bounded below near zero, Plancherel with $h$ a small constant divided by $R$ gives $E\int_{|q|\le R}|\widehat\mu|^2\le C R^d(1+\chi)/N$ for $R\ge1$. Integrate against $\widehat g$ by Cauchy on the unit ball and successive dyadic shells. Their $L^2$ contributions to the scalar pairing are summable by rapid decay. Finally $s\le1$ gives (22).

For a scalar smooth compact test $f$, put $P_f(j)=N^{-1}\sum f(X_i(j)/L)$. Because $X_i(j-1)=X_i(j)-w_i(j)$ the backward Taylor formula and (22) give
$$
 \|P_f(j)-P_f(0)\|_{L^2}\le C_f j
 \left[L^{-1}\sqrt{(1+\chi)/N}+L^{-2}\right].                       \tag{23}
$$
The same bound holds for the $L^2$ norm of the maximum absolute change up to $j$, by summing absolute increments.

To absorb the last term, use $f_R(y)=|y|^2/2$ on $|y|\le R$, smoothly cut off at $2R$ by dilation of one fixed bump. Its Hessian is uniformly bounded in $R$. Conditional independence implies $E s^2\ge(1-m^2)(1-1/N)$ by expanding the square of $\bar u$. Since $|w_i|\le2$, tightness permits choosing a fixed $R$ so that $E N^{-1}\sum w_i^T\nabla^2 f_R(X_i/L)w_i$ is bounded below by a positive constant for $N\ge2$. Stationarity and the second-order backward formula yield
$$
 E\,N^{-1}\sum_i w_i\cdot\nabla f_R(X_i/L)
 =\frac{1}{2L} E\,N^{-1}\sum_i w_i^T\nabla^2 f_R(X_i/L)w_i
   +O_R(L^{-2}).
$$
By (22), $1+\chi\gtrsim N/L^2$. This proves Theorem 3. It concerns the density **shape** after translation removal. It also excludes an order-one spatially resolved centered current when $\chi=o(N)$.

For the specific finite-size hypothesis $N\asymp L^d$, $L\asymp\xi\asymp\beta^{-\nu}$, $1+\chi\asymp\beta^{-\gamma}$ with $\nu>0$, this gives
$$
 d-2\ \le\ \gamma/\nu\ \le\ d,\qquad
 z_{\rm shape}\ \ge\ 1+\tfrac12(d-\gamma/\nu)                       \tag{24}
$$
if some fixed probe has order-one rms change by order $L^{z_{\rm shape}}$ steps. More generally replace $d$ in (24) by the exponent relating $N$ to $L$. For the central 3D values in [Table I of the review](https://arxiv.org/pdf/2602.10242) the lower bounds are $315/218$ (isotropic, $0.436,0.92$) and $89/70$ (anisotropic, $0.35,0.86$). Inserting the quoted velocity exponents $1.01,1.06$ in (23) would give vanishing changes on those velocity time scales, **if** those static laws hold in the indicated joint limit. The anisotropic comparison in the review includes a fixed-$N$ noise scan, so this is only a scaling diagnostic. In 2D the central ratio $0.78/0.30=2.6$ already exceeds two. Thus those central powers cannot all persist together with $N\asymp \xi^2$ and this susceptibility. The [planar study](https://www.mdpi.com/1099-4300/25/12/1644) itself flags susceptibility convergence difficulties. No assumption equating the density and velocity times was used.

## 10. Velocity correlations in the dilute stationary limit

Assume $\alpha>\pi/2$, $N\to\infty$, $N^3=o(\log(1/\beta))$ and any interacting invariant law. Keep the centered definitions of §9. For fixed $q\in\mathbb R^3$ use
$$
 C_\beta(q,j)=E\frac{1}{N}\sum_{i,l}v_i(0)\cdot v_l(j)
 \exp\{\mathrm{i}\sqrt\beta q\cdot(X_i(0)-X_l(j))\}.
$$
The angular average in $q$ is the sinc correlation of [Eq. (3) in the review](https://arxiv.org/pdf/2602.10242) at wave number $\sqrt\beta |q|$. We claim
$$
 \sqrt N\,\bar u\Rightarrow{\cal N}(0,I/3),\quad
 N E|\bar u|^2\to1,\quad \chi\to0,\qquad
 \sup_{j\ge0}\left|C_\beta(q,j)-m^j(1-e^{-q^T\Sigma q})\right|\to0 .    \tag{25}
$$
For $q\ne0$ the zero-lag limit is positive, giving the normalized assertion. For the angular average replace the spatial factor by its angular average, which is again positive at every nonzero scaled wave number. The mean polarization is asymptotic to $2\sqrt{2/(3\pi N)}$ by uniform integrability and radial Gaussian integration.

**Replacing short heading histories.** From the first-power drift estimate in §3, $E\min(|b_i|,1)=O(\sqrt\beta)$ uniformly. On any block of $h$ steps, couple the true headings to independent $P_0$ chains started from the actual headings at the block start. The probability of a mismatch is at most $C h(N\sqrt\beta+p)$ by the cap row bound comparing with field zero, stationarity and a union bound up to first failure. This is an averaged error estimate. Conditional on the starting state the ideal chains have the product transition. One may implement the coupling by sampling the common part of the two laws first and their residuals otherwise. Keep the true past unchanged.

Let $b_*$ be an integer of order $\log(1/\beta)$ large enough to mix the single untrapped heading from every start to total variation error $\le\beta$ by §2. After these steps one can replace the ideal headings by independent uniform headings, also independent of the initial history, and then evolve them with $P_0$. Up to $2b_*$ total steps the cost is
$$
 \varepsilon_\beta=C b_*(N\sqrt\beta+p)+N\beta .
$$
All fixed powers of $N$ times this quantity tend to zero. This gives the two polarization limits by the ordinary iid central limit theorem and the identity $E|\bar u|^2=1/N$ for independent uniform headings, since the real squared polarization is bounded by one.

**Distance cutoffs.** The weak Gaussian limit by itself would not permit summing the errors of $N(N-1)$ sharp distance cutoffs. For any fixed pair and any time, uniformly in the radius $r$, we have
$$
 \Pr\big(\big||x_i-x_l|-r\big|\le 2b_*\big)
       \le C(1+b_*)\beta^{1/6} \qquad(i\ne l).                       \tag{26}
$$
Run just these two headings from $\lfloor\beta^{-1/3}\rfloor$ steps earlier, using the same untrapped coupling with mismatch probability $O(\beta^{1/6})$ for two labels. Given the initial state, use the three-step splitting of §5 on the first ideal path, with $\phi$ chosen a product of three smooth squared one-dimensional bumps on Cartesian axes supported in the small ball. The number of successes is at least a fixed fraction of the block count except with probability $O(\beta^{1/3})$ by Chebyshev. Conditional on the split data described in §5, the second independent flight and any leftover steps, the difference is a translate of a sum of independent product bumps. Each coordinate density is bounded by $C/\sqrt{n}$ for $n$ successes, by the $L^1$ derivative estimate in §5 in one dimension and integration from $-\infty$. The three coordinates remain independent under this conditioning. Partition the shell by a coordinate with largest absolute value and its sign. Along that coordinate with the others fixed, the norm is monotone on the specified half-line and its absolute derivative is at least $1/\sqrt3$ where that coordinate is largest. Each slice has length at most $4\sqrt3 b_*$. Integrating over the other two coordinates and summing the six bounds proves (26).

In $Q(r)$ freeze each pair's positions $b_*$ steps earlier. The change of a cutoff requires the event in (26), and $|v_i|\le\sqrt N$. Thus the total absolute error is $O(N^2(1+b_*)\beta^{1/6})=o(1)$. Replace the final headings by independent uniform ones using the short-history argument at additional cost at most $2N\varepsilon_\beta$, since any such normalized pair sum divided by $N$ has magnitude at most $N$. Conditional on the old positions, the ideal normalized headings have diagonal second moment one and off-diagonal dot product expectation $-1/(N-1)$ by permutation symmetry and zero sum. The frozen expression therefore lies between $-1$ and zero. Hence the positive part of the actual cumulative curve is uniformly $o(1)$. At very large radii $Q(r)$ tends to $-1$ for each $N$ by the same zero-sum identity. More precisely,
$$
 \sup_{r\ge0}\left|Q(r)+\Pr(|G_1-G_2|<\sqrt\beta r)\right|\to0,       \tag{27}
$$
where $G_1,G_2$ are independent $\mathcal N(0,\Sigma)$. Indeed the frozen expression is the negative expected fraction of ordered distinct pairs inside $r$. Section 3 and Theorem 2 give the limiting continuous distribution of the scaled distance uniformly in label choices. Monotonicity and a finite quantile grid make the convergence uniform in thresholds. In particular $\chi\to0$.

**All lags of the Fourier correlation.** Write $C_\beta$ using the complex phases as above. For $j\ge b_*$ freeze only the final positions at $j-b_*$. Each centered displacement costs at most $2b_*$ in length, so the error is bounded by $2N |q|\sqrt\beta b_*$. Replace the final headings by independent uniform ones at cost $2N\varepsilon_\beta$. Their centered normalized versions have zero conditional mean given the history through $j-b_*$, so this frozen expression vanishes.

For $0\le j<b_*$ start the block $b_*$ steps before zero (equivalently shift the observations forward by stationarity). Freeze both sets of positions at its start and use the ideal stationary untrapped heading chains at times zero and $j$, independent of these positions. The error is at most $6N|q|\sqrt\beta b_*+2N\varepsilon_\beta$. By permutation symmetry and centering, the ideal dot products have diagonal mean $a_N(j)$ and off-diagonal mean $-a_N(j)/(N-1)$. Moreover $|a_N(j)-m^j|\le 2\sqrt{2/N}$ uniformly in $j$. Indeed $E|v_i-u_i|^2=2E(1-s)\le 2/N$ for independent uniform snapshots by summing over labels, and $E[u_i(0)\cdot u_i(j)]=m^j$ for the ideal chain. Cauchy gives the bound. The frozen expression is exactly
$$
 a_N(j)\frac{N}{N-1}
 \left(1-E\left|\frac1N\sum_l e^{i\sqrt\beta q\cdot X_l}\right|^2\right).
$$
The modulus removes the common shift. The pair limit gives the factor in (25), and $m^{b_*}\to0$ covers the remaining lags. All bounds also permit angular integration, since the frozen expression is uniformly bounded by $N/(N-1)$ and the errors are uniform at fixed $|q|$. This proves Theorem 4.

## 11. Boundary of the result

The limits in Theorem 1 use a specified product preparation and a time of order $\beta^{-1}$. Theorem 2 uses actual invariant states but its joint upper estimate allows only very slow growth and wide caps. In the Gaussian limit the spatial and temporal powers $1/2$ and $1$ in $\beta^{-1}$ describe positions and the trap clock. Neither gives a velocity-correlation or tangent exponent. At a fixed density with $N\asymp\xi^3$ and the quoted $\nu$, $N^2\sqrt\beta$ would diverge. For the product preparation the first-contact probability on any fixed positive fraction of the trap clock then tends to one. Theorem 3 still applies under its own hypotheses, but does not determine the distribution of locally aligned clusters, a stationary current correlation, the sign of a common-noise Lyapunov exponent, or the existence of any of the critical curves. No selection of a critical limiting measure or derivation of $\nu,\gamma,z$ or the Lyapunov power is claimed.

The analytic arguments use standard measure compactness, total variation contraction, conditional expectations, calculus including the submersion and divergence theorems, elementary Fourier analysis, spherical harmonics as identified in Appendix A, the iid central limit theorem, martingale inequalities and the functional CLT identified in §3, and the stopped diffusion formula in §7. The Poisson, local matching and encounter arguments are given here. The accompanying program checks finite exact identities and inequalities used in the analysis. Infinite limits and stochastic estimates require the proof above.

## Appendix A. An effective encounter coefficient

The no-return probability in (2) admits bounds independent of any numerical sampling.
$$
 \boxed{\displaystyle \frac{1-m}{2(1+6a^2/5)}\le e_a\le
 1-\int_0^{\min(2,2a)}
 \frac{r}{2}\frac{(4a+r)(2a-r)^2}{16a^3}\,dr .}                    \tag{28}
$$
For $a=1$ and $\alpha\ge\pi/2$ this implies $5/44\le e_1\le4/5$. This also gives explicit bounds on the exponential rate in (3) at every fixed angle. The lower bound uses an energy comparison in the joint space of position and both headings.

Start the untrapped pair with position variable $x$ equal to its separation vector. The product of volume and $\sigma^{\otimes 2}$ is invariant. On its $L^2$ space the transition on tests is $P=K U$, where $U f(x,u,v)=f(x+u-v,u,v)$ is unitary and $K=P_0\otimes P_0$ acts on headings. Write $\Pi$ for averaging both headings.

The operator norm of $K$ off angular constants is at most $m$. Indeed by the standard [spherical harmonic decomposition and Funk–Hecke formula](https://arxiv.org/pdf/1803.10515#page=4), for $c=\cos\alpha$, the degree $j\ge1$ single-heading eigenvalue is
$$
 \frac1{1-c}\int_c^1 P_j(s)\,ds
   =\frac{(1+c)P_j'(c)}{j(j+1)} ,
$$
using the Legendre equation with $P_j(1)=1$. The absolute derivative is bounded by $j(j+1)/2$. Differentiate the generating function in $c$ to get
$t(1-e^{i\alpha}t)^{-3/2}(1-e^{-i\alpha}t)^{-3/2}$.
Each coefficient in absolute value is bounded by its value at $\alpha=0$ by the positive binomial coefficients, and $t(1-t)^{-3}$ gives the stated bound. Products give the two-heading assertion.

For any $f$,
$$
 \operatorname{Re}\langle f,(I-P)f\rangle
 \ \ge\ \tfrac12\|\Pi f-\Pi U f\|^2+
 \tfrac{1-m}{2}\big(\|(I-\Pi)f\|^2+\|(I-\Pi)Uf\|^2\big).
$$
Expand and apply the angular norm bound and $2ab\le a^2+b^2$. In spatial Fourier variables, the two discarded constant directions in the last two norms are unit vectors $1$ and $\exp(-iq\cdot(u-v))$ of inner product $b(q)=(\sin |q|/|q|)^2$. The sum of their rank-one projections has norm $1+b(q)$ by the two-by-two Gram matrix. The energy is therefore at least
$$
 \tfrac{1-m}{2}\int (1-b(q))|\widehat{\Pi f}(q)|^2\,\frac{dq}{(2\pi)^3}.
$$

Let $f_n$ be the probability to hit $B_a$ by time $n$ including time zero. It has bounded spatial support, is one on the ball, and outside it $P f_n=f_{n+1}\ge f_n$. Hence its energy is at most $|B_a|$ times the chance of no return during steps $1,\ldots,n+1$ from the initial law of (2). On the other hand pair $\Pi f_n$ with $\mathbf{1}_{B_a}$ in Plancherel and apply weighted Cauchy–Schwarz. The energy is at least
$$
 \frac{(1-m)|B_a|^2}{2\int |\widehat{\mathbf{1}}_{B_a}(q)|^2
                  (1-b(q))^{-1}dq/(2\pi)^3}.
$$
For $r>0$ one has $(1-\operatorname{sinc}^2 r)^{-1}\le 1+3/r^2$. Equivalently $(1+r^2/3)\sin^2 r\le r^2$. For $r^2\ge3/2$ use $\sin^2 r\le1$, and below that use the alternating upper bound $r^2-r^4/3+2r^6/45$ from $(1-\cos 2r)/2$. The Fourier multiplier $1/|q|^2$ has kernel $1/(4\pi|x|)$ (equivalently integrate the heat kernel in time). Its ball integral against a unit density at $|x|\le a$ is $a^2/2-|x|^2/6$, by radial integration. Averaging this over the ball gives $2a^2/5$. Thus the denominator integral without the factor two is at most $|B_a|(1+6a^2/5)$. Let $n$ tend to infinity for the lower bound.

For the upper bound, the first two new headings are independent uniform marginally, so the relative increment length has density $r/2$ on $[0,2]$. The overlap fraction of balls distance $r\le2a$ apart is $(4a+r)(2a-r)^2/(16a^3)$, by integrating two spherical caps of height $a-r/2$. Subtract this first-return probability from one. This completes the independent enclosure of the microscopic factor.
