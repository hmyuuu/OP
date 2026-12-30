# What Euclidean vacuum polarization and the pion radius force in an energy correlator

**PC-11338 · Partial Result**

## 1. Result and scope

This is a calculation of **inequalities for inclusive angular distributions** in isospin-symmetric three-flavor QCD. Inputs are published Euclidean lattice estimates of the subtracted electromagnetic vacuum polarization and the slope of a pion matrix element. The output includes the beam-angle distribution, two wide-angle tails, endpoint masses and an entire sequence of angular moments. All numerical inequalities are conditional on the explicit input ranges in §8 and on the physical and analytic assumptions below.

For example, for the response $K_{2,9}$ defined below we obtain

$$
 a_{\mathcal E}\ge -0.482,\qquad
 \Pr_{\rm EEC}(\chi=\pi)\ge 0.006,\qquad
 \Pr_{\rm EEC}(\chi\ge \pi/2)\ge 0.0913,\qquad
 \Pr_{\rm EEC}(\cos\chi\le-1/3)\ge 0.0230 .
$$

The first endpoint is an atom, with ordered pairs and self-pairs included in the normalization. This response peaks at about $1.107$ GeV in the $dQ$ convention and has long tails. We also treat responses supported **only** between 1 and 3 GeV. There the analyticity bound on the two-pion fraction is very small. We quantify that loss of information and prove a sharp result for the relaxation with one Euclidean integral.

The new construction proposed here combines three operations.

1. Reserve a rigorously bounded part of the inclusive Euclidean spectral integral for a channel of known angular shape. For a normalized measurement restricted to an energy window, solve the extremal problem for the **fraction** in that window.
2. For angular statistics with an eventwise lower bound, use the form factor only on the difference between the channel value and that bound. This avoids double counting. We characterize the best possible certificate in a relaxation with any finite set of Euclidean moments.
3. Use the mass gap and the geometry of momentum closure to construct lower bounds that can be integrated with a handful of spacelike polarizations. The analysis keeps the massive calorimetric energy weights.

The calculation here uses no additional timelike form-factor data or phase shifts and fits no resonance model or high-energy spectral tail. The inputs inherit the analysis choices of the lattice studies, including their treatments of finite-volume effects and short distances. The full detector-inserted QCD matrix element remains unevaluated. §10 gives an explicit ambiguity and §11 specifies the remaining gap.

## 2. Observables and physical hypotheses

Take $Q=\sqrt{s}$, in GeV. Work at leading order in the external electromagnetic coupling with a transverse virtual photon from unpolarized, massless incoming leptons. Use the conserved current with charges $(2,-1,-1)/3$ on $(u,d,s)$, $m_u=m_d$, in infinite volume and the continuum. Remove QED radiation, weak decays and electroweak exchange. Use a positive spectral measure denoted $R(s)\,ds$, with $R$ in units of the massless Born muon cross section. This notation permits atoms.

**Physical inputs assumed throughout.**

* Use the standard unitarity sum over outgoing hadronic states and the ideal inclusive calorimeter prescription. Each event has finitely many particles of masses at least $m=m_\pi$, the lightest mass, $\sum E_i=Q$, $\sum \mathbf p_i=0$, and almost surely no exactly stationary particle. Assume no subthreshold vector poles. Set $t=4m^2$. Use the same hadron and decay conventions for both correlators. In a massive theory the calorimeter must collect slow particles too. We assume the all-arrival-times energy measurement, without equating a strict fixed-retarded-time null limit on massive states with this measurement.
* Use rotational covariance, parity conservation and the spin-one current amplitude. At fixed intrinsic event configuration and after summing unobserved spins, the real symmetric spatial response in the event frame is positive semidefinite. Only its symmetric part contributes for the chosen beams.
* Assume the once-subtracted positive spectral representation and the crossed pion form factor described in §3. Assume the Hardy-space regularity specified in §4. We take these as physical and analytic hypotheses without deriving them from a construction of continuum QCD.

For $n_i=\mathbf p_i/|\mathbf p_i|$ and $w_i=E_i/Q$, define the probability measures
$$
 U_X=\sum_i w_i\delta_{n_i},\qquad
 V_X=\sum_{i,j} w_iw_j\delta_{n_i\cdot n_j}.
$$
The angular variable in $V$ is $x=\cos\chi$, with $x=+1$ at zero separation. The contact includes the self-pairs with weight $S_X=\sum_i w_i^2$. A bin in $\chi$ is evaluated by taking its preimage in $x$. All bound statements use the indicated inclusive or strict endpoints.

Let $\langle\cdot\rangle_s$ be the conditional event average at energy $\sqrt{s}$. For a response $K\ge0$ with finite, positive total $B_K=\int K R\,ds$, use
$$
 [A]_K=\frac{\int K(s)\langle A\rangle_s R(s)\,ds}{B_K},
 \qquad U=[U_X]_K,\qquad V=[V_X]_K .
$$
The $Q$ normalization is applied event by event. A histogram constructed from $R(Q^2)\,dQ$ uses the extra factor $2QK(Q^2)$. Experimental event counts would also require the corresponding luminosity, cross-section and acceptance corrections. A response flat in $R\,dQ$ uses $K=1/(2Q)$ on its support. The averaging therefore gives a ratio of integrated rates.

### Beam-angle convention

Write $H$ for the symmetric response normalized to trace one for a given intrinsic configuration, discarding zero-rate configurations. When the event is rotated by $O$, its relative orientation density with respect to uniform rotations is $\frac32(1-b^TOHO^Tb)$, where $b$ is the beam unit vector. This follows by contracting with $I-bb^T$ and averaging the contraction over rotations. Holding $On_i=n$ fixed and averaging the remaining rotation sends $OHO^T$ to
$h_i nn^T+(1-h_i)(I-nn^T)/2$, with $h_i=n_i^THn_i$. Hence
$$
 \frac{dU}{d\Omega}(n)=\frac{1-a_{\mathcal E}P_2(b\cdot n)}{4\pi},\quad
 a_{\mathcal E}=[a_X]_K,\quad
 a_X=\sum_i w_i\,\frac{3h_i-1}{2}\in[-1/2,1],
 \quad P_2(u)=(3u^2-1)/2 .
$$
Here the averages of intrinsic invariants include the rotation-integrated production rate. For $\pi^+\pi^-$ the spatial current is parallel to the pion axis so $h_i=1$ and $a_X=1$. The two energies are equal. Write $p$ for the fraction of this channel in $B_K$. For any proved $p_0\le p$,
$$
 \boxed{\ a_{\mathcal E}\ge(3p_0-1)/2,\qquad
 V\ \ge\ \tfrac{p_0}{2}(\delta_{-1}+\delta_1)\ } .                         \tag{1}
$$
The measure inequality holds on every Borel set. For example the one-point density has the lower envelope $p_0(1-P_2)/(4\pi)$, with sharper two-sided envelopes obtained by substituting both ends of $[(3p_0-1)/2,1]$ in the density and sorting.

Let $C_\ell=\int P_\ell(x)\,dV(x)$ for Legendre polynomials with $P_\ell(1)=1$. The spherical harmonic addition theorem gives a nonnegative sum of squares $\frac{4\pi}{2\ell+1}\sum_m|\sum_i w_i Y_{\ell m}(n_i)|^2$ eventwise. Thus $C_{2k}\ge p_0$ for every $k$. For $M=\sum_i w_i n_i n_i^T$, the event quadrupole equals $\frac32\operatorname{tr}(M-I/3)^2$. Also $a_X=\frac32\operatorname{tr}((H-I/3)(M-I/3))$. Since $\operatorname{tr} H^2\le1$, Cauchy–Schwarz gives $a_X^2\le C_{2,X}$. Subtract a subpopulation of mass $p_0$ of two-pion events and apply Jensen's inequality to the rest. For $p_0<1$ this proves
$$
 C_2\ge p_0+\frac{(a_{\mathcal E}-p_0)^2}{1-p_0}.                         \tag{2}
$$
These statements leave odd moments free to be nonzero. For massive particles $\sum w_i n_i$ need not vanish.

There is also a useful **open** bin. The graph on the event with edges $-1<x<-1/2$ is triangle-free, since the squared norm of the sum of three unit vectors with all three dot products below $-1/2$ would be negative. For a triangle-free graph the ordered edge sum is at most $1/2$. Indeed two nonadjacent positive-weight vertices can have all their joint weight moved to whichever has larger neighbor weight without decreasing the edge sum. Iterating leaves a clique of size at most two, yielding the claim. The pion event has no edge here. Therefore $V((-1,-1/2))\le(1-p_0)/2$.

## 3. Euclidean normalization

Write $P(c)=\bar\Pi^{\gamma\gamma}(c)$ with **spacelike** squared momentum $c$ in $\mathrm{GeV}^2$, positive subtraction convention, $P(0)=0$. The representation assumed is
$$
 12\pi^2P(c)=\int_t^\infty \left(\frac1s-\frac1{s+c}\right)R(s)\,ds .
$$
In the Euclidean time representation $P(c)=\int_0^\infty G(\tau)(\tau^2-4\sin^2(\sqrt c\,\tau/2)/c)\,d\tau$ for $c>0$, with $G$ the negative spatial-current trace at zero momentum divided by three in the Euclidean convention of [the lattice HVP study, Eqs. (2.5), (2.11)–(2.12)](https://arxiv.org/pdf/2511.01623). The dispersion formula follows by integration of its Adler relation from zero. Thus
$$
 K_{ab}=\frac{b-a}{(s+a)(s+b)},\quad 0\le a<b,\qquad
 B_{ab}=12\pi^2(P(b)-P(a)).                                              \tag{3}
$$
For $a>0$ the unconstrained peak of $2QK_{ab}$ occurs at $Q^2=(\sqrt{(a+b)^2+12ab}-a-b)/6$, by differentiating. This is a peak of the kernel alone. It gives no indication of the fraction of events inside a cut.

Use $\langle \pi^+\pi^-|J^\mu|0\rangle=(p_+-p_-)^\mu F(s+i0)$ with $F(0)=1$ by charge normalization, and $F'(0)=f$ in the timelike variable. The crossed spacelike slope is $-f$. For clarity the Born amplitude contracts $(p_+-p_-)$ with the lepton current times $e^2 F/s$. The spin-averaged spatial lepton tensor is $s(I-bb^T)/2$ from the massless Dirac trace. With $\beta=\sqrt{1-t/s}$ the squared amplitude is $e^4\beta^2\sin^2\theta\, |F|^2/2$. Multiplication by the two-body rate factor $\beta/(64\pi^2s)$, integration of $\sin^2\theta$ over $4\pi$, and division by $4\pi\alpha_{\rm em}^2/(3s)$, $e^2=4\pi\alpha_{\rm em}$, give
$$
 R_\pi(s)=\tfrac14(1-t/s)^{3/2}|F(s+i0)|^2,\qquad R\,ds\ge R_\pi\,ds .    \tag{4}
$$
The spin trace and two-body rate convention are standard Born kinematics. Positivity is channel inclusion, also above the inelastic threshold. There is no elastic-saturation hypothesis.

## 4. Two Taylor coefficients and positive reweighting

Take $F$ holomorphic on the plane slit from $t$ to infinity, real analytic under conjugation, with a.e. boundary values. Map the disk to the slit plane by
$$
 s(z)=4tz/(1+z)^2,\quad
 A_c=(\sqrt t+\sqrt{t+c})/2,\qquad r_c=c/(4A_c^2).
$$
The square root branch in the inverse $z=(\sqrt t-\sqrt{t-s})/(\sqrt t+\sqrt{t-s})$ has positive real part. Define
$$
 g(z)=u\frac{(1-z)^2(1+z)^{1/2}}{(1+r_a z)(1+r_b z)} F(s(z)),\qquad
 u^2=\frac{\pi t(b-a)}{128 A_a^2 A_b^2},\qquad u>0 .                     \tag{5}
$$
Take the square root positive at zero. **Assume** $g\in H^2$ for the kernels used, meaning that its Taylor coefficients are square summable with the indicated boundary trace. This explicitly excludes singular analytic growth invisible in an a.e. boundary norm. Finite spectral weight by itself would not justify the assumption.

On $z=e^{i\theta}$, $0<\theta<\pi$, write $S=\sin(\theta/2), C=\cos(\theta/2)$. Then $s=t/C^2$, $ds/d\theta=tS/C^3$, $\beta=S$ and $A_c^2|1+r_c z|^2=t+c C^2$. Since $|1-z|^4|1+z|=32 S^4 C$, the boundary density is $|g|^2=\pi K_{ab} R_\pi\,ds/d\theta$. The two lips have equal modulus. With $d\sigma=d\theta/(2\pi)$, Parseval and differentiation give
$$
 \|g\|_2^2=\int K_{ab}R_\pi\,ds\le B_{ab},\quad
 g(0)=u,\quad g'(0)=uD,\qquad
 D=-3/2-r_a-r_b+4tf .                                                   \tag{6}
$$

**Weighted minimum.** For a positive, bounded, piecewise continuous even weight $W$ bounded away from zero, put $\ell_j=\int\log W\cos(j\theta)\,d\sigma$, $j=0,1$. Then the minimum over all real Taylor series in $H^2$ with these two fixed coefficients is
$$
 J(W)=\min_g\int W|g|^2\,d\sigma=u^2 e^{\ell_0}\big[1+(D+\ell_1)^2\big].  \tag{7}
$$
Indeed let $O(z)=\exp\{\frac12\int\frac{e^{i\theta}+z}{e^{i\theta}-z}\log W(\theta)\,d\sigma\}$. The real part of the exponent is half the Poisson integral of $\log W$, so $O,1/O$ are bounded analytic and $|O|^2=W$ a.e. by Poisson convergence at continuity points. Its first two coefficients are $e^{\ell_0/2}(1,\ell_1)$. Apply Parseval to $Og$ and discard orders at least two. Equality holds for
$$
 g_*(z)=u e^{\ell_0/2}\frac{1+(D+\ell_1)z}{O(z)}.                        \tag{8}
$$
We use the standard disk Hardy boundary theorem, Parseval and Poisson convergence in these statements. Equivalently the first two facts here follow by radial $L^2$ convergence of square-summable Fourier series, taking a.e. convergent subsequences for products. The lower bound also holds for a bounded analytic multiplier with known boundary modulus squared $W$ that can vanish, using the two coefficients directly. For continuous nonnegative $W$ the infimum equals $\lim_{\epsilon\downarrow0}J(W+\epsilon)$ by testing any fixed admissible $g$ and taking the infimum. Attainment in that case is not required.

In particular $p_0=u^2(1+D^2)/B_{ab}$ works in (1) for a full response. The specific application below requires other weights as well.

## 5. Exact normalized window theorem

Use $B=B_{ab}$ and the kernel in (5) as reference. Pull measures to the circle by splitting the mass equally between the lips, identifying their common endpoints. Let $\mu$ denote the total measure there. Write
$$
 \mu=|g|^2d\sigma+\nu,\quad \nu\ge0,\quad \mu(\mathbb T)=B .
$$
Consider the **relaxation** retaining precisely the two Taylor coefficients, the real $H^2$ condition and this positive remainder. No other information about the spectrum is used. Suppose $B\ge J(1)$ and $0\le w\le1$ is even and piecewise continuous, with a maximum of 1 attained and positive on an interval. The target response is $wK_{ab}$. Put
$$
 p_w=\frac{\int w|g|^2d\sigma}{\int w\,d\mu}.
$$
For the applications $w$ is bounded below on a subinterval. The numerator is positive. For instance (7) with $W=1+\lambda w$ grows without bound as $\lambda\to\infty$ from its geometric-mean factor alone, precluding a zero numerator.

**Theorem 1.** The exact minimum of $p_w$ in this relaxation is $e^{-L_*}$, where
$$
 J\big(1+(e^{L_*}-1)w\big)=B,\qquad L_*\ge0.                            \tag{9}
$$
For any $L\ge0$ with the left side at least $B$, $p_w\ge e^{-L}$. Any pointwise smaller positive multiplier whose minimum in (7) is at least $B$ suffices for that same certificate.

**Proof.** Write $M=\int w|g|^2d\sigma$. The denominator is at most $M+B-\|g\|^2$. The certificate follows from $\|g\|^2+(e^L-1)M\ge B$. By (7) the left side of (9) is continuous and grows without bound. It is strictly increasing, since the minimizer (8) for the larger weight has positive $M$ and gives a comparison with the smaller weight. For the solution of (9), (8) has norm squared $B-(e^{L_*}-1)M\le B$. Place all remaining mass at a maximum of $w$ and its reflection. Both inequalities are equalities. If only absolutely continuous remainders are allowed the same infimum follows when the maximum is approached on sets of positive measure. This is sharpness for the stated relaxation. The extremal form factor need not have physical threshold behavior or satisfy QCD scattering constraints. $\square$

For the indicator of a window $Q_l\le Q\le Q_h$, let $\theta_i=2\arccos(\sqrt t/Q_i)$. Then
$$
 \alpha=(\theta_h-\theta_l)/\pi,\qquad
 \eta=(\sin\theta_h-\sin\theta_l)/\pi,\qquad
 J=u^2 e^{\alpha L}\big[1+(D+\eta L)^2\big].                            \tag{10}
$$
This solves a relative problem even with no lower bound on the total in the window supplied as data. For example, at fixed inputs with $B>J(1)$ and shrinking arcs, $|\eta|\le\alpha$ and $\alpha L_*$ is bounded above by $\log(B/u^2)$. It is also bounded away from zero, since a subsequence tending to zero would give $B=J(1)$ by (10). Thus the best fraction from this information alone decays exponentially in inverse arc length. This obstruction would be missed by simply applying (6) after throwing away the rest of the cut.

## 6. Multiple integrals and angular statistics

Here is a general version for which optimality can be proved without assuming a model for the unused channels. On the compactified cut $[t,\infty]$, equivalently the folded circle, suppose $\mu$ has moments $\int f_j\,d\mu$ in a compact rectangular box $\mathcal B$, including the constant function $f_0=1$. Take $f_j$ real continuous, for instance ratios of (3) kernels to a reference kernel. Assume feasibility and a positive total. Continue to fix the two Taylor coefficients of $g$. Let $v$ be the pion-channel value of a statistic and $h$ a lower bound for the remainder, both continuous, $v\ge h$. At response $w\ge0$ continuous, seek a lower bound $q$ for the normalized statistic. Assume $w$ positive on an interval. Define
$$
 b_q=w(h-q),\qquad e=w(v-h).
$$
The worst unnormalized excess over $q$ in the relaxation, allowing the remainder to take the floor $h$, is
$$
 I_q=\inf_{\mu\ge |g|^2d\sigma}
 \left\{\int b_q\,d\mu+\int e|g|^2d\sigma:\ (\int f_j\,d\mu)_j\in\mathcal B\right\}.
$$
The sign test $I_q\ge0$ is sufficient, and necessary within the relaxation. Using a floor for other channels may have discarded additional kinematic information.

**Theorem 2.** With $y$ a real vector, $yf=\sum_j y_j f_j$,
$$
 I_q=\sup_{yf\le b_q}
 \left\{\min_{m'\in\mathcal B} y\cdot m'+J(e+b_q-yf)\right\}.              \tag{11}
$$
For a weight with zeros take the infimum convention after (8). In particular every feasible $y$ supplies a certificate. There is no need for an assumption of independent lattice errors.

**Proof.** Subtract $yf$ inside the first integral. The leftover coefficient is nonnegative so we may replace $\mu$ there by $|g|^2d\sigma$. This proves one direction.

For the reverse, consider all vectors $(m',r)$ of moments and upper bounds on the unnormalized excess, imposing the measure dominance and coefficients but no moment box. This epigraph is convex. For mixtures take the mean of the functions $g$ and the mean of the measures. Convexity of the squared modulus preserves dominance and can only decrease the term with $e\ge0$. The epigraph is closed. In a convergent sequence of vectors the total masses are bounded by the constant moment, hence so are the $H^2$ norms. Extract weakly convergent subsequences of functions in the Hilbert space and weak-star convergent positive measures on the compact metric space. Coefficient restrictions are weakly closed. For every continuous nonnegative test function the weighted squared norm is weakly lower semicontinuous, being the squared norm after bounded multiplication by its square root in boundary $L^2$. Thus the limiting measure still dominates and the bound on the excess passes to the limit. Here we used weak sequential compactness of bounded sets in Hilbert space and of bounded positive measures on a compact metric space.

For $r_0<I_q$, strictly separate this epigraph from the disjoint compact convex set $\mathcal B\times\{r_0\}$ by a finite-dimensional separating hyperplane. The coefficient of $r$ on the epigraph side is nonnegative by upward closure and nonzero by feasibility at some moment vector in $\mathcal B$. After normalization the linear functional is $r-y\cdot m'$. A finite lower bound on it requires $b_q-yf\ge0$ everywhere, since arbitrary extra positive mass can be added at a point in the unboxed problem. Its infimum is now $J(e+b_q-yf)$ by taking the residual measure zero. Separation gives $J(e+b_q-yf)> r_0-\min_{\mathcal B} y\cdot m'$. Let $r_0$ increase to $I_q$. This proves (11). $\square$

For the computations we exhibit explicit feasible choices and do not claim multi-integral optimality of the numbers. In particular, if $w=1$ and $h-q$ lies in the span, set $yf=h-q$ to get
$$
 B_{ab}([A]_{K_{ab}}-q)
 \ \ge\ \int K_{ab}(h-q)R\,ds+J(v-h).                                  \tag{12}
$$
For this formula $v$ and $h$ are per-event values or bounds, and $J$ uses the reference $K_{ab}$. The additional contribution comes only from the **unused** pion weight $v-h$. Adding a full pion term to an inclusive kinematic floor would count too much.

## 7. Kinematic floors and rational certificates

Let $\rho=m/Q\le1/2$. Consider three statistics with pion value $v=1/2$.

* **Self weight $S_X$.** Every $w_i\ge\rho$ implies $S_X\ge\rho$. Also $S_X\ge 1/\lfloor Q/m\rfloor$ by multiplicity and Cauchy–Schwarz.
* **$T_{90}=V_X([-1,0])$.** The graph with an edge for $n_i\cdot n_j\le0$ is connected. A nonempty cut with no crossing edge would have strictly positive scalar product of the two partial three-momenta, whereas their sum vanishes. Thus for $N$ particles there are at least $N-1$ edges and every degree is at least one. Write $w_i=\rho+z_i$, $z_i\ge0$. Summing the constant and linear terms over edges yields
$$
 T_{90}\ge 2(N-1)\rho^2+2\rho\sum_i z_i=2\rho(1-\rho).
$$
  Including the right angle matters in this argument.
* **$T_{\rm tet}=V_X([-1,-1/3])$.** Momentum closure expresses zero as a convex combination of the unit directions using weights proportional to momentum magnitudes. Reduce to at most four positive weights. If there are more, the vectors $(1,n_i)$ are dependent and a suitable multiple of a dependence can be subtracted from the weights to make at least one zero without producing a negative weight. For the remaining weights $\lambda_i$ the squared norm of their combination would be strictly greater than $(4\sum_i\lambda_i^2-1)/3\ge0$ if all distinct dot products exceeded $-1/3$. Thus some ordered pair and its reverse contribute at least $2\rho^2$. In the argument the selected indices are distinct. Repeated directions do not invalidate the inequality.

Write $m_0=0.1349$ GeV. For $S$ and $T_{90}$ use lower functions $h=d/(s+c)$ with the following settings in $\mathrm{GeV}^2$.

| $(a,b)$ | self $(c,d)$ | $T_{90}$ $(c,d)$ |
|---|---|---|
| $(1,9)$ | $(3,0.466)$ | $(3,0.84)$ |
| $(2,9)$ | $(0.5,0.19)$ | $(1,0.45)$ |
| $(4,12)$ or $(6,12)$ | $(1,0.269)$ | $(1,0.45)$ |

For self weight $d\le2m_0\sqrt c$ suffices by $Q^2+c\ge2Q\sqrt c$. For $T_{90}$ use monotonicity on $[0,1/2]$ and verify
$$
 P_*(Q)=2m_0(Q-m_0)(Q^2+c)-d Q^2\ge0\quad(Q\ge2m_0).
$$
The verifier divides $[2m_0,2]$ into 64 equal segments. On each $[x,y]$ it checks the four cubic Bernstein coefficients $P_*(x), P_*(x)+(y-x)P_*'(x)/3, P_*(y)-(y-x)P_*'(y)/3,P_*(y)$. Expansion in $\binom3j u^j(1-u)^{3-j}$ with $u=(Q-x)/(y-x)$ proves sufficiency since the basis is nonnegative. The four Taylor coefficients at 2 are checked for the remaining half-line.

For both columns $c>2d$. The residual weight $1/2-h$ has analytic factor $A_{c-2d}(1+r_{c-2d}z)/(\sqrt2 A_c(1+r_c z))$ by (5). Therefore (7) gives
$$
 J(1/2-h)=\frac{u^2 A_{c-2d}^2}{2 A_c^2}
       \left[1+(D+r_{c-2d}-r_c)^2\right].                               \tag{13}
$$
For $T_{\rm tet}$, use $h=2m^2/s$ with the actual mass. Then $1/2-h=|1-z|^2/8$ on the circle so the lower bound is $u^2[1+(D-1)^2]/8$ by multiplying by $(1-z)/\sqrt8$. In the first term of (12) alone, replace $2m^2$ by $2m_0^2$ to decrease it. Thus use $c=0,d=2m_0^2$ there.

For all three columns partial fractions give
$$
 \int K_{ab}(h-q)R\,ds=12\pi^2\{u_aP(a)+u_bP(b)+u_cP(c)\},
$$
$$
 u_a=q-d/(c-a),\quad u_b=-q+d/(c-b),\quad u_c=-u_a-u_b.                 \tag{14}
$$
Indeed the negative sum of the three simple poles with these coefficients equals $K_{ab}(d/(s+c)-q)$. Combining coefficients before enclosing the data keeps the same $P$ wherever it reappears. A strictly positive lower bound for (14) plus (13) or its threshold variant proves each quoted $q$.

## 8. Lattice inputs and computed broad-response bounds

Use the $N_f=2+1$ isospin-symmetric theory with the light and strange electromagnetic current. In the flavor basis $J_\gamma=J_3+J_8/\sqrt3$, with $T_3=\operatorname{diag}(1,-1,0)/2$, $T_8=\operatorname{diag}(1,1,-2)/(2\sqrt3)$. The mixed term vanishes by isospin. The following are the two relevant columns of [arXiv:2511.01623, Table 5, PDF p. 28](https://arxiv.org/pdf/2511.01623#page=28), with its bracketed total errors. The second column of polarization values already has the factor $1/3$. We do not use the heavy-flavor columns or the full running coupling. Each row is in units of $10^{-5}$ except $c$.

| $c$ | $P_{33}$ | error | $P_{88}/3$ | error |
|---:|---:|---:|---:|---:|
| 0.5 | 2310 | 20 | 479.1 | 7.3 |
| 1 | 3258 | 19 | 740.4 | 9.3 |
| 2 | 4256 | 23 | 1041.5 | 9.0 |
| 3 | 4835 | 25 | 1228.2 | 9.5 |
| 4 | 5257 | 20 | 1364.3 | 9.6 |
| 6 | 5829 | 21 | 1552.6 | 8.9 |
| 9 | 6390 | 24 | 1736.5 | 9.2 |
| 12 | 6784 | 25 | 1869.9 | 9.7 |

The source uses five lattice spacings and discusses volume corrections in §3.5 and the physical-point extrapolation around [PDF p. 14](https://arxiv.org/pdf/2511.01623#page=14). The target pion mass is 134.9768 MeV. The calculation here **assumes** each true channel coordinate lies within three times its displayed error of its displayed center, with all such intervals valid simultaneously. We take the sum of the channel intervals for $P(c)$ and set $P(0)=0$ exactly. This is a sensitivity box, with no assigned joint confidence level. In particular it cannot certify the underlying continuum fits or resolve the source's reported tension with dispersive determinations.

Use
$$
 m\in[0.1349,0.1351]\ \mathrm{GeV},\qquad
 f\in[1.60,2.10]\ \mathrm{GeV}^{-2}.
$$
The wide slope range is a separate assumption motivated by the $2+1$-flavor Euclidean pion form-factor study [arXiv:2006.05431, abstract and physical extrapolation](https://arxiv.org/pdf/2006.05431). It gives $\langle r^2\rangle_\pi=0.430(5)(13)\ \mathrm{fm}^2$. With $f=\langle r^2\rangle_\pi/(6(\hbar c)^2)$ and $\hbar c\simeq0.19732698$ GeV fm this corresponds to about $1.84\ \mathrm{GeV}^{-2}$. The verifier uses the conversion only for orientation, never to narrow the assumed slope. Different lattice actions, mass-tuning and extrapolation prescriptions enter the two sources. Agreement with the same target inside the stated boxes is a hypothesis. No independence is assumed and no raw gauge configurations were used.

### Numerical certificates

Every entry except the mode in this table is a **lower** bound. $p$ denotes the fraction from (4). $S$ also bounds $V(\{1\})$ from below. $T_{90}$ and $T_{\rm tet}$ are averaged over the response.

| $(a,b)$ | mode of $2QK$ in GeV, approx. | $p$ | $a_{\mathcal E}$ | $V(\{-1\})$ | $S$ | $T_{90}$ | $T_{\rm tet}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1, 9 | 0.859 | 0.0153 | −0.47705 | 0.00765 | 0.0690 | 0.1180 | 0.0289 |
| 2, 9 | 1.107 | 0.0120 | −0.48200 | 0.00600 | 0.0613 | 0.0913 | 0.0230 |
| 4, 12 | 1.463 | 0.0085 | −0.48725 | 0.00425 | 0.0499 | 0.0805 | 0.0167 |
| 6, 12 | 1.657 | 0.0070 | −0.48950 | 0.00350 | 0.0419 | 0.0676 | 0.0136 |

For example $B_{2,9}\in[3.11887,3.58220]$. The interval enclosure of the **certificate** $J(1)/B_{2,9}$ is $[0.012037,0.015380]$. Its right endpoint is not an upper bound on the actual pion fraction. For the three remaining columns the minimum proven excesses in (12) are respectively at least $0.00032270$, $0.00054085$, $0.00032249$. The interval method rejects increasing the last tabulated 0.0230 in this row to 0.0231. This is a failure of this certificate, not a physical upper bound. The verifier reports analogous margins for each row.

## 9. Removing the low- and high-energy tails

First restrict $K_{0,0.5}$ to $[1,3]$ GeV. This reference kernel needs only $P(0.5)$. In (10) the interval enclosures are $\alpha\in[0.11647587,0.11687213]$ and $\eta\in[-0.10863508,-0.10824543]$. At $L=16.5$ the minimum exceeds the budget by at least 0.05541741 for the full input box. Thus $p\ge6.8\,10^{-8}$. At $L=15$ the minimum is below the budget throughout the box. By Theorem 1, with **just** this full integral and the two Taylor coefficients the optimum guaranteed fraction for the restricted integral lies between $e^{-16.5}$ and $e^{-15}$ for each choice of physical inputs in the box. At $[1,2]$ GeV, $L=22$ suffices for a floor of $2.78\,10^{-10}$.

Applying (10) directly to each of $K_{2,9}$ and $K_{4,12}$ clipped to $[1,3]$ gives only $5.10\,10^{-12}$ and $5.12\,10^{-13}$ using $L=26$ and $28.3$. A change of reference integral helps. Keep $K_{0,0.5}$ as reference, and define $w=0$ off $[1,3]$ and $w(Q)=H(Q)/H(3)$ inside. Up to constants the following $H$ are the new responses divided by the reference, taking account of the $ds$ Jacobian.
$$
 H_{\rm flat}=Q(Q^2+1/2),\qquad
 H_{ab}=\frac{s(s+1/2)}{(s+a)(s+b)},\quad s=Q^2 .
$$
They are increasing here, as seen by pairing the factors $s/(s+a)$ and $(s+1/2)/(s+b)$. For example $H_{\rm flat}(3)/H_{\rm flat}(1)=19$ would immediately give $p_{\rm flat}\ge e^{-16.5}/19$ by separate numerator and denominator comparisons. We improve it via (9).

Partition the interval into eight pieces starting at $Q_j=1+j/4$ for $0\le j<8$. Use the following integers $n_j$ and lower step multipliers $W=\exp(L-n_j/10)$ on piece $j$, with $W=1$ outside. Include the last right endpoint. The last column gives lower bounds on the **fraction**.

| Target on $1\le Q\le3$ | $L$ | $(n_0,\ldots,n_7)$ | $p_0$ |
|---|---:|---|---:|
| flat in $R\,dQ$ | 18.6 | 30, 25, 20, 16, 12, 9, 6, 3 | $8.3\,10^{-9}$ |
| $K_{2,9}R\,ds$ | 18 | 22, 17, 13, 9, 7, 5, 3, 2 | $1.52\,10^{-8}$ |
| $K_{4,12}R\,ds$ | 18.3 | 27, 20, 16, 12, 9, 6, 4, 2 | $1.12\,10^{-8}$ |

Verify $w(Q_j)\exp(n_j/10)\ge1$. Then $W\le e^Lw\le1+(e^L-1)w$ on the pieces. Compute $\ell_0,\ell_1$ by summing each jump in the step log times the arc moments $(\alpha,\eta)$ for $[Q_j,3]$. Formula (7) exceeds the full budget by at least $0.07946,0.11951,0.11107$ respectively. Theorem 1 applies. The two $K$ results improve the direct certificates above using the extra spacelike datum at 0.5. No optimization over all combinations in (11) is asserted.

For any of these clipped responses, use its $p_0$ in (1)–(2). For instance $V(\{-1\})\ge7.6\,10^{-9}$ for clipped $K_{2,9}$. Far larger but purely kinematic bounds follow on this support. With $r=m_0/3$, the three floors are $1/22$, $2r(1-r)>0.0858$ and $2r^2>0.00404$. They each improve from $h_*$ to $h_*+(1/2-h_*)p_0$ by (1) and conditioning on the pion channel. In particular $V([-1,0])>0.0858$ should not be interpreted as a successful numerical isolation of timelike pion dynamics.

## 10. A common spectrum and a large ambiguity inside an angular bin

The input ranges used together above are feasible in the relaxation of §5, with the additional moment restrictions of §6. In fact, the following two examples have **identical** $F$ and **identical** spectral measures at all energies. They therefore agree even on all spacelike polarizations. Yet in the 1–3 GeV window with $K_{2,9}$ their values of $V([-0.4,-0.3])$ differ by more than 0.74. The examples establish a limitation of inference from the inputs and event kinematics alone.

Set $m=0.135$ and choose the analytic example
$$
 F(s(z))=(1+z)^2(1+h z+k z^2),\qquad h=-1.46,\quad k=0.64.
$$
Then $F(0)=1$, $f=(2+h)/(4t)$ is in the stated range, $1+2h+3k=0$ gives vanishing $z$ derivative at threshold, and (5) belongs to $H^2$. Use (4) for the pion contribution to the isovector measure. In addition include these positive atoms in $R(s)\,ds$. A pair $(s_i,d_i)$ denotes mass $12\pi^2\,10^{-5}s_i d_i$ at $s_i$.

| channel | $(s_i,d_i)$ |
|---|---|
| isovector remainder | $(0.8,2745),\ (1.001,812),\ (8.999,3317),\ (40,1452)$ |
| isoscalar including charge factor | $(0.7,346),\ (1.001,727),\ (5,881),\ (50,1286)$ |

These are synthetic parameters selected to test feasibility. Each atom adds $d_i c/(s_i+c)$ to the appropriate column in units of $10^{-5}$. The polarizations of this example lie within 0.23 and 0.17 times the respective quoted errors in all eight rows, by the following reproducible calculation.

For $y=\sqrt{1-t/s}$ put $D_c=1+t/c$. The pion part of $10^5 P(c)$ integrated up to the value $Y$ of $y$ is
$$
 \frac{10^5}{24\pi^2}\int_0^Y
 \frac{16y^4(1-y^2)^2\big((1+h+k)^2+(-4h(1+k)-16k)y^2+16k y^4\big)}
 {D_c-y^2}\,dy .
$$
Indeed $\cos\theta=1-2y^2$ in (5), and the change of variables in (3)–(4) gives $y^4\,dy/(2(D_c-y^2))$ before the modulus squared. For the integrals $I_j$ with numerator $y^{2j}$ use
$$
 I_0=\operatorname{atanh}(Y/\sqrt{D_c})/\sqrt{D_c},\qquad
 I_j=D_c I_{j-1}-Y^{2j-1}/(2j-1).
$$
Use $Y=1$ for a whole integral, or subtract the values at $Y=\sqrt{1-t/s}$ for $s=9$ and $1$ in that order for the cut. The verifier applies the half-argument change $x\mapsto x/(1+\sqrt{1-x^2})$ four times for $\operatorname{atanh}$, multiplying the final value by 16. For the reduced $x<1/3$ it sums terms through $x^{79}/79$ and bounds the remainder by $x^{81}/(81(1-x^2))$. Subtraction of the $c=2$ result from that at $c=9$ gives the pion numerator up to a common constant. Add the same differences of the atom terms for the denominator, using only in-window atoms when clipped. The resulting two-pion fractions for $K_{2,9}$ are in $[0.04745443,0.04745444]$ before clipping and $[0.01173192,0.01173193]$ after clipping.

Each atom has $\sqrt{s_i}>4m$. At each such energy use four equal energies and mass $m$, with random global orientation and the spin prescription of §2. One choice is the regular tetrahedron, the other two perpendicular antipodal pairs. In each case the momentum magnitudes are $\sqrt{s_i/16-m^2}$, and the directions sum to zero. Take $H=I/3$ on the tetrahedron and the projector on the plane normal for the two antipodal pairs. Their respective $(a_X,V_X)$ are
$$
 (0,\ \delta_1/4+3\delta_{-1/3}/4),\qquad
 (-1/2,\ \delta_1/4+\delta_{-1}/4+\delta_0/2).
$$
This follows either by enumerating pairs or by the two Gram matrices. The pion part is common. Thus both $a_{\mathcal E}$ and $T_{\rm tet}$ differ by $(1-p)/2$, and the indicated interior bin differs by $3(1-p)/4$. In particular the latter difference lies in $[0.74120105,0.74120106]$ for the cut. Any point estimator using only those inputs must err by more than 0.37 on one of the two bin values, by the triangle inequality. The example respects the relaxed positive spectral, spin and kinematic rules. It imposes no hadronic selection rules on the remainder, no scattering dynamics and no QCD ultraviolet asymptotics. Its angular ambiguity does not apply to a calculation supplied with additional detector-sensitive matrix elements.

## 11. Checks, relation to prior work and limits

The source problem is [Physics Commons PC-11338](https://openrsi.foundation/openrsi-physics/commons/p/PC-011338/). Background on the detector observable appears in [arXiv:2506.09119](https://arxiv.org/abs/2506.09119) and [arXiv:2612.00729](https://arxiv.org/abs/2612.00729). The spin-one range and the two-pseudoscalar extremum are established physics, see [arXiv:2509.02669](https://arxiv.org/abs/2509.02669). For positivity of energy correlators see [arXiv:2608.26246](https://arxiv.org/abs/2608.26246) and [arXiv:2611.31587](https://arxiv.org/abs/2611.31587). The analytic method builds on the classical form-factor unitarity bound and minimum-norm interpolation, reviewed in [arXiv:1004.4257](https://arxiv.org/abs/1004.4257) and applied to pion data in [arXiv:2309.02135](https://arxiv.org/abs/2309.02135). For a lattice determination of the Gaussian-smeared inclusive normalization see [Phys. Rev. Lett. 130, 241901](https://doi.org/10.1103/PhysRevLett.130.241901).

The contribution claimed here is the application to **normalized angular constraints** via the window extremum, moment duality and kinematic integration above. We do not claim the disk map, the Hardy minimum with two coefficients, spin positivity or the input measurements as new. All arguments used in deriving the new inequalities are given above. Besides the explicit physical inputs we used standard real and complex analysis, finite-dimensional separation, the indicated compactness results, the addition theorem for spherical harmonics, and elementary linear algebra.

### What the program certifies

`verify_all.py` uses Python integers and rational fractions. It encloses interval operations by directed rounding to the $10^{-36}$ grid, and uses integer square roots on scaled radicands. It bounds $\pi$ via $16\arctan(1/5)-4\arctan(1/239)$, the Machin identity obtained by tangent addition with angles on the principal branch. The arc primitive uses $\theta=\pi-2\arctan\sqrt{t/(Q^2-t)}$ with alternating series through degrees 95 and 97, and $\sin\theta=2y/(1+y^2)$ for that square-root argument $y$. All arguments are checked to be at most $1/3$. Exponentials of nonnegative arguments are evaluated after division by 64, summing through degree 36 with a bound of twice the next term for the tail at arguments at most one, followed by six squarings. Displayed endpoints round outwards. Constants and tested inequalities can be reproduced offline.

The checks include phase space and the analytic factors at rational half angles, partial fractions at rational $s$, a signed linear form over all 64 input corners for a sample three-pole combination, the global polynomial minorants, all tables and margins, and a synthetic saturation test of (9). That test takes $\alpha=1/3$, $\eta=-\sqrt3/(2\pi)$ (the reflected arc from $2\pi/3$ to $\pi$), $u^2=0.135$, $D=-2$, $L=4$, $B$ set to (10). With $v=D+\eta L$, $n=u^2 e^{\alpha L}$, integrating (8) gives masses $ne^{-L}[\alpha(1+v^2)+2\eta v]$ and $n[(1-\alpha)(1+v^2)-2\eta v]$ on the window and its complement. Placing the unused budget inside gives the predicted $e^{-4}$ share. Simple line, triangle and octahedral angular fixtures test ordered-pair conventions. The massless triangle fixture is an algebraic histogram test only. Ten intentional mutations must be rejected. Finite sample checks supplement the symbolic arguments and do not establish functional identities on their own.

### Open gap

A full solution still needs independent angular information about multiparticle channels, a controlled connection to physical detector and decay conventions, and a calculation of the distributions with their continuum, volume and resolution errors, including the relevant flavor content. In particular no four-point detector correlator has been measured here, no new continuum or volume fit has been performed, and there is no prediction of the shape inside general angular bins. The broad kernels admit high energies even though their modes are low, so the restriction to three-flavor QCD is material. The compact bounds quantify how little pion isolation the present inputs can guarantee at a few GeV. These limitations preclude a full collider comparison.
