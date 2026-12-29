# A two-component quartic Gibbs field and the Dirac limit at a closing gap

**Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver**

Proposed full solution to [Physics Commons PC-015244](https://openrsi.foundation/openrsi-physics/commons/p/PC-015244/).

## 1. Result

Fix $\beta>0$ and real $s$. Write
$$
 h=n^{-1/3},\quad \kappa=\beta/2,\quad c=1+sh^2/2,\quad
 t_i=ih,\quad \epsilon_i=(-1)^i,\quad x_i=b_i^2,\quad x_0=x_n=0 .
$$
The finite matrix has diagonal $a_i$, positive off-diagonal $b_i$ and density with respect to the independent entry coordinates proportional to
$$
  \exp[-n\kappa\operatorname{Tr}(T^4/4-cT^2)]
                   \prod_{i=1}^{n-1} b_i^{2\kappa(n-i)-1}.
$$
Set
$$
 (r_i,u_i)=\epsilon_i(x_i-1,a_i),\qquad
 X_n(t_i)=h^{-1}(r_i,u_i)
$$
with linear interpolation on interior intervals. Thus we specify the **total** alternating field. Equivalently use the constant background $\widehat b_i^2=1$ and $\varphi_s=0$. For a different deterministic split, subtract the chosen alternating profile from $Y$ to get $B_s$.

**Theorem.** In the topology of local uniform convergence on $(0,\infty)$,
$X_n\Rightarrow X=(Y,A)$. Its law is the unique continuous path law with the following properties.

* Given the exterior of any compact interval $[l,r]\subset(0,\infty)$, including its endpoints, the conditional law inside is the planar Brownian bridge between the given values, with variance rate $1/\kappa$ per component, reweighted and normalized by
$$
 \exp\left\{-\frac{\kappa}{8}\int_l^r
 (|X(t)|^2-t-s)^2\,dt\right\}.                                      \tag{1}
$$

* Almost surely
$$
 \lim_{t\downarrow0}tX(t)=(-2,0),\qquad
 \lim_{t\to\infty}|X(t)|/\sqrt t=1.                                 \tag{2}
$$

Define
$$
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 Q(y,a)=\begin{pmatrix}y&a\\a&-y\end{pmatrix},\quad
 \Psi'=\tfrac12 Q(Y,A)\Psi,\quad \Psi(t_*)=I,\quad
 H=\tfrac12\Psi^T\Psi
$$
for any interior base point $t_*$. The zero-energy normalized transfers, with a common base frame as specified in Section 9 below, converge in law locally uniformly in interior times and complex energy $\xi$ to the transfers of
$$
                         Jv'=-\xi H v .                              \tag{3}
$$
Both endpoints are limit point. Jointly with those transfers, the point measure $\sum_j\delta_{\lambda_j/h}$ converges vaguely in law to the spectrum of (3), counted with multiplicities. This spectrum is discrete and simple.

There is a convention relevant to **joint** convergence with the input field. In the forward recursion frame used below, the pathwise transfer and spectral limits use $(Y,-A)$ when the input is $(Y,A)$. Reflection of the second coordinate preserves (1)–(2), as well as the finite-matrix field law. This gives precisely the stated convergence in law. We do not assert a simultaneous conjugation that changes just one symmetric generator while fixing $J$.

The issue raised in the [workshop account, pp. 1529–1531](https://ems.press/content/serial-article-files/54363#page=67) is that the change of measure from a Gaussian reference survives on this scale. We use a local change **before** taking bridges. It puts the rapid oscillation in a variable that differs from the measured field by $o(1)$ on compact sets. The same change allows small-noise estimates outside those sets. We give the details since convergence on interior intervals alone would not establish spectral convergence.

## 2. Exact bonds and the local coordinate

Up to an additive constant the trace term is
$$
 \tfrac14\operatorname{Tr}\big[(T^2-2cI)^2\big]
 =\sum_{i=1}^n \left\{\tfrac14 R_i^2+
 \tfrac12 x_{i-1}(a_i+a_{i-1})^2+\tfrac12 p_i\right\},\qquad
 R_i=a_i^2+x_{i-1}+x_i-2c,\quad p_i=x_{i-1}x_i,                       \tag{4}
$$
where the first missing neighbor term is zero. This follows by taking squares of the three bands of $T^2-2cI$. The reference measure at $i<n$ is $da_i\,dx_i/x_i$ (at $n$ it is $da_n$) and the log term inside the action multiplied by $-n\kappa$ is $-(1-i/n)\log x_i$. For a segment with states fixed at $j,k$, $1\le j<k<n$, the conditional density on its interior is therefore proportional to
$\exp(-n\kappa\sum_{i=j+1}^k F_i)$ with
$$
 d_i=1-(i-1/2)/n,\quad g_d(p)=p-d-d\log(p/d),\quad
 F_i=\tfrac14R_i^2+\tfrac12 x_{i-1}(\Delta u_i)^2+
                  \tfrac12 g_{d_i}(p_i).                            \tag{5}
$$
Here $\Delta$ is current minus preceding. Indeed $(d_i+d_{i+1})/2=1-i/n$. We will not apply this identity with an unaccounted free endpoint.

Use the new state $V_i=(w_i,u_i)$,
$$
 w_i=r_i+\tfrac{\epsilon_i}{4}(u_i^2-r_i^2+i/n-sh^2),\qquad
 q_i=(i-1/2)/n+sh^2 .                                                 \tag{6}
$$
For the small offsets used below it is a smooth coordinate near the origin with derivative $1-\epsilon_i r_i/2$ in $r_i$. Always take this local inverse when restricting an integral to small states.

In this proof constants in bounds may depend on fixed $s,\kappa$ and fixed size bounds. If $|(r,u)|\le C\rho$ at both ends of a bond, $h\le C\rho$, $i/n\le C\rho^2$, and $\rho$ is sufficiently small, then
$$
 \left|F_i-\tfrac12|\Delta V_i|^2-\tfrac18(|V_i|^2-q_i)^2\right|
       \le C'\rho (|\Delta V_i|^2+\rho^4).                           \tag{7}
$$
In the same range the log of the reference density in $V$ coordinates is
$-\epsilon_i w_i/2+O(\rho^2)$. A more precise version of the difference on the left before taking absolute values is
$$
 \tfrac{\epsilon_i}{2}
 (u_i\Delta w_i\Delta u_i-w_i(\Delta u_i)^2)
 +O\left(|\Delta V_i|^3+\rho^2|\Delta V_i|^2+
             \rho^3|\Delta V_i|+\rho^5\right).                        \tag{8}
$$
To check, omit current subscripts and use a minus subscript for the predecessor. Put $D=\epsilon_i\Delta w$, $B=(u^2+r^2-q_i)/2$. Exactly,
$$
 R=D+B+\tfrac14(\Delta(u^2)-\Delta(r^2)),\qquad
 p-d=D-B+\tfrac14(\Delta(u^2)+\Delta(r^2))+\tfrac12(\Delta r)^2 .
$$
Also $|\Delta r|\le|\Delta w|+O(\rho^2)$ and
$g_d(p)=(p-d)^2/2+O(\rho^2(p-d)^2+|p-d|^3)$.
The two squares cancel the cross term with $B$. Their remaining linear term in $D$ is $D(\Delta(u^2)+(\Delta r)^2)/4$. Using $x_-=1-\epsilon_i r_-$ gives (8), then (7) by Young's inequality. Indeed, with $z=|\Delta V|$, the two corrections to $D\pm B$ are $O(\rho z+\rho^3)$. Products with $B$ or with one another cost $O(\rho^3 z+\rho^5+\rho^2z^2)$, and replacing $r$ by $w$ in $B^2$ costs $O(\rho^5)$. In the term linear in $D$, use $\Delta(u^2)=2u\Delta u-(\Delta u)^2$. For (7) use $z=O(\rho)$ and $2\rho^3 z\le\rho z^2+\rho^5$. The reference factor is $[(1+\epsilon_i r_i)(1-\epsilon_i r_i/2)]^{-1}$.

### Three uses of the bond estimate

Scale $U=V/\rho$, give the lattice mesh $\rho$, put $N=n\rho^3$, and write $L$ for the scaled segment length. With fixed endpoints and a bounded path restriction in this chart, after removing path-independent factors the negative log density is
$$
 \kappa N(K+P)+E,\qquad K=\sum\frac{|\Delta U|^2}{2\rho},\qquad
 P=\sum\frac{\rho}{8}(|U_i|^2-q_i/\rho^2)^2,\qquad
 |E|\le C\{\rho N(K+L)+L\}.                                           \tag{9}
$$
This is relative to ordinary Lebesgue measure on the interior $U$'s. Bounds on $U$ below refer to the local sheet. When estimating the probability of an event restricted to this sheet, we can lower bound its normalizer by integrating just a suitable subset of the same sheet. No global invertibility is required.

**Small-noise bridge estimate.** Suppose $\rho\to0$, $N\to\infty$, $L\to L_0\in(0,\infty)$, endpoints stay bounded, and $q_i/\rho^2\to q$ uniformly for a constant $q$. For events restricted to bounded paths, if every limiting path in the closed event stays off the minimizers for its limiting endpoints of
$$
 \mathcal I_q(f)=\int_0^{L_0}\left(\frac{|f'|^2}{2}
                            +\frac{(|f|^2-q)^2}{8}\right)dv,         \tag{10}
$$
their conditional probabilities are at most $\exp(-c_0 N)$ for some $c_0>0$. The assertion is uniform for compact endpoint sets and uniformly separated closed tests. Time intervals can be identified linearly.

Here is a justification including the dimension dependence. For the upper and lower bounds absorb $\pm C\rho NK$ into the Gaussian stiffness $\kappa\mp C\rho$. The Gaussian integral for stiffness $b$ over $m-1$ interior planar sites equals
$$
 (2\pi\rho/(bN))^{m-1}m^{-1}
          \exp[-bN|U_k-U_j|^2/(2L)] .
$$
Thus the change of prefactors costs $O(m\rho)=O(L)$ in log. The normalized Gaussian is a sampled linear bridge plus a centered Brownian bridge of variance rate $1/(bN)$.

The Brownian bridge large deviation principle at speed $N$ gives the rate $\kappa(\int |f'|^2/2-|U_k-U_j|^2/(2L))$ for absolutely continuous paths of finite action with the limiting endpoints and length, and infinity otherwise. Explicitly, on a fixed subdivision the Gaussian density gives the subdivision kinetic rate minus the straight-line cost. For $p$ equal pieces the sup deviation from that polygon exceeds $\eta>0$ with probability at most $Cp\exp(-cN p\eta^2)$ by the bridge maximum bound. Passing through dyadic subdivisions gives the asserted rate. For the closed upper bound use the $\eta$ neighborhood of the closed set for the polygons, let $p$ grow, then let $\eta$ decrease. Bounded polygonal energy gives compactness and lower semicontinuity by weak compactness of derivatives. For the open lower bound use a polygonal approximation inside the set and the independent small intervening bridges. The same bounds give exponential tightness by bounding the increments on every dyadic level $k$ by $B2^{-k/4}$, with total exceptional probability at most $\sum_{k\ge0}C2^k\exp(-cNB^2 2^{k/2})$ for large $B$. These arguments are unchanged by linearly identifying converging lengths or translating endpoints by converging straight lines.

The probability of a fixed positive uniform error from interpolation is at most $Cm\exp(-cN/\rho)$ by the bridge maximum bound. In addition the interpolants of any compact set of continuous paths, taken over the mesh sequence, have compact closure by equicontinuity. The potential sums converge uniformly on compact path sets by equicontinuity. The closed upper bound now follows by exponential tightness and finite covers, and the lower bound by an open ball about a minimizer, chosen in a sufficiently large fixed chart bound. The kinetic sublevels with bounded endpoints are compact in uniform topology, and minimal actions vary continuously with endpoints by linear endpoint adjustment and lower semicontinuity. This proves the positive gap assertion, also along arbitrary convergent endpoint subsequences. In particular, a strict gap at a fixed limiting problem holds throughout sufficiently small parameter neighborhoods, with sufficiently small mesh and sufficiently large $N$ (otherwise take a contradicting sequence).

**Ordinary bridges.** For $\rho=h$ on a fixed interior interval, $N=1$. With endpoints in a fixed ball strictly inside a larger ball, condition additionally on staying inside that larger ball in the chart. The $U$ bridges converge to (1) with the same ball restriction, uniformly in the sense of converging endpoint sequences. Indeed under the sampled Gaussian bridge the sum of the remainders in (8) multiplied by $n$ tends to zero in $L^1$ on the restriction, by $\mathbb E|\Delta V|^p=O(h^{3p/2})$. The leading terms after multiplication by $n$ are alternating sums of continuous path coordinates times products of increments of $U$. They vanish in probability.

To see this, represent the bridge by Brownian motion plus a random linear function. The linear increments contribute $o_P(1)$ by Cauchy–Schwarz. On each fixed subinterval the alternating quadratic sums of Brownian increments have mean $O(h)$ and variance $O(h)$, also for cross products. Freeze the continuous multipliers on a finite partition and then refine, using tight total quadratic variation. The alternating log Jacobian sum vanishes by pairing, since the linear term is $-\epsilon_i h U_{i,1}/2$ and the total quadratic error is $O(h)$. Also $q_i/h^2=(i-1/2)h+s$. By (9) the exponential errors on bounded paths are uniformly integrable, since $\exp(Ch K)$ has bounded moments of every fixed order for small $h$ by the Gaussian integral above. Brownian bridges with endpoints strictly inside the ball have no atom at the boundary maximum (after a first hit the normal component immediately crosses). This proves the claim by coupling to a continuous bridge and taking Riemann sums. The difference between $U$ and $X_n$ is uniformly $O(h)$ there.

**Long left bridges.** The quantitative estimate needed when $L$ grows will be proved in Section 5.

## 3. Coarse estimates directly from the ensemble

We record three facts, including the behavior at the last few sites.

**Boundedness and the first sites.** With probability tending to one all $|a_i|,x_i$ are bounded by a deterministic constant. In fact condition a single eigenvalue on the others, $y_j$. On $[-1,1]$ the average of $\log|x-y|$ is at least $\log(1+|y|)-C$ uniformly in $y$. Jensen's inequality lower bounds the conditional normalizer by $e^{-Cn}\prod_j(1+|y_j|)^\beta$. In the tails use $|x-y|\le(1+|x|)(1+|y|)$ and quartic confinement. This gives an exponentially small union bound and the matrix norm bound.

For each fixed index, in probability,
$$
 a_i\to0,\qquad x_{2j-1}\to(j+1)/j,\qquad x_{2j}\to j/(j+1)
 \quad(j\ge1).                                                        \tag{11}
$$
Here are details to avoid any convexity assumption on the external field. We may randomly label the eigenvalues for the preceding conditional estimate. The empirical measure tends weakly in probability to $\mu(dx)=x^2\sqrt{4-x^2}\,dx/(2\pi)$ on $[-2,2]$. Its Cauchy transform is $z^2(z-\sqrt{z^2-4})/2-z$ with the square root asymptotic to $z$. Thus $V-2\int\log|x-y|\,d\mu(y)$ for $V=x^4/4-x^2$ is constant on the support and increases outwards off it. This gives the unique minimum of $\int V-\iint\log|x-y|$ by positivity of the negative log energy on zero-mass differences (equivalently use the integral of $|\widehat{\nu}(t)|^2/t$ on $t>0$, first with factor $e^{-\delta t}$, then $\delta\downarrow0$). On a fixed large compact interval the usual upper bound follows by replacing the log by $\max(\log,-M)$, with diagonal cost $M/n$ in the normalized energy. Taking $M\to\infty$ and compactness separate any closed set missing the minimizer. Jensen against $\mu^{\otimes n}$ gives the matching lower bound for the normalizer, with finite one-site entropy and log integral. The $c-1$ perturbation is uniformly negligible there, and the preceding tail bound suffices.

The first-site spectral weights are independent of the eigenvalues and Dirichlet with parameters $\beta/2$ by the Jacobi change of variables ([tridiagonal representation, Proposition 2](https://arxiv.org/pdf/1306.4832)). Their conditional variance for a bounded statistic is $O(1/n)$. Hence the fixed moments of the first-site spectral measure converge in probability. Gram orthogonalization gives (11). Explicitly, for the semicircle monic orthonormal polynomials $P_m$ satisfying $xP_m=P_{m+1}+P_{m-1}$, the even degree $2j$ monic polynomials for $\mu$ are $P_{2j+1}/x$ with squared norm 1. For odd degree $2j-1$, multiply the desired polynomial by $x$. It is $P_{2j}$ corrected by a combination of the lower even polynomials of minimum squared norm to vanish at zero. As $P_{2k}(0)=(-1)^k$, the correction has squared norm $1/j$. Taking consecutive norm ratios proves the formulas.

**Local ground states.** In probability, uniformly for $i/n\ge\delta>0$,
$$
 |R_i|+\sqrt{x_{i-1}}\,|a_i+a_{i-1}|+
                    |p_i-(1-i/n)|\ \longrightarrow\ 0 .              \tag{12}
$$
Also, for every $\eta>0$,
$$
 \lim_{\delta\downarrow0}\lim_{m\to\infty}\limsup_{n\to\infty}
 \mathbb P\left\{\max_{m\le i\le\delta n}|(r_i,u_i)|>\eta\right\}=0.  \tag{13}
$$

We prove these claims by a finite-block replacement argument. On bounded configurations, for any fixed block length and any fixed positive saving, with probability tending to one no replacement saves that much action anywhere. Use the polynomial terms in (4) touching the free sites and the log terms at free sites. For precision, take as reference at each free $x_i$ the finite-on-compacts measure $x_i^{\gamma-1}dx_i$, $\gamma=\kappa/2$, leaving log coefficient $1-i/n-\gamma/(n\kappa)>0$ in the action. First allow competitors in any fixed box with free $x$ bounded below by a fixed positive constant. The improved action persists to within half the saving in a ball of uniformly positive reference volume, by uniform continuity with bounded neighbors. Conditional integration over the original bounded box then costs at most $C e^{-c n}$ relative to the improved ball (use the best competitor in the compact box). Sum over positions. This also works for blocks ending at $n$ with $x_n=0$ fixed. Exhaust lengths, boxes and rational savings by a slow diagonal choice.

Consequently any translated subsequential limit of such good configurations with centers $i\to\infty$, $i/n\to v$, is a local minimizer under every finite replacement. The domain is the full integer line or a line ending at the actual last site. To see the passage to the limit, hold the exterior fixed on each array, compare to fixed interior competitors, and cancel every exterior-only term before taking lower limits. For $d=1-v>0$, no $x$ in the limit can be zero, by the one-site log cost, and these $x$'s are bounded below uniformly on the limit line by the same comparison to $x=1$. For $d=0$ the residual log costs have nonnegative lower limit even at zero, and competitors with zeros can be approximated by positive ones. This proves the local comparison also in that case. The limiting bonds are (5) with $c=1$, constant $d$, and $g_0(p)=p$. On a line with a last site necessarily $d=0$, so this expression is exact there as well.

We detail why such a bounded local minimizer has zero action on each bond. For $d>0$ a zero bond joins consecutive members of a two-periodic state
$$
 a_i=(-1)^i z,\qquad x_i=1-z^2/2+(-1)^i b,\qquad
 b^2=(1-z^2/2)^2-d,\quad |z|\le\sqrt{2-2\sqrt d}.                     \tag{14}
$$
The parameter curve is connected of finite length, a point for $d=1$. Compare on arbitrarily long intervals to a fixed zero state with bounded end costs. Nonnegativity gives finite total action. Far out on each side, the endpoint states therefore approach the set of zero states by compactness. They can be joined at cost tending to zero. Project each to a zero state, traverse the parameter curve at equal arc-length increments across the interval and use the indicated parity. Each internal bond costs at most a constant times the squared step, by smoothness and quadratic vanishing, and the end errors vanish. Local minimality forces every bond to be zero.

For $d=0$, a zero configuration consists of single sites $a=\pm\sqrt2$ and pairs with opposite diagonals $z,-z$ and internal $x=2-z^2$, with zero edges between pieces. This follows from $p=0$, $R=0$ and the weighted diagonal sum. In the finite-action argument compare to all single sites. To splice two distant ends, any limiting left state with outgoing $x>0$ can be completed by a partner with outgoing zero, and one with $x=0$ can immediately be followed by singles. At the right join, a fixed state $(a,x)$ on the zero set has incoming edge $2-a^2-x\ge0$, zero if $x>0$. If positive, put a partner immediately before it, with incoming zero. These prescriptions match the fixed ends up to errors tending to zero by compactness of limiting zero bonds. A free terminal end can simply finish with a single site. This proves the same vanishing conclusion even on a half-line. Now (12) and (13) follow by contradiction and subsequence extraction, using $d=1$ in (13).

## 4. A uniform scale bound and interior convergence along subsequences

Write
$$
 m_i=\max\{1/i,h,\sqrt{i/n}\},\qquad
 Z_n=\max_{1\le i<n}|(r_i,u_i)|/m_i .
$$
We claim $Z_n$ is tight. First note two properties of (10). For bounded endpoint sets on $[-L,L]$, as $L\to\infty$ all minimizing paths for $q=0$ approach zero uniformly on any fixed central interval. For $q=1$ they approach the **set** of constant unit vectors there, in sup distance. Indeed comparison with a well, using fixed-length connections at the ends, bounds the total action by a constant. On compact sets the kinetic bound and potential give boundedness and equicontinuity. A diagonal limit is a finite-action whole-line local minimizer (use lower semicontinuity and adjust competitor endpoints linearly). It approaches the well set at either end by uniform continuity and finite potential integral. Connect those distant states to nearest wells in unit lengths and then along the unit circle, or stay at zero for $q=0$. Cost tends to zero. This proves both assertions. In particular a fixed large finite $L$ suffices for any prescribed central tolerance.

Here are details of the covering used with (9). On $Z_n>K_0$ take a maximizing site $i$, with amplitude in $[\rho,2\rho)$ for a dyadic $\rho$. For any fixed small $\rho_0$, the case $\rho\ge\rho_0$ has probability tending to zero as $K_0\to\infty$ in limsup over $n$, by boundedness and (13), since $i\ge K_0/C$ and $i/n\le C^2/K_0^2$ on the bounded event. Otherwise
$$
 i\ge K_0/(2\rho),\quad i/n\le4\rho^2/K_0^2,\quad
 h\le 2\rho/K_0,\quad N=n\rho^3\ge(K_0/2)^3 .
$$
Cover the possible sites by centers on a grid of spacing $\lfloor1/\rho\rfloor$, using blocks of half-length $\lfloor L/\rho\rfloor$ about these centers. There are at most $C(1+N)$ such centers. On the selected block $m_j\le 2m_i$ for $K_0$ large compared to $L$, hence all raw amplitudes are at most $4\rho$ and $|U|\le5$. The central scaled interval $[-2,2]$ sees $|U|\ge 3/4$. Meanwhile $|q_j|/\rho^2\le C_s/K_0^2+O(L/N)$. Choose $L$ by the $q=0$ property above for endpoints bounded by 5. For small enough $\rho_0$ and large enough $K_0$, the small-noise estimate bounds this restricted event on each deterministic block by $e^{-c_0N}$, conditional on any allowed endpoints. The event does not require conditioning on which site maximizes. Summing $C(1+N)e^{-c_0N}$ over dyadic $\rho$ with $N\ge(K_0/2)^3$ gives a vanishing bound since $N$ changes by factors of eight. This proves tightness.

On any interior interval, use a slightly larger interval and restrict to $Z_n\le C$ for an arbitrarily small loss of probability. The scaled endpoints are then bounded and paths lie in a fixed larger ball in the local chart. For an upper bound on the probability of any bad modulus of continuity event intersected with this restriction, use the ordinary conditional bridge further restricted just to that ball. Indeed the probability of the ball is at most one. Section 2 yields tightness uniformly for the allowed endpoints. Hence $X_n$ is tight locally.

Every limit satisfies (1). To spell out the removal of truncation, take endpoints at lattice sites tending to the desired times. Test the conditional identity against bounded continuous interior and exterior cylinder functions, moving the times by interpolation if necessary. Replacing the conditional kernel by the ball-restricted one costs at most twice the test bound times the unconditional exit probability, including exits from the chart and endpoints outside the ball. This tends uniformly to zero as the ball grows by tightness of $Z_n$. For endpoints in a fixed smaller compact set the restricted kernels converge uniformly as in Section 2, and the limiting restricted bridges converge uniformly to the unrestricted ones as the radius grows by Gaussian tails and a positive lower bound on the normalizers. Tightness permits the smaller compact set to exhaust the endpoints. Bounded monotone class extension gives the conditional law claimed.

## 5. Transport of the left entrance direction

To control eigenfunctions as well as fields, we prove the uniform entrance estimate
$$
 \lim_{m\to\infty}\limsup_{n\to\infty}
 \mathbb P\left\{\sup_{m\le i,\ ih\le 1/m}
       |i(r_i,u_i)-e|>\eta\right\}=0,\qquad e=(-2,0),\quad \eta>0 .    \tag{15}
$$
An empty supremum of errors is zero. Qualitative convergence to a minimizer at each scale would not suffice, since angular errors can accumulate.

Work on $Z_n\le C$ and use dyadic starting indices $j$ with $j$ large, $jh$ small. Put
$$
 \rho=1/j,\quad N=(jh)^{-3},\quad D_0=\min(j,N),\quad
 M=\lfloor D_0^{1/8}\rfloor,\quad \delta=D_0^{-1/12}.
$$
On $[j,Mj]$ the scaled time variable is $v=i/j$. Since $Mjh\le N^{-5/24}$, $m_i=1/i$ throughout for $D_0$ large. Thus $|U_i|\le C_1/v$ by (6), in particular the far endpoint is at most $C_1/M$. Also
$$
 |q_i|/\rho^2\le C_s(N^{-2/3}+M/N).
$$
Let $f$ be the unique minimizer with those endpoints of $K+P_0$, where $P_0=\sum\rho |U_i|^4/8$. It lies in the endpoint ball by metric projection, and $K(f)+P_0(f)\le C_2$ by joining to zero in unit lengths. We show
$$
 \mathbb P\{Z_n\le C,\ \max_{j\le i\le Mj}|U_i-f_i|>\delta\}
 \ \le C_3\exp(-c_3 N D_0^{-7/24}) .                                 \tag{16}
$$
All constants can depend on $C$. In estimating this event, fix the block endpoints in their indicated ranges and enlarge the interior restriction to the fixed chart ball containing these paths and a unit neighborhood of $f$.

Indeed, translate by $f$ and put $z=U-f$. In the convex action all first variations cancel, and the remainder is $K(z)$ plus a nonnegative potential remainder bounded by $C_4 M\|z\|_\infty^2$ for $\|z\|_\infty\le1$. In (9), use $K(U)\le 2K(z)+2K(f)$. Replacing $P$ by $P_0$ and including all errors changes the log weights by at most
$$
 C_5\rho N K(z)+ C_5 N M(\rho+N^{-2/3}+M/N)+C_5 M .
$$
For the upper integral use centered Gaussian stiffness $\kappa-O(\rho)$, discarding the nonnegative potential remainder. The bridge maximum tail is at most $C'\exp(-c'N\delta^2/M)$. For the lower integral use stiffness $\kappa+O(\rho)$ on $\|z\|_\infty\le C'\sqrt{M/N}$, a set of probability at least $1/2$ by Brownian scaling, paying $O(M^2)$ in log for the potential remainder. The ratio of Gaussian prefactors costs $O(M)$ in log. The total additional log cost is at most
$$
 C_6\{N M(\rho+N^{-2/3}+M/N)+M^2+M\}
    =o(ND_0^{-7/24}),
$$
since $M\le D_0^{1/8}$ and $j,N\ge D_0$. This proves (16) without conditioning any bridge on the global scale bound.

For $p=U_j$ compare $f$ to
$$
 g(v)=\frac{p}{1+(v-1)|p|/2},\qquad g''=|g|^2g/2 .
$$
The discrete Euler equation for $f$ is the same with the centered mesh second derivative. The residual for $g$ is $O(\rho^2)$ by a bounded fourth derivative. The norm of $f-g$ has discrete second derivative at least $-C_7\rho^2$ by convexity of the norm and monotonicity of $x\mapsto |x|^2 x$ (at zero use the zero subgradient). Comparing to a parabola and using $|g(M)|=O(1/M)$ gives
$$
 \max |f_i-g(i/j)|\le C_8(1/M+\rho^2 M^2).
$$
Consequently for $1\le v=i/j\le2$, except for the events in (16), writing $p_j=j(r_j,u_j)$ in the original variables,
$$
 \left|i(r_i,u_i)-\frac{v p_j}{1+(v-1)|p_j|/2}\right|
                    \le C_9 D_0^{-1/12}.                            \tag{17}
$$
This uses the $O(1/j)$ scaled change in (6) on the first doubling.

Start at a fixed dyadic $j_0$ and iterate through the last dyadic $j$ with $jh\le b$ for small $b$. The sum of errors in (17) is bounded by $C_{10}(j_0^{-1/12}+b^{1/4})$ by two geometric series. The sum of failure probabilities also tends to zero as $j_0\to\infty$, $b\downarrow0$, since $ND_0^{-7/24}\ge D_0^{17/24}$. The displayed map preserves direction and moves the radius monotonically toward 2 for $1\le v\le2$. While radii stay in $[1,3]$, the direction errors are bounded by a constant times the additive errors. Thus small total error and a starting point close to $e$ keep all radii in this range and all vectors close to $e$, by induction. By (11) the initial $p_{j_0}$ tends to $(-2j_0/(j_0+2),0)$ for even $j_0$. First choose $C$ for a small loss, then $j_0$ large and $b$ small, and take $n\to\infty$. This proves (15).

## 6. Freezing on the right

For each fixed $R>0$ and $\eta>0$, with probability tending to one in the order $n\to\infty$ then $m\to\infty$, the following holds simultaneously for
$ih\ge m$, $i/n\le 1/m$. Writing $\rho_i=\sqrt{i/n}$,
$$
 \inf_{|\omega|=1}\
 \max_{|j-i|\le R/\rho_i}
 \left|\rho_i^{-1}(r_j,u_j)-\omega\right|\le\eta .                   \tag{18}
$$
Only existing interior sites are considered. On $Z_n\le C$ group the centers by dyadic $\rho\le\rho_i<2\rho$. Cover by the same grid of spacing $\lfloor1/\rho\rfloor$ as before. For each grid center $k$ use the actual scale $\sigma=\sqrt{k/n}$ and half-length $\lfloor L/\sigma\rfloor$. Here $n\sigma^3=(kh)^{3/2}$ tends uniformly to infinity as $m$ grows, and $\sigma$ tends uniformly to zero. On the block $q_j/\sigma^2=1+o(1)$ since its two errors are $O(L/(n\sigma^3))$ and $O_s((kh)^{-1})$. The scaled states are bounded by $2C+1$ for large $m$. All prescribed windows covered by that center lie in its central scaled interval of radius $2R+4$, and the relative difference between $\sigma$ and each covered $\rho_i$ tends to zero. Choose $L$ by the $q=1$ minimizer property of Section 4. By (9)–(10) a central failure with tolerance $\eta/2$ in the chart costs at most $\exp(-c n\sigma^3)$. There are $O(1+n\rho^3)$ centers per scale and $n\rho^3\ge m^{3/2}/8$. Summing as in Section 4, and using the $O(\sigma)$ scaled chart error, proves (18).

Equations (15) and (18) imply (2) for every subsequential field law. For instance pass first to fixed compact intervals of the relevant tail, using open strict violations with slightly relaxed tolerance, then exhaust the tail. The probability of a violation anywhere beyond the cutoff tends to zero. Countably many tolerances suffice. We have proved existence of a law satisfying (1)–(2).

## 7. Why the infinite-interval field law is unique

On each interior compact interval the path avoids the origin almost surely. This follows by taking a slightly larger interval in (1) and using polarity of a point for planar Brownian motion. Write $R=|X|$ in this section and take the angle modulo $2\pi$. By the Brownian [polar representation, formula (104)](https://www.stat.berkeley.edu/users/aldous/205B/pitman_yor_guide_bm.pdf#page=52), the radial reference is Bessel of dimension two with generator $(\partial_R^2+R^{-1}\partial_R)/(2\kappa)$, and the angle runs on independent circular Brownian time
$$
                \tau(a,b)=\int_a^b \frac{dt}{\kappa R^2(t)} .
$$
Thus given the endpoints of a vector bridge, its radial law is the tilted Bessel bridge further weighted by the circular transition density for the total clock and prescribed angular difference. Given the radii, the angle is a circular bridge. These disintegrations follow by conditioning the polar transition laws, or by multiplying their densities on a partition. Endpoint-only density factors disappear on normalization.

First the radial law under any solution satisfies the scalar Bessel bridge specification with just the weight (1). To justify removing the angular factor, fix $[l,r]$ and enclose it in $[l,b]$, $b\to\infty$. Condition on the vector exterior of the latter and all radii in $[r,b]$. All finite endpoint vectors have densities at distinct interior times by applying (1) on a strictly larger interval. Thus conditional kernel identities valid almost everywhere in the endpoints suffice. The conditional radial bridge on $[l,r]$ has the extra factor given by the circular heat kernel at time $\tau(l,r)+\tau(r,b)$. The latter summand diverges almost surely by (2). By the Fourier series $1+2\sum_{k\ge1}e^{-k^2 t/2}\cos(k\theta)$ relative to uniform measure, the factor tends uniformly to 1 for every choice of the inner radii. Integrating against radial exterior tests gives the assertion by bounded convergence of normalized expectations.

Conversely given the whole radius, angular finite-dimensional laws are uniquely determined. Condition additionally on the vector exterior of $[a,b]$ containing the test times and let $a\downarrow0,\ b\to\infty$. The final transition and the bridge denominator tend to 1 in uniform-measure convention, and the initial angle tends to $\pi$ by (2). The clock from zero is finite at every finite time. Thus the conditional angle is circular Brownian motion from $\pi$ on time $\tau(0,t)$. In particular no angular parameter is left at infinity.

We now prove uniqueness for the radius. The point is that although the middle potential need not be convex, both tails forget their remote radial endpoints. On a tube bounded away from zero and infinity on a finite interval the weighted Bessel paths, killed at the tube boundary, have the scalar Brownian kernel of variance rate $1/\kappa$ with killing potential
$$
 W(t,r)=\frac{\kappa}{8}(r^2-t-s)^2-\frac{1}{8\kappa r^2}             \tag{19}
$$
times the endpoint factor $\sqrt{r_{\rm end}/r_{\rm start}}$. This follows by conjugating the generator by $\sqrt r$, or applying Itô's formula to $\log r$. Only kernel cross ratios will be used.

### A kernel estimate with moving walls

Let $K(x,y)$ be the Brownian kernel on $[a,b]$ restricted between two smooth separated walls with smooth potential satisfying $W_{rr}\ge\kappa m(t)$ there for continuous $m\ge0$. For endpoints strictly inside the walls,
$$
 \left|\log\frac{K(x,y)K(x',y')}{K(x,y')K(x',y)}\right|
 \le \frac{\kappa |x-x'||y-y'|}{z(b)},\qquad
 z''=m z,\quad z(a)=0,\quad z'(a)=1 .                                \tag{20}
$$
Here is a proof. On a uniform mesh of size $d$, use Gaussian steps and weight the interior sites by $\exp(-dW)$ restricted to their wall intervals. A single-site conditional given its neighbors has negative log second derivative at least $\kappa(2/d+d m_i)$. A density proportional to $e^{-F}$ on an interval with $F''\ge c>0$ has variance at most $1/c$. To see this, integrate $(r-\mathbb E r)F'(r)$ by parts (the boundary term subtracts a nonnegative quantity), then use monotonicity of $F'-cr$. Thus the conditional mean increases with each neighbor with derivative at most $1/(2+d^2m_i)$ by differentiation of the exponential tilt.

With $x$ fixed and $y'\ge y$, couple two mesh bridges in order by successive single-site conditional resampling with common quantiles. The conditionals are stochastically ordered by the linear tilt. An ordered stationary coupling for random uniform site updates exists by compactness and Cesàro averaging from ordered starting states. The marginals are the Gibbs measures, since on this fixed finite mesh a complete sweep has densities uniformly bounded below on the product of the wall intervals and occurs with positive probability. At stationarity the mean differences $D_i$ satisfy
$(2+d^2m_i)D_i\le D_{i-1}+D_{i+1}$, with $D_0=0,D_p=y'-y$ for $p$ steps. The discrete maximum principle gives $D_1\le (y'-y)d/z_p$ where $z_0=0,z_1=d$, and $z$ solves the equality recurrence. The difference of the $x$ log derivatives of the two kernels is $\kappa D_1/d$. Integration yields (20) on the mesh. The recurrence converges to the stated ODE by its summed Volterra equation. Sampled continuous bridges and dominated convergence give kernel convergence, since first touching a smooth wall and then staying on its allowed side has probability zero. The kernel is positive by the support of a bridge about any strictly interior joining path. This proves (20).

### Comparing radial laws

Take a small $l>0$ and large $r$, outside a fixed test interval. On $[a,l]$ impose the tube $1.9/t<R<2.1/t$ and on $[r,b]$ impose $0.9\sqrt t<R<1.1\sqrt t$. For both putative laws the probability of a violation is as small as desired by (2), uniformly in $a<l$ and $b>r$ once $l,r$ are chosen. Since
$$
 W_{rr}/\kappa=(3R^2-t-s)/2-3/(4\kappa^2 R^4),
$$
one may take $m=4/t^2$ on the left and $m=1$ on the right. In (20) on the left, with $p=(1+\sqrt{17})/2>2$,
$$
 z(l)=\frac{a}{2p-1}\big((l/a)^p-(l/a)^{1-p}\big) .
$$
On the right $z(b)=\sinh(b-r)$. Hence the supremum cross-ratio log bounds go to zero, even allowing the whole endpoint widths $O(1/a)$ and $O(\sqrt b)$ at the remote ends.

Indeed, condition each radial law on both tube events and on the outer radii at $a,b$. The law on $[l,r]$ is a common middle path measure weighted by the two restricted tail kernels evaluated at its endpoints. The middle measure can be taken as the Bessel motion integrated over initial radius with Lebesgue measure and weighted by (1), restricting its endpoints to the inner wall intervals. All endpoint factors independent of the remote data can be included in it. More explicitly, the left kernel is evaluated at $(R(a),R(l))$ and the right kernel at $(R(r),R(b))$. By (20), the ratio of weights for any two choices of remote radii has log oscillation tending uniformly to zero, so the normalized laws have vanishing total variation distance, also after mixing in the remote data. Removing the tube conditions costs at most their failure probabilities. Send $a\downarrow0,b\to\infty$ and then let those failure probabilities tend to zero. This proves equality on every compact test interval, completing uniqueness and convergence of the full sequence of fields.

## 8. A pathwise framework and the continuum operator

For the remaining convergence proof take any subsequence. We can pass to a further subsequence on a common probability space with the following properties almost surely.

1. The fields converge locally uniformly to $X$, (11) holds for every fixed site, the coefficients are uniformly bounded, and (12) holds for every rational $\delta>0$.
2. For any positive tolerance, (15) and (18) hold as eventual deterministic bounds, with some fixed sufficiently large cutoff $m$ and all sufficiently large $n$, with any prescribed fixed $R$ in (18).

For clarity on this use of coupling, include in the tight family, besides the finite arrays (padded by zeros in product topology) and the interpolated fields (extended constantly outside their mesh), their maximal entry bounds, the sup errors of (12) for rational cutoffs, and the **least integer cutoffs** in (15), (18) for tolerances $1/k$ and positive integer $R$. These cutoffs are tight by monotonicity, and the arrays have tight coordinates. Countable product tightness, subsequence extraction and the Skorokhod representation theorem give the assertions, since integer cutoffs converge eventually and finite-array identities hold simultaneously. All subsequent deterministic arguments are on this event.

For the actual input field put $Q_*=Q(Y,-A)$. On ordinary $L^2((0,\infty),\mathbb C^2;dt)$ consider
$$
                \mathcal D=-2J\,\partial_t+J Q_*                        \tag{21}
$$
initially on smooth compactly supported functions. It is symmetric. Its equation at energy $\xi$ is $g'=(Q_*+\xi J)g/2$. With the determinant-one fundamental matrix $\Psi_*$ at zero based at $t_*$, substitution $g=\Psi_*v$ gives (3) with $H_*=\Psi_*^T\Psi_*/2$, using $\Psi_*^T J\Psi_*=J$. The map $v\mapsto\Psi_*v/\sqrt2$ is unitary from $L^2_{H_*}$ and intertwines the maximal differential expressions.

Here are explicit endpoint checks. Near zero set $v_0=-\log t$. The equation becomes
$$
 dg/dv_0=(\operatorname{diag}(1,-1)+o(1))g
$$
by (2), for each fixed complex energy. The cone $|g_1|\ge|g_2|$ is forward invariant for large $v_0$ since on its nonzero boundary the derivative of $|g_1|^2-|g_2|^2$ is strictly positive. Once inside, $|g_1|$ grows at least as $e^{3v_0/4}$ up to a constant, precluding $L^2(dt)$. A square integrable solution therefore stays outside the cone and $|g_2|$ decays at least as $e^{-3v_0/4}$. It tends to zero at that end. At infinity any two square integrable solutions tend jointly to zero along a sequence. Constancy of the determinant of solutions at the same energy now gives at most one square integrable direction at each end. Moreover a global square integrable solution at nonreal energy must vanish, by integrating the Lagrange identity with these vanishing boundary values along the sequence. The adjoint domain consists of locally absolutely continuous functions with the expression in $L^2$ by distributional differentiation. Thus both deficiency spaces vanish, the closure is self-adjoint with the indicated test core, and the endpoints are limit point. For completeness, at either end there is also a nonzero local $L^2$ solution for nonreal energy. Solve from a moving regular truncation with real coordinate line there and normalize the value at a fixed interior point to have norm one. The identity $(g^*Jg)'=-i\operatorname{Im}(\xi)|g|^2$ bounds the squared integral to the truncation by $1/|\operatorname{Im}\xi|$. Take a convergent subsequence of the unit data and use local ODE convergence and Fatou's lemma. The endpoint classification carries over to the canonical realization by the unitary identification. Simplicity follows from the determinant argument. Discreteness will follow from the approximation below.

## 9. Transfer and operator conventions

Let $f$ solve the recurrence for $T$ at $E=h\xi$. From $(f_i,b_{i-1}f_{i-1})^T$ the one-site forward matrix is
$$
 M_i(E)=\begin{pmatrix}(E-a_i)/b_i&-1/b_i\\ b_i&0\end{pmatrix}.
$$
Use the state $(-1)^j(b_{2j}f_{2j},f_{2j+1})^T$ at cell $j$, so $P$ interchanges the two coordinates of the preceding convention. From $j$ to $j+1$, with $o=2j+1,\ d=2j+2$,
$$
 -P M_d(E) M_o(E)P
 =\begin{pmatrix}
 b_d/b_o &-b_d(E-a_o)/b_o\\
 (E-a_d)/(b_db_o)& b_o/b_d-(E-a_d)(E-a_o)/(b_db_o)
 \end{pmatrix}
 =I+h(Q_*(2jh)+\xi J)+o(h).                                         \tag{22}
$$
The error is uniform for cells in a compact interior interval and $\xi$ in compact subsets of $\mathbb C$, by the local uniform convergence of both staggered entries. The cell length is $2h$. Thus the based products $F_n(t,\xi)$ from a cell tending to $t_*$ to a cell at $t$ converge locally uniformly to the fundamental solution of (21), by the Euler product estimate (sum the local errors with bounded exponential amplification). This works backwards by inversion as well.

In this frame the zero-normalized transfer from $l$ to $r$ is
$$
 F_n(r,0)^{-1} F_n(r,\xi) F_n(l,\xi)^{-1} F_n(l,0).
$$
It converges to the transfer of (3) with $H_*$. Equivalently for a single interval one may take $t_*=l$ and multiply its transfer on the left by its zero-energy inverse. The common frame matters if one wants composition across intervals. Scalar alternating signs cancel. A final unpaired step cancels up to $O(h)$ on compact sets because its value at zero is boundedly invertible and its energy increment is $O(h)$. One may take all base cells at the same parity as above, or use the corresponding fixed free one-step basis rotation for the other starting parity. With a common base, endpoint parity needs no correction after normalization. Equation (22) explains both equal off-diagonal field signs and the reflection specified in Section 1.

**If the starting parity is left unspecified.** The preceding convergence uses one fixed basis $P$ and the same base parity for every $n$, for example the odd recurrence index $2\lfloor t_*/(2h)\rfloor+1$. In fact a claim for unaligned, parity-changing starting indices with each interval normalized independently would be false in general. In the swapped basis a change of starting site by one conjugates the limiting left-normalized family by $PJP=-J$, since the removed step at both energies tends to this same matrix. This rotates $Q_*$ to $-Q_*$. For a transfer $C(t,\xi)$ based at $l$, one recovers
$$
   -J\partial_t\partial_\xi C(t,0)=H_*(t),\qquad
                        2H_*'(l)=Q_*(l).
$$
Thus the two family laws would imply the same distribution for $Y(l)$ and $-Y(l)$ if they agreed. This fails for all sufficiently small $l$ by (2). No one fixed conjugation applied to both subsequences removes their difference. Taking the common base as above fixes the ambiguity even if evaluation times are rounded to either parity.

Use the isometry $I_n$ into ordinary $L^2$ given on $[2jh,2(j+1)h)$ by
$$
       (2h)^{-1/2}(-1)^j(f_{2j}, f_{2j+1})^T,\quad j\ge0
$$
with absent entries zero. In the interior this differs from the transfer state only by the factor $b_{2j}$ on the first coordinate and the normalizing scalar. Writing $g_j$ for the cell values, the two components of $I_n T f$ are
$$
 a_{2j}g_{1,j}+b_{2j}g_{2,j}-b_{2j-1}g_{2,j-1},\qquad
 a_{2j+1}g_{2,j}+b_{2j}g_{1,j}-b_{2j+1}g_{1,j+1}.
$$
For every smooth compactly supported $g$, sample its values at the left cell endpoints to obtain $I_n f^{(n)}$. The two differences divided by $h$ give $2g_2'$ and $-2g_1'$ from their constant-coefficient parts, and the remaining multiplication matrix tends to $\left(\begin{smallmatrix} A&Y\\Y&-A\end{smallmatrix}\right)=JQ_*$. Thus
$$
         I_n f^{(n)}\to g,\qquad I_n(T/h)f^{(n)}\to\mathcal D g
                       \quad\text{in }L^2.                           \tag{23}
$$

## 10. No escape of bounded-energy eigenvectors

Fix $|\xi_n|\le B$ and normalized real or complex eigenvectors $Tf=h\xi_n f$. Here a normalized state is the transfer state in (22) divided by $\sqrt{2h}$. On every compact interior interval, (22) gives bounds on normalized states by their values at any one cell of a slightly larger interval. Some such state is bounded by the $L^2$ normalization and the length of that interval. The increments of the transfer states divided by $\sqrt{2h}$ are $O(h)$ there, and $b_{2j}=1+O(h)$. This gives local precompactness of $I_n f$ with continuous limits, by linear interpolation of transfer states. We prove tightness of the squared norms.

**Left.** On $m\le i$, $ih\le 1/m$, for small prescribed error $\eta$ and sufficiently large $m$, the matrix in (22) from cell $j$ with $i=2j$ has the form
$$
 I+i^{-1}\{\operatorname{diag}(-2,2)+E_i\},\qquad
 \|E_i\|\le C(\eta+1/m+B/m)
$$
when both sites are in the range. This follows by (15) and Taylor expansion, allowing an $O(1/i^2)$ error in replacing the neighboring inverse indices. Choose the error sufficiently small. Then $|v_1|\le |v_2|$ is invariant for these transfer states $v$, and $|v_2|$ increases by a factor at least $1+1/i$ at each step, by the triangle inequality. Start at a fixed cell with $2j\ge m$. By (11) the solution from $f_0=0,f_1=1$ tends there to one with zero first component and nonzero second component, since at zero energy all limiting diagonals vanish. All eigenvectors are multiples of this left solution, and the finitely many earlier entries are bounded in magnitude by a fixed multiple of the starting second component. The factors $b_{2j}$ on the cone range are bounded away from zero. The second component in the normalized states at a cell tending to $1/(2m)$ is bounded by the interior estimate. Hence all earlier normalized cell values are bounded by a constant depending on $m,B$ and the coupled realization, uniformly in $n$ large. This bounds the mass in $(0,\varepsilon)$ by $C_m(\varepsilon+h)$ for $\varepsilon<1/(3m)$.

**Right.** We show that for all sufficiently large $T_0$ and all sufficiently large $n$, vectors $v$ supported where $ih\ge T_0$ satisfy
$$
                   \|Tv\|\ge c_* h\sqrt{T_0}\,\|v\|                 \tag{24}
$$
with $c_*>0$ independent of $T_0$. First fix a large constant $L$. On a window of radius $L/\rho_i$ about $i$ in (18), $\rho_i=\sqrt{i/n}$, the coefficients can be approximated to $C\eta\rho_i+C\rho_i^2$ by
$$
 a_j=\epsilon_j \rho_i\omega_2,\qquad
 b_j=1+\epsilon_j\rho_i\omega_1/2,\qquad |\omega|=1 .
$$
For this two-periodic whole-line model the gap in absolute value is at least $\rho_i$. Indeed its diagonal anticommutes with the hopping part, and the hopping part, in even and odd coordinates, has off-diagonal block the sum of two shifts with coefficients $1\pm\rho_i\omega_1/2$. On unit vectors this block and its adjoint both have output norm at least $\rho_i|\omega_1|$ by the reverse triangle inequality. Squaring and adding the diagonal proves the bound. Take small $\eta$ and a sufficiently large cutoff in (18), using a slightly larger window to cover the outer bonds. The triangle inequality then gives $\|Tv\|\ge \rho_i\|v\|/2$ for vectors supported in this window.

For any fixed $\delta>0$ the region $i/n\ge\delta$ instead admits the uniform bound $\|Tv\|^2\ge(\delta/2)\|v\|^2$ eventually on supported vectors. By (12) the diagonal of $T^2$ is $2+o(1)$, its first off-diagonal is $o(1)$ and its second off-diagonal is bounded by $\sqrt{1-\delta}+o(1)$ on the compression. Use $2-2\sqrt{1-\delta}\ge\delta$. This estimate includes the last site.

We give the localization details so the dependence of the two bounds on window size is explicit. Introduce the increasing coordinate
$$
                  y(i)=\frac{2i^{3/2}}{3\sqrt n},\qquad y'(i)=\rho_i .
$$
Use a real Lipschitz partition $\chi_k(i)$ of squared sum one in $y(i)/D$, supported on $|y(i)/D-k|\le1$ for integers $k$. For example use normalized translates of the tent function. Here $D$ is a large fixed constant. On the support of $v$ we have $y(i)\ge 2T_0^{3/2}/3$. In any active window the ratios of all $\rho_i$ there are within $[1/2,2]$ for $T_0$ sufficiently large compared with $D$, and its index diameter is at most $4D/\rho_i$ by the mean value theorem. Choose $L=4D+4$ above. In each window choose a site of the support of $\chi_k v$. If its $i/n$ is below the fixed cutoff $1/m$ in (18), the first estimate applies for $T_0\ge m$. Otherwise the entire window is eventually in $j/n\ge1/(2m)$. More precisely, by (12) uniformly there the diagonal dominance lower bound in each row of the compression of $T^2$ is
$2-2\sqrt{1-j/n}+o(1)\ge j/n+o(1)$, using uniform continuity of the square root for the shifted bonds. Thus for an absolute $c_1>0$ both bounds give
$$
             \sum_k\|T\chi_k v\|^2\ge c_1\sum_i\rho_i^2 |v_i|^2 .
$$
The coefficient bound gives
$\sum_k\|[T,\chi_k]v\|^2\le C D^{-2}\sum_i\rho_i^2|v_i|^2$
by finite overlap and the Lipschitz estimate for adjacent sites. The triangle inequality on the direct sum and $\sum_k\|\chi_k Tv\|^2=\|Tv\|^2$ prove (24) by choosing $D$ first so $\sqrt C/D<\sqrt{c_1}/2$, then $m$, then $T_0$. Here $\rho_i^2\ge h^2 T_0$ on the support.

Apply (24) to $v_i=\chi(ih/T_0) f_i$ with a Lipschitz cutoff zero up to 1 and one from 2 on. The commutator norm is $O(h/T_0)$, so
$$
        (c_*\sqrt{T_0}-B)\|v\|\le C/T_0 .
$$
This proves the right tail bound and hence global precompactness of the embedded normalized eigenvectors at bounded scaled energies.

## 11. Completeness of the spectral limit

For a converging sequence of bounded scaled eigenvalues, any strong subsequential eigenvector limit has norm one and solves (21) by (23) tested against the core. Orthogonal sequences within each matrix retain their inner products in simultaneous limits. The number of scaled eigenvalues in a fixed bounded interval is uniformly bounded along the coupled sequence. Indeed the union of these embedded normalized eigenvector sets is totally bounded by Section 10 and finite-dimensional compactness for bounded matrix sizes. Each orthonormal set has pairwise distances $\sqrt{2}$, so its size is bounded by the number of radius-$1/2$ balls in a fixed finite cover.

For the reverse inclusion, every real $\lambda$ in the spectrum of the self-adjoint closure has unit approximate eigenvectors in the test core by the spectral theorem and core approximation. Equation (23) then gives
$\operatorname{dist}(\lambda,\operatorname{spec}(T/h))\to0$
by the finite-dimensional spectral theorem. In particular a bounded interval contains only finitely many distinct limiting spectral points, since arbitrarily many distinct points would force at least that many disjoint approximating neighborhoods in a slightly larger bounded interval. Thus the spectrum is discrete, and all its points are eigenvalues. No point can attract two eigenvalues along a subsequence by orthogonality and simplicity. These statements give vague convergence with multiplicities, by isolating the finitely many points in any compact test region with boundaries off the spectrum. This argument also gives measurability of the limit, for instance by computing spectral distances via a countable dense test core.

Finally each subsequence admits the coupling just used. Uniqueness from Section 7 and reflection symmetry identify the same joint law of normalized transfers and spectrum for every such limit. This proves the theorem.

## Scope of the checks

The accompanying verifier checks exact algebra behind (4)–(9), (11), (14), the left comparison, the radial comparison, (22)–(24) and several normalization identities. The probabilistic and operator convergence arguments are mathematical proofs above. Finite algebra tests alone cannot certify these limits. The result concerns fixed $s$ and $\beta>0$ and makes no assertion about further limits in $s$.
