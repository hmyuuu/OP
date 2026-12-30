# A random-wave matrix model for the scalar de Sitter screen

**PC-14113 · Proposed Full Solution in the spectral and microcanonical conventions of the source**

## 1. Claim and scope

Let [S](https://arxiv.org/pdf/2612.04480) denote the v1 paper specified by the card. The target here is S (3.1), (3.8), (3.20)–(3.24), (4.2)–(4.10), with its free matter Wick rule after (A.18), spectral normalization as in (3.9)–(3.13), and heavy normalization as in (4.28), (4.33). The precise conversion to the unreduced three- and six-label symbols is given below. Only scalar observer segments and scalar external particles are required. A pair of occurrences of the same free field can be contracted. Different species are independent, including copies of equal mass when isolating a particular diagram. With identical insertions one must sum contractions.

**Theorem.** There is a family of ordinary finite quantum systems with normalized identity density matrices and real symmetric insertion matrices at time zero. In an explicit iterated limit it gives the following results.

* On every window consisting of a finite union of bounded observer spectral intervals of positive total measure it has a tracial state and self-adjoint observables. Its joint spectral moments on the window are the indicated amplitudes divided by the empty-loop mass of the window. In particular all noncrossing pairings give the fusion trees, with the required delta functions. The alternating contraction gives the entire scalar tetrahedral matrix element of the $SL(2,\mathbb C)$ change of channel, for arbitrary positive energies and matter labels. No scattering data are used to set the matrix elements.
* The same systems in widening, relatively narrow, high-energy windows give $G_s(t)$ and products thereof for the screen TOCs. For independent $W,V$ at labels $s,s'$, the normalized trace of $W(t)VW(t)V$ tends to 1 at fixed real $t$. At $t=\pm(\log(4M)+T)$ it tends to $B(e^T)$ of S (4.41). Both limits hold also for S's sharp mean in the linear clock. They extend locally uniformly in $|\operatorname{Im}t|<\pi$ or $|\operatorname{Im}T|<\pi$, respectively. In particular they include the two observer shifts. The scrambling limit will be derived directly, without a large-label expansion of a Barnes sum.

The energy-density statement is exact, even away from the heavy limit. The time asymptotics mean limits in the regimes stated. S (4.40) is taken in its heavy approximation regime. We do not claim a uniform subleading error for it. Throughout, limits in volume and random-wave preparation precede the heavy limit.

**Meaning of the trace.** Write $k=2a$ for an observer segment, $m=2s$ for matter, and use
$$
 d\mu(k)=k^2\,dk/2=4a^2 da,\qquad
 g_k(r)=\frac{\sin kr}{k\sinh r},\qquad G_s=g_{2s}.
$$
Take $E(k)=\sqrt{1+k^2}$, or $E(k)=k$ for the linear clock used in S (4.2). Both are functions of the same operator. For an observer band $I$ let $D_I=\mu(I)$. It suffices to use finite unions of bounded intervals. In the normalized system the empty-loop law is $1_I d\mu/D_I$. To read the unnormalized spectral diagrams multiply a trace by $D_I$ once per loop, independently of the number and ordering of the insertions. Equivalently use densities relative to an empty spectral trace. For tests supported on every leg in $I$, this gives exactly the same answer in every larger window. For a constraint on the mean of $n$ positive segment labels with mean at most $B$, the window $[0,nB]$ suffices. Mean densities are obtained by disintegration, or shrinking intervals, with the same empty-loop denominator. One can thus also use the precise mean convention of S, as distinct from a band on each leg.

The unwindowed Plancherel trace of the identity is infinite. It is a weight of infinite mass. A requirement of a single **normalized** state having that unnormalized spectral law even on empty loops would be impossible by finite additivity on disjoint bands. The theorem uses genuine infinite-temperature states at every regulator and for the normalized screen limits. It does not interpret the formal volume division in S (A.14) as a finite total spectral mass.

## 2. Microscopic prescription

Use curvature $-1$ and volume $d\nu=d\mathrm{vol}/\pi^2$ on hyperbolic three-space and its quotients. Take closed hyperbolic three-manifolds $X_j$ of minimum injectivity radius tending to infinity. One prescription starts with any closed orientable hyperbolic three-manifold, for instance the Weeks manifold. In its fundamental group take the intersection of the kernels of all permutation actions of degree at most $j$, and pass to the corresponding cover. Finite generation gives finite index. Residual finiteness of finitely generated linear groups (Malcev's theorem) and normality eliminate all conjugates of the finitely many classes of bounded translation length, eventually for every bound. Finiteness follows by moving a point on each axis into a compact fundamental region and using proper discontinuity. We use the standard existence of closed hyperbolic three-manifolds and this residual finiteness theorem as external inputs. See also the [discussion of finite covers in this introduction](https://msp.org/gt/2015/19-1/gt-v19-n1-p12-s.pdf).

Put $L=-\Delta$ and use any real orthonormal eigenbasis $u_b$ in $L^2(X_j,d\nu)$ with eigenvalues $\lambda_b$. Retain observer modes with $\lambda_b\ge1$ and $k_b=\sqrt{\lambda_b-1}\in I$. Write $P_I$ for this projection. For each independent species $m$ choose $J_m=[m-\delta,m+\delta]\subset(0,\infty)$ and prepare
$$
 X_m(x)=\frac{1}{\sqrt{\mu(J_m)}}\sum_{k_b\in J_m}u_b(x)\,\xi_{mb},
 \qquad \xi_{mb}=R^{-1/2}\sum_{\ell=1}^R Z_{mb\ell}.
$$
Here each $Z$ is the diagonal Pauli matrix with entries $1,-1$ on its own qubit. Different species have separate registers. The Hilbert space is the retained observer space tensored with all the registers for the chosen finite list. Use
$$
 H_{ab}=\delta_{ab} E(k_b)\mathbf 1,\qquad
 (\Phi_s)_{ab}=\int_{X_j}u_a(x)u_b(x) X_{2s}(x)d\nu(x),
 \qquad \rho=\mathbf1/\dim\mathcal H .
$$
These are explicit, generally noncommuting matrices. In particular the registers are inside the trace. No quenched or postselected state is needed. Evolve by $e^{itH}\Phi_s e^{-itH}$. Equivalently the observable is multiplication compressed to the observer band. The manifold is an auxiliary device to generate the couplings. No de Sitter worldline or scattering tensor is included among the microscopic inputs.

Take $R\to\infty$, then $j\to\infty$, then $\delta\downarrow0$. At fixed $j,\delta$ the register moments converge to independent standard real Gaussians. Indeed a surviving term has every bit index repeated an even number of times, and only pair multiplicities survive the normalization. This argument applies to every fixed polynomial. We use $\mathbb E$ for this Gaussian trace below. All constructions are consistent on enlarging the species list.

## 3. The local limit and existence of the state

Here and below a rooted integral means that one spatial point is fixed and the others are integrated in $d\nu$. We first compute with the **volume density** $\mathbb E\operatorname{Tr}_{\rm obs}/\nu(X_j)$.

### Spectral kernels

On the cover the kernel of a heat multiplier $e^{-uL}$, $u>0$, is
$$
 h_u(r)=\frac{\pi^2 e^{-u-r^2/(4u)}}{(4\pi u)^{3/2}}\,\frac r{\sinh r}
       =\int_0^\infty e^{-u(1+k^2)}g_k(r)d\mu(k).
$$
The first formula follows by substituting in the radial heat equation with Laplacian $\partial_r^2+2\coth r\,\partial_r$ and checking the delta initial condition. The second is the Gaussian sine integral. On a quotient sum over all lifts of the second point, by heat equation uniqueness. Orbit points are uniformly separated for large $j$, so the count within radius $r$ is at most $C e^{2r}$ by disjoint balls. Thus on each bounded distance range the kernels converge uniformly to the displayed one. The tails of their row integrals outside distance $A$ are at most the cover tails, by unfolding. On the diagonal they are uniformly $O(u^{-3/2})$ for $0<u\le1$.

These facts imply local uniform convergence of the kernel of a bounded compactly supported piecewise continuous spectral multiplier $f(k)$ (taken zero below threshold) to
$$
 K_f(r)=\int f(k)g_k(r)d\mu(k).
$$
Here and in the approximation argument use finitely many pieces with one-sided limits. Indeed, first weight the local spectral measures by $e^{-\lambda}$ and map to $y=e^{-\lambda}\in[0,1]$. Heat convergence gives all polynomial tests. Total variations are uniformly bounded by diagonal Cauchy–Schwarz, so polynomial density gives continuous tests. For jumps, the variations in small intervals are bounded by the geometric mean of the diagonal masses there. Their limiting diagonal measures have no atoms, hence continuous majorants suffice. In particular the observer rank per volume tends to $D_I$. The matter covariance tends locally uniformly first to $K_{1_{J_m}}/\mu(J_m)$ and then to $g_m$, with uniformly bounded variances in these iterated limits.

### Products and cutoffs

For insertions at the vertices of a circle and spectral tests $f_i$ on its edges, first use finite linear combinations of positive-time heat kernels. In the volume-density limit each Wick pairing has value
$$
 \int_{x_1=o}\prod_i K_{f_i}(d(x_i,x_{i+1}))
                 \prod_{(i,j)\ {\rm paired}}g_{m_{ij}}(d(x_i,x_j))
                   \prod_{i>1}d\nu(x_i).                                      \tag{1}
$$
Here a heat test is defined on the entire $\lambda$ spectrum. To prove this, truncate all edge distances at $A$. The cycle lies in a fixed ball, which lifts isometrically for large $j$ (enlarge the radius before lifting). The error tends uniformly to zero as $A\to\infty$ by using the row-tail bound on one long edge, a supremum bound on a different edge and row bounds on the remaining tree. The covariance factors are bounded by the variances. This proves (1) for these tests and explains why a ball with an arbitrary boundary condition would be problematic.

For clarity the extension to sharp spectral tests is in trace moments. It does not require absolute convergence of unsmeared bubble diagrams. For $p\ge2$ and any spectral multiplier $F$ on a quotient,
$$
 \|X_m F\|_{p,\mathrm{vol}}^p
 =\frac{\mathbb E\,\operatorname{Tr}|X_m F|^p}{\nu(X_j)}
 \ \le\ \sup_x\mathbb E |X_m(x)|^p\,\frac{\operatorname{Tr}|F|^p}{\nu(X_j)}.       \tag{2}
$$
We use the standard Araki–Lieb–Thirring trace inequality
$\operatorname{Tr}(B^{1/2}AB^{1/2})^q\le\operatorname{Tr} B^{q/2}A^q B^{q/2}$ for $A,B\ge0,q\ge1$, applied with $A=|X_m|^2,B=|F|^2$ after removing the spectral phase. Finite-rank approximation or compression and passage to the limit gives the trace-class version (each sample field here is smooth and bounded). Alternatively for a projection use scalar Jensen in an eigenbasis of the compression. The supremum in (2) has limiting upper bound $\mathbb E|N(0,1)|^p$ for fixed $\delta$.

The scalar trace on the right converges to the corresponding Plancherel integral also for differences with heat polynomials, by the same weighted-measure argument and exponential decay. Heat polynomials with zero constant term approximate any such compact test in every fixed finite $L^p(d\mu)$. First smooth its jumps, approximate its ratio to $y$ continuously by polynomials, then multiply back by $y$. Approximation below threshold costs nothing in the limit. Trace Hölder with $p$ the even word length, (2) and telescoping give convergence of products. To isolate a pairing give each pair its own species. Thus (1) extends by this procedure, dividing by $D_I$ for normalized traces when all edges lie in $I$. This argument uses heat tests as auxiliaries on the full quotient observer space. A product tested on each leg in $I$ equals the trace of the corresponding compressed product by cyclicity. The same argument works for rapidly decreasing spectral functions by truncation, using the diagonal heat estimate to bound the number of modes below $\lambda$ per volume by $C(1+\lambda)^{3/2}$. For an empty loop just use the spectral law. Odd moments vanish.

### Exact Hilbert space at a fixed band

Take polynomial words in the fields and bounded piecewise continuous spectral multipliers with scalar product $\tau_I(A^*B)$ given by the limit. Quotient by null vectors, complete, act by left multiplication and take the unit vector given by the empty word. The limit is positive and tracial. Cauchy–Schwarz makes the null space a left ideal. The multipliers have at most their supremum norms. Real fields act symmetrically. By (2) for the band projection and trace Hölder, a product of $n$ fields and bounded multipliers has vector norm at most $(\sqrt{2n})^n$ times the multiplier bounds. Thus every word is entire analytic for each field, by the factorial denominator in the exponential series. Nelson's analytic vector theorem gives self-adjoint closures. The vector state is tracial also on the algebra generated by the bounded multipliers and the field exponentials. Their multiple series on words converge absolutely by the same estimate and the multinomial theorem. Successive expansion is justified by unitarity and absolute convergence. Cyclicity passes through the series and then through bounded strong closure. This specifies the system even for arbitrarily many labels via finite words.

## 4. Uncrossed amplitudes

The radial measure is $4\sinh^2 r\,dr/\pi$. The $g_k$ transform with this and $d\mu$ is the unitary sine transform after multiplication by the radial weights. Thus
$$
 g_k g_m=\int N(k,m,l)g_l\,d\mu(l),\qquad
 N(k,m,l)=\frac4{\pi kml}\int_0^\infty
               \frac{\sin kr\sin mr\sin lr}{\sinh r}\,dr .                       \tag{3}
$$
For $a=k/2,b=m/2,c=l/2$ this gives
$$
 N=\frac{\sinh\pi k\,\sinh\pi m\,\sinh\pi l}
 {2kml\prod_{\epsilon,\epsilon'=\pm1}\cosh(\pi(k+\epsilon m+\epsilon'l)/2)}
 =\frac{|C(a,b,c)|^2}{2\pi},
\quad
 C(a,b,c)=
 \frac{\prod_{\sigma\in\{+++,-++,+-+,++-\}}
 \Gamma(1/2+i(\sigma_1 a+\sigma_2 b+\sigma_3 c))}
 {\Gamma(1+2ia)\Gamma(1+2ib)\Gamma(1+2ic)} .                                    \tag{4}
$$
Indeed expand the three sines into four sines. Use $\int_0^\infty\sin(ur)/\sinh r\,dr=(\pi/2)\tanh(\pi u/2)$ by geometric expansion and logarithmic differentiation of the Euler product for $\cosh$. Combining the four tangents gives (4) by the addition formulas. The last equality uses Euler reflection. Zero limits are removable.

Define $T_m(k,dl)=N(k,m,l)d\mu(l)$. It is nonnegative, has unit mass by (3) at $r=0$ and is reversible in $\mu$. Inversion at zero is justified by the exponential tail in (4). Thus $T_m$ contracts all scalar $L^p(d\mu)$ by Jensen. For fixed $m>0$ its density at $l=k+d\ge0$ satisfies
$$
 t_m(k,d)\le C_m(1+|d|)e^{-\pi|d|},\qquad
 t_m(k,d)\longrightarrow h_m(d)=
 \frac{\tanh(\pi(d+m)/2)-\tanh(\pi(d-m)/2)}{4m}                                 \tag{5}
$$
as $k\to\infty$, taking zero for $l<0$. The two sum-argument coshes absorb $e^{\pi(k+l)}$, the difference pair supplies $e^{\pi|d|}$ up to fixed factors, and $\sinh(\pi k)e^{-\pi k}\le C\min(k,1)$. Taking the limit gives the difference. The Fourier transform of $h_m$ at $t$ is $g_m(t)$ because $h_m$ is the convolution of the uniform law on $[-m,m]$ with $(\pi/4)\operatorname{sech}^2(\pi d/2)$, whose transform is $t/\sinh t$ by the beta integral.

Remove an adjacent matched pair in (1). If the inner edge carries $f$, then $K_f g_m$ has multiplier $T_m f$ by (3). Convolving on the two sides with neighboring observer kernels multiplies their two tests at the **same** outside energy by $T_m f$ there. Indeed the spherical mean at radius $r$ about $x$ of a $g_l$ eigenfunction centered elsewhere is its value at $x$ times $g_l(r)$ by uniqueness of the regular radial ODE. Hence any integrable radial kernel acts on this eigenfunction by its transform. This applies at every removal starting with heat kernels, since integrability is preserved by convolution and multiplication by $g_m$. The last pair gives (3) integrated against the two remaining tests. The root is arbitrary by cyclicity.

Every planar pairing peels this way. Its dual regions form a tree. Integrate the root with $d\mu$, children with $T_m$ given the parent, multiplying every edge test at its region's energy. Each individual leg has marginal $\mu$, so scalar Hölder extends the result to the same tests as (2). Thus the nested word has precisely the product of $N$'s and repeated-region $\delta_\mu$'s of S (3.21). The argument includes disjoint and mixed nestings. Integrating internal energies gives the contact amplitudes by (3).

## 5. Crossed amplitude and normalization of the $6j$

Write $k_1,\ldots,k_4$ on $41,12,23,34$, respectively, and $m,m'$ on $13,24$. The spectral density relative to four copies of $d\mu$, before division by $D_I$, will be
$$
 A=\int_{x_1=o}\prod_{e=ij\in K_4}g_{k_e}(d(x_i,x_j))
                  d\nu(x_2)d\nu(x_3)d\nu(x_4).                                \tag{6}
$$
Here $k_{13}=m,k_{24}=m'$. We prove absolute convergence, identify the kernel including constants and justify this disintegration. The hyperbolic integral for a Lorentz Racah coefficient is classical, see [gr-qc/0412104](https://arxiv.org/abs/gr-qc/0412104). The point here is to obtain this integral and the bubble measures together from a positive matrix trace.

### Splitting, contact and change of gauge

In half-space coordinates $x=(y,u)\in\mathbb R_+\times\mathbb C$ put
$$
 P_a(x,z)=\left(\frac{y}{y^2+|u-z|^2}\right)^{1+2ia},\qquad
 g_{2a}(d(x,x'))=\int_{\mathbb C}P_a(x,z)P_{-a}(x',z)\,\frac{d^2z}{\pi}.          \tag{7}
$$
Indeed under a Möbius isometry $P_a$ gains the boundary scale to power $-(1+2ia)$ by substitution for translations, dilations and inversion. Hence (7) is invariant. Its value at coincidence at $(1,0)$ is one and it solves the radial eigenvalue equation, proving the formula. Give each edge opposite signed half-labels at its ends. At a vertex with signed labels $a,b,c$ and $\Delta_j=1+2ia_j$,
$$
 \int d\nu(x)\prod_{j=1}^3P_{a_j}(x,z_j)=\frac{C(a,b,c)}{2\pi}
 D_{abc}(z_1,z_2,z_3),\qquad
 D_{abc}=\prod_{i<j}|z_i-z_j|^{-\Delta_i-\Delta_j+\Delta_{\rm other}}.           \tag{8}
$$
To see this put the points at $0,1,\infty$ by covariance, with the last kernel $y^{\Delta_3}$ in the infinity chart. Use gamma parameters $t_1,t_2$ for the other denominators. Integration in $u$ gives $\pi e^{-t_1t_2/(t_1+t_2)}/(t_1+t_2)$ and in $y$ gives $\Gamma(b_0)/(2(t_1+t_2)^{b_0})$, $b_0=(\sum\Delta_i-2)/2$. The parameter sum then gives $\Gamma(b_{12})$ with $b_{ij}=(\Delta_i+\Delta_j-\Delta_{\rm other})/2$, and their fraction gives $\mathrm B(b_{13},b_{23})$. Including $\pi^{-2}$ gives (8). All these $b$'s have real part $1/2$.

Let $dV=d^2z_1d^2z_2d^2z_3/|z_{12}z_{23}z_{31}|^2$ on distinct ordered triples. It is Haar measure for $\mathrm{PSL}(2,\mathbb C)$, by simple transitivity and the scale law. Write $[\int]/V$ for fixing a triple and removing this measure. The ratio of this Haar measure to $d\nu(x)$ times probability rotations about $x$ is a constant $c_*$ by invariance. A root-fixed evaluation equals $c_*$ times the triple-fixed one. Indeed insert a nonnegative unit-integral function of $x_1$ in the full split integral. Change all variables by the group element taking a reference triple to the running one. Integration of the inserted function over this element gives $c_*$ for any transformed $x_1$, by unimodularity. This works for nonnegative integrands by Tonelli even before knowing finiteness. For the theta graph at zero labels (3) gives $|C(0,0,0)|^2/(2\pi)$ and (7),(8) give $c_*\pi^{-3}|C(0,0,0)/(2\pi)|^2$. Hence $c_*=2\pi^4$.

For the tetrahedron the absolute split integrand is the zero-label one. Fix the three edge points at vertex 1 at distinct finite positions. By (8) the remaining three variables on the boundary sphere have inverse first-power singularities on each pair among them, and each has such factors to two of the three fixed points. This is the octahedral graph on the six edges of $K_4$. Replace Euclidean distances by chordal distances and area by spherical area up to constants since each vertex has degree four. In a free collision of two or three variables there are respectively 1 or 3 powers in 2 or 4 relative dimensions. At one fixed point a cluster of $j=1,2,3$ variables has at most $\binom j2+\min(j,2)$ powers in $2j$ dimensions, strictly fewer in each case. These counts suffice by induction. Center at the fixed point or at a representative variable, and use polar coordinates in the relative variables. The radial integral converges by the strict count. On the unit sphere only proper subclusters can coincide, with independent relative coordinates locally (a nonzero separation supplies the radial coordinate). Apply the smaller-cluster estimates and compactness. Consequently the gauge-fixed absolute integral is finite. This also proves integrability of $\prod_e g_0$ in (6), and $|g_k|\le g_0=r/\sinh r$.

By Fubini, (1) has density (6) for heat tests. For compact tests approximate also in $L^1(d\mu)$ and use this uniform bound. The same reasoning applies to rapidly decreasing tests. Thus (6) is a continuous genuine density.

### Symbol

Set $U_{abc}=D_{abc}$ times the phase of the four numerator gamma factors of $C(a,b,c)$, using $\Gamma(z)/|\Gamma(z)|$ for each phase. This is S (2.16)–(2.18) with continuous square roots. Let
$$
 {\cal R}=\frac1V\int\prod_{e}d^2z_e\,\prod_{v} U_v .
$$
Choose successive triples of signed half-labels $(-a_1,-a_2,s),(a_2,a_3,-s'),(-a_3,-a_4,-s),(a_4,a_1,s')$ with $a_i=k_i/2$. This is literally S (4.10), or the overlap (4.9) by first integrating the two opposite matter legs. Denominator phases cancel edge by edge. Equations (7),(8) yield
$$
 \boxed{\displaystyle
 A=\frac{2\pi^4}{\pi^6(2\pi)^4}\,{\cal R}\prod_{v}|C_v|
   =\frac{{\cal R}}{2\pi^4}\prod_{v}\sqrt{N_v}.}                              \tag{9}
$$
Thus the stripped kernel is the $6j$ **with its integration measure**. The raw integral $\mathcal R$ acts with $d\mu/(2\pi^4)$ in the scalar part of S (C.2). With $d\mu$ use $\mathcal R/(2\pi^4)$. The full change includes spinning channels as in S (C.7)–(C.11), see also [arXiv:1711.07073](https://arxiv.org/abs/1711.07073). No scalar-only unitarity assumption enters (9). We use the defining overlap, so equivalence to particular Barnes formulas is unnecessary.

For a further check put $c=1/(2\pi^4)$. To use $d\mu'=c\,d\mu$, raw $|C|^2$ and raw $\mathcal R$, multiply the volume trace by $c$ and each field by $\sqrt{2\pi c}$. The two-leg density becomes $c(2\pi c)c^{-2}N=|C|^2$ and the four-leg one becomes $c(2\pi c)^2c^{-4}A=\mathcal R\prod |C_v|$. Each bubble transforms identically since $\delta_{\mu'}=\delta_\mu/c$. The empty-loop normalization changes accordingly. This accounts for both S footnote 11 and Appendix C. One cannot use the raw symbols of (3.6), (4.7) together with the radial measure of (3.11) without converting constants.

## 6. Screen limit and the real-time bound

Take $K=2M\to\infty$, $L_0=K^{1/2}$ and the band $I=[K-L_0/2,K+L_0/2]$ in $k$. Below write $b=L_0$ to avoid confusing width with the Laplacian. Its mass is $D_I=K^2 b/2+b^3/24$. For real times the TOC tree law tends to independent edge jumps (5). Indeed write the root as $K+bu$ with $u$ in the unit interval centered at zero. For each interior $u$ and fixed jumps the window indicators eventually all equal one. The bound in (5) gives domination on every finite tree. Energy phases pair with opposite jumps, so each contraction gives $g_m(t_i-t_j)$, also for the massive clock since $E'(k)\to1$. This proves the full screen TOC limit and its continuation for $|\operatorname{Im}(t_i-t_j)|<\pi$ on each pair. For a fixed mean constraint in the linear clock the same tree argument solves for the root with Jacobian one, introducing only a polynomial ratio $k_{\rm root}^2/K^2$ in the jumps. Inserting a Boltzmann test on one leg at fixed mean multiplies by its value there. For instance a two-leg root is $K-d/2$ and for two disjoint pairs it is $K-(d_1+d_2)/4$, giving the magnitudes of the shifts in S (4.18),(4.25), with sign set by the chosen time differences. The pole of $g_m$ at $i\pi$ is read as the specified boundary value and is singular at coincidence.

For independent species set $F_K(t)=\tau_I(W(t)VW(t)V)$. Cauchy–Schwarz between $W(t)V$ and $VW(t)$ gives $|F_K(t)|\le1$ on the real axis since each squared norm is a two-step tree probability of remaining in the band. Both norms tend to one. At every fixed finite band after the continuum limit, (6) is a bounded density on a compact set. Its pushforward under the nonconstant alternating energy sum is absolutely continuous by monotone substitution in one variable away from zero. Hence the OTOC tends to zero as $|t|\to\infty$ by the Riemann–Lebesgue lemma. This also holds for the sharp linear mean of Section 8 by the same argument on the slice. The order of limits matters for finite matrices with recurrences. For complex time use stationarity to put the insertions at $t/2,-t/2,t/2,-t/2$. Apply the trace Schwarz inequality to the square of the two-field word. Its norm squared is bounded by the same path integral with additional weight at most $e^{|\operatorname{Im}t|(|d_1|+|d_2|)}$, since $E$ is 1-Lipschitz. Equation (5) gives local uniform boundedness in $|\operatorname{Im}t|<\pi$, independent of the real time. Finite band moments are entire by the bounded spectral evolution. The Vitali convergence theorem therefore extends real-axis convergence (also for real translates) to locally uniform convergence on this strip. In the limit the bound can be taken to be $g_m(i\eta)g_{m'}(i\eta)$ for $\eta=\operatorname{Im}t$, using the signed jump weights before taking absolute values of the jumps.

### Fixed time

We give details because unit norm of two paths alone need not imply unit overlap. Use the volume-trace Hilbert norm for paths ending on the right in $P=P_I$, divided by $\sqrt{D_I}$. This norm and inner products are defined first with all intermediate and left energies cut off, then by completion. For a path $W V P$ weighted by any separated spectral tests, its squared norm is the integral of the squared modulus of the weight in the two-step law starting in $I$. This follows by the uncrossed rule and polarization, including sums of separated tests. In particular projections may be removed in this norm when the resulting weight is square integrable.

Approximate the phase on $W$ by a fixed polynomial $p$ in the jump of $(L-1)/(2K)$, i.e. use $W_p=p(\operatorname{ad}_{L}/(2K))W$ with $\operatorname{ad}_L W=[L,W]$. For a step from $k$ to $k+d$, the argument is $d(2k+d)/(2K)$. Its limit is $d$, and on two-step paths it is bounded by a polynomial in the absolute jumps, uniformly at large $K$. By (5) the limiting squared approximation error on either ordering is bounded by $\int |e^{itd}-p(d)|^2 h_m(d)\,dd$. This can be arbitrarily small. Indeed an $L^2(h_m)$ function orthogonal to polynomials gives, on multiplication by $h_m$, a Fourier transform analytic near the real axis with all derivatives zero at zero, hence vanishes by Fourier uniqueness. For each fixed polynomial removing the left and middle $P$'s from the polynomial paths costs $o(1)$ by the same interior-window argument as for TOCs.

We claim
$$
                   \|[W_p,V]P\|_{\rm path}=O_p(K^{-1}).                         \tag{10}
$$
Here is a justification of the local differential calculation in this norm. Regard $W,V$ on the cover as multiplication by independent centered Gaussian fields of covariances $g_m,g_{m'}$. Such fields exist by (7) (or by the spectral-window limit), and all derivatives exist in mean square by the smooth covariance. Their jets of fixed orders have bounded moments uniformly in orthonormal frames by homogeneity and Wick's formula. For the term of degree $n\ge1$,
$[\operatorname{ad}_L^n W,V]$ has order at most $n-1$ since each commutator with the scalar Laplacian raises order by at most one and the last multiplication commutator lowers it by one. Its local coefficients are sums of products of jets with bounded geometric coefficients in normal coordinates at the evaluation point. The constant term commutes. For any such differential expression $D$ the path norm squared of $DP$ is
$$
 \frac1{D_I}\mathbb E
 \left[D_x\overline{D_y} K_{1_I}(d(x,y))\right]_{x=y=o}.                         \tag{11}
$$
In this formula the differential operators act on the two kernel arguments with the **same** field sample. To verify it, first regularize the left and intermediate identities by $e^{-\epsilon L}$, expanding the commutators into left and right powers of $L$. The squared norm is then the spatial Wick integral (1) with heat derivatives on those edges and the band kernel on the root edge, cyclically combining the two right projections. Keep the two outer heat factors separate with an extra root between them, so the diagonal being computed is that of the regularized path times its adjoint. Formula (1) with that extra identity vertex follows by the identical heat-kernel argument. This use of (1) follows by differentiating the heat tests at positive times (Gaussian spatial bounds and exponential spectral bounds), and approximating the remaining band kernel in $L^1(d\mu)$ and the trace norms. All other edges form a chain of integrable heat derivatives. In this argument the root leg can also carry powers of $L$ multiplying its band indicator. As $\epsilon\downarrow0$ the spectral paths converge in norm by (5). In space transfer the powers of $L$ from each heat kernel by integration by parts onto the smooth factors, or equivalently take the distributional limit of the chain. More explicitly use variables for successive displacements along the chain, starting at $o$, at each step send $o$ to the current point by the rotation-free hyperbolic boost and integrate the next displacement against its radial heat kernel. The volume Jacobian in each step is one. Each heat derivative then acts in its own displacement variable, and integration by parts followed by the heat approximate identity evaluates the resulting smooth function at zero displacements. The differentiated factors grow at most exponentially in the sum of displacement lengths. Boost entries are polynomials in spatial coordinates and the time coordinate divided by powers of one plus the time coordinate. Also $g_k(\operatorname{arcosh} u)$ has bounded derivatives for $u\ge1$ at fixed bounded $k$ by its expansion at 1 and explicit formula at infinity. Gaussian tails therefore justify the limit. This is precisely composition with the differential kernels $L^j\delta$, yielding (11) by the adjoint rule.

At the diagonal derivatives of total order $q$ of $K_{1_I}$ are $O_q(D_I(1+K)^q)$ by the Taylor series of $g_k(r)$ in $r^2$. Thus each degree-$n$ commutator after division by $(2K)^n$ has norm $O(K^{-1})$, proving (10). Returning to the two projected paths and then taking the polynomial error to zero shows their difference tends to zero. Since their norms tend to one this proves $F_K(t)\to1$ at fixed real $t$.

## 7. Direct calculation at scrambling time

We now prove the nontrivial limit from (6). This avoids assuming uniformity of a large-mass expansion under a three-frequency Fourier integral. Write $t=\log(2K)+T$ for real fixed $T$, and $\lambda=2Ke^{-t}=e^{-T}$. The massive clock can be replaced by $k$ on $I$ at cost $O(t/K)$ by uniform phase error and Hölder. Also $F_K(-t)=F_K(t)$ by the real matrix construction, complex conjugation and cyclicity for real $t$.

### Localizing four distances

Use the volume trace divided by $D_0=K^2 b/2$ and replace each hard band by $f((k-K)/b)$ with real even Schwartz $f$ and smooth compactly supported Fourier transform
$\widehat f(v)=\int f(u)e^{iuv}du$. The replacement can be made arbitrarily accurate uniformly in limiting real-time moments. By (2), telescoping and Hölder the four-linear form divided by $D_0$ is bounded by $3\prod_i\|f_i\|_{L^4(d\mu/D_0)}$ for the actual leg functions. In scaled coordinates these norms converge to the ordinary $L^4(du)$ norms. Approximate the unit-interval indicator by the indicated functions, for instance by convolution with a Schwartz approximate identity of compact Fourier support. Also $D_I/D_0\to1$.

On alternating edges take phases $e^{-ikt}, e^{ikt}$ and denote their lengths in order around the cycle by $R,A,D,B$ on $12,23,34,41$. The negative-phase kernel can be replaced by
$$
 \frac{Kb}{4i\sinh r}\,e^{iK(r-t)} F_b(b(r-t)),\qquad
 F_b(v)=\int (1+bu/K)f(u)e^{iuv}du .                                            \tag{12}
$$
Use the conjugate on positive-phase edges. Indeed extend the signed $k$ integral in $\int_0^\infty k f((k-K)/b)e^{-ikt}\sin(kr)\,dk/(2\sinh r)$ to the whole line. The added part is a reflected multiplier negligible in scaled $L^4$ by rapid decrease. The term at $-b(r+t)$ vanishes by compact Fourier support. The $F_b$ are uniformly smooth, have fixed compact support and converge to $\widehat f$.

Fix $x_1$ and take $x_2$ at distance $R$. Describe $x_3$ at distance $A$ from $x_2$ about the direction towards $x_1$, and $x_4$ at distance $B$ from $x_1$ about the direction towards $x_2$. In parallel transverse frames let $z,w\in\mathbb R^2$ have these azimuths and radii $r=2\sinh A\sin(\theta/2),\ u=2\sinh B\sin(\phi/2)$, where $\theta,\phi$ are the polar angles. Set $S_a=\sinh a,C_a=\cosh a$ and $l_A=(1-r^2/(4S_A^2))^{1/2},l_B=(1-u^2/(4S_B^2))^{1/2}$. The rooted measure is
$$
 \frac4{\pi^5} S_R^2\, dR\,dA\,dB\,d^2z\,d^2w
$$
on the corresponding disks, by the sphere area elements. Hyperboloid inner products give
$$
 \begin{split}
 \cosh d_{13}&=C_{R-A}+S_R r^2/(2S_A),\quad
 \cosh d_{24}=C_{R-B}+S_R u^2/(2S_B),\\
 C_D&=C_{A+B-R}+S_{R-B}r^2/(2S_A)+S_{R-A}u^2/(2S_B)\\
    &\hspace{18mm}+C_R r^2u^2/(4S_A S_B)-l_A l_B\,z\cdot w .                     \tag{13}
 \end{split}
$$
For example $x_3=(C_R C_A-S_R S_A\cos\theta,S_R C_A-C_R S_A\cos\theta,l_A z)$ and $x_4=(C_B,S_B\cos\phi,l_B w)$.

Write $x=b(R-t),y=b(A-t),v=b(B-t)$. These variables range over a fixed compact set. For fixed transverse vectors, (13) gives
$$
 K(R+D-A-B)\to-\lambda z\cdot w,\quad b(D-t)\to y+v-x,\quad
 e^{2t}\frac{S_R}{S_A S_B S_D}\to4.
$$
Indeed the difference of the coshes of $D$ and $A+B-R$ tends to $-z\cdot w$, and $b/K\to0$. Matter factors converge to $H_m(z)H_{m'}(w)$ where $H_m(z)=g_m(\operatorname{arcosh}(1+|z|^2/2))$.

### Tail estimate

Pointwise convergence alone is insufficient since the transverse factors need not be integrable separately. Uniformly they are bounded by $C/(1+r^2)$ and $C/(1+u^2)$ by (13) and $m,m'>0$. Integrate first in the relative azimuth $\alpha$. On $|D-t|\le C/b$, all scaled amplitude factors involving $D$ have bounded supremum and bounded total variation as functions of $\alpha$ on each half circle because $D$ is monotone there and the rescaled envelope has fixed variation. The phase derivative in absolute value is
$$
                 K l_A l_B ru\,|\sin\alpha|/S_D .
$$
Writing $h=l_A l_B ru$, the angular integral after removing the matter factors is $O_T(\min(1,h^{-1/2}))$. For $h>1$ discard $|\sin\alpha|<h^{-1/2}$ at that cost and integrate once by parts on the remaining intervals. The reciprocal derivative has supremum and variation $O_T(h^{-1/2})$ there by monotonicity of $S_D$ and piecewise monotonicity of $1/\sin\alpha$. This proves the bound even at a support cutoff.

Using $h^{-1/2}$ gives a product of radial majorants
$$
 \frac{r^{1/2}\,dr}{1+r^2}\left(1-\frac{r^2}{4S_A^2}\right)^{-1/4}
$$
and the corresponding $u$ factor. Above any $N\ge1$ their separate tails are $O(N^{-1/2})$ uniformly for large $K$. To see this, split at half the disk radius and rescale the outer half to the unit interval. Hence one can pass to the limit on bounded disks and then remove the cutoffs in angular-first order.

### Transverse Fourier transform

Multiplying the four prefactors (12) by the measure, the factor $b^{-3}$ from the three lengths, and $D_0^{-1}$ gives in the limit $\lambda^2/(32\pi^5)$. Integrating the four envelopes gives
$$
 \int\widehat f(x)\overline{\widehat f(y)}\widehat f(y+v-x)
             \overline{\widehat f(v)}\,dx\,dy\,dv
 =(2\pi)^3\int f^4 .
$$
Pass to the hard band by the trace estimate, so $\int f^4\to1$. The result is
$$
 \frac{\lambda^2}{(2\pi)^2}
       \int H_m(z)H_{m'}(w)e^{-i\lambda z\cdot w}d^2z\,d^2w .                    \tag{14}
$$
The cutoff limit agrees with the $L^2$ Fourier pairing, by $H_m,H_{m'}\in L^2$ and Plancherel.

From (7) at height one, $H_m$ is the autocorrelation of $(1+|z|^2)^{-1-im}$ divided by $\pi$. Thus
$$
 H_m(z)=\int e^{ip\cdot z}P_m(p)\,d^2p,\qquad
 P_m(p)=\frac{K_{im}(|p|)^2}{\pi|\Gamma(1+im)|^2}.
$$
Here $K_{im}$ is the modified Bessel function. With the unnormalized Fourier transform the transformed wave is $2\pi (|p|/2)^{im}K_{im}(|p|)/\Gamma(1+im)$, by a gamma parameter and the Gaussian transform. One may first increase the real exponent by $\epsilon>0$ and pass in $L^2$. The density is a probability by (7) at coincidence. Transforming one factor in (14), changing variables and using the other probability representation gives the expectation of $e^{ip\cdot q/\lambda}$ for two independent such vectors. Average over angles to obtain
$$
 \boxed{\displaystyle
 B(e^T)=4\rho(s)\rho(s')\int_0^\infty\!\!\int_0^\infty
  p q K_{2is}(p)^2 K_{2is'}(q)^2 J_0(e^T p q)\,dp\,dq,\quad
  \rho(s)=|\Gamma(1+2is)|^{-2}.}                                                \tag{15}
$$
In particular the argument is $e^t/(4M)$, including its numerical scale. The opposite time direction gives the other branch by evenness. S (4.40), $B(e^t/(4M))+B(e^{-t}/(4M))-1$, has exactly the limits proved here at fixed and scrambling times. The exact finite-energy result remains (9).

The real limit is bounded by one and tends to zero as $T\to+\infty$ by Fourier decay for the probability densities, or by bounded convergence using the angular average. For $\eta$ real, $|\eta|<\pi$, the analytic value at $T+i\eta$ is obtained in (15) by taking $p,q$ on rays of argument $-\eta/2$ and argument $e^{T+i\eta}pq$ in $J_0$. To verify this, rescale both variables by $e^{-(T+i\eta)/2}$ from positive real variables so the $J_0$ argument is their real product. The resulting integral is analytic by $|K_{im}(z)|\le K_0(\operatorname{Re} z)$ for positive real part, from the cosh integral for $K$, and agrees on the real line. It therefore equals the Vitali continuation. In particular inserting imaginary time directly in a growing Bessel integrand on real rays is unnecessary.

For fixed $\eta$ the expansion at early scaled time is
$$
 B(e^{T+i\eta})=1-\frac{(1+m^2)(1+m'^2)}9\,e^{2T+2i\eta}+O_\eta(e^{4T}).
$$
Indeed the angular average has error at most $x^4/64$ after $1-x^2/4$ for real $x$, by the cosine remainder. The radial second moment is $2(1+m^2)/3$ by differentiating $H_m$ at zero. Moments on the rotated rays agree by contour rotation using the same modified Bessel bound and the logarithmic bound near zero. This proves the sign reversal at $\eta=\pm\pi/2$. It describes the onset in the limiting scrambling profile, without assuming a relative error estimate at fixed $t$.

## 8. Removing the band average at fixed mean

Here we prove that the time limits for the alternating contraction also hold with the sharp mean prescription of S (4.28),(4.33) in its linear clock. This step matters because, at finite $K$, restricting the mean of four labels is different from compressing each individual operator. Define
$$
 Q=k_1-k_2+k_3-k_4,\quad \bar k=\tfrac14\sum k_i,\quad
 D(k)=A(k)\prod_i(k_i^2/2),\quad
 F^\circ_K(t)=\frac{2}{K^2}\int_{k_i>0}\delta(\bar k-K)e^{itQ}D(k)\,d^4k .          \tag{16}
$$
The factor is the reciprocal empty-loop density. Changing all $k_i$ to $2a_i$ gives the same ratio per unit mean $a$. We use two bounds to convert a centered average into this density.

### Exponential decay in the jumps

First, (6) stays absolutely integrable with the zero-label majorant times any polynomial in the six distances. Indeed, replace $g_0$ on every edge by $g_{i\epsilon}$ for small positive $\epsilon$, which absorbs any such polynomial up to a constant. The positive split integrals now have dimensions $1\pm\epsilon$. Formula (8) still holds since the beta integrals converge. The collision counts have strict margins and the paired dimensions still sum to two, so the boundary integral is still finite. This proves the assertion. Since $g_k(r)=g_0(r)\int_{-1}^1 e^{ikru}du/2$, all label derivatives of $A$ are bounded. All derivatives of $D$ are $O_n((1+\max k_i)^8)$.

Write $J=\sum |k_i-k_{i+1}|$ cyclically. On a product of four intervals of length $h\le1$ starting at the $k_i$, the integral of $D$ against any product of four tests of modulus at most one is bounded by
$$
 C(1+\max k_i)^2(1+J)^2 h^3 e^{-\pi J/2}.
$$
Indeed cut at labels 1 and 3 and use trace Schwarz. Each squared norm is bounded by an integral of $d\mu$ on the first interval and two successive transition probabilities along its path, through 2 or 4 to 3. The sharper factor for each jump from (5) is $(1+|d|)e^{-\pi|d|}$. This estimate applies to arbitrary such separated weights by putting the endpoint restrictions on both paths and other factors on the appropriate side.

For any $a<\pi/2$, $a>0$, it follows that
$$
                    |D(k)|\le C_a(1+\max k_i)^8 e^{-aJ}.                        \tag{17}
$$
To see it approximate the point by the product of order-$n$ one-sided averaging kernels of width $h$ on these intervals. Use on $[0,1]$ a polynomial of integral one with moments 1 through $n-1$ zero (invert the positive definite monomial Gram matrix). The error is $O_n(h^n(1+\max k_i)^8)$ by Taylor expansion, the average is bounded as above times $C_n h^{-4}$. Set $h=e^{-\pi J/(2(n+1))}$ and take $n$ large. Since $2|Q|\le J$, this controls tails even for $|\operatorname{Im}t|\le\eta_0<\pi$ by choosing $a>\eta_0/2$.

### Smoothness under common scaling

For $k_i=H+d_i$ with $\sum d_i=0$ and $|d_i|\le H/2$ we will use
$$
 |\partial_H^n D(H+d_1,\ldots,H+d_4)|
      \le C_n H^{4-n}(1+\max|d_i|)^n,\qquad H\ge1.                              \tag{18}
$$
Here all $d_i$ remain fixed on differentiation. To prove it use the diagonal $U=d_{13}$ and two triangles with sides $(R,A,U),(B,D',U)$, where $R,A,D',B$ are the observer lengths as in (13). Let $\phi$ be their relative azimuth about the diagonal, and $Y=d_{24}$. Rooting at 1, the $x_3$ measure contributes $4S_U^2/\pi$. Each of the two remaining points with distances $P,Q'$ to 1 and 3 contributes
$S_P S_{Q'}\,dP\,dQ'\,d\theta/(\pi^2 S_U)$ by the hyperbolic cosine law. Thus (6) is a constant times
$$
 \frac{1}{\prod k_i}\int
       \Big(\prod_i\sin(k_i r_i)\Big)g_m(U)g_{m'}(Y)
       \,dU\,dR\,dA\,dB\,dD'\,d\phi,                                           \tag{19}
$$
where $r_i$ is the length on leg $i$. The domain of lengths is a cone by the triangle inequalities.

We detail the bound on geometry needed to differentiate this integral. Scale all five lengths by $s_0\in[1/2,2]$ leaving $\phi$ fixed. The following derivative estimates hold at $s_0=1$, with polynomial bounds in $N=1+U+R+A+B+D'$ whose degree may depend on the derivative order. They hold at other $s_0$ by re-centering. Use Fermi coordinates $(r,h)$ about the axis $13$ for either off-axis point, with distance $r$ from the axis and axial coordinate $h$ measured from 1. In this paragraph $P,Q',U$ are its triangle lengths, including the scale. Then
$$
 \begin{split}
 \cosh P &=\cosh r\cosh h,\qquad \cosh Q'=\cosh r\cosh(U-h),\\
 \sinh^2 r &=
 \frac{(\cosh(P+Q')-\cosh U)(\cosh U-\cosh(P-Q'))}{\sinh^2 U},\\
 e^U\cosh P-\cosh Q'&=\sinh U\cosh r\, e^h,\qquad
 e^U\cosh Q'-\cosh P=\sinh U\cosh r\, e^{U-h}.
 \end{split}                                                                   \tag{20}
$$
Work inside the cone, ignoring null boundaries. Derivatives of positive order of $\log\sinh r$ are polynomially bounded by factoring the cosh differences into products of hyperbolic sines of positive half-sums and half-differences. For $x>0$ the derivatives of $\log\sinh(s_0x)$ have this bound uniformly down to zero by subtraction of $\log(s_0 x)$. Thus all positive derivatives of $r$ are polynomially bounded as well, since $\operatorname{arsinh}(e^u)$ has bounded positive-order derivatives.

The same bounds hold for $h$, and we need a difference estimate. Put $\delta=P-Q'$ and $f(x)=1-e^{-x}$. In the first exponential identity of (20) write the left side as
$$
 \tfrac12 e^{U+P} f(U+\delta)+\tfrac12 e^{U-P} f(U-\delta).
$$
Both positive terms have polynomially bounded logarithmic derivatives, as does their sum. The second term divided by the sum is $O(1/\cosh^2 r)$ since $f(U-\delta)\le\min(2U,1)$ and $e^{-P-h}\le 2/\cosh r$. Its derivatives satisfy the same bound times polynomials. Interchange $P,Q'$ for the other identity. Consequently for $r$ above a fixed sufficiently large constant, $h$ differs, including all scale derivatives, from
$$
 h_0=\tfrac12\big(U+\delta+\log f(U+\delta)-\log f(U-\delta)\big)
$$
by at most a polynomial times $\cosh^{-2} r$. Each scale derivative of $h_0$ is Lipschitz as a function of $h_0$ at the reference scale for fixed $U$, with polynomial bound. Indeed $\partial_\delta h_0\ge1/2$, and $\partial_\delta\partial_{s_0}^n h_0$ for $n\ge1$ is bounded at $s_0=1$ since the positive scale derivatives of $\log f(s_0 x)$ have bounded first $x$ derivatives at zero and infinity. These claims follow by expanding $f(x)/x$ near zero and using exponential decay at infinity. It follows for the two points, indicated by subscripts 2 and 4, that every positive scale derivative of $h_2-h_4$ is bounded by a polynomial times
$$
                 |h_2-h_4|+\cosh^{-2} r_2+\cosh^{-2} r_4 .
$$
If either radius is small this follows from the crude polynomial bounds.

Finally
$$
 \cosh Y=\cosh(r_2-r_4)+\cosh r_2\cosh r_4(\cosh(h_2-h_4)-1)
             +\sinh r_2\sinh r_4(1-\cos\phi).
$$
Every scale derivative is bounded by a polynomial times $\cosh Y$. For the middle term this follows immediately when $|h_2-h_4|\ge1$. Near zero, the preceding difference estimate and the double zero of $\cosh u-1$ bound the differentiated parenthesis by a polynomial times $(h_2-h_4)^2+\cosh^{-4}r_2+\cosh^{-4}r_4$. The extra terms after multiplication are absorbed by $\cosh(r_2-r_4)$. Since $(d/dx)^j g_{m'}(\operatorname{arcosh}x)=O_j(x^{-1-j})$ for $x\ge1$ by smoothness at 1 and the explicit sine formula at infinity, the scale derivatives of $g_{m'}(Y)$ are bounded by polynomials times $g_0(Y)$, and likewise for $g_m(U)$.

For the value at $H'$ near $H$ change variables in (19) by scaling the lengths by $s_0=H/H'$. The sine arguments become $(H+s_0 d_i)r_i$. Scale derivatives of each sine of order $j\ge1$ cost at most $(1+\max|d_i|)^j$ times a polynomial in the lengths. The integral of any polynomial times $g_0(U)g_0(Y)$ in (19) is finite. The perturbed split bound immediately gives this with an extra factor $\prod r_i$. To handle short edges without that factor, use the following estimate.

Let $N_1=\max(R,A,B,D')$. For $U\ge N_1/4$, $g_0(U)$ gives exponential decay in $N_1$ and $U\le2N_1$. Otherwise use the triangle containing $N_1$, say $(P,Q',U)$. Formula (20) gives for $N_1\ge 4$
$$
 \sinh^2 r\ \ge c \exp(2N_1-3U)\big(1-(\delta/U)^2\big)
$$
by $\cosh U-\cosh\delta\ge (U^2-\delta^2)/2$ and $\sinh U\le U e^U$. The angular integral of $g_0(Y)$ is bounded by $C(\cosh r)^{-1/4}$ uniformly in the other radius $r'$. For $r'\le r/2$ use $Y\ge r/2$, otherwise for $r\ge2$ use $\cosh Y\ge \sinh r\sinh r'(1-\cos\phi)$ and $g_0(Y)\le C(\cosh Y)^{-1/4}$. The angular singularity is integrable, and bounded radii cause no problem. Integrating $\delta$ in $[-U,U]$ gives only a factor $O(U)$ in addition to exponential decay in $N_1$. The other lengths have polynomial volume. This proves the needed integrability. For a differentiation argument one can apply the fundamental theorem of calculus successively in the scale variable. The estimated derivatives have uniformly bounded absolute integrals on compact scale intervals by rescaling back, and one extra derivative gives continuity in integral norm. The prefactor in $D$ is proportional to $\prod k_i$, and converting scale to $H'$ derivatives now proves (18).

### Smoothing and comparison

Fix a closed substrip $|\operatorname{Im}t|\le\eta_0<\pi$. Write $k_i=H+d_i$ with $\sum d_i=0$, so the Jacobian in $H,d_1,d_2,d_3$ is 4 and $Q$ does not depend on $H$. For $H=K+O(b)$ we may discard $J>C\log K$ with error $o(1)$ in (16), uniformly on the substrip, by (17) with sufficiently large fixed $C$. Indeed $J$ controls $\max|d_i|$ and the remaining powers are polynomial. In this region of retained jumps, $\max |d_i|\le C\log K$ and $|e^{itQ}|\le K^{\eta_0 C/2}$. Choose a smooth compactly supported signed weight $w$ on $[-1,1]$ of unit integral and vanishing moments of orders 1 through $n-1$, by the same Gram construction with a positive interior bump. By Taylor expansion in $H$ and (18),
$$
 F^\circ_K(t)
 =D_0^{-1}\int w((\bar k-K)/b)\, e^{itQ} D(k)\,d^4k+o(1).                         \tag{21}
$$
Indeed the normalized remainder is at most a constant times
$K^{2-n/2+\eta_0 C/2}(1+\log K)^{n+3}$, which vanishes for fixed sufficiently large $n$. Only $D$ is Taylor expanded, using $2/K^2$ as denominator throughout. The tails of the weighted expression obey the same bound as before. No positivity of a mean-conditioned four-leg distribution is presumed.

By (17) insert on every leg the interval $|k_i-K|\le 2b$ at negligible cost. Fourier inversion of $w$ gives an absolutely integrable superposition of products of these four indicators times single-leg phases $e^{iu(k_i-K)/(4b)}$. The band Schwarz bound of Section 6 applies to each such product up to the ratio of band masses, uniformly in real $u$ and in the substrip. Thus the sharp mean family is locally bounded there as $K\to\infty$.

For real $t$, any four piecewise smooth compactly supported tests $f_i((k_i-K)/b)$ in place of the four band tests have limiting moment, divided by $D_0$, equal to the unit-band limit times $\int\prod_i f_i(v)\,dv$. Here is a direct argument. Approximate the four tests in $L^4$ by step functions on a common partition, using (2). For a product of interval indicators, a configuration involving different intervals has some adjacent pair of distinct intervals. Cut so that the associated step lies on one path. Its probability, with the starting measure divided by $D_0$, tends to zero by (5) and the interior-window argument, hence the crossed term vanishes by Schwarz. For four identical intervals, center at $K+O(b)$ and use their width, a fixed positive multiple of $b$. Sections 6–7 apply unchanged since the width tends to infinity, its ratio to the center tends to zero and the change in $\log(2K)$ is $o(1)$ (local uniform convergence). The interval mass divided by $D_0$ tends to its scaled length. This proves the assertion for fixed and scrambling times.

Consequently in (21) Fourier inversion and dominated convergence give the same band limit multiplied by $\int_{-2}^2 w(v)\,dv=1$. Vitali extends the convergence to the stated complex strips, since the sharp mean integrals are entire for fixed $K$. This proves both limits also for the precise mean slice, including the two relative-time shifts.

## 9. Dictionary and dependencies

* All finite-energy time phases follow by functional calculus. In particular a shift $t_j\mapsto t_j+i\alpha_j$ multiplies by $e^{-\alpha_j(E_{\rm left}-E_{\rm right})}$. These are S (6.1)–(6.3) in the respective time variables. Opposite single-insertion shifts give the two-point continuation through $\pm i\pi$, with the prescription from inside the strip. The crossed shifts of the **relative time** are $\pm i\pi/2$. Hermiticity is claimed for the screen fields at real times. Shifted fields are paired by adjunction.
* The exact matching is to the scalar free-particle diagrams of the specified probe limit. The normalized high-energy band is one concrete screen preparation. Fixed mean spectral tests, including those in S (4.33), are available by the exact density result of Sections 4–5. Sections 6–7 treat an ordinary band trace. Section 8 establishes the same leading OTOC limits for the sharp mean of S. No equivalence to doubled SYK, finite-$G_N$ deformation or finite-dimensional exact continuum spectrum is claimed.
* The physical inputs are the choice of amplitudes and analytic continuation from S. The overlap definition of the $6j$ suffices. The proof uses the named existence, residual finiteness, trace inequality, analytic vector and convergence theorems above and standard spectral theory on closed manifolds, heat uniqueness, Haar integration, Gaussian Wick moments, Fourier inversion/Plancherel, Hölder, dominated convergence, polynomial approximation, Euler gamma and beta formulas and the classical integral representations of the Bessel functions. No conjecture on chaotic eigenfunctions, concentration of random couplings, or asymptotic formula for the $6j$ is assumed.
* The accompanying exact verifier checks finite identities used in the construction. Convergence, analytic continuation and the continuum identification are mathematical arguments above, not inferences from finite tests.
