# The weak-coupling mass of the full-plane sinh–Gordon measure

**PC-12655 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Write $u=b^2$, $s=1/(2+2u)$ and let $\gamma_E$ denote Euler's constant. For the [measure of PC-12655](https://openrsi.foundation/openrsi-physics/commons/p/PC-012655/) define the reference mass

$$
 m_*=\big[2\pi\mu(2e^{-\gamma_E}C_{\rm reg})^{2u}\big]^s.
$$

**Theorem.** In the zero-Dirichlet infinite-volume construction, as $u\downarrow0$,

$$
 \boxed{\displaystyle
 \frac{m_{\rm phys}}{m_*}=1-\frac{\pi^2}{12}u^2+o(u^2).}                 \tag{1}
$$

The ratio is independent of $\mu>0$ and of the choice among the usual equivalent GMC regularizations with the indicated variance convention. There is also a result on the inverse covariance. Use units $m_*=1$, field $X=\phi/\sqrt{2\pi}$, parameter $t=\sqrt{8\pi u}$, and Fourier transform $\widehat f(p)=\int e^{-ip\cdot x}f(x)\,dx$. Put $C(x)=K_0(|x|)/(2\pi)$ on the plane, so $\widehat C(p)=(1+p^2)^{-1}$. For all sufficiently small positive $t$ the reciprocal Fourier covariance $D_t$ of $X$ extends holomorphically to $|\operatorname{Im}p|<6/5$ and

$$
 D_t(p)=1+p^2-\frac{t^4}{6}\widehat{C^3}(p)+o(t^4)                  \tag{2}
$$

locally uniformly there. Here $p^2=p_1^2+p_2^2$ and the cube is in position space. On $p=(i\kappa,0)$ the first positive zero is simple and equals the full Osterwalder–Schrader (OS) gap in these units.

The coefficient in (1) is familiar from the formal calculation in [*Approaching the Self-Dual Point*, Eqs. (2.8), (2.19), (2.28)](https://arxiv.org/pdf/2007.00154). The assertion proved here is an asymptotic with a vanishing relative error on the correction **after both limits**, including the identification of the spectral edge. The proof never assumes integrability or a pole ansatz. It leaves the exact coefficient at fixed positive $u$ open.

### Normalization and inputs

A unit-mass Wick exponential of $X$ uses the covariance $C$. The regular part of $2\pi C$ at zero is $\log 2-\gamma_E$. Consequently, in the original coordinates Wick ordering at mass $m$ replaces the raw $\varepsilon^{2u}\cosh(2b\phi_\varepsilon)$ by the Wick cosh times $(2e^{-\gamma_E}C_{\rm reg}/m)^{2u}$ in the limit. Indeed, the subtraction for the Wick exponential is half the squared charge times the reference variance. After the change of coordinates $y=mx$, the coefficient of the Wick cosh is

$$
 \frac{\mu}{4u m^2}\left(\frac{2e^{-\gamma_E} C_{\rm reg}}{m}\right)^{2u}
 =\frac1{t^2}\left(\frac{m_*}{m}\right)^{2+2u}.
$$

Thus choosing $m=m_*$ gives the unit reference law, and its OS time variable is the original time multiplied by $m_*$. The same calculation in bounded domains uses the diagonal difference of the Dirichlet and reference Green functions. Section 7 verifies that difference for the lattice used below. The regulator assertion uses convergence to the same variance-normalized GMC, as holds for the usual lattice and averaging schemes. A diagonal variance hypothesis alone would not specify arbitrary approximations.

We use the existence, Euclidean invariance and OS construction in [arXiv:2609.28091v2, Corollary 2.3 and Appendix C](https://arxiv.org/pdf/2609.28091), also stipulated in the question. For finite spin systems we use the covariance comparison in [arXiv:2609.08980, Theorem 1.1 and (1.6)](https://arxiv.org/pdf/2609.08980). We supply a uniform small-$t$ log-Sobolev bound since constants depending arbitrarily on $b$ would not suffice.

Here is the strategy. Project the one-form covariance formula onto deterministic vectors. The resulting correction to the inverse propagator is quadratic in a centered Wick cosh. We first estimate it on the real axis. A spatial averaging argument with entropy then keeps the complementary inverse bounded even at complex momenta beyond the free mass. Two integrations by parts identify its leading term using only **smeared** Wick cubes. Finally we compare periodic and Dirichlet covariances and recover the gap from positive correlations.

## 2. Lattice conventions and estimates

Use a square torus of integer side $L\ge 4$ and spacing $a=1/(10n)$, $n\ge1$. Integrals in lattice formulas include area $a^2$ per site. Inner products, gradients in configuration space and kernels of operators use this convention, so $\delta_x$ has value $a^{-2}$ at $x$. Write $A=-\Delta_a$ for the positive nearest-neighbor Laplacian and, until we take limits, $C=(A+1)^{-1}$ for its unit-mass Green operator or kernel. Define

$$
 v_x=e^{-t^2 C(0)/2}\cosh(tX_x),\quad
 S_x=e^{-t^2 C(0)/2}\sinh(tX_x)/t,\quad R_x=S_x-X_x .
$$

The law $\nu_q$, $q=0,1$, has density proportional to

$$
 \exp\left[-\tfrac12(X,(A+q)X)-t^{-2}\int v_x\,dx\right] .
$$

The case of interest is $\nu_0$. Its bare quadratic term has no mass. We use $G$ for the covariance kernel, $m=E v_x$ for the mean curvature (local notation only), and $G_h,E_h$ for a tilt by $e^{(h,X)}$. Constants $K$ below may change between estimates. They are independent of $L,a$ and sufficiently small $t$. We need only $t>0$.

**Kernel bounds.** With $d$ periodic distance and $H(x)=1+\log^+(1/(d(0,x)+a))$,

$$
 0\le C(x)\le K H(x)e^{-c d(0,x)},\qquad
 \int C(x)\,dx=1,\qquad \int C(x)^2\,dx\le K.                                     \tag{3}
$$

We write $C^2$ for the operator square in form inequalities and $C(x)^2$ for the pointwise square in kernel integrals. Throughout, a hat on an operator denotes its Fourier multiplier. On a square of side $1/10$ consisting of whole lattice cells, the Neumann resolvent $(1+A_N)^{-1}$ has kernel bounded by $K H(x-y)$ for points of that square. Products of a fixed number of translated logarithms, even with factors $\exp(Kt^2 H)$, have bounded integrals on unit squares for $t$ small enough. This follows by Hölder and radial summation, including the cell at the origin. On the whole torus one may add an exponentially decreasing weight about any point.

For details, the infinite-lattice heat kernel at time $r$ is bounded by

$$
 K(r+a^2)^{-1}\exp[-c|x|/(\sqrt r+a)] .
$$

In the Fourier integral shift each coordinate by an imaginary amount of magnitude $1/(\sqrt r+a)$ toward decay. The cost is bounded since $r a^{-2}(\cosh(a/(\sqrt r+a))-1)$ is bounded. The remaining integral is bounded by integrating a Gaussian on the Brillouin zone, using $1-\cos z\ge 2z^2/\pi^2$ for $|z|\le\pi$. Integrating against $e^{-r}$ gives (3) by splitting at $(|x|+a)^2$ and 1 for small distances. For $|x|\ge1$ and $r\le1$ retain the displayed time-dependent shift. Half of the exponential gives uniform integrability at $r=0$ against $(r+a^2)^{-1}$ and half gives exponential decay in $|x|$. For $r\ge1$ shift by a fixed small constant, so the cost grows at most as $e^{r/2}$. Periodize this estimate, or use even reflection across cell faces on the Neumann square and periodize at twice its side. These estimates and Fourier convergence at positive times give local uniform convergence off the diagonal to the plane kernel when $a\to0,\ L\to\infty$. The same majorants give convergence of integrals with fixed powers of the logarithm by uniform integrability.

**Finite-dimensional facts.** For all real tilts,

$$
 0\le G_h(x,y)\le G(x,y).                                            \tag{4}
$$

The lower bound is FKG, and the upper is the cited Ding–Song–Sun extension. The off-diagonal precision entries are nonpositive and the local even potential has derivative convex on the positive half-line. At a singular Gaussian precision add a positive diagonal and pass to zero by cosh confinement. The comparison is entrywise. In particular, if $Z(h)=E e^{(h,X)}$, then

$$
 |\log Z(h+k)-\log Z(h)-\log Z(k)|\le (|h|,G|k|).                    \tag{5}
$$

Integrate the mixed derivative on the unit square. This use of absolute values avoids an operator-order assumption about (4).

Let $\mathcal L$ be the nonnegative reversible gradient generator with form $E\|\nabla f\|^2$ and let

$$
 W=\mathcal L+A+q+v
$$

on spatial vectors of random functions. Multiplication by $v$ is diagonal. We use the Helffer–Sjöstrand identity

$$
 \operatorname{Cov}(f,g)=\langle \nabla f,W^{-1}\nabla g\rangle,\qquad
 G=P W^{-1}P                                                        \tag{6}
$$

with $P$ expectation onto deterministic vectors, $Q=1-P$. Brackets include $E$ and spatial integration. The tilted identity uses expectation and generator for the tilted law, with the same action Hessian. For clarity, in orthonormal coordinates $\mathcal L=-\Delta+\nabla U\cdot\nabla$ for action $U$, and $\nabla\mathcal L=W\nabla$. Applying this to the centered Poisson equation and integrating by parts gives (6). At fixed cutoff $U''\ge e^{-t^2C(0)/2}I$, so the scalar inverse on centered functions and the vector inverse exist. One domain justification is to approximate the scalar solution in graph norm on a smooth compactly supported core. Conjugation gives the Schrödinger operator with potential $|\nabla U|^2/4-\Delta U/2$, smooth and bounded below by cosh growth at infinity, hence essentially self-adjoint on that core. The integrated identity $\|\mathcal L f\|^2=\langle\nabla f,W\nabla f\rangle$ gives convergence of gradients in form norm and the intertwining passes weakly. This also works with linear tilts. See [*On the spectral properties of Witten-Laplacians*](https://arxiv.org/abs/1703.10011) for general background.

Taking deterministic trial vectors in the inverse variational formula yields

$$
 G_h\ \ge\ (A+q+E_h v)^{-1}
 \ \ge\ C-C(q+E_h v-1)C .                                          \tag{7}
$$

These are form inequalities. The second follows by testing with $Cf$ at right-hand side $f$.

Write $\lambda$ for any established Poincaré lower bound for $\mathcal L$ on centered functions. Then $QWQ\ge Q(A+q+\lambda)Q$ there. Eliminating $Q$ in (6) gives

$$
 G^{-1}=A+q+m-B,\qquad B=P(v-m)Q(QWQ)^{-1}Q(v-m)P.                   \tag{8}
$$

In particular if $\lambda+q\ge c_0>0$,

$$
 0\le B,\qquad
 \|B\|\le K\int C(x)\,|\operatorname{Cov}(v_0,v_x)|\,dx .             \tag{9}
$$

Indeed bound the inverse in form order by $K C$ on random vectors, expand the resulting quadratic form and use the row-sum test. These operations are valid at each finite cutoff, where $v$ has moments of all orders and the off-diagonal block from the finite-dimensional space $P$ is bounded.

## 3. A uniform starting bound and the diagonal cancellation

### 3.1. Log-Sobolev estimate

For $q=1$ the Hessian is at least $A+1$. Thus $\lambda=1$ is allowed and $\log Z(h)\le (h,Ch)/2$ by integrating the tilted Brascamp–Lieb inequality. This gives $m\le1$. For the reverse estimate, translating the law by a deterministic $z$ and applying Jensen gives

$$
 \log Z(h)\ge(h,z)-\tfrac12(z,(A+q)z)
       -\frac{m}{t^2}\int(\cosh(tz)-1).
                                                                    \tag{10}
$$

Here the odd terms have zero expectation. Take $h=t\delta_0$, $z=Ch$. The contribution beyond the quadratic term is at most $K t^6$ by (3), and the extra quadratic cost above $A+1$ is at most $K t^2$. Hence $1-Kt^2\le m\le1$. Also $E v_0v_x\le\cosh(t^2 C(x))$ by the same Gaussian upper bound with both signs. The covariance is nonnegative by the second Griffiths inequality applied to the even power series. For reference, with even single-site measures and nonnegative pair couplings this inequality follows by writing a covariance of monomials using two copies. Expand the two monomial differences in sums and differences of the copies, and the doubled pair interaction in these same variables. Coefficients are nonnegative, odd powers integrate to zero by exchange and simultaneous sign symmetry at each site, and even powers integrate nonnegatively. Absolute integrability of the expansions here follows from cosh confinement. Thus (9) gives $\|B\|\le Kt^2$ and (8) yields $\|G\|\le 2/3$ for small $t$ at $q=1$.

Return to $\nu_0$. Observe $Y=X+N$, where $N$ is an independent standard Gaussian in the area inner product. The conditional law given $Y=y$ is $\nu_1$ tilted by $y$. Its covariance has norm at most $2/3$ by (4) and the preceding estimate applied to absolute values of vectors. The negative log density of $Y$ has Hessian $I-\operatorname{Cov}(X\mid Y)\ge I/3$. The Bakry–Émery inequality gives inverse log-Sobolev constants 3 for $Y$ and 1 for each conditional law, in the convention $\operatorname{Ent}(f^2)\le2c E\|\nabla f\|^2$.

For $g(y)=\sqrt{E_y f^2}$, differentiation and the entropy variational inequality give

$$
 \|\nabla g\|^2
 =\frac{\|\operatorname{Cov}_y(f^2,X)\|^2}{4E_y f^2}
 \le \tfrac12\operatorname{Ent}_y(f^2)\le E_y\|\nabla f\|^2.
$$

Indeed centered unit linear forms are conditionally 1-sub-Gaussian, so optimizing the tilt against $f^2/E_y f^2$ bounds the squared mean shift by twice the relative entropy. Use approximation if $g$ vanishes. Entropy decomposition now gives

$$
 \operatorname{Ent}_{\nu_0}(f^2)\le 8 E\|\nabla f\|^2,\qquad \lambda=1/4
 \ \text{is allowed}.                                               \tag{11}
$$

### 3.2. Estimates at small sources

From now on $q=0$. Our aim is the simultaneous set of bounds

$$
 \begin{aligned}
 m&=1+O(t^6),\qquad \|B\|=O(t^4),\\
 \sup_{x,y}|G_h(x,y)-C(x-y)|&=O_M(t^4)\qquad(\|h\|_1\le Mt),\\
 \log Z(h)&=\tfrac12(h,Ch)+O_M(t^6)\qquad(\|h\|_1\le Mt).
 \end{aligned}                                                        \tag{12}
$$

Here $M$ can be any fixed constant, and the norm allows point charges. First $\|G\|\le4$ by (11), and $G$ is bounded by $A^{-1}$ on nonzero Fourier modes by Brascamp–Lieb (use the strictly positive bare lower curvature). Therefore $G\le C+K C^2$ as operators, since $\min(4,1/r)\le(1+r)^{-1}+K(1+r)^{-2}$ for $r\ge0$. In particular

$$
 \delta=(G(0)-C(0))_+\le K .
$$

Also $G(x)\le C(x)+K$. To see this without an entrywise inference from operator order, (4) implies $m\le e^{t^2\delta/2}$, and (7) bounds $G$ below by $C-K C^2$. Thus the absolute Fourier multiplier of $G-C$ is bounded by $K\widehat C^2$ and its kernel by a constant.

For $\|h\|_1\le Mt$, (5) implies

$$
 E_h v_z\le m\exp[t(G|h|)(z)]\le \exp[t^2\delta/2+t(G|h|)(z)].
$$

Consequently

$$
 \sup_x\int C(x-z)^2 (E_h v_z-1)_+\,dz\le K_M t^2 .                 \tag{13}
$$

Indeed $G|h|/t$ is dominated by a bounded multiple of an average of translates of $H$ by (3). Jensen for that average, followed by the integrability in (3), bounds the exponential remainder uniformly. In (7) replace $E_hv-1$ by its positive part $U_h$. The positive semidefinite kernel $G_h-C+CU_h C$ has diagonal at most $\delta+K_M t^2$ by (4), (13). Cauchy–Schwarz on both positive kernels gives

$$
 |G_h(x,y)-C(x-y)|\le K_M(\delta+t^2).
$$

Integration along the segment to $h$ shows that $\log Z(h)-(h,Ch)/2$ is $O_M(e)$ with $e=t^2\delta+t^4$. In particular

$$
 m=1+O(e),\qquad E v_xv_y=\cosh(t^2 C(x-y))(1+O(e)).
$$

For the second assertion sum the four signed pairs of real charges. By (9) and (11), $\|B\|\le K e$ since $\cosh w-1\le w^2 e^{|w|}/2$. Now (8) shows $|\widehat G-\widehat C|\le K e\widehat C^2$, so $\delta\le K(t^2\delta+t^4)$ and $\delta=O(t^4)$.

For the final improvement, the log moment estimate just obtained also applies to $h\pm t\delta_z$. Hence

$$
 E_h v_z=\cosh(t(Ch)(z))(1+O_M(t^4)).
$$

The right side of (13) improves to $K_M t^4$ using the quadratic cosh remainder. The same positive-kernel argument now proves (12), including the mean estimate by taking $h=t\delta_0$. In particular

$$
 \begin{aligned}
 E[(v_x-1)(v_y-1)]
 &=\cosh(t^2 C(x-y))-1+O(t^6)\cosh(t^2 C(x-y)),\\
 |E[(v_x-1)(v_y-1)]|
 &\le K t^4(1+C(x-y)^2)e^{t^2 C(x-y)} .
 \end{aligned}                                                       \tag{14}
$$

The $O(t^6)$ in the first line is important for identifying a limiting Wick square.

## 4. Continuation through the free mass

The bound on $QWQ$ in Section 2 sufficed for real momenta. For continuation we need a margin above 1. We prove a stronger form estimate. Twist the forward differences by the phase $e^{ia k_j}$ for real $k$ and denote the corresponding positive Laplacian by $A_k$. For complex $k$ continue the Laurent expression

$$
 A_k=a^{-2}\sum_{j=1}^2 (2-e^{ia k_j}T_j-e^{-ia k_j}T_j^*),
 \qquad T_j z(x)=z(x+a e_j).
$$

Set $W(k)=\mathcal L+A_k+v$. For all real $k$ and small $t$,

$$
 W(k)\ge \tfrac9{10}(\mathcal L+A_k+1).                             \tag{15}
$$

Partition the torus into squares $J$ of side $\ell=1/10$ and use only internal edges in their Neumann energies. Call $J$ good for a configuration if

$$
 (v-1,(1+A_N)^{-1}(v-1))_J^{1/2}\le \eta\ell,\qquad \eta=1/100 .
$$

By (3), (14) the probability of a bad square is at most $K t^4$ uniformly. For each fixed configuration remove the twist inside $J$ by a unitary phase, and denote the resulting vector by $z$, its spatial mean by $w$, and its internal energy by $E_J$. The Neumann gap is at least $4/\ell^2$ by the path eigenvalues $4a^{-2}\sin^2(\pi/(2n))$ when $n\ge2$ (the one-site variance is zero). Thus $\|z-w\|_J^2\le\ell^2 E_J/4$. Positivity of $v$ gives on a good square

$$
 \begin{aligned}
 \int_J v |z|^2
 &\ge \int_J v(2\operatorname{Re}(\bar w z)-|w|^2)\\
 &\ge \|z\|_J^2-\ell^2 E_J/4
       -\eta\ell(2|w|\sqrt{\|z\|_J^2+E_J}+\ell|w|^2)\\
 &\ge (1-3\eta)\|z\|_J^2-(\ell^2/4+2\eta)E_J .
 \end{aligned}                                                       \tag{16}
$$

The second line uses duality in the displayed Neumann norm. For the last line use $\ell|w|\le\|z\|_J$ and $2ab\le a^2+b^2$. On any square subtracting $\mathbf{1}_{\rm bad}\|z\|_J^2$ makes the last lower bound valid.

For a bad event of probability $p<1$ and a random scalar $f$, entropy duality gives

$$
 E[\mathbf{1}_{\rm bad}|f|^2]\le
 \frac{8E\|\nabla f\|^2+(\log2)E|f|^2}{\log(1/p)} .
$$

Use (11) on $|f|$ and the test $\log(1/p)\mathbf{1}_{\rm bad}$, with zero loss when $p=0$. For small $t$ each coefficient is at most $1/20$. Apply site by site and sum (16). Internal energies sum to at most the full twisted form. This proves (15).

By (6) and (15) at zero, the scalar Poincaré bound improves to $\lambda=9/10$. Thus on $Q$, writing $k=r+i y$, $|y|<6/5$,

$$
 \operatorname{Re} QW(k)Q
 \ge Q\big[\tfrac9{10} A_r+\tfrac9{10}(1+\tfrac9{10})-\tfrac32\big]Q
 \ge \tfrac15 Q(A_r+1)Q .                                          \tag{17}
$$

Indeed the real-part loss is at most $2a^{-2}\sum_j(\cosh(a y_j)-1)$. The cosh series starting at degree two has successive term ratios at most $(6a/5)^2/12$, so the loss is at most $(6/5)^2/(1-(6a/5)^2/12)<3/2$ for $a\le1/10$. Compression is in the form sense. At fixed cutoff the changes of $A_k$ are bounded, so (17) and the adjoint estimate give an analytic inverse on $Q$ throughout this tube.

Let $\mathbf{1}$ be the spatial constant, $d=(v-m)\mathbf{1}$ and define

$$
 B_{a,L}(k)=L^{-2}\langle d,(QW(k)Q)^{-1}d\rangle,\qquad
 D_{a,L}(k)=\omega_a(k)+m-B_{a,L}(k),\quad
 \omega_a(k)=2a^{-2}\sum_j(1-\cos(a k_j)).                           \tag{18}
$$

The inner product is linear in its second argument. For reciprocal lattice momenta the twist is conjugation by the plane wave and (8) gives $D_{a,L}(k)=1/\widehat G(k)$. For all momenta in the tube, testing (17) on the solution and using weighted Cauchy–Schwarz gives

$$
 |B_{a,L}(k)|\le 5L^{-2}\langle d,(A_r+1)^{-1}d\rangle\le Kt^4 .        \tag{19}
$$

For the first bound write $w=(QW(k)Q)^{-1}d$. Then $\|(A_r+1)^{1/2}w\|^2\le5|\langle d,w\rangle|$, and apply Cauchy–Schwarz to the latter pairing. For the second bound the twisted resolvent kernel is dominated in absolute value by $C$ by the walk expansion with unit phases, so (14) applies. Thus the correction to the inverse covariance divided by $t^4$ stays locally bounded even across the free singularity. Section 6 will determine its limit on the real slice.

## 5. A smeared cubic limit

In this section take any simultaneous limit $t\to0,\ a\to0,\ L\to\infty$. Write $C_\infty$ for the plane kernel. For real smooth compactly supported $f,g$ we prove

$$
 E[(f,R/t^2)(g,R/t^2)]\longrightarrow
 \frac16\iint f(x)C_\infty(x-y)^3g(y)\,dx\,dy .                     \tag{20}
$$

A pointwise Taylor expansion of $S$ would have remainders depending on $C(0)$. Instead, set $U=(v-1)/t^2$. From (6), (15) and (14),

$$
 E|(f,R/t^2)|^2\le \tfrac{10}{9} E(fU,C fU)\le K\|f\|_2^2             \tag{21}
$$

for any deterministic $f$, by the row-sum test. The equality of the gradient to $fU$ is exact.

First, smeared fields converge jointly in moments to the free field. For a linear combination $h$ of the tests put $Y=(h,X)$. Integration by parts gives

$$
 E[Y^j]=(j-1)(h,Ch)E[Y^{j-2}]-E[Y^{j-1}(Ch,R)]\qquad (j\ge2).
$$

The last term tends to zero by (21) and uniform moment bounds from (11), or (4) and $\|G\|\le4$. This recurrence, symmetry and polarization give the assertion. The proof also works for convergent smooth tests of common compact support with bounded norms.

For a smooth approximate identity $\rho_\sigma\ge0$ of integral one with support in the radius-$\sigma$ ball, write $h_z(x)=\rho_\sigma(z-x)$, $Y_z=(h_z,X)$, $c_z=(h_z,Ch_z)$. Keep $\sigma>0$ fixed for now. Consider

$$
 T_\sigma(f)=\tfrac16\int f(z)(Y_z^3-3c_zY_z)\,dz,\qquad
 \nabla_x T_\sigma(f)=\int f(z)h_z(x)V_z\,dz,\quad
 V_z=(Y_z^2-c_z)/2 .
$$

We give the three limiting gradient correlations needed for (6). With the continuum versions of $h_z$ on the right they are

$$
 \begin{array}{ll}
 E[U_x U_y]\ \longrightarrow\ C_\infty(x-y)^2/2 & (x\ne y),\\
 E[U_x V_z]\ \longrightarrow\ (C_\infty h_z)(x)^2/2,\\
 E[V_z V_w]\ \longrightarrow\ (h_z,C_\infty h_w)^2/2 .
 \end{array}                                                        \tag{22}
$$

The first follows from (14), including an integrable majorant even after multiplication by $C(x-y)$. The last follows by moment convergence. For the middle line tilt by $t\delta_x$. From (12),

$$
 E_{t\delta_x}Y_z=t(Ch_z)(x)+O_\sigma(t^5),\quad
 \operatorname{Var}_{t\delta_x}Y_z=c_z+O_\sigma(t^4).
$$

The first formula integrates the covariance along the segment. Symmetry gives $E[v_x V_z]=m E_{t\delta_x} V_z$, and $E V_z=O_\sigma(t^4)$. This proves the middle line. All smeared estimates are uniform for centers in a compact set. Bounds (3), (14) justify the Riemann limits, including diagonal cells, by truncating logarithmic singularities first.

Both $(f,R/t^2)$ and $T_\sigma(f)$ are centered. Apply (6), (15) to their difference. Its variance is bounded by $10/9$ times the expected squared gradient norm with weight $C$. By (22) the limit of that norm squared is

$$
 \tfrac12\iint f(z)f(w)
 \big[C_\infty(z-w)^3-2(C_\infty h_w)(z)^3+(h_z,C_\infty h_w)^3\big]\,dz\,dw .
$$

For instance the cross term pairs one $C$ from the gradient norm with two from (22). Each of the three kernels before cubing converges to $C_\infty$ locally in $L^3$ in the difference variable as $\sigma\downarrow0$, by continuity of translations. The displayed expression tends to zero. At fixed $\sigma$ the limiting variance of $T_\sigma(f)$ is $\iint f(z)f(w)(h_z,C_\infty h_w)^3\,dz\,dw/6$ by Gaussian pairing. Sending $\sigma$ to zero, using (21) and polarizing proves (20).

## 6. Identification of the analytic correction

At a finite cutoff the gradient of the action is $Y=(A+1)X+R$. Its covariance is $A+m$ by integration by parts, and its cross covariance with $X$ is the identity. Expand the covariance of $Y-(A+1)X$. Hence, exactly,

$$
 \operatorname{Cov}(R)=(A+1)G(A+1)-(A+1)+(m-1)I .                    \tag{23}
$$

At reciprocal momenta put $d_0=m-1$ and $r=1+\omega_a$. Substitution of (18) gives the multiplier

$$
 B_{a,L}+\frac{(B_{a,L}-d_0)^2}{r+d_0-B_{a,L}} .                    \tag{24}
$$

In particular the second term is $O(t^8)$ uniformly for real reciprocal momenta. This identity is the reason a limit for smeared cubes determines the correction in the inverse covariance.

For any simultaneous sequence as in Section 5, (19) gives subsequential locally uniform limits $J$ of $B_{a,L}/t^4$ on the tube by the normal family theorem. At reciprocal momenta (24) divided by $t^4$ has the same limit locally uniformly on the real slice. Test with $f,g$ as in (20). In the Fourier sums the measure is $L^{-2}$ per frequency in the Brillouin zone, tending to $dp/(2\pi)^2$. Lattice transforms of smooth compact tests converge on compacts and obey uniform bounds $K_N(1+|p|)^{-N}$ there and throughout the zone by repeated discrete summation by parts. Thus (20) identifies the multiplier $J(p)=\widehat{C_\infty^3}(p)/6$ for real $p$ by density and continuity. The plane kernel has all exponential moments of order less than 1 at infinity, by its heat integral or Bessel asymptotics. Its cube has them for every order strictly less than 3 and is locally integrable. The identity theorem, applied successively in the coordinates, determines $J$ on the tube. We have proved, with no relation between the three rates,

$$
 \frac{B_{a,L}(p)}{t^4}\ \longrightarrow\ \tfrac16\widehat{C_\infty^3}(p)
 \qquad\text{locally uniformly for }|\operatorname{Im}p|<6/5 .          \tag{25}
$$

## 7. Passage to the specified infinite-volume law

The following comparison avoids a uniqueness assumption about infinite-volume Gibbs states. We need only their two-point functions. Write $D_R=(-R,R)^2$ with integer $R$ large, $L\ge8R$, and let $P_o$ multiply by the indicator of the complement of $D_R$. In this section $G_\alpha$ denotes the covariance on the torus after adding $\alpha\|P_o X\|^2/2$ to the action, $\alpha\ge0$. In particular $G_0=G$. At infinity the exterior is pinned to zero, giving the interior Dirichlet law with exactly the same deterministic counterterm. This follows also by rescaling the exterior coordinates by $\sqrt\alpha$ at fixed cutoff.

For $f\ge0$ smooth with fixed compact support, write $u_\alpha=G_\alpha f$. We claim

$$
 0\le(f,(G-G_\infty)f)\le K_f e^{-cR},                               \tag{26}
$$

where $G_\infty$ here means the pinned covariance. The constants are uniform in $a,L$ and small $t$. To prove it, the second Griffiths inequality gives entrywise monotonicity as $\alpha$ increases. Also

$$
 0\le -\partial_\alpha(f,G_\alpha f)
  =\tfrac12\int_{D_R^c}\operatorname{Cov}_\alpha((f,X)^2,X_z^2)\,dz
  \le \|P_o u_\alpha\|^2 .                                          \tag{27}
$$

For the last inequality, by (4) the variance of $(f,X)$ under a tilt by $s\delta_z$ has a maximum at $s=0$. Its second derivative there is the covariance in (27) minus $2u_\alpha(z)^2$. Moreover

$$
 0\le u_\alpha\le u_0,\qquad (A+\alpha P_o)u_\alpha\le f             \tag{28}
$$

by integration by parts and $E_\alpha[S_x(f,X)]\ge0$ by FKG.

We detail spatial decay and the integral at large pinning strength. For some fixed small $\beta>0$,

$$
 \|e^{\beta d(\cdot,0)}u_0\|_2\le K_f,\qquad
 u_0(x)\le K_f e^{-\beta d(x,0)} .                                  \tag{29}
$$

For the first inequality conjugate $W$ in (6) by the displayed weight. The Hermitian part of the conjugated $A$ differs from $A$ by at most $4a^{-2}(\cosh(\beta a)-1)$ in absolute row sum, since weight ratios across edges are between $e^{-\beta a}$ and $e^{\beta a}$. The other terms commute with the weight. Use (15) and a sufficiently small $\beta$. For the second, (28) implies

$$
 u_0\le e^{-A}u_0+\int_0^1 e^{-s A} f\,ds .
$$

The first kernel at time 1 has uniformly bounded exponentially weighted $L^2$ norm by the heat estimate of Section 2. For the integral use the weighted $L^1$ bounds of the heat kernel, uniform for $0\le s\le1$, from that estimate or the walk moment generating function. Reduce $\beta$ if necessary. Equations (28)–(29) control the integral of (27) up to $\alpha=1$.

For $\alpha\ge1$, let $H_\alpha=A+\alpha P_o$. Choose $\xi\ge0$ equal to a sufficiently large fixed constant on $D_R$, zero outside. Then $H_\alpha^{-1}\xi\ge1$ along the inner square layer $\big||x|_\infty-R/2\big|\le 2a$ for large $R$, uniformly in $\alpha$. Indeed at each such point compare with a nonnegative smooth unit-height bump supported in the unit ball about that point. Its discrete $A$ is bounded above by a fixed constant and nonpositive outside the support. Positivity of the inverse proves the claim. On the outer side of the layer the maximum principle, (28) and (29) now imply

$$
 u_\alpha\le K_f e^{-cR} H_\alpha^{-1}\xi .
$$

There are no sources $f$ in this region. The resolvent derivative gives

$$
 \int_1^\infty\|P_o H_\alpha^{-1}\xi\|^2\,d\alpha
 \le(\xi,H_1^{-1}\xi)\le K R^4 .
$$

For the last inequality $\|z\|^2\le K R^2[(z,Az)+\|P_o z\|^2]$. Along each horizontal row through $D_R$, compare every interior site with sites in the adjacent exterior interval $[R,2R]$, average over that interval and use Cauchy–Schwarz on differences along the paths of length at most $3R$. Summing gives the stated bound, independently of the rest of the torus. Since $\|\xi\|^2\le K R^2$, this completes (26), absorbing the polynomial into the exponential. Polarization and decomposition into differences of smooth nonnegative tests extend the comparison to general compact test pairs.

### 7.1. Which Dirichlet interaction is obtained?

Keep $R$ fixed and let $a\downarrow0$, $L\to\infty$. Write $C^D_j=(A_D+j)^{-1}$ for the killed kernels for $j=0,1$ on $D=D_R$. With $h_D$ in the card's convention,

$$
 C^D_0(x,x)-C(0)\longrightarrow
 [h_D(x,x)-\log 2+\gamma_E]/(2\pi)                                  \tag{30}
$$

on compact subsets. To see this, the free infinite-lattice massive diagonal differs from the torus one by a vanishing image sum by (3). For $C^D_1$ subtract from the infinite-lattice kernel its expected discounted value at first exit of the walk with generator $-A$, discount $e^{-\tau_D}$. At interior points this subtraction converges to its Brownian counterpart by the invariance principle, regularity of the square and off-diagonal heat convergence. Also $C^D_0-C^D_1=C^D_0 C^D_1$. The product kernel on the diagonal converges by the same killed heat convergence and logarithmic bounds. For clarity, the killed heat kernel at a fixed positive time is the free kernel minus the expected free kernel from first exit in the remaining time, with endpoint interior. The latter converges by the heat bounds away from the endpoint as the remaining time tends to zero. At large times the killed kernel decays exponentially for fixed $R$ by the Dirichlet spectral gap $\ge c/R^2$ and smoothing for time 1. At short times use free domination. This gives $C^D_0(x,y)\le K_R H(x-y)$, and convergence away from the diagonal in the interior. Combining the two subtractions gives exactly the difference of the continuum regular parts in (30). Globally the difference in (30) is bounded above by $K_R$ by the product identity and free domination at mass 1.

Here are further details of the fixed-volume convergence to specify the GMC input. Expand $e^{\pm tX_x-t^2 C_0^D(x,x)/2}$ in Gaussian Wick powers in the killed Gaussian law. The integrated tails tend to zero in $L^2$ uniformly, since the squared norms sum with kernel $\exp(t^2 C_0^D(x,y))$ and the deterministic multiplier $\exp[t^2(C_0^D(x,x)-C(0))/2]$ is bounded for fixed $R$. The singular logarithm can be bounded with **absolute** coefficient plus a constant depending on $R$ by the short-time estimate just given. Thus the exponential with even twice the exponent is uniformly integrable for sufficiently small $t$ independent of $R$, which controls the series tail. For each fixed order one can replace the fields in the Wick powers by smooth interior averages, subtracting their own variances. Indeed the squared difference after integration uses the corresponding power of the original, singly averaged and doubly averaged covariance by Wick pairing. These integrals converge at fixed smoothing by the logarithmic bounds, then the difference vanishes by local $L^p$ continuity under smoothing for every finite $p$. Boundary strips may first be discarded by the same integrability bounds. Smooth averages converge jointly with field tests by Gaussian covariance convergence, with integrated polynomials approximable by Riemann sums uniformly at fixed smoothing (bounded second moments of smoothed fields and their derivatives). This proves joint convergence with the interaction. The identical argument for continuum averaging gives the same variance-normalized chaos. The positive tilt has weight bounded by one and limiting normalization strictly positive, so convergence extends to tilted smeared second moments by Gaussian uniform integrability.

In particular the multiplier from (30) is $\exp[2u(h_D(x,x)-\log 2+\gamma_E)]$. The multiplier in the question for the variance-normalized chaos is $\exp[2u(h_D(x,x)+\log C_{\rm reg})]$. Multiplying by the coefficients in the actions gives precisely the relation in Section 1. Thus (26) and Dirichlet exhaustion imply convergence of the torus two-point distributions to the required plane covariance at each fixed sufficiently small $t$. No assertion about uniqueness of the entire periodic limit is needed.

## 8. The plane pole and the full OS gap

At fixed small $t$, take subsequential locally uniform limits of (18) using (12), (19). On real momenta the limit differs from $1+p^2$ by at most $Kt^4$. The same Fourier testing as in Section 6 and the identification in Section 7 show that its reciprocal is the Fourier covariance of the specified plane law. Hence the limit $D_t$ is unique on the real slice and then on the tube. Equation (25) and $m-1=O(t^6)$ now give (2). More explicitly, on any compact subset one can approximate $D_t$ by (18) at fixed $t$ with error below $t^6$, choosing $a\le t^3$ and $L\ge1/t$ so that also $\omega_a(p)-p^2=O(t^6)$ there. Apply (25) to that diagonal sequence.

Write $\mathcal G$ for the plane covariance in position space. It is a positive measure by FKG and translation invariance. Equivalently, it is the distributional limit of the nonnegative convolution kernels tested on pairs of smooth functions. To see positivity on arbitrary nonnegative tests insert a nonnegative approximate identity in one slot. Its total mass is finite since the Fourier multiplier $1/D_t$ is bounded on the real plane. For example, test the positive tempered distribution against $e^{-|x|^2/N^2}$ and use the corresponding normalized Fourier Gaussians, then monotone convergence. In particular the Fourier transform is defined pointwise.

The function $D_t(z,0)$ is even and real on real $z$ by reflection symmetry. It is uniformly within $Kt^4$ of $1+z^2$ in $|\operatorname{Im}z|<6/5$ by (19) after taking the limit. On the circles of radius $1/10$ about $\pm i$, Rouché's theorem gives one simple zero each, and outside the two disks the product $|z-i||z+i|$ excludes any other zero in the strip for small $t$. By symmetry the two zeros are $\pm i M$ with $M>0$, $M=1+O(t^4)$.

**Exponential moments.** The time marginal of $\mathcal G$ is a finite symmetric positive measure with Fourier transform $1/D_t(z,0)$. Its exponential moments have abscissa $M$ as follows. Analyticity in the disk of radius $M$ implies all even moments are finite and are the alternating even derivatives at zero. Indeed integrate $(2-2\cos(hx_1))^j/h^{2j}$, use Taylor cancellation through order $2j-1$ and Fatou, then dominated convergence. The Taylor series integrated termwise for cosh by monotone convergence yields

$$
 \int \cosh(\kappa x_1)\,\mathcal G(dx)=1/D_t(i\kappa,0),
 \qquad 0\le\kappa<M .
$$

The simple pole forces divergence at $M$. Rotation symmetry gives the same statement for the other coordinate.

**Lower bound on the gap.** Compact positive-time smooth bounded cylinder functions with bounded first derivatives suffice as a dense set in the OS Hilbert space. Indeed they are dense in positive-time $L^2$ by generation by the field tests and finite-dimensional approximation, and the OS seminorm is bounded by the $L^2$ norm. Use nonnegative test functions as coordinates by decomposing signed tests. For two real cylinder functions $F,H$ with partial derivative bounds $a_j,b_k$ in their respective smeared fields, put $U=\sum a_j X(f_j)$ and $V=\sum b_k X(g_k)$. The functions $U\pm F,V\pm H$ are increasing in the respective coordinates. Applying FKG and summing suitable pairs of signs gives

$$
 |\operatorname{Cov}(F,H)|\le\operatorname{Cov}(U,V).
$$

FKG here passes from the Dirichlet lattice to bounded continuous increasing functions of the coordinates, then to the displayed functions by truncation and finite second moments. For example, smeared linear forms for nonnegative tests have uniform second moments by comparison with the torus. Their fourth moments are uniformly bounded too, since (4) gives the corresponding sub-Gaussian bound along each such test. Reflection in time and translation preserve nonnegativity of the test coordinates. For a time separation $T$ the right side is bounded by $K_{F,H,\kappa}e^{-\kappa T}$ for each $\kappa<M$, by the exponential moment and compact supports. Apply this to the reflected and translated representatives of the same centered OS vector. Its positive spectral measure for the Hamiltonian has Laplace transform bounded by that exponential, hence no support below $\kappa$. Density and $\kappa\uparrow M$ give gap at least $M$ on the vacuum complement.

**Upper bound on the gap.** Suppose the gap exceeds $M$ and choose $g$ strictly between. Take a smooth nonnegative nonzero test $f$ supported at strictly positive times. The covariance $K(T,y)$ between its time reflection and its translate by $(T,y)$ is nonnegative and bounded by $K_f e^{-gT}$ for $T\ge0$ uniformly in the space shift $y$, by OS time evolution and unitary space translations. It is the convolution of $\mathcal G$ with a nonnegative compactly supported kernel of positive integral, up to reflection. Thus it has finite space exponential moments of any order $\kappa<M$ integrated over both coordinates. In the region $T\ge0,\ |y|\le BT$, its integral weighted by $e^{MT}$ is finite by the assumed gap. In $|y|>BT$ choose $B$ so that $B\kappa>M$ and use the space moment. For $T<0$ use finiteness of the total integral. By Tonelli this would give a finite $M$-exponential time moment of $\mathcal G$, a contradiction. Therefore the OS gap equals $M$.

## 9. Exact evaluation and comparison with the card

In plane units let $I=\widehat{C_\infty^3}(i,0)$. Using
$C_\infty(x)=\int_0^\infty e^{-r-|x|^2/(4r)}\,dr/(4\pi r)$
and integrating the Gaussian with $e^{x_1}$ gives by Tonelli

$$
 I=\frac1{16\pi^2}
 \int_{r_j>0} \frac{\exp[-\sum r_j+r_1r_2r_3/U]}{U}\,d^3r,
 \qquad U=r_1r_2+r_2r_3+r_3r_1 .
$$

Set $(r_1,r_2,r_3)=\lambda(x,y,1)$, with Jacobian $\lambda^2$. The scale integral is elementary. Its denominator becomes
$(xy+x+y)(1+x+y)-xy=(x+y)(1+x)(1+y)$. Therefore

$$
 16\pi^2 I
 =\int_0^\infty\!\!\int_0^\infty
 \frac{dx\,dy}{(x+y)(1+x)(1+y)}
 =\int_0^\infty\frac{\log x}{x^2-1}\,dx
 =2\sum_{j=0}^\infty\frac1{(2j+1)^2}=\frac{\pi^2}{4}.
$$

The penultimate step uses inversion on $(1,\infty)$ and the geometric series. Thus $I=1/64$. At the zero of (2),

$$
 M^2=1-t^4/384+o(t^4),\qquad
 M=1-t^4/768+o(t^4)=1-\pi^2 u^2/12+o(u^2).
$$

This proves (1).

For a direct comparison put $z=us$, so $s=1/2-z$. Applying $\Gamma(1-u)=-u\Gamma(-u)$, the logarithm of the card's predicted mass divided by $m_*$ is

$$
 \log(4\sqrt\pi)-\log\Gamma(1/2-z)-\log\Gamma(1+z)
 +s[-4\log2+\log\Gamma(1+u)-\log\Gamma(1-u)
                 -2u(\log2-\gamma_E)] .
$$

Here $\psi(1/2)-\psi(1)=-2\log 2$ and $\psi'(1/2)+\psi'(1)=2\pi^2/3$ by duplication and the Basel sum. The last gamma difference is $-2\gamma_E u+O(u^3)$. The pair at $1/2,1$ contributes, after subtracting its value at zero, $-2z\log 2-\pi^2 z^2/3+O(z^3)$ by the digamma difference and the sum of the trigammas. All constant and linear logarithms cancel. The result is $-\pi^2 u^2/12+O(u^3)$ in agreement with (1). Substituting $b^4$ for $1/(8b^2)$ multiplies the mass by $(8u^3)^s$, vanishing at weak coupling. Equation (1) rules out that printed variant for this measure.

Equivalently, the partial answer for the coefficient is

$$
 F(b)=\big[2\pi(2e^{-\gamma_E}C_{\rm reg})^{2b^2}\big]^{1/(2+2b^2)}
       \left(1-\frac{\pi^2 b^4}{12}+o(b^4)\right).
$$

This establishes agreement through the first nonzero correction in unit-mass Wick ordering. It gives no equality assertion for the higher orders or at general coupling.
