# A Gaussian fourth-moment lower bound for individual eigenfunctions on negatively curved surfaces

**Partial Result for [PC-000607](https://openrsi.foundation/openrsi-physics/commons/p/PC-000607/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

For every sequence in the question we prove

$$
                 \liminf_j \int_M u_j^4\,dm\ \geq\ 3,
                 \qquad m=dV_g/\operatorname{area}(M).
$$

More precisely, on any subsequence with bounded fourth moments, after further extraction the limiting four-point function is a sum of Wick pairings built from the semiclassical measure and a positive spectral measure supported on collinear configurations. The proof uses a trace calculation on the product surface and a geometric result about invariant measures with square-integrable projections. Equality in the scalar bound along a sequence gives convergence to the random-wave moments through degree four, including arbitrary derivatives, with no loss in the fourth moment under passage to weak limits. We also give an equivalent formulation of fourth-moment convergence in terms of the variance of spatially averaged intensity. For microlocally equidistributed sequences we obtain the limiting spectral distribution of the squared wave at intermediate frequencies even without a fourth-moment bound. The upper bound and the full Gaussian law remain open here.

## 1. Statements

The shortest route to the main inequality goes from the geometric lemma in §2 through the trace calculation in §§3–4 to the spectral argument of §9.3. The extra work in §§5–8 identifies the entire four-point function and treats the equality case. Section 10 transfers the scalar cubic estimate to the three-point function without an upper bound on fourth moments.

Throughout, $M$ is smooth, closed and connected, with $K<0$, $h=\lambda_j^{-1/2}\to0$, and

$$
       -h^2\Delta_g u_h=u_h,\quad u_h\ \text{real},\qquad
       \int u_h^2\,dm=1.
$$

Write $L_h=\int u_h^4\,dm$ and $F_h(y)=u_h(\exp_x(h e y))$, with $x\sim m$ and $e$ Haar uniform in the orthonormal frames at $x$. Put $J(y)=J_0(|y|)$. We write the degree $k$ moment function as $M_{k,h}(\mathbf y)=\mathbb E\prod_{i=1}^k F_h(y_i)$. For a smooth local frame and base test $a$, the corresponding weighted moment means $\int_M a(x)\prod_i u_h(\exp_x(h e(x)y_i))\,dm(x)$. A jet here means any fixed partial derivative, including order zero, at a fixed point of the rescaled plane.

**Theorem 1 (lower bound and equality).** One has $\liminf L_h\ge 3$. If $\limsup L_h\le3$, then the sequence is microlocally equidistributed and the first four moment functions converge in $C^\infty_{\rm loc}$ to

$$
  0,\qquad J(y_1-y_2),\qquad 0,\qquad
  \sum_{ij|k\ell}J(y_i-y_j)J(y_k-y_\ell).
  \tag{1}
$$

The sum ranges over $12|34,13|24,14|23$. Every subsequential weak limit in the topology of the question has these moments, including all mixed jet moments of degree at most four. In particular the fourth powers of individual jets are uniformly integrable along this sequence.

**Theorem 2 (four-point formula).** Suppose $L_h$ is bounded. Pass to a subsequence with semiclassical measure $\mu$ and with convergent moment functions, extracting further as needed. There exist an even measurable family of finite measures $\sigma_x$ on the unit cotangent circles and a finite nonnegative even measure $B$ on $S^*M$ such that

$$
 \mu=dm(x)\,\sigma_x(dv),\quad \rho(x)=\sigma_x(S_x^*M)\in L^2(m),
 \qquad \sigma_x\ \text{is atomless for almost every }x.
$$

Here even means invariant under $v\mapsto -v$, and the measures $\sigma_x$ have total mass $\rho(x)$, without division by the spatial density. Write $C_x(w)=\int e^{i v(w)}\,d\sigma_x(v)$ for $w\in T_xM$. In any smooth local frame $e=e(x)$, the limiting fourth moment tested against a smooth compactly supported base weight $a(x)$ is

$$
\begin{aligned}
 &\sum_{ij|k\ell}\int_M a(x) C_x(e(y_i-y_j))C_x(e(y_k-y_\ell))\,dm(x)\\
 &\quad +\frac13\sum_{ij|k\ell}\int_{S^*M}a(x)
 \cos\big(v(e(y_i+y_j-y_k-y_\ell))\big)\,dB(x,v).
\end{aligned}\tag{2}
$$

Averaging over frames gives the card's fourth moment. In particular with $A=\int\rho^2dm,\ b=B(S^*M)$,

$$
               \lim L_h=3A+b,\qquad
               \lim (L_h-3)=3\|\rho-1\|_2^2+b.             \tag{3}
$$

The same calculations apply if the normalization is relaxed to $\|u_h\|_2\le 1$ and $L_h$ stays bounded. In this case only the first identity of (3) is asserted. The transverse calculation in §4 needs no bound on $L_h$.

**Theorem 3 (intensity variance).** Fix any nonnegative, smooth, compactly supported radial function $\phi$ on the plane of integral one. Put $\phi_R(y)=R^{-2}\phi(y/R)$ and

$$
     V_h(R)=\mathbb E\left(\int\phi_R(y)F_h(y)^2\,dy-1\right)^2.
$$

With the original normalization, set $D=\limsup_h L_h-3$. Then, in the extended nonnegative reals,

$$
 \frac D3\ \le\ \lim_{R\to\infty}\limsup_h V_h(R)
             \le\ \frac{2D}3 .                             \tag{4}
$$

In particular $L_h\to3$ is equivalent to vanishing of this iterated variance. Here the limit in frequency is taken first.

The key issue is that an invariant measure may have a very irregular projection. A uniform $L^4$ bound on a candidate subsequence below 3 gives just enough regularity to rule out atoms in its conditional directions. We prove this first.

## 2. Geometry of a square-integrable projection

**Lemma 4.** If a finite positive geodesic-flow invariant measure on $SM$ projects to an $L^2$ density for area, then its disintegration over area has no directional atoms almost everywhere.

We identify tangent and cotangent vectors by the metric. All distances in a small coordinate box below are Euclidean. Smooth positive Jacobians bounded above and below on the box do not affect the argument.

### 2.1. Crossing pairs

Take base coordinates $(t,y)$ with $t$ increasing along the directions in a small flow box. Use initial position and slope $q=(a,p)$ on $t=0$ as labels. The projected curves are

$$
              y=f(t,q),\qquad f(0,q)=a,\quad f_t(0,q)=p .
$$

The coordinates $(t,q)$ on the unit bundle are smooth. The measure is $w(t,q)\,dt\,d\nu(q)$, with $w$ the smooth positive change from flow time to $t$, by invariance in a flow box. Work in a relatively compact product box on which $w$ and $1/w$ are bounded, with $\nu$ finite. In fact a flow-time rectangle has product measure by local translation invariance in that coordinate, and a smaller product in $(t,q)$ fits inside such a rectangle. We can thus use $dt\,d\nu$ when proving absolute continuity, integrability of the projected density, or absence of atoms. For almost all $t$,

$$
       f(t,\cdot)_*\nu=g_t(y)\,dy,\qquad
       \int_I\|g_t\|_2^2\,dt<\infty
       \tag{5}
$$

on the outer open time interval $I$. In particular $\nu$ has no point masses.

Shrink the box, with a convex label domain. For $q\ne q'$, set $d=|q-q'|$, $D(t)=f(t,q)-f(t,q')$. The matrix of derivatives in $q$ of $(f,f_t)$ is uniformly close to the identity. Hence $|D|+|D'|\ge c d$, and $|D'|+|D''|\le C d$. By shrinking $I$ we can ensure that if $|D|\le c d/2$ anywhere then $D'$ has constant sign and magnitude $\ge c d/4$ throughout $I$.

Let $H$ be the pairs crossing at some $t\in I$, excluding the diagonal. Then

$$
                  \iint_H \frac{d\nu(q)d\nu(q')}{|q-q'|}<\infty .
                  \tag{6}
$$

Indeed for a crossing the lower limit of
$(2r)^{-1}\int_I {\bf1}_{|D(t)|<r}\,dt$ as $r\downarrow0$ is at least $1/(Cd)$. Its integral over pairs is at most $\int_I\|g_t\|_2^2dt$ by (5), convolution with the normalized interval and Cauchy–Schwarz. Apply Fatou. Two consequences will be used.

* For a fixed inner interval $I_0\Subset I$ about zero and a large fixed $C_0$, if $t\in I_0,\ |D(t)|<r,\ d>C_0r$, the pair crosses in $I$. The length of times in $I_0$ satisfying this inequality is at most $C_1 r/d$. This follows by the derivative bound and the margin to the boundary.
* For some $\gamma>0$, every pair with $|a-a'|<\gamma d$ crosses in $I$, by the same argument at zero.

### 2.2. A directional atom forces positive lower density in the label plane

For a countable basis of label balls $U$, denote the projected density of $\nu|_U$ by $g_{t,U}$. They can be chosen measurably by differentiation. For $dt\,d\nu(q)$-almost every $(t,q)$, simultaneously for all such $U$,

$$
 \lim_{r\downarrow0}\frac{\nu\{q'\in U:|D(t)|<r\}}{2r}
     =g_{t,U}(f(t,q)).
$$

This follows by one-dimensional differentiation and (5). Disintegrate $dt\,d\nu$ over $dt\,dy$, writing the unnormalized conditional measure as $\nu_{t,y}$. Thus $g_{t,U}(y)=\nu_{t,y}(U)$ almost everywhere, again simultaneously. The value on the right for $q\in U$ dominates

$$
                      \alpha(t,q)=\nu_{t,f(t,q)}(\{q\}).
$$

The atom function is measurable by shrinking balls. Conditional atoms in a set of positive base measure in the inner box would give a positive $\nu$-measure of labels $q$ with $\int_{I_0}\alpha(t,q)\,dt>0$, by disintegration. Explicitly, the integral of $\alpha$ against $dt\,d\nu$ over this interval equals the integral against $dt\,dy$ of the sum of squared conditional atom masses. Labels at any given $(t,y)$ correspond injectively to directions by uniqueness of the geodesic equation.

Fix such a label outside the exceptional sets of Fubini and (6). For each $\delta>0$ take $q\in U\subset B_\delta(q)$. Fatou in $t$, splitting at $d=C_0r$ and using the first consequence of (6), gives

$$
 0<\int_{I_0}\alpha(t,q)\,dt
 \le \frac{|I_0|}{2}\liminf_{r\downarrow0}
                   \frac{\nu(B_{C_0 r}(q))}{r}
      +C_2\int_{\{q':(q,q')\in H,\ d<\delta\}}\frac{d\nu(q')}{d}.
 \tag{7}
$$

One can use closed balls in the near term, or enlarge $C_0$ slightly. The last integral goes to zero with $\delta$. Thus

$$
        \liminf_{r\downarrow0}\nu(B_r(q))/r>0,\qquad
        \nu\{q':0<d<r,\ |a-a'|<\gamma d\}=o(r).
        \tag{8}
$$

The second assertion uses the second consequence of (6) and integrability at the fixed label. The integration in time in (7) avoids any need for a uniform differentiation estimate over slopes.

### 2.3. Graphs and recurrence

The labels satisfying (8) are covered up to null sets by countably many Lipschitz graphs $p=P(a)$. Here are details. Fix $0<\eta<\min(1/4,\gamma/(4(1+\gamma)))$. Separate the labels into countably many pieces with a common lower bound $c_*r$ in the first estimate and common upper bound $c_*\eta r/4$ for the cone mass in the second, for all $0<r<r_*$. Such pieces, using rational parameters and if needed smaller constants, are measurable by ball approximation. Subdivide to diameter less than $r_*/3$. If two labels in one piece satisfied $|a-a'|<\gamma d/2$, then $B_{\eta d}(q')$ would be in the indicated cone at $q$ of radius $2d$. The lower bound at $q'$ contradicts the upper bound at $q$. Thus $d\le2|a-a'|/\gamma$, giving the graphs by Lipschitz extension.

Moreover $\nu$ vanishes on sets of zero one-dimensional Hausdorff measure, since for one good $t$ the Lipschitz map $q\mapsto f(t,q)$ sends such sets to length-null sets and (5) applies. Consequently an atomic part as above would give a positive-measure piece of a Lipschitz surface in $SM$, parametrized by $(t,a)$ with $q=(a,P(a))$, on which the original measure is absolutely continuous for surface area. This also follows directly from the bi-Lipschitz graph parametrization and Fubini. Its tangent plane almost everywhere contains the flow direction. Restrict to a positive-measure Borel subset $E$ with density $k$ for surface area bounded above and bounded away from zero.

Let $G$ be the time-one geodesic map. Equip the unit bundle with the Sasaki metric and use its two-dimensional Hausdorff measure for surface area. On $E\cap G^{-n}E$, invariance and the area formula imply for almost every $z$

$$
            k(z)=k(G^n z)\,J_2(DG^n|_{T_z E}).
$$

Indeed the area formulas apply on the rectifiable return set and its image, using their approximate tangent planes, which agree almost everywhere with those of the containing surfaces. Take the countable intersection of these full-measure assertions and apply Poincaré recurrence. The area Jacobian must remain between two positive constants along infinitely many positive return times. This is impossible. The Anosov splitting for a closed negatively curved surface has one-dimensional stable and unstable lines transverse to the flow, with uniformly bounded splitting projections. Wedge the flow generator with a second vector in the plane. If the second vector has a nonzero unstable component, the area tends to infinity. Otherwise it tends to zero. The generator itself maps to the generator, of norm bounded above and below.

This contradiction excludes atoms in the inner box. Countably many such boxes cover $SM$, and restrictions disintegrate by restricting the kernels. This proves Lemma 4. $\square$

## 3. Analytic conventions and compactness

We give the details of the trace argument since weak convergence in the ambient product alone would not justify a diagonal restriction.

Use ordinary smooth semiclassical calculus, with $D=-i\partial$. The basic inputs are symbolic composition with principal symbol the product and $h$ times a lower-order remainder, elliptic microlocalization, and extraction of defect measures. See Zworski, *Semiclassical Analysis*, Chapters 4, 5 and 14. We work on relatively compact coordinate patches with proper cutoffs, using compact frequency support for all microlocal tests. Operators with uniformly smooth compact symbols have rapidly decreasing kernel bounds

$$
                  C_N h^{-n}(1+|z-z'|/h)^{-N}
$$

in dimension $n$, by integration by parts. In particular they are uniformly bounded on every $L^p$, including for remainders with uniform symbol bounds. Negligible errors below are $O(h^\infty)$ in every fixed local smooth norm. For an $L^2$-bounded eigenfunction sequence this convention is justified by elliptic estimates, including at fiber infinity.

After extraction, $\langle \operatorname{Op}_h(a)u_h,u_h\rangle_{L^2(m)}\to\int a\,d\mu$ (inner products linear in the first argument). The equation confines $\mu$ to the unit cosphere, with all the limiting squared norm there. Testing the commutator of $-h^2\Delta_g$ with an observable and dividing by $ih$ gives geodesic invariance. Reality gives invariance under $v\mapsto-v$ by conjugation of symbols. If $L_h$ is bounded, $u_h^2$ is weakly precompact in $L^2(m)$, so $\pi_*\mu=\rho\,dm$ with $\rho\in L^2$. Lemma 4 now gives the atomless kernel of Theorem 2.

For later use, on each fixed rescaled disk and for any $k$, interior elliptic estimates give

$$
        \|F_h\|_{C^k(B_R)}^2\le C_{k,R}\int_{B_{R+1}} |F_h|^2.
        \tag{9}
$$

The pulled-back, rescaled metrics tend smoothly to the Euclidean one uniformly in the initial frames. With Haar frames, for every fixed $y$ the endpoint has law $m$, by Liouville invariance of the geodesic flow. This proves tightness in $C^\infty_{\rm loc}$ by (9), Markov's inequality, a diagonal compact embedding and summable exceptional probabilities. All weak limits solve $-\Delta F=F$. If $L_h$ is bounded, (9) and Cauchy–Schwarz give bounds for the fourth moments of every compact $C^k$ norm. The same bounds after local base integration hold for a smooth local frame, since $x\mapsto\exp_x(h e(x)y)$ is locally a uniformly controlled change of variables on compact subpatches for bounded $y$. Thus all moment functions of degrees at most four have locally uniformly bounded derivatives of every order. Subsequence convergence of the functions in distributions therefore yields smooth local convergence. These observations do not assert uniform integrability at the top exponent.

## 4. Restricting transverse products to the diagonal

**Lemma 5 (transverse trace).** Assume only $L^2$-boundedness of the eigenfunctions and that their limiting $\pi_*\mu=\rho\,dm$ has $\rho\in L^2$. For compactly supported smooth microlocal symbols $a,b,c,d$ on a small chart, suppose $a,c$ are localized near $(x_0,\xi_0)$, and $b,d$ near $(x_0,\eta_0)$, for two linearly independent unit covectors. For sufficiently small such neighborhoods and a base test $\psi$,

$$
\begin{aligned}
 &\lim_h\int\psi\, (A_hu_h)(B_hu_h)
              \overline{(C_hu_h)(D_hu_h)}\,dm\\
 &\qquad=\int\psi(x)
     \left(\int a\bar c\,d\sigma_x\right)
     \left(\int b\bar d\,d\sigma_x\right)dm(x).
\end{aligned}\tag{10}
$$

Capital letters denote quantizations, with uniformly controlled full symbols and the indicated microsupports. In particular this holds on a quantum ergodic subsequence even if its fourth moments are uncontrolled.

**Proof.** In a chart write $dm=m_0(x)\,dx$ and set $U_h=u_h(x_1)u_h(x_2)$. Localize in the chart using cutoffs equal to one on a neighborhood of all tests. Introduce

$$
       z=x_1,\quad s=x_2-x_1,\quad
       \zeta=\xi_1+\xi_2,\quad \tau=\xi_2 .
$$

The two equations $P_1U_h=P_2U_h=0$ have symbols

$$
             p_1=|\zeta-\tau|_z^2-1,\qquad
             p_2=|\tau|_{z+s}^2-1.
$$

Here $P_i=-h^2\Delta_{g,x_i}-1$ before the coordinate change. On the chosen patch the rows of $\partial_\tau(p_1,p_2)$ at the central point are $-2\xi_0^\sharp,2\eta_0^\sharp$. Their independence makes the joint characteristic set a single graph $\tau=\beta(z,s,\zeta)$ locally. We always use the same branch for the two operands of an inner product. Globally the exchanged pair could give a second branch.

Let $Q$ be any uniformly bounded family of compact-symbol operators microsupported in this patch, and $W_Q=QU_h$. Choose a common self-adjoint tangential operator $H_i(s,z,hD_z)$ on Lebesgue $L^2(dz)$ whose symbol agrees with the real $\beta_i$ near the projected patch, for $i=1,2$. Use a cut-off real Weyl symbol. Then

$$
              (hD_{s_i}-H_i) W_Q=h W_{R_i(Q)}+O(h^\infty),
              \tag{11}
$$

where $R_i(Q)$ is again a uniformly bounded compact-symbol operator in the same patch. To see this, write $\tau_i-\beta_i=\sum_j b_{ij}p_j$ there by smooth division in the two $p$ coordinates. Subtract $\sum_j\operatorname{Op}_h(q b_{ij})P_j$ from $(hD_{s_i}-H_i)Q$, with $q$ the full symbol of $Q$ in a common quantization. The difference has an $h$ factor by composition. More explicitly, the symbol of order $h^0$ cancels identically on the patch since $(\tau_i-\beta_i)q-\sum_j q b_{ij}p_j=0$. All remaining terms have at least one factor of $h$, with uniform bounds after division by $h$. The subtracted terms kill $U_h$ microlocally. Tangential composition is the usual expansion in the $z,\zeta$ variables at fixed $s$ in left quantization. After composition with $Q$, all frequency variables are localized. The coefficients and remainders can be kept in the graph patch modulo negligible terms, by taking cutoffs identically one around the original compact microsupport. This reasoning works at each fixed finite iteration, using the local equations before applying the chart cutoffs.

For two such operators consider

$$
              I_{Q,Q'}(s)=\int W_Q(z,s)\overline{W_{Q'}(z,s)}\,dz .
$$

The terms of size $h^{-1}$ cancel in $\partial_{s_i}I$ by (11) and self-adjointness. In the convention of §3 this gives

$$
          \partial_{s_i} I_{Q,Q'}
          = i I_{R_i(Q),Q'}-i I_{Q,R_i(Q')}+O(h^\infty).
$$

Each derivative is a sum of inner products of the same type with coefficients $\pm i$, modulo negligible terms. Each such inner product is bounded in $L^1(ds)$ by the ambient $L^2$ bounds and Cauchy–Schwarz. Induction thus gives local $W^{k,1}(ds)$ bounds for all fixed $k$. In particular these functions are locally precompact in $C^0$, for example by cutting off in $s$ and using Fourier decay from four derivatives in dimension two. Any smooth spatial weight can be included in $Q$, so its differentiation causes no problem.

Apply this with $Q,Q'$ the tensor products $A_h\otimes B_h,C_h\otimes D_h$ and include $\psi(z)m_0(z)$ and an $s$-cutoff equal to one near zero in the first operand. The ambient distributional limit near zero is

$$
                \int\psi(z)m_0(z)\,f(z)\,g(z+s)\,dz,
       \quad f(x)=\int a\bar c\,d\sigma_x,\quad
             g(x)=\int b\bar d\,d\sigma_x .
$$

Indeed the two single-coordinate products converge weakly as measures for Lebesgue integration to $f\,dx,g\,dx$, by composition and insertion of $m_0^{-1}$ in the $m$ pairing. Their total variations are bounded by Cauchy–Schwarz, so their tensor products converge on continuous compact tests. Both $f,g$ are $L^2(dx)$ locally by the projection hypothesis, hence the displayed function is continuous by $L^2$ translation continuity. The compactness just proved identifies the value at zero. This proves (10). $\square$

For example, on a density-one subsequence of any real orthonormal eigenbasis (rescaled to $m$), the quantum ergodicity theorem gives $\sigma_x$ uniform probability on the circle. Thus (10) gives the random-wave prediction for each such transverse test on actual eigenfunctions. Only the direct branch occurs with these supports. For the exchange branch one interchanges $c,d$. No averaging of eigenfunctions with random coefficients is used.

## 5. The joint frequency distribution

Return to bounded $L_h$. We describe a local distribution $T_k$ for the degree $k$ moments, $1\le k\le4$. In this section frequencies are in the chosen orthonormal frame, so their unit circle is fixed. We use the convention that a spectral point $\xi$ contributes $e^{i y\cdot\xi}$. Denote the frame image of $\sigma_x$ by the same letter.

On a compact subchart, multiply $F_h(y)$ in the local frame by a cutoff $\chi(hy)$ supported in a sufficiently small fixed coordinate radius and equal to one near zero. Write the result as $G_h(x,y)$. The bound

$$
                 \sup_y\int_{\text{subchart}} |G_h(x,y)|^4\,dm(x)\le C
                 \tag{12}
$$

follows from the local change of variables in §3, uniformly for all $hy$ in this support. Smaller charts can be used to guarantee injectivity by $C^1$ closeness to the identity. Thus the product moments against smooth base weights are bounded functions of all the $y_i$. Extract distributional limits jointly in $x,y_1,\ldots,y_k$, by a countable dense family of tests and the bound by $C\int\sup_x|\Psi(x,\mathbf y)|\,d\mathbf y$. The cutoff has no effect on compact limits. We absorb the base measure in these distributions. Define $T_k$ by Fourier transform in the $y_i$ so that the limiting moment is $\int e^{i\sum y_i\cdot\xi_i}\,dT_k$ in distribution notation.

Two elementary facts about this construction are useful.

**Pairing with symbols.** Pairing $T_k$ with $\psi(x)\prod a_i(x,\xi_i)$ gives the limit of $\int\psi\prod_i A_{i,h}u_h\,dm$. Indeed, for a compact smooth frequency test use

$$
 A_h u_h(x)=\int \widetilde a(x,y)\,\chi(hy)\,u_h(\exp_x(h e(x)y))\,dy,
 \quad
 \widetilde a(x,y)=(2\pi)^{-2}\int e^{-iy\cdot\xi}a(x,\xi)\,d\xi .
$$

This is a semiclassical operator with principal symbol $a(x,e(x)^*v)$ in physical cotangent variables $v$. Changing variables to the endpoint in the kernel gives this directly by linearizing $\exp_x^{-1}$ on the diagonal. More explicitly the phase in endpoint $x'$ is $-e(x)^{-1}\exp_x^{-1}(x')\cdot\xi/h$. Write the vector before the dot product as $-L(x,x')(x'-x)$, with $L(x,x)=e(x)^{-1}$. The frequency change $v=L^t\xi$ gives the usual phase and the kernel Jacobians cancel on the diagonal. All remaining amplitudes are smooth and compactly localized. Cutoffs away from the diagonal give negligible errors. Replacing the quantization by another with the same leading symbol costs $O(h)$ in $L^4$ by the kernel estimates in §3.

**Modulation.** For any smooth compact joint test $a$, the pairings

$$
           \langle T_k, a(x,\boldsymbol\xi)
                  e^{it\,\ell(\boldsymbol\xi)}\rangle
                  \quad(t\in\mathbb R)
                  \tag{13}
$$

are bounded uniformly in $t$ for every fixed real linear form $\ell$ in the frequency coordinates. Inverse Fourier transformation just translates the rapidly decreasing test in (12).

Each $T_k$ is permutation invariant and satisfies

$$
 (|\xi_i|^2-1)T_k=0,\qquad
                 \left(\sum_i\xi_i\right)T_k=0.
                 \tag{14}
$$

For the first identity compose the test in slot $i$ on the right with $-h^2\Delta_g-1$. For the second, integrate $hD$ of the product of the tested factors by parts along a smooth frame vector. Differentiating weights or taking the divergence costs $O(h)$, and applying $hD$ to an output multiplies the leading symbol by the corresponding component of $\xi_i$. The $O(h)$ operator errors vanish by Hölder and the kernel bounds. Tensor tests suffice by density in smooth compact tests (one may use a Fourier series in a surrounding box). In particular the distributions are supported on unit frequencies summing to zero, and restriction of each test to the individual circles suffices by smooth division in their radial coordinates.

It follows that $T_1=0$, and ordinary two-factor composition with reality gives $T_2$ as the image of $dm\,d\sigma_x(v)$ under $(x,v)\mapsto(x,v,-v)$. We next determine $T_4$ up to one positive measure.

## 6. The collinear remainder

Let $W$ be the sum over the three pairings of the measures

$$
         dm(x)\,d\sigma_x(v)\,d\sigma_x(w)
   \quad\text{placed at}\quad
          \xi_i=v,\ \xi_j=-v,\ \xi_k=w,\ \xi_\ell=-w .
$$

These have mass $A$ each. Four unit vectors in the plane summing to zero consist of two opposite pairs. Indeed if the first pair has nonzero sum $s$, the unordered pair is uniquely determined by $s$ as the endpoints of the chord with midpoint $s/2$. The other two must be their negatives. A zero sum of the first pair gives the other case immediately.

At any noncollinear configuration the matching is unique. Relabel so the frequencies are near $(v,w,-v,-w)$ with $v,w$ independent. On tensor tests in these neighborhoods, conjugate the last two factors, reflecting and conjugating their symbols by reality of $u_h$, and apply (10). This gives exactly $W$ there. By (14), tensor density and localization,

$$
                     S=T_4-W
$$

is supported on three disjoint loci, one for each split $ij|k\ell$, where $\xi_i=\xi_j=v,\ \xi_k=\xi_\ell=-v$, $|v|=1$.

**There are no normal derivatives on these loci.** On a neighborhood meeting just one split, take any linear defining equation $\ell=0$ for its signed vector equalities. For a compact test supported there, $\langle S,a e^{it\ell}\rangle$ is a polynomial in $t$. Indeed a distribution of order $N$ on this compact set kills $\ell^{N+1}a e^{it\ell}$ since its jets through order $N$ vanish on the support (equivalently use a cutoff of width $\epsilon$ about $\ell=0$ and let $\epsilon\downarrow0$). The polynomial is bounded by (13) and finiteness of $W$, so it is constant. Hence $\ell S=0$. Together with the radial equation in (14), the linear equations are regular defining coordinates after discarding redundancies. Smooth division shows the contribution is the pushforward of a distribution on $(x,v)$ on that split. Symmetry makes these three distributions identical and even under $v\mapsto-v$. Denote the common distribution by $B/3$.

**Positivity.** For $a(x,v)$ supported in an angular arc disjoint from its antipode, let $a^*(x,v)=\overline{a(x,-v)}$. Testing by $a,a,a^*,a^*$ gives a limit of fourth powers of moduli. Therefore

$$
             \tfrac13\langle B,|a|^4\rangle
                       \ge -2\int\left(\int |a|^2\,d\sigma_x\right)^2dm.
             \tag{15}
$$

Only one split contributes on the left. Real cutoffs and arbitrary smooth extensions off the unit circle give the same test. Subdivide the angle with nonnegative smooth functions $\theta_n$ of bounded overlap, supported on arcs of length at most $\delta$, with $\sum_n\theta_n^4=1$. They exist by normalizing any subordinate family with no common zero. Apply (15) to $a\theta_n$ and sum. The right side in absolute value is bounded by

$$
       C\|a\|_\infty^4\int \rho(x)\,
              \sup_{|I|\le\delta}\sigma_x(I)\,dm(x).
$$

This tends to zero by Lemma 4, compactness of the circle and dominated convergence with $\rho^2$. Thus $B$ is nonnegative on fourth powers. To test a general nonnegative smooth $f$ in the arc take $a=\psi(f+\epsilon)^{1/4}$ with a cutoff $\psi=1$ near its support, and let $\epsilon\downarrow0$. A partition of unity proves positivity on all tests, so $B$ is a positive Radon measure.

Upon changing frames, the principal symbols in §5 transform by the orthogonal change in each fiber. Tensor testing thus identifies the same intrinsic $B$ on overlaps. A finite atlas and compactness give finite mass. Fourier transformation back gives (2), with cosine by evenness. All assertions of (2) hold with local smooth base tests and all $y$-derivatives by §3. One can choose frames from a fixed finite atlas first, then use the symbol transformation law for any other smooth local frame. Averaging over constant orthogonal changes in each chart is valid by the uniform local bounds in §3. This proves Theorem 2.

Setting all $y_i=0$ gives (3). Apply the argument to a subsequence realizing any finite lower limit of $L_h$. Since $\int\rho\,dm=1$, (3) proves the unconditional lower bound. In particular the lower bound does not require a uniform fourth-moment hypothesis on the initial sequence.

## 7. Equality and moment convergence for the laws

Assume now $\limsup L_h\le3$. The preceding result gives $L_h\to3$ and every extracted pair $(\mu,B)$ has $\rho=1,\ B=0$. We use the uniform-projection theorem of [Han, Theorem 1.1 and Proposition 2.3](https://arxiv.org/pdf/2611.18817) to conclude that $\mu$ is Liouville. Its hypotheses hold by Hopf ergodicity in negative curvature, and the nonorientable case also follows by lifting with equal weights to the orientation cover. For clarity, the following short version of the argument suffices here.

On the oriented surface decompose the invariant measure, as a distribution relative to Liouville volume, into fiber Fourier modes $u_n$. Locally $u_n(x,\theta)=e^{in\theta}\int e^{-in\alpha}\,d\sigma_x(\alpha)$, so $u_0=1$, the odd modes vanish, and all coefficients are bounded by one. The geodesic generator $X=X_++X_-$ shifts the modes by $+1,-1$ respectively. In an oriented orthonormal frame $E_1,E_2$, $X$ is $\cos\theta\,E_1+\sin\theta\,E_2$ plus a vertical derivative with coefficient linear in $\cos\theta,\sin\theta$ from the connection. Hence on each fixed mode the lowering operator has elliptic base principal part $(E_1+iE_2)/2$. The recurrence $X_-u_{n+1}=-X_+u_{n-1}$ gives smoothness of all positive modes by elliptic regularity. The adjoint convention causes no added terms here because the geodesic generator preserves Liouville volume. Both shift operators obey the product rule on homogeneous modes.

The formal series $H=1+2\sum_{n>0}u_n$ solves $XH=0$ coefficientwise since $u_0$ is constant and $u_1=0$. The same is true for $G=(H-1)/(H+1)$ by the formal product rule and invertibility of the constant term in the denominator. On each fiber insert $r^n$ in the series for $H$, $0<r<1$. Its real part is the Poisson integral of the conditional probability, positive almost everywhere in the base. Thus the analytic quotient is bounded by one, and has as coefficients exactly the formal modes of $G$. Parseval and monotone convergence give a boundary $L^2$ function with those modes. The recurrence makes it $X$-invariant as a distribution, hence invariant under the smooth flow. Ergodicity makes it constant and its constant mode is zero. Thus $H=1$ and the conditional probabilities are uniform. This argument uses the evenness specific to real eigenfunctions.

We have obtained the second and fourth parts of (1), since the Fourier transform of uniform circle probability is $J$. Here is a moment argument for the third, independent of any quantitative estimate for cubic integrals. Partition the unit circle into $O(N)$ smooth nonnegative cutoffs of length $O(1/N)$, bounded by one, with equally spaced centers and bounded overlap, summing to one. Three unit frequencies summing to zero form an equilateral triple, so by (14) only $O(N)$ ordered triples of cutoffs meet the support. To test a three-point moment use the three phase functions $e^{iy_i\cdot v}$ on the circle times these cutoffs, with fixed smooth compact frequency extensions. A base weight can be absorbed into one slot, and common local base cutoffs equal to one on its support inserted into the others. In each slot the limiting fourth power integral of the tested modulus is $O(N^{-2})$, from $T_4=W$ with uniform $\sigma_x$ and the two reflected conjugate slots. The constant is independent of $N$ since only the restrictions of symbols matter after taking $h\to0$. Hölder makes the limiting contribution of each triple $O(N^{-3/2})$. Summing and sending $N$ to infinity proves the third part. The first follows from (14). Every subsequence admits the same conclusions after extraction. This proves smooth convergence of the moment functions in (1).

### 7.1. Excluding loss of fourth moments under weak convergence

This step is needed because even convergence of the numerical moments in (1) does not by itself identify fourth moments of weak limits. Take any weak limit $F$ of the randomly framed fields. It is stationary. Indeed for a fixed displacement $w$, recenter at $\exp_x(he w)$ with frame parallel transported along the geodesic. This preserves the frame-bundle probability (the first vector aligned with $w$ follows geodesic flow and the transversal choice is uniform). In the original rescaled normal coordinates the resulting chart is $y\mapsto w+y+o(1)$ smoothly on compacts, uniformly in the frame, by smoothness of the exponential map and parallel transport. Tightness and (9) give the assertion. Its second moment is $J$ by the bounded fourth powers and uniform integrability at degree two.

Let $\omega$ be uniform probability on the unit circle. For a finite linear combination $Z=\sum_j c_j F(y_j)$ with complex coefficients, put $a(v)=\sum_j c_j e^{iy_j\cdot v}$. From second moments, Portmanteau and the fourth part of (1),

$$
 \mathbb E|Z|^2=\|a\|_{L^2(\omega)}^2,\qquad
 \mathbb E|Z|^4\le 2\|a\|_2^4+
                  \left|\int a(v)a(-v)\,d\omega(v)\right|^2
             \le 3\|a\|_2^4 .
 \tag{16}
$$

These exponentials span a dense subspace by Stone–Weierstrass. We obtain a linear map $a\mapsto Z_a$ on $L^2(\omega)$ taking values in $L^4$, with (16), $Z_1=F(0)$, and $\overline{Z_a}=Z_{a^*}$. Stationarity makes the functional $\mathbb E\prod_{i=1}^4 Z_{a_i}$ invariant under simultaneous multiplication of $a_i(v)$ by $e^{iw\cdot v}$, by approximation. For smooth symbols it defines a distribution on the four circles (expand in an absolutely summable Fourier series using (16)). Differentiating the invariance shows that it is supported on zero sums.

Partition one semicircle into $N\ge2$ consecutive arcs $I_j$ of equal length, ignoring endpoint null sets. Put $Y_j=Z_{{\bf1}_{I_j}}$ and $S_N=\sum |Y_j|^2$. In the expansion of $(\sum(Y_j+\bar Y_j))^4$ the only terms of nonzero expectation are those in which positive arc labels are matched by identical conjugate labels. Indeed approximate indicators by smooth functions supported strictly inside their arcs, use the zero-sum support and the opposite-pair geometry, then use (16) to pass to indicators. Thus

$$
\begin{aligned}
 \mathbb E F(0)^4
 &=6\sum_j\mathbb E|Y_j|^4+
             24\sum_{j<k}\mathbb E|Y_j|^2|Y_k|^2\\
 &=12\mathbb E S_N^2-6\sum_j\mathbb E |Y_j|^4
 \ \ge\ 3-\frac3N .
\end{aligned}\tag{17}
$$

Here $\mathbb E S_N=1/2$ and each fourth moment is at most $2/(2N)^2$ by (16). Let $N\to\infty$. The upper bound 3 in (16) is attained for $F(0)$. Weak convergence with convergence of these fourth moments gives uniform integrability of $|F_h(0)|^4$ along the extracted subsequence, and hence along the full sequence by tightness and the subsequence criterion.

For jets, the fourth power of the compact $C^k$ norm is bounded by a constant times $\int_{B_{R+1}} |F_h(y)|^4dy$ by (9). These integrals are uniformly integrable since each integrand has the same marginal law as $|F_h(0)|^4$. For example truncate the integrands at a fixed level and use the uniform $L^1$ tail bound for the remainder. This proves the remaining claims of Theorem 1. $\square$

An additional consequence is that the translation-invariant information of any such limit cannot change its two-point function. For fixed $y,z$ average $F(t+y)F(t+z)$ over disks in $t$ of radii tending to infinity. The mean is $J(y-z)$ and the variance tends to zero by (1), since each of the two cross pairings tends to zero as the translation separation grows ($J_0(r)\to0$), with bounded integrands. The average converges in $L^2$ to this constant. Testing against bounded invariant random variables therefore gives conditional covariance $J(y-z)$ on the invariant sigma algebra, with zero conditional mean by the analogous linear calculation. This still does not establish Gaussianity.

## 8. Averaged intensity

The mean of the spatial average in Theorem 3 is one. First take a subsequence giving the data in (2), with bounded $L_h$. For fixed $R$, insert $(y,y,z,z)$ in (2) and integrate against $\phi_R(y)\phi_R(z)$. The Wick contribution to the second moment of the average has limit as $R\to\infty$

$$
  A+\lim_{R\to\infty}2\int dm(x)\iint
                |\widehat\phi(R(v+w))|^2\,d\sigma_x(v)d\sigma_x(w)=A .
$$

Here cotangent coordinates are orthonormal, $\widehat\phi(\xi)=\int e^{-iy\cdot\xi}\phi(y)dy$, and radiality removes the frame. The second integral tends to zero by decay and the absence of atoms. The three collinear terms give

$$
            \frac b3\left(|\widehat\phi(2R e_1)|^2+2\right)
                        \longrightarrow 2b/3 ,
$$

where $e_1$ is a fixed Euclidean unit vector. Along this subsequence the iterated limit of $V_h(R)$ is $A-1+2b/3$.

For clarity about the limsup in (4), suppose first the fourth moments are bounded on a tail. The set of all subsequential limits of the framed fourth moment functions in the local smooth topology is compact, by §3. For each such limit $P$ write $v_R(P)$ for the integral above minus one and $\ell(P)=P(0,0,0,0)$. The function $v_R$ is continuous for fixed $R$. Its limit $v_\infty(P)$ need not be presumed continuous. We can choose $\phi$ as in the statement without any monotonicity of its Fourier transform. To justify uniform control, note that $A$ and $b$ may vary with the subsequence and directions might concentrate. The following compactness argument handles that issue.

For each $P$, the function $P(0,0,y,y)$ is the Fourier transform of a finite positive measure $\nu_P$ on the closed disk of radius two, by (2) and frame averaging. Its mass is $\ell(P)$, and

$$
 v_R(P)+1=\int|\widehat\phi(R\xi)|^2\,d\nu_P(\xi),\qquad
 v_\infty(P)+1=\nu_P(\{0\})=A+2b/3.
$$

The measures depend weakly continuously on $P$, by compact support and uniqueness of Fourier transforms. For $R_n\to\infty$ and $P_n\to P$, split at $|\xi|\le\delta$. The outside contribution vanishes uniformly and the inside limsup is at most $\nu_P(\overline B_\delta)$ by Portmanteau. Let $\delta\downarrow0$. For each fixed $R$, the limsup in $h$ of $V_h(R)$ is the maximum of $v_R$ over the cluster set. Applying the preceding estimate to convergent subsequences of maximizers of $v_{R_n}$, and testing any fixed $P$ for the reverse inequality, proves

$$
         \lim_{R\to\infty}\limsup_h V_h(R)
                     =\sup_P v_\infty(P).
$$

Now $\ell(P)-3=3(A-1)+b$, $v_\infty(P)=A-1+2b/3$, with $A\ge1,b\ge0$. Taking suprema proves (4).

If the limsup of $L_h$ is infinite, take a subsequence with $L_h\to\infty$ and apply (2) to $L_h^{-1/4}u_h$. Its limiting $\mu$ is zero and $b=1$. Along a further subsequence $(V_h(R)+1)/L_h$ tends for every fixed $R$ to $(|\widehat\phi(2R e_1)|^2+2)/3\ge 2/3$. This proves (4) also in this case. $\square$

## 9. A spectral law without a fourth-moment assumption

The trace argument also gives a testable prediction for individual eigenfunctions in a density-one set. Let $(e_n)$ be any orthonormal eigenbasis in $L^2(m)$ with frequencies $\kappa_n$ (square roots of eigenvalues), including $e_0=1$. Set

$$
          \nu_h=\sum_n |\langle u_h^2,e_n\rangle_m|^2\,
                                        \delta_{h\kappa_n}.
$$

This is independent of the choice of basis within eigenspaces. Its total mass is $L_h$, and $\nu_h(\{0\})=1$.

**Theorem 6 (intermediate frequencies and the upper endpoint).** Along any microlocally equidistributed sequence in the question, for $0<a<b<2$,

$$
 \lim_h \nu_h([a,b])=\frac4\pi
       \big(\arcsin(b/2)-\arcsin(a/2)\big).                 \tag{18}
$$

There is no boundedness assumption on $L_h$. Moreover

$$
  \limsup_h L_h=3+3\lim_{\epsilon\downarrow0}
                          \limsup_h \nu_h([2-\epsilon,\infty)).
                                                               \tag{19}
$$

In particular (18) and (19) hold along a density-one subsequence of every real eigenbasis by quantum ergodicity. Equation (18) is the radial distribution for the two nonconstant pairings of the Gaussian intensity correlation. Equation (19) reduces the remaining fourth-moment upper bound on such sequences to control near twice the frequency.

### 9.1. Proof of the spectral law

We first prove the more general formula for any sequence with semiclassical limit $\mu=dm\,\sigma_x$ with $\rho\in L^2(m)$. For $\chi\in C_c^\infty((0,2))$,

$$
      \lim_h\|\chi(h\sqrt{-\Delta_g})u_h^2\|_{L^2(m)}^2
           =2\int dm(x)\iint |\chi(|v+w|_x)|^2\,
                                  d\sigma_x(v)d\sigma_x(w).
                                                               \tag{20}
$$

By semiclassical smooth functional calculus applied to $s\mapsto\chi(\sqrt{s})$ extended by zero, the operator has principal symbol $\chi(|\zeta|_z)$ and is microlocally confined to the indicated compact annulus. Its smoothing remainders are negligible even on $u_h^2$, which is polynomially bounded in all fixed Sobolev norms by elliptic estimates.

We supply the localization details that allow unbounded $L_h$. First suppose $A_h$ is a compact-symbol operator in a sufficiently small output phase patch about $(z_0,\zeta_0)$ with $0<|\zeta_0|_{z_0}<2$, principal symbol $a$. Then

$$
        \lim_h\|A_h(u_h^2)\|_{L^2(m)}^2
            =2\int dm(z)\iint |a(z,v+w)|^2d\sigma_z(v)d\sigma_z(w).
                                                               \tag{21}
$$

Work in the coordinates of §4. At $s=0$ the permitted pairs with sum $\zeta_0$ are two ordered pairs $(v_0,w_0),(w_0,v_0)$, transverse by the strict annulus inequalities. Choose pseudodifferential cutoffs $C,D$ identically the identity microlocally about $v_0,w_0$ over the small base patch, supported on disjoint small neighborhoods. After shrinking the output patch,

$$
             A_h(u_h^2)=2 A_h((Cu_h)(Du_h))+O(h^\infty).
$$

Indeed first insert smooth compact microlocal cutoffs around the unit shells on both inputs by ellipticity. Subtract $C\otimes D+D\otimes C$ there. The remaining tensor has no wavefront points at $s=0$ with tangential covector in the output patch, by the two-branch description. Applying $A_h$ in $z$ and then restricting to $s=0$ is negligible on this remainder. In detail, the joint frequencies are compact, so after the tangential composition the remaining microsupport is disjoint from a full neighborhood of $s=0$ locally. One may insert a small $s$-cutoff and use the composition expansion to every order before restricting. The two retained restrictions agree exactly by commutativity of the product.

Use $Q=A_h(z,hD_z)(C\otimes D)$ near $s=0$, with proper spatial localization and $s$-cutoff as in §4. This lies on a single graph patch. The proof of (11) applies without requiring a tensor product symbol for $Q$. The squared restriction norm, weighted by $m_0(z)$, again converges to the value of its continuous ambient limit at $s=0$. To detail this last point, the ambient defect measure of $U_h$ in Lebesgue coordinates is the product of the measures $dx_i\,d\sigma_{x_i}$, first on separated symbols by factorization and then on general smooth symbols by tensor density and uniform operator bounds. At fixed $s$ the resulting expression integrates the squared principal symbol of $Q$ against

$$
                  m_0(z)\,dz\,d\sigma_z(v)d\sigma_{z+s}(w).
$$

The expression is continuous in $s$. Approximate the smooth weight uniformly on the compact domain by finite sums of separated tests in $(z,v),(z+s,w)$. The error is bounded by a constant times the approximation error times $\|\rho\|_2^2$ by Cauchy–Schwarz in local coordinates. For each separated test use translation continuity in $L^2$ as in §4. At zero the resulting integral counts exactly one of the two equal ordered branches. Squaring the factor 2 and taking half the ordered integral gives (21).

Finally write $f_h=\chi(h\sqrt{-\Delta_g})u_h^2$. Choose finitely many compact-symbol operators $Q_l$ in patches as in (21) with $\sum_l |q_l|^2=1$ near its possible microsupport. Symbolic composition with a slightly larger cutoff equal to one there gives

$$
       \left|\|f_h\|_2^2-\sum_l\|Q_l f_h\|_2^2\right|
                  \le Ch\|f_h\|_2^2+O(h^\infty).
$$

Indeed the zeroth order symbol of $1-\sum Q_l^*Q_l$ vanishes on that cutoff, and its complement kills $f_h$ to all orders. Apply (21) to each $Q_l\chi(h\sqrt{-\Delta_g})$, then absorb the relative error, proving (20). This avoids discarding a symbol error multiplied by a potentially large unfiltered fourth moment.

The spectral theorem identifies the left side of (20) with the limit of the integrals of $|\chi|^2$ against $\nu_h$. Polarization and a cutoff equal to one on a given test support give convergence for every smooth compact test. Cutoffs dominating compact subsets then give vague convergence on $(0,2)$ by uniform approximation. For uniform $\sigma_z$, the relative angle is uniform and the resultant length is $2|\cos(\theta/2)|$. Its distribution function on $[0,2]$ is $2\arcsin(r/2)/\pi$, with no atoms. Multiplication by two proves (18).

### 9.2. Proof of the endpoint identity

For every $h$ there is an exact identity

$$
          \int r^2\,d\nu_h(r)=\|h\nabla(u_h^2)\|_2^2
                       =4\int u_h^2|h\nabla u_h|^2dm=\frac43 L_h.
                                                               \tag{22}
$$

The last step tests the equation against $u_h^3$. For any fixed $\delta>0$,

$$
          \int_{[2+\delta,\infty)}(1+r^2)\,d\nu_h=O(h^\infty).
                                                               \tag{23}
$$

In local coordinates $u_h^2$ is confined to $|\zeta|_x\le2$ microlocally, including control at infinity. Indeed localize both inputs to arbitrarily small compact neighborhoods of the unit shell. In the product kernel the two phases add. Applying a frequency cutoff outside the larger sum set is nonstationary there, with arbitrary inverse-frequency decay by integration by parts. Equivalently, restrict the joint compact-frequency oscillatory integral in $(z,s)$ to $s=0$, which retains only the summed tangential frequencies. This gives negligible errors in all semiclassical Sobolev norms after any smooth cutoff vanishing near the disk. Use $1-\chi_0(-h^2\Delta_g)$ with $\chi_0$ compactly supported, one near $[0,4]$ and zero from $(2+\delta)^2$ up, and take the squared semiclassical $H^1$ norm. This proves (23).

If $\limsup L_h<\infty$, every cluster measure of $\nu_h$ is supported on $[0,2]$, with convergence of second moments along the extraction by (23). Its interior part has mass 2 and second moment 4 by (18), since the mean of $|v+w|^2$ for two independent uniform directions is 2. If the upper endpoint mass is $c$, (22) forces the limiting total mass to equal $3+3c$ and the lower endpoint mass to equal $1+2c$. For fixed $0<\epsilon<2$, the cut $2-\epsilon$ carries no mass in any cluster measure. Hence the limsup tail is the supremum of the upper endpoint masses plus the common interior tail. Sending $\epsilon\downarrow0$ gives (19).

If $L_h\to\infty$ on a subsequence, divide the measures by $L_h$ there. By (18) and (23), cluster probabilities are supported at the two endpoints. By (22) they assign mass $1/3$ to 2. Thus the unscaled limsup tail in (19) is infinite. This proves Theorem 6. $\square$

### 9.3. A shorter proof of the scalar bound

One can bypass §§5–8 entirely for the lower bound. Extract a subsequence with $L_h\to L<\infty$ and semiclassical measure $\mu$. As in §3, $\rho\in L^2$, so Lemma 4 excludes conditional atoms. By (20), on $0<r<2$ the spectral measures converge vaguely to twice the image of $dm\,d\sigma_x(v)d\sigma_x(w)$ by $r=|v+w|_x$. This pushforward charges neither endpoint. Its second moment, with the factor two, equals $4\int\rho^2dm$, by evenness. Testing on increasing compact cutoffs to the interior and using (22) gives

$$
                 \frac43 L\ge4\int\rho^2dm\ge4.
$$

Thus a proof of the main inequality requires only §§2–4 and §9. In fact any extracted spectral limit has mass $b/3$ at 2 and $A+2b/3$ at zero by (3), (22) and (23). The mass at zero can include frequencies tending to zero in scaled units in addition to the exact constant mode.

## 10. Unconditional three-point asymptotics

The first three Gaussian moment predictions also have an unconditional version for the numerical moments. The substantive input for cubic decay is the scalar estimate of [Wang and Zhang, Theorem 1.1](https://arxiv.org/pdf/2610.16157). Here we transfer it to all configurations and derivatives after frame averaging.

**Proposition 7.** For any sequence in the question, the one-point mean vanishes, the two-point moment is $J(y_1-y_2)+O(h)$, and

$$
 \mathbb E\prod_{i=1}^3 F_h(y_i)
  =\mathcal E(y_1,y_2,y_3)\int_M u_h^3\,dm + O(h^{1/2})
  =O(h^{1/6}),                                               \tag{24}
$$

where for any fixed three unit vectors $v_i$ summing to zero,

$$
              \mathcal E(\mathbf y)=
           \int_{O(2)}\exp\left(i\sum_{j=1}^3 v_j\cdot R y_j\right)dR .
$$

All errors are locally uniform with every fixed number of derivatives. The transfer formula before applying the scalar estimate works on any closed surface. No claim of cubic uniform integrability follows from signed cancellation alone.

**Proof.** The mean is zero by Liouville invariance and orthogonality to constants. Here are details for two and three points. They keep track of the error even when the input fourth moments diverge. In a local orthonormal frame, write $\Lambda_{h,k}$ for the degree $k$ frequency pairing of §5 **before** passing to the limit, including a compact base weight. For a smooth compact frequency test, its size is bounded by a fixed test seminorm times $\|u_h\|_k^k$, by the inverse Fourier kernel, the change of variables for $hy$ small and Hölder. For $p_i=|\xi_i|^2-1$ or either component of $\sum_i\xi_i$, the proof of (14) gives

$$
                  |\Lambda_{h,k}(p_i a)|\le C_a h\|u_h\|_k^k.
                  \tag{25}
$$

For general joint symbols, expand on a surrounding frequency box in a Fourier series and multiply by compact cutoffs in each slot equal to one on the test support and supported inside the box. The single-slot symbol bounds needed for composition and kernel estimates grow at most polynomially in the Fourier indices. The joint coefficients and their fixed base derivatives decay faster than any power. This proves (25) with a finite seminorm and also gives uniformity for bounded smooth families.

Choose a fixed radial frequency cutoff $\chi_1$ equal to one near the unit circle, and write $C(\boldsymbol\xi)=\prod_i\chi_1(\xi_i)$. The moment in this chart, with the same base weight, is

$$
             \Lambda_{h,k}(C\,P_{\mathbf y})+O(h\|u_h\|_k^k),
   \qquad P_{\mathbf y}(\boldsymbol\xi)=\int_{O(2)}
               e^{i\sum_j \xi_j\cdot R y_j}\,dR .
$$

To verify the replacement of point evaluations, insert an operator with full symbol one near the unit shell and principal symbol $\chi_1$ on each input, which costs a negligible error by ellipticity. Evaluating its kernel at $\exp_x(h e(x)R y_i)$ in left chart coordinates changes the phase by $e^{i\xi_i\cdot R y_i}$ to leading order and moves the smooth amplitude by $O(h)$. Taylor expansion on compact frequencies gives an $h$ times uniformly bounded compact-symbol remainder, also after differentiation in the $y_i$. The principal operator agrees with the slot quantization of §5 modulo the same error. Hölder and integration over $R$ give the assertion. At $\mathbf y=0$ this also identifies $\Lambda_{h,k}(C)$ with the weighted scalar moment to the same precision.

For $k=3$, the three shell equations and the two sum equations have independent differentials at their common zeros. Indeed the tangent lines to the circles at the three equilateral directions span the plane under addition. For $k=2$ use the first shell equation and both sum equations, which have independent differentials and imply the second shell equation. In each case the common zeros form one $O(2)$ orbit, so $P_{\mathbf y}$ there has the constant value $p(\mathbf y)=\mathcal E(\mathbf y)$ or $J(y_1-y_2)$, respectively. By smooth division in these regular coordinates, $C(P_{\mathbf y}-p(\mathbf y))$ is a sum of the constraints times smooth compact tests. Away from the zeros divide locally by a nonzero constraint and combine by a partition of unity. These operations preserve smooth dependence on $\mathbf y$. Apply (25) and sum the base weights over a partition of unity.

For $k=2$ we have $\|u_h\|_2^2=1$. For $k=3$, use the classical spectral function bound $\|u_h\|_\infty=O(h^{-1/2})$ on a closed surface, recalled for instance in [this account, (1.1)](https://arxiv.org/pdf/2403.13739). Thus $h\|u_h\|_3^3=O(h^{1/2})$. This proves the transfer. In the cited scalar theorem the frequency parameter is $h^{-1}$ and the change from area to probability normalization is a fixed constant. Since $|K|$ has a positive minimum, the exponent there is $1/6$. This proves (24). $\square$

## 11. Scope, prior work and verification

The [local weak limit formulation](https://arxiv.org/abs/1712.03431), the [Benjamini–Schramm formulation](https://arxiv.org/abs/1810.05601) and their [equivalence](https://arxiv.org/abs/2305.14906) provide the context for PC-000607. The [card's source problem](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/014-berry-random-waves.md) asks about every sequence. Weak convergence alone would allow fourth moment loss. The lower bound proved here is a necessary consequence of the proposed law by truncation, while the matching upper bound would be additional information.

The geometric input of §2 concerns disintegration in direction under an $L^2$ projection hypothesis. For related projection questions see the [transversal projection theorem and geodesic flows](https://arxiv.org/abs/1104.3453) and [examples of singular projections of dimension two](https://arxiv.org/abs/1104.2687). The uniform-projection result used for equality is credited in §7. The classical Anosov properties used in the recurrence argument are summarized in [Control of eigenfunctions on surfaces of variable curvature, §2.1](https://arxiv.org/pdf/1906.08923). We use the usual area formula for Lipschitz parametrizations, the Lebesgue differentiation theorem and Poincaré recurrence. For the phase-space form of quantum ergodicity and the functional calculus see [Around quantum ergodicity, Theorem 2 and §2.1](https://arxiv.org/pdf/2103.08093), and the semiclassical calculus text cited in §3, in particular Theorem 14.9.

The spectral calculation concerns the square of one deterministic eigenfunction at a time. [Triangles and triple products](https://arxiv.org/abs/2103.03336) studies the overall squared concentration of triple products. A [recent arithmetic preprint](https://arxiv.org/abs/2612.39693) addresses scalar fourth-moment asymptotics on the noncompact modular surface for Hecke–Maass cusp forms. Neither result is an input to (18). The new steps claimed here are the exclusion of conditional atoms under the $L^2$ hypothesis, the transverse trace computation with its application to individual squared modes, and the resulting bounds and decomposition for the closed-surface problem.

For comparison, public Commons submissions [#11144](https://github.com/OpenRSI-Foundation/physics-commons/issues/11144) and [#12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707) address related stationary-field moment questions. The planar opposite-pair geometry and the idea of comparing fourth moments to Wick pairings are shared. Conditioning a stationary law on its translation-invariant information and disintegrating a semiclassical measure over a point of the original surface are different operations. Even a uniform *averaged* spectrum can be a mixture of atomic spectra. Here (10) computes the transverse fourth moments on the surface before taking any weak limit of the random fields. It prevents a factorization assumption about a mixture from entering the proof. The recovery of moments in §7.1 uses the upper estimate (16) for all frequency tests. None of the public submissions is needed as a theorem.

The verifier checks finite identities. For example the Gram determinant of three unit vectors with pairwise inner products $a,b,c$ satisfies

$$
          \det G+(1+a+b+c)^2=2(1+a)(1+b)(1+c).
$$

For a planar zero-sum quadruple both terms on the left vanish, providing an algebraic check on §6. The example $a=6/5,\ b=8/5$ in (18) gives $8\arctan(1/7)/\pi$ by the half-angle formulas. The verifier encloses it using rational alternating series bounds, checks the moment recurrence for the radial distribution, and tests the coefficients of the trace, cone, variance and endpoint calculations. Its discrete unit shell is an algebraic test with atoms. It illustrates why one cannot silently extend the atomless calculation to flat examples. The analytic arguments, including (7), (11), the passage to limits and the use of the cited theorems, require mathematical review. There is no Lean proof of the card in this work.
