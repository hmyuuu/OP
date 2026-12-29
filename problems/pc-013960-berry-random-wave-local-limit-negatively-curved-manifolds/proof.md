# A positive fourth-order test for Berry's local limit on surfaces

**Partial Result for [PC-013960](https://openrsi.foundation/openrsi-physics/commons/p/PC-013960/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Write $m=dV_g/V$, $V=\operatorname{area}(M)$, $h=\lambda_j^{-1/2}$, $u=u_j$,
$-h^2\Delta_g u=u$, $\int u^2dm=1$. We work with **individual real modes on closed connected surfaces**. The original question includes all dimensions $d\ge2$. No averaging over modes or fourth-moment hypothesis will be used in the estimates below. Write $P_h$ for the law of $F_h(y)=u(\exp_x(he y))$ with $x\sim m$ and $e$ a uniform orthonormal frame, and $B$ for the unit-variance Gaussian random plane wave law with covariance
$J(z)=\int_{S^1}\cos(v\cdot z)\,d\sigma(v)$, with $\sigma$ uniform probability.

Let $J_\perp$ be rotation by a right angle in either sense. Define
$$
 Q(F)=2|D^2F(0)J_\perp\nabla F(0)|^2,\qquad
 q_h(x)=2|(h^2\nabla_g^2u)^\sharp J_\perp (h\nabla_g u)|^2,\qquad
 Z_h=\int q_h\,dm .
 \tag{1}
$$
Normal coordinates give $Q(F_h)=q_h(x)$ exactly. This nonnegative observable vanishes on every single plane wave $a\cos(v\cdot y+b)$. Under $B$, the gradient is independent of the Hessian by parity, its covariance is $I/2$, and the mean squared Hilbert–Schmidt norm of the Hessian is $\int|v|^4d\sigma=1$. Thus $\int Q\,dB=1$. Also $B(Q=0)=0$, since the Hessian is almost surely nonzero (its trace is $-F(0)$), and a Gaussian gradient with a density avoids its rotated kernel.

**Theorem A.** On a strictly negatively curved surface, for each fixed smooth $a\ge0$ not identically zero, over all normalized real eigenfunctions,
$$
 0<\liminf_{h\to0}\int a q_h\,dm
 \ \le\ \limsup_{h\to0}\int a q_h\,dm<\infty .
 \tag{2}
$$
For any sequence of such modes the following conditions are equivalent.

1. The sequence is microlocally equidistributed, meaning its unique semiclassical measure is normalized Liouville measure $L$.
2. $q_h\,dm\Rightarrow m$.
3. For every smooth $a\ge0$, $\liminf\int a q_h\,dm\ge\int a\,dm$.

In particular the **single positive jet statistic** (1) has the Gaussian limit $Z_h\to1$ on a density-one subsequence of every eigenbasis, and along the full sequence of real joint eigenfunctions on the compact arithmetic surfaces under the one-good-prime hypothesis of [arXiv:1112.5311, Corollary 1.4](https://arxiv.org/pdf/1112.5311). The same conclusions with smooth base weights hold. The backward criterion uses all base tests. We do not assert that $Z_h\to1$ alone implies equidistribution.

**Theorem B.** In the same negative-curvature setting, for any sequence, the card's convergence is equivalent to convergence under a change in the sampling of the base point,
$$
 P_h\Rightarrow B
 \quad\Longleftrightarrow\quad
 \frac{Q\,P_h}{Z_h}\Rightarrow Q\,B .
 \tag{3}
$$
Both convergences are on $C^\infty_{\rm loc}(\mathbb R^2)$, with its usual Fréchet topology. The weighted probabilities are defined for all sufficiently small $h$ by (2). In the reverse direction no hypothesis on the normalizing constants is needed. One may even test just the finite-dimensional laws under the right-hand probabilities of
$$
 \big(Q(F), F(0)^2,\ (F(v_1/k)^2,F(v_2/k)^2)_{k\ge1}\big)
 \tag{4}
$$
for two fixed unit vectors whose angle divided by $\pi$ is irrational. In the forward direction the variables $Q(F_h)$ are uniformly integrable. Thus the assertion includes an unbounded fourth-order consequence of the proposed weak limit.

**Theorem C.** On any closed surface, let $M_h(\mathbf y)=\mathbb E\prod_{i=1}^4F_h(y_i)$, $L_h=\int u^4dm$, and put
$$
 C(\mathbf y)=\tfrac13\sum_{ij|k\ell}J(y_i+y_j-y_k-y_\ell),\qquad
 W(\mathbf y)=\sum_{ij|k\ell}J(y_i-y_j)J(y_k-y_\ell),
$$
where the three terms correspond to the unordered pairings. Then $M_h-C L_h$ is precompact in $C^\infty_{\rm loc}((\mathbb R^2)^4)$, with a unique limit for each fixed semiclassical measure, specified in (23) below. In particular on every microlocally equidistributed sequence
$$
 M_h(\mathbf y)=W(\mathbf y)+(L_h-3) C(\mathbf y)+o_{C^\infty_{\rm loc}}(1).
 \tag{5}
$$
This is an **absolute** error even if $L_h$ grows. A second positive example on these sequences is
$$
 \int a(x)\,(\det (h^2\nabla_g^2u)^\sharp)^2\,dm
       \ \longrightarrow\ \tfrac3{16}\int a\,dm .
 \tag{6}
$$
Here $a$ is any smooth base weight and the determinant is of the Hessian with one index raised. As in (2), on negatively curved surfaces the quantity in (6) is bounded above and bounded away from zero for each such nonzero nonnegative weight, without assuming equidistribution.

**Theorem D (four values for the weight).** Fix the directions in (4), put $t=v_1/6$ and $f_l=F(lt)$. Define
$$
 R(F)=f_1(f_3+f_1)-f_2(f_2+f_0),\qquad
 b_0=\mathbb E_B R^2,\qquad U(F)=R(F)^2/b_0 .
$$
Then $b_0>0$. Under negative curvature $\mathbb E_{P_h} U$ is bounded above and away from zero for all sufficiently high modes, and tends to one along every microlocally equidistributed sequence. Berry convergence is equivalent to convergence of the **intensity coordinates alone** in (4), in finite-dimensional law under
$$
                    U P_h/\mathbb E_{P_h}U \quad\text{to those under}\quad U B .
$$
The weight uses four signed values on the first line. No derivatives or separately supplied weight coordinates enter the distribution tests. One concrete choice is $v_1=(1,0)$ and $v_2=(3/5,4/5)$. If the angle were a rational multiple of $\pi$, its doubled cosine $6/5$ would be a rational algebraic integer, which is impossible.

The key mechanism is weak continuity of a determinant of stresses. This works even when the semiclassical measure projects to a singular measure. We identify the limit with weighted crossings of short geodesic segments. For Theorems B and D the mixed crossings of the Gaussian component with any residual energy are essential. For Theorem C, angular Fourier modes obey a covariant form of the same stress calculation.

## 2. Inputs and conventions

We take subsequences with semiclassical measure $\mu$ on $SM$, identifying vectors and covectors by $g$. Thus $\langle\operatorname{Op}_h(b)u,u\rangle_{L^2(m)}\to\int b\,d\mu$ for smooth compact frequency tests, with inner product linear in the first variable. The standard semiclassical calculus used here consists of local symbol composition through first order with remainder estimates, elliptic localization to the unit shell including at infinity, and extraction of defect measures. See *Semiclassical Analysis* (AMS Graduate Studies in Mathematics 138), Chapters 4, 5 and 14, and [arXiv:2103.08093, §§1.1–2](https://arxiv.org/pdf/2103.08093). The equation gives unit-shell support and full total mass by ellipticity. Testing the commutator with $-h^2\Delta_g$ gives invariance by unit geodesic flow $G^t$. Reality makes $\mu$ even under velocity reversal. On any microlocal test below, an operator with full symbol one on a fixed neighborhood of the shell can be inserted on a mode up to $O(h^\infty)$ in each fixed smooth norm, with chart cutoffs understood. Compact symbols with finitely many bounded derivatives have kernel bounds $C_N h^{-2}(1+d(x,x')/h)^{-N}$ for each required $N$ using sufficiently many derivatives. This follows by integrating by parts and also applies to scaled derivatives and symbol remainders.

We use the classical surface bounds
$$
 \|u\|_4\le C h^{-1/8},\qquad \int_{B(x,r)}u^2dm\le Cr\quad(h\le r\le1).
 \tag{7}
$$
See [arXiv:1011.0215, introduction](https://arxiv.org/abs/1011.0215) for the first and [arXiv:2412.17935, introduction](https://arxiv.org/abs/2412.17935) for the interior mass bound. These estimates carry over to the compact-symbol operators above, and thus to fixed scaled derivatives of eigenfunctions. For the ball bound one can apply weighted Cauchy–Schwarz to the kernel and integrate the resulting kernel against $|u|^2$, using dyadic enlarged balls and rapid decay. At $r<h$ the kernel bound and (7) give squared sup norm $O(h^{-1})$, hence mass $O(r^2/h)\le Cr$. In particular, products of two such outputs have uniformly bounded total variation as measures on compact sets, with variation $O(r)$ in every radius-$r$ disk. They have $L^2$ norm $O(h^{-1/4})$. Constants throughout these estimates can be taken polynomial in any indices on which the requisite symbol seminorms depend polynomially.

We use the following dynamical inputs in the indicated conclusions. The full-support theorem [arXiv:1906.08923, Theorem 3](https://arxiv.org/pdf/1906.08923) applies to every semiclassical measure on a closed negatively curved surface. Ergodicity of Liouville measure is the classical Hopf theorem. For the implication from a uniform spatial projection to Liouville measure we use [arXiv:2611.18817, Theorem 1.1](https://arxiv.org/pdf/2611.18817), with the orientation double cover and equal lift weights if necessary. This last input is a recent preprint. Quantum ergodicity [arXiv:2103.08093, Theorem 2](https://arxiv.org/pdf/2103.08093) and the arithmetic result cited above supply the two classes of equidistributed sequences.

## 3. Weak continuity of a planar determinant

We give the local lemma with the lower order terms required later. All products of complex components are bilinear, without conjugation. Set
$$
 \mathcal P(A,A')=\operatorname{tr} A\operatorname{tr} A'-A:A',
 \qquad \mathcal P(A,A)=2\det A
$$
for symmetric two by two matrices in flat coordinates.

Suppose smooth symmetric matrices $A$ in a sequence converge as measures locally, obey the disk variation bound $Cr$, and satisfy (summation over repeated indices)
$$
 b_j=\partial_i A_{ij}=\alpha_j f+C_i A_{ij}+R_j,\qquad f=\operatorname{tr} A,
 \qquad \|R\|_{L^2_{\rm loc}}=o(1).
 \tag{8}
$$
The coefficients are fixed and smooth. All matrix convergence here is weak against compactly supported continuous tests, entry by entry. For two such sequences with the **same** $\alpha$ and possibly different $C$, $\mathcal P(A,A')$ converges in distributions. The answer is also obtained by mollifying the two limiting measures in the chart at the same scale and taking the limit of their ordinary pairings. On each compact test the bounds are polynomial in the disk bounds, remainder bounds, and finitely many coefficient and test norms.

**Proof.** First consider the determinant, with a compact smooth cutoff $\chi$. Extend $S=\chi A$ by zero to a large flat square torus (take normalized flat measure in the next identity), let $s=\operatorname{tr}S$, $d=\operatorname{div}S$, and let $G=(-\Delta)^{-1}$ with zero constant mode. Then
$$
 \int\det S=\det\!\int S-\int s\, G\operatorname{div}d-\int d\cdot Gd .
 \tag{9}
$$
At a nonzero Fourier frequency take the first basis vector $n$ along that frequency. The opposite-frequency contribution, symmetrized, is the pairing of $S_{nn}$ with $s$ minus that of $S n$ with itself. Indeed $A_{11}\operatorname{tr} A-|A e_1|^2=\det A$ in real coordinates, with the bilinear polarization for distinct coefficients. The Fourier multipliers in (9) give these two terms with the displayed signs.

The kernel of $G$ is a multiple of $\log|x-y|$ plus a smooth function near the diagonal, by cutting off the planar fundamental solution. A family of bounded measures on this torus with the disk bound $Cr$ therefore has bounded $H^{-1}$ norms and all pairings through $G$ converge under weak convergence. The diagonal part within distance $\delta$ is $O(\delta(1+|\log\delta|))$ by summing dyadic annuli. These assertions for measures also follow by first regularizing, which preserves the disk estimates. In particular $d_j=\alpha_j s+E_i A_{ij}+\chi R_j$ with $E_i=\partial_i\chi+\chi C_i$ has this control up to an $o(1)$ error in $L^2$. Terms involving such errors in the last pairing of (9) vanish.

In the middle pairing write
$$
 \operatorname{div}d=\operatorname{div}(\alpha s)
       +(\partial_j E_i)A_{ij}+E_i b_i+\operatorname{div}(\chi R).
 \tag{10}
$$
Symmetry was used to obtain $b_i$. The middle two terms are covered by the logarithmic bound and (8). The last contributes $o(1)$ by $\|\nabla Gs\|_2\lesssim\|s\|_{H^{-1}}$. In the first, the odd kernel $\nabla G(x-y)$ can be multiplied by $(\alpha(y)-\alpha(x))/2$ instead of $\alpha(y)$ by interchanging $x,y$. This is a bounded kernel continuous off the diagonal, sufficient by the disk bound. This proves the assertion for weights $\chi^2$, hence for general test weights by polarization of cutoffs.

For the mixed pairing use the determinant of $A+A'$. In (10) one has the same $\alpha$ acting on the summed trace, and a sum of the two $E$ terms differentiated separately. Everything just proved applies. Finally the limiting measures satisfy (8) with $R=0$ in distributions. Convolution with a nonnegative smooth unit-integral kernel supported at scale $\epsilon$ incurs only commutators with smooth coefficients in (8), bounded by $O(\epsilon)$ times the corresponding smoothed variations. Their $L^2$ norms are $O(\epsilon^{1/2})$ because smoothed variations are bounded in $L^1$ and $O(1/\epsilon)$ in $L^\infty$. Work inside the original chart. Thus (9)–(10) give the same limit for these regularizations. The estimates also give the stated polynomial dependence. $\square$

## 4. Stresses and the crossing measure

For a finite geodesic-flow invariant positive measure $\mu$ on $SM$, we need a measure $\Pi_\mu$ on ordered pairs $(x,v,w)$ of unit vectors at a common point. Fix a smooth nonnegative time density $\kappa$ of integral one, positive near zero and supported in $(-\tau,\tau)$ for $2\tau$ much smaller than the injectivity radius. Take two initial data $z,z'$ with measure $\mu\otimes\mu$. Write $\gamma_z(t)=\pi G^t z$. At a transverse crossing $\gamma_z(t)=\gamma_{z'}(s)=x$ with velocities $v,w$, put weight
$$
               V\,\kappa(t)\kappa(s)\,|v\wedge_g w|
 \tag{11}
$$
at $(x,v,w)$ and integrate over the initial data. Tangencies give zero. Two short segments have at most one transverse crossing, by uniqueness of the short minimizing geodesic between any two common points. This defines a finite measure. For even $\mu$ it is even in the two velocities separately, by using even $\kappa$ or by the independence of $\kappa$ proved next.

Use oriented isothermal coordinates $g=\lambda(dx_1^2+dx_2^2)$, $\lambda=e^{2\omega}$, locally even on a nonorientable surface. Suppose contravariant symmetric stresses $T_h$ obey the disk and weak bounds of §3 and, on this patch,
$$
 \nabla_i T_h^{ij}+c_i T_h^{ij}=o_{L^2}(1),\qquad
 T_h\,dm\rightharpoonup \int v\otimes v\,p(x,v)\,d\mu(x,v)
 \tag{12}
$$
where the latter expression denotes pushforward under $(x,v)\mapsto x$ and is tested against base functions, $p$ smooth and $c$ a fixed smooth one-form. Write $\mathcal P_g$ using the metric for both traces and contractions. For another such sequence with $p',c'$ and the same $\mu$, we claim
$$
 \lim_h\int a\,\mathcal P_g(T_h,T'_h)\,dm
       =\int a(x)p(x,v)p'(x,w)\,d\Pi_\mu .
 \tag{13}
$$

Indeed $A=\lambda^2 T_h$ in coordinate components satisfies (8) with $\alpha_j=\partial_j\omega$ and $C_i=-c_i$. The Christoffel terms in $\nabla_i T^{ij}$ are $4\omega_i T^{ij}-\omega_j\operatorname{tr}_{\rm flat}T$. Moreover
$$
 \mathcal P_g(T_h,T'_h)\,dm=\frac{1}{V\lambda}\mathcal P(A,A')\,dx,\qquad
 A\,dx\rightharpoonup V\lambda\int vv^{\mathsf T} p\,d\mu.
$$
By §3 it suffices to evaluate this last pair of matrix measures after convolution. In fact the convolution calculation below applies to any invariant $\mu$ and arbitrary smooth $p,p'$ even without the divergence hypotheses.

Take $a$ smooth and supported strictly inside the chart, and extend the matrix measures by zero outside a slightly larger subpatch for convolution. By invariance we may insert independent time averages with density $\kappa$ on each factor. With a compactly supported smooth mollifier $\eta_\epsilon$, the pairing for each pair of arcs is the integral in $x,t,s$ with mollifier factors
$\eta_\epsilon(x-\gamma_z(t))\eta_\epsilon(x-\gamma_{z'}(s))$
and matrix pairing $\mathcal P(vv^{\mathsf T},ww^{\mathsf T})=(\det[v,w])^2$ in coordinates. The remaining weight is
$$
 V a(x)\frac{\lambda(\gamma_z(t))\lambda(\gamma_{z'}(s))}{\lambda(x)}
 \,\kappa(t)\kappa(s)\,p(G^t z)p'(G^s z').
$$
At a transverse intersection, changing $(t,s)$ to $\gamma_z(t)-\gamma_{z'}(s)$ gives the reciprocal absolute determinant. The two mollifiers have joint mass one in the new difference and the offset $x-\gamma_z(t)$. The resulting weight is precisely (11) times $a p p'$, since $\lambda|\det[v,w]|=|v\wedge_g w|$ at the crossing.

Here is a domination argument including near tangencies. Use short chart pieces, with smooth partitions in initial data and time as needed. For every nearby pair of short arcs one can take a common horizontal axis with both absolute horizontal speeds bounded below, by bisecting the unoriented directions. Compactness, bounded acceleration, and subdivision allow a uniform finite number of pieces. Parameterize the two graphs by horizontal coordinates $l,l'$ with heights $b(l),d(l')$, having bounded first and second derivatives. Use slightly enlarged domains for the graphs. After integrating $x$, the kernel is bounded by $C\epsilon^{-2}$, supported where $|l-l'|\le C\epsilon$ and $|D(l)|\le C'\epsilon$ for $D=b-d$. The squared determinant is bounded by $C(|D'(l)|^2+\epsilon^2)$. Now
$$
 \int_{|D|\le C'\epsilon}|D'|^2\,dl\le C''\epsilon
$$
by integrating the derivative of $D$ clipped at $\pm C'\epsilon$ against $D'$ and using bounded $D',D''$ (one can clip at twice the threshold). Thus the full pair integral is uniformly bounded. Tangent arcs coincide as unoriented geodesics locally, so in that region the squared determinant is $O(\epsilon^2)$ and the integral tends to zero. Away from intersection points the integrand eventually vanishes on compact pieces. This proves (13) by dominated convergence. The convolution limit also proves independence of the time density, since products of smooth tests in the two velocities with base cutoffs determine the measure. In particular the time support may be shrunk separately in each application.

For later use define $\Pi_{\mu,\nu}$ by using $\mu\otimes\nu$ in (11). If one measure is Liouville, its matrix measure with $p=1$ is smooth with tensor $g^{-1}/2$ relative to $m$. The same convolution computation, now with one smooth argument, yields
$$
 2\Pi_{L,\nu}(1)=2\Pi_{\nu,L}(1)=\nu(SM),
 \qquad d\Pi_L=dm(x)\,d\sigma_x(v)d\sigma_x(w)\,|v\wedge_g w|^2 .
 \tag{14}
$$
Here $\sigma_x$ denotes uniform probability. The latter identity follows by testing the product of two smooth weighted Liouville tensors. In particular $2\Pi_L(1)=1$. If $\mu$ has full support, $\Pi_\mu$ gives positive mass to transverse crossings in every open base patch. Choose two initial arcs crossing there at time zero with independent velocities. The crossing persists on a product of open neighborhoods by the implicit function theorem.

The ordinary contravariant stress is
$$
 T_h=h^2\nabla u\otimes\nabla u+\tfrac12(u^2-|h\nabla u|^2)g^{-1}.
$$
It has zero divergence by the eigenfunction equation. Its trace is $u^2$, and $4\det_g T_h=u^4-|h\nabla u|^4$, where $\det_g$ is the determinant after lowering one index. It satisfies (12) with $c=0,p=1$ by the two-slot symbol calculus and (7). Consequently
$$
 \int a(u^4-|h\nabla u|^4)\,dm\longrightarrow 2\int a\,d\Pi_\mu .
 \tag{15}
$$
This is initially a distributional statement against smooth weights, since the integrand can have both signs.

## 5. Four-frequency division and the positive statistic

We describe precisely the symbol substitution used here and in §8. Choose a smooth local orthonormal frame and write frequency components in this frame, identifying the unit circle with a fixed $S^1$. Use a compact shell cutoff in each of four slots equal to one near that circle. For a smooth joint symbol $A(x;\xi_1,\ldots,\xi_4)$ supported over a compact subchart, write $\Lambda_h(A)$ for its pairing with four copies of $u$ at the same output point, integrated against $m$. On a product symbol this means multiplying the four left-quantized outputs. Equivalently, in the four kernels use the joint symbol at the common output $x$ with separate input variables. Base weights can be included in $A$. Symmetrization in the four slots does not change the answer.

Kernel bounds and Hölder give $|\Lambda_h(A)|\le C_A\|u\|_4^4$. A factor $|\xi_i|^2-1$ or either component of $\sum_i\xi_i$ in a test improves this to $O_A(h\|u\|_4^4)=O_A(h^{1/2})$. For the first, compose on the right in that slot with $-h^2\Delta-1$. This annihilates the input, leaving only the compact-symbol composition remainder with a factor $h$. For the second, integrate a scaled frame derivative of the product by parts. Its principal action on slot $j$ multiplies the symbol by the corresponding component of $\mathrm i\xi_j$, and derivatives of weights, volume and symbols cost $O(h)$. These assertions extend from products to general smooth joint symbols by Fourier series on a larger frequency box with single-slot cutoffs. The coefficients and their fixed base derivatives decay faster than any polynomial in the indices, while each operator bound used grows only polynomially. Only finite symbol seminorms are needed. Changing an extension away from the shell costs negligible errors by elliptic localization, using a partition according to the off-shell slot.

In fact **any** smooth test vanishing on
$$
 \mathcal R=\{|\xi_i|=1,\ \sum_i\xi_i=0\}
$$
has pairing $O_A(h^{1/2})$. Four such vectors are two antipodal pairs, since a nonzero pair sum determines both unordered endpoints of a chord and the opposite sum determines their negatives. First divide off the four radial equations by regular coordinates. On the four circles the sum map is regular at noncollinear solutions, and ordinary smooth division applies there. At a collinear solution reorder and write the four vectors as
$$
 e^{i(\theta+s)},\ e^{i(\theta-s)},\quad
 -e^{i(\theta'+t)},\ -e^{i(\theta'-t)} .
$$
The sum equations locally generate the ideal $(\theta'-\theta,\,s^2-t^2)$, by taking real and imaginary parts after rotation by $-\theta$, using $\cos t\ne0$ and factoring $\cos s-\cos t$. A smooth function vanishing on their common zeros first reduces modulo $\theta'-\theta$ to one vanishing on both $s=t$ and $s=-t$. Divide by $s-t$, then by $s+t$ since the first quotient vanishes on the second line by continuity. This proves the claim, also with smooth parameters and uniform seminorms on compact parameter sets, by a finite partition of unity. Away from the zero set one divides by a nonzero constraint.

For ordinary scaled jets the slot symbols are the corresponding polynomials in $i\xi$, up to $O(h)$ operator errors after shell cutoff. This also works for rescaled field evaluations at bounded $y$, with symbol $\exp(i y\cdot \xi)$. Indeed insert the shell cutoff operator and evaluate its kernel at $\exp_x(he y)$. Taylor expansion in chart coordinates changes the phase by $y\cdot\xi+O(h)$ and changes smooth amplitudes by $O(h)$, with bounded compact-symbol seminorms after factoring out $h$ from the error. This holds after any fixed number of $y$ derivatives. For two slots the same kernel argument has error $O(h)$ after integration by Cauchy–Schwarz. All resulting integrated errors are $O(h^{1/2})$ by (7).

Evaluate symmetrized symbols on $(v,-v,w,-w)$ and put $s_0=|v\wedge w|^2=1-(v\cdot w)^2$. The symbol of $u^4-|h\nabla u|^4$ there is
$$
 1-\tfrac13(1+2(v\cdot w)^2)=\tfrac23s_0 .
$$
That of $2|H J_\perp p|^2$ with $H$ the scaled Hessian and $p$ the scaled gradient is also $2s_0/3$. Indeed choose the two gradient slots among six pairs, averaging the two ways to match them with the Hessian slots. For either antipodal choice the gradient pair contracts with the two Hessians to give $s_0$ before the factor two. For the four other choices, changing the sign of just one of the two directions assigned to a gradient, exchanging it with its opposite Hessian slot, cancels the contributions because Hessians are even. Thus smooth division proves
$$
 \int a q_h\,dm=\int a(u^4-|h\nabla u|^4)\,dm+O_a(h^{1/2}).
 \tag{16}
$$
By (15) and positivity, on **every** subsequence with semiclassical limit $\mu$,
$$
                 q_h\,dm\Rightarrow D_\mu:=2\pi_{x*}\Pi_\mu .
 \tag{17}
$$
Convergence for continuous weights follows by the bound for weight one. Full support and compactness by extraction give (2). Indeed any sequence contradicting either bound has a further subsequence with a finite, strictly positive limit for that weight. Equidistribution gives $D_L=m$ by (14).

## 6. Local lower bounds force equidistribution

Write $\pi_*\mu=\rho\,m+\nu_s$ with $\nu_s\perp m$. In a smooth local frame write the part of $\mu$ above the absolutely continuous component as $dm(x)\,\tau_x(dv)$, with $\tau_x(S^1)=\rho(x)$. No integrability beyond $L^1$ is assumed. At $m$-almost every point we have
$$
 \frac{d(D_\mu)_{\rm ac}}{dm}(x)
  =2\iint |v\wedge w|^2\,d\tau_x(v)d\tau_x(w)
  =4\det\!\left(\int vv^{\mathsf T}\,d\tau_x(v)\right)
  \le \rho(x)^2 .
 \tag{18}
$$

For completeness we justify the density identity, since multiplying singular projections directly could give a false conclusion. Choose a differentiation point $x_0$ for $D_\mu$, the base marginal and all angular integrals of $\mu$ against a countable uniformly dense family of continuous fiber tests. Take coordinates orthonormal at $x_0$ with origin there. Under base dilation by $1/r$, in the smooth frame, the measures $r^{-2}\mu$ so pushed forward converge vaguely to $V^{-1}dX\,\tau_{x_0}(dv)$. This follows from differentiation of the absolutely continuous densities and zero derivative of the singular variations, first on products and then by uniform approximation on compact sets. The same reasoning applies to the base measure $D_\mu$.

Test $r^{-2}D_\mu$ against $\phi(x/r)$ with continuous compactly supported $\phi$. In (11) we are free to take time density $r^{-1}\kappa(t/r)$, so only initial points in a fixed compact set of the dilated coordinates enter. The two time densities and $r^{-2}$ outside precisely supply the $r^{-4}$ for the product of the dilated initial measures. The dilated arcs in time $t/r$ converge in $C^1$ to unit-speed Euclidean lines, locally uniformly in initial data by the geodesic equation. The resulting crossing test converges uniformly on that compact set. In detail, for convergent initial data, a transverse crossing with nonzero weight persists with convergent times, by the implicit function theorem. Any sequence of crossings with nonvanishing weight has a subsequence converging to such a crossing, since the time weights die at the boundary and the sine factor dies at tangency. This also gives continuity at coincident lines. This sequential argument on compact sets proves the required uniform convergence. Thus one can pass to the product limit. For nonparallel directions, change initial positions $(X,Y)$ to intersection point $U$ and times $t,s$ by $X=U-tv,\ Y=U-sw$. The Jacobian is $|v\wedge w|$. Parallel pairs contribute zero even if charged. The result is
$$
 \frac{2}{V}\int\phi(U)\,dU\iint|v\wedge w|^2\,d\tau_{x_0}(v)d\tau_{x_0}(w).
$$
This proves the first equality of (18). The other statements follow by expanding the determinant of a sum of rank-one matrices and using nonnegative eigenvalues.

Under condition 3 of Theorem A, (17) gives $D_\mu\ge m$ for every extracted $\mu$. Thus $\rho\ge1$ almost everywhere. Its integral is at most one, so $\rho=1$ and $\nu_s=0$. The uniform-projection theorem in §2 gives $\mu=L$. This proves Theorem A. In fact if $D_\mu\ge(1-\delta)m$ for $0\le\delta\le1$, then
$\sup_E|\pi_*\mu(E)-m(E)|\le 1-\sqrt{1-\delta}$,
by the common part $\sqrt{1-\delta}\,m$ of the two probabilities.

## 7. The normalized change of sampling

### 7.1. A Gaussian component of a field law gives a Liouville component

Take a joint subsequence with semiclassical measure $\mu$ and limiting field law $P$. We show that
$$
             P\ge c B \quad\Longrightarrow\quad \mu\ge cL
             \qquad(0\le c\le1).
 \tag{19}
$$
Here inequalities mean domination of measures. We include the arguments for extraction and localization to handle possible loss of moments.

Record the frame and base point $z=(x,e)$ as well as the field. The marginal on frames is the smooth probability $\beta$ prescribed by the card. For every fixed $y$, the endpoint $\exp_x(he y)$ has law $m$ by geodesic invariance of Liouville volume. Interior elliptic estimates in the rescaled normal coordinates give, for each fixed $R,k$ and sufficiently small $h$,
$$
 \|F_h\|_{C^k(B_R)}^2\le C_{R,k}\int_{B_{R+1}} |F_h(y)|^2\,dy .
$$
The rescaled metric tends smoothly and uniformly on fixed balls to the Euclidean metric. Taking expectations and using compact embeddings, Markov's inequality and summable exceptional probabilities gives tightness in the smooth local topology. Every limit solves $-\Delta F=F$ almost surely. Extract the joint limit $\mathcal J$ with field marginal $P$.

This joint limit is invariant under $(z,F)\mapsto(z,F(\cdot+b))$ for each $b$. Indeed replace the frame by its parallel transport along the displacement $he b$ from its base. This near-identity smooth diffeomorphism of the frame bundle, given by a fixed-time horizontal flow, changes the smooth probability density by $O_b(h)$ in total variation. In the old scaled coordinates the new evaluation map is $y\mapsto b+y+O(h)$ in every fixed compact smooth norm by Taylor expansion of the geodesic and transport equations. The error after applying $F_h$ tends to zero in probability by tightness on slightly larger balls. These two facts give the joint invariance on taking the limit. More explicitly, the joint pairs obtained by changing the initial frame have laws at total variation distance $O_b(h)$ from the original joint laws, whereas keeping the old frame and translating the field gives pairs at distance tending to zero in probability from the changed pairs in the product topology.

Let $c_*$ be the mass of the part of $P$ absolutely continuous with respect to $B$. By stationarity, uniqueness of Lebesgue decomposition and ergodicity of $B$, this part is $c_* B$ with $c_*\ge c$. The invoked ergodicity follows, for example, from decay of the circle covariance at infinity, which gives mixing on Gaussian cylinder functions and hence ergodicity by density. See also [arXiv:2305.14906, §2](https://arxiv.org/pdf/2305.14906). For every frame Borel set $E$, the field submeasure $\mathcal J(E,\cdot)$ is invariant and dominated by $P$. Restrict outside a common $B$-null carrier of the singular part of $P$. Its absolutely continuous part is likewise a constant times $B$, with the constant a measure of $E$ dominated by $\beta(E)$. It follows by equality on rectangles for this restriction that
$$
                   \mathcal J\ \ge\ b(z)\,\beta(dz) B(dF),
       \qquad 0\le b\le1,\qquad \int b\,d\beta=c_* .
$$
This avoids any assumption of absolute continuity of individual conditional laws.

For a smooth compact frequency symbol $a(x,v)$ supported over a subchart, take the squared modulus of the continuous field functional
$$
 \int \widetilde a(z,y)\chi(y/R)F(y)\,dy,\qquad
 \widetilde a(z,y)=(2\pi)^{-2}\int e^{-iy\cdot\xi}a(x,e\xi)\,d\xi ,
$$
with tangent and cotangent identified and a smooth radial cutoff $\chi$ supported on the radius-two ball, identically one on the unit ball. We use a fixed $R$ first. Its prelimit expectations converge to the integral against $\mu$ and fiber Haar measure of the squared symbol
$\left|\int \widetilde a(z,y)\chi(y/R)e^{iy\cdot e^{-1}v}\,dy\right|^2$
by the two-slot calculus of §5, locally writing frames as rotations or reflections of a smooth frame. On the limit side use the lower bound on $\mathcal J$ and the Gaussian covariance. Let $R\to\infty$ using rapid kernel decay on both symbol integrals. Portmanteau gives
$$
 \int |a|^2\,d\mu\ge \int |a(x,v)|^2\,\overline b(x)\,dL(x,v),
 \qquad \overline b(x)=\int b(x,e)\,de .
$$
Smooth squares suffice by approximation. The density of the absolutely continuous part of $\mu$ relative to $L$ is invariant, hence constant by ergodicity. It dominates $\overline b$ and so is at least $c_*$. This proves (19). This argument is also valid for laws symmetrized by an independent random global sign, since their quadratic data are unchanged.

### 7.2. Proof of (3)

If $P_h\Rightarrow B$, (19) implies equidistribution on every extraction. Theorem A gives $Z_h\to1=\int Q\,dB$. By continuity and nonnegativity of $Q$, equality of the limiting means gives uniform integrability, as one sees by truncating $Q$ at a constant and then sending the constant to infinity. This proves forward convergence.

Conversely assume convergence on the right of (3). Take an arbitrary joint extraction as in §7.1. Then by (2) and (17), $Z_h\to z_0=2\Pi_\mu(1)\in(0,\infty)$. The weighted probabilities are tight, so their $Q$-marginals are tight. Hence
$$
 \lim_{K\to\infty}\limsup_h \int_{\{Q>K\}}Q\,dP_h=0 .
$$
It follows that $QP=z_0 QB$. Dividing on $\{Q>0\}$ gives $P\ge z_0 B$ because $B(Q=0)=0$. Thus $z_0\le1$ and (19) gives $\mu=z_0 L+\nu$ with $\nu\ge0$ invariant and $\nu(SM)=1-z_0$. Bilinearity of the crossing integral and (14) force
$$
 z_0=2\Pi_\mu(1)=z_0^2+2z_0(1-z_0)+2\Pi_\nu(1)\ \ge\ 2z_0-z_0^2 .
 \tag{20}
$$
For $0<z_0\le1$ this implies $z_0=1$ and $P=B$. The mixed terms rule out an undetected component on $\{Q=0\}$. Tightness and uniqueness on all extractions prove (3).

### 7.3. The two lines

Suppose only the finite-dimensional convergences in (4) hold. Including $Q$ gives tightness of that marginal under the weighted laws, hence the same uniform integrability, since $Z_h$ is bounded. On any extraction with ordinary limit $P$, the weighted limit is now $QP/z_0$ by truncation. Its data (4) have the same law as those under $QB$ by uniqueness on a countable product. In particular $F(0)\ne0$ almost surely under both weighted limits, since $QB\ll B$.

On the closed space of real solutions of $-\Delta F=F$ the intensity samples determine $F$ up to sign when $F(0)\ne0$. Choose positive sign at zero. Along each line real analyticity and the accumulating samples imply equality near zero for any two solutions with the same samples. If their difference is nonzero, its first nonzero homogeneous Taylor term is harmonic by the equation. A homogeneous harmonic of degree $n\ge1$ in two variables has angular factor $a\cos(n\theta)+b\sin(n\theta)$. Vanishing on the two irrationally separated lines is impossible for such a nonzero term. Analytic continuation proves uniqueness. The inverse on the positive-at-zero solutions is Borel by the injective Borel map theorem for standard Borel spaces (Lusin–Souslin). Thus the sign-symmetrized weighted limit equals $QB$, which itself is sign symmetric. Apply the argument of §7.2 to the symmetrized ordinary limit, using the last sentence of §7.1. It gives $(P+(-1)_*P)/2=B$. Both measures on the left are stationary and $B$ is ergodic, so $P=B$. The converse follows from the continuous mapping theorem. This finishes Theorem B.

## 8. Four-point correlations up to one scalar

This section extends the determinant calculation to smooth angular tests. It is independent of the uniform-projection theorem and of §7.

### 8.1. Angularly filtered stresses

Work on a relatively compact oriented subchart with orthonormal frame $(E_1,E_2)$, connection $\nabla E_1=\gamma E_2$, $\nabla E_2=-\gamma E_1$. Put $a_n(v)=e^{in\theta(v)}$ in this frame for even integers $n$. Extend to nonzero frequencies by homogeneity with a smooth radial cutoff equal to one near the unit shell and supported in a fixed annulus. Take $U_n=\operatorname{Op}_h(a_n)u$, base cutoffs identically one on a neighborhood of all tests. Locally use the line connection $D=d+in\gamma$ and its rough Laplacian $\Delta_D$ (metric trace of the second covariant derivative). Then
$$
                    (-h^2\Delta_D-1)U_n=h^2 R_n ,
$$
where $R_n$ has the compact-symbol operator bounds in §2 locally, modulo negligible errors. To check the order, put $p=|\xi|_g^2$ and compute $(-h^2\Delta_D)\operatorname{Op}_h(a_n)-\operatorname{Op}_h(a_n)(-h^2\Delta_g)$. Its order-$h$ term is
$$
 \frac h i H_p a_n+2hn\gamma(\xi^\sharp)a_n=0 .
$$
Indeed the Hamilton flow parallel transports the covector with base velocity $2\xi^\sharp$, so $H_p\theta=-2\gamma(\xi^\sharp)$. The second term comes from the extra first derivative $2in\gamma\cdot d$ in $\Delta_D$. All remaining symbols after division by $h^2$ have fixed seminorms bounded polynomially in $1+|n|$, by composition of differential operators with compact symbols. With proper cutoffs the assertion is on an inner patch, where the base cutoff derivatives do not enter. The same polynomial bounds hold for the finitely many derivatives in every estimate below.

Use the bilinear stress, written here with lower indices and then raised for (12),
$$
 T_{n,ij}=\tfrac{h^2}{2}\big((D_iU_n)\nabla_j u+(D_jU_n)\nabla_i u\big)
           +\tfrac12(U_n u-h^2 DU_n\cdot du)g_{ij}.
$$
Taking its divergence with the line connection gives
$$
 D^i T_{n,ij}=
 \tfrac12\big[(h^2\Delta_D+1)U_n\,\nabla_j u+
                (D_jU_n)(h^2\Delta_g+1)u\big]
 +\tfrac{h^2}{2}in(d\gamma)_{ij}U_n\nabla^i u .
$$
In normal coordinates the mixed derivatives cancel except for the displayed commutator on $U_n$. Thus this divergence is $O_n(h^{3/4})$ in local $L^2$, using (7) on the two factors with one unscaled derivative. The matrices satisfy (12) with $c=in\gamma$, $p=a_n$. In fact the principal two-slot stress tensor on frequencies $\xi,\eta$ is $a_n(\xi)S(\xi,\eta)$ with
$$
 S(\xi,\eta)=\tfrac12[(1+\xi\cdot\eta)I-\xi\eta^{\mathsf T}-\eta\xi^{\mathsf T}],
 \qquad S(v,-v)=vv^{\mathsf T}.
$$
The weak formula follows by ordinary two-factor composition using the reality of the unfiltered mode. In particular (13) gives for all even $n,k$
$$
 \int a\,\mathcal P_g(T_n,T_k)\,dm
       \ \longrightarrow\ \int a(x)a_n(v)a_k(w)\,d\Pi_\mu .
 \tag{21}
$$
The left-hand side is bounded uniformly in $h$ by a polynomial in $1+|n|+|k|$ times a fixed test seminorm. This follows from §3, with the disk bounds of §2, and the $L^2$ bounds on the divergence remainders. The coincidence of the scalar coefficient $\alpha$ in (8) for all these connections is what permits the angular summation.

### 8.2. Smooth division on the pairings

Let $A(x;\boldsymbol\xi)$ be a symmetric smooth four-slot test (with the cutoffs of §5) vanishing at all collinear resonances. Define on the two circles
$$
          H_A(x;v,w)=\frac{A(x;v,-v,w,-w)}{|v\wedge w|^2}.
$$
It extends smoothly. The numerator is even in each argument, symmetric under interchange and zero on the diagonal. In local mean and difference angles it is even in the difference, hence divisible smoothly by its square. Antipodal points reduce to this case by evenness. The operation is continuous in smooth seminorms by Taylor's formula.

For each pairing $ij|k\ell$ put
$D_{ij|k\ell}=\mathcal P(S(\xi_i,\xi_j),S(\xi_k,\xi_\ell))$.
On $\mathcal R$ we have
$$
 A=\sum_{ij|k\ell}D_{ij|k\ell}\,H_A(x;\xi_i,\xi_k).
 \tag{22}
$$
Indeed when $\xi_i+\xi_j\ne0$, $S(\xi_i,\xi_j)$ kills this sum by direct multiplication on the unit circles. The two symmetric matrices in $D$ then have a common nonzero kernel vector since their pair sums are opposite, so the pairing vanishes. For the unique opposite pairing at noncollinearity the value of $D$ is $|v\wedge w|^2$, proving the equality off the collinear set, and at collinearity both sides vanish. Use arbitrary fixed smooth radial extensions in (22).

Apply §5 to replace $A$ by the right side with $O_A(h^{1/2})$ integrated error. Expand $H_A$ in the two angles using $a_n(v)a_k(w)$, with only even frequencies. For each pairing the quantized term for Fourier indices $n,k$ is the left side of (21) with the base Fourier coefficient as weight, up to $O(h^{1/2})$ times polynomial index factors and a fixed coefficient seminorm. In fact raising indices and taking scaled derivatives of the filtered slots gives the matrices $S$ to principal order, with all lower order terms carrying $h$. These errors sum by rapid decay. The uniform polynomial bound following (21) permits passage to the limit in the main sum. Each of the three pairings gives the same result, namely $\int H_A\,d\Pi_\mu$. Thus
$$
              \lim_h\Lambda_h(A)=3\int H_A\,d\Pi_\mu .
 \tag{23}
$$
The proof works in smooth parameter families with locally uniform seminorm bounds for all derivatives. For instance on a compact parameter region one has uniform derivative bounds by the same estimates and pointwise convergence also for each differentiated test, giving smooth local convergence. The argument is chartwise and hence independent of any global orientation.

For (5), take the symmetric average over permutations of the slots of $\int_{O(2)}\exp(i\sum_j y_j\cdot R\xi_j)\,dR$ and subtract $C(\mathbf y)$. The collinear value of the original symmetric symbol is $C(\mathbf y)$, since two frequencies have each sign and the common direction is uniform. Hence (23) gives precisely the limit of $M_h-C L_h$, after a base partition of unity. This proves precompactness by extraction for every sequence. With $\mu=L$ the sine squared cancels by (14), and the slot symmetrization assigns each of the three opposite pairings weight $1/3$. Integration over independent uniform directions then gives $W/3$ before the factor three in (23). The subtracted constant contributes $-3C$, which proves (5). For other $\mu$, (23) with this same symbol is the claimed formula.

For (6), the polarized determinant on two Hessian slots $-vv^{\mathsf T},-ww^{\mathsf T}$ equals $|v\wedge w|^2/2$. On the resonant quartet one pairing gives zero and two give its square, so the symmetrized symbol is $|v\wedge w|^4/6$. Formula (23) yields the limit $\tfrac12\int a(x)|v\wedge w|^2\,d\Pi_\mu$. Under $L$ the fourth power of the sine averages to $3/8$, proving (6). Full support gives the two-sided bounds as for (2). This completes Theorem C.

## 9. A weight computed from four samples

For a single plane wave the samples satisfy $f_{l+2}+f_l=2\cos(v\cdot t) f_{l+1}$, so $R=0$. For a sum of two plane waves of directions $v,w$ write the two sample sequences as $f_l,g_l$, and $c=\cos(v\cdot t),\,d=\cos(w\cdot t)$. Expanding gives
$$
                 R(f+g)=2(d-c)(f_1g_2-f_2g_1).
$$
For unit cosines with independent uniform initial phases this gives mean square $2(d-c)^2(1-cd)$, using $\mathbb E f_1f_2=c/2$ and the analogous identity for $g$. On the other hand the phase average of the degree-four polynomial $R^2$ is $24/16$ times its symmetric symbol evaluated at $(v,-v,w,-w)$. Indeed the pure terms vanish, and among mixed terms only those with one of each sign from each input survive, each carrying the factor $2^{-4}$. Thus the symbol there is $\tfrac43(d-c)^2(1-cd)$ before averaging over frames.

Let $A_0$ denote this symmetric symbol of $R^2$ averaged over the common orthogonal change of frame. On the resonant quartet it is nonnegative and strictly positive for $v\ne\pm w$, since for almost every rotation the projections onto $t$ then differ in absolute value and are bounded by $1/6$. Gaussian pairing gives
$$
 b_0=3\iint A_0(v,-v,w,-w)\,d\sigma(v)d\sigma(w)
      =8(m_2-m_1^2-m_3m_1+m_2^2)>0,\qquad
 m_j=\int\cos^j(v\cdot t)\,d\sigma(v).
 \tag{24}
$$
For a numerical scale set $K_j=J(jt)$. Then $m_1=K_1,\ m_2=(1+K_2)/2,\ m_3=(3K_1+K_3)/4$. Equivalently
$$
 b_0=6+2K_2^2+8K_2-14K_1^2-2K_1K_3 .
$$
The circle integral gives $K_j=\sum_{l\ge0}(-j^2/144)^l/(l!)^2$ by integrating the cosine series, since the average of $\cos^{2l}\theta$ is $\binom{2l}{l}/4^l$. For $1\le j\le3$ the absolute term ratios are at most $1/16$. The verifier uses the alternating partial sums ending at indices 11 and 10 as lower and upper bounds and obtains
$$
           265641286108966 < 10^{20} b_0 < 265641286108967.
$$
Also $B(U=0)=0$ since the four Gaussian samples live on a linear subspace with a density there, and the polynomial is nonzero on that subspace by (24).

Use (23) to define for invariant positive measures
$$
 K(\mu,\nu)=\frac{3}{b_0}\int H_{A_0}\,d\Pi_{\mu,\nu},\qquad
 \lim_h\mathbb E_{P_h} U=K(\mu,\mu)
 \tag{25}
$$
along each extraction with semiclassical measure $\mu$. The kernel extends smoothly as in §8.2 and is nonnegative. Hence $K(\nu,\nu)\ge0$, and full support of $\mu$ gives strict positivity for $K(\mu,\mu)$. This and compactness give the uniform bounds. Moreover
$$
 K(L,\nu)=K(\nu,L)=\nu(SM).
$$
Indeed with one Liouville argument the mixed crossing integral is the integral against $\nu(dx,dw)\,d\sigma_x(v)$ with factor $|v\wedge w|^2$, by the smooth operand calculation in (14) applied to product tests and then uniform approximation. This cancels the denominator in $H_{A_0}$, with the numerator zero on parallel pairs. The remaining $v$ integral is independent of $x,w$ by the frame average. Its normalization is (24). In particular $K(L,L)=1$.

If $P_h\Rightarrow B$, (19) and (25) give convergence of means, hence uniform integrability and the asserted weighted convergence. In reverse, the four required intensities lie among the tested coordinates at $0$ and $k=6,3,2$. Tightness of this finite marginal under the weighted probabilities implies tightness of $U$ there, since $R^2$ is bounded on sets of bounded sample intensities. With the uniform upper bound on means, this gives uniform integrability of $U$ under the ordinary probabilities. Thus on an ordinary extraction $P$ the weighted limit is $UP/K(\mu,\mu)$. The two-line argument of §7.3 shows that its sign symmetrization equals $UB$. Since $U$ is even and positive $B$-almost surely, the symmetrization of $P$ dominates $z_0 B$ with $z_0=K(\mu,\mu)>0$. Apply (19) and use $K$ in place of $2\Pi(1)$ in (20). Again $z_0=1$, and ergodicity removes the sign symmetrization. This proves Theorem D.

## 10. Scope, comparisons and verification

The card concerns weak convergence of the **entire** law. Theorems A–D do not prove this, even in the arithmetic case. The missing step in Theorem B is precisely convergence of the normalized weighted data (4) for arbitrary individual modes. The equivalent intensity convergence in Theorem D is also open. No such convergence is assumed in Theorems A or C. Neither the scalar limit $L_h\to3$ nor its necessity for weak convergence is claimed. The use of an orthogonal complement of dimension one and planar four-frequency geometry limits the new results to dimension two.

The [local weak limit](https://arxiv.org/abs/1712.03431) and [Benjamini–Schramm](https://arxiv.org/abs/1810.05601) formulations and [their equivalence](https://arxiv.org/abs/2305.14906) supply the setting. The implication from a Gaussian law to equidistribution has precedents there. Section 7 uses a domination statement for a component of a law. [arXiv:2610.16157](https://arxiv.org/abs/2610.16157) treats signed cubic moments, while [arXiv:2612.39693](https://arxiv.org/abs/2612.39693) treats scalar fourth moments on the noncompact modular surface. Neither estimate is used. For general background on determinant compensation for positive symmetric tensors see [arXiv:1705.00331](https://arxiv.org/abs/1705.00331). Our finite-frequency stresses need not be positive, and (8) includes connection terms.

The closest public comparison is [Commons #14209, PC-607, pinned proof](https://github.com/hmyuuu/OP/blob/45a326f9849b34aa7e09414a844e7c2c6d19076d/problems/pc-000607-berry-random-wave-limit-negatively-curved-surfaces/proof.md). Its §§4 and 9 analyze transverse interactions and interior spectral tests with a square-integrable projected density. Its four-point decomposition in §§5–6 assumes bounded fourth moments. In the common equidistributed, bounded-fourth-moment regime (5) agrees with that decomposition. The extra content here is control through the collinear degeneracy **without any bound on the fourth moments**, even with singular projection, and the positive fourth-order observable with its local converse and normalized change-of-law theorem. The disk estimate, symmetry division and crossing argument are used to avoid inferring endpoint control from convergence away from endpoints. The related [#12707](https://github.com/OpenRSI-Foundation/physics-commons/issues/12707) concerns stationary-field correlations, and [#11032](https://github.com/OpenRSI-Foundation/physics-commons/issues/11032) uses sign recovery from one arc for billiards. The innovation claimed for (3)–(4) and Theorem D is the implication through **normalized, potentially vanishing fourth-order weights** in this surface problem. No Commons submission is a theorem dependency.

The companion exact-arithmetic verifier tests the determinant identity and its Fourier signs, the coordinate and covariant cancellations, the resonance and stress symbols, the crossing normalization, explicit finite waves and the Gaussian and mixture constants. It checks finite mathematics. The PDE estimates, compactness, passage to singular measures, external results and infinite-dimensional implications remain arguments for expert review.

