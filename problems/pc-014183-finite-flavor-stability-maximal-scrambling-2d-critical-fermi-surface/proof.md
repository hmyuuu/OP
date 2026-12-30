# A finite-flavor calculation and a two-patch pole test for PC-14183

**Partial Result.** There are two separate issues here. One is the motion of the unit-growth crossing in a dressed ladder. The other is which thermal correlator actually has the residue. I give a result on both, with different hypotheses.

## 1. Statements and scope

Set $k_B=\hbar=1$ in the calculation. Use $\tau=2\pi Tt$, and let $u$ be the variable Laplace-dual to $\tau$. Thus a temporal coefficient $u=1$ means $2\pi k_B T/\hbar$. Write $r=M/N$, $s=1/3$, $c_b=g^2/(4\pi)$,
$$
 L=\frac{2}{3\sqrt 3},\qquad
 E=r g^2 L(2\pi c_b)^{-s}T^{2/3},\qquad X=E x
$$
in patch units (normal velocity 1, curvature coefficient 1). The spatial transform uses $e^{qX}$, so the inverse for a positive real pole contains $e^{-qX}$.

* **Exact thermal constraint.** Section 2 gives an identity for charged fermions and a weighted-integral and finite-window test on the square itself. If the positive thermal average defined there has a pure maximal front to exponentially small relative error in an open velocity sector, the square in each bounded time bin is exponentially smaller there. This statement applies at finite flavor number without any ladder expansion. The condition on the average is essential.
* **Finite-flavor sector of the kernel.** In the sample-dependent bubble, rainbow, Wightman rung and two-boson box equations of Sections 3–4, take the zero-regulator limit at fixed $N,M$. For linearly independent irreducible Hermitian couplings the full bounded-resolvent limit leaves just a singlet pencil
  $$
  A\,H(u,q/A),\qquad A=\frac{1}{M}\operatorname{Tr}W^{2/3},
  \qquad W_{ab}=\frac{\operatorname{Tr}(g_a g_b)}{N^2 g^2}.
  \tag{1}
  $$
  Here $g_a$ is the matrix in the interaction $g_a/N$. This includes color mixing before removing the regulator. For the complex Hermitian Gaussian law specified below,
  $$
  \mathbb E A=1-\frac{M+1}{9N^2}+O(N^{-2}),\qquad
  N^{3/2}\left(A-1+\frac{M+1}{9N^2}\right)
  \ \Longrightarrow\ {\cal N}\!\left(0,\frac{8}{9r_\infty}\right)
  \tag{2}
  $$
  if $M/N\to r_\infty\in(0,\infty)$. Only the order $1/N$ bias is resolved by the expectation estimate.
* **Dominance.** For the continuum two-patch operator $H$, using a **common** external momentum, the first positive spatial pole $q_*=q(1)$ is simple and
  $$
  0<q_*<6/5,\qquad q'(1)>q_*+1/100.
  \tag{3}
  $$
  Section 5 gives an operator error budget for further perturbations. Section 6 proves the slope estimate with rational enclosures. Section 7 proves a real-space result. In the interior of
  $$
     1/q'(1)< A X/\tau <1/q_*
  \tag{4}
  $$
  the thermally convolved linear response has a nonzero leading term proportional to $\exp(\tau-q_* A X)$, with exponentially smaller relative error, while the underlying retarded response is exponentially smaller than this term, both pointwise and in bounded time bins. Equation (26) gives its saddle asymptotic near the transition. Thus this family of self-energy and four-point corrections changes the inverse length by the factor $A$ and preserves the strict velocity ordering. At fixed $N$, averaging even this pole over Gaussian samples has a different analytic structure (Section 8).

Equations (1)–(4) concern an explicitly delimited resummation. The full order $1/N$ correction of the metal is still unknown. The exact thermal constraint also explains why the premise about a pole in the *square*, read literally, needs care.

### Relation to prior calculations

The starting point is [Maximal quantum chaos of the critical Fermi surface, Eqs. (1)–(9), supplement (12)–(27), (32), (40)](https://arxiv.org/pdf/2202.01845). In particular the supplement distinguishes the regular OTOC from the retarded ladder used to find its dispersion. The underlying flavor-random saddle is described in [Large N theory of critical Fermi surfaces](https://arxiv.org/pdf/2103.08615). The pole mechanism and its velocity test are from [On the relation between the magnitude and exponent of OTOCs](https://arxiv.org/pdf/1812.00120). The distinction between the regular and retarded residues is known, see especially [Transport and chaos in lattice Sachdev-Ye-Kitaev models, p. 9](https://arxiv.org/pdf/1904.02174#page=9). Related strip dispersion relations appear in [Extremal chaos, Sec. 4](https://arxiv.org/pdf/2109.08693). I do not claim those observations as new. The calculations here concern the charged-square test, the flavor-resolved reduction, a continuum certificate for the coupled opposite-velocity problem, and the resulting measure estimates. No published numerical pole or slope enters the proof.

## 2. Which observable grows?

Use a finite-volume ultraviolet regularization and normalized thermal state $\rho$, $Y=\rho^{1/4}$. A finite Hilbert-space cutoff suffices. The same argument works for bounded operators if the Gibbs operator is trace class and the strip traces and boundary limits below exist, by spectral truncation and trace Hölder bounds. Take $P=\psi_i(x)$, $Q=\psi_j^\dagger(0)$, or bounded smearings. Time evolution is by the thermal generator, with zero chemical potential or the grand-canonical convention for both. Write $P=P(t)$ in real-time products. Define
$$
 \|Z\|_Y^2=\operatorname{Tr}Y^2 ZY^2 Z^\dagger,\quad
 C_Q=\|\{P,Q\}\|_Y^2,\quad
 D_Q=\|P Q\|_Y^2+\|Q P\|_Y^2,
$$
$$
 F(z)=\operatorname{Tr}Y P(z)Y Q Y P^\dagger(z)Y Q^\dagger .
$$
Here $P^\dagger(z)$ evolves the adjoint analytically. Extend the square to both signs of time without a step function. Put $C=C_Q+C_{Q^\dagger}$, $D=D_Q+D_{Q^\dagger}$. Each square is nonnegative by the Hilbert-Schmidt norm of $Y ZY$. Every identity may be summed with positive flavor weights, including $1/N^2$.

With $a=1/(4T)$, conjugation on the two edges is by $Y^{\pm1}$. Hence
$$
 F(t+ia)=\operatorname{Tr}Y^2 P QY^2 P^\dagger Q^\dagger,\qquad
 F(t-ia)=\operatorname{Tr}Y^2 QP^\dagger Y^2 Q^\dagger P .
$$
These are one cross term of each square, up to cyclic order. The other cross terms are their complex conjugates. Consequently $C-D=2\operatorname{Re}(F_++F_-)$. Interchanging the two edges for charged operators without changing the charge channel can give an incorrect identity.

In dimensionless time put $k(t)=\operatorname{sech}(t)/\pi$, using convolution on the whole real line. Then
$$
 \boxed{\quad S=k*C=4\operatorname{Re}F+k*D.\quad} \tag{5}
$$
Here and below real times inside this formula are converted to $\tau$. Indeed the two edge shifts are $\pm i\pi/2$. On each real frequency their sum multiplies by $2\cosh(\pi\omega/2)$. The Fourier transform of $k$ is $1/\cosh(\pi\omega/2)$, by integrating $e^{-i\omega z}/\cosh z$ around a rectangle of height $i\pi$ with the pole at $i\pi/2$. This proves (5) first for finite spectral sums. The trace bounds give dominated convergence for the convolution in the stipulated limit. The positive sign in (5) is for an anticommutator. For Hermitian $Q$ both channels coincide. If a regular analytic component proportional to $e^{u\tau}$ extends to the edges, their sum multiplies it by $2\cos(\pi u/2)$, zero at $u=1$. Applying that argument to a real-axis approximation with uncontrolled edge errors would be invalid.

There is a quantitative alternative. At fixed $x$, $e^{-\tau}S(\tau)$ is nonincreasing. Indeed the weighted convolution has kernel
$$
 e^{-z}[1-\tanh(\tau-z)]/\pi . \tag{6}
$$
For $h>0$ its decrease between $\tau-h$ and $\tau+h$ is nonnegative everywhere. For $|z-\tau|\le h$, the tanh difference is at least $\tanh(2h)$, and $e^{-z}\ge e^{-\tau-h}$. Therefore
$$
 \boxed{\displaystyle
 \int_{\tau-h}^{\tau+h} C_Q(z)\,dz
 \le \frac{\pi e^{\tau+h}}{\tanh(2h)}
 \big[e^{-\tau+h}S(\tau-h)-e^{-\tau-h}S(\tau+h)\big].}
 \tag{7}
$$
A persistent maximal term in $S$ cancels in the bracket. If its two relative errors are bounded by $\epsilon$, the right side is at most $2\pi e^h\epsilon/\tanh(2h)$ times the maximal term at $\tau$. There is also the pointwise bound on the weighted *integral* $\int_\tau^\infty e^{-z}C_Q(z)\,dz\le\pi e^{-\tau}S(\tau)$. In particular, a square bounded below by $b\,e^{z-\kappa x}$ throughout an interval of length $l$ starting at $\tau$ requires $S(\tau)\ge bl\,e^{\tau-\kappa x}/\pi$. These results do not need long-time analyticity of a fitted exponential. In applying them to the microscopic problem it is the whole positive $S$, including the time-ordered terms, that must be controlled.

## 3. Definition and normalization of the ladder calculation

The following are **modeling assumptions** for the rest of the calculation.

1. Keep the infinite, linear-normal patch dispersions $\epsilon_\sigma=\sigma k_x+k_y^2$, $\sigma=\pm$, in the scaling limit. Use the sliding-invariant integrated-rail sector at external $p_y=0$. This is the normal momentum problem. A local two-dimensional observable at $y=0$ also requires a transverse inversion. No assumption about that inversion is used in the theorem.
2. At fixed sample retain the local-in-momentum rainbow self-energy, the dynamic fermion bubble with its static matrix subtracted, the single boson Wightman rung and the two retarded-boson box with two Wightman fermions. Keep all matrix indices in these diagrams. Use a common positive infrared term $m^2$ in the cubic boson denominator. There is no residual static mass splitting, bare fermion frequency, instability, additional irreducible vertex or nonlinear saturation in this calculation.
3. Use centered Laplace rails, with frequencies $\omega\pm i\pi Tu$ on the conjugate pair, and the corresponding shifts on the boson pair. This is obtained by extracting $\exp[2\pi Tu(t_1+t_2)/2]$ from a two-time ladder before Fourier transforming the time difference. It prescribes the continuation without shifting a real integration contour through a singularity. The common imaginary spatial momentum enters the two inverse rails with opposite signs. The supplement of the source also discusses opposite external momenta on opposite patches. Applying those signs simultaneously would give a different streaming matrix.

Here are details fixing the normalization independently of scalar numerical fits. Use $X_a=g_a/(g\sqrt N)$, $\operatorname{tr}=\operatorname{Tr}/N$ on fermion matrices. Rotate the real bosons orthogonally so $\operatorname{tr}X_aX_b=\rho_a\delta_{ab}$, with $\rho_a>0$. Assume the matrices have scalar joint commutant. The two Yukawa patch signs square to one at each end. The bubble coefficient is $c_b\rho_a$. To see the flavor and momentum dependence, with local causal propagators integrate the two dispersions in a bubble at fixed nonzero $q_y$ as independent variables. The absolute Jacobian is $1/(2|q_y|)$. Each symmetric normal integral $d\epsilon/(2\pi)$ gives $i\,\operatorname{sgn}\omega/2$ times the identity by closing the contour, also for a matrix inverse with imaginary parts of fixed sign. The difference of sign products from the static value is $-2$ on $|\Omega|/(2\pi T)$ Matsubara indices. With the screening sign this gives $g^2|\Omega|/(8\pi |q_y|)$ per patch times the Gram matrix. The subtraction uses this order of integration. The retarded propagator is
$$
 D_a^R(p,\omega)=\frac{|p|}{|p|^3+m^2-i c_b\rho_a\omega}.
$$
Here $p$ denotes tangential transfer. Its integrated value follows from
$$
 \int_{\mathbb R}\frac{dp}{2\pi}\frac{|p|}{|p|^3+z}=L z^{-s},
 \quad \operatorname{Re}z>0
$$
by the beta integral and analytic continuation on the principal branch.

Use $w=\omega/(2\pi T)$, $d=m^2/(2\pi T c_b)$, $d_a=d/\rho_a$. On matrices define
$$
 L_a f=X_a^2 f,\quad R_a f=fX_a^2,\quad P_a f=X_a f X_a,\quad
 T_{ab} f=X_a X_b\,\operatorname{tr}(X_bX_a f).
$$
Use the following dimensionless kernels in the ladder.
$$
 h_{u,e}(w)=\sum_{n=1}^\infty\Big[(n+e)^{-s}-
 (n+e+(u-1)/2-iw)^{-s}\Big],\quad
 j_e(y)=\frac{\operatorname{Im}(e-iy)^{-s}}{\sinh(\pi y)},\qquad
 Cf(w)=\int\operatorname{sech}(\pi(w-v))f(v)\,dv .
\tag{8}
$$
In Sections 3–7 $C$ denotes this frequency convolution only. It has norm at most 1. Let $J=\operatorname{diag}(1,-1)$, $P_s$ the orthogonal projection onto $(1,1)$ in patch space. Write $j_e*f$ for ordinary convolution. With $u\ge1$ real, the dimensionless inverse ladder is
$$
\begin{aligned}
 {\cal H}_d(u,q)={}&-qJ+
 \frac1M\sum_a\rho_a^{-s}\left[
 h_{u,d_a} L_a+\overline{h_{u,d_a}} R_a+
 \tfrac12 d_a^{-s}(L_a+R_a)-P_a (j_{d_a}*\,\cdot\,)\right]\\
 &-\frac1M\sum_{a,b} P_s T_{ab}\,C b_{ab,d} C,\\
 b_{ab,d}(v)={}&\frac1{2L}\int_{\mathbb R}\frac{dl}{2\pi}
 \frac{|l|}{(|l|^3+d+\rho_a(u/2-iv))(|l|^3+d+\rho_b(u/2+iv))}.
\end{aligned}\tag{9}
$$
For present purposes (9) **defines** the retained diagrams, including their infrared prescription. A reversed color ordering convention at both ends gives the same projected answer. The following checks explain (9).

* The sign sum in the rainbow at positive fermion Matsubara index $k\ge0$ gives one static term with weight $1/2$ and the sum $\sum_{n=1}^k(n+d_a)^{-s}$. Substituting $(u-1)/2-iw$ for $k$ gives (8), using the convergent difference of sums. The two inverse rails act on the left and right. In fact the integrated product of two normal resolvents with a matrix insertion solves a Sylvester equation. Multiplying through by the two inverse denominators and subtracting cancels the dispersion and leaves the difference of the two individual normal integrals. This gives the sum of dampings, including the two half static terms, and $-\sigma q$. The Wightman rung uses $\operatorname{Im}D^R/\sinh(\omega/(2T))$ and the same factor $g^2rT L(2\pi T c_b)^{-s}=E$.
* In the box, the two fermion Wightman functions integrate to identities times $1/(2\cosh)$ each. Indeed integrating the difference of retarded and advanced resolvents over dispersion gives the spectral sum rule. In the sliding variable the two remaining Wightman dispersions are independent affine functions of the internal boson normal momentum and the internal fermion tangential momentum at fixed internal fermion dispersion, with absolute determinant $2|p|$. This works for either pair of patch signs. Thus the two integrations supply $1/(8|p|)$ times the two sech factors. The squared-vertex contractions produce $(g^4/N^2) X_aX_b\operatorname{Tr}(X_bX_a f)$. Rescaling $p=(2\pi T c_b)^{1/3}l$ gives the prefactor $g^4 rT^2(2\pi T c_b)^{-1-s}/(8E)=1/(4L)$ per patch pair, as in (9) since every entry of $P_s$ is $1/2$. The single massless diagonal multiplier is
$$
 b_{aa,0}=\rho_a^{-1-s} b_u,\qquad
 b_u(v)=\frac{\operatorname{Im}(u/2-iv)^{-s}}{2v}.
 \tag{10}
$$
This follows by partial fractions, with the value at zero set by continuity. Off-diagonal terms stay bounded for fixed sample as $d\downarrow0$ by the integrable majorant with $v=0,d=0$ in both denominators.


## 4. Infrared reduction with all color channels present

Use $L^2(dw)$ with two patches and the matrix inner product $\operatorname{tr}f^\dagger g$. Write $\Pi f=(\operatorname{tr}f)I$, suppressing its natural scalar embedding. Define
$$
 j(y)=\frac{|y|^{-s}}{2\sinh(\pi |y|)},\quad
 J_0=\int_0^\infty\frac{1-\pi y/\sinh(\pi y)}{\pi y^{1+s}}\,dy,\qquad
 (K f)(w)=\int j(y)[f(w)-f(w-y)]\,dy .
 \tag{11}
$$
The operator $K$ is defined by the closed nonnegative form with squared differences and coefficient $1/2$. It is the multiplier $k(\xi)=\int j(y)(1-\cos \xi y)\,dy$ in the Fourier variable conjugate to $w$. Let
$$
 V_u=2\operatorname{Re} h_{u,0},\quad
 H_0(u)=J_0+K+V_u-P_s C b_u C,\qquad H(u,q)=H_0(u)-qJ.
 \tag{12}
$$
For complex $u$ use the holomorphic sum of the two signs of $iw$ in $V_u$, and the corresponding difference divided by $4iv$ in $b_u$. Only a neighborhood of real $u\ge1$ will be needed.

**Proposition.** For fixed sample as above, real $u\ge1$, real bounded $q$ and sufficiently large positive $z$, one has operator-norm convergence
$$
 ({\cal H}_d(u,q)+z)^{-1}\longrightarrow
 \Pi\,[A H(u,q/A)+z]^{-1}\Pi .
 \tag{13}
$$
The convergence extends to resolvent points of the limiting pencil by factoring out the shifted inverse. The eliminated color directions have zero limiting inverse. No uniformity as $N\to\infty$ is needed or claimed.

**Proof.** Three facts control the singular convolution. First, for $e>0$ the kernel $j^{\rm cl}_e(y)=\operatorname{Im}(e-iy)^{-s}/(\pi y)$ has integral $e^{-s}$, where $e$ here denotes the positive regulator. To see this, use
$$
 z^{-s}=\frac{\sin\pi s}{\pi}\int_0^\infty\frac{v^{-s}}{z+v}\,dv .
$$
The kernel is a positive mixture of Lorentzians. Second, $j_e=j^{\rm cl}_e \pi y/\sinh(\pi y)$ has nonnegative Fourier transform, since the extra factor is the Fourier transform of $\tfrac14\operatorname{sech}^2(t/2)$ (beta integral). Third,
$$
 r_e(\xi)=\widehat{j_e}(\xi)\in[0,e^{-s}],\qquad
 k_e(\xi)=e^{-s}-r_e(\xi)\longrightarrow J_0+k(\xi).
 \tag{14}
$$
For the difference of the integrals use $j^{\rm cl}_e\le |y|^{-1-s}/(2\pi)$, with $1-\pi y/\sinh(\pi y)=O(y^2)$. For the remaining integral use $j_e\le j$ and $1-\cos(\xi y)\le\min(2,\xi^2 y^2/2)$. Thus $k_e\le J_0+k$. Also $k_e(\xi)\ge c\min(|\xi|^s,e^{-s})$ when $|\xi|\ge 2$, $e\le1/4$, for an absolute $c>0$. Indeed on $[a,2a]$, $a=\max(e,|\xi|^{-1})$, the kernel is bounded below by a constant times $a^{-1-s}$ and the average of $1-\cos(\xi y)$ has a positive infimum for $|\xi|a\ge1$ by continuity and its limit 1. The same estimates give $k(\xi)\asymp|\xi|^s$ at infinity.

At each $\xi$ the static and rung terms of the $a$-summand, without the weight, equal
$$
 k_{d_a}(\xi) B_a+r_{d_a}(\xi)(B_a-P_a),
 \qquad B_a=(L_a+R_a)/2.
 \tag{15}
$$
Here $\langle f,(B_a-P_a)f\rangle=\|[X_a,f]\|^2/2$ and $0\le B_a-P_a\le2 B_a$. In particular (15) dominates $d_a^{-s}(B_a-P_a)/2$. The joint kernel of the commutator form is precisely the range of $\Pi$ by hypothesis. The weighted sum of the $B_a$'s is positive definite, since a common null vector would give a reducing projection (and the scalar case follows directly). Splitting (15) in halves thus gives both a gap $c_1d^{-s}(1-\Pi)$ and the Fourier tail bound of (14) times $c_2>0$ at large $|\xi|$. The constants can depend on the sample.

The diagonal terms have nonnegative real part at $u\ge1$. Their real part grows at least as $c|w|^{1-s}$ for large $|w|$, uniformly for small $d$. For instance sum the positive differences in (8) with $n$ between $|w|/4$ and $|w|/2$. The absolute values are bounded by $C(1+|w|^{1-s})$ by splitting at $n$ of order $1+|w|$ and using the derivative for larger $n$. These estimates, the bounded box, and a large shift give an invertible sectorial operator by the coercive form theorem (or multiplication plus bounded terms at fixed $d>0$). They apply to its adjoint as well. For $d\to0$ and arbitrary unit-ball inputs, the inverse images have bounded weighted $w$-norm, arbitrarily small Fourier tails along the sequence, and nonsinglet norm $O(d^{s/2})$. The $L^2$ compactness criterion gives convergent subsequences.

Take inputs converging weakly, and test a convergent inverse-image subsequence against singlet Schwartz functions. The commutators on the test side vanish exactly. The other terms on that side converge strongly by (14), the polynomial bounds and dominated convergence in the box. The limit is in the scalar form domain by Fatou's lemma. Schwartz functions are a form core. The two weights are comparable at infinity to $|w|^{1-s}$ and $|\xi|^s$. Smooth truncation followed by mollification approximates in both norms, using the difference form in (11) and the finite integral of $j(y)\min(y^2,1)$ for the cutoff error. Projecting $L_a,R_a,P_a$ gives $\rho_a$ each. Projecting $T_{ab}$ gives $\rho_a^2\delta_{ab}$. Thus the three dynamic weights are respectively
$$
 \rho_a\rho_a^{-s},\qquad \rho_a\rho_a^{-s},\qquad
 \rho_a^2\rho_a^{-1-s}.
$$
They agree, and (13) follows first on these subsequences by uniqueness. The scalar shifted inverse is compact by the same two tail bounds. If convergence in norm failed, a sequence of offending inputs would have a weakly convergent subsequence, contradicting this conclusion and compactness of the limiting inverse. This proves (13). The same proof works for parameters converging in compact real ranges $u\ge1$, bounded $q$. In particular the singlet reduction is a limit of the matrix equation, without imposing a singlet ansatz at nonzero regulator. $\square$

## 5. A continuum criterion and a perturbation budget

For $u\ge1$, $V_u\ge0$. Also $0<b_u(v)\le b_1(0)=2^{4/3}/6<0.43$, from the Laplace representation of the power using $|\sin(vt)|\le |vt|$. Section 6 gives $J_0>1.143$. Hence $H_0(u)>0.713 I$, with compact resolvent by Section 4. Allow temporarily a real self-adjoint, $q$-independent bounded correction $U(u)$ analytic near 1, with
$$
 \|U(1)\|,\ \|U'(1)\|\le1/250 .
 \tag{16}
$$
Use $H^U=H+U$. Only for this extension assume simplicity of the first crossing. The test below is in units after extracting $A$. It gives a sufficient bound. The size of the omitted diagrams is unknown.

At $u=1$ the first positive crossing is the reciprocal of the largest positive eigenvalue of
$$
 B=(H_0+U)^{-1/2}J(H_0+U)^{-1/2}.
 \tag{17}
$$
This compact self-adjoint operator has a positive eigenvalue by testing the positive patch. Its variational characterization gives positivity of $H^U(1,q)$ up to the crossing, and every normalized null vector $f$ at the crossing satisfies $\langle f,Jf\rangle>0$. In the uncorrected case the ground vector is simple. Indeed taking componentwise absolute values decreases the difference form and increases the positive box quadratic form subtracted in (12). The box has a strictly positive kernel between any two frequencies and either patch. Equality forces a common phase on all nonzero values. Two independent ground vectors would admit orthogonal nonnegative representatives, whose difference violates this equality. Both components are nonzero by the coupled equation. In particular a nonnegative Gaussian source in the plus patch has nonzero overlap. Thus the first spatial pole is simple with nonzero residue. This reasoning also applies to $u$ near 1 for $U=0$.

Let $c=3/4,\ q_0=6/5$. The two certified inequalities are
$$
 \lambda_{\min}(H(1,q_0))<-1/250,\qquad
 H_0(1)+c H_0'(1)-(1+c)qJ\ \ge\ 0.015 I
 \quad (0\le q\le q_0).
 \tag{18}
$$
They place the first crossing of $H^U$ below $q_0$. The second inequality loses at most $0.007$ by (16). For a simple crossing $q(u)$, analytic perturbation or inversion on the gapped orthogonal complement gives a differentiable local branch. Indeed the $u$-dependent differences are analytic bounded operators by (8),(10) near 1, and the $q$ derivative of the simple eigenvalue is $-\langle f,Jf\rangle\ne0$. Taking the derivative of the null equation and evaluating the second form in (18) on $f$ yields
$$
 c\,\langle f,Jf\rangle\,[q'(1)-q(1)]\ge0.008,
$$
proving (3), also under (16) and simplicity. The local slope of $u(q)$ is therefore strictly below the pole speed $1/q_*$. This comparison alone would not prove global dominance. Section 7 handles the latter for (12).

## 6. Rational certificate for (18)

All numerical inequalities used here refer to outward bounds calculated in the accompanying program. The proof is on $L^2(\mathbb R)$. No convergence assumption on a finite matrix approximation is used. Let $V=V_1$, $D=\partial_u V_u|_1$, $b=b_1$, $\dot b=\partial_u b_u|_1$.

### 6.1 Upper test

Use the scalar $f(w)=\exp(-3w^2/2)$ in both symmetric and antisymmetric patch directions. Write
$$
 a_f=\langle J_0+K+V\rangle_f,\qquad b_f=\langle C b C\rangle_f
$$
where brackets divide by $\|f\|^2=\sqrt{\pi/3}$. In these directions the diagonal entries are $a_f-b_f,a_f$, and the off-diagonal is $-q_0$. The program bounds $a_f\le1.322$, $b_f\ge0.248$ and verifies the negative determinant after adding $1/250$ to both diagonals, using its unrounded enclosures. Positivity at $q=0$ justifies the monotone use of these bounds.

For the constant part $J_0$ and for the Gaussian expectation of $J_0+K$, integrate
$$
 \frac1\pi\int_0^\infty y^{-1-s}
 [1-e^{-\alpha y^2}\pi y/\sinh(\pi y)]\,dy ,
 \qquad \alpha=0,\ 3/4
$$
respectively. This uses the normalized autocorrelation of $f$. On cells of length $1/4096$ up to 8 the bracket increases, so use endpoint values with exact power integrals. On the first cell use 0 below and $3y^2$ above. In fact $1-z/\sinh z\le z^2/6$ by comparing $(1-z^2/6)\sinh z$ with $z$ term by term. Above 8 use the last lower bracket or 1.

The individual summands $2[n^{-s}-\operatorname{Re}(n-iw)^{-s}]$ of $V$ increase on $w\ge0$ and are bounded by $s(s+1)n^{-s-2}w^2$ using the Laplace integral and $1-\cos z\le z^2/2$. Thus $V\le w^2$ by integral comparison. Sum 24 terms on $[0,3]$ with mesh $1/1024$, using the right endpoint for $V$ and the left for $f^2$. The omitted sum in the expectation costs at most $24^{-4/3}/18$ since $\langle w^2\rangle_f=1/6$. The exterior costs less than $10^{-9}$, by integrating $2w^2 e^{-9w}$ past 3. Bound the positive box integral below by restricting both convolutions and the multiplier to $[-3,3]$. Take the minimum sech on each cell pair and minima of the nonnegative Gaussian and $b$ on each cell.

### 6.2 Lower test

For $w\ge0$ each combined summand of $V+cD$ increases. Its derivative is
$$
 2s\,\operatorname{Im}(n-iw)^{-s-1}
 -c s(s+1)\operatorname{Im}(n-iw)^{-s-2}.
$$
Writing $\theta=\arctan(w/n)$, the second imaginary part divided by the first (without coefficients) is at most $(s+2)/[(s+1)n]$. When the second sine is positive this follows from decreasing $\sin z/z$ on $(0,\pi)$, and otherwise the claim is immediate. Now $c(s+2)=7/4<2$. Use the left endpoints for the first 24 terms with mesh $1/G,\ G=256$. Beyond 24 use the value at zero, summing through 512 and integrating from 513 to infinity for a lower bound.

The modified box has multiplier $b+c\dot b$. Put $m_+=(b+c\dot b)_+$, $\phi(w)=\max(1/5,(1+3w^2/2)^{-1})$. By Cauchy-Schwarz against the positive convolution kernel,
$$
 C(b+c\dot b)C\ \le\ C m_+ C\ \le\ U_b(w) I,\qquad
 U_b=C(m_+ C\phi)/\phi .
$$
Indeed $|Cf|^2\le C\phi\, C(|f|^2/\phi)$. Both $b$ and $-c\dot b$ decrease with $|w|$, as is also manifest in the formulas below. Enclose $m_+$ from above by taking the former at the near and the latter at the far endpoint. The program verifies $m_+<1/5$ through 6 and $b(6)<1/5$, giving $U_b\le1$ globally. Compute $C\phi$ by extracting the constant $1/5$, leaving support in $[-2,2]$. For $|w|\le3$ the second convolution needs only $[-6,6]$ plus a tail at most $4 e^{-3\pi}/(5\pi)$ before dividing by $\phi$. These upper convolutions use maximum sech on each cell pair.

After bounding the two-by-two patch matrix below by its smaller eigenvalue, it suffices to bound $K+v(w)$ below, with
$$
 v(w)=J_0+V(w)+cD(w)-U_b(w)/2-
 \sqrt{(21/10)^2+U_b(w)^2/4}.
$$
The replacement of $(1+c)q$ by $21/10$ is worst case. For $|w|\ge3$ use the combined potential at 3 and $U_b\le1$. Inside, use the cell lower bounds $v_i$. Drop all kinetic terms involving the exterior and those within a cell. For the remaining pairs, put $F_i=\|f\|_{L^2(I_i)}$. Reverse triangle inequality on $I_i\times I_j$ gives
$$
 \langle f,K f\rangle\ge\tfrac12\sum_{i\ne j}
  w_{|i-j|}(F_i-F_j)^2,\qquad
 w_l=G^{-1}j((l+1)/G)
$$
on the retained pairs, since $j$ decreases. The same argument applies to a vector-valued function. Rounded-down nonnegative weights remain valid. Write $d_i=v_i+\sum_{j\ne i}w_{|i-j|}$. For any positive vector $p$, a lower bound on this graph with potential is
$$
 \min_i \frac{d_i p_i-\sum_{j\ne i}w_{|i-j|}p_j}{p_i}.
$$
Subtracting the row quotients leaves the nonnegative difference form with weights $w_{|i-j|}p_i p_j$ on $F_i/p_i$. The code generates a positive symmetric vector by iteration and checks every row by reflection, then takes the minimum with the exterior bound. The iteration need not converge. The resulting lower bound exceeds $0.018$.

### 6.3 Arithmetic details

All bounds use integers in units $10^{-18}$ with directed division. Machin's identity (tangent addition) and alternating arctangent sums bound $\pi$. Alternating exponential sums bound the first step and the geometric ratios in the Gaussian mesh. Products are rounded outwards at every step. Integer square and cube roots are floored with one unit added for upper bounds.

For $z=a-iw,\ a>0,w\ge0$, write $z^{-1/3}=P(1+it)$. Then
$$
 w/a=t(3-t^2)/(1-3t^2),\quad
 P=\frac{[(1-3t^2)/a]^{1/3}}{1+t^2}.
$$
The first relation is strictly increasing up to $1/\sqrt3$. The cross-multiplied sign stays on the upper side through $3/5$. Integer bisection in units $2^{-38}$ encloses $t$. Use $\operatorname{Re}z^{-4/3}=P(a-wt)/(a^2+w^2)$, respecting signs. At $a=1/2$ set $l=t/(2w)=(1-3t^2)/(3-t^2)$ by continuity. Then
$$
 b=Pl,\qquad -c\dot b=P(1+l)/[4(1+4w^2)].
$$
Each factor in these products is nonnegative decreasing. Discrete sums of products use integer convolution with radix greater than the product of the two input 1-norms, precluding interdigit carries. For cell offset $d$, the distances used in the sech bounds are $(d+1)/G$ below and $\max(0,d-1)/G$ above, with the corresponding mesh for the upper test. These details fix how to reproduce (18).

## 7. From a slope to an actual spacetime sector

For this section $U=0$. We can bypass assumptions about global convexity of a fitted dispersion, saddle uniqueness and analytic deformation past other singularities. The key is positivity in the variable Fourier-dual to the *internal* frequency, followed by a spatial spectral decomposition. Use the reduced coordinate $Z=A X$. Inverting the spatial transform of $[A H(u,q/A)]^{-1}$ cancels the factor $1/A$. Leave external flavor normalization, such as $1/N$, outside.

Use an equal source and detector $g_R(w)=e^{-w^2/R^2}(1,0)$, $R>0$, and write
$$
 F_R(u,ip)=\langle g_R,H(u,ip)^{-1}g_R\rangle,\qquad p\in\mathbb R .
$$
This is the integrated-rail response with a Gaussian frequency cutoff. We also give the constant-source limit for $Z>0$. The following construction identifies a positive response measure from the transform itself.

### 7.1 Time positivity

For $u\ge1$, the integrals
$$
 V_u(w)=\frac{2}{\Gamma(s)}\int_0^\infty
 \frac{t^{s-1}e^{-t}}{1-e^{-t}}\big[1-e^{-(u-1)t/2}\cos(wt)\big]\,dt ,
\quad
 b_u(w)=\frac{1}{2\Gamma(s)}\int_0^\infty
 t^{s-1}e^{-ut/2}\frac{\sin(wt)}{w}\,dt
 \tag{19}
$$
follow from the gamma integral. Cut the first integral at $t\ge\epsilon>0$, and denote its constant part by $a_\epsilon$. Fourier transform in $w$. The operator in the cut equation is
$$
 D_\epsilon-ipJ-L_\epsilon(u),\qquad
 D_\epsilon=J_0+k(\xi)+a_\epsilon .
$$
Here $L_\epsilon$ consists of the cosine translations and the box. It is the Laplace transform in $u-1$ of operators with nonnegative kernels, including translation measures. Indeed $\cos(wt)$ gives the mean of two translations and $\sin(wt)/w=\tfrac12\int_{-t}^t e^{iwy}dy$ gives positive translation weights. Each occurrence carries time $t/2$. The Fourier multiplier of the convolution $C$ is $\operatorname{sech}(\xi/2)>0$ and $P_s$ has nonnegative entries. Furthermore
$$
 \|L_\epsilon(u)\|\le a_\epsilon+0.43 < J_0+a_\epsilon .
$$
The geometric resolvent series therefore converges at every fixed cutoff. Each free inverse is
$$
 (D_\epsilon-ipJ)^{-1}=\int_0^\infty
 e^{-zD_\epsilon}e^{ipzJ}\,dz .
$$
It represents spatial displacement $\pm z$ in the two patches. Since the transformed $g_R$ is nonnegative, each term gives the transform of a positive measure on time $t'\ge0$ and space $Z\in\mathbb R$. The sum has bounded total mass given by the transform at $u=1,p=0$, at most $\|g_R\|^2/(J_0-0.43)$.

As $\epsilon\downarrow0$ the nonnegative cut potentials increase to $V_u$. Monotone convergence of closed forms gives strong convergence of the inverse at $p=0$. The bounded imaginary term preserves convergence. For the positive cut operator $D$ at $p=0$, factor its inverse with the middle factor $(1-ipD^{-1/2}JD^{-1/2})^{-1}$, uniformly bounded by 1. The limiting transforms are continuous at $u=1,p=0$ by bounded perturbation. To see tightness in time, use $1-e^{-\delta t'}$ and continuity at $\delta=0$, and for space use the Fourier continuity theorem on the marginals. Weak subsequential limits are unique by Fourier and Laplace uniqueness. Consequently there is a positive retarded measure ${\cal R}_R$ with
$$
 F_R(u,ip)=\int e^{-ut'+ipZ}\,{\cal R}_R(dt',dZ),
 \qquad \int e^{-t'}{\cal R}_R(dt',dZ)<\infty .
 \tag{20}
$$
The measure that converges weakly is the exponentially weighted one. This construction does not assert positivity of arbitrary corrections in (16).

### 7.2 Spatial tail at fixed Laplace parameter

At real $u\ge1$ write $B_u=H_0(u)^{-1/2}JH_0(u)^{-1/2}$. For its orthonormal eigenvectors $e_j$, let $\alpha_j$ be the eigenvalues and $c_j=\langle e_j,H_0^{-1/2}g_R\rangle$. There is no kernel because $J$ is invertible and $H_0^{-1/2}$ is injective. By (17), $F_R=\sum |c_j|^2/(1-ip\alpha_j)$. Its spatial inverse at $Z>0$ is the continuous density
$$
 m_{u,R}(Z)=\sum_{\alpha_j>0}\frac{|c_j|^2}{\alpha_j}\exp(-Z/\alpha_j).
 \tag{21}
$$
In fact each reciprocal denominator is the characteristic function of an exponential displacement with a fixed sign. Negative eigenvalues contribute on $Z<0$. The largest positive eigenvalue $1/q(u)$ is simple near 1 with nonzero coefficient, by Section 5. Thus
$$
 m_{u,R}(Z)=d_{u,R}\,e^{-q(u)Z}\,[1+O(e^{-\delta_u Z})],\qquad d_{u,R}>0,\quad \delta_u>0.
 \tag{22}
$$
The tail estimate follows from the spectral gap and summability of $|c_j|^2$, absorbing the factor $1/\alpha_j$ with a fixed part of the exponential.

For clarity, (21) also defines an everywhere version of the conditional time measure for $Z>0$. Divide the time-weighted measures in (20) integrated over a shrinking spatial interval about $Z$ by the interval length. Their transforms converge for all $u\ge1$ by continuity of (21) in $Z$. Continuity at $u=1$ follows by norm continuity of $H_0^{-1/2}$ and continuous functional calculus on $B_u$ for the function $\mathbf{1}_{\alpha>0}e^{-Z/\alpha}/\alpha$ extended by zero. The same tightness argument gives a positive time measure with these transforms. Denote the unweighted version by ${\cal R}_{R,Z}$.

**Removal of the source cutoff.** For fixed $Z>0$, $R\to\infty$ is allowed after the infrared reduction. The constant is not an $L^2$ source. Instead set $W_u=J_0+V_u$, $\psi_R=g_R/W_u$. Since $W_u\gtrsim 1+|w|^{2/3}$ and $\partial_w W_u$ is bounded by the summable derivative series, $\psi_R\to(1,0)/W_u$ in $H^1(dw)$ by dominated convergence for $R\ge1$. The bound $\|K\psi\|_2\le\|\psi'\|_2\int |y|j(y)dy$ yields convergence of
$$
 H_0^{-1}g_R=\psi_R-H_0^{-1}(K-P_s C b_u C)\psi_R
$$
in $L^2$, continuously in $u$ near 1 with the same estimates. Therefore $B_u H_0^{-1/2}g_R=H_0^{-1/2}JH_0^{-1}g_R$ converges in $L^2$. In (21) use these new coefficients $\alpha_j c_j$ with multiplier $\mathbf{1}_{\alpha>0}\alpha^{-3}e^{-Z/\alpha}$, still bounded continuous for $Z>0$. This proves existence, continuity at $u=1$ and (22) for the limiting spatial density. The leading overlap cannot shrink to zero. It is the pairing with a fixed nonnegative ground vector $H_0^{-1/2}e_1$ and increases with $R$ after choosing its phase. The transform continuity argument again gives a positive measure. No assertion at the contact point $Z=0$ is needed.

### 7.3 Dominance and the retarded channel

Suppress $R$, including its limiting case. Define $S_{\rm lin}(\tau,Z)=\int k(\tau-t'){\cal R}_Z(dt')$. This thermal convolution is the operation in (5). In the linear response it is a precise way to implement the inverse cosine factor. On an exponential in the convergence strip $|\operatorname{Re}u|<1$, the multiplier is $1/\cos(\pi u/2)$ by the same Fourier integral. It does not assume an actual singularity of a finite-volume correlator.

For any small $0<\eta<2$, positivity and $y^2/(1+y^2)\le y^\eta$ give
$$
 0\le \frac2\pi e^\tau m_1(Z)-S_{\rm lin}(\tau,Z)
 \le\frac2\pi e^{(1+\eta)\tau}m_{1+\eta}(Z).
 \tag{23}
$$
In fact $k(\tau-t')=(2/\pi)e^{\tau-t'}/(1+e^{2(\tau-t')})$. Also
$$
 {\cal R}_Z([\tau-h,\tau+h])\le e^{(1+\eta)(\tau+h)}m_{1+\eta}(Z).
 \tag{24}
$$
For $Z/\tau$ in any compact subinterval of (4), choose $\eta$ small enough that $(q(1+\eta)-q_*)Z/\tau>\eta$ by a fixed positive amount. Using (22) at just these two parameters proves, uniformly there, for some $\gamma>0$,
$$
 S_{\rm lin}(\tau,Z)=\frac{2d_1}{\pi}e^{\tau-q_* Z}(1+O(e^{-\gamma\tau})),\qquad
 {\cal R}_Z([\tau-h,\tau+h])=O_h(e^{\tau-q_* Z-\gamma\tau}).
 \tag{25}
$$
The upper bound in (4) makes the first exponent positive. A fixed detector bin can be arbitrarily short. A pointwise result needs the additional Fourier estimates of Section 7.5.

This proves a global comparison for the specified response using only a local derivative certificate. It identifies why using the retarded dispersion in a regular OTOC can give a different answer from using the retarded amplitude. In particular the linear square cannot have a positive leading sector of the displayed size in these bins. Interpreting $S_{\rm lin}$ as the growing regular four-point contribution in a microscopic model requires matching both charge sectors and the time-ordered background of (5). Even the existence of a sizeable linear term does not guarantee that the thermal integral can be extended through saturation. For example a norm bound $C\le B$ gives an upper bound $(2B/\pi)e^{\tau-\tau_{\rm end}}$ on the contribution of the actual square from $t'>\tau_{\rm end}>\tau$. The linear tail requires its own estimate. No interchange of the linear and saturated answers is made here.


### 7.4 What time window must be controlled?

There is a useful quantitative refinement of this caveat. With probability measure $e^{-t'}{\cal R}_Z(dt')/m_1(Z)$, the times $t'/Z$ concentrate exponentially about $q'(1)$. To justify the upper tail one also needs (22) at $1-\eta$. In (19) the increase of the translation norm when going from 1 to $1-\eta$ is at most
$$
 \frac2{\Gamma(s)}\int_0^\infty
 \frac{t^{s-1}e^{-t}}{1-e^{-t}}(e^{\eta t/2}-1)\,dt=O(\eta),
$$
uniformly in the cut, and the box bound increases by $O(\eta)$. Thus the Neumann argument still holds with strictly positive margin. In the form limit the difference of the two cut potentials converges in bounded-operator norm by the same integral. Repeating the measure construction with base parameter $1-\eta$ gives the same response by uniqueness. All spatial and source estimates persist by bounded perturbation (the positive kernel argument for the ground state is unchanged). For $t'\ge(q'(1)+a)Z$ the probability is at most
$$
 e^{-\eta(q'(1)+a)Z}m_{1-\eta}(Z)/m_1(Z),
$$
exponentially small for any $a>0$ at sufficiently small fixed $\eta>0$. The other tail uses $1+\eta$ in the same way.

For example take $Z=v\tau$ in (4), $\tau=c_t\log N$, with $c_t>0$. The $1/N$-normalized linear pole is growing but small if $c_t(1-q_*v)<1$. If the available linear window ends at $b_t\log N$, the future part of the linear convolution beyond that endpoint is relatively negligible provided $b_t>c_t v q'(1)$. A bounded physical square beyond that endpoint contributes negligibly compared with the same pole provided $b_t>1+c_t q_* v$, by the preceding norm estimate. These are sufficient conditions, not assumptions about the metal's saturation time. They illustrate the need for information later than the putative observation time at the same spatial separation.

### 7.5 Pointwise retarded asymptotics and the change of regime

In this particular ladder one can go beyond the bin bound. For $Z>0$ the retarded measure has a continuous density $r_Z$. On compact interior intervals of (4) the estimate in (25) for the bin also holds for $r_Z(\tau)$, possibly with a smaller $\gamma$. More precisely there is an open interval of real $u$ about 1 on which $q''(u)<0$ and
$$
 r_Z(q'(u)Z)=
 \frac{d_u}{\sqrt{2\pi[-q''(u)]Z}}\,
 \exp\{[u q'(u)-q(u)]Z\}\,(1+o(1)).
 \tag{26}
$$
Here are details to control both Fourier inversions, in particular the other frequencies which could invalidate a purely local saddle argument.

**Curvature.** In the Fourier variable $\xi$ a ground vector at the crossing can be chosen nonnegative componentwise. In fact replacing its Fourier components by absolute values decreases the form, using the positive translations in (19), diagonal $J$, and multiplication by $J_0+k(\xi)$. For the first integral use a lower time cutoff and then the form limit, including for $u$ slightly below 1 by the bounded difference argument. On this ground vector $f$,
$\langle f,H_0''(u)f\rangle<0$. Differentiating twice weights the translated terms by $t^2/4$ with a minus sign. The integrals converge absolutely in operator norm after differentiation. The cosine translations have strictly positive overlap for small positive $t$ by strong continuity. Taking a normalized real eigenvector locally, differentiating its null equation twice and eliminating its derivative on the orthogonal complement gives
$$
 q''(u)\langle f,J f\rangle =
 \langle f,H_0''(u)f\rangle-
 2\langle g,H(u,q(u))_{\perp}^{-1}g\rangle,\qquad
 g=(H_0'(u)-q'(u)J)f\perp f .
$$
The second term is nonpositive including its sign. This proves strict curvature.

**No other frequencies on the boundary.** Set $z=u+i\omega$, $Q=a+ip$. The real part of the form of $H(z,Q)$ on $f$ dominates the form of $H(u,a)$ on the inverse Fourier transform of $|\widehat f|$, componentwise. Indeed the phase in each translation is $e^{-i\omega t/2}$. The translations are self-adjoint after the symmetric sum, with real quadratic forms, so the real part inserts $\cos(\omega t/2)$. Their absolute values are bounded by the corresponding positive translation forms on $|\widehat f|$. The cutoff argument again handles the singular integral. At $a=q(u)$ the dominance is strict for any $f\ne0$ if $\omega\ne0$, since $1-|\cos(\omega t/2)|>0$ almost everywhere and small translations have positive overlap on the absolute values. On compact sets of such frequencies the real-part lower bound is uniformly positive on unit vectors. In detail the real-part operator has compact resolvent and varies by bounded norm-continuous differences, so its minimum is attained and continuous. This gives a uniform gap also slightly to the right of $q(u)$, independently of $p$. Coercivity of the real part gives invertibility, by the same bound on the adjoint. At $\omega=0,\ a=q(u)$ the only failure of invertibility is $p=0$. Otherwise a null vector would be a real-axis ground vector up to phase, and $pJf=0$ is impossible. The compact-resolvent Fredholm alternative applies since all these differences are bounded.

**Bounds at infinity.** In the next estimates $u$ ranges over a sufficiently small closed interval about 1. Constants can be chosen uniform there. With $W_z=J_0+V_z$ as in the source argument, (19) gives
$$
 \operatorname{Re}V_z(w)=
 [V_u(w-\omega/2)+V_u(w+\omega/2)]/2
 \ \ge c_0(|w|^{2/3}+|\omega|^{2/3})-C_0 .
$$
Also $\|V_z-V_u\|_\infty\le C_1(1+|\omega|^{2/3})$ by bounding the phase difference by $\min(2,|\omega|t/2)$ in (19). The $w$ derivative of $V_z$ and the complex box norm are uniformly bounded. For $|\omega|$ sufficiently large, allow $0\le a\le c_2|\omega|^{2/3}$ with $c_2>0$ sufficiently small. For bounded $\omega$, allow $a$ in a fixed bounded interval. Write $P=1+|p|+|\omega|^{2/3}$. For $P$ large in these ranges,
$$
 \|H(z,Q)^{-1}\|\le C/P,\qquad
 |W_z(w)-a-ip|\ge c(P+|w|^{2/3}).
 \tag{27}
$$
For $|p|\le C_2(1+|\omega|^{2/3})$ and large $P$ use the real part. For larger $|p|$ choose $C_2$ large and perturb the diagonal self-adjoint operator $K+W_u$ shifted by $-ipJ$, whose inverse has norm at most $1/|p|$. For the scalar denominator combine the imaginary-part bound in this latter range with the real-part bound for large $|w|$.

Let $L_R(z,Q)=\langle g_R,H(z,Q)^{-1}g_R\rangle$. Although $L_R$ itself need not have a finite constant-source limit, the twice differentiated function does. For $R\ge1$, the trial vector $g_R/(W_z-a-ip)$ has $H^1$ norm $O(P^{-1/4})$ in (27), by integrating $(P+|w|^{2/3})^{-2}$ and using the uniform derivative bounds. Correcting its residual from $K$ and the box as in Section 7.2 gives $\|H(z,Q)^{-1}g_R\|=O(P^{-1/4})$, and likewise for the adjoint. Hence
$$
 |\partial_Q^2 L_R(z,Q)|\le C P^{-3/2}.
 \tag{28}
$$
Indeed the differentiated inverse is $2H^{-1}JH^{-1}JH^{-1}$. On compact invertible sets use $g_R/W_u$ instead, treating all remaining bounded terms as part of the residual. These arguments also give locally uniform convergence of both inverse images and of the differentiated function as $R\to\infty$, by dominated convergence in $H^1$. For a fixed smaller $R>0$ the estimates hold with adjusted constants.

**Inversion and the leading pole.** Denote the time transform of ${\cal R}_Z$ by $m_z(Z)$. For finite $R$ one has
$$
 m_z(Z)=\frac{1}{2\pi Z^2}
 \int_{\mathbb R} e^{-ipZ}\partial_Q^2 L_R(z,ip)\,dp,\qquad Z>0 .
 \tag{29}
$$
For real $z$ this follows by spatial inversion in distributions, since two spatial-transform derivatives multiply the measure by $Z^2$, and (28) makes the inverse continuous. Both sides are holomorphic in the open strip of real parts near 1 by Section 7.4 and locally uniform integrable bounds, hence agree there. For $R=\infty$ use the limit of the differentiated function by (28) and the same real-axis identity.

For sufficiently small $|\omega|$ one may shift the $Q$ line to $a=q(u)+\delta$ for a fixed small $\delta>0$, crossing just the pole $Q=q(z)$. To justify this, (27) excludes all large $|p|$. At $\omega=0$ the strip $0\le a\le q(u)$ has only the one singularity by positivity and the boundary argument. On the compact remainder away from it use openness of invertibility and a finite cover. In its neighborhood elimination on the gapped complement gives an analytic scalar denominator with nonzero $Q$ derivative, hence exactly one simple root for the undifferentiated inverse. Shrink the real $u$ interval and $|\omega|$ if necessary. For finite $R$ the singular part of $L_R$ is $d_z/(q(z)-Q)$, with $d_z$ analytic and equal to (22)'s coefficient on the real axis. For $R=\infty$ the differentiated singular part remains $2d_z/(q(z)-Q)^3$, by uniform convergence on a small enclosing circle and extraction of Laurent coefficients. The shifted line integral is $O(Z^{-2}e^{-(q(u)+\delta)Z})$ for $Z\ge1$, and the residue after division by $Z^2$ gives
$$
 m_z(Z)=d_z e^{-q(z)Z}+O(Z^{-2}e^{-(q(u)+\delta)Z}).
$$
For the remaining bounded $|\omega|$ away from zero use the uniform real-part gap to shift a possibly smaller positive distance past $q(u)$ with no pole. At large $|\omega|$ shift to $a=c_2|\omega|^{2/3}$. The bound is then $O(Z^{-2} e^{-c_2|\omega|^{2/3} Z})$ by (28). All shifts follow by rectangular contours with horizontal ends vanishing by (28). In particular $m_{u+i\omega}(Z)$ is integrable in $\omega$ for each $Z>0$.

Time Fourier inversion now gives a continuous density. For small $\omega$,
$$
 q(u+i\omega)=q(u)+i\omega q'(u)-\tfrac12\omega^2 q''(u)+O(|\omega|^3).
$$
Thus $\int|m_{u+i\omega}(Z)|\,d\omega=O(Z^{-1/2}e^{-q(u)Z})$ for $Z\ge1$. Taking $u=1+\eta$ as in (23) gives the claimed pointwise suppression. At $\tau=q'(u)Z$ the linear phase cancels, and rescaling by $\omega\sqrt Z$ in the inverse integral with a Gaussian majorant proves (26). For $u>1$ near 1 these are rays just inside (4), and the retarded exponent lies strictly below the linear pole by strict concavity. This establishes a genuine saddle contribution in the specified ladder, independently of treating its growing part as a single fitted mode.

## 8. Size of this finite-flavor correction

Specify a Gaussian ensemble by taking independent real normal coordinates of variance $g^2$ in a real orthonormal basis of the Hermitian $N\times N$ matrices with inner product $\operatorname{Tr}(XY)$. Then $\mathbb E |(g_a)_{ij}|^2=g^2$. For $2\le M\le d_f=N^2$ the Gram matrix is positive definite almost surely. The first matrix has simple spectrum almost surely by the discriminant polynomial. In its eigenbasis every off-diagonal entry of the independent second matrix is nonzero almost surely, forcing the common commutant to be scalar. This checks the sample hypotheses of Section 4.

Let $Y_f$ be the $d_f\times M$ matrix of independent standard normal coordinates. Then $W=Y_f^tY_f/d_f$. Set $p=M$, $d=d_f$ just in this section, $E_j=p^{-1}\operatorname{Tr}(W-I)^j$. The exact expectations are
$$
\begin{aligned}
 \mathbb E E_1&=0,\qquad \mathbb E E_2=(p+1)/d,\\
 \mathbb E E_3&=(p^2+3p+4)/d^2,\\
 \mathbb E E_4&=(2p^2+5p+5)/d^2+(p^3+6p^2+21p+20)/d^3 .
\end{aligned}
\tag{30}
$$
For a derivation take a cycle of $k$ factors of $W$ in a trace. The $2k$ Gaussian variables are $(i_l,j_l),(i_l,j_{l+1})$, $0\le l<k$ cyclically. Sum over perfect pairings, equating both labels in each pair. With $b$ free row classes and $a$ free column classes the contribution is $d^{b-k}p^{a-1}$ after normalization. Apply the binomial expansion of $(W-I)^j$. This is the complete enumeration implemented by the functions raw and moments in the verifier, including all 105 pairings at $k=4$.

Taylor expansion at 1 on $x\ge0$ gives
$$
 x^{2/3}=1+\tfrac23(x-1)-\tfrac19(x-1)^2+\tfrac4{81}(x-1)^3+O((x-1)^4)
$$
with global absolute remainder constant by continuity away from 1 and the limit at infinity. This and (30) prove the mean estimate (2). For fluctuations use the Gaussian Poincaré inequality $\operatorname{Var}f\le\mathbb E\|\nabla f\|^2$ for polynomials (expand in orthonormal product Hermites, with each positive-degree variance term weighted by its degree on the right). For $j=2,3$,
$$
 \operatorname{Var}E_j\le \frac{4j^2}{pd}
 \mathbb E\left[p^{-1}\operatorname{Tr}W(W-I)^{2j-2}\right].
 \tag{31}
$$
This follows by differentiating the trace, with gradient $2jY_f(W-I)^{j-1}/(pd)$. For $j=2$ the expectation is $O(N^{-1})$ by (30). For $j=3$ it is $o(1)$. This follows from the pairing formula at fixed order. For $k\le5$ the normalized raw trace has expectation $1+O(p/d+1/d)$. Indeed the cycle with paired edges identified remains connected and has at most $k$ distinct edges, so $a+b\le k+1$. With $b=k$ the unique pairing pairs within each row and gives 1, and the rest cost $O(p/d)$ for $p\le d$. The constant terms cancel in $W(W-I)^4$. Thus both centered fluctuations are $o_P(N^{-3/2})$. The Taylor remainder is also of this size by (30) and Markov's inequality. Finally $E_1$ is an average of $pd$ independent squared standard normals minus one. The ordinary central limit theorem proves (2).

Consequently the sample pole scale in this sector has a negative relative bias $-r/(9N)+O(N^{-2})$, while the ratio of the two velocities tested in (3) is unchanged **sample by sample**. In particular $(A-1)\log N\to0$ in probability. At logarithmic times on compact interior rays this rescaling alone has vanishing relative effect on the exponential, even though the inverse length itself has an order $1/N$ shift. This calculation uses the Gaussian law, which goes beyond specifying just a variance.

### An averaging qualification

For the Gaussian law the isolated positive pole term of (21) at $u=1$ is $d_1 e^{-q_* A X}$. Averaging it at fixed $N$ does not give an isolated pole. Write $R_0=\operatorname{Tr}W/p$, $W=R_0\widetilde W$, $B_0=p^{-1}\operatorname{Tr}\widetilde W^{2/3}$. By radial symmetry $pd R_0$ is chi-squared with $pd$ degrees of freedom, independent of $\widetilde W$. Concavity and subadditivity give $p^{-1/3}\le B_0\le1$. Conditional on $B_0$, $A=B_0 R_0^{2/3}$ has density
$$
 f(a\mid B_0)=\frac{3\nu^\nu}{2\Gamma(\nu)}
 a^{3\nu/2-1} B_0^{-3\nu/2} \exp[-\nu(a/B_0)^{3/2}],\qquad
 a>0,\quad \nu=pd/2 .
$$
In particular the averaged pole term has a power tail proportional to $X^{-3pd/4}$ as $X\to\infty$ at fixed $N$, by substituting $a=y/X$ and dominated convergence. Its unilateral spatial transform for $\operatorname{Re}q<0$ is the continuous mixture $d_1\mathbb E[(q_* A-q)^{-1}]$. There is no atom at the putative pole. Indeed the imaginary part at $q=x+i\epsilon$, $x>0$, tends to $\pi d_1 f_A(x/q_*)/q_*$ by the Cauchy approximate identity, with opposite boundary value from below. This observation concerns only the isolated linear pole term. A finite-sample momentum pole and a pole of the ensemble average are distinct questions.

The same power tail holds for the full averaged $m_1(A X)$ in (21), since all summands are positive. Put $\beta_0=3pd/4$. Each term multiplied by $X^{\beta_0}$ is bounded in expectation by a constant at fixed $N$ times $|c_j|^2\alpha_j^{\beta_0-1}$ by the density formula. This is summable even for the limiting source since $\beta_0\ge 3$ and $\sum\alpha_j^2|c_j|^2<\infty$. In particular, taking the long-distance limit first in the averaged ladder changes its interpretation.

**Averaging on logarithmic time scales.** In contrast, suppose $X/\tau$ remains in a compact subset of (4) with $A$ replaced by 1, $\tau\to\infty$, $\tau\le C_*\log N$ for any fixed $C_*$. Then
$$
 \frac{\mathbb E S_{\rm lin}(\tau,A X)}{(2d_1/\pi)e^{\tau-q_*X}}=
 1+\frac{q_*X(p+1)}{9d}
 +O\!\left(\frac{X+X^2}{N^2}\right)+O(e^{-\gamma'\tau}) .
 \tag{32}
$$
The last error need not be smaller than the bias. Here is a proof that controls the rare small couplings in this statement. A $1/4$-net of the real unit sphere in $p$ dimensions has at most $9^p$ elements by the disjoint-ball volume argument for a maximal separated subset. For symmetric $D$ the maximum absolute quadratic form on the net is at least $\|D\|/2$, by approximating a unit extremizer. Each fixed unit vector tests $W$ as a normalized chi-square of $d$ degrees. For $0<\delta<1$ its deviation probability is at most $2\exp(-d\delta^2/8)$, by optimizing Markov's inequality with the moment generating function $(1-2t)^{-d/2}$ and using $\delta-\log(1+\delta)\ge\delta^2/4$, $-\delta-\log(1-\delta)\ge\delta^2/2$. Therefore $\|W-I\|\le N^{-1/4}$ except on an event of probability $\le 2\cdot 9^p e^{-N^{3/2}/32}$.

On the good event $|A-1|\le 2N^{-1/4}$ for large $N$, so (25) is uniform there and $e^{-q_*X(A-1)}$ admits a linear expansion with remainder bounded by a constant times $X^2(A-1)^2$. We have $\mathbb E(A-1)^2=O(N^{-2})$. Taylor to first order with global quadratic remainder bounds it by a constant times $\mathbb E(E_1^2+E_2^2)$, and $E_2^2\le E_4$. On the exceptional event use (23) and $m_1(Z)\le C Z^{-3}$ from (21) with the summable squared modified coefficients. By $A\ge p^{-1/3}R_0^{2/3}$, $\mathbb E A^{-6}\le p^2\mathbb E R_0^{-4}=O(p^2)$, using the gamma integral for sufficiently large $N$. Cauchy-Schwarz then makes the exceptional contribution smaller than any inverse power of $N$ even after multiplication by $e^{q_*X}$. Combining with (2) gives (32). The corresponding averaged retarded **bin** is exponentially suppressed relative to the leading term by (24) on the good event and by $\int_{\tau-h}^{\tau+h}{\cal R}_Z(dt')\le e^{\tau+h}m_1(Z)$ on the exceptional event.

## 9. Dependencies, limitations and what remains open

The analytic tools used above are the spectral theorem for compact self-adjoint operators, coercive closed form representation, monotone form convergence for increasing nonnegative forms, the $L^2$ compactness criterion by tight spatial and Fourier tails, bounded analytic perturbation at a simple isolated eigenvalue, Fourier inversion and uniqueness, weak compactness and the continuity theorem for finite measures, holomorphic continuation, the Fredholm alternative, the beta and gamma integrals, Wick's formula and the classical independent-variable central limit theorem. Gaussian Poincaré is used only in its polynomial version as explained above. The operator estimates and the reduction are proved here. The program checks the finite arithmetic certificate, sample algebra and moment enumeration. It does not verify the functional analysis or any identification of the ladder with the exact metal.

The missing step is a controlled comparison with the **finite-$N$ microscopic four-point function**. Three issues remain.

* The discarded self-energy and two-particle irreducible vertex diagrams may contribute at the same order as (2). The regulator was removed at fixed sample with a matrix critical subtraction. Neither uniform infrared control of the other diagrams nor survival of the assumed normal state is proved. A $q$-dependent correction, a new low mode, an amplitude zero, or loss of the positivity used in Section 7 is outside the error budget in (16).
* The normal momentum calculation is at $p_y=0$. To use it for a point at $(x,0)$ one must control transverse momenta, including possible effects of patch cutoffs. The pole found by evaluating a regular OTOC and a pole in the growing part of one charge-resolved square are different claims. Equation (5) retains the time-ordered pieces and the second charge sector exactly. A proof for the physical square needs that matching, including the precision of the remainder. Dropping the background in (5) without a bound could invalidate (7) for the putative growing part.
* The order of large time, large flavor number and saturation matters. The future-time concentration in Section 7.4 makes a pointwise early-time ladder approximation insufficient for the thermal convolution. No uniform pre-saturation expansion of the exact response is supplied here.

Thus the displayed corrections preserve maximal growth **in the thermally convolved linear sector** with a computable spatial shift, and that same leading term is absent in the retarded ladder on those rays. Whether the microscopic finite-flavor theory has the maximal sector requested in [PC-14183](https://openrsi.foundation/openrsi-physics/commons/p/PC-014183/) remains open.

