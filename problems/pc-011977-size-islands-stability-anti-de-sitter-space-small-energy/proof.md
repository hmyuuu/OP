# A polynomial lifetime bound near the lowest spherical scalar mode of AdS₄

**Partial Result for [Physics Commons PC-11977](https://openrsi.foundation/openrsi-physics/commons/p/PC-011977/).**

## 1. Statement

Use boundary time, unit AdS radius, $4\pi G=1$, a real massless field, spherical symmetry and the normalizable, reflecting branch with zero boundary value. Write $M$ for the conserved mass parameter in $1+r^2-M/r$ at infinity. The radius is $r=\tan x$. A convention using $2M_{\rm ADM}$ for this parameter only changes constants.

Let $U=\tan x\,(\Phi,\Pi)$ be the pair of scalar Cauchy data specified in §2. Write $P_j$ for the orthogonal projection onto the two real quadratures of mode $j$ in $L^2(dx)$, $\omega_j=3+2j$, $P=P_0,\ Q=1-P$, and set
$$
 \|U\|_k^2=\sum_{j\ge0}\omega_j^{2k}\|P_jU\|_{L^2}^2,\qquad
 X^k=\{U\in L^2((0,b),\mathbb R^2):\|U\|_k<\infty\},\quad b=\pi/2.
$$
The modal weights here apply to the **energy variables**. For $U_0\ne0$ define
$$
 e=\|U_0\|_0,\qquad
 d=\frac{\|QU_0\|_3}{27e}.
$$

**Theorem.** There are absolute positive constants $e_*,d_*,c,C$ such that whenever $0<e<e_*,\ d<d_*$, the exact evolution has a unique regular solution in $C X^3\cap C^1 X^2$ on
$$
 |t|\le \frac{c}{M(d+M)}.                                      \tag{1}
$$
Throughout this interval,
$$
 \|QU(t)\|_3\le C\sqrt M(d+M),\quad
 \|U(t)\|_3\le C\sqrt M,\quad
 |1-A|+|\delta|\le CM,\qquad A>1/2.                         \tag{2}
$$
In particular there is no marginally trapped or trapped round sphere. Outgoing radial light rays reach the conformal boundary from every point whose time is at least $2\pi$ before the right endpoint, after decreasing $e_*$ if necessary. The corresponding backward statement also holds. In (1)–(2) one can equivalently use $e^2$ for $M$, up to absolute constants.

For every fixed $S>0$, a relatively open set of directions of size independent of $M$ thus survives to $S/M$ for sufficiently small $M$. For $d=O(M)$ the time guaranteed is of order $M^{-2}$. Section 8 gives a measure bound, including the two-mode case. No sharpness of these lower bounds is asserted.

**Scope and inputs.** We use the standard spherical reduction of the Einstein–scalar equations as the physical input, specified below. The analytic tools taken for granted are elementary Hilbert space spectral theory for an orthonormal basis, polynomial density, one-dimensional Sobolev embedding, traces, multiplication, compactness and interpolation, the elementary integral inequalities of Cauchy–Schwarz, Minkowski, Hardy and Gronwall, finite-dimensional ODE existence and uniqueness, the contraction principle, Arzelà–Ascoli, elementary Gaussian integration and dominated convergence. We give the local evolution and continuation argument in the norms used. We assume neither the existence of a nonlinear periodic solution nor a long-time approximation theorem. The estimates have unspecified absolute constants. Only finite algebraic certificates are checked by the accompanying program.

The proof has two different cancellations. A fifth-order approximate invariant graph makes the forcing transverse to the ground plane of order seven. A corrected transverse energy removes a term of size $e^2$ in the logarithmic growth rate. In the latter step a local multiplier is needed before time averaging, since a general bounded quadratic form cannot be differentiated along a first-order quasilinear evolution without a potential loss of one derivative.

## 2. Equations and free spectrum

Let $b=\pi/2,\ s=\sin x,\ l=\cos x,\ \nu=l^3/s,\ q=1/(sl)$. On $0<x<b$ use the metric and fields
$$
 ds_g^2=l^{-2}(-Ae^{-2\delta}dt^2+A^{-1}dx^2+s^2d\Omega_2^2),\qquad
 h=Ae^{-\delta},\quad \Phi=\phi_x,\quad \Pi=h^{-1}\phi_t,\quad
 U=(u,v)^t=\tan x\,(\Phi,\Pi)^t .
$$
The standard reduction, e.g. [equations (3)–(6) of arXiv:1104.3702](https://arxiv.org/pdf/1104.3702), with time reparametrized to $\delta(b)=0$, gives
$$
 \Phi_t=(h\Pi)',\quad \Pi_t=\tan^{-2}x\,(\tan^2 x\, h\Phi)',\quad
 A=1-\nu m,\quad m'=A|U|^2,\quad m(0)=0,\quad \delta'=-\nu|U|^2 .
$$
Primes on spatial functions denote $x$-derivatives. Let
$$
 S_1=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 D=\operatorname{diag}(1,-1),\quad L=S_1\partial_x+qJ .
$$
Then $U_t=L(hU)$. Writing $R=|U|^2,\ p=\exp(-\int_x^b\nu R)$, we have $(mp)'=pR$, hence
$$
 Kf(x)=\int_0^b\nu(\max(x,y))f(y)\,dy,\qquad
 h=1-K(pR),\qquad h'=-\nu'\int_0^x pR,\qquad M=m(b)=\int_0^b pR.       \tag{3}
$$
These formulas are exact. The time constraint $m_t=2Ah\,uv$ follows by differentiating $m'$ and using $R_t=2h(uv)'+4h'uv$. Indeed $2Ah\,uv$ solves the resulting linear equation for $m_t$ with zero initial value at the center since $h'/h=A'/A+\nu R$. Thus $M$ is constant. Reconstruction by $\phi=-\int_x^b\cot y\,u(y)\,dy$ gives $\phi_t=h\Pi$.

For a check on this physical input, in the area radius $r$ put $B=(1+r^2)A=1+r^2-m/r$. Then the time and radial metric entries are $-B e^{-2\delta},B^{-1}$. The spherical component identities for the Einstein tensor are
$$
 G^t{}_t=B_r/r+(B-1)/r^2,\quad
 G^r{}_r-G^t{}_t=-2B\delta_r/r,\quad
 G_{tr}=-B_t/(rB).
$$
With $G_{\mu\nu}-3g_{\mu\nu}=2\phi_\mu\phi_\nu-g_{\mu\nu}|\nabla\phi|_g^2$, these give $m_r=r^2 H,\ \delta_r=-rH/B,\ m_t=2r^2 B\phi_t\phi_r$ where $H=B\phi_r^2+e^{2\delta}\phi_t^2/B$. Substitution of $dr/dx=1+r^2$ gives precisely the two radial constraints and the time constraint above. The divergence form of the wave equation gives the equation for $\Pi$, while commuting the scalar derivatives gives the one for $\Phi$. The angular equation follows from the contracted Bianchi identity and stress conservation, since after these other equations the divergence in the radial direction of the residual is $-2/r$ times its sole remaining mixed angular component. This use of the standard spherical identities is local for $r>0$, with the center recovered by continuity. The divergence identity also holds distributionally for $C^2$ metrics by smooth local approximation.

Here is a useful choice of unnormalized complex eigenvectors. With $z=l^2$ set
$$
 V_n=(s^2 l\,a_n(z),-i s l^2\,b_n(z))^t,\qquad LV_n=i\omega_n V_n .
$$
The eigenvalue equation is exactly
$$
 3a_n-2(1-z)a_n'=\omega_n b_n,\qquad
 3b_n+2z b_n'=\omega_n a_n .                                      \tag{4}
$$
Both polynomials are monic of degree $n$. Starting with $[z^n]a_n=1$, the downward recursion for the coefficients is
$$
 a_{n,j}=\frac{-2(j+1)(2j+3)}{\omega_n^2-(2j+3)^2}\,a_{n,j+1}
 \quad (j<n).
$$
Define $b_n$ by (4). Their subleading coefficients $\alpha_n,\beta_n$ are $-n(\omega_n-2)/(2(\omega_n-1))$ and $-n\omega_n/(2(\omega_n-1))$, respectively, both taken as zero at $n=0$. In particular $\alpha_n+\beta_n=-n$.

The vectors $V_n,\overline{V_n}$ are orthogonal by integration by parts and distinct eigenvalues. Taking their sums and differences proves separate polynomial orthogonality with weights $s^4l^2\,dx,\ s^2l^4\,dx$ and equal squared component norms for a fixed $n$. Completeness follows since polynomials in $z$ are dense for either finite weight and the prefactors are nonzero in the interior. This defines the skew-adjoint realization of $L$ by diagonalization, its real group $T_t=\exp(tL)$ of period $2\pi$, and the projections used in §1. In particular $\|W\|_k=\|L^k W\|_0$. Complexification uses the Hermitian inner product, conjugate-linear first. Dots in polynomial identities extend the real dot product bilinearly.

## 3. Domains, radial estimates and continuation

### 3.1. The endpoint conditions

For $1\le k\le4$, $X^k$ is $H^k(0,b)^2$ with the following cumulative trace conditions, with equivalent norms.

| Added at $k$ | At $0$ | At $b$ |
|---|---|---|
| 1 | $u=v=0$ | $u=v=0$ |
| 2 | $u'=0$ | $v'=0$ |
| 3 | $v''=0$ | $u''=0$ |
| 4 | $u'''=0$ | $v'''=0$ |

For the first row, on finite mode sums use
$$
 L^2=\partial_x^2-V,\qquad V=\operatorname{diag}(2/s^2,2/l^2).
$$
Integration by parts controls $H^1_0$ by $\|LW\|_0$. Conversely Hardy's inequality gives $LW\in L^2$ on $H^1_0$ and testing on the eigenvectors gives membership in $X^1$.

For clarity, the higher derivative estimate used in the induction is $\|W\|_{H^{j+1}}\lesssim\|LW\|_{H^j}+\|W\|_0$ for finite sums, $1\le j\le3$. Write $f=LW$. Near 0,
$$
 u=\cot x\int_0^x\tan y\, f_2(y)\,dy,\qquad
 v=\tan x\left(C_0+\int_{x_0}^x\cot y\, f_1(y)\,dy\right)
$$
with $x_0$ fixed in the interior and $C_0$ controlled by the first-row estimate. Thus $u/x$ is a smooth factor times a dilation integral $\int_0^1 t\,(\tan(tx)/(tx))f_2(tx)\,dt$, bounded in $H^j$ by Minkowski. The integral in $v/x$ has derivative bounded in $H^{j-1}$ since $f_1(0)=0$ and $f_1/x=\int_0^1 f_1'(tx)\,dt$. The same estimates hold at $b$ after reflection and interchange. The first-order equations now give the asserted gain. Passage by completion and the recursion $W\in X^{j+1}$ iff $W\in X^1,\ LW\in X^j$ give exactly the table. In checking the recursion, $q=1/x+O(x)$ at 0 with an odd Laurent series, so $v'-qv$ cancels the linear term of $v$ and $u'+qu$ doubles the linear coefficient of $u$. The next two derivative tests give $v''(0)=0,\ u'''(0)=0$. Reflection gives the other end. Division by the endpoint distance as above proves the converse for Sobolev functions as well.

### 3.2. Bounds for the metric

All bounds below are local on a fixed small ball. The map $U\mapsto h-1$ is analytic $X^j\to H^{j+1}$, $j=2,3$, with norm $O(\|U\|_j^2)$ and $h'(0)=h'(b)=0$. Indeed at 0, $U/x\in H^{j-1}$ gives $p\in H^j$ by (3). Write $pR=x^2 B,\ -\nu'=x^{-2}d_0(x)$, with $B\in H^{j-1}$ and $d_0$ smooth. Then
$$
 h'=x d_0 I_B,\qquad I_B=\int_0^1 t^2 B(tx)\,dt,\qquad
 x I_B'=B-3I_B .
$$
Thus $h''\in H^{j-1}$ with the claimed bound. Away from 0 this is immediate from (3), and $\nu'(b)=0$. Products, the exponential series and the same bounds for multilinear terms prove analyticity. Formula (3) gives
$$
 h=1+h_2(U,U)+h_4(U)+O_{H^4}(\|U\|_3^6),\quad
 h_2(F,W)=-K(F\cdot W),\quad
 h_4(U)=K\left(R\int_x^b\nu R\right).                               \tag{5}
$$
The trace table implies that scalar $H^4$ multipliers with vanishing first derivatives at both ends preserve $X^k,\ 1\le k\le4$. Analogously $H^3$ suffices up to $k=3$.

One mixed estimate will be important. For $g=Pg$ and $W\in X^2$,
$$
 \|h_2(g,W)g\|_4\lesssim \|g\|_0^2\|W\|_2 .                          \tag{6}
$$
Indeed near 0 the corresponding $B=(g/x)\cdot(W/x)$ is in $H^1$ and $x B''\in L^2$ with the stated linear bounds in $g,W$, since $x(W/x)''=W''-2(W/x)'$. Differentiating the formula for $h''$ twice gives $x\,\partial_x^4 h_2\in L^2$. To see this for $I_B$, use $x I_B''=B'-4I_B'$. Multiplication by $g=O(x)$ supplies the missing factor. Away from 0 two derivatives of $g\cdot W$ suffice. The product has the required traces by $h_2'=0$ at the ends and the table. These calculations can first be made on finite sums and extended by density.

### 3.3. High derivative estimate

For a real scalar $f\in H^4$ with $f'=0$ at both endpoints and $W\in X^4$, put $Z=L^3W$. Then
$$
 L^4(fW)= f LZ+4f'S_1 Z+E_f W,\qquad
 \|E_f W\|_0\lesssim \|f\|_{H^4}\|W\|_2 .                            \tag{7}
$$
In fact $[L^2,f]=2f'\partial_x+f''$, so
$$
 [L^4,f]=4f'\partial_x L^2+2f''L^2+
 4f''\partial_x^2+4f'''\partial_x+f''''+2f'V'.
$$
Replace $\partial_x L^2$ by $S_1 L^3-q S_1 J L^2$. The factor $q f'$ is bounded. The worst term $f'V'W$ requires $u/x^2,\ v/(b-x)^2\in L^2$, which follows by Hardy twice from the second row of the table, or by the integral Taylor formula. All other terms follow from Sobolev embedding. In particular the remainder in (7) extends to $X^2$. For $Z\in X^1$,
$$
 2\langle Z,fLZ\rangle=-\langle Z,f'S_1 Z\rangle                      \tag{8}
$$
on the real space.

### 3.4. Local evolution

We include details because a lifetime result needs a continuation criterion. Spectrally project the right side $L(h(U)U)$ and the initial data onto modes through $N$. With $Z=L^3U$ the projection drops out of the norm derivative. Equations (7)–(8) with $f=h-1$ imply
$$
 \big|(\|U\|_3^2)'\big|\lesssim\|U\|_3^4 .
$$
Here the prime on a time-dependent number means time derivative. The projected ODEs therefore have a common interval on a small $X^3$ ball, with time derivatives bounded in $X^2$. By compactness in $X^2$ a subsequence converges in $C X^2$, bounded and weakly continuous in $X^3$ in the limit (test finite sums, then use density). The equation passes in $X^1$ by §3.2. The right side belongs to $L^\infty X^2$.

For uniqueness, the difference $W$ has right side $L(h(U)W)+L((h(U)-h(\widetilde U))\widetilde U)$. The second term is bounded in $X^2$ by $C\|W\|_2$ by §3.2. In the first term, $[L^3,h]=L[L^2,h]+[L,h]L^2$ maps $X^2$ boundedly to $L^2$, since $2h'W'+h''W\in H^1_0$. Taking the $X^2$ energy and applying (8) proves uniqueness. The time derivatives in $X^2$ justify this identity almost everywhere.

We record the justification for top-order energy identities, also used in §7. With $Z=L^3U\in L^\infty L^2$, (7) gives the equation for $Z$ in the dual of $X^1$ by density. Use $J_n=(1-L/n)^{-1}$, a real contraction converging strongly to the identity and mapping $L^2$ into $X^1$. For the only unbounded term the error is
$$
 [J_n,h]LZ=J_n [L,h](L/n)J_n Z,\qquad [L,h]=S_1h'.
$$
It is uniformly bounded in $L^2$ and tends strongly to zero, by the spectral formula for $(L/n)J_n$. This holds also with $Q$ applied since it commutes with $J_n$. Thus $J_n Z$ is absolutely continuous in $L^2$ and satisfies the regularized equation with an error tending to zero in time-integrated $L^2$ on compact intervals. Applying (8) and passing to the limit gives the integrated norm identity at every pair of times, using weak continuity for the pointwise representative. Continuity of the norm plus weak continuity gives $C X^3$, hence $C^1 X^2$ by the equation. The common local time and uniqueness allow continuation as long as the norm stays in a smaller ball.

These solutions give classical fields in the interior, including a regular center. In detail $U\in C H^3,\ U_t\in C H^2,\ U_{tt}\in C H^1$ by differentiation of (3) and the equation. Division by $x$ at the center gives $C^1$ first derivatives of $\phi$ with $\Phi(0)=\Pi_x(0)=0$ by the traces. The radial metric coefficients are twice continuously differentiable there by (3) and the time constraint, $A-1=O(x^2)$ and $\delta_x(0)=0$. For the second time derivative of $\delta$, the term $\nu U\cdot U_{tt}$ is integrable and continuous in time in $L^1$ since $U/x$ is bounded. In Cartesian center coordinates the anisotropic radial coefficient is a $C^2$ function vanishing to second order times $x_i x_j/|x|^2$, which extends $C^2$ by Taylor expansion and the vanishing traces. At $b$, $u=O(b-x), v=O((b-x)^2)$, so $\phi,\Pi=O((b-x)^3)$ and the mass flux vanishes. Infinite-order smoothness at the conformal boundary is unnecessary here.

## 4. Cubic cancellation for the entire ladder

For two densities let $\mathcal B(F,H)=\int F K H\,dx$, bilinear and symmetric. If $F_*= \int_0^x F,\ H_*=\int_0^x H$, then
$$
 \mathcal B(F,H)=\int_0^b(-\nu') F_*H_*\,dx .                         \tag{9}
$$
This follows by integrating the kernel in (3) from $\max(x,y)$ to $b$. For any three nonnegative indices $i,j,k$ and $d'=i+j+k+3$, we claim
$$
 \mathcal B(V_i\cdot V_j,V_k\cdot\overline{V_{d'}})=0.                 \tag{10}
$$
This is a version of the gravitational selection rule studied in [arXiv:1407.6273](https://arxiv.org/abs/1407.6273). We prove the needed identity directly for each partition.

For signed frequencies $\lambda,\mu$ and corresponding vectors $F,H$, the equation for $L$ gives
$(F^t S_1 H)'=i(\lambda+\mu)F\cdot H$. The two sums in (10) are nonzero and opposite. On substituting the primitives into (9), dropping a nonzero overall constant and using $-\nu'=l^2(3-2z)/s^2$, it suffices to show
$$
 \int_0^b s^4 l^8(3-2z)\,Y\,(b_k a_{d'}-a_k b_{d'})\,dx=0,\qquad
 Y=a_i b_j+b_i a_j .
$$
The respective polynomials paired with $a_{d'}, b_{d'}$ in their own weights are
$$
 F=z^3(3-2z)Y b_k,\qquad H=(1-z)z^2(3-2z)Y a_k ,
$$
with a minus between their integrals. Both have degree $d'+1$ and leading coefficients $-4,4$. With absent coefficients taken as zero, the coefficient just below the leading one in $Y$ is $Y_*=-i-j$ (here $i$ is the mode index). Subtract the degree $d'+1$ monic orthogonal terms with their respective coefficients. By equal component norms the difference, divided by the common squared norm, is
$$
 \begin{aligned}
 [z^{d'}](F-H)+4(\alpha_{d'+1}+\beta_{d'+1})
 &=16-4Y_*-4(\alpha_k+\beta_k)+4(\alpha_{d'+1}+\beta_{d'+1})\\
 &=16+4(i+j+k)-4(d'+1)=0 .
 \end{aligned}
$$
This proves (10) including all zero-index cases.

Write the nonlinear part of the vector field as
$$
 \mathcal N(U)=L((h-1)U)=N_3(U)+N_5(U)+O_{X^3}(\|U\|_4^7),\quad
 N_3(U)=L(h_2(U,U)U),\quad N_5(U)=L(h_4(U)U)
$$
for small $X^4$ data. The derivative $N_3'(g)=L T(g)$ has
$$
 T(g)W=h_2(g,g)W+2h_2(g,W)g .
$$
This operator $T(g)$ on smooth fields is symmetric for real $g$ by (9). Pairing a cubic coefficient with an output eigenvector moves $L$ to the output, leaving the three pairings in (10) and their permutations when three frequencies sum to the fourth. Complex conjugation and symmetry cover every placement of the lone sign.

In particular, for $g=Pg$, and a finite sum $W=QW$, put $g_t^0=T_tg,\ W_t^0=T_t W$, where the subscript on the free group distinguishes it from the multiplier $T(g)$. We have
$$
 \mathop{\mathrm{avg}}_{0\le t\le2\pi}
 2\langle L^3W_t^0,L^3 Q N_3'(g_t^0)W_t^0\rangle=0 .                  \tag{11}
$$
Indeed the two ground factors have total frequency $0,\pm6$. Between transverse signed frequencies of magnitude at least 5, opposite signs cannot differ by 0 or 6. Distinct same-sign frequencies separated by 6 give (10). At equal signed frequencies the averaged multiplier on the one-dimensional complex eigenspace is real by symmetry. Multiplication by the output $i\omega$ contributes zero real part, also with the energy weight $\omega^6$. This proves (11) for real data.

## 5. The transverse forcing through fifth order

We construct a $C^1$ graph $U=g+F(g)$, $g=Pg,\ F=QF$, satisfying
$$
 \|F(g)\|_4\lesssim |g|^3,\quad \|F'(g)\|_{P X^0\to X^4}\lesssim |g|^2,
 \quad
 \|Q\mathcal V(g+F)-F'(g)P\mathcal V(g+F)\|_3\lesssim |g|^7,          \tag{12}
$$
where $|g|=\|g\|_0,\ \mathcal V(U)=LU+\mathcal N(U)$. Only an approximate graph is required.

Let $G(\theta)=\operatorname{Re}(e^{i\theta}V_0)=(s^2l\cos\theta,sl^2\sin\theta)^t$ and use a small plane radius parameter $a$. Seek
$$
 B(a,\theta)=aG+a^3Y+a^5 Z_5,\qquad \Omega=3+\sigma a^2.
$$
We require $\mathcal V(B)-\Omega\partial_\theta B$ to be $O_{X^3}(a^7)$ in $Q$ and $O(a^5)$ in $P$. Thus with $\mathcal D=3\partial_\theta-L$ it suffices to solve
$$
 \mathcal D Y=N_3(G)-\sigma G_\theta,\qquad
 \mathcal D Z_5=Q\{N_5(G)+N_3'(G)Y-\sigma Y_\theta\},\quad PZ_5=0.       \tag{13}
$$
At any fixed time harmonic $m$ the spatial inverse off the kernel maps $X^3$ to $X^4$ since $|3m\mp\omega_j|$ grows linearly at infinity and the other nonzero denominators are integers. Only finitely many time harmonics will occur. This is an infinite spatial inverse, with no finite-mode approximation.

### 5.1. Exact coefficients

For this subsection scale the spatial inner product and $\mathcal B$ by $2/\pi$, leaving $K$ unchanged. Denote the resulting bilinear pairing by $\mathcal B_0$. Write
$$
 F_{ij}^{\pm}=z(1-z)\big[(1-z)a_i a_j\ \pm\ z b_i b_j\big],\quad
 n_j=\tfrac2\pi\int F_{jj}^+ dx .
$$
Thus $F^+_{ij}=V_i\cdot\overline{V_j}$ and $F^-_{ij}=V_i\cdot V_j$. Write $p_0=F_{00}^+,\ q_0=F_{00}^-$. The output at time harmonic 1 projected on $V_0$ in the first equation of (13) vanishes for
$$
 \sigma=-\frac{3}{n_0}
 \left(\frac{\mathcal B_0(p_0,p_0)}2+\frac{\mathcal B_0(q_0,q_0)}4\right).
                                                                    \tag{14}
$$
Indeed $G=(e^{i\theta}V_0+e^{-i\theta}\overline{V_0})/2$, so $G\cdot G$ has constant term $p_0/2$ and harmonic 2 term $q_0/4$. The other possible positive resonance, at harmonic 3, vanishes by (10). Denote by $Y_p$ the resulting solution with kernel coefficients set to zero. It has harmonics $\pm1,\pm3$.

The average diagonal coefficient of $T(G)$ on a transverse $V_j$ is
$$
 J_j=-\frac{\mathcal B_0(p_0,F_{jj}^+)
 +\mathcal B_0(F_{0j}^+,F_{0j}^+)+\mathcal B_0(F_{0j}^-,F_{0j}^-)}{2n_j}. \tag{15}
$$
The first term is from the mean of $h_2(G,G)$. The other two are the two opposite time-frequency pairings in $2h_2(G,V_j)G$.

For $\mathcal B_0(z(1-z)P,z(1-z)H)$ put $\mathcal I(P)=\tfrac2\pi\int z(1-z)P\,dx$ and $\mathcal A P=\tfrac12\int_0^z t^2P(t)\,dt$. Splitting the double integral on its diagonal gives
$$
 \mathcal B_0=\mathcal I(P\mathcal A H+H\mathcal A P),\qquad
 \mathcal I(z^k)=\mu_{k+1}-\mu_{k+2},\qquad
 \mu_k=4^{-k}\binom{2k}{k}.
$$
Here $\nu\,dx=-z\,dz/(2(1-z))$ and the moment formula follows by integration by parts. The exact results are $n_0=1/8,\ \mathcal B_0(p_0,p_0)=7/768,\ \mathcal B_0(q_0,q_0)=1/768,\ \sigma=-15/128$, and

| $m$ | $j$, where $\omega_j=3m$ | $n_j$ | $J_j$ | $\omega_j J_j-m\sigma$ |
|---|---|---|---|---|
| 3 | 3 | $5/262144$ | $-419/10080$ | $-101/4480$ |
| 5 | 6 | $1/234881024$ | $-64613/1647360$ | $-263/109824$ |

### 5.2. Removal of the remaining resonances

Before adding kernel terms, the second right side in (13) has positive harmonics at most 5, all odd. The ground resonance is removed by $Q$. Add to $Y_p$ the real sum of $c_m e^{im\theta}V_j$ and its conjugate for the two rows of the table. In the projection of the second right side on harmonic $m$, mode $V_j$, the change is
$i(\omega_j J_j-m\sigma)c_m$ in the coefficient along $V_j$. There are no other resonant changes. Indeed the shifts by $\pm2$ in time harmonic would require a three-to-one resonance, excluded by (10), including a possible new harmonic 7. The negative harmonics give conjugate equations. Both detunings are nonzero, so choose each complex $c_m$ to cancel the old coefficient. This constructs $Y$, and then $Z_5$ by inversion. All coefficients belong to $X^4$ by (5) and (13). A fifth harmonic at order three is allowed here since the graph needs only one derivative at the origin.

Identify the plane with $aG(\theta)$. The map $aG(\theta)\mapsto PB(a,\theta)$ is identity plus a $C^1$ perturbation of size $O(a^3)$ with derivative $O(a^2)$, by the radial and angular derivative formulas. It is invertible near zero by contraction. Write $QB=F(PB)$. This proves the size statements in (12). Since $Q B_\theta=F'(PB)P B_\theta$, the discarded $O(a^5)$ tangential error contributes only $O_{X^3}(a^7)$ after applying $F'$, proving (12). No convergence of a periodic series is used.

## 6. A bounded correction to the transverse energy

All operators in this section acting on transverse vectors are compressed by $Q$ on both sides, even where these projections are suppressed. The inner product is real. Let $g=Pg,\ W=QW,\ Z=L^3W,\ f=h_2(g,g)$. By (6)–(7),
$$
 L^3 Q N_3'(g) W
 = Q(f L Z+4 f'S_1 Z)+ E(g)Z,\qquad
 E(g)Z=Q\{E_f W+2 L^4(h_2(g,W)g)\} .                              \tag{16}
$$
In particular both $E(g)$ and $E(g)L$ extend boundedly on $Q X^0$ with norm $O(|g|^2)$, since $L^{-3}L$ gains two derivatives. Define
$$
 R_0(g)=Q(7 f'S_1)Q+2E(g).
$$
The coefficient 7 is $2\cdot4-1$ by (8). Equation (11) says precisely that $\langle T_t Z,R_0(T_tg)T_t Z\rangle$ has zero mean. Density extends this conclusion to $Z\in QX^0$.

For an operator $B_0(g)$ define the free derivative
$$
 \mathfrak d B_0(g)=B_0'(g)[Lg]+[B_0(g),L].
$$
This is the derivative at time zero of $T_{-t}B_0(T_tg)T_t$, initially in forms on $X^1$. We construct a self-adjoint quadratic family $B_*(g)$ of norm $O(|g|^2)$ such that
$$
 \langle Z,(\mathfrak d B_*+R_0)Z\rangle=0,\qquad
 |\langle B_* Z,Q k LZ\rangle|\lesssim
 |g|^2\|k\|_{W^{1,\infty}}\|Z\|_0^2                               \tag{17}
$$
for $Z\in QX^1$ and real scalar $k$. The second assertion enables use of the first on the exact nonlinear equation.

### 6.1. Local part

Write $g=a G(\theta)$. Along $T_tg$, $\dot\theta=3$, $a$ constant, and $f=a^2(f_s(x)+f_c(x)\cos 2\theta)$. The stationary part $f_s=-K(s^2l^2/2)$ is smooth on the closed interval by (3), including the removable endpoint at 0. The oscillatory part is
$$
 f_c=z^3/12-z^4/24.
$$
Indeed the oscillatory density is $-s^2 l^2\cos(2x)/2$, with primitive $-s^3l^3/6$, and $f_c(b)=0$. In $f_c=\sum_{r=0}^4 F_r\cos(2rx)$ the coefficients for $r=1,2,3,4$ are $1/48,5/768,0,-1/3072$. In particular the resonant spatial frequency 6 is absent.

Use $B_{\rm loc}=A_0 I+B_0 S_1$ with projected multiplication understood. We require
$$
 \dot A_0-B_0'=0,\qquad \dot B_0-A_0'=-7 f',\qquad B_0(0)=B_0(b)=0,    \tag{18}
$$
where dot denotes free evolution of $g$. For the stationary part take $A_0=7a^2 f_s,\ B_0=0$. For each $r\in\{1,2,4\},\ \lambda=2r$, add the indicated terms
$$
 A_0\gets A_0+a^2 A_r\cos(\lambda x)\cos(2\theta),\quad
 B_0\gets B_0+a^2 B_r\sin(\lambda x)\sin(2\theta),\quad
 A_r=\frac{7\lambda^2 F_r}{\lambda^2-36},\quad B_r=-6A_r/\lambda .
$$
Substitution proves (18). These are quadratic in plane coordinates. Since $[S_1,J]=2D$,
$$
 \mathfrak d B_{\rm loc}=-7 f'S_1+2q B_0D.
$$
The scalar $c_0=-q B_0$ is smooth including the two ends. Now $D L=-L D$ since $D$ anticommutes with both constant matrices in $L$ and preserves $X^1$. Set $H=D L^{-1}$, so $[H,L]=2D$. For $B_{\rm low}=c_0H$,
$$
 \mathfrak d B_{\rm low}=2c_0D+(\dot c_0 I-c_0' S_1)H.
$$
These identities hold after compression because $L$ commutes with the projections. Thus
$$
 R_1=R_0+\mathfrak d (B_{\rm loc}+B_{\rm low})
     =2E(g)+Q(\dot c_0 I-c_0'S_1)H Q
$$
has both $R_1$ and $R_1 L$ bounded by $C|g|^2$. Its free average vanishes as a quadratic form by (11) and periodicity. No assertion that $R_1$ itself is symmetric is needed.

### 6.2. Averaging the remainder

For $\tau=2\pi$ let
$$
 B_{\rm av}(g)=-\tau^{-1}\int_0^\tau t\, T_{-t} R_1(T_tg) T_t\,dt .
$$
The integral can be taken strongly on each vector. This quadratic family and $B_{\rm av}L$ are bounded by $C|g|^2$. Shifting the integration variable in the free derivative gives
$$
 \mathfrak d B_{\rm av}=-R_1+\tau^{-1}\int_0^\tau T_{-t} R_1(T_tg) T_t\,dt .
$$
The last term has zero quadratic form. The derivative formula follows on testing against two vectors in the domain, where differentiating after the shift differentiates only the endpoints and the linear weight. The identity also proves that $[B_{\rm av},L]$ is bounded as a form by $C|g|^2$ in the $L^2$ norm, since the coefficient derivative $B_{\rm av}'(g)[Lg]$ is bounded. Consequently $L B_{\rm av}$ is bounded as well. More explicitly, testing against $X^1$ and using skew-adjointness gives $B_{\rm av}X^1\subset X^1$, with $\|L B_{\rm av} Z\|_0\lesssim |g|^2\|Z\|_0$, then extend by closure. The bound on $B_{\rm av}L$ gives the same gain for $B_{\rm av}^*$. Both bounds also hold for $B_{\rm low}$, by its explicit formula.

Take $B_*$ to be the symmetric part of $B_{\rm loc}+B_{\rm low}+B_{\rm av}$. This proves the first identity of (17). For the second, the terms gaining one derivative allow integration by parts onto $k BZ$, bounded in $X^1$ by the first row of the trace table. For $B_{\rm loc}$, first remove the left compression on its output. The subtracted $P$ part gains a derivative by finite rank, so it obeys the same estimate. For the unprojected multiplier $A_0 I+B_0 S_1$, the derivative matrix $k(A_0 I+B_0 S_1)S_1$ is symmetric and bounded in $W^{1,\infty}$ by $C |g|^2\|k\|_{W^{1,\infty}}$. Integrating its quadratic expression by parts costs no derivative of $Z$. The $q A_0 J$ term vanishes by skew symmetry, and $q B_0$ is bounded. This proves (17). In particular, throughout the proof the averaging of operators that could have lost a derivative has been reduced to averaging a remainder with $R_1 L$ bounded.

## 7. Nonlinear estimate and lifetime

Set $g=PU,\ V_g=g+F(g),\ W=QU-F(g),\ Z=L^3W,\ w=\|Z\|_0$. Work where $|g|\le 2e,\ w\le e$. Then $\|U\|_3\lesssim e$, $g_t-Lg=O(e^3)$ and the graph defect in (12) is $O_{X^3}(e^7)$. With $k=h(U)-1$ and $f=h_2(g,g)$,
$$
 \|k\|_{H^4}\lesssim e^2,\qquad
 \|k-f\|_{H^4}\lesssim e^4+e w .                                   \tag{19}
$$
We claim in $(X^1)^*$ that
$$
 Z_t=LZ+ Q(k LZ+4f'S_1 Z)+E(g)Z+\mathcal R,\qquad
 \|\mathcal R\|_0\lesssim e^7+e^4 w+e w^2 .                        \tag{20}
$$
To see this, subtract the vector field on the graph. Denoting the residual in (12) by $\mathcal R_g=Q\mathcal V(V_g)-F'(g)P\mathcal V(V_g)$, we obtain
$$
 W_t=\mathcal R_g+LW+ Q L\{k W+[h(U)-h(V_g)] V_g\}
       -F'(g)P(\mathcal N(U)-\mathcal N(V_g)).
$$
The last term is $O_{X^3}(e^4 w)$ since $\mathcal N:X^3\to X^2$ has derivative $O(e^2)$ there. By (5), $h(U)-h(V_g)-2h_2(g,W)=O_{H^4}(e^3 w+w^2)$. Multiplying by $V_g\in X^4$ and then replacing $V_g$ by $g$ in the leading product gives
$$
 [h(U)-h(V_g)]V_g=2h_2(g,W)g+O_{X^4}(e^4 w+e w^2).
$$
For $L^4(kW)$ retain $k LZ$ without expanding it. In the other terms of (7) replace $k$ by $f$ using (19). This proves (20) by (16), first on smooth vectors and then by the continuous extensions in (7).

Use the real energy
$$
 \mathcal E=\|Z\|_0^2+\langle Z,B_*(g)Z\rangle,\qquad
 \tfrac12 w^2\le\mathcal E\le2w^2 .
$$
Equations (8), (16), (19) and (20) give the derivative of the first summand as $\langle Z,R_0(g)Z\rangle$ up to $O(e^7 w+e^4 w^2+e w^3)$. In particular replacing $-k'S_1$ by $-f'S_1$ here costs only that error. The free derivative of the second summand cancels this quadratic form by (17). The coefficient derivative from $g_t-Lg$ costs $O(e^4 w^2)$ since $B_*$ is quadratic. Its pairing with $Q k LZ$ costs $O(e^4 w^2)$ by (17) and (19). The remaining terms are bounded by their $L^2$ estimates. Hence
$$
 |\partial_t\mathcal E|\le C(e^7 w+e^4 w^2+e w^3).                   \tag{21}
$$
For precise justification apply $J_n$ of §3.4 to (20). The commutator with $k L$ tends to zero there, and for each bounded lower operator $B$ the error $J_n BZ-BJ_n Z$ tends to zero in $L^2$ by strong convergence. The free cancellation on $J_n Z\in X^1$ and the second estimate (17) apply before passage to the limit. Integrating the absolute derivative bounds on any compact subinterval and passing to the limit proves (21) as an integrated inequality, hence also almost everywhere.

Let $\eta=d+e^2$. Initially $w\le C_0 e\eta$. From (21), with $y=\sqrt{\mathcal E}$,
$$
 y(t)\le y(0)+C\left|\int_0^t(e^7+e^4 y+e y^2)\,dt'\right| ,        \tag{22}
$$
using $\sqrt{\mathcal E+\epsilon}$ and then $\epsilon\downarrow0$ at zeros. Bootstrap $y\le K_0 e\eta$ for a fixed $K_0>4(1+\sqrt2 C_0)$, and $|g|\le2e$. Choose $d_*,e_*$ so small that this implies $w\le e$ and the small ball of §3.4 applies. Since $\eta\ge e^2$, the integrand in (22) is at most $C(K_0)e^3\eta^2$. Thus on $|t|\le c_0/(e^2\eta)$, decreasing the absolute constant $c_0>0$ as necessary, we improve the bootstrap on $y$ to $K_0 e\eta/2$.

Also (3) implies $p=1+O(e^2)$ uniformly and $M=(1+O(e^2))\|U(t)\|_0^2=(1+O(e^2))e^2$. Consequently $|g|\le 3e/2$. This closes both estimates by continuation. Formula (12) adds at most $C e^3$ when returning from $W$ to $QU$. Formula (3) yields $A=h/p=1+O(e^2)$ and $\delta=O(e^2)$. Spherical trapping would require $g^{ab}\partial_a r\partial_b r=A/l^2\le0$, which is excluded. Outgoing radial null curves have $dx/dt=h\ge1/2$. This proves (1)–(2) and the claimed boundary access.

## 8. Relative size at fixed mass

Use the unit $X^0$ sphere of directions $Y$ with $Y\in X^3$. Define
$$
 W_j=(\omega_j/3)^6,\qquad d(Y)^2=\sum_{j\ge1}W_j\|P_j Y\|_0^2.
$$
For directions with $d(Y)\le D_0<\infty$, solve $M(aY)=M$ on the small positive branch. This is uniform for small $M$ depending on $D_0$, since (3) gives
$$
 M(aY)=a^2\int_0^b |Y(x)|^2\exp\left(-a^2\int_x^b\nu |Y|^2\right)dx
       =a^2+O_{D_0}(a^4)
$$
with derivative $2a+O_{D_0}(a^3)$ and $\|Y\|_3\le 27\sqrt{1+D_0^2}$. Thus the following are actual fixed-mass ensembles defined by drawing a direction and adjusting its radius.

For $S>0$, take
$$
 \rho=\min(d_*/2,1/2,c/(2S)),\qquad M\le c/(2S)                      \tag{23}
$$
and impose the preceding small-mass thresholds. All directions with $d(Y)<\rho$ survive to $S/M$. The strict inequality gives an open neighborhood of the whole ground circle in the relative $X^3$ topology. In particular the result is insensitive to the initial ground phase.

**Uniform finite-mode directions.** Use normalized surface measure on the unit sphere in $P_0+\cdots+P_N$ (the sum of their ranges), $N\ge1$. No modes are dropped during evolution. The fraction guaranteed by this subset is
$$
 \boxed{\displaystyle \rho^{2N}\prod_{j=1}^N (3/(2j+3))^6 .}          \tag{24}
$$
Indeed generate a uniform direction by normalizing independent isotropic Gaussian pairs with squared lengths $X_j$ of exponential law of mean one. This follows directly by polar coordinates in each pair and rotation invariance of the joint density. The condition is
$X_0>\sum_{j=1}^N(W_j/\rho^2-1)X_j$.
Averaging the exponential tail of $X_0$ yields (24). Here $D_0=\sqrt{W_N}$ suffices for the whole sphere. For two modes the fraction is $(3/5)^6\rho^2$, independent of $M$ for fixed $S$. More generally taking $S=M^{-\gamma}$, $0<\gamma<1$, gives a lower bound proportional to $M^{2N\gamma}$ for survival to $M^{-1-\gamma}$. At the endpoint use $S=c/(2M)$, which guarantees the subset $d<M$ up to $c/(2M^2)$.

**An infinite-mode example.** Scale the pairs by $\lambda_0=1,\ \lambda_j>0$ with $\sum_{j\ge1}W_j\lambda_j^2<\infty$ before normalizing. This gives $X^3$ directions almost surely by finite expectation. Condition on $d<1$ for a uniform mass branch. For $0<r\le1$ the unconditioned probability is
$$
 p(r)=\prod_{j\ge1}[1+(W_j/r^2-1)\lambda_j^2]^{-1}>0.
$$
The preceding exponential calculation passes to the limit by dominated convergence and the summability gives positivity. The guaranteed conditional fraction is $p(\rho)/p(1)$. For example $\lambda_j=1/(j\sqrt{W_j})$ gives at least $\exp(-\pi/\rho)$, since
$$
 -\log p(\rho)\le\sum_{j\ge1}\log(1+1/(j\rho)^2)
 \le\int_0^\infty\log(1+1/(x\rho)^2)\,dx=\pi/\rho
$$
by monotonicity and integration by parts. The infinite-mode example depends on its specified probability law. The open neighborhood itself requires no law.

## 9. Interpretation, comparisons and verification boundary

The proposed advance is a transverse energy estimate for the exact gravitational evolution giving (1), together with the size bounds (23)–(24). The missing three-to-one channels and the periodic perturbation strategy have precedents in [the gravitational resonance analysis](https://arxiv.org/abs/1407.6273), [its averaged Hamiltonian formulation](https://arxiv.org/abs/1412.3249) and [the perturbative and numerical periodic constructions](https://arxiv.org/abs/1303.3186). The [conditional persistence argument](https://arxiv.org/abs/1507.02684) motivates comparing fixed multiples of inverse energy. Related [semilinear Klein–Gordon stability results](https://arxiv.org/abs/2304.12784) use a fixed background. In (3) the propagation speed is part of the evolving gravitational solution. In particular (17) controls an unbounded transport term in the derivative of the correction.

There are two important quantifiers. For **each** fixed $S$ the lower fraction need not decrease as $M\downarrow0$. But the guaranteed radius decreases as $S$ increases, and (23) also bounds $MS$. Neither the intersection over all times at fixed $M$ nor the limiting measure of globally noncollapsing data is controlled. There is no proof here of an exact periodic orbit, a sharp survival radius, eventual collapse outside the subset, or a generic outcome. The all-time question remains open.

The verifier recomputes (4), orthogonality examples, the affine identity of §4, independent integrals for 75 partitions, (14)–(15), the oscillatory lapse coefficients and (18), the matrix identities used in §6, the product rule in (7) and the powers in (22). It uses exact rational arithmetic after factoring out $\pi/2$. Nine specified mutations must fail at the expected tests. The general selection identity follows from the polynomial argument, independently of the finite spot checks. The program does not formally verify the infinite-dimensional analysis, optimize the constants in the inequalities or simulate gravitational collapse.
