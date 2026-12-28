# Mutually unbiased bases are optimal for reading one of three trits from a qutrit (PC-91240)

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Answer: yes.** Every strategy satisfies $p\le p_{\rm MUB}=(4+2r)/9\approx 0.69714623$.

**Nature of the proof.** The proof is computer-assisted. The text below reduces the claim to finitely many inequalities on compact
low-dimensional sets. `verify_all.py` certifies those inequalities by exhaustive box subdivision. Section 8 lists each
computer step, states what it certifies, and says how rounding is handled. Labels such as [G6] refer to lines of `verification_output.txt`.

---

## 0. Statement and constants

For three POVMs $A=(A_a)$, $B=(B_b)$, $C=(C_c)$ on $\mathbb C^3$, each with three outcomes, put
$$F(A,B,C)=\sum_{a,b,c=0}^{2}\lambda(A_a+B_b+C_c),\qquad \lambda=\lambda_{\max}.$$
Alice's best state for a string is a top eigenvector, so $p\le F/81$. Shared randomness only averages such values.

Let $r>1$ solve $3r^3-3r-1=0$. Define
$$T=36+18r=81\,p_{\rm MUB},\quad T_0=3+6r,\quad D=3r^2-1,\quad m=3-\frac{3(1+r)}{D}.$$
Numerically $r=1.137158$, $T=56.468845$, $T_0=9.822948$, $m=0.773318$. Note $T=27+3T_0$.

> **Theorem.** $F(A,B,C)\le T$ for all triples of three-outcome POVMs on $\mathbb C^3$.

The MUB strategy of the problem attains $T$ [A1], so the bound is sharp. We do not claim uniqueness of the optimizer.

**Plan.** Sections 1–4 prove the theorem when each POVM is an orthonormal (ON) basis. Sections 5–7 show that no other extremal POVM helps.

---

## 1. The plane lemma and why it suffices for ON bases

Let $(b)$ and $(c)$ be ON bases and $e$ a unit vector. Write
$B_{bc}=|\langle b|c\rangle|^2$ and $u_{bc}=2\,\mathrm{Re}\,\langle e|b\rangle\langle b|c\rangle\langle c|e\rangle$.
The nonzero spectrum of $P_e+P_b+P_c$ is that of the Gram matrix $I+K_{bc}$. Here $K_{bc}$ is Hermitian with zero diagonal and
off-diagonal entries $\langle e|b\rangle,\langle e|c\rangle,\langle b|c\rangle$. Hence
$$\lambda(P_e+P_b+P_c)=1+t_{bc},$$
where $t_{bc}$ is the largest root of $t^3-s_{bc}t-u_{bc}=0$, with $s_{bc}=|\langle e|b\rangle|^2+|\langle e|c\rangle|^2+B_{bc}$. Define
$$\Phi(e)=\sum_{bc}t_{bc}+R(e),\qquad R(e)=m\Big[\sum_{bc}B_{bc}u_{bc}-\tfrac23\sum_{bc}B_{bc}^2\Big].$$

> **Plane lemma.** $\Phi(e)\le T_0$ for all $e,(b),(c)$.

*It implies the theorem for ON bases.* Let $e$ run over an ON basis $(a)$. Then $\sum_a u_{abc}=2|\langle b|c\rangle|^2=2B_{bc}$.
So $\sum_a R(a)=m[2\sum B^2-2\sum B^2]=0$. Therefore $F=27+\sum_a\Phi(a)\le27+3T_0=T$. ∎

**Coordinates.** Choose phases of $b,c$ so that $g_b=\langle b|e\rangle\ge0$ and $f_c=\langle c|e\rangle\ge0$. Let $U_{bc}=\langle b|c\rangle$. Then
$U$ is unitary, $g,f$ are real unit vectors, and $Uf=g$. Also $s=g_b^2+f_c^2+|U_{bc}|^2$ and $u=2g_bf_c\,\mathrm{Re}\,U_{bc}$.
Let $\mathcal X$ be the set of all $(g,f,U)$ with $g,f$ real unit vectors (any signs), $U$ unitary and $Uf=g$. The formula for $\Phi$ extends
to $\mathcal X$. Every point of $\mathcal X$ is a configuration $(e,(b),(c))$, so $\max_{\mathcal X}\Phi=\max\Phi$.

**Symmetry.** $\Phi$ is invariant under permutations of rows with $g$, permutations of columns with $f$, $U\mapsto\bar U$, and $(g,f,U)\mapsto(f,g,U^\dagger)$.

**The point $M$.** Let $n=(1,1,1)/\sqrt3$ and $\zeta=e^{-i\pi/6}$. Let $U_M$ have diagonal entries $i/\sqrt3$ and off-diagonal entries $\zeta/\sqrt3$.
As $i+2\zeta=\sqrt3$, we get $U_Mn=n$. So $M=(n,n,U_M)\in\mathcal X$. Here $s=1$. On the diagonal $u=0$, $t=1$. Off the diagonal $u=1/3$, $t=r$.
Also $R=m(\frac23-\frac23)=0$. Hence $\Phi(M)=3+6r=T_0$. Column permutations and conjugation of $U_M$ give 12 such points.

---

## 2. Curvature along paths, and the box test

**Paths.** Take $p=(g,f,U)\in\mathcal X$. Let $A,F$ be real antisymmetric rank-2 generators of rotations by angles $\theta,\varphi$ in planes containing $g$ and $f$.
Let $X=X^\dagger$ with $Xf=0$. For $\tau\in\mathbb R$ put
$$g(\tau)=e^{\tau A}g,\quad f(\tau)=e^{\tau F}f,\quad U(\tau)=e^{\tau A}Ue^{i\tau X}e^{-\tau F}.$$
Then $U(\tau)f(\tau)=g(\tau)$, so the path stays in $\mathcal X$. Put $x=\|X\|_F$ (Frobenius norm).
Any two points of $\mathcal X$ are joined by such a path at $\tau=1$, with $\theta,\varphi$ the angles between the $g$'s and the $f$'s. Define
$$\rho^2=4(\theta^2+\varphi^2)+x^2 .$$

**Lemma 2.1 (second derivative of $U$).** $\|U''\|_F^2\le(\theta+\varphi)^4+4(\theta^2+\varphi^2)x^2+\big((\theta+\varphi)^2+x^2\big)^2$.

*Proof.* With $V=Ue^{i\tau X}$, up to unitary factors $U''=A^2V+VF^2-2AVF+2iAVX-2iVXF-VX^2$. Multiply by $V^\dagger$ on the left.
Then $\tilde A=V^\dagger AV=\theta(af^\dagger-fa^\dagger)$ and $F=\varphi(hf^\dagger-fh^\dagger)$, with unit $a,h\perp f$. Now split into blocks for $\mathbb Cf\oplus f^\perp$.
- The $ff$ entry is $-\theta^2-\varphi^2+2\theta\varphi\langle a|h\rangle$. Its modulus is at most $(\theta+\varphi)^2$.
- The $f^\perp f^\perp$ block is $-\theta^2aa^\dagger-\varphi^2hh^\dagger+2\theta\varphi ah^\dagger-X^2$. Its norm is at most $(\theta+\varphi)^2+x^2$.
- The other two blocks are $-2i\theta fa^\dagger X$ and $-2i\varphi Xhf^\dagger$. Their norms are at most $2\theta x$ and $2\varphi x$. ∎

**Lemma 2.2 (range of $R$).** On $\mathcal X$: $-0.38\,m\le R\le\frac23m$.

*Proof.* As $g=Uf$, $\sum B_{bc}u_{bc}=f^\dagger Hf$ with $H=G+G^\dagger$, $G=U^\dagger(B\circ U)$ and $\circ$ the entrywise product. Let $q$ be the largest value of $\sum B_{bc}^2$ over a single row or column.
A row or column sum of $|U_{bc}|^3$ is at most $\sqrt{\sum B^2\sum B}\le\sqrt q$. So $|\sum Bu|\le2\sum g_bf_c|U_{bc}|^3\le2\sqrt q$.
$B$ is doubly stochastic, so the other two rows contribute at least $\frac12\sum_c(1-B_c)^2=\frac12(1+q)$. Hence $\sum B^2\ge\frac12+\frac32q$.
So $R/m\le2\sqrt q-\frac13-q\le\frac23$. Trivially $R/m\ge-2-2=-4$.

The lower bound $-0.38$ holds even for all complex unit $f$; it is certified in [C1]. Let $\varrho(U,f)=f^\dagger Hf-\frac23\sum B^2$. Suppose we know $\varrho\ge a_0$. Let $(U_*,f_*)$ be a
minimizer and $U(\tau)=e^{i\tau Y}U_*$. Then $\varrho(U(\tau),f_*)$ is a trigonometric sum with two factors $U$ and two factors $\bar U$. Its frequencies are at most
$2(y_{\max}-y_{\min})\le2\sqrt2\|Y\|_F$. By Bernstein's inequality (see 2.3), $|\varrho''|\le8\|Y\|_F^2\cdot\frac12(\frac23-a_0)$. The first derivative vanishes at $\tau=0$.
So at the centre $c$ of a box containing $U_*$, at distance at most $\rho$ from it,
$$\min\varrho\ \ge\ \lambda_{\min}(H_c)-\tfrac23\textstyle\sum B_c^2-4\cdot\tfrac12(\tfrac23-a_0)\rho^2 .$$
Row and column phases do not change the right side. So $U$ is taken in the standard four-parameter (CKM) form with angles in $[0,\pi/2]$ and phase $\delta\in[0,\pi]$ (conjugation).
The distance is at most $\sqrt2(h_{12}+h_{13}+h_{23}+\sin\theta_{13}h_\delta)$. The search runs in stages $a_0=-4\to-1\to-0.6\to-0.45\to-0.40\to-0.38$. ∎

**Lemma 2.3 (second derivative of $R$).** Along a path, $|R''|\le\Omega^2\,\alpha$ with $\Omega=4(\theta+\varphi)+2\sqrt2x$ and $\alpha=\frac m2(\frac23+0.38)$. Also $|R'''|\le\Omega^3\alpha$.

*Proof.* $R(\tau)$ is a finite sum of exponentials $e^{i\omega\tau}$. The terms $B^2$ have $|\omega|\le4(\theta+\varphi)+2(x_{\max}-x_{\min})$.
The terms $Bg_bf_c\mathrm{Re}\,U$ have $|\omega|\le4(\theta+\varphi)+\sqrt5x$. Both are at most $\Omega$. Bernstein's inequality says: a real function bounded on $\mathbb R$ with spectrum in $[-\Omega,\Omega]$
satisfies $\|h'\|_\infty\le\Omega\|h\|_\infty$. Apply it to $R$ minus the midpoint of its range. By Lemma 2.2 this has sup norm at most $\alpha$, for all real $\tau$. ∎

**Lemma 2.4 (box test).** Let $p_*$ maximize $\Phi$ on $\mathcal X$, and let $c\in\mathcal X$ be joined to $p_*$ by a path with parameters at most $(\theta,\varphi,x)$. Then $\Phi(c)\ge\Phi(p_*)-\beta(\theta,\varphi,x)$ with
$$\beta=\tfrac12\Big[\sqrt{12}\sqrt{3\theta^4+3\varphi^4+(\theta+\varphi)^4+4(\theta^2+\varphi^2)x^2+((\theta+\varphi)^2+x^2)^2}+\alpha\,\Omega^2\Big].$$

*Proof.* Let $\psi_{bc}$ be a top unit eigenvector of $K_{bc}(p_*)$. Put $\ell(\tau)=\sum\langle\psi_{bc}|K_{bc}(\tau)|\psi_{bc}\rangle+R(\tau)$.
Then $\ell\le\Phi\le\Phi(p_*)=\ell(0)$ on the path, for all real $\tau$. So $\ell'(0)=0$ and $\Phi(c)\ge\ell(1)\ge\ell(0)-\frac12\sup|\ell''|$.
A traceless Hermitian $3\times3$ matrix $Z$ has $|\lambda|\le\sqrt{2/3}\|Z\|_F$. So for zero diagonal, $|\langle\psi|K''|\psi\rangle|\le\frac2{\sqrt3}(|g_b''|^2+|f_c''|^2+|U_{bc}''|^2)^{1/2}$.
Sum over nine pairs with Cauchy–Schwarz: at most $\sqrt{12}(3\theta^4+3\varphi^4+\|U''\|_F^2)^{1/2}$. Add Lemma 2.3. $\beta$ is increasing in each argument. ∎

**Consequence.** Suppose $\max\Phi>T_0$. Then a box with $\Phi(c)+\beta<T_0$ cannot contain a maximizer.

---

## 3. Local lemma at $M$

> **Lemma 3.1.** If $p\in\mathcal X$ is joined to $M$ (or one of its 12 copies) with $\rho\le\rho_0=0.006$, then $\Phi(p)\le T_0$.

**Gradient at $M$ is exactly zero.** The top eigenvalues of $K_{bc}(M)$ are simple, so $\Phi$ is differentiable at $M$. The group $S_3$ of simultaneous permutations of rows and columns fixes $M$ and $\Phi$.
The derivative is therefore an $S_3$-invariant linear functional on the generators $(A,F,X)$. $A$ and $F$ each carry the two-dimensional irreducible representation.
$X$ acts on $n^\perp$ and splits into trivial ($X=\Pi$, the projector on $n^\perp$), sign, and two-dimensional parts. Only $X=\Pi$ can give a nonzero value.
For it, $U'=i(U_M-\frac13J)$ with $J$ the all-ones matrix. Thus $U'_{\rm diag}=-\frac1{\sqrt3}-\frac i3$ and $U'_{\rm off}=\frac1{2\sqrt3}+\frac i6$. It follows that
$$B'_{\rm diag}=u'_{\rm diag}=-\tfrac{2}{3\sqrt3},\qquad B'_{\rm off}=u'_{\rm off}=\tfrac1{3\sqrt3}.$$
From $t'=(tB'+u')/(3t^2-s)$ we get
$$\sum t'=3\cdot\frac{-4/(3\sqrt3)}{2}+6\cdot\frac{(1+r)/(3\sqrt3)}{D}=-\frac2{\sqrt3}+\frac{2(1+r)}{\sqrt3D}.$$
Also $\sum BB'=0$, $\sum Bu'=0$ and $\sum B'u=\frac{2}{3\sqrt3}$, so $R'=\frac{2m}{3\sqrt3}$. The sum vanishes exactly when $m=3-3(1+r)/D$. That is our $m$.

**Expansion.** Take the path from $M$ to $p$. Put $\Delta=K(1)-K(0)$ and let $K'$ be the derivative at $0$. Use the eigenbasis of $K_{bc}(M)$, with top index $0$ and gaps $\gamma_j\ge1$ [B3].
A Schur complement gives, for $2\|\Delta\|<\gamma_j$,
$$\lambda(K+\Delta)\le\lambda(K)+\Delta_{00}+\sum_{j\ne0}\frac{|\Delta_{j0}|^2}{\gamma_j-2\|\Delta\|}.$$
Let $\ell$ be as in Lemma 2.4 with $p_*$ replaced by $M$. Then $\ell'(0)=0$. Let $\mathcal P=\sum_{bc}\sum_j|K'_{j0}|^2/\gamma_j$. The quadratic form $\mathcal H=\frac12\ell''(0)+\mathcal P$ is half the second derivative of $\Phi$ at $M$.
The verifier computes both forms with 50 digits [B2, B4]:
$$\mathcal H\le-0.0617\rho^2,\qquad \mathcal P\le P\rho^2,\quad P=0.5633.$$

**Remainders.** Put $S=\theta^2+\varphi^2\le\rho^2/4$.
- *Cubic term of $\ell$.* We have $\Omega\le2\sqrt2(2\sqrt S+x)\le4\rho$, so $|R'''|\le64\alpha\rho^3$. The function $U(\tau)$ has frequencies at most $\theta+\varphi+x\le\sqrt{1.5}\rho$ and $\|U\|_F=\sqrt3$. Hence $\|U'''\|_F^2\le3(1.5)^3\rho^6$. As in Lemma 2.4 the $t$-part is at most $\sqrt{12}\sqrt{3/64+3(1.5)^3}\,\rho^3$. One sixth of the total is at most $6.159\rho^3$.
- *Size of $\Delta$.* $\|\Delta\|\le d=\sqrt{\frac43(\frac14+\frac32)}\,\rho$, since $|\Delta g_b|\le\theta$, $|\Delta f_c|\le\varphi$ and $|\Delta U_{bc}|\le\theta+\varphi+x$.
- *Second-order part of $\Delta$.* Let $E=\Delta-K'$. The bracket in $\beta$ satisfies $3\theta^4+3\varphi^4+\|U''\|_F^2\le9.5S^2+8Sx^2+x^4\le\rho^4$. So $\sum_{bc}\|E_{bc}\|^2\le\frac43\cdot\frac14\rho^4=\frac13\rho^4$.

With $\kappa_d=1/(1-2d)$, the triangle inequality in $\ell^2$ gives
$$\Phi(p)-T_0\le\rho^2\Big[-0.0617+6.159\rho+P(\kappa_d-1)+\kappa_d\big(2\sqrt{P/3}\,\rho+\tfrac13\rho^2\big)\Big].$$
The bracket increases with $\rho$. At $\rho=0.006$ it is $-0.0089<0$ [B4]. ∎

---

## 4. The global search

**Parametrization.** By symmetry take $g_1\ge g_2\ge g_3$, $f_1\ge f_2\ge f_3$ and $\theta_g\le\theta_f$. Here $g=(\sin\theta_g\cos\phi_g,\sin\theta_g\sin\phi_g,\cos\theta_g)$, and likewise $f$.
So $\theta\in[0.9553,\pi/2]$ and $\phi\in[0,\pi/4]$. Fix a real frame of $n^\perp$. Carry it to $g^\perp$ and $f^\perp$ along the great circles from $n$. Call the results $G_g$ and $G_f$. Then
$$U=gf^{T}+G_gWG_f^{T},\quad W=e^{i\alpha}\begin{pmatrix}\cos\eta\,e^{i\beta}&-\sin\eta\,e^{-i\gamma}\\ \sin\eta\,e^{i\gamma}&\cos\eta\,e^{-i\beta}\end{pmatrix}\in U(2).$$
Conjugation gives $W\mapsto\bar W$. So $\alpha,\eta\in[0,\pi/2]$ and $\beta,\gamma\in[0,2\pi)$ suffice. The domain has eight dimensions.

**Displacement inside a box.** Let $c$ be the centre and $p$ any point of a box with half-widths $h$.
- $\theta\le\delta_g=\sqrt{h_\theta^2+\max\sin^2\theta\,h_\phi^2}$. The same holds for $f$.
- The metric on $U(2)$ is $\|dW\|_F^2=2(d\alpha^2+d\eta^2+\cos^2\eta\,d\beta^2+\sin^2\eta\,d\gamma^2)$. This gives $\mathrm{dist}(W_p,W_c)\le w$ with $w^2=2(h_\alpha^2+h_\eta^2+\max\cos^2\eta\,h_\beta^2+\max\sin^2\eta\,h_\gamma^2)$.
- The path of Section 2 from $p$ to $c$ rotates $g_p$ directly to $g_c$. The frames differ from the carried ones by a rotation through the area $E$ of the spherical triangle $(n,g_c,g_p)$. Two sides $a=\angle(n,g_c)$ and $\delta\le\delta_g$ give $\sin(E/2)\le\tan\frac a2\tan\frac{\delta_g}2$. A plane rotation by $E$ has distance $\sqrt2E$ from $1$. The metric is bi-invariant, so
$$x\le w+2\sqrt2\arcsin\!\big(\tan\tfrac{a_g}2\tan\tfrac{\delta_g}2\big)+2\sqrt2\arcsin\!\big(\tan\tfrac{a_f}2\tan\tfrac{\delta_f}2\big).$$

(The area bound follows from $\tan\frac E2=\frac{k\sin\omega}{1+k\cos\omega}$, $k=\tan\frac a2\tan\frac\delta2$, whose maximum over $\omega$ is at $\sin\frac E2=k$ for $k\le1$. Boxes with $\beta\ge1.6$ are always split, so $k>1$ never matters.)

**Search.** A box is removed for one of three reasons:
1. It misses the fundamental domain.
2. $\Phi(c)+\beta(\delta_g,\delta_f,x)<T_0$. Then it contains no maximizer if $\max\Phi>T_0$ (Lemma 2.4).
3. All its points lie within $\rho_0=0.006$ of one of the 12 points. Then $\Phi\le T_0$ on it (Lemma 3.1). For paths from $n$ the carried frames are exact, so $x=\mathrm{dist}(W,W_M)$ here.

Any other box is halved along its longest direction. The search ends with no box left [G6]. So no maximizer has $\Phi>T_0$. **This proves the plane lemma**, and with Section 1 the theorem for three ON bases. ∎

---

## 5. Extremal POVMs and preliminary bounds

$F$ is convex in each POVM separately. So its maximum is attained at a triple of extremal POVMs.

**Lemma 5.1.** Up to the order of outcomes, an extremal three-outcome POVM on $\mathbb C^3$ is one of:
- **R1**: an ON basis;
- **(2,1,0)**: $\{I-P_v,P_v,0\}$;
- **(3,0,0)**: $\{I,0,0\}$;
- **R4**: $N_1=P_{e_0}+\sigma P_g$, $N_2=(1-x)P_v$, $N_3=(1-y)P_w$ with $x,y\ge0$, $\sigma=x+y\in(0,1)$, $g,v,w\in e_0^\perp$.

*Proof.* If two effects have rank at least 2, their supports share a unit vector $v$. Then $\pm\varepsilon(P_v,-P_v)$ is a perturbation, so the POVM is not extremal. So at most one effect has rank at least 2. The rank patterns are
$(1,1,1)$, $(2,1,0)$, $(3,0,0)$ and $(2,1,1)$, or $(3,1,0)$ and $(3,1,1)$. In the last two, the support of a rank-1 effect lies in the full support, so the same perturbation applies. For $(1,1,1)$, three rank-1 effects with sum $I$ form an ON basis. For $(2,1,0)$, $I-xP_v$ has rank 2 only for $x=1$.
For $(2,1,1)$ put $Q=N_2+N_3=\alpha_2P_v+\alpha_3P_w=I-N_1$. $v,w$ are independent, else the same perturbation applies. $N_1$ has a one-dimensional kernel, so $Q$ has eigenvalue 1 on some $h$. Its other nonzero eigenvalue is $1-\sigma$ with $\sigma=2-\alpha_2-\alpha_3$. So $Q=P_h+(1-\sigma)P_g$ and $N_1=P_{e_0}+\sigma P_g$. Here $\sigma=0$ would give $N_1$ rank 1. ∎

Below, $\sigma_M$ denotes the $\sigma$ of member $M$, and $\sigma=0$ for R1.

**Lemma 5.2.** $\sum_{bc}\lambda(M_b+O_c)\le G_2:=9+3\sqrt3$ for any two POVMs.

*Proof.* $\lambda(M+O)$ is the top eigenvalue of $\begin{pmatrix}M&\sqrt M\sqrt O\\\sqrt O\sqrt M&O\end{pmatrix}$, so it is at most $1+\|\sqrt M\sqrt O\|\le1+\sqrt{\mathrm{Tr}MO}$. Sum with Cauchy–Schwarz and $\sum\mathrm{Tr}M_bO_c=3$. ∎

**(3,0,0) is not optimal.** $F=9+3\sum\lambda(M_b+O_c)\le9+3G_2=51.59<T$ [D2].

**Moments.** Let $N$ be a projector of rank $k\in\{1,2\}$, let $M,O$ be POVMs, and $S_{bc}=N+M_b+O_c$. Expanding traces, and using $X^2\le X$ for effects,
$$\sum\mathrm{Tr}S=9k+18,\quad\sum\mathrm{Tr}S^2\le9(2+k)+2(3+6k),\quad\sum\mathrm{Tr}S^3\le36+51k .$$
Equality holds when $M,O$ are projective. In general define
$$D_M=\sum_b\mathrm{Tr}(M_b-M_b^2),\qquad D^{(3)}_M=\sum_b\mathrm{Tr}(M_b-M_b^3).$$
The deficits from member $M$ are $3D_M$ for $\sum\mathrm{Tr}S^2$, and for $\sum\mathrm{Tr}S^3$
$$3D^{(3)}_M+3D_M+9\,\mathrm{Tr}\Big[\sum_b(M_b-M_b^2)\,N\Big].$$
For an R4 member with $z=x^2+y^2\in[\sigma^2/2,\sigma^2]$: $D=2\sigma-\sigma^2-z$, $\;3\sigma-\sigma^3-3z\le D^{(3)}\le3\sigma$.

**Crude class inequalities** [D1]. For eigenvalues $3\ge\lambda_1\ge\lambda_2\ge\lambda_3\ge0$ of $S\ge N$, $\lambda_1\le c_0+c_1\mathrm{Tr}S+c_3\mathrm{Tr}S^3$ with

| class | condition | $c_0$ | $c_1$ | $c_3$ | sum over $b,c$ |
|---|---|---|---|---|---|
| $k=1$ | $\lambda_1\ge1$ | 1.49935 | −0.0417 | 0.0769 | $a_1=19.0586$ |
| $k=2$ | $\lambda_1,\lambda_2\ge1$ | 1.73483 | −0.0596 | 0.0601 | $a_2=21.7617$ |

Each inequality separates into three one-variable cubics. Their minima are explicit.

**(2,1,0) is not optimal.** $F\le a_2+a_1+G_2=55.02<T$, for arbitrary other members [D3].

So a maximizing triple consists of R1 and R4 members only.

---

## 6. Every $\sigma$ is small

Suppose from now on that a triple of R1/R4 members has $F\ge T$. Single out one member $A$ with parameters $(\sigma_A,x,y)$. Its effects are mixtures of projectors:
$$N_1=(1-\sigma_A)P_{e_0}+\sigma_A(I-P_h),\quad N_2=(1-x)P_v+x\cdot0,\quad N_3=(1-y)P_w+y\cdot0.$$
By convexity of $\lambda$, $F$ is at most a weighted sum of class sums. Class 1 has weight $3-2\sigma_A$. Class 2 and the two-POVM sum of Lemma 5.2 have weight $\sigma_A$ each. The weighted sum of the projectors is $I$.

**First bound.** $T\le3a_1-\sigma_A(2a_1-a_2-G_2)$. So every $\sigma<0.3275$ [D4].

**Second bound.** Keep the $\mathrm{Tr}S^3$ deficits of the other members $M,O$. The change of class weights costs at most $2\cdot0.56\,\sigma_A$. This is less than the slope $2.159\,\sigma_A$ [D5].
So $c_3\sum_{M,O}(9D^{(3)}+18D)\le3a_1-T$. Here $9D^{(3)}+18D\ge h(\sigma)=63\sigma-63\sigma^2-9\sigma^3$. The function $h$ is concave with $h(0)=0$, hence subadditive. It exceeds the budget at $0.179$ and at $0.655$.
Therefore $\sigma_M+\sigma_O<0.179$ for every pair [D6].

**Near-fixed-trace class inequalities** [D7]. The trace of $S$ now differs from $t_0=2+k$ by at most $\sigma_M+\sigma_O<0.18$. On $|\mathrm{Tr}S-t_0|\le0.18$, under the class conditions,
$$\lambda_1\le c_0+c_1(\mathrm{Tr}S-t_0)+c_2\mathrm{Tr}S^2+c_3\mathrm{Tr}S^3+c_4(\mathrm{Tr}S-t_0)^2 .$$

| class | $c_0$ | $c_1$ | $c_2$ | $c_3$ | $c_4$ | sum for projective $M,O$ |
|---|---|---|---|---|---|---|
| 1 | 1.72755 | 0.0487 | −0.1727 | 0.1277 | 0.3098 | $b_1=18.8864$ |
| 2 | 2.66520 | 0.1566 | −0.3356 | 0.1415 | 3.5329 | $b_2=21.3642$ |

These are certified by box subdivision in $(\lambda_1,\lambda_2,\lambda_3)$. The $c_1$ terms sum to zero over $b,c$. The $c_4$ terms sum to $3c_4\sum_{M,O}(\sigma^2+x^2+y^2)$. An R4 member $M$ changes a class sum by at most
$$X_k(\sigma)=-3c_2D-3c_3(D^{(3)}+D)+3c_4(\sigma^2+z),$$
minus the term $9c_3\mathrm{Tr}[\sum_b(M_b-M_b^2)N]$.

**Third bound.** Decompose $A$ again. The result is
$$T\le F\le3b_1-\sum_{M,O}q(\sigma)-\sigma_A\big(2b_1-b_2-G_2-6.39(\sigma_M+\sigma_O)\big),\quad q(\sigma)=4.9\sigma-10.7\sigma^2 .$$
The last bracket is positive [D8, D9]. $q$ is concave with $q(0)=0$, and it exceeds $3b_1-T=0.1902$ at $0.0435$ and at $0.179$. Therefore [D10]
$$\sigma_M+\sigma_O<0.0435\quad\text{for every pair of members.}$$

**Gap for (2,1,0) next to small members** [D11]. If the other two members are R1/R4 with $\sigma_M+\sigma_O<0.0435$, then a triple with a (2,1,0) member has $F\le T-g_*$, where $g_*=2.019$. This uses $b_1+b_2+G_2$ plus the corrections $X_1+X_2$.

---

## 7. Removing R4 members

**7.1 One R4 member $N$ with two ON bases** [C2, D12]. Put $\hat R(Z)=m[\sum_{bc}B_{bc}\,2\mathrm{Re}\,\mathrm{Tr}(ZP_bP_c)-\frac23\sum B^2\,\mathrm{Tr}Z]$. It is linear, $\hat R(P_e)=R(e)$ and $\hat R(I)=0$. Let $\Psi(Z)=\sum_{bc}\lambda(Z+P_b+P_c)+\hat R(Z)$, which is convex.
The plane lemma says $\Psi(P_e)\le9+T_0=T/3$. Decompose $N$ as in Section 6:
$$F=\sum_j\Psi(N_j)\le(3-2\sigma)\tfrac T3+\sigma\big[\Psi(I-P_h)+\Psi(0)\big].$$
The $\lambda$-part of $\Psi(I-P_h)$ is at most $b_2$. Also $\hat R(I-P_h)=-R(h)$ and $\Psi(0)=9+\sum\sqrt{B_{bc}}$. The verifier certifies
$$J=\sum_{bc}\sqrt{B_{bc}}-R(h)\le5.27\quad\text{for all ON bases and all }h.$$
The method is that of Lemma 2.2. For the first term use the support function $\mathrm{Re}(\bar\omega_{bc}U_{bc}(\tau))$, with $\omega_{bc}$ the phase of $U_{bc}$; its second derivatives sum to at most $3\|Y^2\|_F\le3\rho^2$. Hence
$$F\le T-c_*\sigma,\qquad c_*=\tfrac{2T}3-b_2-9-5.27=2.0117 .$$

**7.2 Mixture inequality** [E1]. Let $N$ be R4 with $0<\sigma\le0.045$ and let $K$ be any Hermitian matrix. Put $\delta=(x-y)/\sigma$ and $\bar q=(1-\delta)/2=y/\sigma$. For a Bloch vector $\nu$ in the plane $e_0^\perp$ let $P_\nu$ be its projector. There are unit Bloch vectors $\hat n,u_2,u_3$ with
$$\sum_b\lambda(K+N_b)\le(1-\sigma)\big[\lambda(K+P_{e_0})+\lambda(K+P_{\hat n})+\lambda(K+P_{-\hat n})\big]+\sigma\big[\bar q\,\Lambda(u_2)+(1-\bar q)\Lambda(u_3)\big]+\kappa\sigma,$$
where $\Lambda(u)=\lambda(K+P_{e_0}+P_u)+\lambda(K+P_{-u})+\lambda(K)$ and $\kappa=0.3235$. The first bracket is an R1 POVM. Each $\Lambda(u)$ is a (2,1,0) POVM.

*Proof.* Let $\psi_b$ be a top unit vector of $K+N_b$. Use it as a trial vector on the right:
- $\psi_1$ for $\lambda(K+P_{e_0})$ and both $\lambda(K+P_{e_0}+P_{u_j})$;
- $\psi_2$ for $\lambda(K+P_{\hat n})$, $\lambda(K+P_{-u_2})$, and the $\lambda(K)$ of weight $\sigma(1-\bar q)$;
- $\psi_3$ for $\lambda(K+P_{-\hat n})$, $\lambda(K+P_{-u_3})$, and the $\lambda(K)$ of weight $\sigma\bar q$.

Each $\psi_b$ gets total weight 1 on $K$, so $K$ cancels. Let $\psi_b$ have weight $r_b\le1$ in the plane and Bloch part $s_b$, $|s_b|\le r_b$. Then $\langle\psi_b|P_\nu|\psi_b\rangle=\frac12(r_b+\nu\cdot s_b)$. The $r_b$ terms cancel, because $\sigma\bar q=y$ and $\sigma(1-\bar q)=x$. What remains is $\sigma\sum_bv_b\cdot s_b$.
Let $\hat g$ be the Bloch vector of $P_g$. From $N_2+N_3=P_h+(1-\sigma)P_g$ we get $(1-x)\hat v=H-\frac\sigma2\hat g$ and $(1-y)\hat w=-H-\frac\sigma2\hat g$, with
$$H\cdot\hat g=\delta(1-\tfrac\sigma2),\quad|H_\perp|=\sqrt{(1-\sigma)(1-\delta^2)},\quad|H|^2=1-\sigma+\tfrac14\sigma^2\delta^2 .$$
Then, with $w_0=(H-(1-\sigma)\hat n)/(2\sigma)$,
$$v_1=\tfrac12\big(\hat g-\bar qu_2-(1-\bar q)u_3\big),\quad v_2=w_0-\tfrac14\hat g+\tfrac12\bar qu_2,\quad v_3=-w_0-\tfrac14\hat g+\tfrac12(1-\bar q)u_3 .$$
So the excess is at most $\sigma(|v_1|+|v_2|+|v_3|)$. Choose $\hat n$ as $H/|H|$ rotated by $\sigma\nu(\delta)$. Choose $u_2,u_3$ at angles $b_2(\delta),b_3(\delta)$ from $\hat g$. The tables are in the verifier.
The factor $1/\sigma$ in $w_0$ is removed with $(1-|H|)/\sigma=(1-\frac14\sigma\delta^2)/(1+|H|)$. Interval evaluation over $\delta=\sin\omega\in[0,1]$, $\sigma\in[0,0.045]$ gives $|v_1|+|v_2|+|v_3|\le0.32265$ [E1]. The case $\delta<0$ follows by exchanging $N_2$ and $N_3$. ∎

**7.3 Conclusion** [D13]. Let $\sigma_1\ge\sigma_2\ge\sigma_3$ and put $\varepsilon=9\kappa-g_*$, which is positive and at most $0.893$. Apply 7.2 to member 3. There are nine matrices $K$, one for each pair of effects of the other members, so the total excess is $9\kappa\sigma_3$. Every triple with a (2,1,0) member is at most $T-g_*$ (Section 6). Hence, with sups over triples of the indicated type,
$$F(\sigma_1,\sigma_2,\sigma_3)\le(1-\sigma_3)F(\sigma_1,\sigma_2,\mathrm{R1})+\sigma_3(T+\varepsilon).$$
Apply 7.2 to member 2, then 7.1 to member 1:
$$F-T\le-c_*\sigma_1(1-\sigma_2-\sigma_3)+(\sigma_2+\sigma_3)\varepsilon\le-\sigma_1\big[c_*(1-0.0435)-2\varepsilon\big]\le-0.14\,\sigma_1 .$$
So $F\ge T$ forces $\sigma_1=0$. Then all members are ON bases, and $F\le T$ by Sections 1–4. This proves the theorem. $\blacksquare$

---

## 8. What the computer certifies

| label | statement | method |
|---|---|---|
| B1–B4 | second-order data at $M$; local radius $0.006$ | 50-digit arithmetic |
| C1, C2 | $R\ge-0.38m$; $J\le5.27$ | exhaustive 4-dimensional search |
| D1–D13 | class inequalities, bounds on $\sigma$, final margins | explicit cubics; exhaustive 3-dimensional search |
| E1 | $\kappa\le0.3235$ | interval evaluation on a 2-dimensional grid |
| G6 | $\Phi\le T_0$ | exhaustive 8-dimensional search |

**Rounding.** The searches use IEEE double precision, not directed rounding. Each test handles a few hundred operations on numbers of size $O(1)$, so its rounding error is of order $10^{-13}$. Every test keeps a safety tolerance of $10^{-9}$, and box radii are inflated by $10^{-10}$ or more.
Two operations lose more digits. Eigenphases near a double eigenvalue have error up to about $10^{-8}$; the local-ball test inflates them by $10^{-7}$. The $\arccos$ for $a=\angle(n,g_c)$ has error of order $10^{-16}/a$. A centre is never closer to $n$ than about half its box radius, and $a$ enters $x$ multiplied by that radius, so the effect stays near $10^{-16}$.
The largest root $t$ is bounded from above by Newton steps from $2\sqrt{s/3}$, which decrease monotonically to it.

**Negative controls.** The verifier also tests false variants. Examples are $p\le p_{\rm MUB}-10^{-6}$, $m=0.70$, $J\le5.2$, $\kappa\le0.31$, a lower $c_0$, and a local radius of $0.02$. Each is rejected.

**Reproduction.** The recorded run took 700 s and examined 1,697,194,926 boxes in G6; no box was left. `python verify_all.py` needs `numpy` and `mpmath` and uses one thread. It exits with code 0 only if all checks pass and all false variants are rejected. The option `--no-global` skips G6 and exits with code 2.
