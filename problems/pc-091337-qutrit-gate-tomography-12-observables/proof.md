# Twelve expectation values identify every qutrit gate

**Status: Full Solution.** The answer to the question "Is $N(3)\le 12$?" is **yes**.

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

A gate is a matrix $U\in U(3)$. Two gates are the same if they differ by a global phase. An observable is a Hermitian $9\times9$ matrix $H$. Its value is $\langle U|H|U\rangle$ with $|U\rangle=\sum_jU|j\rangle\otimes|j\rangle$. $N(3)$ is the smallest number of observables, fixed in advance, whose values separate every two different gates.

**Theorem 1.** The real and imaginary parts of these six complex numbers identify every qutrit gate:

$$
\begin{aligned}
v_{s1}&=10\,U_{s1}\bar U_{33}+U_{s3}\bar U_{32}, & v_{s2}&=10\,U_{s2}\bar U_{33}-U_{s3}\bar U_{31}\qquad(s=1,2),\\
q_1&=U_{11}\bar U_{32}-U_{31}\bar U_{22}, & q_2&=U_{21}\bar U_{32}+U_{31}\bar U_{12}.
\end{aligned}
$$

These are twelve real numbers. No gate is excluded. Hence $N(3)\le12$.

**Theorem 2.** No nine observables identify every qutrit gate. Hence $N(3)\ge10$.

Together: $10\le N(3)\le12$. The exact value of $N(3)$ is not decided here.

**What is new.** The problem statement lists the bounds $9\le N(3)\le14$, and 15 as the published upper bound [2]. The generic count $d^2+d=12$ of [3] is now reached with no exceptional gate.

**What is computed.** Sections 2 to 5 are done by hand. Section 6 needs one $4\times4$ determinant of polynomials. Section 7 needs Sturm counts for two integer polynomials in one variable. `verify_all.py` does both in exact integer and rational arithmetic. It uses no floating point.

## 2. The numbers are expectation values

The vector $|U\rangle$ has the entry $U_{ab}$ at position $(a,b)$. So $\mathrm{Re}(\kappa\,U_{ab}\bar U_{cd})=\langle U|H|U\rangle$, where the only nonzero entries of $H$ are $H_{(cd),(ab)}=\kappa/2$ and $H_{(ab),(cd)}=\bar\kappa/2$. The imaginary part uses $-i\kappa$ in place of $\kappa$. Each number in Theorem 1 is a sum of two such terms. All twelve numbers are unchanged by a global phase. The twelve functions and the constant 1 are linearly independent (check 4).

## 3. Normal form

Let $c=|U_{33}|$ and $s=\sqrt{1-c^2}$. Put

$$U_c=\begin{pmatrix}-c&0&s\\0&1&0\\s&0&c\end{pmatrix}.$$

**Lemma 1.** Up to a global phase, every gate is $U=\mathrm{diag}(g,1)\,U_c\,\mathrm{diag}(h,1)$ with $g\in U(2)$ and $h\in SU(2)$.

*Proof.* Choose the phase so that $U_{33}=c\ge0$. The vector $(U_{31},U_{32})$ has norm $s$. So there is $h\in SU(2)$ with $(U_{31},U_{32})=s\,(h_{11},h_{12})$. Then $U\,\mathrm{diag}(h,1)^{\dagger}$ and $U_c$ have the same third row. Their first two rows are orthonormal bases of the same plane. They differ by some $g\in U(2)$. ∎

Write $h=\begin{pmatrix}a&b\\-\bar b&\bar a\end{pmatrix}$ and $\mu=\overline{\det g}$, so $|\mu|=1$. Define

$$W(p,t)=\begin{pmatrix}c\,pt+\mu p^2\\ t^2+\mu c\,pt\end{pmatrix}.$$

**Lemma 2.** In the normal form,

$$v=g\,v_c\,h,\quad v_c=\begin{pmatrix}-10c^2&-s^2\\0&10c\end{pmatrix};\qquad q=-s\,g\,W(a,\bar b).$$

*Proof.* The entries are $U_{sj}=\bigl(g\,(-c\,h_{1j},h_{2j})^T\bigr)_s$ for $j\le2$, $U_{s3}=s\,g_{s1}$, and $(U_{31},U_{32},U_{33})=(sa,sb,c)$.

*For $v$.* The matrix $10\,U_{sj}\bar U_{33}$ is $10c\,g\,\mathrm{diag}(-c,1)\,h$. The row $(\bar U_{32},-\bar U_{31})=s(\bar b,-\bar a)$ is $-s$ times the second row of $h$. So the other term is $-s^2\,g\begin{pmatrix}0&1\\0&0\end{pmatrix}h$. The sum is $g\,v_c\,h$.

*For $q$.* Put $J(x,y)=(-\bar y,\bar x)$. Then $q=\bar U_{32}\,(U_{11},U_{21})^T+J\bigl(\bar U_{31}\,(U_{12},U_{22})^T\bigr)$. For $g\in U(2)$ we have $J(gw)=\overline{\det g}\;g\,J(w)$. The first term is $s\,g\,(-c\,a\bar b,\,-\bar b^2)^T$. In the second term, $J\bigl(\bar a(-cb,\bar a)\bigr)=(-a^2,\,-c\,a\bar b)$. This gives $q=-s\,g\,\bigl(c\,a\bar b+\mu a^2,\ \bar b^2+\mu c\,a\bar b\bigr)^T$. ∎

**Lemma 3.** $v$ determines $c$.

*Proof.* $\Vert v\Vert^2=\Vert v_c\Vert^2=100X^2+(1-X)^2+100X$ with $X=c^2$. Its derivative is $200X-2(1-X)+100\ge98$. ∎

From here on, $U$ and $U'$ are two gates with equal $v$ and equal $q$. They have the same $c$. Both are in normal form, with $(g,h)$ and $(g',h')$. Put $K=g^{-1}g'\in U(2)$ and $L=h'h^{-1}\in SU(2)$. Then

$$K\,v_c\,L=v_c.\tag{1}$$

We must show that $U$ and $U'$ are the same gate.

## 4. The cases $c=1$ and $c=0$

**$c=1$.** Then $s=0$, and $U=\mathrm{diag}(B,1)$. Here $v=10B$. So $U'=U$.

**$c=0$.** Then $s=1$ and $v_c$ has the single entry $-1$ in place $(1,2)$. By (1), $K=\mathrm{diag}(\lambda,\nu)$ and $L=\mathrm{diag}(\lambda,\bar\lambda)$ with $|\lambda|=|\nu|=1$. Put $p=a$ and $t=\bar b$. For $U'$ these become $\lambda p$ and $\bar\lambda t$, and $\mu$ becomes $\mu\bar\lambda\bar\nu$. Now $W(p,t)=(\mu p^2,t^2)$. So $q'=q$ reads

$$\mu\lambda^2\bar\nu\,p^2=\mu p^2,\qquad \nu\bar\lambda^2\,t^2=t^2.$$

Since $|p|^2+|t|^2=1$, one of $p,t$ is not zero. Either equation then gives $\nu=\lambda^2$. Then $\mathrm{diag}(\lambda,\lambda^2,1)\,U_0\,\mathrm{diag}(\lambda,\bar\lambda,1)=\lambda U_0$. So $U'$ and $U$ are the same gate.

## 5. The case $0<c<1$: the residual circle

Put $A=100c^2+s^2$ and $B=s^2-100c^2$, and

$$n=(20\,c^2,\,0,\,-A),\qquad m=(-20\,c,\,0,\,B),\qquad N^2=400c^4+A^2 .$$

The identity $A^2-B^2=400c^2s^2$ gives $|n|=|m|=N$. Direct calculation shows that the traceless parts of $v_c^\dagger v_c$ and $v_cv_c^\dagger$ are $\tfrac{s^2}{2}\,n\cdot\sigma$ and $\tfrac{s^2}{2}\,m\cdot\sigma$.

The matrix $v_c$ is invertible. By (1), $Kv_c=v_cL^{-1}$, and $K$ is unitary. So $L$ commutes with $v_c^\dagger v_c$. Since $n\ne0$, we get $L=\exp(i\varphi\,n\cdot\sigma/N)$ for some $\varphi$. Since $v_c(v_c^\dagger v_c)v_c^{-1}=v_cv_c^\dagger$, also $K=v_cL^{-1}v_c^{-1}=\exp(-i\varphi\,m\cdot\sigma/N)$.

If $\varphi\in2\pi\mathbb Z$, then $K=L=1$ and $U'=U$. **Assume $\varphi\notin2\pi\mathbb Z$.** We derive a contradiction.

Since $\det K=1$, both gates have the same $\mu$. Let $x=(a,\bar b)^T\ne0$. For $U'$ this vector becomes $\Lambda x$ with $\Lambda=\sigma_zL\sigma_z=\exp(i\varphi\,\Xi)$, where

$$\Xi=\Xi_0/N,\qquad \Xi_0=\begin{pmatrix}-A&-20c^2\\-20c^2&A\end{pmatrix};\qquad M=M_0/N,\quad M_0=m\cdot\sigma=\begin{pmatrix}B&-20c\\-20c&-B\end{pmatrix}.$$

By Lemma 2 and $s\ne0$, $q'=q$ is the condition

$$e^{-i\varphi M}\,W(e^{i\varphi\Xi}x)=W(x).\tag{2}$$

**Half angles.** Put $\theta=\varphi/2$ and $y=e^{i\theta\Xi}x\ne0$. Multiply (2) by $e^{i\theta M}$:

$$e^{-i\theta M}\,W(e^{i\theta\Xi}y)=e^{i\theta M}\,W(e^{-i\theta\Xi}y).\tag{3}$$

Let $W(\cdot,\cdot)$ be the symmetric complex-bilinear form with $W(y,y)=W(y)$. We have $\Xi^2=M^2=1$. So $e^{i\theta\Xi}=\cos\theta+i\sin\theta\,\Xi$, and the same holds for $M$. The part of the left side of (3) that is odd in $\theta$ must vanish:

$$2i\cos^2\theta\sin\theta\;W(y,\Xi y)-i\sin\theta\,M\bigl(\cos^2\theta\;W(y)-\sin^2\theta\;W(\Xi y)\bigr)=0 .$$

Here $\sin\theta\ne0$. Divide by $i\sin^3\theta$, put $u=\cot^2\theta\ge0$ and $\tau=uN^2$, and multiply by $N^3$:

$$2\tau\,W(y,\Xi_0y)=M_0\bigl(\tau\,W(y)-W(\Xi_0y)\bigr),\qquad y\ne0.\tag{4}$$

These are two homogeneous quadratic equations in $y=(y_1,y_2)\in\mathbb C^2$. The coefficients are integer polynomials in $c,\tau,\mu$.

## 6. The resultant

Two binary quadratic forms with a common zero $y\ne0$ have resultant 0. Let $R(c,\tau,\mu)$ be the resultant of the two equations (4). It is the $4\times4$ Sylvester determinant. Exact expansion gives (checks 15 and 16)

$$R=(1-c^2)\,\bigl[a_4(\mu^4+1)+a_3(\mu^3-\mu)+a_2\mu^2\bigr],\tag{5}$$

where $a_2,a_3,a_4$ are integer polynomials in $c,\tau$. For $\mu=e^{i\chi}$,

$$\frac{R}{(1-c^2)\mu^2}=a_2+2a_4\cos2\chi+2i\,a_3\sin\chi .$$

The real part lies between $a_2-2a_4$ and $a_2+2a_4$. So the contradiction follows from

**Proposition.** $a_2+2a_4>0$ and $a_2-2a_4>0$ for all $0<c<1$ and $\tau\ge0$.

Then $R\ne0$, so (4) has no solution $y\ne0$, and $\varphi\in2\pi\mathbb Z$. This proves Theorem 1. ∎

## 7. Proof of the Proposition

Both polynomials are even in $c$. Put $k=100c^2/s^2$, that is, $c^2=k/(100+k)$. Then $0<c<1$ is the same as $k>0$. With $\tau=uN^2$, exact expansion gives

$$a_2\pm2a_4=\frac{2^{24}\,5^{12}\,(26k^2+50k+25)^3}{(100+k)^{13}}\;G_\pm(k,u),\qquad G_\pm=\sum_{j=0}^4u^j\,G_{\pm,j}(k).$$

The coefficients of $G_+$ are:

| | $k^0$ | $k^1$ | $k^2$ | $k^3$ | $k^4$ | $k^5$ | $k^6$ | $k^7$ |
|---|---|---|---|---|---|---|---|---|
| $u^0$ | 1562500 | 9390625 | 23718750 | 32236250 | 24890000 | 10385700 | 1859000 | 17576 |
| $u^1$ | −18750000 | −87812500 | −159251250 | −131843750 | −36862600 | 11469200 | 6743048 | 66248 |
| $u^2$ | 84375000 | 332968750 | 499696250 | 348731250 | 118027700 | 30105200 | 9878544 | 93288 |
| $u^3$ | −168750000 | −641062500 | −868018750 | −434301250 | 21843200 | 67345600 | 6963944 | 58136 |
| $u^4$ | 126562500 | 536765625 | 889355000 | 709127500 | 266422900 | 38323900 | 1969448 | 13520 |

The coefficients of $G_-$ are the same, except for these:

| | $k^3$ | $k^4$ | $k^5$ | $k^6$ |
|---|---|---|---|---|
| $u^2$ | 348701250 | 117967400 | 30073400 | 9878232 |
| $u^3$ | −434201250 | 21724200 | 67282000 | 6963320 |
| $u^4$ | 709097500 | 266362600 | 38292100 | 1969136 |

We show $G_\pm(k,u)>0$ for $k>0$ and $u\ge0$. The same four steps hold for both signs (checks 22 to 31).

1. The coefficients of $u^4$ and of $u^0$ have only positive terms. So they are positive for $k>0$.
2. Substitute $k=10+\kappa$. All 40 coefficients in $(\kappa,u)$ are positive. So $G_\pm>0$ for $k\ge10$ and $u\ge0$.
3. The discriminant of $G_\pm$ in $u$ is $k^6D_\pm(k)$, where $D_\pm$ has degree 30. Sturm's theorem gives no zero of $D_\pm$ in $(0,10]$.
4. For $0<k\le10$, $G_\pm(k,\cdot)$ is a quartic with nonzero leading coefficient and four distinct complex roots. The roots depend continuously on $k$. A real root can become non-real, or the reverse, only if two roots meet. So the number of real roots is constant on $(0,10]$. At $k=1$ Sturm's theorem gives no real root. So there is no real root for any $k$ in $(0,10]$. The leading coefficient is positive, so $G_\pm>0$. ∎

At $k=0$ both polynomials equal $1562500\,(3u-1)^4$. So the zero-free region touches a zero at its edge $c=0$. This is why $c=0$ is treated separately in Section 4.

## 8. Scope of Theorem 1

- The theorem is for exact data and for gates that are known to be unitary. This is the question as stated.
- The map is injective, but it is not an immersion. Take $U=\mathrm{diag}(g,1)$ and a tangent direction with $\delta U_{33}=0$ and zero change in the upper-left block. The first-order change of $v$ is 0. The first-order change of $q$ is $\overline{\delta U_{32}}\,(g_{11},g_{21})+\delta U_{31}\,(-\bar g_{22},\bar g_{12})$. The two vectors are proportional, because $g$ is unitary. So there is a real 2-dimensional space of stationary directions at every gate with $|U_{33}|=1$. The set gives no uniform error bound. In the language of [2] it is not stable.
- Whether twelve observables can also be stable is not decided here.
- The weight 10 matters. For the weights $(2,1)$ in place of $(10,1)$ the Proposition is false (checks 38 and 39).

## 9. Proof of Theorem 2

Write $M=PU(3)$, a closed connected 8-manifold. Suppose nine observables identify every gate. Their values give a continuous injective map $M\to\mathbb R^9\subset S^9$. Since $M$ is compact, it is a homeomorphism onto its image. We regard $M$ as a subset of $S^9$. All cohomology has coefficients $\mathbb F_2$.

**Step 1, the ring $H^*(M)$.** The bundle $SU(2)\to SU(3)\to S^5$ gives a cell structure $SU(3)=S^3\cup_fe^5\cup e^8$. In its exact sequence, $\pi_5(S^5)\to\pi_4(S^3)\to\pi_4(SU(3))\to\pi_4(S^5)=0$, the first map sends a generator to $\pm[f]$. Now $\pi_4(SU(3))=\pi_4(U(3))$ is in the stable range, so it is 0 by Bott periodicity. So $[f]$ generates $\pi_4(S^3)=\mathbb Z/2$. The generator is the suspension of the Hopf map [4, Corollary 4J.4]. So the 5-skeleton is $\Sigma\mathbb{CP}^2$ up to homotopy. In $\mathbb{CP}^2$ the operation $Sq^2$ on $H^2$ is the cup square, which is not zero. $Sq^2$ commutes with suspension. So $H^*(SU(3))$ has the basis $1,x_3,x_5,x_8$, with $Sq^2x_3=x_5$. By Poincaré duality $x_3x_5=x_8\ne0$.

The covering $SU(3)\to M$ has 3 sheets, and its deck group acts by multiplication with central elements. These maps are homotopic to the identity, because $SU(3)$ is connected. By the transfer [4, Proposition 3G.1], $H^*(M)\to H^*(SU(3))$ is an isomorphism. It respects products and $Sq^2$. So $H^*(M)$ has the same description.

**Step 2, two sides.** For a compact set $Z\subset S^9$ let $\check H^i(Z)$ be the direct limit of $H^i(V)$ over the open sets $V\supset Z$. It has products and Steenrod squares, and it is natural for inclusions. For the manifold $M$ it is the usual $H^i(M)$. Duality with $\mathbb F_2$ coefficients gives $\check H^i(Z)\cong H_{9-i}(S^9,S^9\setminus Z)$ [4, Theorem 3.44 and the remarks on Čech cohomology after Corollary 3.45]. For $Z=M$ and $i=8$ we get $\tilde H_0(S^9\setminus M)\cong H^8(M)=\mathbb F_2$. So $S^9\setminus M$ has two components $W_1,W_2$. Put $X_1=W_1\cup M=S^9\setminus W_2$ and $X_2=W_2\cup M=S^9\setminus W_1$. They are compact, $X_1\cap X_2=M$ and $X_1\cup X_2=S^9$. Duality also gives $\check H^8(X_1)\cong\tilde H_0(W_2)=0$ and $\check H^8(X_2)\cong\tilde H_0(W_1)=0$.

**Step 3, the splitting.** The Mayer–Vietoris sequence of open sets passes to the limit. For $i=3$ it shows that

$$\check H^3(X_1)\oplus\check H^3(X_2)\to H^3(M)$$

is onto, because $H^4(S^9)=0$. Now $H^3(M)=\{0,x_3\}$. So for one of the two sides, say $X_1$, there is $\xi\in\check H^3(X_1)$ that restricts to $x_3$. Then $\xi\cdot Sq^2\xi\in\check H^8(X_1)=0$ restricts to $x_3\cdot Sq^2x_3=x_3x_5\ne0$. This is a contradiction. ∎

## 10. Checks

`python3 -I -B verify_all.py` runs all exact checks in about one second. It needs only the Python standard library. Its output is in `verification_output.txt`.

| Part | Content | Role |
|---|---|---|
| A | observables, independence, phase invariance | check of Section 2 |
| B, C, D | the formulas of Sections 3 to 5 at exact random gates | cross-check of the hand calculation |
| E | the resultant and its form (5) | **needed for the proof** |
| F | tables, Sturm counts, positivity | **needed for the proof** |
| G | random exact pairs of gates | cross-check |
| H | negative controls | show that bad sets and bad certificates are rejected |
| I | finite algebra of Section 9 | cross-check; the topology is not machine-checked |

The set was found by a numerical search. The proof does not use that search.

## Sources

I opened each source below. For [1] to [3] I read the arXiv versions.

1. G. Gutoski and N. Johnston, *Process tomography for unitary quantum channels*, J. Math. Phys. **55**, 032201 (2014), [doi:10.1063/1.4867625](https://doi.org/10.1063/1.4867625), [arXiv:1309.0840](https://arxiv.org/abs/1309.0840). It asks for the minimum number of observables. It gives $4d^2-2d-4$ for $d\ge3$, which is 26 for a qutrit.
2. M. Kech, P. Vrana and M. M. Wolf, *The role of topology in quantum tomography*, J. Phys. A **48**, 265303 (2015), [doi:10.1088/1751-8113/48/26/265303](https://doi.org/10.1088/1751-8113/48/26/265303), [arXiv:1503.00506](https://arxiv.org/abs/1503.00506). Proposition IV.10 gives $n^2-1+4n-5$, which is 15 for $n=3$.
3. C. H. Baldwin, A. Kalev and I. H. Deutsch, *Quantum process tomography of unitary and near-unitary maps*, Phys. Rev. A **90**, 012110 (2014), [doi:10.1103/PhysRevA.90.012110](https://doi.org/10.1103/PhysRevA.90.012110), [arXiv:1404.2877](https://arxiv.org/abs/1404.2877). It gives $d^2+d$ measurement outcomes, and the method excludes a set of measure zero.
4. A. Hatcher, *Algebraic Topology*, [online edition](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf). Used: Theorem 3.44, Corollary 3.45 and the remarks after it, Proposition 3G.1, the Bott periodicity table in Section 4.2, Corollary 4J.4, and the properties of $Sq^i$ in Section 4.L.
