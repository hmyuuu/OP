# OP-0066: thirteen local settings are necessary and sufficient for the fidelity of the six-qubit Dicke state

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Problem:** OP-0066, physics-commons issue #12166.

**Status: FULL SOLUTION (computer-assisted).** The answer to the question is **no**. No list of 10, 11 or 12 local settings determines the fidelity. The minimum is exactly **13**. This holds also if each qubit has its own axes.

## 0. Results and scope

Let $`|D\rangle`$ be the six-qubit Dicke state with three excitations. Let $T$ be its table of $3^6$ correlations, $`T_{j_1\dots j_6}=\langle D|\sigma_{j_1}\otimes\cdots\otimes\sigma_{j_6}|D\rangle`$ with $`j_q\in\{x,y,z\}`$.

**Theorem 1 (main result).** If $`T=\sum_{i=1}^k c_i\,a_{i1}\otimes\cdots\otimes a_{i6}`$ with real $`c_i`$ and $`a_{iq}\in\mathbb R^3`$, then $k\ge13$. There is such a decomposition with $k=13$. So the minimum number of local settings that determine $`\langle D|\rho|D\rangle`$ for every $\rho$ is 13.

**Theorem 2 (equal axes, sharp signs).** If $`T=\sum_i c_i\,a_i^{\otimes6}`$ with real $`c_i\neq0`$, then at least 7 of the $`c_i`$ are positive and at least 6 are negative. Both bounds are attained by one decomposition with 13 terms.

**Theorem 3 (reduction to equal axes).** If $T$ has a real decomposition with $k\le12$ product terms, then it has a real decomposition $`\sum_i c_i\,a_i^{\otimes 6}`$ with at most $k$ terms.

Theorems 2 and 3 give the lower bound of Theorem 1.

**What is written proof and what is computation.** The argument below is complete, but two finite steps use exact computation in `verify_all.py`:

- an inequality in four bounded variables (Section 5), proved by branch and bound in integer arithmetic with outward rounding;
- a polynomial identity with positive definite Gram matrices (Section 6), checked in exact integer arithmetic. The certificate was found by numerical semidefinite programming and then rounded. The proof does not depend on how it was found.

The existence of the 13 settings is an interval Newton test in rational arithmetic (Section 7). It confirms the solution given in the problem statement.

**What is not claimed.** The theorem is about exact determination. It gives no lower limit for the error of an approximation of $T$ with 12 terms. It does not treat other Dicke states or adaptive or entangled measurements.

## 1. The condition on the settings

**Lemma 1.** Settings $i=1,\dots,k$ with axes $`a_{iq}`$ determine the fidelity if and only if $T$ is a real linear combination of the tensors $`a_{i1}\otimes\cdots\otimes a_{i6}`$.

*Proof.* The statistics of setting $i$ are equivalent to the averages of the products of the operators $`a_{iq}\cdot\sigma^{(q)}`$ over all subsets of qubits. The fidelity is determined if $`|D\rangle\langle D|`$ is in the real span $R$ of these products. If it is not in $R$, there is a Hermitian $X$ that is orthogonal to $R$ with $\langle D|X|D\rangle\ne0$. $R$ contains the identity, so $\operatorname{tr}X=0$. Then $`\frac1{64}\mathbf 1`$ and $`\frac1{64}\mathbf 1+\eta X`$ are, for small $\eta>0$, two states with equal statistics and different fidelities. The six-body parts give the necessary condition.

It is also sufficient. On a permutation-symmetric pure state, $`\sigma^{(p)}\cdot\sigma^{(q)}`$ has the value 1 for each pair $p\ne q$. So the contraction of two slots of $T$ gives the four-body table. Two more contractions give the two-body table and the number 1. The same contraction of $`a_{i1}\otimes\cdots\otimes a_{i6}`$ gives $`a_{ip}\cdot a_{iq}`$ times the product of the other four vectors, and setting $i$ measures this product. All odd-order correlations of $`|D\rangle`$ vanish. ∎

$T$ is the symmetric tensor of the form $`r^6-9r^4z^2+9r^2z^4-z^6`$ with $r^2=x^2+y^2$. The verifier computes all components of $T$ from the state vector.

## 2. The linear form $L$

For a sextic form $\varphi$ let $L(\varphi)$ be its contraction with $T$: $`L(x^ay^bz^c)=T_{x\cdots xy\cdots yz\cdots z}`$. If $`T=\sum c_ia_i^{\otimes6}`$, then $`L(\varphi)=\sum_ic_i\varphi(a_i)`$.

With $w=x+iy$ we have $`L(w^i\bar w^jz^k)=0`$ unless $i=j$ and $k$ is even, and

$$L(r^6)=\tfrac{16}5,\quad L(r^4z^2)=-\tfrac85,\quad L(r^2z^4)=\tfrac65,\quad L(z^6)=-1 .$$

Let $`C_e=\langle w^3,\bar w^3,w^2\bar w,w\bar w^2,wz^2,\bar wz^2\rangle`$ be the 6-dimensional space of cubics that are even in $z$. Let $`Q_e=\langle w^2,w\bar w,\bar w^2,z^2\rangle`$ be the quadrics that are even in $z$. The cubics that are odd in $z$ are $`zQ_e`$, of dimension 4.

**Lemma 2.** $`L(eo)=0`$ for $`e\in C_e`$, $`o\in zQ_e`$. The form $g\mapsto L(g^2)$ is positive definite on $`C_e`$ and negative definite on $`zQ_e`$. So its signature on the 10-dimensional space of cubics is $(6,4)$.

*Proof.* $L$ vanishes on forms odd in $z$. The Gram matrices split by the weight in $w$. On $`C_e`$: $\frac{16}5>0$ for $w^3$, and $`\begin{pmatrix}16/5&-8/5\\-8/5&6/5\end{pmatrix}`$ for $`wr^2,wz^2`$, with determinant $\frac{32}{25}$. On $`zQ_e`$: $-\frac85$ for $w^2z$, and $`\begin{pmatrix}-1&6/5\\6/5&-8/5\end{pmatrix}`$ for $`z^3,zr^2`$, with determinant $\frac4{25}$ and negative diagonal. ∎

**Consequence.** Take $`T=\sum c_ia_i^{\otimes6}`$. Then $`L(g^2)=\sum c_ig(a_i)^2`$. So at least 6 of the $`c_i`$ are positive and at least 4 are negative. Also, the $27\times27$ matrix of $T$ for the split (qubits 1–3 | qubits 4–6) has rank 10. Its column space is all of $`\Sigma:=\mathrm{Sym}^3(\mathbb R^3)`$.

## 3. Proof of Theorem 3

Let $k\le12$ be the smallest possible number of real product terms. Take a decomposition $`T=\sum_{i=1}^kc_i\,a_{i1}\otimes\cdots\otimes a_{i6}`$. All $`c_i`$ and $`a_{iq}`$ are nonzero.

**Step 1: every split has a symmetric side.** Let $S$ be a set of three slots and $S'$ its complement. Put $`u_i=\bigotimes_{q\in S}a_{iq}`$ and $`v_i=\bigotimes_{q\in S'}a_{iq}`$. Let $`r_S,r_{S'}`$ be the dimensions of the spans of the $`u_i`$ and of the $`v_i`$. The matrix $`\sum c_iu_iv_i^{T}`$ has rank 10. Sylvester's rank inequality gives $`10\ge r_S+r_{S'}-k`$. So $`r_S+r_{S'}\le22`$, and one of the two numbers is at most 11. Let it be $`r_S`$.

*Claim: all $`u_i`$ are symmetric tensors.* The span $U$ of the $`u_i`$ contains the column space $\Sigma$, which has dimension 10. Suppose that some $`u_i`$ is not symmetric. Then $`U=\Sigma\oplus\langle t\rangle`$. Write $`u_i\equiv\lambda_it`$ modulo $\Sigma$, and let $`I=\{i:\lambda_i\neq0\}\ne\emptyset`$. The columns of $`\sum c_iu_iv_i^T`$ are in $\Sigma$, so

$$\sum_{i\in I}c_i\lambda_iv_i=0 .\tag{3.1}$$

The map $`\alpha_{pq}`$ that antisymmetrizes two of the three slots vanishes on $\Sigma$. So $`\alpha_{pq}(u_j)=\lambda_j\alpha_{pq}(t)`$ for all $j$. Fix $i\in I$.

- *The three factors of $`u_i=a\otimes b\otimes c`$ are pairwise not parallel.* For $j\in I$ with $`u_j=a_j\otimes b_j\otimes c_j`$, $`\alpha_{12}`$ shows that $`(a_j\wedge b_j)\otimes c_j`$ is a nonzero multiple of $`(a\wedge b)\otimes c`$. So $`c_j\parallel c`$. In the same way $`a_j\parallel a`$ and $`b_j\parallel b`$. So $`u_j=\mu_ju_i`$ and $`\lambda_j=\mu_j\lambda_i`$. By (3.1), $`\sum_{j\in I}c_ju_j\otimes v_j=\lambda_i^{-1}u_i\otimes\sum_{j\in I}c_j\lambda_jv_j=0`$. These terms can be removed. This contradicts the minimality of $k$.
- *Exactly two factors are parallel,* say $`u_i=a\otimes a\otimes b`$ with $a\nparallel b$. Then $`\alpha_{12}(t)=0`$. So for each $j\in I$ the first two factors are parallel, and we can write $`u_j=a_j\otimes a_j\otimes b_j`$ up to a scalar in $`b_j`$. Now $`\alpha_{23}`$ shows that $`a_j\otimes(a_j\wedge b_j)`$ is a nonzero multiple of $`a\otimes(a\wedge b)`$. So we can take $`a_j=a`$, and then $`b_j=\mu_jb+\nu_ja`$. This gives $`\lambda_j=\mu_j\lambda_i`$. By (3.1), $`\sum_{j\in I}c_ju_j\otimes v_j=a\otimes a\otimes a\otimes\sum_{j\in I}c_j\nu_jv_j`$. By (3.1) the $`v_j`$, $j\in I$, are linearly dependent. So the last sum is a combination of $|I|-1$ of them. The number of terms falls. This contradicts the minimality of $k$.

So all $`u_i`$ are symmetric. A nonzero symmetric product has parallel factors. So for each $i$ the vectors $`a_{iq}`$, $q\in S$, are parallel.

**Step 2: five slots agree.** Call two slots $q,q'$ equivalent if $`a_{iq}\parallel a_{iq'}`$ for every $i$. This is an equivalence relation on the six slots. By Step 1, each of the 10 splits $S|S'$ has a side inside one class. Then one class has at least 5 elements. Indeed, some class $K$ has at least 3 elements. If $K=\{1,2,3\}$, then the split $124|356$ has no such side. If $K=\{1,2,3,4\}$, then the split $125|346$ has no such side. (The verifier also checks all 203 partitions.)

After a permutation of the slots, $`T=\sum_ic_i\,a_i^{\otimes5}\otimes b_i`$. By minimality the $`a_i`$ are pairwise not parallel.

**Step 3: the last slot.** $T$ does not change if slots 5 and 6 are exchanged. So

$$\sum_ic_i\,a_i^{\otimes4}\otimes(a_i\wedge b_i)=0 .\tag{3.2}$$

Let $`N=\{\nu\in\mathbb R^k:\sum\nu_ia_i^{\otimes4}=0\}`$ and let $`h_d`$ be the dimension of the span of the $`a_i^{\otimes d}`$. The split $123|456$ gives $`h_3=10`$. We show $`h_4\ge\min(k,11)`$. Choose a linear form $\ell$ with $`\ell(a_i)\ne0`$ for all $i$. Let $`F_d`$ be the space of functions $`i\mapsto g(a_i)/\ell(a_i)^d`$, with $g$ a form of degree $d$. Then $`\dim F_d=h_d`$, $`F_d\subset F_{d+1}`$, and $`F_{d+1}`$ is spanned by the products $`(x_j/\ell)F_d`$. If $`F_3=F_4`$, then $`F_3`$ is stable under multiplication by the functions $`x_j/\ell`$. It contains 1, and the functions $`x_j/\ell`$ separate the points. So $`F_3`$ contains all functions and $`h_3=k`$. Hence $`h_4\ge\min(k,11)`$ and $`\dim N=k-h_4\le1`$.

If $`a_i\parallel b_i`$ for all $i$, the decomposition has the form $`\sum c_i'a_i^{\otimes6}`$ and we are done. If not, (3.2) says that each coordinate of $`(c_i\,a_i\wedge b_i)_i`$ is in $N$. So $\dim N=1$, $N=\langle\nu\rangle$, and $`c_i\,a_i\wedge b_i=\nu_i\omega`$ with a fixed $\omega\ne0$. Let $`J=\{i:\nu_i\ne0\}`$. For $i\in J$, both $`a_i`$ and $`b_i`$ are in the plane $\Pi$ that belongs to $\omega$. For $i\notin J$, $`b_i\parallel a_i`$. So

$$B:=\sum_{i\in J}c_i\,a_i^{\otimes5}\otimes b_i=T-\sum_{i\notin J}c_i'\,a_i^{\otimes6}$$

is a symmetric tensor in $\mathrm{Sym}^6(\Pi)$. Fourth powers of five pairwise non-parallel vectors in a plane are linearly independent (Vandermonde). So $|J|\ge6$. By Lemma 3, $B$ is a combination of at most 6 sixth powers. So $T$ is a combination of at most $k$ sixth powers. ∎

**Lemma 3.** Each $`B\in\mathrm{Sym}^6(\mathbb R^2)`$ is a real linear combination of six sixth powers $`v_j^{\otimes6}`$.

*Proof.* For angles $`\theta_1<\dots<\theta_6<\theta_1+\pi`$ let $`q_\theta(v)=\prod_j\det(e(\theta_j),v)`$, where $`e(\theta)=(\cos\theta,\sin\theta)`$. Move the angles continuously from $`(\theta_1,\dots,\theta_6)`$ to $`(\theta_2,\dots,\theta_6,\theta_1+\pi)`$ and keep the order. The final form is $`-q_\theta`$. So the contraction $`\langle q_\theta,B\rangle`$ changes its sign or is zero, and it vanishes for some $\theta$. The six tensors $`e(\theta_j)^{\otimes6}`$ are independent and are in the hyperplane of all tensors with zero contraction with $`q_\theta`$. This hyperplane has dimension 6. So the six tensors span it, and it contains $B$. ∎

## 4. Plan for equal axes

From now on $`T=\sum_ic_i\,a_i^{\otimes6}`$ with real $`c_i\ne0`$. Terms with parallel axes are merged. This does not increase the number of positive or of negative terms, so it is enough to prove Theorem 2 after the merge. Let $`\mathcal P`$ and $`\mathcal N`$ be the sets of axes with positive and with negative $`c_i`$. Section 5 shows $`|\mathcal N|\ge6`$. Section 6 shows $`|\mathcal P|\ge7`$.

## 5. At least six negative terms

Suppose that $`|\mathcal N|\le5`$. The space of quadratic forms has dimension 6. So there is a form $q\ne0$ that vanishes on $`\mathcal N`$. For each linear form $\ell$

$$L(q^2\ell^2)=\sum_{a_i\in\mathcal P}c_i\,q(a_i)^2\ell(a_i)^2\ge0 .$$

So the $3\times3$ matrix $`M_q=\big(L(q^2x_ix_j)\big)`$ is positive semidefinite.

**Lemma 4.** Let $q\ne0$ and $`M_q\succeq0`$. Then $q$ or $-q$ is positive definite, or the real zeros of $q$ are the multiples of one vector.

This finishes the section. By Lemma 4, $`\mathcal N`$ contains at most one axis. Then $L(g^2)$ has at most one negative square. This contradicts the 4 negative squares of Lemma 2.

*Proof of Lemma 4.* $L$ is invariant under rotations about the $z$ axis. So we can rotate such that

$$q=\alpha x^2+\beta xy+\delta y^2+\gamma z^2+t\,xz .$$

Let $X,Y,Z$ be the diagonal entries of $`5M_q`$. The moments of Section 2 give

$$X+Z=2\big(\alpha^2-(\delta-\gamma)^2\big),\quad 5M_{xz}=-2t(3\alpha+\delta-3\gamma),\quad 5M_{yz}=-2t\beta .\tag{5.1}$$

*Case $\alpha=0$.* Then $X+Z\ge0$ gives $\delta=\gamma$ and $X=Z=0$. So the entries $`M_{xz},M_{yz}`$ are zero: $t\delta=t\beta=0$. Here $X=2\delta^2+\beta^2-3t^2=0$. So $q=0$, a contradiction.

So we can scale $q$ to $\alpha=1$. Put $`\varepsilon=1-(\gamma-\delta)`$. Then $X+Z=2\varepsilon(2-\varepsilon)$, so $0\le\varepsilon\le2$.

*Case $\varepsilon=0$.* Then $\gamma=1+\delta$ and $X=Z=0$. So $`5M_{xz}=4t\delta=0`$ and $t\beta=0$. Here $Z=3t^2-2\delta^2-2-\beta^2=0$. So $t\neq0$, $\delta=\beta=0$, $\gamma=1$ and $t^2=\frac23$. The form $q=x^2+txz+z^2$ is zero only on the $y$ axis.

*Case $0<\varepsilon\le2$.* Define $\rho$ by $`\delta=\frac{\varepsilon(3-\rho)}2`$. Then $`\gamma=1+\frac{\varepsilon(1-\rho)}2`$. Write $\tau=t^2$ and $u=\beta^2$. Then

$$\begin{aligned}Z&=3\tau-\big[\tfrac12\varepsilon^2(1-\rho)^2+3\varepsilon^2-4\varepsilon+2+u\big],\\ Y+Z&=2\tau+2\varepsilon^2(2-\rho),\qquad 5M_{xz}=-2t\varepsilon\rho,\qquad 5M_{yz}=-2t\beta .\end{aligned}\tag{5.2}$$

The matrix is positive semidefinite. We use four consequences. Let $a=1-\rho$ and $v=u/\varepsilon$.

- (a) $Z\ge0$: $\;6\tau\ge\varepsilon^2a^2+6\varepsilon^2-8\varepsilon+4+2u$.
- (b) $Z\le X+Z$: $\;6\tau\le\varepsilon^2a^2+2\varepsilon^2+4+2u$.
- (c) $`XZ\ge(5M_{xz})^2`$ and $`XZ\le(\frac{X+Z}2)^2`$: $\;4\tau\rho^2\le(2-\varepsilon)^2$.
- (d) $`YZ\ge(5M_{yz})^2=4\tau u`$, $Z\le2\varepsilon(2-\varepsilon)$ and $Y\le2\tau+2\varepsilon^2(2-\rho)$: $\;v\tau\le(2-\varepsilon)\big(\tau+\varepsilon^2(1+a)\big)$.

*Bounds of the variables.* By (a), $`3\tau\ge3\varepsilon^2-4\varepsilon+2\ge\frac23`$, so $\tau\ge\frac29$. With (c), $`\rho^2\le\frac{3(2-\varepsilon)^2}{4(3\varepsilon^2-4\varepsilon+2)}\le\frac94`$, because $`9(3\varepsilon^2-4\varepsilon+2)-3(2-\varepsilon)^2=6(2\varepsilon-1)^2\ge0`$. So $`-\frac12\le a\le\frac52`$, and $`\delta\ge\frac34\varepsilon>0`$, $`\gamma\ge1-\frac\varepsilon4>0`$. By (d), $`v\le2+\frac{32}{27}\cdot\frac72\cdot\frac92<21`$, because $`(2-\varepsilon)\varepsilon^2\le\frac{32}{27}`$. Also by (d), $`u\tau\le\varepsilon(2-\varepsilon)(\tau+14)\le\tau+14`$. If $\tau\ge8$, then (b) gives $`3\tau\le\frac{25}2+6+1+\frac{14}8<24`$, a contradiction. So $`(\varepsilon,a,\tau,v)\in[0,2]\times[-\frac12,\frac52]\times[\frac29,8]\times[0,21]`$.

*The inequality.* On this box, (a)–(d) with $u=\varepsilon v$ imply

$$v(2+\varepsilon a)+\tau(2+a)<2(2+a)(2+\varepsilon a),\qquad\text{that is}\qquad\frac{\beta^2}{4\delta}+\frac{t^2}{4\gamma}<1 .\tag{5.3}$$

The verifier proves (5.3) by branch and bound. It covers the box by about 4000 small boxes. On each of them, integer interval arithmetic with outward rounding shows that one of (a)–(d) fails or that (5.3) holds. (In a numerical scan the maximum of the left side of the second form was about 0.72.)

By (5.3) and $\delta,\gamma>0$, the form $q$ is positive definite: its matrix has the determinant $`\delta\gamma\big(1-\frac{\beta^2}{4\delta}-\frac{t^2}{4\gamma}\big)>0`$, and the minors $1$ and $`\delta-\frac{\beta^2}4`$ are positive. ∎

## 6. At least seven positive terms

Suppose that $`|\mathcal P|\le6`$.

**6.1 The space $V$ and the map $E$.** By Lemma 2 the form $L(g^2)$ has 6 positive squares. So $`|\mathcal P|=6`$, and the evaluations of cubics at the six points $`P=(p_1,\dots,p_6)`$ of $`\mathcal P`$ are linearly independent. Let $V$ be the space of cubics that vanish on $P$. Then $\dim V=4$, and for $g\in V$

$$L(g^2)=\sum_{a_i\in\mathcal N}c_ig(a_i)^2\le0 .\tag{6.1}$$

$L(g^2)$ is positive definite on $`C_e`$. So $`V\cap C_e=0`$. Since $`\dim V=4=\dim zQ_e`$, $V$ is a graph: there is a unique linear map $`E:Q_e\to C_e`$ with

$$V=\{g_h:=zh+E(h):\;h\in Q_e\} .$$

Because $`V\cap C_e=0`$, the evaluation $`C_e\to\mathbb R^6`$ on $P$ is an isomorphism. Let $U$ be the open set of all six-tuples $`P\in(\mathbb R^3)^6`$ with this property. For $P\in U$ the condition $`E(h)(p_i)=-z(p_i)h(p_i)`$ defines $E$. The coordinates of $E$ are rational functions of $P$ without poles on $U$. If $P\in U$, no $`p_i`$ is on the $z$ axis, because all forms in $`C_e`$ vanish there. For $P\in U$ the evaluations of cubics are independent too, so $V=\{g_h\}$ holds for each $P\in U$.

Define Hermitian forms on the complexified spaces: $`\langle h,h'\rangle_o=-L(z^2\bar hh')`$ on $`Q_e`$ and $`\langle e,e'\rangle_e=L(\bar ee')`$ on $`C_e`$. Both are positive definite. Since $`L(zh\,e)=0`$, (6.1) says

$$\langle\xi,\xi\rangle_o-\langle E\xi,E\xi\rangle_e\ge0\qquad\text{for all }\xi\in Q_e\otimes\mathbb C .\tag{6.2}$$

We show that (6.2) is impossible for every $P\in U$.

**6.2 Relations for $E$.** Call $P\in U$ *generic* if no conic contains the six points and no line contains three of them. The generic $P$ are dense in $U$, since the exceptions are zeros of nonzero polynomials. Let $P$ be generic.

*Syzygies.* Choose a linear form $\ell(x,y)$ that is nonzero at all $`p_i`$. The evaluation on $P$ maps $`\ell C_e`$ onto $\mathbb R^6$. So the space of quartics that vanish on $P$ has dimension $15-6=9$. The products $`xg,yg,zg`$ with $g\in V$ are in this space. So the kernel $K$ of $`V^3\to\{\text{quartics}\}`$ has dimension at least $12-9=3$. An element of $K$ is a relation $`xg_{h_1}+yg_{h_2}+zg_H=0`$. Its parts odd and even in $z$ are

$$xh_1+yh_2=-E(H),\qquad xE(h_1)+yE(h_2)+z^2H=0 .\tag{6.3}$$

The coefficient of $z^4$ shows that $H\in B:=\langle w^2,w\bar w,\bar w^2\rangle$. If $H=0$, then $`h_1=y\lambda`$ and $`h_2=-x\lambda`$ with a linear form $\lambda(x,y)$, and $`xE(y\lambda)=yE(x\lambda)`$. So $`E(x\lambda)=xk`$ and $`E(y\lambda)=yk`$ with a quadratic form $k$. Then $x(z\lambda+k)$ and $y(z\lambda+k)$ are in $V$. No $`p_i`$ has $x=y=0$. So $z\lambda+k$ vanishes on $P$. Since $P$ is not on a conic, $\lambda=0$ and the relation is trivial. So $K\to B$, relation $\mapsto H$, is injective. Since $\dim K\ge3=\dim B$, it is an isomorphism. For each $H\in B$ there is exactly one relation (6.3).

*Coordinates.* We work over $\mathbb C$. Write $`xh_1+yh_2=wa+\bar wb`$ with $`a=\frac{h_1-ih_2}2`$, $`b=\frac{h_1+ih_2}2`$. Then (6.3) reads

$$wa(H)+\bar wb(H)=-E(H),\qquad wE(a(H))+\bar wE(b(H))+z^2H=0 .\tag{6.4}$$

Fix the linear map $`s=(s_a,s_b):C_e\to Q_e^2`$ with $`ws_a(e)+\bar ws_b(e)=e`$ and with the values

$$w^3\mapsto(w^2,0),\;\; w^2\bar w\mapsto(\tfrac12w\bar w,\tfrac12w^2),\;\; w\bar w^2\mapsto(\tfrac12\bar w^2,\tfrac12w\bar w),\;\; \bar w^3\mapsto(0,\bar w^2),\;\; wz^2\mapsto(z^2,0),\;\;\bar wz^2\mapsto(0,z^2).$$

The solutions of the first equation of (6.4) are $`a(H)=-s_a(E(H))+\bar w\,l(H)`$ and $`b(H)=-s_b(E(H))-w\,l(H)`$, with $`l(H)\in\langle w,\bar w\rangle`$. This defines a linear map $`l:B\to\langle w,\bar w\rangle`$. Let $`A_{e,h}`$ be the 24 coordinates of $E$ in the monomial bases, $`E(h)=\sum_eA_{e,h}e`$, and let $`l_{f,H}`$ be the 6 coordinates of $l$. $E$ is real and the relation for each $H$ is unique. So

$$\overline{A_{e,h}}=A_{\bar e,\bar h},\qquad\overline{l_{f,H}}=-l_{\bar f,\bar H} .\tag{6.5}$$

The second equation of (6.4), for the three $H$ and the eight monomials $`w^i\bar w^j`$ $(i+j=4)$, $`w^i\bar w^jz^2`$ $(i+j=2)$, gives 24 quadratic relations **(q)**.

*Two more relations.* Write the relation for $H$ as $`zg_H+\sum_{K}\Lambda_{HK}\,g_K+\kappa_H\,g_{z^2}=0`$, where $K$ runs over $`w^2,w\bar w,\bar w^2`$. Here $`\Lambda_{HK}=wa(H)_K+\bar wb(H)_K`$ and $`\kappa_H=wa(H)_{z^2}+\bar wb(H)_{z^2}`$ are linear forms in $w,\bar w$. So $`(z\mathbf 1+\Lambda)(g_K)_K=-\kappa\,g_{z^2}`$. By Cramer's rule, $`g_{z^2}`$ divides $`\Delta g`$ for all $g\in V$, with $`\Delta=\det(z\mathbf 1+\Lambda)`$.

The elements of $V$ have no common factor. A common factor of degree 3 is impossible because $\dim V=4$. A common factor $d$ of degree 2 would give $V=d\cdot U'$ with a 4-dimensional space $U'$ of linear forms, which is impossible. If $d$ has degree 1, then $V=d\cdot U'$ with a 4-dimensional space $U'$ of quadrics. ($V$ is real. If $d$ is not real up to a factor, then $\bar d$ is a second common factor and we have the case of degree 2. So $d$ is real.) At most two of the points are on the line $d=0$. So $U'$ vanishes on at least four points, and no three of them are collinear. Such quadrics form a space of dimension 2. This is a contradiction.

Let $\pi^m$ be the exact power of an irreducible form $\pi$ in $`g_{z^2}`$. Choose $g\in V$ that is not divisible by $\pi$. Then $\pi^m$ divides $\Delta$. So $`g_{z^2}`$ divides $\Delta$. Both are cubics with the coefficient 1 at $z^3$. So

$$z^3+z^2\operatorname{tr}\Lambda+z\,e_2(\Lambda)+\det\Lambda=g_{z^2}=z^3+E(z^2),$$

where $`e_2`$ is the sum of the principal $2\times2$ minors. $`E(z^2)`$ is even in $z$. The coefficients of $z^2$ and $z$ give

- **(t)** $\operatorname{tr}\Lambda=$ the coefficient of $z^2$ in $`E(z^2)`$: 2 linear relations;
- **(e)** $`e_2(\Lambda)=0`$: 3 quadratic relations.

(q), (t) and (e) are 29 polynomial relations $`R_1=\dots=R_{29}=0`$ in the 30 numbers $`(A,l)`$. The verifier builds them from these definitions. It also tests them exactly on random integer points.

**6.3 The certificate.** Let $\gamma=\frac3{200}$. The certificate in `verify_all.py` consists of rational numbers $`y_n`$, monomials $`m_n`$ in $(A,l)$, indices $`\iota_n\in\{1,\dots,29\}`$, and real symmetric matrices $`S^{(j)}`$ and $`W^{(j)}`$. The rows of $`S^{(j)}`$ belong to vectors $`v^{(j)}`$ of monomials from $`1,A_i,A_iA_{i'}`$. The rows of $`W^{(j)}`$ belong to pairs $(\mu,h)$ with $`\mu\in\{1,A_i\}`$ and $h$ a monomial of $`Q_e`$. The verifier checks two facts exactly.

- All $`S^{(j)}`$ (sizes 67, 60, 35, 17, 4, 1, 7, 4, 1) and all $`W^{(j)}`$ (sizes 2, 1, 25, 16, 6, 1) are positive definite.
- For all $(A,l)$ with the real structure (6.5),

$$\operatorname{Re}\sum_n y_n\,m_n\,R_{\iota_n}=\gamma+\sum_jv^{(j)*}S^{(j)}v^{(j)}+\sum_j\sum_{\alpha,\beta}W^{(j)}_{\alpha\beta}\Big[\langle\xi_\alpha,\xi_\beta\rangle_o-\langle E\xi_\alpha,E\xi_\beta\rangle_e\Big],\qquad\xi_{(\mu,h)}=\mu\,\bar h .\tag{6.6}$$

The check of (6.6) is an identity of polynomials: the difference $D$ of the two sides, with (6.5) used for the complex conjugates, satisfies $D+\bar D=0$ coefficient by coefficient.

**6.4 Conclusion.** The right side of (6.6) depends only on $A$. Call it $J(A)$. For generic $P$ all $`R_i`$ vanish at $(A(P),l(P))$, so $J(A(P))=0$. $J(A(P))$ is continuous on $U$ and the generic $P$ are dense. So $J(A(P))=0$ for all $P\in U$.

Now let (6.2) hold for some $P\in U$. Write $`W^{(j)}=\sum_rr\,r^T`$ with real vectors $r$. The last sum in (6.6) is a sum of terms $`\langle\xi,\xi\rangle_o-\langle E\xi,E\xi\rangle_e`$ with $`\xi=\sum_\alpha r_\alpha\xi_\alpha`$. These terms are $\ge0$ by (6.2). The terms with $`S^{(j)}`$ are also $\ge0$. So $J(A(P))\ge\gamma>0$. This is a contradiction. So $`|\mathcal P|\ge7`$. ∎

With Section 5 this proves the bounds of Theorem 2. So a decomposition $`\sum c_ia_i^{\otimes6}`$ of $T$ has at least $7+6=13$ terms. By Theorem 3, a decomposition into $k\le12$ arbitrary real product terms does not exist.

## 7. Thirteen settings are enough

All qubits use the same axis. The axes (not normalized) are $(\pm X,Y,1)$ for four pairs $(X,Y)$, four axes $(0,Y,1)$, and $(1,0,0)$. Five parameters are fixed: $Y=\frac35$ and $Y=\frac3{10}$ for the first two pairs, and $Y=0,-\frac9{10},-\frac25$ for three of the single axes. Then the 16 equations for the monomials $`x^{a}y^bz^{6-a-b}`$ with even $a$ have 16 unknowns. The equations with odd $a$ hold by the mirror symmetry. The approximate solution is

| Axis | Weight for this axis |
|---|---|
| $(\pm0.718513532615,\;0.6,\;1)$ | $-4.596861106392$ each |
| $(\pm0.471174701599,\;0.3,\;1)$ | $13.347107110837$ each |
| $(\pm0.993870469453,\;0.886631349891,\;1)$ | $0.628355024117$ each |
| $(\pm0.616174978867,\;0.016845798836,\;1)$ | $-2.398453768155$ each |
| $(0,0,1)$ | $-26.636825945982$ |
| $(0,-0.9,1)$ | $-2.814562867246$ |
| $(0,-0.4,1)$ | $14.238678741240$ |
| $(0,-1.438488271683,1)$ | $0.252415551174$ |
| $(1,0,0)$ | $1.024285809765$ |

Let $f$ be the 16 polynomials and $`x_0`$ the refined rational start point. Let $A$ be a rational approximate inverse of the Jacobian $J$. In the maximum norm and with the radius $r=10^{-9}$ the verifier shows

$$\|Af(x_0)\|+\kappa r\le r,\qquad\kappa=\sup_{\|x-x_0\|\le r}\|\mathbf 1-AJ(x)\|<1 .$$

So $x\mapsto x-Af(x)$ maps the ball into itself and is a contraction. $A$ is invertible because $\kappa<1$. So the fixed point is an exact real solution. It has 7 positive and 6 negative weights. So both bounds in Theorem 2 are sharp. With Lemma 1 this proves Theorem 1. ∎

## 8. How to verify

`python3 -I -B verify_all.py` uses only the Python standard library and runs in a few seconds. Its output is in `verification_output.txt`. The lines marked "sample" are extra tests on random exact data. The proof does not use them. The negative controls show that changed certificates, changed targets, false inequalities and missing hypotheses are rejected.

## References

1. G. Tóth, W. Wieczorek, R. Krischek, N. Kiesel, P. Michelberger and H. Weinfurter, *Practical methods for witnessing genuine multi-qubit entanglement in the vicinity of symmetric states*, New J. Phys. **11**, 083002 (2009), [doi:10.1088/1367-2630/11/8/083002](https://doi.org/10.1088/1367-2630/11/8/083002). Opened as [arXiv:0903.3910](https://arxiv.org/abs/0903.3910). It gives 21 settings for this projector and says that "it would be interesting to look for better upper bounds". It is background only.
2. W. Wieczorek, R. Krischek, N. Kiesel, P. Michelberger, G. Tóth and H. Weinfurter, *Experimental entanglement of a six-photon symmetric Dicke state*, Phys. Rev. Lett. **103**, 020504 (2009), [doi:10.1103/PhysRevLett.103.020504](https://doi.org/10.1103/PhysRevLett.103.020504). Opened as [arXiv:0903.2213](https://arxiv.org/abs/0903.2213). It reports the use of 21 settings and a measurement time of 31.5 h. It is background only.
3. Problem statement OP-0066, [physics-commons issue #12166](https://github.com/OpenRSI-Foundation/physics-commons/issues/12166). Read as the local copy `PROBLEM.md` and `sources.md`. It is the source of the question, of Lemma 1, of the lower bound 10 and of the 13 settings.

The proof uses no result from the literature other than textbook linear algebra and elementary algebra. The journal versions of [1] and [2] were not opened. I did not do a new literature search for this solution.
