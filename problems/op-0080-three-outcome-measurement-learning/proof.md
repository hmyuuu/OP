# The constant C_3 for learning an unknown three-outcome measurement

**Status: Full Solution (not peer reviewed).** The limit exists. Its value is the solution of an explicit eigenvalue problem. Both bounds are proved below. The numerical value is certified in exact rational arithmetic. I know no closed form for the eigenvalue.

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Checks `[nn]` refer to `verify_all.py`. They cover the numbers and the finite identities. The limits $N\to\infty$ are proved in the text, not by the program.

## 1. Result

Let $E_3$ be the set of $3\times3$ complex correlation matrices. It is a convex set in $\mathbb C^3=\mathbb R^6$:

$$E_3=\Bigl\{(z_{12},z_{13},z_{23})\in\mathbb C^3:\ \begin{pmatrix}1&z_{12}&z_{13}\\ \bar z_{12}&1&z_{23}\\ \bar z_{13}&\bar z_{23}&1\end{pmatrix}\succeq0\Bigr\}.$$

Let $\lambda_1(\Omega)$ be the lowest eigenvalue of $-\Delta$ on $\Omega$ with zero boundary values. Here $\Delta=\sum_{i<j}(\partial_{x_{ij}}^2+\partial_{y_{ij}}^2)$ and $z_{ij}=x_{ij}+iy_{ij}$.

> **Theorem 1.** $\displaystyle C_3=\lim_{N\to\infty}N^2(1-F_3(N))=\tfrac32\,\lambda_1(E_3).$
>
> **Theorem 2.** $26.53541726749<\lambda_1(E_3)<26.53541726753$. Hence
> $$39.80312590124<C_3<39.80312590129 .$$

**Reduced form.** The ground state depends only on $x=|z_{12}|^2$, $y=|z_{23}|^2$, $z=|z_{13}|^2$ and $s=\mathrm{Re}(z_{12}z_{23}\bar z_{13})$. With $(x_1,x_2,x_3)=(x,y,z)$ the equation is

$$4\sum_{i=1}^3\Bigl(f_{x_i}+x_if_{x_ix_i}+s\,f_{x_is}+\tfrac{x_jx_k}{4}f_{ss}\Bigr)=-\lambda f,\qquad f=0\ \text{ on }\ 1-x-y-z+2s=0,$$

on the region $x_i\le1$, $s^2\le xyz$, $1-x-y-z+2s\ge0$ (check [01]).

**Remarks.**
- The old bracket was $[\frac43j_0^2,\frac{14}3\pi^2]\approx[7.711,46.058]$. Neither end was tight ([41], [47], [48]).
- The upper bound uses measurement boxes only. The lower bound also holds if the learner may use the unitary $U^\dagger$ instead of the box. So the two boxes have the same constant.
- The learner of Section 4 stores only a classical estimate of the basis. Quantum memory during storage is used, but a coherent retrieval gives no gain in the leading constant.
- The same formula for two outcomes is $C_2=\lambda_1(\text{unit disc})=j_0^2$. This agrees with `sources.md`, Section 4 ([21]). For general $d$ the argument suggests $C_d=\frac d2\lambda_1(E_d)$. I write the proof only for $d=3$.

## 2. Notation and one lemma on convex sets

For $\mu=(\mu_1,\mu_2,\mu_3)$ with $\mu_a\ge0$ and $\sum\mu_a=1$, let

$$D_\mu=\{Z=(z_{12},z_{13},z_{23}):\ \mathrm{diag}(\mu)+\text{offdiag}(Z)\succeq0\},\qquad D:=D_{(1/3,1/3,1/3)}=\tfrac13E_3 .$$

So $\lambda_1(D)=9\lambda_1(E_3)$, and Theorem 1 says $C_3=\frac16\lambda_1(D)$. Let $B_\eta$ be the open ball of radius $\eta$ in $\mathbb R^6$. The set $D_\mu$ is compact and convex. The ball $B_r$ lies in $D$ for some $r>0$.

**Lemma 1.** For all $\mu$ and $\eta>0$: $\lambda_1(D_\mu+B_\eta)\ge(1+\eta/r)^{-2}\lambda_1(D)$.

*Proof.* First let $\Omega_1,\dots,\Omega_m$ be bounded, open and convex, and let $\Omega=\frac1m\sum\Omega_i$ (Minkowski average). Then
$$\lambda_1(\Omega)\le\tfrac1m\textstyle\sum_i\lambda_1(\Omega_i).\qquad(2.1)$$
This follows from the stronger inequality of Brascamp and Lieb (J. Funct. Anal. 22, 366 (1976)). A direct proof is short. For a time grid $0=t_0<\dots<t_k=T$ let $f_i(x_0,\dots,x_k)$ be the indicator of "all $x_l\in\Omega_i$" times the Gaussian increment densities. Let $f$ be the same for $\Omega$. Gaussian densities are log-concave, so $f(\frac1m\sum_ix^{(i)})\ge\prod_if_i(x^{(i)})^{1/m}$. The Prékopa–Leindler inequality gives $\int f\ge\prod_i(\int f_i)^{1/m}$. Refine the grid. The integral tends to $\int_\Omega(e^{T\Delta_\Omega}1)\,dx=e^{-T\lambda_1(\Omega)+o(T)}$. Take logarithms, divide by $T$, and let $T\to\infty$.

Now a permutation $\sigma\in S_3$ of the indices is a linear isometry of $\mathbb R^6$. It maps $D_\mu$ to $D_{\sigma\mu}$. So the six sets $D_{\sigma\mu}+B_\eta$ have the same $\lambda_1$. Sums of positive matrices are positive, so their Minkowski average lies in $D+B_\eta\subset(1+\eta/r)D$. Apply (2.1), monotonicity in the domain, and scaling. $\square$

## 3. Lower bound: $\liminf N^2(1-F_3(N))\ge\frac16\lambda_1(D)$

### 3.1 Covariant form of a learner

One use of the box is simulated by $U^\dagger$ followed by a coherent copy of the basis index. Dilate all other operations to isometries, and give the environment to the learner. This can only help. After $N$ uses the memory is a unit vector $\varphi_U\in M$. Its components are homogeneous polynomials of degree $N$ in the entries of $\bar U$. Retrieval is a POVM $\{Q^0_i\}$ on $\mathbb C^3\otimes M$. This covers every adaptive learner.

Add a register $W\in U(3)$ with Haar measure. Define in $L^2(U(3);M)$

$$\Phi_U(W)=\varphi_{WU},\qquad(\pi(V)f)(W)=f(WV),\qquad (Q_if)(W)=(W^\dagger\otimes1)Q^0_i(W\otimes1)f(W).$$

Then $\pi(V)\Phi_U=\Phi_{VU}$, and each $Q_i$ commutes with $V\otimes\pi(V)$. The new learner has the same average score. With $\Phi:=\Phi_1$,

$$3F=\sum_i\langle i,\Phi|Q_i|i,\Phi\rangle .$$

*Fixed weight.* For diagonal unitary $D'$ we have $D'|i\rangle=e^{i\alpha_i}|i\rangle$. So $\pi(D')\Phi$ gives the same score as $\Phi$. Average over $D'$. The score becomes a convex sum over the weight components of $\Phi$. So we may take $\Phi$ to be a unit weight vector.

### 3.2 Generators

Let $E_{ab}=|a\rangle\langle b|$. Define $\Pi_{ab}$ by $\pi(e^{i\epsilon X})=1+i\epsilon\sum X_{ab}\Pi_{ab}+O(\epsilon^2)$ and put $P_{ab}=-\Pi_{ab}/N$. On polynomials of degree $N$ in $\bar W$ the operator $NP_{ab}$ is a sum of $N$ copies of $E_{ba}$, one for each factor. Therefore, on this space:

- $P_{ab}^\dagger=P_{ba}$, $\|P_{ab}\|\le1$, $\sum_aP_{aa}=1$, and $\sum_{ab}\bar c_ac_bP_{ab}\ge0$ for all $c\in\mathbb C^3$;
- $\|[P_{ab},P_{cd}]\|\le2/N$;
- $P_{aa}\Phi=\mu^{(N)}_a\Phi$, where $\mu^{(N)}$ is the weight divided by $N$.

Covariance gives, for all $a,b,i$ (check [22]),

$$[1\otimes P_{ab},Q_i]=\tfrac1N[E_{ab}\otimes1,Q_i].\qquad(3.1)$$

The same holds for $\sqrt{Q_i}$. Vectors such as $Q_i|l,\Phi\rangle$ are polynomials of degree $1$ in $W$ and $N+1$ in $\bar W$. There $\|P_{ab}\|\le(N+2)/N$. So all words of fixed length in the $P_{ab}$ stay bounded.

### 3.3 The error controls six operators

Let $\varepsilon^2=3(1-F)=\sum_{i\ne j}\langle i,\Phi|Q_j|i,\Phi\rangle$. Since $0\le Q\le1$,

$$\|\sqrt{Q_j}|i,\Phi\rangle\|\le\varepsilon,\quad\|Q_j|i,\Phi\rangle\|\le\varepsilon\ (j\ne i),\qquad\|(1-Q_i)|i,\Phi\rangle\|\le\varepsilon.\qquad(3.2)$$

For $i\neq j$ let $B_{ij}=\langle i|Q_i|j\rangle$. This is an operator on the memory. Then

$$3(1-F)\ \ge\sum_{i\ne j}\|Q_i|j,\Phi\rangle\|^2\ \ge\ \sum_{i<j}\bigl(\|B_{ij}\Phi\|^2+\|B_{ji}\Phi\|^2\bigr).\qquad(3.3)$$

Two facts follow.

(a) $B_{ji}=-B_{ij}^\dagger-R$ with $R=\langle j|Q_k|i\rangle$ and $k$ the third index, because $\sum_lQ_l=1$ (check [26]).

(b) By (3.1), check [24],
$$N[P_{ab},B_{ij}]=\delta_{ia}\langle b|Q_i|j\rangle-\delta_{bj}\langle i|Q_i|a\rangle .\qquad(3.4)$$
By (3.2), $\langle k|Q_i|l\rangle\Phi=\delta_{ki}\delta_{li}\Phi+O(\varepsilon)$. So the right side of (3.4), applied to $\Phi$, is $-\delta_{ai}\delta_{bj}\Phi+O(\varepsilon)$.

### 3.4 The variational inequality

For each pair $i<j$ fix a noncommutative polynomial $v=v_{ij}$ in the off-diagonal $P_{ab}$. It does not depend on $N$. From $\|x\|^2\ge2\mathrm{Re}\langle y,x\rangle-\|y\|^2$ with $y=v\Phi$ and $y=v^\dagger\Phi$, and from (a),

$$N^2\bigl(\|B_{ij}\Phi\|^2+\|B_{ji}\Phi\|^2\bigr)\ge2N\,\mathrm{Re}\langle\Phi,[v^\dagger,B_{ij}]\Phi\rangle-2N\,\mathrm{Re}\langle\Phi,vR\,\Phi\rangle-\|v\Phi\|^2-\|v^\dagger\Phi\|^2.\qquad(3.5)$$

Work along a subsequence with $N^2(1-F)\to\liminf N^2(1-F_3(N))$. We may assume that this is finite. (For each $N$ use a learner within $N^{-3}$ of the optimum.) Then $\varepsilon=O(1/N)$.

*The $R$ term.* $\langle\Phi,vR\Phi\rangle=\langle\sqrt{Q_k}(1\otimes v^\dagger)|j,\Phi\rangle,\sqrt{Q_k}|i,\Phi\rangle\rangle$. By (3.1), $\sqrt{Q_k}$ commutes with $1\otimes v^\dagger$ up to $O(1/N)$. So both factors are $O(1/N)$ by (3.2). The term $N\langle\Phi,vR\Phi\rangle$ is $O(1/N)$.

*The commutator term.* Expand $N[v^\dagger,B_{ij}]$ with the product rule. It is a sum of terms $w_1\,C_{ab}\,w_2$. Here $w_1,w_2$ are words and $C_{ab}=N[P_{ab},B_{ij}]$. By (3.1), $C_{ab}$ commutes with $w_2$ up to $O(1/N)$. By (b), $C_{ab}\Phi=-\delta_{ai}\delta_{bj}\Phi+O(1/N)$. So up to $O(1/N)$ each letter $P_{ij}$ in $v^\dagger$ is replaced in turn by $-1$, and every other letter gives zero.

*The limit measure.* The words in the $P_{ab}$ are bounded and commute up to $O(1/N)$. Pass to a further subsequence such that all expectations $\langle\Phi,w(P)\Phi\rangle$ converge and $\mu^{(N)}\to\mu$. The limit is a positive functional on commutative polynomials in $p=(p_{ab})$ with bounded generators. So it is given by a probability measure $m$. By Section 3.2, $m$ lives on Hermitian matrices $p\succeq0$ with diagonal $\mu$. So $m$ is a probability measure on $D_\mu$, with coordinates $p_{ij}$, $i<j$.

Write $w_{ij}=\overline{v_{ij}}$ for the commutative symbol of $v_{ij}^\dagger$. Sum (3.5) over pairs and use (3.3):

$$3\liminf N^2(1-F_3(N))\ \ge\ \int_{D_\mu}\sum_{i<j}\Bigl(-2\,\mathrm{Re}\,\partial_{p_{ij}}w_{ij}-2|w_{ij}|^2\Bigr)dm .\qquad(3.6)$$

This holds for all polynomials $w_{ij}$ in $p,\bar p$. Polynomials are dense in $C^1$ on the compact convex set $D_\mu$. So (3.6) holds for all $w_{ij}$ that are $C^1$ near $D_\mu$.

### 3.5 Choice of the test field

Let $\eta>0$. Let $g>0$ be the ground state of $\Omega=D_\mu+B_\eta$, with eigenvalue $\lambda_1(\Omega)$. It is smooth and positive on $\Omega\supset D_\mu$. This is true also if some $\mu_a=0$. Put $w_{ij}=\partial_{\bar p_{ij}}g/g$. In real terms this is the vector field $V=\nabla g/(2g)$, with $2\mathrm{Re}\,\partial_pw=\mathrm{div}V$ and $|w|^2=|V|^2$. Then (check [27])

$$-\mathrm{div}V-2|V|^2=-\frac{\Delta g}{2g}=\tfrac12\lambda_1(\Omega).$$

So $3\liminf N^2(1-F_3)\ge\frac12\lambda_1(D_\mu+B_\eta)\ge\frac12(1+\eta/r)^{-2}\lambda_1(D)$ by Lemma 1. Let $\eta\to0$:

$$\liminf_{N\to\infty}N^2(1-F_3(N))\ge\tfrac16\lambda_1(D)=\tfrac32\lambda_1(E_3).\qquad\blacksquare$$

## 4. Upper bound: $\limsup N^2(1-F_3(N))\le\frac16\lambda_1(D)$

For off-diagonal Hermitian $X$ put $|X|^2=\sum_{i<j}|X_{ij}|^2$. Each $U$ with $P_U$ near $P_1$ has the form $U=e^{iH}D'$ with $D'$ diagonal and $H$ small, off-diagonal and Hermitian. The box does not depend on $D'$.

If the true unitary is $e^{iX/n}D'$ and we measure in the basis of $e^{i\hat X/n}$, then for bounded $X,\hat X$

$$1-F=\tfrac23\,|X-\hat X|^2/n^2+O(n^{-3}).\qquad(4.1)$$

### 4.1 Local scheme

**Proposition 2.** Let $\psi=h$ on $D$ and $\psi=0$ outside, where
$$h(t)=\det(t)\,|t_{12}t_{13}t_{23}|^2\,k(t),\qquad\|\psi\|_2=1 .$$
Here $t$ is the matrix with diagonal $\frac13$ and off-diagonal entries $t_{ij}$, and $k$ is a real polynomial invariant under conjugation of $t$ by diagonal unitaries. Let $\kappa=\frac14\int|\nabla\psi|^2$. For all $L,\delta>0$ there is $n_0$ such that for $n\ge n_0$ there is a parallel scheme with $n$ uses of the box. It returns $\hat X$ with $|\hat X|\le L$, and
$$\mathbb E|\hat X-X|^2\le\kappa+\delta\qquad\text{for every }U=e^{iX/n}D',\ |X|\le L .$$

**Operators.** On $H_n=(\mathbb C^3)^{\otimes n}=\bigoplus_\lambda V_\lambda\otimes S_\lambda$ let $T_{ab}=\frac1n\sum_kE_{ab}^{(k)}$. Then $\|T_{ab}\|\le1$, $[T_{ab},T_{cd}]=\frac1n(\delta_{bc}T_{ad}-\delta_{ad}T_{cb})$, and $U^{\otimes n}=e^{iX(T)}$ with $X(T)=\sum X_{ab}T_{ab}$ for $U=e^{iX/n}$. Let $d_\lambda=\dim V_\lambda$ and $f_\lambda=\dim S_\lambda$. Let $G$ act on $V_\lambda\otimes S_\lambda$ as $G_\lambda=n^{-3}\sqrt{d_\lambda/f_\lambda}$. It commutes with $U^{\otimes n}$ and with all $T_{ab}$. Write $h$ as a sum of ordered monomials in the $T_{ab}$, each of weight zero. This gives $h(T)$.

A string $z\in\{0,1,2\}^n$ has weight $\mu(z)$ (the numbers of each symbol). Let $\chi$ be the projector on weights with $|\mu_a-n/3|\le K$ for all $a$, where $K=\lfloor n^{3/4}\rfloor$. Let $A=c_n\,h(T)\,G\,\chi$ with $\mathrm{tr}A^\dagger A=1$.

**Scheme.** Prepare $|\Psi\rangle=\sum_{s}|s\rangle\otimes\overline{A|s\rangle}$. It has norm 1. Send the first $n$ systems through the box. For outcome $z$ the memory is $\langle z|U^{\dagger\otimes n}|\Psi\rangle=\overline{AU^{\otimes n}|z\rangle}$. The complex conjugation is fixed and known, so we may work with $AU^{\otimes n}|z\rangle$.

### 4.2 Weight-space traces

For a word $w$ in the $T_{ab}$ of total weight zero let

$$\tau_\mu(w)=n^{-6}\sum_{\lambda}d_\lambda\,\mathrm{tr}_{V_\lambda[\mu]}w(T)=\sum_{z:\,\mu(z)=\mu}\langle z|G\,w(T)\,G|z\rangle .$$

**Lemma 3.** Suppose that the symbol of $w$ contains the factor $|t_{12}t_{13}t_{23}|^2$. Then $\tau_\mu(w)\to c\int_Dw(t)\,dZ$ for a fixed $c>0$, uniformly over $|\mu_a-n/3|\le K$.

*Proof.*

1. *Bounded.* There are at most $(n+1)^2$ shapes, $d_\lambda\le\frac12(n+2)^3$, and $\dim V_\lambda[\mu]\le n+1$ (one free Gelfand–Tsetlin label, check [31]). So $|\tau_\mu(w)|\le C$.
2. *Slow change in $\mu$.* $T_{ij}$ shifts the weight by $\alpha=e_i-e_j$. Cyclicity of the trace gives, for $q$ of weight zero, $\tau_\mu(T_{ij}T_{ji}q)=\tau_{\mu-\alpha}(T_{ji}\,q\,T_{ij})$ (check [30]). Reordering costs $O(1/n)$. So $\tau_\mu(T_{ij}T_{ji}q)=\tau_{\mu-\alpha}(T_{ij}T_{ji}q)+O(1/n)$. The word $w$ can be written with each factor $T_{ij}T_{ji}$ in front, up to $O(1/n)$. So $|\tau_\mu(w)-\tau_{\mu'}(w)|\le C|\mu-\mu'|/n$ for neighbours in every root direction, and then for all $\mu,\mu'$.
3. *Average over $\mu$.* Let $\phi$ be a continuous function of the diagonal. Then $n^{-2}\sum_\mu\phi(\mu/n)\tau_\mu(w)=n^{-8}\sum_\lambda d_\lambda\mathrm{tr}_{V_\lambda}(\phi(\mathrm{diag}T)w(T))$. Let $m$ be a limit measure of this bounded positive functional, as in Section 3.4. It lives on $\mathcal P=\{t\succeq0,\mathrm{tr}\,t=1\}$. The trace over $V_\lambda$ is invariant, so $m$ is invariant under conjugation by $U(3)$. Apply $\sum T_{a_1a_2}T_{a_2a_3}\cdots T_{a_ka_1}$ to a highest weight vector and move raising operators to the right. This Casimir operator is $\sum_a(\lambda_a/n)^k+O(1/n)$. So the spectrum of $t$ under $m$ has the limit law of $n^{-8}\sum_\lambda d_\lambda^2\delta_{\lambda/n}$. Its density is proportional to $\prod_{i<j}(x_i-x_j)^2$ on ordered $x$. By the Weyl integration formula, $m$ is a constant times Lebesgue measure on $\mathcal P$.
4. *Conclusion.* By step 3 the averages of $\tau_\mu(w)$ over small windows around $\mu/n=(\frac13,\frac13,\frac13)$ converge to averages of $c\int_{D_x}w\,dZ$. This integral is continuous in $x$ there. By step 2 the function $\tau_\mu(w)$ is equicontinuous on the scale $n$. So it converges as claimed. $\square$

Checks [32] and [33] illustrate Lemma 3. For example, the normalised value for $T_{12}T_{21}$ at $\mu=(\frac n3,\frac n3,\frac n3)$ is exactly $\frac1{27}+\frac1{3n}$ at $n=6,12,24,48$, and $\frac1{27}$ is the average of $|t_{12}|^2$ over $D$.

### 4.3 Proof of Proposition 2

**Memory states.** The operators $h(T),G$ and $U^{\otimes n}$ commute with permutations. So all statements depend on $z$ only through $\mu(z)$. Call $z$ good if $|\mu_a(z)-n/3|\le K-M$, with $M=\lfloor n^{1/2}\rfloor$. Let $z$ be good.

- $X(T)$ changes each weight entry by at most 1 and $\|X(T)\|\le C_L$. Expand $e^{iX(T)}$. The part of $U^{\otimes n}G|z\rangle$ outside $\chi$ has norm at most $\|Gz\|\sum_{l>M}C_L^l/l!$. This is smaller than any power of $1/n$, relative to $\|Gz\|$.
- $U^{\dagger}T_{ab}U=T_{ab}+O(1/n)$ in norm, where $U$ stands for $U^{\otimes n}$. So $h(T)U^{\otimes n}=U^{\otimes n}(h(T)+O(1/n))$.
- By Lemma 3, $\|h(T)G|z\rangle\|^2=\tau_\mu(h^\dagger h)/\#_\mu$, where $\#_\mu$ is the number of strings of weight $\mu$. Also $\tau_\mu(h^\dagger h)\to c\int_D|h|^2=c>0$. And $\|Gz\|^2=\tau_\mu(1)/\#_\mu\le C/\#_\mu$.

Therefore, after normalisation, the memory is
$$\Phi_n(X)=e^{iX(T)}\,\frac{h(T)G|z\rangle}{\|h(T)G|z\rangle\|}+o(1),$$
uniformly in good $z$ and $|X|\le L$. The probability of weight $\mu$ is $c_n^2(\tau_\mu(h^\dagger h)+o(1))$. This is asymptotically the same for all good weights. The normalisation $c_n^2\sum_\mu\tau_\mu(h^\dagger h)=1$ runs over all weights in $\chi$. So bad $z$ have total probability $O(M/K)+o(1)\to0$. For bad $z$ return $\hat X=0$.

**Limit model.** Let $\Phi(X)\in L^2(D)$ be $\Phi(X)(t)=\exp\bigl(2i\,\mathrm{Re}\sum_{a<b}X_{ab}t_{ab}\bigr)\psi(t)$. Since $e^{-iY(T)}e^{iX(T)}=e^{i(X-Y)(T)}+O(1/n)$, Lemma 3 gives

$$\langle\Phi_n(Y),\Phi_n(X)\rangle\to\int_De^{2i\,\mathrm{Re}\sum_{a<b}(X-Y)_{ab}t_{ab}}|\psi|^2dZ=\langle\Phi(Y),\Phi(X)\rangle ,\qquad(4.2)$$

uniformly in $|X|,|Y|\le L$ and in good $z$. (Expand the exponential. It converges in norm. Each term contains $h^\dagger h$, so Lemma 3 applies.)

**Transfer.** For each good $z$ there are contractions $W_n:H_n\to L^2(D)$ with $\sup_{|X|\le L}\|W_n\Phi_n(X)-\Phi(X)\|\to0$, uniformly in $z$. To see this, take a finite net $X_1,\dots,X_k$. Let $R_n,R$ be the maps $e_l\mapsto\Phi_n(X_l),\Phi(X_l)$. Then $R_n^\dagger R_n\to R^\dagger R$. Write $R_n=V_n|R_n|$ and $R=V|R|$ (polar form) and take $W_n=VV_n^\dagger$. Then $W_nR_n=V|R_n|\to V|R|=R$. Both families are Lipschitz in $X$ with a constant independent of $n$, up to $o(1)$. So the claim holds on the whole ball if the net becomes finer slowly.

**Estimate.** In the limit model measure the variable conjugate to $t$. That is, take the Fourier transform of $L^2(\mathbb R^6)\supset L^2(D)$. The result $\hat X$ has density $|\hat\psi(\hat X-X)|^2$. The phase is $2(\mathrm{Re}X\,\mathrm{Re}\,t-\mathrm{Im}X\,\mathrm{Im}\,t)$, so $|\hat X-X|^2$ corresponds to $-\frac14\Delta_t$. The function $\psi$ vanishes on $\partial D$ because of the factor $\det$. Its extension by zero is in $H^1(\mathbb R^6)$, so $\mathbb E|\hat X-X|^2=\frac14\int|\nabla\psi|^2=\kappa$. Project $\hat X$ on the ball $|\hat X|\le L$. This does not increase the error. Pull the POVM back with $W_n$, and return $0$ on the part $1-W_n^\dagger W_n$. The cost is bounded by $4L^2$ and the states converge in norm. So the expected cost is at most $\kappa+o(1)$, uniformly in $X$. $\square$

### 4.4 Global scheme

Fix $\psi$ as in Proposition 2 and $\epsilon,\delta\in(0,1)$. Choose $L$ with $L^2\ge512(\kappa+1)$. Take $n_0$ from Proposition 2 for this $L$ and error $\kappa+1$. Enlarge $n_0$ if needed for (iii). Let $r\ge1$ be an integer, and $n_k=2^kn_0$.

**Step 0.** Use the box $O(\log N)$ times on a fixed finite set of input states that determines $P_U$. By Hoeffding's inequality this gives $V_0$ with $V_0^\dagger U=e^{iX/n_0}D'$ and $|X|\le L$, except with probability $N^{-4}$.

**Stage $k=0,\dots,k^*$.** Suppose $V_k^\dagger U=e^{iX/n_k}D'$ with $|X|\le L$. Apply $V_k$ before each use. The box then acts as the box of $V_k^\dagger U$. Run the local scheme $r_k=r+6(k^*-k)$ times with $n_k$ uses each.

- (i) By Markov's inequality each run has $|\hat X-X|>L/8$ with probability at most $64(\kappa+1)/L^2\le\frac18$.
- (ii) If more than half of the runs are within $L/8$ of $X$, choose any output that has more than half of the outputs within $L/4$. It is within $3L/8$ of $X$. The failure probability is at most $q^{r_k}$ with $q=(7/16)^{1/2}$ (check [36]). If no such output exists, choose $0$.
- (iii) Put $V_{k+1}=V_ke^{i\hat X/n_k}$. After a success $V_{k+1}^\dagger U=e^{iX'/n_{k+1}}D''$ with $X'=2(X-\hat X)+O(L^2/n_0)$. So $|X'|\le L$ if $n_0$ is large.

The stages use at most $2^{k^*}n_0(2r+12)$ boxes (check [37]). Take $k^*$ maximal such that this is at most $\epsilon N/2$. Then $n_{k^*}\ge\epsilon N/(8(r+6))$.

**Final stage.** Use $n=\lceil(1-\epsilon)N\rceil$ of the remaining boxes and the local scheme once. The uses of Step 0 fit in the reserve for large $N$. After success of all stages, $V_{k^*+1}^\dagger U=e^{iX/n}D'$ with $|X|\le L':=4L(r+6)/\epsilon$ (up to rounding). Apply Proposition 2 with radius $L'$ and error $\kappa+\delta$. Return the basis of $V=V_{k^*+1}e^{i\hat X/n}$. Later, measure the new state in this basis.

**Error.** On success (4.1) gives at most $\frac23(\kappa+\delta)/n^2+O(N^{-3})$. Failure of Step 0 costs at most $N^{-4}$. Suppose that the first failure is at stage $k$. At the start of stage $k$ the distance $\min_{D'}\|V_k-UD'\|$ is $O(L/n_k)$. All later moves add $O(L/n_k)+O(L'/n)$. All of this is at most $C\,2^{k^*-k}L(r+6)/(\epsilon N)$. The infidelity is at most the square of the distance. Since $q^6\le\frac18$ (check [35]), the total cost of failures is at most

$$\sum_{k\le k^*}q^{r}8^{-(k^*-k)}\,\frac{C^2L^2(r+6)^2}{\epsilon^2N^2}4^{k^*-k}\ \le\ \frac{2C^2L^2(r+6)^2q^r}{\epsilon^2N^2}.$$

Fix $\epsilon$ and choose $r$ so large that this is at most $\delta/N^2$. Then let $N\to\infty$, then $\delta\to0$, then $\epsilon\to0$:

$$\limsup_{N\to\infty}N^2(1-F_3(N))\le\tfrac23\kappa=\tfrac16\int|\nabla\psi|^2 .\qquad(4.3)$$

### 4.5 Optimisation over $\psi$

It remains to show that the infimum of $\int|\nabla\psi|^2$ over the functions of Proposition 2 is $\lambda_1(D)$. The ground state $u$ of $D$ is unique and positive. So it is invariant under conjugation by diagonal unitaries. Approximate $u$ in $H^1$ by invariant functions in $C_c^\infty(D)$. The set $\{t_{12}t_{13}t_{23}=0\}$ has codimension 2, so it has zero capacity. So we may also take the functions to vanish near this set. Let $\varphi$ be such a function. Then $\varphi/(\det(t)|t_{12}t_{13}t_{23}|^2)$ is in $C^\infty_c(D)$. Approximate it in $C^1(D)$ by real polynomials $k$, and average $k$ over diagonal unitaries. The functions $\det(t)|t_{12}t_{13}t_{23}|^2k$ converge to $\varphi$ in $H^1$. So the infimum is $\lambda_1(D)$, and (4.3) gives

$$\limsup_{N\to\infty}N^2(1-F_3(N))\le\tfrac16\lambda_1(D)=\tfrac32\lambda_1(E_3).\qquad\blacksquare$$

Sections 3 and 4 together prove that the limit exists, and they prove Theorem 1.

## 5. Certified value of $\lambda_1(E_3)$ (Theorem 2)

### 5.1 Exact integrals

Write $u_1=z_{12}$, $u_2=z_{23}$, $u_3=\bar z_{13}$. Then $x_i=|u_i|^2$, $s=\mathrm{Re}(u_1u_2u_3)$ and $\det=1-x-y-z+2s$. By the Schur complement, $E_3$ is parametrised by $|u_1|,|u_2|,|w|\le1$ with
$$u_3=\overline{u_1u_2}+\sqrt{(1-x)(1-y)}\,w,\qquad\det=(1-x)(1-y)(1-|w|^2),$$
and Jacobian $(1-x)(1-y)$. Rotate the phase of $w$. Then every integral of $x^iy^jz^ks^l$ is $\pi^3$ times a rational number, from Beta integrals. Checks [03]–[07] test these numbers and the Laplacian.

### 5.2 Upper bound

Let $\psi=\det\cdot k(x,y,z,s)$. Here $k$ is the symmetric polynomial with 64 integer coefficients in the table `TRIAL` of `verify_all.py`. It vanishes on $\partial E_3$ and is smooth. So it is in the domain of the Dirichlet Laplacian. The exact Rayleigh quotient $\rho=\langle\psi,-\Delta\psi\rangle/\|\psi\|^2$ satisfies $\lambda_1(E_3)\le\rho<26.53541726753$ (check [14]).

### 5.3 Lower bound

Restrict $-\Delta$ to the functions that are invariant under diagonal unitaries, permutations of the three indices, and complex conjugation. The unique ground state is in this sector. So $\lambda_1(E_3)$ is also the lowest eigenvalue of the sector. Let $\lambda_2'$ be the second eigenvalue of the sector.

*Bound on $\lambda_2'$.* $E_3$ lies in the polydisc $|z_{ij}|\le1$, which has the same symmetries. By the min-max principle in the sector, $\lambda_2'$ is at least the second sector eigenvalue of the polydisc. Its eigenfunctions are products of disc modes. Invariance under diagonal unitaries forces the same angular number $\pm m$ in all three discs.
- For $m=0$ the lowest level is $3j_{0,1}^2$. It is simple in the sector. The next level is $2j_{0,1}^2+j_{0,2}^2$.
- For $m\ne0$ the level is at least $3j_{1,1}^2$.

With $j^2=4t$, checks [08]–[10] and [13] prove $t_{0,1}\ge1.445$, $t_{0,2}\ge7.6$ and $t_{1,1}\ge3.6$. So $\lambda_2'\ge\nu:=41.96$.

*Temple's inequality.* With $\sigma^2=\|\Delta\psi\|^2/\|\psi\|^2-\rho^2$ and $\rho<\nu\le\lambda_2'$,
$$\lambda_1(E_3)\ge\rho-\frac{\sigma^2}{\nu-\rho}>26.53541726749\qquad(\text{check }[14]).$$

Multiply by $\frac32$. This gives $39.80312590124<C_3<39.80312590129$ (check [15]). $\blacksquare$

## 6. What the program checks

`python3 -I -B verify_all.py` needs only the Python 3 standard library. All decisions use exact rational numbers.

| Part | Checks | Content |
|---|---|---|
| A | 01–07 | Laplacian and integrals on $E_3$ |
| B | 08–13 | Bessel zeros with proved error bounds |
| C | 14–20 | certified bracket for $\lambda_1(E_3)$ and $C_3$ |
| D | 21 | the two-outcome case gives $j_0^2$ |
| E | 22–28 | operator identities of Section 3, at $N=2$ |
| F | 29–34 | weight-space traces of Section 4.2 |
| G | 35–39 | constants of Section 4.4 |
| H | 40–49 | consistency with the known bracket |

Negative controls: [02], [07], [11], [17]–[20], [23], [25], [28], [34], [38], [43]–[49]. Each one is a wrong claim, and the program rejects it.

The program does not check Lemma 1, Lemma 3, Proposition 2 or the limits in Sections 3.4 and 4.4. These need a human reader or a formal proof.

External results used: the Prékopa–Leindler inequality, the Weyl integration formula, Schur–Weyl duality, Hoeffding's inequality, the min-max principle and Temple's inequality. The published learning protocols and port-based teleportation are not used.

Tools used: Claude Code; Python 3 standard library for the verifier; mpmath, NumPy and python-flint to find the trial function.
