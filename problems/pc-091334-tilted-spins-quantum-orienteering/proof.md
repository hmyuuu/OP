# Tilted product spins for sending a direction: the cases N = 3 and N = 4, and local optimality for every N

**Problem.** OP-0073 (#12448): is $F_{\rm prod}(N)=F_A(N)$ for every $N\ge3$?

**Status: PARTIAL RESULT.** The cases $N=3$ and $N=4$ are settled (yes). For every $N\ge 3$ the balanced word is proved to be a strict local maximum. Global optimality for $N\ge5$ is not proved here, and no counterexample is given.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Results

Notation is that of the problem. A *word* is a product of spins that all point along $+\hat z$ or $-\hat z$. A word is *balanced* if it has $\lceil N/2\rceil$ spins of one kind and $\lfloor N/2\rfloor$ of the other. Write $x=2F-1$.

**Theorem 1 (N = 3).** $F_{\rm prod}(3)=F_A(3)=\dfrac{38}{45}$. Equality holds only for balanced words.

**Theorem 2 (N = 4).** $F_{\rm prod}(4)=F_A(4)=\dfrac12+\dfrac{\sqrt2}{6}+\dfrac{1}{3\sqrt5}=0.8847734\ldots$ Equality holds only for balanced words.

**Theorem 3 (all N, local).** For every $N\ge3$ a balanced word $w$ is a strict local maximum of $F$ on the set of product states: every product state close enough to $w$, other than $w$, has $F(\psi)<F_A(N)$.

| Statement | How it is proved |
|---|---|
| Theorem 1 | By hand. The program only re-checks constants. |
| Theorem 2 | By hand, down to one explicit inequality on $[\frac12,1]\times[0,1]^2$. That inequality is **computer-assisted**: interval branch and bound. |
| Theorem 3, even $N$ | By hand, for all even $N$. |
| Theorem 3, odd $N$ | By hand for $N\ge399$. For $3\le N\le397$ one scalar inequality per $N$ is checked in interval arithmetic. |

**Not proved.** Theorem 3 says nothing about product states far from a balanced word. For $N\ge5$ the global question stays open.

---

## 1. Set-up

Let $H=(\mathbb C^2)^{\otimes N}=\bigoplus_jV_j\otimes\mathbb C^{\mu_j}$. The component of $\psi$ with total spin $j$ and $J_z=m$ is $|j,m\rangle\otimes c_{jm}$ with $c_{jm}\in\mathbb C^{\mu_j}$. Bases of the $V_j$ have the standard phases ($J_\pm\ge0$).

**Lemma 1.** $x(\psi)=\max_G\ \sum_{m,m'}\sum_{j,k}K^{jk}_{mm'}\;c_{jm}^\dagger\,g^{m'}_{jk}\,c_{km}$. The maximum is over positive semidefinite block matrices $G^{m'}=(g^{m'}_{jk})_{j,k\ge|m'|}$ with $\sum_{m'}g^{m'}_{jj}=\mathbf 1_{\mu_j}$ for each $j$. The kernel $K$ is symmetric in $j,k$, and its nonzero entries are

$$K^{jj}_{mm'}=\frac{mm'}{j(j+1)}\ (j>0),\qquad K^{j,j-1}_{mm'}=\frac{\sqrt{j^2-m^2}\,\sqrt{j^2-m'^2}}{j\sqrt{4j^2-1}} .$$

*Proof.* Averaging Bob's POVM and his guess over a common Haar rotation keeps the score. So Bob may use the covariant POVM $U_QEU_Q^\dagger dQ$ with guess $Q\hat z$ and seed $E\ge0$. By Schur's lemma completeness means ${\rm Tr}_{V_j}E_{jj}=(2j+1)\mathbf 1$. The mean of $n\cdot g$ is $\langle\psi|V_E|\psi\rangle$ with $V_E=\int dR\,(\hat z\cdot R\hat z)\,U_R^\dagger EU_R$. The weight is unchanged under $R\to R_z(\varphi)R$. So $E$ may be averaged over rotations about $\hat z$, and is then block diagonal in $J_z$. Let $E^{m'}_{jk}$ be the blocks and $g^{m'}_{jk}=E^{m'}_{jk}/\sqrt{(2j+1)(2k+1)}$. Since $\hat z\cdot R\hat z=D^1_{00}(R)$,
$$\int dR\;\overline{D^j_{m'm}}\,D^1_{00}\,D^k_{m'm}=\frac{\langle km;10|jm\rangle\langle km';10|jm'\rangle}{2j+1}.$$
Insert $\langle jm;10|jm\rangle=m/\sqrt{j(j+1)}$ and $\langle j{-}1\,m;10|jm\rangle=\sqrt{(j^2-m^2)/(j(2j-1))}$. The factor $\sqrt{(2k+1)/(2j+1)}$ gives $K$. ∎

Three facts are used often.

* **(CS)** $|u^\dagger g^{m'}_{jk}v|\le\sqrt{u^\dagger g^{m'}_{jj}u}\,\sqrt{v^\dagger g^{m'}_{kk}v}$, because $G^{m'}\ge0$.
* **(Flip)** Rotating all spins by $\pi$ about $\hat x$ does not change $F$. The substitution $R\to XRX^{-1}$ keeps $\hat z\cdot R\hat z$.
* **(Discard)** Adding a spin to a state does not lower $F$. Bob can ignore it.

**Lemma 2 (balanced word).** Let $w$ be a balanced word with $J_z=m_0\in\{0,\frac12\}$, and let $J=N/2$. Then $c_{j m_0}=a_ju_j$ with unit vectors $u_j$ and
$$a_j^2=\frac{(2j+1)\,(J-m_0)!\,(J+m_0)!}{(J-j)!\,(J+j+1)!},\qquad x_A:=x(w)=\sum_{j,k}K^{jk}_{m_0m_0}a_ja_k .$$
Every optimal $G$ satisfies

1. $g^{m'}_{jj}u_j=0$ for every $m'\ne m_0$ and $j\ge|m'|$;
2. $g^{m_0}_{jk}=u_ju_k^\dagger+z_{jk}$ with $z_{jk}u_k=0$ and $u_j^\dagger z_{jk}=0$.

*Proof.* The weights $a_j^2$ are the squared Clebsch–Gordan coefficients that couple spins $\frac{J+m_0}2$ and $\frac{J-m_0}2$ in their top states. (The up spins form spin $\frac{J+m_0}2$ and the down spins spin $\frac{J-m_0}2$.) Set $\eta_j=a_j\sum_kK^{jk}_{m_0m_0}a_k$ and
$$S^{m'}=\mathrm{diag}(\eta_j)-[a_jK^{jk}_{m_0m'}a_k]_{j,k\ge|m'|}.$$

*Case $m'=m_0$.* $S^{m_0}$ is tridiagonal with negative off-diagonal entries, and $S^{m_0}\mathbf 1=0$. So $S^{m_0}\ge0$ and its kernel is spanned by $\mathbf 1$.

*Case $m'\neq m_0$.* We show that every row sum of $S^{m'}$ is positive. Then $S^{m'}$ is a symmetric matrix with non-positive off-diagonal entries that maps the positive vector $\mathbf 1$ to a positive vector. So it is positive definite.

* If $m_0=0$, the diagonal of $K$ vanishes and every off-diagonal entry is strictly smaller than at $m'=0$. All row sums are positive.
* If $m_0=\frac12$ and $m'<0$, the off-diagonal entries are at most those at $m'=\frac12$, and the diagonal entries $K^{jj}$ are strictly smaller.
* If $m_0=\frac12$ and $m'\ge\frac32$, then $j\ge\frac32$. The row sum divided by $a_j$ is at least
$$\frac{\sqrt{j^2-\frac14}\left(\sqrt{j^2-\frac14}-\sqrt{j^2-m'^2}\right)}{j\sqrt{4j^2-1}}\,a_{j-1}-\frac{(m'-\frac12)}{2j(j+1)}\,a_j .$$
Now $\sqrt A(\sqrt A-\sqrt B)\ge\frac{A-B}2$ and $m'+\frac12\ge2$. So the first term is at least $\frac{(m'-\frac12)a_{j-1}}{j\sqrt{4j^2-1}}$. Also $a_{j-1}^2/a_j^2=\frac{2j-1}{2j+1}\cdot\frac{J+j+1}{J-j+1}\ge\frac{2j-1}{2j+1}$. So the first term is at least $\frac{(m'-\frac12)a_j}{j(2j+1)}$, which exceeds $\frac{(m'-\frac12)a_j}{2j(j+1)}$.

For any feasible $G$ put $\tau^{m'}_{jk}=u_j^\dagger g^{m'}_{jk}u_k$. Then $\sum_{m'}\tau^{m'}_{jj}=1$, so
$$\sum_j\eta_j-\text{score}=\sum_{m'}{\rm Tr}[S^{m'}\tau^{m'}]\ge0 .$$
The choice $g^{m_0}_{jk}=u_ju_k^\dagger$, completed on the orthogonal complements, gives equality. So $x_A=\sum_j\eta_j$. If $G$ is optimal, then $\tau^{m'}=0$ for $m'\ne m_0$, which is (1). Also $\tau^{m_0}$ is a multiple of $\mathbf 1\mathbf 1^T$, and its diagonal is 1. By (1) and $\sum_{m'}g_{jj}^{m'}=\mathbf 1$ we get $g^{m_0}_{jj}u_j=u_j$. Consider the vector with entries $u_j$ and $-u_k$ in blocks $j,k$. The form $G^{m_0}$ vanishes on it, so $G^{m_0}$ annihilates it. This gives $g^{m_0}_{jk}u_k=u_j$ for all $j,k$, which is (2). ∎

The formula for $x_A$ agrees with $F_A(N)$ in the problem and in [1]. For $N=3$: $x_A=\frac{31}{45}$. For $N=4$: $x_A=\frac{2}{3\sqrt5}+\frac{\sqrt2}3$.

---

## 2. Theorem 1: N = 3

Here $j\in\{\frac32,\frac12\}$ and $\mu_{3/2}=1$. Put $A_m=|c_{3/2,m}|$, $\Gamma_m=|c_{1/2,m}|$, and $h=\sum_mmA_m^2$. By (Flip) assume $h\ge0$.

**Step 1 (measurement).** Let $r=\sum_{|m'|=3/2}g^{m'}_{3/2,3/2}\in[0,1]$. Then $\sum_{m'}m'g^{m'}_{3/2,3/2}\le\frac32r+\frac12(1-r)=\frac12+r$. Lemma 1 has three parts.

* The $\frac32$ diagonal part is at most $\frac4{15}h(\frac12+r)$.
* The $\frac12$ diagonal part is at most $\frac13(\Gamma_{1/2}^2+\Gamma_{-1/2}^2)$.
* In the coupling part $|m|=|m'|=\frac12$ and $K=\frac{\sqrt2}3$. By (CS), and Cauchy–Schwarz over $m'$, it is at most $\frac{2\sqrt2}3\sqrt{1-r}\,\sum_{m=\pm1/2}A_m\Gamma_m$.

Use $\sqrt{1-r}\le1-\frac r2$. Then $x\le X_0+rX_1$ with
$$X_0=\tfrac2{15}h+\tfrac13\sum\Gamma_m^2+\tfrac{2\sqrt2}3\sum A_m\Gamma_m,\qquad X_1=\tfrac4{15}h-\tfrac{\sqrt2}3\sum A_m\Gamma_m .$$

**Step 2 (the case $X_1>0$).** Then $x\le X_0+X_1=\frac25h+\frac13\sum\Gamma_m^2+\frac{\sqrt2}3\sum A_m\Gamma_m$. This is a sum over $m$ of quadratic forms. Their largest eigenvalues are $\frac35$ for $m=\frac32$; $\frac4{15}+\sqrt{0.06}<0.512$ for $m=\frac12$; and less for $m<0$. So $x\le\frac35<\frac{31}{45}$.

**Step 3 (the case $X_1\le0$).** Then $x\le X_0$. Let $p_m$ be the weight of $\psi$ at $J_z=m$, and $p=p_{1/2}$.

* $m=\frac32$ contributes $\frac15p_{3/2}$, and $m=-\frac32$ contributes a non-positive amount.
* $m=-\frac12$ contributes at most $\mu\,p_{-1/2}$. Here $\mu=\frac{2+\sqrt{59}}{15}<0.6455$ is the largest eigenvalue of $\begin{pmatrix}-1/15&\sqrt2/3\\\sqrt2/3&1/3\end{pmatrix}$.
* $m=\frac12$: use $2A\Gamma\le\sqrt2A^2+\Gamma^2/\sqrt2$. The contribution is at most $\frac{11}{15}A^2+\frac23\Gamma^2=\frac23p+\frac1{15}A_{1/2}^2$.

Let $\psi_l$ be the amplitude of the word whose only down spin is $l$. Then $A_{1/2}^2=\frac13|\sum_l\psi_l|^2\le\frac13(p+2e)$ with $e=\sum_{k<l}|\psi_k||\psi_l|$. So
$$x\le\tfrac{31}{45}\,p+\tfrac2{45}\,e+\mu\,(1-p).\tag{2.1}$$

**Step 4 (product structure).** Let $q_i$ be the up-probability of spin $i$, and $\bar q_i=1-q_i$. For $\{i,k,l\}=\{1,2,3\}$ we have $|\psi_k||\psi_l|=q_i\sqrt{q_kq_l\bar q_k\bar q_l}$. By AM–GM this is at most $\frac{1}{2\sqrt3}q_1q_2q_3+\frac{\sqrt3}2q_i\bar q_k\bar q_l$. Summing the three pairs gives
$$e\le\tfrac{\sqrt3}2\,(p_{3/2}+p_{-1/2})\le\tfrac{\sqrt3}2(1-p).$$
Insert this in (2.1):
$$x\le\tfrac{31}{45}-(1-p)\Big(\tfrac{31}{45}-\mu-\tfrac{\sqrt3}{45}\Big),\qquad \tfrac{31}{45}-\mu-\tfrac{\sqrt3}{45}>0.0049 .$$

So $x\le\frac{31}{45}$, with equality only if $p=1$. Then $\psi$ is an eigenstate of $J_z$. The variance $\frac14\sum_i(1-z_i^2)$ is zero, so $\psi$ is a word with two spins up. The value is reached by Lemma 2. With (Flip) this gives $F_{\rm prod}(3)=\frac12+\frac{31}{90}=\frac{38}{45}$. ∎

---

## 3. Theorem 2: N = 4

Here $\mu_2=1,\mu_1=3,\mu_0=2$. Let $w_{jm}=|c_{jm}|^2$ and $w_m=\sum_jw_{jm}$, so $\sum_mw_m=1$. Constants:
$$x_A=\tfrac2{3\sqrt5}+\tfrac{\sqrt2}3,\quad \delta=\tfrac16\Big(\tfrac2{\sqrt5}-\tfrac1{\sqrt2}\Big),\quad C=\tfrac4{\sqrt{15}},\quad\lambda_0=\sqrt{\tfrac35},\quad\lambda_1=\tfrac{5+2\sqrt{10}}{15}.$$
Numerically $x_A=0.76955$, $\delta=0.03122$, $\lambda_0=0.77460$, $\lambda_1=0.75497$.

We assume $x(\psi)\ge x_A$ and show that $\psi$ is a balanced word.

### 3.1 First bound: localisation

The score is at most $\sum_mX_m$, where $X_m$ is the largest value of the $m$-part alone.

* $m=0$. The diagonal part is zero. By (CS), $X_0\le C\sqrt{w_{20}w_{10}}+\frac2{\sqrt3}\sqrt{w_{10}w_{00}}$. This has two consequences.
  * The matrix of this form has largest eigenvalue $\sqrt{\frac1{4}C^2+\frac13}=\lambda_0$. So $X_0\le\lambda_0w_0$.
  * Use $2\sqrt{w_{20}w_{10}}\le\sqrt3w_{20}+\frac{w_{10}}{\sqrt3}$ and $2\sqrt{w_{10}w_{00}}\le\sqrt{\frac23}w_{10}+\sqrt{\frac32}w_{00}$. This gives $X_0\le\frac2{\sqrt5}w_{20}+x_Aw_{10}+\frac1{\sqrt2}w_{00}$.
* $m=\pm1$. Let $e^{(j)}_{m'}=c_{jm}^\dagger g^{m'}_{jj}c_{jm}/w_{jm}$, a probability distribution in $m'$. By (CS) the score is a sum over $m'$ of quadratic forms in $(\sqrt{w_{2m}e^{(2)}_{m'}},\sqrt{w_{1m}e^{(1)}_{m'}})$. Up to the sign of $m'$ the matrices are $\begin{pmatrix}m'/6&\kappa_{m'}\\\kappa_{m'}&m'/2\end{pmatrix}$ with $\kappa_{m'}=\frac{\sqrt3\sqrt{4-m'^2}}{2\sqrt{15}}$, and the number $\frac{2}{6}$ for $m'=2$. The largest eigenvalue is $\lambda_1$, at $m'=1$. So $X_{\pm1}\le\lambda_1w_{\pm1}$.
* $m=\pm2$. $X_{\pm2}\le\frac46w_{\pm2}\le\lambda_1w_{\pm2}$.

**The $m=0$ sector.** Let $\varphi_S$ be the amplitude of the word with up set $S$, $|S|=2$. Let $\mathcal A$ be the adjacency matrix of the graph on the six sets in which $S\sim S'$ when $|S\cap S'|=1$. Its eigenvalues are $4,0,-2$, on the sectors $j=2,1,0$. Since $x_A+4\delta=\frac2{\sqrt5}$ and $x_A-2\delta=\frac1{\sqrt2}$,
$$C\sqrt{w_{20}w_{10}}+\tfrac2{\sqrt3}\sqrt{w_{10}w_{00}}\ \le\ x_Aw_0+\delta a_0,\qquad a_0:=\langle\varphi|\mathcal A|\varphi\rangle .\tag{3.1}$$

**Consequences of $x\ge x_A$.** From $x_A\le\lambda_0w_0+\lambda_1(1-w_0)$,
$$1-w_0\le q^*:=\frac{\lambda_0-x_A}{\lambda_0-\lambda_1}<0.2573 .\tag{3.2}$$
From (3.1),
$$\delta a_0\ge(x_A-\lambda_1)(1-w_0),\qquad x_A-\lambda_1>0.01457.\tag{3.3}$$

**The state is near one word.** Let $q_i$ be the up-probability of spin $i$. Conditioning on the other spins gives $w_0\le\max(q_i,1-q_i)$. So $\min(q_i,1-q_i)\le q^*$. Call spin $i$ *near-up* if $1-q_i\le q^*$, otherwise *near-down*. Suppose three spins are near-up. Condition on the fourth spin. Then $w_0$ is at most the larger of the probabilities that exactly one, or exactly two, of the three are down. These are at most $\max\{3q^*(1-q^*)^2,2q^*(1-q^*)\}<0.43$ (the first is affine in each down-probability, so its maximum over $[0,q^*]^3$ is at a vertex) and $3q^{*2}<0.2$. This contradicts $w_0>0.74$. The same holds for three near-down spins. So exactly two spins are near-up. Label them $1,2$, and the near-down spins $3,4$.

### 3.2 Coordinates

Up to normalisation write spins $1,2$ as $|{\uparrow}\rangle+t_i|{\downarrow}\rangle$ and spins $3,4$ as $|{\downarrow}\rangle+t_i|{\uparrow}\rangle$, with $t_i\in\mathbb C$. Then $|t_i|^2\le\kappa:=\frac{q^*}{1-q^*}<0.34645$. Put
$$P=t_1+t_2,\quad Q=t_2-t_1,\quad R=t_3+t_4,\quad D=t_3-t_4,\quad a=t_1t_2=\tfrac{P^2-Q^2}4,\quad b=t_3t_4=\tfrac{R^2-D^2}4,$$
$$\alpha=|t_1|^2+|t_2|^2=\tfrac{|P|^2+|Q|^2}2,\qquad\eta=|t_3|^2+|t_4|^2=\tfrac{|R|^2+|D|^2}2,\qquad\sigma=\alpha+\eta .$$

From here on $c_{jm},w_{jm},a_0$ are **unnormalised**. The squared norm is $Z=\sum_mw_m$. In a suitable orthonormal basis of $\mathbb C^3$,
$$\begin{aligned}
c_{20}&=\tfrac{1+ab+PR}{\sqrt6}, & c_{10}&=\big(\tfrac{1-ab}{\sqrt2},\tfrac{QR}2,\tfrac{PD}2\big),\\
c_{21}&=\tfrac{R+bP}2, & c_{11}&=\big(\tfrac{R-bP}2,\tfrac{Qb}{\sqrt2},\tfrac D{\sqrt2}\big),\\
c_{2,-1}&=\tfrac{P+aR}2, & c_{1,-1}&=\big(\tfrac{P-aR}2,\tfrac Q{\sqrt2},\tfrac{Da}{\sqrt2}\big),
\end{aligned}\qquad c_{22}=b,\ c_{2,-2}=a .$$
The basis is given by the multiplicity vectors $\frac12(1,1,-1,-1)$, $\frac1{\sqrt2}(1,-1,0,0)$, $\frac1{\sqrt2}(0,0,1,-1)$. The highest-weight state of $v$ is $-\sum_lv_l|\text{only spin }l\text{ down}\rangle$, and $J_-$ gives the rest. All entries are affine in each $t_i$. So it is enough to compare them with the definition at $t\in\{0,1\}^4$; the program does this in integers. Further
$$w_1=\eta+|b|^2\alpha,\quad w_{-1}=\alpha+|a|^2\eta,\quad w_{\pm2}=|b|^2,|a|^2,\quad w_0=1+\alpha\eta+|ab|^2,$$
$$a_0=2\,\mathrm{Re}[(1+ab)^*PR]+\tfrac12\big(|P|^2|R|^2-|Q|^2|D|^2\big).\tag{3.4}$$
For (3.4): the words $\{1,2\}$ and $\{3,4\}$, with amplitudes $1$ and $ab$, are adjacent to all four words $\{i',j\}$, whose amplitudes $t_it_j$ sum to $PR$. The pairs among these four words give $\alpha(|R|^2-\eta)+\eta(|P|^2-\alpha)=\frac12(|P|^2|R|^2-|Q|^2|D|^2)$.

**Size of $\sigma$.** $w_1+w_{-1}+w_2+w_{-2}\le\kappa w_0$ and $|a|^2+|b|^2\ge2|ab|\ge\kappa|ab|^2$ give $\sigma\le\kappa(1+\alpha\eta)\le\kappa(1+\frac{\sigma^2}4)$. The two roots of the quadratic are $2(1\mp\sqrt{1-\kappa^2})/\kappa$. Since $\sigma\le4\kappa<1.4$ is below the larger root (about $11.2$),
$$\sigma\le\sigma_0:=0.3576 .\tag{3.5}$$

**The phase of $PR$.** We claim $\mathrm{Re}(PR)\ge0$. Otherwise (3.4), $|P||R|\le2\sqrt{\alpha\eta}\le\sigma$ and $|ab|\le\frac{\alpha\eta}4\le\frac{\sigma^2}{16}$ give $a_0\le\frac{\sigma^3}8+\frac{\sigma^2}2<0.2\,\sigma$. Then $\delta a_0<0.0063\,\sigma$. But (3.3), multiplied by $Z$, gives $\delta a_0\ge0.01457\,\sigma$. This is a contradiction if $\sigma>0$. Also $a_0\ge0$ by (3.3).

If $\sigma=0$ then $\psi$ is a balanced word. Assume $\sigma>0$ from now on.

### 3.3 Second bound

Keep all values of $m$ together, and bound the four parts of Lemma 1.

* **Coupling $2\leftrightarrow1$.** Put $s_m=\sqrt{1-m^2/4}$ and $\beta=\sum_{|m|\le1}s_m\overline{c_{2m}}\,c_{1m}\in\mathbb C^3$. The part equals $C\,\mathrm{Re}\sum_{m'}s_{m'}g^{m'}_{21}\beta$. By (CS) and Cauchy–Schwarz it is at most $C|\beta|\big(\sum_{m'}s_{m'}^2g^{m'}_{22}\big)^{1/2}=C|\beta|\sqrt{1-\rho^2}$, where $4\rho^2=\sum_{m'}m'^2g_{22}^{m'}$.
* **Diagonal part $j=2$.** With $b_2=\sum_mmw_{2m}$ it is at most $\frac16|b_2|\cdot|\sum_{m'} m'g^{m'}_{22}|\le\frac13|b_2|\rho$.
* **Diagonal part $j=1$.** It is $\frac12{\rm Tr}[(g^1_{11}-g^{-1}_{11})(c_{11}c_{11}^\dagger-c_{1,-1}c_{1,-1}^\dagger)]$ and $-\mathbf 1\le g^1_{11}-g^{-1}_{11}\le\mathbf 1$. So it is at most half the trace norm. This is $d_1=\frac12\sqrt{X^2-4|c_{11}^\dagger c_{1,-1}|^2}$ with $X=w_{11}+w_{1,-1}$.
* **Coupling $1\leftrightarrow0$.** Only $m=m'=0$ occurs. The part is at most $\frac2{\sqrt3}\sqrt{w_{10}w_{00}}$.

The first two parts together are at most $\sqrt{C^2|\beta|^2+b_2^2/9}$. Put $B=\sqrt{w_{20}w_{10}}$. By (3.1),
$$xZ\le x_Aw_0+\delta a_0+\Big[\sqrt{C^2|\beta|^2+\tfrac{b_2^2}9}-CB\Big]+d_1 .\tag{3.6}$$

From here on $P,Q,R,D,a,b$ denote **absolute values**. Then $a\le\frac\alpha2$ and $b\le\frac\eta2$. Every estimate below is non-decreasing in $a$ and in $b$. So we set $a=\frac\alpha2$, $b=\frac\eta2$. Put $\omega=1-ab$ and $k=\frac{\sqrt3}{4\sqrt2}$.

1. *Lower bound on $B$.* By (3.4) and $a_0\ge0$, $|1+ab+PR|^2\ge|1+ab|^2+\frac12(P^2R^2+Q^2D^2)\ge\omega^2$. So $B\ge B_0:=\omega^2/\sqrt{12}$.
2. *Splitting $\beta$.* Write $\beta=\beta_0+\beta_1$ with $\beta_0=\overline{c_{20}}c_{10}$, $|\beta_0|=B$. The components of $\beta_1=\frac{\sqrt3}2(\overline{c_{21}}c_{11}+\overline{c_{2,-1}}c_{1,-1})$ satisfy
$$|\beta_{1e}|\le\ell_e:=\tfrac{\sqrt3}8\sqrt{(P^2+R^2)^2+(2PR(a+b))^2},$$
$$|\beta_{1f}|\le\ell_f:=kQ\,(P+(a+b)R+b^2P),\qquad|\beta_{1g}|\le\ell_g:=kD\,(R+(a+b)P+a^2R).$$
For the first, the real part of $|R|^2-|b|^2|P|^2+|P|^2-|a|^2|R|^2-2i\,\mathrm{Im}(\bar RbP+\bar PaR)$ lies in $[0,P^2+R^2]$. The first entry of $c_{10}$ has modulus at least $\omega/\sqrt2$. The ratios of the other entries to it are at most $f=\frac{QR}{\sqrt2\omega}$ and $g=\frac{PD}{\sqrt2\omega}$. So the component of $\beta_1$ along $c_{10}$ is at most $\ell:=\ell_e+f\ell_f+g\ell_g$. Subtracting $(\beta_{1e}/c_{10,e})\,c_{10}$ from $\beta_1$ shows that the orthogonal part is at most $\varpi:=\sqrt{(\ell_f+f\ell_e)^2+(\ell_g+g\ell_e)^2}$. So $|\beta|\le\sqrt{(B+\ell)^2+\varpi^2}$. The function $B\mapsto\sqrt{(B+\ell)^2+\varpi^2}-B$ is non-increasing. So
$$|\beta|-B\le\Phi:=\sqrt{(B_0+\ell)^2+\varpi^2}-B_0 .$$
3. *The $b_2$ term.* $\frac13|b_2|\le Y$ with
$$Y=\tfrac13\Big[\tfrac14|R^2-P^2|+\tfrac12(a+b)PR+\tfrac14(b^2P^2+a^2R^2)+2(a^2+b^2)\Big].$$
Let $M=\sqrt{(B+\ell)^2+\varpi^2}\ge B_0$. Then $\sqrt{C^2M^2+Y^2}\le CM+\frac{Y^2}{2CB_0}$.
4. *The $d_1$ term.* First, $X=w_1+w_{-1}-\frac14|R+bP|^2-\frac14|P+aR|^2$ (complex quantities here). The cross terms use $4\,\mathrm{Re}(\bar RbP)=|R|^2\mathrm{Re}(RP)-\mathrm{Re}(\bar RD^2P)\ge-|R||P||D|^2$, and likewise $4\,\mathrm{Re}(\bar PaR)\ge-|P||R||Q|^2$. This is where $\mathrm{Re}(PR)\ge0$ enters. So
$$X\le\bar X:=\sigma+b^2\alpha+a^2\eta-\tfrac14(P^2+R^2)+\tfrac18PR(Q^2+D^2).$$
Second, $|c_{11}^\dagger c_{1,-1}|\ge\bar u:=\max\{0,\frac14(PR\,\omega-aR^2-bP^2)-\frac12(bQ^2+aD^2)\}$. So $d_1\le\frac12\sqrt{\bar X^2-4\bar u^2}$.
5. *The $a_0$ term.* $a_0\le\bar a_0:=2PR(1+ab)+\frac12P^2R^2$.

Subtract (3.6) from $x_AZ=x_A(w_0+w_1+w_{-1}+w_2+w_{-2})$, and use $w_1+w_{-1}\ge\sigma$. The result is $(x_A-x)Z\ge\mathcal M$ with
$$\mathcal M:=x_A\sigma-\delta\bar a_0-C\Phi-\frac{Y^2}{2CB_0}-\tfrac12\sqrt{\bar X^2-4\bar u^2} .\tag{3.7}$$

### 3.4 Reduction to one shell and the certified inequality

**$\mathcal M/\sigma$ is non-increasing in $\sigma$ for fixed ratios $P:Q:R:D$.** Scale $P,Q,R,D$ by $\sqrt\sigma$. Then:

* $B_0$ does not increase. $\ell/\sigma,\varpi/\sigma,Y/\sigma,\bar X/\sigma,\bar a_0/\sigma$ do not decrease, and $\bar u/\sigma$ does not increase. All terms of higher order enter with the stated sign.
* $\frac1\sigma\big(\sqrt{(B_0+\sigma\ell')^2+\sigma^2\varpi'^2}-B_0\big)$ is non-decreasing in $\sigma$ for fixed $B_0,\ell',\varpi'$. The bracket is convex in $\sigma$ and vanishes at $0$. It is also non-decreasing in $\ell',\varpi'$ and non-increasing in $B_0$. So $\Phi/\sigma$ does not decrease.
* $Y^2/\sigma=\sigma(Y/\sigma)^2$ does not decrease.

By (3.5) it is enough to prove $\mathcal M>0$ at $\sigma=\sigma_0$. Parametrise this shell by $(A,c_1,c_2)\in[0,1]^3$:
$$\alpha=A\sigma_0,\ \eta=(1-A)\sigma_0,\ P^2=2\alpha c_1,\ Q^2=2\alpha(1-c_1),\ R^2=2\eta c_2,\ D^2=2\eta(1-c_2).$$
Formula (3.7) is symmetric under $(P,Q,a)\leftrightarrow(R,D,b)$, so $A\ge\frac12$ is enough.

**Certified inequality.** $\mathcal M>0$ on $[\frac12,1]\times[0,1]^2$ at $\sigma=\sigma_0$.

`verify_all.py` proves this by branch and bound. Every arithmetic operation is an interval operation rounded outward. Each box is accepted only if the natural interval extension, or the mean-value form with an interval gradient, has a positive lower end. The run closes with 21769 boxes and none left. (A floating-point search, which is not part of the proof, puts the minimum of $\mathcal M/\sigma_0$ near $0.0088$.)

So $\sigma>0$ implies $x<x_A$, against the assumption. Therefore $\sigma=0$ and $\psi$ is a balanced word. The value is reached by Lemma 2. ∎

---

## 4. Theorem 3: strict local maximum for every N

By (Flip) let $w$ have $J_z=m_0\in\{0,\frac12\}$, up set $U$ and down set $\Delta$. Put $n_U=|U|=J+m_0$ and $n_D=|\Delta|=J-m_0$. A product state near $w$ is, up to normalisation, $\bigotimes_{i\in U}(|{\uparrow}\rangle+t_i|{\downarrow}\rangle)\otimes\bigotimes_{j\in\Delta}(|{\downarrow}\rangle+t_j|{\uparrow}\rangle)$ with small $t\in\mathbb C^N$. Put $P=\sum_{i\in U}t_i$ and $R=\sum_{j\in\Delta}t_j$.

### 4.1 Reduction to a quadratic form

Average the normalised state over rotations about $\hat z$, which does not change $x$. The result is
$$|w\rangle\langle w|+\rho_2(t)+O(|t|^4),\qquad\rho_2=-|t|^2|w\rangle\langle w|+\big(|s\rangle\langle w|+h.c.\big)+|f_+\rangle\langle f_+|+|f_-\rangle\langle f_-| .$$
Here $s=\sum_{i\in U,j\in\Delta}t_it_j|\text{swap}_{ij}\rangle$, $f_+=\sum_{j\in\Delta}t_j|\text{flip}_j\rangle$, $f_-=\sum_{i\in U}t_i|\text{flip}_i\rangle$.

**Claim.** If ${\rm Tr}[V_G\,\rho_2(t)]<0$ for every $t\neq0$ and every $G$ that is optimal for $w$, then Theorem 3 holds.

*Proof.* Otherwise there are $t^{(n)}\to0$, $t^{(n)}\ne0$, with $x\ge x_A$. Let $G_n$ be optimal for $t^{(n)}$. The feasible set is compact, so a subsequence has $G_n\to G$ and $t^{(n)}/|t^{(n)}|\to\tau$. By continuity $G$ is optimal for $w$. Since $\langle w|V_{G_n}|w\rangle\le x_A$, we get $0\le|t^{(n)}|^2\big({\rm Tr}[V_G\rho_2(\tau)]+o(1)\big)$. This is a contradiction. ∎

Fix an optimal $G$. By Lemma 2, $V_G=V_0+V_\perp$. Here $V_0$ comes from $g^{m_0}_{jk}=u_ju_k^\dagger$. The rest, $V_\perp$, gives zero whenever the multiplicity vector on either side is $u_j$. Split $f_+=\frac{R}{n_D}J_+w+g_+$. Then $J_+w=\sum_{j\in\Delta}|\text{flip}_j\rangle$, and $g_+$ has coefficients $t_j-R/n_D$ with sum zero. In the same way $f_-=\frac P{n_U}J_-w+g_-$.

* $J_\pm w$ has multiplicity vectors parallel to $u_j$, because $J_\pm$ acts trivially on multiplicities.
* $u_j$ is fixed by permutations inside $U$ and inside $\Delta$. The vector $g_+$ lies in the standard representation of $S_\Delta$, which has no fixed vector. So the multiplicity vectors of $g_+$ are orthogonal to $u_j$. The same holds for $g_-$.

So the cross terms between $J_\pm w$ and $g_\pm$ vanish. By the symmetry of $V_0$, $\langle w|V_0|s\rangle=\mathsf G\,PR$ with one real constant $\mathsf G$. Therefore
$${\rm Tr}[V_G\rho_2]=\mathcal Q(P,R)+\sum_\pm\big(\langle g_\pm|V_G|g_\pm\rangle-x_A\|g_\pm\|^2\big),\tag{4.1}$$
$$\mathcal Q=-\frac{p}{n_D^2}|R|^2-\frac{q}{n_U^2}|P|^2+2\mathsf G\,\mathrm{Re}(PR),\quad p=n_Dx_A-\langle J_+w|V_0|J_+w\rangle,\quad q=n_Ux_A-\langle J_-w|V_0|J_-w\rangle .$$
Here $\|J_+w\|^2=n_D$ and $\|J_-w\|^2=n_U$ were used.

### 4.2 The asymmetric part is negative

Let $g_+\ne0$; then $n_D\ge2$. For an eigenstate of $J_z$ the score depends only on the norms $|c_{jm}|$, since unitaries on the multiplicity spaces preserve the constraints. The norms $\langle g|P_j|g\rangle/\|g\|^2$ are the same for all $g$ in the irreducible standard representation of $S_\Delta$, by Schur's lemma. So $x(g_+/\|g_+\|)=x\big((|\text{flip}_a\rangle-|\text{flip}_b\rangle)/\sqrt2\big)$ with $a,b\in\Delta$. That state is a singlet on $a,b$ times a word $w'$ of $N-2$ spins with $n_U$ up and $n_D-2$ down. Bob can prepare a singlet himself, so its score is $x(w')$. Adding two down spins to $w'$ gives $w$. By (Discard), $x(w')\le x(w'')\le x_A$, where $w''$ is $w$ without one down spin.

The last step is strict. Suppose $x(w'')=x_A$. Let $E''$ be an optimal $J_z$-diagonal seed for $w''$. Then $E''\otimes\mathbf 1$ is an optimal seed for $w$. By Lemma 2 its block at $j=J$ (multiplicity 1) is supported at $m'=m_0$ only. The block of $E''$ at its own top spin $J-\frac12$ is nonzero, so it has a nonzero entry at some $m''$. Then the block of $E''\otimes\mathbf 1$ at $j=J$ is nonzero at both $m''+\frac12$ and $m''-\frac12$: the squared Clebsch–Gordan coefficients $\frac{J+m''+1/2}{2J}$ and $\frac{J-m''+1/2}{2J}$ are positive. This is a contradiction.

So $\langle g_+|V_G|g_+\rangle<x_A\|g_+\|^2$. The same argument with up spins covers $g_-$.

### 4.3 The symmetric part: reduction to one scalar inequality

$V_0$ is the $z$ component of a vector operator $\vec V_0$, and $\langle w|V_{0,x}|w\rangle=0$. Rotate all spins of $w$ by $\theta$ about $\hat y$. The expectation of $V_0$ becomes $x_A\cos\theta$. This rotation has $t_i=\tau$ on $U$ and $t_j=-\tau$ on $\Delta$ with $\tau=\tan\frac\theta2$, so $P=n_U\tau$ and $R=-n_D\tau$. The second-order term is $-2x_A\tau^2$. So $-p-q-2\mathsf Gn_Un_D=-2x_A$.

$\mathcal Q$ is negative definite if and only if $p,q>0$ and $4pq>(2x_A-p-q)^2$. Write $S=p+q$ and $d=p-q$. The last condition is
$$S-x_A>\frac{d^2}{4x_A} .\tag{4.2}$$
If (4.2) holds, then $S>0$ and $pq>0$, so $p,q>0$ automatically.

The values follow from $K$. With $c_{j,m_0\pm1}=\sqrt{j(j+1)-m_0(m_0\pm1)}\;a_ju_j$,
$$\langle J_\pm w|V_0|J_\pm w\rangle=\sum_{j,k}K^{jk}_{m_0\pm1,m_0}|c_{j,m_0\pm1}||c_{k,m_0\pm1}| .$$

### 4.4 A telescoping lemma

For $\nu\in\frac12\mathbb N$ and $\nu-j\in\mathbb N_0$ put
$$M_j=[(\nu-j)!\,(\nu+1-j)!\,(\nu+j)!\,(\nu+1+j)!]^{-1/2},\quad T_j=M_j\sqrt{(\nu+j)(\nu+1+j)},\quad\varepsilon(y)=y+\tfrac12-\sqrt{y(y+1)} .$$

**Lemma 3.** For $j_0>0$,
$$\sum_{j=j_0}^{\nu}j\,(\nu+\tfrac12-j^2)\,M_j=\sum_{j=j_0}^\nu\Delta_jM_j-\tfrac12j_0(j_0-1)T_{j_0},\quad\Delta_j=\tfrac j2\big[(j+1)\varepsilon(\nu-j)-(j-1)\varepsilon(\nu+j)\big].$$
Moreover $\Delta_j>0$ for $j\ge\frac12$.

*Proof.* From the definition $T_{j+1}=M_j\sqrt{(\nu-j)(\nu+1-j)}$, which is $0$ at $j=\nu$. Therefore
$$-\tfrac12j(j-1)T_j+\tfrac12j(j+1)T_{j+1}=M_j\,\tfrac j2\big[-(j-1)(\nu+j+\tfrac12)+(j+1)(\nu-j+\tfrac12)\big]-\Delta_jM_j .$$
The bracket equals $2(\nu+\frac12-j^2)$. Sum over $j$. The function $\varepsilon$ is positive and decreasing. For $j\ge1$ this gives $\Delta_j\ge j\,\varepsilon(\nu+j)>0$. For $j=\frac12$ both terms of $\Delta_j$ are positive. ∎

### 4.5 Even N

Let $N=2n$, $m_0=0$. By symmetry $p=q$ and $d=0$. So (4.2) reads $2p>x_A$. Here
$$x_A=2\sum_{j\ge1}\frac{j\,a_ja_{j-1}}{\sqrt{4j^2-1}},\qquad\langle J_+w|V_0|J_+w\rangle=2\sum_{j\ge1}(j^2-1)\frac{j\,a_ja_{j-1}}{\sqrt{4j^2-1}},\qquad\frac{j\,a_ja_{j-1}}{\sqrt{4j^2-1}}=n!^2\,j\,M_j\ \ (\nu=n).$$
So $p-\frac{x_A}2=2\,n!^2\sum_{j=1}^nj(n+\frac12-j^2)M_j$. By Lemma 3 with $j_0=1$ this equals $2\,n!^2\sum_j\Delta_jM_j>0$. This proves Theorem 3 for every even $N$. ∎

### 4.6 Odd N

Let $N=2L-1$, $L\ge2$, $m_0=\frac12$, $n_U=L$, $n_D=L-1$. Throughout $k=j+\frac12\in\{1,2,\dots\}$. Put
$$B_k=\frac{L!\,(L-1)!}{(L-k)!\,(L+k)!}\ (0\le k\le L),\quad B_{L+1}=0,\quad\beta_k=\sqrt{B_kB_{k-1}} .$$
Then $a_j^2=2kB_k$, $B_0=\frac1L$, $B_1=\frac1{L+1}$, and $(L+k+1)B_{k+1}=(L-k)B_k$.

**Moments.** For any $\rho_k$ the last relation gives $\sum_{k\ge1}[(L+k)\rho_k-(L-k)\rho_{k+1}]B_k=(L+1)\rho_1B_1=\rho_1$. The choices $\rho_k=1,\ k^2-k,\ k^2(k-1)^2$ give
$$\sum2kB_k=1,\qquad\sum2k^3B_k=L,\qquad\sum2k^5B_k=2L^2-L .\tag{4.3}$$

**Exact form of (4.2).** Let $D_k=\frac{a_j^2}{j(j+1)}$ and $W_k=\frac{\sqrt{k(k-1)}}j\,a_ja_{j-1}=2\big(j-\frac1{4j}\big)\beta_k$. From $K$ one finds
$$x_A=\tfrac14\sum D_k+\sum W_k,$$
$$\langle J_+w|V_0|J_+w\rangle=\sum\tfrac34(k^2-1)D_k+\sum(k+1)(k-2)W_k,$$
$$\langle J_-w|V_0|J_-w\rangle=-\sum\tfrac14k^2D_k+\sum k(k-1)W_k .$$
Since $j(j+1)=k^2-\frac14$, we have $\sum k^2D_k=1+\frac14\sum D_k$. Therefore $d=x_A-1$ and
$$S-x_A=\tfrac12(L+\tfrac14)\sum D_k-\tfrac12+2\sum W_k\,(L-k(k-1)) .\tag{4.4}$$

Let $r_k=(\sqrt{B_{k-1}}-\sqrt{B_k})^2=B_{k-1}+B_k-2\beta_k$. Partial fractions and a shift of index give
$$\sum D_k=\sum_{k=1}^{L+1}\frac{B_k+B_{k-1}}j-\frac2L,\qquad\sum_{k=1}^{L+1}j\,(B_k+B_{k-1})=1+\frac1{2L}.$$
Also $2(j-\frac1{4j})(L+\frac14-j^2)=2j(L-j^2)+j-\frac{L+1/4}{2j}$. Apply Lemma 3 with $\nu=L-\frac12$, $j_0=\frac12$. There $\beta_k=L!(L-1)!M_j$ and $L!(L-1)!\,T_{1/2}=\beta_1\sqrt{L(L+1)}=1$. So $\sum_k\beta_kj(L-j^2)=\sum_k\Delta_j\beta_k+\frac18$. Insert everything in (4.4):
$$S-x_A=\frac1{4L}+4\sum_{k=1}^L\Delta_j\beta_k+\sum_{k=1}^{L+1}r_k\Big(\frac{L+\frac14}{2j}-j\Big).\tag{4.5}$$
In the same way
$$x_A\ge2\sum_kj\beta_k-\tfrac1{2L}=1-\sum_{k=1}^{L+1}j\,r_k .\tag{4.6}$$

**Finite range.** For $2\le L\le199$, that is odd $3\le N\le397$, the program checks (4.2) from the definitions of $p,q,x_A$ in interval arithmetic.

**All $L\ge200$.** We bound (4.5) from below.

*(i) Termwise bound.* Put $y=\nu\mp j+\frac12=L\mp j$. The function $\varepsilon(y-\frac12)=y-\sqrt{y^2-\frac14}$ equals $\frac1{8y}$ plus a series of positive multiples of $y^{-3},y^{-5},\dots$. So $\varepsilon(\nu-j)+\varepsilon(\nu+j)\ge\frac{L}{4(L^2-j^2)}$ and $\varepsilon(\nu-j)-\varepsilon(\nu+j)\ge\frac{j}{4(L^2-j^2)}$. Hence $4\Delta_j\ge\frac{j(L+j^2)}{2(L^2-j^2)}$. For $k\le L$ and $A=L+\frac12$, $r_k=2\beta_k\big(\frac A{\sqrt{A^2-j^2}}-1\big)\le\beta_k\frac{j^2}{A^2-j^2}\le\beta_k\frac{j^2}{L^2-j^2}$. This uses $\frac1{\sqrt{1-u}}\le1+\frac u{2(1-u)}$. Drop the positive term with $\frac{L+1/4}{2j}$. The terms with $k\le L$ in the two sums of (4.5) are together at least
$$\sum_{k=1}^L\beta_k\,\frac{j(L-j^2)}{2(L^2-j^2)} .\tag{4.7}$$
The term $k=L+1$ is at least $-(L+\frac12)B_L$.

*(ii) Bulk.* Compare each term of (4.7) with $\beta_k\frac{j(L-j^2)}{2L^2}$.
* If $j^2\le L$ it is at least as large.
* If $\sqrt L<j\le\frac L2$, then $\frac1{L^2-j^2}\le\frac1{L^2}(1+\frac{4j^2}{3L^2})$. The loss is at most $\beta_k\frac{2j^5}{3L^4}$.
* If $j>\frac L2$, the loss is at most $\beta_k\frac{j^3}{2(L^2-j^2)}\le\frac23L^2\beta_k$, because $L^2-j^2\ge\frac12\cdot\frac32L$ and $j<L$.

By Lemma 3, $\sum\beta_kj(L-j^2)\ge\frac18>0$. By $\beta_k\le\frac12(B_k+B_{k-1})$ and (4.3), $\sum_k\beta_kj^5\le\sum_{k\ge1}B_k(k^5+\frac52k^3+\frac5{16}k)+\frac{B_0}{64}\le L^2+L$. So (4.7) is at least $-\frac{2(L^2+L)}{3L^4}-\mathcal T\ge-\frac1{L^2}-\mathcal T$, where $\mathcal T=\frac23L^2\sum_{j>L/2}\beta_k$.

*(iii) Tails.* $B_m=B_0\prod_{i=1}^m\big(1-\frac{2i-1}{L+i}\big)\le\frac1Le^{-m^2/(L+m)}$. In $\mathcal T$ we have $\beta_k\le B_{k-1}$ with $k-1\ge\frac{L-1}2$. Here $\frac{(L-1)^2}{2(3L-1)}\ge\frac L7$ for $L\ge12$. So $\mathcal T\le\frac23L^2e^{-L/7}<\frac{0.001}{L^2}$ for $L\ge200$, since $L^4e^{-L/7}$ decreases for $L\ge28$ and is below $10^{-3}$ at $L=200$. Likewise $(L+\frac12)B_L\le2e^{-L/2}<\frac{0.001}{L^2}$.

*(iv) Right side of (4.2).* $B_{k-1}-B_k=\frac{2j}{L+k}B_{k-1}$ gives $r_k\le\frac{(B_{k-1}-B_k)^2}{B_{k-1}}\le\frac{4j^2}{L^2}B_{k-1}$. By (4.6) and (4.3), with $\sum k^2B_k\le\sum k^3B_k=\frac L2$ and $\sum_{k\ge0}B_k\le\frac1L+\frac12$,
$$0\le1-x_A\le\frac4{L^2}\sum_{k\ge0}(k+\tfrac12)^3B_k\le\frac{5L+2}{L^2}\le\frac{5.01}L .$$
So $x_A>0.97$ and $\frac{d^2}{4x_A}=\frac{(1-x_A)^2}{4x_A}<\frac{6.5}{L^2}$.

Together, $S-x_A-\frac{d^2}{4x_A}\ge\frac1{4L}-\frac{1+0.002+6.5}{L^2}>0$ for $L\ge200$. This proves (4.2) for all odd $N$, and Theorem 3. ∎

---

## 5. Scope and limits

* **Settled:** the question of #12448 for $N=3$ and $N=4$, with uniqueness of the maximiser up to the choice of balanced word.
* **All $N\ge3$:** a small tilt of a balanced word always lowers the score. A counterexample, if one exists, needs $N\ge5$ and is not a small perturbation of a balanced word. Theorem 3 gives no explicit radius.
* **Why the $N=4$ method stops there.** Step 3.1 forces the weight $w_0$ close to 1 when $\frac{\lambda_0-x_A}{\lambda_0-\lambda_1}$ is small. This ratio is $0.257$ at $N=4$. A floating-point evaluation gives $0.356$ at $N=5$ and $1.97$ at $N=6$. A ratio above 1 gives no localisation.
* **What a reader must trust in Theorem 2:** the hand derivation of (3.7), IEEE-754 double arithmetic with correctly rounded $+,-,\times,/,\sqrt{\ }$, and the interval code in `verify_all.py`. There is no Lean proof.
* The numerical evidence for $5\le N\le8$ in the problem statement is not used.

## 6. How to check

`python3 -I -B verify_all.py` (standard library only, one thread). It exits 0 only if every check passes. The output is in `verification_output.txt`.

## References

Both were opened on arXiv for this work (abstract page and PDF). The proofs above do not depend on them.

1. E. Bagan, M. Baig, R. Muñoz-Tapia, *Communication of spin directions with product states and finite measurements*, Phys. Rev. A **64**, 022305 (2001), https://doi.org/10.1103/PhysRevA.64.022305, arXiv:quant-ph/0012045. It poses the question of the best product states. It requires the signal to be an eigenstate of $\vec n\cdot\vec S$, so it compares words only.
2. E. Bagan, M. Baig, A. Brey, R. Muñoz-Tapia, R. Tarrach, *Optimal encoding and decoding of a spin direction*, Phys. Rev. A **63**, 052309 (2001), https://doi.org/10.1103/PhysRevA.63.052309, arXiv:quant-ph/0012006. It gives the entangled optimum. The $N=3,4$ values of $\lambda_0$ in this note match its Jacobi and Legendre zeros.
