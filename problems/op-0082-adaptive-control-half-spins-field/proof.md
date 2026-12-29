# OP-0082: adaptive control does save time of order 1/√n

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Status: strong partial result, not a full solution

Write $c_n=\sqrt n\,(\pi-T(n))$.

| Statement | Status |
|---|---|
| $T(n)$ equals the minimal time of an explicit control problem on a chain of $n/2+1$ levels (Theorem 1) | proved |
| $T(4)=\sqrt3\arccos\sqrt{2/3}+\arctan\sqrt{2/3}+\arctan\frac13=118.746^\circ$ (Theorem 2) | proved |
| $\liminf c_n>1.5$, so $\pi-T(n)\ge\varepsilon/\sqrt n$ for one $\varepsilon>0$ and all even $n$ (Theorem 3) | proved, computer-assisted |
| $\limsup c_n\le 2.19$; the old bound was $2\sqrt2\approx2.83$ (Theorem 4) | proved, computer-assisted |
| $c_n$ converges | **open** |
| the limit is $2.0993216$ (Section 8) | **numerical evidence only** |

So the question "is $c>0$ or $c=0$?" is decided. If $c$ exists, then $1.5<c\le2.19$. The exact value and the existence of the limit are not proved here.

The proof has not been peer reviewed. "Check" refers to `verify_all.py` (Python 3 standard library, about 50 s). It uses floats only to propose certificates. Every accepted inequality is tested in integer or rational arithmetic.

## 1. Notation

$k=n/2$ and $N=\binom nk$. The space of functions on the $k$-subsets $x$ splits under $S_n$ as $V_0\oplus\dots\oplus V_k$ (Johnson scheme), without multiplicity. $E_j$ is the projector on $V_j$, and $d_j=\binom nj-\binom n{j-1}$ is its rank. Level $j$ carries total spin $J=k-j$ in the picture of $n$ spins ½ with total $S^z=0$. Put

$$g_j=\frac J2\sqrt{\frac{(k+1)^2-J^2}{4J^2-1}},\qquad J=k-j,\quad j=0,\dots,k-1 .$$

Since $(k+1)^2-J^2=(j+1)(n+1-j)$, we have $g_j\ge\bar g_j:=\frac14\sqrt{(j+1)(n+1-j)}$.

## 2. Reduction to a chain

A **path** is an absolutely continuous probability vector $p(t)=(p_0,\dots,p_k)$. Let $P_l=p_0+\dots+p_l$. It is **admissible** if

$$\Bigl|\frac{dP_l}{dt}\Bigr|\le 2g_l\sqrt{p_l\,p_{l+1}}\qquad(l=0,\dots,k-1). \tag{1}$$

**Theorem 1.** $T(n)$ is the infimum of the times in which an admissible path goes from $p=(1,0,\dots,0)$ to $p^*_j=d_j/N$. The target has cumulative sums $P^*_l=\binom nl/\binom nk$.

**Lemma 1.** For an up set $U$ let $M_U$ be multiplication by $|x\cap U|-|U|/2$. Then $E_iM_UE_j=0$ unless $|i-j|=1$, and $\|E_jM_UE_{j+1}\|\le g_j$. For $|U|=k$ there are unit vectors $v_j\in V_j$ such that $M_U$ maps their span to itself and $\langle v_j,M_Uv_{j+1}\rangle=g_j$ for all $j$.

*Proof.* On $S^z=0$, $M_U$ is the operator $S^z_U=\sum_{a\in U}S^z_a$. It is the $z$ component of a vector operator, so $J$ changes by at most 1. Exchanging $x$ with its complement multiplies $V_j$ by $(-1)^j$ and flips the sign of $M_U$. This excludes $\Delta J=0$. Decompose into total spins $J_1$ on $U$ and $J_2$ on $U^c$. The standard matrix element is
$$\langle J{-}1,0|S^z_U|J,0\rangle^2=\frac{(J^2-(J_1-J_2)^2)((J_1+J_2+1)^2-J^2)}{4(4J^2-1)} .$$
Since $J_1+J_2\le k$, it is at most $g_j^2$. Equality holds for $J_1=J_2=k/2$, which needs $|U|=k$. This one representation (functions of $|x\cap U|$ only) gives all the $v_j$. $\square$ (Check 1 confirms the lemma by exact linear algebra for $n=2,4,6$ and all $|U|$.)

*Proof of Theorem 1, lower bound.* Let $\psi_x$ be the states and $G_{xy}=\langle\psi_x|\psi_y\rangle$. Put $p_j=\frac1N{\rm Tr}\,E_jG$. Controls do not change $G$. Start: all $\psi_x$ are equal, so $p=(1,0,\dots,0)$. End: $G=I$, so $p=p^*$. Expand in the $Z$ basis of the spins and any ancilla basis $\mu$. The coefficients give vectors $v^{U,\mu}$ on the $k$-subsets, and the field multiplies $v^{U,\mu}_x$ by a phase of rate $|x\cap U|-k/2$. A constant shift of the rate, the same for all $x$, does not change $G$. By Lemma 1 only neighbouring levels exchange weight, and
$$\Bigl|\frac{dP_l}{dt}\Bigr|\le\frac2N\sum_{U,\mu}\|E_lv^{U,\mu}\|\,g_l\,\|E_{l+1}v^{U,\mu}\|\le2g_l\sqrt{p_lp_{l+1}}$$
by Cauchy–Schwarz. Measurements during the exposure can be postponed.

*Upper bound.* Let $p$ be admissible and $a_j=\sqrt{p_j}$. Then $\dot a=A(u)a$, where $A(u)$ is antisymmetric and tridiagonal, $(A(u)a)_j=u_{j-1}g_{j-1}a_{j-1}-u_jg_ja_{j+1}$, with measurable $u_j(t)\in[-1,1]$. (Where $p_lp_{l+1}=0$ the flux is 0 and we put $u_l=0$.) The solution depends continuously on $u$ in the weak-* topology, because $A$ is affine in $u$. So controls that are piecewise constant with values $\pm1$ come arbitrarily close at the end time.

Such a control is realised exactly. Keep a uniformly random permutation $\pi$ in an ancilla. Use up sets $\pi U$ with $|U|=k$ and the vector $\sqrt N\,\pi\sum_ja_je^{i\alpha_j}v_j$. By Schur's lemma the Gram matrix is $N\sum_ja_j^2E_j/d_j$. With $\alpha_{j+1}-\alpha_j=\pm\pi/2$ the free evolution acts on the real vector $a$ exactly as $e^{tA(u)}$, $u_j=\pm1$. A change of the signs $u$ keeps the Gram matrix, so it is a control operation.

It remains to hit $p^*$ exactly. All $a^*_j>0$, so the vectors $A(e_j)a$, $j=0,\dots,k-1$, span the tangent space of the sphere for $a$ near $a^*$. In a short time $\epsilon$, keep $u_j=+1$ for a fraction $(1+s_j)/2$ of the time and $u_j=-1$ for the rest. By the inverse function theorem the end points cover a ball of radius $c\,\epsilon$ around $a$, uniformly near $a^*$. So $p^*$ is reached with arbitrarily small extra time. $\square$

Waiting is allowed, since the zero flux is admissible.

**Lemma 2 (test functions).** Let $\varphi_l(t)$ be piecewise $C^1$, and $\alpha_l(t)>0$. Suppose at every time and level
$$-\dot\varphi_l\ \ge\ g_l|\varphi_{l+1}-\varphi_l|\frac{\alpha_{l+1}}{\alpha_l}+g_{l-1}|\varphi_l-\varphi_{l-1}|\frac{\alpha_{l-1}}{\alpha_l}, \tag{2}$$
and that $\varphi$ only decreases at its jumps. Then $\sum_l\varphi_l(t)p_l(t)$ does not increase along any admissible path.

*Proof.* The derivative is $\sum\dot\varphi_lp_l-\sum_l\dot P_l(\varphi_{l+1}-\varphi_l)$. Apply (1) and $2\sqrt{p_lp_{l+1}}\le\frac{\alpha_{l+1}}{\alpha_l}p_l+\frac{\alpha_l}{\alpha_{l+1}}p_{l+1}$. $\square$

Links with $\varphi_{l+1}=\varphi_l$ need no $\alpha$.

**Lemma 3 (short corrections).** Let $p,p'$ have positive entries and $D=\max_l\dfrac{|P_l-P'_l|}{2g_l\min(\sqrt{p_lp_{l+1}},\sqrt{p'_lp'_{l+1}})}$. Then $p'$ is reached from $p$ in time $D$.

*Proof.* Use $p+(t/D)(p'-p)$. The function $\sqrt{p_lp_{l+1}}$ is concave, so on the segment it is at least the smaller end value. $\square$

## 3. The exact value of T(4)

**Theorem 2.** $T(4)=\sqrt3\arccos\sqrt{\tfrac23}+\arctan\sqrt{\tfrac23}+\arctan\tfrac13=2.07251\ldots$ rad $=118.746^\circ$.

*Proof.* Here $g_0=1/\sqrt3$, $g_1=\sqrt{2/3}$ and $a^*=(1,\sqrt3,\sqrt2)/\sqrt6$.

*Path.* Open link 0 alone for the time $t_1=\sqrt3\arccos\sqrt{2/3}$. Then $a=(\sqrt{2/3},1/\sqrt3,0)$. Now open both links. The motion is a rotation with frequency 1 about the axis $(g_1,0,g_0)$. Both $a$ and $a^*$ have component $\frac23$ along it. The angle between them is $\arctan\sqrt{2/3}+\arctan\frac13$. (Check 2, in $\mathbb Q(\sqrt2,\sqrt3)$.)

*Optimality.* Let $b(t)$ solve the same equations from $b(0)=(0,1,0)$, and let $\lambda_l=b_l/a_l$ (in stage 1 put $\lambda_2=\lambda_1$). Differentiating gives (2) with equality for $\alpha=a$, provided $\lambda$ increases with $l$. The differences $\lambda_{l+1}-\lambda_l$ have the signs of the components of $a\times b$. In stage 2 these are $\frac{\sqrt2}3(1-\cos\tau)$ and $\frac13+\frac23\cos\tau$, where $\tau$ is the time since $t_1$. Both are $\ge0$, because $\cos\tau>-\frac12$ (Check 2). In stage 1 $\lambda_1-\lambda_0=1/(a_0a_1)>0$, and $\lambda_2=\lambda_1$ holds at $t_1$.

At a small time $\epsilon$, (1) gives $1-p_0\le\sin^2(g_0\epsilon)=a_1(\epsilon)^2$. So every admissible path has $\sum\lambda_lp_l\le a\cdot b=0$ at $\epsilon$, and by Lemma 2 also later. Suppose $p^*$ is reached at $T'<T$. Then $\sum\lambda_l(T')p^*_l\le0$. But $\lambda_l$ is strictly decreasing in time for at least one $l$ and increasing for none, so $\sum\lambda_l(T')p^*_l>\sum\lambda_l(T)p^*_l=a\cdot b=0$. This is a contradiction. $\square$

## 4. An exact identity for the binomial profile

Parametrise time by $\theta\in(0,\pi]$ and put $x=\tan^2(\theta/4)$, $y=\sin^2(\theta/4)$, and
$$M=(n+1)y,\quad M'=(n+1)(1-y),\quad V=\frac{MM'}{n+1}=\frac{n+1}4\sin^2\frac\theta2,\quad w_l=M-\tfrac12-l,$$
$$Q_l(\theta)=\frac{2^{n+1}}{\binom nk}\binom nl\frac{x^{l+1/2}}{(1+x)^{n+1}}.$$
At $\theta=\pi$ this is the target: $Q_l(\pi)=P^*_l$. Let $V_l=(l+1)(n-l+1)/(n+1)$.

**Lemma 4.** Let $\lambda_-=1-Q_{l-1}/Q_l$ and $\lambda_+=Q_{l+1}/Q_l-1$. Then with $w=w_l$ and $\beta=1/(2\sqrt{y(1-y)})$
$$-\frac{d}{d\theta}\log Q_l=\beta w,\qquad \lambda_-\lambda_+=\frac{w^2-\frac14}{VV_l},\qquad \lambda_--\lambda_+=\frac{V+\frac14-w^2}{VV_l},\qquad (2\bar g_l)^2=\beta^2VV_l .$$

*Proof.* $\lambda_-=\frac{(w+1/2)(n+1)}{M(n-l+1)}$ and $\lambda_+=\frac{(w-1/2)(n+1)}{M'(l+1)}$ follow from ratios of binomials. The rest is direct algebra. $\square$

So $2\bar g_l\sqrt{\lambda_-\lambda_+}=\beta\sqrt{w^2-\frac14}$. The profile $P=Q$, moving at unit speed, misses condition (1) only by the $\frac14$. It fails at the front, where $w$ is small. The next step makes the front softer.

**Size of $Q$.** $Q_l$ is largest at $w_l=0$. With $m=l+\frac12$ and $h_l\ge0$,
$$Q_l=q_le^{-h_l},\qquad \frac{w^2}{2V}\le h_l\le\frac{w^2}{2V(m)},\qquad V(m)=\frac{m(n+1-m)}{n+1}\quad(w\ge0).$$
Indeed $h_l$ is a relative entropy with second derivative $1/V(m')$ for $m'$ between $m$ and $M\le\frac{n+1}2$. Next, $q_l=\Gamma_*(m)\Gamma_*(n+1-m)/\Gamma_*(\frac{n+1}2)^2$ with $\Gamma_*(m)=\sqrt{2\pi}\,m^me^{-m}/\Gamma(m+\frac12)$, and
$$\log\Gamma_*(m)=\int_0^\infty\Bigl(\frac1t-\frac1{2\sinh(t/2)}\Bigr)\frac{e^{-mt}}t\,dt,\qquad 0<\frac1t-\frac1{2\sinh(t/2)}<\frac t{24}.$$
So $\log\Gamma_*$ is convex, decreasing and below $1/(24m)$. Hence $1\le q_l\le e^{1/(24m)}$.

## 5. The softened profile moves at almost unit speed

Define $U_l=\max(1-Q_l,0)$ for $w_l>0$ and $U_l=0$ for $w_l\le0$, and let
$$P_l=1-U_l^3 .$$

**Lemma 5.** If $V\ge143$ and $\theta$ advances with speed $\sigma=\sqrt{1-1.3/V}$, then this path satisfies (1).

*Proof.* Take a link with $U=U_l>0$. The needed flux is $3U^2Q\beta w\sigma$, with $Q=Q_l$. Put $a=Q\lambda_+$, $b=Q\lambda_-$, $\gamma=b/U$, $\alpha=a/U$. Then $p_l=(U+b)^3-U^3$.

*Case 1: $U_{l+1}>0$.* Then $w>1$ and $0<\alpha<1$, and $p_{l+1}=U^3-(U-a)^3$. By Lemma 4 the claim is $\sigma^2\le F$ with
$$F=\Bigl(1-\frac1{4w^2}\Bigr)\Bigl(1-\alpha+\frac{\alpha^2}3\Bigr)\Bigl(1+\gamma+\frac{\gamma^2}3\Bigr).$$
With $\delta=\gamma-\alpha$ and $\rho=\alpha\gamma$ the product of the last two factors is $1+\delta-\frac\rho3+\bigl(\frac{\delta^2}3-\frac{\rho\delta}3+\frac{\rho^2}9\bigr)$. The last bracket is a positive definite form. So $F\ge(1-\frac1{4w^2})(1+Z)$, where, with $r=Q/U$,
$$Z=\delta-\frac\rho3=\frac r{VV_l}\Bigl[V+\tfrac14-w^2-\frac r3\bigl(w^2-\tfrac14\bigr)\Bigr].$$
Let $t=w^2/V$. The bracket times $r$ is concave in $r$, so its minimum is at an end of the range of $r$. The range follows from Section 4: $r\le1/(e^{t/2}/q_l-1)$ and $r\ge1/(e^{h_l}-1)$.

- *$t\le\frac15$.* We show $Z\ge1/(4w^2-1)$, that is $F\ge1$. Put $R=rt$ and $\omega=1/w^2\le1$, so $t\omega=1/V$. It is enough that $R(1-t-\frac R3)\ge\frac{1+0.51\,t\omega}{4-\omega}$ at both ends. Here $V_l\le V+0.51$ was used. Bounds for the ends are $R\le\bigl(\frac12-\frac{\omega}{24(1-t/w)}\bigr)^{-1}$ and $R\ge2(1-\frac tw)(1-\frac{\bar h}2)$ with $\bar h=\frac{t}{2(1-t/w)}$. An interval grid proves the inequality (Check 3).
- *$t\ge\frac15$.* We have $V(1-F)\le\frac1{4t}+\frac V{V_l}\max\bigl(0,\,r(t-1)+\frac{r^2t}3\bigr)$ at the largest $r$. Use $V_l\ge V(1-\sqrt{t/V})$ if $t\le V/4$, and $V_l\ge\frac12$ otherwise. An interval computation, valid for all $V\ge143$, gives at most $1.25$ (Check 3).

*Case 2: $U_{l+1}=0$.* Then $p_{l+1}=U^3$. Either $w_{l+1}\le0$, or $w_{l+1}>0$ and $Q_{l+1}\ge1$. In the second case $w_{l+1}^2\le2V\log q_{l+1}<0.09$. So $w<1.3$. The claim with $\sigma=1$ is $b^2VV_l\,\frac{3+3\gamma+\gamma^2}\gamma\ge9Q^2w^2$. Now $\frac{3+3\gamma+\gamma^2}\gamma\ge3+2\sqrt3$ and $\lambda_-^2VV_l=(w+\frac12)^2\frac{M'(l+1)}{M(n-l+1)}$. So the left side is at least $12.1\,Q^2w^2$ (Check 3). $\square$

**Lemma 6 (sharpening at the end).** At $\theta=\pi$ the path with $U_l=1-P^*_l$ and $P_l=1-U_l^g$, $g$ from 3 down to 1, ends at $P^*$. It can be run in a time $T_h$ with
$$\limsup_{n\to\infty}\sqrt n\,T_h\le2\ln3\cdot\sup_{y>0}\frac{U\ln(1/U)}{2y(1-U)}\Big|_{U=1-e^{-2y^2}}\le2\ln3\cdot0.6156 .$$

*Proof.* The flux is $U^g\ln(1/U)\,|\dot g|$. For $1\le g\le3$, convexity gives $p_l\ge gU^{g-1}b$, and Taylor's formula gives $p_{l+1}\ge gU^{g-1}a\,\max(\frac13,1-\alpha)$. At $\theta=\pi$ we have $\beta=1$ and $w_l=J=k-l\ge1$. By Lemma 4 the speed
$$|\dot g|=\min_l\frac{gQ\sqrt{J^2-\frac14}\,\sqrt{\max(\frac13,1-\alpha)}}{U\ln(1/U)}$$
is allowed. Put $J=y\sqrt n$, so $Q\to e^{-2y^2}$. For $J\le n^{1/4}$ the reciprocal is $O(J\ln n/n)=o(1/\sqrt n)$. For $J\ge n^{1/4}$ we have $\alpha\to0$ uniformly. For large $y$, $\ln(1/U)\le Q/U$ makes the reciprocal $O(1/J)$. So $\sqrt n$ times the reciprocal of the minimum tends to $\frac1g\sup_y\frac{U\ln(1/U)}{y(1-U)}$. Integrate $\int_1^3dg/g=\ln3$. The supremum is bounded by intervals (Check 3). $\square$

## 6. Lower bound on c

**Theorem 3.** $\liminf_{n\to\infty}\sqrt n\,(\pi-T(n))>1.5$. Hence there is $\varepsilon>0$ with $\pi-T(n)\ge\varepsilon/\sqrt n$ for all even $n$.

*Proof.* Use the time unit $s=\frac{\sqrt n}4\theta$, so couplings become $\hat g_l=4g_l/\sqrt n$. For fixed $l$, $\hat g_l\to\sqrt{l+1}$ as $n\to\infty$. Call the half-infinite chain with couplings $\sqrt{l+1}$ the **limit chain**.

*Early stage.* Let $X=144$ and define $\theta_0$ by $M(\theta_0)=X$. For fixed $l$, as $n\to\infty$,
$$Q_l(\theta_0)\to Q^\infty_l=\sqrt{2\pi}\,\frac{X^{l+1/2}e^{-X}}{l!}.$$
Check 3 contains a path of the limit chain, made of 640 pieces with cubic amplitudes $a_l(s)$. It goes from level 0 to a point close to $P_l=1-(1-Q^\infty_l)_+^3$. Condition (1) is tested on each piece through the Bernstein coefficients of the polynomials, in integers. The amplitudes are normalised only up to a small error, and the test includes this error. By Lemma 3 the remaining distance costs less than $10^{-12}$. The total time is $S<11.2235$.

Only the levels $l\le144$ occur. For them $\hat g_l\ge(1-o(1))\sqrt{l+1}$. The end profile for finite $n$ converges level by level, and all its entries are positive. So, by Lemma 3, the softened profile of Section 5 at $\theta_0$ is reached for finite $n$ in the time $S+o(1)$.

*Middle stage.* Follow Section 5 from $\theta_0$ to $\pi$. For large $n$, $V\ge V(\theta_0)=X(1-\frac X{n+1})\ge143$. The time is at most $\pi-\theta_0+\frac{1.3}2\bigl(1+\frac{1.3}{143}\bigr)\int_{\theta_0}^\pi\frac{d\theta}V$, and $\int_{\theta_0}^\pi\frac{d\theta}V=\frac8{n+1}\cot\frac{\theta_0}2$. Since $\sqrt n\,\theta_0\to4\sqrt X=48$, $\sqrt n$ times the integral tends to $\frac4{\sqrt X}=\frac13$.

*Last stage.* Lemma 6.

Together
$$\liminf c_n\ \ge\ 4(12-S)-0.65\Bigl(1+\tfrac{1.3}{143}\Bigr)\tfrac13-2\ln3\cdot0.6156\ >\ 1.53 .$$
(Check 3.) For the second claim, only finitely many $n$ remain, and for each of them $\pi-T(n)\ge\pi/n>0$ by the fixed probe. $\square$

*Remark.* The constant $\varepsilon$ is not made explicit for all $n$; for all large $n$ one may take $1.5$.

## 7. Upper bound on c

Let $m=-1.42096875$, $W=2.0865$, and $f(u)=\int_{-\infty}^u\frac12(W-|v-m|)_+^2\,dv$. So $f$ is nondecreasing, $f'$ has support $[m-W,m+W]$, and $f''$ has slope at most 1 with one downward jump at $m$. Let $S_0=20$.

**Coordinates.** Let $\hat h_l=1/(2\hat g_l)$, $z=\lim_{m\to\infty}\bigl(\sqrt{m+\frac12}-\sum_{i=1}^m\frac1{2\sqrt i}\bigr)$, and $\rho^{(n)}_l=z+\sum_{i<l}\hat h_i$. In the limit chain write $h_l=\frac1{2\sqrt{l+1}}$ and $\rho_l$.

**Lemma 7.** (a) $0\le\rho_l-\sqrt{l+\frac12}\le\frac1{96}(l-\frac12)^{-3/2}$ for $l\ge1$. (b) $\rho^{(n)}_{k-J}=\frac{\sqrt n\,\pi}4-\frac J{\sqrt n}+o(1)$ uniformly for $J\le C\sqrt n$.

*Proof.* (a) The difference is $\sum_{i>l}\bigl(\sqrt{i+\frac12}-\sqrt{i-\frac12}-\frac1{2\sqrt i}\bigr)$. By the midpoint rule each term lies between 0 and $\frac1{64}(i-\frac12)^{-5/2}$. (b) Replacing $J^2/(4J^2-1)$ by $\frac14$ changes the sum by $O(n^{-1/2}\sum J^{-2})$. The remaining terms are $\frac{\sqrt n}{2\sqrt{i(n+2-i)}}$, $i=1,\dots$, with antiderivative $\sqrt n\arcsin\sqrt{i/(n+2)}$. The midpoint errors converge, dominated by $Ci^{-5/2}$, to those of the limit chain. They cancel $z$. Near the end $\hat h=\frac{1+o(1)}{\sqrt n}$, apart from finitely many $J$ where it is still $O(1/\sqrt n)$. $\square$

**Lemma 8 (early times).** For every admissible path of the limit chain, $\sum_lf(\rho_l-S_0)\,p_l(S_0)\le V_0<2.91216$.

*Proof.* Check 4 gives a function $\varphi_l(s)$ on $[\frac1{16},S_0]$ with 1125 pieces, cubic in $s$, and cubic $\alpha_l(s)$. It tests (2), with a slack $\frac1{25000}$ per unit time, through Bernstein coefficients in integers. It also tests the jumps and the end condition $\varphi_l(S_0)\ge f(\rho_l-S_0)$. Here $\sqrt{l+1}$ and $\rho_l$ are replaced by rational upper bounds. Above the last level used, $\varphi$ is constant in $l$. A constant shift covers the largest value $W^3/3$ of $f$. Far behind the front $\varphi$ is a small constant. For the start, (1) gives $1-p_0\le\sin^2s$. At $s=\frac1{16}$ all levels $l\ge1$ still carry the same value $\varphi_1$. So $V_0=\varphi_0+\frac1{256}(\varphi_1-\varphi_0)_+$ plus the slack and the shift. $\square$

For finite $n$ and $l$ below any fixed level, $\hat g_l\le(1+o(1))\sqrt{l+1}$, and $\rho^{(n)}_l\to\rho_l$. The function $\varphi$ is constant above a fixed level and has bounded differences on $[\frac1{16},S_0]$. So the same bound holds for the $n$-chain with $V_0+o(1)$.

**Lemma 9 (late times).** For admissible paths of the $n$-chain and $s_1\ge S_0$,
$$\sum_lf(\rho^{(n)}_l-s_1)p_l(s_1)\le\sum_lf(\rho^{(n)}_l-S_0)p_l(S_0)+E+o(1),\qquad E=\sum_{l\ge l_0}h_l\frac{h_l^2+h_{l-1}^2}{12}+\frac W8h_{l_0-1}^2 ,$$
where $l_0$ is the first $l$ with $\rho_{l+1}>S_0+m-W$. Here $E<0.00278$.

*Proof.* Use Lemma 2 with $\alpha=1$ and $\varphi_l(s)=f(u)$, $u=\rho^{(n)}_l-s$. Write $h=\hat h_l$ and $h'=\hat h_{l-1}\ge h$. Then $\hat g_l(\varphi_{l+1}-\varphi_l)$ is half the mean of $f'$ over $[u,u+h]$, and $\hat g_{l-1}(\varphi_l-\varphi_{l-1})$ is half the mean over $[u-h',u]$. Since $f''$ has slope at most 1,
$$\tfrac12\bigl(\text{mean}_{[u,u+h]}f'+\text{mean}_{[u-h',u]}f'\bigr)\le f'(u)+\tfrac14\bigl(hf''(u^+)-h'f''(u^-)\bigr)+\tfrac{h^2+h'^2}{12}\le f'(u)+\tfrac W4(h'-h)+\tfrac{h^2+h'^2}{12}.$$
The last step uses $f''(u^-)\ge f''(u^+)\ge-W$. So (2) fails at most by $e_l=\frac W4(h'-h)+\frac{h^2+h'^2}{12}$, and only if $\rho^{(n)}_{l+1}-s>m-W$. (At the top level $l=k$ only the second mean occurs. There $f''(u^-)\ge-\sqrt{2f'(u)}$ gives an error at most $\frac{h'^2}{16}+\frac{h'^2}{12}$.)

In the limit chain $e_l$ decreases with $l$, and the lowest affected level is $l$ during a time $h_l$. The total error is $\sum_{l\ge l_0}h_le_l$, and $\sum_{l\ge l_0} h_l(h_{l-1}-h_l)\le\frac12h_{l_0-1}^2$. For finite $n$ the terms are dominated by $C\,l^{-3/2}$ as long as $J\ge\delta\sqrt n$. The remaining time is $O(1)$, and there $e_l=O(1/\sqrt n)$. So the error is $E+o(1)$. The number $E$ is bounded in Check 4, with $l_0\ge271$. $\square$

**Theorem 4.** $\limsup_{n\to\infty}\sqrt n\,(\pi-T(n))\le2.19$.

*Proof.* Let $c_n\to\bar c$ along a subsequence. The sequence is bounded by the known bound $2\sqrt2$. Run a strategy with time $T'_n=T(n)+o(1/\sqrt n)$ and let $s_1=\frac{\sqrt n}4T'_n$. The final weights are $p^*$. The weight of $\{J\ge y\sqrt n\}$ is $\binom n{k-J}/\binom nk\to e^{-2y^2}$. By Lemma 7(b), $\rho^{(n)}_{k-J}-s_1\to\frac{\bar c}4-y$. So Lemmas 8 and 9 give
$$F\Bigl(\frac{\bar c}4\Bigr)\le V_0+E,\qquad F(q)=\mathbb E\,f(q-Y)=\int_0^\infty f'(q-y)\bigl(1-e^{-2y^2}\bigr)dy,\quad P(Y>y)=e^{-2y^2}.$$
$F$ is nondecreasing. Check 4 gives $V_0+E<2.91493<2.91538<F(2.19/4)$. Hence $\bar c<2.19$. $\square$

## 8. Numerical evidence for the value (not proved)

The computed optimal paths have a simple form. Links open one after another, and an open link keeps its full flux. This gives a direct algorithm. Start from $a^*$, run $\dot a=Aa$ backward with all links open, and close the top link each time the amplitude of the top level reaches 0. The total time is the time of an explicit path. For $n=4$ this is Theorem 2. For larger $n$ I have not proved that the path is optimal. Double precision gives

| $n$ | time (deg) | $\sqrt n\,(\pi-T)$ |
|---|---|---|
| 4 | 118.7462 | 2.13816 |
| 6 | 130.3950 | 2.12070 |
| 8 | 137.1841 | 2.11362 |
| 10 | 141.7716 | 2.10991 |
| 12 | 145.1396 | 2.10766 |
| 100 | 167.9677 | 2.10003 |
| 1000 | 176.1962 | 2.09939 |
| 4000 | 178.0982 | 2.09934 |

Extrapolation in $1/n$ gives $2.0993216$. For $n=6,8,10$ the semidefinite estimates in the problem statement ($130.38^\circ$, $137.15^\circ$, $141.76^\circ$) lie slightly below these times. Near the threshold the infidelity is very small. At $n=4$ it is about $7\cdot10^{-8}$ at $118.7^\circ$. So a solver tolerance can explain the difference. I did not certify this.

**What is missing for a full solution.** One needs a proof that the "open one link after another" path is optimal for every $n$ (its dual minors stay positive, as in Theorem 2), and that its time has a limit after scaling. The bounds of Sections 6 and 7 do not close by themselves. The softened front costs a fixed amount in Lemma 6.

## 9. Where each check is

| Section of `verify_all.py` | Used in |
|---|---|
| 1 | Lemma 1 |
| 2 | Theorem 2 |
| 3 | Lemma 5 (region checks, constant 1.3, case 2), Lemma 6 (0.6156), early path and Theorem 3 |
| 4 | Lemma 8, Lemma 9 and Theorem 4 |
| 5 | negative controls: wrong couplings, wrong end point, path too fast, damaged path, false regions and constants, lowered end values, larger couplings, stronger claims |

Sources used: the problem statement and its `sources.md` (Gram matrix form, fixed probe, bound $2\sqrt2$). The angular momentum matrix element, the Johnson scheme and the integral for $\log\Gamma$ are textbook facts.

Tools: Claude Code (`claude-opus-5-6`) for the derivations, exploration and verifier. NumPy, SciPy and Numba were used for exploration only.
