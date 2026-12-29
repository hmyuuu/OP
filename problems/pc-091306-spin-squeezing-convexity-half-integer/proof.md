# The extreme spin-squeezing bound $G_J$ is convex for every half-integer spin

**Problem.** OP-0058, physics-commons issue #11828.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status.** Full solution: the answer is **yes**. The proof is computer-assisted. Sections 1–5, 7 and 8 are analytic. Section 6 is a finite certified computation. Sections 7 and 8 use a few certified numbers. `verify_all.py` certifies all of them. The proof has not been peer reviewed.

---

## 0. Statement and plan

Let $J\ge 3/2$ be half-integer and $N=J+\tfrac12\in\{2,3,\dots\}$. For real $c$ and $s=\lambda^2>0$ let

$$E(c,s)=\lambda_{\min}\big[(J_x-c)^2-\sqrt s\,J_z\big],\qquad e(s)=\min_{c\in\mathbb R}E(c,s).$$

> **Theorem.** For every half-integer $J\ge 3/2$ the function $e$ is convex on $s>0$. Hence $G_J(X)=F_J(\sqrt X)$ is convex on $[0,1]$. Consequently $F_J$ is convex too.

For $J=1/2$ the function $G_J$ is linear. So the theorem holds for every half-integer spin.

**From $e$ to $G_J$.** Since $\mathrm{Var}(J_x)=\min_c\langle (J_x-c)^2\rangle$, we have $e(\lambda^2)=J\min_X[F_J(X)-\lambda X]$. Sections 3–4 show that the optimal $|c|$ is unique and continuous in $s$. So $\lambda\mapsto e(\lambda^2)$ is $C^1$, with derivative $-JX(\lambda)$, where $JX(\lambda)=\langle J_z\rangle$ in the optimal state.

- This function is concave in $\lambda$, so $X(\lambda)$ is continuous and nondecreasing.
- $X\to0$ as $\lambda\to0$, because $e=O(\lambda^2)$. $X\to1$ as $\lambda\to\infty$. So $X(\lambda)$ covers $(0,1)$.
- Every point of the graph of $F_J$ over $(0,1)$ therefore has a supporting line of slope $\lambda$. So $F_J$ is convex there.
- Convexity of $e$ in $s$ says that $X(\lambda)/\lambda$ is nonincreasing. The slope of $G_J$ at $Y=X^2$ is $\lambda/2X$, so it is nondecreasing.
- End points: $F_J(0)=0\le F_J$. Also $F_J(X(\lambda))\le F_J(1)-\lambda(1-X(\lambda))\le F_J(1)$. So convexity extends to $[0,1]$.
- $G_J$ is nondecreasing, so $F_J(X)=G_J(X^2)$ is convex.

**Plan.** Section 1 turns the matrix problem into a scalar equation $\Phi=-2\cos 2\pi c$, where $\Phi$ is a Hill discriminant. Section 2 proves positivity of its Taylor coefficients. Section 3 gives uniqueness of $c^2$. Section 4 reduces the theorem to one inequality at the minimiser. Section 5 collects bounds. Section 6 covers $g=\lambda N\le 8$. Sections 7 and 8 cover $g\ge 8$.

**Notation.**

$$g=\lambda N,\quad \sigma=g^2=N^2s,\quad \nu=N^{-2}\in(0,\tfrac14],\quad \mu=s=\nu\sigma,\quad t=c^2,\quad \omega=st=\mu t .$$

---

## 1. The discriminant

**Lemma 1.** Let $\Phi(E,\sigma,\mu,\omega)$ be the discriminant (trace of the period map over $2\pi$) of

$$-u''+Vu=Eu,\qquad V(\varphi)=-g\cos\varphi+\tfrac{\mu}{4}\sin^2\varphi+i\sqrt{\omega}\,\sin\varphi .$$

$\Phi$ is entire in $(E,\sigma,\mu,\omega)$ and real for real arguments. Let $h(t)=-2\cos(2\pi\sqrt t)$.

(a) Every eigenvalue $E$ of $(J_x-c)^2-\lambda J_z$ satisfies $\Phi(E,\sigma,\mu,\mu t)=h(t)$.

(b) For $|c|\le\frac12$ and $E'<E(c,s)$ we have $\Phi(E',\sigma,\mu,\mu t)>h(t)$.

*Proof.* On $e^{im\varphi}$, $m\in\mathbb Z+\frac12$, put $J_x=-i\partial$ and $J_z=J\cos\varphi-\sin\varphi\,\partial$. Then

$$J_ze^{im\varphi}=\tfrac12\big[(J-m)e^{i(m+1)\varphi}+(J+m)e^{i(m-1)\varphi}\big].$$

The span of $|m|\le J$ is invariant. There the products of opposite off-diagonal entries are $(J-m)(J+m+1)/4$. So on this span $(J_x-c)^2-\lambda J_z$ is similar to the spin-$J$ matrix.

Write $f=e^{ic\varphi}e^{-(\lambda/2)\cos\varphi}u$. The equation $[(J_x-c)^2-\lambda J_z]f=Ef$ becomes $-u''+Vu=Eu$ with $V=\frac{\lambda^2}4\sin^2\varphi-\lambda(J+\frac12)\cos\varphi+i\lambda c\sin\varphi$. This is the $V$ above. Since $f(\varphi+2\pi)=-f(\varphi)$, the multiplier of $u$ is $\rho=-e^{-2\pi ic}$, and $\Phi=\rho+\rho^{-1}=-2\cos2\pi c$. This is (a).

The shift $\varphi\to\varphi+\pi$ maps $g\to-g$, $\sqrt\omega\to-\sqrt\omega$. The reflection $\varphi\to-\varphi$ maps $\sqrt\omega\to-\sqrt\omega$. So $\Phi$ is even in each of $g$ and $\sqrt\omega$. Reflection also gives reality.

(b) Conversely, a real root $E$ of $\Phi=h(t)$ is an eigenvalue of the operator on all half-integer modes. If the eigenfunction is not in the spin space, it gives an eigenvector in the quotient, which is the sum of the blocks $m>J$ and $m<-J$. There the products of opposite off-diagonal entries are negative. After a diagonal rescaling of at most polynomial growth, the block is $D+K$ with $D=\mathrm{diag}\,(m-c)^2$ and $K$ real antisymmetric. Eigenfunctions are entire in $\varphi$, so their Fourier coefficients decay faster than any exponential, and the quadratic form may be used. It gives $\mathrm{Re}\,E\ge\min(m-c)^2\ge N^2\ge4$. But $E(c,s)\le(\frac12-|c|)^2\le\frac14$, by the diagonal entry at $m=\pm\frac12$. So no root lies below $E(c,s)$. Since $\Phi\to+\infty$ as $E\to-\infty$, (b) follows. $\square$

**Notation for $c=0$.** Let $\tilde a(\mu)=E(0,s)$. By the proof above it is the lowest antiperiodic eigenvalue of $H_\mu=-\partial^2-g\cos\varphi+\frac\mu4\sin^2\varphi$. Its eigenfunction is even, because the spin ground state at $c=0$ is positive and symmetric in $m\to-m$. An even antiperiodic function vanishes at $\pm\pi$.

---

## 2. Positivity

**Lemma 2.** Fix $g>0$, $\mu_0\ge0$ and $E_0\le\tilde a(\mu_0)$. Then

(a) all Taylor coefficients of $(m,\omega)\mapsto\Phi(E_0,\sigma,\mu_0+m,\omega)+2$ at $(0,0)$ are $\ge0$;

(b) $\Phi_\omega(E,\sigma,\mu_0,0)$ is $>0$ and nonincreasing in $E$ for $E\le\tilde a(\mu_0)$.

*Proof.* By continuity take $E_0<\tilde a(\mu_0)$. Let $A=H_{\mu_0}-E_0>0$ on antiperiodic functions. $A^{-1}$ is trace class. Let $W=\frac m4\sin^2\varphi+i\sqrt\omega\sin\varphi$. For a potential variation $\delta V$ we have $\delta\Phi=\int\delta V(\varphi)\,S(\varphi+2\pi,\varphi)\,d\varphi$, where $S(\cdot,\varphi)$ is the solution with value $0$ and slope $1$ at $\varphi$. The antiperiodic Green function on the diagonal is $S(\varphi+2\pi,\varphi)/(\Phi+2)$. So $\delta\log(\Phi+2)=\mathrm{Tr}(\delta V\,G)$, and

$$\Phi(E_0,\sigma,\mu_0+m,\omega)+2=\big(\Phi(E_0,\sigma,\mu_0,0)+2\big)\,\det\!\big(I+A^{-1/2}WA^{-1/2}\big).$$

The first factor is positive. Split the space into even and odd functions. $\sin^2$ preserves parity, and $\sin$ exchanges it. So the determinant is

$$\det\begin{pmatrix}X&i\sqrt\omega B\\ i\sqrt\omega B^{T}&Y\end{pmatrix}=\det X\det Y\det(I+\omega X^{-1}BY^{-1}B^T),\quad X=I+mP,\;Y=I+mQ,\;P,Q\ge0.$$

Work with finite truncations; determinants converge. The coefficient of $\omega^n$ is $\mathrm{tr}\big(\mathcal X_n\,C_n(B)\,\mathcal Y_n\,C_n(B)^T\big)$. Here $C_n$ is the $n$-th compound matrix and $\mathcal X_n=\det X\cdot C_n(X^{-1})$. In the eigenbasis of $P$ the matrix $\mathcal X_n$ is diagonal with entries $\prod_{i\notin I}(1+mp_i)$. So $\mathcal X_n$ and $\mathcal Y_n$ are polynomials in $m$ with positive semidefinite coefficients. The trace of $RMR'M^T$ with $R,R'\ge0$ is $\ge0$. This proves (a).

For (b) replace $\frac m4\sin^2$ by the constant $x=E_0-E\ge0$. The same argument shows that the coefficient of $\omega^1$ is a power series in $x$ with nonnegative coefficients. It is not zero, because $\sin\varphi$ times the even ground state is a nonzero odd function. $\square$

Differentiating once more in $\omega$, (a) also gives $\Phi_\omega>0$ and $\Phi_{\omega\omega}\ge0$ for $\omega\ge0$, $E_0\le\tilde a(\mu_0)$. It also gives

$$\Phi_\omega(E,\sigma,\mu,\omega)\ \ge\ \Phi_\omega(E,\sigma,\mu_1,0)\qquad(0\le\mu_1\le\mu,\ \omega\ge0,\ E\le\tilde a(\mu_1)).\tag{2.1}$$

---

## 3. The optimal $c$

Put $\theta=2\pi\sqrt t\in(0,\pi]$ for $t\in(0,\frac14]$. Then

$$h'=4\pi^2\frac{\sin\theta}\theta\ge0,\qquad -h''=8\pi^4\,\frac{\sin\theta-\theta\cos\theta}{\theta^3}=4\pi^4\!\int_0^1(1-x^2)\cos(\theta x)\,dx .\tag{3.1}$$

The integral decreases in $\theta$ on $[0,\pi]$, so $-h''\ge 8\pi^2$, its value at $\theta=\pi$. In particular $h$ is strictly concave. Also

$$\frac{h'^2}{-h''}=\frac{2\theta\sin^2\theta}{\sin\theta-\theta\cos\theta}\le 6 .\tag{3.2}$$

Indeed $k=3\sin\theta-3\theta\cos\theta-\theta\sin^2\theta$ has $k(0)=0$ and $k'=\sin\theta\,(3\theta-\sin\theta-2\theta\cos\theta)\ge\sin\theta\,(\theta-\sin\theta)\ge0$.

**Lemma 3.** For every $s>0$ the minimum of $E(c,s)$ over $c\in\mathbb R$ is attained at exactly one value $t^*(s)=c^2$, and $t^*\in[0,\frac14)$. The function $t^*$ is continuous.

*Proof.* *Range.* Let $|c|>\frac12$ and choose $c'\in[0,\frac12]$ with $\cos2\pi c'=\cos2\pi c$. Let $E=E(c,s)$. If $E\ge E(0,s)$, then $c$ is not better than $0$. Otherwise $E<\tilde a(\mu)$. By Lemma 1(a) $\Phi(E,\sigma,\mu,\mu c^2)=h(c'^2)$. By Lemma 2 $\Phi$ increases strictly in $\omega$, so $\Phi(E,\sigma,\mu,\mu c'^2)<h(c'^2)$. By Lemma 1(b) $E>E(c',s)$. So the minimum over $|c|\le\frac12$ is the global minimum.

*Uniqueness.* Let $e=e(s)\le\tilde a(\mu)$ and $k(t)=\Phi(e,\sigma,\mu,\mu t)-h(t)$ on $[0,\frac14]$. By Lemma 1(b) $k\ge0$, and $k(t)=0$ at every minimiser. By Lemma 2 $\Phi$ is convex in $t$, and $-h$ is strictly convex. So $k$ has at most one zero. If $c\ne0$ is a minimiser and $E\ge E(0,s)$ in the first part, then $e=\tilde a(\mu)$ and $c^2>\frac14$; the strict monotonicity argument applies again (with $E_0=\tilde a$) and gives $E(c)>E(c')$, a contradiction. So minimisers have $|c|\le\frac12$.

*End point.* At a minimiser $t>0$ we have $\partial_cE=0$, so differentiating Lemma 1(a) gives

$$\mu\,\Phi_\omega=h'(t).\tag{3.3}$$

The left side is positive and $h'(\frac14)=0$. So $t^*\ne\frac14$. A unique minimiser on a compact interval is continuous in $s$. $\square$

**Lemma 4.** If $\mu\,\Phi_\omega(\tilde a(\mu),\sigma,\mu,0)\ge4\pi^2$, then $t^*(s)=0$.

*Proof.* Let $E'\le\tilde a(\mu)$ and $k(t)=\Phi(E',\sigma,\mu,\mu t)-h(t)$, which is strictly convex. By Lemma 1(b) $k(0)\ge0$. By Lemma 2(b) $k'(0)=\mu\Phi_\omega(E',\sigma,\mu,0)-4\pi^2\ge0$. So $k(t)>0$ for $t\in(0,\frac14]$. Hence no $E'\le\tilde a(\mu)$ is a root at such $t$, and $E(c,s)>\tilde a(\mu)=E(0,s)$ for $0<|c|\le\frac12$. $\square$

---

## 4. Reduction to one inequality

**Lemma 5 (fixed $c$, Lee–Yang).** For fixed real $c$ let $f(s)=-\partial_sE(c,s)=\langle J_z\rangle/(2\sqrt s)$. Then $f$ is nonincreasing, so $E(c,\cdot)$ is convex, and

$$E_{ss}(c,s)\ \ge\ \frac{f(s)-f(4s)}{3s}.\tag{4.1}$$

*Proof.* Let $n=2J$. On $(\mathbb C^2)^{\otimes n}$ take $-H=J_y^2+J_z^2+2cJ_x+\lambda J_z$. On the symmetric subspace $H=(J_x-c)^2-\lambda J_z-J(J+1)-c^2$. In the $J_x$ product basis the off-diagonal entries of $H$ are $\le0$ and connect all states. (The pair term $\sigma^z\sigma^z+\sigma^y\sigma^y$ only exchanges antiparallel pairs, with entry $+2$ in $-H$.) So the ground state is symmetric.

*Claim:* $Z(\lambda)=\mathrm{Tr}\,e^{-\beta H}\ne0$ for $\mathrm{Re}\,\lambda>0$. For an operator $T$ on $n$ sites define the symbol $T(z,w)=\sum T_{\alpha\beta}z^\alpha w^\beta$. Let $\mathcal C$ be the set of $T$ whose symbol has no zero when all $|z_i|,|w_i|<1$.

- *Products.* If $A+Bw+Cz'+Dwz'\neq0$ on the open bidisc, then setting $z'=w$ shows $|D|\le|A|$, so $A+Dx\ne0$ for $|x|<1$ (Asano). Apply this at each site to $T\,\mathrm{diag}(1,x)^{\otimes n}\,T'$ and let $x\to1$. By Hurwitz the symbol of $TT'$ has no zero, or vanishes identically. The latter is impossible for invertible $T,T'$. The same step gives the trace.
- *Gate $e^{h\sigma^z}$, $\mathrm{Re}\,h\ge0$:* symbol $e^h+e^{-h}zw\neq0$.
- *Gate $e^{\kappa\sigma^x}$, $\kappa\in\mathbb R$:* symbol $\cosh\kappa(1+zw)+\sinh\kappa(z+w)$. It has no zero, because $|\cosh\kappa+z\sinh\kappa|^2-|z\cosh\kappa+\sinh\kappa|^2=1-|z|^2>0$.
- *Gate $e^{\varepsilon(\sigma^z\sigma^z+\sigma^y\sigma^y)}$, $\varepsilon>0$:* with $A=\frac{e^{2\varepsilon}+1}2$, $B=\frac{e^{2\varepsilon}-1}2$, $C=\frac{1+e^{-2\varepsilon}}2$, $D=\frac{1-e^{-2\varepsilon}}2$ the symbol is
$$A(1+z_1z_2w_1w_2)-B(z_1z_2+w_1w_2)+C(z_1w_1+z_2w_2)+D(z_1w_2+z_2w_1)=a+b\,w_2 ,$$
with $a=(A+Cz_1w_1)+z_2(Dw_1-Bz_1)$. Since $A-C=B+D$ and $|z_1w_1|<1$, we get $|A+Cz_1w_1|>A-C=B+D>|Dw_1-Bz_1|$, so $a\ne0$ on the open polydisc. On $|z_1|=|z_2|=|w_1|=1$ one checks $b=z_1z_2w_1\bar a$, so $|b|=|a|$. Now replace $A$ by $A(1+\delta)$ in the whole symbol. Both facts remain true, and $a\ne0$ holds on the closed polydisc. So the maximum principle for $b/a$ gives $|b|\le|a|$ there, and $a+bw_2\ne0$ for $|w_2|<1$. Let $\delta\to0$ and use Hurwitz.

The Trotter product formula writes $e^{-\beta H}$ as a limit of products of these gates. Hurwitz's theorem in $\lambda$ proves the claim, since $Z>0$ for real $\lambda$.

$Z$ is entire of order $\le1$ and even in $\lambda$. So its zeros are $\lambda=\pm i\sqrt{a_k}$, $a_k>0$, and $Z=Z(0)\prod_k(1+s/a_k)$. Let $f_\beta=\beta^{-1}\partial_s\log Z=\beta^{-1}\sum(a_k+s)^{-1}$. Then

$$-f_\beta'(s)=\frac1\beta\sum\frac1{(a_k+s)^2}\ge\frac1\beta\sum\frac1{(a_k+s)(a_k+4s)}=\frac{f_\beta(s)-f_\beta(4s)}{3s}.$$

As $\beta\to\infty$, $-\beta^{-1}\log Z$ converges to $E(c,s)$ plus a constant. These functions are convex in $s$ and the limit is differentiable, so $f_\beta\to f$ locally uniformly. Integrate the inequality over a short interval, take the limit, and then shrink the interval. $\square$

**Lemma 6 (gluing).** Suppose that at every $s$ with $t^*(s)>0$

$$E_{tt}>0\quad\text{and}\quad E_{tt}E_{ss}\ge E_{ts}^2\quad\text{at }(t^*(s),s).\tag{4.2}$$

Then $e$ is convex.

*Proof.* The set $O=\{t^*>0\}$ is open. There $t^*$ is $C^1$ by the implicit function theorem, and $e''=E_{ss}-E_{ts}^2/E_{tt}\ge0$. By Lemma 3, $e$ is $C^1$ with $e'(s)=E_s(t^*(s),s)$, which is continuous. Outside $O$, $e'(s)=E_s(0,s)$, which is nondecreasing by Lemma 5. If $s_1<s_2$ are any points, move each one that lies in $O$ to the end of its component between them. This gives $e'(s_1)\le e'(s_2)$. $\square$

**The inequality.** Keep $N$ fixed. Set $\Delta(E,t,s)=\Phi(E,N^2s,s,st)$, so $\Delta(E(t,s),t,s)=h(t)$. Let $\partial=E_s\partial_E+\partial_s$, a constant vector at the point considered. At a minimiser $E_t=0$ and $\Delta_E<0$ (proved in Sections 6 and 8). Differentiating twice,

$$|\Delta_E|E_{tt}=\Delta_{tt}-h''\ \ge -h''>0,\qquad |\Delta_E|E_{ts}=\partial\Delta_t,\qquad |\Delta_E|E_{ss}=\partial\partial\Delta .$$

Here $\Delta_{tt}=s^2\Phi_{\omega\omega}\ge0$ by Lemma 2. So (4.2) follows from $(\partial\Delta_t)^2\le(-h'')\,\partial\partial\Delta$.

Let $\partial'=\nu\partial$. In the variables $(E,\sigma;\nu,\zeta)$ with $\zeta=\omega/\sigma=\nu t$, the direction $\partial'$ keeps $\nu$ and $\zeta$ fixed. Write $\hat\Phi(E,\sigma;\nu,\zeta)=\Phi(E,\sigma,\nu\sigma,\zeta\sigma)$ and

$$u=-\hat\Phi_\sigma/\hat\Phi_E,\qquad Z=u^2\hat\Phi_{EE}+2u\hat\Phi_{E\sigma}+\hat\Phi_{\sigma\sigma},\qquad Y=u\hat\Phi_{\zeta E}+\hat\Phi_{\zeta\sigma}.$$

Then $\partial'\partial'\Delta=Z$ and $\partial'\Delta_t=\nu Y$. Also (3.3) reads $\nu\hat\Phi_\zeta=h'$. By (3.1) and (3.2), (4.2) follows from **either** of

$$\nu^2Y^2\le 8\pi^2Z\quad(\mathrm{C1}),\qquad\qquad 6\,Y^2\le Z\,\hat\Phi_\zeta^{\,2}\quad(\mathrm{C2}).$$

For (C2): $(\nu Y)^2=h'^2(Y/\hat\Phi_\zeta)^2\le6(-h'')(Y/\hat\Phi_\zeta)^2$.

**It remains to prove (C1) or (C2), and $\hat\Phi_E<0$, at every minimiser with $t^*>0$.**

---

## 5. Elementary bounds

Let $e$ be the minimum at given $(g,\nu)$, and $G=g+\mu/2$.

**(5.1) Lower bound.** $e\ge L(g):=-g+\frac14(\sqrt{1+8g}-1)$.
Let $a_0(g)$ be the lowest periodic eigenvalue of $-\partial^2-g\cos\varphi$, and $a(g)=\tilde a(0)$ the lowest antiperiodic one. Use $v=e^{\alpha\cos\varphi}$ with $2\alpha^2+\alpha=g$. Then $-v''/v-g\cos\varphi=-\alpha^2(1-x^2)-(g-\alpha)x$ with $x=\cos\varphi$. It is nonincreasing in $x\in[-1,1]$, so its minimum is $\alpha-g=L(g)$. By Barta's inequality $a_0\ge L$. If $e<a_0(g)$, then by Lemma 2(a) with $\mu_0=0$, $\Phi(e,\sigma,\mu,\omega)\ge\Phi(e,\sigma,0,0)>2$. This contradicts $\Phi=h\le2$.

**(5.2) Upper bounds.** The $2\times2$ block $m=\pm\frac12$ at $c=0$ and $c=\frac12$ gives $e\le\min\{\frac14-\frac g2,\ \frac12-\frac12\sqrt{1+g^2}\}$. Also $e\le\tilde a(\mu)$ and

$$\tilde a(\mu)+g\le d\sqrt{G/2},\qquad d=1.001\ (g\ge2),\quad d=1.0001\ (g\ge4).$$

To see this, use $g(1-\cos\varphi)+\frac\mu4\sin^2\varphi\le\frac G2\varphi^2$. Rescale $\varphi=\varepsilon x$, $\varepsilon=(2/G)^{1/4}$, and use the trial function $e^{-x^2/2}-\eta$, $\eta=e^{-\ell^2/2}$, on $|x|\le\ell=\pi/\varepsilon$. Its Rayleigh quotient is $1+\frac{2\ell^3}{3}\eta^2/\int(\cdot)^2$. It decreases in $\ell$. The verifier evaluates it at $g=2$ and $g=4$.

**(5.3)** Similarly, let $b(g)$ be the lowest odd antiperiodic eigenvalue at $\mu=0$. The trial function $xe^{-x^2/2}-\eta x$ has quotient $3+\frac{2\ell^5}5\eta^2/\int(\cdot)^2$. This gives $b+g\le3.0001\sqrt{g/2}$ for $g\ge8$.

---

## 6. The region $0<g\le8$ (certified computation)

**Proposition 7.** Let $N\ge2$ and $0<g\le8$. If $g\ge4$, let also $\mu/2g$ be below $0.01,\,0.003,\,0.001,\,0.0005$ for $g\in[4,5],[5,6],[6,7],[7,8]$ respectively. Then for all $(E,\zeta)$ with

$$L(g)\le E\le U(g,\nu),\quad 0\le\zeta\le\nu/4,\quad |\hat\Phi|\le2,$$

we have $\hat\Phi_E<0$, $Z>0$, and (C1) or (C2). Here $U$ is the minimum of the bounds in (5.2).

By (5.1) and (5.2) every minimiser satisfies these constraints. By Section 7 the excluded values of $\mu$ have $t^*=0$.

*How it is certified* (`verify_all.py`, section 4).

1. *Cover.* For $g\le4$: slabs in $g$, for each $N=2,\dots,7$ with $\nu=1/N^2$ exactly, and for all $N\ge8$ at once with $\nu\in[0,\frac1{64}]$. For $4\le g\le8$: all $\nu$ up to the cap. There are 121 slabs. The program checks that each slab window contains $[L,U]$.
2. *Taylor jets.* In a slab the coefficients of $\Phi$ in $(E,g,\nu,\zeta)$ about a centre are computed in integer fixed point with 96 fractional bits. The equation is solved by power series on $[0,\pi/2]$ from $0$ and from $\pi$, and the two are matched at $\pi/2$. For the first slab $[0,\frac12]$ the variable is $\sigma$ itself, so there is no singularity at $g=0$.
3. *Truncation in the parameters.* If $M$ bounds $|\Phi|$ on a polydisc of radii $R_i$, Cauchy's estimate bounds the dropped terms. For $y''=qy$ put $K^2=\kappa^2|y|^2+|y'|^2$. Then $K'\le\frac12(\kappa+|q|/\kappa)K$. With $\kappa^2=\bar q$, the mean of $|q|$ over a period, this gives $|\Phi|\le2e^{2\pi\sqrt{\bar q}}$, also for complex parameters.
4. *Truncation in $\varphi$ and rounding.* The series is majorised termwise by the solution of $w''=\hat q\,w$, where $\hat q$ has the absolute values of all coefficients.
5. *Boxes.* Each slab is bisected adaptively. A box is discarded if it violates one of the constraints for all its points. Otherwise first-order (affine) enclosures of $\hat\Phi_E$, $Z$, $Y$, $\hat\Phi_\zeta$ must prove $\hat\Phi_E<0$, $Z>0$ and (C1) or (C2) on the whole box. All slabs finish. $\square$

---

## 7. Step 1: $t^*=0$ unless $\mu$ is small ($g\ge4$)

Let $m=\mu/2g$, so $G=g(1+m)$ and $m\le g/8$. Let $\varepsilon=(2/G)^{1/4}$ and $\hat c=1-d\sqrt{(1+m)/2g}$. By Lemma 4 it suffices to show $\mathcal S:=\mu\Phi_\omega(\tilde a(\mu),\sigma,\mu,0)/4\pi^2\ge1$. Write $\tilde a$ for $\tilde a(\mu)$ and $\hat e=\tilde a+g$.

**(7.1) Factorisation.** Let $\psi$ be the normalised even ground state. Second-order perturbation theory in $i\sqrt\omega\sin\varphi$ gives $\Phi_\omega=|\Phi_E|\,R$ with $R=\langle\sin\varphi\,\psi,(H_\mu-\tilde a)^{-1}_{\rm odd}\sin\varphi\,\psi\rangle$.

**(7.2) Lower bound for $R$.** For any odd antiperiodic $\chi$, $R\ge2\langle\chi,\sin\varphi\,\psi\rangle-\langle\chi,(H_\mu-\tilde a)\chi\rangle$. Take $\chi=-\beta\psi'$. It is admissible, since $\psi(\pm\pi)=0$ gives $\psi''(\pm\pi)=0$. We have $(H_\mu-\tilde a)\psi'=-V'\psi$, so $\langle\chi,\sin\psi\rangle=\frac\beta2\langle\cos\rangle$ and $\langle\chi,(H_\mu-\tilde a)\chi\rangle=\frac{\beta^2}2\langle V''\rangle\le\frac{\beta^2}2(g\langle\cos\rangle+\frac\mu2)$. Optimise over $\beta$:

$$R\ge\frac{\langle\cos\varphi\rangle^2}{2g(\langle\cos\varphi\rangle+m)}\ge\frac{\hat c^2}{2g(\hat c+m)},$$

because $g(1-\langle\cos\rangle)\le\hat e\le d\sqrt{G/2}$ and the expression increases in $\langle\cos\rangle$.

**(7.3) $|\Phi_E|$.** Let $y_1,y_2$ be the solutions at $E$ with data $(1,0)$ and $(0,1)$ at $\varphi=0$. For an even potential $\Phi+2=4y_1(\pi)y_2'(\pi)$. At $E=\tilde a$, $y_1(\pi)=0$. The Wronskian gives $|y_1'(\pi)|=1/y_2(\pi)$ and $|\partial_Ey_1(\pi)|=y_2(\pi)\int_0^\pi y_1^2$. So

$$|\Phi_E(\tilde a)|=4\,y_2(\pi)\,y_2'(\pi)\int_0^\pi y_1^2\,d\varphi .$$

Since $V-\tilde a\ge-\hat e$, Sturm comparison gives $y_1\ge\cos(\sqrt{\hat e}\varphi)$ up to its first zero. So $\int_0^\pi y_1^2\ge\pi/(4\sqrt{\hat e})\ge\pi\varepsilon/(4\sqrt d)$.

**(7.4) Comparison for $y_2$.** Let $w(y)=\big(\frac{\sin(y/2)}{y/2}\big)^2$ and $p=\frac1{1+m}$. In the variable $x=\varphi/\varepsilon$ the rescaled potential is

$$\varepsilon^2(V+g)=x^2\big[p\,w(\varepsilon x)+(1-p)\,w(2\varepsilon x)\big].$$

As a function of $y^2$, $\sqrt w=\prod_k(1-\frac{y^2}{4\pi^2k^2})$ is positive, decreasing and convex on $[0,4\pi^2)$. So $w$ is too. By Jensen, if $\vartheta\ge\varepsilon^2(1+4m)/(1+m)$, then

$$\varepsilon^2(V+g)\ge x^2w(\sqrt\vartheta x)=\tfrac2\vartheta(1-\cos\sqrt\vartheta x)\quad\text{for }x\le\ell_0=\pi/\sqrt\vartheta .$$

For $x\ge\ell_0$, $V$ is concave in $\cos\varphi$, so $\varepsilon^2(V+g)\ge P:=\min\{4/\vartheta,\ 4\sqrt{g/(2(1+m))}\}$, the smaller of the two end values.

Let $\hat y$ solve $\hat y''=[\frac2\vartheta(1-\cos\sqrt\vartheta x)-d]\hat y$, $\hat y(0)=0,\hat y'(0)=1$. Let $A=\hat y(\ell_0)$, $B=\hat y'(\ell_0)$ and $w_*=\min\{\sqrt{P-d},B/A\}$. After $\ell_0$ the logarithmic derivative stays $\ge w_*$. With $\ell=\pi/\varepsilon$ this gives

$$|\Phi_E(\tilde a)|\ \ge\ \frac{\pi\varepsilon^2}{\sqrt d}\,w_*A^2e^{2w_*(\ell-\ell_0)} .\tag{7.5}$$

$A,B$ are certified numbers: $\hat y$ is the solution of a Mathieu equation with parameter $2/\vartheta^2$.

**(7.6) Result.** Multiply the bounds (7.2) and (7.5) by $\mu/4\pi^2=2gm/4\pi^2$:

$$\mathcal S\ \ge\ \frac{m\,\hat c^2}{\hat c+m}\cdot\frac{\varepsilon^2\,w_*A^2e^{2w_*(\ell-\ell_0)}}{4\pi\sqrt d}.$$

Fix $g_0$ and a range $m\in[m_a,m_b]$. Choose $\vartheta=\sqrt{2/g_0}\,\max_{[m_a,m_b]}\frac{1+4m}{(1+m)^{3/2}}$. The maximum over all $m$ is at $m=\frac54$. Take the worst value of each factor over $m$. The remaining $g$-dependence is at least $g^{-1/2}\exp(2w_*\pi(g(1+m_a)/2)^{1/4})$ times increasing factors. It is increasing when $\frac{w_*\pi}2(g_0(1+m_a)/2)^{1/4}\ge\frac12$, which is checked. So a bound at $g_0$ holds for all $g\ge g_0$.

For $m\ge M=\frac12$ use $g\ge8m$. Then $1+m\le1+g/8$, $\varepsilon^2\ge4/\sqrt{g(8+g)}$, $\hat c\ge1-d\sqrt{1/2g+1/16}$ and $P\ge\min\{4/\vartheta,4\sqrt{4g/(8+g)}\}$. The bound again increases in $g$.

The verifier obtains (section 2 of the output):

| $g$ | $m$ | certified lower bound for $\mathcal S$ (rounded) |
| --- | --- | --- |
| $\ge4$ | $[0.01,0.5]$ and $\ge0.5$ | 1.34 and 2.36 |
| $\ge5$ | $[0.003,0.01]$ | 1.45 |
| $\ge6$ | $[0.001,0.003]$ | 1.50 |
| $\ge7$ | $[0.0005,0.001]$ | 2.11 |
| $\ge8$ | $[0.0002,0.0005]$ | 2.21 |
| $\ge8$ | $[0.0016/g,\,0.0002]$ | 2.21 |

In the last row take $m=0.0016/g$. The bound then depends on $g$ through $g^{-3/2}e^{2w_*\pi(g/2)^{1/4}}$, which increases, since $\frac{w_*\pi}2\,2^{1/2}\ge\frac32$. For larger $m$ it is larger.

**Conclusion.** The caps in Proposition 7 are justified. For $g\ge8$, $t^*>0$ implies

$$\mu<\bar\mu:=0.0032,\qquad m<0.0002 .\tag{7.7}$$

---

## 8. The region $g\ge8$

Assume $g\ge8$ and $t^*>0$. Let $E=e(s)$, $a=a(g)$, $E_1=\min(E,a)$. Let $F(E,\sigma)=\Phi(E,\sigma,0,0)$ be the Mathieu discriminant, and $B=|F_E(E_1,\sigma)|$.

**(8.1) Order.** $E\le\tilde a(\mu)\le a+\mu/4$, so $0\le E-E_1\le\mu/4$. If $E\le a$, then $F(E)\le\Phi=h\le2$ by Lemma 2, so $E_1$ lies in the first band.

**(8.2) Identity at $\mu=0$.** For $\mu=0$, $V=-\sqrt{\sigma-\omega}\,\cos(\varphi+i\tau)$ with $\tanh\tau=\sqrt{\omega/\sigma}$. Shifting the contour gives $\Phi(E,\sigma,0,\omega)=F(E,\sigma-\omega)$. So at $\mu=\omega=0$: $\Phi_\omega=-F_\sigma$, $\Phi_{E\omega}=-F_{E\sigma}$, $\Phi_{\sigma\omega}=-F_{\sigma\sigma}$.

**(8.3) Kernel bound.** Let $S_0(b,a')$ be the solution for potential $-g\cos\varphi$ and energy $E_1$ with value $0$ and slope $1$ at $a'$. For $0\le b-a'\le2\pi$ it is $\ge0$. Indeed, a function that vanishes at both ends of an interval of length $2\pi$ extends to an antiperiodic function, so the Dirichlet ground energy is $\ge a\ge E_1$. For a potential change $W$ the Born series is

$$\Phi=F+\sum_{n\ge1}\int_{\varphi_1<\dots<\varphi_n}W(\varphi_1)\cdots W(\varphi_n)\,S_0(\varphi_1+2\pi,\varphi_n)\cdots S_0(\varphi_2,\varphi_1).$$

All kernels are $\ge0$. The potential minus energy at the true point differs from that at $E_1$ by $W$ with $|W|\le\delta:=\frac{\bar\mu}2+\frac{\sqrt{\bar\mu}}2$. (Here $\sqrt\omega\le\frac12\sqrt\mu$.) So every $k$-th derivative of $\Phi$ at the true point, or between it and the reference point, in directions of sup norm $\le1$, is at most $|\partial_E^kF(E_1-\delta)|$.

**(8.4) Spectral sum.** $F_E$ has order $\frac12$ and only real zeros $e_1'<e_2'<\dots$, one in each closed gap. Let $C\ge\sum_j(e_j'-a)^{-1}$. Then for $E\le a$: $|\partial_E^{k+1}F(E)|\le C^k|F_E(E)|$, and $|F_E(E_1-\delta)|\le yB$ with $q=C\delta$, $y=e^q$.

*Value of $C$.* Let $S=\sqrt{g/2}\ge2$ and let $n_j$ be the Neumann eigenvalues of $-\partial^2-g\cos\varphi$ on $(-\pi,\pi)$. An exact Sturm count at $g=8$ gives $n_j+8\ge2\nu_j$ with $(\nu_2,\nu_3,\nu_4)=(2.83,4.54,6.05)$. Then $n_j+g\ge\nu_jS$ for all $g\ge8$. To see this, rescale as in (7.4); the potential dominates that of $g=8$ continued by a constant plateau of height $8>\nu_4$. Then insert Neumann conditions at the ends of the smaller interval. Also $n_j+g\ge\frac{(j-1)^2}4$.

- The form domains give $e_j'\ge n_j$ for $j\ge2$. The $i$-th antiperiodic eigenvalue satisfies $\lambda_i\ge n_i$, and $\lambda_{2k+1},\lambda_{2k+2}\ge-g+(k+\frac12)^2$. Also $\lambda_1=a$, $\lambda_2=b$.
- From $F+2=\mathrm{const}\cdot\prod(1-E/\lambda_i)$, $e_1'$ solves $\frac1{e_1'-a}=\frac1{b-e_1'}+\sum_{i\ge3}\frac1{\lambda_i-e_1'}$. With $a+g\le dS$, $\nu_2S\le b+g\le3.0001S$ this yields $e_1'-a\ge0.4$.
- For the high levels use $\max(\nu_4S,\kappa)-rS\ge\max\big((\nu_4-r)S,(1-r/\nu_4)\kappa\big)$ for $r<\nu_4$. So every term is nonincreasing in $S$, and $S=2$ is the worst case.

The verifier obtains $C\le4.05$ for all $g\ge8$.

**(8.5) $\Phi_E$ and $\Phi_\omega$.** By (8.3) and (8.4), $|\Phi_E+B|\le qyB$. So $\Phi_E\le-B(1-qy)<0$. Let $\hat c=1-d\sqrt{(1+m)/2g}$ with $m=0.0002$. Then

$$\Phi_\omega\ge\rho B,\qquad\rho=(1-qy)\frac{\hat c^2}{2g(\hat c+m)} .$$

- If $E\le a$: by (2.1) with $\mu_1=0$ and (8.2), $\Phi_\omega\ge-F_\sigma(E)=B\langle\cos\varphi\rangle/2g$ in the Bloch state of energy $E$. As in (7.2), $\langle\cos\rangle\ge1-(E+g)/g\ge\hat c$.
- If $E>a$: choose $\mu_1\in(0,\mu]$ with $\tilde a(\mu_1)=E$. By (2.1) and (7.1)–(7.2), $\Phi_\omega\ge|\Phi_E(E,\sigma,\mu_1,0)|\,R\ge\rho B$.

**(8.6) $\partial'\Phi_\omega$.** Here $\partial'=u\partial_E+\partial_\sigma+\nu\partial_\mu+\nu t\,\partial_\omega$, with $|u|=\nu\langle J_z\rangle/2\lambda\le1/2g$. A derivative in $\omega$ is half an average of a second derivative in $\sqrt\omega$. A second derivative in $\omega$ is $\frac1{12}$ of an average of a fourth one. The direction $\partial_\sigma V=-\cos\varphi/2g$ has norm $1/2g$, and $\partial_\sigma^2V=\cos\varphi/4g^3$. Comparing with the point $(E_1,\sigma,0,0)$,

$$|\partial'\Phi_\omega|\le B\Big[\frac{C}{2g^2}+\frac1{4g^3}+\frac{y\bar\mu C^3}{g}\Big(\frac14+\frac C{48}\Big)+\frac{\bar\mu y}{g^2}\Big(\frac{C^2}8+\frac{C^3}{48}\Big)\Big]=:B\beta .$$

- First two terms: $|u|\,|F_{E\sigma}|+|F_{\sigma\sigma}|$ at $E_1$.
- Third term: the change of $\Phi_{E\omega}$ and of $\Phi_{\sigma\omega}$ between the two points. For $\Phi_{E\omega}$ it is at most $\frac\mu4\cdot\frac{C^3yB}2+\mu\cdot\frac{C^3yB}8+\frac\mu4\cdot\frac{C^4yB}{12}$. Each carries a further factor $\frac1{2g}$.
- Fourth term: $\nu|\Phi_{\mu\omega}|+\nu t|\Phi_{\omega\omega}|$ with $\nu=\mu/g^2$, $t\le\frac14$.

So $\ell:=|\partial'\Phi_\omega|/\Phi_\omega\le\beta/\rho$.

**(8.7) $Z$.** We have $Z=|\Phi_E|\,\nu^2E_{ss}$. Let $X'=\langle J_z\rangle/N$. $E(c,\lambda^2)$ is concave in $\lambda$ and $\ge0$ at $\lambda=0$, so $\langle J_z\rangle\ge-E/\lambda$ and $X'\ge-E/g\ge\hat c$. At $4s$ use $\langle J_z\rangle\le J<N$. Then (4.1) gives

$$\nu^2E_{ss}\ge\frac{X'-\frac12}{6g^3}\ge\frac{\hat c-\frac12}{6g^3}.$$

**(8.8) Conclusion.** Since $Y/\hat\Phi_\zeta=\frac1\sigma+\partial'\Phi_\omega/\Phi_\omega$, (C2) follows from

$$36\,g^3\Big(\frac1{g^2}+\frac\beta\rho\Big)^2\ \le\ B\,(1-qy)\,(\hat c-\tfrac12).\tag{8.9}$$

On the first band $|F_E|$ decreases in $E$, so $B\ge|F_E(a)|$. By (7.5) with $m=0$ and $\vartheta=\frac12$,

$$B\ge\frac{\pi\sqrt{2/g}}{\sqrt d}\,w_*A^2\exp\!\big(2w_*\pi[(g/2)^{1/4}-2^{1/2}]\big).$$

As $g$ grows from $8$: $1/g^2+\beta/\rho$ does not increase, and $\hat c$ increases. The ratio $g^3/B$ (with the lower bound for $B$) decreases, because $\frac{w_*\pi}2\,2^{1/2}\ge\frac72$. So it is enough to check (8.9) at $g=8$. There the certified values are

$$\text{left side}\le2.09\times10^4\ <\ 1.25\times10^5\le\text{right side},\qquad B\ge5.8\times10^5 .$$

So (C2) holds for all $g\ge8$ at every minimiser with $t^*>0$.

---

## 9. End of the proof

Let $N\ge2$ and $s>0$ with $t^*(s)>0$. If $g\ge8$, use Section 8. If $4\le g\le8$, Section 7 shows that $\mu/2g$ is below the cap, and Proposition 7 applies. If $g\le4$, Proposition 7 applies directly. So $\Phi_E<0$ and (C1) or (C2) hold. By Section 4, (4.2) holds. By Lemma 6, $e$ is convex. By Section 0, $G_J$ and $F_J$ are convex. $\blacksquare$

**By-products.**

- The optimal $c^2$ is unique for every $\lambda>0$, lies in $[0,\frac14)$ and is continuous in $\lambda$ (Lemma 3).
- The numerical statements for half-integer spin quoted in the problem — convexity of $F_J$ and of $G_J$ — are both true.

## 10. What the computation does and does not do

- `verify_all.py` uses only the Python standard library and one thread. It certifies Proposition 7, the table in Section 7, the constants $d$ and $C$, and (8.9).
- Taylor coefficients are exact integers up to tracked rounding. The box tests use double precision with explicit error allowances. They are not run in a formally verified interval library.
- Section 1 of the output is only a cross-check. It compares $\Phi$ and the curvature formulas with direct diagonalisation of the spin matrices. The proof does not use it.
- Negative controls must fail, and they do. They include constants stronger by a factor 3, the linear case $J=\frac12$, too few Taylor terms, an incomplete energy window, and a wrong spin.

## References

1. A. S. Sørensen, K. Mølmer, *Phys. Rev. Lett.* **86**, 4431 (2001).
2. G. Vitagliano et al., *New J. Phys.* **19**, 013027 (2017).
3. M. Suzuki, M. E. Fisher, *J. Math. Phys.* **12**, 235 (1971). Lemma 5 contains a self-contained proof of the case used here.
4. T. Asano, *J. Phys. Soc. Jpn.* **29**, 350 (1970): the contraction step in Lemma 5.
5. W. Magnus, S. Winkler, *Hill's Equation* (1966): standard facts on discriminants, bands and gaps.

**Tools.** Claude Code (`claude-opus-5-6`) for the derivation, the proof text and the verifier.
