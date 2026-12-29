# The cost per order of amplitude-error correction is $\sqrt3$

**Problem.** OP-0064 (physics-commons issue #12140): *How many pulses does each order of amplitude-error correction cost?*

**Status: FULL SOLUTION.** The limit exists and $\kappa=\sqrt3$. In particular $\kappa<2$.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 0. Result

Let $M_\phi(\theta)=\exp[-\frac i2(1+\epsilon)\theta\sigma_\phi]$. Let $L(n)$ be the smallest $L$ for which phases exist with
$$M_{\phi_1}(2\pi)\cdots M_{\phi_L}(2\pi)M_0(\pi/2)=e^{-i\pi X/4}+O(\epsilon^{n+1}).$$

> **Theorem.** $\displaystyle\lim_{n\to\infty}\frac{L(n)}n=\sqrt3=1.7320508\ldots$
>
> The same limit holds for every target angle $2\pi\gamma$ with $0<\gamma<1$. The problem is the case $\gamma=\frac14$.

The proof has two halves.

- **Lower bound** (Section 5): $\liminf L(n)/n\ge\sqrt3$. It is a maximum principle with an explicit comparison function $\Psi_\nu$.
- **Upper bound** (Section 6): $\limsup L(n)/n\le\sqrt3$. It is a family of sequences, fixed by linear equations. A zero count and the same function $\Psi_\nu$ control it.

**Scope.** The theorem is asymptotic. It gives no formula for $L(n)$ at finite $n$, and no rate of convergence. The ratio $L(n)/n$ can be below $\sqrt3$ at finite $n$: the problem statement reports $L(42)\le72$, and $72/42<\sqrt3$. The existence proof in Section 6 is not effective: it does not say how large $n$ must be.

**Background.** Low, Yoder and Chuang [1] proved a linear lower bound and gave sequences with $L=2n$. In [2] they proved that $2n+1$ pulses are optimal for a NOT gate made from $\pi$ pulses. That case corresponds to $\gamma=1$, which the theorem excludes.

---

## 1. Reduction to polynomials

Put $x=\pi\epsilon$, $y=\sin^2x$. We have $M_\phi(2\pi)=-e^{-ix\sigma_\phi}$ and $M_0(\pi/2)=e^{-i\pi X/4}e^{-ixX/4}$. At $\epsilon=0$ the product is $(-1)^L$ times the target, so $L$ is even. Write $L=2m$. Replace each $\phi_j$ by $\phi_j+\pi$. The condition becomes
$$\prod_{j=1}^{2m}e^{ix\sigma_{\phi_j}}=e^{i\gamma xX}+O(x^{n+1}),\qquad\gamma=\tfrac14. \tag{1.1}$$
From now on $0<\gamma<1$ is fixed.

**Lemma 1.** Phases with (1.1) exist if and only if real polynomials $P$ ($\deg\le m$) and $q$ ($\deg\le m-1$) exist with

- (a) $P(y)=\cos\gamma x+O(x^{n+1})$ and $\sin x\cos x\,q(y)=\sin\gamma x+O(x^{n+1})$;
- (b) $R(y):=1-P^2-y(1-y)q^2=O(y^{n+1})$;
- (c) $R\ge0$ on $[0,1]$.

*Proof.* *Pulses give polynomials.* Expand the product with $e^{ix\sigma}=\cos x+i\sin x\,\sigma$. A product of an even number of $\sigma_\phi$ is a real combination of $I$ and $iZ$. A product of an odd number is a real combination of $X$ and $Y$. So
$$U=P\,I+iAZ+i\sin x\cos x\,(qX+BY)\tag{1.2}$$
with real polynomials in $y$, $\deg P,A\le m$, $\deg q,B\le m-1$. Unitarity gives $R=A^2+y(1-y)B^2\ge0$ on $[0,1]$. By (1.1), $A$ and $\sin x\cos x\,B$ are $O(x^{n+1})$. So $R=O(x^{2n+2})$.

*Polynomials give pulses.* $R(\sin^2x)\ge0$ is a real even trigonometric polynomial in $2x$ of degree $\le2m$. By the Fejér–Riesz theorem it equals $|h(e^{2ix})|^2$, where $h$ has real coefficients and degree $\le2m$. Then $e^{-2imx}h(e^{2ix})=A(y)+i\sin x\cos x\,B(y)$ with $A,B$ real, $\deg A\le m$, $\deg B\le m-1$. So $R=A^2+y(1-y)B^2$. By (b), $A$ and $\sin x\cos x\,B$ are $O(x^{n+1})$. Define $U$ by (1.2). It is unitary, $U(0)=I$, $ZU(x)Z=U(-x)$, and it satisfies the order condition in (1.1).

Write $U=\sum_{|k|\le\ell}U_ke^{ikx}$ with $U_\ell\neq0$, where only $k\equiv\ell$ (mod 2) occur. The symmetry gives $U_{-\ell}=ZU_\ell Z$. Let $\ell>0$. Unitarity gives $U_{-\ell}^\dagger U_\ell=0$. So $U_\ell$ has rank one. Let $v$ span its column space. Then $Zv$ spans that of $U_{-\ell}$, and $v^\dagger Zv=0$. So $v\propto(1,e^{i\phi})^T$, which is the $+1$ eigenvector of $\sigma_\phi$, and $Zv$ is the $-1$ eigenvector. Hence in $e^{-ix\sigma_\phi}U$ the coefficients of $e^{\pm i(\ell+1)x}$ vanish. Its degree is $\le\ell-1$, and it keeps the symmetry, the parity rule and the value $I$ at $x=0$. Repeat until the degree is $0$. The last matrix is constant, so it is $I$. If fewer than $2m$ factors were used, their number is still even. Then add pairs of factors with phases $\phi,\phi+\pi$. ∎

**The functions $u$ and $v$.** Put $F=P+i\sin x\cos x\,q=\sum_{|k|\le m}f_ke^{2ikx}$. The $f_k$ are real, and every choice of real $f_k$ occurs. Put $\lambda_k=2k-\gamma$ and
$$G=e^{-i\gamma x}F=w+iv,\qquad w=\sum f_k\cos\lambda_kx,\qquad v=\sum f_k\sin\lambda_kx,\qquad u=1-w.$$
These are entire functions, real on the real line; $w$ is even and $v$ is odd. On the real line $|G|=|F|$, so
$$R=1-w^2-v^2=2u-u^2-v^2.\tag{1.3}$$
Condition (a) says $v=O(x^{n+1})$ and $u=O(x^{n+1})$. With (1.3), conditions (a) and (b) together are equivalent to
$$v=O(x^{n+1}),\qquad u=O(x^{2n+2}).\tag{1.4}$$
Condition (c) says $u^2+v^2\le2u$ for real $x$.

**Reflection.** We have $\sin\lambda_k\pi=-\sin\gamma\pi$ and $\cos\lambda_k\pi=\cos\gamma\pi$. So
$$v'(\pi-x)=\sin\gamma\pi\,w'(x)+\cos\gamma\pi\,v'(x),\qquad w'(\pi-x)=\sin\gamma\pi\,v'(x)-\cos\gamma\pi\,w'(x).\tag{1.5}$$
Put $\theta=\gamma\pi/2\in(0,\pi/2)$. Since $F(\pi/2)=P(1)$ is real, $G(\pi/2)=e^{-i\theta}P(1)$, so
$$v(\pi/2)=-\tan\theta\;w(\pi/2).\tag{1.6}$$

---

## 2. The line $\mathrm{Re}\,x=\pi/2$ and a zero count

Let $K(x)=\sum\lambda_kf_ke^{2ikx}$. Then $w'+iv'=ie^{-i\gamma x}K(x)$ and $w'-iv'=-ie^{i\gamma x}K(-x)$. For real $s$ the number $K(\pi/2+is)=:k(s)$ is real. Put $\rho=e^{\gamma s}k(s)$, $\rho'=e^{-\gamma s}k(-s)$, $A=\rho+\rho'$, $B=\rho-\rho'$. At $x=\pi/2+is$ we get
$$v'=\tfrac12(\cos\theta\,A-i\sin\theta\,B),\qquad w'=\tfrac12(\sin\theta\,A+i\cos\theta\,B),\tag{2.1}$$
with real $A$ (even in $s$) and real $B$ (odd in $s$).

**Lemma 2.** On the line $\mathrm{Re}\,x=\pi/2$:

1. $|v'|/|w'|$ lies between two positive constants that depend only on $\gamma$. Both functions have the same zeros there, with the same orders.
2. After common real zeros of $(A,B)$ are divided out, the continuous branches satisfy: $\arg v'+\arg w'$ stays within $\pi/2$ of its value at $s=0$.

*Proof.* (1) is clear from (2.1). (2) Divide $(A,B)$ by a real factor $(s-s_0)^j$ for each common zero. Let $\psi_1,\psi_2$ be continuous arguments of the plane vectors $(\cos\theta\,A,\sin\theta\,B)$ and $(\sin\theta\,A,\cos\theta\,B)$. The two vectors always lie in the same quadrant, and on the coordinate axes they have the same direction. So $|\psi_1-\psi_2|<\pi/2$ with matching branches. At $s=0$ one of $A,B$ is zero by parity, so there $\psi_1=\psi_2$. Finally $\arg v'=-\psi_1$ and $\arg w'=\psi_2$. ∎

**Lemma 3 (zero budget).** Let $f\ne0$. Count the zeros of $v'$ and of $w'$ in $|\mathrm{Re}\,x|\le\pi/2$ with multiplicity, and give weight $\frac12$ to zeros on the two boundary lines. The total for $v'$ and $w'$ together is at most $4m+1$.

*Proof.* The numbers $|\lambda_k|$ are distinct and non-zero. Let $\Lambda=|\lambda_{k_0}|$ be the largest one with $f_{k_0}\neq0$. Then $v',w'\not\equiv0$, and as $\mathrm{Im}\,x\to\pm\infty$ both behave like a constant times $e^{\mp i\Lambda x}$. Apply the argument principle to $|\mathrm{Re}\,x|\le\pi/2$, $|\mathrm{Im}\,x|\le T$, with principal values at boundary zeros. Top and bottom contribute $2\pi\Lambda+o(1)$ for each function. By parity in $x$ both vertical sides contribute the same change. By conjugation symmetry the half $s>0$ contributes half of it. So
$$N_v+N_w=2\Lambda+\tfrac2\pi\lim_{T\to\infty}\big[\arg v'+\arg w'\big]_{s=0}^{T}.$$
If $k_0\le0$, then $\rho$ dominates as $s\to\infty$, so $A\approx B$. Then $\psi_1\to\theta$ and $\psi_2\to\frac\pi2-\theta$ (mod a common multiple of $\pi$). The bracket tends to $\frac\pi2-2\theta$. With $\Lambda=2|k_0|+\gamma$ the total is $4|k_0|+2\gamma+1-2\gamma=4|k_0|+1$. If $k_0>0$, then $\rho'$ dominates and $A\approx-B$. The bracket tends to $2\theta-\frac\pi2$. With $\Lambda=2k_0-\gamma$ the total is $4k_0-1$. Both are $\le4m+1$. ∎

*Remark.* Under (1.4), $v'$ has a zero of order $\ge2\lceil n/2\rceil$ at $0$ and $w'$ one of order $\ge2n+1$. So $2\lceil n/2\rceil+2n+1\le4m+1$, which gives $L=2m\ge\frac32n$ again.

---

## 3. The comparison function $\Psi_\nu$

Put $\mathcal L(\zeta)=\log|\tanh(\zeta/6)|$ and, for $\nu>0$,
$$\Psi_\nu(\zeta)=2\nu\mathcal L(\zeta)+\nu\big[\mathcal L(\zeta-i\pi)+\mathcal L(\zeta+i\pi)\big]-2\big[\mathcal L(\zeta-\tfrac{i\pi}2)+\mathcal L(\zeta+\tfrac{i\pi}2)\big].$$
Use the variable $z=-1/\cosh\zeta$ with $\zeta=\xi+i\eta$, $|\eta|\le\pi$. The open strip $0<\eta<\pi$ maps one-to-one onto $(\mathbb C\cup\{\infty\})\setminus[-1,1]$. The real axis $\eta=0$ covers $[-1,0)$ twice, and $\eta=\pi$ covers $(0,1]$ twice. $\Psi_\nu$ is even in $\xi$ and in $\eta$. So it is a function of $z$. We write $\Psi_\nu(z)$.

With $C=\cosh(\xi/3)$ and $\ell_\varphi=\frac12\log\frac{C-\cos\varphi}{C+\cos\varphi}$ we have $\mathcal L(\xi+i\eta)=\ell_{\eta/3}$. Also $\ell_{-\varphi}=\ell_\varphi$, $\ell_{\pi-\varphi}=-\ell_\varphi$ and $\ell_{\pi/2}=0$. Hence
$$\Psi_\nu(\xi)=2\nu\ell_0+2\nu\ell_{\pi/3}-4\ell_{\pi/6},\qquad \Psi_\nu(\xi+i\pi)=\nu\ell_0+\nu\ell_{\pi/3}-2\ell_{\pi/6}.\tag{3.1}$$

**Lemma 4.**

1. $\Psi_\nu$ is harmonic in $\mathbb C\setminus([0,1]\cup\{-1\})$ and continuous on $\mathbb C\setminus\{\pm1\}$, with $\Psi_\nu(0)=0$.
2. $\Psi_\nu=2\log|z|+O(1)$ at $\infty$, $\Psi_\nu=\nu\log|z+1|+O(1)$ at $-1$, $\Psi_\nu=\frac\nu2\log|z-1|+O(1)$ at $1$. The remainder terms are continuous.
3. $\Psi_\nu(t)=\frac12\Psi_\nu(-t)$ for $0\le t<1$.
4. Near $z=0$: $\Psi_\nu(z)=-2(3\nu-2\sqrt3)\,\mathrm{Re}\,e^{-\zeta/3}+O(e^{-\xi})$ with $\xi>0$, $z\approx-2e^{-\zeta}$. Here $\mathrm{Re}\,e^{-\zeta/3}\ge\frac12e^{-\xi/3}$, which is comparable to $|z|^{1/3}$.
5. If $\nu\ge2/\sqrt3$, then $t\mapsto\Psi_\nu(-t)$ is strictly decreasing and negative on $(0,1)$. If $\nu>2/\sqrt3$, then also $\Psi_\nu(z)\le-c|z|^{1/3}$ near $0$, with $c>0$.
6. If $0<\nu\le2/\sqrt3$, then on $\mathbb C$
$$\Psi_\nu=\nu\log|z+1|+\tfrac\nu2\log|z-1|+\int\log|z-s|\,d\mu_\nu(s)+\text{const},$$
where $\mu_\nu\ge0$ is a measure on $(0,1)$ with total mass $2-\frac32\nu$ and no atoms.

*Proof.* (1), (2). In $|\eta|\le\pi$ the singular points are $\zeta=0$, $\pm\frac{i\pi}2$, $\pm i\pi$. Near $\zeta=0$: $1+z\approx\zeta^2/2$, so $2\nu\log|\zeta|=\nu\log|1+z|+O(1)$. Near $\zeta=i\pi+\omega$: $1-z\approx\omega^2/2$, so $\nu\log|\omega|=\frac\nu2\log|1-z|+O(1)$. Near $\zeta=\frac{i\pi}2$: $|z|\approx1/|\zeta-\frac{i\pi}2|$, so $-2\log|\zeta-\frac{i\pi}2|=2\log|z|+O(1)$. As $\xi\to\infty$, $\Psi_\nu\to0$, and this is $z\to0$. Across $(-1,0)$ the function is an even harmonic function of $\zeta$, so it is harmonic in $z$.

(3) is (3.1): the points $\xi$ and $\xi+i\pi$ correspond to $-t$ and $t$.

(4) $\mathcal L(\zeta)=-2\,\mathrm{Re}\,e^{-\zeta/3}+O(e^{-\xi})$. The coefficients add up to $2\nu+2\nu\cos\frac\pi3-4\cos\frac\pi6=3\nu-2\sqrt3$. For $|\eta|\le\pi$, $\mathrm{Re}\,e^{-\zeta/3}=e^{-\xi/3}\cos\frac\eta3\ge\frac12e^{-\xi/3}$.

(5) By (3.1), with $X=C^2>1$,
$$\frac{d\Psi_\nu(\xi)}{dC}=\frac{2\nu}{X-1}+\frac{\nu}{X-\frac14}-\frac{2\sqrt3}{X-\frac34}\ \ge\ \frac2{\sqrt3}\Big[\frac2{X-1}+\frac1{X-\frac14}-\frac3{X-\frac34}\Big]=\frac2{\sqrt3}\cdot\frac{3/8}{(X-1)(X-\frac14)(X-\frac34)}>0.$$
So $\Psi_\nu(\xi)$ increases with $C$, and it tends to $0$. As $t=1/\cosh\xi$ grows, $C$ falls. The last claim is (4).

(6) $\Psi_\nu$ takes equal values and has equal normal derivatives on the two sides of $(0,1)$. So its Laplacian there is $2\pi$ times the image of the measure $\frac1\pi\big(-\partial_\eta\Psi_\nu(\xi+i\pi)\big)d\xi$ on $\xi>0$. We have $\frac{d}{d\varphi}\ell_\varphi=\frac{C\sin\varphi}{S^2+\sin^2\varphi}$ with $S=\sinh(\xi/3)$. Also $\frac C3d\xi=dS$. So the measure is
$$\frac1\pi\Big[\frac1{S^2+\frac14}+\frac2{S^2+1}-\frac{\frac{3\sqrt3}2\nu}{S^2+\frac34}\Big]dS,\qquad 0<S<\infty.\tag{3.2}$$
For $\nu\le2/\sqrt3$ the bracket is at least
$$\frac1{S^2+\frac14}+\frac2{S^2+1}-\frac3{S^2+\frac34}=\frac{3/8}{(S^2+\frac14)(S^2+1)(S^2+\frac34)}>0.$$
Its integral is $1+1-\frac32\nu$. There is no charge at $0$, because $\Psi_\nu$ is bounded there. The difference of the two sides in (6) is harmonic in $\mathbb C$ and bounded, so it is constant. ∎

The number $2/\sqrt3$ is the value of $\nu$ at which the coefficient in (4) changes sign. We will see that $n/m\to2/\sqrt3$, that is $L/n\to\sqrt3$.

---

## 4. Limits of logarithms

**Standard facts.** Let $s_j$ be subharmonic on a domain $D$, locally uniformly bounded above.

- (S1) If $\max_Ks_j\not\to-\infty$ for some compact $K$, a subsequence converges in $L^1_{loc}(D)$ to a subharmonic function $s$.
- (S2) (Hartogs' lemma) If $s_j\to s$ in $L^1_{loc}$, $K$ is compact and $g$ is continuous on $K$, then $\limsup_j\max_K(s_j-g)\le\max_K(s-g)$.
- (S3) If $s_j\to s$ in $L^1_{loc}$ and all $s_j$ are harmonic in an open set, then the convergence is locally uniform there.
- (S4) Two subharmonic functions that agree almost everywhere agree everywhere.

**Setting.** Consider a sequence $m\to\infty$ and vectors $f=f^{(m)}$ with
$$|v'|,|w'|\le e^{o(m)}e^{(2m+O(1))|\mathrm{Im}\,x|}\ \text{ on }\mathbb C,\qquad \max_{[0,\pi/2]}\max(|v'|,|w'|)\ge e^{-o(m)}.\tag{4.1}$$
By (S1), and by (1.5) which writes each of $v',w'$ through the other, after passing to a subsequence
$$\tfrac1m\log|v'|\to\varphi_V,\qquad\tfrac1m\log|w'|\to\varphi_U\qquad\text{in }L^1_{loc}(\mathbb C),$$
with subharmonic limits $\le2|\mathrm{Im}\,x|$. (If one of them tended to $-\infty$ locally uniformly, then by (1.5) so would the other.)

**Gluing.** Let $t=\cos x$. It maps $|\mathrm{Re}\,x|<\pi/2$, with $x$ and $-x$ identified, onto $\mathrm{Re}\,t>0$. The functions $|v'|$ and $|w'|$ are even in $x$. So we can define
$$\Phi_m(t)=\tfrac1m\log|v'(x)|\ \ (\mathrm{Re}\,t>0),\qquad \Phi_m(-t)=\tfrac1m\log|w'(x)|\ \ (\mathrm{Re}\,t>0).$$

**Lemma 5.** $\Phi_m$ converges in $L^1_{loc}(\mathbb C)$ to a function that agrees a.e. with a subharmonic function $\Phi$, and $\Phi(t)\le2\log^+|t|+O(1)$. For $\mathrm{Re}\,t>0$ we have $\Phi(t)=\varphi_V(x)$ and $\Phi(-t)=\varphi_U(x)$. Moreover, suppose $v'$ (for each $m$) has zeros at points of $\mathrm{Re}\,t>0$ that carry the measure $m\alpha_m$ in the variable $t$, and $w'$ has zeros that carry $m\beta_m$. If $\alpha_m\to\alpha$ and $\beta_m\to\beta$ weakly, with support in a fixed compact subset of $\mathrm{Re}\,t>0$, then $\frac1{2\pi}\Delta\Phi\ge\alpha+\beta^-$, where $\beta^-$ is the image of $\beta$ under $t\mapsto-t$.

*Here a zero of order $r$ at $x=0$ counts as a zero of order $r/2$ at $t=1$, because $\log|\sin x|=\frac12\log|1-t^2|$.*

*Proof.* Let $\tau\ge0$ be a smooth function with compact support. Suppose first that $v',w'$ have no zeros on $\mathrm{Re}\,x=\pi/2$. Write $t=\sigma+i\varsigma$. Use Green's formula in both half-planes. The interior zeros give $2\pi\int\tau$ against $\alpha_m$ and $\beta_m^-$, plus non-negative terms from other zeros. The boundary terms add up to
$$\int\big[\Phi_m(0^-+i\varsigma)-\Phi_m(0^++i\varsigma)\big]\partial_\sigma\tau\,d\varsigma+\int\tau\,\big[\partial_\sigma\Phi_m(0^++i\varsigma)-\partial_\sigma\Phi_m(0^-+i\varsigma)\big]d\varsigma.$$
The first bracket is $O(1/m)$ by Lemma 2(1), because $|w'|$ is the same at conjugate points. For the second, the Cauchy–Riemann equations and conjugation symmetry turn the bracket into $\frac1m\frac d{d\varsigma}(\arg v'+\arg w')$, taken at the point $x$ with $\cos x=i\varsigma$. By Lemma 2(2), $\arg v'+\arg w'$ is bounded up to a constant. Integration by parts gives $O(1/m)\int|\partial_\varsigma\tau|$. So
$$\int\Phi_m\,\Delta\tau\ \ge\ 2\pi\int\tau\,d(\alpha_m+\beta_m^-)-\frac{C_\tau}m.\tag{4.2}$$
If there are zeros on the line, they are common to $v'$ and $w'$, and they come in conjugate pairs $t=\pm i\varsigma_0$ with equal orders $j$ (or lie at $t=0$). Divide both functions by $(t^2+\varsigma_0^2)^j$ (or $t^j$). On the line these factors are real up to a constant, so Lemma 2(2) applies to the quotients. The factors contribute $\frac jm\log|t^2+\varsigma_0^2|$ (or $\frac jm\log|t|$) to $\Phi_m$ on both sides. These terms are subharmonic, so (4.2) stays true.

Off the line, $\Phi_m$ converges in $L^1_{loc}$ because $\varphi_V,\varphi_U$ are limits. Near the line the change of variable $x\mapsto t$ is smooth, so convergence holds up to the line from both sides. Let $m\to\infty$ in (4.2). The limit has a non-negative Laplacian. So it agrees a.e. with a subharmonic $\Phi$, and the bound on $\Delta\Phi$ follows. The pointwise equalities are (S4). The growth bound follows from (4.1) and $|t|\ge\sinh|\mathrm{Im}\,x|$. ∎

---

## 5. Lower bound: $\liminf L(n)/n\ge\sqrt3$

Suppose this is false. Then there is a sequence of solutions $(P,q)$ of (a), (b), (c) with $m\to\infty$ and
$$n/m\to\nu>2/\sqrt3 .$$
($\nu$ is finite, because $3n\le4m$.)

**Bounds.** By (c), $|F|\le1$ on the real line. $z^mF$ is a polynomial of degree $\le2m$ in $z=e^{2ix}$, so $|F|\le e^{2m|\mathrm{Im}\,x|}$. Cauchy's estimate on circles of radius $1/m$ gives the first part of (4.1). By (c), $v^2\le2u$ and $0\le u\le2$. By (1.6), $1-u(\frac\pi2)=-\cot\theta\,v(\frac\pi2)$. So $1\le u(\frac\pi2)+\cot\theta\sqrt{2u(\frac\pi2)}$, and $u(\frac\pi2)\ge c_\gamma>0$. Since $u(0)=0$ and $|u'|=|w'|$, $\max_{[0,\pi/2]}|w'|\ge2c_\gamma/\pi$. This is the second part of (4.1). By (S2),
$$\max_{[0,\pi/2]}\varphi_U\ge0.\tag{5.1}$$
Take $\varphi_V,\varphi_U,\Phi$ from Section 4. All are $\le0$ at real $x$, and $\Phi\le0$ on $[-1,1]$. (At $t=0$ use the mean value inequality and $\Phi\le2|\mathrm{Im}\,x|$ a.e.)

**Step 1: the constraint.** For $0<x<\pi/2$,
$$\varphi_V(x)\le\tfrac12\max_{[0,x]}\varphi_U.\tag{5.2}$$
*Proof.* Let $\varepsilon$ be small, $I=[x-2\varepsilon,x+2\varepsilon]\subset(0,\frac\pi2)$ and $M_\varepsilon=\max_{[0,x+2\varepsilon]}\varphi_U\le0$. On $I$, $v^2\le2u\le\pi\max_{[0,x+2\varepsilon]}|w'|$. By (S2), $\frac1m\log|v|\le\frac12M_\varepsilon+o(1)$ uniformly on $I$. (If $M_\varepsilon=-\infty$, use any negative number instead.) On the disc $D(x,2\varepsilon)$, $\frac1m\log|v|\le4\varepsilon+o(1)$. The two-constants theorem in $D(x,2\varepsilon)\setminus I$ gives, on $D(x,r\varepsilon)$, $\frac1m\log|v|\le(1-\omega_r)\frac12M_\varepsilon+4\varepsilon+o(1)$, with $\omega_r\to0$ as $r\to0$. By Cauchy's estimate the same bound holds for $\frac1m\log|v'|$ on $D(x,r\varepsilon/2)$, hence for $\varphi_V(x)$. Let $r\to0$, then $\varepsilon\to0$. By upper semicontinuity of $\varphi_U$, $M_\varepsilon\to\max_{[0,x]}\varphi_U$. ∎

In terms of $\Phi$: for $0<t<1$,
$$\Phi(t)\le\tfrac12\max_{t\le s\le1}\Phi(-s).\tag{5.3}$$

**Step 2: zeros at $\pm1$.** By (1.4), $w'$ vanishes to order $\ge2n+1$ at $x=0$, and $v'$ to order $\ge n$. For each $m$, the function $\Phi_m(t)-\frac{2n+1}{2m}\log|t+1|$ is subharmonic near $t=-1$ and bounded above on $|t+1|=\frac12$, uniformly in $m$. So it is bounded above on the disc. The same holds for $\Phi_m(t)-\frac n{2m}\log|t-1|$ near $t=1$. In the limit
$$\Phi(t)\le\nu\log|t+1|+O(1)\ \text{ near }-1,\qquad\Phi(t)\le\tfrac\nu2\log|t-1|+O(1)\ \text{ near }1.\tag{5.4}$$

**Step 3: comparison.** Put $E=\Phi-\Psi_\nu$ on $\Omega=(\mathbb C\cup\{\infty\})\setminus[0,1]$. By Lemma 4(1,2), (5.4) and the growth bound in Lemma 5, $E$ is subharmonic in $\Omega\setminus\{-1,\infty\}$ and bounded above. So it extends to a subharmonic function on $\Omega$. Let $S=\sup_\Omega\max(E,0)<\infty$.

Let $0<t<1$, and let $s\in[t,1]$ be a point where the maximum in (5.3) is attained. If $\Phi(-s)=-\infty$ there is nothing to do. Otherwise $s<1$ and $-s\in\Omega$. By Lemma 4(5), $\Psi_\nu(-s)\le\Psi_\nu(-t)$. So
$$\Phi(t)\le\tfrac12\Phi(-s)\le\tfrac12\big(S+\Psi_\nu(-s)\big)\le\tfrac12S+\tfrac12\Psi_\nu(-t)=\tfrac12S+\Psi_\nu(t),$$
where the last step is Lemma 4(3). Since $\Phi$ is upper semicontinuous and $\Psi_\nu$ is continuous at $t$, the upper limit of $E$ at the boundary point $t$ is $\le\frac12S$. At $t=0$ the upper limit is $\le\Phi(0)-\Psi_\nu(0)\le0$. The point $t=1$ is a single point, and $E$ is bounded above near it, so it does not matter for the maximum principle. Hence $E\le\frac12S$ in $\Omega$. So $S\le\frac12S$, which gives $S=0$. That is
$$\Phi\le\Psi_\nu\quad\text{on }\Omega,\ \text{ and also on }[0,1).\tag{5.5}$$

**Step 4: contradiction.** By (5.5) and Lemma 4(5), $\varphi_U(x)=\Phi(-\cos x)<0$ for $0\le x<\pi/2$. Near $t=0$, $\Phi(t)\le-c|t|^{1/3}$. Consider a small disc around $x=\pi/2$. In its left half, $\varphi_U(x)=\Phi(-\cos x)$. In its right half, (1.5) gives $\varphi_U(\pi-x)\le\max(\varphi_V(x),\varphi_U(x))=\max(\Phi(\cos x),\Phi(-\cos x))$ a.e. So $\varphi_U\le-c|\cos x|^{1/3}$ a.e. on the disc. The mean value inequality gives $\varphi_U(\pi/2)<0$. So $\varphi_U<0$ on all of $[0,\pi/2]$. An upper semicontinuous function attains its maximum on a compact set, so $\max_{[0,\pi/2]}\varphi_U<0$. This contradicts (5.1).

Hence $\limsup n/m\le2/\sqrt3$ for solutions, that is $\liminf L(n)/n\ge\sqrt3$. ∎

---

## 6. Upper bound: $\limsup L(n)/n\le\sqrt3$

Fix a rational $\nu$ with $1<\nu<2/\sqrt3$. Let $m$ run through the multiples of a fixed integer such that $n:=\nu m$ is an even integer. We show: *for all large such $m$, $2m$ pulses reach order $n=\nu m$.* Since $L$ is non-decreasing in $n$, this gives $\limsup L(n)/n\le2/\nu$. Let $\nu\to2/\sqrt3$.

**The level $h_0$.** By Lemma 4(4), $\Psi_\nu(-t)>0$ for small $t>0$, because $3\nu-2\sqrt3<0$. Also $\Psi_\nu(0)=0$ and $\Psi_\nu(-t)\to-\infty$ as $t\to1$. So
$$h_0:=\max_{0\le t\le1}\Psi_\nu(-t)>0$$
is attained at some $t_0\in(0,1)$. Put $\Phi^*=\Psi_\nu-h_0$. By Lemma 4(3),
$$\Phi^*(t)=\tfrac12\Phi^*(-t)-\tfrac12h_0\quad(0\le t<1),\qquad\max_{0\le t\le1}\Phi^*(-t)=0,\qquad\Phi^*(0)=-h_0.\tag{6.1}$$
The strict gap $h_0$ is what makes the construction work.

**The construction.** Let $M=2m-\frac32n=m(2-\frac32\nu)$, an integer. Choose distinct points $t_1,\dots,t_M\in(0,1)$ with $\frac1m\sum\delta_{t_i}\to\mu_\nu$ weakly, for example quantiles of (3.2). Put $x_i=\arccos t_i$. Impose on $f\in\mathbb R^{2m+1}$ the homogeneous linear conditions

- $v'=O(x^n)$ at $0$: $n/2$ conditions, since $v'$ is even;
- $w'=O(x^{2n+1})$ at $0$: $n$ conditions, since $w'$ is odd;
- $v'(x_i)=0$ for $i=1,\dots,M$.

There are $\frac32n+M=2m$ conditions. So a solution $f\neq0$ exists.

**No other zeros.** In $|\mathrm{Re}\,x|<\pi/2$ the forced zeros are: $n$ and $2M$ for $v'$ (at $0$ and $\pm x_i$), and $2n+1$ for $w'$. The total is $n+2M+2n+1=4m+1$. By Lemma 3 this is the maximum. So there are no other zeros in $|\mathrm{Re}\,x|\le\pi/2$, and the orders are exact. In particular
$$w'(x)\neq0\ \text{ for }0<x\le\pi/2,\qquad w'(x)/x^{2n+1}\neq0\ \text{ for }|\mathrm{Re}\,x|\le\pi/2.\tag{6.2}$$

**Limit.** We argue by contradiction for a sequence of $m$ along which the claim fails, and we pass to subsequences. Normalise $\max|f_k|=1$. The first part of (4.1) is clear. By Parseval,
$$\int_{-\pi/2}^{\pi/2}(v'^2+w'^2)dx=\int_{-\pi/2}^{\pi/2}|K|^2dx=\pi\sum\lambda_k^2f_k^2\ge\pi\min(\gamma,2-\gamma)^2,$$
which gives the second part. Lemma 5 applies with the forced zeros. The limit $\Phi$ is subharmonic with
$$\tfrac1{2\pi}\Delta\Phi\ge\nu\delta_{-1}+\tfrac\nu2\delta_1+\mu_\nu .$$
(The points $t_i$ may accumulate at $t=0$. Apply Lemma 5 to the restrictions of the measure to $t\ge\delta$ and let $\delta\to0$.) By Lemma 4(6), $\Phi-\Psi_\nu$ agrees a.e. with a subharmonic function on $\mathbb C$. It is bounded above, because both functions are $2\log|t|+O(1)$ or less at $\infty$. By Liouville's theorem it is constant. Multiply $f$ by a constant factor $e^{-m\cdot\text{const}}$. Then
$$\Phi=\Phi^*.$$
So $\varphi_V(x)=\Phi^*(\cos x)$ and $\varphi_U(x)=\Phi^*(-\cos x)$ for $0\le x<\pi/2$. By (1.5), $\varphi_V(\pi-x)\le\max(\varphi_V(x),\varphi_U(x))$ a.e. As $x\to\pi/2$ both terms tend to $\Phi^*(0)=-h_0$. So $\varphi_V(\pi/2)\le-h_0$ by the mean value inequality.

**Sizes.** Put $g(x)=\Phi^*(-\cos x)-2\nu\log x$. By Lemma 4(2), $g$ is continuous on $[0,\pi/2]$. Put $\varphi(x)=2\nu\log x+g(x)=\Phi^*(-\cos x)$ and $M(x)=\max_{[0,x]}\varphi$. Then $M\le0$, and $M(x)=0$ for $x\ge x_0^*:=\arccos t_0$. Here $x_0^*<\pi/2$. Let $\varepsilon>0$ be small. For all large $m$:

(i) By (6.2) the functions $\frac1m\log|w'/x^{2n+1}|$ are harmonic in $|\mathrm{Re}\,x|<\pi/2$, and they converge in $L^1_{loc}$ to $\varphi_U-2\nu\log|x|$. By (S3) they converge to $g$ uniformly on $[0,\pi/2-\delta]$, for each $\delta>0$.

(ii) The functions $\frac1m\log|v'/x^n|$ are subharmonic and converge in $L^1_{loc}$ to $\varphi_V-\nu\log|x|$. On $[0,\pi/2]$ this limit is $\le\frac12(g(x)-h_0)$, by (6.1). By (S2),
$$|v'(x)|^2\le x^{2n}e^{m(g(x)-h_0+\varepsilon)}=e^{m(\varphi(x)-h_0+\varepsilon)}\qquad(0\le x\le\pi/2).$$

By (6.2) we may choose the sign of $f$ so that $w'<0$ on $(0,\pi/2]$. Put $u_*(x)=w(0)-w(x)=\int_0^x|w'|$, which is increasing. We have $v(x)=\int_0^xv'$.

*Claim.* For all large $m$ and all $0<x\le\pi/2$: $v(x)^2\le e^{-m(h_0-8\varepsilon)}u_*(x)$. Also $u_*(\pi/2)\ge e^{-m\varepsilon}$.

- *Small $x$.* Choose $x_1>0$ so that $g$ varies by at most $\varepsilon$ on $[0,x_1]$. For $0<x\le x_1$, (ii) gives $|v(x)|\le x^{n+1}e^{\frac m2(g(0)-h_0+2\varepsilon)}$. By (i), $u_*(x)\ge\frac{x^{2n+2}}{2n+2}e^{m(g(0)-2\varepsilon)}$. So $v^2/u_*\le(2n+2)e^{-m(h_0-4\varepsilon)}$.
- *Other $x$.* For $x_1\le x\le\pi/2$, (ii) gives $v(x)^2\le x^2e^{m(M(x)-h_0+\varepsilon)}$. We show $u_*(x)\ge e^{m(M(x)-\varepsilon)}$. Let $\delta>0$ with $x_0^*<\frac\pi2-2\delta$. For $x\le\frac\pi2-\delta$, the maximum $M(x)\ge M(x_1)>-\infty$ is attained at a point of a fixed compact subset of $(0,\frac\pi2-\delta]$, because $\varphi(s)\to-\infty$ as $s\to0$. On that subset $\varphi$ is uniformly continuous. So $\varphi\ge M(x)-\frac\varepsilon4$ on an interval inside $[0,x]$ whose length is bounded below. By (i), $u_*(x)\ge e^{m(M(x)-\varepsilon)}$ for large $m$. For $x\ge\frac\pi2-\delta$ we have $M(x)=0=M(\frac\pi2-\delta)$ and $u_*(x)\ge u_*(\frac\pi2-\delta)$. The case $x=\pi/2$ is the second claim. ∎

**End of the construction.** Take $\varepsilon<h_0/20$. By (1.6), $w(\frac\pi2)=-\cot\theta\,v(\frac\pi2)$. By the claim, $|w(\frac\pi2)|\le e^{-m(h_0-10\varepsilon)/2}u_*(\frac\pi2)$ for large $m$, since $u_*(\frac\pi2)^{1/2}\le e^{m\varepsilon/2}u_*(\frac\pi2)$. So
$$N:=w(0)=u_*(\tfrac\pi2)+w(\tfrac\pi2)=u_*(\tfrac\pi2)(1+o(1))>0 .$$
Divide $f$ by $N$. Now $w(0)=1$. The new functions are $u=u_*/N$ and $v/N$. Call the second one $v$ again. For $0<x\le\pi/2$ and large $m$:

- $0<u(x)\le u_*(\frac\pi2)/N\le\frac32$;
- $v(x)^2\le e^{-m(h_0-8\varepsilon)}u(x)/N\le\frac14u(x)$, because $1/N\le2e^{m\varepsilon}$.

By (1.3), $R=u(2-u)-v^2\ge\frac12u-\frac14u>0$. So (c) holds.

The order conditions hold as well. $w'=O(x^{2n+1})$ and $w(0)=1$ give $u=O(x^{2n+2})$. $v'=O(x^n)$ and $v(0)=0$ give $v=O(x^{n+1})$. This is (1.4), so (a) and (b) hold. The numbers $f_k$ are real, so $P$ and $q$ are real with $\deg P\le m$, $\deg q\le m-1$. By Lemma 1, $2m$ pulses reach order $n=\nu m$. This contradicts the choice of the sequence. ∎

**Conclusion.** Sections 5 and 6 give $\lim L(n)/n=\sqrt3$. ∎

---

## 7. Remarks

1. **Answer to the question.** $\kappa=\sqrt3<2$, and $\kappa>\frac32$. In the long run each extra order costs $\sqrt3$ pulses, not $2$.
2. **Numerical trend in the problem.** The smallest $m$ that reaches order $m+j$ has asymptotic slope $1/(2/\sqrt3-1)=3+2\sqrt3\approx6.46$ in $j$. The reported slope up to $j=10$ is about $6.2$. The estimate $\kappa\approx1.72$ was close, but it is not the limit.
3. **Dependence on $\gamma$.** The proof uses only $\sin\gamma\pi\ne0$ and $0<\gamma<1$. At $\gamma=1$ Lemma 2 fails, because $\cos\theta=0$. For that case the notes supplied with the problem (`sources.md`, Section 5) show $L\ge2n$.
4. **Finite examples.** The construction of Section 6 was run in high precision for $\gamma=\frac14$, and the result was rounded to rational data. The rational pairs $(P,q)$ satisfy (a), (b), (c) exactly. They are certified in `verify_all.py`:

| pulses $L$ | 80 | 120 | 160 | 200 | 240 | 300 |
|---|---|---|---|---|---|---|
| order $n$ | 44 | 66 | 90 | 113 | 136 | 170 |
| $L/n$ | 1.8182 | 1.8182 | 1.7778 | 1.7699 | 1.7647 | 1.7647 |

These are upper bounds $L(n)\le L$. They are not claimed to be optimal.

## 8. What the verifier checks

`python3 -I -B verify_all.py` uses only the Python standard library.

- **Exact:** the identities behind Lemma 4 (half relation, critical coefficient $3\nu-2\sqrt3$, both $3/8$ identities, density and mass); the counts $2m$ and $4m+1$; the uniqueness and exact orders forced by Lemma 3 in 60 finite cases; the structure (1.2) for random rational pulses; the six certificates above.
- **Negative controls:** ten false statements that must be rejected.
- **Floating point (illustration only):** the zero count of Lemma 3 for random $f$.

The program does not prove the limit. The limit rests on the proof above, which has not yet had an outside review.

## Sources

Both papers were opened in their arXiv versions. The statements used in Section 0 were read there.

1. G. H. Low, T. J. Yoder, I. L. Chuang, *Optimal arbitrarily accurate composite pulse sequences*, Phys. Rev. A **89**, 022341 (2014), [doi:10.1103/PhysRevA.89.022341](https://doi.org/10.1103/PhysRevA.89.022341); read as [arXiv:1307.2211v2](https://arxiv.org/abs/1307.2211). Its $L=2n$ sequences are computed for $n\le12$ and listed as conjectured for $n>12$.
2. G. H. Low, T. J. Yoder, I. L. Chuang, *Methodology of Resonant Equiangular Composite Quantum Gates*, Phys. Rev. X **6**, 041067 (2016), [doi:10.1103/PhysRevX.6.041067](https://doi.org/10.1103/PhysRevX.6.041067); read as [arXiv:1603.03996v3](https://arxiv.org/abs/1603.03996).

The table values and $L(42)\le72$ quoted from the problem statement come from its own verifier. The facts (S1)–(S4), the Fejér–Riesz theorem and the two-constants theorem are textbook results, used without a specific reference.
