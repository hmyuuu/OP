# PC-4729 — Partial Result: statements and proofs

**Card.** PC-4729 (`PC-004729`): *Does the uniform electron gas saturate the three-dimensional Lieb–Oxford inequality?*
**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Classification.** **Partial Result.** The 3D question stays open. This document does not prove or disprove $C_3=-e_{\rm UEG}$.

Every statement below has one of four labels:

* **[Cited]** — a theorem from the literature. I checked the statement in the source text (Section 10). I did not re-prove it.
* **[Proved here]** — a complete proof is given in this file.
* **[Verified]** — a finite computation that `verify_all.py` checks with exact rationals or outward-rounded intervals. The check id (A1, B3, …) is given.
* **[Conjecture]** / **[Numerics]** — not proved. Numbers are floating-point evidence only.

---

## 0. Summary of the new content

**Part I (3D, the card's question).** I collect the current rigorous facts into one enclosure (Theorem A). This includes two accepted community results on Physics Commons: issue #687 (a lower bound on $e_{\rm UEG}$) and issue #9691 (a larger $\delta$). Consequences:

1. $0\le C_3+e_{\rm UEG}<0.006564$. The possible saturation gap is below $0.46\%$ of $C_3$.
2. **Certification window (Proposition A.4).** An explicit trial state $(\rho,P)$ certifies $C_3>-e_{\rm UEG}$ *unconditionally* if its ratio $R(\rho,P)$ exceeds $W=1.44810608529710981$, the best proven upper bound on $-e_{\rm UEG}$ (issue #687: $e_{\rm UEG}>-W$). Such a ratio must lie in the window $(W,\,C_0-\delta]$, of width $<0.002687$. The window starts $0.268\%$ above the bcc value. The best published finite trial ($N=60$, Seidl–Vuckovic–Gori-Giorgi) is $1.4119$, which is $>0.0362$ short. Below $W$, a trial state gives only a conditional answer, conditional on a sharper Jellium lower bound or on bcc crystallization. This applies directly to the "possible first step" on the card.

Part I is short. Its proofs are combinations of cited theorems. I claim no deep novelty for it.

**Part II (the one-dimensional Riesz analogue $d=1$, $0<s<1$; new mathematics).** In this model $-e_{\rm UEG}(s,1)=-\zeta(s)$. I find an exact conformal (Möbius) structure:

* **Theorem B.** For every particle number $N\ge1$, the Cauchy density $\rho_N^{\rm C}(x)=N/(\pi(1+x^2))$ with the "rotating regular $N$-gon" plan has a Lieb–Oxford ratio $R_N^{\rm C}(s)$. This ratio agrees with $-e_{\rm UEG}(s,1)=-\zeta(s)$ to first order in $s$:
  $R_N^{\rm C}(s)=\tfrac12+\tfrac s2\log(2\pi)+O_N(s^2)$.
  So in this family **every finite $N$ reaches the uniform-gas value at first order.**
* **Theorem C.** For $N=1$ there are two-sided bounds:
  $R_1^{\rm C}(s)\le\Lambda_1(s,1)\le U_1(s)=\tfrac12\pi^{s-1/2}\Gamma(\tfrac{1-s}{2})/\Gamma(1-\tfrac s2)$.
  Both bounds equal $\tfrac12+\tfrac s2\log 2\pi+O(s^2)$. Hence $\Lambda_1(s,1)=-e_{\rm UEG}(s,1)+O(s^2)$.
* **Theorem D.** The first-order (logarithmic) Lieb–Oxford functional $c_N(\rho,P)$ is exactly invariant under all real Möbius maps $x\mapsto(\alpha x+\beta)/(\gamma x+\delta)$.
* **Theorem E.** On the circle, the second variation of $c_N$ at the uniform/Cauchy state has the explicit Fourier eigenvalues $H_N(k)=\tfrac N8\,[k(N-k)-r(N-r)]$, with $r=k \bmod N$. These are $0$ for $1\le k\le N$ and $<0$ for $k>N$. Mode $k=1$ is the Möbius symmetry. Modes $2\le k\le N$ are flat at second order but are not symmetries.
* **Conjecture F** (sharp 1D logarithmic Lieb–Oxford inequality). $c_N(\rho,P)\le\tfrac12\log(2\pi)$ for all $N,\rho,P$. Equality holds exactly for affine images of the Cauchy/$N$-gon state. For $N=1$ this is the sharp 1D log-HLS inequality (Carlen–Loss, Beckner). For $N\ge2$ I give second-order (Theorem E) and numerical evidence only.

**Meaning for the card.** In the exactly solvable 1D family, at small $s$, uniform-gas saturation and saturation by *every* finite $N$ are degenerate at first order. The competition the card asks about (finite modulated droplets against the UEG) is decided only at order $s^2$. Numerically (Section 8) the Cauchy family stays strictly below $-\zeta(s)$, so the evidence supports saturation. This exact degeneracy explains why finite-$N$ numerics approach the UEG value so slowly. It also shows why the $N=1$ HLS-type bounds cannot decide the question.

---

# Part I — The 3D Coulomb problem

## 1. Definitions (as on the card and in [LLS18])

For $\rho\ge0$ with $\int\rho=N\in\mathbb N$ and $\rho\in L^{4/3}(\mathbb R^3)$:
$$E(\rho)=\inf_{P:\rho_P=\rho}\Big\langle\sum_{j<k}|x_j-x_k|^{-1}\Big\rangle_P-\tfrac12\iint\frac{\rho(x)\rho(y)}{|x-y|}\,dx\,dy .$$
$\Lambda_N=\sup_{\int\rho=N}\{-E(\rho)/\int\rho^{4/3}\}$, $C_3=C_{\rm LO}=\sup_N\Lambda_N$, $e_{\rm UEG}=\lim E(\mathbb 1_{Q_N})/N$ (cubes of volume $N$, [LLS18, Thm 2.6]).
$C_0:=\tfrac9{10}(4\pi/3)^{1/3}=\tfrac35(9\pi/2)^{1/3}\simeq1.45079$. The two forms are equal: **[Verified A7]**, **[Verified A1]**.

## 2. Cited results

* **[LLS18]** Lewin–Lieb–Seiringer, J. Éc. polytech. Math. 5 (2018) 79–116, arXiv:1705.10676.
  * Thm 2.6: the limit $e_{\rm UEG}$ exists and does not depend on the domain sequence.
  * Eq. (2.3): $C_{\rm LO}\ge -e_{\rm UEG}$.
  * Thm 2.7 (from Lieb–Narnhofer): $e_{\rm UEG}\ge-\tfrac35(9\pi/2)^{1/3}\simeq-1.4508$.
  * The equality $C_{\rm LO}=-e_{\rm UEG}$ is stated as a conjecture.
* **[LLS19]** Lewin–Lieb–Seiringer, Phys. Rev. B 100, 035127 (2019), arXiv:1905.09138.
  * Thm 1: $e_{\rm Jel}=e_{\rm per}=e_{\rm UEG}$.
  * Eq. (10): $e_{\rm UEG}\le\zeta_{\rm BCC}(1)\simeq-1.4442$, "the best constant in the Lieb-Oxford inequality … is at least as large as $-\zeta_{\rm BCC}(1)\simeq1.4442$."
* **[P26]** G. K. Pálsson, arXiv:2612.12980 (8 Dec 2026, preprint; the author reports Lean 4 checks).
  * Eq. (2): $D[\rho]\le V_{ee}+(C_0-\delta)I[\rho]$ for every $N$-particle probability, with $\delta>4.83597\times10^{-23}$.
  * Hence $C_{\rm LO}\le C_0-\delta$.
  * The bcc crystal "exceeds the ion-sphere energy by $4.071\times10^{-3}/r_s$" and gives $1.44423$.
* **[R26]** M. Rosenzweig, arXiv:2608.17155 (preprint). Thm 1.1: for all $d\ge1$, $0<s<d$, every $\Lambda_N(s,d)$ is attained and $\Lambda_1<\Lambda_2<\cdots$. "the universal Riesz Lieb–Oxford constant is not attained at any finite particle number."
* **[DML26]** Di Marino–Lelotte, arXiv:2607.11440 (preprint): fixed-$N$ optimizers, if they exist, have compact support.
* **[PC687]** Physics Commons issue #687 (PC-4731, B. Chen; accepted "AI-checked", reviewer-confirmed in issue #2721). Exact rational certificate: $e_{\rm UEG}=e_{\rm Jel}>-W$ with $W=1.44810608529710981$. "This improves Lieb–Narnhofer ($-1.4507927586$) … limiting any improvement over BCC ($-1.4442307515$) to strictly below 0.268333%."
* **[PC9691]** Physics Commons issue #9691 (PC-591; accepted "AI-checked"). It refines [P26] to $C_{\rm LO}\le C_0-3.539\times10^{-17}$.

**Caveat.** [P26], [R26] and [DML26] are recent preprints. [PC687] and [PC9691] are community results, not peer reviewed. I have read their statements. I have not re-checked their proofs or certificates. Theorem A uses [P26] (or [PC9691]) for the upper bound, [R26] and [DML26] for (iii), and [PC687] for Proposition A.4. Below, $\delta$ denotes the decrement of [P26]: $\delta>4.8\times10^{-23}$, or $3.5\times10^{-17}$ if [PC9691] is accepted.

## 3. Theorem A (3D enclosure and consequences)

**Theorem A.**
(i) $1.4442295\le-\zeta_{\rm BCC}(1)\le-e_{\rm UEG}<W=1.4481061$, and $-e_{\rm UEG}\le C_3\le C_0-\delta<C_0=1.4507927\ldots$
(ii) Therefore $\Delta:=C_3+e_{\rm UEG}\in[0,\;C_0-\delta+\zeta_{\rm BCC}(1)]\subset[0,\,0.006564)$. Also $\Delta/C_3<0.0046$.
(iii) $C_3=-e_{\rm UEG}$ holds if and only if $\Lambda_N\le-e_{\rm UEG}$ for every $N$. In that case the value $C_3$ is attained at no finite $N$ ([R26]). If $C_3>-e_{\rm UEG}$, there is a smallest $N_*$ with $\Lambda_{N_*}>-e_{\rm UEG}$. Then $\Lambda_N>-e_{\rm UEG}$ for all $N\ge N_*$, and each such $\Lambda_N$ is attained by a compactly supported density ([R26], [DML26]).

*Proof.*
(i) Chain the cited results: [LLS19, (10)], [PC687], [LLS18, (2.3)], [P26, (2)].
The numerical value of $-\zeta_{\rm BCC}(1)$ is $(0.9-0.004071)(4\pi/3)^{1/3}$. Here $1/r_s=(4\pi/3)^{1/3}$ at unit density, and the excess $4.071\times10^{-3}$ is taken from [P26] to $\pm5\times10^{-7}$. The interval result is $[1.44422953,1.44423114]$ **[Verified A2]**. It agrees with "1.44423" [P26], "≃1.4442" [LLS19] and "1.4442307515" [PC687].
(ii) Subtract. $C_0-(-\zeta_{\rm BCC}(1))\in[0.00656161,0.00656322]$ **[Verified A3]**, and the relative gap is $0.4543\%$ **[Verified A4]**.
(iii) $C_3=\sup_N\Lambda_N$, so $C_3\le-e_{\rm UEG}$ iff every $\Lambda_N\le-e_{\rm UEG}$. Strict monotonicity [R26] gives $\Lambda_N<C_3$ for each $N$, so $C_3$ is not attained. Monotonicity also gives the threshold statement. Attainment and compact support are [R26, Thm 1.1]. $\square$

**Remark (superseded corollary).** (i) with [P26] alone already gives $e_{\rm Jel}=e_{\rm UEG}\ge-C_0+\delta>-C_0$. So the Lieb–Narnhofer ion-sphere value is not the Jellium energy. [PC687] gives the much stronger $e_{\rm Jel}>-1.4481061$. I state this only for completeness and claim nothing for it.

**Proposition A.4 (certification window).** Let $(\rho,P)$ be an explicit $N$-particle trial state with ratio $R(\rho,P):=-(\langle\sum|x_j-x_k|^{-1}\rangle_P-D(\rho))/\int\rho^{4/3}$. Then:
(a) $R(\rho,P)\le C_0-\delta$ always.
(b) If $R(\rho,P)>W=1.44810608529710981$, then $C_3>-e_{\rm UEG}$. The question is then answered negatively, unconditionally.
(c) If $R(\rho,P)\le W$, then the state alone proves nothing about strictness. It proves $C_3>-e_{\rm UEG}$ only together with a new rigorous lower bound $e_{\rm UEG}>-R(\rho,P)$, for example the bcc crystallization conjecture $e_{\rm Jel}=\zeta_{\rm BCC}(1)$ when $R>1.44423$.
(d) The window $(W,C_0-\delta]$ has width $<0.002687$. It starts at $0.268\%$ above the bcc value **[Verified A8]**. The best published finite trial, $1.4119$ at $N=60$ [SVG16], is $>0.0362$ below $W$ **[Verified A8]**.

*Proof.*
(a) $R\le\Lambda_N\le C_3\le C_0-\delta$ by [P26].
(b) $R\le C_3$ and $-e_{\rm UEG}<W<R$ by [PC687].
(c) Strictness needs $R>-e_{\rm UEG}$, that is $e_{\rm UEG}>-R$. For $R\le W$ this is not implied by any proven bound.
(d) Arithmetic. $\square$

**Consequence for the card's "possible first step".** Optimizing modulated droplets and comparing them with the bcc value $1.44423$ can only give a *conditional* answer, conditional on crystallization. An unconditional disproof by numerics needs a certified trial ratio above $1.44811$, which is $0.27\%$ above bcc. This is a precise, checkable target for future numerical work.

---

# Part II — The one-dimensional Riesz analogue

## 4. Setting

Let $d=1$ and $0<s<1$. For $\int\rho=N$:
$E_s(\rho)=\inf_P\langle\sum_{j<k}|x_j-x_k|^{-s}\rangle_P-D_s(\rho)$, with $D_s(\rho)=\tfrac12\iint|x-y|^{-s}\rho\rho$.
$\Lambda_N(s,1)=\sup -E_s(\rho)/\int\rho^{1+s}$ and $C_{\rm LO}(s,1)=\sup_N\Lambda_N(s,1)$. This is the $(s,d)=(s,1)$ case of [LLS18, (2.1)–(2.2)] and [R26, (1.6)–(1.8)].

**[Cited]** $e_{\rm UEG}(s,1)=e_{\rm Jel}(s,1)=\zeta(s)$ for $0<s<1$.
* Jellium: Lewin's review [Lew22], §IV.B: "$e(s)=\zeta(s)$ in dimension $d=1$ … The case $s\in(0,1)$ is handled by Leblé".
* UEG $=$ Jellium in $d=1$: Cotar–Petrache [CP19, Remark 1.6]: "$C_{\rm Jel}(s,1)=C_{\rm UEG}(s,1)$ for $0<s<1$".
* Also [Lew22]: "$e(0)=\zeta'(0)=-\log(2\pi)/2$".
* $\zeta(0)=-\tfrac12$ **[Verified C2]**.

So
$$-e_{\rm UEG}(s,1)=-\zeta(s)=\tfrac12+\tfrac s2\log(2\pi)+O(s^2).\tag{4.1}$$
The analogue of the card's question is: is $C_{\rm LO}(s,1)=-\zeta(s)$?

## 5. The Cauchy / rotating-$N$-gon states (Theorem B)

**Definition.** Let $\theta\sim{\rm Unif}[0,2\pi)$ and $x_j=\tan\big((\theta+2\pi j/N)/2\big)$ for $j=0,\dots,N-1$. Let $P_N^{\rm C}$ be the law of $(x_0,\dots,x_{N-1})$, symmetrized over permutations. Symmetrizing changes neither the cost nor the density.

**Lemma 1 [Proved here].** The one-body density of $P_N^{\rm C}$ is $\rho_N^{\rm C}(x)=N/(\pi(1+x^2))$.

*Proof.* $\theta+2\pi j/N$ is uniform mod $2\pi$. $\Pr[\tan(U/2)\le x]=\tfrac12+\tfrac1\pi\arctan x$. Differentiate, then sum over $j$. $\square$

**Lemma 2 [Proved here].** Let $D_s=D_s(\rho_N^{\rm C})$, $I_s=\int(\rho_N^{\rm C})^{1+s}$ and $V_s=\langle\sum_{j<k}|x_j-x_k|^{-s}\rangle_{P_N^{\rm C}}$. Then
$$D_s=\frac{N^2}{2}\,\frac{2^{-s}}{\cos(\pi s/2)},\qquad I_s=N^{1+s}\pi^{-\frac12-s}\frac{\Gamma(\frac12+s)}{\Gamma(1+s)},$$
$$V_s=\sum_{0\le j<k<N}\Big|\sin\tfrac{\pi(k-j)}N\Big|^{-s}\;\mathbb E_\theta\Big[\big|\cos\tfrac{\theta_j}2\cos\tfrac{\theta_k}2\big|^{s}\Big],\qquad \theta_j=\theta+\tfrac{2\pi j}N .$$

*Proof.*
* $D_s$: take $X,Y$ i.i.d. standard Cauchy. Then $X-Y\overset d=2X$. $\mathbb E|X|^{-s}=\tfrac2\pi\int_0^\infty t^{-s}(1+t^2)^{-1}dt=1/\cos(\pi s/2)$, by the Beta integral.
* $I_s$: $\int(1+x^2)^{-1-s}dx=B(\tfrac12,\tfrac12+s)$.
* $V_s$: use $\tan a-\tan b=\sin(a-b)/(\cos a\cos b)$. $\square$

**Theorem B [Proved here; bookkeeping Verified B2, B3].** $R_N^{\rm C}(s):=(D_s-V_s)/I_s$ is real-analytic for $|s|<\tfrac12$, and
$$R_N^{\rm C}(0)=\tfrac12,\qquad \frac{d}{ds}R_N^{\rm C}(0)=\tfrac12\log(2\pi)\qquad\text{for every }N\ge1 .$$
Consequently $\Lambda_N(s,1)\ge R_N^{\rm C}(s)=-e_{\rm UEG}(s,1)+O_N(s^2)$. Equivalently,
$$\liminf_{s\downarrow0}\frac{\Lambda_N(s,1)-(-e_{\rm UEG}(s,1))}{s}\ge0\qquad\text{for every }N .$$

*Proof.*
**Analyticity.** Each factor is analytic in $s$. For $V_s$: $|\cos|^{s}$ is integrable near its zeros for ${\rm Re}\,s>-1$. The two cosine factors vanish at different $\theta$ because $j\ne k$.

**Value at $s=0$.** $D_0=N^2/2$, $V_0=N(N-1)/2$, $I_0=N$, so $R=1/2$.

**Derivatives at $s=0$.**
* $D'(0)=-\tfrac{N^2}2\log2$, because $\tfrac d{ds}\sec(\pi s/2)|_0=0$.
* $I'(0)=N\big[\log N-\log\pi+\psi(\tfrac12)-\psi(1)\big]=N\log\frac N{4\pi}$. This uses $\psi(\tfrac12)-\psi(1)=-2\log2$.
* For $V'(0)$, use two facts:
  * $\mathbb E\log|\cos(U/2)|=\tfrac1\pi\int_0^\pi\log|\cos\phi|\,d\phi=-\log2$ (Euler).
  * $\prod_{m=1}^{N-1}2\sin(\pi m/N)=N$ **[Verified B3]**. Pairing $m\leftrightarrow N-m$ then gives $\prod_{j<k}\sin\frac{\pi(k-j)}N=(N2^{1-N})^{N/2}$.

  So $V'(0)=-\big[\tfrac N2\log N-\tfrac{N(N-1)}2\log2\big]-N(N-1)\log2=-\tfrac N2\log N-\tfrac{N(N-1)}2\log2$.

**Result.**
$$R'(0)=\frac{D'(0)-V'(0)-\frac12 I'(0)}{N}=\frac{-\frac N2\log2+\frac N2\log4\pi}{N}=\tfrac12\log2\pi .$$
The verifier repeats this computation exactly over formal logarithms, for $N\le400$ **[Verified B2]**.
The consequence follows because $(\rho_N^{\rm C},P_N^{\rm C})$ is admissible, so $-E_s(\rho_N^{\rm C})\ge D_s-V_s$, and from (4.1). $\square$

A second proof of $R'(0)$ through the circle picture is given after Theorem D.

## 6. The case $N=1$: two-sided first-order bounds (Theorem C)

**Theorem C [Proved here, using Lieb's sharp HLS theorem].** For $0<s<1$,
$$R_1^{\rm C}(s)=\frac{2^{-s}\pi^{1+s}\Gamma(1+s)}{2\cos(\pi s/2)\sqrt\pi\,\Gamma(\frac12+s)}\;\le\;\Lambda_1(s,1)\;\le\;U_1(s):=\frac12\,\pi^{s-\frac12}\frac{\Gamma(\frac{1-s}2)}{\Gamma(1-\frac s2)} .$$
Both sides equal $\tfrac12+\tfrac s2\log2\pi+O(s^2)$ **[Verified C5]**. Hence
$$\Lambda_1(s,1)=-e_{\rm UEG}(s,1)+O(s^2).$$

*Proof.*
**Lower bound.** This is Lemma 2 with $N=1$. There is no pair term.

**Upper bound.** For $N=1$, $-E_s(\rho)=D_s(\rho)=\tfrac12 I_s(\rho)$.
* Lieb's sharp HLS theorem, as stated in [Car24, Thm 1.1], gives $I_s(f)\le C_{s,1}\|f\|_p^2$. Here $p=2/(2-s)$, $C_{s,1}=I_s(h)/\|h\|_p^2$, and $h=(1+x^2)^{-1/p}=(1+x^2)^{-1+s/2}$.
* Hölder interpolation between $L^1$ and $L^{1+s}$ with $\theta=\tfrac{1+s}2$ gives $\|\rho\|_p^2\le\|\rho\|_1^{1-s}\int\rho^{1+s}=\int\rho^{1+s}$.
* Compute $C_{s,1}$ with $x=\tan u$, $y=\tan v$. Then $h(\tan u)=\cos^{2-s}u$, $dx=\sec^2u\,du$, and $|\tan u-\tan v|=|\sin(u-v)|/(\cos u\cos v)$. The integrand of $I_s(h)$ becomes exactly $|\sin(u-v)|^{-s}$. So $I_s(h)=\pi\int_0^\pi\sin^{-s}w\,dw=\pi^{3/2}\Gamma(\frac{1-s}2)/\Gamma(1-\frac s2)$. Also $\|h\|_p^2=(\int(1+x^2)^{-1})^{2/p}=\pi^{2-s}$.
* Hence $\Lambda_1\le\tfrac12C_{s,1}=U_1(s)$.

**First-order coefficients.**
* $\frac{d}{ds}\log R_1^{\rm C}|_0=-\log2+\log\pi+\psi(1)-\psi(\tfrac12)=\log2\pi$.
* $\frac d{ds}\log U_1|_0=\log\pi-\tfrac12\psi(\tfrac12)+\tfrac12\psi(1)=\log2\pi$.
* $R_1^{\rm C}(0)=U_1(0)=\tfrac12$. $\square$

**At $s=1/2$ [Verified C1, C3, C4].**
$$\pi^{3/2}/4=1.3920820\ldots\;<\;-\zeta(\tfrac12)=1.4603545\ldots\;<\;U_1(\tfrac12)=\frac{\Gamma(1/4)}{2\Gamma(3/4)}=1.4793375\ldots$$
So at $s=\tfrac12$ the rigorous $N=1$ sandwich *straddles* the uniform-gas value. Not even $N=1$ is decided rigorously by these tools. A discretized optimization (Section 8, non-rigorous) gives $\Lambda_1(\tfrac12,1)\approx1.407$, clearly below $1.4604$.

## 7. The logarithmic (first-order) problem

For $\int\rho=N$ and a symmetric $P$ with $\rho_P=\rho$, under the integrability needed for the integrals to be finite, define
$$c_N(\rho,P):=\frac1N\Big[\Big\langle\sum_{j<k}\log|x_j-x_k|\Big\rangle_P-\tfrac12\iint\log|x-y|\,\rho\rho-\tfrac12\int\rho\log\rho\Big].$$

**Lemma 3 (first-order expansion) [Proved here].** Assume $\rho\in L^{1+s_0}$, $\int\rho|\log\rho|<\infty$, $\iint|\log|x-y||\rho\rho<\infty$, and $\langle\sum_{j<k}(|x_j-x_k|^{-s_0}+|\log|x_j-x_k||)\rangle_P<\infty$ for some $s_0>0$. Let $R_s(\rho,P):=(D_s(\rho)-\langle\sum|x_j-x_k|^{-s}\rangle_P)/\int\rho^{1+s}$. Then
$$R_s(\rho,P)=\tfrac12+s\,c_N(\rho,P)+o(s)\qquad (s\downarrow0).$$

*Proof.* Use $\frac{d}{ds}|z|^{-s}|_{0}=-\log|z|$ and $\frac d{ds}\int\rho^{1+s}|_0=\int\rho\log\rho$. Dominated convergence applies on $[0,s_0/2]$ because $|z|^{-s}|\log|z||\le C(1+|z|^{-s_0})(1+|\log|z||)$. At $s=0$ the numerator is $N^2/2-N(N-1)/2=N/2$ and the denominator is $N$. Differentiate the quotient. $\square$

So $c_N$ is the first-order Lieb–Oxford functional. Its supremum describes $\Lambda_N(s,1)$ to first order. The uniform-gas first-order value is $\tfrac12\log 2\pi$ by (4.1). Cotar–Petrache [CP19, Remark 1.7] discuss exactly this logarithmic Lieb–Oxford problem. They note that the 1D next-order term can be characterized explicitly, and they expect $C_{\rm Jel}(\log,1)=C_{\rm UEG}(\log,1)$.

**Theorem D (Möbius invariance) [Proved here; identity Verified B1].** Let $\phi(x)=(\alpha x+\beta)/(\gamma x+\delta)$ with $\alpha\delta-\beta\gamma=1$. Let $\phi$ act on $P$ coordinatewise. Then $c_N(\phi_\#\rho,\phi_\#P)=c_N(\rho,P)$ whenever both sides are finite.

*Proof.* There is the exact identity $(\phi(a)-\phi(b))^2=(a-b)^2\phi'(a)\phi'(b)$ **[Verified B1]**. So $\log|\phi(a)-\phi(b)|=\log|a-b|+\tfrac12\log\phi'(a)+\tfrac12\log\phi'(b)$. Let $L=\int\rho\log\phi'$. The three terms of $Nc_N$ change as follows:
* the pair term changes by $\tfrac{N-1}2L$, because each $x_j$ is in $N-1$ pairs;
* the double integral term changes by $-\tfrac12\cdot NL$;
* the entropy term changes by $+\tfrac12L$, because $\int(\phi_\#\rho)\log(\phi_\#\rho)=\int\rho\log\rho-L$.

The total change is $\big(\tfrac{N-1}2-\tfrac N2+\tfrac12\big)L=0$ **[Verified B1′]**. $\square$

The ratio $R_s$ for $s>0$ is invariant only under affine maps. The full Möbius symmetry is a property of the first-order problem.

**Circle picture.** The Cayley map $\kappa(\theta)=\tan(\theta/2)$ satisfies $|\kappa(a)-\kappa(b)|=|e^{ia}-e^{ib}|\sqrt{\kappa'(a)\kappa'(b)}$. This is the same structure as in Theorem D. The same bookkeeping gives, for $\mu$ on $\mathbb R/2\pi\mathbb Z$ with $\rho=\kappa_\#\mu$ and $P=\kappa_\#\tilde P$:
$$N\,c_N(\rho,P)=\tilde F(\mu,\tilde P):=\Big\langle\sum_{j<k}\log|e^{i\theta_j}-e^{i\theta_k}|\Big\rangle_{\tilde P}-\tfrac12\iint\log|e^{i\theta}-e^{i\varphi}|\,\mu\mu-\tfrac12\int\mu\log\mu .\tag{7.1}$$
**Second proof of Theorem B's first-order identity.** For $\mu\equiv N/2\pi$ and the rotating regular $N$-gon:
* $\sum_{j<k}\log|z_j-z_k|=\tfrac N2\log N$ **[Verified B3]**;
* $\iint\log|e^{i\theta}-e^{i\varphi}|\,d\theta\,d\varphi=0$ (Jensen's formula);
* $\tfrac12\int\mu\log\mu=\tfrac N2\log\frac N{2\pi}$.

So $\tilde F=\tfrac N2\log2\pi$, and $c_N=\tfrac12\log 2\pi$.

**Theorem E (second variation for the cyclic plan) [Proved here; algebra Verified B4–B6].** Let $\Theta:\mathbb R\to\mathbb R$ be $C^2$, with $\Theta'>0$ and $\Theta(u+N)=\Theta(u)+2\pi$. Let $\mu_\Theta$ be the image of Lebesgue measure on $[0,N)$ under $\Theta$ mod $2\pi$. Let $\tilde P_\Theta$ be the cyclic plan $t\sim{\rm Unif}[0,1)$, $\theta_j=\Theta(t+j)$. This is the 1D "Seidl map" written on the circle. Write $\ell(x)=\log|2\sin(x/2)|$. Then
$$\mathcal F(\Theta):=\tilde F(\mu_\Theta,\tilde P_\Theta)=\tfrac12\!\int_0^N\!\sum_{m=1}^{N-1}\ell(\Theta(u{+}m)-\Theta(u))\,du-\tfrac12\!\iint_{[0,N]^2}\!\ell(\Theta(u)-\Theta(v))\,du\,dv+\tfrac12\!\int_0^N\!\log\Theta'(u)\,du .$$
Let $\Theta_\varepsilon(u)=\omega u+\varepsilon\varphi(u)$, with $\omega=2\pi/N$, $\varphi$ $N$-periodic and $C^2$, and $\varphi=a_0+\sum_{k\ge1}(a_k\cos k\omega u+b_k\sin k\omega u)$. Then
$$\mathcal F(\Theta_\varepsilon)=\tfrac N2\log2\pi+\varepsilon^2\sum_{k\ge1}H_N(k)\,(a_k^2+b_k^2)+O(\varepsilon^3),\qquad H_N(k)=\frac N8\big[k(N-k)-r(N-r)\big],\ r=k\bmod N .$$
$H_N(k)=0$ for $1\le k\le N$, and $H_N(k)<0$ for $k>N$.

*Proof.*
**Formula for $\mathcal F$.** Sum over $j\ne k$ with $k-j\equiv m$, and use that $\ell$ is even and $2\pi$-periodic. This gives the first term. The change of variables $\theta=\Theta(u)$ (so $\mu\,d\theta=du$, $\log\mu=-\log\Theta'$) gives the other two.

**First variation.** It vanishes. Each term integrates either a difference $\varphi(u+m)-\varphi(u)$, or an antisymmetric kernel, or $\varphi'$, over a period.

**Diagonal form.** The quadratic form commutes with translations in $u$. It is also invariant under $\Theta(u)\mapsto-\Theta(-u)$. So it is diagonal in the real Fourier basis, and $\cos$ and $\sin$ of the same $k$ have the same eigenvalue. Take $\varphi=\cos k\omega u$. Then $\frac1N\int_0^N(\varphi(u+r)-\varphi(u))^2du=1-\cos k\omega r$. Use $\ell''(x)=-\frac1{4\sin^2(x/2)}$.

* *Pair term:* $\tfrac12\cdot\tfrac12\sum_m\ell''(\omega m)\,N(1-\cos k\omega m)=-\frac N8\sum_{m=1}^{N-1}\frac{1-\cos(2\pi km/N)}{1-\cos(2\pi m/N)}=-\frac N8\,r(N-r)$ **[Verified B4]**. The last step uses Fejér's identity **[Verified B5]** and $\sum_{m=1}^{N-1}\cos(2\pi jm/N)=N[N|j]-1$ **[Verified B4]**.
* *Double integral:* $-\tfrac12\cdot\tfrac12\cdot\frac N\omega\int_0^{2\pi}\ell''(x)(1-\cos kx)\,dx=-\frac14\cdot\frac N\omega\cdot(-\pi k)=+\frac{N^2k}8$, because $\int_0^{2\pi}\frac{1-\cos kx}{4\sin^2(x/2)}dx=\pi k$ **[Verified B5]**. The second-order Taylor remainder is justified as follows. $|\varphi(u)-\varphi(v)|^2\le\|\varphi'\|_\infty^2|u-v|^2$ cancels the $|u-v|^{-2}$ singularity of $\ell''$. Also $\ell(\Theta_\varepsilon(u)-\Theta_\varepsilon(v))-\ell(\omega(u-v))$ is a smooth function of $\varepsilon$, uniformly in $(u,v)$, for small $\varepsilon$.
* *Entropy:* $\tfrac12\int\log(\omega+\varepsilon\varphi')$ gives $-\frac{\varepsilon^2}{4\omega^2}\int_0^N\varphi'^2=-\frac{Nk^2}8\varepsilon^2$.

**Sign.** The sum is $\frac N8[-r(N-r)+Nk-k^2]=H_N(k)$. For $k\le N$, $r(N-r)=k(N-k)$ (with $r=0$ at $k=N$), so $H=0$. For $k=qN+r>N$, $k(N-k)<0\le r(N-r)$, so $H<0$ **[Verified B6]**. $\square$

**Interpretation.**
* Mode $k=1$ is the infinitesimal Möbius action $\theta\mapsto\theta+\varepsilon(a+b\cos\theta+c\sin\theta)$. It is an exact symmetry by Theorem D.
* Modes $2\le k\le N$ are flat at second order but are not symmetries. Numerically $\mathcal F$ drops quartically along them (Section 8).
* So the uniform/Cauchy state is a degenerate critical point. This degeneracy grows with $N$.

**Conjecture F (sharp 1D logarithmic Lieb–Oxford inequality).** For all $N\ge1$ and all admissible $(\rho,P)$, $c_N(\rho,P)\le\tfrac12\log(2\pi)$. Equality holds only for affine images of $(\rho_N^{\rm C},P_N^{\rm C})$.

Status:
* **$N=1$:** true. This is the sharp one-dimensional logarithmic HLS inequality $\int f\log f+\iint f(x)\log|x-y|f(y)\ge-\log(2\pi)$ for probability densities. It is proved in Carlen–Loss (1992) and Beckner (1993), as reported in [Car24, §7]. The constant is fixed by the Cauchy optimizer: $\int h\log h=-\log4\pi$ and $\iint h\log|x-y|h=\log2$.
* **$N\ge2$:** open. The evidence is Theorem E (the Cauchy state is a critical point with nonpositive Hessian), the exact equality at every $N$ (Theorem B), and the numerics of Section 8.
* By the 1D well-ordering theorem ([DGN15, Thm 3.7], proved there for the $1/|x|$ cost), one expects the cyclic plan to be optimal for $-\log$ too. I did not verify this for the $-\log$ cost. Conjecture F is stated for all plans.

**If Conjecture F holds**, then in the 1D logarithmic limit the uniform gas saturates the Lieb–Oxford bound, and every $N$ saturates it too, at first order. Then Rosenzweig's strict monotonicity $\Lambda_N<\Lambda_{N+1}$ at $s>0$ is an $O(s^2)$ effect. A heuristic perturbation argument (not proved) then predicts $\Lambda_N(s,1)=\tfrac12+\tfrac s2\log2\pi-\kappa_N^{\rm C}s^2+o(s^2)$, where $-\kappa_N^{\rm C}$ is the second-order coefficient of the Cauchy family. Shape optimization at order $s$ changes the value only at order $o(s^2)$, because the first-order maximizer set is the Cauchy orbit and the gain is $O(s^{7/3})$ along the quartic directions. Section 8 gives $\kappa_N^{\rm C}>0$ numerically. That would give $\Lambda_N(s,1)<-\zeta(s)$ for small $s$ at each fixed $N$, consistent with saturation.

## 8. Numerical evidence [Numerics, not rigorous]

Method: mpmath (25 digits) adaptive quadrature of the exact formulas in Lemma 2, with breakpoints at the zeros of the cosines. This is not part of `verify_all.py`.

$R_N^{\rm C}(s)+\zeta(s)$ (negative means below the uniform gas):

| $s\backslash N$ | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 20 | 40 |
|---|---|---|---|---|---|---|---|---|---|
| 0.05 | −8.71e−4 | −4.37e−4 | −2.87e−4 | −2.12e−4 | −1.38e−4 | −1.01e−4 | −6.51e−5 | −3.74e−5 | −1.75e−5 |
| 0.2 | −1.25e−2 | −5.35e−3 | −3.18e−3 | −2.19e−3 | −1.28e−3 | −8.69e−4 | −5.02e−4 | −2.50e−4 | −9.63e−5 |
| 0.5 | −6.83e−2 | −2.26e−2 | −1.15e−2 | −7.02e−3 | −3.48e−3 | −2.10e−3 | −1.02e−3 | −4.08e−4 | −1.16e−4 |

The ratio grows with $N$ and approaches $-\zeta(s)$ from below. The $N=1$ entry at $s=\tfrac12$ is certified in **[Verified C3]**.

For comparison, the uniform interval with the floating lattice at $s=\tfrac12$ gives ratios that increase in $N$ and stay below $-\zeta(\tfrac12)$ for $N\le64$ **[Verified C6]**, with $R(64)=1.45727$. The Cauchy shape converges much faster than the uniform interval (at $N=40$: $-1.2\times10^{-4}$ against about $-3\times10^{-3}$).

Direct shape optimization (piecewise-constant density with 30 equal-mass bins per particle, symmetric, cyclic plan, L-BFGS) at $s=\tfrac12$ gives $\Lambda_1\gtrsim1.4069$ and $\Lambda_2\gtrsim1.4409$, both below $1.4604$.

Conjecture F tests on the circle functional $\mathcal F$, with 40 random smooth perturbations per $N$ (Fourier modes up to $2N+2$, amplitudes up to 0.6):

| $N$ | max of $\mathcal F-\frac N2\log2\pi$ | median |
|---|---|---|
| 1 | −1.7e−7 | −3.7e−3 |
| 2 | −7.4e−9 | −3.0e−3 |
| 3 | −2.2e−13 | −7.6e−3 |
| 4 | +4.4e−16 (round-off) | −1.9e−4 |

Mode-by-mode check of Theorem E (amplitude $a$ in mode $k$, halving $a$):
* For $k>N$ the deficit scales as $a^2$, with coefficient matching $H_N(k)$. For example $N=2,k=4$: predicted $-2$, measured $-2.04$. $N=3,k=4$: predicted $-2.25$, measured $-2.30$.
* For $2\le k\le N$ it scales as $a^4$ (ratio ≈16–20 per halving).

## 9. Open gaps (explicit)

1. **The card's 3D question is not settled.** Part I is an enclosure plus a certification window. It depends on the 2026 preprint [P26] (or the community refinement [PC9691]) for the strict upper bound, on [R26] for the attainment statements, and on the community certificate [PC687] for $W$.
2. **The bcc value** in A2 uses Pálsson's 4-significant-digit excess $4.071\times10^{-3}$. The literature value $\simeq1.4442$ in [LLS19] is consistent with it.
3. **Part II is an analogue** ($d=1$, small $s$). It is not the 3D Coulomb case. The Möbius structure is specific to the logarithmic (first-order) limit. For $s>0$ the Riesz kernel is not conformally invariant with the $\rho^{1+s/d}$ weight.
4. **Conjecture F for $N\ge2$ is unproved.** So is the heuristic second-order statement in §7.
5. Section 8 is floating-point evidence only.

## 10. Sources (statements checked in the source text on 2026-12-31)

* [LLS18] M. Lewin, E. H. Lieb, R. Seiringer, *Statistical Mechanics of the Uniform Electron Gas*, J. Éc. polytech. Math. 5 (2018) 79–116, arXiv:1705.10676 — Thm 2.6, (2.3), Thm 2.7, Thm 4.1.
* [LLS19] M. Lewin, E. H. Lieb, R. Seiringer, *Floating Wigner crystal with no boundary charge fluctuations*, Phys. Rev. B 100, 035127 (2019), arXiv:1905.09138 — Thm 1, eq. (10).
* [P26] G. K. Pálsson, *The Lieb–Oxford Constant Lies Below the Ion-Sphere Value*, arXiv:2612.12980v1 (2026) — eq. (2), $\delta>4.83597\times10^{-23}$; bcc excess $4.071\times10^{-3}/r_s$; 1.44423; 1.9644/1.9554.
* [R26] M. Rosenzweig, *Fixed-particle-number optimizers for the Lieb–Oxford inequality*, arXiv:2608.17155v1 — Thm 1.1.
* [DML26] S. Di Marino, R. Lelotte, arXiv:2607.11440 — compact support.
* [PC687] https://github.com/OpenRSI-Foundation/physics-commons/issues/687 (review: issue #2721) — $e_{\rm UEG}>-1.44810608529710981$.
* [PC9691] https://github.com/OpenRSI-Foundation/physics-commons/issues/9691 — $C_{\rm LO}\le C_0-3.539\times10^{-17}$.
* Related accepted community work checked for overlap with Part II (none found): issues #3845 (PC-9149, small-$s$ asymptotics $C_{\rm LO}(s,d)=1+O_d(s)$ for $d\ge2$, ordered-pair convention), #14603 (PC-1612, second variation of the 1D UEG at fixed $s>0$ under periodic modulation), #11093 (PC-1611, regularity of 1D Riesz optimizers).
* [SVG16] M. Seidl, S. Vuckovic, P. Gori-Giorgi, *Challenging the Lieb–Oxford bound in a systematic way*, Mol. Phys. 114 (2016) 1076, arXiv:1508.01715 — eq. (63)–(64): $1.4119\le C_3$; "a uniform density profile is not the most challenging for the bound" for $N\le60$.
* [LLS22] M. Lewin, E. H. Lieb, R. Seiringer, Lett. Math. Phys. 112:92 (2022), arXiv:2203.12473 — $C_{\rm LO}\le1.58$ (superseded by [P26]).
* [CP19] C. Cotar, M. Petrache, arXiv:1707.07664v5 — Remarks 1.6, 1.7.
* [Lew22] M. Lewin, *Coulomb and Riesz gases: The known and the unknown*, arXiv:2202.09240 — §IV.B: $e(s)=\zeta(s)$ in $d=1$ (Leblé for $s\in(0,1)$); $e(0)=\zeta'(0)=-\log(2\pi)/2$.
* [Car24] E. A. Carlen, arXiv:2312.00614v3 — Thm 1.1 (Lieb's sharp HLS with optimizer $(1+|x|^2)^{-d/p}$); §7: the sharp 1D log-HLS is proved in Carlen–Loss [13, Thm 1].
* [DGN15] S. Di Marino, A. Gerolin, L. Nenna, arXiv:1506.04565 — Thm 3.7 (1D cyclic optimal map, Coulomb cost).
* [DLMF] NIST DLMF §5.11(ii): for real $z>0$ the Stirling remainder is bounded by the first neglected term (used in the verifier for $\Gamma$).
