# Proofs, numerics and literature audit for OP-0083

Status: the proofs below are new to my knowledge and have not been peer reviewed. Numerical statements are marked.

## 0. Notation

- $\Delta=\lbrace\mu\in\mathbb R^d:\mu_i\ge0,\ \sum_i\mu_i\le1\rbrace$.
- $B=(-1,1)^d$ is the window in units of $\delta$. An alarm is required for $\theta/\delta\notin B$ (each $\theta_i$ is taken in $(-\pi,\pi]$).
- $X=N\delta$.
- $\kappa_d^-$ and $\kappa_d^+$ are the lower and upper limits of $-X^{-1}\ln\varepsilon_d(N,X/N)$, first $N\to\infty$, then $X\to\infty$. Theorem 1 bounds $\kappa_d^+$. Theorem 2 bounds $\kappa_d^-$. If the two bounds meet, the limit exists.

**Lemma 0 (form of the amplitudes).** For every strategy with $N$ uses of $U_\theta$, there are vectors $v_n$ with

```math
P(\mathrm{silent}\mid\theta)=\Vert G(\theta)\Vert^2,\qquad G(\theta)=\sum_{n\in\mathbb Z_{\ge0}^d,\ \sum n_i\le N}v_n\thinspace e^{in\cdot\theta}.
```

*Proof.* Purify the control operations and the measurement. The final state is a product of $N$ factors $U_\theta\otimes 1$ and fixed operators, applied to a fixed state. Each factor contributes $1$ or one $e^{i\theta_i}$. Project on the "silent" subspace. $\square$

## 1. Upper bound on $\kappa_d$ from a curve

**Theorem 1.** Take distinct angles $\tau_1,\dots,\tau_J\in[0,\pi)$ and vectors $a_j\in\mathbb R^d$ with $\sum_ja_j=0$. Define

```math
x(t)=\sum_{j}a_j\cot(t-\tau_j).
```

Suppose $x(t)\notin B$ for every real $t$ that is not a pole. Then

```math
\kappa_d^+\le2C,\qquad C=\sum_j\max\bigl(0,\max_i a_{j,i}\bigr).
```

*Proof.*

1. Put $\zeta=e^{2it}$. Then $\cot(t-\tau)=i\frac{\zeta e^{-2i\tau}+1}{\zeta e^{-2i\tau}-1}$. This is holomorphic in the open unit disc. It is real on the circle, it equals $-i$ at $\zeta=0$, and its imaginary part is $-P_\tau(\zeta)$. Here $P_\tau>0$ is the Poisson kernel with pole at $e^{2i\tau}$, and $P_\tau(0)=1$.
2. So $x$ is a holomorphic map of the disc into $\mathbb C^d$, and $x(\zeta=0)=-i\sum_ja_j=0$.
3. Put $\theta=\delta x(\zeta)$. For $n=N\mu$ with $\mu\in\Delta$,

```math
\bigl|e^{in\cdot\theta}\bigr|=e^{-X\mu\cdot\mathrm{Im}\thinspace x}=\exp\Bigl(X\sum_j(\mu\cdot a_j)P_{\tau_j}\Bigr)\le\exp\Bigl(X\sum_jh_jP_{\tau_j}\Bigr),\qquad h_j=\max\bigl(0,\max_ia_{j,i}\bigr).
```

4. Therefore $w(\zeta)=\ln\Vert G(\delta x(\zeta))\Vert^2-2X\sum_jh_jP_{\tau_j}(\zeta)$ is subharmonic and bounded above. ($\ln\Vert G\Vert^2$ is subharmonic because $G$ is a holomorphic vector.)
5. On the circle, away from the finitely many poles, $P_{\tau_j}=0$. There $\Vert G\Vert^2$ is a probability, so $w\le0$. Where $\theta=\delta x(t)$ lies outside the window modulo $2\pi$, $w\le\ln\varepsilon$.
6. $x(t)\notin B$ always. So $\theta$ can enter the window only near a nonzero multiple of $2\pi$. This needs some $|x_i|\ge2\pi/\delta-1$, which happens on a set of $t$ of measure $\eta=O(\delta)$.
7. The maximum principle (bounded above, finitely many exceptional boundary points) gives

```math
\ln\tfrac12-2XC\le\ln P(\mathrm{silent}\mid0)-2XC=w(0)\le(1-\eta)\ln\varepsilon .
```

8. For fixed $X$ and $N\to\infty$, $\delta\to0$ and $\eta\to0$. So $\liminf_N\varepsilon\ge\tfrac12e^{-2CX}$. $\square$

**The regular curve.** Let $c>0$. Take poles at $i\pi/d$ with vectors $-c\thinspace e_i$ ($i=0,\dots,d-1$, where $e_i$ is a unit vector), and poles at $(k+\tfrac12)\pi/d$ with vectors $(c/d)(1,\dots,1)$ ($k=0,\dots,d-1$). The vectors sum to zero and $C=c$. The identity $\sum_k\cot(s+k\pi/d)=d\cot(ds)$ gives

```math
x_i(t)=-c\bigl[\tan(dt)+\cot(t-i\pi/d)\bigr].
```

For a given $t$ choose $i$ with $u=t-i\pi/d\in[-\pi/2d,\pi/2d]$ (cyclically). Then $\tan(dt)=\tan(du)$. For $0<u<\pi/2d$ both terms are positive, and the expression is odd in $u$. So $|x_i(t)|\ge cL_d$ with

```math
L_d=\min_{0<u<\pi/2d}\bigl[\tan(du)+\cot u\bigr].
```

Choose $c=1/L_d$. The curve avoids $B$, and Theorem 1 gives

```math
\kappa_d^+\le\frac2{L_d}.
```

Values: $L_1=2$, $L_2=\varphi^{5/2}$ (Section 3), $L_3\approx4.442505$, $2/L_3\approx0.450196$.

Also $L_d\ge\cot(\pi/2d)$. So $d\thinspace\kappa_d^+\le2d\tan(\pi/2d)\to\pi$.

## 2. Lower bound on $\kappa_d$ from an ellipsoid

**Theorem 2.** Let $A$ be a positive definite real $d\times d$ matrix and $m\in\mathbb R^d$ with

```math
m_i\ge\sqrt{A_{ii}}\quad(\mathrm{all}\ i),\qquad\sum_im_i+\sqrt{\mathbf 1^{T}A\mathbf 1}\le1 .
```

Let $s=\min_i1/(A^{-1})_{ii}$. Then $\kappa_d^-\ge2\sqrt s$.

*Proof.*

1. Let $Q(z)=z^TAz$ and $f(z)=e^{iYm\cdot z}\cos\bigl(Y\sqrt{Q(z)-s}\bigr)$ with $Y>0$. The cosine is even, so $f$ is entire.
2. The minimum of $Q$ on the plane $x_i=\pm1$ is $1/(A^{-1})_{ii}$, and $Q$ grows along rays. So $Q\ge s$ outside $B$, and $|f|\le1$ there. At zero, $f(0)=\cosh(Y\sqrt s)$. For real $x$, $|f(x)|\le\cosh(Y\sqrt{(s-Q(x))_+})$.
3. *Spectrum.* Let $z=u+iv$, and let $|\cdot|$ be the norm $\sqrt{Q}$ on real vectors. With $w^2=Q(z)-s$, $|\mathrm{Im}\thinspace w|^2=(|w^2|-\mathrm{Re}\thinspace w^2)/2$. Since $|Q(z)|\le|u|^2+|v|^2$ and $\mathrm{Re}\thinspace Q(z)=|u|^2-|v|^2$, we get $|\mathrm{Im}\thinspace w|^2\le|v|^2+s$. So $|f(z)|\le C\exp\bigl(Y(-m\cdot v+\sqrt{v^TAv})\bigr)$. By the Paley–Wiener–Schwartz theorem, the Fourier transform of $f$ is supported in $YE$, where $E=m+\lbrace\xi:\xi^TA^{-1}\xi\le1\rbrace$. The conditions on $m$ and $A$ say exactly that $E\subset\Delta$.
4. *Localize.* Let $h(z)=\prod_ie^{iz_i/2}\bigl[\sin(z_i/4)/(z_i/4)\bigr]^2$. Its spectrum is in $[0,1]^d\subset d\Delta$. It decays like $\prod_i(1+|x_i|)^{-2}$ and $|h|\le1$, $h(0)=1$. Let $F=fh$ and choose $Y=X-d$. Then $F$ has spectrum in $X\Delta$ and $F\in L^1\cap L^2$.
5. *Continuum test.* Use $F/\Vert F\Vert$ as the error amplitude: measure all phases, and stay silent if every estimate is at most $r\delta$ in size, with $0<r<1$ fixed. As $Y\to\infty$, $\int|F|^2\ge c_dY^{-d}e^{2Y\sqrt s}$, because $f$ stays above a constant times $e^{Y\sqrt s}$ in a ball of radius of order $1/Y$.
   - For $\theta=0$, the mass of $|F|^2$ outside $|x|_\infty\le r$ is at most a constant times $e^{2Y\sqrt{s-\rho r^2}}$, where $\rho>0$ is the smallest value of $Q$ on $|x|_\infty=1$. So $P(\mathrm{silent}\mid0)\to1$.
   - For $\theta/\delta\notin B$, only points with $|x|_\infty\ge1-r$ contribute. There $Q\ge s(1-r)^2$, so $|f|\le\cosh(Y\sqrt{2rs})$. The miss probability is at most $C_dY^{d}e^{2Y\sqrt{2rs}-2Y\sqrt s}$.
6. *Finite $N$.* Let $\psi$ be the inverse Fourier transform of $F$, rescaled to $\Delta$. It is continuous and supported in $\Delta$. Prepare $\sum_n\psi(n/N)\vert n\rangle$ (normalized) and use the covariant phase measurement. By Poisson summation the error amplitude is $\sum_{k\in\mathbb Z^d}F(y+2\pi k/\delta)$ in units of $\delta$. The decay of $h$ makes the terms with $k\ne0$ vanish uniformly as $N\to\infty$. So the probabilities at finite $N$ converge to the continuum values, uniformly in $\theta$.
7. Therefore $\kappa_d^-\ge2\sqrt s-2\sqrt{2rs}$ for every $r>0$. Let $r\to0$. $\square$

**Symmetric choice.** Take $A=q^2[(1-\beta)I+\beta\mathbf 1\mathbf 1^T]$ and $m=q\mathbf 1$ with $-1/(d-1)<\beta<1$. Put $v=1+(d-1)\beta$. The conditions become $dq+q\sqrt{dv}\le1$, and

```math
s=q^2\thinspace\frac{(1-\beta)v}{1+(d-2)\beta},\qquad\kappa_d^-\ge\frac{2}{d+\sqrt{dv}}\sqrt{\frac{(1-\beta)v}{1+(d-2)\beta}} .
```

- $\beta=0$ gives $\kappa_d^-\ge2/(d+\sqrt d)$. So $\liminf_dd\thinspace\kappa_d\ge2$.
- The best $\beta$ is close to $-0.1695$ for $d=3$, $-0.1337$ for $d=4$, $-1/9$ for $d=5$ and $-0.0619$ for $d=10$. The rates are $0.43772$, $0.34706$, $0.28868$ and $0.15948$.
- For $d=1$, $A=\tfrac14$ and $m=\tfrac12$ give $\kappa_1^-\ge1$. With $L_1=2$, $\kappa_1=1$.

**Separate probes.** Give $N/d$ photons to each phase and sound the alarm if any single test does. If only phase $i$ has moved, the other tests are silent with probability at least $\tfrac12$. So the miss probability is governed by one test, and its rate in $X$ is at most $\kappa_1/d=1/d$. Theorem 2 with $d=1$ reaches it.

## 3. Two phases: the bounds meet

**Corollary.** $\kappa_2=2\varphi^{-5/2}$ with $\varphi=(1+\sqrt5)/2$.

- *Lower bound.* Take $q=1/(2\varphi)$ and $\beta=-\varphi^{-3}$. Then $2q+q\sqrt{2(1+\beta)}=1$, and $s=q^2(1-\beta^2)=\varphi^{-5}$.
- *Upper bound.* With $T=\tan u$, $\tan2u+\cot u=\frac{1+T^2}{T(1-T^2)}$. The minimum on $0<T<1$ is at $T^2=\sqrt5-2$. The squared value there is $\varphi^5$. So $L_2=\varphi^{5/2}$.

The program checks both statements in exact arithmetic in $\mathbb Q(\sqrt5)$.

## 4. The estimation version

Here the $d$ phases are unknown and uniformly random. The strategy returns estimates. It fails if any error exceeds $\delta$ (modulo $2\pi$).

**The optimum is an eigenvalue.** By Lemma 0, the probability density of an estimate $\hat\theta$ is a sum of terms $|g(\theta)|^2$, where $g$ has frequencies $n\ge0$, $\sum n_i\le N$. For each term, the fraction of its mass outside the box around $\hat\theta$ is at least the smallest eigenvalue $\lambda$ of

```math
M_{nm}=\delta_{nm}-\prod_{i=1}^d\frac{\sin\bigl((n_i-m_i)\delta\bigr)}{\pi(n_i-m_i)} .
```

The eigenvector used as the probe state, with the covariant measurement, reaches $\lambda$. So the smallest failure probability is exactly $\lambda_d(N,\delta)$, also with adaptive control and ancillas.

**Relation to the alarm problem (sketch, not used in any proof).** Multiply the amplitudes of a good alarm test by the function $h$ of Section 2. One component then gives a probe for estimation. Its failure probability is at most a power of $X$ times $\varepsilon_d$. So the estimation rate is at least the alarm rate. In the computed cases the optimal estimation amplitude for $d=3$ peaks at zero error (checked on a grid for $\delta=1$, $N=24,\dots,42$). This suggests that both rates are equal. I do not prove it.

## 5. Numerical method

All in floating point. No certified error bars.

1. I computed $\lambda_d(N,\delta)$ in the permutation-symmetric sector, for $\delta=1$ with $N=30,36,42$, and for $\delta=0.75$ with $N=40,48,56$. In both cases $N\delta=30,36,42$.
2. I fitted $-\ln\lambda=\kappa X+\alpha\ln X+\mathrm{const}$ to the three points.
3. I removed the leading $\delta^2$ correction: $(16\kappa_{0.75}-9\kappa_1)/7$.

| $d$ | $\delta=1$ | $\delta=0.75$ | extrapolated | $2/L_d$ |
|---|---|---|---|---|
| 2 | 0.62265 | 0.61386 | 0.60255 | 0.60057 |
| 3 | 0.46575 | 0.45937 | 0.45117 | 0.45020 |

**Search for better curves (Theorem 1).**

- For $d=2$ and $d=3$ I minimized $C$ numerically from random starts, with 2 to 6 poles for $d=2$ and 4, 5, 6, 8 and 10 poles for $d=3$. The best values were $2C=0.6006$ and $0.4508$. No run went below $2/L_d$. The search with 10 poles converged badly.
- I also fixed a regular grid of poles (16 for $d=2$, 24 for $d=3$), fixed which coordinate leaves the window at each $t$ as in the regular curve, and solved the linear program for the vectors. The constraint was sampled at finitely many $t$, so the values lie below the true optimum. With 256 samples per gap ($d=2$) and 192 ($d=3$) the results were $2C=0.60021$ and $0.44984$. They rise toward $0.60057$ and $0.45020$ as the sampling becomes finer. This suggests that the regular curve is optimal for that assignment and those poles.

## 6. Constructions that did not close the gap for $d=3$

On the regular curve let $y_0=-c\tan3t$ and $y_i=c\cot(t-i\pi/3)$. The matching function would be of the form $\sum_ke^{iXW_k(x)}$, where the $W_k(x)$ are the roots of a polynomial in $W$, with $y_0=W$ and $y_i=W-x_i$. All roots must be real for $x\notin B$. In units $c=1$ the curve satisfies $e_2=-3$, $y_0e_1=-3$, $y_0e_3=1$, where $e_k$ are the elementary symmetric polynomials of $y_1,y_2,y_3$. I tested two families numerically:

- the cubic $\alpha y_0(e_2+3)+\gamma(e_3+e_1/3)$. It has non-real roots near $x=(L_3,L_3,L_3)$ for every tested ratio $\alpha:\gamma$ (11 ratios with $\alpha,\gamma\ge0$);
- the quartic $y_0e_3+\mu y_0e_1+\nu e_2+3\mu+3\nu-1$. It has non-real roots outside the window for every tested $(\mu,\nu)$ (a $41\times41$ grid in $[-8,4]\times[-8,8]$ and a local search).

For $d=2$ the quadratic of this kind works and gives the ellipse. Higher degrees for $d=3$ are not excluded.

## 7. `--candidate` format

`python3 -I -B verify_proposal.py --candidate curve.json` checks a curve for Theorem 1 with exact arithmetic.

```json
{"poles": ["1", "-1"], "vectors": [["1/2", "1/2"], ["-1/2", "-1/2"]]}
```

- `poles`: distinct rational numbers $b_j=\cot\tau_j$, written as strings. A rotation of $t$ moves any pole away from $\tau=0$.
- `vectors`: rational vectors $a_j$, all of length $d$, none zero, with sum exactly zero.
- With $y=\cot t$, $\cot(t-\tau_j)=(1+b_jy)/(b_j-y)$. The program proves, for every real $y$, that some coordinate satisfies $|x_i|\ge1$. It uses Bernstein coefficients and subdivision.
- Leave a small margin. A curve that only touches the window at irrational points can be rejected after 40 subdivisions. Scaling all vectors by $1.0001$ avoids this.

Output for a valid curve: the proved bound $\kappa_d\le2C$ and a comparison with $2/L_d$. Exit code 1 means rejection. The example is the straight line for $d=2$. It gives $\kappa_2\le1$.

A lower bound cannot be submitted in this format. It needs a written proof.

## 8. Literature audit

| Source | Opened | What it contains | What it does not contain |
|---|---|---|---|
| Imai, Hayashi, *New J. Phys.* **11**, 043034 (2009), doi:10.1088/1367-2630/11/4/043034 | arXiv:0810.5602v1, Section V | One phase. Smallest tail probability from prolate spheroidal functions. Rate 2 when the spectrum is $[-1,1]$, which is rate 1 for a spectrum of length 1 | Several phases |
| Górecki, Demkowicz-Dobrzański, *Phys. Rev. Lett.* **128**, 040504 (2022), doi:10.1103/PhysRevLett.128.040504 | arXiv:2107.10863v3, main text; supplement searched by keyword | The same model. Total variance at least $1.89\thinspace p^3/N^2$, reachable $2p^3/N^2$ for many phases $p$, against $\pi^2p^3/N^2$ for separate probes | Tail exponents or missed-alarm rates |
| Humphreys et al., *Phys. Rev. Lett.* **111**, 070403 (2013), doi:10.1103/PhysRevLett.111.070403 | arXiv:1307.7653v1, abstract and introduction | Simultaneous estimation of several phases, quantum Fisher information | Tail exponents |
| Lárusson, Sigurdsson, *Ann. Polon. Math.* **86**, 177 (2005), doi:10.4064/ap86-2-8 | arXiv:math/0504471v3, introduction and Theorem 1 | The extremal function for polynomials bounded on an open set equals an infimum over analytic discs. This is the idea behind Theorem 1 here | Sets of real points, spectrum in a simplex, or this window. The theorem does not apply directly |

Bibliographic data for all four DOIs come from Crossref.

Also checked by abstract, not used as sources:

- arXiv:2203.09541 (*Phys. Rev. A* **106**, 012424): multiparameter Heisenberg limit for variances.
- arXiv:2505.06714: threshold detection for one phase with Gaussian light. The error measure is the mean-square error.

Web searches on 29 December 2026 combined several phases with: error exponent, tail probability, large deviation, missed detection, success probability in a window, prolate functions, simplex, extremal function. None returned a source with $\kappa_d$ for $d\ge2$. A search cannot prove that no such source exists.
