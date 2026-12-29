# OP-0083: structure theorems for the rate of missing a drift (partial result)

**Status: PARTIAL RESULT.** I do not determine $\kappa_d$ for any $d\ge3$. I neither prove nor disprove $\kappa_d=2/L_d$. The bounds $0.4377\le\kappa_3\le0.4502$ are unchanged.

What is proved here:

| | Statement | Meaning |
|---|---|---|
| **Theorem A** | The regular curve is optimal among all curves with its covering pattern, for every $d\ge2$. | A curve that disproves $\kappa_d=2/L_d$ must cover the window in a different pattern. |
| **Theorem B** | A strategy whose frequencies lie in a centrally symmetric set has rate at most $2/d$. This is below $2/L_d$ exactly for $d\ge15$. | Ellipsoid tests, and every test $e^{iNm\cdot\theta}\times$(real function), cannot prove the conjecture for $d\ge15$. |
| **Theorem C** | The limit that defines the rate exists when the false-alarm level tends to 0. | This settles the existence question for a slightly stronger form of the problem. |
| **Theorem D** | For that rate $\kappa^*_d$, $1/\kappa^*_d$ is sub-additive in $d$. So $\lim_d d\kappa^*_d$ exists, equals $\sup_d d\kappa^*_d$, and lies in $[2,\pi]$. | "Sharing gain" has a well-defined many-phase limit. |

The proofs have not been peer reviewed. `verify_all.py` (Python 3 standard library, about 30 s) checks the computational parts in exact rational or interval arithmetic. References "check n" point to its numbered sections. The program does not check the prose arguments.

**Contributors:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Setting

Notation is that of the proposal. $\Delta=\lbrace\mu\in\mathbb R^d:\mu_i\ge0,\sum\mu_i\le1\rbrace$, $B=(-1,1)^d$, $X=N\delta$, and

```math
L_d=\min_{0<u<\pi/2d}\,[\tan(du)+\cot u].
```

Three facts from the proposal are used.

- **(F0)** $P(\mathrm{silent}\mid\theta)=\Vert G(\theta)\Vert^2$, where $G(\theta)=\sum_n v_ne^{in\cdot\theta}$ and $n\in N\Delta\cap\mathbb Z^d$.
- **(F1)** Let $x(t)=\sum_ja_j\cot(t-\tau_j)$ have distinct $\tau_j\in[0,\pi)$ and $\sum_ja_j=0$. Suppose $x(t)\notin B$ for all real $t$ that are not poles. Then $\kappa_d^+\le2C$ with $C=\sum_jh(a_j)$ and $h(a)=\max(0,\max_ia_i)=\max_{\mu\in\Delta}a\cdot\mu$.
- **(F2)** The ellipsoid tests give $\kappa_d^-\ge2/(d+\sqrt d)$ and $\kappa_3^-\ge0.4377$. Their probability of silence at $\theta=0$ tends to 1 as $X\to\infty$.

The regular curve has $x_i(t)=-\frac1{L_d}[\tan(dt)+\cot(t-i\pi/d)]$ for $i=0,\dots,d-1$, and $C=1/L_d$.

## 1. Theorem A: the regular curve is optimal for its pattern

Put $t_i=i\pi/d$. All times are modulo $\pi$. The regular curve has the following **pattern (P)**. For each arm $i$ and each $t$ that is not a pole,

```math
x_i(t)\ge1\ \text{ for }t\in(t_i-\tfrac{\pi}{2d},t_i),\qquad x_i(t)\le-1\ \text{ for }t\in(t_i,t_i+\tfrac{\pi}{2d}).
```

These $2d$ intervals cover the circle. So every curve with pattern (P) avoids $B$.

**Theorem A.** Let $d\ge2$. Every curve as in (F1) with pattern (P) has $C\ge1/L_d$. The regular curve attains this value.

*Proof.*

**Step 1 (the point $u$).** The derivative of $\tan(d\theta)+\cot\theta$ is $d\sec^2d\theta-\csc^2\theta$. It increases from $-\infty$ to $+\infty$ on $(0,\pi/2d)$. So the minimiser $u$ is unique, and

```math
d\,\sin^2u=\cos^2(du).\tag{A1}
```

Write $s=\sin u$, $S=\sin du$, $c=\cos du$, $L=L_d$.

**Step 2 (dual vector).** Define, for $\tau\in\mathbb R$,

```math
\mu_i(\tau)=A\,\frac{\sin^2(\tau-t_i)}{\sin^2(\tau-t_i)-s^2},\qquad A=\frac{\cot u}{dL}=\frac1{d\,(1+\tan u\tan du)} .
```

The identity

```math
\sum_{i=0}^{d-1}\frac1{\sin^2(\theta-t_i)-s^2}=\frac{d\,\sin2du}{\sin2u\,(\sin^2d\theta-S^2)}\tag{A2}
```

follows from $\sin^2\theta-s^2=\frac12(\cos2u-\cos2\theta)$ and the partial-fraction expansion over the $d$ shifts. With (A2) and $dA(1+\tan u\tan du)=1$,

```math
1-\sum_i\mu_i(\tau)=-A\,K\,\frac{\cos^2d\tau}{\sin^2d\tau-S^2},\qquad K=d\tan u\tan du.\tag{A3}
```

**Step 3 (which poles are allowed).** Let $\tau$ be a pole with vector $a\ne0$. Pattern (P) restricts $a$.

1. If $\tau$ is inside one of the two open intervals of arm $i$, then $a_i=0$. Otherwise $x_i$ would take both signs near $\tau$, inside an interval where its sign is fixed.
2. If $\tau=t_i$, then $a_i\le0$, because $x_i\ge1$ on the left and $x_i\le-1$ on the right.
3. If $\tau=t_i+\pi/2d$, then $a_i\ge0$ and $a_{i+1}\ge0$, because $x_i\le-1$ on the left and $x_{i+1}\ge1$ on the right.

**Step 4 (key claim).** For every allowed pole, $a\cdot\mu(\tau)\le h(a)$. (If $a_i=0$, the product $a_i\mu_i$ is read as 0.)

Let $\theta=\tau-t_i$ with $|\theta|\le\pi/2d$. For $j\ne i$ the distance from $\tau$ to $t_j$ modulo $\pi$ is at least $\pi/2d>u$. So $\mu_j(\tau)>0$ for $j\ne i$.

*Case 3.* Here $\cos d\tau=0$, so $\sum_j\mu_j=1$ by (A3), and all $\mu_j>0$. Hence $\mu(\tau)\in\Delta$ and $a\cdot\mu\le h(a)$.

*Cases 1 and 2.* In case 1, $a_i=0$. In case 2, $\mu_i(t_i)=0$. So only the other arms contribute. It is enough to show $\sum_{j\ne i}\mu_j\le1$. By (A3),

```math
1-\sum_{j\ne i}\mu_j=A\left[\frac{\sin^2\theta}{\sin^2\theta-s^2}-K\frac{\cos^2d\theta}{\sin^2d\theta-S^2}\right]=\frac{A\,G(\theta)}{(\sin^2\theta-s^2)(\sin^2d\theta-S^2)},\tag{A4}
```

with $G=\sin^2\theta(\sin^2d\theta-S^2)-K\cos^2d\theta(\sin^2\theta-s^2)$. The two factors in the denominator always have the same sign for $|\theta|\le\pi/2d$. So the claim is $G\ge0$. By symmetry take $\theta>0$. Let

```math
X=\tan d\theta,\quad Y=\cot\theta,\quad X_0=\tan du,\quad Y_0=\cot u .
```

By (A1), $K=\frac{c^2}{s^2}\cdot\frac{X_0}{Y_0}$. Direct substitution gives

```math
G=\sin^2\theta\,\cos^2d\theta\;c^2\left[X^2+\frac{X_0}{Y_0}Y^2-X_0^2-X_0Y_0\right].\tag{A5}
```

With $r=X_0/Y_0$ there is the identity

```math
\Bigl(X^2+rY^2\Bigr)\Bigl(1+\frac1r\Bigr)-(X+Y)^2=\frac{(X-rY)^2}{r}\ge0.\tag{A6}
```

The definition of $u$ says $X+Y\ge X_0+Y_0$. So

```math
X^2+rY^2\ge(X+Y)^2\frac{X_0}{X_0+Y_0}\ge X_0(X_0+Y_0).
```

The bracket in (A5) is therefore non-negative, and $G\ge0$. The points $\theta=0,\,u,\,\pi/2d$ follow by continuity. This proves the claim.

**Step 5 (conclusion).** By Step 3, $x_i$ has no pole at $t_i\pm u$, so (P) gives

```math
2d\le\sum_i\bigl[x_i(t_i-u)-x_i(t_i+u)\bigr]=\sum_j a_j\cdot v(\tau_j),\qquad v_i(\tau)=\frac{\sin2u}{\sin^2(\tau-t_i)-s^2}.
```

Let $\lambda=A s^2/\sin2u=\frac12A\tan u=\frac1{2dL}$. Then $\lambda v_i=\mu_i-A$. Since $\sum_ja_j=0$, the constant $A$ drops out:

```math
\frac1L=2d\lambda\le\sum_ja_j\cdot\mu(\tau_j)\le\sum_jh(a_j)=C.\qquad\square
```

**Checks.** (A2), (A5), (A6), the claim of Step 4 and the final value are tested in check 1. For $d=2,3,4,5,10,15$ this uses interval arithmetic at sample points of all kinds, and for $d=2,3,5$ also 900 random allowed poles. The analytic proof covers all $\tau$. The sample points are a cross-check. A certificate scaled by $1.001$ and a forbidden pole are both rejected (check 6).

**Remarks.**

- The same holds after a rotation $t\mapsto t+t_0$, a permutation of the arms, or $x\mapsto-x$.
- Pattern (P) cannot be dropped from Step 4. If a pole of arm $i$ were allowed near $t_i\pm u$, then $\mu_i(\tau)$ would be unbounded there and the claim would fail. Theorem A says nothing about curves with other patterns or other interval lengths.

## 2. Theorem B: centrally symmetric strategies

Call a strategy **centrally symmetric** if each component $g_k(\theta)$ of $G(\theta)$ has all its frequencies in a set $S_k\subset N\Delta$ with $S_k=2c_k-S_k$ for some $c_k$. The $c_k$ may differ. This class contains:

- the ellipsoid tests of the proposal, for every matrix $A$ and centre $m$;
- every amplitude $e^{iNm\cdot\theta}R(\theta)$ with $R$ real for real $\theta$, and so every composition of a Chebyshev polynomial with such an $R$.

**Theorem B.** For centrally symmetric strategies, $\limsup_X\limsup_N-\frac1X\ln\varepsilon\le\frac2d$. The constant is sharp as $d\to\infty$. For $d\ge15$ one has $2/d<2/L_d$. For $1\le d\le14$ one has $2/L_d\le2/d$.

*Proof.*

1. $S_k$ is non-empty (drop zero components), so $c_k$ is a midpoint of two points of $N\Delta$ and lies in $N\Delta$. Hence some arm $i(k)$ has $(c_k)_{i(k)}\le N/d$. If $n\in S_k$, then $2c_k-n\ge0$. So $0\le n_{i(k)}\le2N/d$.
2. Group the components by $i(k)$. Since $\sum_k|g_k(0)|^2\ge\frac12$, some arm $i$ has $\sum_{i(k)=i}|g_k(0)|^2\ge\frac1{2d}$.
3. Move only $\theta_i$. The vector $H(\theta_i)=(g_k(\theta_ie_i))_{i(k)=i}$ is a one-phase amplitude with frequencies in $[0,N']$, $N'=\lfloor2N/d\rfloor$. It satisfies $\Vert H\Vert\le1$ always and $\Vert H\Vert^2\le\varepsilon$ for $|\theta_i|\ge\delta$.
4. Apply the proof of (F1) for $d=1$ to $H$, with the regular curve and $L_1=2$. The value $\frac12$ at zero is replaced by $\frac1{2d}$. The result is $(1-\eta)\ln\varepsilon\ge-\ln(2d)-N'\delta$ with $\eta\to0$ as $N\to\infty$. Since $N'\delta\le2X/d$, the rate is at most $2/d$.
5. *Sharpness.* The ellipsoid with $\beta=0$ is in the class and has rate at least $2/(d+\sqrt d)$.
6. *Comparison with $2/L_d$.* Take $u=1.3/d$ and use $\cot u\le1/u$. This gives $L_d\le\tan1.3+d/1.3$, which is less than $d$ for $d\ge16$. Interval arithmetic gives $L_{15}<15$ and $L_d\ge d$ for $d\le14$. $\square$

**Checks.** Check 3. The false claims "$L_{15}\ge15$" and "$L_{14}<14$" are rejected in check 6.

**Consequence.** If $\kappa_d=2/L_d$ holds for some $d\ge15$, then strategies that prove it must use frequency sets that are not centrally symmetric. Real test functions are not enough. For $d=3$ Theorem B gives only $2/3$ and is no obstruction.

## 3. Theorem C: existence of the limit at vanishing false-alarm level

For $0<a<\frac12$ let $\varepsilon^{(a)}_d(N,\delta)$ be the smallest worst-case miss probability under $P(\mathrm{silent}\mid0)\ge1-a$. The proposal uses $a=\frac12$. Put $e_a(X)=\limsup_{N\to\infty}\varepsilon^{(a)}_d(N,X/N)$, and let $\kappa_a^-\le\kappa_a^+$ be the lower and upper limits of $-X^{-1}\ln e_a(X)$ as $X\to\infty$. Both decrease when $a$ decreases, so $\kappa_*^\pm=\lim_{a\to0}\kappa_a^\pm$ exist.

**Theorem C.** For all $X_0>0$ and $0<a<\frac12$,

```math
\kappa_a^-\ \ge\ \frac{(1-2a)\ln\bigl(1/e_a(X_0)\bigr)-\ln2}{X_0}.\tag{C1}
```

Hence $\kappa_a^-\ge(1-2a)\,\kappa_a^+$ and $\kappa_*^-=\kappa_*^+=:\kappa_d^*$.

*Proof.*

1. $\varepsilon^{(a)}_d(N,\delta)$ does not increase when $N$ grows (idle photons use the reference arm). It does not increase when $\delta$ grows (fewer $\theta$ must raise the alarm).
2. Let $X$ be large and $n=\lceil X/X_0\rceil-1$, so $X/n>X_0$. Split $N$ photons into $n$ blocks of $M=\lfloor N/n\rfloor$ photons, with $\delta=X/N$. For $N$ large, $M\delta\ge X_0$. By step 1 each block has a test with false-alarm probability at most $a$ and miss probability at most $e:=e_a(X_0)+\eta$, for any fixed $\eta>0$.
3. Declare "silent" if at most $2an$ blocks alarm. At $\theta=0$ the number of alarms has mean at most $an$ and variance at most $an$. By Chebyshev, the probability of more than $2an$ alarms is at most $1/(an)\le a$ once $n\ge a^{-2}$.
4. If a phase has drifted, "silent" needs at least $(1-2a)n$ silent blocks. The union bound over subsets gives probability at most $2^ne^{(1-2a)n}$.
5. So $-\ln e_a(X)\ge n[(1-2a)\ln(1/e)-\ln2]$. Divide by $X$, let $X\to\infty$ (then $n/X\to1/X_0$), and let $\eta\to0$. This is (C1).
6. Take the upper limit over $X_0$ in (C1). This gives $\kappa_a^-\ge(1-2a)\kappa_a^+$. Let $a\to0$. $\square$

**Relation to $\kappa_d$.** Let $\kappa_d^\pm$ use the original threshold $\frac12$ and the same $\limsup_N$. A stricter silence condition can only lower the rate, so

```math
\kappa_d^*\le\kappa_d^-\le\kappa_d^+\le\frac2{L_d}.
```

By (F2) all lower bounds of the proposal hold for $\kappa_d^*$; in particular $\kappa_3^*\ge0.4377$. If $\kappa_d^*=2/L_d$ is ever proved, then the original limit exists and has the same value. I did not prove $\kappa_d^*=\kappa_d^\pm$ in general.

**Checks.** Check 4 computes both exact binomial tails for three choices of $(n,a,\varepsilon)$. A too large exponent and a too small $n$ are rejected.

## 4. Theorem D: many phases

**Theorem D.** For all $d_1,d_2\ge1$,

```math
\frac1{\kappa^*_{d_1+d_2}}\le\frac1{\kappa^*_{d_1}}+\frac1{\kappa^*_{d_2}} .
```

Therefore $\lim_{d\to\infty}d\,\kappa_d^*=\sup_dd\,\kappa_d^*$ exists, and it lies in $[2,\pi]$.

*Proof.* Split the arms into groups of $d_1$ and $d_2$ arms. Give the groups shares $X_1+X_2=X$ with $X_1\kappa^*_{d_1}=X_2\kappa^*_{d_2}$, rounding photon numbers down. Test each group with false-alarm level $a$, and alarm if one of the two tests alarms. Then $P(\mathrm{silent}\mid0)\ge(1-a)^2\ge1-2a$. If a phase in group $g$ has drifted, the miss probability is at most that of the test of group $g$. As $X\to\infty$ and then $a\to0$, the rate is at least

```math
\frac{X_1}{X}\kappa^*_{d_1}=\frac{\kappa^*_{d_1}\kappa^*_{d_2}}{\kappa^*_{d_1}+\kappa^*_{d_2}} .
```

So $f(d)=1/\kappa^*_d$ is sub-additive. Fekete's lemma gives $f(d)/d\to\inf_df(d)/d$, which is the statement about $d\kappa_d^*$. The lower value 2 comes from $2d/(d+\sqrt d)\to2$. The upper value comes from $d\kappa_d^*\le2d/L_d\le2d\tan(\pi/2d)\to\pi$. $\square$

If the conjecture $\kappa^*_d=2/L_d$ holds for infinitely many $d$, the limit is $\pi$.

**Checks.** Check 5. For $d=3=1+2$ the splitting bound is $0.3752$. It is weaker than the ellipsoid.

## 5. What stays open

- The value of $\kappa_3$ in $[0.4377,0.4502]$, and whether $\kappa_3=2/L_3$.
- Upper side: a better curve must use a covering pattern different from (P).
- Lower side: a better family of strategies. For $d\ge15$ it must also leave the centrally symmetric class to reach the conjecture.

## 6. Numerical exploration (floating point, NOT certified, not used above)

I record this only as guidance. None of these numbers is a bound.

1. **Continuum estimation eigenvalue for $d=3$.** I computed the smallest failure probability $\lambda$ directly at $N\to\infty$, so no extrapolation in $\delta$ is needed. For $X=28,36,44,52$: $\lambda\approx1.907\cdot10^{-4},\ 6.502\cdot10^{-6},\ 2.111\cdot10^{-7},\ 6.656\cdot10^{-9}$. The fit $\kappa X+\alpha\ln X+\beta+\gamma/X$ gives $\kappa\approx0.446$.
2. **Calibration.** The same fit for a spectrum equal to the best ellipsoid gives $0.4351$. The true rate there is $0.4377$, so the fit is about $0.6\,\%$ low. Together, 1 and 2 suggest that $\kappa_3$ is larger than $0.4377$. They are compatible with $0.4502$ and do not prove it.
3. **Families that did not beat the ellipsoid in my searches.** (i) Cubic polynomials in the class of Section 6 of `sources.md`, extended by all terms with the right symmetry. (ii) Tests $\exp X(iS+i\sum x_iA_i)$ with real matrices $A_i\succeq0$, $\sum_{i\ge0}A_i=1$, up to size 8. (iii) Real test functions with $X\le20$, by linear programming. These are failed searches, not impossibility proofs.
4. **A family that may beat it.** Complex test functions with $|F|\le1$ outside $B$ give $\kappa_3\ge\frac2X\ln|F(0)|$, because powers of $F$ are allowed. At $X=14$ the best value found was about $0.40$. The loss falls roughly like $0.5/X$, so a gain over $0.4377$ would need $X$ of about 40 or more, close to the optimum there. My best value at $X=40$ was $0.41$. So this gave no improvement.

## Sources

The problem statement, (F0)–(F2) and the values of $L_d$ come from the OP-0083 files `PROBLEM.md` and `sources.md`. Fekete's lemma, Chebyshev's inequality and the Cauchy–Schwarz inequality are standard. I made no literature search for this solution, so I do not claim that Theorems A–D are new.
