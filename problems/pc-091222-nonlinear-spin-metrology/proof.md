# OP-0045: the cutoff is $N_\star=7$

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status.** Full solution. The proof is computer-assisted. A finite range ($7\le N\le399$) and three interval covers in one or two parameters are certified by `verify_all.py`. All other steps are proved below. No part of the question is left open.

## 1. Result

> **Theorem 1.** $`s_k(N)>s_{k+2}(N)`$ for every integer $N\ge7$ and every integer $k\ge1$. At $N=6$, $`s_1(6)<s_3(6)`$. Hence $N_\star=7$.

> **Theorem 2 (equal qubits are optimal).** Let $f$ be strictly monotone on $`\{0,\dots,N\}`$. Let $j$ be the sum of $N$ independent Bernoulli variables with parameters $`q_1,\dots,q_N`$. Then every maximizer of $\mathrm{Var} f(j)$ over $[0,1]^N$ has $`q_1=\dots=q_N`$. In particular, for odd $k$ every optimal pure product input for $J_z^k$ has equal $Z$ populations on all qubits.

### Plan

| Range | Argument | Where |
|---|---|---|
| $N=6$, $k=1$ | exact failure | §3 |
| $7\le N\le399$, $k\le N-1$ | certified computation, one variable | §3 |
| $N\ge400$, $k\le0.8\sqrt N$ | two-sided variance bounds | §4 |
| $N\ge400$, $0.8\sqrt N\le k\le N$ | $k$-derivative at the optimum | §5, §6 |
| $N\ge7$, $k\ge N$ (odd $k$); $k\ge0.85N$ (even $k$) | sign of the $k$-derivative | §7 |

## 2. Reduction to one variable

**Notation.** $\delta=2/N$, $y_j=1-j\delta$, and $j$ is the number of qubits found with $Z_i=-1$. Let $`q_i=\Pr(Z_i=-1)`$ and $p=1-q$. For real $`k>0`$ put

```math
f_j=\mathrm{sgn}(y_j)|y_j|^k,\qquad V_k=\max_{q\in[0,1]^N}\mathrm{Var}f(j),\qquad V_k^{e}=\max_{q\in[0,1]^N}\mathrm{Var}|f(j)| .
```

The generator is $(N/2)^k y^k$. Its normalized width is $2$ for odd $k$. For even $k$ it is $D_k=1$ ($N$ even) or $D_k=1-N^{-k}$ ($N$ odd). With $`R_k=1/s_k`$,

```math
R_k=V_k\ (k\text{ odd}),\qquad R_k=4V^e_k/D_k^2\ (k\text{ even}).\tag{2.1}
```

We must prove $`R_k<R_{k+2}`$.

**Proof of Theorem 2.** Let $f$ be strictly decreasing (otherwise use $-f$). Suppose a maximizer has $`q_i<q_l`$. Let $\mu=E f$, let $T$ be the sum over the other $N-2$ qubits, and put

```math
\Delta(t)=(f_{t+1}-f_t)(f_{t+1}+f_t-2\mu),\qquad a=E\Delta(T),\quad b=E\Delta(T+1).
```

Then $`\partial_{q_i}\mathrm{Var}=a+q_l(b-a)`$ and $`\partial_{q_l}\mathrm{Var}=a+q_i(b-a)`$. Since $`q_i<1`$ and $`q_l>0`$, optimality gives

```math
a+q_l(b-a)\le0\le a+q_i(b-a).\tag{2.2}
```

So $b\le a$. If $`a<0`$, the right side of (2.2) is at most $`a<0`$, a contradiction. So $a\ge0$.

The first factor of $\Delta$ is negative. The second is strictly decreasing in $t$. So $\Delta$ changes sign at most once, from $-$ to $+$, and has at most one zero. The law of $T$ is log-concave on an interval $`\{s,\dots,e\}`$, so $\rho(t)=P(T=t-1)/P(T=t)$ is nondecreasing there. We have

```math
b=\sum_{t=s}^e P(T=t)\rho(t)\Delta(t)+P(T=e)\Delta(e+1).
```

* If $`\Delta(e)>0`$, let $`\rho_*\ge0`$ be the value of $\rho$ at the first $t\in[s,e]$ with $`\Delta(t)>0`$. Then $`b\ge\rho_*a+P(T=e)\Delta(e+1)>0`$.
* If $\Delta(e)\le0$, then $a\ge0$ forces $s=e$ and $\Delta(e)=0$. Then $`b=P(T=e)\Delta(e+1)>0`$.

So $`b>0`$, and $`a+q_l(b-a)=(1-q_l)a+q_lb>0`$. This contradicts (2.2). $\square$

**Consequences.** $f$ is strictly decreasing for every real $`k>0`$. So $`V_k=\max_q \mathrm{Var}_q f`$ with $j\sim\mathrm{Bin}(N,q)$. The flip $q\to1-q$ sends $f$ to $-f$. So we may take $`0<q\le\frac12`$ at an optimum.

**Parity reduction.** For any product input, $\mathrm{Var}|f|=E f^2-(E|f|)^2\le E f^2-(Ef)^2=\mathrm{Var}f$. So

```math
V_k^e\le V_k .\tag{2.3}
```

For $q\le\frac12$ let $`\tau=E[|f|;y<0]`$. Then $E|f|-Ef=2\tau$ and $E|f|+Ef\le2$. At the $q$ that is optimal for $V_{k}$,

```math
V^e_{k}\ge V_{k}-4\tau .\tag{2.4}
```

**Standard variance bounds** ($q_i=q$). Let $j'\sim\mathrm{Bin}(N-1,q)$ and $`\Delta f=f_{j'}-f_{j'+1}`$. Projection on $j$ and the Efron–Stein inequality give

```math
Npq\,(E\Delta f)^2\le\mathrm{Var}f\le Npq\,E(\Delta f)^2.\tag{2.5}
```

Let $k\ge2$. The derivative of $f$ in $y$ is $k|y|^{k-1}$, which is convex. So $\Delta f$ is at least $k\delta$ times $|\cdot|^{k-1}$ at the midpoint. It is at most $k\delta$ times the mean of $|\cdot|^{k-1}$ at the two endpoints. The midpoint has mean $(1-\frac1N)(1-2q)$. Jensen's inequality and the choice $(1-2q)^2=1-1/k$ give

```math
V_k\ge\frac{A_k}{N}\Bigl(1-\frac1N\Bigr)^{2k-2},\qquad A_k=k\Bigl(1-\frac1k\Bigr)^{k-1}\ge\frac{k+\frac12}{e}.\tag{2.6}
```

The last bound uses $\ln(1-\frac1k)^{k-1}=-1+\sum_{m\ge1}\frac1{m(m+1)k^m}\ge-1+\frac1{2k}$. The upper half of (2.5) gives

```math
\mathrm{Var}_qf\le\frac{4k^2}{N}pq\;E\tfrac12\bigl(|y_{j'}|^{2k-2}+|y_{j'+1}|^{2k-2}\bigr).\tag{2.7}
```

Let $v=(1-\delta)^{2k-2}$. Bernoulli's inequality gives $|y_j|^{2k-2}\le v^j+v^{N-j}$. So

```math
\mathrm{Var}_qf\le\frac{4k^2}{N}pq\,\frac{1+v}2\Bigl[(p+qv)^{N-1}+(q+pv)^{N-1}\Bigr].\tag{2.8}
```

## 3. Finite range and the failure at $N=6$

**$k=1$.** $`V_1=\max_q 4pq/N=1/N`$.

**Failure at six.** `verify_all.py` certifies $`V_3(6)<\frac16=V_1(6)`$ (check A2). Check A3 repeats this with exact rational Bernstein bounds over all $X=a+\mathrm{Bin}(m,p)$, without Theorem 2. The value is $V_3(6)\approx0.16142$. So $`s_1(6)=6<s_3(6)`$ and $N_\star\ge7$.

**$7\le N\le399$, $1\le k\le N-1$ (check A1).** By (2.1) and (2.3), the claim follows from one one-variable inequality:

```math
\max_{0\le q\le1/2}\mathrm{Var}_qf^{(k)}<T,\qquad T=\begin{cases}\mathrm{Var}_{\hat q}\,f^{(k+2)}&k\text{ odd}\\ \mathrm{Var}_{\hat q}|f^{(k+2)}|\;D_k^2/D_{k+2}^2&k\text{ even}\end{cases}\tag{3.1}
```

for one rational $\hat q$. The right side is a rigorous lower bound at one point. The left side is certified on cells of $[0,\frac12]$.

For $k\ge2$ and $q\le\frac12$: $\mu(q)=Ef$, $E f^2$, $|\mu'|$, $\mu''\ge0$ and $(Ef^2)''\ge0$ are all nonincreasing in $q$. Reason: each $q$-derivative of $E h$ is $`n E_{n-1}[h(j+1)-h(j)]`$. The functions $f^2$ and its second difference are even in $y$ and nondecreasing in $|y|$. The first difference of $f$ is also even in $y$ and nondecreasing in $|y|$. The function $f$ and its second difference are odd in $y$ and nondecreasing in $y$. For an even function of that type the difference is odd, and its mean has a fixed sign for $q\le\frac12$ by pairing $j$ with $n-j$.

So on a cell $[x,x']$ with centre $c$ and half-width $h$, one of two bounds is used:

* $\mathrm{Var}\le E_xf^2-\mu(x')^2$;
* $`\mathrm{Var}\le \mathrm{Var}_c+|\mathrm{Var}_c'|h+\frac12M^+h^2`$, with $M=(Ef^2)''(x)-2\mu'(x')^2-2\mu(x')\mu''(x')\ge\mathrm{Var}''$.

All sums are integer fixed-point sums with explicit error bounds. The binomial tail is the exact remainder $1-\sum$. All 79,386 pairs pass. Check A5 re-proves $N=7,8$, $k\le4$ in exact rationals over the full class $a+\mathrm{Bin}(m,p)$.

From here to the end of §6, $N\ge400$.

## 4. Small powers: $1\le k\le0.8\sqrt N$

**$k=1$.** By (2.6), $`NV_3\ge\frac43(1-\frac1N)^4>1=NV_1`$.

**$k\ge2$, $q\in[0.35,0.5]$.** The average in (2.7) is $E|Y|^{2k-2}$. Here $Y$ is the mean of $N$ independent signs, and $|EY|\le0.3$. By Hoeffding, $`P(|Y|>\frac12)\le2e^{-0.02N}`$. So $`N\mathrm{Var}\le k^2(4^{1-k}+2e^{-0.02N})\le1+1.28Ne^{-0.02N}<1.66`$. By (2.6), $`NV_{k+2}\ge A_4(1-\frac1N)^6>1.66`$, and $A_n(1-\frac1N)^{2n-2}$ does not fall below this value in the range (it is at least $\frac{k+2.5}e(1-\frac{2k+2}N)$, which is larger for $k\ge3$).

**$k\ge2$, $q\le0.35$.** In (2.7) the event $`j'>(N-1)/2`$ has probability at most $e^{-0.045(N-1)}$. On its complement both terms are bounded by powers of $v$. Put $c=(N-1)(1-v)$. Since $pq(p+qv)^{N-1}\le qe^{-(c+1)q}\le\frac1{e(c+1)}$,

```math
eN\,\mathrm{Var}\le\frac{4k^2}{c+1}\cdot\frac{1+v}2+e\,k^2e^{-0.045(N-1)} .
```

Write $v=e^{-x}$. Then $(1-v)/\frac{1+v}2=2\tanh\frac x2\ge x-\frac{x^3}{12}$. Also $x\ge\frac{4k-4}{N}(1+\frac1N)$ and $\frac{x^2}{12}\le\frac{0.87}N$. So the first term is at most $k^2/(k-b)$ with $b=\frac34+(k-1)\eta$ and $\eta\le0.9/N$. Hence $b\le0.786$. Now $k^2/(k-b)=k+b+\frac{b^2}{k-b}$. By (2.6), $eNV_{k+2}\ge(k+2.5)(1-\frac{2k+2}N)$. The difference (lower bound minus main upper bound) is at least

```math
2.5-b-\frac{b^2}{k-b}-\frac{(k+2.5)(2k+2)}N .
```

* $2\le k\le8$: at least $`2.5-0.786-0.5-0.4725>0.74`$.
* $8\le k\le0.8\sqrt N$: at least $`2.5-0.786-0.0857-(1.28+\frac{5.6}{\sqrt N}+\frac5N)>0.055`$.

The neglected terms are: $ek^2e^{-0.045(N-1)}$; the width factor $D_k^{-2}\le1+2.01N^{-2}$; and, for even $k$, $4\tau$ in (2.4). At the point used in (2.6) for the power $k+2$, $\tau\le P(j\ge N/2)\le(4pq)^{N/2}=(k+2)^{-N/2}\le2^{-N}$. Their sum is below $0.001$ and decreases in $N$ (check C1). So $`R_k<R_{k+2}`$. Check C2 evaluates the inequality directly for sample $N$ up to $10^6$.

## 5. Set-up for $0.8\sqrt N\le k\le N$

Now $k$ is a **real** number. Put

```math
\kappa=k\delta=\tfrac{2k}N\in\Bigl[\tfrac{1.6}{\sqrt N},2\Bigr],\quad\lambda=Nq,\quad u=f_1=(1-\delta)^k,\quad \ell_j=-\ln|y_j|,\quad\omega=\tfrac qp .
```

Then $e^{-\kappa N/(N-1)}\le u\le e^{-\kappa}$. For fixed $\kappa$, $N\ge\max(400,2.56/\kappa^2)$. Let $q$ be an optimum for $k$, $\pi_j$ its binomial law and $\mu=Ef$.

**Derivative in $k$.** $`\partial_kf_j=-\ell_jf_j`$. For fixed $q$, $`V_{k+h}\ge\mathrm{Var}_qf^{(k+h)}`$. So the lower right Dini derivative of $V_k$ satisfies

```math
\underline D^+V_k\ge2S,\qquad S=\sum_jD_j(\mu-f_j),\qquad D_j=\pi_j\ell_jf_j\tag{5.1}
```

(terms with $y_j=0$ are zero). $V_k$ is continuous in $k$. So $`S>0`$ on an interval implies that $V_k$ is strictly increasing there. And $S\ge s$ on $[k,k+2]$ implies $`V_{k+2}-V_k\ge4s`$.

**Lemma 5.1.** At an optimum, $\lambda\le1/\kappa+6$. Hence $q\le0.0463$ and $\omega\le0.0486$. For $\kappa\le0.03$, moreover, $`\frac23<2\kappa\lambda<1.6`$.

*Proof.* Put $\bar v=e^{-2\kappa+4/N}\ge v$ and $c=(1-\frac1N)(1-\bar v)$. For $q\le0.1$, (2.8) gives

```math
V/\kappa\le\kappa\lambda\tfrac{1+\bar v}2\bigl[e^{-c\lambda}+e^{-0.9(N-1)(1-\bar v)}\bigr].
```

For $0.1\le q\le\frac12$ the second bracket term of (2.8) is at most the first. So $V/\kappa\le\kappa\lambda(1+\bar v)e^{-c\lambda}$. By (2.6), $V/\kappa\ge\frac12e^{-1-\kappa N/(N-1)}$. The upper bounds decrease in $\lambda$ beyond $1/\kappa+6$ and decrease in $N$. The lower bound increases in $N$. So for a box of $\kappa$ it suffices to test the least $N$ and the least $\lambda$. Check B1 does this for $\kappa\in[0.03,2]$.

For $\kappa\le0.03$, $N\ge2844$ and $\frac4N\le1.5625\kappa^2$. So $c\ge2\kappa h$ with $h=(1-\frac1N)(1-1.78125\kappa)\ge0.946$. Put $z=2\kappa\lambda$. Optimality needs $z(e^{-hz}+\text{tiny})\ge e^{-1-\kappa N/(N-1)}\ge0.3569$. The left side is below $0.3549$ at $z=\frac23$ and below $0.3522$ at $z=1.6$. It is unimodal with its maximum between them. The range $q\ge0.1$ is excluded in the same way (check B4). Finally $\lambda\le0.625\sqrt N+6$ gives $q\le0.0463$. $\square$

Consequently every tail beyond $j=N/2$ is negligible: $P(j\ge\frac N2)\le(4pq)^{N/2}\le(4q)^{N/2}\le0.186^{N/2}$.

## 6. $`S>0`$ for $0.8\sqrt N\le k\le N$

### 6.1 Case I: $\mu\ge1.01u$

Pair $j=i$ with $j=N-i$ for $`1\le i<N/2`$. Since $`\pi_{N-i}/\pi_i=\omega^{N-2i}`$, the pair contributes

```math
\pi_i\ell_if_i\bigl[(\mu-f_i)-\omega^{N-2i}(\mu+f_i)\bigr].
```

Here $f_i\le u\le\mu/1.01$, so $`(\mu+f_i)/(\mu-f_i)\le201`$.

* If $`y_i>\frac12`$, then $`N-2i>200`$ and $`201\,\omega^{200}\ll1`$.
* If $`0<y_i\le\frac12`$, then $`f_i/\mu\le(y_i/y_1)^k\le0.51^{16}`$. The ratio is below $1.01$, and $`1.01\,\omega<1`$.

So all pairs are positive. The pair $i=1$ gives $`S\ge0.9\,\pi_1\delta u(\mu-u)\ge3\cdot10^{-4}\pi_1/N\ge0.05\,\pi_1/N^3`$.

### 6.2 Case II: $`\mu<1.01u`$

**Lemma 6.1.** If $\kappa\in[0.1,0.92]$, then $\lambda\ge0.89$.

*Proof.* The function $y\mapsto\max(y,0)^k$ is convex. So $(1-2q)^k\le\mu+\tau\le1.0101u$. Hence $`-\ln(1-2q)\ge\delta-\frac{0.01005}k\ge0.8995\,\delta`$. If $`\lambda<0.89`$, then $`-\ln(1-2q)\le\frac{2q}{1-2q}<0.895\,\delta`$, a contradiction. $\square$

**Lemma 6.2.** Case II does not occur for $\kappa\in[0.92,2]$.

*Proof.* Let $X=E u^j=(1-q(1-u))^N$ and $w=u/(1-\delta)$. For all $j$, $(1-\delta)^j-y_j\le\delta^2\binom j2$. So $u^j-\max(y_j,0)^k\le k\delta^2\binom j2w^j$. Taking means,

```math
0\le X-\mu\le\varepsilon:=\frac{\kappa\lambda^2w^2}Ne^{-(1-\frac2N)(1-w)\lambda}+\tau\le\frac{4e^{-2}\kappa w^2}{N(1-\frac2N)^2(1-w)^2}+\tau.
```

Also $Ef^2\le(1-q(1-u^2))^N+(\text{tail})\le X^{1+u}+(\text{tail})$, by Bernoulli. So $\mu\le1.01u$ gives $X\le X_1:=1.01u+\varepsilon$ and

```math
V_k\le X_1^{1+u}-X_1^2+2\varepsilon+(\text{tail}),
```

because $X^{1+u}-X^2$ increases while $X^{1-u}\le\frac{1+u}2$. On the other hand, take $\lambda_0=\ln\frac2{1+u}/(1-u)^2$ and $`q_0=\lambda_0/N`$. The same estimate for the power $2k$ gives

```math
V_k\ge e^{-\lambda_0(1-u^2)-\lambda_0^2(1-u^2)^2/N}-e^{-2\lambda_0(1-u)}-\frac{2\kappa\lambda_0^2}N\Bigl(\frac{u^2}{1-\delta}\Bigr)^2 .
```

Check B3 certifies, on 400 intervals covering $u\in[0.134,0.399]$, that the lower bound exceeds the upper bound by at least $0.01$. All error terms decrease in $N$, so $N=400$ suffices. The constant $\lambda_0$ is replaced by one fixed number on each interval, which is allowed. $\square$

So in Case II we have $\kappa\le0.92$.

**Stationarity as a weighted mean.** Put $`U_i=i\pi_i(f_{i-1}-f_i)>0`$ for $1\le i\le N$, $`U_0=U_{N+1}=0`$, and $`W_i=\frac12(U_i+U_{i+1})`$. For any $h$, $`q\,\partial_qE h=\sum_ii\pi_i(h_i-h_{i-1})`$. Apply this to $\partial_q\mathrm{Var}=0$, using $`f_{i-1}^2-f_i^2=(f_{i-1}-f_i)(f_{i-1}+f_i)`$. The result is

```math
\sum_iW_i(f_i-\mu)=0 .\tag{6.1}
```

So for **every** $\theta$,

```math
S=\sum_i(\theta W_i-D_i)(f_i-\mu).\tag{6.2}
```

**Single crossing.** With $`d_i=\ln(y_{i-1}/y_i)`$ and $`(i+1)\pi_{i+1}=(N-i)\omega\pi_i`$, we get $`W_i/D_i=\frac12\Psi_i`$, where

```math
\Psi_i=P_i+Q_i,\quad P_i=\frac{i(e^{kd_i}-1)}{\ell_i},\quad Q_i=\frac{(N-i)\omega(1-e^{-kd_{i+1}})}{\ell_i}.
```

**Lemma 6.3.** Let $i\ge1$ and $`y_{i+2}>0`$. If

```math
i(i+1)\Bigl[\frac{e^{\kappa/y_{i+1}}}{y_{i-1}y_{i+1}}-\frac{y_iy_{i+1}}2\Bigr]\le\frac{\lambda(N-i)}2\cdot\frac{1-e^{-\kappa}}\kappa\;y_i\Bigl(1-\frac{i\delta}{y_{i+2}}\Bigr),\tag{6.3}
```

then $`\Psi_i\ge\Psi_{i+1}`$. If (6.3) holds for $i$, it holds for all smaller $i$, for larger $\lambda$, for smaller $\kappa$ and for larger $N$ (each with the other parameters fixed).

*Proof.* We use $`\delta/y_{i-1}\le d_i\le\delta/y_i`$ and $`i\delta\le\ell_i\le i\delta/y_i`$. We also use

```math
\delta^2\le d_{i+1}-d_i=\ln\frac{y_i^2}{y_{i-1}y_{i+1}}\le\frac{\delta^2}{y_{i-1}y_{i+1}}.
```

*Increase of $P$.* Let $`\rho_i=i/\ell_i\le N/2`$. Then $`P_{i+1}-P_i=\rho_{i+1}(e^{kd_{i+1}}-e^{kd_i})-(\rho_i-\rho_{i+1})(e^{kd_i}-1)`$. The first term is at most $`\frac N2k\delta^2e^{\kappa/y_{i+1}}/(y_{i-1}y_{i+1})=\kappa e^{\kappa/y_{i+1}}/(y_{i-1}y_{i+1})`$. For the second, $`\rho_i-\rho_{i+1}=(id_{i+1}-\ell_i)/(\ell_i\ell_{i+1})`$ and $`id_{i+1}-\ell_i=\sum_{l\le i}(d_{i+1}-d_l)\ge\delta^2\frac{i(i+1)}2`$. So $`\rho_i-\rho_{i+1}\ge\frac12y_iy_{i+1}`$. And $e^{kd_i}-1\ge\kappa$. So $`P_{i+1}-P_i`$ is at most $\kappa$ times the bracket in (6.3).

*Decrease of $Q$.* By concavity of $1-e^{-x}$ and monotonicity of $d$, $`\frac{Q_{i+1}}{Q_i}\le\frac{d_{i+2}}{d_{i+1}}\cdot\frac{\ell_i}{\ell_{i+1}}\le(1+\frac\delta{y_{i+2}})\frac i{i+1}`$. So $`Q_i-Q_{i+1}\ge\frac{Q_i}{i+1}(1-\frac{i\delta}{y_{i+2}})`$. Also $`Q_i\ge(N-i)\omega(1-e^{-\kappa})y_i/(i\delta)`$ and $N\omega\ge\lambda$. Combine. The monotonicity statements hold factor by factor. $\square$

**The estimate.** Let $I\ge\lambda+1$ be such that (6.3) holds for $1\le i\le I-1$. Then $`D_i/W_i`$ is nondecreasing on $0\le i\le I$ (it is $0$ at $i=0$). Let $`i^*`$ be the last $i$ with $f_i\ge\mu$. Since $I\ge\lambda+1$, $`f_I\le e^{-\kappa}(1-2q)^k<(1-2q)^k-\tau\le\mu`$. So $`i^*+1\le I`$. Choose $`\theta=D_{i^*+1}/W_{i^*+1}`$. Then every term of (6.2) with $i\le I$ is $\ge0$. The term $i=0$ equals

```math
\theta g,\qquad g=W_0(1-\mu)=\tfrac12\pi_1(1-u)(1-\mu).
```

*Near tail* ($`i>I`$, $y_i\ge0$). Here $D_i\ge0$ and $`f_i<\mu`$. Each term is at least $-\theta\mu W_i$. The sequence $i\pi_i$ is nonincreasing for $i\ge I+1$, and $`f_{i-1}-f_i`$ telescopes. So, up to the far tail, the loss is at most $`\theta\mu(I+1)\pi_{I+1}f_I`$. Put $\Lambda=\lambda/(1-\lambda/N)$. Then $`(I+1)\pi_{I+1}\le\pi_1\Lambda^I/I!`$ and $f_I\le u^I$. Also $\mu\le X\le e^{-\lambda(1-u)}$, so $\frac{1-\mu}\mu\ge e^{\lambda(1-u)}-1$. Therefore the near-tail loss is at most $`0.48\,\theta g`$ if

```math
\frac{(\Lambda u)^I}{I!}\le0.24\,(1-u)\bigl(e^{\lambda(1-u)}-1\bigr).\tag{$*$}
```

*Far tail* ($`y_i<0`$, and the one $U_i$ next to $y=0$). Here $`|D_i|\le\pi_i`$, because $`\ell e^{-k\ell}<1`$. Also $1/\theta\le\frac12\Psi_1\le N^2$. So the loss is at most $2N^2\theta P(j\ge\frac N2)$. All boxes that use $`(*)`$ have $\lambda\ge0.5$ (for $\kappa\le0.03$ this follows from Lemma 5.1). So $1-\mu\ge0.39(1-u)$. With $(1-u)^2\ge0.47/N$, $`g\ge0.05\,\pi_1/N`$. Check B7 gives $`2N^2P(j\ge\frac N2)<0.01\,g`$.

Hence $`S\ge\frac12\theta g\ge0.05\,\pi_1/N^3>0`$, using $\theta\ge2/N^2$ (from $\frac12\Psi_1\le N^2/2$).

**Verification of $`(*)`$, $0.03\le\kappa\le0.92$ (check B2).** The region $\lambda\le1/\kappa+6$ is covered by boxes. By Lemma 6.3, $I$ is computed at the largest $\kappa$, the least $\lambda$ and the least $N$ of the box. The left side of $`(*)`$ decreases when $N$ grows, because $\Lambda$ falls and $I$ grows while $`I+1>\Lambda u`$. In every box one of these holds: (a) the box contains no optimum, by the bounds of Lemma 5.1; (b) $\kappa\ge0.1$ and $\lambda\le0.89$, excluded by Lemma 6.1; (c) $I\ge\lambda+1$ and $`(*)`$ holds. The cover has 529, 11 and 671 boxes of these types.

**Verification of $`(*)`$, $\kappa\le0.03$.** Now $N\ge2.56\kappa^{-2}\ge2844$ and $`\frac13<\kappa\lambda<0.8`$. Take $I=\lfloor\frac12\kappa^{-3/2}\rfloor+1\ge97$. Then $I\ge\lambda+1$. For $i=I-1$, $i/N\le0.0338$ and $y_{i+2}\ge0.93$. The left side of (6.3) is at most $`0.192\,\kappa^{-3}`$. The right side is at least $`0.350\,\kappa^{-3}`$ (check B5). For $`(*)`$, $I!\ge(I/e)^I$ gives

```math
\frac{(\Lambda u)^I}{I!}\le\Bigl(\frac{e\Lambda}I\Bigr)^I\le(4.4\sqrt\kappa)^I\le0.77^{\,\kappa^{-3/2}/2}.
```

The right side of $`(*)`$ is at least $`0.24(1-u)^2\lambda\ge0.07\,\kappa`$. The inequality holds at $\kappa=0.03$ with a factor above $10^7$. The ratio of the two sides improves as $\kappa\to0$ (check B6).

This proves $`S\ge0.05\,\pi_1/N^3>0`$ in both cases.

### 6.3 Conclusion for $N\ge400$, $k\ge0.8\sqrt N$

**Odd $k$.** $V_k$ is strictly increasing for real $k\in[0.8\sqrt N,N]$. By §7 it is also strictly increasing for $k\ge N$. So $`R_k=V_k<V_{k+2}=R_{k+2}`$.

**Even $`k<0.85N`$.** Then $k+2\le N$. By §6.1 and §6.2, $`V_{k+2}-V_k\ge0.2\min\pi_1/N^3`$. From (2.8) and (2.6), $\lambda\ge0.006$. So $`\pi_1\ge\lambda e^{-1.05\lambda}\ge0.006\,e^{-1.05(0.625\sqrt N+6)}`$. (2.3) and (2.4) give

```math
R_{k+2}-R_k\ge4V_{k+2}-16\tau-4V_kD_k^{-2}\ge4(V_{k+2}-V_k)-16\tau-3N^{-k}.
```

Here $\tau\le0.186^{N/2}$ and $N^{-k}\le e^{-0.8\sqrt N\ln N}$. Both are far smaller than the gap (check B7 at $N=400$). The logarithmic slack grows with $N$. So $`R_k<R_{k+2}`$. Even $k\ge0.85N$ is covered by §7.

## 7. Large powers, all $N\ge7$

**Even $k\ge0.85N$.** Work directly with all product inputs. Let $\epsilon=1/N$ for odd $N$ and $\epsilon=0$ for even $N$. Put $`g_j=(|y_j|^k-\epsilon^k)/(1-\epsilon^k)`$, so $`R_k=4\max\mathrm{Var}\,g`$. Then $`g_0=g_N=1`$, and $0\le g_j\le u\le e^{-1.7}$ for $`0<j<N`$. For fixed $j$, $g_j$ is nonincreasing in $k$. It is strictly decreasing when $`\epsilon<|y_j|<1`$. (For $`\epsilon>0`$ write $g=(e^{(b-a)k}-1)/(e^{bk}-1)$ with $`0<a<b`$, and use that $t/(1-e^{-tk})$ increases in $t$.)

*Lower bound.* Choose equal $q$ with $q^N+p^N=\frac12$. Then $`\max\mathrm{Var}\,g\ge\frac12-(\frac{1+u}2)^2=\frac{1-2u-u^2}4`$.

*Mean at an optimum.* $`\mathrm{Var}\,g\le\mu-\mu^2`$ because $0\le g\le1$. So $\mu\ge\frac12(1-\sqrt{2u+u^2})$. This exceeds $u$, because $`u\le e^{-1.7}=0.18268<1-\sqrt{2/3}=0.18350`$.

*Sign.* $`\partial_k\mathrm{Var}\,g=2E[(g-\mu)\partial_kg]`$. The factor $\partial_kg$ is $0$ at $j=0,N$ and $\le0$ elsewhere. There $`g-\mu<0`$. So the sum is $\ge0$. It is strictly positive: the support of $j$ is an interval of integers, and $`\mathrm{Var}>0`$ forces it to contain some $j$ with $`\epsilon<|y_j|<1`$ when $N\ge7$. So $R_k$ is strictly increasing in real $k\ge0.85N$.

**Odd $k\ge N$ (family $V_k$, real $k$).** Now $u\le e^{-2}$. Taking $p^N=\frac12$ gives $Ef^2\ge\frac12$ and $0\le Ef\le\frac{1+u}2$. So $V_k\ge\frac{1-2u-u^2}4\ge0.17775$.

*$`q<0.225`$.* $V_k\le Ef^2\le(p+qv)^N+(q+pv)^N$ with $v=u^2\le e^{-4}$. This is convex and symmetric in $q\leftrightarrow p$, and decreases in $N$. At $q=0.225$, $N=7$ it is below $0.17433$.

*Mean.* $\tau\le(q+pu)^N\le4.3\cdot10^{-4}$. Since $|f|\le1$, $V_k\le E|f|-\mu^2=\mu+2\tau-\mu^2$. So $`\mu\ge0.2296>u`$.

*Sign.* Pair $i$ with $N-i$ as in §6.1, with $\omega\le0.2904$. If $N-2i\ge2$, then $`\omega^2\frac{\mu+u}{\mu-u}<0.33`$. If $N-2i=1$, then $f_i=N^{-k}\le7^{-7}$ and the ratio is below $0.3$. So every pair is positive and $`S>0`$. $V_k$ is strictly increasing for $k\ge N$ (check C5).

## 8. Proof of Theorem 1

* $7\le N\le399$: §3 covers $k\le N-1$. §7 covers $k\ge N$.
* $N\ge400$: §4 covers integers $k\le0.8\sqrt N$. §6.3 and §7 cover the rest.
* $N=6$: §3 gives $`s_1<s_3`$, so no cutoff below $7$ works. $\square$

## 9. Verification

Run `python3 -I verify_all.py`. It needs only the Python standard library and one thread. It takes about one minute and exits with code 0. The output is in `verification_output.txt`.

* **Integers and fractions.** Checks A1–A5, C4, D1–D5 and N1–N3, N7–N9. Fixed-point sums carry explicit error bounds.
* **50-digit decimals.** Checks B1–B7, C1–C3, C5 and C6. Each operation is correctly rounded. Strict inequalities keep a margin of at least $10^{-9}$ (absolute, or relative for $`(*)`$).
* **Floating point.** It only proposes test points. Check D6 is an illustration and is not used in the proof.
* **Negative controls.** N1: the engine rejects $N=6$, only at $k=1$. N2: a false upper bound is rejected. N4 and N5: the covers fail when $N$ is allowed to be too small. N6: the crude even-power bound fails at $0.8N$. N7: Theorem 2 fails for a non-monotone function. N8 and N9: false exact inequalities are rejected.

The program does not check the written derivations themselves, such as the monotonicity claims that reduce a box to a corner. Those rest on the proofs above. The proof has not been checked by a proof assistant or by an independent referee.

## 10. Relation to the literature

1. S. Imai, A. Smerzi and L. Pezzè, [Phys. Rev. A **111**, L020402 (2025)](https://doi.org/10.1103/PhysRevA.111.L020402), defined $s_k$ and conjectured $`s_k>s_{k+2}`$ for large $N$. They reported the change of order of $s_1$ and $s_3$ between $N=6$ and $N=7$. Theorem 1 proves the conjecture with the sharp uniform cutoff. Their Observation 1(b) gives numerical evidence for identical local states at higher powers. Theorem 2 proves this for all odd powers and all $N$. For even powers we do not claim it. We only need the inequality (2.3).
2. S. Boixo et al., [Phys. Rev. A **77**, 012317 (2008)](https://doi.org/10.1103/PhysRevA.77.012317), gave the fixed- $k$ asymptotics with $A_k$. They imply eventual ordering for each fixed $k$, with an onset that may depend on $k$. The new content here is uniformity in $k$.
3. The variance bounds (2.5), log-concavity of Poisson-binomial laws and Hoeffding's extremal results for $E g(X)$ at fixed mean ([Ann. Math. Statist. **27**, 713 (1956)](https://doi.org/10.1214/aoms/1177728178)) are classical. Theorem 2 concerns the variance without a fixed mean, so it is not a direct case of Hoeffding's theorem. We did not find it stated in this form, but the search was short and we make no strong priority claim for it.
4. W. Ding, [arXiv:2612.01163](https://arxiv.org/abs/2612.01163) (1 December 2026), treats nonlinear metrology with $J_z^2$ and $J_x^3$ as examples and lists a separable maximum for $J_z^2$. In the parts we could read (about one third verbatim, much of the rest in summary, the last fifth not at all) there is no hierarchy in $k$ and no result on equal local states.
