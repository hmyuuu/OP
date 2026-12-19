# Uniform cells minimize the reverse ripple of a nearly ballistic Josephson diode

## Result and relation to the proposal

For every fixed $`c,s>0`$, with $b_N$ and $R$ as in [Physics Commons PC-90401](https://github.com/OpenRSI-Foundation/physics-commons/issues/3454), the proposed equality holds. Nonuniform cells cannot reduce the leading reverse current.

```math
\displaystyle \lim_{N\to\infty}N b_N(c,s)=1+R(c,s).
```

In fact, for every cell size $M$, only the equally weighted regular $M$-gon, up to rotation and merging coincident sites, minimizes the cell maximum. There is no spacing or lower weight assumption.

Xinglang Zhang and Zhiqing Cui's [pinned proof, §§3–13](https://github.com/DelicateNorman/josephson-reverse-current/blob/bcbf494bc93a08ed3b2741440b914d961d1921bd/proof.md) gives the physical reduction and the grid upper bound, and proves the cell inequality at $s=0$. Their §13 gives an obstruction to extending their zero count. The new step here is the cell lower bound at positive reflection. Sections 1–6 prove it by averaging at displaced sites and interpolating a pair potential. Sections 7–8 give a self-contained specialization of Zhang and Cui’s physical reduction (adapted under CC BY 4.0) to the sharp grid bound. We make no claim about optimal finite $N$ devices.

The link between the maximum and interpolation is simple. Sample at a common displacement from every site, then exchange the roles of the sampled site and the current source. The odd part cancels, leaving the probability for a noisy difference to lie in a short interval. The main auxiliary result is that a Gaussian averaged over an interval of **half-width at most one quarter of a lattice spacing** admits a Fourier-positive minorant interpolating at every nonzero lattice point. Matching at zero is unnecessary because of the support budget. We prove the auxiliary result below, including the sign estimates.

## 1. From the current to a pair potential

Use radians on the circle of length $2\pi$. Put

```math
\lambda_j=\sqrt{4s^2+\pi^2 c^2(2j+1)^2},\qquad
W(t)=2\pi c t\sum_{j\ge0}e^{-\lambda_j t}\quad(t>0),\qquad W(0)=1.
```

Define $X$ on the line by its probability density $p=G'/2$, where

```math
G(u)=\frac{u}{v}\tanh\frac{v}{2c},\qquad v=\sqrt{u^2+4s^2}.
```

Indeed $G$ increases from $-1$ to $1$. Two useful properties are as follows.

* The characteristic function is $W(|t|)$. The Euler product for $\cosh$ gives $`G(u)=4c\sum_{j\ge0}u/(u^2+\lambda_j^2)`$ by logarithmic differentiation. For the transform with exponential $e^{-itu}$, the derivative of $u/(u^2+\lambda^2)$ transforms to $\pi |t|e^{-\lambda |t|}$, by differentiating the transform of $(u^2+\lambda^2)^{-1}$. Passage to the series holds in tempered distributions since the partial sums for $G$ are bounded by one, and the transformed derivative series converges in $L^1$ by $`\sum_j\lambda_j^{-2}<\infty`$. Continuity gives the assertion, including the limit at zero.
* $p$ is a positive mixture of centered Gaussians, allowing unnormalized Gaussians. In fact, with $A_0(z)=\tanh(\sqrt z/(2c))/\sqrt z$,

```math
p(u)=\frac{1}{4c}\mathrm{sech}^2\frac{v}{2c}-4s^2 A_0'(v^2),
\qquad -A_0'(z)=4c\sum_{j\ge0}(z+\pi^2c^2(2j+1)^2)^{-2}.
```

The first identity follows by differentiating $u A_0(v^2)$ and using $u^2=v^2-4s^2$. Each summand in the last series is a Laplace transform in $z$, using $\int_0^\infty t e^{-bt}\thinspace dt=b^{-2}$. The squared hyperbolic secant as a function of $v^2$ is the product of $(1+v^2/(\pi^2c^2(2j+1)^2))^{-2}$, also a Laplace transform. For example, sum independent pairs of exponentials of the indicated rates, whose total expectation is finite. Shifting the argument by $4s^2$ simply reweights the mixture. All Gaussian exponents are positive.

Write $P_m h(x)=\mathbb E h(x-X/m)$ with periodic extension. Let $S(x)=x/\pi-1$ on $(0,2\pi)$ extended periodically. From its sine series, for a probability $`\nu=\sum_i w_i\delta_{y_i}`$ on at most $M$ points ($M$ a positive integer), with $\ast$ denoting integration against a translated measure as in $`S\ast\nu(x)=\sum_i w_iS(x-y_i)`$, the proposed cell function is

```math
V_M(x)=-M P_M(S\ast\nu)(x)
=\frac{2M}{\pi}\sum_{n\ge1}\frac{W(n/M)}n\sum_i w_i\sin(n(x-y_i)).
```

For the equally weighted grid starting at zero this is $r(Mx)$, where

```math
r(\phi)=\frac2\pi\sum_{n\ge1}\frac{W(n)}{n}\sin(n\phi)
=4c\sum_{j\ge0}\frac{q_j\sin\phi}{1-2q_j\cos\phi+q_j^2},
\qquad q_j=e^{-\lambda_j},\qquad R=\max_\phi r(\phi).
```

The series follows by summing geometric series. It is positive on $(0,\pi)$, negative on $(\pi,2\pi)$, and each summand decreases on $[\pi/2,\pi]$. Fix a maximizing $\phi=2\pi a$ with $`0<a\le1/4`$.

Sample a general cell at $y_i+\phi/M$ with probabilities $w_i$. In units of one grid pitch put $`z_i=My_i/(2\pi)`$ and

```math
f(x)=\int_{-a}^a 2\pi p(2\pi(x-t))\,dt.
```

Then

```math
\max V_M\ \ge\ \sum_i w_i V_M(y_i+\phi/M)
=M\sum_{i,j} w_iw_j\sum_{\ell\in\mathbb Z} f(z_i-z_j+\ell M)-2a. \tag{1}
```

Indeed the difference of two independent sites plus the symmetric noise is symmetric modulo the circle. For $d=\phi/M$, averaging $-S(d+t)$ and $-S(d-t)$ gives the indicator of circular distance less than $d$ from zero minus $d/\pi$, except at null endpoints. The grid gives equality in (1) with value $R$.

## 2. An interpolation lemma and its consequence

Use the line transform $\widehat h(t)=\int h(x)e^{-2\pi i tx}\thinspace dx$. For $`0<a\le1/4`$ and $`L>0`$ let

```math
g(x)=\frac{1}{2a}\int_{-a}^a e^{-L(x-t)^2}\,dt.
```

**Lemma.** There exists a continuous, real, even $h=O((1+|x|)^{-2})$ such that

```math
h\le g,\qquad h(n)=g(n)\quad(0\ne n\in\mathbb Z),\qquad
\widehat h(t)>0\quad (|t|<1),\qquad \widehat h(t)=0\quad (|t|\ge1).
\tag{2}
```

To deduce the result, first use $g$ in place of $f$ in the energy in (1). Periodize $h$ with period $M$. Its Fourier series is finite by (2), so

```math
\begin{aligned}
M\sum_{i,j}w_iw_j\sum_\ell g(z_i-z_j+\ell M)
&\ge \sum_{|k|<M}\widehat h(k/M)
 \left|\sum_i w_i e^{2\pi i k z_i/M}\right|^2
 +M(g(0)-h(0))\sum_i w_i^2\\
&\ge \widehat h(0)+g(0)-h(0).
\end{aligned}
```

We kept the extra diagonal term at $\ell=0$ and used $M\sum w_i^2\ge1$. On the grid every off-diagonal separation, including periodic copies, is a nonzero integer. The moments of orders $1,\ldots,M-1$ vanish and every weight is $1/M$, so both inequalities are equalities. Equality forces vanishing moments of orders $1,\ldots,M-1$. The matrix with rows $`(\sqrt{w_i} e^{ik y_i})_i`$ for $`0\le k<M`$ then has orthonormal rows and at most $M$ columns. It is square and unitary, so the weights are equal and distinct site differences are nonzero multiples of $2\pi/M$ modulo $2\pi$. This includes $M=1$.

By §1, $f$ is a positive mixture of the functions $g$ with the same $a$. Integrate the energy comparison by Tonelli on the two nonnegative energies. This proves $\max V_M\ge R$ and the stated rigidity once we prove (2).

## 3. Constructing the minorant

Write $\sigma(x)=\sin(\pi x)/(\pi x)$ with value one at zero. Set

```math
h_0=-2\sum_{n\ge1}(g(n)+n g'(n)),\qquad
h(x)=h_0\sigma(x)^2+
\sum_{n\ne0}\big[g(n)+(x-n)g'(n)\big]\sigma(x-n)^2. \tag{3}
```

This matches the required values. Pairing $n$ and $-n$ gives $O((1+|x|)^{-2})$ decay, since for $|n|\le |x|/2$ the paired derivative terms have the difference of the two reciprocals, and for larger indices the coefficients decay exponentially. Write $H=\widehat h$, $F=\widehat g$. The transform of $\sigma^2$ is $(1-|t|)_+$, and multiplication by $x$ differentiates the transform with factor $i/(2\pi)$. These identities may first be used in distributions. The derivative terms have cancelling endpoint jumps, yielding $H=0$ on $|t|\ge1$ and, for $0\le t\le1$,

```math
H(t)=(1-t)\left[h_0+2\sum_{n\ge1}g(n)\cos(2\pi nt)\right]
-\frac1\pi\sum_{n\ge1}g'(n)\sin(2\pi nt). \tag{4}
```

We use (3)–(4) directly when $L\ge13/4$, and dual formulas when $\beta=\pi^2/L\ge3$. The ranges overlap since $`\pi^2>39/4`$.

## 4. Narrow Gaussians, $L\ge13/4$

### Slopes and Fourier sign

Let $d_n=-g'(n)/g(n)$ for $n\ge1$. Then

```math
2Ln\ \ge\ d_n\ \ge\ \frac32L+\frac{33}{40}\ \ge\ \frac{57}{10}. \tag{5}
```

Indeed $d_n=2L(n-\bar t)$ with mean under density proportional to $e^{2Lnt-Lt^2}$ on $[-a,a]$. Here $0\le\bar t\le a$, sufficient for $n\ge2$. For $n=1$ remove $e^{-Lt^2}$ and extend to $[-1/4,1/4]$, both increasing the mean. Conditional on $|t|$ the mean is $|t|\tanh(2L|t|)$, an increasing function, which proves both comparisons. The new mean is $\frac14\coth(L/2)-1/(2L)$, giving $d_1\ge3L/2+1-L/(e^L-1)$ and hence (5), since $L/(e^L-1)$ decreases and is below $7/40$ at $13/4$.

With $`u=1-t>0`$ and $v=2\pi n u$, the contribution of index $n$ in (4), including its part of $h_0$, is

```math
2u g(n)\big[n d_n(1-\sin v/v)-(1-\cos v)\big]>0.
```

In fact $v(2+\cos v)\ge3\sin v$. For $0\le v\le\pi$ the difference has second derivative $\sin v-v\cos v\ge0$ and zero initial value and slope. For $v\ge\pi$ use $`v>3`$.

### Pointwise sign near a lattice point

For $x\ge0$ write (3) as $`\sum_{m\ge1} h_m(x)`$ by pairing and including the corresponding part of $h_0$. With $w=x-m$ the identity is

```math
h_m(x)=g(m)\sigma(w)^2
\left(\frac{2m^2}{x(x+m)}\right)^2
\left[1-(d_m-3/m)w(1+w/(2m))\right]. \tag{6}
```

Use limits at removable singularities. Choose the nearest **positive** integer $n$ to $x$, breaking ties arbitrarily. Write $u=x-n$, so $-1\le u\le1/2$. Terms with $`m<n`$ are nonpositive by (5)–(6). We show

```math
h_n(x)/g(x)\le 1-bu^2,\qquad
b=\begin{cases}1/8&u<0,\\5/2&u\ge0.\end{cases} \tag{7}
```

By Jensen's inequality applied to the tilted mean in (5), $g(n+u)/g(n)\ge e^{-d_n u-Lu^2}$. For an upper bound on the positive part of $h_n/g$ put $\xi=1/n$, $d=d_n$, $D=d-3\xi$, $J=1-Du(1+\xi u/2)$. It suffices to bound

```math
\frac{\sigma(u)^2 e^{du+Lu^2} J_+}
{(1+\xi u)^2(1+\xi u/2)^2}.
```

This increases with $\xi$ and decreases with $d$ on our ranges. Where $`J>0`$ the logarithmic derivatives in $\xi,d$, respectively, are

```math
u^2\left(\frac{2\xi}{1+\xi u}+\frac{\xi}{2+\xi u}
+\frac{3\xi/2+D(5/2+3\xi u/2)}{J}\right),
\qquad
-u^2\frac{\xi/2+D(1+\xi u/2)}{J}.
```

Use continuity at the boundaries. Set $\xi=1$, $d=3L/2+33/40$. The expression now decreases with $L$, since $J\le1+D(1+u/2)\le (3/2)(1/2+D(1+u/2))$. Thus set $L=13/4$, $d=57/10$. By the Euler product for $\sigma$, the squared product from index 3 on is at most $e^{-3u^2/4}$, since $`2(\pi^2/6-1-1/4)>3/4`$. Cancelling the first two factors against the denominator leaves the upper bound

```math
(1-u)^2(1-u/2)^2 [1-27u/10-27u^2/20]_+\,
 e^{57u/10+5u^2/2}. \tag{8}
```

Here are algebraic details verifying that (8) is at most $1-bu^2$. Let $A=1-u$, $B=2-u$, $C=20-54u-27u^2$, $E=1-bu^2$. On $`C>0`$ let $p_0$ be the ratio of (8) to $E$. Computing $`ABCE\thinspace p_0'/p_0`$ gives

```math
P=-2BCE-2ACE-54(1+u)ABE+(57/10+5u)ABCE+2buABC.
```

It vanishes at zero. The coefficients in increasing order of $(1+t)^6(P(u)/u)$ at $u=ht/(1+t)$ are as follows, after the indicated positive scaling.

| $h$ | $b$ | scale | coefficients |
|---|---|---|---|
| $-1$ | $1/8$ | $80$ | $-23168,-131136,-252052,-159800,51413,90501,24722$ |
| $1/2$ | $5/2$ | $640$ | $-63744,-669312,-2067056,-2829416,-1896862,-608659,-76350$ |

For $`u>0`$ the ratio decreases until the positive part vanishes. For $`u<0`$, Descartes’ rule of signs gives at most one interior critical point. The derivative is positive near zero, so the maximum is at an endpoint. The endpoint values are one at zero and $`(9\cdot47/20)e^{-16/5}/(7/8)<1`$ at $-1$. This proves (7).

### Controlling the terms to the right

For $m=n+k$, $k\ge1$, write $t=m-x=k-u$. Direct comparison of the integrands gives $g(m)/g(x)\le e^{-Lt(2m-t-1/2)}$. By (6), using $|\sigma(x-m)|=|u\sigma(u)|/t$,

```math
\frac{h_m(x)}{g(x)}
\le u^2\,\frac{(C_0m)^2}{T^2}(1+2LmT)e^{-LT(2m-T-1/2)}. \tag{9}
```

Use the following choices. The last column bounds the factor multiplying $u^2$ at $k=1,m=2,L=13/4$.

| range | $C_0$ | $T$ | upper bound |
|---|---|---|---|
| $`-1\le u<0`$ | $8/3$ | $k$ | $0.119$ |
| $0\le u\le1/4$ | $2$ | $k-1/4$ | $0.38$ |
| $1/4\le u\le1/2$ | $8/5$ | $k-1/2$ | $2.35$ |

Indeed $2|\sigma(u)|/x\le C_0$. For $`u<0`$ use $\sin(\pi v)\le4v(1-v)$ on $[0,1]$, from the chord bound for sine on $[0,\pi/4]$ applied to $1-\sin(\pi v)=2\sin^2(\pi(v-1/2)/2)$. Also $t\ge T$, $(1+2Lmt)/t^2$ decreases, and $t(2m-t-1/2)$ is at least its value at $T$. For the negative range check both endpoints $k,k+1$ by concavity, and for the other two ranges $t\le k\le m-1$.

The bound decreases with $L$ and $m\ge k+1$. The logarithmic derivatives are bounded above by $`1/L-T(2m-T-1/2)<0`$ and $`3/m-2LT<0`$, respectively. Use $L=13/4$, $m=k+1$. In each row successive terms in $k$ then have ratio at most $`(3/2)^3 e^{-(13/4)(9/2)}<1/100`$, since the exponent argument $T(2m-T-1/2)$ increases by at least $9/2$ and the prefactor grows at most as $m^3$. Summing (9) gives at most $bu^2$ in all cases. Together with (7) this proves $h\le g$.

## 5. Broad Gaussians, $\beta=\pi^2/L\ge3$

Here we divide both $g$ and $h$ by the same positive constant $\sqrt{\pi/L}$, so

```math
F(z)=e^{-\beta z^2}\frac{\sin(bz)}{bz},\qquad b=2\pi a\le\pi/2.
```

In this section $b$ denotes the frequency parameter. Put $`S_1(t)=\sum_{k\ge1}k F(k+t)`$ for $t\ge0$. The following two identities use $0\le u\le1$ and $\omega=2\pi x$.

```math
H(1-u)=\sum_{k\ge1} k\big[F(k-u)-F(k+u)+2uF'(k)\big], \tag{10}
```

```math
g(x)-h(x)=2\sigma(x)^2\int_0^\infty S_1''(t)\cos(\omega t)\,dt. \tag{11}
```

To see this, Poisson summation gives $`g(0)-h_0=\sum_{n\in\mathbb Z}(g(n)+ng'(n))=-2S_1'(0)`$. Applying it also to the two sums in (4) gives $`H(t)=\sum_{k\in\mathbb Z}(1+k)F(k+t)+2(1-t)S_1'(0)`$ on $[0,1]$, proving (10). On the right of (11) integrate twice by parts to obtain

```math
-2S_1'(0)\sigma(x)^2-8\sin^2(\pi x)\int_0^\infty S_1(t)\cos(\omega t)\,dt .
```

The transform of the second term is $`S_1(|t-1|)+S_1(|t+1|)-2S_1(|t|)`$. By shifting the sum this is $F(t)$ for $t\ge1$ and $F(t)-\sum_{k\in\mathbb Z}(1+k)F(k+t)$ on $[0,1]$. This proves (11) by evenness. All differentiated series here converge with Gaussian decay.

### Derivative bounds used in both signs

For $`z>0`$ put $r=1/(2\beta z^2)$, $U=bz$, and let brackets denote the average over $0\le v\le U$. Define

```math
P_j(z)=\frac{(-1)^j F^{(j)}(z)}{(2\beta z)^j e^{-\beta z^2}}.
```

Differentiating the integral of $\cos(bzt)$ over $0\le t\le1$ gives

```math
\begin{aligned}
P_3={}&(1-3r)\langle\cos v\rangle
+3(1-r)r\langle v\sin v\rangle-3r^2\langle v^2\cos v\rangle
-r^3\langle v^3\sin v\rangle,\\
P_4={}&(1-6r+3r^2)\langle\cos v\rangle+4(1-3r)r\langle v\sin v\rangle\\
&-6(1-r)r^2\langle v^2\cos v\rangle
-4r^3\langle v^3\sin v\rangle+r^4\langle v^4\cos v\rangle .
\end{aligned}
```

We will use the following bounds.

| quantity | range of $z$ | bound |
|---|---|---|
| $P_3$ | $[3/4,5/4]$ | $\ge 1/25$ |
| $`\lvert P_3\rvert`$ | $`[7/4,\infty)`$ | $\le 2$ |
| $P_4$ | $[1,3/2]$ | $\ge 1/50$ |
| $P_4$ | $[3/2,7/4]$ | $\ge 3/40$ |
| $P_4$ | $[7/4,2]$ | $\ge0$ |
| $P_4$ | $`[2,\infty)`$ | $\ge-1/2$ |

For $U\le\pi$ use $v^2\cos v\le v\sin v$, $v^3\sin v\le U^2v\sin v$, and $\langle v^4\cos v\rangle\ge-4\langle v^3\sin v\rangle$ by parts. Thus on $3/4\le z\le5/4$ the terms after the first in $P_3$ sum to at least

```math
r(3-6r-r^2 U^2)\langle v\sin v\rangle\ge0
```

since $r\le8/27$ and $rU\le\pi/9$. For $1\le z\le2$ the terms after the first in $P_4$ sum to at least

```math
r(4-18r-4(1+r)r^2 U^2)\langle v\sin v\rangle\ge0
```

since $r\le1/6$ and $rU\le\pi/12$. For $P_3$ the first coefficient is at least $1/9$. For $P_4$ it is at least $1/12$, and at least $5/9$ once $z\ge3/2$. Now use decreasing $\sin U/U$ up to $\pi$, with values at $5\pi/8,3\pi/4,7\pi/8$ exceeding $0.36,0.24,0.135$, respectively, by half-angle formulas.

For $z\ge7/4$ use $rU\le\pi/21$ in $|P_3|\le(1+rU)^3$. For $z\ge2$ use $r\le1/24$, $rU\le\pi/24$. We have $\sin U/U\ge-1/4$ by $\sin U\ge-(U-\pi)$ on $[\pi,4]$ and the absolute bound beyond 4. Thus $\langle v\sin v\rangle=\sin U/U-\cos U\ge-5/4$. Estimating remaining moments by $\langle v^j\rangle=U^j/(j+1)$ gives, for $q=\pi/24$,

```math
P_4\ge-\left(\frac14+\frac5{24}+2q^2+q^3+q^4/5\right)>-1/2 .
```

### Fourier sign

For $0\le u\le1/4$, the third derivative in $u$ in (10) is strictly positive. Indeed for each $z=1\pm u$ the leading $-F'''(z)$ dominates the absolute tail. In units of $(2\beta z)^3 e^{-\beta z^2}$ the tail is at most

```math
\sum_{k\ge2}2k\left(1+\frac{k-1}{3/4}\right)^3
 e^{-3((k-1)^2+3(k-1)/2)}<1/25.
```

The first term is below $0.03$ and consecutive ratios are below $1/100$. Since the value and first two derivatives vanish at $u=0$, (10) is positive on $(0,1/4]$.

For $1/4\le u\le1$, divide (10) by $F(1)\ge (2/\pi)e^{-\beta}$. The first term is at least

```math
e^{\beta u(2-u)}-e^{-\beta u(2+u)}-(4\beta+2)u
\ \ge\ e^{21/16}-e^{-27/16}-7/2>0.03 .
```

In fact $\sin(bz)/(bz)$ decreases on $[0,2]$ and $F'(1)/F(1)\ge-2\beta-1$. The derivative of $e^{\beta u(2-u)}/u$ has the sign of $2\beta u(1-u)-1$, positive at $1/4$ and changing sign once on this interval. Its minimum is therefore at an endpoint, namely $4e^{7\beta/16}$ at $1/4$ since $`e^{9\beta/16}>4`$. Thus the first and third terms together are at least $u(4e^{7\beta/16}-4\beta-2)$, whose parenthesis is positive and increasing for $\beta\ge3$.

For the tail use $F(2-u)\ge0$ and $|F'(k)|\le(2/k+2\beta k)e^{-\beta k^2}$. Its possible loss after division is at most

```math
\frac{\pi}{2}\sum_{k\ge2}(12k^2+4k+1)e^{-3(k^2-1)}<1/80.
```

Here the shifted terms $F(k-u)$ for $k\ge3$ are bounded using $k-1$ as index, and $\beta e^{-\beta(k^2-1)}$ decreases for $\beta\ge3$. The first term is below $0.012$ and the ratios are below $1/100$. This proves the strict Fourier sign.

## 6. Broad Gaussians, pointwise sign

By two more integrations by parts, for $\omega\ne0$,

```math
\omega^2\int_0^\infty S_1''(t)\cos(\omega t)\,dt
=\int_0^\infty S_1^{(4)}(t)(1-\cos(\omega t))\,dt. \tag{12}
```

The right side is nonnegative. We give details since a pointwise assertion $F^{(4)}\ge0$ on the entire tail would be too strong.

Keep the $k=1$ term on $0\le t\le3/4$ as the positive contribution, and discard its nonnegative part on $`3/4<t<1`$. Use the lower bound $P_4\ge-1/2$ for all remaining terms. To control their integrals, change variable $t=d v$ and use $1-\cos(d\omega v)\le d^2(1-\cos(\omega v))$ for positive integers $d$. In units of

```math
(2\beta(1+v))^4 e^{-\beta(1+v)^2}(1-\cos(\omega v))\,dv,
```

the loss from index $k$ is bounded by

```math
E_{d,k}(v)=\tfrac12 d^3 k
 \left(\frac{k+dv}{1+v}\right)^4
 e^{-3((k+dv)^2-(1+v)^2)}.
```

This decreases in $v\ge0$ by the logarithmic derivative of $z^4 e^{-3z^2}$, negative and decreasing on $z\ge1$. Use the following partition, with the last column bounding the first term at the smallest $v$.

| original $t$ | indices | $d$ | new $v$ | first term bound |
|---|---|---|---|---|
| $[0,3/4]$ | $k\ge2$ | $1$ | $[0,3/4]$ | $`E_{1,2}(0)<0.002`$ |
| $(3/4,3/2)$ | $k\ge2$ | $2$ | $(3/8,3/4)$ | $`E_{2,2}(3/8)<0.000006`$ |
| $`[1,3/2)`$ | $k=1$ | $2$ | $`[1/2,3/4)`$ | $`E_{2,1}(1/2)<0.067`$ |
| $`[d/2,(d+1)/2)`$ | $k\ge1$ | each $d\ge3$ | within $[1/2,3/4]$ | $`E_{3,1}(1/2)<0.00065`$ |

At the given lower endpoints the ratio on incrementing $k$ is at most $`2(3/2)^4e^{-15}<1/100`$. In the last row incrementing $d$ at $v=1/2$ gives ratio at most $`(4/3)^3(6/5)^4 e^{-33/4}<1/100`$. Thus the first two rows cost at most $`(0.002+0.000006)/0.99<1/50`$ together. For $v\ge1/2$ the total including the last two rows is at most

```math
(0.002+0.000006)/0.99+0.067+0.00065/0.99^2 <3/40.
```

These are covered by the positive term $P_4(1+v)$ in the two respective ranges. This proves (12) has nonnegative right side for every frequency. Equation (11) and continuity at zero prove $g\ge h$, completing the lemma and the cell theorem.

## 7. The physical lower bound

We include the limiting argument for the posed $`s>0`$. Let $\langle\cdot\rangle$ now denote the circular mean. For physical context, the short junction and parallel phase conventions come from [Seoane Souto, Leijnse and Schrade, Eqs. (4) and (12)](https://arxiv.org/pdf/2205.04469v1). Here the origin is shifted by $\pi$, the current unit is $e\Delta/\hbar$, $2k_BT/\Delta=c/N$ and the transparency is $1-s^2/N^2$. For integers $`N>s`$ the problem uses a probability $\mu$ on at most $N$ points and $I=f_N\ast\mu$, where

```math
f_N(x)=-(1-s^2/N^2)\cos(x/2)\frac{\sin(x/2)}{D(x)}
\tanh(ND(x)/c),\qquad
D(x)^2=\sin^2(x/2)+(s/N)^2\cos^2(x/2).
```

The objective $b_N$ is the infimum of $B=-\min I$ subject to $\max I\ge2/\sqrt N$. Let $f_\infty(x)=-\cos(x/2)$ on $(0,2\pi)$ extended periodically, and $k(x)=|\sin(x/2)|/2$. Then

```math
df_\infty=k\,dx-2\delta_0,\qquad k'=-f_\infty/4,\qquad
\langle k\rangle=1/\pi.
```

We first verify the uniform approximation

```math
\lVert f_N-P_N f_\infty\rVert_\infty=O(N^{-2}\log N). \tag{13}
```

By differentiating $G$, $p(u)\sim 2s^2/|u|^3$ and $|up'(u)|/p(u)$ is bounded (the differentiated hyperbolic corrections decay exponentially). Thus $X$ has finite first absolute moment, tail probability $O(T^{-2})$ and truncated second moment $O(\log(2+T))$. On $|x|\le\pi$ the singular part $-\mathrm{sgn}(x)$ on the line smooths to $-G(Nx)$. The remainder $f_\infty(x)+\mathrm{sgn}(x)$ has Lipschitz derivative on $[-3\pi/2,3\pi/2]$ after removing its discontinuity convention at zero. Taylor expansion on $|X|\le N\pi/2$, symmetry and the tail bound give

```math
P_N f_\infty(x)=-G(Nx)+\mathrm{sgn}(x)(1-\cos(x/2))+O(N^{-2}\log N).
```

For $0\le x\le\pi$ set $z=Nx$, $y=2N\sin(x/2)$, $b=4s^2\cos^2(x/2)$, and $`L_0(y,b)=y A_0(y^2+b)`$. Then $`f_N=-(1-s^2/N^2)\cos(x/2)L_0(y,b)`$. For $0\le b\le4s^2$,

```math
|1-L_0|+|\partial_b L_0|\le C(1+y)^{-2},\qquad
|\partial_y L_0|\le C(1+y)^{-3}.
```

These follow by differentiation for $y\ge1$ and smoothness at bounded arguments. Since $y$ is comparable to $z$, $|y-z|\le C z^3/N^2$ and $|b-4s^2|\le C z^2/N^2$, replacing $L_0$ by $G(z)$ costs $O(N^{-2})$. Also $(1-\cos(x/2))(1-G(z))=O(N^{-2})$. This proves (13) by oddness.

Take any feasible sequence along which $NB$ is bounded. Put

```math
J=f_\infty\ast\mu,\quad K=k\ast\mu,\quad F_0=P_NJ,\quad D_0=-\min F_0.
```

Here $D_0=B+o(N^{-1})$ and $\max F_0\ge 2/\sqrt N-o(N^{-1})$. Use right limits and ordinary Lebesgue norms. We have $dJ=K\thinspace dx-2\mu$, $0\le K\le1/2$, $K'=-J/4$, $`F_0'\le P_NK`$. Mean zero gives $`\lVert F_0\rVert_1\le4\pi D_0`$. Translation of $J$ costs at most its variation $4$ times the displacement in $L^1$. Thus

```math
\lVert J\rVert_1=O(N^{-1}),\qquad K=1/\pi+O(N^{-1}),\qquad
\lVert J\rVert_\infty=O(N^{-1/2}).
```

The second estimate uses the derivative and prescribed mean of $K$, and the third uses the upward slope bound $1/2$. A positive height $h$ forces values at least $h/2$ over length $h$ to the left, with the corresponding right interval for a negative value. A stronger one-sided estimate is $\inf J\ge-C N^{-5/6}$. Indeed at $x+T/N$ with $T=N^{1/6}$, $F_0$ averages values at most $J(x)+T/N$ on $|X|\le T$, with excess on the complement costing at most $2\lVert J\rVert_\infty O(T^{-2})$. Use $`F_0\ge-D_0`$.

Rotate a maximum of $F_0$ to zero. For $\delta=N^{-1/4}$ choose a smooth cutoff $0\le\chi\le1$ zero on $|x|\le\delta$, one for $2\delta\le |x|\le\pi$, and with derivative bounded by $C/\delta$. Set $Y=\chi(J+D_0)$. The commutation error between $P_NY$ and $`\chi(F_0+D_0)`$ is bounded by $`\lVert\chi'\rVert_\infty\lVert J+D_0\rVert_\infty\mathbb E|X|/N=O(N^{-5/4})`$. The nonnegative $`F_0+D_0`$ dominates a triangle immediately to the left of zero of height $`H=\max F_0+D_0`$ and slope $q=1/\pi+O(N^{-1})$ chosen above $F_0'$. Its base $H/q=O(N^{-1/2})$ fits in the cut and its contribution to the mean is $H^2/(4\pi q)\ge1/N-o(1/N)$. Hence

```math
\min P_NY\ge-o(1/N),\quad
\langle Y\rangle\le D_0-1/N+o(1/N),\quad Y\ge-C N^{-5/6}. \tag{14}
```

Write $dY=a_0\thinspace dx-2\chi\mu$ with $`a_0=\chi K+\chi'(J+D_0)`$. Take $`q_0=1/\pi+C_0N^{-1/4}\ge a_0`$ for a large fixed constant. The nonnegative correction $`(q_0-a_0)\thinspace dx`$ has mass $O(N^{-1/4})$ by the cutoff length and the bound on $K$. Move it to the right endpoints of $m=\lceil N^{4/5}\rceil$ consecutive arcs of equal correction mass, obtaining $\eta$ (use zero for zero mass). Define

```math
dZ=q_0\,dx-2\chi\mu-\eta .
```

Choose its constant so that $Z-Y$ is the cumulative rounding discrepancy from the initial cut, of sup norm $O(N^{-1/4}/m)=o(1/N)$. The total downward jump mass is $2\pi q_0$, so $Z=\langle Z\rangle+\pi q_0 S\ast\nu$ for a probability on at most $M=N+m$ sites.

For $\rho=M/N$, bounded $|up'(u)|/p(u)$ gives $\rho p(\rho u)\ge(1-\epsilon)p(u)$ uniformly with $\epsilon=O(N^{-1/5})$, by integrating on log scale. Thus $P_M$ contains $(1-\epsilon)P_N$ plus a nonnegative convolution of mass $\epsilon$. By (14) and $`1/5+5/6>1`$,

```math
-o(1/N)\le\min P_M Z
\le\langle Z\rangle-\pi q_0 R/M
\le D_0-1/N-\pi q_0 R/M+o(1/N).
```

The middle bound is the cell theorem. As $M/N\to1$, this gives $\liminf N b_N\ge1+R$ by taking near minimizers along any subsequence of finite lower limit.

## 8. Attaining the bound

Start from $T(x)=S(Nx)/N$, with right limits. Then $\min P_N T=-R/N$ by the grid formula. Let $\ell$ be $2\pi/\sqrt N+N^{-2/3}$ rounded up to a multiple of $2\pi/N$. On $`[0,\ell)`$ replace $T$ by $T(0+)+x/\pi$, leaving the rest unchanged. The added function $E$ is nonnegative and $\gamma=\langle E\rangle=\ell^2/(4\pi^2)+O(\ell/N)=1/N+o(1/N)$. Put $J_0=T+E-\gamma$. It has zero mean, $L^1$ norm $O(N^{-1})$, sup norm $O(N^{-1/2})$, and downward jumps of size at least $2/N$ on at most $N$ sites. In particular

```math
\min P_NJ_0\ge -R/N-\gamma,\qquad
P_NJ_0(\ell-N^{-3/4})\ge 2/\sqrt N+N^{-2/3}/\pi-O(N^{-3/4}).
```

For the second bound, on $|X|\le N^{1/4}/2$ the sampled point is inside the ramp at distance $O(N^{-3/4})$ from its end. The complementary event costs $O(N^{-1})$.

Take $`K_0'=-J_0/4`$ periodically with mean of $K_0$ equal to $1/\pi$. Then $K_0=1/\pi+O(N^{-1})$. The signed measure $`\mu_0=(K_0\thinspace dx-dJ_0)/2`$ has total mass one and gives $`f_\infty\ast\mu_0=J_0`$. Indeed $`j=f_\infty\ast\mu_0-J_0`$ and $`h=k\ast\mu_0-K_0`$ satisfy $j'=h$, $h'=-j/4$ and no nonzero solution is $2\pi$ periodic.

The atoms are positive and the remaining density $(K_0-1/\pi)/2$ is $O(N^{-1})$. Move the signed density in each gap to its right endpoint. Each change is $O(N^{-3/2})$ since the largest gap is $O(N^{-1/2})$. Hence this gives a nonnegative probability $\mu_N$ on at most $N$ sites for all sufficiently large $N$. Uniformly in $x$ the error in $`f_\infty\ast\mu_0`$ is $O(N^{-3/2})$. On gaps avoiding the jump of $y\mapsto f_\infty(x-y)$ use half the largest gap times the total variation of the density measure, and on the at most two gaps touching the jump use twice their absolute density mass. After $P_N$ and (13) these errors are $o(1/N)$. The forward margin survives and $\limsup N b_N\le1+R$, as required.

## Verification scope

Run `python3 -IS -W error verify_all.py` with Python 3. The standard-library checker recomputes the algebra and rational bounds in the sign estimates, including the endpoint and geometric tail comparisons. It also tests the interpolation identity on exact rational data and rejects deliberately changed inputs. Exponential comparisons use the positive Taylor polynomial through degree 80 as a lower bound for positive arguments and its reciprocal as an upper bound for decay. The analytic argument above handles the continuous variables, infinite sums, arbitrary cell sizes and the device limit. The checker is a companion to that argument and does not formally verify the proof.
