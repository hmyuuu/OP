# Adaptive Gaussian partitions for cyclic rainflow damage

## Result and scope

For [Physics Commons PC-90402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90402), I obtain the following **partial result** with natural logarithms.

```math
\quad 2.28209<K<11.467294.\quad
```

In fact, for every integer cutoff $N\ge1$ and every nonzero admissible spectrum,

```math
\frac{D(v)}{128 S(v)^2}>
\frac{2.28209}{\log N+38\log 4}.                                      \tag{1}
```

For the full power law $v_k=k^{-3/2}$ I obtain

```math
\liminf_{N\to\infty}\frac{(\log N)D(v)}{128S(v)^2}>12.884.             \tag{2}
```

Consequently this power law is **strictly suboptimal**. Section 7 gives a wider class excluded by the same argument.

The [proposal by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3441) and their [pinned research note, Sections 3–13](https://github.com/DelicateNorman/spectral-rainflow-limit/blob/02fd503ea3ad30927f8e6c59cf0bcec63823855f/proof.md) give $`0.3723<K<11.468`$, prove existence and identify a fractional Brownian constant for the power law. I reproduce the needed cyclic identities and convergence argument in Sections 1 and 8. The small improvement on the upper side uses their construction with ratio 1240 in place of 1296. The lower estimates in Sections 2–7 use new adaptive partitions. They leave a factor of about 5.0249, so the requested factor 1.10 is open here.

The normalization is the one in the question, motivated by the [Lutes–Larsen method](https://doi.org/10.1061/%28ASCE%290733-9445%281990%29116%3A4%281149%29) and the [review by Zorman, Slavič and Boltežar](https://doi.org/10.1016/j.ymssp.2023.110149). No accuracy assumption about the engineering approximation enters the proof.

### Outline

Pool all the ranges across the Gaussian ensemble and ask how much total range can be collected at a given *mean* cycle count. A filtered Gaussian sign sequence selects turning points. Independent frequency bands then move each selected point successively toward crests or troughs, within a time budget that preserves order. This gives an explicit bound for the pooled ranges. To make the bound uniform, a fourth-power inequality converts it to a quadratic form on the log frequencies. Its kernel has a certified lower bound by a sum of autocorrelations. This last step permits arbitrary atoms, gaps and vanishing weights without optimizing over a frequency grid.

## 1. Convention and a deterministic identity

Let $T=2\pi$ and

```math
X(t)=\sum_{k=1}^N\sqrt{v_k}\,G_k(t),\qquad
G_k(t)=A_k\cos kt+B_k\sin kt
```

with all $`A_k,B_k`$ independent standard normals and $v_k\ge0$. Write
$`S=\sum_k\sqrt{k}\,v_k`$, $D=\mathbb E\sum r_i^4$ and
$`m_N=\inf_{S=1} D/128`$. The target is $`K=\lim_{N\to\infty}(\log N)m_N`$. Rescaling by a scalar multiplies $S$ by its square and $D$ by its fourth power. A single tone has $k$ ranges $2\sqrt{v_k}R$, where $R$ is standard Rayleigh with $\mathbb E R^4=8$.

The $r_i$ are full cyclic ranges. On the alternating extrema list delete the endpoints of a shortest edge, recording its length, and count the last pair once. Constants have no ranges. A nonconstant trigonometric polynomial of degree at most $N$ has at most $N$ ranges by counting derivative zeros. For $c\ge0$ let $V_c$ be the supremum over cyclic samples of the sum of $(|\Delta X|-c)_+$, including the closing edge. Pathwise,

```math
V_c=2\sum_i(r_i-c)_+,\qquad
\sum_i r_i^4=6\int_0^\infty c^2 V_c\,dc.                               \tag{3}
```

Here are details also needed when cutting across periods. Up to sign, consecutive heights $a,b,d,e$ with $b,d$ deleted satisfy $`a\le d<b\le e`$. The new edge is at least as long as the deleted edge, so deletion lengths are nondecreasing. Delete all pairs of range at most $c$ and sample the remaining vertices. Thereafter each deletion decreases the sum of edge excesses by $2(b-d-c)$, with the analogous count at the final pair. This proves the lower bound, including the case of an empty list.

For the other direction, construct a periodic $y$ within $c/2$ of the path. Move the last two heights toward each other by $c/2$ each, stopping at their midpoint if necessary. Restore deleted pairs in reverse order. For $`b-d>c`$ assign $b-c/2,d+c/2$, adding $2(b-d-c)$ to total variation since the assigned exterior heights $a',e'$ satisfy $`a'\le d+c/2<b-c/2\le e'`$. Otherwise assign both a common point in $[b-c/2,d+c/2]$ between $a'$ and $e'$. This intersection exists since $a'\le d+c/2$ and $e'\ge b-c/2$. Interpolate in the original height on each monotone piece. Thus $`\mathrm{TV}(y)=2\sum(r_i-c)_+`$, which bounds every sampled sum by the triangle inequality. Integrating gives (3). In particular any ordered sample in $m$ full periods has sum of excesses at most $mV_c$ by repeating $y$. Repeating an optimal sample attains equality for the cyclic problem on those periods.

## 2. A bound using the distribution of all ranges

Define $f$ on $(0,\infty)$ as the nonincreasing rearrangement of the random list padded with zeros, using probability times counting measure. Equivalently the length of $`\{f>c\}`$ is $`\mathbb E\#\{i:r_i>c\}`$ for $c\ge0$. Then

```math
D=\int_0^\infty f(j)^4\,dj,\qquad
F(j)=\int_0^j f(t)\,dt
=\inf_{c\ge0}\left(jc+\tfrac12\mathbb E V_c\right).                  \tag{4}
```

Indeed the excess integral $\int(f-c)_+$ is half the expected variation, and taking a threshold at the $j$-th quantile gives equality, also for atoms. All moments here are finite since the maximum range is bounded by twice the sum of tone amplitudes. In particular $F$ is concave and constant beyond $N$.

Define the scale-dependent quantity

```math
Z(s)=\frac{s^{1/4}}{\sqrt{2\pi}}\sup_{j>0}\frac{F(j)}{\sqrt{s^2+j^2}},
\qquad W=\frac{16\sqrt3}{27}.
```

The following integral estimate lets each test use a different mean cycle count $j$.

```math
\int_0^\infty Z(s)^4\,\frac{ds}{s}\le \frac{W}{4\pi^2}D.              \tag{5}
```

Assume $`S>0`$. Put $`u=jf(j)/F(j)\in[0,1]`$ almost everywhere. For fixed $s$, bound the supremum of $F(j)^4/(s^2+j^2)^2$ by the integral of the positive part of its derivative in $j$, starting from zero. Integrating in $s$ by Tonelli and setting $s=jx$ gives the upper bound

```math
4\pi^2\int Z^4\,d\log s
\le\int_0^\infty \frac{F(j)^4}{j^4}\,w(u)\,dj,\qquad
w(u)=4\int_0^\infty\frac{(u-1/(1+x^2))_+}{(1+x^2)^2}\,dx.
```

We claim that for $0\le u\le1$,

```math
w(u)\le W u^4+\left(2\pi/3-3\sqrt3/2\right)(u-3/4).                  \tag{6}
```

With $x=\tan\theta$ the integral is $`4\int_{\arccos\sqrt u}^{\pi/2}(u-\cos^2\theta)\cos^2\theta\,d\theta`$. Thus $w(3/4)=3\sqrt3/16$, $w'(3/4)=2\pi/3-\sqrt3/2$, $w(1)=\pi/4$ and $w''(u)=2\sqrt{u/(1-u)}$. The left minus the right in (6) has a double zero at $3/4$ and negative endpoint values (at 1 the difference is $\pi/12-47\sqrt3/216$). Its second derivative has signs $+,-,+$ since $u^3(1-u)$ has a unique maximum at $3/4$ above $1/(36W^2)$. It is therefore nonpositive on the central concave interval by tangency and on the two convex intervals by their endpoint values.

The linear term integrates to zero since $(F^4/j^3)'=4(F^4/j^4)(u-3/4)$. The boundary terms vanish at infinity by boundedness and at zero by $F(j)^4/j^3\le\int_0^j f^4$. One can integrate (6) first on compact subintervals and then take limits. This proves (5).

We will also use

```math
\int_0^\infty \left(\frac{F(j)}{j^{3/4}}\right)^4\,d\log j
\le (4/3)^4D.                                                         \tag{7}
```

Indeed $`F(j)/j=\int_0^1 f(tj)\,dt`$, so Minkowski in $L^4(dj)$ gives the factor $\int_0^1t^{-1/4}dt=4/3$ before taking fourth powers.

## 3. Selecting and shifting turning points

This is the main probabilistic construction. Use the notation

```math
L(z)=\frac{\sin(\pi z)}{\pi z},\quad L(0)=1,\qquad
P_b(z)=\prod_{\ell\ge0} L(z/b^\ell),\quad b>1.
```

All arguments used below in $P_b$ lie in $`[0,1)`$, and the product converges by the quadratic estimate for $1-L$. Fix a grid step $`h>0`$, a center frequency $\lambda$ satisfying

```math
\frac{\pi}{\lambda}\frac{b}{b-1}=\frac h2,
```

and a cut $`0<\beta<1`$ with $`b \beta<2`$ and $`\beta\lambda h<2\pi`$. Use low frequencies $`k<\beta\lambda`$ and high bands

```math
I_i=[\beta\lambda b^i,\beta\lambda b^{i+1}),\qquad i=0,1,\ldots
```

intersected with the allowed integers. In these sets and all the following sums we may omit any frequencies. This means they are unused in selecting the sample, so their independent centered contributions to its signed expectation vanish.

For real weights on the low tones with $\sum w_k^2=1$, form the sign $\eta_n$ of

```math
Y_n=\sum_{k\ {\rm low}}w_k
\frac{G_k((n+1)h)-G_k(nh)}{2\sin(kh/2)} .
```

Each normalized difference is standard normal, and successive ones for a given tone have correlation $\cos(kh)$. Hence

```math
p=\Pr(\eta_{n-1}\ne\eta_n)=\frac{1}{\pi}\arccos\left(\sum w_k^2\cos(kh)\right),
\qquad j=\frac{\pi p}{h}.                                             \tag{8}
```

For the sign formula, project a rotationally invariant standard Gaussian onto two unit vectors with the given inner product. The opposite-sign sectors have total angle twice the angle between the vectors.

Define

```math
H_i=\sum_{k\in I_i}v_k
\left[L\left(\frac{k}{\lambda b^i}-1\right)
P_b\left(\frac{k}{\lambda b^{i+1}}\right)\right]^2.
```

The test gives

```math
\boxed{
F(j)\ge
\frac{\pi}{h}\sqrt{\frac2\pi}
\sum_{k\ {\rm low}}2\sin(kh/2)\sqrt{v_k}\,w_k P_b(k/\lambda)
+2j\sqrt{\frac\pi2}\sum_i\sqrt{H_i}.
}                                                                      \tag{9}
```

**The sample and its cost.** Retain a vertex at $nh$ whenever the signs change, giving it sign $`\epsilon=(\eta_{n-1}-\eta_n)/2=\pm1`$. It will be shifted by at most $h/2$. The vertices remain ordered, and their signs alternate. For a finite run of $M$ grid intervals, take the endpoints unshifted and assign direction $\eta_n$ to interval $n$. After shifting the interior vertices the signed sum of directed increments is the two endpoint terms plus twice the sum of the signed shifted heights. Equal consecutive directions telescope, leaving at most one more edge than the number of sign changes. The signed sum minus $c$ per remaining edge is bounded by the sampled sum of excesses on this shortened list. Coincidences cause no problem since a zero increment has zero excess.

Fit $M=\lfloor mT/h\rfloor$ intervals into $m$ periods. By Section 1 the last sum is at most $mV_c$. The expected endpoint contributions divided by $m$ vanish. The expected number of interior changes divided by $2m$ tends to $j$. Thus half the expected directed sum per period in the limit is at most $jc+\mathbb E V_c/2$ for every $c\ge0$. Take the infimum as in (4). Stationarity alone suffices here, with no requirement on $h/T$.

**One shift.** At the current location $t$ of a selected vertex use the next independent band $I_i$, writing $\lambda_i=\lambda b^i$. Conditional on the lower bands and the location, express its signed tones as

```math
\epsilon G_k(t+d)=U_k\cos(kd)+V_k\sin(kd).
```

The pairs are independent standard Gaussian pairs by rotation. Put

```math
a_k=\sqrt{v_k}\,L(k/\lambda_i-1)P_b(k/\lambda_{i+1}).
```

When $`H_i>0`$, the vector $`\sum_{I_i}a_k(U_k,V_k)/\sqrt{H_i}`$ has independent standard normal coordinates. Write it as $R(\cos\phi,\sin\phi)$ with angle uniform on $[-\pi,\pi]$ independent of $R$, and move by $d=\phi/\lambda_i$. The radius has density $r e^{-r^2/2}$ on $`r>0`$ and mean $\sqrt{\pi/2}$. A band with $H_i=0$ can use a fresh uniform angle. In the parameter ranges above, any retained nonzero variance in a high band makes $`H_i>0`$.

For a fixed vertex the shifts are conditionally uniform given the entire past of that vertex and all earlier bands. Their total absolute size is bounded by $h/2$. We may keep using independent uniform shifts for empty bands forever. The sum converges absolutely. Correlations between different vertices are immaterial because the directed reward is a sum. For a tone $k$ the subsequent shifts after stage $i$ multiply its conditional expected contribution by $`P_b(k/\lambda_{i+1})`$, from the characteristic functions of the uniform shifts. Gaussian projection gives the conditional mean of $`(U_k,V_k)`$ given the selected vector as $`a_k R(\cos\phi,\sin\phi)/\sqrt{H_i}`$, since the orthogonal residual is independent. Averaging the factor $\cos((k/\lambda_i-1)\phi)$ gives $L(k/\lambda_i-1)$. Thus the band contributes $\sqrt{\pi/2}\sqrt{H_i}$ in expectation at each signed vertex. There are $2j$ such vertices per period in expectation in the limit.

**Low reward.** Conditional on the low data all shifts together multiply each low tone at a selected vertex by $P_b(k/\lambda)$ in expectation. Hence its contribution can be computed on the original grid with this attenuation, telescoping back to the directed increments. For jointly centered Gaussian $Y,U$ with $\mathbb E Y^2=1$, $`\mathbb E[\mathrm{sign}(Y)U]=\sqrt{2/\pi}\,\mathbb E[YU]`$ by projection. Apply this to $Y_n$ and the attenuated low increment. Its covariance with $Y_n$ is $`\sum 2\sin(kh/2)\sqrt{v_k}\,w_kP_b(k/\lambda)`$. There are asymptotically $2\pi/h$ grid intervals per period, and we take half the reward. This gives the first term of (9) and completes its proof.

## 4. From the test to a quadratic form

Use the following fixed choices for every $`s>0`$,

```math
h=\frac{\pi}{90s},\qquad b=4,\qquad \lambda=240s,\qquad
\beta=\frac7{20}.
```

Only the first 28 high bands are needed. Let $x=k/s$, $`\omega_k=\sqrt{k}\,v_k`$, and put

```math
\begin{aligned}
l(x)&=L(x/180),\\
q(x)&=\mathbf 1_{0<x<84}\frac{x^{3/2}}{1+x^2}
                 [l(x)P_4(x/240)]^2,\\
p_0(x)&=q(x)\frac{x^2 l(x)^2}{1+x^2},\\
v_*(x)&=\mathbf 1_{84\le x<336}\,x^{-1/2}
                [L(x/240-1)P_4(x/960)]^2.
\end{aligned}
```

Functions with indicators are set to zero outside the indicated supports. Write

```math
Q=\sum \omega_k q(k/s),\quad B_0=\sum \omega_k p_0(k/s),\quad
J_i=\sum \omega_k\,2^{-i}v_*(k/(4^i s)),\quad 0\le i<28 .
```

In particular $`J_i=s^{1/2}H_i`$ and $B_0\le Q$.

For $`Q>0`$ choose the unit vector $w$ proportional to

```math
\frac{\sqrt{v_k}\,\tilde k\,P_4(k/\lambda)}{s^2+k^2},
\qquad \tilde k=2\sin(kh/2)/h=k l(x),\qquad k<84s .
```

The count (8) satisfies

```math
\sum w_k^2\tilde k^2\le j^2\le\sum w_k^2 k^2.
```

Indeed $2\sin(jh/2)/h=(\sum w_k^2\tilde k^2)^{1/2}$ and $\sin t\le t$ for $t\ge0$. For the upper bound use Jensen for $\cos\sqrt y$ on $0\le y\le\pi^2$, convex since $\sin t-t\cos t\ge0$ there for $t=\sqrt y$. All low angles satisfy $`kh<\pi`$.

Insert (9) in $Z$. In its denominator we may replace $j^2$ by $\sum w_k^2 k^2$, and in its high numerator replace $j$ by $(\sum w_k^2\tilde k^2)^{1/2}$. To make the two normalizations explicit, set $d_k=s^2+k^2$ and $`g_k=\sqrt{v_k}\tilde k P_4(k/\lambda)`$ on the low tones. Then $w_k$ is proportional to $`g_k/d_k`$. The low term becomes

```math
s^{1/4}\frac{\sum g_kw_k}{(\sum d_kw_k^2)^{1/2}}
=s^{1/4}\left(\sum g_k^2/d_k\right)^{1/2}=\sqrt Q .
```

The squared ratio multiplying the high contribution is

```math
\frac{\sum \tilde k^2 w_k^2}{\sum d_k w_k^2}
=\frac{\sum (g_k^2/d_k)(\tilde k^2/d_k)}{\sum g_k^2/d_k}
=\frac{B_0}{Q},
\qquad
\frac{\tilde k^2}{d_k}=\frac{x^2 l(x)^2}{1+x^2}.
```

We obtain

```math
Z(s)\ge\sqrt Q+\sqrt{B_0/Q}\sum_{i=0}^{27}\sqrt{J_i}.                   \tag{10}
```

For $i=0,\ldots,8$ take $E_i$ successively equal to

```math
(6,9.9,17.7,15,11.9,7.8,4.5,3.4,3.1),
```

and for $`9\le i<28`$ take $E_i=3(7/10)^{i-9}$. Let $`e_i=4^iE_i`$. With any positive $a_i$ put

```math
c_i=6+8/a_i-\frac{(4-4/a_i^2)^2}{4(1+e_i)} .
```

The verifier takes the left endpoint after 56 bisections on $[0,1]$ for $`(1+e_i)a_i^3+2a_i^2=2`$, and checks $`c_i>0`$. I claim

```math
Z(s)^4\ \ge\ Q^2+\sum_{i=0}^{27}(c_i B_0 J_i-e_iJ_i^2).               \tag{11}
```

This is immediate for $Q=0$ or $B_0=0$ (use (10) if $`Q>0`$). Otherwise retain in (10) to the fourth power the constant and all terms involving just one high band. For $`J_i>0`$ write $`t=\sqrt{B_0 J_i}/Q`$. The terms for $i$, plus $`e_iJ_i^2`$, divided by $`B_0J_i`$ are at least

```math
4/t+6+4t+(1+e_i)t^2\ge c_i
```

since $`J_i/B_0\ge t^2`$. The last inequality follows from $`4/t\ge 8/a_i-4t/a_i^2`$ and minimizing the resulting quadratic. Zero terms are harmless.

## 5. The kernel certificate for arbitrary spectra

For functions of $`x>0`$ write

```math
[f,g](d)=\int_{\mathbb R} f(e^u)g(e^{u+d})\,du .
```

Integrate (11) against $ds/s$. On expanding the sums, set $u=\log(k/s)$ and symmetrize in the two frequencies. For $d\ge0$ the resulting even kernel is

```math
R(d)=[q,q](d)
+\frac12\sum_{i=0}^{27}c_i2^{-i}[p_0,v_*](d-i\log 4)
-\sum_{i=0}^{27}E_i[v_*,v_*](d).                                    \tag{12}
```

The factor $1/2$ occurs because the low-to-high term with the reversed ordering vanishes, by separation of the supports. The negative terms have both orderings, and their shifts cancel. All integrals are finite. Thus

```math
\frac{W}{4\pi^2}D\ge
\sum_{k,l}\omega_k\omega_l R(|\log k-\log l|).                                  \tag{13}
```

We construct a function below $R$ equal to a sum of autocorrelations of functions supported on intervals of length at most $T_0=38\log4$. Its integral on the **whole line** exceeds $7.59453$. The finite calculation is implemented in `verify_all.py`. In particular, all frequency pairs, including arbitrarily close pairs and ratios far beyond the mesh, are covered.

### Step functions and continuous separations

Set $n=2048$, $\Delta=(\log4)/n$. Use the log cells with edges $x=84\cdot4^{j/n}$ for $-10n\le j\le n$. For $q,p_0$ discard $`x<84/4^{10}`$ and use lower step values on the $10n$ low cells. For $`v_*`$ use lower and upper step values on the $n$ high cells. Denote these arrays by $`q_-,p_-,v_-,v_+`$, padding by zero as needed. The endpoint conventions have no effect on integrals. The factor $x^{3/2}/(1+x^2)$ has an interior maximum only, so the lesser endpoint value bounds it below. For $p_0$ use the left endpoint for $x^2/(1+x^2)$ and the lower cell bound for $l(x)^2$. The other factors are enclosed directly by the interval rules in Section 9.

Use the lower steps in the positive terms of (12) and the upper steps in the negative terms. Since all functions are nonnegative and $`c_i>0`$, this decreases the kernel. Correlations of these steps are exactly piecewise linear on $d\ge0$ with knots $k\Delta$. This follows from the lengths of overlaps of equal-width cells. For arrays aligned at their left edges put

```math
C(a,b)_k=\sum_j a_j b_{j+k}
```

with zero extension. The three arrays used by the verifier are

```math
C(q_-,q_-),\qquad C(p_-,\,0^{10n}\Vert v_-),\qquad C(v_+,v_+),
```

where $`\Vert`$ denotes concatenation. The middle array for band $i$ is shifted right by $in$ cells, with its missing entries zero because the high support lies to the right. Multiply by $\Delta$ and the coefficients of (12). The final zero knot is at $(10+28)n\Delta=T_0$. Beyond it the step kernel is zero and is still a lower bound. This explains the absence of a high-frequency truncation assumption on the signal.

### Converting the kernel bound to an area

For a real function $g$ of the log variable let $`\mathcal C_g(d)=\int g(u)g(u+d)\,du`$. Take $w=\log2$ and a step function $g$ with 24 consecutive cells of width $w$, heights $r_i/(1000\sqrt w)$, zero elsewhere. Its first twelve integers are

```math
(10,20,44,63,100,121,131,146,155,169,213,220)
```

and the last twelve are the reverse list. Thus $`\mathcal C_g(iw)=C(r,r)_i/10^6`$ and interpolation is linear, with every knot on the mesh. Subtract this autocorrelation from the step bound, rounding the residual down at every knot. The resulting continuous linear interpolation still bounds $R-\mathcal C_g$ below.

The verifier checks that all these residual values are nonnegative and the last is zero. It constructs a polygon $P$ below them on $[0,T_0]$ by taking the lower convex hull. Independently of the hull construction it checks every node against the relevant segment, and checks slopes are nonpositive and nondecreasing. These tests suffice on the intervening intervals by linearity. Extend by zero to the right and reflect evenly. The positive-half polygon with last slope zero after extension gives

```math
P(d)=\sum_t b_t(t-|d|)_+,\qquad b_t\ge0,
```

by taking the slope jumps at $`0<t\le T_0`$. Each summand is $b_t$ times the autocorrelation of $\mathbf 1_{[0,t]}$. Hence

```math
R\ge P+\mathcal C_g,\qquad
I_*=\int_\mathbb R(P+\mathcal C_g)
=2\int_0^{T_0}P(d)\,dd+w\left(\sum r_i/1000\right)^2>7.59453.           \tag{14}
```

The first area uses exact trapezoids on linear pieces. The verifier encloses $`I_*`$ in $[7.594532156,7.594532157]$.

### Why this handles arbitrary changing supports

For every component $\mathcal C_a$ of the minorant, translate $a$ to be supported in $[0,T_0]$. Then

```math
\sum_{k,l}\omega_k\omega_l\,\mathcal C_a(\log k-\log l)
=\int\left(\sum_k \omega_k a(u-\log k)\right)^2du
\ge\frac{S^2}{\log N+T_0}\int\mathcal C_a .
```

This is Cauchy–Schwarz on an interval of length $\log N+T_0$, using $\int\mathcal C_a=(\int a)^2$. The weights $\omega_k$ are nonnegative, so (13)–(14) give

```math
\frac{D}{128S^2}\ge\frac{\pi^2 I_*}{32 W(\log N+T_0)}.
```

The numerator constant $`\pi^2 I_*/(32W)`$ is in $[2.282096193,2.282096194]$, proving (1).

## 6. A stronger test for the full power law

For the next test choose

```math
b=12/5,\quad \beta=9/20,\quad \alpha=2/3,\quad
\Lambda=\frac{2\pi b}{b-1},\quad \lambda=\Lambda/h .
```

For $x=kh$ write $r(x)=4\sin^2(x/2)$. In (9) take unit weights proportional on the low tones to

```math
\frac{\sqrt{v_k}\,2\sin(x/2)P_b(x/\Lambda)}{1+\alpha r(x)} .
```

Let

```math
\begin{aligned}
dM(x)&=\frac{r(x)P_b(x/\Lambda)^2}{(1+\alpha r(x))^2}\frac{dx}{x^{3/2}},\\
A&=\int_0^{\beta\Lambda}dM(x),\qquad B=\int_0^{\beta\Lambda}r(x)\,dM(x),\\
C&=\frac1{\sqrt\Lambda}\int_{\beta}^{b \beta}
[L(z-1)P_b(z/b)]^2\,\frac{dz}{z^{3/2}} .
\end{aligned}
```

Define

```math
\rho=\frac1\pi\arccos(1-B/(2A)),\quad
G=\frac{\sqrt{\pi C/2}}{1-b^{-1/4}},\quad
g_0=\sqrt{\frac2\pi}\frac{A+\alpha B}{\sqrt A},\quad
z_0=\frac{\pi(g_0+2\rho G)}{(\pi\rho)^{3/4}}.                          \tag{15}
```

Here is the limiting calculation, with the precise spectra to which it applies given below. Work at $h=N^{-u}$, $`0<u<1`$. On every fixed compact subinterval of $(0,\infty)$ suppose the measures

```math
\sum_k \omega_k\,\delta_{kh}\ \longrightarrow\ \frac{dx}{x}
```

vaguely, meaning convergence against continuous compactly supported functions in $(0,\infty)$. For $v_k=k^{-3/2}$ this is a Riemann sum since $\omega_k=1/k$. Thus $`h^{-1/2}\sum_k v_k\delta_{kh}\to dx/x^{3/2}`$ on these intervals, by multiplication by $x^{-1/2}$. The same conclusions hold for interval restrictions since the limiting measure gives no mass to endpoints, by approximation from above and below.

First keep only $`x\ge\epsilon>0`$ and the first $M$ high bands. At fixed small $\epsilon$ let $`A_\epsilon,B_\epsilon`$ be the integrals with that lower cutoff. The sum of squares of the unnormalized low weights divided by $h^{1/2}$ tends to $A_\epsilon$. Inserting $r$ gives $B_\epsilon$, so $p$ in (8) tends to $\rho_\epsilon$ defined as in (15). The attenuated low increment reward (including $\sqrt{2/\pi}$ but before multiplication by $\pi/h$) divided by $h^{1/4}$ tends to $g_{0,\epsilon}$. This follows by multiplying the integrand of $A_\epsilon$ by $1+\alpha r$ in the numerator before normalizing. For each retained high band the normalized variance satisfies the following limit. Substitution $x=\Lambda b^i z$ gives $h^{-1/2}H_i\to b^{-i/2}C$. Summing the limiting square roots gives the finite version of $G$.

Consequently (9) gives a lower limit for $F(j)/j^{3/4}$ at $j=\pi p/h$ equal to at least (15) with these cutoffs. We can compare to the fixed argument $j_0=\pi\rho/h$ using $`F(j_0)\ge \min(1,j_0/j)F(j)`$ by monotonicity and concavity. The resulting ratio correction tends to one as $\epsilon\downarrow0$, since $dM$ has density $O(\sqrt x)$ there and $`0<\rho<1`$. Letting $M\to\infty$ simply sums a geometric series. This proves

```math
\liminf_N\frac{F(\pi\rho N^u)}{(\pi\rho N^u)^{3/4}}\ \ge z_0             \tag{16}
```

at every such $u$. This truncation order requires no tail estimates for the unused frequencies.

## 7. Excluding locally uniform moment distributions

More generally, for any sequence with $N\to\infty$, normalize $S=\log N$ by deterministic rescaling. Suppose for almost every $`0<u<1`$ the measures $`\sum_k \omega_k\delta_{k/N^u}`$ converge vaguely to $dx/x$ as in Section 6. Applying (7) on $j=\pi\rho N^u$ and then Fatou to (16) gives

```math
\liminf_N \frac{(\log N)D}{128 S^2}
=\liminf_N\frac{D}{128\log N}
\ge\frac{(3z_0/4)^4}{128}>12.884 .                                    \tag{17}
```

The full power law meets the hypothesis after normalization since $\sum_{k=1}^N1/k\sim\log N$. This proves (2). No fractional Brownian convergence theorem is required. The condition uses local windows of fixed logarithmic width. Merely knowing the limiting distribution of $\log k/\log N$ does not supply this information.

The exclusion also holds for a varying density. Suppose the local limit above is $`a(u)\,dx/x`$ with $a\ge0$ measurable and $`\int_0^1a(u)\,du=1`$. At $`a(u)>0`$ the integrals $A,B,C$ in the limit are all multiplied by $a(u)$. This leaves $\rho$ unchanged and multiplies the right side of (16) by $\sqrt{a(u)}$. At $a(u)=0$ the adjusted inequality is trivial. Fatou now gives the constant in (17) multiplied by $`\int_0^1 a(u)^2\,du\ge1`$. The mass condition on $a$ is an explicit hypothesis.

For reproducibility, the verifier integrates in $z=x/\Lambda$ on 8192 cells per band for $A,B,C$. In the low band use $r=(\Lambda z)^2 L(zb/(b-1))^2$ to cancel the apparent singularity, leaving the numerator $`\Lambda^{3/2}\sqrt z\,L(zb/(b-1))^2P_b(z)^2`$ in $dM/dz$. Its enclosures include

```math
\begin{aligned}
0.733344645&\le A\le0.734610845,\quad
0.855172677\le B\le0.857396434,\\
0.146385914&\le C\le0.146448038,\quad
0.362751630\le\rho\le0.363634430 .
\end{aligned}
```

Use the lower endpoints for $A,B,G$ and the upper one for $\rho$ in bounding $z_0$ below. Indeed $`A>\alpha B`$ makes $g_0$ increasing in both inputs throughout the enclosure, and $`2\rho G<3g_0`$ makes (15) decreasing in $\rho$. Both tests use unrounded interval data. The resulting conservative constant in (17) lies in $[12.884044238,12.884044239]$. This last short interval encloses the **computed lower estimate** only.

## 8. Upper bound and existence of the limit

For completeness, here is the block argument from the [proposers' note, Sections 5–8](https://github.com/DelicateNorman/spectral-rainflow-limit/blob/02fd503ea3ad30927f8e6c59cf0bcec63823855f/proof.md) in the present notation. For a deterministic path let $r_i$ now be sorted nonincreasingly and padded by zeros. The prefix sum through integer rank $j$ equals $`\inf_{c\ge0}(jc+V_c/2)`$ by (3). The triangle inequality on each sampled edge gives
$`V_{c+d}(x+y)\le V_c(x)+V_d(y)`$, so every prefix sum for a sum of paths is bounded by the corresponding sum of their prefix sums. The sum of the sorted lists is itself decreasing. For any such list, the sum of excesses over $c$ equals the maximum of its prefix sums minus rank times $c$, allowing rank zero. Integrating these excess bounds against $12c^2dc$ shows that the sum of fourth powers for the combined path is at most

```math
\sum_i\left(\sum_l r_i(x_l)\right)^4 .
```

Also $b^{-1/4}x(bt)$, for integer $b\ge1$, has each range repeated $b$ times at scale $b^{-1/4}$. This follows from both directions of the repetition identity in Section 1 by threshold differentiation.

Use tones of frequency $b^j$ with variance $b^{-j/2}$ for $`0\le j<M`$. Then $S=M$. Let $a=b^{-1/4}$ and $`Y=\sum_{j\ge0}a^j R_j`$ for independent standard Rayleigh variables. This converges in fourth mean by Minkowski. At rank 1 the sum of ranges has fourth moment at most $16\mathbb E Y^4$. In each strip $`b^{l-1}<i\le b^l`$, $`1\le l<M`$, the bound is $16 b^{-l}\mathbb E Y^4$ since only tones $j\ge l$ enter. Use $M=1+\lfloor\log_b N\rfloor$ and divide the damage by $M^2$ to normalize. We find

```math
\limsup_N(\log N)m_N\le \frac{\log b}{8}(1-b^{-1})\mathbb E Y^4.
```

The verifier uses $b=1240$. For $e_j'=\mathbb E Y^j$ with $e_0'=1$, the recursion

```math
(1-a^j)e_j'=\sum_{i=0}^{j-1}\binom ji a^i e_i'\mathbb E R^{j-i}
```

follows by separating the first term. Integration of the Rayleigh density gives moments $\sqrt{\pi/2},2,3\sqrt{\pi/2},8$ through order four. This bounds the displayed limsup by a number in $[11.467293348,11.467293349]$.

For any band of degree $\le n$ and $S=1$, form $M$ independent copies scaled as $B^{-j/4}X^{(j)}(B^jt)$ for $`0\le j<M`$ and integer $`B>n`$. Supports are disjoint and each copy has $S=1$. Partition the rank axis at $n,nB,\ldots,nB^{M-1}$ starting with the first $n$ positions. Strip $l$, numbered from zero, sees only copies $j\ge l$. In the $L^4$ norm on probability times counting measure restricted to that strip, copy $l$ contributes at most $D^{1/4}$. Copy $l+s$ with $`s>0`$ contributes at most $(nB^{-s}D)^{1/4}$ since there are at most $nB^l$ positions and the expected fourth power of the old greatest range is at most $D$. Minkowski, the prefix estimate and normalization now yield

```math
m_N\le\frac{m_n}{M}
 \left(1+\frac{n^{1/4}}{B^{1/4}-1}\right)^4,\qquad
M=1+\left\lfloor\frac{\log(N/n)}{\log B}\right\rfloor,\quad N\ge n.
```

First let $N\to\infty$ at fixed $n,B$. The limsup of $(\log N)m_N$ is at most $(\log B)m_n$ times the parenthesis to the fourth power. Take $n$ along a liminf subsequence with $B=\lceil n(\log n)^8\rceil$ for large $n$. Then $\log B/\log n\to1$ and the parenthesis tends to one. The limsup is finite by the geometric construction and cannot exceed the liminf. This proves existence, completing the claimed bounds.

## 9. Arithmetic and audit instructions

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py` in the deliverables directory. The accompanying `verification_output.txt` is captured stdout. The program uses only the Python standard library and rejects optimized mode. It checks the finite certificates, including the continuous kernel minorant via all its mesh nodes. The analytic inequalities and limiting arguments above are proved on paper.

* All intervals use integer endpoints in units $1/U$ with $U=10^{20}$. Operations round outward. Square roots use integer square roots. Rational choices, hull tests and polynomial coefficients use exact integers or fractions. Printed endpoints round outward again.
* Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent addition rule and the first-quadrant angle for $\pi/4$. Each 24-term alternating sum is bracketed by adjoining the next term. For $\log x$ the expansion in $z=(x-1)/(x+1)$ through $2z^{63}/63$ has remainder between 0 and $2z^{65}/(65(1-z^2))$ for the arguments used.
* $L$ is even and decreasing on $[0,1]$ by the derivative test using $\sin t-t\cos t\ge0$ in Section 4. At an endpoint put $y=(\pi t)^2$. The Taylor series of $L(t)$ in nested form uses factors $`1-y\,(\cdots)/((2n)(2n+1))`$ for $n=1,\ldots,16$. The remaining normalized alternating tail multiplying the term of order 32 belongs to $[0,1]$ by decreasing term magnitudes there. For $P_b$ use four factors in Section 5 and six in Section 7. If the next argument is $t$, the remaining product is between $1-(\pi t)^2/(6(1-b^{-2}))$ and 1, since $0\le1-L(t)\le(\pi t)^2/6$ and the losses sum geometrically. The arccosine uses monotone bisection with $\cos(\pi t)=1-(\pi t)^2 L(t/2)^2/2$. Inconclusive comparisons are resolved in the outward direction separately for the two bounds.
* In Section 5 the ratio of consecutive cell endpoints is obtained by eleven square roots of 4, resetting the left endpoint at each integral power of 4 times 84. Products and quotients use bounds over the entire cell. No quadrature outside the enclosures is used. The fast exact array correlations multiply integers encoding polynomials in base $2^{160}$ with the first array reversed. A checked coefficient bound rules out carries. The initial kernel nodes are in units $\Delta/(2U^3)$, accounting for two array factors and one coefficient, with the positive multipliers rounded down and the subtractions rounded up. The autocorrelation subtraction uses a lower bound for $\Delta$ in converting to these units. The hull area uses a further factor of $\Delta$ for cell width.
* A separate normalization check uses $x=60$, where $\tilde k/s=90\sqrt3/\pi$ and $d_k/s^2=3601$. The negative controls require rejection of an invalid residual kernel and of a lower bound of 3 from the computed certificate. Neither simulation nor a sampled approximation of the time-continuous rainflow counts is used.

