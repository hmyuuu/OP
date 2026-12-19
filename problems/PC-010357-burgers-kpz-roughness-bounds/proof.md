# Equal-time spectral bounds in a short-range Burgers–KPZ window

**PC-10357 · Partial result.** I obtain a two-sided constraint on the roughness exponent, conditional on a precise version of the dynamic window. In dimension two it is

```math
 \boxed{\displaystyle -\frac13\ \le\ \chi\ \le\ \frac{5-\sqrt7}{6}
       =0.39237\ldots .}
```

With an additional time-average estimate the interval becomes $[-1/6,1/3]$. The model is continuum KPZ with an explicit smooth short-range regularization, in a stationary state modulo height shifts, with no imposed tilt. The estimates are uniform in positive viscosity tending to zero and in volume. They concern wavelengths **above the noise length** that can be much shorter than the IR crossover length. They do not determine an exact exponent or prove the existence of a ballistic window.

## Relation to the question

The [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10357) suggests using the large-momentum closure in two dimensions. For $v=-\lambda\nabla h$, the longitudinal velocity spectrum is $\lambda^2 |k|^2 S_h(k)$, also at nonzero time lag with the corresponding cross-spectrum. In [Gosteva, Tarpin, Wschebor and Canet, Phys. Rev. E 110, 054118](https://doi.org/10.1103/PhysRevE.110.054118), [Sections V–VI, Eqs. (49)–(50)](https://arxiv.org/abs/2406.14030), the time kernel contains $(\cos(\omega t)-1)/\omega^2$. It vanishes at zero lag, including at $\omega=0$ by continuity. The leading flow therefore leaves a free multiplicative function of momentum in its solution. Information beyond the leading flow, for instance from matching, is needed to determine that function. The authors explicitly flag this gap. Applying $\chi+z=2$ to the Eulerian decorrelation exponent here would assume an additional scaling identity. [Jentsch and Lee, §4.2.1](https://arxiv.org/abs/2607.02318) identify the outstanding problem above dimension one. The [one-dimensional crossover study](https://doi.org/10.1088/1742-5468/ae1b85) listed in the record does not settle it.

The extra information used below comes from the stochastic equation. A tilt identity and Gaussian concentration give spatial and response estimates for stationary initial data. A spatial average of fresh noise has small variance at the ballistic time. The remaining variation can be bounded by shorter-wavelength equal-time spectra, giving a dimension-dependent recursion. In particular the improvement over the elementary $2/3$ spatial upper bound proved below is strict, even over the intermediate $1/2$ bound from temporal increments. The response estimate improves the power of $|k|^{-1}$ in a projection over a single ballistic time from $1$ to $4/3$.

For context, [Katzav and Schwartz](https://doi.org/10.1103/PhysRevLett.107.125701) use the general response–correlation inequality. [Méjane](https://arxiv.org/abs/math/0209368) proves a $3/4$ wandering upper exponent for a discrete-time Gaussian polymer. [Gu and Komorowski](https://arxiv.org/abs/2104.13540) study periodic KPZ and large-time Gaussian fluctuations. The argument here derives its own uniform bounds for the stationary continuum problem and combines them with shell decorrelation. [Boritchev's potential Burgers spectrum](https://arxiv.org/abs/1312.6971), in the inertial range on the short-wavelength side of smooth forcing, concerns a different ordering of scales. The bounds here are improvements over the explicit comparison estimates derived below. I have not established their optimality.

## 1. Setting and quantitative statements

Take $d\ge2$, $V=L^d$, on the torus of side $L\ge1$, with wave vectors $k\in (2\pi/L)\mathbb Z^d$. Work in microscopic units and absorb fixed nonzero $\lambda$ into the height and noise. Write

```math
 dh=(\nu\Delta h+\tfrac12|\nabla h|^2)\,dt+dW,\qquad 0<\nu\le1.
```

Take the noise white in time with spatial covariance

```math
 Q_L(z)=V^{-1}\sum_k q(k)e^{ik\cdot z},
```

where $q$ is smooth, radial, nonnegative, compactly supported and bounded below by $`q_*>0`$ for $|k|\le2$. It may be exactly constant on this ball. This is periodized rapidly decaying spatial covariance. Only the noise is cut off. There is no projection of the nonlinearity. Uniformly in $L$, $Q_L(0)$ and $`\int_{\mathbb T_L^d}|Q_L|`$ are bounded, by lattice counting and periodizing the integrable inverse transform, respectively.

Take an adapted continuous spatial profile, periodic and stationary modulo constants, with future noise independent of the current profile. We use the actual height evolution between times, without subtracting a spatial mean during the evolution. Put

```math
 f_k=V^{-1}\int f(x)e^{-ik\cdot x}\,dx,\qquad
 S(k)=V\,\mathbb E|h_k|^2\quad(k\ne0).
```

For dyadic $R\ge1$ let

```math
 I_R=\{k:1/R\le |k|<2/R\},\qquad
 B(R)^2=\sum_{k\in I_R}\mathbb E|h_k|^2 .
```

Thus $B$ is the root mean square height in a shell. Spatial averages use $dx/V$. Constants below may depend on $q,d$ and the explicitly stated window constants.

**Unconditional estimates in this model.** Uniformly in $L,\nu$,

```math
 S(k)\ge c q(k)|k|^{-4/3}\quad (0<|k|\le2),\qquad
 B(R)\le C R^{2/3}.                                             \tag{1}
```

In particular the real part of the response stays bounded below by a positive constant for lags up to order $|k|^{-4/3}$, even when the correlation loses a fixed fraction considerably earlier.

**Ballistic window assumption (D).** For each dyadic $R$ from a fixed $R_0\ge1$ through $M$, there exists $`0<t_R\le C_0R`$ with

```math
 \sum_{k\in I_R}\mathbb E|h_k(t_R)-h_k(0)|^2
 \ \ge\ \delta B(R)^2,\qquad \delta>0 .                         \tag{2}
```

The result also holds with the left side averaged over any probability law of lags supported in this interval. Even a **different lag for each mode** suffices. In fact let $`D_k(s)=\mathbb E|h_k(s)-h_k(0)|^2`$ and $`T_0=C_0R`$. If mode $k$ loses a fixed fraction of the real part of its normalized velocity correlation at $`u_k\le T_0`$, then $`D_k(u_k)\ge c\mathbb E|h_k|^2`$ by stationarity and the gradient identity. For $0\le s\le T_0$,

```math
 D_k(u_k)\le2D_k(s)+2D_k(|s-u_k|).
```

Integrating gives $`D_k(u_k)\le6T_0^{-1}\int_0^{T_0}D_k(s)\,ds`$. Sum over modes to obtain the averaged form of (2). In particular a uniform upper bound on mode half-decay times in units of $1/|k|$ is enough.

**Optional stronger assumption (A).** For the same shells assume

```math
 \sum_{k\in I_R}\mathbb E\left|U^{-1}\int_0^U h_k(s)\,ds\right|^2
 \ \le\ C_1 (R/U) B(R)^2 \qquad (R\le U\le R^{4/3}).               \tag{3}
```

For example an absolute time integral of the shell covariance through $R^{4/3}$ bounded by $C R B(R)^2$ implies this by double integration. This additional hypothesis does not follow from a specified short-time correlation alone. It implies (D) at all sufficiently large $R$ by choosing $U$ a sufficiently large fixed multiple of $R$, using the reverse triangle inequality in mean square, then Jensen's inequality for the lag average. Bounded scales can be included in the base case of the induction.

**Theorem.** Use $j=0$ under (D) and $j=1$ under (A). Define

```math
 D_j=\frac d2+\frac23+\frac j6,\qquad
 a_j=\frac{D_j-\sqrt{D_j^2-d}}{2}.
```

For every $`\epsilon>0`$ and all shells of the window,

```math
 B(R)\le C_\epsilon R^{a_j+\epsilon},\qquad
 B(R)^2\ge c R^{(4+j)/3-d}\quad\text{if }L/R\ge C_d .           \tag{4}
```

The constants are independent of $M$. For $j=1$ the lower constant may also depend on $C_1$. In particular, along any such sequence $R\to\infty$ with $B(R)=R^{\chi+o(1)}$,

```math
 \displaystyle \frac{4+j}{6}-\frac d2\le\chi\le a_j.  \tag{5}
```

Indeed $I_R$ has order $V R^{-d}$ points for $L/R$ sufficiently large, by fitting a cube inside the annulus and enclosing it in a larger cube. Thus $S(k)=|k|^{-d-2\chi+o(1)}$ uniformly on shells gives that scaling of $B$. In $d=2$, the shell **mean of $S$** is between $c R^{4/3}$ and $C_\epsilon R^{(11-\sqrt7)/3+\epsilon}$ under (D), or between $c R^{5/3}$ and $C_\epsilon R^{8/3+\epsilon}$ under (A). No pointwise upper bound of that order is asserted.

The windows can grow with $L$ and decreasing $\nu$. In the notation of Section V A of the primary paper we target $\kappa_{\rm IR}\ll |k|\ll\Lambda$, measured with fixed microscopic cutoff of order one. Thus $R$ can grow while $|k|/\kappa_{\rm IR}$ grows. A power fit with a viscosity-dependent prefactor is covered when the prefactor is $R^{o(1)}$ on the sequence. Also, if a single power with a common prefactor holds to constant factors **throughout** such windows starting at fixed $R_0$, (1) at $R_0$ bounds that prefactor above and away from zero for large $L$. No unregularized spatial white-noise limit, modes beyond the forcing cutoff, arbitrary shrinking amplitudes, or viscosity-dependent divergence of the constants in (2) is assumed covered.

## 2. A tilted heat kernel and stationary spatial increments

Write $\beta=(2\nu)^{-1}$, $H_t^f(x)$ for the solution started at $f$, and $`g_t^f(x)=\mathbb E_W H_t^f(x)`$ for expectation over the fresh noise only. Lift $x$ to $\mathbb R^d$. For an independent Brownian path $X$ run backward from $x$ at $t$, with generator $\nu\Delta$, one has

```math
 H_t^f(x)=\beta^{-1}\log E_X
       \exp\left(\beta f(X_0)+\beta\int_0^t dW_s(X_s)\right).       \tag{6}
```

The noise integral is defined at fixed path, and $X_0$ is unwrapped. Indeed Itô's rule gives $Z=e^{\beta h}$ drift $\nu\Delta Z+\beta^2Q_L(0)Z/2$ and noise $`\beta Z\,dW`$. Removing the constant drift, the stochastic exponential in (6) has the compensator $-\beta^2Q_L(0)t/2$. Expanding it in time-ordered Itô integrals and averaging the Brownian transitions gives precisely the iterated heat equation with multiplicative noise. The expansion converges in mean square by the exponential series with parameter $\beta^2 Q_L(0)t$, times a finite initial exponential moment factor by Cauchy–Schwarz. This also works for affine initial data or a periodic profile plus a linear function. Keeping the constant drift restores (6).

For completeness, stationary profiles exist at each fixed $L,\nu$. On any unit interval write $`Z=e^{\beta(W_s-W_0)}Y`$. Then
$`\partial_s Y=\nu e^{-\beta(W_s-W_0)}\Delta(e^{\beta(W_s-W_0)}Y)`$.
The coefficients are continuous in time, almost surely Hölder of every order below $1/2$ in time and smooth in space because the noise has finitely many modes. The classical positive heat kernel for this uniformly parabolic equation on the compact torus, multiplied by the terminal exponential, is continuous with positive minimum and finite maximum at time one (equivalently use parabolic smoothing and the strong maximum principle on two half steps). Hence the image of **all** positive initial data normalized to integral one has uniformly bounded log oscillation and a common modulus of continuity, random but independent of the data. This gives tightness of the log profiles pinned at zero at all times $\ge1$, by compactness of bounded equicontinuous sets and the identical law of the last unit interval. More explicitly one can bound the oscillation and choose a sequence of deterministic mesh sizes with probabilities of exceeding successive modulus thresholds $1/n$ summing to any prescribed small number. The pinned evolution is Feller since (6) contracts uniform differences before pinning. Weak limits of the laws averaged over $[1,T]$ are invariant since a fixed time translation changes those averages against bounded tests by $O(1/T)$. We can make the law of the spatial increments translation invariant by a uniform random spatial shift, as used in Section 6.

Denote the probability law on paths reweighted by (6) by $\mu^f_{t,x}$, and its endpoint displacement by $Y=X_0-x$. Completing the square in the Gaussian heat kernel gives

```math
 H_t^{f+v\cdot(\cdot-x)}(x)
   \ \stackrel{\rm law}{=}\ H_t^f(x+tv)+\tfrac12t|v|^2 .           \tag{7}
```

Indeed the exponential tilt of the Brownian path shifts it by $s v$ at backward age $s$. Relative to the Brownian path starting at $x+tv$ this is a deterministic spatial translation depending on time, zero at the initial profile. Translation invariance and whiteness in time preserve the noise law. At fixed $f,x$ the left side is convex in $v$ for every noise realization. Averaging and taking opposite tilts $v=\pm u/t$ gives

```math
 g_t^f(x+u)+g_t^f(x-u)-2g_t^f(x)\ge -|u|^2/t .                  \tag{8}
```

We record the concentration used with (8). Represent the noise by finitely many spatial coefficients $\sigma_i$ against independent Brownian motions with $`\sum_i\sigma_i(y)\sigma_i(z)=Q_L(y-z)`$. The derivative of (6) in the white-noise coordinates at time $s$ is

```math
 D_{s,i}H_t^f(x)=\int \sigma_i(X_s)\,d\mu^f_{t,x} .              \tag{9}
```

This follows by shifting the Gaussian variables in a square-integrable deterministic direction and differentiating the exponential. The squared norm of the derivative is at most $tQ_L(0)$ by Jensen. Thus for every $p\ge2$

```math
 \|H_t^f(x)-g_t^f(x)\|_{L^p(W)}\le C\sqrt{pt}.                   \tag{10}
```

Here and below the same statements apply conditional on an independent random $f$.

One short justification of the Gaussian facts used here is to take independent standard normal vectors $A,B$, integrate the derivative of $F(A\cos u+B\sin u)$ over $0\le u\le\pi/2$, and use Jensen to replace the mean by an independent copy. At each $u$ the velocity is an independent standard Gaussian relative to the position. Minkowski therefore gives $`\|F-\mathbb EF\|_p\le C\sqrt p\,\||DF|\|_p`$, in particular a variance bound by $C\mathbb E|DF|^2$. For the full noise use conditional expectations on the first $n$ coordinates of any orthonormal time basis in each Brownian driver. Their derivatives are conditional expectations of the projected derivatives by the deterministic shift bound. Jensen and martingale convergence give the same inequalities. The Gaussian identity $`\mathbb E[F A_i]=\mathbb E[\partial_iF]`$ follows by integration of the one-dimensional density. All required fixed-profile moments are finite by (6), Jensen for a lower bound on the log and Gaussian exponential moments for an upper bound. The same derivative argument applies after spatial integration, taking real and imaginary parts.

Now let $f$ have the stationary law. For $`r=|u|>0`$ apply (8)–(10) at time $t=r^{4/3}$ and use stationarity of height differences. With $\Delta_u^2 f(x)=f(x+u)+f(x-u)-2f(x)$, this yields

```math
 \|(\Delta_u^2 f(x))_-\|_p\le C\sqrt p\,r^{2/3}.
```

Write $\delta_u f(x)=f(x+u)-f(x)$. The identity
$`2\delta_u f(x)=\delta_{2u} f(x)-\Delta_u^2 f(x+u)`$
bounds $`(\delta_u f)_+`$ by a dyadic sum of the negative parts with weights $2^{-n-1}$ at displacements $2^n u$. The last term tends to zero pathwise by periodic boundedness. The sum converges in $L^p$ since $`2/3<1`$. Interchanging the endpoints gives

```math
 \|\delta_u f(x)\|_p\le C\sqrt p\, |u|^{2/3},\qquad
 \left\|\sup_{|u|\le r}|\delta_u f(x)|\right\|_p
         \le C_{p,d} r^{2/3}.                                  \tag{11}
```

For the second estimate use nested grids of spacing $2^{-n}r$ on an enclosing cube. The maximum over $O_d(2^{nd})$ links to the preceding grid has $L^p$ norm at most $C_{p,d}2^{nd/p}(2^{-n}r)^{2/3}$. Sum for $`p>3d/2`$ and use a larger moment for smaller $p$. Continuity passes to all points. In particular no volume factor enters. Averaging $\mathbb E|\delta_u f|^2$ in space and over a centered Gaussian $u$ of covariance $R^2 I$ multiplies each modal energy by $2(1-e^{-R^2|k|^2/2})$. This proves the upper half of (1).

## 3. Endpoint displacement, projection on the noise, and the lower bounds

Uniformly for stationary $f$ or flat $f=0$, for every finite $p\ge1$,

```math
 \left(\mathbb E\int |Y|^p\,d\mu^f_{t,x}\right)^{1/p}
        \le C_p \left(t^{3/4}+\sqrt{\nu t}\right).                \tag{12}
```

To prove this, take a signed coordinate unit vector $e$, $`b>0`$, $v=be/t$. The scaled log moment generating function
$`\beta^{-1}\log\int e^{\beta v\cdot Y}\,d\mu^f_{t,x}`$
is the difference of the two log partition functions with and without the tilt. By (7) its conditional mean equals
$`b^2/(2t)+g_t^f(x+be)-g_t^f(x)`$.
The last difference has $L^m$ norm at most $C_m b^{2/3}$, by conditional Jensen, stationarity and (11), or is zero for flat data. The centered remainder has norm at most $C_m\sqrt t$ by (10). Except with probability at most $`C_m[t(b^{2/3}+\sqrt t)/b^2]^m`$, the log moment divided by $\beta$ is at most $3b^2/(4t)$. On that event of good control the endpoint mass of $e\cdot Y\ge b$ is at most $\exp(-\beta b^2/(4t))$. For $b\ge t^{3/4}+\sqrt{\nu t}$ the exceptional bound decays at least as $C_m(b/t^{3/4})^{-4m/3}$. Integrate the tail with $m$ sufficiently large and sum over signed coordinates. This proves (12).

For a path ending at time $t$, the marginal at age $s\le t$ is obtained from the last $s$ time units, with profile $h(t-s)$, by the Brownian Markov property in (6). Hence (12) applies to this intermediate displacement with $s$ in place of $t$ for a stationary start. Define

```math
 G_s(k)=V^{-1}\int dx\,\mathbb E\int
          e^{ik\cdot(X_{t-s}-x)}\,d\mu^{h(0)}_{t,x}.
```

It is independent of $t\ge s$. Since $1-\cos w\le w^2/2$, (12) implies

```math
 \mathrm{Re} G_s(k)\ge 1-C |k|^2(s^{3/2}+\nu s)
      \ge\tfrac12\qquad(0\le s\le T=c_0 |k|^{-4/3},\ 0<|k|\le2) . \tag{13}
```

Choose $`c_0>0`$ small, independent of $L,\nu$.

Let $W_k(T)$ be the Fourier coefficient of the noise integrated over $[0,T]$. It has variance $q(k)T/V$. For $0\le u\le T$, (9) and Gaussian integration by parts give

```math
 \mathbb E[h_k(u)\overline{W_k(T)}]
       =\frac{q(k)}{V}\int_0^u G_s(k)\,ds.                       \tag{14}
```

Indeed pairing the noise at a path position $y$ with the conjugate noise mode gives $q(k)e^{ik\cdot y}/V$, and later noise is independent. At $u=T$, Cauchy–Schwarz proves $S(k)\ge q(k)T/4$, finishing (1). Averaging (14) over $0\le u\le T$ gives

```math
 V\mathbb E\left|T^{-1}\int_0^T h_k(u)\,du\right|^2
            \ge q(k)T/16 .                                     \tag{15}
```

Both estimates hold for any shorter positive $T$ as well. On $I_R$ take the common $T=c_0(R/2)^{4/3}$. Sum the first bound for $j=0$. For $j=1$ sum (15) and apply (3) to get an extra factor of order $T/R$ for $B(R)^2$ when $T\ge R$. For bounded smaller $R$ the first bound suffices after changing constants. This proves the lower half of (4).

## 4. How much of a mode can be made by fresh noise?

For any $t\le C_0 R$, $R\ge1$, put $`N_t=H_t^f-g_t^f`$, for a stationary start. Then

```math
 \left(\sum_{k\in I_R}\mathbb E |(N_t)_k|^2\right)^{1/2}
              \le C R^{1/2-d/8}.                               \tag{16}
```

Here $C$ is allowed to depend on $C_0$. The conditional variance estimate following (10) and the derivative (9) bound the energy of **each** mode by

```math
 \frac C{V^2}\int_0^t ds\int dx\,dx'\,
 \mathbb E\iint |Q_L(X_{t-s}-X'_{t-s})|\,d\mu_{t,x}^f d\mu_{t,x'}^f .
```

The two paths here are independent given noise and initial data. Let $\rho$ be torus distance between $x,x'$, and $b_s=1+s^{3/4}$. If both unwrapped displacements have size at most $\rho/4$, the spatial kernel is bounded by $C_n(1+\rho)^{-n}$ for arbitrary $n$, by summing its rapidly decreasing periodization (take decay order $`>n+d`$). Otherwise (12) bounds the averaged exceptional probability by $`C_n(1+\rho/b_s)^{-n}`$ with a change of constant. Integrating in $x'$ costs at most $C b_s^d$ for $`n>d`$. Thus the per-mode bound is $C V^{-1}t(1+t^{3/4})^d$. There are at most $C V R^{-d}$ modes in a nonempty shell, since nonemptiness implies $`L/R>\pi`$. This proves (16).

We will also use for all $p\ge2$, $u\ge0$,

```math
 \|H_u^f(x)-f(x)-c_u\|_p\le C_p(1+u)^{1/2},
 \qquad c_u=\mathbb E_W H_u^0(x) .                             \tag{17}
```

Here $c_u$ is constant in $x$. For fixed fresh noise the log partition difference $`H_u^f-H_u^0`$ lies between the averages of $f(X_0)$ under $\mu^0$ and $\mu^f$, by Jensen applied in each direction to the ratio of partition functions. Subtract $f(x)$. Each endpoint average of $|\delta_Y f(x)|$ has $L^p$ norm at most $C_p(1+u^{3/4})^{2/3}$. Indeed start at radius $b=1+u^{3/4}$ and sum the shells of radii $2^n b$. On each use (11) at twice this radius in $L^{2p}$, and the endpoint mass outside $2^n b$ in $L^{2p}$, bounded by $C_{m,p}2^{-nm/(2p)}$ by (12) and mass at most one. Choose $m$ large. This needs no independence of endpoints and $f$. Now use (10) on the flat solution. In particular (17), Parseval and (2) alone already give $B(R)\le C R^{1/2}$.

## 5. Removing long wavelengths by a local tilt

Let $P_s$ have multiplier $\psi(sk)$, with $\psi$ smooth, real, even, one on the unit ball and zero outside the ball of radius two. Its kernel is the periodization of $s^{-d}K(\cdot/s)$ with $K$ rapidly decreasing and $\int K=1$. In estimates one may convolve on $\mathbb R^d$ with the periodic lift. For a dyadic $R$ write

```math
 F=P_{R/2} f,\quad H=f-F,\quad v=\nabla F(x),\quad
 A_{R,r}(x)=\sup_{|y|\le r}|H(x+y)-H(x)|.
```

Fix $`3/4<a<1`$, $r=R^a$. For $t\le C_0R$ we claim

```math
 \|g_t^f(x)-f(x)-c_t\|_2
 \ \le\ C\left(\|A_{R,r}(x)\|_2+R^{1/3}+r^2R^{-4/3}\right).       \tag{18}
```

All estimates are uniform in $x$. The kernel representation and (11) imply

```math
 \|v\|_p\le C_p R^{-1/3},\qquad
 \left\|\sup_{|y|\le R}|\nabla^2 F(x+y)|\right\|_p
           \le C_p R^{-4/3}.
```

For example subtract $f(x)$ inside the derivative convolution and bound by (11) on a ball of radius $R+|z|$ for integration variable $z$.

Compare (6) to the affine initial profile $\ell(x+y)=f(x)+v\cdot y$ on the lift. Its conditional mean at $x$ is $f(x)+c_t+t|v|^2/2$ by (7). The quadratic tilt term has norm at most $C R^{1/3}$ in $L^2$. As in (17) the absolute difference of the two heights is bounded by the sum of endpoint averages of $|f(x+Y)-\ell(x+Y)|$ under their two path laws. Inside $r$ the supremum is bounded by $A_{R,r}(x)$ plus the second derivative bound times $r^2/2$. For the tails, (12) gives all endpoint moments of order $p$ bounded by $C_p R^{3p/4}$ under the stationary path law. Under the affine law the displacement, averaged over fresh noise conditional on $f$, has the flat endpoint distribution translated by $tv$, by the same path shift as in (7). Since $`\|tv\|_p\le C_p R^{2/3}`$, the same moment bounds hold. For either law the contribution of the annulus $b\le |Y|\le2b$, $b=2^n r$, in $L^2$ is at most

```math
 C_m (b^{2/3}+bR^{-1/3}) (R^{3/4}/b)^{m/4}
```

by Hölder, (11), and the $m$-th endpoint moment. The sum is $O_N(R^{-N})$ for any fixed $N$ by increasing $m$ since $`a>3/4`$. Conditional Jensen finishes (18). Subtracting the local slope before this comparison is useful since no estimates from larger wavelengths of the ballistic window are required.

## 6. The shorter-scale recursion

Assume inductively $`B(s)\le K_* s^\alpha`$ at all dyadic scales $`1\le s<R`$, with $`K_*\ge1`$ and $`a_j<\alpha<1/2`$. For $`s<R_0`$ this can be arranged by (1). Set $m$ dyadic of order $R^b$, with $`0<b<a`$, so $1\le m\le R/4$ for large $R$. We show, for any fixed sufficiently large finite $p$,

```math
 \sup_x\|A_{R,r}(x)\|_2\le C_p m^{2/3}(r/m)^{d/p}
     + C_\alpha K_*\left[(r/m)^{d/2} m^{\alpha-j/6}+r^\alpha\right]. \tag{19}
```

The constants are independent of $`K_*`$. One can use a spatially averaged $L^2$ on the left. To use the displayed uniform version, randomly translate the stationary law by a uniform torus point at the outset, which leaves all modal energies and lag conditions unchanged. In particular the spatial fields of height differences and nonzero bands are translation invariant in law.

First $(1-P_m)f$ has local supremum on a ball of radius $m$ bounded in $L^p$ by $C_p m^{2/3}$, by integrating the suprema of differences in (11) against $|K|$. Cover the $r$-ball by $C(r/m)^d$ such balls and bound the maximum by an $\ell^p$ norm. This gives the first term of (19) for the fine scales.

For the remaining field $`(P_m-P_{R/2})f`$ use $f=h(0)$ if $j=0$. For $j=1$ replace it by
$`\bar f=U^{-1}\int_0^U h(u)\,du`$ with $U=m^{4/3}$, paying at most another copy of the first term. Indeed the replacement error before filtering, after subtracting the spatially constant average of $c_u$ with the appropriate sign, has pointwise $L^p$ norm $C_p m^{2/3}$ by (17). For $s\ge m$, smoothing any such error $E$ obeys

```math
 \left\|\sup_{|y|\le m}|P_s E(x+y)|\right\|_p
 \le \sup_z\|E(z)\|_p\int_{\mathbb R^d}\sup_{|w|\le1}|K(z+w)|\,dz .
```

Both filters preserve constants so their difference cancels the centering. Cover as before. In this step the time average is only a way of estimating a spatial norm of $f$. No independence between this average and the evolution in (18) is used.

Telescope the remaining difference of filters into $`P_s-P_{2s}`$, $s=m,2m,\ldots,R/4$. Each band $J_s$ uses only $`I_s,I_{2s}`$. Its pointwise $L^2$ norm is at most

```math
 C K_* s^\alpha
 \begin{cases}
 1 & j=0,\\
 \min(1,(s/U)^{1/2}) & j=1 .
 \end{cases}                                                   \tag{20}
```

This follows by Parseval, stationarity and (3), absorbing a factor for $2s$. Indeed $U=m^{4/3}\le s^{4/3}$, and for $U$ smaller than the band scale Jensen gives the trivial bound. For $j=1$ we only need the formula for large $R$ where $m\ge R_0$. For smaller $R$ use (1) as a base case.

A smooth reproducing filter for this band, equal to one on $|sk|\le2$, has an integrable local supremum as in the preceding smoothing estimate. Its derivative costs $C/s$. Thus for $s\le r$ the $L^2$ norm of the supremum of the band differences on the $r$-ball costs at most $C(r/s)^{d/2}$ times (20), by covering with $s$-balls. For $`s>r`$ the derivative bound costs $C r/s$ times (20). The latter sum is at most $`C_\alpha K_* r^\alpha`$. For $s\le r$ bound the time factor by $(s/m^{4/3})^{j/2}$. The power of $s$ is $`\alpha+j/2-d/2<0`$, so the dyadic sum is bounded by a constant times its first term, yielding exactly (19).

## 7. Closing the estimate

Apply (2), split $`H_t^f-f=N_t+(g_t^f-f-c_t)+c_t`$, and use (16), (18), (19) and Parseval. Since the spatial constant drops out, for large dyadic $R$

```math
 B(R)\le C_p\left[R^{1/2-d/8}+R^{1/3}+R^{2a-4/3}
            +R^{2b/3+(a-b)d/p}\right]
       +C_\alpha K_*\left[R^{(a-b)d/2+b(\alpha-j/6)}
            + R^{a\alpha}\right].                              \tag{21}
```

The same estimates hold for an average of lags by uniformity. To check the algebra note that $`P_j(x)=x(D_j-x)-d/4`$ is increasing on $[1/3,1/2]$, with

```math
 P_j(1/3)=(4+2j-3d)/36,\qquad P_j(1/2)=(1+j)/12.
```

Consequently $`1/3\le a_j<1/2`$. At $a=3/4,\ b=3\alpha/2$, the gap between $\alpha$ and the first exponent multiplying $`K_*`$ is exactly $`\tfrac32 P_j(\alpha)>0`$. Increase $a$ slightly and decrease $b$ slightly so that this gap stays positive, $`2a-4/3<\alpha`$, and $`0<b<a<1`$. Then take $p$ large so $`2b/3+(a-b)d/p<\alpha`$. Also $`1/2-d/8\le1/4<\alpha`$, $`1/3<\alpha`$ and $`a\alpha<\alpha`$. Thus all powers on the right are strictly smaller than $\alpha$. Choose a fixed base threshold large enough that (21) is at most $`K_*R^\alpha`$ above it for any $`K_*\ge1`$, and increase $`K_*`$ to cover all smaller dyadic $R$ by (1). This proves (4) by induction and arbitrary $\alpha\downarrow a_j$.

## 8. Infinite-volume spectra and decay measured only in the limit

The estimates also constrain local weak limits, even if the decay hypothesis is available only **after** taking a limit. Here is a precise version. Let $L\to\infty$, with any $`0<\nu\le1`$ along the sequence, possibly $\nu\downarrow0$. Spatially translate the stationary laws uniformly as in Section 6. Lift the fields to Euclidean space and pin them at each time by subtracting $h(t,0)$. These pinned fields are tight for local uniform convergence in space and time on $t\ge0$.

In fact, in (17) one can start the annuli at $b=u^{3/4}+\sqrt{\nu u}$ for $`u>0`$. The proof gives $C_p(b^{2/3}+\sqrt u)$, which is at most $C_p' u^{1/3}$ for $u\le1$. The pinning cancels $c_u$. Together with (11) this gives increments on compact space-time boxes bounded in $L^p$ by $C_p$ times distance to the power $1/3$ for distances at most one. Taking $`p>3(d+1)`$, the same dyadic-grid argument as in (11) gives a uniform moment bound for the Hölder seminorm of any order strictly between zero and $1/3-(d+1)/p$ on a box. Indeed multiply each neighbor increment maximum by the mesh to the negative of the desired order and sum the geometric bounds, then join pairs through the grid at their separation scale and finer grids. This proves tightness by compactness and exhaustion. Each limit has stationary spatial increments and is stationary in time after pinning.

The equal-time spectral measures away from zero converge along a converging subsequence of laws. In detail put

```math
 \mathcal S_L=\sum_{k\ne0}\mathbb E |h_k|^2\,\delta_k .
```

For smooth $\phi$ supported in a compact subset of $`\mathbb R^d\setminus\{0\}`$, let $w$ be the rapidly decreasing function with $\int w(x)e^{ik\cdot x}dx=\phi(k)$. Its integral is zero. By spatial translation invariance,

```math
 \int |\phi|^2\,d\mathcal S_L
     =\mathbb E\left|\int w(x)[h(t,x)-h(t,0)]\,dx\right|^2 .
```

The right side converges by local convergence, uniform higher moments and (11) integrated against $|w|$ to control the tails. Taking $\phi=1$ on any given compact set away from zero bounds its mass uniformly. Polarization against such cutoffs gives convergence on all smooth compactly supported tests away from zero, hence vague convergence to a positive locally finite measure $\mathcal S$ there. The same reasoning applies to lag differences and time averages over fixed intervals. Their spectral measures are dominated by $4\mathcal S_L$ and $\mathcal S_L$, respectively, and the domination passes to the limit.

In particular (1) gives the measure lower bound

```math
 d\mathcal S(k)\ \ge\ c\, q(k)|k|^{-4/3}\,\frac{d^dk}{(2\pi)^d}
       \qquad (0<|k|<2)
```

by Riemann sums on compactly supported nonnegative tests. Suppose the limiting equal-time measure gives zero mass to the dyadic shell boundaries, as in the power-density question. Then all the shell masses above converge, including those of lag differences and time averages. If (D) holds in the limiting law, fix any finite set of consecutive window shells starting at $R_0$. The same lags work for all sufficiently late approximants with $\delta/2$, by positivity of the limiting shell masses. For an average of lags use bounded convergence. For (A), convergence is uniform on each compact interval $R\le U\le R^{4/3}$. Indeed the difference in the root mean square band norms of two time averages is at most $2B(R)|U-U'|/\max(U,U')$ by the triangle inequality and stationarity. Thus (A) transfers with $2C_1$ for that finite collection. Apply (4), pass to the limit and increase the finite collection arbitrarily, since the estimate is independent of its upper end. This proves (5) also for such limiting spectra. Randomly rotating the whole limiting field gives isotropic statistics with unchanged radial shell quantities. This argument concerns limits of observables and does not assert uniqueness or identify the limiting stochastic dynamics.

## What remains open

The bounds use the scale ordering, stationarity and uniformity conditions above. In particular a short-time asymptotic at fixed parameters need not imply (2) along growing windows. The lower estimate on response and the assumed decrease in correlation are compatible because a response projection can carry only a fraction of the equal-time variance. Neither the uncomputed normalization of the large-momentum flow nor the exact $\chi(d)$ is recovered. An estimate that identifies the spectrum of the conditional mean in (18), or comparably strong new equal-time information, would be needed to close the gap.

The accompanying Python check uses exact arithmetic for the exponent identities, sample strict induction inequalities, shell supports and a finite response-projection test. A failed certificate targeting $0.39$ illustrates a limit of this induction and does not exclude that physical exponent. It does not certify the stochastic analysis above, which requires mathematical review.
