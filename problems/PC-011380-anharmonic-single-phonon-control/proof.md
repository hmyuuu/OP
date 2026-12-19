# Two certified single-phonon drives and a finite-sample test for PC-11380

**Scope.** This is a theoretical partial solution to the [experimental problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11380). It gives two reproducible controls, bounds for the continuum oscillator with diffusion, and a readout rule with upper and lower shot counts. No nanoparticle was operated and no measured quadratures were supplied. The experimental question remains open.

## Results and comparison

Let $p_1$ be the population of the harmonic first excited state **in the tight trap after recompression**. All preparations count. For the model below, with shallow-trap cubic coefficient $0.04$ and frequency ratio $800$, the following are lower bounds. Times $T$ are in radians of shallow harmonic evolution and exclude the two transfers.

| Drive | Periods | Vacuum, ideal | Cold case | Thermal case | Higher diffusion |
|---|---:|---:|---:|---:|---:|
| $T=48$ | 7.640 approximately | 0.999621 | 0.815182 | 0.610697 | 0.495746 |
| $T=42$ | 6.685 approximately | 0.997707 | 0.815189 | 0.608503 | 0.502024 |

In the three noisy columns, respectively, $(\bar n,d_s)=(0.10,0.00050),(0.55,0.00025),(0.55,0.00110)$. All three include $d_e=0.01$ during transfers and simultaneous calibration errors up to the limits below. The ideal column sets all errors, diffusion and $\bar n$ to zero. These are sufficient conditions. A lower bound below $1/2$ is inconclusive.

The [Grochowski and Romero-Isart proposal](https://arxiv.org/html/2606.10042v1), Fig. 2 and Sec. IV.1, already gives a numerical single-phonon example with infidelity about $0.005$ at $T=18\pi$, $\eta_\omega=0.04$. The two bounds here give infidelities at most $0.000379$ and $0.002293$ in less time. The first is about a factor 13 below that particular reported infidelity. This compares dimensionless control examples, with some important qualifications.

* The proposal illustrates 14 dB expansion in Fig. 2 and discusses a much larger expansion for center-of-mass motion in Sec. V. Our $10\log_{10}(800)\simeq29.03$ dB is chosen for the latter use. The ideal harmonic maps make the noiseless drive comparison independent of this ratio.
* The searches used different force families. These splines have bounded force and slew, with no imposed hard Fourier cutoff. The proposal uses a randomized finite Fourier basis. This is neither a comparison at equal bandwidth nor a bound on the best attainable fidelity in either family.
* The proposal uses a local cubic model, grid convergence checks and stochastic simulations (App. D). Here we specify the outer potential, prove a bound independent of its detailed completion, count leakage outside the computed basis and give simultaneous error bounds. The fitted diffusion coefficients in its Table 1, including $180$ for duration-optimized first-Fock runs, are empirical. Our coefficients below bound a loss including a nonzero error intercept and quadratic terms. They do not measure a derivative of those fits.
* The proposal’s Sec. III.3 discusses measurement options. Here a specific calibrated half-efficiency quadrature experiment would suffice. We bracket the minimum fixed sample size to test $p_1\le 1/2$ versus $p_1\ge0.8$ within a factor of four, and versus $p_1\ge0.6$ within a factor of five, at 1% error of each kind. The data test does not assume the preparation model.

[Classical non-Gaussian dynamics under thermal squeezing](https://doi.org/10.1103/PhysRevResearch.7.013171), [photon-detection heralding](https://arxiv.org/abs/2511.16242) and [state transfer from an ion](https://arxiv.org/abs/2611.27634) address different tasks. See also the [levitodynamics perspective](https://doi.org/10.1038/s42254-026-00997-8). We claim no priority over all other control or witness methods.

## 1. Protocol and units

Take $X_\nu=\sqrt{\hbar/(m\nu)}$, $x=X/X_\omega$, $p=PX_\omega/\hbar$, $s=\omega t$, $[x,p]=i$, $r=\Omega/\omega=800$. Hamiltonians are in units of $\hbar\omega$. Start with the thermal state of the tight oscillator of frequency $\Omega$. Expand with $(p^2+r x^2)/2$ for $\pi/(2\sqrt r)$ in $s$, apply the drive, then use the same quarter turn for compression. Switch the potentials instantaneously. The quarter turn takes $(x,p)$ to $`(p/\sqrt r,-\sqrt r\,x)`$. Thus in the local oscillator units of input and output it is just a rotation, for either transfer. It sends each number state to the corresponding number state up to phase.

The shallow Hamiltonian is

```math
 H=\tfrac12(p^2+x^2)+\chi(x)(1/25+\delta_3)x^3+
       (f(s)+\delta_1)x+\delta_2 x^2 .
```

Here $\chi$ is any fixed smooth compactly supported function between zero and one, equal to one for $|x|\le 20$ for the 48 drive or $|x|\le 23$ for the 42 drive. One common choice is unity through 23 with smooth taper to zero by 24. This gives an ordinary self-adjoint confining problem even though a pure cubic extrapolated to infinity is problematic. The estimates charge the entire change of potential beyond the specified window. There is no use of a reflecting wall, modulation of the cubic, or programmable quadratic term during the drive. The uncontrolled $\delta_j$ can be constant or piecewise continuous functions with

```math
 |\delta_1|\le 5\,10^{-4}\epsilon,\qquad
 |\delta_2|\le 10^{-5}\epsilon,\qquad
 |\delta_3|\le 10^{-6}\epsilon,\qquad 0\le\epsilon\le1 .
```

The quadratic error is the coefficient of $x^2$. During the two transfers take the Hamiltonian as exact. A material departure from the cubic within the window, or imperfections of the transfers, require their own error accounting.

During each stage add $-d[x,[x,\rho]]$ to $-i[H,\rho]$ in the equation for $d\rho/ds$, with $d=d_e$ or $d_s$. In the **optical-length** convention of [Eq. (23)](https://arxiv.org/html/2606.10042v1#S5) this is $`d_j=r\Gamma_j/\omega=r^2\Gamma_j/\Omega`$. This models white force noise, including recoil insofar as the diffusion approximation applies. Section 2.1 gives a kick construction.

### Force specification

The full integer lists are in Appendix A. Split each list into two blocks of 93 numbers, divide by $10^7$, and pad both ends of each block with three zeros. Use the first block to form $u$ and the second to form $v$. On interval $k=0,\ldots,95$, write $t=96s/T-k\in[0,1]$ using a clock reset at drive start. From consecutive padded entries $(a,b,c,d)$ beginning at index $k$ (zero-based), the spline value is

```math
 \frac{a+4b+c+3(c-a)t+3(a-2b+c)t^2+(-a+3b-3c+d)t^3}{6}.
```

Only one waveform is applied,

```math
 q=\frac{25}6 u,\qquad f=v-q''-q-\frac3{25}q^2 ,
 \qquad F_{\rm potential}=\frac{\hbar\omega}{X_\omega} f ,
```

where primes are $s$ derivatives and the physical force is minus the potential coefficient. The splines are $C^2$ and vanish with their first two derivatives at the ends. Thus $f$ is continuous and starts and ends at zero.

To see why two splines help, change coordinates to $y=x-q(s)$, factoring out a boost $\exp(iq'x)$ and a scalar phase. For the nominal cubic polynomial this gives exactly

```math
 H_*=\tfrac12(p_y^2+y^2)+y^3/25+u(s)y^2/2+v(s)y.
```

Indeed the additional linear coefficient from the accelerating frame is $q''$, and the cubic contributes $3q^2/25$ to the linear and $3q/25$ to the quadratic coefficient. Both changes of frame are trivial at the endpoints apart from phase. The apparent curvature control is an effect of moving through the static cubic. The extra linear term in the moving frame lets the search keep the state near the center of a small Hermite basis.

I found the arrays by numerical optimization with a Runge–Kutta propagation, adjoint gradients and limited-memory BFGS. I penalized occupation of high levels, large controls, rapid changes and spatial spread, and used damping at high levels as a search aid. The only inputs needed to check the result are the rounded controls and the specifications here. No optimality or accuracy assumption about the search is used.

| $T$ | bound on $`\lvert q\rvert`$ | bound on $`\lvert f\rvert`$ | bound on $`\lvert f'\rvert`$ away from knots |
|---:|---:|---:|---:|
| 48 | 4 | 68 | 230 |
| 42 | 7 | 131 | 486 |

## 2. A continuum error certificate

For each pulse the following constants suffice. $E$ includes the error of reaching the target, numerical errors and the completion of the potential. $A$ and $B$ control the two diffusion terms and $C$ bounds calibration effects.

| $T$ | $E$ | $A$ | $B$ | $C$ |
|---:|---:|---:|---:|---:|
| 48 | 0.01946 | 84.73 | 129.71 | 0.047 |
| 42 | 0.04788 | 75.47 | 117.49 | 0.056 |

**Preparation bound.** For either control in the stated model,

```math
 \boxed{\displaystyle
 p_1\ \ge\ \frac{1-2 A d_s-0.112d_e-
       (E+B d_s+0.078d_e+C\epsilon)^2}{1+\bar n}.}
 \tag{1}
```

One can replace a negative right-hand side by zero. Retaining a term linear in diffusion but only quadratic in coherent residuals matters for the margin here. Equation (1) is an inequality at finite noise.

### 2.1 Comparison lemma

Use a piecewise continuously differentiable Schwartz test vector $\phi$ going from the initial vacuum to the final unit target up to phase. Allow jumps and nonunit norm between the ends. For a real piecewise smooth function $b(s)$ put $Y=x-b(s)$ and set

```math
 L=\int\|(\partial_s+iH)\phi\|\,ds+\sum\|\Delta\phi\|,\quad
 A_d=\int d\|Y\phi\|^2ds,\quad B_d=\int d\|Y^2\phi\|ds .
```

For vacuum input the target probability is at least

```math
 1-2A_d-(L+B_d)^2. \tag{2}
```

Here is a construction and proof, including how to interpret the unbounded operators. Slice time at all breakpoints. Alternate unitary Hamiltonian propagation with independent Gaussian momentum kicks $`\exp(-i\sqrt{2d}\,Y\,\Delta W)`$, $\Delta W$ normal of variance equal to the slice length. Centering only adds a random global phase. Averaging density matrices gives the dephasing multiplier $`\exp[-d\Delta s(x-x')^2]`$ in the position representation per kick. The continuum limit gives the stated double commutator. On each realization the input is propagated with norm one and no outcomes are selected.

For clarity, the limit exists for the Hamiltonians used here. For the bare quadratic and linear terms, transport of a displacement by the harmonic propagator follows the classical linear equations (conjugate $x,p$ using their commutators). In the interaction picture of this bare evolution the kicks are Weyl displacements with deterministic piecewise smooth position and momentum coefficients times Brownian increments, up to phases. Their products add displacement vectors up to scalar phases, since commutators of linear forms are scalars. The partial sums converge uniformly in probability on each finite interval to the corresponding stochastic integrals. For piecewise smooth coefficients this also follows by summation by parts and continuity of Brownian paths. The bounded multiplication potential in that picture is conjugated by the bare evolution and these displacements. The resulting bounded generators converge strongly along uniformly convergent path subsequences by strong continuity of translations and modulations. The time-ordered series converges termwise by domination, with the $j$-th term bounded by $`(t\|V\|_\infty)^j/j!`$ on an interval of length $t$. Thus the final projectors converge in probability in trace norm, and their expectations converge as well. This argument also covers piecewise continuous coefficients in $H$ since the bare displacement coefficients are given by the fundamental matrix of the linear equations. Equivalently, the limiting density satisfies the master equation weakly on smooth rapidly decreasing test vectors by the first-order expansion of the averaged kicks and unitaries.

Let $z$ be the mean vector for a sliced evolution. By Cauchy–Schwarz the averaged target probability is at least the squared target overlap of $z$. Each mean step is the contraction $K=\exp(-dY^2\Delta s)U$ with $U$ the unitary step. On the specified test vectors,

```math
 \|\phi_{\rm next}-K\phi\|\le
 \Delta s(\|(\partial_s+iH)\phi\|+d\|Y^2\phi\|)+o(\Delta s).
```

Consequently $`\|z-\phi\|`$ at each point is bounded by the costs in $L+B_d$ accumulated up to that point, up to a vanishing mesh error. To sharpen the probability bound, track
$`G=2\mathrm{Re}\langle\phi,z\rangle-\|\phi\|^2`$.
Using $K^\dagger$ on the test vector and putting $R=(\partial_s+iH)\phi$ gives

```math
 \Delta G=\Delta s\left[-2d\|Y\phi\|^2+
 2\mathrm{Re}\langle R-dY^2\phi,z-\phi\rangle\right]+o(\Delta s).
```

These expansions only differentiate the test path. The remainders sum to zero in the limit by strong differentiation on the piecewise smooth Schwartz paths and uniform continuity on their compact pieces, taking one-sided endpoints. A jump contributes $`2\mathrm{Re}\langle\Delta\phi,z-\phi_-\rangle-\|\Delta\phi\|^2`$. If the accumulated cost is $a$, the adverse cross term for an increment $da$ is bounded by $`2a\,da`$ with an additional $(\Delta a)^2$ at jumps. Summation therefore costs at most $(L+B_d)^2$. Initially $G=1$, and finally the squared overlap with the unit target is at least $G$ by $|w-1|^2\ge0$. This proves (2), without a regularity assumption on the evolved noisy state.

The initial thermal mixture contains the vacuum with weight $1/(1+\bar n)$. Dropping the other nonnegative target contributions gives the denominator in (1). Conversely any random unitary preparation from that input has $p_1\le1/(1+\bar n)$ by the operator norm. In particular the noisy examples cannot yield an exactly pure Fock state.

### 2.2 The two harmonic transfers

Use the exact noiseless transfer of the vacuum for the first segment and of the phase-aligned single phonon for the last. Set $b=0$ there. For $`\theta=\sqrt r\,s`$ counted from each segment's start, the position operator pulled back to the respective input oscillator units is a rotated quadrature times a length factor. Its square length is $r^{-1}\cos^2\theta+\sin^2\theta$ during expansion and $\cos^2\theta+r^{-1}\sin^2\theta$ during compression. Each integrates in $s$ to $I=\pi(1+1/r)/(4\sqrt r)$. The number-state second and fourth moments are $n+1/2$ and $3(2n^2+2n+1)/4$, by applying $x=(a+a^\dagger)/\sqrt2$ twice. The combined contributions to $2A_d$ and $B_d$ are therefore $`4I d_e<0.112d_e`$ and $`I(\sqrt3+\sqrt{15})d_e/2<0.078d_e`$ for positive $d_e$, both zero at zero noise.

### 2.3 Continuum control segment

Here are the precise numerical checks and how to reproduce their error bounds. Throughout the drive, $\phi$ denotes the test path in the moving frame unless indicated otherwise. Use the normalized Hermite basis of the shallow oscillator. The columns of the path are supported on levels $0,\ldots,N-1$ with $N=64$. It starts in level zero. At the end jump to level one with the phase of its coefficient. End-to-end estimates include this jump. In particular, the path need not be normalized in the middle.

Divide each spline interval into 24 equal steps of size $h=T/2304$. On a step in local time $z\in[0,1]$, build
$`\phi=\sum_{j=0}^{22} c_j z^j`$ on the lattice $Q^{-1}\mathbb Z[i]$ with $Q=10^{23}$. The next constant term is the exact sum of the preceding coefficients. Thus no step boundary jumps occur. For force bounds, for any scalar polynomial $a$ on this unit interval use
$`\max(|a(0)|,|a(1)|)+\sum_{j\ge2}|a_j|`$, by subtracting its secant.

Let $M_l$ be the rounded coefficient matrices of $`h H_*`$ for $l=0,1,2,3$. In the following band formulas $i$ is a nonnegative row index, $`u_l,v_l`$ are the local spline coefficients and $\delta$ is 1 for $l=0$ and 0 otherwise. Before rounding and multiplication by $h$, the diagonal and three symmetric upper bands are

```math
 \begin{aligned}
 &(i+1/2)(\delta+u_l/2),\\
 &\sqrt{(i+1)/2}\,[v_l+3(i+1)\delta/50],\\
 &\tfrac12\sqrt{(i+1)(i+2)}\,u_l/2,\\
 &\sqrt{(i+1)(i+2)(i+3)/8}\,\delta/25 .
 \end{aligned}
```

These follow by repeated ladder action with no intermediate truncation. Floor each radical factor (including the half multiplying the third line's radical) to the lattice and floor the scaled summands separately. The checks $h\le1/40$, $`|u_l|,|v_l|\le4`$ and the band indices used imply per-entry error at most $4/Q$. Each row and column has at most seven entries, so the operator error is at most $28/Q$ per coefficient by the row and column sum bound.

For reproducibility define $\gamma_n$ by flooring
$14h\max(0,(50n-17N)/(33N))^3$ to the lattice. For $`j<22`$ take the first $N$ entries of

```math
 c_{j+1}=\mathrm{floor}_{Q}
 \frac{-i\sum_{l=0}^3 M_l c_{j-l}-\mathrm{diag}(\gamma_n)c_j}{j+1}
```

with missing coefficients zero and separate real and imaginary floors. The damping makes the approximate path easier to use near the last levels. It is **absent** from the physical evolution and its full effect is charged to the defect.

Form $`r_j=-i\sum_l M_l c_{j-l}-(j+1)c_{j+1}`$ through $j=25$ with all $N+3$ rows. This includes the entire leakage of the cubic differential expression. There are no other rows because the operator is a degree-three polynomial in ladders. For one step an upper bound on the integrated residual for $`H_*`$ is

```math
 \left(\sum_{i,j=0}^{6}\frac{\mathrm{Re}\langle r_i,r_j\rangle}{i+j+1}\right)^{1/2}
 +\sum_{j=7}^{25}\frac{\|r_j\|}{j+1}
 +\frac{112}{Q}\sum_j\|c_j\| .
```

The first term is Cauchy–Schwarz applied to the degree-six part, the second is the triangle inequality, and the last pays for all four rounded band matrices. The factor $h$ is already in $M_l$. Products of integer numerators use denominator $Q^2$ for the residual, with the low-order Gram integral evaluated using the common multiple 360360. All square roots used as upper bounds are rounded outward by integer square root plus one, also valid after taking an integer floor of the radicand.

For diffusion use $Y=y-a$ with $a$ fixed per step. In physical coordinates this means $b=q+a$. At the midpoint floor the test components to the lattice, apply the rounded position matrix (first ladder factor above), and floor the resulting unnormalized mean position to the lattice for $a$. Check $|a|\le 2$. The required bounds are

```math
 \int\|Y\phi\|^2 ds\le A,\qquad \int\|Y^2\phi\| ds\le B .
```

For the latter use Cauchy–Schwarz separately on each unit step before multiplying by $h$. For both squared norms use Boole weights $(7,32,12,32,7)/90$ at $z=l/4$, $0\le l\le4$. These integrate powers through five exactly. For $k=1,2$ charge

```math
 14^{2k}\sum_{i+j\ge6}\|c_i\|\,\|c_j\|
```

for all higher terms, since both the exact monomial integral and its quadrature lie in $[0,1]$. A centered ladder action on support through level 65 has norm at most $`\sqrt{132}+2<14`$ by the triangle inequality. The bound also suffices for three successive actions on our initial support. No projection back to the starting $64$ levels is made in these moments.

For detail on rounding, the check $`\sum_j\|c_j\|\le2`$ holds on each step. The vector rounding at a node costs at most $12/Q$ in norm and rounding the position costs at most $2/Q$ in operator norm on these columns. Both exact and rounded actions are bounded by 14. Hence the vector errors after one and two actions are at most $172/Q$ and $2464/Q$ respectively (expand the difference of the powers). Multiplying by the sum of norms, at most $5\cdot14^k$, bounds the squared norm error. The code adds $10^6/Q$ and $10^8/Q$ respectively, also covering a final floor of size $Q^{-2}$.

| $T$ | Sum of integrated residual bounds | Final jump | Second moment integral | Integrated norm of $Y^2\phi$ | Bound on $`\lvert q+a\rvert`$ |
|---:|---:|---:|---:|---:|---:|
| 48 | 0.012314776 | 0.007141942 | 84.72128 | 129.69999 | 4.57 |
| 42 | 0.028928411 | 0.018944800 | 75.46427 | 117.48396 | 8.20 |

All entries here are upper bounds. For the jump use the square root of the sum of the squared norm outside level one and $(1-|\phi_1|)^2$.

### 2.4 Outer potential and calibration

The path estimate so far only applies the polynomial differential expression to Hermite functions. To use the physical Hamiltonian we bound the residual contributed by the omitted terms. Where $\chi\ne1$ we have $|y|\ge16$ and $|x|\le3|y|/2$. For normalized Hermite functions $h_n$,

```math
 \sum_{n\ge0} t^n |h_n(y)|^2
 =\frac{\exp[-(1-t)y^2/(1+t)]}{\sqrt{\pi(1-t^2)}} .
```

For example, write the Hermite polynomial $H_n(y)=2^n\mathbb E(y+iZ)^n$ for $Z$ normal with variance $1/2$, by expanding $e^{2yz-z^2}$. With an independent copy $Z'$ the diagonal sum reduces to $e^{-y^2}/\sqrt\pi$ times the Gaussian integral of $\exp(2t(y+iZ)(y+iZ'))$. Completing the two squares gives the displayed identity. The series is absolutely integrable for $`0<t<1`$ by $2|ab|\le |a|^2+|b|^2$.

Use $t=1/4$, the path norm bound 2, and Cauchy–Schwarz to get $|\phi(y)|^2\le4\cdot4^{63}\cdot2e^{-3y^2/5}$. Beyond 16 the log derivative of $y^6e^{-3y^2/5}$ is at most $-18$. Consequently the extra integrated norm for the taper, including the cubic calibration, is at most

```math
 \frac{48}{24}
 \left[4\cdot4^{63}\cdot2(3/2)^6\frac{2\cdot16^6}{18}
       (10/27)^{153}\right]^{1/2}<10^{-9}.
```

This uses $`|1/25+\delta_3|<1/24`$ and $`e>2.7`$. The sum of this term, the numerical residual and the jump is bounded by $E$ in the table. No unitary propagator for a bare cubic on the whole line was assumed.

For the remaining polynomial calibration terms remove a scalar phase by subtracting their value at $b=q+a$. This does not change the target probability, and the phase can be chosen continuous through changes of $a$. Write $M=\sup|b|$ using the last column above and $k\ge\sqrt{TA}$, taking 64 and 57 respectively. Then $`\int\|Y\phi\|\le k`$ and $`\int\|Y^3\phi\|\le14B`$. Expanding $x=Y+b$ gives the extra integrated residual at most

```math
 \epsilon\left[ 5\cdot10^{-4}k+10^{-5}(B+2Mk)
 +10^{-6}\big((14+3M)B+3M^2 k\big)\right]\le C\epsilon .
```

This proves (1) by (2) and the harmonic transfer estimates. In particular this method allows correlated choices of all three bounded errors. It does not assume that coherent errors from different stages add as probabilities.

### 2.5 What the numbers require of an experiment

For an illustrative $80$ nm diameter sphere of density $`2200\ {\rm kg\,m^{-3}}`$ choose $\Omega/2\pi=80$ kHz and $\omega/2\pi=100$ Hz. These are scales motivated by [Sec. V of the proposal](https://arxiv.org/html/2606.10042v1#S5). The mass is about $`5.90\,10^{-19}`$ kg. With $`\hbar\simeq1.055\,10^{-34}`$ J s the length $X_\omega$ is about $0.533$ nm, the potential coefficient unit is $`1.24\,10^{-22}`$ N, and the required $\Lambda=0.04\hbar\omega/X_\omega^3$ is about $`1.75\,10^{-5}`$ N/m $^2$. The window for the faster drive extends about $12.3$ nm each way. Including transfers the times are approximately 76.6 and 67.0 ms.

For the thermal example the optical-unit rate limits are $`\Gamma_s\le0.00025\,\omega/800\simeq1.96\,10^{-4}\ {\rm s}^{-1}`$ and $`\Gamma_e\le0.01\,\omega/800\simeq7.85\,10^{-3}\ {\rm s}^{-1}`$. The full linear calibration allowance corresponds to only about $`6.2\,10^{-26}`$ N. The occupation scale 0.55 has a point of reference in a [two-mode optical experiment](https://arxiv.org/html/2604.26790v1), which reports an estimate $0.55\pm0.03$ for one center-of-mass mode. This does not establish a thermal state at the assumed bound, or a simultaneous demonstration of the noise, switching, readout and calibration specifications. The lower-occupation case is a design target.

In particular the estimates do not account for an unknown trap shape, residual mode coupling, loss of the particle, colored noise outside the error model, heating during changes of trap, or an uncalibrated measurement. The cubic barrier can be low on one side. The theorem treats an isolated one-dimensional Hamiltonian with the described outer completion. A physical trap with escape or absorbing boundaries requires a separate check. No failed preparations may be silently discarded.

## 3. A test on actual quadrature data

The readout theorem below applies to **every** single-mode density operator, independently of (1). A single copy is measured once, after compression, with a new uniform independent phase in $`[0,2\pi)`$. In tight oscillator units assume a calibrated quadrature

```math
 Y_{\rm obs}=(X_\theta+Z)/\sqrt2,\quad
 X_\theta=x_\Omega\cos\theta+p_\Omega\sin\theta,\quad
 Z\sim{\cal N}(0,1/2)
```

with independent noise. This is effective efficiency $1/2$, including all readout noise in the stated model. A calibrated higher pure-loss efficiency can be attenuated to this one by rescaling and adding independent Gaussian noise. There is no assumption that an optical collection efficiency directly equals this mechanical measurement efficiency. Assume independent copies of the same unconditional state. In this section write $Y=Y_{\rm obs}$.

### 3.1 Decision rule

Test $p_1\le1/2$ versus $`p_1\ge p_*`$ for one **preselected** row. Take the indicated number of shots, score every observation and reject the null if the average score is at least the threshold.

| $`p_*`$ | Sufficient shots | Threshold | Insufficient shots for any such fixed-size test |
|---:|---:|---:|---:|
| 0.80 | 92,000 | 0.5502900 | 23,000 |
| 0.60 | 4,450,000 | 0.5385625 | 900,000 |

Both worst-case error probabilities for the specified rule are below 1%. The last column means that no decision rule using only that many independent quadrature samples with this efficiency can guarantee both errors at most 1% for these composite hypotheses. This lower bound is for certifying the stated $p_1$ separation. It does not apply to every possible witness of non-Gaussianity.

The following lists give successive pairs (bin start, score). Use the last pair whose first entry is at most $8|Y|$, and divide the second entry by $100000$.

~~~text
0.80
(0,0) (3,100000) (9,88318) (10,0) (16,100000)
(21,51504) (22,0) (26,69750) (27,100000) (28,51928)

0.60
(0,0) (2,47192) (3,100000) (8,0) (12,82995)
(13,100000) (16,33365) (17,0) (20,100000) (23,76900)
(24,0) (26,36687) (27,100000) (28,52583)
~~~

Rejection supports **$`p_1>1/2`$**, with the stated frequentist false-positive guarantee. The alternative $`p_*`$ is a power specification. It is not itself certified by crossing the threshold. For $`[x_\Omega,p_\Omega]=i`$ the Wigner function at the origin is parity divided by $\pi$, as follows by evaluating the defining position-kernel Fourier integral at zero. Since the odd population is at least $p_1$,

```math
 W(0,0)\le(1-2p_1)/\pi .
```

The test thus certifies negativity of the **input to the readout**, excluding the convex hull of Gaussian states. There is no claim that the attenuated state still has a negative Wigner function. Poorly known efficiency, phase bias, postselection or nonindependent trials can invalidate these confidence statements.

### 3.2 Proof of the upper shot counts

Phase averaging removes coherences in the number basis. Write $c_k=\binom{2k}{k}/4^k$. For number input $n$ the density of $Y$ is

```math
 g_n(y)=\frac{e^{-y^2}}{\sqrt\pi}
          \sum_{j=0}^n c_{n-j}\frac{y^{2j}}{j!}.
 \tag{3}
```

To derive this, sum the ideal quadrature densities with weights $t^n$ by the Hermite identity of Section 2.4. The result is $(1-t)^{-1}$ times a centered normal density of variance $(1+t)/(2(1-t))$. Adding the independent noise and rescaling gives variance $1/(2(1-t))$. Expanding
$e^{-(1-t)y^2}/\sqrt{\pi(1-t)}$ proves (3).

For either score $w$ let $L$ be its final value at infinity and $s_n$ its mean on level $n$. Define

```math
 m_j=\frac{2}{\sqrt\pi}\int_0^{7/2}
  (w(y)-L)e^{-y^2}\frac{y^{2j}}{j!}\,dy,\qquad
 s_n=L+\sum_{j=0}^n c_{n-j}m_j .
```

The following outward bounds hold.

| $`p_*`$ | $l\le s_n\le u$ for every $n\ne1$ | $v\le s_1\le v+10^{-6}$ |
|---:|---:|---:|
| 0.80 | $[0.492056,0.519282]$ | $v=0.571182$ |
| 0.60 | $[0.525311,0.527067]$ | $v=0.548606$ |

Here is a finite check without any assumed phonon cutoff. Keep $`0\le j<80`$. Dropping the exponential in the tail and using $c_k\le1$ costs less than $Q^{-1}$ since

```math
 7\,\frac{(49/4)^{80}}{80!}\left(1-\frac{49}{4\cdot81}\right)^{-1}<Q^{-1}.
```

Integrate the Taylor polynomial of $e^{-y^2}$ through degree 240 at each bin edge with rational arithmetic. The uniform remainder is at most $`(49/4)^{121}/121!<10^{-60}`$. Even multiplying by $7e^{49/4}$ is harmless. The factor $2/\sqrt\pi$ is enclosed to width $10^{-15}$ by the alternating arctangent series with $\pi=16\arctan(1/5)-4\arctan(1/239)$ (the tangent addition formula). Across all $j$ the unscaled absolute integrals sum to at most $7/2$ by the exponential series. Floors to the $Q^{-1}$ lattice in $`m_j,c_k`$ cost at most $80(1+10)/Q$ using the checked bound of 10 on the rounded moments. A $10^{-12}$ margin covers all these errors.

Evaluate $s_n$ directly for $`0\le n<1024`$. For larger $n$ use $`0<c_n\le c_{1024}`$ and

```math
 1\le c_{n-j}/c_n\le c_{1024-j}/c_{1024}.
```

Indeed each factor $2k/(2k-1)$ in the ratio decreases with $k$. Bound each signed term using both endpoints, add the intervals, multiply by $[0,c_{1024}]$ and add $L$. This proves the table, including its infinite tail.

Under the null the mean score is at most $\mu_0=(u+v+10^{-6})/2$. Under the alternative it is at least $`\mu_1=p_*v+(1-p_*)l`$. The two pairs $`(\mu_0,\mu_1)`$ are $(0.5452325,0.5553568)$ and $(0.5378370,0.5392880)$. For threshold $\tau$ the smaller distance $`a=\min(\tau-\mu_0,\mu_1-\tau)`$ satisfies $`2Na^2>4.61`$ with the stated shot count $N$. For completeness, a score in $[0,1]$ has centered log moment generating function at most $t^2/8$ because its second derivative is the variance under exponential tilting, at most $1/4$. Independence, exponential Markov and $|t|=4a$ give each error at most $`e^{-2Na^2}<0.01`$.

### 3.3 Why many repetitions can be necessary

Use the following diagonal states. Each pair $(n,w)$ gives a population $w/10^8$ and omitted entries vanish.

~~~text
0.80 alternative  (1,80000000) (3,19726158) (9,30291) (10,243551)
0.80 null         (0,7551609) (1,50000000) (2,40573922) (6,1827783) (13,46686)
0.60 alternative  (1,60000000) (3,34640168) (6,4784022) (11,575810)
0.60 null         (0,1541652) (1,50000000) (2,26256874) (4,20741535)
                  (9,1362104) (13,97835)
~~~

They were chosen numerically to give near-matching quadrature distributions. Their phases carry no information, even if the phase is recorded or chosen adaptively. Let $P(y),R(y)$ denote the two polynomials multiplying $e^{-y^2}/\sqrt\pi$ from (3) for the alternative and null. For one-shot Bhattacharyya affinity $`\beta=\int\sqrt{g_{\rm alt}g_{\rm null}}`$,

```math
 h_*=1-\beta=\frac1{\sqrt\pi}\int_0^\infty
   e^{-y^2}\frac{(P-R)^2}{(\sqrt P+\sqrt R)^2}\,dy .
```

The verified upper bounds on $`h_*`$ are $0.000068745859$ and $0.000001757607$ respectively.

To reproduce them, clear a common denominator $`10^8\,4^{13}\,13!`$ from $P,R$. Partition $[0,8]$ into intervals of length $1/256$. On each interval take the left-endpoint exponential and denominator for an upper bound, since both polynomials have nonnegative coefficients. Integrate the squared polynomial difference exactly by its antiderivative. For integer arithmetic, at $k/256$ the polynomials after clearing the denominator are scaled by $256^{26}$ before taking lower integer square roots. Bound $e^{-x}$ above by $(1+x/2^{24})^{-2^{24}}$, rounding up to the lattice after inversion and each squaring. Beyond 8 bound the fraction by $P+R$ and each power by its value at 8 times $\exp(26(y-8)/8)$. With $e^{-y^2}\le e^{-64}e^{-16(y-8)}$ this tail before multiplication by $1/\sqrt\pi$ costs at most $(P(8)+R(8))(10/27)^{64}/12$. Use $`1/\sqrt\pi<0.56419`$.

Affinity multiplies for independent observations. For any binary test with both errors at most $0.01$, Cauchy–Schwarz on each decision region bounds the original affinity from above by the binary affinity, at most $`2\sqrt{0.01\cdot0.99}<0.2`$. The argument includes randomized tests by appending their independent randomness. But for the insufficient sample counts in the table,

```math
 \beta^N\ge \exp[-Nh_* /(1-h_*)]>\exp(-1.6)>0.2 .
```

This contradiction proves the lower bounds. Preparation-specific priors, a different measurement or a different error criterion can change the counts.

## 4. Interpretation and reproduction

At the thermal operating point the bound for either drive lies above the 0.60 power threshold. A real test of that model using the stated readout could require millions of shots. Even ignoring cooling and readout time, 4,450,000 repeats of the 42 drive with the illustrated transfers take about 83 hours. The faster drive trades larger peak force and slew for reduced diffusion exposure. The 48 drive gives the tighter vacuum bound. Selection between them should account for the available actuator and noise.

The verifier is a single Python 3.9+ standard-library program. It uses integer and rational arithmetic throughout the checks. Run it in the directory containing this package with

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
~~~

The supplied transcript captures stdout. An intentionally constant score must fail the spectrum check. Optimized Python mode is refused. The verification checks mathematical inequalities and data, with analytical justifications above. It cannot verify that the apparatus realizes the model or replace the quadrature experiment.

## Appendix A. Exact spline data

The entries below are the integers used in Section 1. The line breaks are for readability. Each list has $93+93$ entries.

~~~python
PULSE_48 = [
    -7608102, 13397769, 3587704, -9465792, -9493147, 11725961,
    -9022744, -3245816, 15788531, -6988692, -9480342, 6636716,
    5543589, -9423601, 1595139, 10530615, -9342179, -8214781,
    7071478, -5723596, 656093, 9133525, -9348832, 2673671,
    9368799, -4669609, 3600389, 3521930, -9369800, -3579347,
    6471395, -4727186, -498592, 9914008, -9370645, -1635272,
    8187868, -3611699, -1528174, 6950647, -6186055, -5119291,
    4190265, -1976760, -146592, 5320451, -6896189, 1402099,
    8570216, -4273034, -684944, 7092658, -7234525, -8079241,
    -2893348, -142500, 14212619, -3469532, -6948651, 14518894,
    2196230, 1279980, 7782878, -9486140, -2635629, 5515879,
    1982310, 4552483, -4977419, 2760429, 7853750, 2845954,
    11799199, -5712644, -7807984, 12215133, 2893667, -4863377,
    -2683113, 775897, -1102450, 5982657, -2920458, -1701231,
    13430187, -9497705, -9509765, 11195403, 4070248, -9509086,
    -9510041, 1868738, -5195470, 236275, 1405974, 1206345,
    -38141, -56999, -1201832, -3710961, 510141, 4037438,
    -3946805, -5715781, 897178, 2500176, 1074558, 103496,
    -3732618, -7073241, -4562355, -650239, 165895, 1503876,
    -844641, -4436154, -6610701, -2907211, -11277, 412213,
    -1086753, -2702674, -2779346, -1432959, -313253, -368202,
    -5423524, -7290225, -7212970, -785795, 1321634, -1176696,
    -3534886, -5619679, -4804568, -6773715, -3087087, 1466140,
    -283533, -4042884, -3894238, -1673902, -1882681, -2122729,
    -2522644, -3425255, -4325634, -4325494, -3568384, -6267103,
    -7378196, -7183981, -4713395, -2607684, -4550062, -6258574,
    -6876852, -6286814, -4591698, -2812408, -4868476, -7119742,
    -7444408, -7382975, -4355931, -3955990, -3434549, -972542,
    711770, -2176679, -7365177, -7214919, -7211279, 2521145,
    6816723, 2929933, -566391, -3476208, -7028679, -5474097,
    5088713, 5312513, -5938491, -7502661, -2550163, 6050311,
]
PULSE_42 = [
    -10008035, 9232709, 23431215, -10002483, -10004128, 1420109,
    5222234, -2121201, 8878000, 6746242, -10005306, -846253,
    23927997, -7998779, -6244831, 24003130, -10002840, -10015319,
    -10011053, 11141779, -3698803, -10002686, 6268714, 10223296,
    -3758977, -378203, 6346518, 6060908, -10001056, 86302,
    6366988, -9982471, -10001534, 4831094, 5029286, -10005673,
    -6697735, 24001795, -9067055, -10004137, -6312382, 11805517,
    -4877889, -3235720, 20248174, -9118581, -9969418, 14942068,
    2573723, 4570813, -3087020, -10002611, -5509529, 15758274,
    588726, -6527526, 13738677, 5422466, -8290517, 1986286,
    2987631, 3243422, -2363413, -607324, -4117180, 4531290,
    9003252, -3270694, 2635713, 16973303, -10002731, -10004424,
    4537311, 6677242, -6778164, -1783313, 5817136, -3014607,
    -5101717, 2500689, 9655943, -9181115, 2984541, 12197604,
    -10008793, -10013633, -3045751, 24004407, -10017750, -10042727,
    -10031582, 5476782, -6363426, -269153, 2387655, 4252424,
    3255560, 1427930, -1501312, -4429518, 756654, 7480049,
    7499347, 6530738, 4459882, 4940786, 4297121, 3420127,
    296254, -5956636, -6458935, 3246774, 7500606, 7503962,
    7494993, 320423, -7499305, -7501620, -7472605, 7497985,
    7500504, 7467544, 6682853, 257235, -5305249, -5220894,
    -788006, 2917521, 2099361, 2836929, 1643328, -7432753,
    -7500157, -7496136, -3719910, -895261, -642687, -3597626,
    -7501051, -7493257, -7495572, -7500024, -7500084, -7501688,
    -7501457, -5039140, 7470072, 7502713, 7497967, -4754603,
    -7502531, -7502608, -7493698, 1271010, 7243328, 7463297,
    4326685, -376764, -2259123, -1655860, -2207762, -867940,
    -1099485, -2538855, -1051972, 3564071, 5614354, -615837,
    -6195252, -7230826, -7077483, -7476976, -3022122, 4371055,
    4667110, 3008946, -2602271, -7320828, -7479276, 2990926,
    7219618, -6633727, -7504984, -7503648, 6519452, 7502193,
]
~~~
