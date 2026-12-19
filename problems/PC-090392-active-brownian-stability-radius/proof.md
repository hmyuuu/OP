# A larger stability ball for PC-90392

## Result and scope

Use normalized Haar measure on tori of period $2\pi$, write $e=(\cos\theta,\sin\theta)$, let $P$ average in $\theta$, and consider

```math
 F_t+e\cdot\nabla_x((1-PF)F)=\nu F_{\theta\theta},
 \qquad x\in\mathbb T^2,\quad \theta\in\mathbb T .
```

Write $\phi=1/3$, $g=F-\phi$, $r=Pg$, and $`\delta=\|g(0)\|_{H^8_{x,\theta}}`$. The initial data are smooth and real with zero spatial average of $g(0)$ for each $\theta$. For integer Sobolev norms use the sum of the squared derivative norms through the stated order under a square root. Set

```math
 X_j=\|g\|_{H_x^j L^2_\theta},\quad Y_j=\|r\|_{H^j_x},\quad
 A_j=\|g_\theta\|_{H_x^j L^2_\theta},\qquad
 d_j=\sum_{k\ne0}\langle k\rangle^j |r_k|,\qquad
 \langle k\rangle=(1+|k|^2)^{1/2}.
```

Subscripts $k$ denote spatial Fourier coefficients.

**Theorem (partial answer).** There are positive absolute constants $\nu_0,\epsilon,c,C$ such that for $`0<\nu\le\nu_0`$ and

```math
                         \delta\le\epsilon\nu^{1/6},
```

there is a unique global smooth solution, positive with $`PF<1/2`$, and

```math
 \sup_{t\ge0} X_8(t)+\|Y_8\|_{L^2_t}
 +\sup_{t\ge0} e^{\lambda t}X_7(t)
 +\int_0^\infty e^{\lambda t}d_4(t)\,dt
 +\nu^{1/6}\|e^{\lambda t}X_3\|_{L^2_t}\le C\delta,
 \qquad \lambda=c\sqrt\nu.                                      \tag{1}
```

Smoothness holds on each finite closed time interval.

The [pinned proposal of Zhang and Cui](https://github.com/DelicateNorman/rotational-gas-stability/blob/6a96c4dba9fd15115f17a026a9e376772d9094ea/proof.md) proves the requested conclusions for a ball of order $\nu^{1/4}$. The gain in radius here is a factor of order $\nu^{-1/12}$, and the exponential bound controls seven spatial derivatives, hence the six in the question. The model and linear background are in [Coti Zelati, Ertzbischoff and Gérard-Varet, Eq. (1.1), Theorem 1.4 and Remark 1.5](https://arxiv.org/pdf/2512.17649v1#page=5), with the distribution multiplied by $2\pi$ here. We use the proposal's chain, commutator and nonlinear symmetrization, giving the details needed below. The new estimates are an absolute time integral of the linear density with a full inverse spatial frequency, a faster time-square estimate on angularly regular input, and a nonlinear use of both. Section 7 shows sharpness for a linear estimate used in the proof. **The existence or failure of a fixed nonlinear radius remains unresolved.**

The proof uses two different time scales. Most angular directions mix on the shorter scale $\nu^{-1/3}$ for unit spatial frequency. The slowest directions set the longer scale $\nu^{-1/2}$, but their contribution to the density carries a vanishing sine factor in the chain representation. Sections 1 and 2 exploit this factor. In Sections 3–5 the time integral of the low density controls the spatial transport, while the time square integral of the low distribution pairs with the top density. Both estimates then cost at most the square root of the shorter scale.

Throughout, constants implicit in $\lesssim$ are uniform in the time interval and the small diffusivity unless other dependence is specified. We use Plancherel, elementary Sobolev embedding and standard basic analysis. Replacing spatial derivative weights by equivalent Fourier weights only changes fixed constants.

## 1. Two estimates on the odd angular space

Let $U(t)$ solve

```math
 u_t=\eta u''-i\cos\theta\,u,\qquad
 D=\eta^{-1/2},\quad b=\eta^{1/4}=D^{-1/2},\quad T=\eta^{-1/3},
```

where a prime on an angular function denotes $\partial_\theta$ and $`0<\eta\ll1`$. This section uses scaled time. The heat integral equation with a bounded smooth potential gives the semigroup on smooth data by iteration. It preserves oddness. It contracts every $L^p$, $2\le p\le\infty$, by the scalar heat inequality for $|u|^2$ or the product formula below. We will prove, for odd $f$ and an absolute $`\sigma>0`$,

```math
 \begin{split}
 \|U(t)f\|_2&\lesssim e^{-2\sigma t/D}\|f\|_2,\\
 \|e^{\sigma t/D}U(t)f\|_{L^2_tL^2_\theta}
      &\lesssim \sqrt T\,\|f\|_{H^1},\\
 \int_0^\infty e^{\sigma t/D}|\langle\sin\theta,U(t)f\rangle|\,dt
      &\lesssim \big(\|f\|_3\|f\|_{H^1}\big)^{1/2}.
 \end{split}                                                     \tag{2}
```

Here and below angular inner products conjugate the first entry. The last estimate is uniform even though the critical directions of $\cos\theta$ mix slowly.

### 1.1. Decay on the long time scale

For real $q$ and $`\|v\|_2=1`$, put $`L=\|-\eta v''+i(\cos\theta-q)v\|_2`$. Then $`\eta\|v'\|_2^2\le L`$. Mark the roots of $\cos\theta=q$ or, for $`|q|>1`$, the closest extremum in value. Away from the $b$-neighborhoods of these points, $|\cos\theta-q|\gtrsim b^2$ by the sine product formula for the cosine difference. Multiply by the sign of $\cos\theta-q$ times the distance to the marked set divided by $b$, clipped in magnitude at one. This real multiplier has derivative bounded by $1/b$ almost everywhere. Testing against the multiplier times $v$ and taking imaginary parts bounds the mass outside by $`C(L+\eta\|v'\|_2/b)/b^2`$. Inside, the mass is at most $`Cb(1+\|v'\|_2)`$ by integrating the derivative of $|v|^2$ from a point of at most average mass. Thus $L\ge c_1 b^2$ for small $b$, since $L\le\alpha b^2$ would give total mass at most $C(b+\sqrt\alpha+\alpha)$.

Temporal Plancherel applied to $\chi u$, extended by zero for a cutoff on $[0,S]$ vanishing at both ends, gives

```math
 D^{-2}\int\|\chi u\|_2^2\,dt\lesssim\int |\chi'|^2\|u\|_2^2\,dt .
```

Take $\chi=1$ on the middle half with slopes $O(1/S)$. Contraction gives $`\|U(S)\|_{2\to2}\lesssim D/S`$, so iteration at $S=C_1D$ for a large fixed $C_1$ gives exponential decay. This reproduces the scalar argument in the proposal. We may decrease $\sigma$ throughout.

### 1.2. A Gaussian representation and a factor of sine

For completeness we use finite Gaussian walks, avoiding any assumptions on oscillatory kernels of the heat equation with potential. For step $h$ let $`W_j=\sqrt{2\eta h}\sum_{m=1}^j Z_m`$ with independent standard real normal variables and $W_0=0$. The product $(e^{-ih\cos\theta}e^{h\eta\partial_\theta^2})^N f$ has value

```math
 \mathbb E\left[\exp\left(-ih\sum_{j=0}^{N-1}\cos(\theta+W_j)\right)
                f(\theta+W_N)\right].                          \tag{3}
```

Indeed Gaussian translation gives the heat multiplier on each Fourier mode. As $h\to0$ this approximates $U(Nh)f$ uniformly on bounded time intervals for fixed $\eta$ and smooth $f$. Taylor expansion gives one-step error $O(h^2)$ on the smooth orbit, bounded there with four angular derivatives by the heat integral equation. Telescoping uses contraction. Reversing the sign gives the adjoint semigroup, since the adjoint generator has the opposite imaginary potential.

For $t=Nh\le D$ take $N$ even and differentiate the phase $`\Phi=h\sum_{j<N}\cos(\theta+W_j)`$ in the unit direction with entries $+1/\sqrt N$ on the first half and $-1/\sqrt N$ on the second half. Then $\partial W_N=0$ and

```math
 \partial W_j=\sqrt{2\eta t}\min(j/N,1-j/N),\qquad
 \partial\Phi=-\tfrac14 t\sqrt{2\eta t}\sin\theta+E,\qquad
 \mathbb E\|E\|_\infty\lesssim\eta t^2.
```

The last estimate uses $`|\sin(\theta+W_j)-\sin\theta|\le|W_j|`$ and $\mathbb E|W_j|\le\sqrt{2\eta t}$. Gaussian integration by parts on the exponential times $f(\theta+W_N)$ replaces its directional derivative under expectation by multiplication by a standard normal variable. By translation invariance of the $L^2$ norm we obtain, for either sign,

```math
 t\sqrt{\eta t}\,\|\sin\theta\,U(t)f\|_2
      \lesssim (1+\eta t^2)\|f\|_2 .
```

In particular duality gives $`\|U(t)(\sin\theta\,v)\|_2\lesssim (\eta t^3)^{-1/2}\|v\|_2`$ up to $D$. Odd $f$ vanishes at $0,\pi$ and $`\|f/\sin\theta\|_2\lesssim\|f'\|_2`$. This last inequality follows on each half interval from integration by parts in $`\int |f(x)|^2/x^2\,dx`$ measured from the zero and Cauchy–Schwarz. Hence

```math
 \|U(t)f\|_2\lesssim \min(1,(\eta t^3)^{-1/2})\|f\|_{H^1},
                 \qquad 0<t\le D .                              \tag{4}
```

Squaring and integrating costs $O(T)$ through $D$. At $D$ the norm is $`O(b\|f\|_{H^1})`$, so the exponential tail costs $O(Db^2)=O(1)$ in squared units. This proves the second estimate of (2).

### 1.3. The observation on one long interval

We prove the last estimate of (2) first on $[0,D]$ without the weight. Set $`A=\|f\|_3`$, $`B=\|f\|_{H^1}`$. Use (3) for the adjoint applied to $\sin\theta$. On a mesh $h=D/N$, put $w(s)=W_{\lfloor s/h\rfloor}$, $0\le s\le D$. Up to complex conjugation conventions, the quantity inside the expectation after testing is

```math
 I(t)=\int f(\theta)\sin(\theta+w(t))\,e^{-i\Phi_t(\theta)}\,\frac{d\theta}{2\pi},
 \qquad \Phi_t(\theta)=\int_0^t\cos(\theta+w(s))\,ds .           \tag{5}
```

At off-mesh times the extra fraction of a step in the phase changes the test by at most $`h\|f\|_1`$. Thus its expectation converges to the observation. Write $G=1+\sup_{s\le D}|w(s)|/b$. Its moments of any fixed order are bounded independently of the mesh. For example, reflecting the subsequent increments at the first crossing of a positive level bounds the crossing probability by twice the Gaussian upper tail at time $D$, and similarly for negative levels. The final variance is $2b^2$.

Fix a path. Cut out the directions within $O(Gb)$ of the zeros of sine, using a smooth cutoff bounded by one. On this part $|\sin(\theta+w(t))|\lesssim Gb$. Hölder and, separately, $|f|\lesssim (Gb)^{1/2}B$ give two bounds on its contribution to $`\int_0^D |I(t)|\,dt`$,

```math
                  C D(Gb)^{5/3} A,\qquad C D(Gb)^{5/2} B .
```

Their geometric mean is at most $C G^{25/12} b^{1/12}\sqrt{AB}$. These estimates also cover a cutoff taking the whole circle if $Gb$ exceeds a small fixed constant.

On the rest take a smooth dyadic partition by distance $a$ to the zeros, with $a\lesssim1$, $a\gtrsim Gb$, taking the inner cutoff large enough that the distance is at least $4\sup|w|$ wherever the other cutoffs are supported. One can use differences of nested smooth cutoffs at doubled radii and a fixed partition of the remaining compact arcs. Each piece lies on one side of the zeros, has length $O(a)$ and derivatives of order $j$ bounded by $C_j a^{-j}$. On it $\sin(\theta+w(s))$ has fixed sign and magnitude comparable to $a$ for every $s$. A bounded number of pieces per scale suffices.

Here is the oscillatory estimate on such a piece. For $H(t,\theta)$ supported there with $`|\partial_\theta^j H|\le C_j M a^{-j}`$ for $0\le j\le2$, the operator

```math
 \mathcal T v(t)=\int H(t,\theta)e^{-i\Phi_t(\theta)}v(\theta)\,\frac{d\theta}{2\pi}
```

has $L^2_\theta\to L^2(0,D)$ norm $\lesssim M a^{-1/2}$. Indeed the kernel of $`\mathcal T\mathcal T^*`$ is bounded by

```math
                   C M^2 a (1+|t-s|a^2)^{-2}.
```

After rescaling the arc by $a$, the phase difference has first derivative bounded below in magnitude by $c|t-s|a^2$ and derivatives of orders two and three bounded above by $C|t-s|a^2$. These follow by integrating on the interval between $s$ and $t$. Two integrations by parts give the bound when $|t-s|a^2\ge1$, and the length bound suffices otherwise. Integrating the kernel bound in either variable and applying Cauchy–Schwarz proves the operator estimate. No time derivatives of the path enter.

Let $I_a$ be the contribution with cutoff $\chi_a$. First use the operator estimate with $M=Ca$ and $`\|f\|_{L^2(\mathrm{arc})}\lesssim a^{1/6} A`$. Next integrate by parts in $\theta$ in $tI_a$ using $`\partial_\theta\Phi_t`$. For $`t>0`$ the quotient

```math
 H_0=\frac{t\chi_a(\theta)\sin(\theta+w(t))}{\partial_\theta\Phi_t}
```

has derivatives through order three bounded by $C_j a^{-j}$, by the same sign and size bounds. The new amplitudes are $H_0$ on $f'$ and $`\partial_\theta H_0`$ on $f$, up to constant unit factors. Use $`\|f\|_{L^2(\mathrm{arc})}\lesssim a B`$ from the sine division inequality. Thus

```math
 \|I_a\|_{L^2_t}\lesssim a^{2/3} A,\qquad
 \|t I_a\|_{L^2_t}\lesssim a^{-1/2} B .
```

Splitting at a variable time $`s>0`$ bounds the absolute integral by $`\sqrt s\|I_a\|_2+s^{-1/2}\|tI_a\|_2`$. Optimizing gives $C a^{1/12}\sqrt{AB}$, summable over the pieces. Taking expectation and passing to the limit proves the claimed one-interval bound.

For $n\ge1$ take $s_n\in[(n-1/2)D,nD]$ with

```math
 \|u'(s_n)\|_2\lesssim (\eta D)^{-1/2}\|u((n-1/2)D)\|_2
                      \lesssim e^{-c_2 n} B .
```

The first step uses $`d\|u\|_2^2/dt=-2\eta\|u'\|_2^2`$. The second uses (4) at $D/2$, exponential decay thereafter, and $(\eta D)^{-1/2}b=1$. At $s_n$ we have $`\|u(s_n)\|_3\le A`$ and $`\|u(s_n)\|_{H^1}\lesssim e^{-c_2 n}B`$. To cover $[nD,(n+1)D]$, use the proof of (5) on $[0,2D]$ from $s_n$. All the bounds above remain valid with doubled constants in the time length and final variance. This gives $C e^{-c_2 n/2}\sqrt{AB}$, which sums with the weight for small $\sigma$. This finishes (2).

## 2. Transfer to the linearized gas

Write the equation as

```math
 g_t+\tfrac23 e\cdot\nabla_x(I-P/2)g
       =\nu g_{\theta\theta}+e\cdot\nabla_x(gr).                 \tag{6}
```

Let $L_k(t)$ be the homogeneous propagator on mode $k\ne0$. Rotate the angle so $k\cdot e=|k|\cos\theta$. Set $K=2|k|/3$, $\eta=\nu/K$, and use scaled time $Kt$ for now. On odd functions the propagator is $U$. For an even input $z$ let $S=(I-P/2)^{1/2}$ and write $Sz$ in the orthonormal basis $1,\sqrt2\cos(n\theta)$, $n\ge1$, as a vector $h$ starting at index zero. In scaled time

```math
 \dot h=-iJ h-\eta N^2 h,\qquad
 J=(V+V^*)/2,\qquad Ve_n=e_{n+1},\quad Ne_n=n e_n ,
```

with $e_n$ now coordinate vectors. Indeed the transport is $`S\cos\theta\, S`$ and the two basis normalizations at the first link give $1/2$. Identify the vector with the odd function

```math
 \mathcal B z=\sum_{n\ge0} h_n\sqrt2\sin((n+1)\theta)
        =\sin\theta\,z+\cos\theta\,\mathcal H z,\qquad
 Pz=2\langle\sin\theta,\mathcal B z\rangle.
```

Here $\mathcal H$ has multiplier $`-i\,\mathrm{sgn}(n)`$, zero on constants. It maps cosines to sines. The identification is bounded in both directions on $L^2$ and $H^1$, and bounded into $L^4$ from $L^4$. For the latter fact, for a real zero-mean trigonometric polynomial $v$ the integral of $(v+i\mathcal H v)^4$ vanishes by positive Fourier support. Real parts and Hölder give $`\|\mathcal H v\|_4^4\le6\|v\|_4^2\|\mathcal H v\|_4^2`$. Subtract the mean and split real and imaginary parts to conclude. The inverse is also bounded on $L^4$ since for odd $u$ it is $`\sin\theta\,u-\cos\theta\,\mathcal H u`$, as follows on each sine.

Under this identification $J$ is multiplication by cosine. The even evolution is $U$ with added forcing $\eta(2N+1)h$, since the free diffusion would be $-\eta(N+1)^2$. We have

```math
 \|h(s)\|^2+2\eta\int_0^s\|Nh\|^2=\|h(0)\|^2 .
```

On $[0,C_1D]$ the $L^1_s$ norm of the correction is at most $`C(\sqrt{\eta C_1D}+\eta C_1D)\|h(0)\|`$. Take $C_1$ sufficiently large for the free propagator to contract by a factor $1/4$ at the endpoint, then take $\eta$ small for the correction to cost at most $1/4$. Iteration and contraction give exponential decay on scale $D$ also for $h$. Repeating the correction estimate on each slab gives, after reducing $`\sigma>0`$,

```math
 \int_0^\infty e^{\sigma s/D}\|\eta(2N+1)h(s)\|\,ds
                      \lesssim b\|h(0)\|.
```

For an arbitrary free input the weighted $`L^2_s L^2_\theta`$ norm of the solution costs at most $C\sqrt D$ times its initial norm. The same holds for the weighted $L^1_s$ observation. Indeed, on odd functions the observation is the first sine coordinate up to normalization. With $`M=i(V-V^*)`$ one has $`i[J,M]=-e_0e_0^*`$. Differentiating $\langle u,Mu\rangle$ along the free chain bounds the unweighted square integral of this coordinate by $`C\|u(0)\|^2`$, since the diffusion term is bounded by $`C\eta\|(N+1)u\|^2`$ using neighboring links. On successive intervals of length $D$ use Cauchy–Schwarz and exponential decay at their starting times. Consequently Duhamel's formula costs at most $`C b\sqrt D\|h(0)\|=C\|h(0)\|`$ for either norm of the correction. All chain computations can first be done on smooth solutions by summing absolutely convergent series.

In physical time, for sufficiently small fixed $c$ and $\lambda=c\sqrt\nu$, this proves the following bounds for arbitrary angular input $z$,

```math
 \begin{split}
 \|L_k(t)z\|_2 &\lesssim e^{-2c\sqrt{\nu |k|}\,t}\|z\|_2,\\
 \|e^{\lambda t} L_k(t) z\|_{L^2_t L^2_\theta}
     &\lesssim \nu^{-1/6}|k|^{-1/3}\|z\|_{H^1},\\
 |k|\int_0^\infty e^{\lambda t}|P L_k(t)z|\,dt
     &\lesssim
       \left(\|z\|_2^{1/3}\|z\|_4^{2/3}\|z\|_{H^1}\right)^{1/2}.
 \end{split}                                                     \tag{7}
```

For the last line use (2) with the transformed even part and $`\|u\|_3\le\|u\|_2^{1/3}\|u\|_4^{2/3}`$. The odd part has no density. The correction bound fits since the right side dominates $`\|z\|_2`$. The time conversion in the second line gives $K^{-1/2}(\nu/K)^{-1/6}$. In particular no summation in spatial frequency has yet been used.

## 3. Two spatial energy estimates

In the rest of the proof time is physical. Spatial averaging of (6) gives angular heat flow of the spatial mean, so it stays zero. Put $a=1-PF$, $J_H=P(e H)$, $`Q_j=\|gr\|_{H_x^j L^2_\theta}`$. Assume temporarily $|g|\le1/12$. For each spatial derivative $\partial^\alpha$ of order 1 through 8 write $Z=\partial^\alpha F$, $p=PZ$, $W=Z/F$, $l=p/a$. Use

```math
 E=\sum_\alpha \frac12\left(\int Z^2/F-\int p^2/a\right),\qquad
 B_*^2=\sum_\alpha\int F|W_\theta|^2 .
```

Integrals are over the variables present. We have $E\asymp X_8^2$ since $`p^2\le PF\,P(Z^2/F)`$, $PF/a\le5/7$, and zero spatial mean controls order zero.

The differentiated equation has flux $e(aZ-Fp)$ and remainder on the right

```math
 R_\alpha=e\cdot\nabla_x\sum_{0<\xi<\alpha}
       \binom{\alpha}{\xi}(\partial^\xi g)(\partial^{\alpha-\xi} r).
```

The sum is over nonempty proper subindices. In differentiating the first energy term, shared conservative transport cancels, diffusion gives $-\nu\int F|W_\theta|^2$, and the coupling contributes $`\int J_Z\cdot\nabla p+\int Wp\,e\cdot\nabla F`$. For the subtracted term use
$`p_t=-\nabla\cdot(aJ_Z-pJ_F)+P R_\alpha`$ and $`a_t=\nabla\cdot(aJ_F)`$. The $J_F$ terms cancel after an integration by parts since $p=al$. Using $a\nabla l=\nabla p-l\nabla a$ leaves

```math
 E'+\nu B_*^2
 =\sum_\alpha\left(\int l J_Z\cdot\nabla a
         +\int Wp\,e\cdot\nabla F+\int(W-l) R_\alpha\right)
 \lesssim X_8^2 d_1+X_8 X_3 Y_8 .                              \tag{8}
```

Here $`\sup_x\|\nabla_x F(x,\cdot)\|_2\lesssim X_3`$ by Fourier Cauchy–Schwarz. In $R_\alpha$ the two frequency factors have at least one spatial derivative each, at most eight each and at most nine in total. Put all but one derivative on the larger frequency in absolute value and convolve in $`\ell^2*\ell^1`$. The lower factors cost at most $d_1$ or $`\sum_k |k|\|g_k\|_2\lesssim X_3`$. The same convolution argument gives

```math
 Q_j\lesssim X_j d_0+X_2Y_j,\qquad Q_j\lesssim X_j d_j
                    \quad (0\le j\le 8).                       \tag{9}
```

For the second estimate use the even chain of Section 2 in physical time on each $k\ne0$, with the source from (6). Differentiating $\langle h,Mh\rangle$ gives $-K|h_0|^2$ from transport, where $`h_0=r_k/\sqrt2`$. The source costs $`C|k|\|g_k\|_2\|(gr)_k\|_2`$. Diffusion costs $`C\nu(\|Nh\|^2+|h_0 h_1|)`$ by the links of $M$. Bound the exceptional term by $`K|h_0|^2/2+C\nu^2|h_1|^2/K`$. Integrate, divide by $K$, and sum with the squared spatial order-eight weights. For any endpoint $s$ this gives

```math
 \int_0^s Y_8^2\lesssim \delta^2+X_8(s)^2+
             \int_0^s(\nu A_8^2+X_8 Q_8).                       \tag{10}
```

The derivative on the flux is canceled here. We next control the unweighted gradient in (10).

## 4. The angular bounds on a finite interval

Set $T_\nu=\nu^{-1/3}$ and $w=e^{\lambda t}$. On an arbitrary interval $[0,s]$ of smooth existence suppose

```math
 \sup X_8,\quad \|Y_8\|_{L^2_t},\quad
 \int_0^s w d_4,\quad T_\nu^{-1/2}\|wX_3\|_{L^2_t}
                   \ \le R,\qquad |g|\le1/12,                  \tag{11}
```

where $\delta\le R$ and $\tau=R\sqrt{T_\nu}\le1$. All time norms below are on this interval. By (8), (9) and time Cauchy–Schwarz,

```math
 \sup X_8^2+\nu\int B_*^2\lesssim \delta^2+R^2\tau,\qquad
 \int X_8 Q_8\lesssim R^2\tau.                                  \tag{12}
```

We give the angular estimates explicitly since a bound of order $R/\sqrt\nu$ for the instantaneous angular derivative would be too expensive here.

* First, $\nu\int A_6^2\lesssim R^2$. Take the ordinary linear $S$ energy in (6) after spatial differentiation through order six. The transformed transport is skew and $S$ acts as the identity on angular derivatives. The source pairing costs $`C\int X_6 Q_7\lesssim R^2\tau`$ by (9) and (11).

* Next, $`\sup A_6\lesssim R T_\nu`$. The equation for $U=F_\theta$ is

```math
 U_t+e\cdot\nabla_x(aU)=\nu U_{\theta\theta}-e'\cdot\nabla_x(a F).
```

Its $`H^6_x L^2_\theta`$ energy gives, in the norm inequality sense,

```math
 A_6'\lesssim (d_1+Y_7) A_6+X_7 .
```

Indeed the undifferentiated transport coefficient costs its spatial Lipschitz bound after integration by parts. For all other products with derivatives on $a$, put one derivative on the density and the remaining at most six derivatives on the larger frequency. This gives $`C(d_1 A_6+Y_7 A_2)`$ by convolution. The last source is bounded by $CX_7$ by (9), $`Y_7\le X_7`$ and smallness. One may regularize the norm by adding a positive constant to its square. On every interval of length at most $T_\nu$, $`\int(d_1+Y_7)\le R+\tau`$. For $t\ge T_\nu$, start the norm inequality at a time in $[t-T_\nu,t]$ where $`A_6\lesssim R/\sqrt{\nu T_\nu}=R T_\nu`$ by the previous integral. For shorter times start at zero. Gronwall and $X_7\le R$ prove the claim.

* Finally,

```math
             \sup_{t,\theta}\|g(t,\cdot,\theta)\|_{H_x^3}
                    \lesssim\delta+R .                          \tag{13}
```

At fixed $\theta$, use $`g_t+a e\cdot\nabla g=\nu g_{\theta\theta}+F e\cdot\nabla r`$. In the spatial order-three energy, all derivatives on $r$ through order four are bounded pointwise by $C d_4$. The undifferentiated transport is integrated by parts in $x$. If $H$ is the squared norm in (13), this yields

```math
 (\partial_t-\nu\partial_\theta^2)H\le C d_4(H+\sqrt H) .
```

The discarded diffusion term is nonpositive. For a barrier independent of angle, compare $H$ with the square of the solution of $z'=C d_4(z+1)$ starting just above $\sup_\theta\sqrt{H(0,\theta)}\lesssim\delta$. The maximum principle and (11) give (13). In particular the pointwise bound in (11) improves to $|g|\le C R$.

For (10) let $`A=\sup_x\|F_\theta(x,\cdot)\|_2\lesssim A_2`$. The first two estimates imply

```math
       \nu\int (A^2+A^4)\lesssim R^2+R^4 T_\nu^2=R^2+\tau^4.
```

Using $`Z_\theta=F W_\theta+W F_\theta`$, the one-dimensional inequality $`\|W\|_\infty^2\lesssim\|W\|_2^2+\|W\|_2\|W_\theta\|_2`$ at each $x$, and then spatial Cauchy–Schwarz gives

```math
 A_8^2\lesssim B_*^2+A^2(X_8^2+X_8 B_*)
            \lesssim B_*^2+(A^2+A^4)X_8^2 .
```

Here the missing zeroth spatial derivative is controlled by the zero mean of $g_\theta$. From (10) and (12) we conclude

```math
                   \nu\int A_8^2+\int Y_8^2
                      \lesssim \delta^2+R^2\tau .                \tag{14}
```

## 5. Absolute density integral and closing the estimates

The critical step is to use the last line of (7) on each product $`g_l r_m`$ in the Duhamel formula, $k=l+m\ne0$. The multiplier $e\cdot k/|k|$ is bounded by one with angular derivative bounded by one. Consequently, after canceling $|k|$, the angular cost on $g_l$ at the input time is at most a constant times

```math
 H_l=\left(\|g_l\|_2^{1/3}\|g_l\|_4^{2/3}\|g_l\|_{H^1_\theta}\right)^{1/2}.
```

By (11), (13) and the bound on $A_6$,

```math
 \|g_l\|_2\lesssim R\langle l\rangle^{-8},\qquad
 \|g_l\|_\infty\lesssim R\langle l\rangle^{-3},\qquad
 \|g_l\|_{H^1_\theta}\lesssim R T_\nu\langle l\rangle^{-6}.
```

Thus $`\|g_l\|_2^{1/3}\|g_l\|_4^{2/3}\le\|g_l\|_2^{2/3}\|g_l\|_\infty^{1/3}\lesssim R\langle l\rangle^{-19/3}`$, so

```math
 \sum_l\langle l\rangle^4 H_l
       \lesssim R\sqrt{T_\nu}\sum_l\langle l\rangle^{-13/6}
       \lesssim \tau .                                          \tag{15}
```

The summability is in two spatial dimensions. The initial term in the density integral costs at most $`C\sum_{k\ne0}\langle k\rangle^4 |k|^{-1}\|g_k(0)\|_{H^1_\theta}\lesssim\delta`$ by Cauchy–Schwarz. Now use $w(t)=w(t-u)w(u)$, $\langle l+m\rangle^4\lesssim\langle l\rangle^4\langle m\rangle^4$ and Tonelli on absolute values. From (7) and (15) we obtain

```math
                  \int w d_4\lesssim\delta+\tau\int w d_4
                                    \lesssim\delta+\tau R .     \tag{16}
```

In particular this use of the linear density estimate loses no spatial derivative of the density.

For the other time norm in (11), the second bound in (7) and Plancherel give $C\sqrt{T_\nu}\delta$ for the homogeneous evolution. For the source use the first bound in (7) with Minkowski and the time $L^2$ norm of $e^{-\lambda t}$. By (9),

```math
 \|wX_3\|_{L^2_t}\lesssim
 \sqrt{T_\nu}\delta+\nu^{-1/4}\int w Q_4
 \lesssim \sqrt{T_\nu}\delta+\nu^{-1/4} R^2
 \lesssim \sqrt{T_\nu}(\delta+R\tau).                            \tag{17}
```

The last inequality uses $\nu^{-1/4}\le T_\nu$. At order seven the first bound in (7) uses exactly eight spatial derivatives on the product. By the first estimate of (9) we have

```math
 \sup wX_7\lesssim\delta+\int w Q_8
   \lesssim\delta+R\int w d_4+\|wX_3\|_{L^2_t}\|Y_8\|_{L^2_t}
   \lesssim\delta+R\tau .                                       \tag{18}
```

There is also an approximation estimate at order three. Let $g_{\rm lin}$ be the homogeneous evolution of the same datum in (6). Then

```math
 \sup w\|g-g_{\rm lin}\|_{H_x^3 L_\theta^2}
     \lesssim \int w Q_4\lesssim R^2,
```

by the first bound of (7) and the second of (9).

Take $R=M_0\delta$ for a large fixed $M_0$ (the zero datum gives the constant solution). By (12), (14), (16) and (17), the squares of the four bootstrap quantities are bounded by $C(\delta^2+R^2\tau)$. First make $C/M_0^2$ small, then take $\epsilon$ sufficiently small that $\tau\le M_0\epsilon$ makes all four quantities strictly less than $R/2$. Equation (13) gives $`|g|<1/24`$ upon a further fixed reduction. All bounds start strictly, so they persist by continuity throughout smooth existence. Equation (18) completes the estimates in (1).

## 6. Construction, uniqueness and continuation

Here are details to ensure the a priori estimates give the stated smooth solutions. In this section constants for higher regularity may depend on the order and the smooth datum. Add $\kappa\Delta_x F$, $`0<\kappa\le1`$, to the right side. For fixed $`\nu,\kappa>0`$ the heat integral equation is a contraction on a short interval in $`C_t H^8_{x,\theta}`$ on a ball about the free solution. The flux is locally Lipschitz there by the algebra inequality, and one spatial derivative on the heat kernel costs $C(\kappa t)^{-1/2}$. The same construction continues at bounded $H^8$ norm and gives smooth solutions for smooth data. To see persistence of higher orders, the product estimate $`\|uv\|_{H^m}\lesssim_m\|u\|_{H^m}\|v\|_{H^8}+\|v\|_{H^m}\|u\|_{H^8}`$ follows by putting the Fourier weight on the larger frequency and using $\ell^1$ on the other factor. The integral inequality for each higher norm then closes on successive short intervals of length depending only on that order, the $H^8$ bound and the diffusivities. The mean constraint persists.

For any order $m\ge8$ the spatial energy in Section 3, summed through $m$, is equivalent to $X_m^2$ under $|g|\le1/12$. Its inviscid upper bound for the derivative is $`C_m(d_1+X_3)X_m^2`$ by the same convolution proof, using $`Y_m\le X_m`$. The extra viscosity contributes for each derivative

```math
 -\kappa\int F|\nabla_x(Z/F)|^2+\kappa\int a|\nabla_x(p/a)|^2 .
```

This follows by the quotient rule and integration by parts, since $F,Z,a,p$ all receive the same heat operator. The leading terms are $-\kappa(\int |\nabla Z|^2/F-\int |\nabla p|^2/a)$, negative coercive by the same argument as for $E$. Expanding the squares and using Young's inequality bounds the whole contribution above by $`C\kappa\|\nabla_x F\|_\infty^2\|Z\|_2^2`$.

For uniform local existence one can work with initial $|g|\le1/24$ and finite bounds for $X_8$ and $`\|\nabla_x F\|_\infty`$. Bootstrap relaxed bounds on these quantities, with the $X_8$ bound enlarged by more than twice the square root of the ratio of energy equivalence constants. Gronwall at order eight preserves the relaxed norm bound for a short common time. To preserve the other bounds, use the scalar equation

```math
 (\partial_t+a e\cdot\nabla_x-\kappa\Delta_x-\nu\partial_\theta^2)F
                  = F e\cdot\nabla r .
```

The maximum principle bounds the growth of $`\|g\|_\infty`$ by $`\|F\|_\infty\|\nabla r\|_\infty`$ and that of the first spatial derivatives by $`C(\|\nabla r\|_\infty\|\nabla F\|_\infty+\|F\|_\infty\|\nabla^2 r\|_\infty)`$. The density derivatives here are bounded by $C X_8$. This gives a positive common time independent of $\kappa$ and all higher derivatives.

On that interval the spatial estimates propagate every $X_m$. For each $j\ge1$ differentiate the scalar equation $j$ times in angle. With $`U_j=\partial_\theta^j F`$, the same scalar operator acts on $U_j$, with right side $U_j e\cdot\nabla r$ plus terms involving angular derivatives of $e$ and strictly lower angular derivatives of $F$ with at most one more spatial derivative. At any fixed spatial order $p$, derivatives of $r$ through $p+1$ in supremum norm are already bounded by the spatial estimates. In the $`H^p_x L^2_\theta`$ energy the undifferentiated transport coefficient is handled by integration by parts and each commutator differentiates it at least once. Hence induction on $j$, for all finite $p$, and Gronwall bound all mixed norms uniformly in $\kappa$. This also rules out early termination of the regularized solutions. The equations bound successive time derivatives by using more spatial and angular orders. Sobolev embedding, compactness on the torus and diagonal extraction now give a smooth solution through the initial time as $\kappa\downarrow0$.

For uniqueness take the difference $Z$ of two solutions and their midpoint $F$. Their flux difference is exactly $e(aZ-FPZ)$ at this midpoint. Use the single energy of Section 3 with $p=PZ$. The midpoint equation has an additional smooth quadratic source from the flux average. In differentiating the weights it and its average multiply only $W^2$ and $l^2$, with bounded coefficients on compact intervals. The two transport remainders in (8) are bounded by a constant times the energy for smooth coefficients. Gronwall gives uniqueness while the margins hold, and hence successively by continuity from the same initial state.

Finally, under (11) with the improvements of Section 5 the margins hold with room to spare and $X_8$ stays bounded. The first spatial derivative estimate just given, now at $\kappa=0$, keeps $`\|\nabla_x F\|_\infty`$ finite up to any putative finite terminal time. The common local lifespan therefore rules out such a time. This proves global existence, strict positivity and the density cap, and lets us pass to infinite time in (1).

## 7. What is sharp in this argument?

For a fixed $|k|=1$ the unweighted linear map from angular $L^2$ to the absolute time integral of the density has norm of order $\nu^{-1/6}$. We again use scaled time, $\eta=\nu/K$, $T=\eta^{-1/3}$. We will also show that the lower bound can use inputs bounded in $L^4$ and of $H^1$ size $O(T)$. This explains the cost in (15) for arbitrary inputs satisfying just those angular size estimates.

### Upper bound for rough data

It suffices to treat the free odd propagator, since the even correction in Section 2 costs $O(1)$. Write $u=U(t)f$, $`\|f\|_2=1`$. The estimate of Section 1.2 gives
$`\|\sin\theta\,u(t)\|_2\lesssim (\eta t^3)^{-1/2}`$ for $t\le D$. In the odd sine basis, $`M=i(V-V^*)`$ satisfies

```math
                 |\langle u,Mu\rangle|
                    \lesssim\|u\|_2\|\sin\theta\,u\|_2 .
```

Indeed the shift difference maps $\sqrt2\sin(j\theta)$ to $2\sqrt2\sin\theta\cos(j\theta)$ for $j\ge1$, including the first site. The map replacing these sines by cosines is an isometry, denoted $C_0$. Differentiating the multiplier gives
$`\|(Mu)'\|_2\lesssim\|u\|_2+\|\sin\theta\,(C_0u)'\|_2`$.
For the diffusion pairing it is helpful to move the sine to the other factor directly, obtaining

```math
 |\langle u', (Mu)'\rangle|
 \lesssim \|u'\|_2\|u\|_2+\|\sin\theta\,u'\|_2\|u'\|_2 .
```

On $[S,2S]\subset[T,D]$ put $q=(\eta S^3)^{-1/2}$. Testing the free equation against $`\sin^2\theta\, u`$ and absorbing the mixed diffusion term gives

```math
 \eta\int_S^{2S}\|\sin\theta\,u'\|_2^2\lesssim q^2+\eta S\lesssim q^2,
```

where $\eta S^2\le1$. Since $`\eta\int\|u'\|_2^2\le1/2`$, the commutator of Section 2 bounds the time square integral of the first coordinate on this interval by $C(q+\sqrt{\eta S})\lesssim q$. The same bounds hold on a truncated interval ending at $D$. Its absolute integral is at most $C\sqrt{Sq}=C\sqrt T (S/T)^{-1/4}$. Sum dyadically and use the ordinary first-coordinate square integral through time $T$. This gives $C\sqrt T$ on $[0,D]$. Restart on successive intervals of length $D$ using exponential contraction. This proves the upper bound.

### Matching packets even with the flux multiplier

We show the lower bound for the map $`z\mapsto P L_k(t)(\cos\theta\,z)`$ in rotated coordinates. This inserts the same angular factor as the nonlinear source in Section 5. Since multiplication by cosine is contractive on $L^2$, this also proves the original lower bound.

Use scaled time and take $t_j=64+j$ for $1\le j\le N=\lfloor c_3 T\rfloor$ with a sufficiently small fixed $`c_3>0`$. Use smooth even $z_j$ defined by

```math
 \mathcal B z_j=\sin(2\theta)\,e^{it_j\cos\theta}.
```

These have bounded $L^2$ and $L^4$ norms and $H^1$ norm $O(T)$ by the explicit inverse. By the transport identity of Section 2,

```math
 \mathcal B(\cos\theta\,z_j)=\cos\theta\,\mathcal B z_j
                              +\tfrac12(Pz_j)\sin(2\theta).
```

Also $`|Pz_j|\le 4/t_j`$ by integrating $`2\int\sin\theta\sin(2\theta)e^{it_j\cos\theta}\,d\theta/(2\pi)`$ by parts. For $\eta=0$ the first term produces the density

```math
           \int \sin^2(2\theta)\,e^{-i(t-t_j)\cos\theta}\,\frac{d\theta}{2\pi}.
```

Its real part exceeds $3/8$ on $`[t_j,t_j+1/4]`$. The density from the extra term is bounded by $1/16$ there.

For $`\eta>0`$ compare the even chain to its inviscid orbit by Duhamel, using contraction of the diffusive chain. The $\ell^2$ norm after applying $N_{\rm ang}^2$ to the inviscid orbit, with $N_{\rm ang}$ denoting the diagonal angular index called $N$ in Section 2, is at most $C(1+t+t_j)^2$ by differentiating $`e^{-it\cos\theta}\mathcal B(\cos\theta\,z_j)`$ twice in angle. Thus the density error up to $t_j+1/4$ is bounded by $`C\eta(1+t_j)^3<1/16`$ for small $c_3$ and sufficiently small $\eta$. Each packet produces absolute density at least $1/4$ on its interval.

Take independent uniform signs $\varepsilon_j$ and $`z=N^{-1/2}\sum_j\varepsilon_j z_j`$. On each of the disjoint intervals, conditioning on all signs but the corresponding one and using $|a+b|+|a-b|\ge2|b|$ gives expected absolute density from $`\cos\theta\,z`$ at least $1/(4\sqrt N)$. The expected absolute integral is at least $\sqrt N/16$. Meanwhile

```math
 \mathbb E(\|z\|_2+\|z\|_4+T^{-1}\|z\|_{H^1})\lesssim1.
```

Use orthogonality of signs for the Hilbert norms. For the fourth moment only paired indices survive, giving at most $`3N^{-2}\int(\sum_j|z_j|^2)^2\lesssim1`$. Some sign choice therefore attains a ratio of absolute integral to the parenthesized norm at least $c_4\sqrt N$. Normalize by that norm. Rescaling time for fixed $k$ gives the claimed lower bound.

This sharpness concerns a linear operator on inputs with angular oscillations allowed to grow as $\nu$ decreases. It places no lower bound on nonlinear amplification for a uniformly small $H^8$ datum. The estimates above take absolute values of different forcing times separately. A fixed-radius proof may need additional structure relating the density and the angular input at those times.

## Verification scope

The accompanying standard-library script checks exact finite identities and exponent bookkeeping used here, with deliberately incorrect alternatives for negative controls. The estimates on infinite chains, oscillatory integrals, smooth solutions and limiting procedures are analytic arguments. The script does not certify those arguments.
