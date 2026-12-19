# PC-8195 | A positive answer for a controlled extension

## Result and scope

There is a fixed-coupling example in the normal, disorder-averaged large- $N$ theory. Put

```math
  \rho=1/\sigma_{xx}(0),\qquad
  Q_H=\left|\lim_{B\to0} B\cot\Theta_H\right|
      =\sigma_{xx}(0)/|\partial_B\sigma_{xy}(0)|,\qquad
  \dot u=T\,du/dT .
```

The arguments $0$ here denote zero magnetic field in the dc limit. At fixed density **0.46 per spin per flavor** (8% holes relative to one particle per site per flavor), the construction below gives

```math
 \boxed{\quad |\dot{\log\rho}-1|<0.015,\qquad
              |\dot{\log Q_H}-2|<0.030
       \quad\text{for every }1/500\le T\le1/125 .\quad}            \tag{1}
```

There are positive, temperature-independent $`a_\rho,a_H`$ such that on this same interval

```math
 \left|\frac{\rho}{a_\rho T}-1\right|<0.015,\qquad
 \left|\frac{Q_H}{a_H T^2}-1\right|<0.022 .                         \tag{2}
```

No intercept has been subtracted. These are existence statements for **all sufficiently small fixed positive Yukawa variances** in a specified family. The proof does not give a numerical threshold for the variance. The field derivative is taken at each positive variance before passing to a weak-coupling limit.

The interval spans a factor of four. For example, taking the energy unit $U/k_B=50{,}000$ K gives 100–400 K and an electronic bandwidth of about $0.605U$. This is an illustrative placement within the range of cuprate Hall measurements, e.g. [Harris, Yan and Ong, Phys. Rev. B 46, 14293 (1992)](https://doi.org/10.1103/PhysRevB.46.14293). The construction targets the two exponents and the width of the window. It makes no claim about measured amplitudes or the band structure of a specific cuprate.

**What is extended.** Use one square-lattice band with designed further-neighbor hoppings, a very narrow distribution of flavor energies and a distribution of soft, gapped, on-site harmonic bosons. Retain the on-site spatially random Yukawa tensor, equal numbers of boson and fermion flavors, and the fermion feedback on the bosons. All flavors have the same hopping, all mix, and there is one chemical potential. The hopping can be taken finite range, possibly very long. The only adjustment during the scan is the density constraint on $\mu$. The example is weakly coupled and does not require quantum criticality. It leaves open whether just adding $t'$ to the source's band works.

**Mechanism.** The scattering width in the relevant part of the band is nearly proportional to $T$. Near the Fermi energy the energy contours turn through a small angle as their area increases. This preserves the density of states. It changes the signed area enclosed by the velocity curve from zero to positive in a narrow energy interval, with little effect on the longitudinal weight. Thermal averaging thus supplies one extra factor $1/T$ to the Hall conductivity, giving $`|\partial_B\sigma_{xy}(0)|\sim T^{-3}`$ while $\sigma_{xx}(0)\sim T^{-1}$. The Hall sign stays fixed. In particular the result does not use a temperature near a Hall zero.

[Valentinis, Schmalian, Sachdev and Patel, Phys. Rev. Research 8, 013299 (2026)](https://doi.org/10.1103/32ts-qh8d) ([arXiv:2511.01030v2](https://arxiv.org/abs/2511.01030v2), Secs. III, VII, VIII) treated nearest-neighbor hopping, finding crossover exponents around 1–1.4 in their critical scan and enhancement upon detuning. They distinguish apparent straightness against $T^2$ from a genuine quadratic regime. Their scan supplies no universal upper bound. The result here answers the existence question for extensions, using different microscopic parameters and a uniform local-exponent test.

## 1. Hamiltonian and transport conventions

Use $`U=\hbar=k_B=|e_{\rm charge}|=a_{\rm lattice}=1`$ and normalized Brillouin measure $d^2k/(2\pi)^2$ on $`[-\pi,\pi)^2`$. Use the straight-bond Peierls prescription. With sites $r$, spin $s$, and $i,j,b=1,\ldots,N$, the zero-field grand Hamiltonian is

```math
 \begin{split}
 K={}&\sum_{k i s}(\epsilon(k)+d_i-\mu)c^\dagger_{kis}c_{kis}
   +\tfrac12\sum_{r b}(p_{rb}^2+u_b\phi_{rb}^2)\\
 &+\frac1N\sum_{r i j b s} g^b_{ij}(r)c^\dagger_{ris}c_{rjs}\phi_{rb}.
 \end{split}                                                       \tag{3}
```

For each $r,b$ use an independent centered complex Hermitian Gaussian matrix with
$`\mathbb E g^b_{ij}(r)g^b_{kl}(r)=\lambda\delta_{il}\delta_{jk}`$.
This is the pair-breaking ensemble of the source (its $\alpha=1$). Use no extra random potential. The band is real, even and fourfold symmetric. Its Fourier coefficients specify the hoppings.

Write $`\psi(z)=\exp[-z^2/(1-z^2)]`$ for $`|z|<1`$, zero elsewhere. Choose deterministic flavor quantiles with the following limiting probability densities, normalizing each to integral one.
* $d_i$ has density $\zeta(d)\propto\psi(d/\delta)$, $\delta=1/25000$.
* $u_b$ has density $b_0(u)\propto\psi((2u-5\eta^2)/(3\eta^2))$, $\eta=1/100000$. Frequencies range from $\eta$ to $2\eta$.

The distributions smooth band singularities and oscillator poles in a controlled way. In particular they are fixed spectra of a closed Hamiltonian. The dots in time derivatives below include the change in $\mu$ needed to keep the total density fixed.

Let $D,X,Y$ be the densities in bare energy $E=\epsilon(k)+d$ of the following three measures, averaged over $k,d$. Write $v=\nabla\epsilon$ and $`M_{ij}=\partial_i\partial_j\epsilon`$.

```math
  1,\qquad v_x^2,\qquad
  v_x^2 M_{yy}+v_y^2 M_{xx}-2v_xv_y M_{xy}.                       \tag{4}
```

Thus each density is an integral against $\zeta(E-\epsilon(k))$. They are smooth and compactly supported. Use absolute energy $x$, $f(z)=1/(1+e^z)$, $w(z)=-f'(z)$, $z=(x-\mu)/T$, and $p_T(x)=w(z)/T$.

In the large- $N$ normal saddle the retarded fermion self-energy $\Sigma$ is local and common to all flavors. Put $\Gamma=-\Im\Sigma$ and

```math
 A_E(x)=\frac{\Gamma(x)/\pi}{[x-E-\Re\Sigma(x)]^2+\Gamma(x)^2}.
```

Per flavor, including both spins, the conductivities in a choice of field orientation are

```math
 \begin{split}
 \sigma&=\sigma_{xx}(0)=2\pi\int p_T(x)\,dx\int X(E) A_E(x)^2\,dE,\\
 \chi&=-\partial_B\sigma_{xy}(0)=\frac{2\pi^2}{3}
           \int p_T(x)\,dx\int Y(E) A_E(x)^3\,dE .
 \end{split}                                                       \tag{5}
```

A reversal of orientation changes only the sign convention for $\chi$. These are the general-band forms of Eqs. (14)–(16) of [the primary source](https://arxiv.org/html/2511.01030v2), also discussed for local self-energies by [Morpurgo et al.](https://arxiv.org/abs/2310.10466). A derivation and the applicability to (3) are given below. Counting all flavors multiplies both conductivities by the same $N$ and divides the indicated resistivity by $N$.

## 2. Solve the saddle to the order needed for an existence proof

Here and below limits in $C^1$ control both the function and its temperature derivative **uniformly over the closed interval**. Define

```math
 \kappa=\int b_0(u)\,\frac{du}{u},\qquad
 dP(\nu)=\frac{2 b_0(\nu^2)}{\kappa\nu}\,d\nu
       \quad(\eta<\nu<2\eta).
```

The latter is a probability. Let $\mu_0(T)$ solve
$`\int D(x) f((x-\mu_0)/T)\,dx=0.46`$. In formulas for the limit use $\mu_0$ in $z,p_T$. Put $r=\nu/T$, $b(r)=r/(e^r-1)$ and

```math
 \begin{split}
 K_\pm &= b(r)+r f(r\pm z),\\
 L(x,T)&=\frac12\int dP(\nu)\,[K_-D(x-\nu)+K_+D(x+\nu)] .
 \end{split}                                                       \tag{6}
```

We will establish $`L>0`$ on a neighborhood of the bare band. With $a=\pi\lambda\kappa$, the needed large- $N$ solution is

```math
 \begin{aligned}
 \mu_\lambda&\longrightarrow\mu_0,\qquad
 \Gamma/(aT)\longrightarrow L,\\
 S_\lambda=aT\sigma &\longrightarrow S=\int p_T X/L\,dx,\\
 H_\lambda=4(aT)^2 T\chi &\longrightarrow H=\int w(z)Y/L^2\,dx.
 \end{aligned}                                                     \tag{7}
```

The limits on the right use bare densities evaluated at $x$. Ratios with vanishing numerator outside the band are set to zero. In particular there is no fitted lifetime in (6).

### 2.1 Self-consistency and regularity

For clarity, here is the real-axis argument for (7). In the large- $N$ disorder contraction the two free internal flavor sums cancel the $N^{-2}$ at a pair of vertices. For a fermion line these sums are over the other fermion and the oscillator, for a boson line over both fermions, with a further spin trace of two. The site delta makes both kernels local. Equivalently, after Gaussian averaging the interaction is a product of the two oppositely oriented local flavor-averaged fermion bilocals and the local boson bilocal times $N$. Enforcing these bilocals with conjugate fields and varying the fermion and real-boson trace logs gives the normal saddle $\Sigma(\tau)=\lambda G(\tau){\cal D}(\tau)$ and $\Pi(\tau)=-2\lambda G(\tau)G(-\tau)$, with the propagators averaged over the indicated flavor spectra. The $1/2$ for the real bosons cancels the factor from the Gaussian contraction in their equation. This is the same contraction as [Eqs. (7)–(9) of the source](https://arxiv.org/html/2511.01030v2). The uniform flavor offsets affect only the trace logs. We use the normal saddle connected to zero coupling.

Use $\gamma=-\Im\Sigma/\pi$ as unknown. For an upper-half-plane argument $\xi$, take

```math
 \Sigma(\xi)=\int\frac{\gamma(y)}{\xi-y}dy,\quad
 G(\xi)=\int\frac{D(E)}{\xi-E-\Sigma(\xi)}dE,\quad
 A(x)=-\Im G(x+i0)/\pi .
```

Use the positive-static convention for the displacement propagator. With $f_x=f((x-\mu)/T)$, define

```math
 \begin{split}
 p_\Pi(v)&=2\int A(x)A(x+v)(f_x-f_{x+v})\,dx,\\
 P_\Pi(\xi)&=\int\frac{p_\Pi(v)}{v-\xi}dv,\qquad
 {\cal D}(\xi)=\int\frac{b_0(u)}{u-\xi^2-\lambda P_\Pi(\xi)}du,\\
 \beta(v)&=\Im{\cal D}(v+i0)/\pi,\\
 \gamma(x)&=\lambda\int\beta(v)A(x-v)
            [n_B(v)+1-f_{x-v}]\,dv,\qquad
 n_B(v)=(e^{v/T}-1)^{-1}.
 \end{split}                                                       \tag{8}
```

These spectral convolutions follow by inserting the simple-pole representations in the two imaginary-time products. For example at $`0<\tau<1/T`$ the fermion and boson factors have occupation weights $-(1-f_y)$ and $1+n_B(v)$. At $x=y+v$ their product divided by $-(1-f_x)$ gives $`1+n_B(v)-f_y`$. For the bubble the difference of the forward and reverse occupations gives $`f_x-f_{x+v}`$. Thus $\lambda P_\Pi$ is retained, including its static mass shift.

We give details of small-coupling control since the dc limit is singular at $\lambda=0$. Work on a small real $H^4(\mathbb R)$ ball for $\gamma$ and a compact neighborhood of the free $(T,\mu_0(T))$ curve. The right side of the last line divided by $\lambda$ is a bounded continuously differentiable map into $H^4$ there, with bounded first derivatives for small $\lambda$. The following estimates justify this assertion.

1. The principal-value part of $\Sigma$ is bounded in $H^4$ by the Fourier multiplier for the Hilbert transform. This space embeds in bounded $C^3$ and is an algebra by the product rule. Cauchy transforms of the smooth compact densities $D,b_0$ have bounded derivatives of every fixed order up to each closed half-plane from that side. This follows by integrating their rapidly decaying Fourier transforms over a half-line. For taking derivatives on an open ball one may extend the boundary values a short distance across the real axis by the degree-seven Taylor polynomial in the normal coordinate, separately for each side. Only physical one-sided values enter the solution.
2. Composing the transform of $D$ with $x-\Sigma(x)$ gives $A$ continuously differentiable into $H^4\cap L^1$. On finite intervals use the chain rule, putting at most one highest derivative in $L^2$ and the other factors in $L^\infty$. On the tails the transform is real at real arguments and its first and higher derivatives are $O(|x|^{-2})$ or smaller. In particular $|A(x)|\le C|\gamma(x)|/(1+x^2)$ there, with an integrable bound of the same type for variations using $|\delta\Sigma|$. These estimates also apply to differences by the mean value formula.
3. The two correlations defining $p_\Pi$ map into $H^4\cap L^1$ by the $L^1$ convolution inequality, since multiplication by $f_x$ and its parameter derivatives is bounded on these spaces for $T$ bounded away from zero. Thus $P_\Pi$ has bounded $C^3$ boundary values. Its imaginary part is odd and vanishes at zero. At positive real frequency evaluate the transform of $b_0$ from above, at negative frequency from below. Near zero both are the same analytic function because the support starts at $\eta^2$ and $\lambda$ can be made small. Consequently $\beta=O(|v|)$ there, also for its variations. At large $|v|$ the imaginary part and its variations are $O(|v|^{-4})$ by the same real-axis estimate with argument $v^2+\lambda P_\Pi$. On the remaining compact intervals the bounded derivatives suffice. In particular $\beta$ and $\beta n_B$ are continuously differentiable as $L^1$-valued maps, including temperature differentiation of $n_B$.
4. The last integral divided by $\lambda$ is the sum of convolutions of these $L^1$ kernels with $A$ and $(1-f)A$. This proves the claimed bounds. All constants may depend on the fixed, positive $\eta,\delta$.

Multiplication by $\lambda$ therefore maps the ball into itself with Lipschitz constant below $1/2$ for all sufficiently small $`\lambda>0`$. The fixed point is $C^1$ in the parameters, by inversion of $I$ minus the map derivative by a geometric series. It is physical. Starting with $\gamma=0$, all iterates are nonnegative because $A\ge0$, $p_\Pi(v)\ge0$ for $`v>0`$, and the two factors $\beta(v)$ and $`n_B(v)+1-f_{x-v}`$ have the sign of $v$. In particular the extensions just described never change these iterates. For causality, pairing $v$ with $-v$ gives the denominator $v^2-\xi^2$ in $P_\Pi$ with positive weight $2v p_\Pi(v)$ on $`v>0`$. Thus $\Im P_\Pi$ has the sign of $\Im \xi^2$ away from the imaginary axis. On that axis $`0\le\lambda P_\Pi(i y)\le\lambda P_\Pi(0)<\eta^2`$. This also proves a positive static boson gap in the inverse propagator. The propagators are analytic above the real axis with the indicated spectral representations by Cauchy's formula and their decay. No finite-temperature critical tuning is used.

The density equation is $`\int A(x) f_x\,dx=0.46`$. At $\lambda=0$ its $\mu$ derivative is $`\int D p_T>0`$. Compactness and the implicit function theorem give $`\mu_\lambda\to\mu_0`$ in $C^1$. The last equation of (8) then gives $\gamma/\lambda$ in the limit by putting $A=D$ and $\beta(v)=\mathrm{sgn}(v)b_0(v^2)$. Pairing the two signs of $v$ gives exactly $\kappa T L$ in (6), also after temperature differentiation.

### 2.2 Taking the dc asymptotics

On a compact neighborhood of the band with $L$ bounded below, the scaled Lorentzian powers in (5) are approximate identities in $E$. Their integrals before scaling are $1/(2\pi\Gamma)$ and $3/(8\pi^2\Gamma^2)$ respectively. Change variables to $E=x-\Re\Sigma+\Gamma y$. After scaling, only smooth $X,Y$ at this shifted argument, the ratio $\Gamma/(aT)$ and fixed kernels proportional to $(1+y^2)^{-2},(1+y^2)^{-3}$ remain. Their finite first absolute moments justify differentiating, since $\dot\Sigma=O(\lambda)$ uniformly. Off that neighborhood the real denominator stays separated from zero and grows at infinity, so the scaled integrals and their derivatives vanish there. This proves (7). The argument requires positivity in a neighborhood for each fixed band, not a uniform lower bound as the band is varied.

## 3. An explicit square-lattice dispersion

Define

```math
 q_*=0.46,\quad \Delta=1/4000,\quad m=16,\quad
 A_*=\sqrt{2/(m^2-1)},\quad h(\alpha)=1+A_*\cos m\alpha,\quad
 c=(1-A_*^2)^{3/4}.
```

Use $q$ for enclosed area divided by $(2\pi)^2$. Choose the rotation by
$\varphi(0)=0$ and

```math
 \varphi'(q)=\tfrac14\psi((q-q_*)/\Delta).
```

Use polar coordinates $(R,\theta)$ centered at the origin in the square Brillouin zone. For $0.02\le q\le0.64$ prescribe the contours

```math
 R(q,\theta)=\frac{c\sqrt{4\pi q}}{h(\theta-\varphi(q))}.
                                                                    \tag{9}
```

Use $\langle\cdot\rangle$ for uniform angular average, $\alpha=\theta-\varphi(q)$, $d=h'/h$, $b_q=2q\varphi'(q)$ and $J=1+b_q d$. Differentiating the elementary integral $`\langle (s+A_*\cos m\alpha)^{-1}\rangle=(s^2-A_*^2)^{-1/2}`$ in $s$ gives $c^2\langle h^{-2}\rangle=1$. The elementary integral itself follows by the tangent half-angle substitution. Thus (9) has exactly the stated area. Moreover

```math
 R_q=RJ/(2q),\qquad |b_q d|\le
 2(q_*+\Delta)\frac14\,\frac{16(0.089)}{1-0.089}<3/8 .
```

Here $`A_*<0.089`$. The contours are nested and lie strictly inside the zone since $`4(0.64)<\pi(1-0.089)^2`$.

Define a smooth step $l(t)$ by integrating $\psi(2t-1)$ from $-\infty$ to $t$ and normalizing to $l(+\infty)=1$. Let

```math
  F(q_*)=0,\qquad F'(q)=
  l((q-0.02)/0.02)\ l((0.64-q)/0.01).
```

Use $\epsilon(k)=F(q)$ on (9), extended constantly inside the first contour and outside the last. It is a smooth periodic even dispersion with fourfold symmetry. The flat caps are a convenient way to complete the band away from the thermal window. The finite-range version below needs no exactly flat cap. Since $l(t)+l(1-t)=1$, the two cap energies are $-0.43$ and $0.175$. In particular $`F(q)=q-q_*`$ for $0.04\le q\le0.63$. The band and its reflection have the same transport. If reflection symmetry of the ensemble is desired one can use equal flavor fractions of the two with identical offset distributions.

### 3.1 The transport weights before the flavor shift

Use tildes for the measures before convolution with $\zeta$. The density of states in the open band is $\widetilde D=1/F'$ at $E=F(q)$, with additional atoms on the caps. In the polar basis

```math
 v=\frac{F'\sqrt{q/\pi}}{cJ}\,(h,h'),\qquad
 R R_q=2\pi c^2 J/h^2 .
```

Indeed the normal is proportional to $(1,-R_\theta/R)$ and $`v_R=F'/R_q`$. Fourfold symmetry replaces $v_x^2$ by $|v|^2/2$ under the integral. Thus

```math
 \widetilde X(F(q))= C q F' \mathcal R(q),\qquad
 C=\frac{\langle1+d^2\rangle}{2\pi},\qquad
 \mathcal R=\frac{\langle (1+d^2)/J\rangle}{\langle1+d^2\rangle}.      \tag{10}
```

Pairing $\alpha$ and $-\alpha$ replaces $1/J$ by $1/(1-b_q^2d^2)$. Hence $1\le\mathcal R\le1/(1-(3/8)^2)$, with $\mathcal R=1$ off the rotation interval.

For $Y$, parametrize a contour counterclockwise by arclength $s$. Its tangent is $`(-v_y,v_x)/|v|`$. The integrand of (4) times $ds/|v|$ is exactly $`v_x\,dv_y-v_y\,dv_x`$, by differentiating $v$. In the rotating polar basis the angular derivative of $(h,h')$ has components $(0,h+h'')$. Derivatives of the scalar prefactor cancel in the determinant. Consequently

```math
 \widetilde Y(F(q))=
 \frac{q F'^2}{2\pi^2 c^2}\left\langle
                \frac{h(h+h'')}{J^2}\right\rangle .                \tag{11}
```

Neither transport measure has a cap atom because the velocity vanishes there.

With the rotation switched off, (11) vanishes at every energy, so even the broadened Kubo formula (5) would give zero Hall response. Indeed there is an exact cancellation at $b_q=0$ since
$`\langle h(h+h'')\rangle=1+(1-m^2)A_*^2/2=0`$. To see that the response inside the interval has **one sign**, expand $J^{-2}$ in its absolutely convergent series. Odd powers vanish upon reflection. For $j\ge1$, put $p=2j-2$. The coefficient of $(2j+1)b_q^{2j}$ in the angular average is

```math
 (m A_*)^{2j}\left\langle\sin^{2j}(m\alpha)
  \left[h^{-p}+m^2(h^{-p-1}-h^{-p})\right]\right\rangle .
```

Pair the two signs of $\cos m\alpha$, so $h$ has values $1\pm t$ with $`0\le t<1`$. The paired difference in parentheses is nonnegative since its sum is $`t[(1-t)^{-p-1}-(1+t)^{-p-1}]`$. The first term has paired average at least one by convexity. Hence every displayed coefficient is positive. The $j=1$ term gives the lower bound $`3b_q^2 m^2 A_*^2/2`$ for the full angular average.

### 3.2 After the flavor shift

Convolving all three measures with $\zeta$ gives $D,X,Y$. Define $W=\Delta+\delta=0.00029$, $E_c=0.15$, $R_0=3/8$, and $`Y_0=\int Y(x)\,dx`$. The following bounds will be used.

* $D=1$ on $|x|\le E_c+2\eta$. The bare integrated density at $x=0$ is $`q_*`$ since all the offset Fermi contours are in the linear part of $F$ and the mean offset is zero.
* $0\le X/C\le D$ globally, by (10), $0\le F'\le1$ and $`0.64/(1-R_0^2)<1`$. On $|x|\le E_c$,

```math
       X/C=q_*+x+P(x),\quad
       0\le P\le P_*=(q_*+\Delta)R_0^2/(1-R_0^2),\quad
       P=0\ \text{for }|x|>W .
```

  Here $P$ is the convolution of $q(\mathcal R-1)$ on the rotating strip with the offset density.
* $Y\ge0$, supported on $|x|\le W$. Also

```math
  Y_0\ \ge\
  \frac{\Delta(q_*-\Delta/2)}{20}\,3
          \left(\frac{q_*-\Delta/2}{4}\right)^2\frac{m^2 A_*^2}{2}
  > 2\cdot10^{-7}.                                                 \tag{12}
```

  Indeed on $`|q-q_*|\le\Delta/2`$, $`\psi\ge e^{-1/3}>1/2`$, so $`b_q\ge(q_*-\Delta/2)/4`$. Use (11), $c\le1$, $`\pi^2<10`$ and conservation of integrated weight under convolution.

## 4. Uniform estimates along the fixed-density curve

All functions in this section are the limits in (7). The estimates test local power laws throughout the interval.

### 4.1 Density and its derivative

Set $T_0=1/500$, $T_1=1/125$, $M_0=10^{-7}$, $A_0=18.7$, $e_0=10^{-8}$ and $m_0=1/8000$. For $|\mu|\le M_0$, $`|x|>E_c`$ implies $|z|\ge A_0$ and $`e^{-A_0}<e_0`$. At $\mu=0$ the difference between the thermal density and the zero-temperature density cancels inside the core by oddness. Outside, the absolute error is at most $e_0$ since $D$ has mass one. The $\mu$ derivative is at least $1-2e_0$ throughout this bracket by integrating $p_T$ over the core. Thus

```math
  |\mu_0|\le M_0,\qquad
  \frac{|\dot\mu_0|}{T}\le
   \frac{[A_0/T_0+2(A_0+1)]e_0}{1-2e_0}<m_0 .                    \tag{13}
```

For the second inequality differentiate the density at fixed $\mu$, obtaining $`\int D z w(z)\,dx`$. The part outside the core is bounded by $`A_0 e_0`$. The integral inside equals minus the omitted tails for a constant density on the whole line, bounded by $`2T(A_0+1)e_0`$. Now divide by $T\partial_\mu n$. In particular $\dot z=-z-\dot\mu_0/T$.

### 4.2 Frequency-dependent scattering

Let $`r_*=2\eta/T\le0.01`$. For each sign in (6),

```math
       K_\pm\ge1-r,\qquad |\dot K_\pm|\le4r .
```

In fact $b+r/2=(r/2)\coth(r/2)\ge1$, $-1\le b'\le0$ (differentiate, or use the monotonicities of $b$ and $b+r$), $|f'|\le1/4$ and $|y f'(y)|\le1$. For either shift use $\dot r=-r$ and (13). For each offset argument $s$ at least one of $\zeta(s-\nu),\zeta(s+\nu)$ is at least $\zeta(s)/2$. Shifting toward zero either reduces $|s|$ or puts it within $\delta/2$, because $2\eta\le\delta/2$. This proves

```math
        L\ge0.24 D,\qquad |\dot L|\le L/20 .                       \tag{14}
```

At the two endpoints of the offset-broadened band, an inward shift by $\nu$ has strictly positive density. Its interior has positive density throughout. Thus $L$ is strictly positive on the whole closed band and, by compactness in $x,T$, on a neighborhood, as required in (7).

In the core both shifted densities are one. Pairing the signs gives

```math
 \tfrac12(K_++K_-)=\tfrac r2\coth(r/2)
                    +\tfrac r2 [f(r+z)+f(r-z)-1].
```

For $y=r/2$, $1\le y\coth y\le 1+y^2$ (multiply through by $\sinh y$ and compare series). Its log- $T$ derivative is bounded in magnitude by $2y^2$, since $y^2/\sinh^2 y\ge1-y^2$ by the series for $\sinh^2 y$. The bracket is bounded in absolute value by $r/2$. Its dotted derivative vanishes at $r=0$ and is bounded by $3r$ by the mean value theorem in $r$, using $|f''|\le1/4$, $|y f''(y)|\le1$ and (13). More explicitly differentiate $-(r\pm z\pm\dot\mu_0/T)f'(r\pm z)$ with respect to $r$ for each summand. It follows that throughout $|x|\le E_c$,

```math
            |L-1|\le r_*^2,\qquad |\dot L|\le3r_*^2.              \tag{15}
```

The estimate uses strictly positive quantum oscillator frequencies. No zero-frequency boson replacement has been taken.

### 4.3 Amplitudes and slopes

For a uniform bound define the following numbers at $t=T_0$ (or at any larger lower endpoint $t$ for the subinterval $[t,T_1]$).

```math
 d_*=(2\eta/t)^2,\quad I=(1-d_*)^{-1},\quad
 Z=(W+M_0)/t<0.15,\quad j_*=Z(Z+m_0)/2,\quad l_*=3d_* I .
```

On the pulse $|x|\le W$, $|z|\le Z$. Since
$\dot{\log w}=(z+\dot\mu_0/T)\tanh(z/2)$ and $4w=1-\tanh^2(z/2)$,

```math
 \frac{1-Z^2/4}{(1+d_*)^2}\le\frac{4H}{Y_0}\le I^2,\qquad
       |\dot{\log H}|\le j_*+2l_*<0.012 .                          \tag{16}
```

This uses the sign in (11), so the log derivative is bounded by the largest pointwise bound without amplification from cancellations.

Write $s=S/C$ and subtract $`\int p_T(x)(q_*+x)\,dx=q_*+\mu_0`$ over the full line. The next table bounds the remaining terms and their dotted derivatives in absolute value. Put $`B_*=P_*WI/(2t)`$.

| Term | Amplitude | Dotted derivative |
|---|---:|---:|
| Pulse $P/L$ | $`B_*`$ | $`B_*(1+j_*+l_*)`$ |
| Core $`(q_*+x)(1/L-1)`$ | $`(q_*+E_c)d_* I`$ | $`(q_*+E_c)(4d_*I+3d_* I^2)`$ |
| Outside core | $`2e_0(A_0+7)`$ | $`2e_0[(A_0+2)(A_0+6)+2A_0+11]`$ |

For the pulse use $p_T\le 1/(4T)$ on length $2W$ and $`|\dot{\log p_T}|\le1+j_*`$. For the core use (15) and $`\int|\dot p_T|\,dx\le4`$, since $`|\dot{\log p_T}|\le1+|z|+m_0`$ and $w(z)\le e^{-|z|}$. Outside the core $`X/(CL)\le 1/0.24<5`$ and the absolute value of its dotted derivative is below one by (14). Thus the absolute difference from $`q_*+x`$ is at most $6+|z|$, and the differentiated integrand is bounded by $`p_T[(2+|z|)(6+|z|)+1]`$. Integrating the exponential tails gives the last row.

Add $`M_0,T_1m_0`$ respectively to the column sums. At $t=T_0$ this gives

```math
 |s-q_*|<0.005523,\qquad |\dot s|<0.005960,\qquad
 |\dot{\log S}|<0.013113,\quad |\dot{\log H}|<0.011129.             \tag{17}
```

All numerical inequalities can be checked with rational arithmetic. In particular the upper and lower bounds in (16) and the first column give relative deviations below 0.012152 for $`q_*/s`$ from one and 0.017560 for $`(s/q_*)/(4H/Y_0)`$ from one.

### 4.4 Return to a fixed Hamiltonian

For positive coupling the exact identities are

```math
 \rho=\frac{aT}{S_\lambda},\qquad
 Q_H=4aT^2\frac{S_\lambda}{|H_\lambda|}.
```

Choose $`a_\rho=a/(Cq_*)`$ and $`a_H=16aCq_*/Y_0`$. The limits $S,H$ are bounded strictly away from zero by (12), (16) and (17). Hence the scaled amplitudes and the logarithmic derivatives converge uniformly by (7). The limiting exponent errors are bounded by $0.013113$ and $0.024242$ respectively. The strict margins now give (1)–(2) at **every** sufficiently small positive $\lambda$ simultaneously for the full interval, with $\chi$ of a fixed sign. One chooses $\lambda$ once. The limiting conductivities themselves diverge as the variance goes to zero, so the uncoupled Hamiltonian would not serve as the example.

For a finite-range implementation take symmetric square Fourier truncations of $\epsilon$ from (9). They converge in $C^2$ by smooth periodicity. The three smooth energy densities converge with any fixed number of energy derivatives by integrating against the fixed $\zeta$ and its derivatives in (4). All supports lie in an arbitrarily small enlargement of the original band for large truncation order. The positive minimum of $L$ on the neighborhood in Section 2.2, the positive density derivative and formulas (6)–(7) therefore give convergence of the **limiting** $S,H$ in $C^1$ for these truncations. First fix a finite truncation sufficiently accurate to retain strict margins, then apply Section 2 to that dispersion and fix a sufficiently small positive variance. Small nonzero nearest- and diagonal-neighbor terms may also be included by the same continuity argument. This proves finite-range existence without estimating the required range. The construction is sensitive to band geometry and uses a narrow scale in momentum. It gives no evidence that a short-range two-parameter band suffices.

## Appendix. Weak-field Kubo reduction for (3)

Here are details on the transport input to the proof. We use ordinary equilibrium linear response, taking the uniform dc limit at zero field or its linear-in-field coefficient. A uniform electric perturbation is odd under inversion while the uniform perpendicular field is even. The disorder-averaged on-site propagators are site independent in a uniform field by magnetic translations. Their linear response to a spatially uniform time-dependent vector potential vanishes by inversion, including in the presence of the static field. This holds at each pair of times in the gauge with uniform electric vector potential. Thus the self-energy functional of these on-site propagators has no electric vertex correction. The ensemble is invariant under complex conjugation, so the local equilibrium propagator is even in $B$ as well. These arguments apply to (3) because both vertices of every leading self-energy contraction are on the same site. There is no interband current operator from the offsets.

For completeness, expand the resulting current bubble. Write $`\{g,h\}=g_{k_x}h_{k_y}-g_{k_y}h_{k_x}`$. For straight Peierls phases, multiplying two translation kernels with their phases stripped gives the product of their momentum symbols plus $`iB\{g,h\}/2`$ to first order, up to the charge sign. Indeed the leftover phase for two successive bonds is the flux through their triangle, and Fourier differentiation brings down the two displacement components. In a trace the integrated bracket of two factors vanishes. The single resolvent $`G_a=(a-\epsilon-d_i-\Sigma(a))^{-1}`$ has no linear correction since $`\{\epsilon,G_a\}=0`$.

One can justify this expansion at fixed positive coupling without assuming smooth variation of individual magnetic subbands. Denote Peierls quantization of a symbol by $\mathrm{Op}_B$. Taylor's inequality for the triangle phase bounds the operator norm of the product remainder by a constant times $B^2$ times the product of the absolute second moments of the Fourier coefficients. This follows by summing absolute values of the two bond kernels. In particular $\mathrm{Op}_B(e^{it\epsilon})$ solves the evolution equation for $\mathrm{Op}_B(\epsilon)$ up to a residual of order $B^2$ times a polynomial in $|t|$, since the bracket vanishes and a fixed number of momentum derivatives controls the Fourier moments. Integration against the exact unitary evolution preserves such a polynomial bound. Fourier inversion against the rapidly decaying transform of $\zeta$ now shows that the on-site density

```math
  D_B(E)=\langle 0|\zeta(E-\mathrm{Op}_B(\epsilon))|0\rangle
```

differs from $D$ by $O(B^2)$ in any fixed $C^k$ norm. There is a common compact support by the absolute Fourier sum of $\epsilon$. Replacing $D$ by $D_B$ in Section 2.1 therefore changes the normal solution and chemical potential by $O(B^2)$, by the same contraction and density estimates. This also explains the regularity behind the evenness argument.

At fixed $\lambda$ the zero-field inverse symbol is smooth in momentum with bounded derivatives, by positive broadening around the band and separation elsewhere. Multiplying its Peierls quantization by the direct symbol on either side gives identity up to $O(B^2)$, so the geometric inverse series controls the actual resolvent. This estimate also holds for two real-frequency derivatives by differentiating the residual and inverse, using the $H^4$ bounds. On the frequency tails the resolvent decays as $O(1/|x|)$ and its spectral part as $O(1/x^2)$ or faster. Thus the expansion can be used inside the spectral dc formula below, including the finite part at coincident frequencies, where one may subtract the Taylor terms through first order. Constants here need not be uniform as $\lambda$ decreases.

Place $v_x$ first under the trace. Expanding the remaining product $`G_a,v_y,G_b`$ gives the additional term

```math
 \frac{iB}{2}v_x\{\epsilon,v_y\}(G_a^2G_b-G_aG_b^2).
```

Fourfold symmetry converts $`v_x\{\epsilon,v_y\}`$ to the half-sum in (4), namely $Y/2$ after shell integration. The contact term is symmetric and the static subtraction removes frequency-independent terms.

For the frequency sum at fixed bare energy $E$, write $A=A_E$, $G^R=u-iv$, $v=\pi A$. The continued product of the two propagators has the spectral kernel

```math
 \int dx\,dy\, A(x) A(y)
       \frac{f_y-f_x}{\omega+y-x+i0}.
```

This follows by partial fractions of the two Matsubara poles. Its imaginary slope at zero gives $-\pi\int p_T A^2$ for the longitudinal response. In the field term the two spectral factors become
$`(\partial_E A(x))A(y)-A(x)\partial_E A(y)`$ since $\partial_E G=G^2$ with the common self-energy held fixed. The real slope at zero, swapping $x,y$ in the $f_x$ term, is

```math
 2\int f_y\left[A(y)\partial_y\Re(G^R(y)^2)
               -\partial_E A(y)\partial_y\Re G^R(y)\right]dy
      =-\frac{4\pi^2}{3}\int p_T(y) A(y)^3\,dy .
```

For the first equality to the slope, differentiate the principal-value kernel, equivalently use the finite part for the double pole. Its imaginary derivative cancels by exchange. For the last equality use $\partial_E A=2u A$ and integrate $`-4\pi^2 f_y A^2\partial_y A`$ by parts. This gives (5) with the spin factor two and the two factors of $1/2$ in the magnetic term. The broadening established above is positive near the band at each sufficiently small fixed coupling, so there is no bare pole left in this calculation. The derivation uses one scalar propagator at a time, and the flavor averaging in (4) is done afterwards.

## Reproduction and limits of the check

Run the accompanying verifier with Python 3, for example

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_all.py
~~~

The rational part checks the numerical inequalities in Sections 3–4. It uses the alternating arctangent series with Machin's identity for the bounds on $\pi$, and a positive Taylor partial sum for $\exp(18.7)$. The subinterval rows give simultaneous bounds for every temperature in each indicated interval. The three deliberate failures remove the rotation, detune the shape, and widen the rotating strip. They test these sufficient conditions only. The last calculation directly integrates (10) and (11) by midpoint quadrature at two resolutions as a separate floating-point diagnostic. None of the bounds relies on that quadrature. The analytic large- $N$ reduction and the uniform continuation to positive variance are proved above. The program does not numerically solve the nonlinear saddle at a selected variance.

