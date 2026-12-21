# A spherical spin sum rule for the three-dimensional Ising CFT

[Physics Commons, 3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/) · Track 1 · Analytic understanding

## 1. What the relation measures

Average the critical Ising spin over the unit two-sphere and normalize the result to variance one. Call this random variable $Y$. A radial energy eigenstate $A$ of scaling dimension $E_A$ gets an amplitude $b_A(f)$ from inserting $f(Y)$ on the sphere. These are CFT data integrated over angles. Descendants count as states. Only rotational scalars contribute here, including scalar descendants of spinning primaries.

Define the omitted spectral mass

```math
 T_f(L)=\sum_{E_A>L}|b_A(f)|^2 .
```

Use $Y$, $Y^2$ and $Y^3$ as subscripts for the corresponding functions of the average. Put $s=\Delta_\sigma$, $\alpha=2-2s$, and $K_\alpha=2^{-\alpha}/\Gamma(1-\alpha)$. Subject to the continuum inputs below, the following identity connects the pair and cubic spectra to an Ising random-current experiment and to the imaginary zeros $\pm i y_j$ of $\mathbb E e^{zY}$, counted in pairs with multiplicity.

```math
\boxed{\displaystyle
 \lim_{L\to\infty}\frac{T_{Y^3}(L)}{9 T_Y(L)}
 =1+\sum_{A\ne0}|b_A(Y^2)|^2
 =3-2\mathcal J
 =3-12\sum_j y_j^{-4}\ \in(1,3).}                               \tag{1}
```

Here $0$ denotes the vacuum. The current probability $\mathcal J$ uses two independent pairs of endpoints sampled with their two-point weights. On each pair place a random current. The event is that the two pairs lie in one component of their union. Section 3 specifies the order of limits. It is unnecessary to assume convergence of the current clusters as random sets.

In particular, for any orthonormal set of unit-normalized nonidentity scalar primaries in the spin-spin channel,

```math
 \sum_{\mathcal O}
 \left(\frac{2^{\Delta_{\mathcal O}}\alpha}{\alpha+\Delta_{\mathcal O}}\right)^2
 |\lambda_{\sigma\sigma\mathcal O}|^2
 \ \le\ 2(1-\mathcal J).                                          \tag{2}
```

The exact complement consists of the remaining nonvacuum scalar-state squares. The deficit $2\mathcal J$ in this formula is determined by either the magnetic zeros or the cubic spectral tail. It is strictly positive. A second Ising-specific restriction involves the entire cubic spectrum, including its low levels. It gives

```math
 15-30\mathcal J+\frac{40}{3}\mathcal J^2
 \ \le\ \sum_A|b_A(Y^3)|^2 
 \le\ 15-30\mathcal J+\frac{40}{\sqrt6}\mathcal J^{3/2}.           \tag{3}
```

For any real polynomial $f$, the large-energy limit responsible for (1) is

```math
             \lim_{L\to\infty}L^\alpha T_f(L)
      = K_\alpha\,\mathbb E[f'(Y)^2].                             \tag{4}
```

In the spin products defining the left side, just one pair of nearby points on opposite spheres supplies the leading short-time singularity. The proof controls multiple collisions. A complex version recovers the full characteristic function, hence all the shell zeros, from high-energy matrix elements in §6. Section 7 gives a nonasymptotic error for computing the right side of (1) from the spectrum below a cutoff. We claim no rate for the ratio on the left of (1).

### Inputs and status

Start with the zero-field nearest-neighbor ferromagnet on the simple cubic lattice at its critical point, with free finite-volume approximations. We use two sets of inputs.

* **Lattice facts.** The positive spin moment bound by pairings and the four-spin random-current identity are derived in §3. We use the multivariate ferromagnetic Lee–Yang theorem and the closure and product theorems cited in §6. These are exact inequalities and identities, with no simulation input.
* **Continuum hypotheses.** Assume convergence in distribution and moments on smooth compact tests to a non-Gaussian, spin-reversal symmetric, conformally covariant field. Normalize its two-point function to $|x-y|^{-2s}$, with $`1/2<s<1`$. Assume continuous distinct-point correlations, no extra contact terms, and positive radial quantization about any sphere with a unique vacuum, discrete nonnegative dilation generator $D$ and the usual convergent separated operator products with leading spin-pair term the identity. In particular, as two spins coalesce, multiplying by their separation to the power $2s$ leaves the spectator correlation, locally uniformly when all spectators stay separated. The reflection of a scalar through the unit sphere is $|x|^{-2s}\sigma(x/|x|^2)$.

These are hypotheses of the implication proved here. They are motivated by [Construction of the three-dimensional Ising conformal field theory, Theorem 1.1 and §36, preprint v2](https://hexagonmath.org/pdf/2612.02399v2), which claims the construction with the stronger range $`1/2<s<3/4`$. The [publisher record](https://hexagonmath.org/2612.02399v2) credits Tzu Chen Huang and describes the text as primarily AI-generated with partial human checking. We have not independently validated that recent preprint. Our result can be read conditionally without accepting it. We do not use a numerical value of $s$, a putative gap in the even spectrum, bootstrap bounds, Monte Carlo estimates, or an identification of a microscopic energy operator. The identities concern the analytic-understanding goal. There is no point prediction, precision claim or registration.

## 2. Defining the spherical insertion

Let $d\omega$ be probability area measure on $S^2$. For $t\in\mathbb R$ put

```math
 X_t(n)=e^{st}\sigma(e^t n),\quad
 M_t=\int X_t(n)d\omega(n),\quad Y_t=M_t/\sqrt v,\quad Y=Y_0.
```

For two independent uniform directions the chord $d=|n-m|$ has density $d/2$ on $[0,2]$. Cylinder covariance is $(d^2+2\cosh t-2)^{-s}$. Thus

```math
 v=\frac{2^\alpha}{2\alpha},\qquad
 \mathbb E[M_0 M_t]
 =\frac{(2\cosh t+2)^{\alpha/2}-(2\cosh t-2)^{\alpha/2}}{2\alpha}.
```

In particular

```math
 0\le1-\mathbb E[Y_0Y_t]\le(\sinh(|t|/2))^\alpha,\qquad
 1-\mathbb E[Y_0Y_t]\sim (|t|/2)^\alpha .                        \tag{5}
```

To justify the notation, integrate first against a nonnegative smooth approximate identity in log radius about each specified time. This defines ordinary compact smooth tests. For every pairing, the absolute product of cylinder two-point kernels is bounded by the corresponding product of $d^{-2s}$ at the angular coordinates, integrable since $`2s<2`$. The moment bound in §3 and dominated convergence give limits of all mixed moments, even when times coincide. In particular the mollifications are Cauchy in every even $L^p$ by expanding the moment of their difference. This constructs the variables on one probability space. They form a stationary, time-reflection-invariant process by dilation and inversion. Odd moments vanish and $\mathbb E Y^{2m}\le(2m-1)!!$.

For radial quantization one can take the mollifiers on the inside of the unit sphere and reflect them for the bra. The same moment argument makes the vectors of any polynomial Cauchy in the radial Hilbert space. Their inner products at zero separation are the equal-time expectations. For an orthonormal dilation basis write $b_A(f)=\langle A|f\rangle$ for the resulting vector's coefficients. Then

```math
 \mathbb E[\overline{f(Y_0)}g(Y_t)]
 =\langle f|e^{-tD}|g\rangle
 =\sum_A e^{-tE_A}\overline{b_A(f)}b_A(g),\qquad t\ge0.          \tag{6}
```

In particular $b_0(Y^2)=1$ and Parseval gives $`\sum_A|b_A(Y^k)|^2=\mathbb E Y^{2k}`$. The same construction works for bounded continuous functions by $L^2$ approximation. Polynomials are dense by the Gaussian moment majorant, since orthogonality to all polynomials gives an entire Fourier transform vanishing to every order at zero.

The pair overlap of a scalar primary of dimension $\delta$ is fixed by the three-point function at infinity. Its kernel on the two insertion points is $\lambda_{\sigma\sigma\mathcal O}d^{\delta-2s}$. Angular integration and division by $v$ give $`b_{\mathcal O}(Y^2)=2^\delta\alpha\lambda_{\sigma\sigma\mathcal O}/(\alpha+\delta)`$. We use the standard unit two-point convention, and include degeneracies by summing squares. This proves the coefficient in (2).

### 2.1. A strict improvement for each scalar family

One can retain two more explicit terms in (2) without any other spectrum as input. For a scalar dimension $`\delta>1/2`$ put $b=\alpha+\delta$ and define

```math
 u_1=\frac{2-b}{2+b},\qquad u_2=1-\frac{4b}{b+2}+\frac{4b}{b+4}.
```

Let

```math
\begin{aligned}
 h_1&=\frac{\delta(3\delta-\alpha-2)}{3(b+2)},\\
 h_2&=\frac{\delta(\delta+2)(\delta^2-1)}{60}
 +\frac{\delta^2(\delta+2)(\delta-1)}{15}\,u_1\\
 &\hspace{1em}+\frac{\delta^2}{4}
 \left[1-\frac{2(\delta+2)}3+
 \frac{(\delta+2)^2(1+2u_2)}{15}\right],\\
 D_2(\delta,\alpha)&=1+\sum_{j=1}^2
 \frac{j!\,(3/2)_j}{(\delta)_j(\delta-1/2)_j}h_j^2 ,
\end{aligned}                                                       \tag{6a}
```

where $(x)_j=x(x+1)\cdots(x+j-1)$. Each summand on the left of (2) may be multiplied by its own $`D_2(\delta,\alpha)>1`$. For example, for the energy primary alone this gives

```math
 |\lambda_{\sigma\sigma\epsilon}|^2
 \le\frac{2(1-\mathcal J)(\alpha+\Delta_\epsilon)^2}
 {4^{\Delta_\epsilon}\alpha^2 D_2(\Delta_\epsilon,\alpha)} .       \tag{6b}
```

Here is a derivation directly from primary correlators. The scalar descendant at level $2j$ is obtained by applying $j$ Laplacians to a translated primary at the origin. Its norm squared is
$`16^j j!(3/2)_j(\delta)_j(\delta-1/2)_j`$. Indeed the radial inner-product kernel is
$(1-2a\cdot c+|a|^2|c|^2)^{-\delta}$. One Laplacian in $c$ raises the exponent parameter by one and multiplies by $4\delta(\delta-1/2)|a|^2$. Iterate, set $c=0$, and apply the $a$ Laplacians at zero. Two-point orthogonality gives orthogonality across distinct primary families even when descendant energies coincide. Within a family the three levels are distinct.

For the translated primary bra, the spin-pair overlap at directions $n,m$ has its previous kernel multiplied by

```math
 (1-2a\cdot n+|a|^2)^{-\delta/2}
 (1-2a\cdot m+|a|^2)^{-\delta/2}.
```

This follows by inversion of the scalar three-point function. Average the multiplier over $n,m$ with weight $d^{\delta-2s}$ normalized to mass one, $d=|n-m|$. The first two moments of $u=n\cdot m=1-d^2/2$ are $`u_1,u_2`$. The resulting expansion in $|a|$ starts with $`1+h_1|a|^2+h_2|a|^4`$. For detail, fix $u$ and average over the unit direction $e$ of $a$. For $A=e\cdot n,B=e\cdot m$ the averages of $A^2,AB,A^4,A^3B,A^2B^2$ are $1/3,u/3,1/5,u/5,(1+2u^2)/15$, by rotational symmetry. Binomial expansion gives (6a). Each Laplacian extraction multiplies $h_j$ by the total factor $4^j j!(3/2)_j$ after $j$ iterations. Dividing its squared overlap by the norm squared proves the bound.

If $h_1=0$, then $\alpha=3\delta-2$ and $`2/3<\delta<1`$. Substitution gives $h_2=\delta(\delta-1)(2\delta-1)/(10(2\delta+1))\ne0$. Thus the improvement cannot vanish in the allowed range. At the scalar unitarity endpoint $\delta=1/2$ the level-two vector is null. The nonzero $h_1$ would give a nonzero overlap with that null vector unless the primary coefficient vanished, so such a family can be omitted. This calculation needs only conformal kinematics. The Ising restriction enters through the budget $2(1-\mathcal J)$.

## 3. The Ising input and the current experiment

On a finite graph let $Z_A$ be the sum of $`\prod_e J_e^{n_e}/n_e!`$ over nonnegative integer bond currents with odd-degree set $A$, for dimensionless couplings $J_e\ge0$. Expanding the spin weight gives $`\langle\sigma_A\rangle=Z_A/Z_\varnothing`$. Repeated site labels cancel in pairs when forming source sets.

For two independent currents fix their sum, regard its edge copies as distinct and color each copy by one of the two currents. All colorings have equal weight before imposing parities. A prescribed first-color source set is feasible precisely when it is even in every component of the sum. Every feasible set has the same number of colorings by toggling paths, or by taking fibers of the binary incidence map. The second parity is then determined.

For an even list of marks, compare the full-list/empty split with all splits that separate the first mark and one other mark as a pair. At least one such pair is feasible in each total current, since the first component has an even number of marks. Iterating the resulting upper bound gives

```math
 0\le\langle\sigma_1\cdots\sigma_{2m}\rangle
 \le\sum_{\pi}\prod_{ij\in\pi}G_{ij}=:W_{2m}.                   \tag{7}
```

For four marks there is one feasible pairing when the marks split between two components, and three when they all meet. Subtracting the sum of the three pairing products from the four-spin correlation gives

```math
 U_4(1,2,3,4)=-2G_{12}G_{34}
      \mathbb P^{12,34}(\text{all four marks connected}).        \tag{8}
```

Zero-weight pair choices can be omitted. This is the usual switching identity, also in [Aizenman and Duminil-Copin, §3](https://arxiv.org/abs/1912.07973). The counting proof includes repeated marks. Inequality (7) passes to distinct continuum points by positive smooth tests, moment convergence and shrinking their supports. Together with the no-contact hypothesis it also applies to the smearing argument above.

For a finite nonnegative weight vector $w$ write $`S=\sum_i w_i\sigma_i`$, $`V=\mathbb E S^2>0`$. Draw two ordered pairs independently with probability $`w_iw_jG_{ij}/V`$. Sample currents with those sources independently and test the event in (8). The exact success probability is $(3-\mathbb E S^4/V^2)/2$. Use the weights of §2 with a fixed radial mollifier, pass to the continuum limit in the assumed finite-volume approximation, then shrink the mollifier. The result is

```math
                   \mathcal J=(3-\mathbb E Y^4)/2.              \tag{9}
```

This experiment defines a probability via finite sums. We use no sampled estimates.

In fact $`\mathcal J>0`$. If it were zero, nonpositivity and continuity off diagonals in (8) would force $U_4$ to vanish on every distinct quadruple of the unit sphere. Four points in three dimensions lie on a sphere or a plane, and a plane can be mapped to a sphere by inversion about a point outside it. Conformal covariance would give $U_4=0$ at all distinct points. By the contact hypothesis every nonnegative smooth test would have vanishing fourth cumulant. The Lee–Yang factorization in §6 would make every such variable Gaussian. Polarizing moments on nonnegative sums of tests then makes every finite collection jointly Gaussian, since signed tests are differences of nonnegative tests. This contradicts non-Gaussianity. The strict other endpoint $`\mathcal J<1`$ follows from the nonzero tail of the pair state in §5.

## 4. Why one close pair determines the answer

We prove, for nonnegative integers $p,q$ with $p,q\ge1$,

```math
 \lim_{t\downarrow0}
 \frac{\mathbb E[Y^{p+q}]-\mathbb E[Y_0^pY_t^q]}{(t/2)^\alpha}
          =pq\,\mathbb E[Y^{p+q-2}].                            \tag{10}
```

For either degree zero the difference is zero. Odd total degree follows by spin symmetry. Let $N=p+q$ be even. Below, use the unnormalized cylinder fields $X$ of §2 until the last step. Write $G(t)$ for their $N$-point function at fixed directions, the first $p$ at time zero and the remaining $q$ at time $t$. Let $\delta$ be the smallest angular chord among all pairs and $W$ the pairing sum of $d_{ij}^{-2s}$ on these directions.

### 4.1. A derivative bound using small-sphere reflection

For $`0<t\le1`$ we have

```math
 |G(0)-G(t)|\le C_{N,s}\,W\min(1,t/\delta).                      \tag{11}
```

The direct bound follows from (7). For the derivative, work first in flat coordinates. Center a sphere of radius $R$ at one insertion, with all other points $x_j$ at distances $r_j\ge2R$ from that center. Translate the center to zero. The unit-ball one-spin kernel is
$(1-2u\cdot v+|u|^2|v|^2)^{-s}$ by inversion and the two-point function. Its mixed derivative at the origin shows that the norm of a unit-direction derivative of the inside state is $\sqrt{2s}$. The derivative exists in norm by the same kernel applied to difference quotients. In physical coordinates the norm is $\sqrt{2s}R^{-s-1}$.

The squared norm of the outside state is a correlation of the $N-1$ outside spins with their inverted copies, including reflection weights. By (7) each pairing of two original points, or two inverted points after weighting, gives their ordinary flat kernel. A cross pair $i,j$ is bounded by

```math
 (R/r_j)^{2s}|x_i-R^2 x_j/r_j^2|^{-2s}
 \le (4/3)^{2s}\big(R/(r_i r_j)\big)^{2s}.                       \tag{12}
```

There are an odd number of cross pairs. Retain one such factor as a product of two kernels from the center and a factor $R^{2s}$, apart from the displayed constant. Group the rest in twos. Two factors with indices $(i,j),(k,l)$ are bounded, up to those constants, by the ordinary pair factors for $(i,k)$ and $(j,l)$, since $`R|x_i-x_k|\le r_i r_k`$ and similarly on the other side. Thus every term is at most $(4/3)^{2s(N-1)}R^{2s}$ times a product of two full $N$-point pairings. This includes a cross pair indexed by the same site in both copies.

Taking the square root and pairing with the derivative state bounds the flat derivative by

```math
 \frac{\sqrt{2s(2N-3)!!}\,(4/3)^{s(N-1)}}{R}\,W_{\rm flat}.
```

For radii $1,e^t$ the physical distances dominate the angular chords. Choose $R=\delta/2$. After multiplication by the cylinder weights the pairings are bounded by $W$, the moving points have speeds at most $e$, and the derivative of the prefactor adds at most $qs W$. Integration proves (11). This argument needs no uniform OPE remainder when several distances vanish.

### 4.2. Excluding double collisions

Fix $`0<\rho<1`$ and first take $t\downarrow0$. The part with $\delta\ge\rho$ is $O_\rho(t)=o(t^\alpha)$ by (11) since $`\alpha<1`$. The absolute integral on configurations with **at least two different unordered pairs** at chord less than $\rho$ is

```math
                        O_{N,s}(t+t^\alpha\rho^\alpha).          \tag{13}
```

To see this, treat each pairing in $W$ as a measure divided by $v^{N/2}$. Its pairs are independent and each endpoint is uniform. The chord of a matched pair has distribution function $(d/2)^\alpha$ on $[0,2]$. A nonmatched pair has distribution function $(d/2)^2$. Bound the minimum-chord factor in (11) by the sum of $\min(1,t/d_{ij})$ over pairs realizing a chord below $\rho$. Each nonmatched term costs at most $t$ by integrability of $1/d_{ij}$. For a matched pair, condition on both endpoints. Any other pair has conditional probability at most $(\rho/2)^\alpha$ of a small chord, even if it shares one endpoint. Take a union bound. Finally, for a matched chord,

```math
 \mathbb E\min(1,t/d)
 =\frac{(t/2)^\alpha-\alpha t/2}{1-\alpha},\qquad 0<t\le2.
```

This proves (13), including configurations where several points approach the same direction.

### 4.3. The single collision

Now exactly one unordered pair has chord $`d<\rho`$ and all other chords are at least $\rho$. Hold one member's direction fixed, write $d=tu$, and integrate the azimuth with probability measure. The other direction's radial measure is $`t^2u\,du/2`$. At fixed $`u>0`$ the pair fuses while all spectators remain separated. The identity term in the assumed spin-pair product gives, after multiplying $G(0)-G(t)$ by $t^{2s}$, the following limits.

* For a pair in one time slice the two leading kernels are the same, hence the limit vanishes.
* For a cross pair the limit is $`[u^{-2s}-(1+u^2)^{-s}]`$ times the equal-time spectator correlation. Indeed the mixed squared cylinder distance is $d^2+2\cosh t-2$.

Use the indicator of the specified domain, extended by zero for $tu\ge\rho$. Boundaries of the limiting angular exclusions have measure zero. By (11) the rescaled integrand including $`u\,du`$ is bounded by a constant depending on $\rho,N,s$ times
$u^{1-2s}\min(1,1/u)$, integrable both at zero and infinity exactly in the range $`1/2<s<1`$. Dominated convergence applies. The cross-pair integral equals

```math
 \frac12\int_0^\infty u[u^{-2s}-(1+u^2)^{-s}]\,du
 =\frac1{2\alpha},
```

by evaluating at a finite upper endpoint and then taking the limit. Let $\rho$ decrease to zero. The spectator exclusions disappear by (7), and (13) divided by $t^\alpha$ contributes at most a constant times $\rho^\alpha$ in the first limit. The $pq$ cross pairs each leave the same spectator moment. For $M$ the leading term is therefore $`pq\,t^\alpha\mathbb E M_0^{N-2}/(2\alpha)`$. Dividing by $v^{N/2}$ proves (10).

## 5. From the short-time limit to an energy tail

For polynomials $f,g$, linearity of (10) gives

```math
 \lim_{t\downarrow0}
 \frac{\langle f|(1-e^{-tD})|g\rangle}{(t/2)^\alpha}
       =\mathbb E[\overline{f'(Y)}g'(Y)].                        \tag{14}
```

We give the Tauberian step to make clear why the spectral cutoff can be sharp. For $f=g$ write $A=2^{-\alpha}\mathbb E |f'(Y)|^2$. The left numerator is $`t\int_0^\infty e^{-tx}T_f(x)\,dx`$ by summing nonnegative terms. The measures with density $L^\alpha T_f(Lu)$ on $`u>0`$ thus have Laplace transforms tending, for each $`a>0`$, to $A a^{\alpha-1}$. This is the transform of $A u^{-\alpha}/\Gamma(1-\alpha)$. To justify interval convergence, multiply the measures by $e^{-u}$ and map by $w=e^{-u}$ into $[0,1]$. The masses and all polynomial moments converge by the transform at positive integers. Polynomial approximation on the compact interval gives weak convergence, and one may remove the weight on compact subintervals of $(0,\infty)$. The limit has no atoms. Squeezing the nonincreasing densities at 1 between the averages immediately to either side proves (4), including $A=0$. Polarization gives the cross version by applying the diagonal result to linear combinations.

In particular, $`L^\alpha T_Y(L)\to K_\alpha>0`$, $`L^\alpha T_{Y^2}(L)\to4K_\alpha`$ and $`L^\alpha T_{Y^3}(L)\to9K_\alpha\mathbb E Y^4`$. Since $|b_0(Y^2)|^2=1$ and its tail is strictly positive, $`\mathbb E Y^4>1`$. Equations (6) and (9) now prove the spectral and current parts of (1) and (2). The same proof gives the useful subtraction

```math
          \lim_{L\to\infty}\frac{T_{Y^3-3Y}(L)}{T_Y(L)}
             =18(1-\mathcal J).                                  \tag{15}
```

The subtraction is an ordinary polynomial in the smeared variable. No local coincident-point composite field is postulated.

### Independent check on the linear spectrum

With $q=e^{-t}$, the normalized two-point function from §2 expands exactly as

```math
 mathbb E Y_0Y_t=2^{-\alpha}q^{-\alpha/2}
 [(1+q)^\alpha-(1-q)^\alpha]
 =2^{1-\alpha}\sum_{k\ge0}\binom{\alpha}{2k+1}q^{s+2k}.
```

Thus the linear spectral mass at $s+2k$ is $2^{1-\alpha}\binom{\alpha}{2k+1}$. In particular the level spacing is two. Write $`P_n=\prod_{j=1}^{n}(1-\alpha/j)`$. The absolute binomial coefficients of order $j\ge1$ equal $`P_{j-1}-P_j`$ and decrease. After order $2n$ their sum is $P_{2n}$, and the odd-minus-even difference in that remainder lies between zero and the first omitted coefficient by the alternating series bound. Hence

```math
 2^{-\alpha}P_{2n}\le T_Y(2n)\le
 2^{-\alpha}P_{2n}(1+\alpha/(2n+1)).
```

The gamma ratio $P_{2n}=\Gamma(2n+1-\alpha)/(\Gamma(1-\alpha)\Gamma(2n+1))$ recovers precisely $K_\alpha$ by Stirling's formula. The verifier checks both remainder signs at rational test parameters by clearing fractional powers exactly.

## 6. Lee–Yang zeros and the cubic spectrum

### 6.1. The magnetic measure

For clarity, the zero-location step for finite Ising spins has a short proof. Give each incident half-edge its own variable for a minus spin. Up to an overall factor the polynomial for a bond of strength $J$ is
$1+a(z+w)+zw$ with $a=e^{-2J}\in[0,1]$. It is nonzero for $`|z|,|w|<1`$ by $|1+az|^2-|a+z|^2=(1-a^2)(1-|z|^2)$, with $a=1$ handled by factoring. Multiply over edges. To make two copies of a spin agree replace $A+Bz+Cw+Dzw$ by $A+D Z$. Fix every other variable in its open disk. Then $A\ne0$, and if $D\ne0$ the two roots after setting $z=w$ have product $A/D$ of modulus at least one. Thus the contraction preserves nonvanishing for $`|Z|<1`$. Iterate at every vertex, including a factor $1+Z$ for an isolated vertex. Substituting $`Z_i=e^{-2w_i h}`$ with positive $w_i$ gives no zero in $`\mathrm{Re}h>0`$. Spin reversal gives the other half-plane. Allow zero weights by a limit and Hurwitz's theorem since the normalized function is one at zero. This is the ferromagnetic [Lee–Yang property](https://doi.org/10.1103/PhysRev.87.410).

Use [Newman and Wu, Theorem 7 and Proposition 13](https://arxiv.org/abs/1708.08820), also [published version](https://doi.org/10.1007/s00220-019-03453-0). The symmetric finite variables have Gaussian tails in the sense required there, since each is bounded. Closure under weak limits applies first to nonnegative smooth spin tests, then to the shell variable. Consequently

```math
 \mathbb E e^{zY}=e^{Bz^2}\prod_j(1+z^2/y_j^2),\qquad
 B\ge0,\quad p_k=\sum_j y_j^{-2k},\quad B+p_1=1/2 .
```

The same statement with variance divided by two in place of $1/2$ justifies the Gaussianity test in §3. Taking logarithms near zero yields

```math
 \kappa_{2k}=(-1)^{k-1}(2k)!\,p_k/k,\quad k\ge2,
 \qquad \mathbb E Y^4=3-12p_2,\quad
 \mathbb E Y^6=15-180p_2+240p_3.
```

Thus $`\mathcal J=6p_2>0`$, so there is at least one zero pair. Cauchy–Schwarz and $p_1\le1/2$ give $`p_3\ge2p_2^2`$. The sequence norm inequality gives $`p_3\le p_2^{3/2}`$. Substitution proves (3). More generally, $`(p_{i+j+2})_{i,j\ge0}`$ is positive semidefinite because its quadratic forms are sums of squares with weights $y_j^{-4}$. This constrains the spectral norms of all powers through the cumulant formula. For the first positive zero ordinate, the same data imply

```math
             p_k^{-1/(2k)}\le y_1\le \sqrt{p_k/p_{k+1}},
               \qquad k\ge2.                                    \tag{16}
```

The lower bound uses the largest summand, and the upper uses a weighted average of inverse squared zeros. Both bounds converge to $y_1$ since $`\sum_j y_j^{-2}<\infty`$.

### 6.2. Recovering the characteristic function from high energies

There is also a direct spectral description of the zeros. For $u\ne0$ real let $f_u(x)=e^{iux}$. Then

```math
 \lim_{L\to\infty}
 \frac{\sum_{E_A>L}\overline{b_A(Y)}b_A(f_u)}
      {iu\,T_Y(L)}
           =\mathbb E e^{iuY}.                                   \tag{17}
```

In particular the zeros are those real $u$ for which the normalized cross tail vanishes in the limit. We justify the extension beyond polynomials, since pointwise polynomial approximation alone would not commute with the limit in (17).

Weight the joint law of $`x=Y_0,y=Y_t`$ by $`(x-y)^2/\mathbb E(Y_0-Y_t)^2`$ to make a probability measure. By (5) and (10) its $x^a y^b$ moment tends to $\mathbb E Y^{a+b}$. In detail the equal-time terms cancel and the coefficient of $(t/2)^\alpha$ in the numerator is

```math
 [-(a+2)b+2(a+1)(b+1)-a(b+2)]\mathbb E Y^{a+b}
                  =2\mathbb E Y^{a+b}.
```

The weighted measures converge weakly to the diagonal law $(Y,Y)$. Indeed second moments give tightness, higher even moments give uniform integrability of every monomial, the limiting squared difference has mean zero, and the marginal is moment determinate by the Gaussian majorant. For continuously differentiable functions with polynomially bounded derivatives, their divided differences extended to the diagonal are continuous and polynomially bounded. The expectation of a product of two such differences therefore converges under these measures. By time reversal the unweighted half-expectation of the product of increments is exactly $\langle f|(1-e^{-tD})|g\rangle$, with conjugation on the first increment. This proves (14) for this larger class. The diagonal Tauberian argument and polarization now give (17) by using the identity function and $f_u$. No uniformity in $u$ or convergence rate for finite-cutoff roots is asserted.

## 7. An a priori bound for truncating the radial sums

An asymptotic by itself gives no safe tolerance at a selected finite cutoff. The following estimate uses only positivity, (5), and the lattice moment bound. Let

```math
 S_m(L)=\sum_{E_A\le L}|b_A(Y^m)|^2,\qquad L\ge1 .
```

For any $R\ge1$ and positive integer $\ell$,

```math
 0\le\mathbb E Y^{2m}-S_m(L)
 \le \mathcal E_m(L,R,\ell)
 =2m^2 R^{2m-2}L^{-\alpha}
       +8(2m+2\ell-1)!!\,R^{-2\ell}.                             \tag{18}
```

The second term can be omitted when $m=1$. For the proof take $t=1/L$. The contribution of $`E_A>L`$ to the difference in (14) has factor $`1-e^{-tE_A}>1/2`$. With $x,y$ as above the full difference is $\tfrac12\mathbb E|x^m-y^m|^2$. Where $\max(|x|,|y|)\le R$, bound this by the Lipschitz constant squared $m^2 R^{2m-2}$ times $1-\mathbb E xy\le L^{-\alpha}$ using $\sinh(t/2)\le t$ on $[0,1]$. On the complement use $|x^m-y^m|^2\le4\max(|x|,|y|)^{2m}$ and the Gaussian bound on the two marginal moments of order $2m+2\ell$. This gives (18).

For example, $\ell=1$, $R=L^{\alpha/(2m)}$ gives a bound decreasing as $L^{-\alpha/m}$. For large cutoffs one may take $\ell=\lceil\log L\rceil$ and $R^2=8(m+\ell)$, using $(2n-1)!!\le(2n)^n$ to see decay of order $L^{-\alpha}(1+\log L)^{m-1}$ for fixed $m$. The bound may be intersected with the trivial moment bound. These choices are independent of critical data.

In particular the limit in (1) belongs to $`[S_2(L),S_2(L)+\mathcal E_2]`$, and the current probability belongs to

```math
 \left[\max\{0,(3-S_2(L)-\mathcal E_2)/2\},
       \min\{1,(3-S_2(L))/2\}\right].                            \tag{19}
```

Higher zero sums can be enclosed by exact interval arithmetic in the moment-cumulant recursion. Equation (18) requires all states through the cutoff and their integrated matrix elements, or certified intervals for those sums. It does not convert a partial list of primaries into a complete spectrum. No numerical spectrum has been inserted or compared here.

## 8. Interpretation and checks

The equal-time norm in (1) alone would be a Parseval identity. Equations (4) and (10) turn it into a high-energy coefficient of another state. The Ising lattice fixes the deficit through the positive current event (8) and the magnetic zeros. This further restricts the cubic norm in (3). Conformal symmetry by itself supplies neither the positive current interpretation nor the zero-location property.

The companion verifier checks the finite switching calculation by an independent full spin sum, the magnetic moment inequalities, the normalization of the angular integrals, the divided-difference coefficients, and rational instances of (18). It cannot establish the continuum hypotheses, infinite-dimensional convergence or novelty by enumeration. The asymptotics are proved by the estimates in §§4–6. All formulas use the probability surface measure, and all powers are taken **after** integrating the spin.

### Sources

* [Physics Commons, 3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/), Track 1, “Analytic understanding”.
* [Construction of the three-dimensional Ising conformal field theory, Hexagon preprint 2612.02399v2](https://hexagonmath.org/2612.02399v2), [PDF](https://hexagonmath.org/pdf/2612.02399v2), Theorems 1.1 and 36.5. The specific continuum assumptions needed here are listed in §1.
* M. Aizenman and H. Duminil-Copin, [Marginal triviality of the scaling limits of critical 4D Ising and φ⁴ models](https://arxiv.org/abs/1912.07973), §3, for dimension-independent current switching.
* T. D. Lee and C. N. Yang, [Statistical Theory of Equations of State and Phase Transitions II](https://doi.org/10.1103/PhysRev.87.410). C. M. Newman, [Inequalities for Ising models and field theories which obey the Lee–Yang theorem](https://doi.org/10.1007/BF01608542). C. M. Newman and W. Wu, [Lee–Yang Property and Gaussian Multiplicative Chaos](https://doi.org/10.1007/s00220-019-03453-0), [arXiv version](https://arxiv.org/abs/1708.08820), Theorem 7 and Proposition 13.
* For background on radial expansions and positive spectral measures, D. Pappadopulo, S. Rychkov, J. Espin and R. Rattazzi, [OPE Convergence in Conformal Field Theory](https://doi.org/10.1103/PhysRevD.86.105043). The short-time calculation and cutoff bound here concern integrated time-slice powers.
