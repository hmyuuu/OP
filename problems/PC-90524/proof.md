# Periodic rigidity and escape from the one-dimensional $\phi^4$ kink

**Partial result for [PC-90524](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90524), [proposal 3897](https://github.com/OpenRSI-Foundation/physics-commons/issues/3897).**

The result below constrains one of the proposed counterexamples, a persistent periodic wobble, including motion that repeats up to translation. It applies to the exact equation and requires neither spatial symmetry nor a localization hypothesis on the data. The first conclusion is a spatial exclusion scale. In the range of periods specified below, any small nontrivial periodic motion must be exponentially small near the kink, even on intervals of length comparable to the **inverse square** of its peak amplitude. Its oscillations, if they exist, must occur much farther away than their own width.

There is also a result for **all** small data in §9. In an instantaneous Lorentz frame we construct a center and velocity with acceleration of the velocity parameter bounded by the cube of a localized perturbation norm. A correction for the threshold alone reduces the full local limit to one sufficient spacetime bound on the remainder after subtracting both slow profiles. Fourth-power integrability of both amplitudes then follows. Proving that remainder bound for the entire energy ball remains open here.

## 1. Periodic result

Use the variables $t=t_{\rm physical}/\sqrt2$, $x=x_{\rm physical}/\sqrt2$. Thus

```math
 \phi_{tt}-\phi_{xx}+2\phi^3-2\phi=0,\qquad
 h=\tanh x,\quad V=1-h^2,\quad L=-\partial_x^2+4-6V.
```

Energy in these variables has potential $(1-\phi^2)^2/2$, equals $\sqrt2$ times the physical energy, and is $4/3$ for $h$. The two energy-space norms before and after rescaling are equivalent. All formulas below use the rescaled variables.

**Theorem.** Put $`\delta=\|\phi(0)-h\|_{H^1}+\|\phi_t(0)\|_2`$. There are absolute positive constants $`\delta_*,c_0,c,C`$ with the following properties. Suppose $`0<\delta<\delta_*`$ and, for some $\ell\in\mathbb R$,

```math
 \phi(t+T,x+\ell)=\phi(t,x),\qquad 0<T\le c_0\delta^{-1/2}.
 \tag{1}
```

Then $|v|=|\ell/T|\le C\delta$. Take the Lorentz frame of speed $v$ and a fixed spatial translation there, specified below. In this frame either $\phi=h$ or all the following conclusions hold. Write $u=\phi-h$ in that frame.

* With $\gamma_v=(1-v^2)^{-1/2}$, the period $T/\gamma_v$ is an integer multiple of the minimal period $2\pi/\omega$. With $a(x)$ the coefficient of $e^{i\omega t}$ in $u$ and $A=\max_x |a(x)|$, one has $`0<A\le C\delta^2`$ and

```math
 d=4-\omega^2=12A^2+O(A^3).
 \tag{2}
```

* For $`U(x)=\|(u,u_x)(\cdot,x)\|_{H^1_t\times L^2_t}`$, using **averaged** time integrals over one period and the Hilbert sum norm,

```math
 \sup U\asymp A,\qquad
 \sup_{|x|\le c/A^2} U(x)\le C e^{-c/A}.
 \tag{3}
```

In particular the maximum is outside this interval. The same exponential bound, with smaller $c$, holds in the spatial energy norm on this interval uniformly in time.
* There are $J\ge1$ peaks $x_j$ with $`|x_j|, |x_j-x_i|\ge c/A^2`$ for $i\ne j$ (the position bound applies also for $J=1$). On bounded $s$ intervals, uniformly over these peaks, for appropriate phases $\theta_j$,

```math
 A^{-1}a(x_j+s/A)=e^{i\theta_j}\mathrm{sech}(\sqrt{12}\,s)+o(1)
 \quad\text{in }C^1_s .
 \tag{4}
```

The time harmonics other than $\pm1$ are $O(A^2)$ in the norm defining $U$, uniformly in $x$. The **rest-frame energy** satisfies

```math
 E_{\rm rest}-4/3=(1+o(1))\,\frac43 J\sqrt d.
 \tag{5}
```

Here and throughout, limits refer to arbitrary such nontrivial solutions as $\delta\to0$. No bound on $J$ independent of the data is assumed.
* In the original frame, at the initial time,

```math
 \int_{|x|\ge cJ/A^2} (|\phi-h|^2+|\phi_x-h'|^2+|\phi_t|^2)(0,x)\,dx
 \ \ge cJA.
 \tag{6}
```

Thus for each fixed $\rho\ge0$ the norm with multiplier $\langle x\rangle^\rho=(1+x^2)^{\rho/2}$ on the three initial differences is bounded below by $c_\rho J^{\rho+1/2}A^{1/2-2\rho}$. In particular sufficiently small data in the norm with multiplier $\langle x\rangle^{1/4}$ on each of the three differences cannot give a nontrivial solution of (1). For any fixed exponent greater than $1/4$, even a fixed upper bound on that weighted norm suffices as $\delta\to0$. Also no perturbation supported in $`|x|<c'\delta^{-4}`$ can give such a wobble, for a sufficiently small absolute $c'$.

**Relation to the proposed limit.** Within (1), the pure boosted translate satisfies the proposed conclusion in both directions. Every nontrivial periodic alternative in this theorem would fail it for **every** choice of center. Indeed along $t=nT$, convergence of the first component locally in $H^1$ would give $\phi(nT,y(nT))\to0$ by point evaluation. Thus $\phi(0,y(nT)-n\ell)\to0$. Since the initial profile tends to the two distinct vacua, the shifts $y(nT)-n\ell$ are bounded. Take a subsequence tending to $z$. Continuity of translation in local energy and (1) now force the initial state translated by $z$ to equal the proposed limiting boosted kink state on every bounded interval. By uniqueness it is a pure boosted kink, whose speed must be $\ell/T$ by (1). This contradicts nontriviality. The same reasoning applies at negative times. Consequently the theorem gives the actual local limit, for example, for sufficiently small data with the indicated quarter-power weight **and** a recurrence (1). For unweighted data any counterexample of type (1) would have to satisfy all the pulse and escape estimates.

Under the original scaling the period hypothesis has the same form with a changed constant, and (2) reads $2-\omega_{\rm physical}^2=6A^2+O(A^3)$. The exponent $1/2$ in the period hypothesis is a convenient choice. No optimality is claimed. Equality of states after a shift at two times implies (1) by uniqueness.

### Context and scope

[Henry, Perez and Wreszinski](https://doi.org/10.1007/BF01208719) give orbital stability. [Kowalczyk, Martel and Muñoz](https://doi.org/10.1090/jams/870) prove the full local limit for odd data. The criterion of [Kowalczyk, Martel, Muñoz and Van Den Bosch](https://arxiv.org/abs/2008.01276) excludes the relevant spectral configuration. [Chen, Li and Yang, §1.4](https://arxiv.org/abs/2611.13279) change the potential to remove the threshold resonance. [Chen and Yang](https://arxiv.org/abs/2612.23425) treat a planar kink with oddness across the wall. None of those results supplies the argument below for an even resonant channel of the exact one-dimensional kink.

A particularly relevant comparison is [Kowalczyk and Martel, Theorem 1 and Remark 6](https://arxiv.org/abs/2511.20553). They obtain separation from the origin in units of the envelope width for a different Klein–Gordon problem with localized quadratic coefficient, bounded periods and an amplitude–energy assumption. They explicitly discuss the extra difficulties here. The present proof handles the nondecaying coefficient $6h$, the zero and internal modes and the threshold of $L$. It uses no amplitude–energy assumption and gives separation of order at least $A^{-2}$ compared with width $A^{-1}$. The formal centered resonance times a slowly varying sech envelope, as in [Blaschke et al., §III](https://arxiv.org/abs/2606.22680), cannot describe an **exact periodic** small family centered on this kink in the stated period range. Long-lived transients are compatible with the theorem.

This does not prove the proposed asymptotic stability or its negation. In particular the proof does not exclude remote periodic pulses, general recurrent motion, or a failure of velocity convergence. The main point beyond the proposal's spectral checks is the passage from a nonzero threshold radiation coefficient to a quantitative nonlinear exclusion region.

### Outline of the argument

Fourier expansion in time makes space the evolution variable. Section 3 shows that the temporal harmonics must be multiples of one exceptional index. Section 4 excludes the shape frequency. At threshold the first harmonic varies slowly after the explicit change of variables (16). Section 5 approximates the other harmonics by functions of this slow pair to exponential accuracy in the two vacua. The remaining error is controlled by the size of the pair near the kink. This localization lets the second-harmonic calculation in §§6–7 force exponential smallness at the kink. Finally the slow growth rate converts that smallness to a distance bound, and the two stress-energy identities fix the pulse scale and profile in §8.

## 2. Reduction to a periodic problem

We give details of the estimates, including their uniformity for long periods. Constants denoted by $C$ may increase. All functions are real in physical variables. Fourier coefficients satisfy the usual conjugation condition.

The standard energy solution can be obtained by the linear wave Duhamel formula in $H^1\times L^2$ for the difference from $h$, since the polynomial forcing is locally Lipschitz into $L^2$ by the one-dimensional Sobolev inequality. Smooth approximation gives conservation and local energy flux identities. For clarity, $`D_j=\partial_x+jh`$ satisfies

```math
 D_j^*D_j=-\partial_x^2+j^2-j(j+1)V,\quad
 D_jD_j^*=-\partial_x^2+j^2-j(j-1)V .
```

Hence $`L=D_2^*D_2`$ has only $0,3$ below $4$, with eigenfunctions $V$ and $Y=h\mathrm{sech}x$. Indeed the factors, after removing their one-dimensional kernels, intertwine successively with $`D_1^*D_1+3`$ and $-\partial_x^2+4$. Equivalently the polar decomposition identifies the nonzero parts of $`D_j^*D_j,D_jD_j^*`$. The spectral gap on $V^\perp$ controls the full $H^1$ norm since the potential is bounded.

Impose $\langle\phi(t,\cdot+y(t))-h,V\rangle=0$ by the implicit function theorem. The derivative in $y$ is close to $`\|V\|_2^2`$. Energy expansion at $h$ has quadratic part $`(\|\phi_t\|_2^2+\langle L u,u\rangle)/2`$ for the shifted difference and an error bounded by $`C\|u\|_{H^1}^3`$ locally. Continuation gives a global tube of radius $C\delta$, $|y(0)|\le C\delta$, $|y'|\le C\delta$ by differentiation. The shift giving this small tube is unique with the orthogonality condition, since two close translates must have small relative shift by strict monotonicity of $h$. This also prevents finite-time blowup. In (1), $y(t+T)=y(t)+\ell$, proving the speed bound.

Set $P=1+T$. To keep the tube small over a long period, let $`\mathcal P=-\int\phi_t\phi_x`$ be the conserved momentum. Differentiation of the orthogonality condition and the tube bound give

```math
 y'(t)=\frac{-\int\phi_t(t,x+y)V(x)\,dx}{\int\phi_x(t,x+y)V(x)\,dx}
 =\frac{\mathcal P}{\|V\|_2^2}+O(\delta^2).
```

Averaging shows $|y'-v|\le C\delta^2$, so $|y(t)-vt|\le C(\delta+T\delta^2)\le C\delta$ over the whole line. In coordinates $(t,x+vt)$ the difference from $h(x)$ on a period has energy norm at most $C\delta$, including the time derivative in these coordinates. With $\gamma=\gamma_v$ boost by $t=\gamma(\tau+v\xi)$, $x=\gamma(\xi+v\tau)$. The moving spatial argument $x-vt$ is $\xi/\gamma$. Thus the boosted difference from $h(\xi)$ is periodic in $\tau$ of period $T/\gamma$, and its averaged squared energy norm is at most $C\delta^2$. This follows by integrating first in $\tau$ at fixed $\xi$, using periodicity and $`\|h(\cdot/\gamma)-h\|_{H^1}=O(v^2)`$. The bound $C\delta$ holds pointwise for the difference by Sobolev embedding before the boost. These changes of variables preserve the distributional equation. The boosted solution has the usual continuous energy representative, since on compact time intervals its difference has $L^2$ space-time first derivatives and $L^2$ forcing. For example subtract a Duhamel solution with this forcing and use the free evolution from an almost-everywhere time slice for the homogeneous remainder.

A further spatial shift of size $O(\delta)$ sets the time mean $u_0$ of $u$ orthogonal to $V$, again by the implicit function theorem. This specifies the frame in the statement. At some boosted time the norm is $O(\delta)$. Expanding the conserved energy there gives

```math
 0\le E_{\rm rest}-4/3\le C\delta^2.
 \tag{7}
```

The lower bound also follows from the square completion $\int (\phi_x-(1-\phi^2))^2/2$ plus kinetic energy and $4/3$.

For later use write the energy density $`e=(\phi_t^2+\phi_x^2+(1-\phi^2)^2)/2`$ and momentum density $`p=-\phi_t\phi_x`$. Then $`e_t+p_x=0`$ and $|p|\le e$. On an exterior ray $`t=vx,\ x\ge B>0`$, the total lab energy flux obeys

```math
 \int_B^\infty(e-vp)(vx,x)\,dx\le
 \int_{(1-|v|)B}^\infty e(0,x)\,dx .
```

For $`v>0`$ truncate at $`x=D>B`$ and join each endpoint to the initial slice by a null segment $x-t=\mathrm{constant}$. The inner flux leaves the domain. The incoming flux from the outer segment is at most the initial energy on $x\ge(1-v)D$ by the exterior energy identity along that segment. This proves the inequality. Reflect time or space for the other rays. The boosted energy element there is $`\gamma(e-2vp+v^2q)\,dx`$ with $`q=(\phi_t^2+\phi_x^2-(1-\phi^2)^2)/2`$, hence bounded by a constant times $`(e-vp)\,dx`$. These arguments apply by smooth approximation on each bounded triangle. For instance convergence of first derivatives on a compact tilted segment in $L^2$ follows by the same positive flux estimate for the elementary energy of the difference of two approximations, with a space-time source bounded by the local squared energy of their difference on a finite time interval. Alternatively apply the inequalities to almost every nearby parallel line by space-time convergence, then use continuity in the boosted energy norm.

## 3. Fourier equations and reduction of the period

Temporarily use $\Omega=2\pi\gamma/T$, $\nu_n=n\Omega$, $`w_n=(1+\nu_n^2)^{1/2}`$. With the Fourier convention $u=\sum u_n(x)e^{in\Omega t}$ set

```math
 X_n=(w_nu_n,u_n'),\quad U=|X|_{\ell^2},\quad
 \epsilon=\|U\|_2\le C\delta,\quad S=\|U\|_\infty,\quad
 N=6hu^2+2u^3.
```

Primes hereafter denote spatial derivatives. The equations are

```math
 u_n''=(4-\nu_n^2-6V)u_n+N_n. \tag{8}
```

The free first-order matrix $B_n$ on $X_n$ has off-diagonal entries $`w_n,(4-\nu_n^2)/w_n`$. Its symmetric part is uniformly bounded. Also $\sum w_n^{-2}\le CP$, by integral comparison. Thus $`\|N(x)\|_{\ell^2}\le C\sqrt P\,U(x)^2`$ by the pointwise smallness from §2. In particular $S\le C\epsilon$. Indeed on each unit interval choose a point of norm at most $2\epsilon$ and propagate (8), bounding the forcing integral by $`C\sqrt P\,\epsilon^2`$. Truncation to finite vectors and then passage to the limit justify this estimate. Equivalently the free groups are uniformly bounded on bounded spatial intervals, and their Duhamel formula with locally integrable forcing gives $X\in C(\mathbb R;\ell^2)$ tending to zero at both ends by the same local estimate. We use $`\|\cdot\|_p`$ for spatial norms of the indicated Hilbert-space norm.

Call a **positive** index exceptional if $|\nu_n^2-3|$ or $|\nu_n^2-4|$ is less than $bP^{-2}$ for a sufficiently small absolute $b$. There is at most one such index $m$. Separation within a window follows from the spacing. For two different windows, $j^2\Omega^2\simeq3$, $k^2\Omega^2\simeq4$ would give $|4j^2-3k^2|\le Cb$, impossible by irrationality and integrality. Include the reflected index with it. Write $\mathcal B$ for indices outside $m\mathbb Z$ if there is an exception, and for all indices otherwise. Call the indices in $\mathcal B$ the excluded indices. Put $`M=\|X_{\mathcal B}\|_\infty`$. Our aim is $M=0$.

We detail the division into three groups.

1. For $`|\nu_n|<2`$ use the spectral inverse of $L-\nu_n^2$, removing the $V$ component at zero and the $Y$ component at a shape exception near 3. Omit the threshold exception near 4 entirely from this group. Denote the resulting position and derivative vectors by $Z$. A removed shape component is a multiple of $(w_nY,Y')$ of coefficient $O(\epsilon)$. The estimates we need are

```math
 \|Z\|_1\le CP^{5/2}\epsilon^2,\qquad
 \|Z_{\mathcal B}\|_2\le CP^{5/2}\epsilon M,\qquad
 \|Z_{\mathcal B}\|_\infty\le CP^2\epsilon M .
 \tag{9}
```

Here and in the estimates below, $N_{\mathcal B}$ is bounded by subtracting the nonlinearity on the complementary subgroup, or by taking that comparison function zero. Pointwise its $\ell^2$ norm is bounded by $`C\sqrt P\,U M`$ and each coefficient by $C U M$, using Cauchy–Schwarz for a convolution coefficient and $\sqrt P S\ll1$ for the extra cubic factor.

To prove (9), the discrete projections on $V,Y$ left in the inverse have denominators of moduli $`\nu_n^2,|3-\nu_n^2|`$, respectively. Each reciprocal is at most $CP^2$, and the sum of the squared reciprocals is at most $CP^4$. For the zero eigenvalue sum $CP^4/n^4$ over nonzero $n$. For 3, omit the nearest index on each side of the root $\sqrt3/\Omega$ in the positive indices at cost $CP^4$ and sum the remaining $CP^2/j^2$ by distance in indices, then use reflection. Thus the discrete terms have operator norm $CP^2$ on spatial $L^1$ and $L^2$ of vectors by the exponentially decaying projection kernels. For the supremum of their part on excluded indices use the single-coefficient bound with $\int (|V|+|Y|)U M\le C\epsilon M$ and the square sum.

For clarity, with $`D_*=D_1D_2`$ the inverse of $L-\nu_n^2$ on the continuous subspace, extended by zero on the discrete modes, is

```math
 D_*^* (-\partial_x^2+1)^{-1}(-\partial_x^2+4)^{-1}
 (-\partial_x^2+\kappa_n^2)^{-1} D_*,
 \qquad \kappa_n^2=4-\nu_n^2,\quad \kappa_n\ge c/P .
```

Indeed $`D_*D_*^*=(-\partial_x^2+1)(-\partial_x^2+4)`$, $`D_*L=(-\partial_x^2+4)D_*`$, and $`\ker D_*=\mathrm{span}\{V,Y\}`$. We estimate this operator and its first spatial derivative together. Expand the outer differential operators and integrate the right derivatives by parts. The resulting convolutions, multiplied at both ends by bounded coefficients, have up to five derivatives. Put up to two on each fixed kernel and at most one on $`e^{-\kappa_n|x|}/(2\kappa_n)`$. The fixed differentiated kernels are finite measures. The variable factor and its first derivative are bounded by $CP e^{-c|x|/P}$ with $L^1$ norm $CP^2$ and $L^2$ norm $CP^{3/2}$. Thus the vector operator has $L^1\to L^1$ and $L^2\to L^2$ bounds $CP^2$ and $L^2\to L^\infty$ bound $CP^{3/2}$ by a common convolution majorant. The low $w_n$ are bounded. Apply these estimates to $`\|N\|_1\le C\sqrt P\,\epsilon^2`$ and $`\|N_{\mathcal B}\|_2\le C\sqrt P\,\epsilon M`$ to obtain (9).

2. At a threshold exception keep the two components of (8) as slow variables, whether above or below 4.

3. For $`|\nu_n|>2`$ excluding any threshold exception use the oscillatory group, denoted by subscript $H$. Its evolution **including** $-6V$ is bounded by $CP$ on every spatial interval in either direction. In fact, for $k=\sqrt{\nu_n^2-4}\ge c/P$ a pair of solutions is $`f_k,\bar f_k`$, where

```math
 f_k=e^{ikx}(3h^2-1-k^2-3ikh)=D_2^*D_1^* e^{ikx}.
 \tag{10}
```

Divide by $\sqrt{(1+k^2)(4+k^2)}$ to obtain bounded functions with derivatives bounded by $Cw_n$, and Wronskian of modulus $2k$. The two-by-two inverse gives $Cw_n/k\le CP$. In particular a decaying vector forced by an $L^1$ right hand side is bounded by $CP$ times that norm, using either end.

### Quadratic terms in the oscillatory equations

Here is the spatial integration by parts used throughout the proof. Take the free matrices $B$ of (8). For a quadratic forcing $Q$ of the form $`(0,u_j u_l)`$ summed into oscillatory outputs $n=j+l$, with both inputs oscillatory or one oscillatory and the other slow, there is a bilinear map $F$ with

```math
 F(BX,X)+F(X,BX)-B_H F(X,X)=Q(X,X),\qquad
 |F(X,\widetilde X)|\le C\sqrt P |X|\,|\widetilde X|.
 \tag{11}
```

Here is a direct construction uniform even at zero spatial frequency. Write $`b_j=\nu_j^2-4`$ (possibly negative), $`D=b_n-b_j-b_l=4+2\nu_j\nu_l`$ and

```math
 \Delta=D^2-4b_j b_l=16(\nu_j^2+\nu_j\nu_l+\nu_l^2-3).
```

As both input frequencies have modulus at least $1.95$ by taking the exceptional windows small, $`\Delta\ge c(w_j^2+w_l^2)`$. Use the scalar expression

```math
 f=\frac{D u_j u_l-2u_j'u_l'}{\Delta}
```

and output $(w_n f,f')$ where the derivative is taken with free equations $`u_i''=-b_i u_i`$. Indeed $`f''+b_n f=u_j u_l`$ by direct multiplication, giving the first identity. Moreover

```math
 f'=\frac{(D+2b_l)u_j'u_l+(D+2b_j)u_j u_l'}{\Delta}.
```

Both components cost at most $`C(1/w_j+1/w_l)|X_j|\,|\widetilde X_l|`$ since $`w_n\le w_j+w_l`$. Summing with any restrictions on the pairs costs $C\sqrt P$ by Cauchy–Schwarz and Young's convolution inequality. Bounded spatial coefficients multiplying $Q$ may multiply $F$ as well, with the extra derivative term in the product rule.

For precision on regularity, all product rules with (11) can first be applied to finitely many input indices in the component equations. Pass to the limit in the Duhamel formula on finite intervals. After the algebraic cancellation the terms consist only of bounded bilinear maps on continuous vectors and their nonfree forcings, which converge in local $L^1$. No summability of $BX$ is needed.

Apply (11) to the oscillatory equations on excluded indices, subtracting $6hF$ for the indicated pairs. Two slow inputs cannot contribute to an excluded output. The correction is bounded by $C\sqrt P S M$ because each contributing pair has an excluded input. The new vector still decays. The remaining forcing has spatial $L^1$ norm at most

```math
 C\big[\sqrt P S+P\epsilon^2+
       P^3\epsilon^2+\sqrt P\,\epsilon+P\epsilon^2\big]M.
 \tag{12}
```

Indeed the first term covers the derivative of $h$ and potential terms including the potential on the correction. The second bounds products in (11) involving $N$, by the pointwise bounds $`C\sqrt P\,U^2,C\sqrt P\,U M`$ on $N,N_{\mathcal B}$. The third covers pairs with $Z$, using $`\sqrt P(\|Z\|_1 M+\|Z_{\mathcal B}\|_2\epsilon)`$. A removed shape component is integrable with norm $O(\epsilon)$ and belongs to $m\mathbb Z$. The last term covers cubic products by two applications of the Fourier product estimate. This accounts for all the pairs in (8).

Propagation, (9) and (12) now give

```math
 M\le C(P^2\epsilon+P^4\epsilon^2)M.
```

Under (1), $P^2\epsilon\le C(\delta+c_0^2)$. Taking first $c_0$ and then $`\delta_*`$ sufficiently small gives $M=0$. In the absence of an exception the proof is finished. Otherwise replace the period by its $m$-th part, with frequency $\omega=m\Omega$. This leaves $U,\epsilon,S$ unchanged. Along every sequence of nontrivial solutions with $\delta\to0$ one has, after extraction, $\omega\to\sqrt3$ or $\omega\to2$. Indeed any other limit in the two small windows permits exactly the no-exception estimates above with fixed constants, since all spectral distances there stay positive.

## 4. Elimination of the shape branch

In the remainder the period is bounded above and below, so all Fourier estimates have fixed constants. We record two conserved averages valid pointwise in $x$, with brackets denoting period average,

```math
 \left\langle \frac{\phi_x^2+\phi_t^2-(1-\phi^2)^2}{2}\right\rangle=0,
 \qquad \langle \phi_t\phi_x\rangle=0.
 \tag{13}
```

These follow by averaging the two conservation laws in §2, using integrability. Alternatively, spatial evolution (8) truncated in time harmonics gives the identities on passing to the limit, because the truncated polynomial forcing error in $L^2_t$ tends to zero locally uniformly and the first derivatives are bounded in that norm. In expanded form the first identity is

```math
 0=h'u_0'-h''u_0+
 \tfrac12\langle u_x^2+u_t^2-(4-6V)u^2\rangle
 -2h\langle u^3\rangle-\tfrac12\langle u^4\rangle .
 \tag{14}
```

Suppose $\omega\to\sqrt3$. Write $`u_1=\alpha Y+z_1`$. The low remainder $Z$ from §3 satisfies

```math
 \|Z\|_\infty\le CS^2,\qquad \|Z\|_1\le C\epsilon^2,\qquad |\alpha|\le CS.
```

For the first estimate, on the complementary subspace the spectral inverse at these frequencies maps $L^\infty$ to bounded positions and first derivatives with uniform constant. One quick proof is contradiction. Normalize the position supremum to one with forcing tending to zero in supremum. Derivatives are bounded by the scalar equation and interpolation. Near-maximizers translated to zero yield either a bounded solution of the free positive-gap equation at infinity, or a bounded solution of the limiting homogeneous equation with the eigenfunction projected out. The latter decays by the free convolution formula with exponentially decaying potential and hence is also impossible. The projections are bounded on $L^\infty$. The $L^1$ estimate follows as in (9), with the shape projection removed and all remaining gaps fixed.

Let $`B_*=\|X_H\|_\infty`$. Use (11) for oscillatory pairs. Terms containing the shape eigenfunction have integral at most $CS^2$, those with $Z$ and no shape at most $`C\epsilon^2(S^2+B_*)`$. The cubic terms obey the same bound, using $`\int |X_H|^3\le B_*\epsilon^2`$. Terms from differentiating the correction are at most $`C(S+\epsilon^2)B_*`$ in $L^1$ by (11). Thus $`B_*\le CS^2`$ by absorption. On dividing by $S$, only $\alpha Y/S$ and its conjugate remain to leading order, so along a subsequence $`\alpha/S\to\alpha_*\ne0`$.

For the **corrected** second-harmonic equation the forcing divided by $S^2$ converges in $L^1$ to $`(0,6h\alpha_*^2Y^2)`$. In fact the correction removing the oscillatory pairs is $O(S^4)$ uniformly and the forcing left from its differentiation is $O((S+\epsilon^2)S^2)$ in $L^1$. Products of a shape component with a remainder cost $O(S^3)$ in $L^1$ by exponential decay of $Y$. The other products are controlled by the preceding bounds. This use of the corrected equation avoids any assumption that the integral of the square of the high vector is $o(S^2)$. Testing this equation against the homogeneous Wronskian row $`(-f_k'/w_2,f_k)`$, $k^2=4\omega^2-4$, gives zero by decay at both ends. In the limit this contradicts

```math
 \int f_{\sqrt8}\,hY^2\,dx=\frac{12i\pi}{\sinh(\pi\sqrt8/2)}\ne0.
 \tag{15}
```

The calculation is in §7. It remains to analyze $\omega\to2$.

## 5. Threshold estimates in spatial evolution

Here $d=4-\omega^2\to0$ can initially have either sign. Write $a=u_1$. To avoid a large derivative of the resonant eigenfunction in slow coordinates, use

```math
 \binom a{a'}=T(x)p,\qquad
 T=\frac12\begin{pmatrix}
 3h^2-1+d&-3h\\
 6hV-3hd&3h^2-1+d-3V
 \end{pmatrix},\qquad
 p'=Dp+T^{-1}\binom0{N_1},\quad
 D=\begin{pmatrix}0&1\\d&0\end{pmatrix}.
 \tag{16}
```

Indeed $`T'+TD=\left(\begin{smallmatrix}0&1\\d-6V&0\end{smallmatrix}\right)T`$, and $\det T=(1-d)(4-d)/4$. Let $T_\pm$ be the limits at the two ends. Matrices and inverses are uniformly bounded. Use $p$ also for the conjugate pair when taking real derivatives. Let $y$ comprise $X_0$ and $X_H$ (now $|n|\ge2$). Write $B_f$ for their free matrix and $K_f(x)y$ for the potential in (8), of norm at most $CV|y|$. Then

```math
 p'=Dp+g(x,p,y),\qquad y'=B_f y+K_f y+G(x,p,y). \tag{17}
```

Here $g,G$ are precisely the polynomial forcings in (16),(8), with $a,a'$ obtained from $T$. They have uniformly bounded multilinear maps. In particular

```math
 |g|\le C(|p|^3+|p||y|+|y|^2)
```

for small arguments because there is no first harmonic of the square of the first pair. Write $`g_\pm,G_\pm`$ for their vacuum values obtained by $h=\pm1,T=T_\pm$. Differences of coefficients from these limiting values on the corresponding half-lines are $O(e^{-2|x|})$.

We give the details of how an approximate relation $y=P(x,p)$ controls genuine solutions. This is needed because a persistent first harmonic produces a second harmonic even in the far vacuum.

### 5.1. An estimate for the error of a graph

In this section $P$ denotes a graph, unrelated to the period bound in §3. Suppose

```math
 P(x,p)=\tfrac{1+h}2 P_+(p)+\tfrac{1-h}2 P_-(p),\qquad
 |P_\pm|\le C|p|^2,\qquad |\partial_pP_\pm|\le C|p|.
```

They take values in the domain of $B_f$. For each sign let

```math
 \mathcal R_\pm(P_\pm)
 =B_fP_\pm+G_\pm(p,P_\pm)
   -\partial_pP_\pm(Dp+g_\pm(p,P_\pm)).
 \tag{18}
```

Suppose the sum of the spatial $L^1$ norms of these residuals along $p(x)$ is at most $D_0$. Define

```math
 K^2=\int e^{-|x|}|p(x)|^2\,dx,\qquad R_0=K^2+D_0 .
```

We claim

```math
 \|y-P\|_\infty+\|(y-P)_0\|_2\le C R_0,
 \quad
 \sup_{|x|\ge L_0}|(y-P)_H(x)|
 \le C\big(e^{-L_0}K^2+D_0+(S+\epsilon)R_0\big),\quad L_0\ge0 .
 \tag{19}
```

Only a neighborhood of the actual $p(x)$ is needed. The constants are uniform for the graph bounds displayed above.

Set $`z=(y-P)_0,\ W=(y-P)_H`$, $`B_*=\|W\|_\infty`$. Substitution into (17) gives the full linear operator $`B_f+K_f`$ on $(z,W)$, a source independent of these errors bounded by

```math
 F_0=C e^{-2|x|}|p|^2+|\mathcal R_+|+|\mathcal R_-|,
```

and terms at least linear in the errors. For this bound use linearity of $B_f$ under interpolation of the graphs, the bound on $h'$, and the exponentially small weight of the opposite sign. There is no need to bound $B_f$ on the Hilbert space.

For the mean the remaining terms have norm at most $CU(|z|+|W|)$ since $|p|+|y|+|z|+|W|\le CU$. The inverse on the orthogonal complement of $V$ yields

```math
 \|z\|_\infty+\|z\|_2\le C(R_0+\epsilon B_*).
 \tag{20}
```

Here are details for the first-order inverse. For $b'=c+f,\ c'=(4-6V)b+g_0$, the bound on $(b,c)$ in $L^2\cap L^\infty$ is by $C$ times $|\langle b,V\rangle|$ and the $L^1+L^2$ norms of $f,g_0$ (the sum-space norm allows either type of input). The free first-order inverse is convolution with an exponentially decreasing bounded matrix, by diagonalizing eigenvalues $\pm2$. To prove the asserted bound with the potential, otherwise normalize the left side to one and let the data go to zero. The free convolution of the data goes to zero in both norms. Convolution of the remaining $(0,-6Vb)$ is precompact in both, by exponential tails and translation continuity of the kernel in $L^1$ on bounded inputs. The limit would be a nonzero homogeneous solution orthogonal to $V$, impossible. In the application the missing projection is at most $CK^2$ by the shift condition. Use $F_0$ in $L^1$, $U W$ in $L^2$ and absorb the $O(S)$ multiple of $`\|z\|_2`$.

For the high vector the only quadratic terms still to integrate are the high projection of $6h$ times the products of two $W$ positions or twice the first-pair position times a $W$ position. All other terms are bounded by

```math
 F_0+C U|z|+C U^2 |W|.
```

This follows by expanding the polynomial difference at $P$ and observing that $\partial_pP$ adds a factor $O(|p|)$. Apply (11) to these quadratic terms using $(a,a')$ in the original coordinates (8) for the slow input. The corrected vector differs from $W$ by at most $`CS B_*`$. Besides $F_0$, its forcing for the full oscillatory operator has integral at most

```math
 C\{\epsilon\|z\|_2+(\epsilon^2+S) B_*+S R_0\}.
```

In detail, differentiating the coefficient or taking a potential term costs $`CV U B_*`$. The slow nonfree nonlinear forcing costs $`CU^2 B_*`$. The high nonfree nonlinear forcing inside the correction costs $CU(F_0+CU(|z|+|W|))$. These estimates also hold by the finite-input justification of (11). Propagate from the nearer infinity on each half-line and use (20). Small coefficients of $`B_*`$ are absorbed. On $|x|\ge L_0$ the integral of $e^{-2|x|}|p|^2$ on that tail is at most $e^{-L_0}K^2$. This proves both estimates in (19).

### 5.2. A first approximation and the scale of the slow derivative

For either vacuum one can cancel terms of degrees 2 and 3 in (18) by a polynomial $P^{[3]}$ without constant or linear part. On each homogeneous degree the operator to invert is

```math
 Q\longmapsto B_f Q-\partial_p Q\,Dp.
```

Only indices $0,\pm2,\pm3$ can occur, by preservation of the time Fourier index in products. At $d=0$ the second operator is nilpotent on that finite-dimensional polynomial space and commutes with the first, which is invertible. Hence the inverse stays bounded for small $d$. This constructs the polynomial successively with coefficients smooth in $d$, respecting conjugation and time translations. The residual is $O(|p|^4)$. Apply (19) with $D_0=CS^2\epsilon^2$ to get $`\|y\|_\infty\le CS^2`$. Consequently $`\|p\|_\infty\asymp S`$ and $`\|g\|_\infty\le CS^3`$.

We have

```math
 |d|\le CS^2,\qquad \|p_2\|_\infty\le CS^2,\qquad
 \|p_1\|_\infty\asymp S.
 \tag{21}
```

For $`d>0`$, propagating the stable and unstable projections of $D$ from their respective bounded ends gives $`\|p\|_\infty\le C S^3/d`$ (the projection norm costs $C/\sqrt d$). For $`d<0`$ use (14) at the two points $x=\pm B$ with $B=4|\log S|$. All cubic terms of the first pair alone average to zero. The mean linear term is $O(e^{-2B} S^2)$ and the other non-first terms are $O(S^4)$, giving $|a'|^2+|d||a|^2\le CS^4$ there. The same argument holds on both exterior rays. The bounded change (16) and its inverse preserve this estimate up to constants, since their lower-left entries are $O(|d|+e^{-2B})$ there. On $[-B,B]$ the free evolution preserves $`|p_2|^2+|d||p_1|^2`$ and the norm of the forcing in this metric is $O(S^3)$. Thus $`\sqrt{|d|}\|p\|_\infty\le CS^2`$, giving the bound for $`d<0`$. Finally $p_2'=O(S^3)$, $`p_1'=p_2+O(S^3)`$. Integrating the latter over an interval of length $1/S$ gives $`\|p_2\|_\infty\le CS^2`$ in all cases.

### 5.3. Exponentially accurate vacuum graphs

The following detail upgrades a fixed-order exclusion to (3). Use complex variables for the two conjugate copies of $p$, temporarily independent. Set $`p_1=S r_1,\ p_2=S^2 r_2`$ and similarly for the other copy. On a fixed polydisc in $r$ containing the actual range from (21) in its inner half, start with $P^{[3]}$ above. In scaled variables the slow vector field

```math
 b(P)=\mathrm{diag}(S^{-1},S^{-2})(Dp+g_\pm(p,P))
```

is $O(S)$ whenever $P=O(S^2)$, and differences obey
$|b(P)-b(\widetilde P)|\le C S^{-1}|P-\widetilde P|$. Also $G_\pm(p,P)$ is Lipschitz in $P$ with constant $CS$. The residual uses $`\partial_rP\, b(P)`$. The inverse of $B_f$ is uniformly bounded on the fast Hilbert space by the explicit blocks, including the mean.

Iterate $`P_{\rm new}=P-B_f^{-1}\mathcal R_\pm(P)`$. The initial residual is $O(S^4)$. On reducing the polydisc radius by $L S$ per step, the next residual has supremum at most

```math
 C(S+1/L)\,\|\mathcal R_\pm(P)\|_{\rm old}.
 \tag{22}
```

Indeed $B_fP$ cancels the old residual. The change of $G_\pm$ costs $CS$ times the correction. The derivative of the correction times $b(P_{\rm new})$ costs $C/L$ by the Cauchy estimate, and $\partial_rP$ times the change of $b$ costs $CS$ since $\partial_rP=O(S^2)$ on the reduced disc. The initial polynomial has this derivative bound. It persists inductively since the sum of the derivative bounds of earlier corrections is at most $C S^4/(LS)$ for geometrically decreasing residuals. Choose $L$ large and then $S$ small so the factor is at most $1/2$. The sum of corrections is $O(S^4)$, preserving the required graph size. All steps are analytic, with finite Fourier support at each finite step, and vanish to at least order two in $p$.

One can perform $\lfloor c_{\rm it}/S\rfloor$ steps while keeping a fixed positive radius margin around the actual range. The corrections in total, and their first two scaled derivatives on a smaller disc, are $O(S^4)$ by Cauchy estimates with this margin. Unscaled second derivatives therefore remain bounded even in the $p_2$ directions. Taylor's formula gives exactly the graph bounds of §5.1. Likewise the final residual, with its two unscaled derivatives, is exponentially small, so

```math
 |\mathcal R_\pm|\le C e^{-c_1/S}|p|^2,\qquad
 D_0\le C\epsilon^2 e^{-c_1/S}.
 \tag{23}
```

All graphs preserve reality. Their difference from $P^{[3]}$ on the actual range is $O(S^4)$.

For later use, in the exterior where $e^{-2|x|}\le S^4$, the graph positions in the mean and second harmonic are

```math
 P_0^{\rm pos}=-3\sigma |a|^2+O(S^3),\qquad
 P_2^{\rm pos}=\tfrac12\sigma a^2+O(S^3),\qquad \sigma=\mathrm{sign}x .
 \tag{24}
```

Here position means division of the first component by $w_n$. The derivative components and other graph modes are $O(S^3)$ in norm. Indeed at $d=0,p_2=0$ the slow free derivative vanishes, $a=p_1$ in the vacuum, and the degree-two equations reduce to $4P_0^{\rm pos}+12\sigma|a|^2=0$, $-12P_2^{\rm pos}+6\sigma a^2=0$. Terms containing $p_2$ or the variation in $d$ obey the errors by (21). This computation is for the graph, before adding the error (19).

## 6. Radiation forces exponential smallness at the kink

Use the graphs (23). We claim $K^2\le C e^{-c_1/S}$. Otherwise take a sequence with $K^2/e^{-c_1/S}\to\infty$, so $D_0=o(K^2)$. By (19),

```math
 |y|\le C(|p|^2+K^2),\qquad
 |p'-Dp|\le C S^2|p|+C S K^2.
```

In particular $|p(0)|\le CK$ by propagating from some point of $[-1,1]$ of size $O(K)$. Moreover
$|p(x)|\le CK e^{|x|/4}$ uniformly. For instance use the norm $`|p_1|+16|p_2|`$, for which the free matrix norm is at most $1/16+16|d|$, and integrate the differential inequality. Thus extraction and dominated convergence give

```math
 p/K\longrightarrow (\alpha+\beta x,\beta)
```

locally uniformly, with nonzero limit by the definition of $K$. Consequently $(a,a')/K$ tends to $`(a_*,a_*')=T|_{d=0}(\alpha+\beta x,\beta)^{\mathsf T}`$. The vector $y/K^2$ has pointwise limsup bounded by $C(1+x^2)$ and is bounded on compact sets.

Divide (14) by $K^2$ and take the limit at fixed $x$. The only possible contribution besides $`|a_*'|^2+6V|a_*|^2`$ is bounded by $Ce^{-2|x|}(1+x^2)$ from the mean. Sending $x\to+\infty$ gives $\beta=0$, since $`a_*'\to\beta`$. Hence $\alpha\ne0$ and

```math
 a_*=\alpha R,\qquad R=(3h^2-1)/2 .
```

By (8) a subsequence of $u_2/K^2$ converges in $C^1_{\rm loc}$ to $w$ satisfying

```math
 w''+(12+6V)w=6\alpha^2 h R^2,\qquad
 (w,w')\longrightarrow(\pm\alpha^2/2,0)\quad(x\to\pm\infty).
 \tag{25}
```

To justify the boundary condition, the high error divided by $K^2$ has tail limsup at most $Ce^{-L_0}$ for $|x|\ge L_0$ by (19). The quadratic part of the graph divided by $K^2$ converges on compacts to the interpolation of its two values at $p=(\alpha,0),d=0$. The cubic part goes to zero there. So do the iterative corrections after division by $K^2$. Indeed they vanish through first order at zero and have scaled second derivatives $O(S^4)$. Thus their sum is bounded by

```math
 C S^4 (|p_1|/S+|p_2|/S^2)^2 \le C (S^2|p_1|^2+|p_2|^2).
```

Use $p_2/K\to0$ on compacts. The vacuum quadratic values calculated for (24) now give (25).

For $k=\sqrt{12}$, multiply (25) by $f_k$ and integrate by parts with a cutoff $\chi(x/B)$ equal to one near zero, smooth and compactly supported. The resulting integral of $`(2f_k'\chi_B'+f_k\chi_B'')w`$ tends to zero. Indeed $w$ can be replaced on each tail by its limiting constant with $o(1)$ error and another integration by parts bounds the constant contribution by $O(B^{-1})$. But the right side has nonzero limit by

```math
 \lim_{B\to\infty}\int\chi(x/B) f_{\sqrt{12}}hR^2\,dx
   =\frac{-64i\pi}{\sinh(\pi\sqrt{12}/2)} .
 \tag{26}
```

This contradiction proves the exponential bound for $K$.

We now have $`\|y-P\|_\infty\le C e^{-c_2/S}`$ and $|p(0)|\le C e^{-c_2/S}$ (decreasing constants as needed, by the local argument above). In the norm $`|p_1|+S^{-1}|p_2|`$ equation (17) and (21) give a growth rate at most $CS$ plus an additive $Ce^{-c_3/S}$, since $|g|\le C S^2 |p|+Ce^{-c_2/S}$. Therefore

```math
 U(x)\le C e^{-c_4/S}\quad (|x|\le c_4/S^2).
 \tag{27}
```

Averaging over a period then gives a slice of exponentially small spatial energy norm on this interval. On the interval shortened by one bounded period at each end this holds on every slice. Indeed for $`u_{tt}-u_{xx}=b(t,x)u`$ with $b$ bounded, integrate the elementary energy of $u$ with density $`(u_t^2+u_x^2+u^2)/2`$ over a cone with sides of slope one and use Gronwall's inequality. This argument works in either time direction. By (16),(21),(27), $A=\max |a|\asymp S$ (at a maximum of $|p_1|$, the matrix tends to its vacuum value). In particular $a$ is nonzero, so $2\pi/\omega$ must now be the minimal period by uniqueness of the time Fourier coefficients. This proves (3).

## 7. The two exact integrals

For $`k>0`$ write $`I_j=\lim_{B\to\infty}\int\chi(x/B)e^{ikx}h^j\,dx`$. Then $I_0=0$ and

```math
 I_1=\frac{i\pi}{\sinh(\pi k/2)},\qquad
 I_{j+1}=I_{j-1}+\frac{ik}{j}I_j\quad (j\ge1).
```

Indeed integration by parts gives the recurrence using $h'=1-h^2$. The cutoff derivative term vanishes by replacing the power by its constants on the tails and integrating once more. Similarly $`-ikI_1=\int e^{ikx}V(x)\,dx`$. For the latter integral shift the contour by $i\pi$, where the integrand is multiplied by $e^{-\pi k}$, and take the double-pole residue $-ik e^{-\pi k/2}$ at $i\pi/2$ (the vertical sides vanish). This yields the displayed value.

For a polynomial $P(h)=\sum c_j h^j$, pairing with (10) therefore gives

```math
 \sum_j c_j\big(3 I_{j+2}-(1+k^2) I_j-3ik I_{j+1}\big).
```

For $hY^2=h^3-h^5$ at $k^2=8$ the result is $12 I_1 $. For$-hR^2=(h-6h^3+9h^5)/4$ at $k^2=12$ it is $-64 I_1$. The second computation keeps the nondecaying part. Simply discarding the vacuum tails before projecting need not give (26).

## 8. Geometry and energy of any remaining pulses

The remaining proof quantifies how far the periodic alternative is from a centered oscillation. Write $`E_b=C e^{-c_b/A}`$ for an exponentially small error, allowing constants to decrease in the exponent. Choose $r=c_5/A^2$ small enough that (27) holds on $[-2r,2r]$. On $|x|\ge r$ the kink coefficients differ from vacuum ones by $O(e^{-2r})$. We have

```math
 |a'|\le CA^2,\quad |y|\le C(|a|^2+|a'|^2)+E_b
```

by (16),(19),(21),(23). Equations (8),(13),(14),(24) give uniformly there

```math
 \begin{split}
 a''&=d a-24|a|^2 a+O(A^4),\\
 0&=|a'|^2-d|a|^2+12|a|^4+O(A^5),\\
 |\mathrm{Im}(\bar a a')|&\le C|y|^2 .
 \end{split}\tag{28}
```

Indeed in the first equation the quadratic interaction contributes $`12\sigma(a u_0+\bar a u_2)`$ and the cubic contributes $6|a|^2a$ to leading order. In (14) the mean and second harmonic give $-18+3$ times $|a|^4$, the cubic term gives $30$ and the quartic gives $-3$. The last bound follows by Cauchy–Schwarz on the higher modes in the flux. For very small $a$ we will use also the unexpanded estimate

```math
 \big||a'|^2-d|a|^2\big|
 \le C(|a|^2+|a'|^2)^2+E_b,\qquad
 |a'|\le C A |a|+E_b,
 \tag{29}
```

where exponential constants can change between inequalities. This follows directly from (14), the vanishing of the pure first-pair cubic average and the quadratic bound on $y$, absorbing the small fourth power of $a'$.

At the global maximum of $|a|$, the real part of $\bar a a'$ vanishes and the flux gives $|a'|\le CA^3$. This proves (2). More generally every stationary point of $|a|$ with $|a|\ge e^{-c_6/A}$, for $c_6$ sufficiently small, has $|a|=A(1+O(A))$ and is a strict maximum. Indeed (29) gives $|y|\le C|a|^2$ there and the flux gives $|a'|\le C|a|^3$. Thus $d\le C|a|^2$ by (29), so $|a|\gtrsim A$. Now (28) gives the asserted size and $`(|a|^2)''<0`$. The central region has smaller amplitude by choice of $c_6$. Two such maxima must have a point of amplitude below $e^{-c_6/A}$ between them. Integrating the derivative bound in (29) from such a point, or from $|x|=r$ if they are on opposite sides, proves separation at least $c/A^2$. There are finitely many by decay at infinity. Denote their number by $J$. Rescale (28) about each maximum by $s=A(x-x_j)$ and divide $a$ by $A$ and by its phase at the maximum. The limiting equation is $b''=12b-24|b|^2b$, $b(0)=1,b'(0)=0$. Continuous dependence on each bounded $s$ interval is uniform by the displayed estimates. Its explicit solution is (4).

Here is a tail estimate to ensure that (5) counts the entire energy even if $J$ is large. All integrals in this paragraph are over space. The mean equation on $V^\perp$ gives $`\|X_0\|_2\le CA\epsilon`$. In the integral of (14) the entire linear term is $O(E_b)$ by (27) and exponential localization of $h',h''$. The quadratic terms of all modes $|n|\ge2$ are positive and control their full norms since $n^2\omega^2-4\gtrsim w_n^2$. The cubic average is bounded by $CAU|y|$, and the quartic by $CA^2 U^2$. Absorbing gives

```math
 \|a'\|_2+\|y\|_2\le CA\epsilon,\qquad
 \epsilon^2\asymp\int |a|^2 .
 \tag{30}
```

Here any exponential remainder is harmless since $\int |a|^2\gtrsim A$ already follows from one peak in (4).

Fix $`0<\eta<1/4`$. For sufficiently small $A$ the set $`|a|>\eta A`$ consists of $J$ intervals each containing exactly one maximum. They have endpoints at the two level crossings given by (4), by transversality and absence of other extrema above the level. On their complement $\mathcal D$, multiply (8) for $a$ by $\bar a$ and integrate by parts in real part. The boundary terms have sum at most $C\eta J A^3$. The potential term is exponentially small by (27). As
$|N_1|\le C(|a|^3+|a||y|+|y|^2)$,

```math
 d\int_{\mathcal D}|a|^2
 \le C\eta JA^3+C\eta A^2\epsilon^2+E_b.
```

Indeed use $|a|\le\eta A$ and (30) in the three products. The integral on the peak intervals divided by $JA$ tends, at fixed $\eta$, to $`\int_{\mathrm{sech}(\sqrt{12}s)>\eta}\mathrm{sech}^2(\sqrt{12}s)\,ds`$. Taking first a fixed sufficiently small $\eta$ to absorb the tail term and then sending $\eta$ to zero proves

```math
 \int |a|^2=(1+o(1))\,2JA/\sqrt{12}.
```

Finally the averaged energy expansion about $h$ has zero integrated linear term by the kink equation. By (30),(27) and $S\asymp A$ its leading term is $(\omega^2+4)\int|a|^2$. This yields (5), and (7) gives $JA\le C\delta^2$.

For (6), take disjoint intervals $`[x_j-1/A,x_j+1/A]`$. On each the time average of the spatial integral of $`(u^2+u_t^2+u_x^2)/2`$ is at least $cA$ by (4). The cone estimate after (27), enlarging each interval by one period, gives this lower bound on **every** rest time slice, with a smaller constant. There the physical field energy density in rescaled variables controls that difference density up to exponentially small kink tails because $\phi$ is uniformly close to its vacuum on each interval. Hence at rest time zero, the total field energy on $|x|\ge cJ/A^2$ is at least $cJA$. To see the factor $J$ in the radius, on each half-line the $k$-th closest peak has distance at least $`k c_*/A^2`$ by the position and spacing bounds, for some $`c_*>0`$. At least half the peaks therefore have distance at least $`J c_*/(4A^2)`$, and enlarging their intervals costs only $O(1/A)$ in radius. On the initial lab slice the energy lower bound holds outside a possibly smaller radius $c'J/A^2$. Indeed the corresponding tilted rays have $`|x_{\rm lab}|-|t_{\rm lab}|\ge c'J/A^2`$, including the bounded spatial shift. On each ray the flux of the lab energy is at least $`(1-|v|)e_{\rm lab}\,dx_{\rm lab}`$, comparable to the boosted energy element. The exterior flux inequality in §2 bounds this flux by the initial energy on those tails. The lab energy density on the initial tails is bounded by $C$ times the integrand in (6) plus $Ce^{-c|x|}$. This proves (6) and the weighted and support consequences, completing the theorem.

## 9. An independent velocity estimate without periodicity

We return to **every** sufficiently small datum of §1, dropping (1). This section uses the energy tube, conservation laws and elementary factorization in §2 independently of the periodic argument. The velocity correction is related to the conserved-momentum strategy of [Chen, Li and Yang, Lemma 4.8](https://arxiv.org/abs/2611.13279). Here the exact reflectionless potential permits a localized correction eliminating **all** quadratic terms in the velocity derivative, including the continuous-spectrum terms. We give the formula and its consequences since the distinction between fourth- and second-power integrability is important at threshold.

Write $m_0=\int V^2=4/3$. At the event $(t,y)$ and rapidity $\theta$ set $c=\tanh\theta,\ \gamma=\cosh\theta$ and

```math
 \Phi(s,z)=\phi(t+\gamma(s+cz),y+\gamma(z+cs)),\qquad
 u(z)=\Phi(0,z)-h(z),\qquad w(z)=\Phi_s(0,z).
```

Below all inner products are real spatial integrals in $z$. Take $\rho(z)=\mathrm{sech}(z/20)$ and set

```math
 D_{\rm loc}(u,w)^2=\int\rho^2(u^2+u_z^2+w^2),\qquad N=D_{\rm loc}(u,w).
```

Define the real skew operator

```math
 (Bf)(z)=\frac32\int\mathrm{sgn}(z-r)
 [Y(z)Y(r)+V(z)V(r)] f(r)\,dr .
 \tag{31}
```

We choose the frame by

```math
 F_1=\langle u,V\rangle=0,\qquad
 F_2=\langle w,V-Bu\rangle=0 .
 \tag{32}
```

**Velocity proposition.** These conditions give global $C^1$ parameters $y(t),c(t)$ close to the orbital center and zero, with $`\|(u,w)\|_{H^1\times L^2}\le C\delta`$. They satisfy

```math
 |\dot y-c|\le C N^2,\qquad |\dot c|\le C N^3 .
 \tag{33}
```

For a more precise conclusion, choose smooth compactly supported real tests $`\xi_1,\xi_2`$ dual to $Y,R$, respectively, so $`\langle \xi_i,f_j\rangle=\delta_{ij}`$ for $`f_1=Y,f_2=R`$. For instance multiply each profile by the same nonnegative even cutoff positive near zero and normalize by the diagonal pairing. Set

```math
 q_j=\langle u,\xi_j\rangle,\quad p_j=\langle w,\xi_j\rangle,\quad
 Z=(q_1,p_1,q_2,p_2),\quad
 D_{\rm rem}=D_{\rm loc}\left(u-\sum q_j f_j,\ w-\sum p_j f_j\right).
```

In particular $D_{\rm rem}$ is finite even though $R\notin L^2$. The explicit correction

```math
 \widetilde c=c+\frac{q_2^2p_2+p_2^3/6}{\gamma^2m_0}
```

satisfies

```math
 |\dot{\widetilde c}|\le C (|Z|^4+D_{\rm rem}^2).
 \tag{34}
```

In fact, on **every** finite time interval $I$,

```math
 \int_I \left(N^4+|\dot{\widetilde c}|\right)\,dt
 \ \le\ C\delta^3+C\int_I D_{\rm rem}^2\,dt .
 \tag{35}
```

Consequently on either half-line the single sufficient condition $`D_{\rm rem}\in L^2_t`$ implies the requested velocity and local energy limits there with this very center. No time integrability of either amplitude is assumed. The estimates (33)–(35) themselves are unconditional. All bounds involving tests allow constants depending on the fixed tests and a correspondingly small data threshold.

### 9.1. Frame and regularity

Denote the orbital shift from §2 by $y_0(t)$. For fixed large $K$ and $|y-y_0(t)|+|\theta|\le K\delta$, every tilted trace has

```math
 \|(u,w)\|_{H^1\times L^2}\le C_K\delta .
 \tag{36}
```

First, the energy and momentum currents integrated to the whole tilted line give the energy there as $\gamma(E-c\mathcal P)=4/3+O_K(\delta^2)$. Indeed integrate the current with density $e-cp$ and flux $p-cq$ of §2, using the triangle from $(t,y)$ to the outer endpoint on each half-line. The missing initial tails vanish, and the closing null flux is bounded by their energy times $1+|c|$ since $|p\mp q|\le e\mp p$. The boosted energy element is as in §2. The same proof gives continuity of traces in the frame variables on compact segments, by approximation in energy and the positive flux estimate there. For global continuity locally in the parameters, the exterior estimates in §2 bound the tails uniformly by lab tails at the base time outside radii tending to infinity. Equivalently the argument can be applied on nearby parallel lines and passed to the original one by local trace continuity.

The lab tube and $|\dot y_0|\le C\delta$ give $|u(z)|\le C_K\delta$ uniformly. Indeed the argument of the lab kink on the tilted line differs from $z$ by at most $C_K(\delta+\delta^2|z|)$, and $h'$ decreases exponentially at the ends. Thus the vacua are approached with the correct signs, and $u\in H^1$ by finite energy and closeness to the corresponding wells on the tails. Square completion gives
$`\|w\|_2+\|D_2 u+u^2\|_2\le C_K\delta`$.
The estimate $`\|u\|_{H^1}\le C(\|D_2u\|_2+|u(0)|)`$ follows from the gap on $V^\perp$ and $V(0)=1$. Absorb $`\|u^2\|_2\le C_K\delta\|u\|_2`$ to obtain (36).

Use subscripts $s,z$ on $F_i$ for moving the base event in the corresponding frame directions at fixed $\theta$, keeping the test functions and $h$ fixed. The variations of $(u,w)$ are

```math
 (w,-Lu-G),\quad (V+u_z,w_z),\quad
 (zw,V+u_z+z(-Lu-G)),\qquad G=6hu^2+2u^3,
 \tag{37}
```

respectively for $s,z,\theta$ (rapidity at fixed event). These are weak identities. They give ordinary continuous derivatives after pairing in (32). In fact $B$ has an exponentially decreasing kernel in both variables, and differentiating it once gives the same bound for its regular part plus a localized multiplier $3(V^2+Y^2)=3V$ from the diagonal. Thus the $`w_z,u_{zz}`$ terms are integrated by parts once, and all expressions are continuous in the traces. One can first differentiate smooth solutions and pass to the limit uniformly on compact frame-parameter sets by the trace estimates above. Polynomial factors in $z$ are harmless in these exponentially localized pairings.

At fixed $t$, the Jacobian of $`(F_1,F_2)`$ in $(y,\theta)$ is $`m_0 I+O_K(\delta)`$ by (37), since lab spatial differentiation is $`\gamma(\partial_z-c\partial_s)`$. At $(y_0(t),0)$ the two values are $O(\delta)$ with absolute constant. Taking $K$ sufficiently large and then $\delta$ small, subtraction of $`m_0^{-1}(F_1,F_2)`$ is a contraction on the parameter ball about this point and maps it into itself, with the fixed point in its interior. Uniqueness there and the implicit function theorem give the asserted global $C^1$ choice.

### 9.2. Cancellation of the quadratic force

The operator $\partial_z+B$ commutes with $L$. For a real eigenfunction $f$ and the kernel $\mathrm{sgn}(z-r)f(z)f(r)$ the commutator with $L$ has zero off-diagonal part and is multiplication by $-4(f^2)'$. This follows by applying $`-\partial_z^2+\partial_r^2`$ to the kernel. The delta derivatives cancel and the two first derivatives of the sign give $-8ff'$. Since $Y^2+V^2=V$ and $[L,\partial_z]=6V'$, the sum vanishes. Skewness now gives

```math
 \langle Lu,Bu\rangle=-\langle Lu,u_z\rangle
 =-3\int V' u^2=6\int hV u^2 .
```

This identity extends from smooth functions to $H^1$ by (31) and weak pairing on the left with $Bu$. We will also use

```math
 BV=-V',\qquad BY=-Y',\qquad BR=-R'.
```

Indeed $A=\partial_z+B$ maps each simple bound eigenspace into itself and is skew, hence vanishes on it. The commutation also holds on $R$, by cutoff and the exponential kernel decay. As $AR$ decays exponentially it would be an $L^2$ eigenfunction at 4 if nonzero, excluded by the intertwining in §2.

Define $Q=\langle w,Bu\rangle$ and

```math
 C_3(u)=-2\int V u^3+6\int h u^2 Bu.
```

At (32), differentiation using (37) yields

```math
 \begin{array}{lll}
 F_{1,s}=Q,&F_{1,z}=m_0+O(N),&F_{1,\theta}=O(N),\\
 F_{2,s}= C_3(u)+2\int u^3 Bu,&
 F_{2,z}=O(N^2),&
 F_{2,\theta}=m_0+O(N).
 \end{array}
 \tag{38}
```

Indeed the quadratic contribution in $F_{2,s}$ is $\langle Lu,Bu\rangle-6\int h V u^2$, since $\langle w,Bw\rangle=0$. In $F_{2,z}$ the terms linear in $w$ are $-\langle w,V'\rangle-\langle w,BV\rangle=0$. All orders in (38) are in the localized norm. For example $|u(z)|\le CN/\rho(z)$ by Sobolev embedding applied to $\rho u$, and $|Bu(z)|\le C e^{-|z|}N$ by the kernel, giving $|\int u^3 Bu|\le C N^4$.

Put $\lambda=\gamma(\dot y-c)$ and $\mu=\gamma(1-c\dot y)=1/\gamma-c\lambda$. Differentiating the two constraints in lab time gives
$`0=\mu F_{i,s}+\lambda F_{i,z}+\dot\theta F_{i,\theta}`$.
The invertible two-by-two system first gives $\lambda,\dot\theta=O(N^2)$, then $\dot\theta=O(N^3)$ and $\lambda=-Q/(\gamma m_0)+O(N^3)$. Substituting once more and using $\dot c=\dot\theta/\gamma^2$ proves (33) and

```math
 \dot c=-\frac{C_3(u)}{\gamma^3m_0}+O(N^4).
 \tag{39}
```

### 9.3. The remaining cubic terms and the limit

Put $`f=q_1 Y+q_2 R`$. Since $Bf=-f'$,

```math
 C_3(f)=-2\int (h f^3)'=-4q_2^3 .
```

The boundary value survives for the threshold component. All terms involving the internal profile cancel. The error $`|C_3(u)-C_3(f)|`$ is bounded by $CN^2D_{\rm rem}$ by the same localized estimates, since $|Z|+D_{\rm rem}\le CN$. From (37),(38), testing against the fixed $\xi_j$ and using $`L f_j=\omega_j^2 f_j`$, $`\omega_1=\sqrt3,\ \omega_2=2`$, gives

```math
 \dot Z=\gamma^{-1}\mathcal L Z+O(N^2+D_{\rm rem}),\qquad
 (\mathcal L Z)_j=(p_j,-\omega_j^2 q_j)
```

in pair notation. In the second component the derivatives can be put on the compactly supported tests, so no unweighted projection of $R$ is involved.

For $`P_3=q_2^2p_2+p_2^3/6`$ we have

```math
 dP_3(Z)\mathcal L Z=2q_2p_2^2-4q_2(q_2^2+p_2^2/2)=-4q_2^3.
```

Thus the correction in (34) cancels exactly the remaining pure cubic term in (39). The derivative of $\widetilde c$ is $O(N^4+N^2D_{\rm rem})$ by (39). Since $N\le C(|Z|+D_{\rm rem})$, Young's inequality gives (34).

### 9.4. Recovering the fourth powers from the remainder

There exists a real odd smooth compactly supported test $\zeta$ such that

```math
 \langle Y,\zeta\rangle=0,\qquad
 \langle hY^2,\zeta\rangle=\langle hR^2,\zeta\rangle=1 .
```

Indeed the three odd profiles are linearly independent by their distinct asymptotics at $+\infty$ (orders $e^{-z},e^{-2z},1$). Their Gram matrix with a nonnegative even cutoff of sufficiently large support is invertible, which gives the test. Let $J_0=\langle w,\zeta\rangle$. By parity and orthogonality, $`|J_0|\le C D_{\rm rem}`$. Equations (37) and (38) give

```math
 \dot J_0=-6\gamma^{-1}(q_1^2+q_2^2)+O(D_{\rm rem}+N^3).
```

In fact $L$ acting on the two profiles has zero pairing with $\zeta$, the quadratic cross term is even, and the coefficient of the spatial variation of $w$ is $O(N^2)$. All terms involving a remainder are bounded using the support of the test.

Write $`Q_0=q_1^2+q_2^2`$. Since $|\dot Q_0|\le CN^2$, integration of $`(J_0 Q_0)'`$ gives for each arbitrarily small fixed $`\eta>0`$

```math
 \int_I Q_0^2\le C\delta^3+C_\eta\int_I D_{\rm rem}^2
                  +C(\eta+\delta)\int_I N^4.
```

Here the endpoint products are $O(\delta^3)$ and the integrated errors are bounded by $C(D_{\rm rem}N^2+N^5)$ before Young's inequality. To estimate $p_j$, differentiate $`q_jp_j^3`$ using the oscillator equation of §9.3. Its derivative is

```math
 \gamma^{-1}(p_j^4-3\omega_j^2 q_j^2 p_j^2)
   +O(N^3(D_{\rm rem}+N^2)).
```

Use $`3\omega_j^2 q_j^2p_j^2\le p_j^4/2+C q_j^4`$ and bound the error by $C(\delta N^4+D_{\rm rem}^2)$, since $N\le C\delta$. Integration yields

```math
 \int_I (p_1^4+p_2^4)
 \le C\delta^4+C\int_I (Q_0^2+D_{\rm rem}^2+\delta N^4).
```

As $`N^4\le C(Q_0^2+p_1^4+p_2^4+D_{\rm rem}^2)`$, first choose $\eta$ sufficiently small, then $\delta$ sufficiently small, and absorb. This proves (35) by (34). The test uses the fact that a quadratic response is counted in the remainder. It does not assert that this response has finite total squared norm.

### 9.5. Passage to the limit

Assume $D_{\rm rem}\in L^2(I)$ on a half-line. Then (35) yields convergence of $\widetilde c$ and $`\int_I N^4<\infty`$. For clarity, $N^2$ is uniformly Lipschitz in time. In a fixed frame, for the difference $\Phi-h$ the density $`e_u=(u^2+u_z^2+w^2)/2`$ satisfies $`\partial_s e_u=\partial_z(wu_z)+w((1-4+6V)u-G)`$. Thus its $\rho^2$ integral has bounded $s$ derivative. In the $z$ variation add the source $u V+u_z V'$ to $`\partial_z e_u`$. In the rapidity variation (37) the density derivative is $`z\partial_s e_u+2w u_z+wV`$. Integrating by parts with $\rho^2$ or $z\rho^2$ bounds all these derivatives uniformly by (36), with approximation as before. The coefficients $\mu,\lambda,\dot\theta$ are bounded. This proves the Lipschitz claim, hence $N\to0$ on the half-line. Now $c$ and $\dot y$ have the same limit as $\widetilde c$, which is subluminal by smallness.

For each fixed lab radius, the lab slice about $y(t)$ lies on $s=-cz$ in a bounded part of the instantaneous frame. The local energy of $\Phi-h$ on that segment tends to zero from $N\to0$ at $s=0$. Explicitly, take a bounded backward and forward cone from a sufficiently large fixed initial interval. The elementary energy estimate used after (27) controls its time slices. Integrating the same energy identity to the tilted segment inside the cones controls the flux there by the initial energy plus the bounded-time integral of the cone energies. One can extend the segment to a graph returning to $s=0$ with slopes bounded by $1/2$, handling its positive and negative parts separately. The flux controls the full difference density because $`|c|<1/2`$. Transforming derivatives back gives the local limit to $`(h(\gamma\,\cdot),-c\gamma V(\gamma\,\cdot))`$ with the limiting speed. Undoing the rescaling gives exactly the pair in the proposal, with the same center for all radii and both time directions when $`D_{\rm rem}\in L^2(\mathbb R_t)`$. In physical variables the center is $`y_{\rm phys}(t)=\sqrt2\, y(t/\sqrt2)`$, so the limiting velocities are unchanged.

The estimate leaves open whether the right hand side of (35) stays bounded on intervals of increasing length. In particular the nonzero threshold pairing in §7 does not by itself establish square integrability of the remainder for nonperiodic waves.

## 10. Verification scope

The companion program checks polynomial, matrix, harmonic, divisor and energy identities above with rational arithmetic, including deliberately invalid variants. It also checks the coefficient in the commutator and the cubic correction for the threshold frequency. The functional estimates, spatial integrations, and limiting arguments are analytic parts of the proof. Verifying the algebra does not decide the unrestricted infinite-time limit in the proposal.

