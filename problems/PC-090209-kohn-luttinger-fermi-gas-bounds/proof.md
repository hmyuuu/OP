# A bound on pairing in the repulsive continuum gas (PC-90209)

## Result and limitations

Consider exactly the Hamiltonian, balanced populations and two-particle normalization in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2182). The space is the antisymmetric $N$-particle space over $L^2(\mathbb T_L^3,\mathbb C^2)$ with $N/2$ particles of each spin. The one-body kinetic energy is $-\Delta$, the two-body potential on each unordered pair is the periodized indicator of the unit ball in three dimensions, $N=2\lfloor \rho L^3/2\rfloor$, and $\mathrm{Tr} \Gamma^{(2)}=N(N-1)$. Write $k=(3\pi^2\rho)^{1/3}$.

**Theorem.** For small enough $k$ and all sufficiently large $L$ at that $k$, every balanced ground state, including the normalized projector in the question, satisfies

```math
 \frac{\lambda_{\max}(\Gamma^{(2)})}{N}
      \le C k^{3/2}+\frac{C}{N}.
 \tag{1}
```

More generally, for energy density excess $\Delta e$ above the finite-volume ground energy the right side can be replaced by $C(k^{3/2}+\sqrt{\Delta e/k^5}+1/N)$. For the projector, in the block of total momentum $Q\ne0$, there is also the bound

```math
 \frac{\lambda_{\max}(\Gamma^{(2)}_Q)}{N}
  \le C k^2 \left(1+(k/|Q|)^{1/3}\right)+\frac{C}{N}.
 \tag{2}
```

In particular the thermodynamic limsup in (1) is $O(\sqrt{\rho})$. This rules out a density-independent condensate fraction, and even a fraction decaying more slowly than $\sqrt{\rho}$. **The fixed-density sign is open here.** A strictly positive fraction exponentially small in $1/k^2$ is consistent with both estimates. No quasiparticle jump is proved.

Sections 10–11 establish two limits of what energy bounds alone can show. Pure states within $Ck^8$ in energy density realize a pair fraction of order $k^{3/2}$, so (1) is sharp in that window. At fixed density, mixed states can have vanishing energy density error and vanishing pair fraction.

The comparison is with Giacomelli, Hainzl, Nam and Seiringer (GHNS), [upper bound, Theorem 1.2](https://doi.org/10.1002/cpa.70040) and [matching lower bound](https://doi.org/10.1007/s00222-026-01459-9), in particular [Proposition 2.4, (2.15) and the square completions in §2.3](https://arxiv.org/pdf/2505.22340v2). The latter work goes beyond the energy upper bound listed in the proposal. With the filled shells used there, the $O(k^4)$ excitation density for states within $O(k^7)$ in energy density gives an $O(k)$ pairing bound by the elementary argument below. We obtain $O(k^{9/2})$ excitation density for the exact ground state and for errors $O(k^8)$, a tighter energy window. We use the square completion idea of GHNS, with a different treatment of mixed pairs, and compare with a finite exponential of **creation operators alone**. The proof includes both energy comparisons with the same finite-volume scalar. It needs no energy asymptotics as an input. An integral form of the resulting energy estimate is given in Section 9.

The [catalogue question](https://github.com/jgmcm/problems/blob/main/catalogue/problems/045_kohn_luttinger_dilute_fermi_gas.txt) is broader and asks for an additional property in its negative branch. The [BCS functional criterion of Hainzl and Seiringer, Theorem 3.1](https://arxiv.org/abs/1511.01995) concerns a variational functional. We impose no such restriction on the state in the lower bound. No priority claim is intended.

## 1. Conventions and reduction to excitation counts

Write $V=L^3$, use $\int g(p)d\mu(p)=V^{-1}\sum_{p\in (2\pi/L)\mathbb Z^3}g(p)$, and set $`\mathrm{av}_x=V^{-1}\int_{\mathbb T_L^3}dx`$. In sums over modes without $d\mu$ we use ordinary counting measure. Constants are absolute for our fixed potential. Estimates can require $L\ge L_0(k)$. All such choices precede dilution. The finite-volume Hamiltonian on the prescribed sector has compact resolvent, by the discrete free spectrum and bounded interaction. Thus its ground projector has finite rank. Plane waves are normalized by $V^{-1/2}$ and our inner products are linear on the right.

Use the same set $B$ of $N/2$ lowest plane waves for each spin, breaking ties arbitrarily. Let $K$ be the last filled radius, so $K\to k$ as $L\to\infty$, by lattice cube comparison. Write $\nu=|B|/V$. Take the filled state as vacuum $\Omega$. In terms of physical annihilators $c_{p\sigma}$ use excitation annihilators $`a_{p\sigma}=c_{p\sigma}`$ off $B$ and $`a_{p\sigma}=c_{p\sigma}^\dagger`$ on $B$. These satisfy the canonical anticommutation relations (CAR)
$`\lbrace a_i,a_j^\dagger\rbrace=\delta_{ij}`$, $`\lbrace a_i,a_j\rbrace=0`$. Hole labels are the momenta removed, hence their excitation momenta are **minus** their labels. With $d_i=\big||p|^2-K^2\big|$ the kinetic energy above the filled determinant is $`\sum_i d_i a_i^\dagger a_i`$. This uses equality of particle and hole counts in each spin, also on a partly filled shell. For a normalized vector $\psi$ let

```math
 m=V^{-1}\sum_i\|a_i\psi\|^2,\qquad
 b=V^{-1}\sum_{|p|>2K,\sigma}\|a_{p\sigma}\psi\|^2.
```

Always $m\le 4\nu\le Ck^3$. We will prove $m\le C(k^{9/2}+\sqrt{k\Delta e})$.

To see the implication, for a unit wedge vector with coefficients $g_{ij}$ in the orthonormal basis $`i<j`$, put $`A=\sum_{i<j}\overline{g_{ij}}c_j c_i`$. Its pair Rayleigh quotient is $`2\Vert A\psi\Vert ^2`$. For a sum of two excitation annihilators in each monomial with coefficient matrix $F$, the triangle and Cauchy–Schwarz inequalities bound its norm on $\psi$ by $`\Vert F\Vert _{\mathrm{HS}}\sqrt{Vm}`$, grouping by the rightmost mode and using the CAR norm of each linear form. The same holds for a creator times an annihilator. For a pure pair creator the squared bound increases by at most the squared wedge norm of the coefficients. Indeed the commutator of pair annihilation with its adjoint equals that scalar minus a positive one-body operator, as follows by expanding CAR (its one-body matrix is the Gram matrix of the antisymmetrically extended coefficients). Splitting into the two outside, mixed, and two inside parts thus gives $`2\Vert A\psi\Vert ^2\le C(1+Vm)`$. Approximation by finite sums suffices. This also proves the claims for mixtures by linearity and concavity of the square root, once the count bound holds.

A field below is a sum $`V^{-1/2}\sum_p e^{ipx}F(p)a_p`$ or its signed-momentum version. If $|F|\le1$, its operator norm is at most $(\int |F|^2d\mu)^{1/2}$ and its mean squared norm on $\psi$ is at most the excitation density in its support. We also use these facts at translated points $x+z$ and with arbitrary phases. For unrestricted particle annihilators the mean-square statement is used first with a cutoff. Number sectors here have bounded excitation number at fixed $L$. Finite Fourier vectors are a form core since the interaction is bounded at fixed $N,L$. We give estimates uniform in cutoffs, or convergent series, for the additional operators used below.

## 2. The common energy scalar and cubic fields

Put $U(z)=\mathbf1_{|z|\le1}$, with integration in $z$ on $\mathbb R^3$ and the fields periodic. Take $`L>2`$. Let $f$ solve $-2\Delta f+Uf=0$ with limit one, $\phi=1-f$, $W=Uf$, $w(p)=\int W(z)e^{-ipz}dz$. In the ball $f(r)=\sinh(cr)/(cr\cosh c)$, $c=1/\sqrt2$, and outside $f=1-a/r$ with $a=1-\tanh(c)/c$. These formulas match in value and derivative. Thus $w$ is real even, $w(0)=8\pi a$ by integration, and

```math
 \phi(z)=\int_{\mathbb R^3}\frac{e^{ipz}w(p)}{2|p|^2}\frac{dp}{(2\pi)^3},
 \qquad |\partial^j w(p)|\le C_j(1+|p|)^{-2}.
 \tag{3}
```

The derivative bounds follow by differentiating $4\pi\int_0^1 r f(r)\sin(r|p|) dr/|p|$ and integrating by parts once for $|p|\ge1$. The absolutely convergent inverse transform solves the Poisson equation with zero limit, proving (3).

Unless otherwise indicated, $u,v\in B$ and $r,s\notin B$ with $r+s=u+v$ in the following four-leg sums. In order, $r,u$ have up spin and $s,v$ down spin. Write $`D=d_r+d_s+d_u+d_v`$, $\epsilon=k^5$, and

```math
 B^\dagger_4=\frac1V\sum_{r,s,u,v}
   \frac{w(r-u)}{D+\epsilon}
   a_r^\dagger a_s^\dagger a_v^\dagger a_u^\dagger,\quad
 T_i=[a_i,B_4^\dagger],\quad
 J=\frac1V\sum_i d_i\|T_i\Omega\|^2
   =\frac1{V^3}\sum_{r,s,u,v}\frac{D\, w(r-u)^2}{(D+\epsilon)^2}.
 \tag{4}
```

Each $T_i$ is a triple **creator**. All vacuum sums below count each spin-resolved quartet once, apart from the explicit sum over its four derivative legs. Let $e_F$ be the kinetic energy density of the filled determinant. Our reference scalar is

```math
 e_{\ast} = e_F+\nu^2\int U(1-\phi^2)-J .
 \tag{5}
```

We will bound the ground energy density from above by $e_{\ast}+Ck^8$ and from below by $e_{\ast}-Ck^8$ while retaining a positive kinetic square.

For convenience denote the particle part of $c_\sigma(x)$ by $p_\sigma(x)$ and its hole-creation part by $h_\sigma^\dagger(x)$, both with phase $e^{ipx}$ for the physical label $p$. With $y=x+z$ expand $`c_\downarrow(y)c_\uparrow(x)`$ as

```math
 P=p_\downarrow p_\uparrow,\qquad H=h_\downarrow^\dagger h_\uparrow^\dagger,
 \qquad M+F=h_\downarrow^\dagger p_\uparrow+p_\downarrow h_\uparrow^\dagger.
```

Here $M$ has the particle restricted to $|p|\le 2K$, $F$ to $`|p|>2K`$. Down fields are at $y$, up fields at $x$. Use $`\langle A,B\rangle_G=\int G(z) \mathrm{av}_x\langle A\psi,B\psi\rangle dz`$. The opposite-spin interaction density is the squared norm of this total pair in weight $U$. By Fourier expansion,

```math
 \langle P,H\rangle_W
  = V^{-1}\sum_i(d_i+\epsilon/4)\langle a_i\psi,T_i\psi\rangle .
 \tag{6}
```

Indeed replacing one of the four creators by its left derivative and then multiplying back on the left restores the monomial once per leg. The commutator in (4) differentiates an even monomial. The lattice identity is exact since $\int U(z)f(z)e^{i(v-s)z}dz=w(r-u)$ for $r+s=u+v$.

## 3. Low external modes, including every hole

Call an external label low if $|p|\le 10K$. Write $\ell=1+|\log k|$. The following estimates use no assumption on energy and $d_i^0$ means one also at the Fermi radius. Sums here over $i$ are low. For $\lambda=0,1$,

```math
 \begin{aligned}
 V^{-1}\sum_i d_i^\lambda\|T_i\Omega\|^2 &\le C k^{5+2\lambda},\\
 V^{-1}\sum_i d_i^\lambda
 \left|\|T_i\psi\|^2-\|T_i\Omega\|^2\right|
 &\le C k^{2+2\lambda}\ell^2 m .
 \end{aligned}
 \tag{7}
```

We give the details because loss of a power here would affect the final exponent. For any fixed $A$, a particle output field also satisfies

```math
 \left\|V^{-1/2}\sum_{r\notin B,\ |r|\le AK}e^{irx}g_r T_{r\sigma}\right\|
 \le C_A k^{5/2}\ell,\qquad |g_r|\le1.
 \tag{8}
```

**Proof of (7).** For each $i$ the other three modes lie in three distinct spin and particle/hole classes. For a triple creator with tensor $t_{abc}$ in three orthogonal classes the anticommutator with its adjoint is the vacuum norm squared, minus the three one-body contractions, plus the three two-body contractions. In expectation the contractions are nonnegative sums of squares. For example with one free annihilator they are of the form $`\sum_{a,b}\Vert \sum_c\overline{t_{abc}}a_c\psi\Vert ^2`$ and with two they are $`\sum_a\Vert \sum_{b,c}\overline{t_{abc}}a_c a_b\psi\Vert ^2`$. This follows by reordering in each class using $\delta-a^\dagger a$. The terms of degree six cancel. For $`\Vert T_i\psi\Vert ^2`$ subtract also $`\Vert T_i^\dagger\psi\Vert ^2`$, the three-free-annihilator square. We bound all these terms separately.

Use the Laplace integral of $(D+\epsilon)^{-1}$, writing the integrand as $e^{-\epsilon t}$ times the four factors $e^{-td_j}$. Represent $w$ by the integral of $W$, which only adds phases to individual legs and has bounded total variation. Apply the triangle inequality in the direct sum of the norm spaces **before squaring**. At a given $t$ the tensor has factor $1/V$, one momentum constraint with coefficients $\pm1$, and separate multipliers on the legs.

Here are useful counting details. The mass of a leg means $\int |\text{multiplier}|^2d\mu$. For $t\le k^{-2}$ each hole and each restricted low leg has mass at most $Ck^3$, and unrestricted particle legs have mass at most $Ct^{-3/2}$. For $t\ge k^{-2}$ all masses are at most $C k^3/(1+k^2 t)$ after assigning $e^{-\epsilon t/2}$ in equal shares to the four factors. Including $d_i^\lambda$ in the external squared multiplier costs at most $Ck^{2\lambda}$ for low $i$. Indeed in the continuum the bounds follow by radial integration about $K$ (for the long-time bound change variable to $|p|^2-K^2$). Lattice cube comparison for the volumes of balls gives the same bounds for large $L$ with an extra $Ck^2/L$ for the long-time mass, absorbed by the assigned exponential for $L\gg k/\epsilon$. More explicitly the number per volume within energy distance $s$ of $K^2$ is at most $C(ks+s^{3/2}+k^2/L+L^{-3})$, by thickening the two bounding spheres by $C/L$. Integrating this against $2t e^{-2ts}ds$ proves the estimates.

For clarity, let $E$ be the external mass including the weight, and $`A_1,A_2,A_3`$ the other masses. At fixed $t$ the following bounds are for the squared direct-sum norms with the factor $1/V$ for the external sum included.

* The vacuum term costs $E$ times the product of any two internal masses, since the third momentum is fixed. For short times use a hole as one of the two, which is always possible.
* With one free annihilator the cost is at most $`E \max_j A_j m`$. Fix the external and one contracted momentum, sum the other contracted momentum by using the free index instead, and bound its multiplier by one.
* With two free annihilators the cost is also at most $`E \max_j A_j m`$. At fixed external index, summing over the contracted momentum after discarding its multiplier gives Parseval for a product of two fields. Bound one by its operator norm and use the mean square on the other.
* With three free annihilators, discard the external multiplier except for the weight bounded by $Ck^{2\lambda}$. Parseval in the external momentum gives $`Ck^{2\lambda} A_j A_l m`$ for any two internal legs. Again choose a hole at short times. In both Parseval steps, a momentum shift or reflection leaves the sum unchanged. For example $`V^{-1}\sum_{b+c=q}g_b g_c' a_b a_c`$ is the Fourier coefficient in the spatial-average convention of the product of the two fields.

The resulting vacuum **norm** integrand is bounded by $C k^{3+\lambda}t^{-3/4}$ at short times and $C k^{9/2+\lambda}(1+k^2t)^{-3/2}$ at long times. Each other norm integrand is bounded by $C\sqrt m  k^{3/2+\lambda}t^{-3/4}$ and $C\sqrt m  k^{3+\lambda}(1+k^2t)^{-1}e^{-\epsilon t/2}$ respectively. Integration and squaring give (7).

**Proof of (8).** All three internal momenta are now bounded by $(A+2)K$. At fixed time the smeared triple is an integral of three creation fields against a function of $L^2(dx)$ norm at most $C_A k^{3/2}$, by Parseval in $r$. Phases from $W$ only translate fields. Each field mass is at most $`M_t=C_A k^3/(1+k^2t)`$ with the same shared damping. The operator norm of this triple integral is at most $C M_t$ times the test function norm. In fact use the anticommutator above and drop the negative terms. For each single contraction, Parseval over that leg bounds the square by the integral of the test function squared times the squared operator norms of the remaining two fields. For the vacuum term use the same argument on the vacuum with those two creators. Integrating $e^{-\epsilon t/2}M_t$ proves (8).

## 4. High particle outputs and a second cubic field

Fix a smooth radial cutoff $\chi_r$ equal to zero for $|r|\le10K$ and one for $|r|\ge 12K$, scaled from a fixed function with values in $[0,1]$. Define $S_r$ only for particle outputs, zero on holes. It is the left derivative **in the two output legs only** of the expression

```math
 \frac1V\sum_{r+s=u+v}
 \frac{w(r-u)\chi_r\chi_s}{d_r+d_s}
 a_r^\dagger a_s^\dagger c_{v\downarrow}c_{u\uparrow}.
 \tag{9}
```

Here $r,s$ are outside and exactly one input is in $B$, the other in $B^c$ of radius at most $2K$. Zero numerators at the cutoff mean the summand is zero. Since the inputs in (9) are disjoint from the high outputs, the derivatives mean removing $a_r^\dagger$ with sign plus or $a_s^\dagger$ with sign minus. Write $`Z_i=T_i+S_i`$. If $P_\chi$ uses the two particle fields multiplied by $\chi$, then

```math
 \langle P_\chi,M\rangle_W
  =V^{-1}\sum_i d_i\langle a_i\psi,S_i\psi\rangle.
 \tag{10}
```

For a high external particle $r$ (either spin, $`|r|>10K`$), write $R=|r|$ and $B_R=R^{-2}(1+R)^{-2}$. The remaining output $s=u+v-r$ in each contributing term has $`|s|>7K`$. Up to an overall sign,

```math
 Z_r=\sum_s a_s^\dagger X_s,\qquad
 X_s=\frac1V\sum_{u+v=r+s} g_r(u,v)c_{v\downarrow}c_{u\uparrow}.
 \tag{11}
```

The input sets are the hole-hole and both mixed rectangles just specified. On the first rectangle $g_r=w(r-u)/(D+\epsilon)$ for up output, and on the others it is the multiplier in (9). For down output use $w(r-v)$ with the output letters interchanged, by evenness and momentum conservation.

We record a multiplier fact used repeatedly. On each rectangle, $g_r$ is a sum of products of single-input functions bounded by one with coefficient absolute sum at most $CB_R$. The same is true for the difference from $g^0_r=w(r)/(2R^2)$ with bound $C B_R\min(1,k+k/R)$. To verify it extend the formulas in $u/K,v/K$ smoothly with a compact cutoff on a slightly larger domain, using the fixed particle/hole signs to write each $d$ as a polynomial there. Denominators are comparable to $R^2$. By (3), derivatives up to order eight in the scaled variables are bounded by $CB_R$. For $R\ge16K$ the cutoff factors are one on the input domain and the difference and its scaled derivatives gain a factor $C(k/R+k)$ by the mean value theorem and scaling of the denominator. Below $16K$ the original bound suffices with an enlarged constant. Fourier series on a fixed larger cube now give the assertion, since $(1+|j|)^{-8}$ is summable in six dimensions. The basis functions do not depend on $r$ and the bounds hold coefficient by coefficient with that summable majorant. Smooth cutoff transitions cost only constants.

### 4.1. Algebra and rough bounds

For fixed $r$ the high CAR give exactly

```math
 \lbrace Z_r^\dagger,Z_r\rbrace
 =\sum_s X_s^\dagger X_s
    +\sum_{s,t}a_t^\dagger [X_t,X_s^\dagger]a_s .
 \tag{12}
```

The expectation of the second sum is bounded in absolute value by $C B_R^2 k^3 b$. Indeed the pair commutator for $`c_v c_u`$ and $`c_{u'}^\dagger c_{v'}^\dagger`$ is

```math
 \delta_{uu'}c_v c_{v'}^\dagger
 +\delta_{vv'}c_u c_{u'}^\dagger-\delta_{uu'}\delta_{vv'} .
```

The scalar gives at most $C B_R^2 k^3 b$ by counting one free low momentum for each high one. The first term gives

```math
 \sum_u\left\|\frac1V\sum_v\overline{g_r(u,v)}\,c_v^\dagger a_{u+v-r}\psi\right\|^2 .
```

For each separable term, remove the bounded $u$ factor and extend that sum to all $u$, retaining the restriction $`|u+v-r|>2K`$ on the high field. Parseval gives the mean square of a product of a bounded low field of norm $Ck^{3/2}$ and a high annihilator with mean square at most $b$. Sum the norms with the coefficient majorant. The second contraction has the same proof.

For a separable input multiplier the $X_s$ are Fourier coefficients of products of low fields. Thus by Parseval and CAR, $`\sum_s\Vert X_s\psi\Vert ^2\le C B_R^2 k^6`$, and for $S$ alone the right side can be replaced by $C B_R^2 k^3 m$ since the low particle can act first. Counting in dyadic annuli gives

```math
 \int_{R>10K} B_R^2 d\mu(r)\le C/k,\qquad
 \int_{R>10K} d_r B_R^2 d\mu(r)\le C,\qquad
 \int_{R>10K}d_r B_R^2\min(1,k+k/R)d\mu(r)\le Ck\ell .
 \tag{13}
```

Consequently, with sums now over all modes, (7) and $m\le Ck^3$ imply

```math
 V^{-1}\sum_i(\|T_i\psi\|^2+\|Z_i\psi\|^2)\le C k^5,\qquad
 V^{-1}\sum_i\|S_i\psi\|^2\le C k^2 m .
 \tag{14}
```

Another estimate for $T$ alone, needed in the upper bound, is

```math
 V^{-1}\sum_{|r|>10K}d_r\|T_r^\dagger\psi\|^2\le Ck^4 m .
 \tag{15}
```

Indeed in a dyadic annulus $R\asymp R_0$, expand $g_r$ with the common Fourier basis above. After bounding each coefficient by its annular supremum, sum the squared norm over $r$ by Parseval. For one basis product, $T_r^\dagger$ without its coefficient is the $V^{-1/2}$-normalized Fourier transform of two hole annihilators times a particle annihilator (the two sums in (11) have prefactor $1/V$). Their mean square is bounded by $C k^6 m$. Multiplying by $`C R_0^2 B_{R_0}^2`$ and summing yields (15).

### 4.2. The leading high-mode cancellation

We spell out the needed accuracy in (12). In $`\sum_s X_s^\dagger X_s`$, order the low fields normally relative to $\Omega$. The constant is precisely $`\Vert T_r\Omega\Vert ^2`$. The quadratic terms from the hole-hole rectangle have sign minus, one for each possible hole occupation times the sum over the other hole. The two mixed squares give plus, with a particle occupation times a hole sum. Explicitly, writing $`n_i=\Vert a_i\psi\Vert ^2`$, the combined quadratic expectation is

```math
 V^{-2}\left[
 -\sum_{u,v\in B}|g_r(u,v)|^2(n_u+n_v)
 +\sum_{u\in B,v\in I}|g_r(u,v)|^2n_v
 +\sum_{u\in I,v\in B}|g_r(u,v)|^2n_u\right],\qquad
 I=B^c\cap\{|p|\le 2K\}.
 \tag{16}
```

In a cross term, contraction in one spin forces equality of the other labels by the common total momentum. Different rectangles then have zero contraction. This proves the list and also shows that the remaining terms have either two creators and two annihilators or one and three, up to adjoint. For the latter the three-annihilator side has a particle and two holes.

Replacing $g_r$ by $g_r^0$ in (16) makes the expression nonpositive by the equality of particle and hole counts. The integrated weighted error of this replacement is at most $C k^4\ell m$ by (13). No replacement is made in the vacuum term. For $T$ alone, omitting the mixed rectangles, the absolute quadratic contribution integrated with $d_r$ is bounded by $C k^3 m$. All normal quartics can trivially be estimated by $C B_R^2 k^3 m$ per output, using a low-field norm twice and an integrated annihilator at each end. In particular (7), (12), (13) and (15) prove

```math
 \left|V^{-1}\sum_i d_i\|T_i\psi\|^2-J\right|
 \le C k^3 m .
 \tag{17}
```

For $Z$ we will improve the quartic estimate in Section 6.

## 5. Upper bound by a number-conserving test vector

Take

```math
 \psi_{\mathrm{tr}}=\frac{\exp(-B_4^\dagger)\Omega}
 {\|\exp(-B_4^\dagger)\Omega\|}.
```

The exponential terminates since each factor creates a hole of each spin, and the denominator is at least one. Each factor preserves the physical counts. For fixed $L$ the kernel in (4) is square summable even with one power of the kinetic energy in the squared norm, by (3) and the finite hole sets. Products of finitely many such exterior tensors converge in the form norm by antisymmetrization (the kinetic expectation of a tensor product is additive on normalized factors). This justifies the exponential and differentiation by cutoff approximation. Since triple creators commute with the even creation polynomial,

```math
 a_i\psi_{\mathrm{tr}}=-T_i\psi_{\mathrm{tr}},\qquad
 a_j a_i\psi_{\mathrm{tr}}=
 -(\{a_j,T_i\}+T_i T_j)\psi_{\mathrm{tr}} .
 \tag{18}
```

In this section take expectations in this state. By (14), $m\le Ck^5$. The kinetic excess plus $2\mathrm{Re}\langle P,H\rangle_W$ equals $-J+O(k^8)$ by (6), (17), (18). We still need the interaction square estimate

```math
 \langle P+\phi H,P+\phi H\rangle_U\le C k^8 .
 \tag{19}
```

First, the particle field $`\mathcal T_\sigma(x)=V^{-1/2}\sum_r e^{irx} T_{r\sigma}`$ (outside labels) has operator norm at most $C k^{5/2}\ell$. Use (8) on a smooth cutoff supported below $12K$ and equal to one up to $10K$. Partition the rest smoothly in dyadic annuli $R_0\gtrsim 10K$ with supports in $`R> 8K`$. In the Laplace representation used in (7) the inverse Fourier kernel of the external smooth annulus multiplier times $e^{-td_r}$ has $L^1(dx)$ norm at most $`C e^{-c_0 t R_0^2}`$ for some $`c_0>0`$. Indeed rescale by $R_0$, integrate by parts up to four times, absorbing polynomial factors in $t R_0^2$ into the exponential, and periodize the inverse transform. The other particle is automatically in a comparable ball, of field norm at most $C R_0^{3/2}$, and each hole has field norm $Ck^{3/2}$. Convolution in the external variable and integration in $t$ therefore cost $C k^3 R_0^{-1/2}$ per annulus, summable from $R_0\asymp k$. This also constructs the field without a sharp ultraviolet cutoff. By (14) the two- $T$ product in (18) contributes at most $C k^{10}\ell^2$ to the squared mean in (19).

More explicitly, the product is bounded in squared mean by $`\sup_x\Vert \mathcal T_\uparrow(x)\Vert ^2`$ times $`V^{-1}\sum_{s\notin B}\Vert T_{s\downarrow}\psi\Vert ^2`$. The anticommutator in (18), after transforming the two particle labels, is

```math
 C(x,y)=\frac1{V^2}\sum_{u,v\in B,p}
 e^{iu x+iv y+ip(x-y)}
 \frac{w(p)\mathbf1_{u+p,v-p\notin B}}
 {2|p|^2+2p\cdot(u-v)+\epsilon}\,a_v^\dagger a_u^\dagger .
 \tag{20}
```

Here and below products in phases mean dot products. We show $`\Vert C(x,y)-\phi(x-y)H(x,y)\Vert \le Ck^4`$ for $|x-y|\le1$.

On $|p|\le 10K$ use the time representation. For fixed $p$ the two sums over $u,v$ are two fields. Their squared norms are bounded respectively by

```math
 A_t(p)=\int_{u\in B,\ u+p\notin B}
 e^{-2t(d_u+d_{u+p})}d\mu(u),\qquad A_t(-p).
```

The mean of the two bounds dominates their geometric mean. Integrated over these $p$, either bound is at most $Ck^6/(1+k^2t)^2$ with the shared damping, by summing independently over a hole and an outside mode of radius at most $11K$. Thus this piece is $O(k^4)$. The low part of the inverse transform (3) times $H$ also costs $O(k^4)$, using the discrete sum with $p=0$ omitted. The full discrete inverse transform converges uniformly on $|x-y|\le1$ to (3), by the integrable radial majorants at zero and infinity (annulus counting) and ordinary Riemann sums in between. Its error can be taken smaller than $k$ at fixed $k$.

For $`|p|>10K`$ the restrictions are automatic. Expand the reciprocal about $2|p|^2$. The zeroth order gives the desired discrete transform. The term linear in $p\cdot(u-v)$ is odd in $p$ and gains $\min(1,|p|)$ by pairing $p,-p$ in the phase. Each factor of an input momentum costs at most $CK$ in the corresponding field norm relative to the bound $Ck^{3/2}$. Specifically the linear term costs at most

```math
 C k^3\int_{|p|>10K}\frac{|w(p)|\, k\min(1,|p|)}{|p|^3}d\mu(p)\le C k^4 .
```

The remaining cost is bounded by

```math
 C k^3\int_{|p|>10K}|w(p)|\,\frac{k^2+\epsilon}{|p|^4}d\mu(p)
 \le C k^4.
```

To see the operator estimate, expand the geometric series with separate $p\cdot u,p\cdot v,\epsilon/2$ factors. The sum of absolute ratios is at most $`2K/|p|+\epsilon/(2|p|^2)<1/2`$. Thus the bound applies to products of two actual fields, without taking absolute sums over their Fourier labels. The squared error from the anticommutator is therefore $O(k^8)$. Together with the minus sign in (18) and the product estimate this gives (19). These manipulations can equally be read as identities of Fourier coefficients of vector-valued fields. The convergent bounds just given identify the $L^2$ products in (18).

By excitation number modulo four the terms involving one mixed pair and $P$ or $H$ vanish. The mixed norm squared is at most $C k^3 m$ by placing the particle first on the state. Also $\langle H,H\rangle_{U(1-\phi^2)}=\nu^2\int U(1-\phi^2)+O(k^3m)$ by normal ordering. In detail, the identity

```math
 \|P+H\|_U^2=\|P+\phi H\|_U^2+\|H\|_{U(1-\phi^2)}^2
                 +2\mathrm{Re}\langle P,H\rangle_W
```

combines these estimates with the kinetic comparison. For each equal spin, the two-hole creator has norm $O(k^4)$ at separation at most one, by subtracting one hole field from the other and using $|e^{ipz}-1|\le |p||z|$. For two same-spin particles the second derivative in (18) vanishes identically. The mixed norm bound is unchanged. Thus both equal-spin interaction densities are $O(k^8)$ as well. We have proved

```math
 e_{\mathrm{gs}}\le e_{\ast}+Ck^8 .
 \tag{21}
```

## 6. Resolving a thin shell in the lower bound

Return to arbitrary balanced $\psi$. Let

```math
 \mathcal D=V^{-1}\sum_i d_i\|(a_i+Z_i)\psi\|^2,\quad
 n(s)=V^{-1}\sum_{||p|-K|>sK,\sigma}\|a_{p\sigma}\psi\|^2 .
```

The high estimates and (7) guarantee finiteness for form vectors. From (14), for $`0<s\le1`$,

```math
 n(s)\le C(k^5+\mathcal D/(k^2s)),\qquad
 b\le C(k^5+\mathcal D/k^2).
 \tag{22}
```

Set $\tau=k^{1/2}$, $n_f=n(\tau)$. The words near and far in this section refer to this shell of relative width $\tau$. A near field of multiplier at most one has norm at most $C k^{3/2}\sqrt\tau$ by lattice counting.

We give a quartic estimate used several times. Consider a normally ordered product averaged over a common translation $x$ with each field at $x$ plus an arbitrary fixed shift. Allow bounded Fourier multipliers of modulus at most one on individual fields. With all labels bounded by $A K$ for fixed $A$ the following types suffice.

* Two creators and two annihilators. We also allow unbounded particle labels on **at most one field on each side**, always of radius $`>2K`$ if so designated.
* One creator and three annihilators or its adjoint, with at least one particle among the three annihilators in the indicated orientation. In this second case the product preserves physical particle numbers of each spin and has the usual physical Fourier signs.

For every fixed $`\eta>0`$ the absolute averaged expectation is at most

```math
 \eta\mathcal D + C_\eta (k^8+k^{7/2}m).
 \tag{23}
```

Here a normally ordered product has all creators to the left and the stated bound is on the absolute value after averaging. For the first type split each field into near and far. On each side choose a far endpoint when possible (the unrestricted field first). Cauchy–Schwarz on the two end fields and operator norms on the middle fields give a bound by

```math
 C k^3(\tau m+\sqrt{\tau m n_f}+n_f).
 \tag{24}
```

Indeed if only one side has a far endpoint the other side supplies a near middle field. The same estimate works for the second type if the three annihilators include a near one. If all three are near take two for the norm bound. If some are far take a far one at the right end and keep a near one in the middle. By (22) and $k/\tau=\sqrt k$ the expression (24) satisfies (23) for sufficiently small $k$.

It remains to treat three far annihilators. Choose a particle among them and move it rightmost. On $\psi$ replace that field by the corresponding field of $-T$ plus an error of mean squared norm

```math
 \le C\left(\mathcal D/(k^2\tau)+k^2 m\right).
```

This follows by writing $a+T=(a+Z)-S$ and using (14). The error in the quartic average is bounded by $C k^3\sqrt{m(\mathcal D/(k^2\tau)+k^2m)}$, which satisfies (23) by Young's inequality. For the replacement term write it as $A^\dagger B C T$ with $T$ the smeared triple. The CAR give

```math
 B C T=T B C-\{B,T\}C+\{C,T\}B+[B,\{C,T\}] .
```

The last term is a single creator, since $`\lbrace C,T\rbrace`$ is a sum of pairs of creators. Its product with $A^\dagger$ vanishes after spatial averaging. Indeed all contractions conserve physical momentum and spin counts, since $T_i$ transforms like $a_i$ under them. Two excitation creators preserving the physical counts would have to create a particle and a hole of the same spin, and zero total momentum would force identical labels in disjoint sets. This argument uses the average of the operator and requires no invariant state. Each other term is bounded after averaging by $C k^4\ell m$, using (8), one middle field of norm $C k^{3/2}$ and the end-field mean squares. This proves (23), since $k^{1/2}\ell$ is bounded.

In particular the normal quartics after (16) obey (23) times $C B_R^2$ per output. To see precisely why the field form applies, expand both coefficients as in Section 4. The constraint $u+v=u'+v'$ from summing over $s$ gives one common spatial average of four low fields with the stated multipliers. In this expansion an annihilator of a hole has phase $e^{-iux}$ and a particle annihilator phase $e^{iux}$. Normal ordering only adds the separate contractions already counted. Thus the estimate is uniform in the Fourier series terms, including their phases. From (7), (12), (13), (16), (22) and (23), using $`\Vert Z_r\psi\Vert ^2\le\langle\lbrace Z_r^\dagger,Z_r\rbrace \rangle`$, we obtain

```math
 V^{-1}\sum_i d_i\|Z_i\psi\|^2
 \le J+\eta\mathcal D+C_\eta(k^8+k^{7/2}m).
 \tag{25}
```

Here the commutator error integrates to $C k^3 b$, the quadratic replacement costs $Ck^4\ell m$, and the low error is $C k^4\ell^2m$. In applying (23) under a bounded integral we choose its $\eta$ smaller by the corresponding fixed constant.

## 7. The interaction and closure

Set $Y=H+M$. Expanding the first squared norm on the right proves the exact opposite-spin identity

```math
 \begin{aligned}
 \|P+F+Y\|_U^2
 &=\|P+F+\phi Y\|_U^2+\|Y\|_{U(1-\phi^2)}^2
       +2\mathrm{Re}\langle P+F,Y\rangle_W .
 \end{aligned}
 \tag{26}
```

Here the norms include the spatial average and action on $\psi$. Putting the **entire** high mixed term $F$ in the first square avoids estimating its product with the unrestricted $P$.

Normal order the second term of (26). Its constant is $\nu^2\int U(1-\phi^2)$. After integration its quadratic part equals $-\nu b\int U(1-\phi^2)$ by the particle-hole count. In detail $H^\dagger H$ gives minus $\nu$ times the hole density, and the two diagonal mixed squares give plus $\nu$ times the density in $I$. A remaining linear contraction between rectangles vanishes since it would identify an inside and an outside momentum. The normal quartics are of the types in (23). The products of $F$ with $M$ have only the first quartic type after the same disjointness argument. Those with $H$ have one particle in a three-annihilator side after taking the appropriate adjoint. Its radius can be restricted to $\le 3K$ since it is balanced by three hole labels. Finally
$`\langle P-P_\chi,M\rangle_W`$ has the second type. Split the output multiplier as $`(1-\chi_r)+\chi_r(1-\chi_s)`$. One output then has radius at most $12K$ and the other at most $15K$ by momentum conservation. In each case cutoffs can be inserted before applying (23), since the averaging has imposed the momentum constraint. The spatial weights in these estimates have bounded integrals.

Dropping the first square in (26) and the equal-spin interactions, (22)–(23) therefore leave the constant and
$`2\mathrm{Re}(\langle P,H\rangle_W+\langle P_\chi,M\rangle_W)`$, with lower error at most $\eta\mathcal D+C_\eta(k^8+k^{7/2}m)$. By (6) and (10), adding the kinetic excess gives exactly

```math
 \mathcal D - V^{-1}\sum_i d_i\|Z_i\psi\|^2
 +\frac{\epsilon}{2V}\sum_i\mathrm{Re}\langle a_i\psi,T_i\psi\rangle
```

for the kinetic and cross terms together. The regularization error is at most $C\epsilon\sqrt{m k^5}\le C k^9$ by (14). Thus (25) gives, with $e(\psi)$ the energy per volume,

```math
 e(\psi)\ge e_{\ast}+\tfrac12\mathcal D-C(k^8+k^{7/2}m).
 \tag{27}
```

All estimates used on finite Fourier vectors pass to normalized form vectors. In particular (14) gives bounded maps into the unweighted direct sum at fixed volume on the sector, and (7), (12)–(13) give the weighted version. The original integrated pair quadratic forms are continuous there by boundedness of the potential.

By lattice counting and (22),

```math
 m\le C(k^3s+k^5+\mathcal D/(k^2s))
 \qquad(k^{3/2}\le s\le1).
 \tag{28}
```

Take $s=A k^{3/2}$ with $A$ a sufficiently large fixed constant. This absorbs the last $m$ error in (27) into a quarter of $\mathcal D$ and $C_A k^8$. Together with (21) we have proved

```math
 |e_{\mathrm{gs}}-e_{\ast}|\le C k^8,\qquad
 \mathcal D\le C(k^8+\Delta e).
 \tag{29}
```

Putting $s=\max(k^{3/2},\sqrt{\Delta e/k^5})$ into (28) proves the asserted excitation estimate, using $m\le Ck^3$ if $`s>1`$. Section 1 proves (1). No selection of a sequence of complete shells or exchange of limits occurred.

## 8. Momentum dependence

The normalized projector commutes with translations and the two spin populations. Its pair matrix is block diagonal in total momentum and spin counts. In a fixed block each mode has at most one partner (opposite spin if prescribed, otherwise the same spin), with partner momentum $Q-p$. Thus the unordered edges are disjoint. Split them according as both endpoints are within relative width $s$ of $K$, or some endpoint is outside that shell.

For the first class the squared norm for a normalized pair test is at most the number of edges, by Cauchy–Schwarz and the norm one bound for a monomial. For the second class it is at most $C(1+V n(s))$ in expectation. Indeed for two particles one can put a far annihilator at the right. For two holes take the adjoint, with commutator cost at most one, and do the same. In the mixed class take the adjoint if needed to put a far excitation annihilator on the right. Its commutator also costs at most one since distinct edges commute as even monomials and on each edge the self-commutator has norm at most one. Split into these finitely many cases before summing bounds. Disjointness ensures each chosen endpoint is counted at most once per case.

For $Q\ne0$, the number of such double-shell edges per volume is at most
$C k^3 s\min(1,sk/|Q|)$ for $k^{3/2}\le s\le 1/2$. Thicken by lattice cubes of radius $O(1/L)$ and use spherical coordinates about zero with polar axis $Q$. For each radius in the first shell the second shell cuts the cosine to an interval of length at most $C sk/|Q|$, by the cosine law. If the two shells cannot meet the count is zero. With $\theta=|Q|/k$ choose $s=k\theta^{1/3}$ for $k^{3/2}\le\theta\le1$ and $s=k$ for $\theta\ge1$. Then the count per volume plus (22) and (29) is at most $Ck^5(1+\theta^{-1/3})$. For $`\theta<k^{3/2}`$ use (1). This proves (2), with (22) applied to the mixture by averaging.

## 9. Energy comparison in continuum variables

This section is optional for the pairing estimate. It identifies the precision of (29) relative to the energy results cited above. Write $d\pi(p)=dp/(2\pi)^3$ and let $B_1$ be the unit ball. In the thermodynamic limit (29) yields an expansion valid for the upper and lower limits separately.

```math
 \begin{aligned}
 e_{\mathrm{gs}} &=
 \tfrac35 k^2\rho+2\pi a\rho^2
     + k^7 w(0)^2 \mathcal I+O(k^8),\\
 \mathcal I &=
 \int_{B_1^2} d\pi(u)d\pi(v)\int d\pi(p)
 \left(\frac1{2|p|^2}
 -\frac{\mathbf1_{|u+p|>1,\ |v-p|>1}}
 {2|p|^2+2p\cdot(u-v)}\right).
 \end{aligned}
 \tag{30}
```

Use symmetric radial truncation at infinity, or average the integrand at $p$ and $-p$ first. This is the integral form of the Huang–Yang term, compare [GHNS upper bound, (1.10)](https://arxiv.org/pdf/2409.17914). No evaluation of $\mathcal I$ is needed.

Indeed (4) has a Riemann limit by the positive regularizer and decay (3). In this limit one can replace $D/(D+\epsilon)^2$ by $1/D$ on the allowed set with cost at most $C\epsilon k^5$. To check integrability of $1/D^2$ use $D^{-2}=\int_0^\infty t e^{-tD}dt$. For transfers $|p|\le 10k$ three independent legs (two holes and one output) each cost $C k^3/(1+k^2t)$, so the integral is $O(k^5)$. For larger transfers integrate $C k^6|p|^{-4}$ instead. Next
$\int U(1-\phi^2)=\int W+\int W\phi=8\pi a+\int w(p)^2/(2|p|^2)d\pi(p)$.
Subtracting $J$ leaves the difference in (30) at radius $k$ with weight $w(p)^2$. Replacing that weight by $w(0)^2$ costs $O(k^9)$ for $|p|\le10k$ by evenness and the same integral estimate for $1/D$ with no $t$ prefactor. Above $10k$ the symmetrized difference is at most $Ck^2/|p|^4$ and the weight change is bounded by $C\min(1,|p|^2)$, giving $O(k^8)$ including both hole volumes. Scaling proves (30). For comparison, the $O(\rho^{7/3+1/9})$ upper and $O(\rho^{7/3+1/120})$ two-sided errors in the cited theorems apply to more general potential classes. The estimate here is for the specified barrier. It leaves the coefficient at order $k^8$ undetermined.

## 10. Sharpness in the energy window

**Claim.** For every small $k$ and sufficiently large $L$ there are pure states with the prescribed counts, of total momentum zero, for which

```math
 \Delta e\le C k^8,\qquad
 \lambda_{\max}(\Gamma^{(2)}_{Q=0})/N\ge c_1 k^{3/2}
 \tag{31}
```

with $`c_1>0`$ independent of $k,L$. Thus the power in (1) is sharp under just this energy accuracy. The construction does not assert saturation by exact ground states.

**Seed and exponential.** Repeat the definitions (3)–(5) with reference ball $B'$ of radius $K'=k(1+k^{3/2})$, keeping $\epsilon=k^5$. Use primes on reference scalars. Let

```math
 \Sigma=\{u:k(1-k^{3/2})<|u|\le K'\},\quad
 M_0=|\Sigma|,\quad h=|B'|-N/2,\quad \delta=h/V.
```

For large $L$, $\delta\asymp M_0/V\asymp k^{9/2}$ and $1/3\le h/M_0\le 2/3$, by ball volumes. In this section all hole labels refer to $B'$. Put

```math
 J_+=\sum_{u\in\Sigma} a_{u\uparrow}^\dagger a_{-u\downarrow}^\dagger,\qquad J_-=J_+^\dagger .
```

Start with the normalized $\xi$ proportional to $J_+^h\Omega'$ and take $\psi$ proportional to $\exp(-(B'_4)^\dagger)\xi$. The seed is an equal sum of configurations of $h$ disjoint hole pairs, each of momentum zero. The exponential preserves total momentum and physical counts, and its nonzero term of lowest excitation degree is $\xi$.

The estimates (7), (8), (12)–(15) for $T$ still apply, since their proofs before the cancellation (16) use only the radius bounds, the CAR and $m\le Ck^3$. The last bound follows here from the size of $B'$ and the physical counts. For all modes except the shell holes, (18) holds in its first identity and in particular it holds through the second derivative for two particle outputs. Thus the density $m_p$ of outside particles and the density of holes below $\Sigma$ are each $O(k^5)$ by (14). The total hole density $`m_h=2\delta+m_p`$ gives $m=O(k^{9/2})$. On shell holes $d_i\le C k^{7/2}$. Consequently

```math
 V^{-1}\sum_i d_i\|(a_i+T_i)\psi\|^2\le C k^8 .
 \tag{32}
```

**Energy accounting.** Write $A_0=\int w(p)^2/(2|p|^2)d\pi(p)$, $G=\int U(1-\phi^2)=8\pi a+A_0$. We will use (17) with the sign of the quadratic term retained.

```math
 V^{-1}\sum_i d_i\|T_i\psi\|^2=J'-2\nu'\delta A_0+O(k^8).
 \tag{33}
```

For low outputs use (7). For high outputs (12) has commutator cost at most $C k^3 m_p$ and (15) costs $C k^4m$. In (16) for $T$ alone only the negative hole term occurs. Replace its coefficient as in Section 4, with integrated cost $Ck^4\ell m$. Its value is then

```math
 -\nu' m_h\, 2\int_{|r|>10K'} (|r|^2-(K')^2)
                 \frac{w(r)^2}{4|r|^4}\,d\mu(r)
 =-\nu'm_h(A_0+O(k)).
```

Indeed the two external spins give the factor two, the omitted small ball costs $O(k)$, and the $(K')^2$ term costs $O(k)$ by radial integration. Riemann errors can be made smaller than $k$. The remaining hole quartic costs $O(k^8)$ after integration. To verify this, in each separated product from Section 4 split each hole annihilator into the inner and shell parts. With an inner field in the pair move it to the right. The mean squared product is at most $C k^3 k^5$. With two shell fields it is at most $C k^{9/2} k^{9/2}$. Cauchy–Schwarz between two such pairs and (13) suffice. This proves (33).

For the potential, the parity argument of Section 5 still holds since all degrees are $2h$ modulo four. The mixed norm squared is at most $Ck^3m_p$ and (19) and the same-spin estimates hold unchanged by the particle derivative identities. Normal ordering the $H$ term gives $((\nu')^2-\nu' m_h)G+O(k^8)$ by the same inner/shell quartic estimate. For the kinetic part subtract $2(K')^2\delta$ from $e'_F$ because the actual counts are lower. Now complete the kinetic square using (6), (32) and (33). We obtain

```math
 e(\psi)=e'_{\ast} -2(K')^2\delta-2\nu'\delta(G-A_0)+O(k^8).
 \tag{34}
```

For clarity the prime in $e'_{\ast}$ refers solely to the reference expression (5). The proof of (30) applies directly to that scalar at $K'$ with the comparable regularizer. In the continuum its free term as a function of per-spin density $\nu'$ has derivative $2(K')^2$ and second derivative $O(1/k)$ on the interval in question. Thus the free difference after the subtraction costs $O(\delta^2/k)=O(k^8)$. The term $8\pi a (\nu')^2$ differs from $8\pi a \nu^2$ by $16\pi a \nu'\delta+O(\delta^2)$, canceled to this accuracy in (34). The order-seven terms differ by $O(k^{7+3/2})$. All finite-size errors in these scalar comparisons can be taken $\le k^8$ at fixed $k$. Hence (29) gives the energy assertion in (31).

**Survival of the pair eigenvalue.** The equal sum satisfies $`J_+J_-\xi=h(M_0-h+1)\xi`$, by removing a pair and putting it back into any available slot. Conjugation by $`\exp(-(B'_4)^\dagger)`$ leaves $`J_+`$ fixed and replaces $a_i$ in $J_-$ by $`a_i+T_i`$. Write $\widetilde J_-$ for the resulting polynomial. Hence

```math
 J_+\widetilde J_-\psi=h(M_0-h+1)\psi,\qquad
 \|(\widetilde J_--J_-)\psi\|\le C\sqrt{M_0 V k^5}.
 \tag{35}
```

To bound the second expression, the proof of (7), including the three-free-annihilator estimate, gives

```math
 \sum_{i\text{ shell holes}}\big(\|T_i\zeta\|^2+\|T_i^\dagger\zeta\|^2\big)
 \le C V k^5\|\zeta\|^2
```

on vectors with at most $C_0 V k^3$ excitations, for fixed $C_0$. This estimate only uses the total excitation count. Test the difference in (35) against any unit vector in that range, choosing $C_0$ large enough for the entire output, since the three types of products change the count by at most six. For each sum of $`a_jT_i`$, $`T_j a_i`$ or $`T_j T_i`$ use Cauchy–Schwarz **between the two legs** of the matrix element, summed over pairs. The $T$ leg costs $C\sqrt{Vk^5}$ on either side, and any ordinary leg costs at most $\sqrt{M_0}$. This proves (35).

Now $`\Vert J_+\Vert \le M_0`$ and $\sqrt{Vk^5/M_0}\le C k^{1/4}$. So $`\langle J_+J_-\rangle_\psi\ge c M_0^2`$ for small $k$. The commutator of these two collective pair operators costs at most $M_0$, and $J_+$ annihilates **physical** pairs. Testing on the normalized equal-weight pair gives $`\lambda_{\max}(\Gamma^{(2)}_{Q=0})\ge 2\Vert J_+\psi\Vert ^2/M_0\ge c M_0`$, proving (31).

## 11. An opposite example arbitrarily close in energy density

For comparison, at each fixed density there are translation-invariant balanced mixed states with $\Delta e\to0$ as $L\to\infty$ and $\lambda_{\max}/N\to0$. This emphasizes why the exact projector matters.

Start from the projector state, of uniform spatial density $N/V$ by translation invariance. Divide the torus into $n^3$ equal cubes of side $l=L/n$, with $n=\lfloor\sqrt L\rfloor$. For each cube choose a real smooth cutoff supported inside it, equal to one in the cube at distance at least one from its boundary, with bounded gradient. Multiply each physical particle by $e^{i\Phi(x)}$, where $\Phi$ is the sum of the cutoffs times independent angles uniform on $[0,2\pi]$. Average over the angles. The interaction is unchanged and the term in the kinetic energy linear in the gradient has zero expectation by complex conjugation invariance of the projector. Write strips for the union of the inner boundary layers of width one. The quadratic cost per volume is at most $C(N/V)/l$ since the gradients live on the strips. Spin counts are unchanged.

For an arbitrary normalized pair test split off the part touching the union of strips. Its Rayleigh quotient contribution is bounded by $C$ times the expected number of particles in the strips, by grouping with a strip annihilator rightmost as in Section 1 (use a basis adapted to the spatial partition). This is at most $C N/l$. For the interior part the angle average makes the pair form block diagonal in the unordered pair of cubes, including repeated cubes. Indeed the phases must have identical multiplicities on the bra and ket. For each block the same annihilator estimate gives at most $C N/n^3$ for a unit test by uniform density. Taking the maximum over blocks and using the squared triangle inequality with the strip part gives the assertion. Finally average over translations to restore invariance, which cannot increase the pair norm or change the energy.

These two constructions leave the projector question undecided. In particular the state in (31) is only a variational example, and the angle average generally introduces excited components.

## Verification scope

The accompanying Python program checks finite CAR identities by exact normal ordering, tests a nontrivial quartic exponential, its first and second derivatives, and conjugation of a two-slot shell, checks pair normalization and exponent balances, and rejects four deliberately altered calculations. It does not certify the continuum inequalities or decide fixed-density order. The argument for those inequalities is the written proof above.
