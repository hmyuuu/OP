# Late winding changes on an oscillator ring

**Partial result for [PC-90364](https://github.com/OpenRSI-Foundation/physics-commons/issues/3267).** I obtain a stronger logarithmic lower bound at every lag in the question, an all-time lower bound for occupied windows, and a bound on the number of regions with slips. The fixed-lag superlinear question remains open in this argument.

## 1. Statement and comparison

Write $c=\cos\alpha$, $s=\sin\alpha$, $d=\pi/2-\alpha$. Throughout, $0\le\alpha\le\pi/2$ and $0\le c\le 1/3$, so $s=\sqrt{1-c^2}$. This includes the requested interval since $`\cos(2\pi/5)=(\sqrt5-1)/4<1/3`$. Take $N\ge5$, periodic indices, independent uniform initial phases, and

```math
 \dot\theta_j=\sin(\theta_{j-1}-\theta_j+\alpha)
             +\sin(\theta_{j+1}-\theta_j+\alpha).
```

The gaps $`X_j=\theta_{j+1}-\theta_j`$ are angles modulo $2\pi$. For the winding $`q=\sum_j X_j/(2\pi)`$ use representatives in $[-\pi,\pi)$. Let $T_N$ be the infimum of $t\ge0$ for which $q$ is constant on $(t,\infty)$, allowing infinity. All logarithms are natural.

Define

```math
 \gamma_c=4-c^2/4608,\qquad
 R_c(t)=\max\left\{e^{-(4+4c^4)t},\ \frac{e^{-\gamma_c t}}{1+t}\right\},
 \qquad m=\lfloor N/5\rfloor .
```

**Theorem.** For $t\ge0$, $`0<c\le1/3`$, $`0<w\le1`$, set $p=2^{-60}c^4w^2 R_c(t)$. Then

```math
 \Pr(T_N\le t)
 \ \le\ \Pr(\text{no cut hit on the ring in }(t,t+w))
 \ \le\ (1-p)^m . \tag{1}
```

There is also an absolute $b\in(0,1)$ such that (1) holds for **all** $0\le c\le1/3$ with $w=8$, $p=bR_c(t)$. The second assertion is existential in $b$.

In either assertion choose any $m$ disjoint blocks of five consecutive gaps. In the short window count the blocks with a central gap hit. In the eight-unit window count the blocks with a hit on any of their middle three gaps. Write $H$ for this count. More precisely, any specified $k$ blocks all fail with probability at most $(1-p)^k$, and all succeed with probability at least $p^k$. In particular

```math
 \mathbb E z^H \le (1-p+pz)^m \qquad (0\le z\le1). \tag{2}
```

These are bounds on joint events. No independence of the evolved blocks is required.

Two consequences for the **full extended mean** are

```math
 \begin{split}
 \mathbb E T_N &\ge
 \frac{\log N-\log(1+\log N)}{4-c^2/4608}-O(1),\\
 \mathbb E T_N &\ge \tfrac14\log N-O(1).
 \end{split} \tag{3}
```

Both error constants are uniform over $0\le c\le1/3$. In both lines, replacing the $O(1)$ subtracted on the right by any sequence tending to $+\infty$ gives a strict lower bound on $T_N$ with probability tending to one. In particular at every fixed lag of the question,

```math
 \liminf_{N\to\infty}\frac{\mathbb E T_N}{\log N}
 \ge \frac{1}{4-c^2/4608}>\frac14.
```

**Sources and scope.** [Yan, Ozawa, Kori and Sato, Eqs. (1)–(3), §3 and Fig. 4(a)](https://arxiv.org/pdf/2603.02135v2) study the same system and conjecture superlinear or exponential scaling near the conservative endpoint. The fixed-lag formulation and the convention for the extended mean come from the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3267). Its [supporting note by Zhang and Cui, §§2–5, pinned version](https://github.com/DelicateNorman/last-phase-slip/blob/dfbc826f3c32b02ff2a65335d6fcee59cca1160a/proof.md) gives coefficient $1/[6(1+c)]$ via three-gap degree and separated evolutions, a separate order- $1/c$ estimate, and an endpoint recurrence result. I use their gap formulation, cut interpretation and degree idea. The changes here are a two-coordinate crossing test, a volume identity for all blocks at once, and a growth estimate using the signs of neighboring derivatives. In particular (1) retains order $N$ trials even at times larger than $N$. The order- $1/c$ result in the note remains useful near the endpoint.

The new bounds decrease exponentially with the window start at fixed size. They neither prove nor refute divergence of $\mathbb E T_N/N$ at an interior lag, and do not establish finiteness, integrability, or positive probability of nonstabilization there. In particular a lower bound on the probability of a late hit is distinct from an asymptotic estimate of that probability.

## 2. Gaps and genuine changes of winding

Use continuous lifts when differentiating. The equation for the gaps is

```math
 \dot X_i=F_i(X)=\cos(X_{i+1}-d)-\cos(X_{i-1}+d)-2c\sin X_i
 = c\Delta\sin X_i+s(\cos X_{i+1}-\cos X_{i-1}), \tag{4}
```

where $`\Delta v_i=v_{i+1}-2v_i+v_{i-1}`$. This defines a smooth flow $\Phi_u$ on the whole gap torus. The lifted sum is preserved. The initial law is Haar probability on the subtorus of sum zero modulo $2\pi$, because deleting any one gap leaves independent uniform gaps, by changing coordinates from phases along a path.

At a cut $X_i=\pi\bmod 2\pi$, tangency imposes $`\cos(X_{i+1}-d)=\cos(X_{i-1}+d)`$, a union of two linear angle conditions. A tangency or two simultaneous cuts thus lie in a finite union of sets of codimension two on the initial-law torus. Sweeping these sets backwards for a bounded time gives null sets, by dimension and smoothness. A countable union handles all finite times. Outside this null set, every hit is transverse, isolated and changes $q$ by one in absolute value. A fixed time has zero probability of a hit. This proves the first inequality in (1) and allows open windows throughout.

## 3. Two coordinates forcing a hit

Write the central index as $0$ locally in each block. An average of lifted values of $X_0$ at specified times, reduced modulo $2\pi$ after averaging, defines an angle $f$. It is independent of the initial lift modulo $2\pi$. In each test the second angle is $g$. Both are smooth enough for the volume calculation below.

### 3.1 An explicit short-window test for positive $c$

Use $u=t+w/2$, $h=wc/1024$, $\delta=c^2h^2/1024=2^{-30}c^4w^2$. Put

```math
 \begin{split}
 f&=(X_0(u-h)+X_0(u)+X_0(u+h))/3,\\
 a&=X_1(u)-d,\qquad b_1=X_{-1}(u)+d,\qquad L(y)=y-\sin y,\\
 g&=L(a)+L(b_1).
 \end{split}
```

Denote angular distance by $\mathrm{dist}$. The open rectangle

```math
 \mathrm{dist}(f,\pi)<\delta,\qquad
 \mathrm{dist}(g,\pi)<1/8 \tag{5}
```

forces a central hit in $(t,t+w)$.

Indeed, suppose there is no hit. All three samples are in the same open interval between consecutive cuts, so each is within $3\delta$ of the same cut. Take it to be $\pi$. The speed is at most $D=2+2c\le3$, and the next three derivatives are bounded by $D^2,2D^3,6D^4$ by differentiating (4). The centered first and second differences give, at $u$,

```math
 |\dot X_0|\le 3\delta/h+9h^2<c^2/4096,\qquad
 |\ddot X_0|\le 12\delta/h^2+41h^2<c^2/64.
```

Consequently $`|\cos a-\cos b_1|<c^2/2048`$. Since $L$ is odd and $2$-Lipschitz, the second condition of (5) gives $`\mathrm{dist}(a+b_1,0)>(\pi-1/8)/2`$. Thus $`|\sin((a+b_1)/2)|>1/3`$ by the chord bound for sine. Factoring the cosine difference and applying the same chord bound gives

```math
 \mathrm{dist}(a,b_1) < 3\pi c^2/4096 < c^2/256 .
```

It follows that $`\mathrm{dist}(2L(a),\pi)<1/4`$. On $[-\pi,\pi]$, $L$ is increasing and odd. Comparing $L(2\pi/3)$ and $L(5\pi/6)$ to $(\pi\mp1/4)/2$, respectively, gives $`2\pi/3<|a|<5\pi/6`$ for the principal representative. In particular $`\cos a<-1/2`$ and $`|\sin a|>1/2`$.

At the same time (4) implies

```math
 \begin{aligned}
 F_1-F_{-1}
 &\ge -2-2s\cos X_0-2c\big(\sin(a+d)-\sin(b_1-d)\big)\\
 &\ge -2+2s-6\delta-4c^2\cos a-2c^3/256
 > (9/10)c^2 .
 \end{aligned}
```

Use $1-s=c^2/(1+s)$ and $`s>0.94`$. Now

```math
 \ddot X_0=-\sin a\,(F_1-F_{-1})+(\sin b_1-\sin a)F_{-1}
                   -2c\cos X_0\,\dot X_0 .
```

Its absolute value exceeds $(9/20-3/256-2/(3\cdot4096))c^2$, a contradiction. This argument allows a reversal of the gap velocity inside the window.

### 3.2 A uniform test near $c=0$

For the window $(t,t+8)$ reset the clock so its center is at time zero. Use

```math
 f=\tfrac18\int_{-4}^4 X_0(v)\,dv,\qquad
 g=J(X_2(0))+J(X_{-2}(0)).
```

Here $J$ is an odd degree-one circle map, flat at $\pi$ outside $`|y|<1/8`$ on principal representatives. On $|y|\le1/8$ take $J(y)=\pi(3z-z^3)/2$ with $z=8y$, and extend by the constants $\pm\pi$ to the ends, then by $J(y+2\pi)=J(y)+2\pi$. It is $C^1$.

There are absolute $`c_0,\rho>0`$ such that when $0\le c\le c_0$, the rectangle of radii $\rho,\rho$ about $(\pi,\pi)$ forces a hit on one of $-1,0,1$. Here is the compactness argument with the limiting obstruction checked explicitly.

If this failed there would be a sequence with $c\to0$, both angles tending to $\pi$ modulo $2\pi$, and no such hit. Extend each ring periodically to integer indices, using bounded initial representatives at the middle of the window. By the speed bound and diagonal subsequence extraction the lifts converge locally in space and uniformly in time on each finite set of sites. The integral equation gives (4) at $c=0$ in the limit. Each of the three middle tracks stays in some closed interval of length $2\pi$ between cuts, after taking subsequences. Its endpoints may touch cuts. The average condition forces $X_0$ identically a cut.

The limiting tracks are real analytic in time on the interior. For instance at any time the absolute Taylor coefficients of order $k$ of all sines and cosines are at most $2^k$. This follows inductively from (4) at $c=0$, $`\dot S_i=C_i F_i`$, $`\dot C_i=-S_i F_i`$ with $`S_i=\sin X_i`$, $`C_i=\cos X_i`$. The $k+1$ convolution terms cancel the divisor $k+1$. The uniform derivative bounds give convergence to the functions by Taylor's remainder estimate. Thus an identity $\cos A=\cos B$ along the interval implies one fixed branch $A=B$ or $A=-B$ modulo $2\pi$, by factoring and the identity principle.

Write $a=X_1$, $`a_-=X_{-1}`$, $y=X_2$, $\tilde y=X_{-2}$. Since $X_0$ is a cut, $\cos a=\cos a_-$ and

```math
 \dot a=1+\cos y,\qquad \dot a_-=-1-\cos\tilde y .
```

The branch $a=a_-$ would give $y=\tilde y=\pi$ modulo $2\pi$, contradicting $g=\pi$. Thus $a=-a_-$, giving $\cos y=\cos\tilde y$. The branch $y=-\tilde y$ also gives $g=0$ by oddness. Hence $y=\tilde y$ modulo $2\pi$, with $|y(0)|\le1/8$ on a suitable lift. Comparing the two equations for these equal angles gives

```math
 |\dot y|\le 1-|\cos a|.
```

Indeed $`\dot y=\cos X_3-\cos a=\cos a-\cos X_{-3}`$. Since $a$ is nondecreasing and ranges over at most $2\pi$, for any $r\in[-4,4]$ we have

```math
 |(y+\sin y)(r)-(y+\sin y)(0)|
 \le\int_{-4}^4(1-|\cos a|)\dot a\,dv\le 2\pi-4.
```

Reaching $|y|=\pi/2$ would cost at least $`\pi/2+1-1/4>2\pi-4`$. Hence $\dot a\ge1$ throughout, impossible in an eight-unit interval of range at most $2\pi$. This proves the claim, uniformly in ring size. For $c\ge c_0$ use §3.1 with $w=1$ in the first unit of the longer window. Its rectangle has a uniform positive minimum size there.

## 4. Growth of the gap flow

All operator norms below are for the full gap variables, before imposing the sum constraint. Let $P(u)=D\Phi_u$ and $\lambda=2-c^2/9216$. We prove

```math
 \|P(u)\|_{2\to2}\le
 \min\left\{e^{(2+2c^4)u},\ 12\sqrt{1+u}\,e^{\lambda u}\right\}
 \qquad(u\ge0). \tag{6}
```

### 4.1 Quadratic estimate

Write $`(Dv)_i=v_{i+1}-v_{i-1}`$ in this subsection. For a real perturbation $z$, summation by parts and Cauchy–Schwarz give

```math
 \langle z,DF\,z\rangle
 \le \|z\|_2\left(c^2\|\Delta z\|_2^2+s^2\|Dz\|_2^2\right)^{1/2}.
```

Indeed the coefficient paired with $z_i$ is $`c\cos X_i\,\Delta z_i+s\sin X_i\,Dz_i`$. By the discrete Fourier basis the growth rate is bounded by

```math
 2\max_{-1\le r\le1}\sqrt{c^2(1-r)^2+s^2(1-r^2)}
 \le 2\sqrt{1+c^4/(1-2c^2)}\le 2+2c^4 .
```

This gives the first bound in (6).

At $c=0$ the growth $e^{2u}$ in this operator estimate is attained even on the sum-zero tangent space. For $4\mid N$ take the stationary gaps $X_i=(-1)^i\pi/2$. The Jacobian has zero diagonal and entries $(-1)^i$ in both directions on edge $(i,i+1)$ of the gap lattice. The repeated pattern $(1,1,-1,-1)$, starting at $i=0$, is a sum-zero eigenvector of eigenvalue two. This checks a limitation of uniform derivative estimates at the endpoint. The equilibrium itself has zero initial probability.

### 4.2 Gain in the column norm

For the variational equation $`\dot z=DF\,z`$ put

```math
 A_i=c\cos X_i-s\sin X_i,\quad B_i=c\cos X_i+s\sin X_i,\quad
 E_i=-2c\cos X_i.
```

Column $i$ sends $A_i$ to $i-1$, $B_i$ to $i+1$, and $E_i$ to $i$. The deficit

```math
 \sigma_i=2-E_i-|A_i|-|B_i|\ge(\cos X_i+c)^2 \tag{7}
```

follows from $`|A_i|+|B_i|=2\max(c|\cos X_i|,s|\sin X_i|)`$. In the second branch the deficit is $`(\cos X_i+c)^2+(|\sin X_i|-s)^2`$. In the first branch, for nonnegative cosine use $2\ge(1+c)^2$, and for negative cosine use $2-4c\ge(1-c)^2$.

Set $`w_i=e^{-2u}|z_i|`$, $`W=\sum_i w_i`$. Let $\ell_i$ be $`\sigma_iw_i`$ plus the two nonnegative losses on incoming terms at site $i$. For a term $M z_j$ the loss is $`|M|w_j-e^{-2u}\mathrm{sign}(z_i) M z_j`$, taking $\mathrm{sign}(0)=0$. Almost everywhere,

```math
 \begin{split}
 W'&=-\sum_i\ell_i,\\
 w_i'&\ge -(8/3)w_i+|A_{i+1}|w_{i+1}+|B_{i-1}|w_{i-1}-\ell_i .
 \end{split} \tag{8}
```

These follow by differentiating absolute values, using $E_i\ge-2/3$. In particular the rate $2$ is already valid in the column norm. To gain strictly for $`c>0`$ we use the motion of the gaps themselves.

Take $\varepsilon=1/4096$. For each $i$ we claim

```math
 M_i:=\int_0^{3/4}(\ell_{i-1}+\ell_i+\ell_{i+1})\,du
 \ \ge\ \varepsilon c^2 w_i(0). \tag{9}
```

Suppose otherwise, scaling to $w_i(0)=1$. Then $`c>0`$. Call a site good at an instant if $|\cos X_j+c|\le c/4$. At a good site $|\cos X_j|\le5/12$, $`|\sin X_j|>9/10`$, and $`A_j,B_j`$ have opposite signs, both of magnitude $`>7/10`$, with $B_j$ of the sign of $\sin X_j$.

From (8), $`w_i(u)\ge e^{-8u/3}-M_i>1/9`$ on $[0,3/4]$, using $`e^2<8`$. By (7) the bad time of $i$ has length at most $144\varepsilon$. For $1/4\le u\le3/4$, integrating the input from $i$ to either neighbor gives

```math
 w_{i\pm1}(u)\ge
 (7/10)e^{-8u/3}(u-144\varepsilon)-(1+7u/10)M_i>1/20 .
```

For the last inequality use $u e^{-8u/3}\ge3/32$ on this interval (the minimum is at an endpoint) and $(u-144\varepsilon)/u\ge1-576\varepsilon$.

Thus on $I=[1/4,3/4]$ all three weights are at least $1/20$. The integral of $`\sum_{j=i-1}^{i+1}(\cos X_j+c)^2`$ there is at most $20\varepsilon c^2$. The time with some site bad has length at most $320\varepsilon$. When all are good but neighboring sines have the same sign, the two opposite directed entries on that edge have different signs. At least one incurs a loss $\ge 2(7/10)/20$ in (8), since both weights are positive. These times have length at most $2\varepsilon$ by $c^2\le1/9$. Outside an exceptional set of length $`B\le322\varepsilon<0.08`$, all three sites are good with alternating sine signs.

On that regular set, (4) gives

```math
 \frac{d}{du}\cos X_i
 =-\sin X_i\{s(\cos X_{i+1}-\cos X_{i-1})+
 c(\sin X_{i+1}+\sin X_{i-1}-2\sin X_i)\}
 \ge (27/10)c.
```

Here $`(9/10)(4\cdot9/10-1/2)>27/10`$. Clip $\cos X_i+c$ to $[-c/4,c/4]$. Its derivative on the regular set is unchanged almost everywhere (the boundary level sets with nonzero derivative have measure zero). On the exceptional set its total variation there, meaning the integral of the absolute derivative, is at most

```math
 4c B+\sqrt{40B\varepsilon}\,c
```

by bounding $|F_i|$ by $`4c+|\cos X_{i+1}+c|+|\cos X_{i-1}+c|`$ and using Cauchy–Schwarz. The net increase on $I$ therefore exceeds $c/2$, since

```math
 (27/10)(1/2-0.08)-4\cdot0.08-\sqrt{40\cdot0.08\,\varepsilon}>1/2.
```

This contradicts the clipping range and proves (9).

Summation counts every loss three times. Hence $W(3/4)\le(1-\varepsilon c^2/3)W(0)$. Restarting on successive intervals and using monotonicity on the remainder gives

```math
 \|P(u)\|_{1\to1}\le 2e^{(2-4\varepsilon c^2/9)u}=2e^{\lambda u}.
```

### 4.3 Conversion to the Euclidean norm

Each row of $DF$ has absolute sum at most $3$, with range one. In the iterated integral series for $P(u)$ the row mass at cyclic distances greater than $r=\lceil16(1+u)\rceil$ is at most $`\sum_{j>r}(3u)^j/j!<1`$, using $j!\ge(j/e)^j$ and $`3e/16<3/5`$. At nearer sites each entry is bounded by the column estimate. Hence the maximum absolute row sum is at most $71(1+u)e^{\lambda u}$. The Euclidean operator norm is at most the geometric mean of the maximum row and column sums, by weighted Cauchy–Schwarz. This proves (6).

## 5. Counting blocks by a volume identity

### 5.1 Restricting to a torus of independent coordinates

For any chosen $k$ blocks use the same test in each, with $r=1$ if $g$ uses sites $\pm1$ and $r=2$ if it uses $\pm2$. In a block use $`X_0(0),X_r(0)`$ as two free initial angles $`x_j,y_j`$, now with $j$ numbering the blocks and time zero the original initial time. Compensate both changes at site $3-r$, preserving the sum in that block. Fix the remaining sites and the block sums. On these leaves the conditional law is uniform on $\mathbb T^{2k}$, by Haar invariance under the indicated translations (equivalently use the block sum in place of the compensating angle). The linear inclusion on tangent vectors has norm $\sqrt3$, since each pair $(a,b)$ contributes $(a,b,-a-b)$ at disjoint sites.

Let $`G=(f_1,g_1,\ldots,f_k,g_k)`$ map this torus to the test angles. It is homotopic to the identity. In fact, lifting a free initial angle by $2\pi$ adds exactly the same multiple at that site at all times, together with the opposite multiple at the compensating site, by periodicity of (4). The latter site enters neither output angle as a direct coordinate. The maps $L,J$ have degree one. Thus a lift of $G$ is the identity plus a periodic function, giving the straight-line homotopy.

For §3.1, at all sample times $u\in[t,t+1]$, (6) gives
$`\|P(u)\|_{2\to2}\le128 R_c(t)^{-1/2}`$ since $`12\sqrt2 e^2<128`$ and $`e^{2+2/81}<128`$. The vector of $f_j$ averages coordinate restrictions, and the vector of $g_j$ has additional operator factor at most $2\sqrt2$ by disjointness of the pairs and $|L'|\le2$. Thus

```math
 \|DG\|_{2\to2}\le 1024 R_c(t)^{-1/2}. \tag{10}
```

The same argument for §3.2 gives an absolute constant instead of $1024$, since the time offset is at most eight and $J'$ is bounded. Neither estimate depends on $k$ or the choice of leaf.

### 5.2 Positive volume and the probability of no hits

On the target two-torus choose a nonnegative $C^1$ function $\beta$ of Haar mean one, zero off the test rectangle and on its boundary. On each arc of radius $a$ use the function $(1-(v/a)^2)^2$ in the centered coordinate $v$, zero outside, normalized to mean one. Its integral before normalization is $16a/15$ in angular length. The product for (5) satisfies

```math
 B_*:=\|\beta\|_\infty\le (2\pi)^2\,8/\delta < 512/\delta .
```

In §3.2 take the radii smaller than $\pi$ if necessary. There $`B_*`$ is bounded by an absolute constant for the chosen tests.

The following calculation is what permits use of all $k$ blocks at once. On the leaf put

```math
 \omega=\sum_{j=1}^k dx_j\wedge dy_j,\qquad
 \Omega=G^*\left(\sum_{j=1}^k\beta(f_j,g_j)\,df_j\wedge dg_j\right).
```

Inside the pullback the variables denote target coordinates. If $`0\le p<1`$ and

```math
 p B_*\,\sup\|DG\|_{2\to2}^2<1, \tag{11}
```

the top form $(\omega-p\Omega)^k/k!$ is a positive density against the ordinary oriented coordinate volume. To see this, the skew matrix of $\omega$ is block diagonal with orthogonal two-by-two blocks. That of $\Omega$ has norm at most $`B_*\|DG\|^2`$ by the pullback matrix formula. Along the segment from $\omega$ to $\omega-p\Omega$ no kernel can occur by (11). A nondegenerate alternating form has nonzero top power, as seen by splitting off pairs of vectors with nonzero pairing and taking their skew-orthogonal complements. The sign thus stays positive. At a point where every block fails the hit test, $\Omega=0$ and the density equals one.

The normalized integral is exactly

```math
 \frac1{(2\pi)^{2k}}\int_{\mathbb T^{2k}}\frac{(\omega-p\Omega)^k}{k!}
 = (1-p)^k . \tag{12}
```

Indeed the target two-form is closed, each term depending only on its own two angles. Under the straight-line homotopy from $G$ to the identity the expression integrated in (12) is the restriction of a closed $2k$-form on the torus times the homotopy interval. To construct it, pull the target form back by the full homotopy and use the same wedge polynomial with $\omega$ pulled back by projection. Stokes' theorem gives equality of the end integrals. For the identity the density is the product of $`1-p\beta(x_j,y_j)`$ and the integral factors. For $C^1$ maps one can first smooth their periodic displacements in $C^1$ and pass to the limit in the integrals. This proves (12) without an assumption on multiplicities or on signs of the individual Jacobian minors.

For the short test, (10) and the bound on $`B_*`$ give (11) with the stated $p=2^{-60}c^4w^2 R_c(t)$, with product at most $1/2$. For the longer test we can likewise choose $p=bR_c(t)$ with a sufficiently small absolute $`b>0`$. Positivity and (12) bound the probability of no hits in the selected blocks by $(1-p)^k$, first conditionally and then unconditionally.

For all $k$ successes, the integral of $\Omega^k/k!$ with the same normalization is one by the same homotopy (or comparing the leading coefficients in (12)). Its density is zero unless all tests are in their rectangles, and its absolute value is at most $`(B_*\sup\|DG\|^2)^k`$ by the determinant formula for pulling back a volume form. This gives probability at least $p^k$. Finally, select each of the $m$ blocks independently with probability $1-z$, independently of the dynamics. The chance no selected block succeeds is $\mathbb E z^H$, at most $(1-p+pz)^m$ by averaging the failure bound. This proves (1)–(2).

### 5.3 Sharpness of the geometric step

For clarity, consider **any** $C^1$ map $G:\mathbb T^{2k}\to\mathbb T^{2k}$ homotopic to the identity with $`\sup\|DG\|\le L_0`$, $L_0\ge1$, in Euclidean operator norm. Take an open rectangle $A$ of normalized area $a$ in the two-torus, with each side of length strictly between zero and $2\pi$. Count an occurrence when an output pair belongs to $A$. For a uniform input,
```math
\Pr(\text{no occurrence})\le(1-a/L_0^2)^k,\qquad
\Pr(\text{all occur})\ge(a/L_0^2)^k . \tag{13}
```
Indeed the proof in §5.2 works with any nonnegative smooth mean-one density supported inside $A$. Approximate the indicator of $A$ from below by smooth cutoffs bounded by one whose integrals tend to $a$, then normalize the cutoffs. Their suprema tend to $1/a$, so we may take $p\uparrow a/L_0^2$ in the bounds.

Both constants are sharp, even for diffeomorphisms. For each of the two coordinate arcs of $A$ of normalized length strictly between zero and one, choose an orientation-preserving circle diffeomorphism whose **inverse** has derivative $1/L_0$ on that arc and at least $1/L_0$ everywhere. Construct the inverse by integrating $1/L_0$ plus a nonnegative smooth bump supported in the complementary open arc, normalized so the derivative has mean one. Taking the product of these maps over the $k$ pairs gives independent occurrences of probability exactly $a/L_0^2$. Thus the square of the derivative bound is necessary for (13) under these hypotheses. This example is about the geometric estimate alone. It does not show sharpness of (6), the crossing test, or the winding-time exponent.

## 6. Asymptotics, tail scope and checks

For absolute $`C>0`$ we have $R_c(t)\ge C e^{-4t}$ uniformly. Indeed for $c^4t\le1$ use the first term. Otherwise $`c^2t>\sqrt t`$ and the second term divided by $e^{-4t}$ is at least $\exp(\sqrt t/4608)/(1+t)$, with positive infimum. Let

```math
 A_N=\frac{\log N-\log(1+\log N)}{\gamma_c},\qquad
 B_N=\tfrac14\log N .
```

For $0\le y\le A_N$, $`N R_c(A_N-y)\ge e^{\gamma_c y}`$ by the second term and $1+A_N\le1+\log N$. Also $`N R_c(B_N-y)\ge C e^{4y}`$ for $0\le y\le B_N$. Since $m\ge N/9$ and $`\gamma_c>3`$, the eight-unit version of (1) gives for either center $a_N$ and $0\le y\le a_N$

```math
 \Pr(T_N\le a_N-y)\le\exp(-C_1 e^{3y})
```

with an absolute $`C_1>0`$. Integrating bounds $`\mathbb E(a_N-T_N)_+`$ uniformly, proving (3) including the infinite-mean case. For instance, for any fixed $`0<\eta<1`$ the first $\lfloor(1-\eta)\log N/(8\gamma_c)\rfloor$ successive disjoint eight-unit windows all contain hits with probability tending to one, by (1) and a union bound.

**Shrinking gaps between jumps.** At fixed $`c>0`$, let $U=(1-\eta)\log N/\gamma_c$ and $w_N=2^{34}c^{-2}N^{-\eta/2}\log N$. With probability tending to one, every interval of length $2w_N$ contained in $[0,U]$ contains a winding change in its interior. Indeed eventually $w_N\le1$. Apply (1) to each full grid cell of width $w_N$ starting at a nonnegative integer multiple of $w_N$ and ending by $U$. For every such cell,
```math
mp\ \ge\ \frac{2^8}{9}\frac{(\log N)^2}{1+U}\ \ge\ 14\log N
```
for large $N$, using $m\ge N/9$ and $R_c(t)\ge N^{\eta-1}/(1+U)$ there. There are fewer than $N$ cells eventually. A union bound suffices, since each interval in question contains an open full cell. This bounds the longest silent interval on the stated horizon without treating the horizon as the last jump.

For fixed positive $c$ the single-block estimate in §3.1 and §5 also bounds the infinite-chain one-edge probability in the proposal. Couple growing rings and an independent uniform gap chain on $\mathbb Z$ to agree on increasing centered intervals at time zero, possible by deleting one edge. The bounded, globally Lipschitz equation (4) on bounded lifts has a unique solution by successive approximations. Local trajectories on any fixed time interval converge by the iterated integral bound: with initial discrepancy at most $2\pi$ outside distance $R$, the central error through time $u$ is at most $2\pi\sum_{j\ge R}(3u)^j/j!$. A hit in a closed window is a closed condition under uniform convergence of that track. Thus the infinite-chain probability of a hit in $[t,t+1]$ is at least $2^{-60}c^4 R_c(t)$ by the upper limit of the ring probabilities. In particular the upper limit of its negative log divided by $t$ is at most $\gamma_c$, improving the rate bound $6(1+c)$ in the [supporting note, §5](https://github.com/DelicateNorman/last-phase-slip/blob/dfbc826f3c32b02ff2a65335d6fcee59cca1160a/proof.md#5-a-local-test-up-to-a-linear-time-horizon). No existence of a rate is assumed here.

At times of order $N$ and later, the explicit guarantee $1-(1-p)^m$ at fixed lag is already exponentially small. A larger late-time lower bound or a different mechanism would be needed to resolve the superlinear question.

### Verification

The accompanying standard-library Python verifier checks the numerical margins in the proof using rational bounds, verifies the basic trigonometric polynomial identities algebraically, and tests the signed volume calculation on coupled finite-dimensional examples with exact arithmetic. It includes rejection controls. The continuous-time reasoning, compactness argument giving $b$, homotopy and unbounded-size argument are analytic proofs above. The verifier checks parts of the proof and does not formalize those arguments.
