# What a wavelength sample can miss in PC-12906

**Partial Result**  
Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and notation

Let $\Omega\subset\mathbb R^s$, $s\ge2$, be bounded, connected and Lipschitz with the one-sided flatness in Zhu–Zhuge (ZZ), Definition 1.1. Locally at each boundary point the interior is above a Lipschitz graph $\varphi$ with $\varphi(0)=0$ and $\varphi(x')\ge-|x'|\omega(|x'|)$ in suitable coordinates, with uniform chart data and $\omega(r)\downarrow0$ as $r\downarrow0$. This includes bounded $C^1$ domains (in particular the stadium) and convex domains. Call this the ZZ class. Constants in $\lesssim$ may depend on the domain and dimension. Lengths are in fixed units.

Take a real Dirichlet eigenfunction of frequency $k$ normalized to have mean square one. In units $1/k$ put
$$
D=k\Omega,\quad V=|D|,\quad f(y)=u(y/k),\quad U=|f|,\quad G=|\nabla f|,\quad Z=D\cap\{f=0\}.
$$
Then $\Delta f+f=0$, $\int_D f^2=V$, and with $P,E$ denoting uniform spatial probability and expectation in $D$,
$$
\nu(A)=V^{-1}\mathcal H^{s-1}(Z\cap A),\qquad \nu(D)=\sigma.
$$
In original coordinates write $\lambda_j$ for the pullback of $\nu$ to $\overline\Omega$, and $m=dx/|\Omega|$. The wall is always excluded. Use arbitrary finite mode samples with minimum frequency $k_*\to\infty$, averaging with multiplicity, denoted by brackets. Thus the deterministic implications apply directly to the question's moving windows.

* **A. Unconditional geometry in the moving windows (§3).** For ergodic billiards in the ZZ class with the piecewise smooth billiard hypotheses there, the weak distance of $\lambda_j$ from the set of measures $w\,m$ with $c\le w\le C$ tends to zero in window probability. No wall mass or singular spatial component survives for typical modes. This does not identify the density.
* **B. Two-sided defect theorem (§§4–5).** In any pooled wavelength limit $\mu$ the gap between the limiting mean of $\sigma$ and the nodal intensity seen on nonzero limiting fields is between $c\mu(\{0\})$ and $C\mu(\{0\})$. Here $0$ denotes the identically zero field. The missing-mass obstruction to this transfer is detected by a scalar small-value test. A pooled Gaussian random wave limit implies concentration even without assuming convergence separately for most modes.
* **C. One-point criterion and rates (§§6–7).** Under just
$$
\lim_{a\downarrow0}\limsup\langle P(U\le a)\rangle=0, \tag{AC}
$$
concentration is equivalent to an iterated test on the spatial histogram of $(U,G)$. A scalar bound $\limsup\langle P(U\le t)\rangle\le A t$ for small fixed $t$ permits a single test $P(U<hG)/(2h)$. In particular the mean absolute error from the target is $O_\Omega((d+k_*^{-1})^{1/4})$ for small mean discrepancy $d$ in two scalar distribution functions defined below. This estimate requires no correlations between distinct spatial points. With two signs in place of the gradient we obtain (15b), of order $q^{2/5}(1+|\log q|)^{1/5}$ in a different discrepancy $q$. Under (AC) the normalized sign test recovers the nodal volume at any shrinking separation in wavelength units.

* **D. Shrinking bands (§8).** Using an additional harmonic doubling theorem of Wang, (AC) alone gives $\langle|\sigma-Q_h|\rangle\to0$ for every $h\to0$ with $k_*h\to\infty$, where $Q_h=P(U<hG)/(2h)$.

The target is $\rho_s=\Gamma((s+1)/2)/(\sqrt{s\pi}\,\Gamma(s/2))$. No Gaussian hypothesis or small-value bound is deduced here from ray chaos.

## 2. Local bounds

By [ZZ, Theorem 1.2](https://arxiv.org/pdf/2303.02046) with identity coefficients, $\sigma\le C$. A global bound alone would allow exceptional regions to carry finite normalized mass. Here is the local form we need.

Suppose $z\in\overline D$, $0<r<c_0 k$, and some $a\in D\cap B(z,2r)$ satisfies
$$
|f(a)|\ge b,\qquad \mathcal M(f^2{\bf1}_D)(a)\le L^2,\qquad 0<b\le L,
$$
where $\mathcal M$ is the centered Hardy–Littlewood maximal operator with zero extension. Then
$$
\mathcal H^{s-1}(Z\cap B(z,5r))\lesssim r^{s-1}(1+r+\log(L/b)). \tag{1}
$$
The same holds if the pointwise hypotheses are replaced by
$$
\int_{D\cap B(z,r)} f^2\ge b^2 r^s,\qquad
\int_{D\cap B(z,C_0r)} f^2\le L^2 r^s
\tag{2}
$$
for a sufficiently large fixed $C_0$.

Lift to $H(y,t)=e^t f(y)$ on $D\times\mathbb R$. It is harmonic with zero lateral trace. Its square extended by zero is subharmonic by testing with $H$ times a nonnegative test function. The lifted zero set is $Z\times\mathbb R$, with product surface measure by rectifiability. Indeed real analyticity gives smooth regular sheets and singular zeros have dimension at most $s-2$. To see the latter, stratify by finite order $q\ge2$ of the first nonzero Taylor term. That term is harmonic and its order $q-1$ derivatives span at least two independent linear forms, since otherwise it would be a power of one linear form, which cannot be harmonic in degree at least two. The implicit function theorem on these derivatives gives the assertion by a countable cover.

Write $J(p,R)=\int_{B(p,R)\cap(D\times\mathbb R)} H^2$ and $N(p,R)=\log(J(p,2R)/J(p,R))$. For centers within a fixed multiple of $r$ of $(z,0)$ and $R\asymp r$ with $B(p,R)$ containing $B((z,0),4r)$, the numerator is at most $C e^{Cr} L^2 r^{s+1}$ by spatial integration. The denominator is at least $c b^2 r^{s+1}$ by the submean inequality at $(a,0)$ on a ball of radius $r$, or by integrating (2) for $0<t<r$. Thus $N\lesssim 1+r+\log(L/b)$.

If $\operatorname{dist}(z,\partial D)>100r$, use the interior harmonic estimate [Logunov–Malinnikova–Nadirashvili–Nazarov (LMNN), Lemma 6 and (3)](https://arxiv.org/pdf/2104.09012) on the lifted ball of radius $10r$ at $(z,0)$ with $N((z,0),40r)$. Otherwise take a standard boundary cuboid $Q$ in the lift centered at a nearest wall point at height zero, of side $256r$ as in [ZZ, §§4.2–4.3, Theorem 6.3 and Lemma 6.4](https://arxiv.org/pdf/2303.02046). It contains $B((z,0),6r)$ and has diameter $\ell\asymp r$. Scale lengths back by $1/k$ so chart and size hypotheses hold by choice of $c_0$. The estimate with analytic coefficients is $C r^s(1+\sup N(p,R))$, with $p\in Q\cap\overline{D\times\mathbb R}$ and $\ell/2\le R\le\ell$. To bound each such $N$, double its radius twice. By ZZ Remark 3.5 this costs at most a fixed factor on $N+1$. The ball of radius $4R\ge 2\ell$ contains $B((z,0),4r)$ since $p$ is within $\ell/2+100r$ of $(z,0)$. The integral estimates above apply with constants fixed by the chart shape. In both cases divide by the length of $(-r,r)$ to obtain (1).

**Lower bound.** There are dimensional $R_0>2$ and $c>0$ such that every $B(z,R_0)\subset D$ contains at least $c$ unnormalized nodal area. A ball of radius $R_0/2$ with first Dirichlet eigenvalue below one must contain a zero. Otherwise positivity after a sign choice gives $\int |\nabla v|^2-\int v^2=\int f^2|\nabla(v/f)|^2\ge0$ for compactly supported tests, a contradiction. Apply [Logunov, Theorem 1.2](https://arxiv.org/pdf/1605.02589) to the lift on the unit ball at that zero. Divide by the upper bound two on the vertical length. Packing gives $\mathcal H^{s-1}(Z\cap B(z,r))\ge c' r^s$ for $B(z,r)\subset D$ and $r\ge 4R_0$.

## 3. An unconditional conclusion in the card's windows

Assume here the piecewise smooth setting and regular-ray hypotheses of [Dyatlov–Zworski, Appendix A, in particular Lemma A.1](https://arxiv.org/pdf/1204.0284). We use that for each finite time almost all rays in an energy annulus about one have only regular transverse reflections, avoiding the singular boundary, with the interior microlocal propagator and Egorov theorem there. Assume the unit billiard flow is ergodic for normalized Liouville measure. Take a fixed real **orthonormal** Dirichlet basis before rescaling amplitudes. Write $I=[K-W,K+W]$, $\log K=o(W)$, $W=o(K)$, including $W=\sqrt{K/\ell_0}$ for fixed $\ell_0>0$.

Here are details of the window quantum ergodicity argument. A cumulative density-one assertion alone would not justify the conclusion. The number of modes is
$$
n_I\sim (2\pi)^{-s}|\Omega|\,|\{\xi:|\xi|\in I\}|.
$$
Indeed ordinary Dirichlet–Neumann cube bracketing gives cumulative remainder $O(K^{s-1}\log K)$ for Lipschitz domains. To recall the argument, subdivide a containing cube dyadically, retaining interior cubes immediately and refining boundary cubes to side comparable with $1/K$. At side $a$ there are $O(a^{1-s})$ new cubes by the Lipschitz collar bound. On each full cube either lattice count has error $O((Ka)^{s-1})$ by covering the spherical shell and coordinate faces by unit cubes. Omit final boundary cubes for the lower estimate and include them in an outer union with Neumann cuts for the upper estimate, using zero extension of Dirichlet functions. They contribute $O(K^{s-1})$. The construction works with either endpoint convention.

For completeness the mean interior semiclassical measure in this window is normalized Liouville measure. We give the localization argument so that a sharp global boundary remainder is unnecessary. Take $h=1/K$, $\chi$ real smooth compactly supported in $\Omega$, $T_{hv}w(x)=w(x+hv)$ for fixed $v$, and test with $B_h=\chi T_{hv}\chi$. For normalized basis vectors $e_j$ extend by zero, and set $b_j=(B_he_j,e_j)$ with the inner product linear in the first slot. Then $|b_j|\le\|\chi e_j\|^2$. Smooth the even spectral measure
$\frac12\sum b_j(\delta_{k_j}+\delta_{-k_j})$
by a nonnegative even unit-mass Schwartz kernel $\psi$ positive near zero with Fourier support in a sufficiently short time interval (square a band-limited real Schwartz function). By finite propagation for the cosine wave kernel between interior cutoffs, the smoothed trace is exactly the free expression
$$
\frac1{2(2\pi)^s}\int\chi(x)\chi(x+hv)\,dx
\int e^{ihv\cdot\xi}[\psi(t-|\xi|)+\psi(t+|\xi|)]\,d\xi.
$$
Here the first integral multiplies the second. For $v=0$ positivity bounds every unit cluster of the dominating weights by $C(1+|t|)^{s-1}$, using finitely many translates if necessary. Replacing the smoothed interval by its indicator therefore costs $O(K^{s-1})$ on either side, by summing rapidly decreasing tails in unit strips from the endpoints. Double the positive-interval trace and divide by $n_I$. This yields $m(\chi^2)\int_{S^{s-1}} e^{iv\cdot\theta}\,d\theta$ with probability surface measure. These tests determine the interior limit by polarization and Fourier inversion, or by the symbol of a translation after momentum cutoff. Momentum tails are tight since $\|h\nabla e_j\|_2=k_j/K$ is bounded, also after fixed spatial cutoffs. The limit has full mass.

Any subfamilies of relative proportion bounded below have subsequential averaged interior measures dominated by a constant times this Liouville probability, by positivity (equivalently use positive semiclassical quantization). There is no boundary escape by the same domination on spatial collars using the full mass just proved. Interior ellipticity puts the measures on unit energy. Each such measure is flow invariant. Indeed for a compact symbol supported where the Lemma A.1 hypotheses hold for the time under consideration, with endpoints interior, conjugate by the Schrödinger propagator as in the cited Lemma A.1. An interior output cutoff equal to one near the transported support suffices. The omitted term is negligible in operator norm by the propagator parametrix, or by applying the cutoff Egorov identity to the squared norm of the omitted part. Unitarity handles the identity term and the interior cutoff $2\chi-\chi^2$ term cancels its principal symbol. Diagonal matrix elements are unchanged under full conjugation. Exhaust the regular region for each fixed time by such tests, since the complement is Liouville null including endpoints on the wall. Ergodicity now makes every dominated invariant probability the Liouville probability. Selecting a positive fraction on which one fixed real observable deviates to the same side would contradict this conclusion. In particular $|u_j|^2 m\to m$ weakly in window probability, by a countable determining family and compactness.

Consider any sequence with this spatial convergence. At every fixed small radius $r$ in original coordinates the lower and upper mass bounds (2) hold at wavelength radius $k_j r$ with fixed constants uniformly for $z/k_j\in\overline\Omega$ once $j$ is large. Use finite nets at scale $r/4$, the domain volume density bound, and convergence on balls, whose relative boundaries have zero $m$-measure. Equations (1)–(2) then bound $\lambda_j(B(x,r))\le C r^s$ eventually, uniformly in $x$, while §2 gives the reverse bound for balls compactly contained in the interior. Use open balls for the upper bound on weak limits and smaller closed balls for the lower bound. A covering of the wall by $O(r^{1-s})$ balls shows it has zero limiting mass, with limiting collar mass $O(r)$. Differentiation of measures gives $c\le d\lambda/dm\le C$. The global bound makes the measures weakly precompact. If conclusion A failed one could pick modes staying away from that closed set while their spatial masses converge to $m$, a contradiction.

## 4. A covering estimate for rare regions

For $0<b\le1\le L$ let
$$
S=\{a\in D: U(a)\ge b,\ \mathcal M(f^2{\bf1}_D)(a)\le L^2\},\quad
p=P(D\setminus S)\le P(U<b)+C_s L^{-2},\quad T=1+\log(L/b).
$$
The probability bound is the weak $(1,1)$ maximal inequality. Use distance $d_S$ to this set, infinite for the empty set. For $1\le R<c_0 k/4$,
$$
\nu\{d_S\ge R\}\lesssim (1+T/R)p. \tag{3}
$$
If anywhere in $D$ the distance exceeds $c_0 k/2$, an empty-of-$S$ ball of radius $c_0k/4$ meets $D$ in a fixed positive fraction of $V$, by uniform Lipschitz volume density. Then use the global upper bound. Otherwise put a ball of radius $d_S(z)$ at each point in question. Take a disjoint subfamily whose fivefold enlargements cover by the $5r$ lemma. Each original open ball avoids $S$, has volume in $D$ at least $c\,d_S(z)^s$, and has an anchor in twice the ball. Sum (1) on the enlargements to get (3). This use of the distance as a variable radius avoids needing a logarithmic moment at small values.

Two consequences for later use are
$$
\nu\{\operatorname{dist}(\cdot,\partial D)<B\}
 \lesssim p+T(p+B/k)\quad(1\le B\text{ fixed}), \tag{4}
$$
and, with any fixed $B$ and $R\ge 2B+2$,
$$
V^{-1}\mathcal H^{s-1}(Z\cap B(x,B))
 \le C R^{s-1}(R+T)/V \quad\text{if } d_S(x)\le R,\quad 2R<c_0 k. \tag{5}
$$
For (4) use (3) at radius one and disjoint unit balls with centers in the remaining collar, then (1) and the enlarged collar's volume. Formula (5) follows directly from (1). More generally on the complement of $\{d_S\ge1\}$, any subset covered in this way costs at most $CT$ times the normalized volume of its unit neighborhood in $D$.

## 5. Exactly when wavelength sampling recovers the mean

Sample a mode and then $x$ uniformly in $D$. Consider the translated function $f(x+\cdot)$ on each fixed ball, ignoring centers too close to the boundary to define it. Equivalently cut off $f$ smoothly within a distance two of the wall, keeping it unchanged farther inside, and extend by zero. The choice is immaterial since every fixed-width collar has probability $O(1/k_*)$. These pooled laws are tight for smooth convergence on compact sets. Indeed the expected local squared $L^2$ norm on any fixed ball is bounded by its volume by Fubini, and interior elliptic estimates on larger balls bound all derivatives off the negligible collar. Compact embeddings and a diagonal argument give tightness. Any limit $\mu$ is supported on entire unit-frequency solutions and is translation invariant, since translating the sampling domain by a fixed vector changes a bounded average by $O(1/k_*)$. This is the local-limit viewpoint of [Ingremeau](https://arxiv.org/pdf/1712.03431), here applied to pooled windows.

Pass to a subsequence with such a limit and with $\langle\sigma\rangle\to m_0$. Fix a nonnegative smooth weight $\eta$ of integral one, supported in $B(0,B)$ and bounded below by a positive constant on $B(0,R_0)$, with $B>R_0$. For an entire nonzero solution $F$ set
$$
Y(F)=\int_{\{F=0\}}\eta\,d\mathcal H^{s-1}, \qquad Y(0)=0.
$$
Translation invariance makes $\int Y\,d\mu$ the intensity on nonzero fields, with no renormalization of their probability. Finiteness follows below. Put $\alpha=\mu(\{0\})$. We claim
$$
c\alpha\le m_0-\int Y\,d\mu\le C\alpha. \tag{6}
$$

**Continuity away from the zero function.** For solutions converging smoothly on a neighborhood of the weight support to a nonzero solution on a connected ball, weighted area is continuous. Indeed the harmonic lift has uniformly bounded doubling on balls centered on that compact set at a sufficiently small fixed radius, by compactness and positive limiting integrals. Interior monotonicity [LMNN (4)](https://arxiv.org/pdf/2104.09012) gives the same bound at every smaller radius. Lemma 6 there and division by the vertical length give a uniform $C r^{s-1}$ local area bound. Cover the compact singular set on the support by finitely many small open balls with arbitrarily small sum of $r^{s-1}$ using §2. Away from these balls, the implicit function theorem, partitions of unity and smooth convergence give convergence of the integrals. Equivalently use a continuous cutoff vanishing near the singular set, with the discarded part controlled by the ball bounds. This argument also applies to a continuous bounded weight depending continuously on the value and gradient.

For a mode let $Y_x$ be the translated weighted area, defined as zero for centers within $B+2$ of the wall. Fubini gives $E Y_x\le\sigma$, and the loss is bounded by the nodal mass within $2B+2$ of the wall. On retained centers $Y_x\ge c$ by §2. Multiply $Y_x-c$ there by continuous cutoffs increasing to one away from the zero field, for instance $\min(1,n\|F\|_{L^2(B_1)})$, and truncate its nonnegative value at a fixed height. The resulting bounded functionals are continuous on the local solution space, including at the zero function. For these tests one may replace all discarded fields by zero on the ball of radius $B+1$ containing the support, since the discarded probability tends to zero. Taking limits and then removing truncations by monotone convergence proves the lower inequality in (6).

For the upper bound take $b\downarrow0$, $L=b^{-1}$ and $R=2B+4+T$, fixed while taking the spectral limit. On centers with $d_S(x)\le R$ the unnormalized $Y_x$ is bounded by $C R^s$ by (5). On the other centers the contribution to $E Y_x$ is at most $\nu\{d_S\ge R-B\}\lesssim p$ by Fubini and (3). The wall loss is also $\lesssim p+O_R(k^{-1})$. To see this, split the wall collar into points with $d_S\ge R$ and its complement, covering the latter by disjoint radius-$R$ balls with fivefold enlargements and applying (1). To ensure continuity at zero, discard additionally the centers within $2R+2B+4$ of the wall, at cost $O_R(k^{-1})$ on the bounded part. Every remaining near-$S$ center has $\sup_{B(0,2R)}|f(x+\cdot)|\ge b$. Thus on that part $Y_x$ is unchanged by truncation at $C R^s$ and multiplication by $\min(1,\sup_{B(0,2R)}|F|/b)$. The expectation of this bounded continuous test tends to at most $\int Y\,d\mu$. Consequently
$$
m_0\le\int Y\,d\mu+C\big(\mu\{|F(0)|\le b\}+C_s b^2\big).
$$
Stationarity and Fubini give $\mu\{F(0)=0\}=\alpha$ since the zero set of every nonzero analytic field has zero Lebesgue volume. This proves (6). The same observation and subsequence compactness show that (AC) is equivalent to absence of a zero-field atom in every pooled limit. Indeed closed bands give the upper bound by Portmanteau on any sequence of thresholds tending to zero, while every fixed open band contains the atom.

We will need one more consequence. Under (AC),
$$
\lim_{\delta\downarrow0}\limsup\langle \nu\{G\le\delta\}\rangle=0. \tag{7}
$$
Indeed repeat the upper-bound argument with a continuous additional weight between zero and one equal to one for $G\le\delta$ and zero for $G\ge2\delta$. After passage to any limit, the resulting intensity tends to zero by dominated convergence, integrability of $Y$ and the singular-set argument. For a purported countersequence with $\delta\to0$, first dominate by the cutoff for each fixed larger $\delta$ on the same convergent subsequence. This proves (7).

**Concentration from one pooled limit.** If the sole pooled limit is translation ergodic with no zero atom, the same mean limit holds on every subfamily of nonvanishing relative size. Indeed, on extracting subsequences its limiting law is dominated by a constant times $\mu$ and stationary. The invariant Radon–Nikodym derivative is constant by ergodicity. Apply (6) on the subfamily. Selecting modes deviating to the same side proves convergence in window probability, hence also in mean absolute error by the global bound.

For the centered real unit-variance Gaussian wave with spectral probability uniform on $S^{s-1}$ this ergodicity follows from mixing. Its covariance tends to zero at infinity by the integrable projected density and the Riemann–Lebesgue lemma for $s\ge2$. Finite Gaussian vectors of separated evaluations thus become independent in the limit, and cylinder approximation gives mixing. The value and gradient at a point are independent with laws $N(0,1)$ and $N(0,I_s/s)$ by symmetry and differentiation. First Kac–Rice gives
$$
\int Y\,d\mu=(2\pi)^{-1/2}\,E|N(0,I_s/s)|=\rho_s.
$$
The joint covariance is nonsingular and the field smooth by the compact spectral support. The same normalization will follow independently from a ratio of these variables in §7. No assertion about random superpositions in a spectral subspace is used.

## 6. Recovering area from a one-point histogram

All the following observables use the value and gradient at a single point. Let $\chi(v)=0$ on $[0,1]$, $\chi(v)=v-1$ on $[1,2]$, and $\chi(v)=1$ above two. For $0<h,\delta<1$ define
$$
Q_{h,\delta}=\frac1{2h} E[\chi(G/\delta){\bf1}_{U<hG}],\qquad
Q_h=\frac1{2h}P(U<hG).
$$
These are global spatial averages **within a mode**. Under (AC) we have
$$
\lim_{\delta\downarrow0}\limsup_{h\downarrow0}\limsup_{\rm windows}
\langle|\sigma-Q_{h,\delta}|\rangle=0. \tag{8}
$$
Thus replacing $\sigma$ by $Q_{h,\delta}$ in the mean absolute deviation from $\rho_s$ with precisely these iterated limits is a necessary and sufficient test. The global upper bound makes concentration equivalent to vanishing mean absolute deviation.

To prove this take a Lipschitz wall cutoff $w$ zero up to distance two and one from distance three onward, $0\le w\le1$, $|\nabla w|\le 1$. Let $X=w\chi(G/\delta)\nabla f/G$ with value zero at $G=0$. Distributionally
$$
-\frac1{2V}\int_D \operatorname{sign}(f)\operatorname{div} X
 =\int w\chi(G/\delta)\,d\nu.
$$
The support in the nodal set avoids critical zeros, so this follows in regular graph charts by the jump of size two. Replace the sign by the clipping to $[-1,1]$ of $f/(hG)$ on $G>\delta$ (extend with $G\vee\delta$ in the denominator). Its gradient inside the band dotted against $X$ is
$$
w\chi(G/\delta)\left(\frac1h-\frac{f}{hG^2}\frac{\nabla f}{G}\cdot\nabla G\right).
$$
At the clipping endpoints the weak derivative may be taken zero on their preimages. The second term is bounded in modulus by $|D^2 f|/G$. On the active set $|\operatorname{div}X|\le |\nabla w|+C_s w|D^2 f|/G$, using $\chi'$ only where $G\le2\delta$. The difference between the sign and its replacement is supported in the band wherever the vector field contributes. Since
$$
E[{\bf1}_{\operatorname{dist}>2}|D^2 f|^2]\le C_s
$$
by the interior unit-ball estimate and integration in the center, Cauchy–Schwarz yields
$$
|\sigma-Q_{h,\delta}|\lesssim
\nu\{\operatorname{dist}\le3\}+\nu\{G\le2\delta\}+
\frac1{kh}+
\left(E[{\bf1}_{U<hG,\ G>\delta}G^{-2}]\right)^{1/2}. \tag{9}
$$
Here distance means distance to the wall. The third term includes the change in the band average from removing $w$. For the wall term use (3) with $R=4+T$ and (1) on the remaining collar as in §5, getting $O(p)+O_R(k^{-1})$. Under (AC) the limiting average is zero. At fixed $\delta$ the last term vanishes in the indicated limits since $P(U<hG)\le P(U\le\sqrt h)+h$ by $EG^2=1$ (Dirichlet energy). Apply (7) to get (8).

### A finite error estimate

Suppose for $0<t\le1$ the **pooled** small-value bound is
$$
\langle P(U\le t)\rangle\le A t+e,\qquad A\ge1,\quad 0\le e\le1. \tag{10}
$$
Then for small $h$, and $k_*$ larger than a domain constant,
$$
\boxed{\displaystyle
\langle|\sigma-Q_h|\rangle\lesssim_A
h^{1/3}+\frac{e+k_*^{-1}}h .} \tag{11}
$$
All constants here and below are uniform in the sample. We supply the estimates, including the low-gradient area which cannot be bounded just by counting small values at zeros.

Put $\delta=h^{1/3}$, $b=h$, $L=h^{-1/4}$ and $r=\delta/L=h^{7/12}$. Use §4 mode by mode, so $T=1+(5/4)|\log h|$, $\langle p\rangle\lesssim_A h^{1/2}+e$. By (3)–(4) the wall and the part at distance at least one from $S$ cost at most $C T(p+k^{-1})$. At each remaining nodal point $z$ farther than three from the wall the Hessian on $B(z,1)$ is bounded by $C L$. Interior estimates and the maximal bound at an anchor within one control the squared norm on $B(z,2)$. If $G(z)\le 2\delta$, Taylor's theorem gives $U\le C\delta^2/L$ on $B(z,r)$.

We remove a possible logarithmic loss by using two packing radii. In the lift put $p_z=(z,0)$, $n=s+1$. We have $N(p_z,5/4)\lesssim T$ because the lower integral contains the anchor ball of radius $1/8$, and the outer radius $5/2$ is interior. Use submean at the anchor and the maximal bound there. By LMNN (4) this controls every smaller doubling index. At any $a$ with $40a<5/4$, Lemma 6 there at lifted radius $10a$ bounds the area in $B(z,5a)$ by $C(1+N(p_z,40a))a^{s-1}$.

* If $N(p_z,40r)\le (n+8)\log 2$, use $a=r$. Select disjoint $r$-balls with fivefold enlargements covering this class. Taylor's bound places each selected ball in $\{U\le C Lr^2\}$.
* Otherwise put $a=\sqrt r$. For sufficiently small $h$ we have $40r\le 2a$ and $40a<5/4$. At all radii $2a,4a,\ldots$ up to $5/4$ each doubling multiplies $J$ by at least $2^{n+8}$ by interior monotonicity. Stop at the largest dyadic radius $2^m(2a)\le5/4$, which is greater than $5/8$. Thus
$$
J(p_z,2a)\le 2^{-m(n+8)} C L^2\le C a^{n+8}L^2 .
$$
Submean on balls of radius $a$ gives $U\le C L a^4=C L r^2$ on $B(z,a)$. Select disjoint $a$-balls for this class. The area on fivefold enlargements now costs $C T a^{s-1}$ per ball, and $T/a\lesssim1/r$ since $T\sqrt r$ stays bounded.

Summing the two packings gives
$$
\nu\{G\le2\delta\}+\nu\{\operatorname{dist}\le3\}
\lesssim T(p+k^{-1})+\frac{P(U\le C\delta^2/L)}r. \tag{12}
$$
By (10) the last quotient averages to $O_A(h^{1/3}+e h^{-7/12})$. The term $T h^{1/2}$ is $O(h^{1/3})$. For the square root in (9) use Jensen and split $G>\delta$ into dyadic intervals $(g,2g]$, $g=2^n\delta$. Each contributes at most $(2Ahg+e)/g^2$ before the square root, with the same bound trivially when $2hg>1$. Summation gives
$$
\left\langle E[{\bf1}_{U<hG,\ G>\delta}G^{-2}]\right\rangle
\le 4Ah/\delta+4e/(3\delta^2).
$$
The root is $O_A(h^{1/3}+e/h)$ by $2\sqrt{xy}\le x+y$. Finally $0\le Q_h-Q_{h,\delta}\le P(U\le2h\delta)/(2h)$. This proves (11).

If only $\limsup\langle P(U\le t)\rangle\le At$ for each sufficiently small fixed $t$ is known, increase $A$ for larger $t$ and use (10) with $e=o(1)$, by a finite mesh and monotonicity. Hence
$$
\lim_{h\downarrow0}\limsup_{\rm windows}\langle|\sigma-Q_h|\rangle=0. \tag{13}
$$
Thus the simple ratio test is equivalent to concentration in this regime. In particular one need only control the slope near zero of the distribution of $U/G$, not its full distribution. Set the ratio to infinity for $G=0$.

## 7. Testing just two scalar distributions

Let $Z_0,Z_1,\ldots,Z_s$ be independent standard normals, $U_0=|Z_0|$, $G_0=(\sum_{i=1}^s Z_i^2/s)^{1/2}$. Let $F_0(t)=\Pr(U_0\le t)$ and $R_0^{\rm law}(h)=\Pr(U_0<hG_0)$. The ratio with the sign retained has Student's $t_s$ distribution, by integrating the normal density against the chi radius. In particular
$$
\frac{R_0^{\rm law}(h)}{2h}
 =\frac{\rho_s}{h}\int_0^h(1+x^2/s)^{-(s+1)/2}\,dx,
\qquad
0\le\rho_s-\frac{R_0^{\rm law}(h)}{2h}
 \le \rho_s\frac{s+1}{6s}h^2 . \tag{14}
$$
The last inequality is the tangent bound for the convex power as a function of $x^2/s$. The constant also follows from $\int_{-\infty}^\infty(1+x^2/s)^{-(s+1)/2}dx=\sqrt s\,\mathrm B(1/2,s/2)$.

Define the discrepancies
$$
d_1=\sup_{0<t\le1}(\langle P(U\le t)\rangle-F_0(t))_+,\qquad
d_2=\sup_{0<h\le1}\langle|P(U<hG)-R_0^{\rm law}(h)|\rangle .
$$
The absolute value in $d_2$ is **inside** the mode average. For $d=d_1+d_2$, $q=d+1/k_*$ small, use $F_0(t)\le t$ and (11) with $A=1,e=d_1$, then (14), to get
$$
\langle|\sigma-\rho_s|\rangle
\lesssim h^{1/3}+q/h+h^2.
$$
Set $h=q^{3/4}$. For every $\epsilon>0$,
$$
\boxed{\displaystyle
\Pr_{\rm modes}(|\sigma-\rho_s|>\epsilon)
\le\frac{\langle|\sigma-\rho_s|\rangle}{\epsilon}
\le\frac{C_\Omega}{\epsilon}(d_1+d_2+1/k_*)^{1/4}.} \tag{15}
$$
Enlarging the constant covers larger $q$ by the global bound. This proves C. In (15) only the ratio discrepancy at the selected $h$ actually enters the estimate before optimization. One may instead choose $h$ in advance and use the unoptimized bound with $\langle|P(U<hG)-R_0^{\rm law}(h)|\rangle$ at that $h$. The proof gives no claim that $1/4$ is optimal.

In particular one-sided domination of the pooled small-value distribution in the limit and convergence in mode probability of the within-mode ratio distribution to the reference law suffice. It is enough to check the latter at each fixed positive rational $h\le1$, by finite meshes, monotonicity and continuity. Even the entire ratio law is dispensable by (13). A single pooled ratio distribution would control the mean by (11), but the argument for concentration needs the absolute errors or a mechanism such as the ergodicity in §5.

### A sharper rate with sign measurements

Here is a second observable using just two signs. Let $\theta$ be independent uniform on the unit sphere, put
$$
a_s=E|\theta_1|=\frac{\Gamma(s/2)}{\sqrt\pi\,\Gamma((s+1)/2)},\quad
p_h=\Pr_{x,\theta}\{\operatorname{dist}(x,\partial D)>h,\ f(x) f(x+h\theta)<0\},
\quad S_h=\frac{p_h}{h a_s}.
$$
The formula for $a_s$ follows by integrating the sphere marginal, and $a_s\rho_s=1/(\pi\sqrt s)$. For the whole ZZ class, with (10) and $\tau=1+|\log h|$, we claim
$$
0\le\langle\sigma-S_h\rangle
\lesssim_A h^{2/3}\tau^{1/3}+e/h+\tau/k_* . \tag{15a}
$$

For a fixed direction, count intersections on the specified segments, with multiplicity one per transverse crossing. Almost all base points avoid endpoints, singular hits and tangencies by projection and the area formula on regular sheets. Integrating counts over starts is equivalent to integrating over a hit $z\in Z$ and its offset $0<t<h$ using $x=z-t\theta$ with Jacobian $|\mathbf n(z)\cdot\theta|$, where $\mathbf n$ is the unit normal. Without the start restriction this gives $ha_s\sigma$ after averaging and normalizing. The sign test counts parity, giving the lower inequality. Every interior hit at distance greater than $2h$ from the wall contributes for every offset to the count. For an upper bound on the loss we can charge every hit on a segment with multiple hits, plus all near-wall hits.

Use §4 with $b=h,\ L=h^{-1/3}\tau^{1/3}$, so $T\lesssim\tau$. Discard hits within three of the wall or with $d_S\ge1$, costing at most $C T(p+k^{-1})$ in normalized area by (3)–(4). On the other hits the Hessian on the unit ball is bounded by $C L$ using the interior estimate used in (12). A second hit on the same segment forces
$$
|\mathbf n(z)\cdot\theta|\le C h L/G(z)
$$
by Taylor expansion at the first specified hit. The angular integral of $|\mathbf n\cdot\theta|$ over $|\mathbf n\cdot\theta|\le v$ is $O_s(\min(1,v^2))$, since the marginal is bounded near zero for all $s\ge2$.

Group the remaining hits by $G\le hL$ (index $j=0$) and $2^{j-1}hL<G\le 2^j hL$ for $j\ge1$. In group $j$ use packing radius $r_j=h2^{-j}$. On the small ball Taylor gives $U\le C Lh^2$ because $G r_j\le L h^2$. The two-radius proof of (12) applies unchanged with $r_j$ in place of $r$ and this common threshold. In the high doubling case $U\le C L r_j^2\le C Lh^2$ on the enlarged ball of radius $\sqrt{r_j}$, and $T\sqrt{r_j}$ is bounded uniformly in $j$. Thus the normalized area in group $j$ is at most $C\,2^j P(U\le C Lh^2)/h$. Multiplying by the angular loss $O_s(2^{-2j})$ and summing gives
$$
\sigma-S_h\lesssim T(p+k^{-1})+P(U\le C Lh^2)/h .
$$
Now $\langle p\rangle\lesssim_A h+e+L^{-2}$ and $\tau L^{-2}=Lh=h^{2/3}\tau^{1/3}$. This proves (15a).

Write $p_h^0=\pi^{-1}\arccos E\cos(h\theta_1)$ for the Gaussian mismatch probability. This is the planar angular formula for the signs of two correlated normals, obtained by projecting a rotationally symmetric normal vector onto two unit vectors at the correlation angle. Since $E\theta_1^2=1/s$, Taylor expansion gives $p_h^0=h/(\pi\sqrt s)+O_s(h^3)$. Hence with
$$
d_3=\sup_{0<h\le1}\langle |p_h-p_h^0|\rangle,\quad
q'=d_1+d_3+1/k_*,\qquad H'=1+|\log q'|,
$$
we obtain, for small $q'$,
$$
\boxed{\displaystyle
\langle|\sigma-\rho_s|\rangle\lesssim_\Omega (q')^{2/5}(H')^{1/5}.} \tag{15b}
$$
Indeed take $h=(q')^{3/5}(H')^{-1/5}$ so $\tau\lesssim H'$ and balance the first term in (15a) against $q'/h$. The $\tau/k_*$ term is also absorbed since $h\tau$ is bounded. Markov's inequality gives the corresponding exceptional fraction. As for the ratio test, only one scale is needed in the unoptimized bound. In particular the Gaussian comparison can be replaced by the straight line $h/(\pi\sqrt s)$ with error $O_s(h^2)$ after division by $h a_s$.

**Qualitative version with no rate.** Even under (AC) alone,
$\langle|\sigma-S_h|\rangle\to0$ for any $h\to0$, without a lower restriction on $h$. To prove this, localize the sign test in the start variable with a smooth nonnegative weight of integral one supported in the unit ball about a uniform center, keeping only centers of wall distance greater than four. Upon integrating over centers this weighted test, divided by $h a_s$, averages to at most $S_h$ by positivity. Along a convergent subsequence of pooled laws, almost surely under the smooth local coupling described in §8 the limit is nonzero. The lower limit of the local weighted test is at least the limiting weighted area. Indeed restrict to a finite collection of compact regular graph patches with continuous subweights summing to at most the given weight. On patches where $|\mathbf n\cdot\theta|>\gamma>0$, for all sufficiently small segments and all large indices the crossing is unique by a uniform nonzero directional derivative in a neighborhood. Integrate the offsets by the same Jacobian formula, using uniform convergence of the graphs and of the translated weights. A continuous angular cutoff supported where $|\mathbf n\cdot\theta|>\gamma$ avoids edge effects. Let $\gamma\downarrow0$ and exhaust the regular set by compact patches using partitions of unity. The singular part has zero area. Fatou and (6) now give the required lower bound for the limiting mean of $S_h$, while $S_h\le\sigma$ gives the other direction. This argument uses no harmonic lower estimate from Wang.

## 8. Removing the rate assumption for the uncut ratio

There is a stronger qualitative result. This section uses one additional input, the sharp harmonic lower estimate in [Z. Wang, Theorem 1.4, (1.2)](https://arxiv.org/pdf/2609.11444), a preprint. The proofs in §§1–7 are independent of that input.

**Theorem D.** Under (AC), for **every** choice $h\to0$ along the windows with $k_*h\to\infty$,
$$
\langle|\sigma-Q_h|\rangle\longrightarrow0. \tag{16}
$$
Thus concentration is equivalent under (AC) to convergence in window probability of this single scalar histogram test at, for example, $h=k_*^{-1/2}$. There is no uniform bound assumed on inverse amplitudes. A useful point about (16) is that it compares the shrinking-band statistic with the area mode by mode in mean absolute error.

### A local weak estimate for the logarithmic derivative

Let $F$ be a nonzero unit-frequency solution on a sufficiently large ball. For concentric balls about $z$, $0<r\le1$, we claim
$$
\frac1{2h}|\{y\in B(z,r):|F(y)|< h|\nabla F(y)|\}|
\le C_s r^{s-1}\left(1+\log\frac{\sup_{B_{256r}}|H|}{\sup_{B_{2r}}|H|}\right), \tag{17}
$$
where $H(y,t)=e^t F(y)$ and lifted balls on the right have center $(z,0)$. Take the domain large enough to contain the closed lifted balls used. The bound holds for all $h>0$.

Here are details of the real-line estimate used to prove (17). Suppose $g$ is analytic on $|w|\le8$, real on the real axis, $|g|\le M$ and $g(0)\ne0$. Write $A=\log(M/|g(0)|)$. Then
$$
\int_{-2}^2\log(M/|g(t)|)\,dt\lesssim A,\qquad
|\{t\in[-2,2]:|g'(t)/g(t)|>b\}|\lesssim A/b. \tag{18}
$$
Indeed, choose a zero-free circumference of radius $R\in(4,5)$ and divide $g/M$ by the disk Blaschke factors $R(w-a)/(R^2-\bar a w)$ of all its enclosed zeros with multiplicity. Jensen at radius seven bounds their number by $A/\log(7/5)$. The quotient is zero-free, bounded by one, and its negative log modulus is nonnegative harmonic with value at the origin at most $A$. Harnack and the interior gradient bound control that function and its first derivatives on $[-2,2]$ by $C A$. Each factor contributes a bounded integral to the first estimate, by integrability of $\log^+(1/|t-\operatorname{Re} a|)$. For the second, take the real part of the logarithmic derivative. The denominator terms are uniformly bounded per zero. The sum of the numerator terms $\operatorname{Re}(t-a)^{-1}$ is, up to sign and normalization, the Hilbert transform of a positive measure of mass equal to the zero count. Each real root contributes a point mass, and a nonreal root the Poisson probability density of scale $|\operatorname{Im}a|$ at $\operatorname{Re}a$ (by the Poisson kernel formula). Apply [Loomis's weak estimate as stated in Poltoratski–Simon–Zinchenko (1.4)](https://arxiv.org/pdf/0811.0791). This avoids multiplying the bound by a logarithm of the number of zeros.

Rescale spatial and lifted coordinates by $2r$ about the indicated centers. Denote rescaled fields by $\widetilde F,\widetilde H$. For $x\in B_1$ and any real unit vector $v$ the function $g(w)=\widetilde F(x+wv)$ is analytic for $|w|\le8$ and bounded by $M=C_s\sup_{B_{128}}|\widetilde H|$. Indeed apply the harmonic Poisson formula on the lifted ball of radius 64 centered at $(x,0)$. In the kernel the complex squared distance from the integration sphere differs from $64^2$ by at most $2\cdot64\cdot8+8^2<64^2$, giving an analytic branch and a uniform bound. Choose $x_0\in B_1$ with $|\widetilde F(x_0)|\ge e^{-2}\sup_{B_1}|\widetilde H|/2$. The first estimate (18) integrated on rays from $x_0$ (radial distances at most two) bounds
$$
\int_{B_1}\log(M/|\widetilde F(x)|)\,dx\lesssim_s
1+\log\frac{\sup_{B_{128}}|\widetilde H|}{\sup_{B_1}|\widetilde H|}.
$$
Now use the second estimate from almost every $x\in B_1$ in each coordinate direction with threshold $2r/(h\sqrt s)$. On integrating in $x$, each point of $B_{1/2}$ is counted for at least unit length of translation parameters, since $|t|<1/2$ suffices. The union bound and rescaling give (17).

For $r=1$, telescope the log ratio by doubling from radius two through radius 256. Each sup doubling from $R$ to $2R$ is bounded by Wang's theorem on the lifted ball of radius $2R$ (dimension $s+1\ge3$), after scaling. Its nodal term is controlled by the spatial nodal area on $B(z,4R)$ times the vertical length $8R$, divided by $(2R)^s$. Consequently for centers with wall distance greater than 1025,
$$
\frac1{2h}|\{U<hG\}\cap B(z,1)|
\lesssim_s 1+\mathcal H^{s-1}(Z\cap B(z,512)). \tag{19}
$$

### Passage to arbitrary shrinking bands

Fix a smooth nonnegative unit-integral weight $\zeta$ supported inside $B_1$. For any sequence of solutions $F_i$ converging smoothly on a sufficiently large ball to a nonzero solution $F$, and $h_i\downarrow0$ (monotonicity unnecessary),
$$
\int\zeta\,{\bf1}_{|F_i|<h_i|\nabla F_i|}\frac{dy}{2h_i}
\ \longrightarrow\ \int_{\{F=0\}}\zeta\,d\mathcal H^{s-1}. \tag{20}
$$
On regular patches use $F_i/|\nabla F_i|$ as a transverse coordinate. Its gradient on its zero set has norm one, and the inverse charts and Jacobians converge uniformly on smaller patches. Outside a neighborhood of the zeros the indicator eventually vanishes. Near singular zeros use a finite ball covering as in §5. The log ratios in (17) are uniformly bounded at every sufficiently small radius for all centers on the compact support and all large $i$. Interior doubling for $J$ from fixed radii downwards, submean on the upper ball and the integral lower bound for the smaller supremum give this by a fixed number of doublings. Thus the discarded part costs at most a constant times the sum of $r^{s-1}$ uniformly even for shrinking bands. This proves (20).

On the pooled probability space discard centers within 1025 of the wall, assigning zero to both weighted observables in (20) there. The absolute difference of the two observables tends to zero in probability by tightness, (20), §5 continuity and the absence of a zero-field atom. More explicitly, on every subsequence take a further weak limit on a fixed ball of radius 1025, replacing discarded fields by zero. Use a Skorokhod representation for smooth convergence on compact subsets of that ball. Almost surely the limit is nonzero, and (20) applies eventually. The observables are uniformly integrable along this subsequence because (19) dominates them by a constant times one plus the area on $B(z,512)$. To check this last area, take $R>1026+T$ of order $1027+T$ in (3)–(5). The near-$S$ part is bounded by a fixed $C R^s$ for fixed $b,L$, and the far part has expectation $\lesssim\langle p\rangle$ by Fubini. This can be made arbitrarily small in the limit by (AC). Hence the difference tends to zero in mean.

Finally undo the spatial smoothing by Fubini. The nodal loss in a fixed collar tends to zero as in §6, and the band loss is $O(1/(k_*h))$. This proves (16). Since $\sigma$ is bounded, convergence in probability transfers in both directions even though $Q_h$ itself need not have an a priori pointwise bound independent of $h$.

## 9. Scope and verification

[Gnutzmann and Lois, §§3–4](https://arxiv.org/pdf/1212.4666) motivate the target from the random-wave model. [Jain and Samajdar, discussion around (157)](https://arxiv.org/html/1709.03650) review the billiard setting. [Romaniega and Sartori, Theorem 1.3 and Proposition 1.6](https://arxiv.org/pdf/2011.03467) treat special deterministic monochromatic sums on growing balls, including a moment bound for local nodal volume. [Stecconi and Todino, Theorem A](https://arxiv.org/pdf/2607.09946) study fluctuations for Gaussian spectral ensembles. In this proof the sample consists of the given individual eigenfunctions. The variable-radius argument (3) and the two-radius estimate (12) address transfer from spatial data in that setting.

The outstanding implication is from billiard dynamics to sufficiently precise wavelength statistics of these functions in the specified windows, or a different way to identify their total normalized area. Spatial equidistribution in §3 supplies a fixed-scale bound only. The statement “classically chaotic” is not quantified on the card. Part A uses explicit dynamical assumptions, and parts B and C use only geometry and stated statistical hypotheses.

### Exact checks

The companion verifier checks the finite algebra below independently of the analysis. It uses rational polynomial identities, coefficient signs and exact beta-integral recurrences. Analytic theorems, covering arguments, limiting statements and the unknown eigenfunction statistics remain mathematical arguments for review.

1. The lifted ball containments in §2 and the two packing radii in §6 use only fixed affine comparisons or comparisons after $a=\sqrt r$ is substituted. In the high doubling case the power in the volume integral is $n+8$, so dividing by $a^n$, taking a square root, and writing $a^2=r$ gives exactly $r^2$.
2. For the piecewise linear cutoff the radial derivative in §6 is active only between $\delta$ and $2\delta$. The dyadic sums in (9) produce coefficients $4$ and $4/3$. A power check for (11) can be made with $h=x^{12}$, $\delta=x^4$, $L=x^{-3}$ and $r=x^7$. The band threshold is $x^{11}$, hence division by $r$ gives $x^4$. The geometric-series estimate after the square root uses $\sqrt e/\delta\le(h^{1/3}+e/h)/2$.
3. The exponent optimization in (15) is exact for the displayed two leading errors. With $h=q^\beta$ the smaller of $\beta/3$ and $1-\beta$ cannot exceed $1/4$ because their weighted mean with weights $3/4,1/4$ is $1/4$.
4. As finite reference tests for (14), for $s=2,4,6$ respectively the normalized band probability $R_0^{\rm law}(h)/(2h)$ at $h=1/2$ is
$$
\frac13,\qquad \frac{25}{17\sqrt{17}},\qquad \frac{1141}{3125}.
$$
For $s=2m$, substitute $z=x/\sqrt{s+x^2}$ to obtain the ratio of the integrals of $(1-z^2)^{m-1}$ from zero to the transformed endpoint and from zero to one, then divide by $2h$. These examples are reference-law checks only. The program also compares the ratio-density normalization against the Gaussian gradient computation by parity, and checks the angular normalization and sign-test balances in (15a)–(15b).
