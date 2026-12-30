# PC-11366 — A uniform bound on weighted Gaussian sums for hard spheres

**Proposed Full Solution.** The answer is **no**. For any sequence of stationary hard-sphere packings, the lower limit of the density decay exponent is at least $\alpha_*+2^{-10004}$. The strict inequality concerns the exponential rate itself, so changing a subexponential factor cannot restore realizability.

## 1. Statement, provenance and reduction to finite sets

Write $n=d$, $m=n/2$ (possibly half-integral), $p=2/\pi$, $\sigma=\sqrt{e/(2\pi)}$ and set

$$
 \tau=2^{-10000},\qquad \delta=\tau/8,\qquad q=e^{\tau/4}.
$$

In the proof we scale a unit diameter to $D_n=\sqrt n/\pi$. Write $K_z(x)=e^{-\pi z|x|^2}$ for $\Re z>0$.

**Finite theorem.** For all sufficiently large $n$, every finite family of centers $x_i$ separated by at least $D_n$, all real nonnegative weights $u_i$ with $\sum_i u_i^2=1$, and every $t>0$ satisfy

$$
 t^m\sum_{i\ne j}u_i u_j K_t(x_i-x_j)\ \le\ (1-\delta)^m.                 \tag{1}
$$

The threshold is independent of the number of centers, weights and scale. In particular in diameter-one units the adjacency matrix of pairs at distances in $[1,r]$ has spectral radius at most
$(1-\delta)^m(2\sigma r)^n$ for $r\ge1$. Indeed use $t=\pi/(2r^2)$ in (1), bound each corresponding Gaussian below by $e^{-m}$, and take absolute values of the components of a unit eigenvector.

**Consequence for the card.** A stationary packing is a random locally finite set with translation-invariant law and pair distances at least one almost surely. Its intensity $\rho$ is the expected number per unit volume, and its mean covered fraction is $\rho v_n/2^n$, with $v_n=\pi^m/\Gamma(1+m)$ the unit ball volume. The mean counting measure is locally finite by the hard core. It is a constant multiple of Lebesgue measure by translation invariance. Integrating the disjoint ball indicators then gives the covered fraction (boundaries have zero volume). We need no ergodicity, isotropy or definition of disorder beyond stationarity.

In scaled units take the $N$ centers in a cube of side $L$. The function $g=(2t)^m K_{2t}$ has integral one and $g*g=t^m K_t$ by completing the square. For $N>0$ apply (1) with constant weights $1/\sqrt N$. For $b>0$ put $a_b=\int_{[-b,b]^n}g$. Cauchy–Schwarz on the cube enlarged by $b$ in each direction gives

$$
 \frac{N^2 a_b^2}{(L+2b)^n}
 \le\int\Big(\sum_i g(y-x_i)\Big)^2dy\le N(t^m+(1-\delta)^m).
$$

After division by $N$ the resulting upper bound on $N$ also holds for $N=0$. Take expectations, divide by $L^n$, and let $L\to\infty$, $b\to\infty$, then $t\downarrow0$ at fixed $n$. The scaled intensity is at most $(1-\delta)^m$. The covered fraction $\phi_n$ is invariant under scaling. Stirling's formula gives $\Gamma(1+m)^{1/n}\sim\sqrt{m/e}$, hence

$$
 \limsup_{n\to\infty}\phi_n^{1/n}
 \le\sqrt{1-\delta}\lim_{n\to\infty}v_n^{1/n}D_n/2
 =\sqrt{1-\delta}\,\sigma<\sigma.
$$

The lower limit of $-n^{-1}\log_2\phi_n$ exceeds $\alpha_*=\frac12\log_2(2\pi/e)$ by at least $2^{-10004}$, using $-\log(1-\delta)\ge\delta$ and $\log 2<1$. This also applies along any unbounded subsequence. The card requires the root limit $\sigma$. No assumption that the proposed two-point construction succeeds is needed.

**A necessary test directly on the pair data.** In the scaled coordinates let $\rho_s=\rho/D_n^n$ and $g_s(r)=g_2(r/D_n)$. For positive intensity, (1) forces for every $t>0$

$$
 \rho_s\,t^m\int_{\mathbb R^n} K_t(x)g_s(|x|)\,dx\le(1-\delta)^m.
$$

Indeed use weights $1/\sqrt N$ in the cube, multiply by $N$, take expectations and divide by $\rho_s L^n$. By the definition of the second factorial moment density the integral then has the additional factor $|Q_L\cap(Q_L-x)|/L^n$, where $Q_L$ is the cube. This tends to one, so Fatou's lemma gives the test. If only the radial average of the pair data is prescribed, first apply an independent uniform rotation to the process, preserving the hard core and intensity. For any fixed dimension the stated finite-band hypotheses imply $g_s-1$ is integrable. Thus the left side differs from $\rho_s$ by at most $\rho_s t^m\|g_s-1\|_1$. Whenever $\rho_s>(1-\delta)^m$ all sufficiently small positive $t$ violate this test. The derivation of (1) uses actual configurations, in particular a sum over four indices in §3.

**Prior work and dependencies.** The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011366/) was last checked there on December 5, 2026. The strict unrestricted density inequality already appears in [Beyond Cohn–Elkies, Theorem 1](https://arxiv.org/pdf/2612.31342v1) and [A Strict Asymptotic Upper Bound for Unrestricted Sphere Packing, Theorem 1.1 and §1.1(ii)](https://hexagonmath.org/pdf/2612.05232v1). The latter explicitly identifies the implication for the [trial correlations](https://arxiv.org/abs/2608.00920v4). There is no claim of priority for that implication. Here is a separate deduction of nonrealizability using only Theorem 1 of the first preprint. Its input is the supremum $\Delta_n$ of upper densities over all congruent ball packings, and it states that $\limsup_n\Delta_n^{1/n}\le\sigma-\varepsilon$ for some absolute $\varepsilon>0$. Repeat the $N$ scaled cube centers with period $L+D_n$ on every axis. Points in distinct copies differ by at least $D_n$ in some coordinate. Hence $N v_n(D_n/2)^n/(L+D_n)^n\le\Delta_n$ sample by sample. Taking expectations gives $\phi_n(L/(L+D_n))^n\le\Delta_n$, so $\phi_n\le\Delta_n$ by taking $L\to\infty$. This already rules out the card's rate. The explicit constant in this note comes from the finite theorem proved below.

Below is a derivation of (1) **without invoking either density theorem**. It adapts the packet and interpolation arguments of the second paper, §2, and the strip, tilt and dilation average of the first, §1, in coordinates also used in the [crossing-pair approach](https://doi.org/10.5281/zenodo.25408059). The weighted $\ell^4$ argument and a movable pole allow us to test the maximizing Gaussian scale itself, even for a finite configuration with no spectral atom. We use standard elementary calculus and linear algebra, uniqueness of translation-invariant locally finite measures up to scale, uniform rotation measure on the compact orthogonal group, Jensen's and Cauchy–Schwarz inequalities, Fubini, Fatou's lemma, dominated convergence, the Gaussian Fourier integral with convention $e^{-2\pi i x\cdot\xi}$, Cauchy's theorem and residue formula, the maximum principles for harmonic and holomorphic functions, and Stirling's formula. All packing-specific estimates are given below. No claim of a numerical dimension threshold is made.

**Road map.** We normalize the largest weighted Gaussian sum to one. A packet estimate then forces exponential cancellation on a small complex window. We use that window to make two integrals exponentially small. The first has a positive averaged Fourier kernel. The second introduces a pole whose residue detects the peak of the normalized sum. Comparing the kernels lets us bound the residue, contradicting the peak. A separate estimate near frequency zero covers scales below the range of the pole.

## 2. Normalize a putative violation

For a set with at least two points maximize the left side of (1) over $t,u$, calling the maximum $M$. It is attained since the expression tends uniformly to zero at both ends of the scale range for this fixed finite set. If $M>(1-\delta)^m$, dilate the centers by $M^{1/(2m)}$ to obtain $Y_i$. The new maximum is exactly one by a change of variable. Thus

$$
 |Y_i-Y_j|^2\ge(1-\delta)D_n^2\ (i\ne j),\qquad
 \sum_{i,j}v_i v_j K_t(Y_i-Y_j)\le(1+t^{-m})\sum_i v_i^2
 \quad(v_i\ge0).                                                    \tag{2}
$$

Fix maximizing weights $u$ for the new set. Define

$$
 f(z)=\sum_{i\ne j}u_i u_j K_z(Y_i-Y_j),\qquad T(t)=t^m f(t).
$$

We have $T(t_0)=1$ for some $t_0>0$ and $(\Re z)^m|f(z)|\le1$. The weights $t_0^m u_i u_j K_{t_0}(Y_i-Y_j)$ on ordered distinct pairs are probabilities. Under these probabilities, $0=t_0 T'(t_0)=m-\mathbb E[\pi t_0 |Y_i-Y_j|^2]$. Since $\pi D_n^2=mp$, this gives

$$
 t_0\le \frac1{p(1-\delta)}<q^2/p.                                  \tag{3}
$$

For $s>0$, apply Jensen's inequality to $T(st_0)=s^m\mathbb E[\exp(-\pi(s-1)t_0|Y_i-Y_j|^2)]$ to get

$$
 T(st_0)\ge \exp\{m(\log s-s+1)\}.                                  \tag{4}
$$

Our aim is to contradict this peak.

## 3. Cancellation for weighted pair sums

We prove that throughout the open window

$$
 1/104<a<1/99,\quad 2^{-470}<1-|b|<2^{-420},\quad z=a+ib,
 \qquad a^m|f(z)|\le 3e^{-\lambda m},\quad \lambda=2^{-943}.            \tag{5}
$$

First, for $c\ge2$ and any $P$, $\sum_i K_c(Y_i-P)\le2$. In fact set $v_i=K_{c/2}(Y_i-P)$, $g_i=v_i^2$. The left side of (2) at $t=c/2$ equals
$\sum_{ij} g_i g_j e^{\pi c(Y_i-P)\cdot(Y_j-P)}\ge(\sum_i g_i)^2$
by $e^x\ge1+x$ and a squared norm. Its upper bound is $2\sum_i g_i$.

Let $A_z$ denote the full matrix of $K_z$ on differences. On $a^2+b^2=1$, $b\ge10a>0$, we claim

$$
 (2(1-b))^{m/2}\|A_z\|_{2\to2}\le2.                                \tag{6}
$$

Put $D=b/a$, $\ell=(1-b)/a$, and $\psi_{t,x,v}(w)=K_t(w-x)e^{2\pi i v\cdot w}$. For any complex vector $d$ and real nonnegative vector $e$ define

$$
 F=\sum_j e_j\psi_{\ell/2,0,Y_j},\quad
 H=\sum_{i,k}\bar d_i d_k K_{\ell/2}(Y_i-Y_k)
 \psi_{D/2,Y_i-Y_k,(Y_i+Y_k)/2}.
$$

Completing the square gives the integral of $\psi_{rT,x,u}\overline{\psi_{(1-r)T,y,v}}$ as

$$
 T^{-m}K_{Tr(1-r)}(x-y)K_{1/T}(u-v)
 e^{2\pi i(u-v)\cdot(rx+(1-r)y)} .
$$

Taking $T=1/(2a)$, $r=b$ gives $rT=D/2$, $(1-r)T=\ell/2$, and
$\int H\bar F=(2a)^m\sum_j e_j |(A_z d)_j|^2$.
Indeed for $P=Y_i-Y_j$, $Q=Y_k-Y_j$ the two real exponents combine to
$-\pi a(|P-Q|^2+|P+Q|^2)/2$ and the phase is $\pi b(|P|^2-|Q|^2)$.

Equal widths and (2) give $\|F\|_2^2\le2\ell^{-m}\|e\|_2^2$. For $H$ set $c_{ik}=|d_i d_k|K_{\ell/2}(Y_i-Y_k)$. Its squared norm is at most the sum over $i,k,j,l$ of

$$
 D^{-m}c_{ik}c_{jl}K_{D/4}(P-Q)K_{1/D}((P+Q)/2),
 \qquad P=Y_i-Y_j,\quad Q=Y_k-Y_l.
$$

The kernel product equals $K_{(D-D^{-1})/4}(P-Q)\sqrt{K_{1/D}(P)K_{1/D}(Q)}$. Bound the geometric mean by the arithmetic mean. Simultaneously swapping $i\leftrightarrow k$ and $j\leftrightarrow l$ interchanges the two terms, so their average contributes the same sum as the $P$ term alone. At fixed $i,j$ the first kernel as a matrix in $k,l$ has row and column sums at most 2 by the shifted bound, since $(D-D^{-1})/4\ge2$. Cauchy–Schwarz therefore bounds its contraction with $c_{ik},c_{jl}$ by $2r_i r_j$, where $r_i^2=\sum_k c_{ik}^2$. Applying (2) to $r$ and then to $(|d_i|^2)_i$ yields

$$
 \|H\|_2^2\le 2D^{-m}(1+D^m)(1+\ell^{-m})\sum_i |d_i|^4
 \le 8\ell^{-m}\|d\|_4^4 .
$$

Taking the supremum over $e\ge0$ with $\|e\|_2=1$ in the overlap identity gives
$\|A_z d\|_4^2\le4(2a\ell)^{-m}\|d\|_4^2$ by Cauchy–Schwarz. The same holds for $A_z^*=\overline{A_z}$. For a top eigenvector $d$ of $A_z^*A_z$, these two bounds give
$\|A_z\|_{2\to2}^2\|d\|_4=\|A_z^*A_zd\|_4\le4(2a\ell)^{-m}\|d\|_4$, proving (6).

For $w=x+iy$, $x\ge12,\ 0\le y\le1/2$, apply maximum modulus to

$$
 w^{-m}(1+f(i+1/w))\exp(-im e^{4(12-w)}).
$$

Use the principal power. On the upper edge $i+1/w$ is on the circle of (6), with $b/a=x-1/(4x)\ge10$ and $2(1-b)=|w|^{-2}$. Since $1+f(z)=u^*A_z u$, (6) gives the bound 2 on top. On the bottom and left use $a=x/|w|^2\le1$ and $a^m|1+f|\le2$. The extra factor $(|w|/x)^m$ is absorbed by the damping $e^{-m\gamma}$ with $\gamma=e^{4(12-x)}\sin(4y)$, since $\sin(4y)\ge y$ on this interval by the cubic Taylor lower bound and $\log(|w|/x)\le y/x$. The function tends uniformly to zero at the right end for each finite set. Thus its modulus is at most 2.

By conjugation assume $b>0$ in (5). Put $d_0=1-b$, $R=a^2+d_0^2$, $w=(a+id_0)/R$. Then $x>98$, $0<y<1/2$, $R<1$, and $32 e^{4(12-x)}<2^{-470}<d_0$. Hence $\gamma\le d_0^2/(8R)$ while $\log(a|w|)\le-d_0^2/(2R)$. Consequently $a^m|1+f(z)|\le2\exp(-3md_0^2/(8R))$. This proves (5) upon subtracting the diagonal, using $a^m\le e^{-\lambda m}$.

## 4. The strip and the perturbation

Use upward vertical integrals with measure $dw/(2\pi i)$. On $0\le\Re w\le1$ put

$$
 Z(w)=\frac{w}{1-w}\cot(\pi w/2),\quad
 D(w)=\int_0^w v\,\frac{Z'(v)}{Z(v)}\,dv.
$$

The constant $D$ of §3 is no longer used. Fill removable singularities. We have

$$
 Z(0)=p,\quad Z(1)=1/p,\quad Z(1-w)=1/Z(w),\quad
 D(w)-D(1-w)=\log Z(w).
$$

Indeed $Z(1+iy)=a(y)(1+iy)$ with $a(y)=\tanh(\pi y/2)/y$, $a(0)=1/p$. Both boundaries have positive real part for $Z$ and $\Re Z\sim1/|y|$ uniformly across the strip at infinity by the cotangent formula. The minimum principle gives positivity throughout. The identity for $D$ follows by differentiation and the midpoint value. On the real interval $Z'>0$ since $(\log Z)'=1/[w(1-w)]-\pi/\sin(\pi w)$ is positive (on $0<w\le1/2$ use $\sin(\pi w)\ge\pi w-(\pi w)^3/6>\pi w(1-w)$ and reflect). The endpoint limits of $(\log Z)'$ are 1. The derivative of $D(1+iy)$ with respect to $y$ is $(1+iy)a'(y)/a(y)+i$. Taking real parts, then using the reflection identity, gives

$$
 \Re D(1+iy)=\log a(y),\qquad \Re D(iy)=-\tfrac12\log(1+y^2).           \tag{7}
$$

Also $D'=O(1)$ at the ends of the strip from the formula for $Z$.

Here are explicit parameters for a holomorphic perturbation. With $\kappa=\pi/4$, set

$$
 B(s)=\tanh(\kappa s),\quad P_0=B(202)^2,\quad \eta=2^{-2500},
 \quad C=2/(1-P_0),\quad \alpha=(3+P_0)/(4(1-P_0)),
$$

$$
 \Psi(s)=\frac{iB(s)}{\kappa(1-B(s)^2/P_0+i\eta B(s))},\qquad
 P(w)=C(\Psi(s)-is)-\alpha s^2,\qquad s=-2i(1-w).
$$

The two denominator roots in the $B$ plane are $(i\eta P_0\pm\sqrt{4P_0-\eta^2P_0^2})/2$ in the upper half-plane, whereas $-2\le\Im s\le0$ maps into the closed lower half-plane with the pole of $B$ removable in $\Psi$. These functions $P,Z,D$ extend to a neighborhood of the strip and respect conjugation. The identity $B(-s-2i)=-1/B(s)$ gives $\Psi(-s-2i)=iP_0s+O(s^2)$ while $\Psi(s)=is+O(s^2)$ near zero. Hence

$$
 P(1)=P'(1)=0,\qquad P(0)=-1,\qquad P'(0)=-2.
$$

For $I=\{y:100\le|y|\le102\}$ we will use

$$
\begin{aligned}
 &\Re P(1+iy)\le-2y^2\quad(y\notin I),\qquad
 \sup_y\Re P(1+iy)\le2^{3000},\\
 &\partial_y\Re P(iy)\le-8y,\qquad
 |\partial_y\Re P(1+iy)+8\alpha y|\le 2^{8000}\min(y,1)\quad(y\ge0).
\end{aligned}\tag{8}
$$

For detail let $b=\tanh(\pi y/2)$, $t=b^2$. On the right and left edges respectively the real parts contributed by $\Psi$ are

$$
 \frac{\eta t}{\kappa((A-B_1 t)^2+\eta^2t)},\qquad
 (A,B_1)=(1,1/P_0),\ (1/P_0,1).
$$

For $100\le y\le102$ we have $2^{-468}<1-b<2^{-421}$ by $1-b=2/(e^{\pi y}+1)$, $3.14<\pi<22/7$ and $.69<\log2<.70$. Thus $C\le2^{471}$ and $\alpha>2$. Outside $I$, $|t-P_0|\ge2^{-470}$ by monotonicity and the change of $1-t=4e^{\pi|y|}/(1+e^{\pi|y|})^2$ over one unit at either endpoint of the interval (a decrease by a factor greater than 4). This gives the first line using $t\le4y^2$ and $\Re\Psi\le 2/\eta$ on the right. For the derivative, the numerator after removing $\eta/\kappa$ is $t'(A^2-B_1^2t^2)$ over the squared denominator. Use $|t'|\le8\min(y,1)$, $A,B_1\le2$. The unsquared denominator is at least $2^{-940}$ on the left, and $\eta^2/4$ on the right by splitting at $t=1/4$. Explicitly, on the left the slope error is at most $2^{471}\cdot2\eta\cdot64\cdot2^{1880}y<y$. On the right it is at most $2^{471}\cdot2\eta\cdot64\cdot16\eta^{-4}\min(y,1)<2^{8000}\min(y,1)$. Adding the contribution $-8\alpha y$ from the quadratic gives (8). At infinity the rational term is bounded with derivative tending to zero uniformly across the strip.

## 5. Two integrals of the off-diagonal sum

Use $J(w)=1$ or $J(w)=1/(w-c)$, with real $c$ in a fixed compact subinterval of $(0,1)$ to be specified. Put

$$
 I_J=q^n\int_0^1\int_{\Re w=1}
 J(w)e^{m(D(w)+\tau P(w))} f(q^2 Z(w)/v^2)\,\frac{dw}{2\pi i}\,dv .
$$

There is $\gamma>0$ independent of the normalized configuration such that for all sufficiently large $n$

$$
 |I_J|\le e^{-\gamma m}.                                            \tag{9}
$$

In fact the integrand in absolute value apart from $J$ and the measures is bounded by
$v^{2m}e^{m\tau\Re P(1+iy)}$ by (7) and normalization. On $I$, if $v\ge e^{-2^{-500}}$, the argument $q^2 Z(1+iy)/v^2$ is in (5). The dilation factor lies between 1 and $1+2^{-497}$ by $e^x\le1+2x$ for $0\le x\le1$, and the bounds for $1-|b|$ from §4 give the strict margins. Thus the preceding bound gains a factor $3e^{-\lambda m}$. For smaller $v$, $v^{2m}$ alone absorbs the possible growth on $I$. Off $I$ use (8), leaving only a neighborhood of $y=0$ to treat.

For each pair the phase there, divided by $m$, excluding the constant normalization, is
$D(w)+\tau P(w)-p X Z(w)$ where
$X=q^2 |Y_i-Y_j|^2/(vD_n)^2\ge q^2(1-\delta)>1+\tau/4$.
Its real derivative in the positive real direction at 1 is $1-X$. On a fixed small rectangle $1\le\Re w\le1+l,\ |\Im w|\le b_0$ the derivative stays uniformly negative for all such $X$, since $\Re Z'>0$ there and one can use the smallest $X$. Shift that segment right by $l$. On the displaced line each summand gains exponential decay from its original absolute value. The horizontal segments inherit exponential decay from $y=\pm b_0$. All pair weights are nonnegative, so the sum of the original absolute values is covered by the same real bound used above. The factors $J$ are bounded there. This proves (9), with the Gaussian in (8) controlling the infinite tails.

We also have, reducing $\gamma$ if necessary,

$$
 \left|q^n\int_{\Re w=0}J(w)e^{m(D(w)+\tau P(w))}\frac{dw}{2\pi i}\right|
 \le e^{-\gamma m},                                                 \tag{10}
$$

since (7),(8) give $\Re P(iy)\le-1-4y^2$ and $q^n=e^{m\tau/2}$.

## 6. Fourier side and the pole

Write $X(\xi)=|\xi|^2/D_n^2$ and
$d\nu(\xi)=|\sum_j u_j e^{2\pi iY_j\cdot\xi}|^2 d\xi$. The Gaussian integral gives

$$
 \int K_s\,d\nu=s^{-m}(1+f(1/s))=s^{-m}+T(1/s)\quad(s>0).            \tag{11}
$$

For a scalar $X\ge0$ put

$$
 L(r)=D(r)+\tau P(1-r),\quad \Phi_X(r)=L(r)-pXZ(r),\quad
 B_J(X)=\int_{\Re r=1}J(1-r)e^{m\Phi_X(r)}\frac{dr}{2\pi i},\quad
 A_J(X)=\int_0^1 v^{2m}B_J(v^2 X)\,dv.
$$

These are real on real arguments by conjugation. Shifting $I_J$ to $\Re w=0$, adding and subtracting the diagonal there, and transforming the full Gaussian gives

$$
 I_J=\mathcal R_J+\int A_J(X(\xi)/q^2)\,d\nu(\xi)+E_J,\qquad
 |E_J|\le e^{-\gamma m}.                                            \tag{12}
$$

Here $\mathcal R_1=0$. For $J=1/(w-c)$ let $h=1-c$ and $C_h=e^{mL(h)}$. Then

$$
 \mathcal R_J=C_h\int_0^1 v^{2m} T(q^2 Z(c)/v^2)\,dv.                \tag{13}
$$

Indeed the upward right edge minus the upward left edge encloses the pole positively. Its residue is (13) by $D(c)-\log Z(c)=D(h)$. The subtracted diagonal on the left is (10). For the full term the Fourier multiplier from the Gaussian is $(v/q)^n Z(w)^{-m}$ and the new variable is $r=1-w$. More explicitly, the full Gaussian sum for $s=q^2 Z(w)/v^2$ equals $s^{-m}\int K_{1/s}(\xi)\,d\nu(\xi)$ by the complex Gaussian integral. Multiplying by $q^n e^{m(D(w)+\tau P(w))}$ changes its integrand to $v^{2m}e^{m\Phi_{v^2X(\xi)/q^2}(1-w)}$. The real parts of $Z$ and $1/Z$ are positive so principal powers work in odd dimensions as well. These manipulations are absolutely convergent. For fixed $n$ and the finite set, $f$ is bounded on the right half-plane. The tilt gives Gaussian decay in $\Im w$ uniformly on the strip. In the dual integral one may bound the density of $\nu$ by $(\sum u_i)^2$ and integrate the absolute Gaussian first. The factor $v^{2m}$ cancels its $v^{-2m}$, and the inverse real part of $Z$ has at most linear growth. These estimates also justify the horizontal limits in the shift.

## 7. Estimates for the two Fourier kernels

For every fixed $\epsilon>0$ we prove the following inequalities for all sufficiently large $n$, uniformly for $h$ in a fixed compact subinterval of $(0,1)$.

$$
 \begin{aligned}
 &A_1(X)\ge0 \quad(X\ge0),\\
 &|A_J(X)|\le C_h e^{\epsilon m} A_1(X)
 \quad(X\ge0,\ J=1/(w-c)).
 \end{aligned}\tag{14}
$$

We give the details because the pole comparison allows (12) to control a nonzero maximizing scale.

### 7.1. A real saddle and a uniform Gaussian bound

Let $X_0=1+2\tau$. For $0\le X\le X_0$ we claim

$$
 -\partial_y\Re\Phi_X(x+iy)\ge4\tau y\qquad (0\le x\le1,\ y\ge0).      \tag{15}
$$

At $x=1$ write $u(y)=pa(y)=\int_0^1\operatorname{sech}^2(\pi yt/2)\,dt$.
Then $0<u\le1$ and $0\le-u'\le\pi^2 y/6$ by $\tanh t\le t$ for $t\ge0$. By (7),(8) the left side is at least
$(1/u-X)(-u')+8\tau y\ge(8-\pi^2/3)\tau y$.
At $x=0$ put $a_0(y)=\Re Z(iy)=y\coth(\pi y/2)/(1+y^2)$. We have $a_0\le p$ and $a_0'\ge-2ya_0/(1+y^2)$. In fact $s\coth s$ is increasing since $\sinh s\cosh s\ge s$, and is at most $1+s^2/3$ since $(1+s^2/3)\sinh s-s\cosh s$ has derivative $s(s\cosh s-\sinh s)/3\ge0$. Now use $\pi^2<12$. The lower bound here is

$$
 (1-8X/\pi^2)\frac{y}{1+y^2}
       +\tau\big(8\alpha y-2^{8000}\min(y,1)\big).
$$

For large $y$ the last error can be bounded more sharply. In §4, $|t'|\le4\pi e^{-\pi y}$ for $y\ge1$, so the error $2^{8000}\min(y,1)$ can there be replaced by $2^{8002}e^{-\pi y}$. For $y\ge10000$ this is less than 1. For $0\le y\le10000$ the first term alone dominates the error multiplied by $\tau$, since $1-8X_0/\pi^2>1/10$. Thus both edges satisfy (15). The left side vanishes on $y=0$ and equals $8\alpha\tau y+O(1)$ uniformly as $y\to\infty$. The harmonic minimum principle on rectangles proves (15).

Consequently $\Phi_X''(x)\ge4\tau$ on the real segment by the Cauchy–Riemann equations. Its endpoint derivatives are $-p^2X$ and $X_0-X$. There is a unique minimum $r_X\in[0,1]$, with derivative zero even at the endpoint cases. Write $F(X)=\Phi_X(r_X)$. In particular $L(0)=L'(0)=0$ and $L(r)\ge2\tau r^2$ on this interval. Integrating (15) gives

$$
 \Re\Phi_X(x+iy)\le\Phi_X(x)-2\tau y^2 .                            \tag{16}
$$

Shift $B_1$ to $\Re r=r_X$. Taylor expansion there gives uniformly

$$
 B_1(X)=\frac{e^{m F(X)}}{\sqrt{2\pi m\Phi_X''(r_X)}}(1+o(1)).
                                                                         \tag{17}
$$

Indeed with $y=s/\sqrt m$ the rescaled integrand after extracting the exponential is bounded by $e^{-2\tau s^2}$, and on any fixed bounded $s$ interval the Taylor remainder in the exponent is $O(|s|^3/\sqrt m)$ by compactness. This proves uniform relative convergence since the second derivatives are also bounded above.

### 7.2. Comparison below the cutoff

For any $\epsilon>0$, for large $m$ we have

$$
 |B_J(X)|\le C_h e^{\epsilon m/2} B_1(X)\quad(0\le X\le X_0).
                                                                         \tag{18}
$$

To see this choose $b>0$ smaller than half the distance of the allowed $h$ interval to either endpoint. Shift the integral with multiplier $1/(h-r)$ to a vertical line at distance at least $b$ from $h$ and within $2b$ of $r_X$. If $|r_X-h|<b$ choose $h+b$, otherwise use $r_X$. By a uniform bound on $\Phi_X''$ we may make the real phase there at height zero at most $F(X)+\epsilon/4$. Equation (16) bounds the shifted integral by $O_b(m^{-1/2})e^{m(F(X)+\epsilon/4)}$. The choice of $b$ depends only on $\epsilon$ and the fixed compact interval. The only possible residue occurs for $r_X<h$, and has modulus

$$
 e^{m(L(h)-pXZ(h))}\le C_h e^{m F(X)}
$$

since $L(r_X)\ge0$ and $Z(r_X)\le Z(h)$. As $C_h\ge1$, (17) proves (18).

### 7.3. The tail after dilation averaging

For $X>0$ the sign and comparison in (14) reduce by substitution to the partial integrals
$\int_0^X t^{m-1/2}B_J(t)\,dt$ with common factor $1/(2X^{m+1/2})$. To compare size put $U_J(t)=(ep t)^m B_J(t)$ and $g(s)=1+\log s-s$. On the line $\Re r=1$, the multipliers are uniformly bounded. For $t\ge X_0$ the real phase including the normalization of $U_J$ is bounded by

$$
 g(tu)-\tau-4\tau y^2
 \le H-\tau(4-\pi^2/6)y^2-\frac{2\tau}{X_0}(t-X_0)u,\qquad
 H=g(X_0)-\tau .
$$

This follows from the tangent to $g$ at $X_0$, and $1-u\le\pi^2y^2/12$. Integrating first in $t$ and using $1/u=O(1+|y|)$ yields
$\int_{X_0}^\infty |U_J(t)|\,dt/\sqrt t=O(e^{mH})$ for both multipliers.

The function $G(t)=\log(ep t)+F(t)$ equals $H$ at $X_0$ because $r_{X_0}=1$, and its left derivative there is $1/X_0-pZ(1)<0$ by stationarity (or implicit differentiation using strict convexity). On a fixed closed subinterval of $(0,X_0)$ it exceeds $H$ by a positive constant. By (17) the positive integral $V=\int_0^{X_0}U_1(t)\,dt/\sqrt t$ therefore dominates both absolute tails by an exponential factor. For any upper limit $X\ge X_0$ the partial integral for the constant multiplier is at least $V/2$ and the absolute value for the pole multiplier is at most $(C_h e^{\epsilon m/2}+1)V$ by (18). Their ratio is at most $C_h e^{\epsilon m}$ for large $m$. Below $X_0$ (18) suffices directly. This proves (14) for positive arguments. At $X=0$ use the definitions directly. We will also need, for some constant $c_1>0$,

$$
 A_1(X)\ge c_1m^{-3/2}e^{-mX}\qquad(0\le X\le1),                    \tag{19}
$$

since $F(t)\ge-t$ by $L\ge0,\ pZ\le1$ on the real segment, and $\int_0^1 v^{2m}dv=1/(2m+1)$.

## 8. Contradiction at every maximizing scale

When $t_0\ge9/10$, (3) and monotonicity give a unique $c$ with $q^2Z(c)=t_0$ in a fixed compact subinterval of $(0,1)$. Indeed $q^2Z(1/4)=q^2(1+\sqrt2)/3<9/10$ and $1/[p(1-\delta)]<q^2Z(1)$. Use this compact range in (9)–(14), fixing $\gamma$ before taking $\epsilon=\gamma/2$. By (9),(10),(12) for $J=1$,

$$
 0\le\int A_1(X(\xi)/q^2)\,d\nu(\xi)\le2e^{-\gamma m}.              \tag{20}
$$

For the pole multiplier, (12)–(14) imply

$$
 \int_0^1 v^{2m}T(t_0/v^2)\,dv\le 2e^{-\gamma m}/C_h+2e^{-\gamma m/2}.
$$

But on $1-1/(4m)\le v\le1$, (4) bounds the integrand below by $e^{m(1-v^{-2})}\ge e^{-2}$ for $m\ge1$. This is impossible for large $m$.

For $t_0<9/10$ use (20) with the constant multiplier. Fix $0<b<\min(1,\gamma/2)$. On $X(\xi)\le b$, (19),(20) imply $\nu$-mass at most $2c_1^{-1}m^{3/2}e^{-(\gamma-b)m}$. On the complement the integral of $K_{1/t_0}$ is at most $2e^{-mpb/9}$ by (11) at $s=1$ and $1/t_0-1>1/9$. Thus $\int K_{1/t_0}\,d\nu=o(1)$, contradicting (11) at $s=1/t_0$, where the value is $t_0^m+1$.

All parameters are fixed independently of the configuration. Both contradictions are uniform, proving (1) and the negative answer in §1. There is no remaining realizability gap for the rate asked on the card. The best attainable rate below this bound and the existence of trial realizations at lower densities are outside this conclusion.

## 9. Scope of the verification

The companion program checks finite identities and bounds in the derivation, including exact polynomial identities for the packets, rational margins for the complex window and tilt, the saddle and tail inequalities, the residue normalization and the final exponent conversion. Its rational enclosures for $\pi$ use the alternating arctangent series and $\pi/4=4\arctan(1/5)-\arctan(1/239)$ (the tangent addition law, with both sides in the first quadrant). For $\log2$ it uses the positive series for $2\operatorname{arctanh}(1/3)$ with a geometric tail. Natural logs are used except where base two is displayed. The program does not formalize the complex analysis, limit arguments or theorem quantifiers. These are proved above for expert review.
