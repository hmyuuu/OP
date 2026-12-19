# Moving means and bounds on the maximum at the random phase band edge

## Result and remaining question

Use the ensemble in [PC-90338](https://github.com/OpenRSI-Foundation/physics-commons/issues/3126). Thus $M=W^2$, the diagonal vanishes, and independent uniform phases divided by $\sqrt{2W}$ occupy the upper triangle at cyclic distances $1,\dots,W$, with Hermitian reflection. Put

```math
 s=W^{2/5},\quad K=M/s^3,\quad L=\log K,\quad
 A_0=(8\,3^{1/4}\pi^{3/2})^{-1},\qquad c_0=8\sqrt3/5.
```

Define $`b>0`$ by $`KA_0 b^{-3/8}\exp(-c_0b^{5/4})=1`$ and $a=(2\sqrt3 b^{1/4})^{-1}$. Write $N(z)$ for the number above $E(z)=2+s^{-2}(b+az)$, and $D(z)$ for the same count in one principal interval of length $\lfloor M/n\rfloor-2W$, $n=\lfloor W^{1/5}\rfloor$.

**Theorem (partial answer).** For every fixed real $z$,

```math
 \boxed{\qquad \mathbb E N(z)\ \longrightarrow\ e^{-z},\qquad
                n\mathbb E D(z)\ \longrightarrow\ e^{-z}.\qquad} \tag{1}
```

Consequently **the Gumbel law alone for this ensemble at all the specified thresholds would imply the entire joint Poisson assertion**. Equivalently the sole remaining test can be taken to be

```math
                 n\mathbb E(D(z)-1)_+\longrightarrow0
                        \quad\text{for every fixed }z.                 \tag{2}
```

In particular $\liminf\Pr(N(z)=0)\ge\exp(-e^{-z})$. I do not establish (2).

**Further bounds.** Sections 11–14 show that the rescaled maximum satisfies $`Z_{\max}=O_{\Pr}(\log\log K)`$, with the explicit two one-sided bounds (25). This improves the proposal's $o_{\Pr}(\log K)$ accuracy in this coordinate. Section 15 gives a sufficient condition for the full result involving only rational integrals of finite cubic maps. The distinction between the bounded ratio proved in (27) and the sharper, unproved estimate (39) matters for excluding multiple extremes in one interval.

The comparison is with Zhang and Cui's [pinned research note](https://github.com/DelicateNorman/localized-band-edge/blob/edb821b04b1e80825ddf7286389bdcc797903bc1/proof.md), especially §§1–20, 23–33 and 35–36. Their fixed-level law, its tail and their logarithmic moment estimates do not give (1). The precision here is $o(1/K)$ for the normalized cumulative law at the moving argument. I use their one-face coefficients and smooth cut, with derivations included below. The additions are an arbitrarily high finite-order bandwidth expansion at growing tilt, interpolation **across bandwidths** to remove the complex-tilt loss, and a local inversion argument. No maximum comparison uniform in the level is assumed. For background see [Sodin, Theorem 1.2](https://doi.org/10.4007/annals.2010.172.2223), [Liu–Zou, §6](https://arxiv.org/abs/2604.20215), and the one-point prediction of [Fyodorov–Le Doussal](https://arxiv.org/abs/2610.27154).

## 1. Why compare bandwidths?

Let $w$ be an auxiliary integer bandwidth on a ring of $w^2$ sites. Throughout the comparison set

```math
 h=w^{-1/5},\quad S=h^{-2},\quad d=2w,\quad
 \alpha=H_w/(2\sqrt{1-1/d}).
```

Also use $\alpha$ for a spectral variable. Write $\nu_w$ for the mean empirical **probability** measure of this matrix. The transform used below is

```math
 F_w(t)=S^3\int_{|\alpha|\le 2} e^{2S^2t(\alpha-1)}\,d\nu_w(\alpha).
```

The remote cutoff is harmless, as proved in §3. Let $L$ tend to infinity, with $h\le e^{-\epsilon L}$ for some fixed $`\epsilon>0`$. Use

```math
 t=u+iv,\qquad c L^{1/5}\le u\le C L^{1/5},\quad |v|\le C L^{1/5}.       \tag{3}
```

Constants may depend on this rectangle and $\epsilon$. Write $\mathcal P$ for a bound by a fixed polynomial in $1+L$ whose degree and multiplier can change from line to line and may depend on a fixed expansion order.

Here is the estimate we will prove. For every fixed positive integer $J$,

```math
 F_w(t)=F(t)+\sum_{j=1}^{J-1}h^j f_j(t,L)
                   +O_J(\mathcal P h^J e^{C_* L}+e^{-2L}).             \tag{4}
```

The coefficients are common to all eligible $w$. Crucially, $`C_*`$ is independent of $J$. At real $t=u$ the bound for $J=1$ can be taken to be

```math
 |F_w(u)-F(u)|\le \mathcal P h F(u)+O(e^{-2L}).                        \tag{5}
```

The leading series on the right half-plane (powers on the principal branch) is

```math
 F(t)=\frac{1}{2\sqrt\pi\,t^{3/2}}
       -\sum_{g\ge1}\frac{u_g t^{(5g-3)/2}}{\Gamma((5g-1)/2)},\qquad
 u_0=1,\quad
 u_g=\frac{25(g-1)^2-1}{48}u_{g-1}
                -\frac12\sum_{i=1}^{g-1}u_i u_{g-i}.                  \tag{6}
```

In particular all summands at real $u$ are positive.

To see the gain, specialize $L=\tfrac45\log W$, so $W^{-1/5}=e^{-L/4}$. Choose $\epsilon=1/10$, and then a fixed $J$ so large that the error in (4) is $O_J(e^{-L})$. Evaluate the same polynomial at the $J$ bandwidths $w_i=\lceil i\sqrt W\rceil$, $1\le i\le J$. Their $h$ values divided by $e^{-L/8}$ tend to the distinct numbers $i^{-1/5}$. At these points the polynomial has modulus at most $2F(u)+O_J(e^{-L})$ by positivity of the measure and (5). The fixed Vandermonde inverse in the rescaled variable stays bounded. Thus at $h=W^{-1/5}$ the difference from its constant term is $O_J(e^{-L/8}(F(u)+e^{-L}))$. We have proved, subject to (4)–(6),

```math
              |F_W(t)-F(t)|\le O_{c,C}(e^{-L/8}F(u)+e^{-L}).          \tag{7}
```

Estimating just the first error term at complex $t$ by absolute values would limit the available Fourier window. The interpolation gives (7) for every fixed $C$.

## 2. Walk representation

Let $U_n(\cos x)=\sin((n+1)x)/\sin x$, $`\gamma_n=\int U_n\,d\nu_w`$. Put $b_0'=1$, $b_1'=0$, $`b_n'=\gamma_n-\gamma_{n-2}/(d-1)`$ for $n\ge2$. The recursion for nonbacktracking walks subtracts $d$ reversals at length two and $d-1$ choices at each subsequent extension. It gives $b_{2r}'$ as the number per start of balanced, linearly nonbacktracking closed walks of length $2r$ divided by $(d-1)^r$. Here balance means equality of the two directed counts on each bond, by integration of the phases. Odd terms vanish. Backtracking at the initial corner is allowed. Up to any fixed multiple of $S^2L^{1/5}=o(w)$ steps the walks lift uniquely to the line, since the total possible displacement is $o(w^2)$, also precluding spurious identifications modulo $w^2$.

For $`r>0`$ pair each step to an opposite step on the same bond. Gluing the polygon sides with these pairings gives a connected oriented one-face map rooted at the starting corner. Its abstract vertices have integer labels, the starting label zero. Only identifications forced by the pairing are made before assigning labels. All rotations are fixed by the face permutation and pairing. A vertex of degree one forces reversal, so only the root can be a leaf. In particular genus zero is impossible. Suppress unmarked bivalent vertices into chains of **positive** length, keeping the root whatever its degree. Call this reduced rooted map $Q$. It has cycle rank $2g$, $g\ge1$, and

```math
 E=6g-1-d_0,\quad V=4g-d_0,\quad
 d_0=(\deg(\mathrm{root})-1)+\sum_{i\ne\mathrm{root}}(\deg i-3)\ge0 .
```

For $d_0=0$ there is a leaf and all other vertices are cubic. We call these maximal schemes. Every $Q$ arises by contracting a forest of $d_0$ edges in one of them. Indeed insert a root stub if necessary in the marked corner and resolve larger degrees by planar trees with the given cyclic orders. Conversely contraction with the corner tracked determines the reduced map. Rooting removes automorphisms since a fixed dart forces all darts fixed. Deleting a maximal scheme's leaf and suppressing its neighbour gives a cubic one-face core with a distinguished directed edge, the order at the suppressed vertex choosing its direction. This is reversible. With $v=4g-2$ core vertices the number of maximal schemes is bounded by

```math
               3v(3v-1)!!/(3^v v!)\le (C g)^{2g}.
```

This follows by labeling the vertices, pairing the darts of fixed three-cycles and dividing out the free action of vertex permutations and cyclic rotations on connected rooted maps.

For the uniform walk on $`\{\pm1,\ldots,\pm w\}`$ let $p_l(x)$ denote the $l$-step mass. A labeling of a subdivided scheme has weight $d^{-r}$ for legal steps. The two other factors needed for an **exact** count are
* $(d/(d-1))^r$ for the normalization,
* a function $B(\pi)$ of the equality partition $\pi$ of **all** subdivided vertices. It is zero if the face has a loop step or an immediate reversal away from the start after identification. Otherwise it is $`\prod_e 1/m_e!`$, where $m_e$ is the number of abstract unit edges on the same unordered physical bond $e$.

Indeed there are exactly $`\prod_e m_e!`$ matchings of such a word. This rule also defines $B$ on arbitrary partitions, with $0\le B\le1$. With the identity partition on a subdivision having no loops or parallel unit edges it is one. The weighting keeps the corrections from multiple matchings and illegal steps separate from the walk kernels.

A useful crude majorant for the mass at genus $g$ without either extra factor is

```math
             S^{-2}\frac{(Cg)^{2g}}{(5g-2)!}(r/S)^{5g-2},
              \qquad r\ge 2g,                                      \tag{8}
```

with zero below that range. To see this, expand to maximal schemes, allow zero lengths forming a forest and extend that forest to a spanning tree. Tree chains sum to one, and each chord of length $l$ costs at most $C/(w\sqrt l)$. This estimate follows by Fourier inversion with $\phi(x)=w^{-1}\sum_{j=1}^w\cos(jx)$. Near zero $|\phi|\le e^{-cw^2x^2}$, on $c\le w|x|\le C$ the sinc limit has modulus bounded away from one, and farther out to $\pi$ use $\pi/(w|x|)$ for $l\ge2$. The case $l=1$ is direct. Summing lengths is bounded by the coefficient of $z^r$ in $C^{6g}(1-z)^{-(4g-1)}[z(1-z)^{-1/2}]^{2g}$ times $w^{-2g}$. This absorbs tree choices and uses $`l^{-1/2}\le C[z^{l-1}](1-z)^{-1/2}`$. The binomial coefficient and $w^{2g}=S^{5g}$ give (8). In particular the genus sum is at most $S^{-2}\exp(C(1+(r/S)^{5/3}))$ by Stirling. These bounds apply to line maps at every length.

## 3. Cutting off genera and the heat contour

Write $T=S^2t$, $`N_*=S^2 L^{1/5}`$. The Chebyshev expansion of $e^{2T(\alpha-1)}$ has coefficients

```math
 c_n=\int_{\Re p=p_0,\ |\Im p|\le2\pi}
 (1-e^{-p})\exp[2T(\cosh(p/2)-1)-np/2]\frac{dp}{4\pi i} .              \tag{9}
```

All vertical contours run upwards. This follows by Laurent expansion with variable $e^{p/2}$ and the identity for $U_n$. The contour can be shifted to any $p_0\ge0$. Integration by parts replaces $(1-e^{-p})$ by $(n+1)e^{-p/2}/T$. For $0\le p_0\le1$ the real part of the heat exponent is bounded by $`C N_*p_0^2-cN_*(\Im p)^2`$ by completing a square. Taking $p_0$ a small multiple of $`\min((n+1)/N_*,1)`$ gives

```math
       |c_n|\le C(n+1)N_*^{-3/2}
                 e^{-c\min(n^2/N_*,n)}.                              \tag{10}
```

For $`n>A N_*`$ with $A$ sufficiently large a fixed larger shift gives $|c_n|\le e^{-4n}$.

We can integrate the expansion through $`A N_*`$ against the **uncut** measure, with exponentially small error in $`N_*`$. On $[-2,2]$ this follows from $|U_n|\le(n+1)4^n$. On $`|\alpha|>2`$ write $|\alpha|=\cosh y$, $y\ge\mathrm{arcosh}2$. There $|U_n|\le(n+1)e^{ny}$ and $U_{2l}\ge e^{2ly}$ for $`l=\lceil 2 A N_*\rceil`$. Also $U_{2l}\ge-(2l+1)$ everywhere. By (8) and the geometric recursion for $\gamma$, $`\gamma_{2l}\le e^{o(N_*)}`$ since $`(N_*/S)^{5/3}=o(N_*)`$. This bounds both the integral of the polynomial outside the cutoff and $`\nu_w(|\alpha|>2)`$ by $`e^{-c'N_*}`$, after absorbing polynomial factors. In particular even multiplication by $w^2$ leaves the latter negligible.

Insert the recursion $`\gamma_{2k}=\sum_{r+j=k} (d-1)^{-j} b_{2r}'`$. We may now retain only $g\le G=\lfloor A_1 L\rfloor$ and extend $r,j$ to infinity on the line for these genera, including $r=0$ separately, with error $O(e^{-3L})$ in $F_w$. Here and below cutoff constants can be made sufficiently large depending only on (3) and $\epsilon$. Details of the uniform tails are as follows.

* Up to $`k\le A N_*`$, summing (10) with (8) for $`r>R S L^{3/5}`$ costs $O(e^{-4L})$ for large $R$. In the variable $x=r/S$ the exponent is bounded by $C(1+x^{5/3})-c_A x^2/L^{1/5}$, and $`S^3 S^{-2}(2r+2j+1)N_*^{-3/2}`$ is at most $\mathcal P(1+x)(1+j)/S$. The sum in $j$ is geometric and $(d/(d-1))^r=1+o(1)$. At $x\le R L^{3/5}$, (8) for $`g>A_1 L`$ has a geometric tail as small as desired on the exponential scale, by the factor $(C_R L/g)^{3g}$ for $x\ge1$ and by setting $x=1$ for $`x<1`$.
* For $g\le G$ and $`k>A N_*`$, (8) has at most $\exp(O(L\log(k+2)+L\log(L+2)))$ growth, apart from the factor $\exp(O(k/w))$ from normalization. This is absorbed by $e^{-4k}$, uniformly also for arbitrarily large $w$.

Define $Z_g(p)$ as the rooted sum at genus $g$, with all $r$ included, using the first weight $d^{-r}$, the factor $B$, and $e^{-pr}$, **without** the normalization correction. Set

```math
 \delta=\log(d/(d-1)),\qquad \rho_g=5g-1,\qquad
 q_g=\sqrt{2\rho_g/u}\quad(g\ge1).
```

By (9) the contribution of $g$ is

```math
 S^3\int_{\Re p=q_g/S,\ |\Im p|\le 2\pi}
   \frac{(1-e^{-p})\,e^{2T(\cosh(p/2)-1)}}{1-e^{-p}/(d-1)}
                  Z_g(p-\delta)\,\frac{dp}{4\pi i}.                   \tag{11}
```

All interchanges are absolutely convergent since $`q_g/S>\delta`$. For $r=0$ replace $Z_g$ by $1$ and use $q_0=u^{-1/2}$. For this term the apparent prefactor $S$ after rescaling $q=Sp$ cancels because the term $p$ in the amplitude is odd against the even exponential. More explicitly take the even part of $(1-e^{-p})/(1-e^{-p}/(d-1))$ on the full contour, using reflection and a shift through zero. It starts with $-(1/2+O(w^{-1}))p^2$. The constant term after rescaling is

```math
                \int_{\Re q=q_0} -\frac{q^2}2 e^{tq^2/4}
                                    \frac{dq}{4\pi i}
                      =\frac1{2\sqrt\pi\,t^{3/2}} .
```

## 4. A lattice kernel expansion

Here are details controlling the discretization to **any fixed order**. They are important since a relative $o(1)$ estimate for the Green function does not justify (7).

For $q=q_g+iy$, $g\le G$, $|y|\le B_1L^{2/5}$, put $P=h^2q-\delta$ and

```math
 G_P(x)=\sum_{l\ge1}e^{-Pl}p_l(x),\quad
 \Phi_q(Y)=\frac{\sqrt{3/2}}{\sqrt q}\,e^{-\sqrt{6q}|Y|}.
```

We use positive-real-part square roots. $q$, $1/q_g$ are polynomially bounded. On $x\ge0$ the following decomposition holds for any fixed order $J$:

```math
 h^{-4}G_P(x)= a(h,q)e^{-\beta(h,q) h^6 x}
       + h\sum_{j=0}^{J-1}h^j R_j(x/w,q)
       + O_J(\mathcal P h^{J+1}e^{-c x/w}).                         \tag{12}
```

The first term is analytic in $h$ at zero, with $a(0,q)=\sqrt{3/2}/\sqrt q$, $\beta(0,q)=\sqrt{6q}$. The analytic functions are bounded by $\mathcal P$ on a disk of radius at least $1/\mathcal P$ and their changes are $O(\mathcal P |h|)$ on a smaller such disk. The $R_j$ are piecewise smooth with possible separate values at nonnegative integers. On each open unit interval their derivatives up to any prescribed finite order have one-sided limits and bounds $\mathcal P e^{-c x/w}$ in the argument $x/w$, and the values at integers have the same bound. One can prescribe the derivative order before constructing (12). For either a specified length one or two the scaled kernel has only the short part (terms with the prefactor $h$). For lengths at least three subtract the two short kernels. Negative $x$ follows by reflection.

**Proof of (12).** Use the Fourier variable $v=w$ times the usual frequency and $\eta=1/w=h^5$. The characteristic function is

```math
 \varphi_\eta(v)=\frac{\eta}{2}
       \left(\frac{\sin((1+\eta/2)v)}{\sin(\eta v/2)}-1\right)
```

with removable values understood. Remove the first $m$ positive lengths, where $m$ is a sufficiently large fixed integer. The remaining multiplier is $z^{m+1}/(1-z)$ with $z=e^{-P}\varphi_\eta(v)$. Shift the interval $[-\pi w,\pi w]$ up by a small constant $ic$ using $e^{ivx/w}$. The sides cancel by periodicity. There is just one pole crossed, $v=i h\beta(h,q)$. Indeed away from zero on compact intervals use the sinc limit and a sufficiently small strip. At large $|\Re v|$ the modulus of $\varphi_\eta$ is at most $C/(1+|\Re v|)$ in the strip. Near zero $\varphi_\eta(v)=1-(1+O(\eta))v^2/6+O(v^4)$, so the analytic implicit equation in $v^2$ gives the two simple roots, with opposite imaginary signs. Dividing the root square by $h^2$ leaves a nonzero leading term $6q$ for $\beta^2$, since $\delta=O(h^5)$. The residue including Fourier normalization, after scaling, has amplitude $-ih/\partial_v z$ at that root. This gives the stated analytic term and bounds by the convergent local power series, shrinking the disk by polynomial factors in $|q|+1/q_g+1$.

On the shifted line the denominator is bounded away from zero. Taylor expand in $P$ and $\eta$ at zero to order at least $J$, then substitute $P=h^2q-\delta$. For precision, along the real $\eta$ segment from zero to $1/w$ the derivatives of order $k$ of $\varphi_\eta$ are bounded by $C_k(1+|\Re v|)^{k-1}$ there, by the sine formula with $\eta v/\sin(\eta v/2)$ on a compact strip. The same estimates and compact convergence keep the denominator separated throughout the expansion. Derivatives of the multiplier of total order at most $J+1$ are bounded by $C_{m,J}(1+|\Re v|)^{-m-1+J+1}$, by the product and quotient rules. Take $m$ large enough to integrate after all prescribed differentiations in $x/w$ and to extend coefficient integrals to the infinite shifted line at cost $O(\mathcal P h^J e^{-cx/w})$ before the outer $h$. This proves the smooth short-range assertion for the remainder of the length series.

For fixed lengths $l\le m$, inclusion-exclusion of zero steps expresses $p_l(x)$ as $(2w)^{-l}$ times a signed binomial sum of the counts for $i\le l$ unrestricted steps in $[-w,w]$. For $i=0$ this is $1_{x=0}$, and for $i\ge1$ it is

```math
 \sum_{j=0}^i(-1)^j {i\choose j}
   {x+(i-2j)w-j+i-1\choose i-1}_{+},
```

where the binomial is zero if the top is less than $i-1$. This follows by expanding $(1-z^{2w+1})^i/(1-z)^i$. Writing $D=x+(i-2j)w$, the polynomial binomial already vanishes for $`1\le D<j`$, and for $D=0$ that point can be treated separately. Thus $w p_l(x)$ is polynomial in $1/w$ with piecewise polynomial coefficients in $x/w$, on the integer mesh, supported on $[0,l]$ for $x\ge0$. Multiplication by $e^{-Pl}$ proves the rest of (12).

One useful consequence, including on the real axis, is

```math
          h^{-4}G_{\Re P}(x)
            \le (1+\mathcal P h)\Phi_{(1-\mathcal P h)q_g}(h^6x).    \tag{13}
```

The exponent is slightly decreased here so the bound holds at **all** distances. This follows from (12) since the short part decays on the faster scale $x/w$ and $q_g$ is between inverse polynomial and polynomial bounds.

## 5. Summing graphs with a bounded number of identifications

For a connected graph $Q$ with one vertex fixed at zero put

```math
 K_Q=\int \prod_{ij\in E(Q)} e^{-|y_i-y_j|}\prod_{i\ne *}dy_i,\qquad
 I_Q(q)=\int \prod_{ij\in E(Q)}\Phi_q(y_i-y_j)\prod_{i\ne *}dy_i .
```

Integrability follows by keeping a spanning tree. The pin is immaterial by translation. For real $`q>0`$, scaling gives

```math
 I_Q(q)=(\sqrt{3/2})^E(\sqrt6)^{1-V}K_Q\,q^{-(E+V-1)/2}.              \tag{14}
```

This continues to $`\Re q>0`$ by analyticity. Let $`H_g=\sum_{Q\ {\rm maximal}} I_Q(1)`$, so the corresponding sum at $q$ is $`H_g q^{-\rho_g}`$.

We prove on the short contour of §4 that

```math
 S Z_g(P)= H_g q^{-\rho_g}
              +\sum_{j=1}^{J-1}h^j A_{gj}(q)
              +O_J(\mathcal P h^J H_g q_g^{-\rho_g}) .                \tag{15}
```

Only independence of the coefficients from $w$ is needed. Moreover the absolute bound $`S|Z_g(P)|\le(1+\mathcal P h)H_g q_g^{-\rho_g}`$ applies for all imaginary parts by majorizing at the real part.

First consider an unrestricted sum (omit $B$). Each chain sums to $G_P$ and each unpinned vertex to counting measure. After removing $h^4$ per edge and using mesh $h^6$ per free vertex the power outside the normalized sum, including $S$, is $h^{4E-6(V-1)-2}=h^{2d_0}$. The bound (13) and comparison on mesh cells give a factor $1+O(\mathcal P h)$ times $`I_Q(q_g)`$ for the normalized sum. Indeed log variations on a cell are $O(E\sqrt{q_g}h^6)$, and the change of scale costs $(1-\mathcal P h)^{-O(E)}$. Contracting $d_0$ edges of a forest increases $K$ by at most $(C(g+1))^{d_0}$ up to a constant. Reinsert each missing variable within $1/(g+1)$ of its component representative, costing a bounded total change in edge variation. This works for arbitrary vertex identifications as well if the compared graphs keep the same edges, including resulting loops. The factors of $q_g$ in (14) cost at most a polynomial per contraction. There are at most $\binom{6g-1}{d_0}$ choices from each maximal scheme. Thus all $2d_0\ge J$ can be discarded with the error claimed in (15), and the absolute bound follows. All such estimates use $\mathcal P h=o(1)$.

For the remaining $d_0$, expand the function $B$ by inversion on the partition lattice of the subdivision:

```math
 B(\pi)=\sum_{\sigma\le\pi} c(\sigma),\qquad
 c(\sigma)=B(\sigma)-\sum_{\tau<\sigma}c(\tau).
```

Here $\sigma\le\pi$ requires that every equality specified by $\sigma$ holds. Rank $k$ is the number of vertices minus the number of classes. At fixed rank $k$ at most $2k$ vertices are in nonsingleton classes, hence $|c(\sigma)|\le C_k$. Truncate at $`k<k_*=\lceil J/2\rceil`$. The pointwise error is bounded by $C_J$ times the number of rank $`k_*`$ partitions below $\pi$. Indeed the error vanishes for lower ranks, and otherwise every lower partition extends to one of rank $`k_*`$ below $\pi$, with a bounded number of subpartitions per extension. This avoids a power of the length in the truncation error.

To sum a rank $k$ condition, promote each of its nonsingleton vertices interior to chains to a new bivalent vertex. If $l$ vertices are promoted, $l\le2k$. Choose their chains, order on each chain, the other involved vertices and the partition among them. There are at most $\mathcal P$ choices for fixed $k$ since $g\le A_1L$ (orient each chain once for enumeration). Positive sublengths then specify their exact locations without any further counting factor. Impose the $k$ identifications. In the new graph $E$ increases by $l$ and $V$ changes by $l-k$, giving the outside power

```math
                       h^{2d_0+6k-2l},\qquad 6k-2l\ge 2k.             \tag{16}
```

The normalized integral changes by at most $\mathcal P$ for these fixed modifications. For splits this follows by integrating the inserted variables along an edge, using that the $(l+1)$-fold convolution of $e^{-|x|}$ is at most $C_l(1+|x|)^l e^{-|x|}$ (split the integral at $0,x$ and induct). Moments of the total variation of order $l$ cost $O_l((V+l)^l)$ by rescaling all variables in $K_Q$. For identifications use the reinsertion bound above. This proves the required truncation estimate including for the unsigned rank $`k_*`$ remainder.

For retained conditions one must keep $c(\sigma)$ exactly. Classify each segment after promotion, before identification, as length $1$, $2$, or $\ge3$. These data suffice to compute $B(\tau)$ for every $\tau\le\sigma$. All remaining internal vertices are singleton and distinct. A segment of length at least three has no repeated bond involving its internal vertices and cannot reverse at or across one of its ends, even if the endpoints coincide. A reversal at a junction requires equal neighbouring labels, which can be checked using a fresh singleton for each internal vertex of a length-two segment. Loops and coincident bonds are detected by the same data. Hence one may use the three length-restricted kernels of §4. The identity partition for a maximal scheme with every segment long has coefficient one.

We give the summation details for the normalized graph with these kernels. In particular, using an ordinary Riemann approximation just once would be insufficient. Write $\Delta=h^6$, $`b_*= \sqrt{6q_g}`$ and $`a_*=\sqrt{3/2}/\sqrt{q_g}`$. Use (12) in each kernel. An unrestricted long exponential has amplitude at most $`(1+\mathcal P h)a_*`$ and decay rate at least $`(1-\mathcal P h)b_*`$ in the mesh coordinate $\Delta x$, since $\Re\sqrt q\ge\sqrt{q_g}$. Each localized term costs an additional $\mathcal P h$ and decays as $e^{-c\Delta |x|/h}$. The pointwise error costs $\mathcal P h^{J+1}$ relative to the same slow majorant. For each segment a long exponential is available only for the class $\ge3$. There are at most three choices of class for a localized term. Thus summing the errors or terms with $\ge J$ localized segments costs at most $`\mathcal P h^J I_Q(q_g)`$ for the modified graph, by the binomial bound and the mesh comparison above. For fewer such segments there are only polynomially many choices. Their coefficients $c(\sigma)$ are bounded uniformly.

For clarity, the remaining lattice sums can be expanded by ordered gaps as follows.

1. Order the vertices by integer position, breaking ties by a fixed total ordering of the vertices. The $V-1$ consecutive gaps $m_i$ in lattice units are independently constrained by $`m_i\ge e_i`$, where $e_i=0$ or $1$ according to the tie rule. The pin fixes translation. For this ordering let $d_i$ count all edges crossing gap $i$, so $1\le d_i\le E$. The comparison integral on this ordering is exactly

```math
                    a_*^E\prod_i(b_*d_i)^{-1}.                        \tag{17}
```

The sum of (17) over orders is $`I_Q(q_g)`$, avoiding any factorial loss. Empty products also cover a single vertex.
2. Mark a gap if at least one localized edge crosses it. For each unmarked gap the mesh sum equals

```math
              \frac{\Delta \exp(-\beta d_i\Delta e_i)}
                               {1-\exp(-\beta d_i\Delta)} .
```

This has a removable value $1/(\beta(0,q)d_i)$ at zero. For a marked gap use decay $e^{-c\Delta m_i/h}$, giving a mesh sum $\le C h$, a cost $\mathcal P h$ relative to (17). Thus orderings with at least $J$ marked gaps contribute only to the stated error. With fewer than $J$, the product of all unmarked factors and long amplitudes has a Taylor expansion with remainder $O_J(\mathcal P h^J)$ relative to the corresponding factors of (17). Indeed on a disk of inverse polynomial radius the ratios of moduli to their comparison factors are each $\le 1+1/(1+E)$, by the bounds at zero and analyticity in (12), shrinking the disk by polynomial factors. Apply Cauchy's inequality to the product.
3. Suppose $`k'<J`$ gaps are marked. Put $`v_i=m_i/w`$ there, so the mesh is $\eta=h^5$ and the measure contributes $h^{k'}\eta^{k'}$ in front of the sum. The localized factors have arguments sums of consecutive $v_i$ in the ordered list of marked gaps. Long factors involving these gaps contribute $`\exp(-h\beta\sum d_i^{\rm long}v_i)`$. Taylor expand the latter to the desired order. The integral form of the remainder along real $h$, or the exponential Taylor formula with nonnegative real part of its decay parameter, bounds the error by $`\mathcal P h^J(1+\sum v_i)^{O_J(1)}`$ before multiplying by the localized decay. Each marked gap occurs in a localized argument, so the product has decay at least $e^{-c\sum v_i}$ up to polynomial factors. The same bounds hold for any fixed number of one-sided derivatives on the smooth pieces, taking $m$ in §4 sufficiently large. Localized loops with no crossed gaps use their value at zero.
4. To verify the resulting mesh expansion, use cumulative coordinates $`y_i=v_1+\cdots+v_i`$ with $y_0=0$. The lattice is unchanged by this triangular transformation. Partition by integer parts of the $y_i$ and the weak order of their fractional parts, including ties to zero. This decides all comparisons of $`y_i-y_j`$ with integers, including equality, and decides the strict or weak gap constraints. On each piece the distinct positive fractional parts satisfy $`0<t_1<\cdots<t_r<1`$, with grid spacing $\eta=1/w$. The summand on this open simplex has smooth one-sided extension to its closure using the chosen branches. Faces with ties use their own values. Iterated one-dimensional Euler–Maclaurin gives an expansion in integer powers of $\eta$ to arbitrary fixed order. Explicitly, sum first over $`0<t_1<t_2`$ with the endpoint terms for both endpoints omitted, then over $t_2$, and so on, ending at upper endpoint one. At each step the coefficients are endpoint derivatives and integrals with smooth dependence on the remaining coordinates. The remainder of the normalized one-dimensional sum through order $p-1$ is bounded by $C_p\eta^p$ times a bound on derivatives through order $p+1$, uniformly in the grid-aligned upper endpoint. Further normalized sums of this error cost at most one each. The extra factor from ties is $\eta^{k'-r}$. The derivative bounds sum over integer parts because of exponential decay in $y_{k'}$. Since $k'$ is bounded, comparison with the omitted marked factors of (17) costs only $\mathcal P$. This gives an error $O_J(\mathcal P h^J)$ relative to (17) by taking sufficiently many terms.

All coefficients so obtained depend on $q$ and the graph data, with no mesh-dependent endpoints. At order zero only maximal schemes with $k=0$ and exclusively long exponentials survive. Their gap products give (14). This proves (15).

## 6. Finishing the comparison estimate

By (14), a tree bound on $K_Q$ and the scheme count, $H_g\le (Cg)^{2g}$. Introduce

```math
                T_g(u)=\frac{2^{-\rho_g}H_g\,u^{\rho_g/2-1}}
                                            {\Gamma(\rho_g/2)} .
```

At the contour chosen in (11), Stirling gives

```math
   H_g q_g^{-\rho_g} e^{u q_g^2/4}\le \mathcal P T_g(u)
                        \quad(1\le g\le G).                           \tag{18}
```

For $u$ in (3), $T_g(u)$ is bounded by a polynomial in $g,L$ times $(CL/g)^{g/2}$. Thus the sum through $G$ costs at most $e^{C'L}$ and the tail is $O(e^{-4L})$ for sufficiently large $A_1$. The analogous estimate for $|T_g(t)|$ follows with the enlarged constant from (3).

In (11) set $p=q/S$. The bound on the heat exponent used for (10) is $C L^{1/5}q_g^2-cL^{1/5}(\Im q)^2$. Using $|1-e^{-p}|\le C |p|$ and the absolute bound in §5, truncation to $|\Im q|\le B_1 L^{2/5}$ costs $O(e^{-3L})$ after summation for sufficiently large $B_1$. Here $q_g^2=O(L^{4/5})$. For $r=0$ use the even amplitude of §3, bounded by $C|p|^2$. These tail bounds also apply to the leading Gaussian integrals below.

On the short contours, after extracting $S Z_g$, the other factors in (11) are

```math
 \frac{S(1-e^{-q/S})}{1-e^{-q/S}/(d-1)}
               \exp[2S^2t(\cosh(q/(2S))-1)]
              =e^{tq^2/4}(q+\cdots).
```

The multiplier of $e^{tq^2/4}$ is analytic at zero in $h$ with polynomial bounds on a disk of inverse polynomial radius by the Taylor series of $\cosh$ and $e^x$. The same holds with the even amplitude times $S^2$ for $r=0$. Expansion through order $J-1$ now gives (4) by (15) and (18). For the product one can, in particular, first replace the analytic multiplier by its polynomial using the absolute estimate for $S Z_g$, then apply (15) at the remaining orders. The only loss at complex tilt beyond (18) and polynomial factors comes from

```math
 |e^{tq^2/4}|\le
     \exp(u q_g^2/4+v^2q_g^2/(4u)),
```

so $`C_*`$ can be chosen independently of $J$. At real tilt the extra exponent vanishes. The bound is then $\mathcal P h$ times the sum of the positive leading terms for $J=1$, as in (5).

For the constant term we extended the contours back to full vertical lines and the genus sum to infinity, within the $O(e^{-2L})$ allowance. For $g\ge1$ the integral is

```math
 H_g \int_{\Re q=q_g} q^{1-\rho_g}e^{tq^2/4}\frac{dq}{4\pi i}
                      =T_g(t).
```

For real $`t>0`$, insert the Laplace integral for $q^{-(\rho_g-1)}$ and integrate the Gaussian, then use gamma duplication. Analytic continuation gives the result throughout $`\Re t>0`$. To complete (6) we need the coefficient identity $`H_g=-2^{5g-1}u_g`$. The next two sections include a derivation and identify the comparison density. They concern the leading term only.

## 7. Computing the one-face coefficients

The argument here follows the fixed-genus calculation of [Zhang and Cui, §§7 and 10–17](https://github.com/DelicateNorman/localized-band-edge/blob/edb821b04b1e80825ddf7286389bdcc797903bc1/proof.md). Define $`C_g=\sum_G K_G/|\mathrm{Aut}G|`$ over unrooted cubic orientable one-face maps of genus $g$. They have $v=4g-2$, $m=6g-3$. A loop at a cubic vertex would create a separate face. In a maximal scheme integrate the leaf variable using the mass-one kernel $\Phi_1$ (one can move the pin first). At the bivalent subdivision the convolution of two copies of $\Phi_1$ occurs. The kernel $\Phi_q$ has Fourier transform $(q+\xi^2/6)^{-1}$, so this replaces the distinguished factor by $`-\partial_q\Phi_q|_{q=1}`$. Summing both directions of each possible root edge divides by the automorphism order by orbit-stabilizer. Using (14) for the core gives

```math
                  H_g=2(5g-3)6^g 2^{-m} C_g.                        \tag{19}
```

We compute $C_g$ by two formal evaluations. To keep the formal variables distinct from the contour, use $`Q=k^2>0`$, coupling $\kappa$, and matrix size $N$. Let $R'=QI-R^2+V$ be expanded at $kI$ in the Hermitian white noise $`V=\sqrt{\kappa/N}\,\dot B`$, where $B$ has independent standard real Brownian components in an orthonormal trace basis. Only coefficients of $\mathcal L=N^{-1}\mathbb E\mathrm{Tr} R$ are used. With $\zeta=\sqrt{\kappa/N}$, $Y=(R-kI)/\zeta$ has Ornstein–Uhlenbeck drift $-2kY$ perturbed by $-\zeta Y^2$. At order zero use the stationary past convolution, then at every order convolve the forcing from lower orders with $`e^{-2kx}1_{x>0}`$. This defines stationary coefficients with finite moments of every order by Hölder's inequality. Itô's formula gives the generator identity coefficientwise, by truncating at any finite order. The normalized formal Gaussian expansion of

```math
              e^{-2k\mathrm{Tr}Y^2-(2/3)\zeta\mathrm{Tr}Y^3}\,dY
```

has the same identities by integration by parts. They determine every polynomial expectation by induction first on order and then on degree, since the unperturbed generator at degree $`j>0`$ acts by $-2kj$ plus lower degree. Equivalently we have the matrix weight $\exp[-(2N/\kappa)\mathrm{Tr}(R^3/3-QR)]$ expanded at $kI$.

**Resolvent evaluation.** For a smooth compactly supported perturbation $V$ with incoming value $R=kI$, the integrated trace of $R-kI$ equals, formally,

```math
 \sum_{j\ge1}\frac{(-1)^{j-1}}{j}
 \int \mathrm{Tr}\big(V(x_1)\cdots V(x_j)\big)
                   \prod_i P_k(x_i-x_{i+1})\,d^j x,\quad
 P_k(x)=e^{-k|x|}/(2k),\quad x_{j+1}=x_1 .                            \tag{20}
```

Indeed the variation solves $\delta R'+R\delta R+\delta R R=\delta V$. With $\partial_y T(y,x)=-R(y)T(y,x)$ and $T(x,x)=I$, the integrated variation pairs $\delta V(x)$ with $`\int_x^\infty T(y,x)^*T(y,x)\,dy`$. This is the diagonal of $(-\partial^2+Q+V)^{-1}$ by the factorization $`(\partial-R)^*(\partial-R)`$ and inverse kernel $`-1_{y>x}T(y,x)^*`$ of $\partial-R$. Expanding the inverse gives the variation of (20), and both vanish initially.

Average at fixed order, mollifying the white noise on scale $\epsilon'$ with a smooth compactly supported probability density and cutting off to a long interval. Divide by its length and let length tend to infinity first. On the left boundary errors have bounded integral at fixed mollification since iterated convolutions of the transient history have exponential decay times polynomials. The first past convolution converges in all finite moments as $\epsilon'\downarrow0$ by Gaussian isometry, the rest by Hölder. On the right each Wick pair identifies two spatial variables in the limit. After fixing one position per pair, differences within pairs have bounded support tending to zero and normalized mollified delta kernels. The product of $P_k$ is dominated by a constant times exponentials along a spanning tree of the collapsed cycle. This gives the same limit by dominated convergence.

At $j=2l$, Wick contraction of the indices pairs opposite sides with covariance $`(\kappa/N)\delta_{ad}\delta_{bc}`$ for entries $ab,cd$ per paired spatial delta. There is one spatial variable per edge, one free matrix index per map vertex and the normalized trace gives $N^{-2g}$ by Euler's formula. The $1/(2l)$ removes the root, leaving inverse automorphism weight. Therefore $\mathcal L$ is $k$ minus the sum over all nonempty one-face maps with weight $N^{-2g}\kappa^l/|\mathrm{Aut}|$, integrated with one $P_k$ per successive pair of edge positions at each vertex, one position pinned.

At fixed $g\ge1$ prune trees and suppress bivalent vertices, leaving finitely many schemes of minimum degree three since $E-V=2g-1$. A corner with its ordered planar attachments has kernel $`P=P_k+\kappa P(0)P_k*P`$ by taking the first attached edge, whose far end has coincident arguments. Hence $`P(x)=e^{-m_0|x|}/(2m_0)`$ with $`Q=m_0^2+\kappa/(2m_0)`$ on the branch from $k$. A nonempty chain between two incidence positions sums to

```math
 H=\kappa\delta_0+\kappa^2 P^2+\kappa^3 P^2*P^2+\cdots
      =\kappa\delta_0+\frac{\kappa^2}{2m_0 D}e^{-D|x|},
 \qquad D^2=4m_0^2-\kappa/m_0 ,
```

by $`\widehat{P^2}(\xi)=1/[m_0(\xi^2+4m_0^2)]`$. These decorations have no residual automorphism fixing the incidence data. Summing them on a fixed scheme and dividing by its automorphism order accounts for all symmetries. The resulting integral has one position per dart, $H$ along edges and $P$ around vertices, with one pin. These formal sums converge for small coupling, and the finite expressions continue on the positive branch $`D>0`$ by exponential domination.

At $\kappa=4$, let $Q\downarrow3$. Then $m_0-1\sim\sqrt{(Q-3)/3}$ and $`D\sim2\,3^{1/4}(Q-3)^{1/4}`$. Each exponential edge costs $O(1/D)$ in its prefactor, and relative vertex centres cost at most $D^{-(V-1)}$ by a tree bound. With delta edges first identify their dart variables, integrating within each connected component of delta-linked vertices using a tree of corner kernels, then connect the components with exponential edges. Thus any delta lowers the maximal divergence. Only cubic all-exponential schemes can reach $D^{-(m+v-1)}$. Scaling their centres by $D$, the offsets at each vertex cost $\int_{\mathbb R}(1+\xi^2)^{-3}d\xi/(2\pi)=3/16$ and the centres yield $K_G$. Dominated convergence follows by retaining a spanning tree of centre differences and absorbing the $O(D)$ offset exponents in the corner decay. Consequently the coefficient $\mathcal L_g$ of $N^{-2g}$ has leading term

```math
 -C_g(3/16)^v8^m D^{-(m+v-1)}
 \ \sim\ -C_g 2^{5-8g}3^{(3g-1)/2}(Q-3)^{-(5g-3)/2}.
```

These expressions can be differentiated at leading order since ordering the remaining positions reduces each integral to products of reciprocal cut weights linear in $m_0,D$, hence Laurent series in $(Q-3)^{1/4}$.

**Polynomial evaluation.** Diagonalize the formal weight above coefficientwise around its Gaussian saddle. The eigenvalue weight has a squared Vandermonde and scalar weight $\exp[-(2N/\kappa)(x^3/3-Qx)]$. For its monic orthogonal polynomials write $`xp_j=p_{j+1}+\beta_j p_j+r_jp_{j-1}`$, $`r_j=h_j/h_{j-1}`$ for squared norms $h_j$, $r_0=0$. These formal objects exist because the translated Gaussian has nonzero Gram determinants. Integrating derivatives of $p_j^2$ and $`p_jp_{j-1}`$ against the weight gives

```math
 \beta_j^2=Q-r_j-r_{j+1},\qquad
 r_j(\beta_{j-1}+\beta_j)=j\kappa/(2N).
```

With $`\partial_\theta=(\kappa/2N)\partial_Q`$, differentiation inserts $x$ (the saddle translation gives an integrated total derivative). Orthogonality gives $`\partial_\theta\log h_j=\beta_j`$ and $`\partial_\theta p_j=-r_jp_{j-1}`$, hence $`\partial_\theta\beta_j=r_{j+1}-r_j`$. Expanding the Vandermonde in the monic basis gives normalization proportional to $`\prod_{j<N}h_j`$, so $`\mathcal L=N^{-1}\sum_{j<N}\beta_j`$ and $`r_N=(\kappa/2)\partial_Q\mathcal L`$.

Set $z=j/N$, $\ell=1/N$. The equation for $r$ becomes

```math
 r(z)\left[\sqrt{Q-r(z)-r(z+\ell)}
            +\sqrt{Q-r(z)-r(z-\ell)}\right]=\kappa z/2 .
```

At each coupling order it determines a polynomial in $z,\ell$ by division by $2k$, even in $\ell$ and zero at $z=0$. Thus comparisons at $z=1$ for all positive integers $N$ are polynomial identities in $1/N$. The order-zero solution in $\ell$ is $r=\kappa z/(4m_0)$ with $`Q=m_0^2+\kappa z/(2m_0)`$. Higher coefficients follow by Taylor expanding shifts and dividing by the derivative of $2r\sqrt{Q-2r}$, so continue on the same branch up to the critical point.

At $\kappa=4$ put $Q=3+\varepsilon^2 X$, $z=1+\varepsilon^2 Z$, $\ell=\varepsilon^{5/2}\lambda$, $r=1-\varepsilon R/\sqrt3$. After subtracting $2z$ and dividing by $\varepsilon^2$ the leading equation is

```math
 B-R^2+\frac{\lambda^2}{2\sqrt3}\partial_Z^2 R=0,\qquad B=X-2Z .
```

Indeed shifts of $Z$ are $\pm\varepsilon^{1/2}\lambda$, odd terms cancel and the unshifted linear term in $R$ cancels. This extraction is regular order by order near $X=1,Z=0$. At order zero $R$ starts with $\sqrt B$ by the branch equation, and each higher order divides by a series starting with $-2\sqrt B$, with shifted derivative terms involving only lower orders. Putting $`R=\sum_{g\ge0}u_g(4\sqrt3)^g\lambda^{2g}B^{(1-5g)/2}`$ at $\varepsilon=0$ yields exactly (6). At $z=1$ the coefficient of $(Q-3)^{(1-5g)/2}$ in $[N^{-2g}]r_N$ is $-(4\sqrt3)^g u_g/\sqrt3$. Comparing with $`2\partial_Q\mathcal L_g`$ above gives

```math
              u_g=-2^{5-10g}3^g(5g-3) C_g .
```

Together with (19) this is $`H_g=-2^{5g-1}u_g`$, as required.

## 8. The comparison density

We include the analytic step of the note so that no interchange of edge limits is needed. Use $y_1$ in the convention of [Bleher–Deaño, (2.19)–(2.20)](https://arxiv.org/abs/1310.3768) for $y''=6y^2+t$, and set

```math
 f(z)=6^{2/5}y_1(-6^{1/5}z),\qquad D_\infty(x)=-\pi^{-1}\Im f(x).
```

The classical Painlevé results needed here are as follows. The function $f$ is holomorphic on the closed lower half-plane (locally across its boundary) and $f(z)=\sqrt z+O(|z|^{-2})$ at infinity in a slightly larger sector, taking $-\pi\le\arg z\le0$. Indeed $`y_1(t)=\omega^2 y_t(\omega t)`$, $\omega=e^{-2\pi i/5}$, in the notation of [Costin–Huang–Tanveer, Theorem 1](https://arxiv.org/abs/1209.1009). The upper half-plane rotates inside their pole-free sector $[-3\pi/5,\pi]$, with zero covered by the disk. The rotated algebraic sector and branch $-i\sqrt{t/6}$ at positive $t$ identify the tritronquée by [Kapaev, (2.72) and Remark 2.3](https://arxiv.org/abs/nlin/0404026). The conjugate jump from [Kapaev, Corollary 2.4](https://arxiv.org/abs/nlin/0404026), with labels as in Bleher–Deaño, gives

```math
 -\Im y_1(-r)\sim 2^{-19/8}3^{-1/8}\pi^{-1/2} r^{-1/8}
       e^{-2^{11/4}3^{1/4}r^{5/4}/5}.
```

Here the imaginary part is half the jump. Rescaling,

```math
 D_\infty(x)\sim 2\sqrt3 A_0\,x^{-1/8}e^{-c_0 x^{5/4}}\quad(x\to+\infty),
 \qquad |D_\infty(x)|\le C(1+|x|)^{1/2}\quad(x\le0).                 \tag{21}
```

For completeness,

```math
                     F(t)=\int_{\mathbb R}e^{tx}D_\infty(x)\,dx
                           \qquad(\Re t>0).                          \tag{22}
```

To justify more than a formal asymptotic expansion, note $f''=6f^2-6z$, whose formal coefficients at $\sqrt z$ are (6). They satisfy $|u_j|\le A^j(j!)^2$ by induction, since the normalized linear cost is $O(1/A)$ and the convolution costs at most $\frac12\sum_{i=1}^{j-1}\binom ji^{-2}\le(j-1)/(2j^2)$ for $j\ge2$. Take $n=\lfloor R\rfloor$ and $`P_n(z)=\sqrt z\sum_{j=0}^n u_j z^{-5j/2}`$. In a disk of radius $cr$ about any lower-half-plane point of modulus $r\ge R$, using the enlarged sector, the normalized terms are bounded by $\rho^j$, $\rho=Cn^2r^{-5/2}=O(R^{-1/2})$. Thus $|f+P_n|\ge c'\sqrt r$. The residual $`P_n''-6P_n^2+6z`$ is bounded by $Cr(n+1)^2\rho^{n+1}$ after the cancellations through order $n$ (the last derivative obeys the same bound). For $e=f-P_n$, $`6(f+P_n)e=e''+P_n''-6P_n^2+6z`$. Shrink the disk by $cr/(2n)$ successively $n$ times. Cauchy's inequality bounds the new supremum of $|e|/\sqrt r$ by $C n^2 r^{-5/2}$ times the preceding one plus $C(n+1)^2\rho^{n+1}$. Starting from $O(1)$ gives $|e|\le C\sqrt r e^{-c_1R\log R}$ at the centre. The reflected function has the conjugate estimate.

For real $`t>0`$, write the right side of (22) as $-1/(2\pi i)$ times the integral of $e^{tx}(f(x)-\overline{f(x)})$. Discard $`x>R`$ by (21), deform $[-R,R]$ to the lower semicircle for $f$ and to the upper for its reflection. Replace both by their branched polynomials on the resulting Hankel contour, including the two negative rays. The error tends to zero by the preceding estimate even after multiplication by $e^{tR}$ on the circle. The contour starting on the lower bank and ending on the upper bank gives the reciprocal gamma integral for each term. The result is $`-\sum_{j\ge0}u_j t^{(5j-3)/2}/\Gamma((5j-1)/2)`$, with the zeroth term as in (6). The series converges locally absolutely by the factorial bound. Analytic continuation proves (22).

## 9. Local inversion at the moving level

For $w=W$ put $u=1/a=2\sqrt3 b^{1/4}$, $x=2s^2(\alpha-1)$, $y=u(x-b)$. The defining equation for $b$ has a unique positive solution by monotonicity, with $c_0 b^{5/4}\sim L$. Thus $u\asymp L^{1/5}$. Define the positive measure $\mu_W$ on $y$ by pushing forward $`M1_{|\alpha|\le2}\nu_W`$. Compare two tilted measures

```math
 d\beta_W(y)=e^y\,d\mu_W(y),\qquad
 d\beta_\infty^{(W)}(y)= e^y K a D_\infty(b+ay)\,dy .
```

The second measure is allowed to be signed in this argument. Its density tends to one locally uniformly by (21), the equation for $b$ and $c_0(5/4)b^{1/4}=u$. It is uniformly bounded in absolute value on the entire line, and its total variation is at most polynomial in $L$. Indeed for $x=b+ay\ge b/2$ the bound is a constant times

```math
 (x/b)^{-1/8}\exp\{-c_0 b^{5/4}[(x/b)^{5/4}-1-(5/4)(x/b-1)]\}.
```

Convexity controls the exponential and for $x/b$ sufficiently large the bracket grows at least as a constant times $(x/b)^{5/4}$. For $`1\le x<b/2`$ exponential decay absorbs even the factor $b^{1/8}$. For $`x<1`$ use (21) and $K e^{-ub+u}=\exp(-L/4+o(L))$. In particular $K e^{-ub} F(u)\le\mathcal P$.

At any fixed frequency bound $A$, the transforms with kernel $e^{i\xi y}$ differ for $|\xi|\le A$ by at most

```math
 K e^{-ub}|F_W(u(1+i\xi))-F(u(1+i\xi))|
                 \le O_A(\mathcal P e^{-L/8})                         \tag{23}
```

by (7) and (22). It follows that $\beta_W$ tends vaguely to Lebesgue measure and

```math
                  \sup_{W\ {\rm large},\,r\in\mathbb R}
                           \beta_W([r,r+1])<\infty .                  \tag{24}
```

Here are details to avoid assuming a uniform density for the finite matrices. Choose a nonnegative Schwartz function with compact Fourier support bounded below by one on $[-1,1]$ by squaring and dilating a real inverse transform nonzero at zero. By Fourier inversion (23) controls the integral difference uniformly over all translates, and the comparison density is uniformly bounded. This proves (24). Every Schwartz function with compact Fourier support has limiting integral equal to its Lebesgue integral by (23) and dominated convergence on the comparison side. Smooth compactly supported tests can be approximated in Schwartz seminorms by cutting off their Fourier transforms at increasing radii. The uniform unit-interval bound makes the approximation uniform in the integrals. This implies vague convergence by positivity.

For each fixed $z$ we can now integrate $`e^{-y}1_{y>z}`$. The part beyond $R$ is uniformly $O(e^{-R})$ by (24), and finite endpoints carry no limiting mass. Thus $\mu_W((z,\infty))\to e^{-z}$, also with $z+o(1)$ as endpoint by squeezing. The original threshold for $x$ is

```math
 2s^2\left(\frac{1+(b+az)/(2s^2)}{\sqrt{1-1/(2W)}}-1\right)
                    =b+az+O((s^2+b+|az|)/W)=b+az+o(a).
```

Section 3 controls the discarded remote eigenvalues. This proves the first assertion of (1), including the unbounded last interval.

## 10. Principal intervals and what remains

Place $n$ cores of the specified length around the ring with successive gaps $2W$ or $2W+1$, distributing the integer remainder. There are no direct matrix entries between distinct cores. Thus their summed count $S_c(z)$ consists of independent copies of $D(z)$ and is at most $N(z)$ by compression.

For the other direction let $r_0=\lfloor W^{17/10}\rfloor$. Use cutoffs on cores and on gaps enlarged by $r_0$ at each end, with sum of squares one. On an end strip take core and gap cutoffs equal to cosine and sine of an angle increasing linearly from zero to $\pi/2$ towards the gap. Elsewhere use the appropriate single cutoff equal to one. The difference between $H$ and $`\sum_i\chi_i H\chi_i`$ has entries $`H_{xy}\sum_i(\chi_i(x)-\chi_i(y))^2/2`$. The Lipschitz bound $C/r_0$, bounded overlap and row sum of absolute values $\sqrt{2W}$ bound its norm by $\eta=C\sqrt W(W/r_0)^2=O(W^{-9/10})$. The sum is the compression of the direct sum of the restrictions by the isometry $`v\mapsto(\chi_i v)_i`$. With $\Delta_z=\eta s^2/a=o(1)$, min-max gives

```math
           S_c(z)\le N(z)\le S_c(z-\Delta_z)+G_c(z-\Delta_z)
```

where $G_c$ sums the enlarged gap counts. For a gap of length $m=O(r_0)$, pack $\lfloor M/(m+2W)\rfloor$ disjoint copies with separations at least $2W$. Compression and translation invariance bound its mean by $O((m+2W)/M)\mathbb E N(z-\Delta_z)$. Thus $`\mathbb E G_c(z-\Delta_z)=O(n r_0/M)=o(1)`$, using (1) for the ring and fixed threshold squeezes. Applying the sandwich also at $z+\Delta_z$ gives $n\mathbb E D(z)\to e^{-z}$ and $\mathbb E|N(z)-S_c(z)|\to0$. This holds simultaneously for any fixed finite list in the sense that the probability of any discrepancy tends to zero.

If the proposed maximum law holds then

```math
           (1-\Pr(D(z)\ge1))^n\ \longrightarrow\ \exp(-e^{-z}).
```

Equivalently $n\Pr(D(z)\ge1)\to e^{-z}$, which by (1) is exactly (2). Under (2), $n\Pr(D(z)\ge2)\to0$ as well. With probability tending to one no core contributes twice above the smallest listed threshold. Keep only the largest eigenvalue in each core. Differences of its upper probabilities, multiplied by $n$, tend to the desired bin means $\lambda_i$, including the last upper probability. For bin probabilities $p_i$ the generating function $`(1+\sum_i p_i(t_i-1))^n`$ tends to $`\exp(\sum_i\lambda_i(t_i-1))`$. The sandwich transfers this to the full counts. Conversely the joint law includes the maximum law by its one-threshold case. The one-sided bound on the void probability follows from $\Pr(D(z)\ge1)\le\mathbb E D(z)$.

This is a reduction specific to the proved moving mean. A Gumbel marginal by itself for a general point process would allow duplicated atoms. Here the unsolved possibility is that a non-vanishing part of the **mean** in a core comes from levels beyond the first. None of the one-face estimates gives (2).

## 11. A bound on the shortfall of the maximum

There is also progress on the probability side. Write $`Z_{\max}=(s^2(\lambda_{\max}-2)-b)/a`$. For some absolute $`c>0`$ and every fixed $r\ge0$,

```math
 \boxed{\quad
 \limsup_{W\to\infty}\Pr\{ Z_{\max}\le-\tfrac12\log L-r\}
             \le \exp(-c e^r),\qquad
 \limsup_{W\to\infty}\Pr\{Z_{\max}>r\}\le e^{-r}.
 \quad}                                                            \tag{25}
```

In particular $`Z_{\max}=O_{\Pr}(\log\log K)`$. The first bound, proved below, still allows a diverging negative shift. The upper bound follows from (1).

We use two refinements of [the note's two-walk method, §§23–33](https://github.com/DelicateNorman/localized-band-edge/blob/edb821b04b1e80825ddf7286389bdcc797903bc1/proof.md). One is that **on average over the weighted rooted maps**, erasing the distinguished edge when it leaves the graph connected costs only a bounded factor in the exponential integral. The second is averaging the split of the total power between two traces. We provide the details because a worst-case estimate exponential in the square root of the genus would give a substantially wider window.

Here and through §14 we can take $|z|\le C_0\log L$ for any fixed $C_0$. In fact the ring estimate in (1) holds with relative error $o(1)$ in this range. Translate $\beta_W$ in §9 by $-z$ before testing. Fourier errors are unchanged because the translation contributes a unit phase. The comparison density tends to one on every bounded interval of the translated variable by (21), since the exponent's Taylor error is $O((1+|z|)^2/L)$. Bound (24) is uniform in translation. Integrating as before gives $(1+o(1))e^{-z}$, including at translated endpoints differing by $o(1)$.

For later bounds, $u=1/a$, so

```math
 K e^{-ub} F(u)\le C\sqrt L,\qquad
 K e^{-ub}=\exp(-L/4+O(\log L)),\qquad
 F(\theta u)\le\mathcal P\exp(\theta^5 L/4),\quad 1/4\le\theta\le 2.
                                                                    \tag{26}
```

For the first inequality the bracket in §9 dominates $c(x/b-1)^2$ on $[1/2,2]$ in the variable $x/b$, and $`dy=ub\,d(x/b)`$ with $ub\asymp L$. The other regions have exponentially small integrals. For the last inequality maximize $\theta u x-c_0 x^{5/4}$ at $x=\theta^4 b$ using (21), and use the superlinear decay for $x$ beyond a sufficiently large multiple of $b$. The upper bounds for $F$ also hold with $F_W$ by (5). They also hold with $u$ changed in the arguments by $O(s^{-2})$ by the same estimates.

## 12. Deleting one edge of a weighted map

Denote the set of dart-rooted cubic one-face maps of genus $g$ by $\mathcal R_g$, and their distinguished edge by $e$. We claim

```math
        \sum_{G\in\mathcal R_g:\ G-e\ {\rm connected}} K_{G-e}
                         \le C\sum_{G\in\mathcal R_g}K_G.              \tag{27}
```

**A general bound for adding an edge.** For a connected graph $Q$ and two vertices $i,j$ let $R_Q(i,j)$ be the minimum of $`\sum_e f_e^2`$ over unit flows from $i$ to $j$ in any fixed orientation, with flow signs allowed. Then

```math
               K_Q/K_{Q+ij}\le C\sqrt{1+R_Q(i,j)}.                  \tag{28}
```

To prove it use the mixture $`e^{-|x|}=2\int_0^\infty e^{-l}(4\pi l)^{-1/2}e^{-x^2/(4l)}\,dl`$ on each edge. Under the normalized integral, given the lengths, the pinned positions are Gaussian, and the variance of $`x_i-x_j`$ is at most $`2\sum_e l_e f_e^2`$ by Cauchy–Schwarz in the precision form. Each $l_e$ has mean at most one. Indeed integration over positions gives an exponential product density times a constant times

```math
                \left(\sum_{T\ {\rm spanning\ tree}}
                               \prod_{e\notin T}l_e\right)^{-1/2}
```

by the matrix-tree formula, also obtained by Cauchy–Binet on the pinned incidence matrix. This factor is nonincreasing in each coordinate, so the conditional mean cannot exceed that of a rate-one exponential. For a centred normal of variance $V$ the expectation of $e^{-|X|}$ is at least $c/\sqrt{1+V}$ by integrating over $|X|\le1$. Apply Jensen to this convex decreasing lower bound and minimize over flows. In particular a single path gives cost $O(\sqrt{|V(Q)|})$.

**Cuts under the weighted measure.** Choose a rooted map with probability proportional to $K_G$ and write $v=4g-2$. Except on an event of probability $O(v^{-2})$, all vertex sets of size $1\le m\le v/2$ have at least

```math
                    c\,m\,\frac{\log(v/m)}{\log(v+1)}                \tag{29}
```

edges leaving them, counted with multiplicity. We give a counting argument with losses polynomial per cut edge.

First, for $`B_v=\sum_{G\in\mathcal R_g}K_G=2(6g-3)C_g`$,

```math
                \log B_v=(v/2)\log v+c_1 v+O(\log(v+1))             \tag{30}
```

with the same constant $c_1$ at every admissible size. Indeed with $`w_g=-u_g/[(25/48)^g(g-1)!^2]`$ equation (6) gives $w_1=1/25$ and

```math
 w_g=\left(1-\frac1{25(g-1)^2}\right)w_{g-1}
   +\frac1{2(g-1)^2}\sum_{j=1}^{g-1}\frac{w_jw_{g-j}}{\binom{g-2}{j-1}^2}.
```

The convergent product in the first term bounds $w_g$ below away from zero. Induction bounds it above by $1/20$, since the sum of reciprocal binomial squares is at most three and $`1/25+(3/800)\sum_{k\ge1} k^{-2}<1/20`$. Equation (30) follows from §7 and Stirling.

Fix a marked set of size $m$ with $k\ge1$ crossing edges, and cut them, retaining the ports in their cyclic orders. There are at most $2k$ connected fragments of sizes $v_i$ with $r_i$ ports, $\sum r_i=2k$. The original $K_G$ is at most $2^{2k}$ times the product of the fragment integrals ignoring ports. Retain just a tree of crossing edges between fragments and integrate their relative translations, at cost two each. Each fragment with $r$ ports can be encoded in a rooted cubic one-face map of size $v_i+O(r)$ with at most $(C v)^{C r}$ choices of extra records, and its integral is at most $(C v)^{C r}$ times that of the encoding map. Here are details.

* Cap each port by a bridge to a fresh copy of the one-face theta map with one edge subdivided, joining at the subdivision. All vertices now have degree three. This costs a fixed positive factor per cap in the integral by translation and the bridge integral. Every face of the capped connected component encounters a port bridge, since a face avoiding them would already have been a complete face of the old one-face map, missing the cut edges. Thus there are at most $2r$ faces.
* While at least two faces remain, join a corner of one to a corner of the other by a new edge, merging them by the face permutation. The integral decreases by at most a factor $C\sqrt{v+O(k)}$ per step by (28). Resolve any excess degrees by planar trivalent trees preserving the external cyclic order and face count. There are $O(r)$ new vertices. Restrict each extra position to within $1/(v+O(k))$ of the old representative, choosing the denominator at least the new size. The total change of edge variation is bounded and the volume cost is at most $(C v)^{C r}$.
* Root the result and mark the inserted tree edges, joining edges and cap gadgets, recording their order if needed. These are $O(r)$ vertex and dart indices in maps of size $O(v)$, with rooted darts canonically enumerable by the single face. Contracting trees, deleting joining edges and removing caps recovers the fragment with ports. An arbitrary deterministic choice of the operations suffices.

Recording the list of fragment sizes, sides of the cut, port pairings and original root uses at most $(Cv)^{Ck}$ possibilities, including any ordering of the fragments. In particular no labeling of all original vertices is needed. Applying (30) to each encoded map and absorbing the $O(k)$ changes of size and all record costs gives for the probability that **some** such set exists

```math
   \exp\left(\tfrac12[m\log m+(v-m)\log(v-m)-v\log v]
                      +C k\log(v+1)\right).                          \tag{31}
```

Here $`\sum_i v_i\log v_i\le m\log m+(v-m)\log(v-m)`$ by merging sizes on each side. Choosing $c$ in (29) sufficiently small, a violating $k$ has the exponent in (31) at most $-m\log(v/m)/4$. Since $k\ge1$, a violation also requires $`m\log(v/m)>\log(v+1)/c`$. Summing over $m,k$ proves the exceptional probability asserted above.

**Resistance on the good graphs.** If $Q=G-e$ stays connected, its cuts retain at least half the old boundary, since at most one edge was removed and a nonempty proper cut still has size at least one. Thus for sets of size at most $v/2$ the boundary is at least $c'm/\log(v+1)$, and up to $\sqrt v$ it is at least $c''m$. For any potential $f$ of energy $`\sum_{ij\in E(Q)}(f_i-f_j)^2=1`$, subtract a median and take the positive or negative part $p$. It has energy at most one and support size at most $v/2$. A boundary lower bound $\gamma |U|$ on all subsets of the support gives $`\|p\|_2\le\sqrt6/\gamma`$, by summing cuts of the level sets of $p^2$ and using

```math
       \gamma\sum p_i^2\le\sum_{ij}|p_i^2-p_j^2|
                   \le\sqrt6\,\|p\|_2
```

with degree at most three. Hence $`\|p\|_2=O(\log(v+1))`$. The part $(p-1)_+$ now has support at most $O(\log^2(v+1))\le\sqrt v$ for large $v$ and energy at most one. The stronger bound gives $`\|(p-1)_+\|_2=O(1)`$, so the oscillation of $f$ is bounded. This implies $R_Q(i,j)=O(1)$ by the dual energy formula. Indeed the minimizing flow is a gradient by orthogonality to the cycle space, so equality in the flow Cauchy–Schwarz inequality is attained by a multiple of its potential. Apply (28) on the good graphs and the path bound $O(\sqrt v)$ on the exceptional ones. This proves (27).

## 13. Smaller independent intervals

We use intervals of length $P=\lfloor s^3 W^{1/10}\rfloor$ and $n'=\lfloor M/(P+2W)\rfloor$, separated by at least $2W$ sites. Let $D_P(z)$ denote the count in one such interval. We show

```math
                         n'\mathbb E D_P(z)\sim e^{-z}                \tag{32}
```

uniformly in the range of §11. This step uses confinement of high powers since the deterministic cut of §10 is too expensive at this length.

Write $k=\lfloor s^2u\rfloor$, $A=\alpha$, $A_P$ its restriction, and $Z_k(A)=\mathrm{Tr} A^{2k}$. Symmetry and $\log x\le x-1$ on the positive half of the spectrum give

```math
                     \mathbb E Z_k(A)\le 2K F_W(k/s^2)+o(1).
```

For the discarded region use the §3 bound with $U_{2l}$ and $l$ sufficiently larger than $k$, since $|\alpha|\le e^{\mathrm{arcosh}|\alpha|}$ there. We need the comparison

```math
 0\le\mathbb E[Z_k(A)-n' Z_k(A_P)]
                 \le O(W^{-c})\mathbb E Z_k(A)+O(e^{-cL^2}).          \tag{33}
```

Here are details of the walk argument. In a length $2k$ walk push each step on a stack unless it reverses the current top, when one pops. The surviving stack is a nonbacktracking walk of some length $l$. The popped pairs do not affect balance. The ballot count of stack size sequences, divided by $4^k$, is

```math
 p_{k,l}=4^{-k}\left[{2k\choose k-l/2}-{2k\choose k-l/2-1}\right]
           \le C(l+1) k^{-3/2}e^{-l^2/(4k)}
```

for even $0\le l\le2k$, by reflection. The binomial difference multiplies the first binomial by $(l+1)/(k+l/2+1)$. For $l\le k$ use Stirling and the quadratic entropy bound, and for $`l>k`$ the positive gap of the entropy over the quadratic absorbs the polynomial loss. Each temporary push has $d-1$ choices on the line except at zero where it has $d$. The surviving pushes are automatically legal because only earlier surviving steps lie underneath. Thus the normalized mass for a specified stack is between one and $(d/(d-1))^k$ times $p_{k,l}(d-1)^{-l/2}$. This factor tends to one. The upper bound remains valid on intervals.

Per start the total mass of paths leaving distance $s^3 L^5$ from the start is $O(e^{-c L^2})$, even after multiplication by $M$. To check this, first discard $`l>sL^2`$ by (8) and the ballot Gaussian, whose exponent at the cutoff has order $-L^{4-1/5}$ and dominates $C(l/s)^{5/3}$ thereafter. For $l\le sL^2$ discard genera $`g>L^4`$ by (8), since the bound is geometric in $(C L^{10}/g^3)^g$ there. For a remaining paired stack fix a scheme and lengths. Give each subdivided edge independent uniform increments and impose closure as in (8), without imposing label simplicity. To bound the event that one of the vertices lies farther than $s^3L^5/2$, drop closure and use a simple path from the start, of at most $sL^2$ steps. Hoeffding's inequality costs $2\exp(-c s^6 L^{10}/(s L^2 W^2))=2e^{-c L^8}$. The number of choices of schemes, lengths and vertices costs at most $\exp(O(L^5))$ by the scheme bound and $l\le s L^2$. The empty stack is already confined.

Discard stack size paths reaching height $s L^3$, whose probability in the unrestricted symmetric size walk is at most $2\exp(-c L^{6-1/5})$ by reflection and Hoeffding. The sum of final stack weights for $l\le sL^2$ costs at most $\exp(O(L^{10/3}+L))$ by (8). At every time on the remaining paths, the stack is a prefix of the final stack followed by a suffix of temporary pushes. Given the size path, final stack and previous history at each such push, at most one choice is forbidden and the number of subsequent choices depends only on sizes. Thus the joint law of the steps of that suffix is dominated by $(d/(d-1))^{sL^3}\le2$ times the independent law, by successive conditioning at their prescribed push times. Hoeffding and a union over $2k$ times cost $O(k e^{-c L^7})$ for displacements beyond $s^3L^5/2$, sufficient with the same stack bound. All line arguments apply since $2k W=o(M)$.

The fraction of sites outside the intervals or within $s^3 L^5$ of their boundaries is $O(W^{-c})$. Walk contributions after phase averaging are nonnegative. A confined walk from any other site contributes equally to the full and restricted trace. This proves (33).

For a threshold $`x>0`$ in the $A$ variable, write $R(x)$ for the difference of expected positive upper counts between the ring and the $n'$ intervals together. It is nonnegative by compression and separation. By integrating tails and sign symmetry,

```math
          2\int_0^\infty 2k x^{2k-1}R(x)\,dx
                      =\mathbb E[Z_k(A)-n' Z_k(A_P)] .
```

Take $x_z=E(z)/(2\sqrt{1-1/(2W)})$. For any fixed $`\eta>0`$ and $`x\in[x_z,x_{z+\eta}]`$ we have $R(x)\ge\mathbb E N(z+\eta)-n'\mathbb E D_P(z)$. Moreover $x_z^{2k}=\exp(ub+z+o(1))$ uniformly here by Taylor expansion. By (26) and (33) the right side of the integral identity divided by $e^{ub+z}$ tends to zero. It follows that $n'\mathbb E D_P(z)\ge (e^{-\eta}-o(1))e^{-z}$. Compression gives the matching upper bound after sending $\eta$ to zero. This proves (32). The same argument works with $P=\lfloor s^3 L^8\rfloor$ at fixed $z$, using $O(L^{-3})$ in place of $O(W^{-c})$ in (33).

## 14. Averaging the two trace powers

Let $`k_1+k_2=k`$ with both integers in $[k/3,2k/3]$, and use an overbar for the uniform average over these splits. Put $t=k/s^2$. We prove

```math
 \overline{\mathbb E[Z_{k_1}(A_P) Z_{k_2}(A_P)]}
 \ \le\ C(P/s^3) F(t) +
     \mathcal P(P/s^3)^2\exp\!\left(\frac{11}{81}\frac L4\right).      \tag{34}
```

The last term bounds the pairs of walks whose two final stacks are separately balanced. Indeed each single trace on the interval costs at most $P/M$ times the ring trace by nonnegativity per start. Apply (26) and use $\theta^5+(1-\theta)^5\le 33/243=11/81$ on $[1/3,2/3]$. This also covers an empty stack.

For the remaining pairs use all matchings of opposite steps of the surviving stacks. At least one pair crosses between the two polygons, giving a connected orientable map with two marked faces. As in §2, only the two marks can give leaves. Add a stub of zero length for each mark not at a leaf **before** suppressing bivalent vertices, and resolve higher degrees by trees. The zero edges form a forest. There are now two leaves and all other vertices cubic. The leaves cannot be adjacent or have a common neighbour since their corners belong to distinct faces. With $g$ equal to the genus plus one, Euler gives

```math
       E=6g-2,\quad V=4g,\quad E-V+1=2g-1,\quad
       \rho'=(E+V-1)/2=5g-3/2=\rho_g-1/2 .
```

Remove the two leaves and join their attachment corners by a dart-rooted edge directed from the first to the second. This merges faces, giving a genus $g$ one-face cubic map. Cutting the edge and restoring the two leaves is inverse on the image. Hence these schemes inject into $\mathcal R_g$, with the new edge deletable without disconnecting. This argument includes genus zero before the join. The labelled second start is summed over, so pinning the first start suffices. Dropping the interval constraints costs a factor of at most $P$ for the first start and no further volume factor. All steps lift to the line because $2kW=o(M)$, and rotating the ring to put the interval away from the seam avoids any choice of lifts.

For lengths $`l_1,l_2`$ of the two stacks the total edge length is $`r=(l_1+l_2)/2`$. Thus $g\le k$ since $r\ge2g-1$ by the zero forest. Set

```math
            p=\sqrt{2\rho_g/k},\qquad q=sp=\sqrt{2\rho_g/t}.
```

Let $J_g(p)$ be the sum of the decorations over all these two-leaf schemes with weights $d^{-r}e^{-pr}$ and forest zeros allowed, dropping both perimeter tests. For $g\le G=\lfloor A_1 L\rfloor$ we claim

```math
                    J_g(p)\le C s\, H_g q^{-\rho'} .                 \tag{35}
```

Indeed the scaled kernel estimate (13) also applies at $P=p$ in its kernel notation, by monotonicity or by putting $\delta=0$. The power of $h=W^{-1/5}$ is $4E-6(V-1)=-2$, giving $s$. Forest contractions cost $h^2$ per edge up to polynomial factors per contraction by §5, so their total factor stays bounded. The two leaf integrations in $K_Q$ contribute a factor four, leaving $K_{G'-e}$ for the injected map $G'$. By (27) the sum is at most a constant times $`\sum_{G'\in\mathcal R_g}K_{G'}`$. In (14) the constant per graph differs from the one-face maximal scheme factor by only a fixed multiplier since $E$ differs by one and $V$ is the same. Finally $`\sum_{G'\in\mathcal R_g} K_{G'}=2(6g-3)C_g`$ and (19) give (35).

For $`G<g\le k`$ the crude substitute is

```math
                    J_g(p)\le s(Cg)^{2g}q^{-\rho'} .                  \tag{36}
```

Extend the forest to a spanning tree. Each tree sum including zeros is at most $C/p$ since $p\le\sqrt{10}$, and each chord sum at most $C/(W\sqrt p)$ by §2. The number of tree choices and constant factors are absorbed by the maximal scheme count. The scaling follows from $W^{-(2g-1)}s^{\rho'}=s$.

The crucial split estimate, simultaneous in $`l_1,l_2`$, is

```math
  \overline{p_{k_1,l_1}p_{k_2,l_2}}\ e^{pr}
                 \le C k^{-2}\sqrt g\,e^{kp^2/4}.                    \tag{37}
```

Complete the square separately in the ballot bounds of §13. Each prefactor times half the remaining Gaussian is at most $C k^{-1}(1+p\sqrt k)\le C k^{-1}\sqrt g$, since $k_i\asymp k$. Keeping the other half for the first face, the average of $`\exp[-(l_1-pk_1)^2/(8k)]`$ is at most $C(1+\sqrt k/p)/k\le C/\sqrt g$ by a Gaussian sum. This proves (37). Each scheme and assignment fixes its two perimeters, so we can average before summing. The normalizing corrections of the two stacks and temporary push choices together cost at most $(d/(d-1))^k\le2$.

Multiply (35) by (37) and by $2P$. Since $kp^2/4=\rho_g/2$, the resulting bound is at most

```math
 C(P/s^3)\, t^{-2}\sqrt g\, q^{1/2}
                  H_g q^{-\rho_g} e^{\rho_g/2}
     \ \le\ C(P/s^3)\,t^{-1} q^{1/2} T_g(t)
     \ \le\ C'(P/s^3) T_g(t).
```

For the middle inequality, Stirling gives $`H_g q^{-\rho_g}e^{\rho_g/2}\le C t T_g(t)/\sqrt g`$. For the last one use $g\le A_1 L$ and $t\asymp L^{1/5}$. With (36) in place of (35), the tail after factoring out $P/s^3$ is bounded by a polynomial in $g,L$ times $(CL/g)^{g/2}$, summably small for sufficiently large $A_1$. Summing proves (34).

Every split gives $`D_P(z)^2\le x_z^{-2k} Z_{k_1}(A_P)Z_{k_2}(A_P)`$. Since $P/s^3\le e^{L/8}$, the disconnected term of (34) multiplied by $n' x_z^{-2k}$ is exponentially small by (26), using $`1/8+11/(81\cdot4)<1/4`$. The connected term gives

```math
                    n'\mathbb E D_P(z)^2\le C\sqrt L\,e^{-z}.         \tag{38}
```

Thus (32) and Cauchy–Schwarz imply $`n'\Pr(D_P(z)>0)\ge c L^{-1/2}e^{-z}`$. At $z=-\frac12\log L-r$ independence and compression bound the full void probability by $\exp(-c e^r)$ for large $W$, proving (25). The $\sqrt L$ loss in (38) is significant at fixed $z$. In particular this argument does not give (2).

## 15. A sufficient condition purely about finite cubic maps

The preceding methods give a second possible route to the unsolved step, now a sharp constant problem with no random matrices in its statement. Define the rational numbers

```math
 R_g=\frac{\sum_{G\in\mathcal R_g:\ G-e\ {\rm connected}} K_{G-e}}
            {\sum_{G\in\mathcal R_g} K_G}.
```

All integrals here are finite sums of reciprocal cut products by (17) with unit rate and amplitude. We proved $R_g=O(1)$. The first two values are $3/2$ and $923/448$.

**Conditional implication.** If

```math
                       (R_g-5/2)_+=o(g^{-1/2}),                      \tag{39}
```

then the full joint Poisson law in the question holds. We do not prove (39). We also give an unconditional lower bound for a weighted average in (44) below. This section explains the particular constant and precision in (39).

Take $P=\lfloor s^3 L^8\rfloor$ in §13 and fix $z$. Use $t=k/s^2$ as in §14. Let $m_0$ be the smallest even integer at least $2k B\log L/L$ for a sufficiently large fixed $B$. Consider

```math
 \mathcal T=\frac1{2k+1-2m_0}
       \sum_{j=m_0}^{2k-m_0}\mathrm{Tr} A_P^{j}
                                    \mathrm{Tr} A_P^{2k-j}.
```

In its eigenvalue expansion the average for each ordered pair of real eigenvalues $x,y$ is nonnegative. After factoring $(xy)^{m_0}$ the sum is a divided difference of an odd power, with the diagonal case given by continuity. Thus

```math
         \mathcal T\ge Z_k(A_P)+ x_z^{2k}D_P(z)(D_P(z)-1).             \tag{40}
```

The use of odd as well as even powers will allow an exact ballot convolution.

First,

```math
          \mathbb E Z_k(A_P)= (2P/s^3) F(t)(1+O(L^{-3})).             \tag{41}
```

Indeed on the ring one can replace $\alpha^{2k}$ on the positive half by $\exp(2k(\alpha-1))$ to this precision. On $|\alpha-1|\le L^2/s^2$ the logarithmic error is $O(k L^4/s^4)$, and the remaining positive part below that window is bounded using the heat transform at $t/2$, gaining $e^{-tL^2}$. Above the window use $2t$ and the same gain up to the remote cutoff, then §3 beyond it. The negative part follows by symmetry. Now apply (5), (26), (33) with error $O(L^{-3})$ and $n'P/M=1+o(L^{-3})$. The additive errors are negligible by (6).

Separately balanced pairs make a contribution at most $O(L^{-3})(P/s^3)F(t)$ to the expectation of $\mathcal T$. Here are details of the endpoint cutoff. Odd powers give zero in this part. Put $\theta=\min(j,2k-j)/(2k)$. For $\theta\ge1/4$ use (26), since $\theta^5+(1-\theta)^5$ is bounded below one. For $`B\log L/L\le\theta<1/4`$ the smaller trace on the ring costs at most $K\mathcal P\exp(\theta L/(4\cdot4^4))$. To see this, at half-power $k'=\lfloor k/L\rfloor$ the bound $K\mathcal P$ follows from the ballot estimate and (8): the empty stack costs $O(M(k')^{-3/2})$, and the other lengths have the summable majorant

```math
   C M s^{-2}\sum_{l\ge1}(l+1)(k')^{-3/2}
                    \exp(-l^2/(4k')+C(1+(l/s)^{5/3})).
```

Since $k'\le s^2$, the exponent is bounded by $C'-l^2/(8k')$, giving $K\mathcal P$. Use log convexity of even absolute moments between $k'$ and $k/4$ rounded up, with (26) at the latter endpoint. The interpolation weight on that endpoint is at most $4\theta$. For the larger trace use (26). Now $(1-\theta)^5+\theta/4^4\le1-c\theta$. Each interval trace costs at most $P/M$ times the corresponding ring trace. As $P/s^3$ is polynomial in $L$, taking $B$ sufficiently large proves the assertion, using $F(t)\ge e^{L/4}/\mathcal P$ from (21)–(22) by integrating in a fixed neighbourhood of $b$ on the $a$ scale (the bounded and negative half-line contributions cannot offset this).

For the connected upper bound, let $`p_{m,l}^*`$ be $2^{-m}$ times the number of nonnegative simple paths from height zero to $l$ in $m$ steps. Thus $`p_{2k,l}^*=p_{k,l}`$ of §13. For fixed perimeter lengths $`l_1,l_2`$, summing now over **all** splits gives

```math
 \sum_{j=0}^{2k}p^*_{j,l_1}p^*_{2k-j,l_2}
                        =2p^*_{2k+1,l_1+l_2+1}.
```

The bijection inserts one upward step after the first path and translates the second path up by $l_1+1$. The inserted step is the last departure from height $l_1$. Enlarging the split range is legitimate for the nonnegative matching upper counts. Normalization and temporary pushes cost at most $(d/(d-1))^k=1+O(k/W)$ as before. Put

```math
 B_g'=(\sqrt{3/2})^{6g-2}(\sqrt6)^{1-4g}
                    \cdot 4 \sum_{G\in\mathcal R_g:\ G-e\ {\rm connected}}
                                      K_{G-e} .
```

In particular $`B_g'/H_g=(2/\sqrt6)(6g-3)R_g/(5g-3)`$ by (19). An upper bound for the connected contribution is

```math
 (2P/s^3)(1+O(\log L/L))
       \sum_{g\ge1}\frac{2^{-\rho'}B_g' t^{\rho'/2-1}}
                            {t\,\Gamma(\rho'/2)}
          +O(L^{-3})(P/s^3) F(t).                                    \tag{42}
```

We justify the leading constant in (42). For $g\le G$ take all images of the inverse join for deletable edges, with unrestricted positive lengths, also allowing zero forests. Their generating sum at $p=q/s$, $`\Re q=q_{\rm real}=\sqrt{2\rho_g/t}`$, equals

```math
        s\left[B_g' q^{-\rho'}+
                 O(\mathcal P W^{-1/5} H_g (\Re q)^{-\rho'})\right]
```

on the short contour of §4. This is the order-one version of the mesh argument of §5 without any equality partitions. The unrestricted kernels have leading term $\Phi_q$, short corrections have relative majorant $O(\mathcal P W^{-1/5})$ against the real exponential at a slightly decreased rate, and contractions and mesh errors are smaller. The sum is controlled by (27). The factor four comes from the two leaves in $K$, and all allowed two-leaf schemes are covered by the inverse join. The generating variable counts $`r=(l_1+l_2)/2`$ irrespective of parity of the two perimeters.

By the binomial difference formula the ballot factor $`p^*_{2k+1,2r+1}`$ has contour

```math
   \int_{\Re p=q_{\rm real}/s,\ |\Im p|\le\pi}
       (1-e^{-p})\cosh(p/2)^{2k+1} e^{-p/2-pr}\frac{dp}{2\pi i}.
```

The period here is $2\pi i$. Sum over decorations, then substitute $p=q/s$. Outside $|\Im q|\le B_1 L^{2/5}$ the decay follows from
$|\cosh((x+iy)/2)|^2=\cosh^2(x/2)-\sin^2(y/2)$ and the real bound (35), as in §6. On the short contour $\cosh(q/(2s))^{2k+1}=e^{tq^2/4}(1+O(\mathcal P s^{-2}))$. The factor $(1-e^{-p})e^{-p/2}$ starts with $q/s$. Hence after the split multiplier $2/(2k+1-2m_0)=(1+O(\log L/L))/k$, the leading term is exactly (42) by the integral of §6 with $dp/(2\pi i)$ in place of $dp/(4\pi i)$. Absolute errors sum to at most the displayed allowance by (18). For $`g>G`$ the ballot convolution divided by the split count, multiplied by $e^{pr}$ at real $p=\sqrt{2\rho_g/k}$, is bounded by the right side of (37). Indeed the same reflection estimate for $2k+1$ steps gives $C(r+1)k^{-5/2}\exp[-(2r+1)^2/(4k+2)+pr]$. Completing the square gives (37) up to constants since $p$ is bounded. Thus (36) discards the tail as before. This proves (42).

For precision about the saddle, put $`x_*=t^5/360\asymp L`$ and give $g\ge1$ probability proportional to $T_g(t)$. Denote this average by $\langle\cdot\rangle$. The sum in (42) divided by $\sum T_g(t)$ equals

```math
 \left\langle
 \frac{2}{\sqrt6}\frac{6g-3}{5g-3}R_g
       \frac{\sqrt2\,\Gamma(\rho_g/2)}{t^{5/4}\Gamma(\rho_g/2-1/4)}
 \right\rangle
       =\frac25\left\langle R_g(g/x_*)^{1/4}\right\rangle+O(1/L).     \tag{43}
```

Indeed (30)'s recurrence implies $`w_g=w_\infty+O(1/g)`$ with $`w_\infty>0`$ by summing the $O(g^{-2})$ differences. Stirling in (6) gives

```math
 T_g(t)=c_2\,t^{-3/2}(1+O(1/g))
             \exp\big\{(g/2)(1+\log(x_*/g))\big\},\qquad c_2>0.
```

Thus the probability outside $`[x_*/2,2x_*]`$ is exponentially small, also with any fixed polynomial weight. Inside this interval the gamma ratio in (43) is $(\rho_g/2)^{1/4}(1+O(1/g))$, giving (43) using (27). Also $`\langle(g/x_*)^{1/4}\rangle=1+o(L^{-1/2})`$. To see this, $`(g-x_*)/\sqrt{x_*}`$ tends to the centred law with density proportional to $e^{-y^2/4}$ by the displayed weights and Riemann summation. The second derivative of the exponent is $-1/(2g)$, giving a Gaussian majorant in this interval and convergence of the first two moments. Taylor expansion proves the assertion.

Unconditionally (40)–(43) imply the lower bound

```math
             \left\langle R_g(g/x_*)^{1/4}\right\rangle
                            \ge 5/2-O(\log L/L).                     \tag{44}
```

Under (39) the same weighted quantity is at most $5/2+o(L^{-1/2})$. Since $\sum T_g(t)=F(t)-1/(2\sqrt\pi t^{3/2})$, (40)–(43) then give

```math
  n'\mathbb E[D_P(z)(D_P(z)-1)]
          \le o(L^{-1/2})\, K e^{-ub-z} F(t)=o(1)
```

by (26). Equation (32) and the independent interval argument of §10 apply, since the summed counts are dominated by the ring count and their expected difference tends to zero at every listed level. This proves the conditional implication. The difference between a bounded ratio, which suffices for (25), and the sharp upper estimate in (39) remains unresolved.

## Verification scope

The accompanying standard-library verifier checks finite identities used in the walk, lattice, coefficient, edge deletion, ballot convolution and interpolation arguments with integer or rational arithmetic. Its deliberate incorrect variants must fail. It does not certify the continuum asymptotics, the cited Painlevé theorems or absence of clusters.
