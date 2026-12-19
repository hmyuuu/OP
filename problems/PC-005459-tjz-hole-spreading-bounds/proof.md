# PC-5459 — A low-temperature lower bound on hole spreading in the square-lattice Ising antiferromagnet

**Partial solution.** The results below concern the infinite lattice, the initial spin-removal ensemble and the full unitary dynamics. Write

```math
 \lambda=t/J,\quad s=J\tau,\quad b=\beta J,\quad
 M(s)=M_2(s/J),\qquad \hbar=1 .
```

Let $\rho$ be the probability that the two undoped spins on a specified bond are parallel (take the maximum over orientations if needed). At low temperature $\rho\asymp e^{-2b}$.

## Results

For **each** $`\lambda>0`$ there are strictly positive constants $a,c,S_0$ depending only on $\lambda$ such that

```math
 c s^2\le M(s)\le 8\lambda^2s^2
                 \qquad(S_0\le s\le a/\rho), \tag{1}
```

```math
 \frac1L\int_u^{u+L}M(s)\,ds
       \ \ge\ c\min\{L^2,\rho^{-2}\}
                 \qquad(u\ge0,\ L>0). \tag{2}
```

The upper bound holds at all times. Interpret $1/0=+\infty$. The argument for (1) puts positive probability at distances at least a positive constant times $s$. There is also a positive time-averaged probability at distances at least a fixed positive multiple of $\rho^{-1}$ on arbitrarily late intervals of length at least a constant times $\rho^{-1}$, for small $\rho$.

In particular, at each sufficiently large **finite** $b$,

```math
 \liminf_{L\to\infty}\ \inf_{u\ge0}
       \frac1L\int_u^{u+L}M(s)\,ds\ \ge\ c'(\lambda)e^{4b}. \tag{3}
```

Thus any uniform-in-time or eventual rms localization radius must grow at least as $e^{2b}$ upon cooling. Just asking for a clean disk of radius $s$ would in general cost order $\rho s^2$ in a union bound. An averaged transition-amplitude estimate here costs order $\rho s$.

There is a uniform version in the slow Trugman regime. For all sufficiently small $`\lambda>0`$, use $w=\lambda^6s$. There are **absolute** positive constants $`C_0,c_0,a_0`$ such that

```math
 \begin{aligned}
 M(s)&\ge c_0 w^2 && (C_0\le w\le a_0/\rho),\\
 \frac1L\int_u^{u+L}M(s)\,ds&\ge c_0\rho^{-2}
 &&(0<\rho\le a_0/(2C_0),\ L\ge 2a_0/(\lambda^6\rho)).
 \end{aligned}\tag{4}
```

In particular the distance lower bound in (3) need not lose a factor $\lambda^6$ for small hopping.

Section 7 gives a separate almost-sure, bounded-energy path result at **every** finite temperature, even if only concatenated six-hop diagonal loops are allowed. Section 8 gives a fixed-temperature spectral criterion for boundedness and proves existence of the limit of $M(s)/s^2$, which could be zero. Neither settles the convergence of $M(s)/(4s)$ or the boundedness of $M$ as $s\to\infty$ at fixed $`0< b<\infty`$. The bound (1) is useful far below the transition and can have an empty time range near it. The constants in (1)–(3) are existence bounds.

## 1. A common configuration space

Use spins of sign $\pm1$, with $S^z$ equal to half the sign. Write the undoped signs as $`\epsilon_z d_z`$, $`\epsilon_z=(-1)^{z_1+z_2}`$. Let $D$ be the set of edges with unequal $d$'s. The law of $D$ is stationary. In fact the proof of (1)–(4) uses only stationarity and the single-edge bound $\mathbb P(e\in D)\le\rho$.

Use basis vectors $(x,F)$ with hole $x$ and a **finite** set $`F\subset\mathbb Z^2\setminus\{x\}`$ of spins reversed relative to the undoped sample. Denote $(y,\varnothing)$ by $e_y$. Allowing all such states also includes sectors unused by a particular column of the evolution. Subtract the undoped sample energy by taking local differences, and subtract another 1 in units of $J$, the clean hole cost. Write $B(x,F)$ for the edge boundary of $F$ excluding edges incident to $x$, and $I_x$ for the four incident edges. Then the diagonal is

```math
 V_D(x,F)=V(x,F)-|D\cap B(x,F)|-\tfrac12|D\cap I_x|,
 \qquad V=\tfrac12|B(x,F)| . \tag{5}
```

Indeed each reversed bond changes energy by $+1/2$ or $-1/2$, and removal costs $1/4$ or $-1/4$. A density-density term constant in the one-hole space makes no difference.

For a hop $x\to y$, delete $y$ from $F$ and put $x$ in the new set precisely when

```math
 {\bf1}_{y\in F}={\bf1}_{xy\in D}.
```

This simply moves the sign at $y$ to $x$. Each directed lattice step gives a permutation with inverse the reverse step. The hopping matrix element can be taken to be $-\lambda$. For fermions in site-ordered basis on a finite box the additional reordering sign is $(-1)^{|i-j|-1}$ for site indices $i,j$. The phase $(-1)^i\epsilon_x$ at a hole of index $i$ cancels it on nearest neighbors. This also gives the infinite-volume rule by restriction to finite paths.

Write $`H_D=V_D-\lambda A_D`$, where $A_D$ sums the four moves, and $`U_D(s)=\exp(-isH_D)`$. These operators are unambiguous on the countable space since the hopping is bounded by $4\lambda$ and the real multiplication operator is self-adjoint on its maximal domain. Finite-support vectors are a core. The interaction-picture series after order $n$ has norm error bounded by $`\sum_{m>n}(4\lambda |s|)^m/m!`$, and a term of order $m$ travels at most $m$ lattice steps. In particular the infinite-volume column agrees with the local thermodynamic limit, also in second moment by inserting $m$ in the norm tail. For position $X$,

```math
 M(s)=\mathbb E\|XU_D(s)e_0\|^2.
```

Each velocity $`i[H_D,X_j]`$ has norm at most $2\lambda$. Integrating gives the upper bound in (1), using cutoffs or the series for the domain assertion.

In staggered variables the Gibbs model is ferromagnetic with weight $`\exp((b/4)\sum d_i d_j)`$. For the usual plus and minus thermodynamic limits and their mixtures, stationarity of $D$ follows directly. To include *any* DLR state below the transition one may use the two-dimensional Ising phase classification, [Coquille and Velenik, Corollary 1.1](https://arxiv.org/abs/1003.6034). No Ising classification is needed for the stationary-law results. For the low-temperature upper bound, in a plus-boundary box a disagreeing edge belongs in the dual to a simple polygon of disagreeing edges, by even degree. For each prescribed polygon of length $m$, flipping the inside injects that event into all configurations and gains $m/2$ in energy units. There are at most $2\cdot 3^{m-1}$ choices through a fixed edge and $m\ge4$. Taking limits gives $\rho=O(e^{-2b})$. For the lower bound, conditioned on all other sites either sign at a site has probability at least $1/(1+e^{2b})$. This proves the stated order.

## 2. An isolated mobile band for every hopping strength

Here $D=\varnothing$ and we write $H=H_\varnothing$. We give the spectral argument because assuming a quasiparticle pole, or inferring it from a short loop expansion for arbitrary $\lambda$, would leave a gap.

### 2.1. Sectors and fibers

The integer

```math
 q={\bf1}_{x\ {\rm odd}}-\sum_{z\in F}\epsilon_z
```

is the change in the number of up spins relative to a missing even-site up spin. It is conserved. The graph of each $q$ is connected. First move the hole to its target. With hole fixed at the origin, one can realize the three-cycle of the other corners of a plaquette by walking to its nearest corner, circling it, and undoing the approach. For a plaquette with farthest corner $(i,j)$, $ij\ne0$, the three sites are

```math
 (i,j),\ (i-\mathrm{sgn}i,j),\ (i,j-\mathrm{sgn}j).
```

A shortest approach avoids them. The triples cover the punctured lattice. In each quadrant one can decrease either nonunit absolute coordinate of the far corner by one and keep an overlap. Adjacent quadrants meet at axis sites. They generate every finitely supported even permutation there. To see this, grow a finite connected union one triple at a time. A triple meeting the old union in two points can be conjugated by the old alternating group, and inverted, to attach its new point using any old pair. If it meets in one point, conjugate to obtain $`(a\,x\,y),(b\,x\,y)`$ for distinct old $a,b$. Multiplying one by the inverse of the other attaches $x$, then the other triple attaches $y$. Three-cycles generate the alternating group by pairing transpositions. Equal spin counts allow a finite permutation, with its parity adjustable by exchanging two equal spins. Translation gives the same construction at any hole.

Fourier transform under even translations $`\Gamma=\{x:\epsilon_x=1\}`$. A fiber index is $i=(p,G)$ with $p$ the parity of $x$ and $G=F-x$. Use phases $e^{-ik\cdot x}$ in the transform, normalized Haar measure on a reciprocal cell, and actual displacement phases on the hops. Locally in momentum this convention works for both parities, with a fixed parity sign change possible across a cell boundary. Write $H_q(k)$ for the fibers. Each is a diagonal plus four bounded phased moves with common domain. Define $`E_q=\inf\sigma H_q(0)`$. Taking moduli lowers the form at zero momentum, and norm continuity of the hopping in $k$ shows that $E_q$ is also the bottom in the full sector. The projection of the graph stays connected.

Use the radius $`r_i=\max(\{0\}\cup\{|z|_\infty:z\in G\})`$, changing by at most one on a hop. Bounded-radius sets are finite. For any finite spin set $F$ the full boundary satisfies

```math
 |\partial F|\ge4\left|\sum_{z\in F}\epsilon_z\right|,
 \qquad |\partial F|\ge4\sqrt{|F|}.
```

The first follows by cancellation on internal edges, the second by counting nonempty rows and columns. Thus $E_q\to+\infty$ as $|q|\to\infty$, and bounded $V$ bounds the number of defects.

### 2.2. Escape of a distant spin set

Define

```math
 T_q=\min_{m\in\mathbb Z}\{E_{q-m}+2\max(1,|m|)\}.
```

We claim that the bottom of the form on $`r>R`$ has limit at least $T_q$, uniformly in $k$. It suffices to work in physical space, since the restriction is invariant under $\Gamma$, and the restricted fiber forms on any fixed finite vector are continuous in $k$.

Partition the physical hole positions into squares of side $\ell$ and discard hops crossing the cuts. Averaging the offset costs at most $4\lambda/\ell$ in the form on a unit vector, by $2|uv|\le |u|^2+|v|^2$. In each square the set of wrong spins outside is frozen, so further decompose by that set. Fix a large integer $N$. If each of the first $N$ successive exterior layers in sup distance from the square contains a defect, then $V\ge 2\sqrt N-2$ and the form is at least $2\sqrt N-2-4\lambda$. Choose $N$ making this at least $T_q$. Otherwise cut at an empty layer. When $`R>2\ell+2N`$, a nonzero restricted block has a nonempty fixed outer defect set $F_o$ beyond this layer. It contributes $|\partial F_o|/2\ge2\max(1,|m|)$, where $`m=-\sum_{z\in F_o}\epsilon_z`$. Erasing it embeds the remaining block as a compression of sector $q-m$, because the two boundaries are disjoint as edge sets and the hole cannot touch $F_o$. This proves the claim by letting $\ell$ increase.

Consequently if $`E_q<T_q`$, the bottom at zero momentum is an isolated eigenvalue of finite multiplicity. Indeed the lower bound outside a finite set bounds the dimension of the spectral subspace below any intermediate level by the size of that set. Taking absolute values and using the eigenvalue equation on a connected graph shows the ground vector can be chosen strictly positive and is simple (a nonzero ground vector vanishing at a site would contradict positivity of its modulus).

We record a decay fact for use twice. Whenever a real energy $E$ is uniformly below the exterior form bound, solutions
$(H_q(k)-E)f=g$ of bounded norm with exponentially decaying $g$ in radius have uniformly bounded $`\|e^{\alpha r} f\|`$ for some $`\alpha>0`$. For $`h_i=e^{\alpha\min(r_i,N')}`$, expand the form on $hf$ and subtract $\mathrm{Re}\langle h^2 f,g\rangle$. Each edge error is bounded by $`\lambda(h_i-h_j)^2|f_i f_j|`$ counting unoriented edges. Their sum is at most $`C\lambda\alpha^2\|hf\|^2`$ for $\alpha\le1$. On the other hand the exterior gap gives a form lower bound $`\delta\|hf\|^2-C'\|f\|^2`$ for $H_q(k)-E$ on $hf$, by separating a fixed finite interior and absorbing cross terms. Choose $\alpha$ small, use Cauchy–Schwarz and let $N'\to\infty$.

### 2.3. Strict binding in two dimensions

A competing magnetization sector cannot simply be ignored. We first prove

```math
 E_q<T_q\quad\Longrightarrow\quad E_{q\pm1}< E_q+2 . \tag{6}
```

Let $\phi$ be the positive normalized ground vector just obtained. At zero momentum apply the sum of single-site spin raisings, or lowerings, to $\phi$, calling the resulting nonnegative function $v$ in the adjacent sector. This is a pointwise sum over possible predecessors at the same hole, with coefficient one for each allowed flip. The sign of the change of $q$ is the sign of the change of up-spin count.

For clarity the sum converges and satisfies

```math
 \sum_{r_i\le R}v_i^2\le C(1+R)^2. \tag{7}
```

For terms adding a defect, a given output has at most $|G_{\rm out}|$ predecessors. Square by Cauchy–Schwarz and sum over inputs, each with at most $(2R+1)^2$ choices and weight $1+|G_{\rm in}|$. This weight is integrable against $\phi^2$ by exponential radius decay. For terms deleting a defect at relative site $z$, the norm of that contribution is at most $`\|\phi\,{\bf1}_{r\ge |z|_\infty}\|`$, summable over $z$.

Hopping intertwines these spin sums exactly, since the occupied sites before and after a hop are in bijection carrying their spins. The diagonal cost of flipping one occupied spin is at most 2. Hence pointwise

```math
 (H_{q\pm1}(0)-E_q-2)v\le0,
```

strictly at some site with $`v_i>0`$. Indeed a flip next to the hole costs at most $3/2$, and either required sign can be arranged there in sector $q$ by compensating far away. Positivity of $\phi$ gives strictness. All interchanges here are justified by (7), bounded degree and the bounded change of $V$ in one flip.

Let $h$ be 1 on a fixed radius ball containing this site and decrease linearly in $\log(1+r)$ to zero at radius $R$. In the form on $hv$, the contribution $`\sum_i h_i^2 v_i[(H_{q\pm1}(0)-E_q-2)v]_i`$ is at most a fixed negative number. The remaining term is $`\lambda\sum_{\{i,j\}}(h_i-h_j)^2v_iv_j`$. It is $O(1/\log R)$ by (7), since each dyadic annulus costs $O(1/\log^2 R)$. This finite trial vector proves (6).

Now minimize $E_n+2|n|$, choosing a minimizer of **largest** $|n|$. It has $`E_n<T_n`$. Otherwise some $m\ne0$ gives

```math
 E_{n-m}+2|n-m|\le E_n-2|m|+2|n-m|\le E_n+2|n|.
```

Equality would require $|n-m|=|n|+|m|$, contradicting the choice. If $n\ne0$, (6) towards zero contradicts minimality. Thus $n=0$, proving $`E_0<T_0`$ for every $`\lambda>0`$.

### 2.4. Dispersion and a summability estimate

Let $\Omega$ be the even empty index in sector zero. Near $k=0$ the simple ground eigenvalue $E(k)$ and projection $P(k)$ are analytic by expanding the resolvent on a small circle in the bounded hopping perturbation and integrating. The resulting projection is still rank one by norm continuity. Its weight $\langle\Omega,P(k)\Omega\rangle$ stays positive. Moreover $`E(k)>E(0)`$ for small nonzero $k$. Equality in the modulus bound would force all hopping phases to cancel against vertex phases since the modulus must be the strictly positive ground state at zero. A six-step walk east, north, west, south, east, north heals the empty configuration with displacement $(1,1)$. Reflection gives $(1,-1)$. Their phases cannot both be one near zero except at zero. In fact the Hessian at zero is positive definite. Write $\phi$ for the positive fiber ground vector at zero and $u(k)$ for a normalized analytic local eigenvector agreeing there. The eigenvalue equation at zero gives

```math
 E(k)-E(0)=\lambda\sum_{e=(i,j)}\phi_i\phi_j
 \left|\frac{u_i(k)}{\phi_i}-e^{i\theta_e(k)}\frac{u_j(k)}{\phi_j}\right|^2 ,
```

where each undirected edge is counted once with its hopping phase, including multiplicities. Expanding the squares gives the diagonal by the equation for $\phi$, with absolute convergence by the form domain and bounded degree. Along either finite healed loop the twisted differences telescope after multiplying by successive phases. Cauchy–Schwarz bounds the right side below by a positive constant times $`|u_\Omega(k)/\phi_\Omega|^2 |1-e^{ik\cdot h}|^2`$ for $h=(1,\pm1)$. Together these imply a quadratic lower bound near zero.

Thus we can fix a small open patch with $`|\nabla E|>2v_*>0`$ and positive weight.

On a compact subpatch the two vector families

```math
 p(k)=P(k)\Omega,\qquad
 z(k)=(H_0(k)-E(k))^{-1}_{P(k)^\perp}(1-P(k))\Omega
```

are smooth and satisfy

```math
 \sum_i(1+V_i)\sup_k |f_i(k)|<\infty\quad(f=p,z). \tag{8}
```

Here $H_0(k)$ denotes the clean **sector** $q=0$. Both have uniform exponential radius bounds by Section 2.2, first for $p$, then for $z$ using the reduced gap. On $V\le B$ this implies (8) since bounded defect count gives only polynomially many indices up to radius $R$. On $`V>B`$ the component equation bounds the envelope $`a_i=\sup_k|f_i(k)|`$ by

```math
 a_i\le \frac{\lambda\sum_{j\sim i}a_j+\sup_k|g_i(k)|}{V_i-\sup_k E(k)}
```

with $g=0$ or $\Omega-p$. Choose $B$ with $`4\lambda/(B-\sup E)<1`$. The high-to-high positive matrix contracts both $\ell^\infty$ and $\ell^1$. Iterating from the bounded envelope kills the remainder in sup norm, and the source from low indices and $g$ sums in $\ell^1$, treating $p$ first. Reusing the inequality now supplies the weight $V$.

## 3. An averaged amplitude estimate that costs one power of the bond density

Put $`u_s^D=U_D(s)e_0`$. For an event $A_x$ obtained by translating an event $A_0$ of the bond sample, a fixed relative set $G$, and fixed offset $h$, we have

```math
 \sum_x\mathbb E\,{\bf1}_{A_x}
    |\langle x+h,x+h+G\mid u_s^D\rangle|^2
 \le \mathbb P(A_0). \tag{9}
```

Indeed translate by $-x$ in each expectation and sum the squared entries of the **same row** of $U_D(s)$ over the initial columns $e_{-x}$. A sublattice restriction only decreases the sum. Thus for deterministic coefficients $a_x$, the sum of the expectations of the corresponding absolute amplitudes times $`{\bf1}_{A_x}|a_x|`$ is at most $`\mathbb P(A_0)\|a\|_2`$, by Cauchy–Schwarz in the product of counting and sample measure. The same estimate holds for a multiplier bounded by $`{\bf1}_{A_x}`$.

In particular, for a deterministic test vector $f$ with coefficients $f_i(x)$ at hole $x$ and index $i$,

```math
 \mathbb E|\langle(H_D-H) f,u_s^D\rangle|
 \le C_\lambda\rho\sum_i(1+V_i)\|f_i(\cdot)\|_2 . \tag{10}
```

Indeed (5) has at most $2V_i+4$ single-edge indicators. Each changed hop is a difference of two deterministic destination labels times a single-edge indicator. Apply (9) to each. No independence or time mixing has been used. Estimating only the norm of the change of a state would typically lose a square root of $\rho$.

## 4. Ballistic spreading and an empty-to-empty transition

Fix a smooth nonnegative nonzero cutoff $\chi$ supported inside the patch of Section 2.4. Define $`f_s,g_s,j_s`$ by their clean fiber transforms

```math
 \chi(k)e^{-isE(k)}p(k),\qquad
 \chi(k)e^{-isE(k)}\Omega,\qquad
 \chi(k)e^{-isE(k)}z(k),
```

respectively. By Parseval and (8), the right side of (10) is $O_\lambda(\rho)$ for all three, uniformly in time. All lie in the indicated operator domains by (5) and (8). Write

```math
 A(s)=\mathbb E\langle f_s,u_s^D\rangle,\quad
 B(s)=\mathbb E\langle g_s,u_s^D\rangle,\quad
 C(s)=\mathbb E\langle j_s,u_s^D\rangle ,
```

using inner products linear in the second argument. Differentiation or the integrated Schrödinger equations give

```math
 A(0)=m:=\int\chi\langle\Omega,P\Omega\rangle\,dk>0,\quad
 |A'(s)|\le K\rho,\qquad
 |C'(s)+i(B(s)-A(s))|\le K\rho . \tag{11}
```

The last equality up to error follows from $(H_0(k)-E(k))z(k)=\Omega-p(k)$. The derivative bounds are justified also by integrating first on finite time intervals, since the test vectors have uniformly bounded graph norms and (10) is integrable. In particular $`|C(s)|\le\|j_0\|`$.

Both $f_s$ and $g_s$ have norm $o(1)$ on $`|x|<v_*s`$ as $s\to\infty$. Indeed the phase $k\cdot(x/s)-E(k)$ there has gradient of norm at least $`v_*`$, so repeated integration by parts with its gradient divided by its squared norm gives $O_N(s^{-N})$ at each site in the fiber-index Hilbert norm. The smooth vector amplitudes have compact support. Sum the squares over $O(s^2)$ sites.

Write $`P_s(R)=\mathbb E\|{\bf1}_{|X|\ge R}u_s^D\|^2`$, and $`Q_s(R)=\sum_{|x|\ge R}\mathbb E|\langle e_x,u_s^D\rangle|^2`$. It follows that for some $`a,S_0,d>0`$,

```math
 P_s(v_*s)\ge d\qquad (S_0\le s\le a/\rho). \tag{12}
```

In fact $\mathrm{Re}A(s)\ge3m/4$ upon choosing $a$ small, and the inner part costs below $m/4$ for $s\ge S_0$. Bound the outer contribution by $`\|f_0\|\sqrt{P_s(v_*s)}`$. This proves (1).

For the late-time argument we need both endpoints to be empty relative to the **same** sample. Integrate (11) on $[S,2S]$. The mean of $\mathrm{Re}B$ is at least $`m-2K\rho S-K\rho-2\|j_0\|/S`$. Hence, shrinking $a$ and enlarging $S_0$ if necessary,

```math
 S_0\le S\le a/\rho\quad\Longrightarrow\quad
 \exists s\in[S,2S]:\quad Q_s(v_*s)\ge d. \tag{13}
```

Here the mean is at least $3m/4$, and $g_s$ has only empty indices, so the same outer norm estimate applies with $`\|g_0\|`$ and perhaps a smaller $d$. This averaging separates the mobile band from other spectral contributions without assuming their decay.

## 5. Transfer to arbitrarily late intervals

We need a separation inequality for two times $r,r+s$. It is important that the spatial multiplier factor under translation, since Bessel's inequality requires testing against a fixed vector. Use

```math
 \sqrt{\sum_x |e^{i\theta\cdot x}-1|^2
            \mathbb E|\langle e_x,U_D(s)e_0\rangle|^2}
 \ \le\ \sqrt{D_{r+s}(\theta)}+\sqrt{D_r(\theta)}, \quad
 D_r(\theta)=\mathbb E\|(e^{i\theta\cdot X}-1)u_r^D\|^2 . \tag{14}
```

Insert $e^{i\theta\cdot X}$ between the evolved columns, subtracting it from $e^{i\theta\cdot x}$ on one side and subtracting 1 from it on the other. The latter term is bounded by Bessel's inequality over $`U_D(r)e_x`$. For the former, translate by $-x$ in each expected square. The phase at $x$ factors out, leaving the same first vector $`(1-e^{-i\theta\cdot X})U_D(r)e_0`$ tested against $`U_D(r+s)e_{-x}`$. Bessel and the triangle inequality give (14).

Averaging the square of (14) with $\theta$ Gaussian of covariance $R^{-2}I$ gives, for $`R>0`$,

```math
 (1-e^{-1/2})Q_s(R)\le
 2\sum_{j\in\{r,r+s\}}\mathbb E\langle u_j^D,
 (1-e^{-|X|^2/(2R^2)})u_j^D\rangle . \tag{15}
```

In particular $M(r)+M(r+s)\ge (1-e^{-1/2}) R^2 Q_s(R)$. If $`Q_s(R)\ge d>0`$, choosing a sufficiently small fixed $`\gamma>0`$ also yields $`P_r(\gamma R)+P_{r+s}(\gamma R)\ge c_d>0`$, by bounding the multiplier inside by $\gamma^2/2$.

Take $`S=\min\{L/4,a/\rho\}`$. If $S\ge S_0$, use (13), (15) with $`R=v_*s`$, and integrate $r$ over $[u,u+L-s]$. Since $s\le L/2$, this proves (2) and the stated positive time-averaged tail for large windows at small density. For the remaining case take $`s=\min(L/2,s_*)`$ with fixed sufficiently small $`s_*>0`$.

In this small-window case put $P={\bf1}_{X=0}$. Uniformly over samples, every vector $h=Ph$ satisfies

```math
 \|(1-P)U_D(s)h\|\ge \lambda s\|h\|\quad (0<s\le s_*).
```

In interaction picture the first-order term with its phases replaced by one has norm $`2\lambda s\|h\|`$ since the four destinations are orthogonal and each move is a bijection. Each hop changes the diagonal by at most $3/2$ (three removed and three added bonds), so the phase replacement costs $`O(\lambda s^2)\|h\|`$, and the remaining series costs $`O_\lambda(s^2)\|h\|`$. Apply the estimate to the at-origin part of $u_r^D$ and bound the contribution of the complement by its norm. If the at-origin norm is below $1/2$, the complement already has squared norm at least $3/4$. Otherwise the sum of the two outside norms is at least $\lambda s/2$. Thus $M(r)+M(r+s)\ge c_\lambda s^2$. Integrate as before. Since $\min(L,1/\rho)$ is bounded by a fixed constant when $`S<S_0`$, this finishes (2).

## 6. Uniform control on the sixth-order time scale

We prove (4) separately to avoid constants that degenerate in the limit of slow hopping. Introduce $I:\ell^2(\Gamma)\to\mathcal H$ by $`I\delta_y=e_y`$. In the clean sector $q=0$, the kernel of $V$ is precisely the range of $I$. Indeed a configuration with zero boundary away from the hole is constant in staggered variables on the connected punctured lattice, so its finite wrong set is empty. There is a gap at least $1/2$ on the complement.

For complex $\lambda$ of sufficiently small modulus define the Riesz projection $\Pi$ about zero on the circle of radius $1/4$ and the translation-covariant operators

```math
 W=\Pi I(I^*\Pi I)^{-1},\qquad K=I^* H W .
```

The resolvent Neumann series converges in column-sum norm (supremum of absolute column sums), row-sum norm and operator norm, by the bounds 4 for both the unperturbed resolvent and adjacency. Thus $W=I+O(\lambda)$, $`I^*W=1`$, $HW=WK$. For the last identity the range of $\Pi$ is a graph over $\mathrm{ran} I$, since $`\|\Pi-II^*\|<1`$ and $`I^*\Pi I`$ is invertible. For real $\lambda$, $K$ is scalar convolution with real multiplier $E(k)$, the isolated eigenvalue in each fiber.

The coefficient $W_n$ of $\lambda^n$ in $W$ has column-sum norm at most $C^{n+1}$, and $`W_n\delta_y`$ is supported on configurations reachable in at most $n$ clean hops from $e_y$. Indeed each coefficient in the resolvent expansion counts hops between diagonal factors. The series for the inverse on the empty subspace concatenates such paths, so preserves the support assertion. Bounds follow from convergence on a fixed small circle in $\lambda$. The corresponding statements hold for $K$ by $`I^*V=0`$. In particular every boundary or incident edge for a configuration reached in $n$ steps lies within sup distance $n+1$ of $y$, and $V\le 2n$.

### 6.1. The first translating term

With $`Q=1-II^*`$, elimination of $QW$ in a fiber gives

```math
 E=-\lambda^2\langle\Omega,A Q(QVQ-\lambda QAQ-E)^{-1}_{Q} Q A\Omega\rangle ,
```

where $A$ includes the momentum phases. Expand the inverse around $QVQ$. A translating term needs a path between distinct healed holes. Through six hops the only such paths are the two orientations for each of the four diagonal displacements. This small enumeration can be reproduced by starting at $(0,\varnothing)$ and replacing each record $(x,F)$ by the four records

```math
 \left(y,(F\setminus\{y\})\cup
 \begin{cases}\{x\}&y\notin F\\\varnothing&y\in F\end{cases}\right),
 \quad y\sim x .
```

At depths 1 through 6 the counts with empty set and nonzero displacement are $0,0,0,0,0,8$, with multiplicity. The five intermediate energies in each translating record are $3/2,5/2,3,5/2,3/2$. Terms inserting lower-order $E$'s cannot contribute to translation through order six since they start at order two and the shorter healed walks are stationary. Odd orders vanish by hole parity. Hence

```math
 E(k)=\kappa(\lambda)-\frac{128}{675}\lambda^6\cos k_1\cos k_2
                    +O(\lambda^8), \tag{16}
```

where $\kappa$ is the constant Fourier coefficient. Indeed $`2/[(3/2)^2(5/2)^2\,3]=32/675`$ per diagonal. The error holds in absolute Fourier sum and with any fixed number of momentum derivatives by the column bounds and displacement at most $n$ at order $n$. In particular $`\sum_{h\ne0}|K_h|=O(\lambda^6)`$, where $K_h$ is the displacement kernel.

### 6.2. Removing centers close to bad bonds

Choose a fixed nonnegative smooth cutoff $\chi$ with positive integral inside a patch where the gradient of the order-six coefficient in (16) is bounded away from zero. On $\Gamma$ let $a_s$ have transform $\chi e^{-isE}$, so $`i\dot a_s=K a_s`$. Define $C_D$ on $\Gamma$ as multiplication by $\eta_y$, which is one if there is no edge of $D$ with an endpoint within sup distance 7 of $y$, zero otherwise. Thus $\mathbb P(\eta_y=0)\le C\rho$. Test the physical evolution against

```math
 b_s^D=W C_D a_s .
```

The exact error in its equation is

```math
 (H_D-i\partial_s)b_s^D
 =(H_D-H)W C_D a_s+W[K,C_D]a_s .
```

We claim

```math
 \mathbb E|\langle (H_D-i\partial_s)b_s^D,u_s^D\rangle|
                   \le C\lambda^6\rho. \tag{17}
```

For the first term expand $W\delta_y$ by order. All orders $`n<6`$ vanish after the difference and cutoff, by the support assertion and (5). For each remaining entry its diagonal and hop differences are sums of at most $C(n+1)$ bounded multiples of single-edge indicators, times $\eta_y$. The output labels for each such term are translates by $y$ of fixed labels. Apply (9) with coefficients $a_s(y)$, whose $\ell^2$ norm is fixed. Summation costs at most $C\rho\sum_{n\ge6}(n+1)C^{n+1}\lambda^n$. For the commutator a shift $h$ comes with $`K_h(\eta_y-\eta_{y+h})`$. The difference vanishes at $h=0$, and is supported on a translated event of probability at most $2C\rho$ for each other $h$. Apply (9) after each fixed entry of $W\delta_{y+h}$, and sum by its column bound and (16). This proves (17). Absolute convergence also with weight $1+V$ justifies the domains and differentiations.

Now $`I^*W=1`$ gives $`\mathbb E\langle b_0^D,e_0\rangle=(\mathbb E\eta_0)\int\chi`$. Replacing $b_s^D$ by $I a_s$ in the expected overlap costs at most $C\lambda+C\rho$, by $W-I=O(\lambda)$ and (9) for the omitted centers. Thus

```math
 \mathrm{Re}\mathbb E\langle I a_s,u_s^D\rangle
 \ge \int\chi-C(\lambda+\rho+\lambda^6\rho s).
```

By (16), the nonstationary phase argument of Section 4 is uniform with time variable $w=\lambda^6s$, after dropping the scalar phase from $\kappa$. Therefore there are absolute $`d,v>0`$ such that $Q_s(vw)\ge d$ for $`C_0\le w\le a_0/\rho`$ if $\lambda$ is sufficiently small. This proves the first part of (4). Take $w=a_0/\rho$ and apply (15) on a window of length at least $2s$ to obtain the second. This argument controls errors over the whole stated time scale, even when an order-eight phase correction has become large.

### 6.3. A limiting velocity distribution when both temperature and hopping go to zero

There is also a quantitative approximation to the full position law. Use the same comparison with $\chi=1$ on the entire momentum torus. One can avoid the linear loss in $\lambda$ by keeping the dressed vector until the last step. Since $`I^*(W-I)=0`$, one has
$`\|b_s^D\|^2\le(1+C\lambda^2)\|C_D a_s\|^2\le1+C\lambda^2`$.
The initial overlap and the integrated error (17) then give
$`\mathbb E\|b_s^D-u_s^D\|^2\le C(\lambda^2+\rho+\rho w)`$.
Also $`\mathbb E\|(1-C_D)a_s\|^2\le C\rho`$ by stationarity. It follows that

```math
 \mathbb E\|u_s^D-Ia_s\|^2\le C(\lambda^2+\rho+\rho w). \tag{17a}
```

In particular the total variation distance of the annealed hole law from $|a_s|^2$ is at most $C(\lambda+\sqrt{\rho(1+w)})$, by Cauchy–Schwarz on the difference of squared norms at each position.

In **any joint limit** $\lambda\to0,\ w\to\infty,\ \rho w\to0$, the random position divided by $w$ therefore converges in distribution to

```math
 \nabla e(k),\qquad e(k)=-\frac{128}{675}\cos k_1\cos k_2 ,
```

for uniform momentum $k$ on the dual torus of $\Gamma$. Indeed the characteristic function of the approximating law at argument $\xi$ is the momentum average of $`\exp(is[E(k)-E(k-\xi/w)])`$. By (16) its integrand converges uniformly to $\exp(i\xi\cdot\nabla e(k))$. Testing with truncated squared radius and then increasing the truncation gives the explicit bound

```math
 \liminf \frac{M(s)}{w^2}\ \ge\
 \int|\nabla e(k)|^2\,dk=\tfrac12(128/675)^2.
```

The average may be computed on the full square torus by periodicity. This is a lower bound only, since a vanishing mass traveling faster can affect a second moment.

## 7. A different result at every finite temperature — bounded magnetic excursions along escape paths

Consider the path diagnostic of [Yang, Anand and Nielsen, Sec. VI and Fig. 10](https://arxiv.org/abs/2507.16042). If the optimization is over *all* consecutive Trugman loops instead of their greedy rule, there is almost surely a path tending to infinity with a bounded absolute change of magnetic energy, **including the intermediate nearest-neighbor hops**. The random bound has finite second moment at each fixed finite $b$. Thus the standard deviation can stay bounded over distance for a suitable path choice. This does not give a lower bound on the unitary probability of following any such path.

Identify the even sites $A$ with a square grid using axes $(1,1),(1,-1)$, and the odd sites $B$ with its dual grid of face centers. A six-hop walk around a physical plaquette through one and a half turns transposes the hole with the other $A$ vertex and swaps the two $B$ spins straddling that $A$-edge. This permutation follows by tracking the four labels around the plaquette, regardless of their colors.

**A local repair.** At the initial hole, take the two unit $A$-squares sharing the intended directed edge. Denote by $U,V$ the two four-step circuits of these squares starting with that edge, using the six-hop operation for every step. Label the hole $`*`$, the common next vertex 8, and write the circuits as

```math
 (*\,8\,9\,10\,*),\qquad (*\,8\,11\,12\,*).
```

The labels 0 and 1 are the respective $B$ centers. Label the other six neighboring centers so that the four successive $B$ swaps are

```math
 U:\ (01),(02),(03),(04),\qquad V:\ (10),(15),(16),(17).
```

Here $(ij)$ interchanges the two single-digit labels. Reading left to right, the word

```math
 V\,U\,V^{-1}\,U\,V\,U^{-1}\,U^{-1}\,V^{-1}\,U^{-1}\,U^{-1}
```

returns every $A$ label and gives the $B$ contents $(2,0,1,3,4,5,6,7)$ in position order. This can also be checked by multiplying the displayed swaps and the $A$-edge swaps. If spins 0 and 1 differ, spin 2 agrees with one of them. The word or its inverse therefore exchanges the colors at 0 and 1 and leaves every other color intact. If they agree, do nothing. Then make the intended step. We now have a vacancy move on $A$ with **all** $B$ colors restored, using at most 41 six-hop operations in a fixed neighborhood.

**Blocks.** For an integer $N\ge3$, partition $A$ into $N\times N$ blocks with the origin in block zero. A block is good if it contains both signs of the original spins. Given the odd spins, the even spins are independent by the Gibbs conditional law, with both probabilities at least $p_b=(1+e^{2b})^{-1}$. Hence any prescribed $k$ distinct blocks are all bad with probability at most $(2e^{-p_bN^2})^k$.

The probability that block zero fails to belong to an infinite edge-connected good component is at most $`C_b e^{-c_b N^2}`$ for large $N$. Here are details of the counting. If zero is good and its component finite, the boundary edges of the component in the dual block lattice have even degrees and decompose into simple polygons. Some polygon surrounds zero, by parity along a generic ray from zero. For length $m$, at least $m/4$ distinct bad blocks touch its edges, since every boundary edge has a bad neighbor. Allow either side per edge, at most $2^m$ choices. At most $C(m+1)^2 4^m$ polygons are possible by choosing a start within distance $m+1$ and listing steps. Summing with the preceding bad-block bound and adding the probability that zero is bad proves the claim. Thus the first successful $N$ has moments of every order.

Choose an infinite simple ray of good blocks starting at zero (extend along a child with infinitely many descendants in the tree of finite simple paths). In each choose a representative of the sign originally removed, starting at the origin. Transfer the vacancy between consecutive representatives, restoring the entire spin pattern except at the new hole. Within the rectangular union, ordinary vacancy slides on $A$ suffice to move to the desired endpoint and permute the remaining colors. For the permutation argument one can first conjugate by a path taking the vacancy to a corner, use the triples of Section 2.1 within the rectangle with that corner as origin, and undo the path. These triples connect the punctured rectangle, and duplicate colors remove the parity restriction. The counts agree because the representatives have equal original signs. Implement every slide with the local repair.

At each transfer only $O(N^2)$ sites in the enlarged rectangle can differ from the original undoped sample. Relative to the initial hole state one must also allow for the original missing spin. Thus $|\Delta E|\le C J(N+1)^2$ throughout, with an absolute constant. The path tends to infinity because the block ray leaves every finite set. Choices can be made measurably by a fixed order and testing for arbitrarily long extensions. This also bounds the second moment of the sample-dependent energy envelope. Repeated vertices in the graph of configurations at loop endpoints can be removed by chronological loop erasure, since each bounded region is eventually left. There is no claim that the path is shortest, greedily selectable, or dynamically preferred.


## 8. An exact criterion at fixed finite temperature

The nonequilibrium initial ensemble poses a problem for stationary current arguments. The following reduction gives a positive-measure criterion with explicit finite comparison constants. It does not evaluate the low-frequency mass.

Take a large square with frozen exterior drawn from the undoped Gibbs law and condition on that exterior. Use a hole uniformly placed in the square after sampling the interior spins. In this section write $V_\Lambda$ for the **unsubtracted** dimensionless one-hole Ising energy on all internal and crossing bonds, with no density term. Let $`H_\Lambda=V_\Lambda+T_\Lambda`$ include hopping only inside the square. Work in the physical basis of all hole positions and remaining spins. If $Z$ is the conditional undoped partition function, the diagonal initial density $R_\Lambda$ on a configuration with hole $x$ is

```math
 R_\Lambda=\frac{e^{-bV_\Lambda}}{|\Lambda|Z}\,
       2\cosh\left(\frac b4\sum_{y\sim x}\sigma_y\right),
```

with signs $\sigma_y$, by summing out the removed spin. Put $`G_\Lambda=e^{-bH_\Lambda}/\mathrm{Tr}e^{-bH_\Lambda}`$.

There is a uniform form comparison

```math
 K_b^{-1}G_\Lambda\le R_\Lambda\le K_b G_\Lambda,\qquad
 K_b=\cosh(b)\exp\left(16\lambda\int_0^{b/2}e^{3z/2}\,dz\right). \tag{17b}
```

To see it, $`Y(z)=e^{-zH_\Lambda}e^{zV_\Lambda}`$ solves $`Y'=-Y e^{-zV_\Lambda}T_\Lambda e^{zV_\Lambda}`$. The right multiplier has row and column absolute sums at most $4\lambda e^{3z/2}$ since the change per hop is at most $3/2$. Thus $Y(b/2)$ and its inverse have norm at most $\exp(4\lambda\int_0^{b/2}e^{3z/2}dz)$ by integration. Use $`Y^*Y`$ and then normalize the trace, costing the fourth power of this bound. The removed-spin factor costs at most $\cosh b$. This proof does not assume exponential operator monotonicity.

For $`v_j=i[H_\Lambda,X_j]`$, use eigenvectors $n,m$ with energies $`E_n,E_m`$ and Gibbs weights $g_n$ from $G_\Lambda$. Form the exterior-averaged positive measure

```math
 \mu_\Lambda=\mathbb E_{\rm ext}
 \sum_{j=1}^2\sum_{n,m}g_n|\langle m|v_j|n\rangle|^2
                    \delta_{E_m-E_n}.
```

Its mass is at most $8\lambda^2$, and its second moment is bounded uniformly since $`[H_\Lambda,v_j]`$ is bounded by the same per-hop energy estimate and the bounded hopping norm. Thus there are subsequential weak limits $\mu$. For **any** such limit put

```math
 F(s)=\int \frac{4\sin^2(s\omega/2)}{\omega^2}\,d\mu(\omega)
```

with value $s^2$ in the integrand at zero. Then

```math
 K_b^{-1} F(s)\le M(s)\le K_b F(s). \tag{18}
```

Indeed the expectation of $`\sum_j(X_j(s)-X_j)^2`$ in $G_\Lambda$ equals the finite-volume integral by integrating the velocities. In $R_\Lambda$ it is the physical mean-square displacement, since the initial states are position eigenvectors. This converges after exterior averaging to $M(s)$ for each fixed $s$, by the hop expansion of Section 1 and the vanishing fraction of starts near the boundary. Stationarity of the bond law makes each bulk starting point equivalent. The integrand is bounded continuous at fixed $s$, proving (18).

In particular

```math
 \sup_s M(s)<\infty
 \quad\Longleftrightarrow\quad
 \int |\omega|^{-2}\,d\mu(\omega)<\infty, \tag{19}
```

counting any atom at zero as divergent. More quantitatively,

```math
 L^{-1}\int_0^L M(s)\,ds
 \asymp_{b,\lambda}
 \int\min\{L^2,|\omega|^{-2}\}\,d\mu(\omega).
```

The averaged kernel equals $2(1-\sin(L\omega)/(L\omega))/\omega^2$, comparable to the displayed minimum by its Taylor expansion and positivity away from zero. This proves necessity in (19) by monotone convergence, and sufficiency follows directly from (18). Thus unbounded peaks would force the running mean to tend to infinity. The comparison constants may be very large as $b$ increases. Even an order-linear comparison would not by itself establish a diffusion limit for the initial ensemble.

The ballistic coefficient actually **has a limit** at every fixed finite $b$. In the common Hilbert space of square-integrable sample-dependent pairs of vectors, put

```math
 B_s(D)=s^{-1}U_D(s)^* X U_D(s)e_0,\qquad
 h_s(\omega)=s^{-1}\int_0^s e^{iz\omega}\,dz.
```

For $`s,t'>0`$, the same finite-volume comparison applied to the sum of squares of the difference of the two time-averaged velocities gives

```math
 \mathbb E\|B_s-B_{t'}\|^2\le K_b\int |h_s-h_{t'}|^2\,d\mu .
```

For the thermodynamic limit here one can expand each integrated velocity $`U_D(z)^*v_j U_D(z)`$ on both sides of $v_j$ in the interaction picture. Truncating both series gives finite support for fixed truncation, with uniform error on each fixed time interval by bounded velocity and the factorial norm tails. Recentring each initial column removes its initial coordinate. Thus cross terms converge as well. Since $h_s$ is bounded by one and tends to $`{\bf1}_{\{0\}}`$, dominated convergence makes $B_s$ Cauchy. Consequently

```math
 \lim_{s\to\infty} M(s)/s^2
   \in [K_b^{-1}\mu(\{0\}),K_b\mu(\{0\})],
```

where the bounds follow from (18). Whether the atom is present remains open here. Even if it vanishes, the integral in (19) may diverge.

## 9. Scope relative to the sources

* [Hahn, Bohrdt and Grusdt, Phys. Rev. B 105, L241113](https://doi.org/10.1103/PhysRevB.105.L241113) ([preprint](https://arxiv.org/abs/2109.09732), Fig. 1 and discussion following it) study the same square-lattice quench using a truncated basis and finite observation times. They explicitly discuss a longer time scale for coherent loops. The bounds here take no string cutoff, and (3) applies to arbitrarily late time averages. These bounds do not locate a critical temperature for transport.
* [Yang, Anand and Nielsen, Phys. Rev. B 112, 165129](https://doi.org/10.1103/clhr-4h26) ([preprint](https://arxiv.org/abs/2507.16042), Sec. VI) distinguish ladder dynamics from their square-lattice path analysis. Section 7 concerns the optimized path question. It does not contradict the reported sample statistics for their particular algorithm. Sections 1–6 use no assumption that a lowest-barrier path dominates.
* The loop mechanism itself is established physics, see [Trugman, Phys. Rev. B 37, 1597](https://doi.org/10.1103/PhysRevB.37.1597) and the variational treatment by [Berciu and Fehske](https://arxiv.org/abs/1107.2726). The point here is the binding argument for all $\lambda$, the density-linear amplitude control, and the resulting temperature-dependent lower bounds. No priority claim about the sixth-order mechanism is intended.

The remaining obstruction is at fixed positive defect density on time scales **beyond** those controlled in (11) or (17). An extensive family of low-energy paths need not carry coherent probability at those times. Neither a bounded second moment nor diffusive, subdiffusive or superdiffusive unbounded motion is selected by these estimates. In physical units a diffusion limit, if it exists, is $J\lim_{s\to\infty}M(s)/(4s)$.

### Reproducible checks

The accompanying standard-library verifier checks the finite combinatorics, local energy conventions, and algebraic identities used in the proof, including negative controls. The infinite-volume, spectral, and asymptotic estimates are analytic arguments and are not certified by finite enumeration.

