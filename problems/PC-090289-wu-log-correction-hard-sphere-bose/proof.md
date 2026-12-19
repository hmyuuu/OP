# Hard spheres at the Wu scale — a one-sided bound and a reduction of the other side

## Result for PC-90289

Use the kinetic energy $`-\sum_i\Delta_i`$, exclusion distance $a$, $\gamma=\rho a^3$, and put

```math
 B=\frac{128}{15\sqrt\pi},\qquad W=8(4\pi/3-\sqrt3),\qquad
 F(\gamma)=1+B\sqrt\gamma+W\gamma\log\gamma .
```

I obtain the **upper bound on the energy**

```math
 \quad e_a(\rho)\le 4\pi a\rho^2 [F(\gamma)+C\gamma].\quad       \tag{1}
```

In particular the **liminf** of the quotient in the question is at least $W$, since $`\log\gamma<0`$. The limsup bound is open in this argument.

Sections 1–3 prove (1) using only an elementary one-sided comparison and the regular-potential upper bound of [Brooks, Oldenburg, Saint Aubin and Schlein, Theorem 1](https://arxiv.org/abs/2506.04153). Sections 4–8 give a stronger, two-sided comparison, independent of any many-body asymptotic. In units $a=1$ let

```math
 v_k(x)=2k^2{\bf1}_{|x|<R_k},\qquad
 R_k-k^{-1}\tanh(kR_k)=1,\qquad k\ge1 .
```

For the energy density $e_k^{\rm bar}$ with pair potential $v_k$, I obtain

```math
 \boxed{\quad |e_1(\rho)-e_k^{\rm bar}(\rho)|\le C\rho^3/k,\qquad
 e_1(\rho)-e_k^{\rm bar}(\rho)\le C\rho^3/k^2 .\quad}            \tag{2}
```

Here $e_1$ on the left denotes **hard spheres**. The constants and the dilute threshold are independent of $k$. In particular the missing lower bound is equivalent to the same lower bound for **one fixed bounded barrier**. Section 9 also gives the reduction to a smooth repulsive interaction. Neither comparison assumes a dilute expansion uniform over a family of regular potentials. Section 10 gives a sharp threshold for barriers of unadjusted radius. As a further consequence of (2) and a finite-potential lower estimate, Section 11 gives

```math
 e_a(\rho)\ge 4\pi a\rho^2[1+B\sqrt\gamma-C\gamma^{1/2+1/1615}].
```

### 1. Boxes and limits

Dilation $x=a x'$ gives $`e_a(\rho)=a^{-5}e_1(\gamma)`$. Henceforth $a=1$. Write $Q=(0,L)^3$, $d=N/L^3$, $E_N(k)$ for the ground energy with $v_k$ in $Q$, and $E_N(\infty)$ for the infimum of kinetic energy on normalized $H^1_0(Q^N)$ functions vanishing a.e. on the forbidden set. All wave functions can be taken symmetric. In fact replacing any wave function by the square root of the permutation average of its squared modulus preserves potential integrals and does not increase kinetic energy, by the norm gradient inequality. For finite $k$ the real positive normalized ground state is unique by positivity improvement of the Dirichlet heat kernel with bounded potential. We use zero extension at outer walls.

We use the eigenvalue equation against arbitrary form-domain tests, since the same minimum is attained even without the symmetry constraint. Here and below $C$ denotes constants independent of $k,N,L,d$ for $d$ small and $L$ large. The function defining $R_k$ increases strictly in $`R>0`$ from zero to infinity and $`1<R_k<1+1/k`$. For $1\le n\le N$, with $E_0(k)=0$,

```math
 0\le E_n(k)-E_{n-1}(k)\le C(d+L^{-2}), \qquad k\in[1,\infty].       \tag{3}
```

The lower inequality follows by removing a particle and dropping nonnegative terms. For the upper one multiply the old state by a function of the new position $x$ and old positions $X$. Take a smooth wall cutoff between 0 and 1 equal to 1 in the central half-cube with derivative bounded by $C/L$, times $`\min_{j<n}h(|x-x_j|)`$, using 1 for the empty minimum. Here $h$ rises linearly from 0 to 1 between 2 and 3 and is constant otherwise. The integral of its product with the wall cutoff, squared, is at least $cL^3$ for every $X$ at small $d$. The sum of squared gradients of the multiplier in **all** coordinates integrated in $x$ is at most $C(L+n)$ by the nearest-point rule a.e. New interactions vanish. Testing the old eigenvalue equation against the old state times the square of the multiplier leaves precisely this gradient cost above $E_{n-1}$ times the new squared norm. The form calculation also applies in the hard domain, where existence at these densities follows by compactness and the same construction.

For completeness, the thermodynamic limit exists here without a choice of subsequence. For any small fixed $`\rho>0`$ take boxes $`L_j,N_j`$ realizing the joint lower limit of energy per volume at $\rho$. Tile a much larger box by cells of side $L_j+3$, with independent Dirichlet states in inner cubes of side $L_j$. A fraction $1-\epsilon$ have $N_j$ particles, the others $\lfloor 2\rho L_j^3\rfloor$, up to rounding the cell counts. For fixed $`\epsilon>0`$ and sufficiently large $j$ their asymptotic combined density exceeds $\rho$. Thus on any target sequence of density tending to $\rho$ one eventually has enough particles, and can use monotonicity in particle number. Products have no interactions across cells. The filler energy per inner volume is bounded by (3). Taking first the large-box upper limit, then $j\to\infty$, then $\epsilon\downarrow0$ proves equality with the joint lower limit. If one uses the closure of smooth functions supported strictly inside the allowed configuration space for hard spheres, dilate each test state by $1+\delta$ into a slightly larger cube with positive wall margin and mollify with support radius smaller than the new margins. The same tiling argument with $\delta\downarrow0$ and filler cells proves equality of the two thermodynamic conventions.

At fixed $N,L$,

```math
                   E_N(k)\longrightarrow E_N(\infty).              \tag{4}
```

Indeed (3) gives compactness in $L^2$, and the mass in each unit collision ball is $O(k^{-2})$. This gives the lower limit. For the upper limit test the hard ground state. For any pair, in $`y=x_i-x_j=r\omega`$, with center and spectators fixed, its radial trace vanishes at 1. The integral of $k^2|\psi|^2$ in $`1<r<1+1/k`$ is bounded by $C$ times the integral there of $|\partial_r\psi|^2$, by the fundamental theorem of calculus. This tends to zero. This proof does not assert monotonicity in $k$.

### 2. A one-sided comparison by the pair marginal

Write $R=R_k$. The zero energy solution of $(-2\Delta+v_k)f=0$ normalized to 1 at infinity satisfies

```math
 r f_k(r)=
 \begin{cases}
 (R-1)\sinh(kr)/\sinh(kR),&r\le R,\\
 r-1,&r\ge R .
 \end{cases}                                                       \tag{5}
```

Matching the derivative gives exactly the defining equation for $R$. For $`p>0`$ set

```math
 D(p,R)=\int_0^R\frac{\sinh^2(pr)}{\sinh^2(pR)}\,dr
        =\frac{\coth(pR)-pR\,{\rm csch}^2(pR)}{2p}.
```

Implicit differentiation gives $R'=-2D(k,R)/k$. Also $pD(p,R)$ increases in $p$ because $`(\coth z-z\,{\rm csch}^2 z)'=2\,{\rm csch}^2 z\,(z\coth z-1)>0`$.

Let $\psi$ be the finite- $k$ normalized ground state. Resolve $`x_1,x_2`$ into $`z=(x_1+x_2)/2`$, $`y=x_1-x_2`$, with Jacobian 1 and kinetic energy $`-\Delta_z/2-2\Delta_y`$. Let $X$ denote the remaining variables and define

```math
 P(r)=r^2\int |\psi(z+r\omega/2,z-r\omega/2,X)|^2\,d\omega\,dz\,dX,
 \quad I=\int_0^R P(r)\,dr,\quad \mu=E_N(k)-E_{N-2}(k).
```

Use unnormalized sphere measure. For $N\ge2$ the energy derivative is

```math
 E_N'(k)=\binom N2\,[4kI+2k^2R'P(R)] .                            \tag{6}
```

To see this, the difference in energies is bounded on either side by the potential difference tested in the two endpoint states. As $k'\to k$, compactness, bounded potentials locally in $k$, and uniqueness give strong $L^2$ and then strong $H^1$ convergence by convergence of the kinetic norms. On any closed radial interval away from zero this implies uniform convergence of the $`L^2(d\omega\,dz\,dX)`$ traces by one-dimensional Sobolev embedding. The moving shell therefore gives the stated surface term, and the derivative is continuous.

The crucial inequality is

```math
 I\le D(q,R)P(R),\qquad q=(k^2-\mu/2)^{1/2}.                       \tag{7}
```

We take $L$ large with $L^{-2}\le d$ and $d$ small, so $0\le\mu\le Cd$ by (3). In $`0<r<R`$ put $U=r\psi$ with values in the Hilbert space of the trace above. Then $`u=\|U\|=\sqrt P`$ obeys $u''\ge q^2u$ weakly. Indeed test the ground state equation with $`\psi\,\phi(r)/(\|U\|^2+\varepsilon^2)^{1/2}`$ for $\phi\ge0$ smooth supported inside the interval. This preserves the wall condition. The radial Dirichlet form for $\psi$ becomes that for $U$ with measure $dr$ by integration by parts. The angular term, center kinetic energy and interactions with spectators are nonnegative, and the spectator Hamiltonian is bounded below by $E_{N-2}$. Writing $`u_\varepsilon=(\|U\|^2+\varepsilon^2)^{1/2}`$, the radial term divided by 2 is

```math
 \int u_\varepsilon'\phi'+
 \int \frac{\phi}{u_\varepsilon}(\|U'\|^2-|u_\varepsilon'|^2).
```

Drop the second integral and let $\varepsilon\downarrow0$. In these manipulations $U$ is taken after zero extension. For smooth compactly supported approximants the radial identity is $`\int_0^\infty\|(r\psi)'\|^2\,dr=\int_0^\infty r^2\|\partial_r\psi\|^2\,dr`$, with zero trace at 0. Completion gives $U\in H^1$ and $U(0)=0$. On compact radial subintervals the scalar multiplier used in the test is $H^1$ and bounded. It can be approximated there in $H^1$ by smooth multipliers, since $`\|U(r)\|`$ is bounded on the interval and the approximation is uniform. Thus all tests are admissible even though the wall constraints depend on $r$. The same reasoning applies in Section 7.

The difference $u(r)-u(R)\sinh(qr)/\sinh(qR)$ has zero endpoint traces. Testing its inequality for $-\partial_r^2+q^2$ with its positive part shows that the difference is nonpositive. Squaring and integrating proves (7).

Since $D(k,R)/D(q,R)\ge q/k$, (6) gives

```math
 E_N'(k)\le 4k\binom N2(1-q/k)I
          \le \frac{\mu}{k^3}E_N(k)
          \le \frac{Cd}{k^3}E_N(k).
```

Here $2k^2\binom N2 I\le E_N(k)$ and $1-\sqrt{1-s}\le s$ for $0\le s\le1$. Integrate from $k$ to infinity using (4), then apply (3). This proves

```math
 \frac{E_N(\infty)}{L^3}\le e^{Cd/k^2}\frac{E_N(k)}{L^3}
             \le\frac{E_N(k)}{L^3}+C d^3/k^2 .                     \tag{8}
```

### 3. Transfer at the logarithmic scale

Take $k=1$ in (8) and then the thermodynamic limit at fixed $\rho$. The single potential $v_1$ is nonnegative, radial, bounded, compactly supported, in $L^2$, stable, without two-body bound states and has scattering length 1 by (5). [Theorem 1, equation (3) of Brooks et al.](https://arxiv.org/pdf/2506.04153) applies with the same Dirichlet kinetic normalization and gives $`e_1^{\rm bar}(\rho)\le4\pi\rho^2[F(\rho)+C\rho]`$. Now (8) and dilation prove (1). In particular the proof does not pass to an infinite height in a dilute expansion. Only after taking the thermodynamic limit is $\rho$ sent to zero.

The rest of this note proves the reverse comparison to order $\rho^3$. It is unnecessary for (1).

### 4. Uniform local bounds for the exact ground state

Take $`k<\infty`$ and $L\ge d^{-2}$, a harmless restriction for the thermodynamic limit. For fixed $m$ put

```math
 p_m(x_1,\ldots,x_m)=(N)_m\int |\psi|^2\,dx_{m+1}\cdots dx_N,
 \qquad (N)_m=N!/(N-m)! .
```

Use zero for $`m>N`$. We prove

```math
                       \|p_m\|_\infty\le C_m d^m .               \tag{9}
```

**Local energy.** In a Neumann cube of side $s\ge1$ two particles with potential at least $\mathbf1_{|x-y|\le1}$ have energy at least $c/s^3$. Indeed for fixed $y$ the intersection of the unit ball about $y$ with the cube has volume at least $c$. If $\bar h$ is the cube mean of $h(x)$, the scale-invariant Sobolev–Poincaré inequality $`\|h-\bar h\|_6\le C\|\nabla h\|_2`$ bounds $|\bar h|^2$ by $C$ times the sum of gradient energy and the mass on the intersection. Integrating $|h|^2$ on the cube gives the claim by Hölder. The same argument works with any fixed positive lower bound on a fixed smaller ball.

For $n\ge2$ in a cube of side $s\ge1$ the energy is at least $c n^2/s^3$. Subdivide into $j^3$ equal cubes with $j=\min(\lfloor(n/2)^{1/3}\rfloor,\lfloor s\rfloor)$. Drop cross interactions and use Neumann restriction on each assignment of labels. Pair the particles disjointly within each subcube. There are at least $(n-j^3)/2\ge n/4$ pairs, giving the estimate since $j^3\ge c\min(n,s^3)$, except possibly for $n$ larger than a fixed multiple of $s^3$. For that range subdivide into cubes of diameter at most 1 with number $\le C_0s^3$. Counting all pairs in each cube gives at least $(n^2/(C_0s^3)-n)/2$ by Cauchy–Schwarz, sufficient for $n\ge 2C_0s^3$.

**Moments.** Put $\ell=d^{-1/2}$ and denote by $n_D$ the number of particles in a cube $D$ of side $\ell$ anywhere in space. Write $2D$ for its concentric double. As a form inequality,

```math
 H_N-E_N\ \ge\ c\ell^{-3} n_D^2-Cd\,n_{2D}.                       \tag{10}
```

Indeed choose a smooth sine and cosine partition of unity in squares, the inner factor 1 on $D$, supported in $2D$, with gradients $O(1/\ell)$. Take the product over particles. Expanding gradients gives a localization cost $\le C\ell^{-2}n_{2D}$. On a term with $j$ inner factors use the preceding bound $c(j^2-j)/\ell^3$ for the inner particles extended by zero at physical walls, and $`E_{N-j}\ge E_N-Cdj`$ for the rest by (3). Drop cross interactions. On its support $`n_D\le j\le n_{2D}`$, proving (10).

Set $`M_p=\sup_D\langle n_D^p\rangle`$ in the ground state. For even $p\ge2$ test (10) on $S^{(p-2)/2}\psi$, where $`S=\sum_i\eta(x_i)`$, $0\le\eta\le1$ equals 1 on $D$ and is supported in $2D$, with gradient bounded by $C/\ell$. The left side equals the expectation of the squared gradient of the multiplier. It is zero for $p=2$ and bounded by $`C_p d\langle n_{2D}^{p-3}\rangle`$ otherwise. Thus by covering $2D$ with eight cubes and using Hölder,

```math
 M_p\le C_p\ell^3 d M_p^{(p-1)/p}.
```

All moments here are finite at fixed $N$. Consequently $`M_p\le C_p(d\ell^3)^p`$ for all positive integers by interpolation.

**Smoothing.** In distributions on $\mathbb R^{3m}$, $`-\sum_{i\le m}\Delta_i p_m\le 2(E_N-E_{N-m})p_m`$. Test the eigenvalue equation with $\psi$ times a nonnegative test function of the marked positions, keep the spectator lower bound and drop the marked kinetic squares and interactions. This works through the walls since the test product has zero trace. Heat evolution for time $\ell^2$ thus bounds $p_m$ by its Gaussian average times $e^{C_m d\ell^2}$ (differentiate the exponentially weighted heat evolution). On any product of $m$ cubes of side $\ell$ the integral of $p_m$ is bounded by the expected product of the counts, hence by $C_m(d\ell^3)^m$. Summing Gaussian weights over such products proves (9).

We will also use the integrated gradient bound

```math
 (N)_m\int b^2\sum_{i\le m}|\nabla_i\psi|^2
 \le C_m\int (d\,b^2+|\nabla b|^2)p_m                              \tag{11}
```

for a smooth cutoff $b$ of $m$ marked positions. Expand the form on $b\psi$ using the eigenvalue equation, keep the marked kinetic energies and bound the rest by $E_{N-m}$. Then use $|b\nabla\psi|^2\le2|\nabla(b\psi)|^2+2|\nabla b|^2|\psi|^2$.

### 5. Removing other close encounters for a heat equation

The purpose of Sections 5–7 is to obtain a vector $c$ independent of the relative position, whose product with $f_k$ approximates the pair wave function on a fixed sphere, with squared error $O(d^3)$ per volume. We also need the same bound for its energy in the other variables. Work in

```math
 \mathcal H=L^2(\mathbb R^3_z\times Q^{N-2}_X),\quad
 A=-\tfrac12\Delta_z+H_{N-2}-E_{N-2}\ge0,\quad h=-2\Delta_y+v_k(y).
```

Use the real Hilbert space, or take real parts throughout. Define

```math
 u(y;z,X)=\big((N)_2/L^3\big)^{1/2}\psi(z+y/2,z-y/2,X).
```

Within the two particle walls $(h+A+J-\mu)u=0$, where
$`J=\sum_{i=1,2}\sum_{j\ge3}v_k(x_i-x_j)`$. By (9), $`\|u(y)\|_{\mathcal H}^2\le Cd^2`$ a.e.

Take a smooth product cutoff $\chi$ on these variables. For each of $`x_1,x_2`$ include a wall factor zero within distance 1 of or outside the walls, equal to 1 at distances $\ge2$ inside, using a product over faces. For each term of $J$ include a radial factor zero for distances $\le2$, equal to 1 for distances $\ge3$. The individual factors take values in $[0,1]$ with bounded first two derivatives. Then $w=\chi u$ on the full relative space satisfies

```math
 (h+A-\mu)w=G,\qquad
 G=-(\textstyle\sum_i\Delta_i\chi)u-2\sum_i\nabla_i\chi\cdot\nabla_i u,        \tag{12}
```

where these derivatives are in original coordinates. This follows weakly with no wall term since the cutoff removes both marked walls and $\chi J=0$. At finite $N,k$ the right side is in $L^2$, so the equation also holds in the operator sense.

Here are details of the gain from averaging the source in $y$. Partition relative space into unit cubes $`C_b=b+[-1/2,1/2)^3`$, $b\in\mathbb Z^3$. Then

```math
\begin{aligned}
 \int_{C_b}\|G(y)\|^2\,dy &\le Cd^3,\\
 \int_{C_b\times C_{b'}}\int |G(y;z,X)G(y';z,X)|\,dz\,dX\,dy\,dy'
 &\le C\big[d^4+d^3\mathbf1_{\min(|b-b'|,|b+b'|)\le 30}\big].
\end{aligned}\tag{13}
```

To prove this, for fixed $z,X$ let $m_b$ count spectators within 5 of either $z\pm b/2$, and let $s_b$ be the indicator that either center is within 5 of one of the six face planes. We need only $z\in Q$ since $u$ and its gradients vanish otherwise. Put $`D_b=\{m_b+s_b>0\}`$. For $y\in C_b$, $G$ vanishes off $D_b$, and

```math
 |G|^2\le C\mathbf1_{D_b}(1+m_b)^4
  \left(|u|^2+\sum_{i=1,2}|\nabla_i u|^2+
         \sum_{j\ {\rm counted\ by}\ m_b}|\nabla_j u|^2\right).
```

Indeed the product rule involves at most two differentiated factors. In integrating this bound, each distinct spectator required in one of a fixed number of balls of radius 5 around $z$ plus prescribed offsets costs a factor $d$. More explicitly, expand the count powers, group equal labels, and, for $p$ distinct labels, include them among $2+p$ marked particles. Summation supplies the factor $(N-2)_p$ in addition to $(N)_2/L^3$. The marked region has volume at most $C_p L^3$ since $y$ is in a unit cube and each spectator has bounded available volume. With a face-plane constraint the volume is at most $C_p L^2$, even for translated planes. These bounds persist under fixed enlargements. Use (9) for squares and (11) with smooth cutoffs on enlarged cubes, balls and slabs, of uniformly bounded gradients, for gradient squares. Thus the contribution is $\le C_p d^{2+p}$ with an extra $L^{-1}$ for a slab. To enforce $D_b$ one may use $`\mathbf1_{D_b}\le m_b+s_b`$. This gives the first line as $L^{-1}\le d^2$.

If $`\min(|b-b'|,|b+b'|)>30`$, the two sets of spectator balls are disjoint for each $z$. Requiring also $D_{b'}$ in this estimate forces at least two distinct spectators or a slab, giving $`\int_{C_b}\int \mathbf1_{D_{b'}}|G|^2\le Cd^4`$. The reverse bound holds with $b,b'$ interchanged. Cauchy–Schwarz on $`D_b\cap D_{b'}`$ gives the second line of (13), using just the first line for the remaining pairs. In particular for $t\ge1$, any scalar kernel satisfying $|K(y')|\le t^{-3/2}\exp(-c_0|y'|^2/t)$ with fixed $`c_0>0`$ obeys

```math
 \left\|\int K(y')G(y')\,dy'\right\|\le C(d^{3/2}t^{-3/4}+d^2).   \tag{14}
```

Indeed the cube suprema have bounded sum and maximum $O(t^{-3/2})$, with boundedly many exceptional partners per cube in (13).

### 6. Angular variation and spectator energy on an annulus

Let $P_0$ be angular averaging in $y$ at fixed radius, $`P_\perp=1-P_0`$, and $`\mathcal B=\{4<|y|<5\}`$. We show

```math
 \|P_\perp w\|_{L^2(\mathcal B;\mathcal H)}
 +\|A^{1/2}w\|_{L^2(\mathcal B;\mathcal H)}\le C d^{3/2}.          \tag{15}
```

We give the kernel detail that supplies an extra power of $t^{-1/2}$. Write $K_t$ for the kernel of $e^{-th}$. It is nonnegative and bounded by the free kernel $(8\pi t)^{-3/2}\exp(-|y-y'|^2/(8t))$, by the heat product formula and $v_k\ge0$. For $|y|\le5$ and $t\ge1$,

```math
 |P_\perp K_t(y,y')|\le C t^{-1/2}t^{-3/2}e^{-c|y'|^2/t}.            \tag{16}
```

In spherical harmonics the radial heat operators in degree $j$ have generator $`2\partial_r^2+4r^{-1}\partial_r-2j(j+1)/r^2-v_k(r)`$. Their kernels relative to $r'^2dr'$ are nonnegative and bounded by the corresponding kernels with $v_k=0$. Indeed after multiplication by $r$ one has the half-line Dirichlet heat equation with nonnegative killing, so this follows by the product formula, truncating the centrifugal potential and increasing the truncation if needed. By the spherical harmonic addition formula the angular factor is $(2j+1)P_j(\omega\cdot\omega')/(4\pi)$ with Legendre polynomial $|P_j|\le1$. Thus the absolute value of the sum for $j\ge1$ is bounded by the free sum over $j\ge1$ at aligned directions. The free expansion converges absolutely by the smooth exponential angular dependence (or repeated integration by parts with the spherical Laplacian). The aligned sum is

```math
 (8\pi t)^{-3/2} e^{-(r^2+r'^2)/(8t)}
       \left(e^\xi-\frac{\sinh\xi}{\xi}\right),\qquad \xi=rr'/(4t).
```

The parenthesis is at most $2\xi e^\xi$, proving (16).

Put $T=d^{-1}$. By (12),

```math
 w=e^{\mu T}e^{-TA}e^{-Th}w+
     \int_0^T e^{\mu t}e^{-tA}e^{-th}G\,dt .                         \tag{17}
```

The scalar exponential is bounded by (3). In the first term use $`\sup_y\|w(y)\|\le Cd`$ (essential supremum), the Gaussian bound and $`\|A^{1/2}e^{-tA}\|\le C t^{-1/2}`$, or (16) and contraction, to get $Cd/\sqrt T$ on the annulus for either quantity in (15). For $1\le t\le T$ apply (14) **before** the spectator semigroup. The same two estimates bound the integral by

```math
 C\int_1^T t^{-1/2}(d^{3/2}t^{-3/4}+d^2)\,dt\le C d^{3/2}.
```

For $`0<t<1`$ the $L^2$ norm of $e^{-th}G$ on $\mathcal B$ is at most $Cd^{3/2}$ by the first line of (13). In detail, apply contraction to the finitely many cubes within distance 2, and sum the Gaussian suprema times the cube $L^1$ norms on the other cubes, uniformly for $t\le1$. Angular projection is contractive on this annulus, and $t^{-1/2}$ for the $A^{1/2}$ estimate is integrable. These bounds justify the estimates for the unbounded operator by spectral truncation and give (15).

### 7. Approximation by the scattering solution inside the sphere

Use a cutoff $\theta(z,X)$ equal to a product of factors between 0 and 1, vanishing if $z$ is outside $Q$, within 7 of its walls, or within 7 of any spectator, and equal to 1 when all inside distances exceed 8. Use cosines of smooth angles with bounded derivatives, one per face or spectator. Then $\theta\chi=\theta$ and $J\theta=0$ for $|y|\le5$ wherever $\theta$ is nonzero. By (9) with two and three particles, uniformly for a.e. $y\in\mathcal B$,

```math
  \|(1-\theta)u(y)\|^2\le C(d^3+d^2/L).
```

Indeed a wall slab costs $C/L$ of the $z$ volume and the union over spectators is bounded by the sum of indicators. Also

```math
 \|A^{1/2}\theta w\|_{L^2(\mathcal B;\mathcal H)}^2
 \le \|A^{1/2}w\|_{L^2(\mathcal B;\mathcal H)}^2+C(d^3+d^2/L).
```

For this, complete each cosine by its sine and expand the forms for the product partition. Their sum equals the original form plus gradient costs bounded by $C$ times the sum of the face and spectator indicators just used, integrated against $|w|^2\le |u|^2$. All the other forms are nonnegative since $A\ge0$ on the full space, including unsymmetrized functions.

By (15) and integration in radius choose $s\in(4,5)$ such that with

```math
 c=\frac{1}{4\pi f_k(s)}\int_{\mathbb S^2}\theta w(s\omega)\,d\omega
```

we have

```math
 \|c\|\le Cd,\quad \|A^{1/2}c\|^2\le Cd^3,\quad
 \int_{\mathbb S^2}\|u(s\omega)-f_k(s)c\|^2\,d\omega\le Cd^3.          \tag{18}
```

Here $f_k(s)\ge3/4$, and the last estimate uses $\theta w=\theta u$ and $`P_\perp(\theta w)=\theta P_\perp w`$. The vector $c$ is supported away from the marked walls and spectator encounters as specified by $\theta$.

Write $f=f_k$, $b(y)=u(y)-f(y)c$ for $`r=|y|<s`$. Then in the original admissible wall domain

```math
 (h+A+J-\mu)b=f(\mu-A)c                                          \tag{19}
```

in forms. In particular $b$ has the same zero wall traces as $u$ on this ball, and $A c$ is used only in duality. We claim

```math
 \left(\int_{\mathbb S^2}\|b(r\omega)\|^2d\omega\right)^{1/2}
       \le C d^{3/2}f(r),\quad 0<r\le s,\qquad
 \int_{|y|<2}\|A^{1/2}u(y)\|^2dy\le Cd^3.                          \tag{20}
```

For the first inequality set $U=r b$, $g=r f$ and $`m(r)=\|U(r)\|_{L^2_\omega\mathcal H}`$. As in Section 2, on the open set $`m>0`$ testing by the normalized radial vector gives in distributions

```math
 -2m''+(v_k-\mu)m\le C d^3 g^2/m + C d^2 g .                     \tag{21}
```

In detail the left side before dropping nonnegative terms includes $`\|A^{1/2}U\|^2/m`$ with angular integration. On the right, the form with $A c$ is bounded by $`g\sqrt{4\pi}\|A^{1/2}c\|\|A^{1/2}U\|/m`$, absorbed by completing the square. The $\mu c$ term is at most $C d^2 g$. The radial derivative inequality is the same norm inequality as before, and $J\ge0$.

Use the comparison function $M=K d^{3/2}g(30-r^2)$ with a large fixed $K$. Since $-2g''+v_k g=0$ and $g'\ge0$,

```math
 -2M''+(v_k-\mu)M
 = K d^{3/2}[8r g'+4g-\mu(30-r^2)g]\ge 3K d^{3/2}g
```

for small $d$. On $`m>M`$ this dominates the right side of (21), by taking $K$ large, and $m\le M$ at 0 and $s$ by the radial zero trace and (18). The positive-part test on the open set $`m>M`$ proves $m\le M$, since $-2\partial_r^2-\mu$ has strictly positive Dirichlet form on $(0,s)$ by Poincaré. One may approximate the positive part in $H^1_0$ of that open set by nonnegative compactly supported tests. This proves the first bound including at $R$ by radial trace continuity.

Finally take a radial cutoff $\eta$ equal to 1 on $r\le2$ supported in $`r<3`$ and test (19) with $\eta^2 b$. The gradient expansion leaves $`2\int|\nabla\eta|^2\|b\|^2`$, bounded by $Cd^3$ by the first estimate. The $\mu$ terms are bounded by $C\mu(d^3+d^{5/2})$. The $A c$ term is bounded by half the integrated $`\eta^2\|A^{1/2}b\|^2`$ plus $Cd^3$ by (18). Drop the other nonnegative terms and add back $fc$ to obtain the second estimate in (20).

### 8. Cancellation in the moving-boundary derivative

A dot denotes differentiation in $k$. The radial measure

```math
 \dot v=4k\mathbf1_{r<R}-4kD(k,R)\delta(r-R)
```

is integrated with $`dy=r^2dr\,d\omega`$. From (5),

```math
 \int \dot v f^2\,dy=0,\qquad h\dot f=-\dot v f,\qquad
 \|\dot f\|_{L^2(\mathbb R^3)}\le C k^{-5/2}.                       \tag{22}
```

The first identity is the definition of $D$. The second follows by distributional differentiation, including the moving boundary. For the third, $\dot f$ is supported on $r\le R$ and continuous with zero trace at $R$ since $f$ and its first radial derivative match. Inside,

```math
 r\dot f=(rf)[r\coth(kr)-R\coth(kR)] .
```

Indeed the logarithmic derivative of the prefactor of $\sinh(kr)$ is fixed by the zero trace. The function $r\coth(kr)$ has derivative between 0 and 1, as follows from the increasing expression in Section 2 and its limit 1. Also $r f\le C k^{-1} e^{-k(R-r)}$. Squaring and integrating proves (22), and the same estimate gives $`\int_{|y|<R}f^2\le C k^{-3}`$ and $R^2 f(R)^2\le k^{-2}$.

The energy derivative per volume in (6) equals $`\frac12\int\dot v\|u\|^2`$. Expand $u=fc+b$. The pure $c$ term cancels by (22). The absolute value of the quadratic error is at most

```math
 C d^3\big(k\int_{|y|<R} f^2\,dy+kD(k,R)R^2 f(R)^2\big)
 \le C d^3/k^2
```

by (20). Direct absolute values in the mixed term would cost a half power of density. Instead use (22) and the original equation tested with $\dot f c$, which is admissible by the support in (18) and satisfies $J\dot f c=0$. This gives

```math
 \begin{aligned}
 \int\dot v f\,\langle c,b\rangle\,dy
 &=\int\dot v f\,\langle c,u\rangle\,dy\\
 &=\int \dot f\,\big(\langle A^{1/2}c,A^{1/2}u\rangle
                         -\mu\langle c,u\rangle\big)\,dy .
 \end{aligned}\tag{23}
```

All pairings with the surface measure use the radial $H^1$ traces. By (18), (20), (22), $`\|u(y)\|\le Cd`$ and $\mu\le Cd$, the last integral is at most $Ck^{-5/2}d^3$ in absolute value. Thus

```math
                     |E_N'(k)|/L^3\le C d^3/k^2 .
```

Integration followed by (4) gives the first inequality of (2) after the thermodynamic limit. The second was already proved in (8).

### 9. Reduction to a fixed smooth potential

For clarity, the same estimate $`|e_V(\rho)-e_1(\rho)|\le C_V\rho^3`$ holds for every fixed bounded nonnegative radial $V$ of finite range with scattering length 1 and a positive lower bound on some centered ball. Here $e_V$ denotes the energy density with pair interaction $V$. This includes smooth examples. We detail how the path argument changes.

Interpolate the **scattering functions** $`f_t=(1-t)f_1+t f_V`$ for $0\le t\le1$, where $f_1$ here denotes (5) for $k=1$. Put

```math
 V_t=\frac{(1-t)v_1 f_1+t V f_V}{f_t}.
```

For a bounded nonnegative radial potential the regular scattering function is strictly positive and bounded by 1. Indeed solve for $g=rf$ starting with $g(0)=0,g'(0)=1$ and $g''=Vg/2$, then divide by the positive exterior slope. The resulting $g$ is increasing convex and $g/r$ lies between its positive initial slope and 1. Thus the path has a common compact support for the potentials, uniform boundedness of $`V_t,\dot V_t`$, a uniform positive core and fixed scattering length by construction. For example any nonnegative smooth radial bump positive near zero can be put at scattering length 1 by dilation of space with the corresponding inverse-square scaling of the potential.

Choose a fixed $D\ge2$ larger than both ranges. In (3) and the tiling proof enlarge the exclusion cutoffs and gaps beyond $D$. Section 4 uses only the common core and (3). In Sections 5–7 take the annulus $`D+2<r<D+3`$, exclude distances up to $D$ in $\chi$, and choose the inner distance cutoff in $\theta$ greater than $D+(D+3)/2+2$. Enlarge the spectator balls and exceptional separation constant in (13) accordingly. All these constants are fixed. In (21) use $V_t$ and $g=r f_t$, with $30$ replaced in the comparison function by $(D+3)^2+5$ and $d$ sufficiently small depending on $D$. The final cutoff for (20) can equal 1 up to $D$ with support below $D+1$. The heat estimates used only radiality and nonnegativity of the relative potential. Thus (18) and (20) hold with uniform constants on this path.

Now $`\dot f=f_V-f_1`$ vanishes outside the common range, $`h\dot f=-\dot V_t f_t`$ and $`\int\dot V_t f_t^2=0`$ by testing against $f_t$ and integrating by parts (both functions agree with $1-1/r$ in the exterior). The bounded derivative replaces the surface measure in (6). The quadratic error in Section 8 is $O_V(d^3)$ by (20) and the mixed term has the same bound by (23). Integrating over $[0,1]$ proves the assertion by (2) and the triangle inequality.

In physical units one rescales such a potential by $a^{-2}V(x/a)$. Its energy and the hard-sphere energy differ by at most $C_V a\rho^2\gamma$. Consequently the two quotients differ by $O_V(1/|\log\gamma|)$, even if neither has a limit.

### 10. A sharp threshold for the unadjusted square barrier

Here is an application to the order of limits emphasized in the proposal. Keep the radius **fixed at $a$** and let $e^{\rm fix}_{a,K}$ denote the energy density with $`2K^2 a^{-2}\mathbf1_{|x|<a}`$. Uniformly for $K\ge2$,

```math
 \boxed{\quad
 \frac{e_a(\rho)-e^{\rm fix}_{a,K}(\rho)}{4\pi a\rho^2}
    =\frac{\tanh K}{K}\left(1+O(\gamma^{1/4})\right).\quad}        \tag{24}
```

Consequently the unadjusted approximation has error $o(a\rho^2\gamma|\log\gamma|)$ **if and only if** $K\gamma|\log\gamma|\to\infty$. If $K\gamma|\log\gamma|\to\lambda\in(0,\infty)$, the quotient formed with $e^{\rm fix}_{a,K}$ but with the original $a$ in the normalization and subtractions exceeds the hard-sphere quotient by $1/\lambda+o(1)$.

To prove this, set $\alpha=1-\tanh(K)/K$, $b=a\alpha$. In units $b$ the barrier has parameter $k=K\alpha\ge1$ and radius $1/\alpha=R_k$ by (5). Therefore by (2)

```math
           |e^{\rm fix}_{a,K}(\rho)-e_b(\rho)|\le C a\rho^2\gamma/K.
```

We verify the needed control in $b$ without differentiating an asymptotic expansion. The function $E(x)=e_1(x)$ is convex for small $x$. Indeed, tile by two types of cubes as in Section 1 with common large side, at the two chosen densities, in any limiting proportions. The product state has density tending to their weighted average as the side and the number of cells tend to infinity. Existence of the full thermodynamic limit gives convexity. By (1) and [Fournais and Solovej, Theorem 1.1](https://arxiv.org/abs/2108.12022),
$E(x)=4\pi x^2+O(x^{5/2})$. For $h=x^{5/4}$ the left and right secants of step $h$ are $8\pi x+O(h+x^{5/2}/h)$. They enclose every subgradient. Hence the locally absolutely continuous function of $`r>0`$, $e_r(\rho)=r^{-5}E(\rho r^3)$, has a.e. derivative on $[b,a]$

```math
 r^{-6}[-5E(x)+3x E'(x)]
      =4\pi\rho^2(1+O(\gamma^{1/4})),\qquad x=\rho r^3.
```

Integrate from $b$ to $a$ and use $`\tanh K\ge\tanh 2>0`$ to absorb the comparison error. This proves (24) and the stated threshold. This threshold concerns the actual energies. It gives no uniform estimate for a remainder constant in a theorem proved separately at each finite height.

### 11. An explicit power in the lower estimate

For the fixed $v_1$ take the parameter $\rho_\mu=\rho$ in [Fournais and Solovej, *The energy of dilute Bose gases*, equations (4.26)–(4.29), Theorems 5.7 and 5.8](https://arxiv.org/pdf/1904.06164). Here we use their stated quantitative lower bound as an external input. In their notation $X=\gamma^{1/323}$, the dimensionless integral $\mathcal R=\int v_1/(8\pi)$ is fixed, and the range divided by scattering length is fixed as well. Thus (4.28) and the third condition of (4.29) hold for small $\gamma$, since the right sides grow as $\gamma^{-2/323}$ and $\gamma^{-1/4}$ respectively.

In units $a=1$ their (5.28) and (5.30) bound the thermodynamic energy density with $8\pi\rho$ subtracted per particle, minimized over all particle numbers, from below by

```math
 -4\pi\rho^2 + 4\pi\rho^2 B\sqrt\rho
       - C\rho^{5/2}\left(X^2\mathcal R+R_1^2\sqrt\rho+X^{1/5}\right).
```

The canonical energy density is at least this plus $8\pi\rho^2$, by testing the grand canonical infimum in the prescribed sector. The largest error in parentheses is of order $\rho^{1/1615}$. Applying (2) with $k=1$ costs $C\rho^3$, of smaller order. Scaling back proves

```math
 \boxed{\quad e_a(\rho)\ge 4\pi a\rho^2
       [1+B\sqrt\gamma-C\gamma^{1/2+1/1615}].\quad}                \tag{25}
```

### 12. Scope, sources and verification

[Wu's hard-sphere calculation](https://doi.org/10.1103/PhysRev.115.1390) is the prediction under test. The coefficient in (1) is imported from the rigorous regular-potential upper bound of [Brooks, Oldenburg, Saint Aubin and Schlein, Commun. Math. Phys. 407, 163 (2026), Theorem 1](https://doi.org/10.1007/s00220-026-05656-8). The comparison with hard spheres is the additional argument here. [Basti, Brooks, Cenatiempo, Olgiati and Schlein, Theorem 1.1](https://arxiv.org/abs/2603.13084) and their [general-potential extension](https://arxiv.org/abs/2609.25314) give an LHY upper bound with a small power gain beyond the square root. Equation (1) improves that upper estimate for the requested hard spheres to the predicted negative logarithmic correction plus an error of relative order $\gamma$.

The [Fournais–Solovej hard-core lower bound, Theorem 1.1 and Remark 1.2](https://arxiv.org/abs/2108.12022) allows a relative error $-C\gamma^{1/2+1/4640}$. Equation (25) improves this particular explicit exponent. Both errors are too large to supply the reverse inequality at the logarithmic scale. In particular (2) transfers any future suitable lower bound for one fixed potential of Section 9, but does not supply it. Explicitly, writing $Q_a$ for the quotient in PC-90289, the conclusion is

```math
 \liminf_{\rho\downarrow0} Q_a(\rho)\ge W,\qquad
 \text{still needed}\quad \limsup_{\rho\downarrow0} Q_a(\rho)\le W .
```

I make no claim of priority or of a complete asymptotic.

The accompanying Python 3 program checks polynomial identities, signs via factorizations, and the powers in the estimates, using exact rational arithmetic. It also brackets the radius of the fixed input barrier by bounding the exponential series with a geometric tail. It runs without any input data and rejects a reversed shell sign and an inadequate decay exponent. Its captured standard output records the run. The analytic estimates, domain arguments and applications of published theorems require mathematical review.
