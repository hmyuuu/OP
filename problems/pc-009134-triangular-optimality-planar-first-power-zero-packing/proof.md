# First-power planar zero packing. A universal lower bound and the optimal one-zero lattice

**PC-009134 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Use ordinary area and write $\langle\cdot\rangle_\Omega$ for the area average. A section will mean $u(z)=e^{-|z|^2}f(z)$ with $f$ entire. Define

$$
 d_R=\inf_{p\ {\rm polynomial}}\left\langle (e^{-|z|^2}|p|-1)^2\right\rangle_{D_R},
 \qquad \rho=\liminf_{R\to\infty}d_R .
$$

For a nonzero section with periodic modulus its optimized cell discrepancy is

$$
 d(u)=1-M(u)^2,\qquad
 M(u)=\frac{\langle |u|\rangle}{\langle |u|^2\rangle^{1/2}} .
 \tag{1}
$$

Indeed, the optimal multiplier of the modulus is $\langle |u|\rangle/\langle |u|^2\rangle$. The same calculation works on any bounded region. Write $d_\triangle$ for (1) with one simple zero on the triangular torus of area $\pi/2$.

**Theorem 1 (unrestricted problem).** The disk limit exists, and

$$
 \boxed{0.060657\ \le\ \rho\ \le\ d_\triangle},
 \qquad
 0.06120349908143 < d_\triangle < 0.06120349908383 .
 \tag{2}
$$

In particular the uncertainty in $\rho$ is less than $0.000547$. For square magnetic periods of area $N\pi/2$ and the fixed boundary conditions of §2, let $d_N^{\rm sq}$ be the best cell discrepancy. Then

$$
 \rho=\inf_{N\ge1} d_N^{\rm sq}=\lim_{N\to\infty}d_N^{\rm sq},
 \qquad 0\le d_N^{\rm sq}-\rho\le 180\sqrt\pi/\sqrt{N\pi/2}.
 \tag{3}
$$

**Theorem 2 (all one-zero lattices).** Among all nonzero sections whose modulus is periodic for a lattice of area $\pi/2$, the unique minimizing lattice shape is equilateral triangular. This includes all shears, all aspect ratios and all possible zero locations and multipliers. In reduced coordinates $\tau=x+iy$, $|x|\le 1/2$, $|\tau|\ge1$, set $t=\pi y$, $t_*=\pi\sqrt3/2$, $U=4.5$. Write $M(x,t)$ for (1) and $M_*=M(1/2,t_*)$. With $I_0(t)=\int_0^1 e^{-t(s-1/2)^2}\,ds$, a quantitative version is

$$
 M_*-M(x,t)\ \ge
 \frac{1}{200}\log^2\!\left(\frac{\min(t,U)}{t_*}\right)
 +0.37(2y)^{1/4} e^{-2t} I_0(t)\,[1+\cos(2\pi x)].
 \tag{4}
$$

The essential steps are a dual projection that bounds the modulus by 2, an integrated identity for its gradient energy, and a one-variable polynomial certificate. A different argument treats the one-zero shapes. Taking a holomorphic square root **on an annulus** converts the first absolute moment into a positive sum, with enough control of two shape derivatives to prove (4).

The remaining question is whether every $d_N^{\rm sq}$ is at least $d_\triangle$. Theorem 2 cannot replace that assertion. Cells with several zeros can have additional degrees of freedom. Section 9 explains the equivalence and context.

## 2. Reduction to bounded sections on magnetic squares

For $a\in\mathbb C$ let

$$
 T_a u(z)=e^{2i\,{\rm Im}(z\bar a)}u(z-a).
$$

This preserves sections, since the holomorphic factor becomes $e^{2z\bar a-|a|^2} f(z-a)$. For $L=\sqrt{N\pi/2}$ the translations $T_L,T_{iL}$ commute. In fact their commutator phase is $e^{4iL^2}=1$. Take $Q=[0,L)^2$. Extend any bounded measurable data $w$ on $Q$ by invariance under both translations. Write $\mathcal H_L$ for the sections with this invariance. The quantity $d_N^{\rm sq}$ is the infimum of $\langle(|u|-1)^2\rangle_Q$ in $\mathcal H_L$, including $u=0$.

Use the kernel

$$
 K(z,\zeta)=\frac2\pi e^{2z\bar\zeta-|z|^2-|\zeta|^2},
 \qquad Pw(z)=\int_{\mathbb C}K(z,\zeta)w(\zeta)\,d^2\zeta.
$$

It has absolute integral 2 and absolute tail $2e^{-h^2}$ outside a disk of radius $h$ centered at $z$. Direct substitution gives $PT_a=T_aP$. Thus $Pw\in\mathcal H_L$ on extended data, with $\|Pw\|_\infty\le 2\|w\|_\infty$. Holomorphicity after removing the weight follows by local domination. For any section $v$,

$$
 \int_{|\zeta-z|\le h}K(z,\zeta)v(\zeta)\,d^2\zeta
       =(1-e^{-2h^2})v(z). \tag{5}
$$

After translating the center to zero this is the angular mean identity for a holomorphic function. In particular $P$ reproduces bounded sections.

The induced operator is self-adjoint for cell averages on bounded extended data. To see this, split the inner plane integral of the pairing into the translates $Q+a$, $a\in L(\mathbb Z+i\mathbb Z)$. Translate both variables by $-a$. The phases of the two data and the kernel cancel by covariance, including any constant phase from composing the two generators. The translated outer regions $Q-a$ tile the plane, and $K(z,\zeta)=\overline{K(\zeta,z)}$. The Gaussian bound justifies the rearrangement. Consequently, for $|w|\le1$, $u=Pw$ satisfies

$$
 \langle |u|^2\rangle_Q=\langle \bar w u\rangle_Q\le\langle |u|\rangle_Q,\qquad
 d_N^{\rm sq}\le\langle (|u|-1)^2\rangle_Q
             \le 1-\langle |u|^2\rangle_Q. \tag{6}
$$

In particular, if a lower bound $d$ holds for all sections in $\mathcal H_L$ of modulus at most 2, then $d_N^{\rm sq}\ge d$. Indeed for any nonzero $v\in\mathcal H_L$ choose $w=v/|v|$ off its zeros and zero elsewhere. By self-adjointness,
$\langle |v|\rangle_Q=\langle\bar u v\rangle_Q$.
Cauchy–Schwarz and (6) give $M(v)^2\le 1-d$. This avoids any compactness assumption on extremizers.

### Free squares and the disk limit

For a section $v$ without boundary conditions on $Q$, extend its phase $w$ as before. Write $D(z)={\rm dist}(z,\partial Q)$. Define on $Q$

$$
 g(\zeta)=e^{-2D(\zeta)^2} w(\zeta)
  +\int_Q {\bf1}_{|\zeta-z|\le D(z)} K(\zeta,z) w(z)\,d^2z .
$$

By (5), $\langle\bar g v\rangle_Q=\langle |v|\rangle_Q$ exactly. For $u=Pw$, the difference $g-u$ consists of the diagonal term, the omitted data outside $Q$, and the excluded portion of the integral over $Q$. In that portion $D(\zeta)\le D(z)+|\zeta-z|\le2|\zeta-z|$. Therefore

$$
 |g-u|\le e^{-2D^2}+2e^{-D^2}+2e^{-D^2/4}\le5e^{-D^2/4}.
$$

Since $|u|\le2$, we get $|g|^2\le |u|^2+45e^{-D^2/4}$. The integral of the exponential over $Q$ is at most $4L\int_0^\infty e^{-s^2/4}ds=4L\sqrt\pi$ by strips parallel to the sides. Equations (1), (6) and Cauchy–Schwarz now give

$$
 \langle(|v|-1)^2\rangle_Q\ \ge\ 1-\langle |g|^2\rangle_Q
 \ \ge\ d_N^{\rm sq}-180\sqrt\pi/L . \tag{7}
$$

The zero section also satisfies (7). Magnetic translation gives the estimate on every translated square.

For fixed $L$ tile the plane with these squares and retain those contained in $D_R$. They cover at least $D_{R-\sqrt2L}$ when $R>\sqrt2L$. The integrand is nonnegative elsewhere. Taking $R\to\infty$ gives $\rho\ge d_N^{\rm sq}-180\sqrt\pi/L$. Conversely, every periodic-modulus section provides an upper bound on $\limsup d_R$ by its cell average. Its modulus is bounded, so boundary cells have vanishing relative contribution, and on each fixed closed disk its holomorphic factor is uniformly approximable by polynomials. Hence

$$
 \limsup_R d_R\le\inf_N d_N^{\rm sq}\le\limsup_N d_N^{\rm sq}\le\rho .
$$

This proves (3) and existence of the limit. It also proves the upper comparison with the triangular trial once that section is constructed.

### Explicit finite problems

For clarity, (3) gives an approximation by finite-dimensional optimization with a stated error. Define, for a complex unit vector $c=(c_0,\ldots,c_{N-1})$,

$$
 W_c(\xi,s)=\sum_{j\in\mathbb Z}c_{j\bmod N}
      e^{-\pi(j+Ns)^2/N}e^{2\pi i j\xi},\qquad
 B_N=\max_{\|c\|_2=1}(2N)^{1/4}\int_{[0,1]^2}|W_c|\,d\xi\,ds .
$$

Then $d_N^{\rm sq}=1-B_N^2$. To verify this, write $u=e^{z^2-|z|^2}g(z)$. The boundary conditions are

$$
 g(z+L)=g(z),\qquad g(z+iL)=e^{\pi N-2\pi iNz/L}g(z).
$$

In the Laurent expansion $g(z)=\sum a_j e^{2\pi i jz/L}$ the second condition says $a_{j+N}=e^{-\pi N-2\pi j}a_j$. Hence $a_j=c_{j\bmod N}e^{-\pi j^2/N}$ with arbitrary coefficients before normalization. Conversely these expansions converge locally uniformly and solve both conditions. At $z=L(\xi+is)$ the modulus is $|W_c|$. Horizontal orthogonality and unfolding the sum in each residue class give

$$
 \int_{[0,1]^2}|W_c|^2=\sum_{r=0}^{N-1}|c_r|^2
                   \int_{\mathbb R}e^{-2\pi N(s+r/N)^2}\,ds
                 =\|c\|_2^2/\sqrt{2N}.
$$

This proves the formula and shows that the normalized integral is 1-Lipschitz in $c$ by Cauchy–Schwarz. A finite net on the unit sphere therefore bounds the maximum with additive error at most the net radius plus the integration error. For example, cutting the series at $|j|\le N+K$ gives uniform absolute error at most $2\sum_{l>K}e^{-\pi l^2/N}$ before normalization. The remaining continuous absolute values can be integrated by interval subdivision. Thus (3) is effective in principle, although its cell size for small errors is large. The bounds in (2) avoid a high-dimensional net.

## 3. A gradient identity and a scalar lower certificate

All averages in this section are over a period cell. Fix a section $u$ in $\mathcal H_L$ with $r=|u|\le 2$. Exclude the trivial zero section. Use $\partial_z=(\partial_x-i\partial_y)/2$ and the ordinary Laplacian. Set

$$
 D=\partial_z-\bar z,\quad \bar D=\partial_{\bar z}+z,\quad
 a=Du,\quad b=D^2u,\quad F=r^2,\quad X=|a|^2 .
$$

These derivatives commute with magnetic translations. Thus $F,X$ are smooth periodic functions. Since $\bar D u=0$ and $[\bar D,D]=-2$, one has $\bar D a=-2u$, $\bar D b=-4a$. The connections cancel on products of opposite charge, giving

$$
 \partial_z F=a\bar u,\quad
 \partial_z X=b\bar a-2a\bar u,\quad
 \Delta F=4X-8F,\quad
 \Delta X=4|b|^2+16F-24X .
$$

In particular $|\nabla F|^2=4FX$ and $|\nabla r|^2=X$ off the isolated zeros. Expanding the two complex first derivatives also gives

$$
 |\nabla X|^2=X\Delta X+24X^2-32XF-4\nabla X\cdot\nabla F .
 \tag{8}
$$

For example the mixed term on the left is $-16\,{\rm Re}(b\bar a^2 u)$, and $\nabla X\cdot\nabla F=4\,{\rm Re}(b\bar a^2u)-8XF$.

On integrating $F\Delta F$ we obtain $\langle FX\rangle=\langle F^2\rangle$. Integrating (8) by parts in both derivative terms gives

$$
 \langle|\nabla X|^2\rangle=20\langle X^2\rangle-32\langle r^4\rangle .
 \tag{9}
$$

Two more integration rules, for polynomials $\phi,p$ with $p(0)=0$, are

$$
\begin{aligned}
 \langle\phi(r) X\rangle
   &=\left\langle 4\int_0^r s\phi(s)\,ds\right\rangle,\\
 \langle p(r)\nabla X\cdot\nabla r\rangle
   &=\left\langle 4r p(r)X-\big(p'(r)+p(r)/r\big)X^2\right\rangle .
\end{aligned} \tag{10}
$$

For the first rule take the divergence of $w(F)\nabla F$ with $Fw(F)=\int_0^F\phi(\sqrt v)\,dv$. For the second use $\Delta r=X/r-4r$ and integrate the divergence of $X p(r)\nabla r$. One may delete small circles about the zeros and pass to the limit. Both vector fields are bounded there, $p/r$ extends continuously, and the flux errors are $O(\text{radius})$ per zero. Real-valued smoothness of $r$ at a simple zero is unnecessary.

Choose polynomials $A,B$ in $r-1$ from the table below. Put

$$
 p(r)=rA(r-1),\quad b_0(r)=B(r-1),\quad
 h(r)=2(p'(r)+p(r)/r)-20,\quad
 \phi(r)=8rp(r)+p(r)^2-2b_0(r).
$$

Where $h>0$, completing two squares with (9)–(10) yields

$$
\begin{aligned}
 0&\le \left\langle|\nabla X+p(r)\nabla r|^2+
          h(r)\big(X-b_0(r)/h(r)\big)^2\right\rangle\\
  &=\left\langle 4\int_0^r s\phi(s)\,ds-32r^4+b_0(r)^2/h(r)\right\rangle
    =\langle G(r)\rangle .
\end{aligned} \tag{11}
$$

Here $G(r)$ denotes the expression inside the average on the second line. In particular the coefficient of $X^2$ in the first square after integration is $-h$. This cancellation is important for the size of the bound.

All entries below are exact decimals. The row number is the exponent of $r-1$.

| Power | $A$ | $B$ |
|---:|---:|---:|
|0|10.04487409|20.23960626|
|1|−3.32084329|−154.61930427|
|2|1.93842330|96.02961712|
|3|−0.21313899|−55.66553758|
|4|1.93521170|−52.49789880|
|5|0|−111.82590642|
|6|0|22.99257934|
|7|0|102.95152907|
|8|0|112.59333146|
|9|0|70.45850058|
|10|0|18.81338840|

Take $d=0.060657$, $\eta=0.00034762608$. The two exact polynomial inequalities used on $0\le r\le2$ are

$$
 h>9,\qquad
 H=h\left((r-1)^2-d-\eta\left[4\int_0^r s\phi(s)\,ds-32r^4\right]\right)
     -\eta b_0^2>0.000005 . \tag{12}
$$

Here is a short reproducible positivity certificate. For $W=\sum_{i=0}^n w_i r^i$ use the Bernstein coefficients on $[0,2]$

$$
 \beta_j=\sum_{i=0}^j 2^i w_i\binom ji/\binom ni,\quad 0\le j\le n .
$$

The Bernstein basis is nonnegative and sums to one. Bisect any interval with a nonpositive coefficient by averaging adjacent entries repeatedly, taking the left and reversed right edges of the resulting triangle. These are the coefficients on the two halves by the binomial expansion. For $h$ this takes two leaves, with minimum $9.82355192$. For $H$ it takes six leaves of maximum depth three, with minimum greater than $0.00000511038$. The routine `lower` carries this out over the rationals. Sampled optimization was used to find the entries. Only (12) is used to validate them.

Dividing by $h$ gives $(r-1)^2\ge d+\eta G(r)$. Equations (11), (6) and (3) give the claimed universal lower bound, with no assumption on the original degree, zero spacing, multiplicity or amplitude.

### A ceiling for this certificate

There is an obstruction to obtaining the triangular constant just by increasing the degrees in (11). Consider **only on the disk** $|z|\le1/\sqrt2$ the section

$$
 u(z)=\alpha\sqrt2\,z e^{-|z|^2},\qquad s=2|z|^2,\qquad
 A_d=\int_0^1\sqrt{s}\,e^{-s/2}ds,\quad B_d=\int_0^1 s e^{-s}ds,\quad
 \alpha=A_d/B_d .
$$

Normalized area on radial functions is $ds$. Thus $r=\alpha\sqrt{s}\,e^{-s/2}$ and $X=2\alpha^2(1-s)^2e^{-s}$. Both $\partial_\nu F$ and $\partial_\nu X$ vanish at the boundary, and so does $\partial_\nu r$. Every integration by parts leading to (9)–(11) therefore holds with this disk average. Also $\alpha<2$, $0\le r\le2$ and $\langle r\rangle=\langle r^2\rangle$. Yet

$$
 0.06074137195 < \langle(r-1)^2\rangle=1-A_d^2/B_d < 0.06074137196 .
$$

For both integrals, expand the exponential through degrees 24 and 25 to get upper and lower bounds by alternating series. The monomial integrals are $1/(n+3/2)$ and $1/(n+2)$ respectively. The verifier checks the ratio bounds. Thus even the full family of identities (9)–(10), the amplitude restriction and this normalization admit a value strictly below $d_\triangle$. Additional information about admissible sections is essential for a sharp bound via this approach. The disk calculation gives no periodic competitor or upper bound on $\rho$.

## 4. Parametrization and the first absolute moment

For any nonzero section the distributional equation

$$
 \Delta\log |u|=2\pi\sum m_z\delta_z-4
$$

follows locally by factoring its holomorphic part at each zero. For periodic modulus integrate on the torus. A cell of area $N\pi/2$ contains exactly $N$ zeros counted with multiplicity. In particular for area $\pi/2$ there is just one simple zero. A magnetic translation can move it to zero. Two sections with the same zero divisor and the same periods of the modulus have constant ratio, since their holomorphic factors have an entire zero-free quotient of bounded periodic modulus.

Rotate and choose the shortest nonzero period as the positive real generator $\ell$. Its primitive coordinate vector extends to an integral basis by the Euclidean algorithm. Choose the other vector $\ell\tau$ in the upper half-plane and reduce its real part modulo $\ell$. Thus

$$
 \ell^2 y=\pi/2,\quad \tau=x+iy,\quad |x|\le1/2,\quad |\tau|\ge1,\quad
 t=\pi y\ge t_*>T=2.72.
$$

We also use unreduced bases on the upper half-plane. Put $w=z/\ell$, $Z=e^{2\pi i w}$, $Q=e^{2\pi i \tau}=q e^{i\theta}$, $q=e^{-2t}$, $\theta=2\pi x$. In the remainder of the proof $Q$ denotes the complex nome. Define

$$
 \Theta(Z,Q)=(1-Z)\prod_{n\ge1}(1-Q^n)(1-ZQ^n)(1-Q^n/Z)
       =\sum_{j\in\mathbb Z}(-1)^j Q^{j(j-1)/2} Z^j . \tag{13}
$$

For completeness, the product converges locally uniformly for $Z\ne0$, $|Q|<1$ and, for $Q\ne0$, transforms under $Z\mapsto QZ$ by the factor $-Z^{-1}$. This gives all Laurent coefficients from the constant coefficient. To compute the latter let $E_k=\prod_{j=1}^k(1-Q^j)$ and $E_0=1$. The coefficient of $Z^k$ in $\prod_{j\ge0}(1-ZQ^j)$ is $(-1)^k Q^{k(k-1)/2}/E_k$, by comparing with the product at $QZ$. Pairing with the same series at $Q/Z$ gives constant coefficient $E_\infty\sum_{k\ge0}Q^{k^2}/E_k^2=1$. Indeed, in the array of boxes of an integer partition, split off the largest upper-left square of side $k$. The arrays to its right and below are independent partitions with at most $k$ rows and at most $k$ columns respectively. Each has generating function $1/E_k$ by transposition and geometric series. The unrestricted generating function is $1/E_\infty$. This proves (13), including the normalization.

Take the holomorphic factor

$$
 f(z)=\exp(z^2-i\pi w-t/4)\,\Theta(Z,Q).
$$

It has the required simple zeros by the product. On $w=\xi+s\tau$, $0\le \xi,s\le1$, its weighted modulus is

$$
 r=e^{-t(s-1/2)^2}|\Theta(Z,Q)|.
$$

The transformation above gives periodicity in both coordinates. The area average is integration in $d\xi\,ds$. By the series and horizontal orthogonality,

$$
 \langle r^2\rangle=\int_0^1\sum_{j\in\mathbb Z}e^{-2t(s+j-1/2)^2}\,ds
    = (2y)^{-1/2}. \tag{14}
$$

For $q<|Z|<1$ take the product of the binomial square roots of every factor in (13), using the branches equal to 1 at zero argument of each series $(1-v)^{1/2}$. Call this product $S(Z,Q)$. It is invariant under $Z\mapsto Q/Z$, since the factors simply permute. Write

$$
 S(Z,Q)=\sum_{j\in\mathbb Z}c_j(Q) Z^j,\qquad
 c_j(Q)=\sum_{m\ge0} c_{j,m} Q^m,\qquad c_{-j}(Q)=Q^j c_j(Q).
$$

The coefficients $c_{j,m}$ are real. For negative $j$ the power series starts at order at least $-j$. As $|S|^2=|\Theta|$, horizontal orthogonality followed by $s\mapsto1-s$ for negative indices gives

$$
 M(x,t)=(2y)^{1/4} V(x,t),\quad
 V=\sum_{j\ge0}d_j |c_j(Q)|^2 I_j(t),\quad
 I_j(t)=\int_0^1 e^{-t v_j(s)}ds ,
 \tag{15}
$$

where $d_0=1$, $d_j=2$ for $j\ge1$ and $v_j(s)=(s-1/2)^2+4js$. The annulus covers all $0<s<1$, so the excluded edges have measure zero. This argument never requires a square root on the torus.

### Coefficient estimates

Let $b_j=[Z^j](1-Z)^{1/2}$, with $b_j=0$ for $j<0$. Thus $b_0=1$, $b_j=(1-3/(2j))b_{j-1}$ for $j\ge1$. All $b_j$ for $j\ge1$ are negative, $\sum_{j\ge1}|b_j|=1$, and $\|b\|_2^2=4/\pi$ by integrating $|1-e^{i\alpha}|$. Throughout, the sequence norm includes all integer indices unless restricted. Write $P_m(Z)$ for the coefficient of $Q^m$ in the square root product with $(1-Z)^{1/2}$ removed. Its exponents lie between $-m$ and $m$. Thus $c_{\cdot,m}=b*P_m$ in coefficient notation. The first three polynomials are

$$
 P_0=1,\quad P_1=-(Z^{-1}+1+Z)/2,\quad
 P_2=-(Z^{-2}+2Z^{-1}+3+2Z+Z^2)/8 .
$$

Convolution gives

$$
 c_{0,1}=-1/4,\quad c_{1,1}=-3/16,\quad c_{0,2}=-15/64,\quad
 c_{j,1}>0\ (j\ge2).
 \tag{16}
$$

For $j\ge2$ the absolute sum of $c_{j,1}$ is $(1+1/2+3/8)/2=15/16$, so
$\sum_{j\ge2}|b_j c_{j,1}|\le15/128$. By the triangle inequality for shifted copies of $b$,

$$
 \|c_{\cdot,m}\|_2\le C_m,\quad
 (C_0,C_1,C_2)=(1.13,1.70,1.28),\qquad
 \|b_{j\ge1}\|_2<0.53 . \tag{17}
$$

For every $m$ we also have $\|c_{\cdot,m}\|_2\le2\cdot2^m$. On $|Z|=1$, $|Q|=1/2$ formula (13) bounds $|S|^2$ by $2\sum_{n\ge0}2^{-n(n+1)/2}<4$, using ratio at most $1/4$ after $n=1$. Apply Cauchy's coefficient formula in $Q$ and Parseval in $Z$. The product extends continuously to this $Z$ circle by absolute convergence of the first binomial series and uniform convergence of the remaining product. These estimates also justify differentiation of (15) twice locally for the reduced domain and a neighborhood of the triangular point. In detail, for each pair $m,n$ the sum of absolute products in $j$ is bounded by the two sequence norms multiplied together. Derivatives insert only polynomial factors in $m+n$ and $t v_j$ against a decaying exponential, with locally uniform summable majorants for $2q<1$. The same reasoning applies to the cosine variable below using the indicated derivative bound.

## 5. Shear is strictly optimized at a half-period

Use $c=\cos\theta$ and group terms of $|c_j(Q)|^2$ by $k=m+n$. Pairing conjugates means that the ordered pair $(m,n)$ contributes

$$
 c_{j,m}c_{j,n}q^k\cos((m-n)\theta)
$$

to the real sum. The derivative of the cosine factor with respect to $c$ has magnitude at most $(m-n)^2$, including the limiting endpoint values, by $|\sin(l\theta)|\le |l|\,|\sin\theta|$ for integers $l$. For $j\ge1$,

$$
 I_j\le e^{-t/4}/[t(4j-1)]\le I_0/[t(4j-1)] .
 \tag{18}
$$

In particular $d_j I_j\le I_0$.

At $k=1$ the $j=0$ term in $\partial_c V$ is $-q I_0/2$. The $j=1$ term is $3q I_1/8$ and all later indices contribute nonpositively by (16). At $k=2$ only the two pairs with $|m-n|=2$ contribute, at cost at most $8 C_0 C_2 q^2 I_0$. Set

$$
 R(q)=\frac{4\cdot4\cdot9(2q)^3}{1-6q} .
$$

For $k\ge3$ the total cost is at most $I_0\sum_{k\ge3} 4(k+1)k^2(2q)^k\le I_0 R(q)$ by the all-order norm bound and successive ratios at most $6q$. With $q_T=e^{-2T}<0.00435$, this proves

$$
 -\frac{\partial_c V}{q I_0}
 \ge \frac12-\frac{3}{8\cdot3T}-8 C_0 C_2 q_T-\frac{R(q_T)}{q_T}
 >0.37 . \tag{19}
$$

Integrating from $-1$ proves the shear term of (4).

## 6. Height on the half-period line

Set $\theta=\pi$ and $\mathcal D=t\,d/dt$. Divide derivatives of $M$ by $(2y)^{1/4}$, which changes the differential operator on $V$ to $\mathcal D+1/4$. The first and second derivatives of each exponential thus involve the polynomials $1/4-v$ and

$$
 P(v)=v^2-\tfrac32 v+\tfrac1{16},\qquad v=t v_j(s)+2kt .
$$

The phase for degree $k$ is $(-1)^k$. We prove

$$
 (2y)^{-1/4}\mathcal D^2 M(1/2,t)<-0.01\quad(T\le t\le U),\qquad
 (2y)^{-1/4}\mathcal D M(1/2,t)<-0.03 e^{-t/4}\quad(t\ge U).
 \tag{20}
$$

### Second derivative

Put $E=e^{-t/4}$. The $k=j=0$ contribution is exactly $I_0/16-tE/8$, since $\mathcal D I_0=(E-I_0)/2$ by integration by parts. As $I_0(t)\le I_0(T)\le1-T/12+T^2/160$ and $t e^{-t/4}$ has its minimum on $[T,U]$ at an endpoint, this contribution is at most $-B_*$ with

$$
 B_*=\frac{\min(T e^{-T/4},U e^{-U/4})}8
       -\frac{1-T/12+T^2/160}{16}>0.121 .
$$

For $k=0,j\ge1$ the variable $w=t v_j(s)$ starts at $t/4$ and has derivative at least $t(4j-1)$. The smaller root of $P$ lies below $T/4$ and the larger root $\gamma$ lies in $(1.457,1.458)$. Discarding negative contributions, the integral in $w$ is bounded by

$$
 \int_\gamma^\infty P(w)e^{-w}dw=(\gamma^2+\gamma/2+9/16)e^{-\gamma}<0.8 .
$$

Using $b_1^2=1/4$ and the squared norm of $b$, the cost is at most

$$
 B_0=\frac{2\cdot0.8}T\left(\frac1{12}+\frac{4/\pi-5/4}{7}\right).
$$

For $k\ge1$ use, with $A=2kt\ge2T$ and $w\ge0$,

$$
 0<P(A+w)e^{-w}\le P(A)e^{-w/2}.
 \tag{21}
$$

Indeed $P'/P<1/2$ there, by the increasing positive quadratic $P/2-P'$ on $[2T,\infty)$. Thus for $j=0$ the integral after removing $q^k$ is at most $P(A)$, and for $j\ge1$ it is at most $P(A)\,2e^{-t/8}/[t(4j-1)]$, before the factor $d_j$. In particular the bound including $d_j$ never exceeds $P(A)$. Also $P(2kt)e^{-2kt}$ decreases for $t\ge T$.

For $k=1$ the $j=0$ term costs at most $B_{10}=q_T P(2T)/2$. The $j=1$ term is negative by (16) and the factor $-1$ from the phase. For $j\ge2$ the cost is at most

$$
 B_{12}=4(15/128)q_T P(2T)\frac{2e^{-T/8}}{7T}.
$$

For $k=2$ the $j=0$ coefficient $2c_{0,2}+c_{0,1}^2$ is negative. Apply (17) on $j\ge1$ to bound the rest by

$$
 B_2=(C_1^2+2\cdot0.53 C_2)\,q_T^2 P(4T)\frac{4e^{-T/8}}{3T}.
$$

For $k\ge3$ use $P(2kt)\le(2kt)^2$, the decrease of $t^2e^{-2kt}$, and the bound defining $R$. The cost is at most $B_3=(2T)^2R(q_T)$.

The exact arithmetic in `shape` gives

$$
 B_*-B_0-B_{10}-B_{12}-B_2-B_3>0.0144 .
$$

This proves the first sign in (20).

### Cusp and the equality point

The first derivative contribution for $k=j=0$ is $E/2-I_0/4$. Since $I_0/E=\int_0^1 e^{ts(1-s)} ds$, the contribution divided by $E$ is at most

$$
 -\frac{1+U/6+U^2/60+U^3/840-2}{4}.
$$

Every $k=0,j\ge1$ term is nonpositive. For $k\ge1$, $(A+w-1/4)e^{-w}\le A e^{-w/2}$ follows from $A\ge2$. As in (21), after integrating and including $d_j$ the bound is at most $A$. Since $te^{-(2k-1/4)t}$ decreases for $t\ge U$, the total remaining cost divided by $E$ is bounded, with $q_U=e^{-2U}$, by

$$
 2U e^{U/4}\left(2C_0 C_1q_U+\frac{4\cdot3\cdot2(2q_U)^2}{1-6q_U}\right).
$$

Here the $k\ge2$ series has terms bounded using $4(k+1)k(2q_U)^k$. The difference between the leading magnitude and this cost exceeds $0.0358$, proving (20).

Finally $\mathcal D M(1/2,t_*)=0$ **exactly**. The change of basis $\tau\mapsto1-1/\tau$ preserves $M$ by rotation, normalization of area, and uniqueness of the section up to translation and scale. It fixes $\tau_*=1/2+i\sqrt3/2$, with differential multiplication by $\tau_*^{-2}$, a rotation with no nonzero fixed real covector. Differentiability established after (17) forces the gradient to vanish. Integrating (20) twice with respect to $\log t$ up to $U$, using $(2y)^{1/4}\ge1$ there, gives the first term in (4). Beyond $U$ the first derivative stays negative. Together with (19) this proves Theorem 2. Equality requires $t=t_*$ and $|x|=1/2$, which describe the same triangular shape.

## 7. Enclosing the triangular value

Here $c$ denotes the coefficient vector $(c_j(Q))_{j\in\mathbb Z}$. Set $t=t_*$, $Q=-q$, $2y=\sqrt3$. We detail the two truncations of (15), since a modulus has a nonsmooth point at the zero and plain cell quadrature could mask the size of the gap.

First truncate the series for $c$ at degree $m=M_0$ in $Q$ and denote the result by $\tilde c$. By (17) and the all-order bound, both sequence norms are at most $C=2/(1-2q)$ and the norm of the difference, $\|c-\tilde c\|_2$, is at most $C(2q)^{M_0+1}$. Because $d_j I_j\le1$, the absolute error in $V$ is at most

$$
 \epsilon_Q=2C^2(2q)^{M_0+1}.
$$

Now retain only $0\le j\le J$, where $J>M_0$. For $i\ge1$ one has $|b_i|\le 1/(2i^{3/2})$ by the recurrence and $1-3/(2i)\le(1-1/i)^{3/2}$ for $i\ge2$. Thus the squared tail beyond index $K>0$ is at most $1/(8K^2)$ by integral comparison. Since the Laurent exponents in $P_m$ have absolute value at most $m$, the nonnegative error for $\tilde c$ is at most

$$
 \epsilon_j=\frac{2}{3T(J+1)}\,
 \frac{\left(\sum_{m=0}^{M_0}q^m\|P_m\|_1\right)^2}{8(J-M_0)^2}.
$$

Here $\|P_m\|_1$ sums absolute coefficients. This uses the triangle inequality in the tail sequence norm and (18).

The script builds $P_m$ directly from the three binomial factors per $n\le M_0$ in (13). For $j=0$, integrate the Taylor polynomial of $e^{-t(s-1/2)^2}$ term by term, using $\int_0^1(s-1/2)^{2n}ds=4^{-n}/(2n+1)$. For $j\ge1$ put $a=t(4j-1)$ and use

$$
 I_j=E\int_0^1 e^{-as}e^{-ts^2}ds,\quad
 L_0=(1-e^{-a})/a,\quad L_k=(k L_{k-1}-e^{-a})/a ,
 \qquad L_k=\int_0^1 s^k e^{-as}ds .
$$

The degree $n_0$ Taylor sum inside the factor $E$ is $\sum_{n=0}^{n_0}(-t)^n L_{2n}/n!$. Both Taylor integrations, before multiplication by $E$ when present, have absolute error at most $t^{n_0+1}/(n_0+1)!$ by the real Taylor remainder. The recurrence starts with $e^{-3t}$ at $j=1$ and updates the exponential by $q^2$.

The two triples $(J,M_0,n_0)$ used are $(1024,6,24)$ and $(3072,8,27)$. Add the interval $[-\epsilon_Q,\epsilon_Q+\epsilon_j]$ to the retained sum. The answer follows from $d_\triangle=1-3^{1/4} V^2$. The finer enclosure, rounded outwards, is the one in (2). Both runs use the same formula with separate tail budgets.

## 8. Verification details and scope

The verification program needs only Python's standard library. It takes no input and reads no data. The cell and disk arguments above are analytic proofs for expert review. The executable checks the three local polynomial identities used in (8), the one-dimensional positivity certificate (12), the numerical inequalities and low coefficients in §§4–6, and the two value enclosures in §7. It does not formalize the whole analytic argument.

* All scalar sign tests use rational bounds. The formula for $\pi$ is $16\arctan(1/5)-4\arctan(1/239)$, obtained by the tangent addition formula with the angles in the first quadrant after division by 4. The alternating series uses 40 terms and the next omitted term.
* For $0\le x\le10$, sum $\exp(x)$ through degree 100. All subsequent term ratios are at most $1/10$, so the unsummed remainder is at most the last retained term divided by 9. Invert the positive bounds for $\exp(-x)$. Square roots use integer square roots and one extra unit for the upper bound.
* Fixed-point intervals in §7 use denominator $10^{46}$. Operations enclose all endpoint products, reciprocal bounds for positive divisors and outward integer rounding. This covers cancellation in the moment recurrence. The verifier checks that all resulting integral intervals are positive.
* Nine negative controls mutate a jet identity, the target or polynomial data, derivative margins, and a truncation. Every mutation must fail at its designated test. These failures concern the certificate, without implying that all stronger mathematical bounds are false.

## 9. Open boundary and relation to public work

The disk definition, triangular candidate and first-power question are those of [PC-009134](https://openrsi.foundation/openrsi-physics/commons/p/PC-009134/) and [arXiv:1602.03358, Problem 6.1.3, Remarks 6.1.4 and 6.2.3, §7.1](https://arxiv.org/pdf/1602.03358). The latter discusses positivity, the trial computation and the distinction between exponents. [arXiv:1605.08674, Theorem 1.4 and Corollary 1.5](https://arxiv.org/pdf/1605.08674) relates ordinary and tight planar densities and treats degree control. Those conclusions do not give a sharp first-power lower bound.

The use of periodic cells and magnetic projection has precedents in the quartic problem, for example [arXiv:2611.17543, §8](https://arxiv.org/pdf/2611.17543). The first-power transfer in §2 uses phase duality and the elementary centered reproducing identity. No sharp quartic theorem, Gaussian minorant, or unverified conjecture is assumed. The [public large-power comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/11117) concerns a different exponent. The references provide context. The proofs here use standard elementary analysis, including holomorphic power series, Fourier orthogonality, integration by parts, and the explicit arithmetic certificates.

By (3), equality in the card is equivalent to $d_N^{\rm sq}\ge d_\triangle$ for all $N$. If equality fails, some **finite** square cell admits a strict improvement, and by repeating the cell so do arbitrarily large cells. Conversely a periodic improvement of any shape implies a disk improvement by polynomial approximation. In view of Theorem 2, a strict periodic improvement must have at least two zeros counted with multiplicity in a primitive cell. Neither the lower bound nor (4) rules out such an improvement. The claim is a **Partial Result**.
