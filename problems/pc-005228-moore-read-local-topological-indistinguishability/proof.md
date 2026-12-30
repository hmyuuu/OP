# Local distinguishability on the sphere from two position integrals

**PC-5228 (PC-005228) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

We prove two statements about the operator norm in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005228/).

* **A quantitative reduction at all sizes.** One scalar difference of two positive position integrals, with one prescribed bounded interaction in a cap, detects the full local error. The cap can be much smaller than the disk of interest. Up to a subpower loss, the error is bounded by the square root of the difference. The loss has optimal logarithmic order over general fermionic lowest-Landau-level subspaces, even for equal caps. Neither a choice of fusion gauge nor a conditioning estimate for a trial basis enters the constants.
* **A strict finite-size ordering for four Moore–Read holes.** Put the holes at the vertices of an equatorial square and measure distances in magnetic lengths. Write $D_N(r)$ for the supremum of the error over **all centers and all allowed contractions** in geodesic disks of radius $r$. We certify

$$
  D_2(r)>D_4(r)>D_6(r)>D_8(r)>D_{10}(r)>D_{12}(r)
  \qquad (0<r\le 1/4).
$$

The proof includes a general small-disk bound using the first two angular derivatives of a one-body symbol. The computation encloses the extrema over the whole sphere. It makes no restriction to one-body or self-adjoint probes.

These statements leave the thermodynamic limit open. In particular the scalar integral estimate that would imply the conjecture is still needed, even on the square sequence.

## 1. Physical convention and local norm

Write $F=2N-3+M$ and set $\ell_B=1$. The flux condition gives a sphere of radius $\sqrt{F/2}$. Use an axis through a chosen center and write

$$
 z=\sqrt F\tan(\theta/2)e^{i\phi},\qquad A_a=\{|z|<a\}.
$$

The radius of $A_a$ is $\sqrt{2F}\arctan(a/\sqrt F)$. In a holomorphic frame, absorbing the metric into the measure, the one-electron space has orthonormal basis and measure

$$
 \phi_i(z)=h_i z^i,\qquad h_i^2=\binom Fi F^{-i}\le 1/i!,
 \qquad d\mu_F=\frac{F+1}{\pi F}(1+|z|^2/F)^{-F-2}d^2z,\quad 0\le i\le F.
$$

The normalization follows by radial integration. This is a local unitary change of representation of the physical $L^2$ space. On any bounded chart disk the density is bounded above and below independently of $F\ge1$.

For a subspace $V\subset\wedge^N\mathrm{LLL}$ of dimension $d$, put $C(O)=P O P|_V$ with $P$ its physical orthogonal projector and set

$$
 \delta(A)=\sup_{\|O\|\le1}\inf_c\|C(O)-cI_d\|.
$$

Here $O$ acts on the Fock factor for $L^2(A)$, block diagonally in its number, tensored with identity outside. The fermionic factorization uses inside orbitals first. Only sectors $0,\ldots,N$ matter. This includes arbitrary bounded number-preserving kernels, multiplication probes and contractions that depend on $N$. Inserting the many-electron LLL projectors around $O$ changes no compression. We abbreviate $\delta(A_a)$ to $\delta_a$. The constants in the uniform estimates are independent of center, flux, hole positions and particle number.

## 2. The two positive integrals

For $d=1$ the error vanishes and we set the discrepancy to zero. Assume $d\ge2$. Let $X,Y$ denote the unordered configurations **inside** $A_a$ of two copies, with counts $n,m$. Use

$$
 K_a(X,Y)=\exp\left[-2(n^2+m^2)
     +\sum_{x\in X,\,y\in Y}\frac{1}{|1-x\bar y/(2a^2)|^2}\right].
 \tag{1}
$$

Each summand is at most 4, so $0<K_a\le1$. The kernel is independent of the azimuthal frame. Define $Z_{\rm ind}$ as its expectation in the product of two maximally mixed code states. Define $Z_{\wedge}$ as its expectation in the normalized projector onto $\wedge^2 V$ in $V\otimes V$, with antisymmetry between **copies**. Both are ordinary probability integrals of (1) against nonnegative position densities. Set

$$
 \Delta_a=Z_{\rm ind}-Z_{\wedge},\qquad
 \epsilon_a=\sqrt{d(d-1)\Delta_a}.
$$

For example, for four holes one can take any two independent spanning polynomials $A,B$, including unnormalized, nonorthogonal ones. On full configurations $U,V'$, normalize

$$
 |A(U)B(V')-B(U)A(V')|^2\,d\mu_F^N(U)d\mu_F^N(V')
$$

to a probability law. Its marginals are maximally mixed, by orthonormalizing the two columns, which only multiplies the determinant by a constant. Thus $Z_\wedge$ uses one draw of this pair and $Z_{\rm ind}$ uses the first configurations of two independent draws. For general $d$ the same recipe uses the absolute square of a $d$-by-$d$ evaluation determinant and two different rows for the joint law. Expanding in an orthonormal basis and integrating the other rows gives the normalized antisymmetric projector. Both expectations have a positive lower bound depending only on $a$. In either law, the mean count in each copy is at most $(F+1)a^2/(F+a^2)\le2a^2$ by the Pauli bound on the one-body density matrix and the diagonal orbital sum. Markov's inequality puts probability at least $1/2$ on $n+m\le8a^2$, where (1) is at least $e^{-128a^4}$. Thus one can equivalently ask for the log ratio of the two expectations to vanish. This formulation involves only positive weights. There may still be substantial cancellation in subtracting the two expectations.

**Theorem 1.** For fixed $a,b>0$ there is a finite $C=C(a,b)$ such that for every integer $L\ge4$

$$
 0\le \epsilon_a\le 2d\,\delta_a,\qquad
 \delta_b\le e^{CL}\left(\epsilon_a+ L^{-L/4}\right). \tag{2}
$$

In particular, for $H=\log(1/\epsilon_a)$ large,

$$
 \delta_b\le \epsilon_a\exp\!\left(O_{a,b}(H/\log H)\right). \tag{3}
$$

Zero discrepancy gives zero error. These bounds hold separately at each center.

For fixed $M$ the number of balanced Pfaffian splits bounds $d$ independently of $N$. Thus PC-5228 is equivalent to uniform convergence of $\Delta_a$ to zero for **one** $a>0$, along the stated separated sequences. Indeed $A_a$ fits in a fixed physical disk, and every fixed physical radius fits in $A_b$ for some fixed $b$ at sufficiently large $F$. The same reasoning permits testing just the centers of a net of bounded physical covering radius, by enlarging $b$ to include the covering radius. Even an exponential estimate on the scalar difference transfers with only a subexponential correction to its square root.

### 2.1. Centering and power sums

Let $E(dX)$ be the compression of the local position measurement, $p=\operatorname{tr}E/d$ and $T=E-pI_d$. The swap formula for the antisymmetric projector follows by expanding $(I-\mathrm{Swap})/2$. It gives

$$
 d(d-1)\Delta_a=\iint K_a(X,Y)\operatorname{tr}(T(dX)T(dY)).
 \tag{4}
$$

Write $p_{rs}(X)=\sum_{x\in X}(x/a)^r(\bar x/a)^s$, so $p_{00}=n$. The positive kernel expansion is

$$
 K_a=e^{-2(n^2+m^2)}
 \sum_{j\ge0}\frac{1}{j!}\!
 \sum_{(r_i,s_i)_{i=1}^j}
 2^{-\sum_i(r_i+s_i)}
 \prod_i p_{r_i s_i}(X)\overline{p_{r_i s_i}(Y)} . \tag{5}
$$

The indices are nonnegative. Absolute convergence follows from the geometric series and the same bound $4nm$. Consequently (4) is a sum of squared Hilbert–Schmidt norms. Each entry of $T$ has variation at most $2\delta_a$, since testing against a complex function of modulus at most one gives a contraction and subtracting the mean trace costs at most twice the distance to scalars. Indeed each of the $d^2$ summands indexed by matrix entries in (4) has modulus at most $(2\delta_a)^2$ since $K_a\le1$. This proves the first bound in (2). It also shows that its right side can use the smaller supremum restricted to multiplication by functions of the local point configuration. Thus uniform control of this classical measurement alone also suffices.

For arbitrary unit $u,v\in V$, let

$$
 \tau(O)=\langle u,(C(O)-\operatorname{tr}(C(O))I_d/d)v\rangle.
$$

It is a linear combination of vector functionals of total norm at most two. Equation (5) implies

$$
 \left|\tau\left(e^{-2n^2}\prod_{i=1}^j p_{r_i s_i}\right)\right|
 \le \sqrt{j!}\,2^{\sum_i(r_i+s_i)/2}\epsilon_a . \tag{6}
$$

This controls a family of classical moments with a particle-count weight. We next obtain unweighted moments with uniform control of the cost.

### 2.2. Factorial kernels and a joint tail bound

Let $c_i$ annihilate normalized orbital $i$, and $\psi(z)=\sum_i\phi_i(z)c_i$. Let $R_k(z,w)$ be

$$
 \tau\left(\psi^\dagger(w_1)\cdots\psi^\dagger(w_k)
                 \psi(z_k)\cdots\psi(z_1)\right).
$$

Products here are normal ordered. The same formula with a state expectation defines its factorial kernel. Expanding the $N$-electron wavefunction, or applying the annihilators successively, shows that integrating its diagonal against any test gives the expectation of the sum over ordered **distinct** electrons. On a disk the kernel is the restriction of the full factorial kernel. Indeed annihilation on a state in the LLL uses only the LLL component of the test function. For normally ordered matrix elements this applies on both sides.

In $R_k=\sum c_{\alpha\beta} z^\alpha\bar w^\beta$, each of the two multi-indices has distinct entries by anticommutation, and

$$
 |c_{\alpha\beta}|\le 2/\sqrt{\alpha!\beta!},
 \qquad D=|\alpha|+|\beta|\ge k(k-1). \tag{7}
$$

This uses the contraction norm of a normalized fermion annihilator. A monomial coefficient multiplied by $B^D$, $B\ge\max(1,a,b)$, bounds the absolute value of that term on either disk. Up to a factor $C_B^k$ it also bounds the trace norm of the term as an integral operator on the $k$-fold product, by rank one and the volume bound. Here and below constants in exponentials can increase from line to line.

For $t\ge1$ the weighted coefficient sum over $D\ge D_0$ is at most

$$
 2t^{-D_0}(\sqrt2\,e^{B^2 t^2})^{2k}, \tag{8}
$$

by dropping the distinctness restriction and applying Cauchy–Schwarz to $\sum_{i\ge0}(Bt)^i/\sqrt{i!}$ with weights $2^{-i/2}$. Put $J=\lfloor\sqrt L\rfloor$, $q_L=L^{-L/4}$. For $k\le J$, taking $t=L^{1/4}$ bounds the tail $D>L$ by $e^{CL}q_L$. For any $k\ge1$, taking $t=\sqrt k$ for the entire kernel bounds both its supremum and trace norm by

$$
 e^{Ck^2} k^{-k(k-1)/2}. \tag{9}
$$

In particular every normalized state has $\Pr(n\ge k)$ bounded by (9), by integrating its $k$-point diagonal and dividing by $k!$. For $\tau$ the variation on that event is at most twice the same bound by Cauchy–Schwarz on the restricted measurement and the trace average.

We will use that summing (9) for $k>J$, even with factors $2^k(1+k)^{2J}$, costs at most $e^{C'L}q_L$. Indeed the summands are bounded by $\exp(C''k^2-\tfrac12 k^2\log k)$, with consecutive majorants having ratio below $1/2$ beyond a constant. The first term has $L<(J+1)^2\le 4L$. Increasing the constant handles smaller $L$.

### 2.3. Removing the weight and coincidences

For $k\le J$ let $m_i$ be monomials in $z/a,\bar z/a$ of combined total degree at most $L$ across the list. Write $U$ for the sum of $\prod_i m_i(x_i)$ over distinct ordered points of $X$. Then

$$
 |\tau(U)|\le e^{CL}(\epsilon_a+q_L). \tag{10}
$$

To see this, express $U$ as a signed sum over permutations of $k$ labels, with one power sum of the product monomial per cycle, and coefficient the permutation sign. A repeated assignment cancels because the sum of signs in a nontrivial symmetric group is zero. There are at most $k!$ terms, with total degree preserved.

Interpolate $H_J(j)=e^{2j^2}$ at $j=0,\ldots,J$ by a polynomial of degree at most $J$. Its coefficient $\ell^1$ norm is at most $(J+1)e^{2J^2}(J+1)!$ by the Lagrange formula, bounding each factor $n-i$ by $1+i$ in that norm. In $H_J(n)U$ there are at most $2J$ power sums per product, since $n=p_{00}$. Equation (6) gives a bound $e^{CL}\epsilon_a$ after multiplication by $e^{-2n^2}$. This test equals $U$ for counts up to $J$. Its difference from $U$ at larger counts is bounded by $e^{CL}(1+n)^{2J}$. Section 2.2 bounds the resulting error, proving (10).

### 2.4. From the diagonal to trace norm on a larger disk

Truncate $R_k$ at total degree $L$ for $k\le J$, and call its diagonal $p_k$. Work in $\zeta=z/a$ with the pushforward of $\mu_F$. The diagonal keeps every coefficient separately because the monomials $\zeta^\alpha\bar\zeta^\beta$ are independent as polynomials in real and imaginary parts. For each monomial $m$ up to degree $L$, (10) and (8) give

$$
 \left|\int \bar m\, p_k\,d\mu_F^k\right|\le e^{CL}(\epsilon_a+q_L)
$$

on $A_a^k$, using the scaled variables in the integrand.

Here is the conditioning estimate used in inverting these moments. For a polynomial $p$ of total degree at most $L$ on $k$ unit disks,

$$
 \|\operatorname{coeff}_{\zeta,\bar\zeta}p\|_1
 \le e^{C_a(L+k)}\|p\|_{L^2(\mu_F^k)}. \tag{11}
$$

Restrict each disk to its square $[-1/2,1/2]^2$, on which the scaled density has a positive uniform lower bound. Expand in normalized product Legendre polynomials on the cube. In one variable the coefficient norm of $\sqrt{2j+1}P_j(2x)$ is bounded by $C^{j+1}$, directly from the Legendre three-term recurrence. Orthogonality and normalization follow from Rodrigues' formula by integration by parts. Only total index at most $L$ is needed, with at most $\binom{L+2k}{2k}\le2^{L+2k}$ products. Each expansion coefficient is bounded by the cube $L^2$ norm. Substitution of $x=(\zeta+\bar\zeta)/2,\ y=(\zeta-\bar\zeta)/(2i)$ costs no increase in coefficient norm. This proves (11).

Testing $p_k$ against itself now gives

$$
 \|p_k\|_2^2\le \|\operatorname{coeff}p_k\|_1\,e^{CL}(\epsilon_a+q_L).
$$

Using (11) twice bounds its coefficient norm by $e^{CL}(\epsilon_a+q_L)$. Replacing the conjugate variables by independent bra variables reconstructs the entire truncated kernel. On $A_b$ this costs at most $\max(1,b/a)^L$ in the weighted coefficient sum. Using the rank-one estimate and restoring the tail,

$$
 \|R_k|_{A_b^k}\|_1 \le e^{CL}(\epsilon_a+q_L),\qquad k\le J. \tag{12}
$$

The subscript on a kernel denotes trace norm here.

To finish, let $\gamma_j$ be the transition operator representing $\tau$ on the sector with exactly $j$ particles in $A_b$, including its sector weight. Use the usual antisymmetric subspace of a tensor power. Abbreviating restriction to the disk, one has

$$
 R_k=\sum_{j\ge k}\frac{j!}{(j-k)!}\operatorname{Tr}_{j-k}\gamma_j,
 \qquad
 \gamma_j=\frac1{j!}\sum_{k\ge j}\frac{(-1)^{k-j}}{(k-j)!}\operatorname{Tr}_{k-j}R_k .
$$

The first identity counts ordered selections in each sector. Substitution gives the second by the binomial theorem. The zero-point term is $\tau(I)=0$. Partial trace contracts trace norm by duality even on transition operators. Hence

$$
 |\tau(O)|\le\sum_j\|\gamma_j\|_1\le
 \sum_{k=0}^N\frac{2^k}{k!}\|R_k\|_1 .
$$

Use (12) through $J$ and (9) afterward. Taking the supremum over $u,v$ bounds the distance by using the mean trace as scalar. This proves (2). For (3) take $L=\lceil 8H/\log H\rceil$ for large $H$. For $\epsilon_a=0$ send $L$ to infinity.

## 3. Why a linear bound in the square root fails in general

This section concerns the uniformity over arbitrary LLL subspaces in Theorem 1. The examples do **not** refute the Moore–Read conjecture.

**Proposition 2.** Even at $F=2N-1$, $a=b>0$ fixed and $d=2$, there are subspaces and centers with $\epsilon_a\to0$ and

$$
 \delta_a\ \ge\ \epsilon_a\exp(c_a H/\log H).
$$

Thus the order of the correction in (3) cannot in general be decreased, up to constants in the exponent.

Let $N$ run through even integers, $m=\lfloor\sqrt N\rfloor$, and let $\lambda_i=\|\phi_i|_{A_a}\|^2$. By the density bounds and $h_m^2=(1/m!)\prod_{j<m}(1-j/F)$,

$$
 \lambda_0\asymp_a 1,\qquad \log\lambda_m=-m\log m+O_a(m).
$$

Here the product is bounded below by a constant for large $N$, using $\log(1-x)\ge-2x$ for $x\le1/2$. Choose two orthogonal spectator Slaters $A,B$ of $N-1$ particles made from indices $N,\ldots,2N-1$, differing by one occupied index. In wedge order with the single low mode first, take the two codewords

$$
  (|0,A\rangle+|m,B\rangle)/\sqrt2,\qquad
  (|m,A\rangle+|0,B\rangle)/\sqrt2 .
$$

Replace each spectator orbital temporarily by its normalized restriction to the exterior. Angular orthogonality is preserved, also against the two low modes. Each vector changes in norm by at most $O((\sum_{i\ge N}\lambda_i)^{1/2})=\eta$, with $\eta\le\exp(-cN\log N)$ for large $N$ by the factorial bound. This follows by taking the overlap product of $\sqrt{1-\lambda_i}$ in each determinant. All local compression entries change by $O(\eta)$ uniformly for contractions. So do their centered position measures in variation, and hence $\epsilon_a$ changes by $O(\eta)$ by the triangle inequality in the feature norm (5), since $K_a(X,X)\le1$.

For the replaced vectors the two diagonal local states agree. The off-diagonal transition is supported only on the one-particle sector and is

$$
 \tfrac12\sqrt{\lambda_0\lambda_m}
  (|e_0\rangle\langle e_m|+|e_m\rangle\langle e_0|),
 \qquad e_i=\phi_i|_{A_a}/\sqrt{\lambda_i}.
$$

This follows by tracing the orthogonal spectator labels and using exterior angular orthogonality on the vacuum block. Swapping these two modes on the one-particle sector gives $\delta_a\ge\sqrt{\lambda_0\lambda_m}-O(\eta)$ for the original subspace. The only nonzero centered position entries of the replaced vectors have angular dependence $\cos(m\phi)$ with radial absolute integral bounded by $C\sqrt{\lambda_0\lambda_m}$ by Cauchy–Schwarz. For singletons the angular kernel is

$$
 \exp\!\left[-4+\frac1{(1-\rho z)(1-\rho/z)}\right],
 \quad z=e^{i(\phi-\phi')},\quad \rho=|x||y|/(2a^2)\le1/2 .
$$

It is uniformly bounded and analytic on $2/3\le |z|\le 3/2$ and a neighborhood, so its Fourier coefficients at $\pm m$ are bounded by $C(2/3)^m$ by contour displacement. Thus (4) gives

$$
 \epsilon_a\le C(2/3)^{m/2}\sqrt{\lambda_0\lambda_m}+O(\eta).
$$

In particular $\delta_a/\epsilon_a\ge e^{c m}$ for large $m$, with positivity of $\epsilon_a$ from (2). The lower bound on $\delta_a$ together with (3) implies $H=O(m\log m)$, and the upper bound on $\epsilon_a$ gives $H\gtrsim m\log m$. This proves the proposition.

## 4. A bound for the full disk norm of a two-dimensional code

We now turn to the finite-size result. It is independent of Theorem 1 and does not evaluate the two-copy integrals.

In this section $d=2$, $p$ is a point on the unit sphere of directions, and $r$ is a **geodesic radius in magnetic lengths**. Rotate the axis to $p$ and use orbitals $0,\ldots,F$ in that frame. Their restrictions to the disk are orthogonal. Write $\lambda_i$ for their squared norms there. With $t_r=\sin^2(r/\sqrt{2F})$, radial integration gives

$$
 \lambda_i=\Pr\{\mathrm{Bin}(F+1,t_r)\ge i+1\},\qquad
 T=\sum_i\lambda_i=(F+1)t_r,\quad R_j=\sum_{i\ge j}\lambda_i. \tag{13}
$$

Indeed differentiating the binomial tail gives $(F+1)\binom Fi t^i(1-t)^{F-i}$, the orbital density in the radial variable $t$. In particular the $\lambda_i$ decrease with $i$.

Use the traceless symbol

$$
 A(p)= C(c_0^\dagger c_0)-\tfrac12\operatorname{tr}C(c_0^\dagger c_0)I
      =\mathbf d(p)\cdot\boldsymbol\sigma ,
$$

where the orbital is the coherent orbital about $p$ and $\boldsymbol\sigma$ are the Pauli matrices. In a fixed code basis define

$$
 S=\sup_p|\mathbf d|,\qquad
 G=\sup_p\frac2F|\nabla\mathbf d|^2,\qquad
 S_1=\sup_p|\mathbf d+F^{-1}\Delta_{\mathbb S^2}\mathbf d|.
 \tag{14}
$$

The sphere in the derivatives has radius one and the Laplacian is nonpositive. For $F\ge2$, the worst disk error $D(r)=\sup_p\delta(\mathrm{disk}(p,r))$ satisfies

$$
\begin{aligned}
 2\lambda_0 S \le D(r) \le {}&
 \lambda_0 S+
 \sqrt{(\lambda_0 S)^2+2\lambda_0\lambda_1G+4\lambda_0\lambda_2}\\
 &+2\lambda_1S_1+2\sqrt{\lambda_1\lambda_2}+2R_2+4TR_1 .
\end{aligned}\tag{15}
$$

In particular $D(r)/r^2=(F+1)S/F+O(r)$ uniformly for this class, since each mode occupation is a contraction and the first row and column estimates below also hold with $G$ replaced by 2. At fixed $F$ and $S>0$ the remainder is $O_F(r^2)$.

### Proof of (15)

For any complex two-by-two matrix $B$, its distance to scalars equals $\sup_{u\perp v}|\langle u,Bv\rangle|$ over unit vectors. Indeed subtract half its trace, leaving $B_0=(x+iy)\cdot\boldsymbol\sigma$ with real vectors $x,y$. Choose a basis diagonalizing $n\cdot\boldsymbol\sigma$ for a unit $n$ perpendicular to both. Both diagonal entries of $B_0$ vanish by the Pauli anticommutator, so its norm is the larger off-diagonal modulus. Scalar shifts cannot reduce it. This establishes the formula also for non-Hermitian probes.

Fix orthogonal unit code vectors $u,v$, and let $H_{ij}=\langle u,c_i^\dagger c_j v\rangle$ in the rotated orbitals. We have $\|H\|\le1$ by testing against arbitrary unit one-body vectors and using fermionic annihilator norms. In a local unscaled stereographic variable $z'$ about $p$, the coherent expectation between $u,v$ is, up to exchanging $z'$ and its conjugate by convention,

$$
 f(z')=\frac{\sum_{i,j}H_{ij}\sqrt{\binom Fi\binom Fj}\,(\overline{z'})^i(z')^j}
 {(1+|z'|^2)^F}=\langle u,A(p')v\rangle.
$$

At the origin the unit sphere metric is $4|dz'|^2$, whence

$$
 \Delta_{\mathbb S^2}f=F(H_{11}-H_{00}),\qquad
 |\nabla f|^2=\tfrac F2(|H_{01}|^2+|H_{10}|^2).
$$

Each directional derivative of $A$ has norm the length of the corresponding derivative of $\mathbf d$. Therefore $|H_{00}|\le S,\ |H_{11}|\le S_1$ and $|H_{01}|^2+|H_{10}|^2\le G$.

Let $X$ be the one-particle factorial transition on the disk. Up to transposition it is $\sqrt\lambda H\sqrt\lambda$ in the normalized restricted orbitals, by testing the creation and annihilation operators there. Let $\gamma_j$ be the exact local sector transitions between $u,v$. Since the total transition trace is zero, $\gamma_0=-\sum_{j\ge1}\operatorname{tr}\gamma_j$. Also $X=\sum_{j\ge1}j\operatorname{Tr}_{j-1}\gamma_j$. The triangle inequality gives

$$
 \sum_j\|\gamma_j\|_1\le |\operatorname{tr} X|+\|X\|_1+
  2\sum_{j\ge2}j\|\gamma_j\|_1.
$$

Indeed the vacuum correction costs $j-1$, the one-particle correction $j$, and the remaining block one. Each $\|\gamma_j\|_1$ is at most the average of the two sector probabilities by Cauchy–Schwarz. For each state the expected $n(n-1)$ on the disk is at most $2\sum_{i<j}\lambda_i\lambda_j$, since the restricted modes have normally ordered two-mode occupation $\lambda_i\lambda_j\langle c_i^\dagger c_j^\dagger c_j c_i\rangle$ and all other disk modes are empty. As $j\le j(j-1)$ for $j\ge2$, the last term costs at most $4TR_1$.

The trace modulus costs at most $\lambda_0S+\lambda_1S_1+R_2$. For trace norm, separate the first row and column, with the rest set to zero. Such a matrix with corner $x$, off-corner row $y$ and column $z$ has trace norm $\sqrt{|x|^2+(\|y\|+\|z\|)^2}$ by independent row and column unitaries reducing it to two dimensions. Now

$$
 (\|y\|+\|z\|)^2\le2\lambda_0(\lambda_1G+2\lambda_2).
$$

Here we used the derivative bound at index 1 and that each row and column has squared norm at most one before weighting. In the remaining submatrix index 1 costs at most $\lambda_1S_1+2\sqrt{\lambda_1\lambda_2}$ by the triangle inequality and the same row and column bounds. The final block costs at most $R_2$ by Hilbert–Schmidt Cauchy–Schwarz on its two diagonal factors and $\|H\|\le1$. These estimates prove the upper bound. The contraction $2n_{e_0}-I$ for the normalized restricted orbital has compression $2\lambda_0 C(c_0^\dagger c_0)-I$, proving the lower bound.

## 5. Four pinned holes and the physical Slater coefficients

Use the unscaled stereographic coordinate $\xi=\tan(\theta/2)e^{i\phi}$ and place the holes at $1,i,-1,-i$. Their minimum geodesic distance is $(\pi/2)\sqrt{(2N-1)/2}$, increasing without bound along the even sequence. Put $F=2N-1$ and

$$
 W_N(t)=\prod_{i<j}(\xi_j-\xi_i)^2\,
 \operatorname{Pf}\!\left[\frac{x^2y^2-1}{y-x}+t(y-x)\right]_{x=\xi_i,y=\xi_j}
 =A_N+t B_N. \tag{16}
$$

Only the upper triangle defines the matrix, completed by antisymmetry. The perturbation is a decomposable skew form, so its exterior square vanishes and the Pfaffian is affine in $t$. In the balanced split formula for the Moore–Read holes, take the symmetrized product of the two monic hole quadratics at $x,y$, divided by $y-x$. Opposite pairs give $t=0$, and the other two pairings give $t=\pm i$, up to common factors, by multiplication. This proves the physical span claim directly for the three splits. The flux bound follows termwise. Their degrees in the two components are respectively

$$
 N(N-1)-N/2+4j,\qquad N(N-1)-N/2+2+4j ,
$$

where $0\le j\le N/2$ and $0\le j\le N/2-1$ respectively. The two components are orthogonal since the degree classes differ. Both are nonzero by the recursion below and the two-electron seeds.

Use the unnormalized determinants $\det[\xi_i^{s_j}]$ with sorted exponents. Let $a_S,b_S$ be their real integer coefficients in the two states. For $N=2$, $a_{01}=-1,\ a_{23}=1,\ b_{03}=1,\ b_{12}=-3$, with all others zero.

### 5.1. Triangular recovery from pair fusion

For $N\ge4$ set the first coordinates to $x,y$ and call the others $\boldsymbol\xi$. Only a Pfaffian pairing of these two coordinates contributes after dividing by $y-x$ and letting $y\to x$. Hence

$$
 \left.\frac{W_N(t)}{y-x}\right|_{y=x}
  =(x^4-1)\prod_{k=3}^N(x-\xi_k)^4 W_{N-2}(t). \tag{17}
$$

This proves nonvanishing by induction. In either component, expansion of the determinant in the first two rows shows that the coefficient of $x^{i+j-1}\det[\xi_k^{s}]_{k\ge3,s\in R}$ on the left equals

$$
 \sum_{\substack{p<q,\ p+q=i+j\\p,q\notin R}}
 (-1)^{\#\{s\in R:p<s<q\}}(q-p)c_{R\cup\{p,q\}}, \tag{18}
$$

where $c$ denotes the component's coefficients. Indeed $(x^p y^q-x^q y^p)/(y-x)$ gives the factor $q-p$ at coalescence.

Process exponent sets $S$ of fixed total degree in decreasing order of $\sum_{s\in S}2^s$. Choose two indices $i<j$ in $S$ with gap 1 if possible, and otherwise gap 2. Such a pair exists because $3(N-1)>2N-1$. Set $R=S\setminus\{i,j\}$. The chosen pair has no interior spectator and is the least-spread distinct pair at its sum. All other terms have larger binary mask, replacing the pair by $i-h,j+h$. Thus (18) recovers the coefficient by a single division by $j-i$. This argument proves uniqueness and fixes the order of the elimination without conditioning assumptions.

For degree $D=\sum_{s\in S}s$, the negative and positive terms on the right in (17) come from old degrees $D-(4N-7)$ and $D-(4N-3)$ respectively. After fixing spectator exponents the power of $x$ is forced by homogeneity, so the spectator transformations can be computed at $x=1$ **separately for the two terms**. Multiplication by $\prod(1-\xi_k)$ is the exterior action of $e_i\mapsto e_i-e_{i+1}$. Apply elementary subtractions at decreasing indices so that each original index can move at most once and occupied targets give zero. Repeating the pass four times implements (17). In the verifier, `raise_flux` calls `shear` four times.

One may compute just the lower half of the total degrees. Replacing every coordinate by its reciprocal and multiplying by $\prod_i\xi_i^F$ sends $W_N(t)$ to $W_N(-t)$. Reversing the transformed determinant columns contributes $(-1)^{N/2}$. Thus reflection $s\mapsto F-s$ multiplies the sorted coefficients by $(-1)^{N/2}$ for $A_N$ and its negative for $B_N$.

### 5.2. Coherent symbol in the physical norm

In the $\xi$ chart the normalized monomials are $\sqrt{\binom Fi}\xi^i$. Take $L_0=\mathrm{lcm}_{i=0}^F\binom Fi,\ w_i=L_0/\binom Fi,\ w_R=\prod_{i\in R} w_i$. For $U,V\in\{A_N,B_N\}$ with determinant coefficients $u_S,v_S$, set

$$
 n_U=\sum_S w_S u_S^2,\qquad
 M^{UV}_{ij}=\sum_{|R|=N-1}w_R\,u_{R;i}v_{R;j},
\quad
 u_{R;i}=(-1)^{\#\{s\in R:s<i\}}u_{R\cup\{i\}},
$$

with value zero for $i\in R$. The squared physical norm of the polynomial is $N!n_U/L_0^N$ for the unsymmetrized product measure. Removing one normalized orbital gives the stated insertion sign. With $t=\sin^2(\theta/2)$, the coherent occupation matrix in the normalized basis is

$$
 B_{UV}(t,\phi)=\frac{L_0}{\sqrt{n_U n_V}}
  \sum_{i,j}M^{UV}_{ij}\,
   t^{(i+j)/2}(1-t)^{F-(i+j)/2}e^{i(j-i)\phi}. \tag{19}
$$

The two removed-orbital weights cancel the coherent binomial factors up to $L_0$. In particular $\sum_i w_i M^{UU}_{ii}=N n_U$. This physical normalization is essential. The notation $B_{UV}$ here denotes a matrix entry, distinct from the second polynomial $B_N$.

### 5.3. Exact certification over the sphere

Write $f=(B_{AA}-B_{BB})/2,\ h=B_{AB}$. Then $|\mathbf d|^2=f^2+|h|^2$. Equations (14) require maximizing this polynomial and the two further real expressions

$$
 \frac1F\left[\Delta_{\mathbb S^2}|\mathbf d|^2
                -2\mathbf d\cdot\Delta_{\mathbb S^2}\mathbf d\right],
 \qquad |\mathbf d+\Delta_{\mathbb S^2}\mathbf d/F|^2 .
$$

The radial Fourier coefficients are rational after these products are formed. In the basis $b_{r,k}^{D}=t^r(1-t)^{D-r}e^{ik\phi}$, the unit-sphere Laplacian is

$$
 \partial_t(t(1-t)\partial_t)+[4t(1-t)]^{-1}\partial_\phi^2 .
$$

Its column has entries $a,a+b-D(D+1),b$ at $r-1,r,r+1$, where $a=r^2-k^2/4,\ b=(D-r)^2-k^2/4$. This follows by differentiating, with zero terms omitted at the boundaries.

For the diagonal channels $j-i\equiv0\bmod4$, and for the cross channel $j-i\equiv2\bmod4$. Thus all radial powers are integral, and in the three squared expressions the frequencies are multiples of four with matching real coefficients at opposite signs. Substitute $u=(1+\cos4\phi)/2$, replacing $\cos(4j\phi)$ by $T_j(2u-1)$ using the Chebyshev recurrence. The variables $t,u$ range over the whole unit square, and dependence on azimuth disappears at the poles. Expand at common bidegree $2F,m$ with $m$ the largest absolute frequency divided by four. Multiply lower-degree terms by powers of $u+(1-u)$ to homogenize, and divide ordinary homogeneous coefficients by the two binomial factors to obtain Bernstein coefficients.

On any rectangle the Bernstein basis functions are nonnegative and sum to one. Its largest coefficient therefore bounds the supremum, and corner entries are attained values. The verifier maintains the best attained value and discards rectangles with upper bound within the stated tolerance of that value. All others are split at both midpoints by repeated averaging of adjacent coefficients, the de Casteljau identity obtained by the binomial theorem. The final best value and that value plus the tolerance enclose the continuous maximum. The tolerances on $S^2,G,S_1^2$ are $10^{-11},10^{-6},10^{-6}$, respectively. Square roots are enclosed by flooring after scaling by $10^{14}$ and adding one unit for an upper bound. There are no floating-point steps.

### 5.4. Simultaneous control of the radii

For a radius interval with lower endpoint $l$ and upper endpoint $R$, put

$$
 x=R^2/2,\qquad a=(F+1)/(2F),\quad b=ax/2,\quad c=ax^2/6,\quad U=c/(1-x/4).
$$

For $R\le1/4$ and $r>0$, equation (13) yields

$$
 a(1-x/(3F)-x/2)\le\lambda_0/r^2
 \le a_0=\begin{cases}
 a & l=0,\\
 [1-(1-l^2/(2F))^{F+1}]/l^2 & l>0,
 \end{cases}
$$

$$
 T/r^2\le a,\qquad \lambda_1/r^2\le b,\qquad
 \lambda_2/r^2\le c,\qquad R_2/r^2\le U .
$$

Indeed with $v=r^2/(2F)$ the cosine series gives $v-v^2/3\le t_r\le v$. The two-term inclusion-exclusion lower bound on $1-(1-t_r)^{F+1}$ proves the first lower bound. The upper bound uses that $[1-(1-v)^{F+1}]/v$ decreases by the geometric sum identity. For $i\ge1$, bounding the binomial event by the expectation of the number of successful $(i+1)$-subsets gives $\lambda_i/r^2\le a x^i/(i+1)!$. From index 2 onward the ratio of these majorants is at most $x/4$.

Consequently the lower and upper bounds for $D_N(r)/r^2$ are

$$
 2a(1-x/(3F)-x/2) S
\quad\text{and}\quad
 a_0 S+\sqrt{(a_0 S)^2+2a_0bG+4a_0c}
 +2bS_1+2\sqrt{bc}+2U+4R^2a(b+U).
$$

Use the union of the intervals $(0,1/5]$ and $[1/5,1/4]$, taking the smaller lower and larger upper bound. To additionally report $D_N(1/4)$, use $v-v^2/3\le t_r\le v-v^2/3+2v^3/45$ in the monotone binomial tails in (15).

### 5.5. Certificate

**Theorem 3.** For the square family (16), the following enclosures hold. The column for the error divided by squared radius is simultaneous over $0<r\le1/4$. Endpoints are rounded outward.

| $N$ | $S$ | $D_N(r)/r^2$ | $D_N(1/4)$ |
|---:|---:|---:|---:|
| 2 | [0.43301270, 0.43301271] | [0.56632448, 0.59698897] | [0.03540305, 0.03691862] |
| 4 | [0.17788812, 0.17788813] | [0.19982161, 0.21058642] | [0.01249119, 0.01304196] |
| 6 | [0.09313525, 0.09313526] | [0.09991834, 0.10893514] | [0.00624601, 0.00674063] |
| 8 | [0.08428224, 0.08428225] | [0.08843392, 0.09597834] | [0.00552808, 0.00594240] |
| 10 | [0.04895879, 0.04895880] | [0.05070207, 0.05877619] | [0.00316942, 0.00363068] |
| 12 | [0.04126409, 0.04126410] | [0.04236590, 0.05058233] | [0.00264832, 0.00312302] |

**Proof.** Apply (15) using the exact arithmetic of Sections 5.1–5.4, implemented in [verify_all.py](verify_all.py). The [transcript](verification_output.txt) also gives upper bounds on $G,S_1$. The program computes all coefficients from the two-electron seeds. It uses no stored table of maxima. In the closest comparison the upper bound 0.05058233 is strictly below 0.05070207. Every adjacent pair of simultaneous intervals is disjoint in the required order. This proves the strict inequalities in the opening statement. The conclusion compares suprema. It says nothing about monotonicity at a prescribed center or for a particular probe.

As a separate check, evaluating at $\xi_i=2^i$, $1\le i\le N$, makes each determinant equal to $2^{\sum s}\prod_{i<j}(2^{s_j}-2^{s_i})$. The verifier compares the resulting sums to direct recursive Pfaffian expansion, exactly for $N\le8$ and modulo $1000000007$ at $10,12$. This extra check could miss a polynomial error vanishing at that specialization. The proof of recovery is (17)–(18), and the coefficients for the bounds are exact integers even at the largest sizes. Other checks include the number trace, the cap trace, reflection and frequency selection, plus seven deliberately invalid inputs.

## 6. Context, dependencies and remaining question

The balanced Pfaffian description follows the standard [multi-quasihole construction](https://arxiv.org/abs/cond-mat/9605145). The [plasma analysis](https://arxiv.org/abs/1008.5194) and the [review of localized quasiholes, Section 8](https://arxiv.org/abs/2107.00437) motivate the problem. Channel overlaps with no inserted operator do not supply (4). Earlier [numerical work on four holes](https://arxiv.org/abs/0901.3502) examines energy splittings and braiding, and [statistical distinguishability calculations](https://arxiv.org/abs/1009.4692) use particle reductions. The spatial split used here is related to the [real-space entanglement spectrum](https://arxiv.org/abs/1111.2811). The positive feature expansion uses the general idea of a [kernel discrepancy](https://jmlr.org/papers/v13/gretton12a.html).

The claims of this work concern the specific determinant-ensemble difference (1)–(4), the uniform reconstruction estimate with its sharp order of loss, and the continuum certificate for the physical disk norm. Beyond the usual sphere LLL and Pfaffian definitions, the proof uses elementary Hilbert space and fermion identities, polynomial orthogonality, Cauchy estimates and exact finite arithmetic. No gap, screening law, asymptotic orthogonality or convergence of a statistical approximation is assumed. The Python checks support the finite theorem and test examples of identities. The general estimates are analytic arguments, with no claim of machine formalization.

A sufficient and necessary remaining step is to show that the expectation of (1) under two different rows of the determinant ensemble approaches the expectation under independent rows from independent draws, uniformly over cap centers for one fixed $a>0$, whenever the hole separations diverge. The proof gives no such decorrelation theorem. In particular it does not preclude a positive limiting error or a later reversal in the finite-size ordering.
