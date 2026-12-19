# A single hole on the 18-site torus stays below the free-spin increment for $0.30\le J\le 1$

**Scope:** Partial solution of [PC-90347](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90347), items 1 and 2 for $N=18$, with an extension to smaller nonnegative exchange. I have no 18-site reversed-hopping result or 20-site grid, and hence no determination of $K$ on either new cluster.

**There are zero grid sign changes.** At $\beta=5$ the largest sampled physical increment in the requested window is $0.2326996975$, at $J=0.30$. There is no item 2 bracket. In fact the calculation bounds the entire continuous curve by

```math
0.16630 < \Delta_{18}(J) < 0.232701\qquad(0.30\le J\le1).
```

This excludes a free-spin crossing even between the samples. The bound uses full-spectrum numerical residuals under the arithmetic assumptions below, followed by rational interval checks. The data indicate a turn upward at larger $J$. The exclusion proof does not assume monotonicity.

### Requested grid

Each printed increment has absolute error at most $3\cdot10^{-7}$ under the stated error model.

| $J$ | $\Delta_{18}$ | $J$ | $\Delta_{18}$ | $J$ | $\Delta_{18}$ |
|---:|---:|---:|---:|---:|---:|
| 0.30 | 0.2326996975 | 0.55 | 0.1756187126 | 0.80 | 0.1679636016 |
| 0.35 | 0.2178006694 | 0.60 | 0.1705590611 | 0.85 | 0.1702106130 |
| 0.40 | 0.2048790757 | 0.65 | 0.1676023417 | 0.90 | 0.1731506722 |
| 0.45 | 0.1929854108 | 0.70 | 0.1663967831 | 0.95 | 0.1766112145 |
| 0.50 | 0.1830757869 | 0.75 | 0.1666122485 | 1.00 | 0.1804440545 |

### Where the crossing went

On the larger interval $0\le J\le1$ the physical crossing is **unique**. My enclosure is

```math
0.2646960 < J^\ast_{18} < 0.2646985 .
```

The extra points below $0.30$ are outside the requested grid. Their common absolute error allowance is $1.3\cdot10^{-6}$.

| $J$ | $\Delta_{18}$ | $J$ | $\Delta_{18}$ |
|---:|---:|---:|---:|
| 0.00 | 2.0303611431 | 0.15 | 0.5283995004 |
| 0.05 | 1.3866968543 | 0.20 | 0.3407285321 |
| 0.10 | 0.8739960412 | 0.25 | 0.2615011001 |

Here are the endpoint values of $\Delta_{18}-1/4$. The first pair uses two additional direct diagonalizations. The inner pair uses positive trace interpolation between them. All errors include display rounding.

| $J$ | Difference | Absolute error | Evaluation |
|---:|---:|---:|---|
| 0.264680 | 0.0000115307 | $4\cdot10^{-7}$ | Direct |
| 0.264714 | -0.0000112147 | $4\cdot10^{-7}$ | Direct |
| 0.2646960 | 0.0000008298 | $8.1\cdot10^{-7}$ | Interpolated |
| 0.2646985 | -0.0000008427 | $8.1\cdot10^{-7}$ | Interpolated |

The extended $0.05$ grid alone gives opposite signs at $J=10841/40960$ and $10843/40960$, even without the two extra diagonalizations. For uniqueness the interval checker uses 24 positive intervals, 31 negative intervals and one interval of decreasing log ratio. For the separate uniform range on $[0.30,1]$ it verifies 51 lower-bound intervals and 30 upper-bound intervals.

### Comparison

The [proposal and its baseline calculations](https://github.com/wjw12/openrsi-tj-curie-sizes/tree/6b5f6c4db0f3e17fc62750c62e404434a3df9abf) locate the physical crossings on 8, 10 and 16 sites near $0.741373$, $0.600723$ and $0.453513$. On 18 sites the crossing has left the prescribed window. This compares the specified tori and does not establish a size law. In particular, at $J=0.4$ I obtain $0.2048790757$ on 18 sites, versus $0.2891842695$ on 16. [Veberič, Prelovšek and Evertz](https://doi.org/10.1103/PhysRevB.62.6745), Eq. (17) and Figs. 5–6, identify this observable with $N\Delta\chi_s/\beta$ and give a near-quarter estimate for other sizes near $T=J/2$. That observation gives no exchange bracket with this accuracy. The trace here is deterministic and includes no stochastic Lanczos estimate.

My independently generated baselines are below. Each unrounded comparison is within $8\cdot10^{-14}$ of the corresponding pinned value. This checks reproduction to the requested $10^{-9}$, without treating the pinned double-precision figures as certified exact values.

| $N$ | $\Delta(0.4)$ | $\Delta(0.5)$ | $\Delta^{\rm mod}(0.4)$ | $\Delta^{\rm mod}(0.5)$ |
|---:|---:|---:|---:|---:|
| 8 | 0.807511398077 | 0.483612119706 | 0.183375122958 | 0.192419468604 |
| 10 | 0.477149917287 | 0.320409330481 | 0.185621331868 | 0.187478080597 |
| 16 | 0.289184269543 | 0.224746805752 | 0.210660272786 | 0.207089030157 |

The reversed baseline uses the spin-dependent hopping of [Lu et al.](https://doi.org/10.1103/PhysRevB.110.165127) at zero next-neighbour hopping. This cancels the one-hole path sign described by [Wu, Weng and Zaanen](https://doi.org/10.1103/PhysRevB.77.155102). It breaks the total-spin reduction used for the larger physical calculation.

## Trace being computed

Use the projected nearest-neighbour Hamiltonian of the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3236) with $t=1$, $\beta=5$. For zero or one hole write it as $T-JP$. Here $T$ exchanges a hole with a neighbouring electron, including the fermion sign and hopping coefficient $-\eta_\sigma$. $P$ sums projectors onto the spin singlet over occupied bonds. In particular $P$ is positive semidefinite. Both hopping signs equal 1 in the main calculation. In the reversed baseline $\eta_\downarrow=-1$. The parent has $T=0$.

The only scalar shifts used are $H'=T+JE$ with $E=cI-P$, where $c=N/2$ for the parent and $(N-2)/2$ with the hole. Each shift cancels in its own normalized trace. At a given $J$ sum over all spin sectors the trace of $\exp(-5H')$, denoted by $Z_h$, and the same trace weighted by $M^2$, denoted by $W_h$. The reported quantity is $`W_1/Z_1-W_0/Z_0`$.

For the parent and the reversed model take $M\ge0$ with multiplicity two except at zero. For the reversed model spin flip changes the sign of every hop, undone by a sublattice sign on the hole. The physical one-hole model commutes with total spin. Work once per spin $S$, on the highest-weight space, with multiplicity $2S+1$ and average $M^2=S(S+1)/3$. If $f$ counts minority spins, $S=(N-1)/2-f$. At fixed momentum the dimension is

```math
d_f=\binom{N-1}{f}-\binom{N-1}{f-1}.
```

Indeed the $M=S$ space contains one vector per copy of every spin at least $S$, and $M=S+1$ counts the larger spins. All angular momenta here are in units of $\hbar$.

## Construction and checks of the blocks

For vectors $(a,b),(-b,a)$ with $a^2+b^2=N$, identify the lattice with the image of $(x,y)\mapsto(ax-by,bx+ay)$ modulo $N$. The kernel is spanned by $(a,-b),(b,a)$, which gives the reflected torus for $N=10$ and the same torus for $N=8,16,18$. The generators are the two positive coordinate steps. The $N=18$ description is equivalently $(x,y)$ modulo $(3,3),(0,6)$.

Take creation operators in increasing site order. A hop from $j$ to a hole at $i$ has fermionic sign $(-1)^{|i-j|-1}$. A factor $(-1)^i$ on the configuration and a further minus sign on one hole sublattice turn the hopping entry into $-\eta_\sigma$. Exchange on an unlike occupied bond contributes $-1/2$ on the diagonal and $+1/2$ on the spin-flipped entry of $-P$. These real-space matrices are translation invariant. The one-hole translation action is free. Put the hole at the origin, and after a hop by $d$ move the electron at $d$ to the origin and translate the spins by $-d$. Fourier transformation in the hole position supplies the phase for $d$. Reversing the Fourier convention conjugates the matrix.

Label $k$ by integers so the phase is $\exp(2\pi i k\cdot d/N)$. The 18-site dual consists of pairs of multiples of three with equal parity. Representatives, star sizes and a reflection $R$ fixing $k$ are

| Representatives | Size of each star | $R$ |
|---|---:|---|
| $(6,0),(15,9)$ | 4 | $(x,-y)$ |
| $(3,3),(12,12)$ | 4 | $(y,x)$ |
| $(0,0),(9,9)$ | 1 | $(x,-y)$ |

Here the stars are the orbits under signed coordinate permutations. The two momenta in each row differ by $(9,9)$, negating all hopping entries. Both reflection signs are used. In the one-hole sector use inversion $I$ as well. It conjugates the Fourier phases. In a real spin basis of definite $I$ parity, multiply the odd basis vectors by $i$. The matrix is then real since inversion followed by conjugation fixes this new basis. Equivalently the same-parity entries use the cosine, while odd-row, even-column hopping entries use the sine with the sign in `Block::build`. For real phases the parities separate completely.

In either sector, an orbit under a symmetry group with a selected one-dimensional character contributes one vector if the character is trivial on its stabilizer, and none otherwise. The vector has entries equal to the character times the inverse square root of the orbit size. Project a row by using a representative, multiplying each entry into a destination orbit by its character there and by $`\sqrt{n_{\rm row}/n_{\rm dest}}`$. This follows by summing the identical contributions of the normalized bra. The parent uses translations and the reflection with the momentum character and reflection sign. With the hole use the two commuting involutions $I,R$ on spin masks. The sine part changes inversion parity, so the row rule applies between the two corresponding characters. The code checks total dimensions with all multiplicities.

For completeness, the spin change of basis is as follows.

1. Group the $N-1$ occupied sites into orbits of $I,R$. A singleton has spin $1/2$. A pair gives a triplet and a singlet. For four sites the permutations act regularly by the Klein group. In any ordering the three double transpositions are the three nonidentity actions. The fully up state generates spin 2. The three nontrivial character columns on single-down positions generate three spin-1 copies. The remaining two spin-0 tops have coefficients $(2,-1,-1)$ and $(0,1,-1)$ on the three complementary pair classes $(12,34),(13,24),(14,23)$. Each is killed by spin raising, as the sum over pairs through each site is zero. These orthogonal tops, successively lowered and normalized, give $5+9+2=16$ states. Each local multiplet has fixed $I,R$ signs.
2. Couple successive local spins. Represent twice-spins $a,b$ by symmetric powers in $(x,y)$ and $(u,v)$, with normalized monomials $\sqrt{\binom ap}x^{a-p}y^p$ and likewise for the second factor. Raising kills $(xv-yu)^t x^{a-t}u^{b-t}$ for $0\le t\le\min(a,b)$. These tops give all spins $(a+b-2t)/2$ by dimension counting. For the descendant $r$ steps below the top, substitute $x\mapsto x+\lambda y$, $u\mapsto u+\lambda v$ and take the coefficient of $\lambda^r$. At $p+q=r+t$ the unnormalized monomial coefficient is

```math
v_{pq}=\sum_{i=0}^t(-1)^i\binom ti\binom{a-t}{p-i}\binom{b-t}{q-t+i}.
```

   Thus the squared amplitudes are proportional to $v_{pq}^2p!(a-p)!q!(b-q)!$ and the signs are those of $v_{pq}$. These integer weights fit signed 128 bits because $a+b\le17$, $|v_{pq}|\le 2^{17}$ and there are at most five terms to normalize. Distinct paths are orthogonal by intermediate spin or distinct local multiplets.
3. Keep final tops of spin $S$. For each bit pattern all intermediate magnetic quantum numbers are fixed, so its coefficient is one product of real factors. Multiply the representative coefficient by the square root of its orbit size to get the normalized orbit coordinate. The resulting isometry $U$ allows independent projections of hopping and exchange. Column norms, symmetry and the count $d_f$ are checked.

At 18 sites, `dimensions` counts invariant masks by multiplying $1+x^\ell$ over permutation cycles of lengths $\ell$. Averaging fixed counts gives the trivial character dimension, which dominates every one-dimensional character dimension. For the spin-resolved reflection use the difference of the two adjacent fixed counts as the character trace. This gives maximum row count 6240 before spin projection for a given pair of signs, maximum projected order 3564 including both inversion signs, and maximum parent order 1404. Every eigenvalue is used.

## Numerical error certificate for 18 sites

These are residual-based numerical bounds under explicit binary64 assumptions. I do not claim the optional machine-validated enclosure of every rounding operation. The calculation assumes round-to-nearest elementary arithmetic and square roots, the usual dot-product error bounds for the BLAS products, and relative error below $10^{-12}$ for scalar exponential evaluation. The eigensolver itself need only pass the residual tests. Let $u=2^{-53}$ and $\gamma_k=ku/(1-ku)$. For a real product with inner dimension $k$ use entrywise error $\gamma_{k+1}|A||B|$, where bars here are entrywise magnitudes. For the complex check use $\gamma_{8k+16}|A||B|$. These bounds follow for ordinary dot products by expanding the rounded products and additions, using at most $k+1$ roundings along a real summand path and bounding real and imaginary cross terms separately in the complex case. They also cover conventional blocked summation with fused multiply-add. I assume the library kernels meet these bounds. Subnormal absolute errors below $10^{-300}$ per operation are negligible within the slack below. `audit_errors` checks the numerical budgets with rational arithmetic.

### Construction of the input matrix

Use Frobenius norms unless specified. The hole hopping norm as an operator is at most 4 by the four permutations. For exchange we need a bound on its Frobenius norm **in the spin space**. Let $D$ count unlike bonds on a 17-spin mask. Its diagonal entry in $E$ is $(16-D)/2$ and there are $D$ off-diagonal entries of magnitude $1/2$. Write $B(n,j)=\binom nj$, zero outside the usual range. The sums of $D,D^2$ over masks of weight $f$ are

```math
\begin{aligned}
t&=64B(15,f-1),\\
t_2&=t+2\left[90\big(B(14,f-1)+B(14,f-2)\big)+406\cdot4B(13,f-2)\right].
\end{aligned}
```

Indeed $13\binom42+4\binom32=90$ of the 496 edge pairs share a vertex. Their two outer spins must agree and oppose the central one. For disjoint edges there are four assignments with two down spins. Hence the trace of $E^2$ is $(256B(17,f)-31t+t_2)/4$. Subtracting the value at $f-1$ gives at most 46202 for a spin multiplicity space and bounds its restriction to either reflection parity. Thus for the exact isometry $U$ with at most 3564 columns,

```math
\lVert U\rVert_F<60,\qquad
\lVert EU\rVert_F+\lVert TU\rVert_F\le215+240=455.
```

Here $E,T$ on the left act on the orbit space, and their restrictions preserve the columns' span. The following details bound assembly error.

* Each nonzero entry of $U$ has relative error at most $100u$. It is a product of at most one normalized local coefficient and one coupling coefficient per orbit, and a square root of the orbit size. There are seven occupied-site orbits at 18 sites. Even allowing ten roundings per orbit covers the integer conversions, square roots, divisions and products. Zeros are exact. Thus the Frobenius error is at most $d_U=60\cdot100u$.
* For the sparse actions, a row has sum of absolute coefficients at most $8+32$ for exchange and at most 16 for hopping, allowing both input parities, a factor two for orbit sizes and no cancellation. Each true row of $U$ has norm at most one. There are at most 33 summands per column per action, and the phases use only exact halves, signs and $\sqrt{3/4}$. Including the input errors, $200u$ per absolute summand covers formation and accumulation. Over at most $2\cdot6240$ rows, the sum of the two Frobenius errors is at most $d_B=112\cdot56\cdot200u$.
* For the dense products, sum squares over parity subblocks, using $`\lVert |A||B|\rVert_F\le\lVert A\rVert_F\lVert B\rVert_F`$. Keeping one triangle and mirroring costs at most $\sqrt2$. With $J\le1$, the projected matrix error including the final linear combination is bounded by

```math
\sqrt2\left[(1+d_U)d_B+455d_U+\gamma_{6241}(60+d_U)(455+d_B)\right]
  +500\gamma_5 < 2.8\cdot10^{-8}.
```

The parent uses no dense projection. Its maximum orbit size is 36, giving row sum bound $9+18\cdot6=117$ for the unscaled exchange. At most 36 bond terms are accumulated. Allowing $\gamma_{110}$ on absolute summands gives $`\sqrt2\cdot38\cdot117\gamma_{110}<10^{-10}`$ after Hermitian completion.

### From residuals to eigenvalues

Write $H$ for the assembled Hermitian matrix, $D$ now for the real diagonal matrix of computed eigenvalues, and $V$ for the **rows** of eigenvectors returned in row-major interpretation. The code tests squared Frobenius residuals of $VH-DV$ and $V^\dagger V-I$ below $10^{-20}$ using independent matrix products. It also checks the squared norm of the unscaled parent matrix below $100n$ at block order $n$. The parent is diagonalized once and its eigenvalues multiplied by $J$. Use the following upper bounds for order, $\lVert H\rVert_F$, $\sqrt n$ and the product error coefficient.

| Sector | $n_{\max}$ | $h$ | $s$ | $p$ |
|---|---:|---:|---:|---|
| hole | 3564 | 456 | 60 | $\gamma_{3601}$ |
| parent | 1404 | 376 | 38 | $\gamma_{8\cdot1404+16}$ |

Take $\tau=1.1\cdot10^{-10}$ to allow for norm accumulation and final subtraction in the Gram test. There are fewer than $1.3\cdot10^7$ squared magnitudes per test. The sum of nonnegative terms incurs relative error below $10^{-8}$ even with the component squares. With $g=\lVert V^\dagger V-I\rVert_F$ we have $\lVert V\rVert_F^2\le n+sg$, hence

```math
g\le\frac{\tau+p n_{\max}}{1-sp}<10^{-8},\qquad
\lVert V\rVert_F\le s.
```

For $r=\lVert VH-DV\rVert_F$, bound $\lVert DV\rVert_F$ by $sh+r$. Allowing $\gamma_8$ for the diagonal product and subtraction gives

```math
r\le\frac{\tau+psh+\gamma_8(2+p)sh}{1-\gamma_8}.
```

To see why this bounds **all** levels even with degeneracies, write $V=LQ$ with $Q$ unitary and $L$ positive. Put $X=QHQ^\dagger-D$. Adding $(VH-DV)Q^\dagger$ to its adjoint cancels $LD-DL$ and gives $LX+XL$. In an eigenbasis of $L$ its entries are those of $X$ multiplied by sums of two singular values of $V$. Thus $\lVert X\rVert_F\le r/\sqrt{1-g}\le r/(1-g)$. By the Hermitian min-max principle this bounds every ordered eigenvalue error. Including matrix construction, the one-hole and parent errors are below $4.1\cdot10^{-8}$ and $2\cdot10^{-8}$, respectively.

For an energy error $e$, the Boltzmann weight ratio is between $\exp(-5e)$ and $\exp(5e)$. Allow an additional relative $10^{-10}$ for scaling, scalar exponentials, positive sums of at most 3564 terms and decimal serialization. The argument magnitudes are below 200 by the bond and hopping norms. Momentum aggregation in Python uses exact fractions. Consequently each archived sector sum $z_i$ has true value within $z_i(1\pm\epsilon)$, taking $\epsilon_1=2.2\cdot10^{-7}$ and $\epsilon_0=1.1\cdot10^{-7}$. The verifier uses $\exp(x)\le1/(1-x)$ for the upper factor and bounds the reciprocal error as well.

Including the spin multiplicities in $z_i$, let $a_i$ be the corresponding average of $M^2$ and $`C=\sum_i a_i z_i/\sum_i z_i`$. Subtracting $C$ times the perturbed denominator from the perturbed numerator gives the absolute error bound

```math
\frac{\epsilon}{1-\epsilon}\frac{\sum_i z_i|a_i-C|}{\sum_i z_i}.
```

The two sector errors add, with a separate allowance for rounding the reported values.

## Controlling the full interval from the grid

This step is independent of the diagonalization algorithm. It takes only the positive sector sums with their relative uncertainties. It gives rigorous implications of those input intervals, including at non-grid exchanges. Set $x=20J$ and include the six supplemental samples below $0.30$. For a comparison level $`0<c_0\le1/4`$ write

```math
U=(W_1-c_0 Z_1)/8^x,\quad Z=Z_1/8^x,\quad
V=W_0/16^x,\quad W=Z_0/16^x.
```

All four are positive. In particular the multiplet coefficients for $U$ are proportional to $S(S+1)/3-c_0\ge0$. The function of interest is $`F=U/Z-V/W=\Delta_{18}-c_0`$.

**Moment representation.** I use the [BMV theorem proved by H. R. Stahl](https://arxiv.org/abs/1107.4875). For Hermitian $A$ and positive semidefinite $B$, $\mathrm{Tr}\exp(A-tB)$ for $t\ge0$ is the Laplace transform of a positive measure on $`[0,\infty)`$. On each invariant sector use $A=-5T+5P$, $B=5P$, $t=1-J$. Including the shift factor $\exp(-5cJ)$ and the scale $b^{-x}$ for $b=8$ or 16, each trace becomes a positive moment $\int y^x\thinspace d\mu(y)$, with

```math
y=\exp((s-5c)/20)/b,\qquad s\ge0.
```

All factors independent of $x$ are absorbed into the measure. In particular $`y>1/256`$ since $`\exp(9/4)<16`$. The four functions are positive sums of these traces and log-convex by Hölder. No commutativity of $P,T$ is required.

**Bounding a fractional moment.** The grid supplies the moments $m_j$ of orders $j=0,\ldots,20$ for each of the four measures. For nonintegral dyadic $x$ choose an integer $i\ge0$ and a multiset of $k$ nodes with $i+k-1\le20$. Nodes come in double copies except for an optional single left endpoint $1/256$. Interpolate $y^{x-i}$ in the Hermite sense by a degree-at-most $k-1$ polynomial $p(y)$. For all $y\ge1/256$,

```math
y^x-y^ip(y)\quad\text{has weak sign}\quad
\mathrm{sign}\prod_{j=0}^{k-1}(x-i-j).
```

Indeed the usual interpolation remainder follows by subtracting a multiple of the monic node polynomial that also makes the error vanish at $y$, and applying Rolle's theorem $k$ times with multiplicities. The node polynomial is nonnegative on the support, and the remaining power of the intermediate positive argument in the derivative is positive. Integrating gives a one-sided bound using only $`\sum_j p_j m_{i+j}`$. Different node sets give the two sides. The code uses approximate orthogonal polynomials to suggest nodes, then verifies their multiplicities, the sign and the entire bound by rational interval arithmetic. Powers at the nodes use repeated outward integer square roots at scale $2^{128}$. Repeated first divided differences use the derivative. The final sum takes the adverse endpoint for every coefficient and every moment.

**Excluding extra zeros.** Put $A=UW$ and $B=ZV$. Both are positive and log-convex. The sign of $F$ is that of $A-B$. The checker subdivides each unit step into closed dyadic intervals $[l,r]$ of length $h$. It accepts only the following tests with strict inequalities after all uncertainty allowances.

* To prove $`A>B`$, check this at both endpoints and prove either $`A(l)^2>A(l-h)B(r)`$ or $`A(r)^2>A(r+h)B(l)`$, using only points in the domain. In the first case the secant of $\log A$ from $l-h$ to $l$ extends as a lower bound on $[l,r]$. At both ends it exceeds the chord of $\log B$, an upper bound there. The second test uses the secant to the right. Interchanging $A,B$ proves the opposite sign.
* If $`A(r+h)B(l-h)<A(r)B(l)`$, then $(\log A)'$ everywhere on $[l,r]$ is at most its right secant slope, strictly below the left secant slope for $\log B$, itself at most $(\log B)'$. Thus $\log(A/B)$ decreases with strictly negative derivative there.

For a strict upper bound on $\Delta_{18}$, the checker requires $`A<B`$ throughout, allowing a decreasing-ratio interval only when $`A(l)<B(l)`$. For a strict lower bound it requires $`A>B`$, allowing a decreasing-ratio interval only when $`A(r)>B(r)`$.

For the free-spin comparison $c_0=1/4$ on the extended interval, every zero must therefore have strictly negative derivative of $\log(A/B)$, even if it is a partition boundary. There can be at most one, since a second downward crossing would require a return from negative to nonnegative. More formally the zero set is compact, each zero is isolated and hence there are only finitely many, with consecutive downward crossings impossible. Opposite endpoint signs establish existence.

### Refinement using the two extra diagonalizations

For a sector trace $f$ before division by $8^x$ or $16^x$, the same moment representation makes it a positive mixture of $\exp(\lambda x)$ for real $\lambda$. Set $a=20(0.264680)$, $b=20(0.264714)$. On $[a,b]$,

```math
0\le f''(x)\le 0.55\left(\frac{f(5)}{(a-5)^2}+\frac{f(6)}{(6-b)^2}\right).
```

For $\lambda\ge0$ use the right sample and for $`\lambda<0`$ use the left sample, since $`t^2\exp(-t)\le4/\mathrm e^2<0.55`$ for $t\ge0$. The formula also justifies differentiation by domination on compact interior intervals. The chord through $a,b$ bounds $f$ from above. Subtracting the displayed upper bound times $(x-a)(b-x)/2$ from the chord bounds it from below. Take the appropriate adverse endpoints of the numerical trace intervals in each operation. Given resulting midpoints $p_i$ and radii $r_i$ for sector weights including degeneracies, the error of $`C=\sum a_i p_i/\sum p_i`$ is at most $`\sum |a_i-C|r_i/\sum(p_i-r_i)`$ by the same subtraction as before. This gives the narrower bracket in the results section.

## Independent integer checks and replay

The Python path also checks a subset of the spectral data directly in real space. Use the unshifted Hamiltonian and the integer matrix $B=-20H$ at the baseline exchanges $0.4$ and $0.5$. On 8 and 10 sites the bipartite 4-regular graphs are necessarily $K_{4,4}$ and $K_{5,5}$ minus a perfect matching. Label the two parts in pairs along the omitted matching, or arbitrarily on 8 sites. Simultaneous permutation of pairs preserves the Hamiltonian. Thus masks with the same multiset of ordered pair colours have equal diagonal moments, where a colour records up, down or vacant. For a representative initial configuration the subgroup permuting identical initial pairs fixes it. A vector started there is constant on the subgroup orbits, indexed by multisets of current colours within each initial class. Row sums into those orbits give the exact action. Since $B$ is symmetric, after $k$ actions the diagonal moments of orders $2k$ and $2k-1$ are the squared norm and the inner product with the preceding vector, weighted by orbit size.

Use the Taylor series for $\exp(B/4)$ through degree 212. The row norm of $B/4$ is at most 60 by the bond count and four possible hops. The absolute error per diagonal is at most $2\cdot60^{213}/213!$ by a geometric majorant. For 18 sites with zero or one minority spin use $B=-40H$ and divisor 8, through degree 160. At most four bonds are unlike, giving row norm at most 40 for $B/8$ and remainder at most $2\cdot40^{161}/161!$. Fix the initial hole by translation, and group the initial minority positions by the five point-group orbits. Subsequent powers act on the full position basis. For these unshifted traces the average diagonal of the exponential is at least one by scalar Jensen applied to the spectral decomposition, since $-H$ has nonnegative diagonal. The remainders are negligible at the $10^{-10}$ trace-ratio comparison threshold.

In both checks the Taylor numerator with common denominator $q^k k!$ updates by multiplying by $qk$ and adding the integer moment, with $q=4$ or 8. Ratios to the polarized sector cancel the scalar shift. At fixed $M$ the physical trace sums all spin multiplicities with $S\ge M$, counting each once. These checks do not use Clebsch–Gordan coefficients, Fourier blocks or floating-point spectral calculations.

Run `python3 -IS -W error verify_all.py` for the standard-library verification. It checks the independent integer traces, archived sector sums, dimensions, numerical budgets, all baseline comparisons, two negative controls, grid, bracket and continuum certificate. The archive contains sector sums. The default verification assumes that the large-block eigenvector residual tests passed during generation. Use `--recompute` to compile and run the enclosed C++17 spectral calculation, including all 18-site residual tests, and compare the regenerated sums to the archive. That path requires macOS 15 or later, clang++ and Accelerate. The program sets single-threaded BLAS explicitly. With `--json` the program emits input for the [pinned consistency checker](https://github.com/wjw12/openrsi-tj-curie-sizes/blob/6b5f6c4db0f3e17fc62750c62e404434a3df9abf/check.py). As that checker only tests the supplied numbers for consistency, the residual and interpolation tests are separate.
