# Fixed-energy intensity and translation estimates for rough random bands at the square-root scale

**Partial Result for PC-14871**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

Let $H$ be real symmetric on the $N$-cycle with independent centered upper triangle. Write $d$ for cycle distance and $S_{ij}=\mathbb E H_{ij}^2$. Assume

$$
 \sum_j S_{ij}=1,\qquad
 \frac{c}{W}{\bf1}_{d(i,j)\le W}\le S_{ij}
 \le \frac{C}{W}{\bf1}_{d(i,j)\le W},\qquad W=N^{1/2+o(1)}.
 \tag{1}
$$

The nonzero entries divided by their standard deviations are uniformly subgaussian. In particular the diagonal obeys the lower bound. No density, symmetry of the individual distributions about zero, or homogeneity of the profile is assumed. This includes the entire bandwidth range of the question, and allows approach to the square-root scale from below as well.

Fix $E$ in a compact subset of $(-2,2)$, put $\rho=\sqrt{4-E^2}/(2\pi)$, $X=N\rho(H-EI)$, and let $x_j$ be its eigenvalues, with multiplicity. Write $\mathcal D$ for conditional expectation over **only the diagonal**, holding all off-diagonal entries fixed. Write $Y=O_\prec(B)$ if for all $\epsilon,D>0$, $\mathbb P(|Y|>N^\epsilon B)\le N^{-D}$ for sufficiently large $N$. Constants may depend on fixed parameters. All estimates below are uniform for deterministic choices of the stated parameters, including deterministic unit vectors. We do not take a supremum over directions chosen after seeing the matrix.

**Theorem 1 (intensity).** For any fixed $\gamma<1/4$, $0\le\gamma$, $N^{-\gamma}\le s\le1$, and $h\in C_c^\infty(\mathbb R)$, write $h_s(t)=s^{-1}h(t/s)$. Then

$$
 \mathcal D\operatorname{Tr}h_s(X)=\int h+O_\prec(N^{-1/8}),
 \qquad
 \mathcal D N\,u^* h_s(X)v=(u^*v)\int h+O_\prec(N^{-1/16}).
 \tag{2}
$$

Taking ordinary expectations preserves these estimates with an arbitrarily small fixed power loss. In particular, at $s=1$ this proves the full $k=1$ assertion of the card. The GOE bulk process in these coordinates has intensity one. The theorem also counts levels on scales down to $N^{-5/4+\delta}$ in energy for any fixed small $\delta>0$ in the sense of normalized smooth tests.

**Theorem 2 (all fixed orders).** For $k\ge1$, set

$$
 T(F)=\mathcal D\sum_{j_1,\ldots,j_k}^{\ne}
 F(x_{j_1},\ldots,x_{j_k}),\qquad F_b(x)=F(x-b{\bf1}).
$$

The sum runs over ordered distinct indices, including when eigenvalues coincide. For $F\in C_c^\infty(\mathbb R^k)$, any fixed integer $p\ge0$ and $|b|\le N^{1/3}$,

$$
 \frac{d^p}{db^p}T(F_b)=O_\prec(N^{-p/4}).
 \tag{3}
$$

In particular, for $0<\theta<1/4$, and any smooth compactly supported probability density $w$,

$$
 T(F)=\int w_{N^\theta}(b)T(F_b)\,db+O_\prec(N^{-1/4+\theta}).
 \tag{4}
$$

Thus for each such $\theta$ the **ordinary** fixed-energy question is equivalent to its common-energy average at width $N^{-1+\theta}/\rho$ with the same unfolding. No energy averaging hypothesis enters (2).

There is a finer statement. Put $y=(x_2-x_1,\ldots,x_k-x_1)$ and $T_g(h)=T(h(x_1)g(y))$ for fixed smooth compactly supported $g$ (a constant at $k=1$). Then

$$
 T_g(h_s)=\left(\int h\right)T_g(w)+O_\prec(N^{-1/4}),\qquad
 N^{-\gamma}\le s\le1,\quad 0\le\gamma<1/4 .
 \tag{5}
$$

For arbitrary $F$, set $g_F(y)=\int F(t,t+y_1,\ldots,t+y_{k-1})\,dt$. Then $T(F)=T_{g_F}(w)+O_\prec(N^{-1/4})$. In particular the GOE answer holds for every test with $g_F=0$, since the GOE bulk factorial measures are invariant under simultaneous translations. Indeed one may integrate the derivative of a compactly supported primitive in the translation direction against any such invariant measure.

**Corollary 3 (one fine coordinate and mesoscopic separations).** For $k\ge2$, $0<\tau<1/2$, $B=N^\tau$ and $s,h,g$ as in (5),

$$
 T\big(h_s(x_1) B^{1-k} g(y/B)\big)
 =\left(\int h\right)\left(\int g\right)
   +O_\prec\big(N^{-\min(1/8,\tau/2)}\big).
$$

Thus the separations can be tested jointly down to any fixed positive power of $N$ spacings while the first coordinate remains at or below one spacing.

The main term also agrees with the GOE bulk answer for these varying tests. To fix conventions, use the GOE matrix sine kernel in [arXiv:0905.4932, (1.5)–(1.6)](https://arxiv.org/pdf/0905.4932#page=2). Its diagonal blocks are identity matrices, and it depends only on differences, giving the intensity and translation properties used above. Each entry of an off-diagonal block at separation $r$ is $O((1+|r|)^{-1})$, by differentiation of $\sin(\pi r)/(\pi r)$ or integration of its tail by parts, using the Dirichlet integral. For fixed $k$ the determinant therefore differs from one by at most $C_k\sum_{i<j}(1+|x_i-x_j|)^{-1}$, by expansion about the identity. The same bound holds for its nonnegative square root. Integrating with the absolute mixed-scale test costs $O(B^{-1}\log(2+B))$ in error, by integrating in one rescaled separation for each pair.

**Scope.** Translation symmetry alone cannot distinguish GOE from Poisson. What remains is to identify $\mathbb E T_g(w)$ for general gap tests $g$ at $k\ge2$ with separations of order one. We do not assert convergence of those quantities or uniform integrability of powers of microscopic counts from a subpower bound.

### Inputs and relation to earlier work

The random-band input is [The Zigzag Strategy for Random Band Matrices, v1](https://arxiv.org/abs/2506.06441v1), abbreviated Z below. We use Theorem 3.3, (3.17), **only on smaller rings satisfying (2.1) there with a fixed positive exponent**. Z, Remark 2.10, describes dependence of the hierarchy length on that exponent in the real case. Sending it to zero inside that theorem would not justify our conclusions.

For context, [Poisson statistics of one-dimensional random band matrices](https://arxiv.org/abs/2609.23389v1), §§2.1–2.3 and §4(iii), uses smaller volumes and Gaussian smoothing in the real block model. [Quantum unique ergodicity and the critical crossover for 1-d Gaussian band matrices](https://arxiv.org/abs/2611.15085v1), §3, in particular Theorem 3.4 and Proposition 3.5, uses short rings and an independent Gaussian scalar shift for the complex Gaussian block model. We use the short-volume idea. The arguments below supply a profile estimate for arbitrary elliptic bands, a closure preserving a given interior, and a high-order differentiation estimate over independent, possibly atomic diagonals. The latter replaces a density argument and yields the conditional results. The deterministic verification of Z's profile hypotheses is in the appendix.

## 2. A mesoscopic input on the original ring

Write $G(z)=(H-zI)^{-1}$ and $m(z)=\int\rho_{\rm sc}(t)(t-z)^{-1}\,dt$. For fixed $0<\delta<1/2$, real $e$ in a compact bulk interval and $N^{-1+\delta}\le\eta\le1$, we claim

$$
 |u^*(G-mI)v|=O_\prec((W\sqrt\eta)^{-1/2}),\qquad
 |N^{-1}\operatorname{Tr}(G-mI)|=O_\prec((W\sqrt\eta)^{-1}),
 \tag{6}
$$

at $z=e+i\eta$. The conjugate version follows by taking adjoints. We give the transfer, including why the arbitrary variance profile is allowed.

Let $n=\lfloor N^{1-\delta/4}\rfloor$ and $M=2n$. Given an interval $I$ of $n$ sites, place $I$ and a **reflected copy** in order around an $M$-cycle. Keep the original variance submatrix on $I$ and its reflection on the copy. At each seam, let $d_i$ be the row deficit of site $i$ on the original side within $W$ sites of the seam. All its missing mass is at that end. Join $i$ to the reflected copy of $j$ from the same end with symmetric variance $d_i d_j/\sum_l d_l$, with the sum restricted to that end. Indeed $0\le d_i\le1$, $d_i\gtrsim1$ within the first $\lfloor W/2\rfloor$ sites and $\sum_l d_l\asymp W$. This repairs both sets of rows and gives lower and upper bounds of the form (A1) below with core radius $W/2$ and range $2W$. The new matrix $K$ keeps $H_{II}$ exactly and uses fresh independent real centered entries, e.g. Gaussian with the prescribed variances, everywhere else up to symmetry. Only variances are reflected.

For large $N$, $W^2\ge M^{1+\delta/16}$ and $\eta\ge M^{-1+\delta/32}$. The compact bulk condition implies Z (2.9) for suitable constants. By the appendix and Z (3.17), with $\ell=W/\sqrt\eta\le M N^{-\delta/4+o(1)}$, the short-ring bound for deterministic unit vectors $a,b$ is

$$
 |a^*(G_K-mI)b|=O_\prec\left(
 \left[\sum_{i,j}|a_i|^2 |b_j|^2
 \frac{(1+d_M(i,j)/\ell)^{-D}}{\ell\eta}\right]^{1/2}\right)
 \tag{7}
$$

for any fixed even $D\ge6$. Powers in the definition of domination can be converted between $M$ and $N$ since they are polynomially comparable. In particular entries from the middle half of $I$ to its two end strips of width $W$ are smaller than any required polynomial power with overwhelming probability, by choosing $D$ sufficiently large.

Write $P$ for restriction from the original ring to $I$ followed by zero extension to the copy. The restricted resolvent identity reads

$$
 PG_H=G_K P+G_K(KP-PH)G_H.
$$

The nonzero rows of $KP-PH$ lie in the end strips of $I$ **and the adjacent strips of the copy**. All are at distance $\gtrsim M$ from the middle half, so (7) applies to each. Since $\|G_H\|\le1/\eta$ and the two matrix norms are polynomially bounded with overwhelming probability by the entry tails, the error restricted to middle-half rows is $O_\prec(N^{-A})$ in norm for every fixed $A$.

To avoid a loss for general vectors, partition the original ring into consecutive chunks of lengths between $n/8$ and $n/4$ up to rounding. Center one interval of length $n$ on each chunk $B$. For the output restricted to $B$, (7) bounds the main bilinear error by $O_\prec((W\sqrt\eta)^{-1/2})\|u_B\|\|v_I\|$, using the unit normalizations when nonzero. Sum by Cauchy–Schwarz and bounded overlap of $I$.

For the trace use the second bound of Z (3.17) on $K$ with diagonal observable $A_B={\bf1}_B/|B|$ (the normalized coordinate projection). Its norm in Z (3.8) is at most $M/|B|=O(1)$, by taking every majorizing coefficient equal to $1/|B|$ and using column sums one. The normalized trace error on each chunk is thus $O_\prec(1/(\ell\eta))$, plus the negligible restriction error. Average with weights $|B|/N$. Polynomially many events can be intersected by increasing the probability exponent. This proves (6). A polynomial net and $\|G'(z)\|\le|\Im z|^{-2}$ give simultaneous control of the spectral parameters in the indicated domain for any polynomial list of deterministic vector pairs.

## 3. Derivatives with respect to diagonal entries

We use a class of unconditioned observables $A(H)$. At unit scale these are the sums in $T(F_b)$ before applying $\mathcal D$, and $N u^*h(X-bI)v$. At $0<s\le1$ use $h_s$ in the matrix element or $h_s(x_1-b)g(y)$ in the sum. All tests can vary over fixed bounded smooth families with common compact support before scaling.

For any fixed $r\ge0$ and indices $i_1,\ldots,i_r$ (repetitions allowed), let $\partial_i$ denote differentiation in the actual matrix entry $H_{ii}$. We have

$$
 |\partial_{i_1}\cdots\partial_{i_r}A|
   =O_\prec(s^{-1-r}).
 \tag{8}
$$

This remains true simultaneously if any fixed bounded number of diagonal entries are multiplied by arbitrary factors in $[0,1]$. It also holds in any fixed finite $L^q$ norm with $N^\epsilon$ loss. Here and below $s\ge N^{-1/4}$ suffices.

**Proof.** Take $\eta_0=N^{-1+\delta}$ with $\delta>0$ arbitrarily small. At this height, (6) gives bounded resolvent elements between any of the directions $u,v,e_1,\ldots,e_N$ with overwhelming probability. To see stability under the modifications, write the perturbation as $U B U^*$ with $U$ a bounded number of coordinate columns and $B$ diagonal with norm $O_\prec(W^{-1/2})$. The correction is
$-G U(I+B U^*G U)^{-1} B U^*G$. The middle inverse has bounded norm by a Neumann series. This argument uses a simultaneous event for the original resolvent and entries, so the factors can be chosen adaptively.

For $z=E+(b+t+iy)/(N\rho)$ with $t$ bounded and $0<|y|\le2$, the modified or original resolvent $R$ satisfies on that event

$$
 |a^*R(z)c|\lesssim N^\delta/|y|,\qquad
 \|R(z)a\|^2\lesssim N^{1+\delta}/|y|^2 .
 \tag{9}
$$

Indeed at the same real part and height $\eta_0$ the squared norm is bounded by $C/\eta_0$ by the spectral theorem. The norm grows by at most $\eta_0/|\Im z|$ on lowering the height. The first estimate follows by the resolvent identity between the two heights and Cauchy–Schwarz. The lower half-plane follows likewise. All heights and centers used here lie over a compact bulk interval, allowing also $|b|\le 2N^{1/3}$.

For clarity we spell out the smooth calculus used here. For a smooth test $f$ of amplitude $B_0$ on an interval of length $O(l)$, $l\le1$, with derivatives bounded by $C_jB_0 l^{-j}$, use

$$
 \widetilde f(t+iy)=\chi(y/l)\sum_{j=0}^{J}f^{(j)}(t)(iy)^j/j!,
 \qquad |\bar\partial\widetilde f|\le C_J B_0 l^{-1}(|y|/l)^J
$$

where $\chi$ equals one near zero and vanishes for $|y|\ge2l$ in the scaled expression. The scalar Cauchy–Green formula integrated against the spectral resolution gives $f(X-bI)=\pi^{-1}\int\bar\partial\widetilde f(t+iy)R(z)\,dt\,dy/(N\rho)$. Take $J>r+2$. Differentiating $R$ inserts $-R e_i e_i^*R$ and gives a sum over the $r!$ orders. For the $N$-weighted matrix element the integrand after the prefactor, excluding $\bar\partial\widetilde f$, is bounded by $C_r N^{(r+1)\delta}|y|^{-r-1}$. For the trace and $r\ge1$ it contains $r-1$ coordinate resolvent entries and one entry of $R^2$ divided by $N\rho$, with the latter bounded by $C N^\delta/|y|^2$ by (9). Integration gives $C N^{(r+1)\delta} B_0 l^{-r}$ in both cases. For an undifferentiated trace use the bound $C N^\delta$ on the number of levels in any bounded unfolded interval under consideration. This follows from $\eta_0 \Im\operatorname{Tr}R(e+i\eta_0)$ up to a constant at the center $e$ of that interval.

For sums over distinct indices use inclusion-exclusion over partitions of the $k$ slots, equating indices within each block and summing freely over the blocks. A product test then becomes a product of traces. For a general fixed smooth test use Fourier inversion with one fixed compact cutoff per coordinate equal to one on its support. For $h_s(x_1-b)g(y)$ Fourier invert only $g$, inserting fixed compact cutoffs in $x_j-b$ enclosing the support of the whole product. This leaves just one factor at scale $s$ after any identifications. The costs from differentiating oscillations are polynomial in the frequencies and integrable by rapid decay. The product rule, followed by taking $\delta$ arbitrarily small, gives (8). Off the high-probability event all these bounds have deterministic polynomial substitutes by $\|R(z)\|\le N\rho/|y|$ and the same calculus. They justify differentiation under expectations and the asserted norm estimates. This proves (8).

## 4. High derivatives under a common shift

The useful cancellation here is over distinct **diagonal coordinates**, without any integration against a density. Put $D_0=N^{-1}\sum_i\partial_i$. We prove for each fixed $p$ that

$$
 \mathcal D D_0^p A
 = O_\prec\big(N^{-p/4}s^{-1-2p}\big).
 \tag{10}
$$

Indeed expand the power as a sum over assignments of indices to $p$ positions and group by the partition induced by equality of indices. A coordinate used just once is called a singleton. With $d_i=H_{ii}$ and $v_i=\mathbb E d_i^2$, for a function $f$ of that variable one has the exact formula

$$
 \mathbb E_i f'(d_i)=\mathbb E_i\left[
 \frac{d_i}{v_i}f(d_i)+
 \int_0^1\left(d_i-\frac{d_i^3}{v_i}(1-t)\right) f''(td_i)\,dt\right].
 \tag{11}
$$

Expand $f(d_i)$ to first order with integral remainder, and $f'(d_i)$ to zeroth order. The constant and linear terms cancel by centering and the variance identity. Independence permits (11) in each singleton, commuting operations on distinct variables.

Fix one term in this expansion with $a$ singletons using the first term in (11), $b'$ using the integral, and $m'$ other distinct coordinates of multiplicities $r_j\ge2$. Thus $p=a+b'+\sum_{j=1}^{m'}r_j$. Fix for now the labels of the latter two groups. Sum the $a$ remaining labels **inside** $\mathcal D$. Their dependence outside the common differentiated observable is exactly the polynomial

$$
 P=\sum_{i_1,\ldots,i_a}^{\ne,\ {\rm available}}
       \prod_{\nu=1}^a d_{i_\nu}/v_{i_\nu},
$$

where available excludes the already fixed labels. For every fixed finite $q\ge1$, $\|P\|_q\le C_{p,q}(NW)^{a/2}$. In the $2j$-th moment, $2j\ge q$, no label may occur just once, leaving at most $ja$ free labels. Hölder bounds each surviving term by $C W^{ja}$. The common observable can still depend on all the $d_i$. No independence from $P$ is needed.

Each integral coefficient in (11) has any fixed norm $O(W^{-1/2})$. By conditional Jensen, Hölder, (8), and summation over the fixed labels, the $L^q$ norm of the whole contribution is at most

$$
 C_\epsilon N^\epsilon s^{-1-2p}
 N^{-p} N^{b'+m'}(NW)^{a/2} W^{-b'/2}
 =
 C_\epsilon N^\epsilon s^{-1-2p}
 (W/N)^{a/2}W^{-b'/2}\prod_j N^{1-r_j}.
 \tag{12}
$$

There are at most $2b'+\sum_j r_j\le2p$ derivatives remaining. By (1) the last factors cost $N^{-p/4+o(1)}$ or less since $1-r_j\le-r_j/4$. Arbitrarily large fixed $q$ give (10) by Markov's inequality. The case $p=0$ follows directly from (8).

Translating every coordinate by $-b$ is the same as adding $-bI/(N\rho)$ to $H$. Thus differentiation with respect to $b$ acts by $-D_0/\rho$. This proves (3) and, more generally,

$$
 \frac{d^p}{db^p}T_g(h_s(\cdot-b))
   =O_\prec(N^{-p/4}s^{-1-2p}).
 \tag{13}
$$

The analogous estimate holds for the conditional $N$-weighted matrix element. These estimates hold in every fixed finite norm with $N^\epsilon$ loss, so integrating in deterministic parameters below is justified by Minkowski's inequality. All high-probability claims after integration follow by Markov's inequality. Integrating (3) once gives (4). Also, in the coordinates $(t,y)$ the function $F(t,t+y)-w(t)g_F(y)$ has a smooth compactly supported primitive in $t$, obtained by integrating from $-\infty$. Apply (3) with $p=1$ to this primitive in the original coordinates to obtain the last assertion of Theorem 2.

## 5. From shifts to small windows

Let $\mathcal T$ denote $T_g$ or the conditional functional $h\mapsto\mathcal D N u^* h(X)v$. Fix $0<\theta<1/4$, put $L=N^\theta$, and take $A_0>0$ arbitrary. There is a fixed signed $\phi\in C_c^\infty$ with integral one such that

$$
 \mathcal T(h_s)=\mathcal T(h_s*\phi_L)+O_\prec(N^{-A_0})
 \quad (N^{-\gamma}\le s\le1).
 \tag{14}
$$

For a large integer $p$ choose $\phi$ with moments of orders $1$ through $p-1$ zero. For example, combine $p$ distinct positive dilations of a unit-mass bump with weights interpolating evaluation at zero on polynomials of degree below $p$. First convolve $h_s$ with $\phi_s$. Taylor's theorem in the shift with (13) bounds the difference by $O_\prec(N^{-p/4}s^{-1-p})$. Next compare $h_s*\phi_l$ and $h_s*\phi_{l'}$ for $l\le l'\le 2l$ by convolving each with the other's kernel and comparing to that same double convolution. For $s\le l\le1$, (13) applied to the kernel being translated, integrated against $h_s$ of bounded $L^1$ norm, again bounds this difference by $O_\prec(N^{-p/4}l^{-1-p})$ when $l'\le1$. For $l,l'\ge1$ the bound is $O_\prec(N^{-p/4}l^p)$, since every large kernel splits by a smooth unit partition of unity into $O(l)$ translates of bounded smooth unit tests with coefficients $1/l$. The shifts stay within the range of (3). Take successive factors of at most two, with a stop at 1. The worst exponents before logarithms are

$$
 -p(1/4-\gamma)+\gamma,\qquad -p(1/4-\theta).
$$

Both can be made less than $-A_0-1$. This proves (14). Stopping at 1 and integrating the first derivative estimate of (3) against $h_s$ shows that $\mathcal T(h_s)=(\int h)\mathcal T(\phi)+O_\prec(N^{-1/4})$. Replacing $\phi$ by $w$ costs the same by the compact primitive argument. This proves (5).

It remains to evaluate (14) at $k=1$. For this next estimate allow any fixed $0<\theta<1/2$, $L=N^\theta$. Here is the smooth mesoscopic consequence of (6), uniformly for $f$ in a bounded smooth family with fixed compact support:

$$
 \frac N L u^* f(X/L)v=(u^*v)\int f+O_\prec(N^{-\theta/4}),\qquad
 \frac 1L\operatorname{Tr} f(X/L)=\int f+O_\prec(N^{-\theta/2}).
 \tag{15}
$$

In the calculus of §3 use $l=1$ and $z=E+L(t+iy)/(N\rho)$. The prefactor after rescaling is $1/\rho$ inside the Cauchy–Green integral with measure $dt\,dy/\pi$, using the normalized trace for the second formula. For $N^{-\theta/2}\le |y|\le2$, (6) bounds the resolvent difference from $mI$ by $O_\prec(N^{-\theta/4}|y|^{-1/4})$ in a matrix element and $O_\prec(N^{-\theta/2}|y|^{-1/2})$ in normalized trace, using e.g. $\delta=\theta/3$. The results are integrable with the extension bound. For smaller $|y|$ use $C N/(L|y|)$ and take the extension order $J$ so large that $1-\theta-J\theta/2<-\theta/2$. The deterministic semicircle term for a matrix element equals

$$
 (u^*v)\int f(t)\,\rho_{\rm sc}(E+Lt/(N\rho))\,dt/\rho,
$$

with $u^*v$ replaced by one for normalized trace. Replacing the density ratio by one costs $O(L/N)$. This proves (15). The proof uses a common event for all tests with bounded support and bounded derivatives up to $J+1$, with a linear dependence of the error bound on that finite smooth norm. Since the left sides are polynomially bounded, conditional expectation preserves the domination estimates by high moments.

Apply (15) with $f(t)=\int h_s(a)\phi(t-a/L)\,da$, for which $f_L=h_s*\phi_L$ and $\int f=\int h$. This family is bounded with common compact support. By (14) the errors in (2) are $O_\prec(N^{-\theta/2})$ for the trace and $O_\prec(N^{-\theta/4})$ for matrix elements for every fixed $0<\theta<1/4$. For each required probability tolerance in the definition of $\prec$, take $\theta$ sufficiently close to $1/4$ and absorb the difference in that tolerance. This yields (2), including the stated rates. Only fixed positive exponents have been used in (6) for each such tolerance.

For example (2) implies, by smooth upper and lower approximation, $\mathbb E\,\#\{j:x_j\in sI\}=s(|I|+o(1))$ for every fixed bounded interval $I$ of positive length, regardless of endpoint conventions. Smooth majorants of arbitrarily small integral give $o(s)$ for a specified point in these scaled coordinates. This argument requires no finite-size simplicity.

### Proof of Corollary 3

For a fixed anchor $a=x_{j_1}$ in the bounded support of $h_s$, first sum over the remaining $k-1$ labels without exclusions, dividing by $B^{k-1}$. This gives $\int g+O_\prec(B^{-1/2})$ simultaneously for all such $a$. Indeed apply (15) at $L=B$ to each factor of a product test translated by $a/B$ in the scaled variables. Fourier inversion of $g$ with compact coordinate cutoffs reduces to such products. The finite derivative cost is polynomial in frequency and integrable against $|\widehat g|$. By (15) applied to a smooth majorant, the total number of available levels in the support window of width $O(B)$ is $O(B)$ with overwhelming probability. Each equality of two labels, including equality with the anchor, therefore costs $O(B^{-1})$ after normalization. These bounds hold on a common event with any desired fixed power loss in the first error.

Multiply by $h_s(a)$, sum over anchors and apply $\mathcal D$. The absolute anchor weight after conditioning is $O_\prec(1)$ by (2) with a smooth majorant of $|h|$ scaled in the same way. For precision, restrict first to the common event with error at most $N^\epsilon B^{-1/2}$. Its complement contributes less than any prescribed inverse power with overwhelming probability after conditioning, by the deterministic polynomial bound, an arbitrarily high probability exponent and Markov's inequality. Now (2) on the signed anchor weight and arbitrary $\epsilon>0$ give the claimed result.

## Appendix A. Deterministic admissibility for a rough one-dimensional band

Here $M$ is the ring size and $W\to\infty$, $M/W\to\infty$. Suppose $S$ is real symmetric stochastic, nonnegative, and for some fixed $a,A,c,C>0$,

$$
 \frac cW{\bf1}_{d_M(i,j)\le aW}\le S_{ij}
 \le\frac CW{\bf1}_{d_M(i,j)\le AW}.
 \tag{A1}
$$

We verify Z, Definitions 2.4 and 2.5, in the range used in §2. In particular $W^2\ge M^{1+\zeta_0}$ for a fixed $\zeta_0>0$, and the parameters belong to Z (2.9) with fixed constants. Let $\eta=\min_i|\Im z_i|$ and $\ell=\min(M,W/\sqrt\eta)$. For every fixed even $D\ge6$ use

$$
 U_\eta(i,j)=\frac1{\ell\eta}(1+d_M(i,j)/\ell)^{-D}.
 \tag{A2}
$$

Write $K_q=qS(I-qS)^{-1}$. For $z_1,z_2$ in the same half-plane, Z's $\Theta$ uses $q=m(z_1)\overline{m(z_2)}$ and $\Xi$ uses $q=m(z_1)m(z_2)$. The functions to be bounded are the kernels of $K_q$, without an identity term. We prove the required bounds rather than presuming regularity of $S$.

### A.1. Block differences and a local inverse

Partition the ring into $B\asymp M/W$ consecutive blocks $I_j$ of sizes comparable to $W$ and at most $aW/3$, using sizes differing by at most one. Write $\operatorname{dist}$ for block-cycle distance. Edges span a bounded number $J_0$ of blocks. For a vector $u$ write $u_i=b_j+r_i$ on $I_j$, with $b_j$ the average and $\sum_{i\in I_j}r_i=0$. Define

$$
 (\mathcal B u)_j=(p_j,r|_{I_j}),\qquad p_j=\sqrt W(b_{j+1}-b_j).
$$

Use the orthogonal direct sum of one scalar and the mean-zero site space in each block, with ordinary Euclidean norms. There is a matrix $T$ on this **whole** sum, of bounded block range, such that for $\mathcal L=I-S$,

$$
 \mathcal L=\mathcal B^*T\mathcal B,\qquad c_1 I\le T\le C_1 I.
 \tag{A3}
$$

Indeed in $\frac12\sum_{i,l} S_{il}|u_l-u_i|^2$ replace a difference from block $j$ to block $k$ by $r_l-r_i$ plus the signed sum of $p/\sqrt W$ along the short block path from $j$ to $k$. For a within-block edge use an empty path. This defines a quadratic form even for arbitrary $p$ not summing to zero. The upper bound follows by bounded path lengths, row sums one and $O(W)$ total weight through any block cut. For the lower bound use every adjacent block pair. With $n_j=|I_j|$ the sum of squared differences there before weighting is

$$
 n_{j+1}\|r_{I_j}\|^2+n_j\|r_{I_{j+1}}\|^2+
 n_jn_{j+1}|p_j|^2/W.
$$

All these weights are at least $c/W$. This proves (A3) by polarization. Consequently

$$
 \|(T^{-1})_{jk}\|\le C e^{-c\operatorname{dist}(j,k)} .
 \tag{A4}
$$

In fact the series $C_1^{-1}\sum_{m\ge0}(I-T/C_1)^m$ has geometric norm decay and its first terms vanish between sufficiently distant blocks. Also $I+S\ge c_2 I$ by retaining within-block pairs in $\frac12\sum S_{il}|u_i+u_l|^2$. In particular the spectrum of $S$ stays uniformly away from $-1$.

For $1\le R\le B$ let $\|u\|_R^2=\langle u,\mathcal L u\rangle+R^{-2}\|u\|^2$. The following elementary bounds will be useful:

$$
 \max_j |b_j|\le C\sqrt{R/W}\,\|u\|_R,\qquad
 \max_i |(Su)_i|\le C\sqrt{R/W}\,\|u\|_R .
 \tag{A5}
$$

Average over $\lfloor R\rfloor$ consecutive blocks starting at $j$. The average of their means is bounded in modulus by $C\|u\|/\sqrt{WR}$, and variation by $C\sqrt{R/W}\|p\|$. For the second bound use $\|S_{i\cdot}\|_2\le C/\sqrt W$ on the residual vector. If $\sum_i u_i=0$, the same bounds hold at $R=B$ using just $\langle u,\mathcal L u\rangle^{1/2}$, since the weighted average of all means is then zero.

### A.2. Resolvent estimates with a complex parameter

On Z's domain $|m|$ is bounded below by a positive constant, $|m|<1$, and $1-|q|\gtrsim\eta$ by the semicircle equation. The same-half-plane product for $\Xi$ stays away from $1$ since each phase is bounded away from both real directions. Set $\alpha=q^{-1}-1$. For a column $u=K_q e_x$,

$$
 (\mathcal L+\alpha)u=S e_x,\qquad u=qS(e_x+u).
 \tag{A6}
$$

If $|\alpha|\ge c_0$ for a fixed small $c_0>0$, the inverse of $\mathcal L+\alpha$ has uniformly bounded norm. Indeed $|1-q\lambda|$ stays positive uniformly for $\lambda\in[-1+c_2,1]$ by compactness. Conjugating by block weights $\exp(\tau\,\operatorname{dist}(j,j_x))$, $j_x$ the block of $x$, changes the matrix by $O(\tau)$ in norm by bounded range and the row and column sums of $S$. Thus the inverse stays bounded after conjugation for small fixed $\tau>0$. As $S e_x$ has norm $O(W^{-1/2})$ and bounded block support, the second equation of (A6) gives

$$
 |u_i|\le C W^{-1}e^{-c\operatorname{dist}(j_i,j_x)} .
 \tag{A7}
$$

This includes $\Xi$.

For the remaining case put $R=|\alpha|^{-1/2}$. Since $|1+\alpha|\ge1$, $\Re\alpha\ge-|\alpha|^2/2$. Rotating the form of $\mathcal L+\alpha$ by $e^{-i\arg(\alpha)/2}$ therefore gives real part at least $c\|u\|_R^2$ for $c_0$ small. On removing the constant component let $u^\perp=u-M^{-1}\sum_i u_i\,{\bf1}$. Test its equation against $u^\perp$. By the mean-zero version of (A5),

$$
 \langle u^\perp,\mathcal L u^\perp\rangle^{1/2}
 \le C\sqrt{B/W},\qquad \|u^\perp\|_\infty\le C B/W,
 \tag{A8}
$$

where the last step uses $u^\perp=qS(u^\perp+e_x-M^{-1}{\bf1})$. This also holds for (A7) by subtraction of the average. It is Z (2.27), since $B/W\asymp M/W^2$. The mean of $u$ is $1/(M\alpha)$.

We now prove spatial decay and the difference bound. The following argument applies for $1\le R\le C_* B$ with any fixed $C_*$, using (A5) with $\min(R,B)$ and a constant depending on $C_*$. Let $\omega_i=\exp(\tau\operatorname{dist}(j_i,j_x)/R)$ and $w=\omega u$. Then

$$
 \|w\|_R\le C\sqrt{R/W},\qquad
 |u_i|\le C (R/W)\omega_i^{-1}.
 \tag{A9}
$$

To check the first assertion, the change of the form tested on $w$ upon conjugating $\mathcal L$ by $\omega$ has modulus at most

$$
 C(\tau/R)\|w\|\,\langle w,\mathcal L w\rangle^{1/2}
   + C(\tau/R)^2\|w\|^2.
$$

Indeed expand $\omega_i/\omega_l$ in its log difference, bounded by $C\tau/R$ on edges. The linear term is antisymmetric in $i,l$, so the paired product uses $\overline w_i w_l-\overline w_l w_i$, bounded by $2|w_i||w_l-w_i|$. Apply Cauchy–Schwarz and the row sums. The quadratic remainder uses the same row sums. Absorb this perturbation by rotated coercivity. The forcing paired with $w$ is bounded by $C\sqrt{R/W}\|w\|_R$ by the proof of (A5), since the weights are bounded on its support. This gives the first bound. For the second use (A6) with the neighboring weight ratios bounded, applying the mean and residual bounds of (A5) to $w$ with absolute values inside the row sum.

### A.3. Spatial regularity without a smooth profile

An energy bound alone would lose a square root in the displacement. Write $(F_j,G_j)_j=T\mathcal B u$, where $F$ is scalar on the block edges and $G$ has zero mean on each block. Set $f=\mathcal L u=S e_x-\alpha u$. The identity $\mathcal B^*(F,G)=f$ gives

$$
 \sqrt W(F_{j-1}-F_j)=\sum_{i\in I_j}f_i,\qquad
 G_j=f|_{I_j}-\operatorname{avg}_{I_j}f .
 \tag{A10}
$$

Denote the block value of $\omega$ by $\omega_j$. We have

$$
 \sum_j\omega_j^2 (|F_j|^2+\|G_j\|^2)\le C R/W .
$$

In fact $\omega\mathcal B u$ differs from $\mathcal B w$ only in its first coordinates by terms of norm at most $C(\tau/R)\|w\|$, using the ratio of adjacent weights. Conjugation of $T$ stays bounded by finite block range and (A3). Apply (A9).

By (A9) and (A1), on block $j$,

$$
 \max_{i\in I_j}|f_i|\le (C/W)
 \left({\bf1}_{\operatorname{dist}(j,j_x)\le J_0}+ R^{-1}\omega_j^{-1}\right).
$$

Thus $\|G_j\|\le C W^{-1/2}\omega_j^{-1}$. Among $\min(B,\lfloor R\rfloor)$ consecutive edges starting at $j$, the weights are comparable and the weighted square sum gives at least one with $|F|\le C W^{-1/2}\omega_j^{-1}$. By (A10) the variation over these edges is at most the same order. Indeed the $R^{-1}$ contributions sum to a constant times $\omega_j^{-1}$, and if this segment meets the support of $S e_x$ then $\omega_j=O(1)$. This proves the same bound on $F_j$. Applying (A4), decreasing $\tau$ if needed, yields

$$
 |p_j|+\|r_{I_j}\|\le C W^{-1/2}\omega_j^{-1}.
$$

In particular neighboring means differ by $O(W^{-1}\omega_j^{-1})$. For pointwise control write, at $i\in I_j$,

$$
 u_i-b_j=q S_{ix}+(q-1)b_j+q\sum_l S_{il}(u_l-b_j).
$$

The first term has the required bound by support, the second by $|q-1|\le R^{-2}$ and (A9). For the last use the bounded number of neighboring blocks, the mean differences and Cauchy–Schwarz on their residuals with $\|S_{i\cdot}\|_2=O(W^{-1/2})$. Hence

$$
 |u_i-b_j|\le C W^{-1}\omega_j^{-1}.
 \tag{A11}
$$

### A.4. Matching the control function

For $\eta\le(W/M)^2$, (A8) and the mean bound $1/(M|\alpha|)\lesssim 1/(M\eta)$ give $|u_i|\lesssim U_\eta(x,i)$ for $\Theta$. For $\eta\ge c_*(W/M)^2$ with any fixed $0<c_*<1$, the small-$|\alpha|$ case has $R\lesssim\eta^{-1/2}\lesssim B$, with constants allowed in $C_*$. Here $\ell\asymp W/\sqrt\eta$, and (A9) implies $|u_i|\lesssim U_\eta(x,i)$ since the exponential dominates every fixed inverse power. The same conclusion follows from (A7) for the other case, which also yields $|\Xi_{xi}|\lesssim U_1(x,i)$.

For $d_M(i,l)\le\ell$, sum the successive mean differences along the shorter site arc between $i,l$ and include (A11) at the endpoints. Each weight inverse along that path is at most $C_D(1+d_M(x,i)/\ell)^{-D}$, by $RW\lesssim\ell$ and the triangle inequality. There are $O(1+d_M(i,l)/W)$ steps. Since $\ell^2\eta\asymp W^2$, we obtain

$$
 |u_i-u_l|\lesssim
 \min\{1,(d_M(i,l)+W)/\ell\}\,
 (U_\eta(x,i)+U_\eta(x,l)).
$$

For (A7) the pointwise exponential bounds at the two endpoints suffice, and for larger displacements the size bound suffices. This proves Z (2.18), (2.26) and (2.27). Symmetry here is transpose symmetry, also for complex $q$.

For completeness let $P_t(r)=(1+r/t)^{-D/2}$. The row sums of $P_t$ and of $rP_t$ are $O(t)$ and $O(t^2)$, respectively, by summation on the cycle. Formula (A2) gives Z (2.19)–(2.22) immediately, since $\ell$ increases and $\ell\eta$ decreases as $\eta$ decreases, and $U_\eta\gtrsim M^{-D-1}$ for large $M$. With $a'=\ell_2\le b'=\ell_1$ corresponding to $\eta_2\ge\eta_1$, put $r=d_M(x,j)$, $t=d_M(j,y)$, $d=d_M(x,y)$. One has $P_{a'}(r)P_{b'}(t)\le P_{b'}(d)$ by the triangle inequality. For $h=a'$ or $b'$,

$$
 \sum_j P_{a'}(r)P_h(t)\lesssim a' P_{b'}(d),\qquad
 \sum_j\min(1,(r+W)/b')P_{a'}(r)P_h(t)
   \lesssim \frac{(a')^2}{b'}P_{b'}(d).
$$

If $d\le b'$, use the row sums and $W\lesssim a'$. Otherwise split at $t=d/2$. For $t\ge d/2$ extract $C P_{b'}(d)$ and apply the same row sums. For $t<d/2$, $r>d/2$ and the first factor is bounded by $C(a'/b')^{D/2}P_{b'}(d)$, while the other sums to $O(b')$. These are Z (2.23)–(2.25) upon restoring the amplitudes in (A2). This completes the admissibility proof.

## Verification scope

The companion program checks finite algebra and parameter inequalities used in the argument, including the normalized diagonal integration formula, repeated-index accounting, closure, block factorization, operator identities and moment cancellation. The analytic estimates, probabilistic limits and the external local-law theorem require mathematical review. No finite computation is used to infer the limiting statistics.
