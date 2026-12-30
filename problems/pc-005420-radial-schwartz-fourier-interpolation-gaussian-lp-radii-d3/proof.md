# Double Fourier interpolation on shifted grids and a tail criterion for PC-5420

**Partial Result** · [PC-005420](https://openrsi.foundation/openrsi-physics/commons/p/PC-005420/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results and scope

Write $k=d/2,\ t=|x|^2/2,\ e(z)=\exp(2\pi i z)$. The Fourier kernel is $e(-x\cdot y)$. Identify a radial Schwartz function with its smooth profile $f(t)$ on $[0,\infty)$, writing $\dot f$ for the profile derivative. The radial derivative at $r>0$ is $r\dot f(r^2/2)$. The identification is topological for the rapidly decreasing smooth seminorms by even Taylor expansion at zero and the chain rule away from zero. Write $s$ for rapidly decreasing complex sequences with all polynomial sup norms, one entry per retained sample. Shell indices start at 1.

The hypothesis **LP** is the common, discrete, infinite, exact positive contact and Fourier zero set of radial Schwartz Gaussian optimizers at unit density in [the posing paper, Proposition 1.6 and Conjecture 7.2](https://arxiv.org/pdf/1902.05438#page=94). Write $t_n=r_n^2/2$, in increasing order. The positivity argument uses that all positive contacts and Fourier zeros are included. The positive set has no finite accumulation point. It is closed away from zero by continuity and discrete by hypothesis. Accumulation at zero would force both $f(0)=1$ and $\widehat f(0)=0$, giving an objective of $-1$ when the zero function is feasible. We need neither uniqueness of optimizers nor a packing attaining their bounds.

**Theorem A (LP tail classification).** Suppose LP holds in dimension $d\ge3$ and for some real $B$
$$
                         t_n=n-1+B+o(1/n).                                \tag{1}
$$
Then $8\mid d,\ B\in\mathbb Z$. Put $b_0=\lceil d/16\rceil$ and $h_0=\mathbf{1}_{16\mid d}$. In each radial Fourier eigenspace the map to value and profile derivative data on these LP radii is onto $s$ and has kernel dimension
$$
                          I=2(B-b_0)-h_0\ \ge0 .                           \tag{2}
$$
Consequently in this class the requested interpolation holds **if and only if**
$$
                   d\equiv8\pmod {16},\qquad B=(d+8)/16 .
$$
In the affirmative case the four-data map is a topological isomorphism, with absolute convergence in every Schwartz seminorm. If $I>0$, the full kernel has dimension $2I$. No location condition on the finite head beyond LP and indexing is needed.

**Theorem B (rigorous Schwartz-space isomorphism and shift classification on model grids, completing the sketch of Hartman–Mazáč–Rastelli).** T. Hartman, D. Mazáč, and L. Rastelli ([arXiv:1905.01319, §§8.2–8.3, eqs. (251) and (256)–(259)](https://arxiv.org/abs/1905.01319)) previously sketched the four-data radial Fourier interpolation formula in every dimension $d$ on the shifted grid
$$
                     t_n^*=n-1+b_*,\qquad b_*=(d+8)/16 .                  \tag{3}
$$
Building on that formula, §§3–5 prove rigorously—without assuming LP—that for every integer $d\ge1$ the four-data sampling map on grid (3) is a **topological isomorphism onto the rapidly decreasing sequence space $s$** with absolute convergence in every radial Schwartz seminorm and explicit polynomial seminorm bounds on the interpolating basis functions (including the output-derivative estimates (23)–(24) needed for Theorem A). In addition, §§3–5 establish: (i) for $16\mid d$, a second topological isomorphism at $b=d/16$ omitting the two slopes at the first shell; (ii) the sharp free-interpolation shift interval $b_*-1/4<u_0\le b_*$ for all $d\ge1$, together with the complete injectivity/surjectivity/kernel-codimension classification for every shift $u_0>0$ when $d\ge24$; and (iii) the multiplicity-two uniqueness consequence on the integer grid $t=0,1,2,\ldots$ in [Open Problem 7.1](https://arxiv.org/pdf/1902.05438#page=93).

**Theorem C (restriction on actual LP radii).** Without (1), LP implies
$$
 \limsup_{n\to\infty}\operatorname{dist}(t_n-b_*,\mathbb Z)
 \ \ge\ \frac{|1-e(b_*)|}{2\pi(2^{d/2}+4)} .                              \tag{4}
$$
Outside multiples of eight the phases $e(t_n)$ cannot converge at all. In dimension 40 even $\operatorname{dist}(t_n,\mathbb Z)=O(e^{-c t_n})$ for some $c>0$ is impossible.

Thus in dimension 40, for example, a proof of $t_n=n+2+o(1/n)$ would suffice. We do not prove that asymptotic. In dimension 16, (4) forces a positive limsup of deviations from the half-integral model. This does **not** disprove interpolation at the actual nodes. No new dimension is classified under LP alone here.

The normalization (3) is motivated by the comparison spectrum in [High-dimensional sphere packing and the modular bootstrap, §4.2](https://arxiv.org/pdf/2006.02560#page=21). That paper concerns a related optimization problem. We make no identification of its numerical spectrum with the energy LP contacts.

The proof has three parts. The common contacts eliminate continuous relations on the data, turning a Fredholm index into a decision about reconstruction. A shifted modular interpolation theorem and a quantitative perturbation estimate compute that index. Independently, positivity produces a self-dual measure whose behavior at $1,1/2,-1/2$ restricts the possible tails.

## 2. Two consequences of Gaussian optimality

### 2.1. Dense data

Suppose for now that $t_n\asymp n$ in the tail. Put $Jf=(f(t_n),\dot f(t_n))_n$. The map $f\mapsto (Jf,J\widehat f)$ is continuous into $s$. For every $a>0$ its range contains $(Je^{-at},0)$, because $e^{-at}-f_a$ and $\widehat f_a$ are nonnegative with interior zeros there, where $f_a$ is the optimizer. Fourier transformation interchanges the two halves. Any continuous annihilator on the first half would give
$$
                  \sum_n (c_n-a d_n)e^{-a t_n}=0
$$
with polynomially bounded coefficients. Multiply by $e^{a t_j}$ for the least nonzero pair $j$ and let $a\to\infty$. The remaining tail tends to zero exponentially, so the affine polynomial must vanish. This rules out any relation on either half and proves density by separation. Projecting to $f_\sigma=(f+\sigma\widehat f)/2$ proves density of $J$ on each eigenspace, $\sigma=\pm1$. This proof applies also to any common subsequence with the same growth.

### 2.2. A positive self-dual measure

Here no growth assumption on the nodes is needed. Work on real radial Schwartz space $X$. Fix $p=e^{-\alpha |x|^2}$, and let $M$ be the attained maximum of $L(f)=\widehat f(0)-f(0)$ under $f\le p,\ \widehat f\ge0$. The first inequality extends to zero by continuity. On the subspace of $X^2$ of pairs
$$
                   (c p-f,\widehat f),\qquad c\in\mathbb R,\ f\in X,
$$
the functional $cM-L(f)$ is well defined and positive. For $c>0$ use scaling. For $c\le0$ positivity of the pair forces $f=0,c=0$, since $f(0)\ge0,\ |f|\le f(0)$.

To check the majorization needed for a positive extension, write $g_a=e^{-\pi a |x|^2}$ and for $j\ge2$ put $u_j=2j^d g_j-g_{1/j}$. Then
$\widehat u_j=j^k(2g_{1/j}-g_j)\ge j^k g_{1/j}$.
For some $R(d)$, $u_j\le-g_{1/j}/2$ on $r\ge R(d)$ uniformly in $j$, by bounding $2j^d e^{-\pi(j-1/j)r^2}$. For any two given profiles choose rapidly decreasing nonnegative weights $v_j$ so $f=\sum v_j u_j$ has $-f,\widehat f$ dominating their absolute values outside the ball, and $\widehat f$ dominating the second everywhere. For each integer $\ell\ge\lceil R\rceil$ use $j=(\ell+1)^2$ and weight $2e^\pi$ times the maximum of the two absolute values on $[\ell,\ell+1]$. Increase $v_2$ for the remaining compact interval in frequency. The series converges in $X$ by polynomial seminorm growth of $u_j$. Increase $c$ to handle the compact interval in space as well.

The functional extends positively to $X^2$. Indeed the infimum of assigned values over subspace majorants is a finite sublinear upper bound, bounded below pointwise by a subspace minorant. Apply Hahn–Banach and evaluate on negatives of positive vectors. Such positive functionals are continuous. Otherwise in a coordinate one can choose a sequence with functional values unbounded and the first $j$ seminorms of the $j$-th term bounded by $2^{-j}$, including successively all zeroth-order polynomial weights. The pointwise supremum of their absolute values decays faster than every power and admits a single nonnegative radial Schwartz majorant by smooth cutoffs on unit annuli with a larger cutoff at zero. Positivity gives a contradiction.

Extend by rotational averaging. Positive distributions are measures, giving positive tempered radial measures $\mu,\nu$ with
$$
              L(f)=\mu(f)-\nu(\widehat f),\qquad
              (\delta_0+\mu)(f)=(\delta_0+\nu)(\widehat f).
$$
The optimizer gives zero on the positive slack pair, so the measures off zero are supported on the specified shells. The Fourier square is the identity here, hence the average of $\delta_0+\mu,\delta_0+\nu$ is Fourier invariant. Normalize its atom at zero to mass one. Its Gaussian transform satisfies
$$
 \Theta(z)=1+\sum_n w_n e(t_n z),\quad w_n\ge0,\qquad
 \Theta(-1/z)=(-iz)^k\Theta(z),\quad y=\Im z>0 .                           \tag{5}
$$
The $w_n$ are total masses on shells and may vanish. The power uses the logarithm on the right half-plane. The series is normally convergent by temperedness, and $y^k\Theta(iy)\to1$ as $y\downarrow0$ by inversion.

### 2.3. Phase obstruction

For any real $B$ put $q_0=e(B)$, $D=\limsup_n|e(t_n)-q_0|$, and $F_y(x)=y^k\Theta(x+iy)$. By positivity and the telescope for unit phases,
$$
 \limsup_{y\downarrow0}|F_y(x+j)-q_0^j F_y(x)|\le |j|D,\qquad j\in\mathbb Z, \tag{6}
$$
uniformly in $x$, discarding a fixed finite head. For any fixed nonzero real $x$,
$$
 F_y(x)=|x|^{2k}(-ix)^{-k}F_{y/(x^2+y^2)}(-1/x)+o(1).                    \tag{7}
$$
Indeed the real argument after inversion changes by $O_x(y^2)$, while the real derivative of $F_v$ is $O(1/v)$ by bounding $t e^{-2\pi vt}$ by $C v^{-1}e^{-\pi vt}$.

Put $p_0=e(k/4)$. At $x=1$, (6)–(7) give $|q_0^2-p_0|\le2D$. At $x=\pm1/2$ the two normalized values differ from $2^{-k}p_0^{\pm1}q_0^{\mp2}$ by limsup at most $2^{1-k}D$ each. Comparing by one translation gives
$$
                   |p_0q_0^{-2}-p_0^{-1}q_0^3|\le(2^k+4)D.              \tag{8}
$$
If the phases converge to $q_0$, then $D=0$, so $q_0^2=p_0$ and $q_0=1$, forcing $8\mid d$. Taking $B=b_*$ gives $q_0^2=p_0$ identically and proves (4) by the chord bound. In particular the bound along multiples of 16 is $1/(\pi(2^k+4))$.

### 2.4. A stronger exclusion in dimension 40

Suppose $\operatorname{dist}(t_n,\mathbb Z)=O(e^{-c t_n})$ for some $c>0$ in dimension 40. With $k=20$ use the usual integral weight slash action. The defect $D_0(z)=\Theta(z+1)-\Theta(z)$ extends holomorphically to a strip across the real axis by temperedness and exponentially small phase differences. With $S z=-1/z,\ Tz=z+1$, the identities $\Theta|S=\Theta$ and $TST=ST^{-1}S$ imply
$$
                        D_0+D_0|ST+D_0|T^{-1}S=0 .
$$
The last two terms are holomorphic in $1/z$ at zero, since their arguments approach $0,-1$ and their factors are $(z+1)^{-20},z^{-20}$. Along $z=iy$ the first term decays exponentially at infinity. Thus the Taylor series of the sum of the other terms is zero, giving $D_0=0$. Uniqueness of exponential series forces every shell of nonzero mass to have integral $t_n$.

Consequently $\Theta$ is a level-one modular form of weight 20 with constant coefficient one. To allow for any exceptional initial shells, use the level-one identities, with $q=e(z)$ and $\sigma_j(n)=\sum_{m\mid n}m^j$,
$$
 E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n,\quad
 E_6=1-504\sum_{n\ge1}\sigma_5(n)q^n,\quad
 \Delta=(E_4^3-E_6^2)/1728=q\prod_{j\ge1}(1-q^j)^{24}.
$$
Put $C=E_4^2\Delta=\sum c_n q^n,\ a=13200/174611$. The normalized Eisenstein series $E_{20}=1+a\sum_{n\ge1}\sigma_{19}(n)q^n$ gives
$$
                  \Theta=E_{20}+(W-a)C,\qquad W=[q]\Theta\ge0.
$$
Subtracting the right side leaves a form vanishing to order at least two, impossible in weight 20 by valence. At $n=4$ the coefficient is $20779902000-316352W$, so $W<66000$. For $2\le n\le15,\ n\ne4$, both endpoints $W=0,66000$ give strictly positive coefficients by convolution of the displayed series. The minimum over those endpoint tests is 39600. The verifier includes this calculation.

For the tail, on the fundamental region $y\ge\sqrt3/2$, $r=|q|<1/200$. Thus $|E_4|\le1+240\sum n^4r^n<4$ and $|\Delta|\le r\exp(24r/(1-r))<2r$. Since $\sup_{y>0}y^{10}e^{-2\pi y}<1$, modularity gives $y^{10}|C(z)|\le32$ everywhere. Coefficient extraction at $y=1/n$ gives $|c_n|\le32e^{2\pi}n^{10}<70000n^{10}$. For $n\ge16$, $a>3/40$ and
$$
                       (3/40)16^9>66000\cdot70000,
$$
so every such coefficient is positive. Since $W=0$ gives a positive fourth coefficient, at most one positive integer is absent from the support.

This contradicts the optimizer data. By Theorem B in dimension 40, on either eigenspace both jets at each of $t=1,2$ are continuous linear functions of the jets on all $t=3,4,\ldots$. The resulting four independent continuous relations can be combined to cancel both coordinates at any one missing integer. This gives a nonzero relation supported on integers belonging to the LP shells. Section 2.1 applied just to that integer subsequence rules it out. This completes Theorem C subject only to the independent model theorem proved next.

## 3. The shifted modular problem

The finite-dimensional reduction is inspired by [the posing paper, §§3–4](https://arxiv.org/pdf/1902.05438#page=32). We allow a general translation phase, track the cusp condition on only two components and solve an affine problem on the compact quotient.

### 3.1. Parameters and scalar equation

Fix a sign $\epsilon=\pm1$. The Fourier sign to be reconstructed will be $\sigma=-\epsilon$. Put $\delta_+=1/2,\ \delta_-=0$. Use $b\ge0,\ h\in\{0,1\}$. The data at $t=b+j,\ j\ge0$, consist of both jets except that $h=1$ omits the derivative at $j=0$. The parameters used satisfy
$$
 \begin{aligned}
 \nu&=\{k/4-2b+\delta_\epsilon\},\\
 2b+h+\nu&=k/4+1+\delta_\epsilon,\qquad 2b+h>(2k+2)/12,\\
 &\text{either } b>k/12\text{ or }(b=0,\ h=1,\ 0<k<4).
 \end{aligned} \tag{9}
$$
Here braces mean fractional part. Theorem B uses $(b,h)=(k/8+1/2,0)$ and $(k/8,1)$, respectively. Both satisfy (9).

On holomorphic functions on the upper half-plane use the right action
$$
 (P|S)(z)=(-iz)^{-k}P(-1/z),\qquad (P|T)(z)=\theta P(z+1),\quad
 \theta=e(-k/12).
$$
It satisfies $S^2=(ST)^3=1$ by the indicated logarithm. The unnormalized cube acts by a constant phase, since its underlying map is the identity and the product of the three linear denominators is constant. Evaluating at the fixed point $z=e(1/3)$ gives $e(k/4)$, canceled by $\theta^3$. These are the defining relations of $\mathrm{PSL}_2(\mathbb Z)$. Set $u=\theta e(b)$. For a holomorphic probe $\Phi$ put $G=\Phi|S-\epsilon\Phi$. Seek $H$ with
$$
 H|S=\epsilon H+G,\qquad
 H(z)=e(bz)\big(A(q)+2\pi iz\,q^h B(q)\big),\qquad q=e(z),               \tag{10}
$$
where $A,B$ are holomorphic on the unit disk. In particular $H|(T-u)^2=0$, extending the action linearly. We need a solution for probes of at most polynomial growth in $|z|+1/y$, and uniqueness in that growth class.

### 3.2. Affine system of rank three

Set $V=(H,H|T,H|TS)^{\mathsf t}$. Its equations are
$$
 \begin{aligned}
 V|S&=M_S V+(G,0,0)^{\mathsf t},&
 M_S&=\begin{pmatrix}\epsilon&0&0\\0&0&1\\0&1&0\end{pmatrix},\\
 V|T&=M_T V+(0,0,Q)^{\mathsf t},&
 M_T&=\begin{pmatrix}0&1&0\\-u^2&2u&0\\2/u&0&-\epsilon/u^2\end{pmatrix},\\
 Q&=(2\epsilon/u)G+G|T^{-1}S .
 \end{aligned} \tag{11}
$$
For example $H|T^{-1}=2H/u-H|T/u^2$ and $TST=ST^{-1}S$ give the third translation row. Conversely the second and third components are forced by the first translation row and the second inversion row, and the second translation row gives the double difference equation.

There is no extra consistency condition on the probe. Indeed $M_S^2=1$ and $P=M_SM_T$ has characteristic polynomial $X^3-1$. The affine square works by $G|S=-\epsilon G$. For $R=ST$, the additive term of the affine cube is
$$
      Y=P^2c+P(c|R)+c|R^2,\qquad c=(G|T,Q,0)^{\mathsf t}.
$$
Its first entry is $2\epsilon G|T/u+\epsilon Q|ST+G|S=0$. Since $Y|R=P Y$, the first and then second rows imply that the other entries vanish too. Thus (11) defines a holomorphic affine action covering the modular action. Its linear part in ordinary translation coordinates has matrix $\theta^{-1}M_T$, with first block a double eigenvalue $e(b)$ and last eigenvalue $e(\nu)=-\epsilon\theta^{-1}u^{-2}$.

### 3.3. Homogeneous bundle and degree

Use the classical compact modular curve $X(1)\simeq\mathbb P^1$, with elliptic points of orders two and three and one cusp. Away from these points the homogeneous equation defines a holomorphic vector bundle by transition functions. At an elliptic point use equivariant holomorphic sections upstairs. In a disk coordinate where the stabilizer acts by $w\mapsto\zeta w$ of order $m$, its fiber action can be made constant by averaging a local frame with its central representation, retaining invertibility near the center. An eigenvalue $\zeta^j,\ 0\le j<m$, then gives the local section coordinate $w^j F(w^m)$. This gives a rank-three bundle on the coarse curve. At $i$ the fiber action is $M_S$, so the sum of $j/m$ is $a_+=1/2$ or $a_-=1$. At the order-three point the action is a scalar times $P$, still with all three cube roots, giving sum 1.

At the cusp require (10) in the first coordinate and polynomial growth of the third in bounded vertical strips. These are precisely three free holomorphic germ coordinates over the $q$-disk. For the first two use the columns generated by $H=e(bz)$ and $H=2\pi iz e((b+h)z)$, with second entry $H|T$. Lift each to the third coordinate by solving its lower row with $e(\beta z)$ times a polynomial in $z$, for $\beta=b,b+h$, respectively. The scalar polynomial operator is a nonzero multiple of $p(z+1)-\lambda p(z)$, surjective even for $\lambda=1$ by discrete antidifferentiation. The third column is $(0,0,e(\nu z))^{\mathsf t}$. After subtracting the lifts the remaining scalar solution divided by $e(\nu z)$ is periodic. Polynomial growth of the undivided solution excludes all negative Fourier powers since $0\le\nu<1$. The determinant of this local frame is a nonzero constant times $e((2b+h+\nu)z)$, also in resonant cases.

Denote this bundle by $E$. Its degree is
$$
                   \deg E=3k/12-(2b+h+\nu)-a_\epsilon-1=-3 .             \tag{12}
$$
To see this, take a nonzero meromorphic section of the determinant, which exists by ordinary Riemann–Roch after allowing a sufficiently large pole. Upstairs it transforms with weight $3k$ and a phase multiplier. Raising to a sufficiently divisible power gives a scalar meromorphic modular form with trivial multiplier and integral even weight, since $k$ is half-integral, $\det M_S=\det M_T=-\epsilon$, and $\theta$ is a root of unity. Apply the scalar valence formula and divide by that power. The upstairs orders counted with orbifold weights exceed the downstairs divisor degree by the cusp determinant exponent and the two elliptic sums just computed. This proves (12). Thus $\chi(E)=\deg E+3=0$ by genus-zero Riemann–Roch.

### 3.4. Vanishing of homogeneous sections

A nonzero section would have $H\ne0$. Let $m$ be the dimension of the span of its three components. This span is stable under the slash action. Take the Wronskian of a basis using successive ordinary $z$-derivatives of orders $0,\ldots,m-1$. It is nonzero by holomorphic linear independence. The chain rule gives scalar weight $mk+m(m-1)$ by triangular row operations. The determinant of the slash representation on this span has finite order since it is a character of the modular group with finite abelianization. Thus the order at the cusp is at most $(mk+m(m-1))/12$ by valence, taking a common power to remove multipliers as in (12). Polynomial factors in $z$ in a growth bound do not change a lower bound on the order by Fourier extraction.

If $m\ge2$, $H,H|T$ are independent, since otherwise $H$ spans the orbit by $H|S=\epsilon H$. Use $H,H|T-uH$ as the first two basis elements. Their exponential orders are at least $b,b+h$, also after differentiation. For $m=2$ this contradicts (9). For $m=3$, if $b\ge\nu$, the third coordinate has order at least $\nu$ by the lifts. If $b<\nu$, the constant matrix $\theta^{-1}M_T$ splits into its two-dimensional and one-dimensional generalized eigenspaces. Replace the third component by itself plus a constant linear combination of the first two, eliminating the lower-left block by this splitting. Its new order is at least $\nu$ by polynomial growth. Thus the Wronskian order is at least $2b+h+\nu=k/4+1+\delta_\epsilon>k/4+1/2$, again impossible.

If $m=1$, valence gives the contradiction for $b>k/12$. In the origin case of (9), $H|T=\theta H$ and $(ST)^3=1$ force $\epsilon=e(k/4)$. With $0<k<4$ this requires $k=2,\epsilon=-1$, and then $H(i)=0$ contributes at least $1/2>2/12$. Hence
$$
                             H^0(E)=H^1(E)=0 .                            \tag{13}
$$
The second equality follows from (12). This Wronskian argument is related to [Vector valued modular forms and the modular orbifold of elliptic curves, Proposition 3.14](https://arxiv.org/pdf/1506.09192#page=10).

## 4. Solving the affine equation with estimates

Write $z=x+iy$. For a fixed $\ell\ge0$ and sufficiently large $s_1$ assume
$$
                |\Phi(z)|\le M(1+|z|)^\ell(1+y^{-s_1}).                  \tag{14}
$$
Normalize $M=1$ by linearity. Constants can depend on $s_1$ except where indicated. The same estimates work for a specified Schwartz seminorm satisfying (14). The letter $s$ without a subscript denotes the sequence space.

### 4.1. Cusp solution and gluing

Near the cusp choose the first two entries zero. For the third, (11) reduces to
$$
             \psi(z+1)-e(\nu)\psi(z)=\theta^{-1}Q(z)=:D_1(z).
$$
On bounded horizontal widths and $y\ge2$ the right side is $O(y^{s_1-k})$ with all fixed derivatives by (14) and Cauchy estimates on slightly wider strips. Indeed the transformed arguments in $Q$ besides the untransformed probe are $Sz,\ T^{-1}Sz,\ TSTz$, with imaginary parts comparable to $1/y$ there. Use $s_1\ge k+\ell+2$.

On $0\le x\le1$ take $\psi_0(z)=\chi(x)D_1(z-1)$, where a smooth cutoff is zero near zero and one near one. Continue to all strips by the equation. This gives smooth matching at both ends and $g=\partial_{\bar z}\psi_0$ transforms with factor $e(\nu)$ under translation. Its Fourier coefficients for frequencies $\lambda=n+\nu$ are $O_N((1+|n|)^{-N} y^{s_1-k})$ for every $N$, by integration by parts. Solve $\partial_{\bar z}v=g$ with the same phase. For each mode solve
$$
                      v_n'+2\pi\lambda v_n=-2i g_n .
$$
Use the integrating factor $e^{2\pi\lambda y}$, integrating from 2 for $\lambda\ge0$ and from infinity for $\lambda<0$. The nonzero frequencies have rapid coefficient decay and size $O(y^{s_1-k})$ after summation, and the zero frequency costs at most one extra power of $y$. Differentiation follows from the equation and the analogous bounds on derivatives of $g$. Thus $\psi=\psi_0-v$ is holomorphic of size $O(y^{s_1-k+1})$ on bounded strips. All operations are linear with uniform bounds on fixed compact subregions of the cusp.

On ordinary disks take any local holomorphic section of (11), for instance zero on a chosen lift, extended equivariantly to its translates. At elliptic disks average a section under the finite affine stabilizer. At the cusp use the preceding particular solution plus the homogeneous germs of §3.3. Differences on intersections are sections of $E$, so these choices define an affine bundle on the compact coarse curve modeled on $E$. By (13) the gluing problem has a unique holomorphic solution. Explicitly, blend the local choices with a fixed finite smooth partition of unity on the coarse curve, taking just the cusp choice sufficiently far up. Its $\bar\partial$ is a smooth $E$-valued form supported off the deep cusp. Subtract its solution under $\bar\partial_E$. This operator on smooth sections is a continuous bijection to smooth $(0,1)$-forms by Dolbeault theory on a curve and (13), hence its inverse is continuous by the Fréchet open mapping theorem. The construction controls every compact seminorm by a constant times $M$ from (14). Only finitely many transition charts on compact overlaps are needed, with Cauchy bounds for holomorphic differences, including division by the fixed elliptic powers in §3.3 on smaller disks. The correction is holomorphic in the cusp frame far up. This gives, for $|x|\le1/2,\ y\ge1$,
$$
              |V_1|+|V_2|\le C,\qquad |V_3|\le C y^{s_1-k+1}.             \tag{15}
$$
The first bound uses that a possible exponent zero has $h=1$. Polynomial factors from the lifts are absorbed in the second bound by increasing $s_1$.

For Schwartz-valued probes apply this construction pointwise in the profile parameter. The cusp integrals, compact chart operations and continuous inverse commute with parameter differentiation when the differentiated bounds hold, by dominated convergence for the integrals and continuity on smooth sections for the inverse. In detail the scalar bounds apply uniformly to weighted profile derivatives, and difference quotients on compact parameter intervals converge in the probe norm (14) with larger exponents by Taylor's theorem using the next two derivatives. This gives all Schwartz seminorm bounds. The resulting functions are holomorphic in that space by Cauchy integration and the compact bounds.

The first coordinate has expansion (10) throughout the half-plane. The second difference equation gives a periodic function $e(-bz)(H|T-uH)/(2\pi i u)$, equal to $q^h B(q)$ at the cusp. Subtracting the linear term similarly gives $A(q)$. Uniqueness holds among polynomial-growth solutions of (10), since the third coordinate $H|TS$ then has polynomial cusp growth.

### 4.2. Area estimate

The step needed for infinitely many perturbations is the uniform bound
$$
 W(Y):=\int_{-1/2}^{1/2}\int_Y^{2Y}|V(x+iy)|^2\,dy\,dx
                         \le C Y^{-2s_1},\qquad 0<Y\le1 .                 \tag{16}
$$
Take the vector norm to be the sum of the absolute values, or the sum of a chosen seminorm on the components.

It suffices to treat $Y<1/16$. Partition the strip into shells $R/2<r=|z|\le R$, $R=(3/4)2^{-j},\ j\ge0$. Put $w=-1/z=w_0+N$ with $N$ integral and $|\Re w_0|\le1/2$. Write $y'=y/r^2$ and $L=Y/R^2$, so $L\le y'\le8L,\ |N|\le C/r$. We claim
$$
 |V(z)|\le C y^{-s_1}/r
        + C_0 r^{-k-2}\mathbf{1}_{y'\le1}|V(w_0)| .                        \tag{17}
$$
Here $C_0$ is independent of $s_1$. By the $S$ equation it suffices to bound $r^{-k}|V(w)|$ and $G(z)$. The latter is $O(y^{-s_1})$ since $r^{-k}(1+1/r)^\ell(1+(y')^{-s_1})\ll y^{-s_1}$ for large $s_1$.

To translate from $w_0$ to $w$, powers of $\theta^{-1}M_T$ for either direction have norm at most $C(1+|N|)^2$ by the size-three Jordan bound. On the third coordinate axis they have norm one. All the forcing terms lie on that axis. At any intermediate point $v=w_0+j$ in the forward or backward translation, $|v|,|v+1|\le C/r$ and $\Im v=y'$. Thus
$$
                         |Q(v)|\le C r^k y^{-s_1}.                       \tag{18}
$$
Here are details for small denominators. Each transformed term has magnitude at most
$$
 C D^{-k}(1+1/D)^\ell\big(1+(D^2/y')^{s_1}\big),\qquad
                   D=|v|\ \text{or}\ |v+1|.
$$
For the term with $D^{2s_1}$ use $D\le C/r,\ 2s_1\ge k+\ell,\ y'=y/r^2$. For the remaining part use $D\ge y'\ge y,\ r\ge y$, taking $s_1\ge2k+\ell+2$. The untransformed term is bounded by $C r^{-\ell}(1+(r^2/y)^{s_1})$, which also suffices. This proves (18) using $ST^{-1}S=TST$ in (11). The sum after inversion costs at most $C y^{-s_1}/r$.

For $y'>1$ the first two entries of $V(w_0)$ cost at most $C r^{-k-2}$ after translation and inversion by (15), absorbed by the first term of (17). The third costs at most $C r^{-k}(y')^{s_1-k+1}$ since it stays on the axis. Its ratio to $y^{-s_1}/r$, apart from a constant, is $(y/r)^{2s_1-k+1}\le1$. For $y'\le1$ keep the whole homogeneous contribution, giving (17).

The square of the first term integrates to $O(Y^{-2s_1})$ because $\int_{\mathbb R}(x^2+y^2)^{-1}dx=\pi/y$. For the second term change variables by inversion on one shell, with area factor $r^4$ from $w$ back to $z$. At most $C/R$ translated strips are met. Squaring (17) and adding gives
$$
 W(Y)\le C Y^{-2s_1}
    + C_1\sum_{R:\,L\le1}R^{-2k-1}
                      \sum_{\substack{j=0,1,2\\2^j L\le1}} W(2^j L),     \tag{19}
$$
where the scale sum uses the same shell radii and $C_1$ is independent of $s_1$. Truncating at $y'\le1$ justifies the inner restriction up to sets of area zero. Multiply by $Y^{2s_1}$. The total recursive weight is bounded by
$$
             3C_1\sum_{j\ge0}((3/4)2^{-j})^{4s_1-2k-1}<1/2
$$
for sufficiently large $s_1$. All recursive scales are larger than $Y$. Taking the supremum for $Y$ in $[\eta,1]$, using compact bounds on $[1/16,1]$, and sending $\eta\downarrow0$ proves (16).

### 4.3. Coefficients

Write
$$
             H(z)=\sum_{j\ge0}(a_j+2\pi iz\, \beta_j)e((b+j)z),
                        \qquad \beta_0=0\ \text{if }h=1.                     \tag{20}
$$
On the strip of (16) the two periodic series for the coefficient lists are bounded by $C|V|$, using the first two entries as in §4.1. For scalar probes, Parseval on $x$ and integration over $1/N\le y\le2/N$ imply, for dyadic $N\ge1$,
$$
             \sum_{N\le1+j<2N}(|a_j|^2+|\beta_j|^2)
                         \le C M^2 N^{2s_1+1} .                           \tag{21}
$$
On this block the damping $e^{-2\pi j y}$ is bounded below by a positive constant. For Schwartz-valued probes, extracting each coefficient separately by integration and Cauchy–Schwarz gives a polynomial bound in each seminorm, which suffices for synthesis. The sharper block bound (21) will be used only for scalar probes.

## 5. Reconstruction on the grids

Set $\Phi(z)(t)=e(zt)$. This is the Gaussian $e^{\pi i z |x|^2}$, and $\Phi|S=\widehat\Phi$. Each Schwartz seminorm satisfies (14) for suitable $\ell,s_1$, by differentiating the exponential. Thus (20) gives radial Schwartz coefficient functions of at most polynomial seminorm growth. Synthesis with them is a continuous map $U:s\to X_{\mathbb C}$ by absolute summation in every seminorm. Write $J_{b,h}$ for the retained profile samples. Equation (10) says exactly
$$
             U J_{b,h}(\widehat\Phi-\epsilon\Phi)=\widehat\Phi-\epsilon\Phi .
$$
The Gaussian span is dense in radial Schwartz space. For example, differentiating along the imaginary axis at $i$ gives all $t^m e^{-2\pi t}$ in the closed span by finite differences. These contain the rotational averages of the polynomial-times-Gaussian Hermite basis, whose expansion converges in Schwartz space. Hence $U J_{b,h}$ is the identity on the Fourier eigenspace of sign $-\epsilon$. The range of sampling on this eigenspace is closed since a converging sequence of data has converging preimages by $U$.

It is also dense. A continuous relation on that range has polynomially bounded coefficients, and on the Gaussians gives a scalar series $H_0$ of the form (20) satisfying $H_0|S=\epsilon H_0$. Its polynomial coefficients ensure polynomial growth in $|z|+1/y$, so $H_0|TS$ has polynomial growth at the cusp. This gives a homogeneous section, zero by (13). Recover first the derivative coefficients and then the values by the translation difference in §4.1. All vanish. Thus $J_{b,h}$ on this eigenspace is an isomorphism onto $s$, and $U$ is its inverse, with image in the eigenspace.

For a common grid and flag on both signs write $t_{j+1}=b+j$ and put the parameter $\epsilon$ in a second subscript on the coefficients. The reconstruction is
$$
 f(t)=\sum_{\sigma=\pm1}\sum_{j\ge0}
     \left[a_{j,-\sigma}(t)\,\frac{f(t_{j+1})+\sigma\widehat f(t_{j+1})}{2}
          + \beta_{j,-\sigma}(t)\,
            \frac{\dot f(t_{j+1})+\sigma\dot{\widehat f}(t_{j+1})}{2}\right].     \tag{22}
$$
Omit the flagged term. For the positive shells divide the given radial derivatives by their radii. The factors and their reciprocals are polynomially bounded in the index, so this preserves the sequence topology. That proves B.

**Integer-shell consequence.** For any integer $d\ge1$ and either sign choose the nonnegative integer $b$ and bit $h$ by
$$
       2b+h=1+\lfloor k/4+\delta_\epsilon\rfloor.
$$
These satisfy (9). Indeed $2b+h>k/4+\delta_\epsilon$ gives the rank-two inequality for $k\ge2$, and $2b+h\ge1$ suffices below 2. For $k\ge12$ one has $b>k/8-1/2\ge k/12$, and for $k<12$ either $b\ge1$ or the stated origin case holds. Thus the data of the two signs at $t=0,1,2,\ldots$ suffice in every dimension, using only values at zero if it occurs. This answers the multiplicity-two case of Open Problem 7.1 as formulated in the posing paper, where the zero shell is allowed. It concerns the fixed grid $\sqrt{2n}$, independent of LP.

**A sharp interval of grid shifts.** The same construction gives a family of grids. Write $u_0>0$ for the first $t$ coordinate and use step one with both jets at every shell. For all $d\ge1$ we get an isomorphism whenever
$$
                  b_*-1/4<u_0\le b_* .
$$
Indeed (9) holds for $b=u_0,\ h=0$ for both signs. In dimensions $d\ge24$ there is a complete count for every shift. Set
$$
 c_\epsilon=1+\lfloor k/4-2u_0+\delta_\epsilon\rfloor,\qquad
 m_\epsilon=\lfloor c_\epsilon/2\rfloor,\qquad
 b=u_0+m_\epsilon,\qquad h=c_\epsilon-2m_\epsilon .
$$
Then $2b+h>k/4+\delta_\epsilon$, the degree condition in (9) holds by taking fractional parts, and $b>k/8-1/2\ge k/12$. So the samples on this adjusted grid give an isomorphism in Fourier sign $-\epsilon$. If $c_\epsilon\ge0$, we obtained it by deleting exactly $c_\epsilon$ initial coordinates from the original data, ordering value before slope. Hence the original range is the graph of $c_\epsilon$ continuous scalar functions on all the retained data, of codimension $c_\epsilon$, and the map is injective. If $c_\epsilon<0$, we obtained it by adding $-c_\epsilon$ coordinates, so the original map is onto with kernel dimension $-c_\epsilon$. The two counts vanish simultaneously exactly on the displayed interval. Thus in these dimensions reconstruction with possible redundant data holds exactly for $u_0\le b_*$, and free interpolation (arbitrary rapidly decreasing data with unique reconstruction) exactly on the displayed interval. These conclusions concern model grids only.

## 6. Perturbation at infinity and proof of Theorem A

Take the integer-shell reference in §5 for $8\mid d$. For both signs it has parameters $(b_0,h_0)$ from (2). We use the corresponding $U$ on each sign separately. The following estimate works for any of the positive reference grids of §5.

For a real $t\ge1$ and $p=1,2$ take the scalar probe $(2\pi i z)^p e(zt)$. This differentiates the coefficient functions in (20) $p$ times in the **output** variable $t$, by uniqueness or §4.1. It satisfies (14) with $\ell=2$ and $M=C_{s_1}t^{-s_1}$, since $(ty)^{s_1}e^{-2\pi ty}$ is bounded. By (21) and Cauchy–Schwarz,
$$
 \sum_{N\le1+j<2N}\big(|a_j^{(p)}(t)|+|\beta_j^{(p)}(t)|\big)
                          \le C_{s_1} N^{s_1+1}t^{-s_1}.                 \tag{23}
$$
For a large integer $m$, let $c_0(m)$ be the Banach space of data with $(1+j)^m$ times each coordinate tending to zero, norm the corresponding supremum. With the same interpretation on shifted output indices, $s=\bigcap_m c_0(m)$. In (23) use $s_1=m$ for $N\le t$, $s_1=m-2$ for $N>t$. Summing the resulting geometric bounds $N t^{-m}$ and $N^{-1}t^{2-m}$ gives
$$
       \sum_j (1+j)^{-m}\big(|a_j^{(p)}(t)|+|\beta_j^{(p)}(t)|\big)
                                     \le C_m t^{1-m}.                     \tag{24}
$$
Here and below both coefficients are included only when present. Every fixed finite set of evaluation and derivative rows is bounded on $c_0(m)$ for sufficiently large $m$ by polynomial seminorm growth.

By §2.3, (1) forces $8\mid d$ and $B$ integral. Compare sampling of the synthesized function $U c$ at the true nodes with the coordinate shift selecting the reference shell $j=n-1+B-b_0$ in the tail, with zero output on a fixed finite head where this prescription is not used. Denote the former map by $P_m$ after extension from finite data. The difference of the two maps is compact on the indicated weighted spaces. Indeed for
$$
                    \eta_n=t_n-(n-1+B)
$$
the fundamental theorem of calculus and (24) bound either difference row after output weighting by $C_m n|\eta_n|$ times the input norm, uniformly for all sufficiently large $n$. This tends to zero by (1), proving norm approximation by finite-row operators. The formula on $s$ agrees with actual sampling by convergence of synthesis. This reasoning does not require that $U$ map the whole Banach space to Schwartz functions.

The coordinate shift has index $2(B-b_0)-h_0$, with the convention kernel dimension minus cokernel dimension. To see this start the matched tail at $n=n_0$ sufficiently large. The unmatched input count is $2(n_0-1+B-b_0)-h_0$ and the output count $2(n_0-1)$. The matched part has bounded inverse between weighted tails. Compact perturbation invariance of the Fredholm index gives this same index for $P_m$. Its range contains the Schwartz data from the eigenspace, dense in $s$ by §2.1 and hence dense in the output $c_0(m)$ by finite sequences. The range is closed, so $P_m$ is onto and $I\ge0$.

For completeness, no regularity of an unknown null vector is being assumed. The kernels in successive $c_0(m)$ are nested by compatibility on finite sequences, and each has the same finite dimension $I$. They therefore coincide and consist of rapidly decreasing sequences. For a target in $s$, solutions in any two of these spaces differ by such a kernel element in the larger space. A solution at the lowest level thus lies in every level. This proves the assertion on $s$. For $I=0$, the inverse is continuous by the Fréchet open mapping theorem. The new coefficient functions are $U P^{-1} e_j$, one for each sample unit vector in each sign, where $P$ is the common map on $s$. Continuity bounds each of their seminorms by a polynomial in $j$, proving absolute convergence as in (22). For $I>0$ the two sign kernels give the asserted obstruction. This completes Theorem A.

## 7. Dependencies and open boundary

The external mathematical inputs are classical. They include the modular group presentation and compact quotient, scalar valence, the level-one Eisenstein series and discriminant identities in §2.4, ordinary Riemann–Roch and Dolbeault theory on a compact curve, Schwartz convergence of the Hermite expansion, positive distributions as measures, and the standard separation, open mapping and compact perturbation theorems. The estimates and affine construction above do not assume a shifted-grid interpolation theorem. For prior work and background see [the posing paper, §§2–4, 7](https://arxiv.org/abs/1902.05438), T. Hartman, D. Mazáč, and L. Rastelli, [*Sphere Packing and Quantum Gravity*, §§8.2–8.3, eqs. (251) and (256)–(259)](https://arxiv.org/abs/1905.01319) (which sketched the four-data interpolation formula on grid (3) in every dimension), [the vector bundle treatment of modular forms](https://arxiv.org/abs/1506.09192), and, for a different sampling problem, [Fourier interpolation from spheres](https://arxiv.org/abs/2002.11627).

The proof uses the exact contact hypothesis to pass from analytic sampling to an index decision. It does not deduce (1) from LP, establish that the optimizers exist, classify the nonconvergent-phase cases, or show that failure of (1) implies failure of interpolation. The comparison with [the numerical spectrum of §4.2 and Conjecture 4.2](https://arxiv.org/pdf/2006.02560#page=23) is motivational. The discrete inversion hypothesis (5) is derived here from the energy LP. The argument is independent of numerical estimates for unknown LP radii.

The accompanying exact checker tests finite algebra and arithmetic, including the affine group relations and the dimension-40 coefficient certificate. The analytic arguments in §§2–6 require mathematical review. No finite test is being used to infer convergence, contact locations or the status of PC-5420 beyond the stated partial results.
