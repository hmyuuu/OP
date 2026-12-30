# The planar magnetic Lieb–Thirring constant at small positive moments

**PC-1620 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Write $T_A=(-i\nabla+A)^2$ for the spinless magnetic form operator in the plane, with real $A\in L^2_{\rm loc}$. Put $U=V_-$, $q=1+\gamma$. The following estimate is uniform in the field, the number of states and the number of length scales in the potential.

**Theorem 1.** As $\gamma\downarrow0$,
$$
 L^{\rm mag}_{\gamma,2}=\frac{1+O((\gamma\log^2(1/\gamma))^{1/6})}{4\pi e\gamma},
 \qquad
 1\le \frac{L^{\rm mag}_{\gamma,2}}{L_{\gamma,2}}
 \le 1+O((\gamma\log^2(1/\gamma))^{1/6}).
$$
More explicitly, for an integer $p\ge128$ take
$$
 \frac{2^{-6(p+1)}}{(p+1)^2}<\gamma\le\frac{2^{-6p}}{p^2},
 \quad t=2^{-p},\qquad \rho=2^{76}t .
$$
Then
$$
 \gamma^\gamma e^{-2\gamma}
 \le 4\pi e\gamma L_{\gamma,2}
 \le 4\pi e\gamma L^{\rm mag}_{\gamma,2}\le 1+32\rho ,
 \qquad L^{\rm mag}_{\gamma,2}/L_{\gamma,2}\le 1+64\rho . \tag{1}
$$
The explicit range is deliberately conservative. These intervals tile a punctured neighborhood of zero.

**Scope.** The limit concerns the ratio of two universal suprema. It excludes any fixed fractional magnetic enhancement persisting down to zero in dimension two. It allows a strictly positive enhancement tending to zero. No fixed exponent in the question is resolved by (1). No comparison of moments at the same $V$ is asserted. Theorem 2 in Section 8 also gives a necessary condition on the distribution of binding energies for near equality.

### Strategy

We bound the dimension of negative subspaces directly. Replace the potential by small masses on squares, each charged against the squared average of $f=|u|$. Over a step of logarithmic length $h$, transferring a mass $b$ to a larger square costs approximately the update $b\mapsto b/(1-hb/(2\pi))$. The coefficient comes from the energy of a circular annulus. A square-function estimate keeps this coefficient when all steps act on the **same** function. A random nested grid allows us to set aside masses near the boundaries with a small total cost.

Large accumulated masses are removed by one complex linear constraint each. This is where a bound for the first eigenvalue alone would fail to give the required conclusion. We prove a simultaneous estimate for these constraints even for nested squares. A concave function of the mass accounts for removal, aggregation and the discount in the eigenvalue moment. Its slope at zero gives the factor $1/e$.

### Forms and finite rank

Use the closure from smooth compactly supported tests, $D_A=-i\nabla+A$, and $G=\|D_Au\|_2^2$. All test spaces and their dimensions are complex. The kinetic form is closable since the vector of first-order operators has densely defined adjoint on test vector fields. On tests, $|\nabla |u||\le |D_Au|$ by the chain rule, and the inequality extends by closure. We use the usual min–max principle, the planar Sobolev interpolation inequality, Plancherel's theorem and elementary integration and measure theory. In particular, for fixed $\gamma>0$, Hölder and interpolation give
$$
 \int U|u|^2\le C_\gamma\|U\|_q G^{1/q}\|u\|_2^{2-2/q}.
$$
This gives infinitesimal form boundedness. It bounds the absolute value of any negative variational level raised to $\gamma$ by $C'_\gamma\int U^q$. Let $L_N$ be the magnetic supremum for the first $N$ negative levels, padded by zeros, over $A$ and $0\le U\in L^q$. Thus $L_N<\infty$ without an estimate uniform in $N$. For precision, we define the numerator by the layer integral
$$
 S_N(A,U)=\int_0^\infty \gamma E^{\gamma-1}\min(N,N_A(U,E))\,dE ,
$$
where $N_A(U,E)$ is the negative index of $T_A-U+E$. Finite strictly negative subspaces can be tested on the form core by approximation. Increasing bounded compactly supported simple approximants to $U$ recover this index at each $E>0$ by testing those subspaces. Hence simple compactly supported $U$ suffice for $L_N$. Our bound uniform in $N$ will also imply finite index for $E>0$, so the full moment counts exactly the discrete negative spectrum. Form monotonicity treats signed $V$.

## 2. A linear constraint on a magnetic square

Use axis-parallel squares, write $\ell(Q)$ for side length, $m_Q=\operatorname{avg}_Q f$ for the average of $f$ on $Q$, and let $M$ be the uncentered square maximal operator. We use
$$
 \int(Mg)^2\le 2^{10}\int g^2,\qquad
 |f(x)-m_Q|\le 16\ell(Q) M(|\nabla f|)(x) \quad (x\in Q\ {\rm a.e.}). \tag{2}
$$
Indeed the disjoint square selection with triple dilations gives weak type constant 9 (first cover compact subsets by finitely many squares). Apply it at level $s/2$ to $|g|1_{\{|g|>s/2\}}$ and integrate $2s\,ds$. The second inequality follows by telescoping averages down the dyadic descendants containing $x$, using
$\operatorname{avg}_Q|f-m_Q|\le 2\ell(Q)\operatorname{avg}_Q|\nabla f|$, by integrating along the two coordinate segments. All square families used at once can be taken countable.

**Lemma 1.** For each $Q$ one complex linear condition on $u$ suffices to ensure
$$
 m_Q\le 2^{10}\ell(Q)\operatorname{avg}_Q |D_Au| .
$$
For any collection of such constrained squares of dyadic side lengths, disjoint at each length,
$$
 \sum_Q m_Q^2\le 2^{34}G . \tag{3}
$$

*Proof.* Rescale to the unit square, scaling the connection with it. For any test $v$,
$$
 \||v|-\operatorname{avg} |v|\|_2\le 4\int |D_Av|.
$$
In fact $\|w\|_2^2\le(\|w\|_1+\|\partial_1 w\|_1)(\|w\|_1+\|\partial_2 w\|_1)$ follows by bounding $|w|$ on horizontal and vertical lines and multiplying. Apply this to the centered modulus using the preceding $L^1$ Poincaré bound. In this local argument the tests are restrictions to the square of global smooth compactly supported functions, with no boundary condition on the square. All norms, averages and integrals until the rescaling back are on the unit square.

If there is a test $z$ with mean modulus one and $\int |D_Az|<2^{-10}$, impose $\int_Q\bar z u=0$. Otherwise the claimed inequality already holds. Suppose a violating $u$ also has mean modulus one by normalization. For $v=z,u,z+u,z+iu$, the $L^2$ deviation of $|v|$ from its mean is at most $1/128$, and that mean is at most two. Hence
$\||v|^2-\operatorname{avg}|v|^2\|_1<1/16$ by factoring the difference from the squared mean and adding the variance. Polarization using the two sums and orthogonality gives $\int|\bar z u|\le 3/16$. But the two individual deviations from one give $\int |z||u|\ge1-1/128^2$, a contradiction.

Rescale back and put $P=M(|D_Au|)$. On a constrained square, (2) gives $f\le 2^{11}\ell(Q)P$ a.e. Jensen gives $m_Q^2\le\ell(Q)^{-2}\int_Q f^2$. At fixed $x$ with $f(x)>0$, the sum of inverse squared sides is bounded by $(4/3)(2^{11}P(x)/f(x))^2$ by the geometric series. Integrating and using (2) proves (3). This argument permits arbitrary nesting. $\square$

## 3. An estimate for simultaneous changes of scale

Fix $n\ge1$, $R=2^n$, and $0\le k\le n$. For each $l=R^j$, $j\in\mathbb Z$, take disjoint squares $P$ of side $L=2^k l$, each with a chosen subsquare $C$ of side $l$. No relation between different levels is needed here. For $0<\delta\le 1/4$ suppose the center of $C$ has distance at least $\delta L$ from the boundary of $P$. We also allow the unrestricted case, with no condition on the center. Write
$$
 d_P=(m_C-(1+\eta)m_P)_+,\qquad 0<\eta\le1.
$$

**Lemma 2.** For a nonnegative $f\in H^1(\mathbb R^2)$, in the interior case,
$$
 \left(\sum_{j,P}d_P^2\right)^{1/2}
 \le \left[\sqrt{\frac{k\log 2}{2\pi}}+
 2^{26}\sqrt{1+\log_2(1/\delta)+\log_2(1/\eta)}\right]\|\nabla f\|_2. \tag{4}
$$
In the unrestricted case one may use just
$2^{26}\sqrt{1+k+\log_2(1/\eta)}$ as coefficient. The chosen child may maximize its mean over any nonempty subcollection.

*Proof.* At each level split $f=w+v+z$ by Fourier radii
$$
 |\xi|\le 1/L,\qquad 1/L<|\xi|\le 1/l,\qquad |\xi|>1/l ,
$$
with differentiation multiplier $i\xi$. All three functions depend on the level. We estimate the three contributions in the sequence norm $\ell^2(j,P)$. Write $F_0=\|\nabla f\|_2$ and $D_P g=\operatorname{avg}_C g-\operatorname{avg}_P g$. We will use
$$
 d_P\le |D_P z|+|D_P v|+(|D_P w|-\eta m_P)_+ .
$$

**High frequencies.** The means of $z$ on either selected children or parents have squared sum at most $\sum_j l^{-2}\|z\|_2^2\le 2F_0^2$, by disjointness and summing the geometric weights at fixed $\xi$. The difference costs at most $3F_0$ in norm.

**Middle frequencies.** The bands for $v$ are disjoint over $j$, so $\sum_j\|\nabla v\|_2^2\le F_0^2$. Let $a(s)$ be the circle mean of $v$ about the center of $C$. Radial integration and Cauchy–Schwarz give
$$
 |a(s)-a(r)|\le\sqrt{\frac{\log(s/r)}{2\pi}}\,
 \|\nabla v\|_{L^2(r<|x-x_C|<s)}\qquad (r<s).
$$
The mean on $C$ differs from $a(l)$, and that on $P$ from $a(L)$, each by at most $2^8\|\nabla v\|_{L^2(5P)}$. For either side $s=l,L$, compare first with the disk mean of radius $s$ by subtracting the mean of the square of side $4s$ about $x_C$. This square contains both sets and lies in $5P$. The $L^1$ Poincaré bound from (2) and Cauchy–Schwarz cost at most $2(16+16/\pi)$ times that local gradient norm. Comparing disk and circle then costs at most one by integrating the radial estimate against $2r\,dr/s^2$.

Take the annulus from $l$ to $\delta L$ when nonempty. It is inside $P$, hence its contribution in sequence norm is at most $\sqrt{k\log 2/(2\pi)}F_0$. The remaining radii cost at most $5\sqrt{\log(1/\delta)/(2\pi)}F_0$ by the overlap bound 25 a.e. for $5P$ at each level. Indeed for a point in those open dilates the centers lie in a square of side $5L$ and are $L$-separated in supremum norm. Without the interior condition, use the latter argument on the entire annulus with $\log(L/l)=k\log 2$. These estimates are valid for the band functions, which are smooth.

**Low frequencies.** Simply summing the squared slopes of smooth low frequencies across all small scales need not converge. We use positivity and the small allowed relative increase $\eta$. Define
$$
 e_P=\operatorname{avg}_P |f-w|+4L^2\sup_P|\nabla^2 w|.
$$
With Euclidean tensor norms we have $\sum e_P^2\le 2^{12}F_0^2$. For the first term use the high frequency argument with $L$ replacing $l$. For the second, two applications of the one-dimensional fundamental theorem give
$$
 \sup_P |g|\le \operatorname{avg}_P (|g|+L|\partial_1g|+L|\partial_2g|+L^2|\partial_{12}g|).
$$
Apply to $g=\nabla^2w$, square, sum over $P$, and use $L|\xi|\le1$ to bound $\sum_P L^4\sup_P|g|^2$ at this level by $16L^2\|\nabla^2 w\|_2^2$. Summing in $j$ costs at most $32F_0^2$ by the geometric series.

Let $a$ now denote the affine Taylor polynomial of $w$ at the center of $P$. Both $\sup_P|w-a|$ and $\operatorname{avg}_P|f-a|$ are bounded by $e_P$. An affine function centered at its mean has supremum in absolute value at most six times its mean absolute value, by computing its second moment. Indeed for slope $\xi$ the centered supremum squared is at most $L^2|\xi|^2/2$, while the second moment is $L^2|\xi|^2/12$. With $U_P=L\operatorname{avg}_P|\nabla f|$ and $m=m_P$, one gets
$$
 |\operatorname{avg}_C w-\operatorname{avg}_P w|\le16e_P+16\min(m,U_P).
$$
Indeed the mean oscillation of $a$ is at most $2e_P+\operatorname{avg}_P|f-m|$, and the last term is at most $2\min(m,U_P)$. Deducting $\eta m$ leaves at most $16 e_P+16\min(m,U_P)1_{\{U_P\ge\eta m/16\}}$ for the positive part.

For clarity, the squared sum of the last minimum with its indicator is bounded by
$$
 2^{20}(1+\log_2(1/\eta))F_0^2. \tag{5}
$$
For $m>0$, put $b=\min(m,U_P)$. Bound $b^2$ by $2\operatorname{avg}_P 1_{\{f\ge m/2\}} f b^2/m$. With $Y=M(|\nabla f|)$ we have $U_P\le LY$ and $f\le m+16LY$. Thus on the indicated set $fb^2/m\le\min(2f^2,17L^2Y^2)$. On active squares $f\le32LY/\eta$. At fixed $x$ with $f,Y>0$, the sides between $\eta f/(32Y)$ and $f/Y$ number at most $6+\log_2(1/\eta)$. For larger sides sum $2f^2/L^2$ geometrically. The zero cases contribute zero. More explicitly, with $s=\log_2(1/\eta)$, the integrated upper bound is $2[17(6+s)+8/3]\int Y^2$, which gives (5) by (2).

The triangle inequality for the three contributions proves (4) and the unrestricted estimate, with room in the displayed constants. $\square$

## 4. Parameters and the mass function

Use $p,t,\gamma,\rho$ from (1). Set
$$
 \begin{gathered}
 n=p/t^2,\quad R=2^n,\quad h=n\log 2,\quad a=2\gamma h,\quad
 \eta=t^{10},\quad \delta=\zeta=t^{16},\\
 H=(1+16\rho)h/(2\pi),\qquad
 \beta=(1-\rho)a/H,\qquad B=32\gamma/t .
 \end{gathered} \tag{6}
$$
Here $n$ is integral. In particular
$$
 \begin{gathered}
 \gamma>t^6/(256p^2),\quad t^5\le a\le 2t^4/p\le t,\quad
 2\eta\le\rho a/2,\quad 0<\rho\le 2^{-52},\\
 8\gamma\le\beta\le16\gamma,\qquad 2/t\le B/\beta\le4/t,\qquad
 HB\le 32t^3/p,\quad (1+t)\zeta<B,\quad 4B<1/2 .
 \end{gathered} \tag{7}
$$
These follow from $256pt\le1,\ 1/2<\log 2<1,\ 3<\pi<4$. Below we use $e^a\zeta^{-\gamma}\le1+4t$, since $a+16p\gamma\log2\le2t$.

For $x\ge0$ define
$$
 F(x)=
 \begin{cases}
 x/e& 0\le x\le1,\\
 \exp(-1/x)&x>1 .
 \end{cases}
$$
It is increasing, concave and $C^1$, with second derivative $\exp(-1/x)(1-2x)/x^4$ on $x>1$. Thus $F$ is subadditive and $F(cx)\le cF(x)$ for $c\ge1$. Also $x^2F'(x)\le F(x)$ on both pieces. Along $x(s)=x/(1-sx)$, integration yields $F(x(s))\le e^s F(x)$ up to the pole. Therefore for a surviving mass $0\le b<B$, the update
$$
 c(b)=\frac{(1+\eta)^2 b}{1-Hb}
 \quad\text{satisfies}\quad
 c(b)\le2B,\qquad
 e^{-a}F(c(b)/\beta)\le e^{-\rho a/2}F(b/\beta). \tag{8}
$$
Indeed take $s=H\beta=(1-\rho)a$ and use (7). A mass $b\ge B$ has $F(b/\beta)\ge e^{-\beta/B}$, so a charge of one unit is covered by $e^{\beta/B}F(b/\beta)$.

Two consequences of Lemma 2 will be used. At $k=n$ with the interior condition,
$$
 \sum d_P^2\le(1+\rho)\frac h{2\pi}G . \tag{9}
$$
The error relative to the leading square root in (4) is bounded by $2^{26}\sqrt{27p\cdot16/n}\le2^{31}t$. Without any interior condition, for each fixed $0\le k\le n$,
$$
 \sum d_P^2\le 2^{58}nG , \tag{10}
$$
since $1+n+10p\le 3n$.

## 5. Constructing the squares and the residual potential

Take $U$ bounded, nonnegative and simple with compact support, $I=\int U^q>0$. The following construction is independent of the test function and spectral threshold. The scales are $l=R^j$.

**Initial allocation.** At $U(x)>0$ assign $x$ to the unique scale $l$ with
$$
 \zeta/R^2<U(x)l^2\le\zeta .
$$
Write $U_j$ for $U$ on that set and zero elsewhere. There are finitely many such levels. Use a grid of side $l$ starting at the smallest allocated scale. At each step choose the grid of side $Rl$ by independently choosing one of the $R^2$ possible offsets in units of $l$, so it groups $R$ by $R$ old squares. Use half-open cells. Let
$b^0_Q=(1+t)\int_Q U_j$ on the $l$-grid. From (2) and $U_j l^2\le\zeta$ on disjoint allocation sets,
$$
 \int U f^2\le \sum_{j,Q} b^0_Q m_Q^2+2^{20}t^{15} G . \tag{11}
$$
Here we used $(r+s)^2\le(1+t)r^2+(1+1/t)s^2$. Write
$$
 J_j=l^{-2\gamma}\sum_Q F(b^0_Q/\beta),\qquad
 J=\sum_j J_j\le \frac{(1+t)e^a\zeta^{-\gamma}}{e\beta} I . \tag{12}
$$
Indeed $F(x)\le x/e$ and $l^{-2\gamma}\le R^{2\gamma}\zeta^{-\gamma} U(x)^\gamma$ on the assigned set. Here $J$ is deterministic even though the grid is random. We have $b_Q^0\le(1+t)\zeta\le\beta$ since $p^2t\le1$ and $\beta>t^7/32$. Thus all the fresh masses use the linear branch.

**One step.** Each $l$-square $Q$ starts with mass $b_Q=b^0_Q$ plus the mass carried from the preceding level (initially zero). Ignore zero masses.

1. Remove each $b_Q\ge B$ and record its square as a constraint at step $j$. This is a removal at depth index $k=0$.
2. Of the remaining squares, set aside any whose center is at distance less than $\delta Rl$ from the boundary of its new parent of side $Rl$. Add $b_Q l^{-2}1_Q$ to a potential $W_j$ for each such square. Its mass takes no further part in the construction.
3. Within each parent, group the remaining leaves by successive dyadic subdivisions read from small to large, $k=1,\ldots,n$. At a square $P$ of side $2^k l$, sum the masses still present. If the total reaches $B$, record $P$ as a constraint at step $j$, removing that group of leaves. At $k=n$, if the remaining total $b$ in the parent is positive and below $B$, carry $c(b)$ from (8) to the next level in that parent.

Every removed group has total mass at most $4B$. This follows from the four children, and at $k=0$ from $b^0_Q\le(1+t)\zeta$ and (8). For any fixed grid realization the construction terminates. After the last allocation only finitely many positive masses remain. Each surviving step increases the smallest positive mass by at least the factor $(1+\eta)^2$, until none remain. The starting level and number of occupied cells are finite, and the positive initial cell masses have a positive minimum. We may equivalently continue with zero masses. Put $W=\sum_j W_j$, a bounded compactly supported simple function for each realization.

**Accounting for removals.** Let $K_j$ count the constraints recorded at step $j$ and $\mathcal B_j=l^{-2\gamma}\sum_Q F(b_Q/\beta)$ just after adding the fresh masses. For each group of leaves with total $b$, the original sum of their $F(b_Q/\beta)$ is at least $F(b/\beta)$. A removed group costs at least $e^{-\beta/B}$ of this sum. The surviving groups and removed groups use disjoint leaves, even when their squares are nested. Using (8), $(Rl)^{-2\gamma}=e^{-a} l^{-2\gamma}$, and subadditivity at the fresh addition gives
$$
 \mathcal B_{j+1}\le J_{j+1}+r(\mathcal B_j-e^{-\beta/B}l^{-2\gamma}K_j),
 \qquad r=e^{-\rho a/2}.
$$
For the initial $j$, $\mathcal B_j=J_j$. In particular, using also the weaker recurrence with $r=1$ and summing,
$$
 \sum_j l^{-2\gamma}K_j\le e^{\beta/B}J,\qquad
 \sum_j \mathcal B_j\le \frac{4}{\rho a}J . \tag{13}
$$
The factor $l^{-2\gamma}$ is evaluated at the **starting** side of this step for every group removed in it.

**Accounting for the boundary.** Conditioned on the grids through the current scale, each surviving leaf center has probability at most $4(\delta+1/R)\le8\delta$ of being set aside, by counting rows and columns. Here $n\ge16p$. No independence between cells is needed. For $0\le b<B$,
$b\le 16(\beta/t)F(b/\beta)$ by the two branches and (7). Consequently, for the information $\mathcal G_j$ through the current grid,
$$
 \mathbb E\left[l^{-2\gamma}\int W_j\mid\mathcal G_j\right]
 \le 8\delta\, l^{-2\gamma}\sum_{Q:\,b_Q<B} b_Q
 \le 128\delta(\beta/t) \mathcal B_j.
$$
Taking expectations and summing with (13) yields
$$
 \mathbb E\sum_j l^{-2\gamma}\int W_j
 \le \frac{512\delta\beta}{t\rho a}J.
$$
For a fixed point add the $W_j$ from coarse to fine. The cumulative value upon adding level $l$ is at most $2B/l^2$ since $W_j\le B/l^2$. The mean value theorem for $s^q$ gives $W^q\le 2\sum_j l^{-2\gamma} W_j$ because $q<2,\ 2B<1$. By (12) and (7),
$$
 \mathbb E\int W^q\le \frac{2^{12}\delta}{t\rho a} I
 \le t^8 I . \tag{14}
$$
The last step uses $\delta=t^{16},\,a\ge t^5,\,\rho=2^{76}t$. Fix a grid with $\int W^q\le t^8 I$. The estimates (13) hold for that grid.

## 6. The energy estimate and negative index

For a threshold $E>0$ process only the steps $l<E^{-1/2}$. At each recorded square of those steps impose the single homogeneous condition of Lemma 1. We estimate (11) on the common kernel. At step $j$, incoming terms have the form $\sum_Q b_Q m_Q^2$. The terms set aside in step 2 of the construction are bounded by $\int W_j f^2$ by Jensen.

In any removed or surviving group, let $C$ be the participating leaf with largest mean and $P$ the group square. Its incoming sum is bounded by
$$
 b\,[(1+\eta)m_P+d_P]^2
$$
for total mass $b$ of the group. For a surviving group $b<B$, Cauchy–Schwarz with weights $1-Hb,Hb$ bounds this by
$$
 c(b)m_P^2+H^{-1}d_P^2 .
$$
All its participating leaves passed the center condition at $k=n$. Hence by (9) the sum of the second terms over **all** such transfers costs at most $(1+\rho)G/(1+16\rho)$.

For a removed group, including $k=0$, the bound is $8B[(1+\eta)^2m_P^2+d_P^2]$. For each fixed $k$ the squares have disjoint interiors at each scale and distinct sides across different steps. Thus (3) and (10) give a total cost at most
$$
 8B(n+1)(4\cdot 2^{34}+2^{58}n)G
 \le 2^{63}Bn^2 G\le 2^{68}tG . \tag{15}
$$
In particular there is no factor equal to the number of steps. The summation over depth indices allows for the same side length to arise at the end of one step and the beginning of another.

Substituting the transfers successively leaves at the first unprocessed level of side $l_*\ge E^{-1/2}$ at most $2B l_*^{-2}\|u\|_2^2$ from carried masses by Jensen. Fresh terms there and at larger scales cost at most $2(1+t)\zeta l_*^{-2}\|u\|_2^2$ in total, since $b_Q^0\le(1+t)\zeta$. If no step was processed use the lowest allocation level as $l_*$. This terminal bound is at most $E\|u\|_2^2/2$. Combining (11), (15) and the surviving transfers gives
$$
 \int U |u|^2\le(1-\rho)G+\frac E2\|u\|_2^2+\int W |u|^2, \tag{16}
$$
since $(1+\rho)/(1+16\rho)+2^{68}t+2^{20}t^{15}\le 1-\rho$.

Intersect a finite strictly negative test subspace for $T_A-U+E$ with the kernel of these conditions. By (16) the intersection is strictly negative for $\rho T_A-W+E/2$. Therefore
$$
 N_A(U,E)\le\sum_{j:\ l<E^{-1/2}} K_j
       +N_A(W/\rho,E/(2\rho)).
$$
This step uses linear conditions on $u$, even though the estimates on averages were nonlinear in $u$. A recorded constraint at step $j$ enters for $0<E<l^{-2}$ and contributes $l^{-2\gamma}$ after integration. The remainder is integrated using the variable $E/(2\rho)$. Since $\min(N,b+c)\le b+\min(N,c)$ for nonnegative $b,c$, (13) and (14) yield
$$
 S_N(A,U)\le e^{\beta/B}J+
 (2\rho)^\gamma L_N\int (W/\rho)^q
 \le \frac{e^{\beta/B}(1+t)e^a\zeta^{-\gamma}}{e\beta} I
       +\frac{2t^8}{\rho}L_N I . \tag{17}
$$
This is why no previously sharp magnetic estimate is required to control the boundary.

Take the supremum. The coefficient to absorb is at most $t$, and $L_N$ is finite. Using (6)–(7) and $\beta/B\le t/2$ gives
$$
 4\pi e\gamma L_N\le
 \frac{(1+16\rho)(1+t)^2(1+4t)}{(1-\rho)(1-t)}
 \le 1+32\rho .
$$
This proves the upper bound by monotone convergence as $N\to\infty$. In particular $E^\gamma N_A(U,E)$ is bounded by the full layer integral for every $E>0$. Thus every spectral projection strictly below $-E$ has finite rank, justifying the eigenvalue formulation.

## 7. Lower bound, rate and limitations

Take $A=0,\ U=4\gamma 1_{\{|x|\le1\}}$ and $R_0=\exp(1/(2\gamma)+1)$. A test equal to one on the disk, then $\log(R_0/|x|)/\log R_0$ out to $R_0$, then zero, has kinetic energy $2\pi/\log R_0$ and squared norm at most $\pi R_0^2$. The excess of potential energy over kinetic is $8\pi\gamma^2/(1+2\gamma)$. Hence the lowest eigenvalue has absolute value at least $4\gamma^2/R_0^2$. Raising to $\gamma$ and dividing by $\pi(4\gamma)^q$ gives the left endpoint in (1). Since $\gamma(2+\log(1/\gamma))\le t$ by the range in (1), this endpoint is at least $1-t$. Division gives the claimed ratio. Finally $t^6<256\gamma p^2$ and $p\le\log_2(1/\gamma)/6$, proving the asymptotic rate.

The estimate is uniform even if both potentials vary with $\gamma$. The discarded terms in (16) and the losses in (17) prevent a conclusion of exact equality at positive $\gamma$. The remaining question is whether equality holds throughout $0<\gamma<3/2$ for $d=2$ and $0\le\gamma<3/2$ for $d\ge3$, or whether at least one of these pairs has strict inequality.

## 8. Stability on the logarithmic energy scale

The construction gives information even when neither the depths of the wells nor the bound state energies are tight on a common scale. We state it separately to distinguish a near-equality conclusion from the leading coefficient in (1).

**Theorem 2.** Use the parameters of (1) and an arbitrary admissible $A,V$ in dimension two, $U=V_-$, $0<I=\int U^q<\infty$. Denote the negative eigenvalues by $-\lambda_i$, with $\lambda_i>0$ counted with multiplicity. Define two finite measures on $\mathbb R$ by
$$
 \mu=\frac1I\int_{\{U>0\}} U(x)^q\,\delta_{\gamma\log U(x)-1}\,dx,
 \qquad
 \nu=\frac{4\pi e\gamma}{I}\sum_i\lambda_i^\gamma\,\delta_{\gamma\log\lambda_i}.
$$
Write $\Delta=1+64\rho-\nu(\mathbb R)$, so $\Delta\ge32\rho$ by (1). Then
$$
 \sup_{\|\phi\|_\infty\le1,\ {\rm Lip}(\phi)\le1}
 \left|\int \phi\,d(\nu-\mu)\right|\le 12\sqrt{\Delta}. \tag{18}
$$
In particular, if $\gamma\downarrow0$ and the moment divided by $L^{\rm mag}_{\gamma,2} I$ tends to one, this distance tends to zero. For example, if $U$ takes just one positive value $u_0$, then the normalized spectral mass outside any fixed neighborhood of $\gamma\log u_0-1$ tends to zero along such a sequence. This follows by testing the distance to that center capped at one. This result compares distributions, without prescribing where any particular eigenfunction is localized.

*Proof.* First take $U$ simple and compactly supported, with $V=-U$. Fix the grid of (14). Put $T_j=-2\gamma\log(R^j)$, $C_0=4\pi e\gamma/I$, and
$$
 \tau=C_0\sum_j K_j e^{T_j}\delta_{T_j}.
$$
We first relate this measure to the potential, then to the spectrum.

### 8.1. How a unit charge is distributed

Regard each initial mass as the integral of $(1+t)U(x)\,dx$. At an aggregation retain the decomposition by point of origin, and at a transfer multiply every part by the common ratio
$$
 g(b)=c(b)/b=(1+\eta)^2+Hc(b).
$$
At a removal distribute the unit charge in proportion to the component masses then present. At a boundary discard distribute no charge. Each input follows a unique path. Write $i=i(x)$ for the initial level of $x$, and $j=j(x)$ for the step of removal. For discarded inputs set $j=i$ by convention and give them weight zero. Use $m=j-i,\ D=ma$ and $X=\gamma\log U(x)$. Then $0\le T_i-X\le 2t$ by (6) and the allocation rule.

For a path ending in a removal let $b_*\ge B$ be the total of that group. Denote its successive pre-transfer group masses by $b_0,\ldots,b_{m-1}$ and write $g_s=g(b_s)$. With $r_0=(1+\eta)^2$ we have
$$
 \frac{\prod_{s=0}^{m-1}g_s}{b_*}
 =\frac{r_0^m}{b_*}
   +H\sum_{s=0}^{m-1} r_0^s
        \frac{c(b_s)\prod_{k=s+1}^{m-1}g_k}{b_*}
 \le r_0^m(1/B+Hm). \tag{19}
$$
The identity telescopes the product against $r_0^m$. Each fraction in the sum is at most one since all of the carried group continues along the path, and every later aggregation adds nonnegative mass. The empty product case also satisfies (19).

Put $dP=U^q dx/I$, a probability measure. By the charge distribution just defined, $\tau$ is the pushforward of $w\,dP$ under $x\mapsto T_j$, with weight zero for discards and otherwise
$$
 w=4\pi e\gamma(1+t)\exp(T_i-X-D)
       \frac{\prod_{s=0}^{m-1}g_s}{b_*}.
$$
In particular, with $f_*(D)=D e^{1-D}$,
$$
 0\le w\le f_*(D)+32\rho . \tag{20}
$$
To see this, (19), $2\eta\le\rho a/2$, $4\pi\gamma/B\le t/2$, and $4\pi\gamma H/a=1+16\rho$ give
$$
 w\le (1+t)e^{2t}e^{1-(1-\rho/2)D}
          [t/2+(1+16\rho)D].
$$
Use $f_*\le1$ and
$$
 D e^{1-(1-\rho/2)D}-f_*(D)
 \le (e\rho/2)D^2 e^{-D/2}\le6\rho ,
$$
since the maximum of $D^2e^{-D/2}$ is $16/e^2\le4$. Thus the excess is at most
$(1+6t)[3t/2+(1+16\rho)(1+6\rho)]-1\le32\rho$.
Also, integrating $f_*'(D)=(1-D)e^{1-D}$ between $D$ and one, restricting to $[0,2]$ if necessary, gives
$$
 1-f_*(D)\ge \tfrac16\min(|D-1|,1)^2 . \tag{21}
$$

### 8.2. From the index bound to the energy distribution

For a measure $\sigma$ write
$$
 d\widehat\sigma(y)=\left(\int_{z>y}e^{y-z}\,d\sigma(z)\right)dy .
$$
This map preserves total mass for positive measures. The density for $\widehat\nu$ is $C_0 e^y N_A(U,\exp(y/\gamma))$, and that for $\widehat\tau$ is $C_0 e^y\sum_{j:T_j>y}K_j$. By the negative-index estimate in Section 6,
$\widehat\nu\le\widehat\tau+\omega$, where $\omega$ is positive of mass at most $(2t^8/\rho)(1+32\rho)\le t$ by (14), (17) and (1). Denote the total masses by $|\nu|,|\tau|$. By (20), $|\tau|\le1+32\rho$, and the preceding domination gives $|\tau|\ge|\nu|-t$. Thus
$$
 \|\widehat\nu-\widehat\tau\|_{\rm TV}
 \le |\tau|-|\nu|+2t\le\Delta,\qquad
 0\le\int(1+32\rho-w)\,dP\le\Delta ,
$$
where TV is the full variation norm. For every bounded Lipschitz test,
$\int\phi\,d\sigma=\int(\phi+\phi')\,d\widehat\sigma$ by integrating the derivative of $e^y\phi(y)$ up to $z$ and applying Fubini. Consequently the tests in (18) distinguish $\nu,\tau$ by at most $2\Delta$.

By (20)–(21), $\int|1-w|dP\le 2\Delta$ and $\int\min(|D-1|,1)^2 dP\le6\Delta$. Since $T_j=T_i-D$, for the same tests
$$
 \left|\int\phi\,d(\tau-\mu)\right|
 \le\int |w-1|dP+\int|\phi(T_j)-\phi(X-1)|dP
 \le 2\Delta+2t+2\sqrt{6\Delta}.
$$
Adding the two bounds gives (18) for $\Delta\le1$, and for larger $\Delta$ the total masses alone suffice.

For general $U$ first keep $V=-U$ and take the increasing approximations from Section 1. The potential integrals converge by domination. Each ordered binding energy increases to its limit by min–max, padding by zeros, and the summable sequence of limiting $\gamma$-powers from (1) dominates the spectral sums. This passes (18) to the limit. For signed $V$, one can pass the **index domination** directly by using approximants to $U$ in the operators $T_A+V_+-U_{\rm approx}$. Indeed $V_+$ is fixed, (16) only improves, and the same increasing-index and dominated-convergence arguments apply. $\square$

## 9. Relation to the literature and verification

The [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-001620/) and [survey, §4.5](https://arxiv.org/abs/2203.06051) distinguish the sharp-constant problem from a comparison at fixed scalar potential. [The flux and lifting preprint](https://zenodo.org/records/24632317) addresses fixed-potential comparisons and lifting. The [earlier discussion of small moments, §4.5](https://arxiv.org/abs/2007.09326) concerns the nonmagnetic problem. The [planar small-exponent preprint, Theorem 1.1 and Lemma 4.3](https://arxiv.org/abs/2612.36743) proves much more in the nonmagnetic case, including exact one-particle optimality for sufficiently small positive moments. The disk test above is a direct way to obtain the familiar leading lower bound. See also the [one-particle asymptotics](https://arxiv.org/abs/2611.21347) and the distinct [higher-dimensional compensated lifting result](https://arxiv.org/abs/2612.37724). None of these research results is an input to the upper bound. Its proposed contribution is the matching **unrestricted magnetic** leading coefficient and quantitative rate, through a simultaneous scale estimate and a concave mass update. The additional logarithmic distribution estimate in (18) follows by tracking the origins of each unit charge.

The accompanying exact checker audits scalar inequalities, a finite instance of the aggregation rules, and the final bounds. The analytic proof, including the estimates in function spaces, the choice of constraints, and min–max, is for human review. No formal proof of the full card or of these analytic steps is claimed.

