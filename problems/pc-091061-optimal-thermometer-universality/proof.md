# PC-91061 · Universality of the scaled counting law for optimal thermometers

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result and strategy

**Yes.** For a finite nonnegative measure $\mu$ on $`[0,\infty)`$ write
$`Z_\mu(s)=\int e^{-sx}\,d\mu(x)`$ and $`F_\mu(s)=s Z_\mu(s)`$.
There is exactly one nonzero finite nonnegative measure $`\mu_*`$ of least mass subject to

```math
 (\log F_\mu)''\ge0\quad(s\ge1),\qquad F_\mu(+\infty)=1.             \tag{1}
```

For every admissible sequence with $B\to\infty$ and $`d/d_*(B)\to1`$ we prove

```math
 \frac1d\sum_{i=1}^d \delta_{E_i/B}\ \Longrightarrow
 \pi=\frac{\mu_*}{\|\mu_*\|},
```

where $`\|\cdot\|`$ denotes total mass for positive measures. This specifies the law without a numerical fit to its atoms.

The [problem's accompanying note, pinned revision](https://github.com/DelicateNorman/thermometer-energy-distribution/blob/5ab2a5989113762aad63663f0f9c2c2162de8292/proof.tex) proposes the reduction to (1), the endpoint matching construction, local separation and atomicity. Sections 1–2 below give the details needed here. The new issue is **uniqueness**. At a temperature where a mixture saturates its variance constraint, the derivative of a ratio of partition sums has a zero of multiplicity at least two. These zeros can escape to infinity. We derive a global weighted identity supported on the contact set, interpolate at the double zeros, and use that identity to localize the error to a shrinking energy scale. A sign-change argument makes the interpolation weight unimodal. Its mode selects one energy cutoff, which controls the error even for differences of optimizers with irregular atomic weights.

Throughout, measures live on $`[0,\infty)`$. Implicit constants in estimates are independent of the running truncation indices. Primes on functions of $s$ always denote differentiation in $s$.

## 1. From finite probes to (1)

A finite probe has $d$ levels counted with multiplicity, shifted to minimum zero. Write $`d_*(B)`$ for the least $d$ with $C(T)=\mathrm{Var}_T(E)/T^2\ge1$ throughout $1\le T\le B$. For a counting measure $\nu$, including multiplicities, the logarithmic temperature score is $u(E-\mathbb E_u E)$ with $u=1/T$. The elementary identities

```math
 u^2(\log F_\nu)''=u^2\mathrm{Var}_u(E)-1,\qquad
 L_t F:=F''-2tF'+t^2F=F\big((\log F)''+(t-(\log F)')^2\big)       \tag{2}
```

show that the variance constraint is equivalent to linear inequalities $L_t F\ge0$ for all real $t$. Here the tilted law is $e^{-uE}d\nu(E)/Z_\nu(u)$. The same calculus applies to measures with the requisite exponential moments, by differentiation under the integral.

Let $b$ be the infimum in (1). Let $a$ be the infimum of $`A=F_\nu(0+)<\infty`$ for locally finite counting measures containing zero, with finite $Z_\nu(u)$ for all $`u>0`$ and $\log F_\nu$ convex on $(0,1]$. For every such cold measure, $f=F_\nu$ satisfies

```math
 (\log f)'(u)\le(\log f)'(1)\le1,\qquad e^{-1}\le f(u)\le A e^u .
```

Indeed $f(1)\ge1$ and $e^{-u}f(u)$ is nonincreasing. On $[1/B,1]$ the same argument gives $e^{-1}\le f_B(u)\le (d/B)e^u$ for finite admissible spectra. At the hot end $g=F_\mu$ is nonincreasing and at least one by convexity of its logarithm and its limit. Thus $b\ge1$.

Both classes are nonempty. For the cold class take energies $0,2h,3h,\ldots$ with $h=1/10$. In $z=hu$, $y=e^{-z}$, the partition sum is $D/(1-y)$ with $D=1-y+y^2$. For $`0<z\le1/10`$, $9/10\le y\le1$ and

```math
 D D''-(D')^2=-y+4y^2-y^3\ge 31/25,\qquad 0<D\le1
```

(the derivatives here are in $z$). The other contribution to the log curvature in $z$ is $1/(4\sinh^2(z/2))-1/z^2\ge-1/12$. Indeed $\sinh^2 w$ has coefficients $2^{2k-1}/(2k)!$ at $w^{2k}$ for $k\ge1$, with successive ratio at most $1/3$, so it is at most $w^2/(1-w^2/3)$ here. The limit $A$ is $1/h$.
For the hot class use

```math
 \mu_0={\bf1}_{[0,4]}\,dx+3\delta_4,\qquad k(s)=1+(3s-1)e^{-4s}.
```

We have $k\ge1$ and $(\log k)''\ge((\log k)')^2$ on $`[1,\infty)`$. In fact $k'=(7-12s)e^{-4s}$ and $k''=(48s-40)e^{-4s}$. For $z=s-1\ge0$, $2(5+12z)^2\le8e^{4s}$ by $e^4\ge13$ and $e^{4z}\ge1+4z+8z^2$. Thus $k k''\ge2(k')^2$.

### Compactness and the lower bound

Bounded cold costs imply locally bounded counts by the Laplace bound. A subsequence converges vaguely to a counting measure containing zero (one can extract the ordered levels in $[0,\infty]$). At each fixed $`u>0`$ the transforms and their first two derivatives converge, by bounding the tails with $Z(\min(u/2,1))$. The bounds above pass to the limit, giving attainment of $a$ along a minimizing sequence. For a hot minimizing sequence, bounded mass gives vague subsequential compactness, for instance by compactifying at infinity. Laplace integrals and derivatives converge for $`s>0`$. The limit has $g\ge1$ for $s\ge1$, with $\log g$ convex. As $`g(s)\le s\|\mu\|`$, its log slope cannot ever be positive. Its limit is therefore finite and at least one. Dividing by that limit gives a competitor, forcing the limit to equal one and the mass to equal $b$.

For any admissible sequence with $B\to\infty$, $`d/B\to D<\infty`$, take simultaneous vague limits $\nu$ of the counting measures and $\lambda$ of

```math
 \lambda_B=B^{-1}\sum_i\delta_{E_i/B},\qquad F_{\lambda_B}(s)=f_B(s/B).
```

The cold bounds apply at every fixed $u\in(0,1]$ eventually. The limiting cold cost $A$ is finite. For $s\ge1$, $`0<u\le1`$, monotonicity of $e^{-u}f_B(u)$ gives $`F_\lambda(s)\ge e^{-u}F_\nu(u)`$. Thus $F_\lambda$ has convex logarithm on $`[1,\infty)`$ and, as above, decreases to some $\ell\ge A$. Consequently

```math
 D\ge\|\lambda\|\ge b\ell\ge ba.                                  \tag{3}
```

Equality implies convergence of masses, hence weak convergence on the extracted subsequence, with $\lambda/a$ a minimizer of (1).

We will use a local consequence of the transform limits. As $L\to\infty$ the measures $`\nu(L\,dx)/L`$ converge vaguely to $`A\,dx`$, and as $r\downarrow0$, $`\mu(r\,dx)/r`$ converge vaguely to $dx$ for any feasible hot measure. The notation means evaluation on dilated sets followed by division. The Laplace integrals at every $`t>0`$ tend to $A/t$ and $1/t$, respectively. Bounds at $t/2$ control tails and give local compactness. Uniqueness follows by weighting with $e^{-x}$, pushing forward by $x\mapsto e^{-x}$ and using polynomial density on $[0,1]$. In particular $`\mu([0,r])\sim r`$, also with an open right endpoint.

### Matching and the upper bound

Fix minimizers $\nu,\mu$ and write $g=F_\mu$. Work in $x=E/B$ with mass $1/B$ per state. Fix $`0<\epsilon<1`$, choose $M$ sufficiently large, then $`0<\eta<1`$ sufficiently small, then $B$ sufficiently large. Retain the cold spectrum for $`x<\eta`$. Add $a\mu$ restricted to $x\ge\eta$ and two copies of $\epsilon\mu_0$ translated right by $\eta/3$ and $\eta/2$. For each of these three additions round its cumulative mass down to multiples of $1/B$. This produces finitely many levels, with cumulative error at most $1/B$ each. Their union with the retained levels gives a scaled measure $\Lambda$. Its mass tends to $ab+14\epsilon$ in the successive limits $B\to\infty$, $\eta\downarrow0$, by the local fact just proved.

In these coordinates $s=B/T$, so we need log convexity for $1\le s\le B$. For $1\le s\le M/\eta$ write

```math
 F_\Lambda=a g+\epsilon p+d_0,\qquad
 p(s)=k(s)(e^{-s\eta/3}+e^{-s\eta/2}).
```

For $j=0,1,2$, $`\sup_s\eta^{-j}|d_0^{(j)}(s)|`$ tends to zero in the same iterated upper limits at fixed $M$. Indeed rounding costs $O_\eta(1/B)$ by integration by parts against the kernels and their derivatives of bounded variation in $x$ (with $M$ fixed). On $`x<\eta`$ put $y=x/\eta$ and divide the two measures being exchanged by $\eta$. Their limits on $`[0,1)`$ are both $`a\,dy`$ with no boundary atoms. The tests are $v e^{-vy}$ and its first two $v$ derivatives for $v=s\eta\in[0,M]$, compact families in the uniform norm. Each $s$ derivative supplies $\eta$. With $l=(\log k)'$, (2) gives

```math
 L_t p\ge e^{-M/2}\sum_{h\in\{1/3,1/2\}}\big(l^2+(t-l+h\eta)^2\big)
 \ge c_M(t^2+\eta^2).
```

The quadratic form has trivial nullspace. Meanwhile $`|L_t d_0|\le o(1)(t^2+\eta^2)`$ by $2|t|\eta\le t^2+\eta^2$, so this region is feasible.

For $v=s\eta\ge M$, $s\le B$, let $U$ be the retained cold portion, $V$ the omitted cold portion and $H$ the rounded additions. Use $Z$ for their Laplace integrals. We have $Z_{U+V}\asymp1/s$ by the cold bounds. For $0\le j\le2$ the unnormalized $j$-th moments under $e^{-sx}$ are $O(s^{-1-j})$ for $U+V$ and $O(s^{-1-j}e^{-v/2})$ for $V$, by using $Z_{U+V}(s/4)$ and boundedness of $z^j e^{-z/4}$. Thus $Z_U\asymp1/s$, its tilted mean is $O(1/s)$ and its tilted variance is at least $s^{-2}(1-C e^{-v/2})$ by subtracting the moments and normalizing. The additions have $x\ge\eta/3$, so $Z_H\le C e^{-v/6}/s$ using the unrounded integrals at $s/2\ge1$ and downward cumulative rounding. The first translated density contributes at least $\epsilon\eta/30$ mass on $[\eta/3,2\eta/5]$ once $B$ is large. Hence

```math
 c\epsilon v e^{-2v/5}\le q=Z_H/Z_U\le C e^{-v/6}.
```

All constants here may be chosen independently of $\epsilon,\eta,M,B$ in the indicated ranges for sufficiently large $M$. Then $q\le1$ and the two means differ by at least $\eta/4$. The within-group and between-group variance formula gives

```math
 s^2\mathrm{Var}_\Lambda(x)
 \ge\frac{1-Ce^{-v/2}}{1+q}+\frac{q v^2}{16(1+q)^2}
 \ge 1-Ce^{-v/2}+q(v^2/64-1)\ge1 .
```

The last step holds uniformly for $v\ge M$ by choosing $M$ large at fixed $\epsilon$, since $`1/2-2/5>0`$. This reaches $s=B$ and the ground state is retained.

It follows that finite probes exist for every window (use a larger one if necessary) and $`\limsup d_*(B)/B\le ab`$ by sending $\epsilon$ to zero. Together with (3) this proves $`d_*(B)/B\to ab`$. It now suffices to prove uniqueness in (1).

## 2. A global identity on the atoms of a minimizer

Fix a hot minimizer $\mu$, write $Z=Z_\mu$, $g=sZ$, and set

```math
 p_s(x)=e^{-sx}/Z(s),\quad m(s)=\mathbb E_s x,\quad
 V(s)=\mathrm{Var}_s x,\quad
 p_s''(x)=p_s(x)((x-m(s))^2-V(s)).
```

Expectations use $`p_s\,d\mu`$. Let $\mathcal C$ consist of the contacts $s\ge1$ where $(\log g)''=0$. It is locally finite by real analyticity, since otherwise $g$ would be exponential on $(0,\infty)$, incompatible with $g(\infty)=1$ and $g(0+)=0$. At each contact $V=1/s^2$ and

```math
 p_s''(x)=L_{(\log g)'(s)}(s e^{-sx})/g(s).
```

Here $L_t$ acts with the slope held constant. We will prove there are $\lambda_s\ge0$ on $\mathcal C$ such that

```math
 \sum_{R\le s\le 2R}\lambda_s\le b e^2 R^2\quad(R\ge1),\qquad
 \sum_{s\in\mathcal C}\lambda_s p_s''(x)=1
 \quad(x>0,\ x\in\mathrm{supp}\mu).                          \tag{4}
```

**Separation at a positive cutoff.** Fix $`\delta>0`$ and take perturbations
$`\xi=h\,\mu|_{(\delta,\infty)}+\sigma`$, with bounded real measurable $h$ and arbitrary finite positive $\sigma$ supported in $`[\delta,\infty)`$. Test them at each contact with $p_s''$, divided for all sufficiently large $s$ by $`p_s''(\delta)>0`$. Indeed $m(s)=1/s-(\log g)'(s)\to0$, since the derivative increases to zero. The rescaled tests are uniformly bounded on $x\ge\delta$ for large $s$, converging pointwise to $\mathbf1_{x=\delta}$, by the exponential factor $e^{-s(x-\delta)}$. Include this limiting test at infinity, isolated if there are finitely many contacts. Thus the responses form a continuous function on a compact space.

If all responses are strictly positive, $\mu+\alpha\xi$ is feasible for sufficiently small $`\alpha>0`$. Positivity and the limit at infinity are preserved. For clarity, the new log slope converges uniformly to the old one on $s\ge1$, since $g\ge1$ and $`F_\xi,F_\xi'`$ are bounded. For large $s$ it lies in $[-\delta/2,\delta/2]$. For such slopes $t$, the kernel

```math
 L_t(s e^{-sx})=s e^{-sx}((x+t)^2-2(x+t)/s)
```

divided by its value at $\delta$ is uniformly bounded and tends to $\mathbf1_{x=\delta}$ uniformly in $t$ for each $x\ge\delta$. Hence $`\xi(\{\delta\})>0`$ ensures positive response there, uniformly for large $s$. On the remaining compact interval use continuity near the finitely many contacts and strictly positive initial curvature off their neighborhoods. Testing (2) at the new slope proves the assertion.

Consequently the convex cone of pairs $`(-\xi([0,\infty)),\text{responses})`$ is disjoint from the open strictly positive cone in $`\mathbb R\times C(\mathcal C\cup\{\infty\})`$. The Hahn–Banach separation theorem gives a nonzero continuous functional nonpositive on the first cone and nonnegative on the second, since both are cones. Its components are nonnegative. A strictly positive response is possible by taking $\delta_\delta$ plus enough mass at a sufficiently large point $D$. The first point works at infinity and all large contacts, and $D$ can give positivity at every finite contact since $m(s)+1/s$ is bounded. Hence the scalar component is positive and can be normalized to one. The functional on continuous functions is integration against nonnegative summable weights on this countable compact space (equivalently evaluate on each isolated point and assign the remaining weight to infinity). Undoing the rescaling at each finite $s$ gives weights $\lambda_s^\delta$. Using both signs of $h$ shows that

```math
 \sum_s\lambda_s^\delta p_s''(x)=1\quad\text{for }\mu\text{-almost all }x>\delta .
```

The interchange with integration is justified by summability of the original weights and uniform boundedness of the rescaled kernels. The series is continuous there by locally uniform convergence, so equality holds throughout the support above $\delta$.

**Passing to zero cutoff.** Take for $\sigma$ the translate of $\mu$ to the right by $z\ge\delta$. Its response at $s$ before rescaling is $(e^{-sz})''=z^2e^{-sz}$, by differentiating its partition sum divided by $Z$. The infinity response is nonnegative. Separation yields

```math
 \sum_s\lambda_s^\delta z^2e^{-sz}\le b.                            \tag{5}
```

For $R\ge1$ use $z=1/R$ once $\delta\le1/R$. Extract a diagonal subsequence as $\delta\downarrow0$ to obtain the first part of (4). At each fixed $`x>0`$ the tails converge uniformly in sufficiently small $\delta$ by (5) with $z=x/2$, since $1/Z(s)\le s$ and $m(s)$ is bounded. This proves (4).

The series in (4) is analytic for $`\Re x>0`$ by the dyadic bound and tends to zero along the positive real axis at infinity. Its level set at one is bounded and finite away from zero by isolated zeros. There is no atom at zero by (1), and the local scaling in Section 1 requires infinitely many atoms. Write their positions as

```math
 x_1>x_2>\cdots\downarrow0 .
```

In fact $`x_{j+1}/x_j\to1`$, since a missing fixed subinterval of $(0,1)$ after scaling by $x_j$ contradicts convergence to Lebesgue measure. The contacts must be infinite, since a finite series would extend analytically across zero and equality at all $x_j$ would force it to be constant. Enumerate them as $`s_1<s_2<\cdots\to\infty`$.

## 3. Cutoffs and interpolation

For bounded real $h$ on the atoms put $`R_h(t)=\mathbb E_t h`$ and $`K_h=R_h'`$, allowing $t\ge0$ now that the support is bounded. Write $`h_i=\mathbf1_{x<x_i}`$ and $`K_i=K_{h_i}`$. These functions are positive since $`K_i=-\mathrm{Cov}_t(x,h_i)`$. By (4), applied only to the **finite** set of atoms $x\ge x_i$,

```math
 b\int_0^\infty K_i(t)\,dt=-\sum_{s\in\mathcal C}\lambda_s K_i'(s). \tag{6}
```

Indeed $`R_{h_i}(\infty)=1`$, $`R_{h_i}(0)=1-\mu([x_i,\infty))/b`$ and $`\int p_s''\,d\mu=0`$. The series is absolutely convergent. More precisely,

```math
 \sup_i\sum_s\lambda_s |K_i'(s)|<\infty .                           \tag{7}
```

For $s\ge1$ we have $m(s)=O(1/s)$ and $V(s)=O(1/s^2)$ from $Z(s/2)/Z(s)=O(1)$, using continuity for $1\le s\le2$. If $s x_i\le1$, integrate $p_s''$ below $x_i$ using $`\mu([0,x_i])\le C x_i`$ to get $`|K_i'(s)|\le C s^{-2}s x_i`$. If $s x_i\ge1$, integrate over the complement and absorb the polynomial in $sx$ into $e^{-sx/4}$, leaving the bound $C s^{-2}e^{-s x_i/4}$ using $Z(s/2)$. Summing on dyadic intervals by (4) gives (7), by geometric summation below $1/x_i$ and exponential decay above.

### Removing a column by differentiation

For $k\ge0$ put

```math
 W_k(x)=\prod_{j=1}^k(1-x/x_j)_+,\qquad d\mu_k=W_k\,d\mu
```

where $W_0=1$. Use superscript $[k]$ for expectations, $R,K$ and means associated to $\mu_k$. Its largest atom is $`a_k=x_{k+1}`$. With $P_k(t)$ its tilted probability, $`c_k(t)=a_k-m^{[k]}(t)>0`$, put $`w_k=K_{k+1}^{[k]}=-P_k'=P_k c_k`$. Direct reweighting by $a_k-x$ gives

```math
 K_h^{[k]}=c_k(R_h^{[k+1]}-R_h^{[k]}),\qquad
 \left(\frac{K_h^{[k]}}{w_k}\right)'=\frac{K_h^{[k+1]}}{P_k}.       \tag{8}
```

For the first identity use
$`c_k R_h^{[k+1]}=a_k R_h^{[k]}-\mathbb E_t^{[k]}(xh)`$.
For the second, differentiate $`(R_h^{[k+1]}-R_h^{[k]})/P_k`$ and use $`P_k'=-c_kP_k`$.

For ordered columns $`K_1,\ldots,K_l`$, the evaluation determinant on $l$ increasing points is positive, also when repetitions indicate successive derivatives of orders $0,1,\ldots$ at the repeated point. The same holds for columns $`K_1,\ldots,K_{l-1},K_i`$ with $i\ge l$. To see nonvanishing, divide by $w_0$ and differentiate. By Rolle's theorem, counting multiplicity, $l$ zeros give at least $l-1$ zeros for the remaining combination at level one, after multiplication by $P_0$. Iteration ends in a strictly positive cutoff kernel unless the last coefficient vanishes, and descending induction forces all coefficients to vanish. For the sign, coalesce all points. The Wronskian is positive by (8), since factoring a common positive multiplier from $j$ functions multiplies their Wronskian by its $j$-th power, and the first column after division is constant one. Taylor expansion gives the positive sign for nearby distinct points, hence for all by continuity and nonvanishing. Partial coalescence follows by dividing by the positive within-group Vandermonde factors before taking limits.

From here on $m$ without an argument is an integer, distinct from the mean $m(s)$. Set $m=2n$ for $n\ge1$ and let $\mathcal E_m f$ be $f$ minus its unique interpolant in the first $m$ columns matching values and first derivatives at $`s_1,\ldots,s_n`$. Write $`E_i=\mathcal E_m K_i`$ with $m$ understood. For $`i>m`$ the determinant just proved gives $E_i(t)\ge0$ everywhere, strictly away from the knots, because moving the evaluation row past pairs costs no sign. For $`t>s_n`$ we also have

```math
 0<E_i(t)/K_i(t)\le1,\qquad (E_i/K_i)'(t)\ge0.                    \tag{9}
```

Here are details of the latter claim. First use distinct ordered nodes $`u_1,\ldots,u_m`$ and eliminate in order. After $l$ steps let $A_j$ denote the residual column for $`j>l`$. To the right of $u_l$ each $A_j$ is positive, and $`A_i/A_{l+1}`$ is increasing for $`i>l+1`$. This follows from the two-row determinant at two further ordered points, with columns $1,\ldots,l+1,i$, by subtracting the interpolants and factoring the positive leading determinant. The next step replaces $A_i$ by

```math
 A_i(t)\left(1-\frac{A_i(u_{l+1})}{A_{l+1}(u_{l+1})}
                         \frac{A_{l+1}(t)}{A_i(t)}\right).
```

The multiplier is increasing and in $(0,1)$ to the right. For the initial step $l=0$ the same reasoning uses the original two columns and no leading block. Multiplication and coalescing the pairs prove (9), since subtracting the first row of a pair and taking a divided difference gives convergence to the derivative row.

It follows that

```math
 \sup_{m=2n,\,i}\int_0^\infty E_i(t)\,dt<\infty .                 \tag{10}
```

For $i\le m$ the residual vanishes. Otherwise apply (6) by linearity to the residual. Its derivative vanishes on the first $n$ contacts, and on the remaining ones (9) gives $`E_i'\ge-|K_i'|`$. Now use (7). The bound uses no estimates on the interpolation coefficients.

For each fixed $t\in(0,s_1)$ this implies

```math
 0\le E_i(t)\le C_t\quad\text{uniformly in }m,i.                   \tag{11}
```

Indeed for $`i>m`$, $`(E_i/K_1)'`$ has at least $m-1$ zeros on $`[s_1,s_n]`$ by Rolle with multiplicities. By (8) it has at most $m-1$ zeros in all, using the same zero count at level one for the $m$ remaining columns. Thus $`E_i/K_1`$ decreases to zero on the left of $s_1$. Integrating on $[0,t]$ bounds $E_i(t)$ by $`K_1(t)\int E_i/\int_0^t K_1`$.

## 4. Why one cutoff controls the error

Here is the sign argument needed to treat arbitrary bounded $h$. The fact that the weights in the differential recursion obey $`w_k=-P_k'`$ is important.

Fix even $m$ and $`0<t<s_1`$. The functional $f\mapsto(\mathcal E_m f)(t)$ is a limit of functionals $f\mapsto\int \phi_0 f$, with the following properties.

* Each $\phi_0$ is a sum of $m+1$ smooth disjoint nonnegative bumps of integral one, multiplied by alternating nonzero coefficients beginning with $+1$. Each bump first increases then decreases. All supports lie in a compact subinterval of $(0,\infty)$ for fixed $m,t$.
* The functional kills $`K_1,\ldots,K_m`$. For all bounded $h$ it admits a representation

```math
 \int \phi_0 K_h=\int \phi_m K_h^{[m]}=-\int\phi_m' R_h^{[m]},       \tag{12}
```

where $\phi_m$ is smooth, compactly supported, nonnegative and first nondecreasing, then nonincreasing.

To construct the functionals, first split each repeated node into two nearby distinct points, all to the right of $t$. Replace evaluation at the ordered $m+1$ points, including $t$, by integration against narrow bumps as above. The matrix of these rows on the first $m$ columns has all its maximal minors positive by multilinearity of determinants and Section 3. Its alternating cofactor relation normalized at the first row gives the stated coefficients. Shrinking the bumps first gives the residual for the distinct nodes by continuity of matrix inversion. Then coalescing pairs gives the required functional on smooth functions by the divided difference argument of Section 3. We only need convergence on each fixed finite list of functions.

To prove (12), recursively put

```math
 \phi_{k+1}(v)=-P_k(v)^{-1}\int_0^v \phi_k(u)w_k(u)\,du .
```

The integral vanishes beyond the rightmost support endpoint because $`w_k=K_{k+1}^{[k]}`$ and the current functional kills the remaining cutoff columns through $m$. Indeed integration by parts in (8) gives $`\int\phi_k K_h^{[k]}=\int\phi_{k+1} K_h^{[k+1]}`$, proving this assertion inductively from level zero. This also gives compact support and the last integration by parts in (12).

For the shape, the recursion implies

```math
 \phi_k=\phi_{k+1}-\phi_{k+1}'/c_k,\qquad
 \phi_k'=-\frac1{P_k}\left(\frac{P_k}{c_k}\phi_{k+1}'\right)'.       \tag{13}
```

A nonzero smooth compactly supported function with $q$ sign changes has a derivative with at least $q+1$ sign changes. Take alternating nonzero values and append zeros outside both ends, then apply the mean value theorem on successive intervals. This argument applies to any finite alternating subsequence. Positive multiplication preserves signs. Now $\phi_0'$ has $m+1$ sign changes, as adjacent bumps have opposite coefficients. Applying (13) $m$ times shows that $\phi_m'$ has at most one. Each $\phi_k$ is nonzero by the recursion and has sign $(-1)^k$ just inside the leftmost support endpoint. Thus for even $m$, $\phi_m$ starts positive, returns to zero, and its derivative has precisely the indicated order of signs. This proves the shape assertion, including the possibility of flat intervals.

### The scale of the remaining tilted measure

Suppose $h$ is bounded and the signed measures

```math
   (h\mu)(r\,dy)/r \ \longrightarrow\ 0
   \quad\text{vaguely as }r\downarrow0.                            \tag{14}
```

Set $`A_m=\sum_{j=1}^m 1/x_j`$ and $L=A_m+v$ for $v\ge0$. We claim

```math
 \epsilon_m:=\sup_{v\ge0}\left(|R_h^{[m]}(v)|+
                    (A_m+v)|K_h^{[m]}(v)|\right)\longrightarrow0. \tag{15}
```

We give quantitative estimates so that all constants in this step can be checked by rational inequalities. Define

```math
 \Delta_m=\sup_{0<r\le x_m}
 \max\left\{\left|\frac{\mu([0,r])}r-1\right|,
                \frac{|(h\mu)([0,r])|}r\right\},\qquad
 \tau_m=3\Delta_m+\frac{6}{A_m x_m}.
```

These tend to zero. For the signed limit on intervals, approximate the indicator of $[0,1]$ by continuous cutoffs in (14), using $`|h|\mu\le\|h\|_\infty\mu`$ and the Lebesgue limit to bound the error. Also $`A_m x_m\to\infty`$ since for each fixed $j$, $`x_m/x_{m-j}\to1`$, and we may sum arbitrarily many final terms. For the rest of this estimate take $m$ large enough that $`A_m x_m\ge4`$ and $\tau_m\le1/576$.

Put $Y=Lx$, $D=Lx_m$, $w(y)=e^{-vy/L}W_m(y/L)$. This kernel is nonincreasing, vanishes for $y\ge D$ and satisfies

```math
 0\le e^{-y}-w(y)\le e^{-y}\,y^2/D .
```

Indeed $1-z\le e^{-z}$. For $0\le y\le D/2$ each $`z_j=y/(Lx_j)`$ is at most $1/2$, so $`0\le-\log(1-z_j)-z_j\le z_j^2`$ by integrating $z/(1-z)\le2z$. Now
$`\sum z_j^2\le y^2 A_m/(L^2 x_m)\le y^2/D`$ and $1-e^{-r}\le r$ for $r\ge0$. For $`y>D/2`$, $y^2/D\ge1$.

For $j=0,1$ integrate $y^j w(y)$ up to any $\theta$ (possibly infinity) against $L\mu(dy/L)$ or $L(h\mu)(dy/L)$. Replacing these measures by $dy$ or zero respectively costs at most $(2j+1)j!\Delta_m$. In fact the cumulative error at $y\le D$ is at most $\Delta_m y$, with either endpoint convention. Integration by parts with $d=\min(\theta,D)$ bounds the error by

```math
 \Delta_m\left[d^{j+1}w(d)+j\int_0^d y^j w\,dy+
                        \int_0^d y^{j+1}(-w')\,dy\right]
 =(2j+1)\Delta_m\int_0^d y^j w\,dy .
```

The kernel is absolutely continuous on this interval. Replacing $w$ by $e^{-y}$ in the Lebesgue integrals costs at most $(j+2)!/D$, by the preceding bound and $`\int_0^\infty y^k e^{-y}\,dy=k!`$ by parts. Thus the unsigned raw integrals differ from those for the unit exponential law by at most $\tau_m$, uniformly in $v,\theta$.

The normalizing integral lies in $`[1-\tau_m,1+\tau_m]`$. Every normalized unsigned moment above has error at most $`2\tau_m/(1-\tau_m)\le4\tau_m`$ and the full mean is at most two. For the signed integrals of orders zero and one the normalized absolute bounds are $2\Delta_m$ and $6\Delta_m$. Since $`L K_h^{[m]}=-\mathrm{Cov}^{[m]}_v(Y,h)`$, these give $`\epsilon_m\le12\Delta_m`$, proving (15).

For any $u\ge0$ define $`L_0=A_m+u`$, $`H=\mathbf1_{x<1/L_0}`$. It agrees on the atoms with a cutoff $h_i$ for $`i>m`$ once $m$ is large, since $`A_m x_{m+1}\to\infty`$. There exists an absolute $`c>0`$ for all sufficiently large $m$ and all $u,v\ge0$ such that

```math
 |R_H^{[m]}(v)-R_H^{[m]}(u)|
 \ \ge\ c\min\{1,|v-u|/L_0\}.                                  \tag{16}
```

Indeed if $|w-u|\le L_0/2$ and $w\ge0$, the cutoff for $Y=(A_m+w)x$ lies at $`\theta=(A_m+w)/L_0\in[1/2,3/2]`$. Then

```math
 (A_m+w)K_H^{[m]}(w)=
 -\mathrm{Cov}^{[m]}_w(Y,\mathbf1_{Y<\theta})
 =\theta e^{-\theta}+\rho,\qquad |\rho|\le16\tau_m.
```

Indeed the product of the mean and cutoff probability has error at most $(2+1)4\tau_m$, and the truncated first moment has error at most $4\tau_m$. The exponential covariance follows by integrating the exponential density. For example, $\theta e^{-\theta}\ge 1/18$ on this interval since $`e<3`$ by the exponential series. Eventually $`(A_m+w)K_H^{[m]}(w)\ge1/36`$, hence $`K_H^{[m]}(w)\ge1/(54L_0)`$. Integrate the resulting positive lower bound on the derivative over the first $\min(|v-u|,L_0/2)$ of the segment from $u$ to $v$, and use monotonicity for the rest. This permits $c=1/108$. Conversely (15) gives

```math
 |R_h^{[m]}(v)-R_h^{[m]}(u)|\le
 4\epsilon_m\min\{1,|v-u|/L_0\}.                                 \tag{17}
```

Use the derivative bound for distances at most $L_0/2$ and the value bound otherwise.

**Consequence.** In (12) choose a mode $u$ of $\phi_m$, with $\phi_m'\ge0$ to its left and $\phi_m'\le0$ to its right. Subtract $`R_h^{[m]}(u)`$ under the final integral. Equations (16)–(17) give

```math
 \left|\int\phi_0 K_h\right|
 \le (4\epsilon_m/c)\int (-\phi_m'(v))
          (R_H^{[m]}(v)-R_H^{[m]}(u))\,dv
 = (4\epsilon_m/c)\int\phi_0 K_i .                                \tag{18}
```

The integrand on the right is nonnegative on **both** sides of the mode. For fixed $m,t$ all approximating modes can be taken in $[0,s_n+1]$, so only finitely many $i$ can occur, since the threshold is bounded away from zero. Passing first to point evaluations and then coalescing, bounding by the maximum over that finite list, gives by (11)

```math
 |(\mathcal E_m K_h)(t)|\le (4 C_t/c)\epsilon_m\longrightarrow0
 \qquad (0<t<s_1).                                                \tag{19}
```

No regularity of the individual atomic weights of $h$ was used.

## 5. Uniqueness and the empirical law

Take any two minimizing measures $`\mu_+,\mu_-`$. Their average $\mu$ is a minimizer by (2) and linearity of the limit constraint. Apply Sections 2–4 to this average. Write $\mu_\pm=(1\pm h)\mu$ with $|h|\le1$. The scaling limit of both measures from Section 1 proves (14), since $`h\mu=(\mu_+-\mu_-)/2`$. At a contact of the average, (2) with its minimizing slope must vanish separately for both measures. Hence both log slopes agree there and both log curvatures vanish. As $`F_{\mu_\pm}=F_\mu(1\pm R_h)`$ this implies

```math
 K_h(s_j)=K_h'(s_j)=0\quad\text{for all }j.
```

In particular $`\mathcal E_m K_h=K_h`$ for every even $m$. Equation (19) forces $K_h=0$ on $(0,s_1)$ and therefore everywhere by real analyticity. The constant $R_h$ equals zero at $0$ since the two masses agree. Uniqueness of Laplace transforms as in Section 1 gives $`\mu_+=\mu_-`$.

Finally $`d/d_*(B)\to1`$ implies $d/B\to ab$. Every subsequence admits a further subsequence attaining equality in (3), on which the scaled mass measure tends weakly to $`a\mu_*`$. Dividing by $d/B$ gives the same weak probability limit $`\mu_*/b`$ on every such extraction. This proves convergence of the entire sequence, with every eigenstate counted once. The argument does not require uniqueness of the cold optimizer or an explicit formula for the hot atoms.

## 6. Scope and comparison with prior work

The statement proved here concerns the uniform counting law of a fixed equilibrium spectrum on each window, subject to a pointwise lower bound on the heat capacity. The spectrum is allowed to change with the window. The following comparisons specify the scope of the novelty claim.

* [Correa et al. (2015)](https://arxiv.org/abs/1411.2437) obtain an effective two-level optimizer with a maximally degenerate excited level for local equilibrium sensitivity. The temperature at which the response is optimized is central to that design. [Abiuso et al. (2024)](https://arxiv.org/abs/2211.01934) study the realization of high sensitivity with spin networks.
* [Mehboudi et al. (2022)](https://arxiv.org/abs/2108.05932) give Bayesian precision bounds and compare adaptive and nonadaptive protocols. [Potts et al. (2019)](https://arxiv.org/abs/1711.09827) study low-temperature limitations under finite measurement resolution. Here all energy outcomes are available and the resource minimized is the number of eigenstates.
* [Mok et al. (2021)](https://www.nature.com/articles/s42005-021-00572-w) optimize average inverse Fisher information across a temperature interval and find changes in optimal level structure as the interval widens. [Rubio et al. (2021)](https://arxiv.org/abs/2011.13018) use scale invariance to motivate global logarithmic loss. A bound on average risk need not enforce a local information floor everywhere.
* Recent examples include [Ullah et al. (2025)](https://arxiv.org/abs/2507.15458) on transient and equilibrium strategies for mode probes, [Doicin et al. (2026)](https://arxiv.org/abs/2602.12787) on peak and broadband response in a multilevel Rabi model, and [Aiache et al. (2026)](https://arxiv.org/abs/2606.25933) on the dependence of Fisher-information scaling on spectral structure. A high-temperature asymptotic for one fixed spectrum does not by itself cover spectra that change with $B$.
* The closest source is the [note linked in the problem](https://github.com/DelicateNorman/thermometer-energy-distribution/blob/5ab2a5989113762aad63663f0f9c2c2162de8292/proof.pdf), especially Sections 2–8. The endpoint product, reduction, atomicity and common contact conditions there are prior results proposed for review. The additional argument here is (4)–(19), establishing uniqueness from those conditions and optimality. The proof uses no numerical bound on either minimum from that note.

This comparison is limited to the sources identified above. The convergence question is resolved by the argument here. Exact numerical values of the endpoint costs, a rate of convergence and the uniqueness of the cold spectrum are outside the result.

## 7. Verification guide

Run `python3 verify_all.py` in the directory containing this document. The code uses only the Python standard library, a single thread, integers and exact fractions. The saved standard output is in `verification_output.txt`. A failed check raises an exception even if Python assertions are disabled.

The universal algebra checks use Laurent polynomial identities over the rationals, with denominators assumed nonzero as established in the proof. Nonnegative coefficients certify polynomial inequalities in nonnegative variables after the indicated changes of variables. The checks cover the Gibbs derivatives and translation test, both endpoint examples, matching and tail estimates, the elimination and adjoint identities, the sign count, and the constants controlling the normalized moments and cutoff response. In particular (19) yields the explicit estimate $`|(\mathcal E_m K_h)(t)|\le5184\, C_t\Delta_m`$ once the conditions preceding (16) hold.

Separate checks use integer energy levels and rational values of $e^{-t}$. This makes the determinant and derivative tests exact. They exercise the signs in (9)–(13) with simple and confluent nodes, including nonuniform masses. Swapped derivative rows, a repeated evaluation without a derivative, and replacing a pair by one simple node are negative controls. The matrices are finite tests of the interpolation lemmas and carry no claim to hot optimality.

For an independent finite-probe control take one level at zero and $N$ levels at five. With $z=5/T$ and $r=N e^{-z}$, the capacity is $z^2 r/(1+r)^2$. Its logarithm has second derivative $`-2/z^2-2r/(1+r)^2<0`$, so its minimum on $5/2\le z\le5$ is at an endpoint. Bounding $e^z$ by the degree-24 Taylor sum from below and adding the first omitted term divided by $1-z/26$ from above proves $`C>7/5`$ throughout $1\le T\le2$ for $N=10$. The upper bound on $C$ at $T=1$ for $N=6$ is below one. This tests a continuum constraint and a failing spectrum using the same enclosure method.

All analytic steps, in particular compactness, separation, the zero counts and the passage to the limit, are proved in the text. The script verifies arithmetic and algebraic certificates and exercises the controls. It does not machine-formalize the real analysis.
