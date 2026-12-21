# Directional response of the three-dimensional Ising ferromagnet

A partial result for [Physics Commons PC-627](https://openrsi.foundation/openrsi-physics/#commons/p/PC-627), [Track 3B](https://openrsi.foundation/openrsi-physics/ising-3d/).

## 1. Result and scope

Write $`K_i=\beta J_i>0`$, $`r_i=e^{2K_i}`$. Every undirected nearest-neighbour edge parallel to axis $i$ has interaction $`K_i\sigma_u\sigma_v`$ in the log weight. There is no external field. Define the parameter box

```math
 \mathcal B=\{K:3/2\le r_i\le 8/5,\quad i=1,2,3\}.
```

On a periodic cubic lattice of side at least 8 let $\phi_K$ be its Fortuin–Kasteleyn (FK) bond law with $q=2$. For **every** increasing function of the bond configuration, independent of the parameters, we obtain

```math
 \boxed{\quad \partial_{K_j}\phi_K(F)\ \ge\
 \frac{736}{711555}\,\partial_{K_i}\phi_K(F)
 \quad (K\in\mathcal B,\ i\ne j).\quad}                 \tag{1}
```

A directional derivative here changes all bonds of one orientation. The same inequality holds locally for derivatives in two individual perpendicular bonds sharing a site. For a specified pair we identify the *optimal* local constant, with a convergent finite-volume enclosure at criticality. The displayed rational number is a uniform certificate, with no claim of optimality over the box.

Consequently, at **each** critical point in the interior of this box, thermal approach and every approach in an explicit cone have identical lower and upper logarithmic exponents for spontaneous magnetization on the ordered side, and for susceptibility and each fixed directional exponential correlation length on the disordered side. The cone admits a decrease of up to $1/1000$ of the total increase, with strict slack required for exponent comparison. There is a positive version on every compact set of strictly positive couplings. Section 7 also treats sequences of *different* critical base points with their temperatures separately adjusted.

The problem asks for equality at **different fixed ratios** of $`J_1,J_2,J_3`$, including the isotropic model. This remains open here. No numerical critical data, exponent-existence assumption or continuum ansatz enters (1).

### Relation to earlier work

Coley [BS8(B)](https://arxiv.org/pdf/1710.02105) gives the universality question. [Yurishchev](https://arxiv.org/abs/cond-mat/0410629) studies partially anisotropic lattices by finite-size methods. A crucial distinction for this work is that [Bezuidenhout, Grimmett and Kesten, Theorem 1 and §4](https://doi.org/10.1007/BF02097229) already compare derivatives of wired connection probabilities, including a local comparison in (4.4). [Grimmett, §1](https://doi.org/10.1007/BF02186281) explains the consequent equality of magnetization exponents in a cone at a given critical point. The qualitative fixed-point cone for magnetization is prior work.

The specific results offered here are the sharp all-event single-edge formula and its critical approximation, the quantitative three-dimensional certificate (1), the simultaneous comparisons below, and a separate statement on drifting ratios. For context, the isotropic critical point is interior to $\mathcal B$ by [Qiu, Theorem 1.1](https://arxiv.org/abs/2611.31872). That localization is external context only. No bound on the critical temperature is needed in the certificate.

## 2. Conditioning gives an exact optimum

On a finite graph write $`r_e=e^{2K_e}`$, $`p_e=1-1/r_e`$ and $`X_e=\omega_e\in\{0,1\}`$. The bond law has weight $`2^{k(\omega)}\prod_{e:\omega_e=1}(r_e-1)`$, where $k$ counts components including isolated vertices. Indeed the Ising edge factor, up to a constant, is $`1+(r_e-1){\bf1}_{\sigma_u=\sigma_v}`$. Expanding and summing the spins gives this law. Given spins, edges with matching spins open independently with probabilities $p_e$ and the others stay closed. Given bonds, independent fair signs are assigned to components. In particular the spin two-point function equals the connection probability. A common wired boundary is represented by identifying its vertices to a single vertex, whose sign can then be fixed to plus.

Differentiation gives

```math
 \partial_{K_e}\phi(F)= (2/p_e)\mathrm{Cov}_\phi(F,X_e).
```

The law and its conditionals fixing any edge are positively associated. Indeed the component count is supermodular since the rank of the incidence columns of an edge set is submodular. Thus the positive weight is log-supermodular. For clarity, log-supermodularity implies association by induction on the number of bits. Condition on the last bit, apply induction in both slices, and observe that the likelihood ratio of the upper slice to the lower is increasing. By association in the lower slice, expectations of increasing functions increase between slices. Total covariance now proves the induction step.

Let $e$ be the edge to be weakened and $f\ne e$ an edge to be strengthened. Total covariance conditional on $X_e$, followed by association in each slice, gives

```math
 \mathrm{Cov}(F,X_f)\ge
 \frac{\mathrm{Cov}(F,X_e)\mathrm{Cov}(X_e,X_f)}
      {\mathrm{Var}(X_e)} .
```

Here the covariance of the two conditional means is exactly the right side since both means are affine in a binary variable. Equality holds for $F=X_e$. Hence the largest possible coefficient in $`\partial_{K_f}\phi(F)\ge R_{ef}\partial_{K_e}\phi(F)`$ for all increasing $F$ is

```math
 R_{ef}=\frac{p_e}{p_f}\frac{\mathrm{Cov}(X_e,X_f)}
                                  {\mathrm{Var}(X_e)}.       \tag{2}
```

For any nonnegative combination of rising derivatives the optimal coefficient is the same combination of the $R_{ef}$, by the common equality case.

There is also an exact finite version. If only $e$ can weaken and all other interactions can increase, the new FK law stochastically dominates the old one **if and only if** the new marginal of $X_e$ is at least the old one. Necessity uses $F=X_e$. For sufficiency, conditional on either value of $X_e$, the $e$-weight cancels and all other changes increase expectations by association. Mix the two conditional expectations using the new marginal, using monotonicity in the conditioning bit as well.

## 3. From edge responses to a pinned covariance

Take $e=ox,\ f=oy$. Write $`g=\langle\sigma_o\sigma_x\rangle`$, $`h=\langle\sigma_o\sigma_y\rangle`$, $`k=\langle\sigma_x\sigma_y\rangle`$, and $`a=\phi(X_e)=p_e(1+g)/2`$. The spin-to-bond rule and global spin flip give

```math
 R_{ef}=\frac{p_e^2(k-gh)}{4a(1-a)},\qquad
 k-gh=\mathrm{Cov}(\sigma_x,\sigma_y\mid\sigma_o=+1).       \tag{3}
```

The second expression is an ordinary truncated two-point function in a ferromagnet with nonnegative fields. Additional plus pins decrease it and increase the mean of $x$.

Here are details of the inequalities used in that assertion and in the polynomial check. In a finite ferromagnet with fields $b\ge0$, spin monomials have nonnegative mean by expansion in powers of couplings and fields. Their pairwise covariances are nonnegative as well. Take two independent copies $\sigma,\tau$, and let $D$ be the sites where they disagree. Conditional on $D$, the first spins on $D$ and $A=D^c$ are independent ferromagnets with doubled internal couplings and respective fields zero and $2b$. Each difference of monomials $`\sigma_S-\tau_S`$ is zero or $2\sigma_S$ according to the parity on $D$. The covariance is half the expectation of a product of two such differences. This proves the required Griffiths inequalities including monotonicity of spin products in positive couplings and fields.

For the field direction of the covariance inequality, the weight of $D$ is $`Z_D(2K,0)Z_A(2K,2b)`$ on induced subgraphs. Each factor is log-supermodular in its site set. In fact, adding a site first contributes a factor 2, after which one integrates the field and incident couplings from zero to their given values. The derivative of the log partition function along that interpolation is a sum of nonnegative multiples of one- and two-spin means. Passing to a larger old set increases the common terms by Griffiths and adds nonnegative terms. Thus the multiplicative increment increases. Complementation preserves log-supermodularity. Under this associated law of $D$, the covariance of $x,y$ is the expectation of the increasing function

```math
 2{\bf1}_{x,y\in D}\langle\sigma_x\sigma_y\rangle_{D,2K,0}.
```

The logarithmic derivative of the unnormalized weight in $b_z$ is the decreasing function $`2{\bf1}_{z\in A}\langle\sigma_z\rangle_{A,2K,2b}`$. Their covariance is nonpositive. This proves the needed GHS monotonicity, also for further plus pins by taking fields to infinity. For the usual GHS context see [Ding, Song and Sun, Remark 1.2](https://arxiv.org/abs/2107.09243).

### A finite hierarchy at a critical point

At fixed positive directional couplings, place $o,x,y$ in exhausting cubes. Let subscripts $0,+$ denote free and all-plus boundary pair correlations on a cube. They bracket each of $g,h,k$ in any larger zero-field graph with the prescribed lattice neighbourhood. Delete exterior edges for the lower bound and wire all exterior sites to a common spin for the upper bound, using Griffiths.

Write $C_{+,o}$ for the covariance of $`\sigma_x,\sigma_y`$ with **both** plus boundary and $o$ pinned plus. By the preceding field argument,

```math
 \max\{0,\ k_0-g_+h_+,\ C_{+,o}\} \le k-gh \le k_+-g_0h_0 .
```

Apply the minimum and maximum of $4a(1-a)$ on the interval obtained from $`g_0\le g\le g_+`$ in (3). This gives a two-sided enclosure of the sharp coefficient. The denominator is bounded away from zero on compact positive parameter sets since $`p_e/2\le a\le p_e<1`$.

At anisotropic criticality, [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/abs/1311.1937) gives zero magnetization. Indeed coordinate reflections preserve the couplings, the bond kernel across a cut has positive eigenvalues $`2\cosh K_i,2\sinh K_i`$, and reflection through sites follows by conditioning on the plane. The associated random walk has symbol $`1-\sum_i J_i\cos k_i/\sum_iJ_i`$ for its negative generator up to scale, comparable to $|k|^2$ at zero, so its Green integral is finite in three dimensions. The plus and minus states coincide by stochastic ordering and equality of all one-site means. Thus the free and plus enclosures converge to one value. On any compact portion of the positive critical surface the convergence of the pair gaps is uniform by monotonicity in box size, continuity of the finite sums and Dini's theorem applied to the gaps. This yields sharp local constants in the large-box limit without assuming an exponent or its convergence rate.

## 4. A certificate uniform over three independent couplings

The following construction bounds (3) without locating the critical surface. Rotate and translate the lattice so that

```math
 B=\{0,1,2,3\}^2\times\{0,1,2\},\quad o=(1,1,1),\quad
 x=o+e_1,\quad y=o+e_2.
```

Pin $o$ positive. Each outward bond has a different external endpoint. Keep the external endpoint as a fluctuating leaf when the sum of the coordinates of the inside endpoint is odd. The 40 retained leaves have the same parity and no mutual edges. Pin all other exterior sites positive. A side of at least 8 ensures the local geometry on the torus. This operation lowers the conditional covariance and raises $g$. For the bound, maximize the couplings entering the exterior fields at $K_{\max}=\tfrac12\log(8/5)$. More precisely, the field from a leaf with incident coupling $s$ and other positive pins contributing a total field $b$ is

```math
 \mathrm{arctanh}(\tanh s\,\tanh b).
```

It increases in both arguments. Direct pin fields also increase. The resulting ratios of plus to minus weights on the inside spin are

```math
 H=8/5 \quad\hbox{(direct pin)},\qquad
 L=\frac{H^6+1}{H+H^5}=\frac{277769}{188840}
 \quad\hbox{(leaf)}.
```

Only the exterior fields have been maximized. The 104 internal bonds, including the bonds to $o$, retain their three variable ratios.

Use the internal factor $r_i$ for agreement and 1 for disagreement. For a boundary ratio $a/b$ take weights $a,b$ on the plus and minus signs. Write $`w_{++},w_{+-},w_{-+},w_{--}`$ for the resulting four spin sums indexed by $x,y$, $Z$ for their sum and $`D=w_{++}w_{--}-w_{+-}w_{-+}`$. The reduced covariance is $4D/Z^2$. Let $`u_i=200(r_i-1)\in[100,120]`$. Define

```math
 N(u)=4(r_1-1)^2D,\qquad T(u)=r_1^2 Z^2.
```

The two exact finite assertions are

```math
 \frac{N}{T}\ge\frac{23}{25000}\quad\text{throughout the box},\qquad
 \frac{w_{++}+w_{+-}-w_{-+}-w_{--}}{Z}\Big|_{u=(120,120,120)}
 \le\frac{39}{50}.                                            \tag{4}
```

The second bound applies throughout by Griffiths. Thus $`a\le (3/8)(1+39/50)/2=267/800<1/2`$, giving $4a(1-a)\le142311/160000$. Since $p_e^2(k-gh)\ge N/T$, (2)–(4) give $`R_{ef}\ge736/711555>1/1000`$. Summing paired bonds $e=(o,o+e_i)$ and $f=(o,o+e_j)$ over all origins proves (1).

### Why the determinant permits a continuum check

Both $N,T$ have nonnegative coefficients as polynomials in $u$. For $T$ this follows from the weights. For $D$ ordinary subtraction would obscure the sign. Use the two-copy formula

```math
 4D=\tfrac12\sum_{\sigma,\tau} W(\sigma)W(\tau)
                  (\sigma_x-\tau_x)(\sigma_y-\tau_y),
```

where each $W$ is the unnormalized brick weight. On a fixed disagreement set containing $x,y$, the insertion after the factor $1/2$ becomes $`2\sigma_x\sigma_y`$, and it vanishes on other sets. A bond between classes contributes $r_i$. Within a class it contributes

```math
 \tfrac12(r_i^2+1)+\tfrac12(r_i^2-1)\sigma_s\sigma_t.
```

Both coefficients are nonnegative polynomials in $u_i$. A boundary factor is constant $ab$ on a disagreement site, and otherwise has coefficients $(a^2+b^2)/2,(a^2-b^2)/2$ on $1,\sigma_s$. The fixed spin $o$ always agrees. Summing the remaining spins kills odd monomials and preserves nonnegative coefficients. Strict positivity follows already from a disagreement path via $x+y-o$ joining $x$ to $y$.

Thus $\log N(e^s),\log T(e^s)$ are convex in $s$, by the log of a sum of exponentials. For each of the eight cells centered at $`c\in\{105,115\}^3`$ of half-width 5, take the tangent to the first of these functions. Put $`d_i=c_i\partial_iN(c)/N(c)`$. Then

```math
 \log(N(u)/T(u))\ge
 \log N(c)+\sum_i d_i\log(u_i/c_i)-\log T(u).
```

The right side is concave in $\log u$, so its minimum is achieved at a corner. To check each corner $v$ using integers, use ordinary separate convexity of $N$ to bracket $d_i$ by the backward and forward difference quotients times $c_i/N(c)$, at step $1/8192$ in the $u_i$ variable. Multiply by 32 and round the lower bound down, the upper up. Use the lower integer $m_i$ when $`v_i>c_i`$ and the upper when $`v_i<c_i`$. Check

```math
  [N(c)/T(v)]^{32}\prod_i (v_i/c_i)^{m_i}
       \ge (23/25000)^{32}.                                   \tag{5}
```

There is no floating-point evaluation of logs, derivatives or powers with noninteger exponent. The rounded integers certify just these corner tests with the *same true tangent* throughout each cell. The smallest ratio of the two sides of (5) is at least $1.00488309$ by downward display rounding.

### How the spin sums are evaluated

The standard-library verifier stores $2^{12}$ spin masks in a plane normal to the first direction. A plane weight multiplies the within-plane bonds and outward factors. The transfer between adjacent planes is the tensor product of 12 copies of the matrix with diagonal $r_1$ and off-diagonal 1. The program applies each two-by-two factor separately, contracting from the two ends to the $o$ and $x$ planes. It restricts the sign of $x$ before the last transfer and sums with $o$ fixed and each sign of $y$ selected. For $`r_i=a_i/b_i`$, integer factors $`a_i,b_i`$ for each internal bond require dividing the four sums by $`b_1^{36}b_2^{36}b_3^{32}`$. This normalization matters when comparing different parameter points. The boundary scale is common to every evaluation.

There are 27 shared vertices, 8 centers and 48 displaced centers. The verifier enumerates smaller boxes separately and checks all increasing Boolean events on a four-edge square as independent diagnostics. Its four negative controls test rejection of a coefficient exceeding the sharp one, an excessive finite tilt, an inflated target in (5) and an unjustified final division bound. Failure of the last two tests would concern the certificate's margin and would say nothing about the actual best uniform constant.

## 5. Infinite-volume comparisons

Write $c=1/1000$. For every vector $v$, put $`P(v)=\sum_i(v_i)_+`$, $`M(v)=\sum_i(-v_i)_+`$. If $M(v)\le cP(v)$, then $v\cdot\nabla\phi(F)\ge0$ since the smallest of the three nonnegative derivatives is at least $c$ times the largest. The same reasoning works for the three outgoing bonds at a single site.

We spell out a boundary detail. The finite estimate is local. Its lower bound from the finite pinned box and upper bound on the marginal remain valid for **inhomogeneous** couplings by the same pinning argument, using the actual fields and internal couplings in that box. The finite functions are continuous, and (1) has strict slack over $c$. By compactness, some fixed neighbourhood of the homogeneous patterns in $\mathcal B$ still permits the local constant $c$. This covers a large finite graph with a free or wired outer boundary as long as the tested box and its leaves and their neighbours are in the bulk. For any other compact positive set one obtains some $`c>0`$ in precisely this way, using the maximum exterior coupling on that set. The pinned covariance is strictly positive by the path argument above and $4a(1-a)\le1$.

Let $K,K'=K+v$ be joined by a segment in the box with $M(v)\le cP(v)$. Break it into finitely many small steps so that patterns mixing the two ends of a step are within that neighbourhood. For one step, vary the three outgoing bonds at every origin in an inner cube simultaneously and keep the exterior fixed. The derivative is a sum of nonnegative local directional derivatives. Each edge has one designated origin. Put the outer boundary well beyond the largest tested brick.


* For magnetization use a plus outer boundary and the old coupling outside the inner cube. The old finite-volume plus magnetization is the central connection probability to the wired vertex. After the change, condition outside a slightly smaller cube with homogeneous new couplings on all its incident edges. Its all-plus exterior bounds the central mean from above by ferromagnetic spin ordering. This ordering follows from the increasing single-site conditional plus probabilities, or log-supermodularity. Sending both cubes to infinity gives $m^+(K)\le m^+(K')$ for the step.
* For a free two-point function start with the new coupling outside and the old one inside. The initial connection probability bounds the old probability in a smaller free box from below by deleting exterior bonds. The final graph is homogeneous at the new coupling. Taking limits gives $`G_K(z)\le G_{K'}(z)`$ for every displacement $z$, with $G$ the infinite-volume free two-point function.

Compose the steps. The free two-point comparison passes to $\chi=\sum_z G(z)$ and to

```math
 \xi_b(K)=\left[\lim_{n\to\infty}
        -n^{-1}\log G_K(nb)\right]^{-1}
 \quad(0\ne b\in\mathbb Z^3).
```

The limit exists by subadditivity from the Griffiths product bound $G((n+m)b)\ge G(nb)G(mb)$. A fixed path gives a finite upper bound on the inverse length. Below criticality, summability and positive mass follow from [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/abs/1502.03050). The zero-magnetization state is unique there. The normalization of length by an additional constant $|b|$ has no effect on an exponent.

## 6. Directions and logarithmic powers at a given critical point

Let $`K^*=\beta_c(J)J`$ be interior to the box. For $t\downarrow0$ consider $`K^*+t v(t)`$ for $m^+$ and $`K^*-t v(t)`$ for $\chi,\xi_b$. Assume $v(t)$ stays bounded and

```math
 \liminf_{t\downarrow0}\{cP(v(t))-M(v(t))\}>0 .
```

This includes changing just one family of parallel bonds. Choose $`a>0`$ small enough that $`v(t)-aK^*`$ still lies in the comparison cone, using Lipschitz continuity of $P,M$. Choose $`A>a`$ large enough that $`AK^*-v(t)`$ is componentwise nonnegative. For small $t$,

```math
 m^+((1+at)K^*)\le m^+(K^*+tv(t))\le m^+((1+At)K^*),
```

```math
 Q((1-At)K^*)\le Q(K^*-tv(t))\le Q((1-at)K^*),
 \qquad Q=\chi,\xi_b .
```

In particular the comparisons are on the stated sides of the transition. For strict separation, choose the two cone comparisons with strict slack. The ordered test point can be moved a little down its own ray while its magnetization is still bounded below by a strictly positive thermal value. The disordered test point can be moved a little up its own ray while its magnetization is still bounded above by the zero value at the subcritical thermal point. These statements use the magnetization comparison directly, so the susceptibility and length inequalities then apply within the disordered regime.

Divide $-\log m^+$ or $\log Q$ by $\log(1/t)$. Fixed positive multiples of $t$ preserve lower and upper limits. Thus each lower exponent and each upper exponent agrees separately with its thermal counterpart. No limit need be assumed to exist. A change from inverse temperature to temperature is a smooth reparameterization with nonzero derivative at the critical point.

### A bound relating distinct critical points

For any two distinct critical vectors $K,K'$ in the interior of $\mathcal B$, write $w=K'-K$. Then

```math
 \frac1{1000}P(w)\le M(w)\le1000P(w).
```

Indeed if the first inequality fails, there is room to decrease $K'$ slightly along its own ray and increase $K$ slightly along its ray while keeping their difference in the comparison cone. The smaller point on the first ray would have magnetization at least that of the larger point on the second ray, contradicting disordered versus ordered. Reversing the two points gives the other inequality.

For example, keep $`J_2,J_3`$ fixed and increase $J_1$ by $`d>0`$. If the two critical vectors stay in this interior, put $b=\beta_c(J)$, $`b'=\beta_c(J+d e_1)`$. The inequality forces $`b'<b`$ and $`b'd-(b-b')J_1>0`$, since both signs must occur among the three changes. Substitution gives the finite-difference bounds

```math
 \frac{b'd}{J_1+1000(J_2+J_3)}
 \le b-b'\le
 \frac{b'd}{J_1+(J_2+J_3)/1000}.
```

This controls the shifts of the critical temperatures themselves. It provides no equality of thermal powers at these endpoints.

## 7. Moving the critical base point

Here is a complementary stability statement. It uses order, so its validity extends beyond the numerical box. In particular the temperature in every term may be chosen relative to the **individual** critical point of the model in that term.

Set $`s=(\log(J_1/J_3),\log(J_2/J_3))`$, $`J(s)=(e^{s_1},e^{s_2},1)`$, and $B(s)=\beta_c(J(s))J(s)$. Each critical inverse temperature is positive and finite by comparison with the isotropic model. For $`d=\|s-s'\|_\infty`$, ordinary coordinate monotonicity bounds the ratio of the critical inverse temperatures between $e^{-d}$ and $e^d$. Consequently

```math
 e^{-2d}B(s)\le B(s')\le e^{2d}B(s)                       \tag{6}
```

componentwise. For each choice of observable define

```math
 W(s,t)=-\log m^+((1+t)B(s)),\quad
 \log\chi((1-t)B(s)),\quad\text{or}\quad
 \log\xi_b((1-t)B(s)).
```

Use one function at a time. Put $E(s,t)=W(s,t)/\log(1/t)$, with $\ell(s),u(s)$ its lower and upper limits as $t\downarrow0$.

**Drifting-ratio bounds.** At Lebesgue-almost every $s$, simultaneously for these observables and every nonzero lattice $b$, every sequence $s_n$ with $`\|s_n-s\|_\infty=O(t_n)`$, $t_n\downarrow0$, satisfies

```math
 \ell(s)\le\liminf_n E(s_n,t_n)\le\limsup_n E(s_n,t_n)\le u(s). \tag{7}
```

On a residual set of $s$ the same assertion holds for **all** $s_n\to s$, with no rate restriction. If the thermal exponent exists at such an $s$, the drifting sequence has that same limit. Neither genericity assertion singles out the isotropic point. At every $s$, including isotropy, (6) alone gives (7) for drift $o(t_n)$.

**Proof.** By (6) and monotonicity, if $`\|s'-s''\|_\infty\le t/10`$ and $`0<t<1/4`$, then

```math
 W(s'',2t)\le W(s',t)\le W(s'',t/2).                       \tag{8}
```

For instance $(1+t)e^{-t/5}\ge1+t/2$ and $(1+t)e^{t/5}\le1+2t$ on this interval. The two disordered comparisons follow from $(1-t)e^{t/5}\le1-t/2$ and $(1-t)e^{-t/5}\ge1-2t$. These bounds follow directly from $1-x\le e^{-x}$ and $e^x\le(1-x)^{-1}$ for $`0\le x<1`$.

For rational $q$ and integers $k\ge4$, consider the two sets where $E(s,t)\le q$, respectively $E(s,t)\ge q$, for every $`0<t<1/k`$. They are closed. Indeed, if $s_j\to s$ within one set, fix $t$ in the interval and $`0<\epsilon<t`$ small. By (6), for large $j$,

```math
 W(s_j,t+\epsilon)\le W(s,t)\le W(s_j,t-\epsilon).
```

Use the relevant bound at $t\pm\epsilon$ and let $\epsilon\downarrow0$ on the scalar $q\log(1/(t\pm\epsilon))$. This argument needs no continuity theorem for an infinite-volume correlation length.

Remove the boundaries of all these closed sets for all the countably many observables. The complement is residual. At a remaining $s$, for any rational $`q>u(s)`$ there is a $k$ for which $s$ belongs to the upper-bound set, hence to its interior. All $s_n\to s$ eventually satisfy this uniform bound. The argument for $`q<\ell(s)`$ is identical using the lower-bound sets.

For the measure assertion instead remove the points of each set that are not its Lebesgue density points, a null union. Fix $s$ remaining and an upper-bound set containing it. If $`\|s_n-s\|_\infty\le Ct_n`$, the square of radius $t_n/10$ about $s_n$ must meet this set for all sufficiently large $n$. Otherwise a fixed positive fraction of the square of radius $(C+1)t_n$ about $s$ would be outside. Choose $s''$ in the intersection and apply the upper inequality of (8). The factor $`\log(2/t_n)/\log(1/t_n)`$ tends to one. Use the lower inequality of (8) with a lower-bound set for the other side. Taking rational bounds to the corresponding limits proves (7). For drift $o(t_n)$ take $s''=s$ directly.

This argument controls drifting measurements at generic centers. It allows the function of fixed-ratio exponents to vary continuously and therefore does not imply its constancy.

## 8. What is certified

All spin sums, slope brackets, symmetry-independent corner tests and final margins are rational. The finite box is used in a one-sided inequality for the infinite lattice. The only rounding in the proof is outward rounding in (5). There is no uncontrolled finite-size extrapolation, numerical prediction, or comparison against simulation or bootstrap data. The program checks the finite assertions. The order, limit, and genericity arguments above require mathematical review. The missing step for PC-627 is a comparison of critical scaling across a nonvanishing change of the fixed coupling ratios.

