# A narrower critical-coupling interval for the simple cubic Ising model

[Physics Commons, 3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/), Track 2, “Narrower certified βc interval”. The collection lists this as an open row with no PC number.

## 1. Statement and inputs

Take the zero-field ferromagnet on $\mathbb Z^3$ with spins $\sigma_x=\pm1$, unit nearest-neighbor coupling and weight $`\exp(\beta\sum_{\{x,y\}}\sigma_x\sigma_y)`$, counting each unoriented bond once. Write $m_+$ for the zero-field plus-state magnetization, $`\beta_c=\inf\{\beta:m_+(\beta)>0\}`$, $r=e^{2\beta}$ and $u=\tanh\beta=(r-1)/(r+1)$.

Using the cited computer-assisted lemmas, we obtain

```math
\frac{154204179}{100000000}< e^{2\beta_c}
  \le \frac{3775}{2386}-\frac{12}{10^{10}},
\qquad
0.2165536879706 < \beta_c < 0.2293910291335.
\tag{1}
```

This is an enclosure, with no point estimator. The lower bound comes from a larger comparison graph and a two-direction path-count estimate. The upper bound uses a change in the source-odds calculation and sharper derivative bounds for a finite set of inequalities.

### External results and verification boundary

Write **Q** for Zhongpu Qiu, [Upper and lower bounds for the critical point of the three-dimensional Ising model, arXiv:2611.31872v1](https://arxiv.org/abs/2611.31872v1), [full text](https://arxiv.org/pdf/2611.31872v1), and **A** for [the certificate archive, DOI 10.5281/zenodo.24487984](https://doi.org/10.5281/zenodo.24487984). Q is a preprint. Equation (1) is a deduction from specific results in Q and A. It has not undergone independent expert review. We use the following results as lemmas, with their hypotheses unchanged.

1. On even periodic tori of side $L$ write $`\chi_L=\sum_x\langle\sigma_0\sigma_x\rangle_L`$, $`q_L=\chi_L/L^3`$. Uniform boundedness of $\chi_L$ for all large even $L$ implies $m_+=0$. A uniform positive lower bound on the limiting $q_L$ implies $`m_+>0`$. These are Q, Propositions 2.3 and 2.4, using the pressure limit and a field tilt. We use ferromagnetic correlation monotonicity as in Q, Lemma 2.1.
2. On the lower side the only large numerical input is Q, Certificate 4.6(b) and Lemma 4.5 for the five shape weights below. The 16-step transfer computation has 12,994,574 states. We replace the local integral table, the local allocation and the estimate combining shapes with contacts.
3. On the upper side we use Q, §§6–7, particularly Proposition 7.4, Certificates 7.5 and 7.11(a,b), the mixture in Lemma 7.7 and the base residual bound in Certificate 7.13(c). We use the **high** field caps alone, without the bridge assignments or low caps. The verifier bundles the needed numerical data from A, including the absolute row multipliers and 14 class caps. We do not assume that Q's interval continuation holds beyond its stated range.

The supplied program checks the new inequalities independently of any network or external file. It does not rerun Q's large transfer computation, the construction of its rows and Green bounds, or the original $14\cdot2^{18}$ field-cap comparisons. The result depends on those cited inputs. No Monte Carlo, bootstrap, exponent estimates or numerical critical-point targets enter.

### Error budget fixed by the inequalities

All finite spin sums and inequalities below use integers or rationals. Discarded ferromagnetic bonds give a one-sided comparison. Panel integration has a proved lower sign for every panel count, with less than $7\cdot10^{-12}$ additional loss per pattern from downward rounding at seven panels. The path sum has an explicit geometric majorant, so no length cutoff is extrapolated. The upper calculation includes A's radius plus an explicit sensitivity allowance in (12). For each endpoint the conversion to $\beta$ uses

```math
 B_{24}(r)=\sum_{k=0}^{23}\frac{u^{2k+1}}{2k+1},\qquad
 0<\tfrac12\log r-B_{24}(r)\le\frac{u^{49}}{49(1-u^2)}<10^{-30},
\tag{2}
```

by summing the remaining geometric majorant for $`0<u<1/4`$. Decimal bounds are rounded outwards. Comparison with the earlier rigorous interval is deferred to §7.

## 2. A cost for a shortest path

Work at even $L\ge 12$. The high-temperature expansion has weights $`a_e=\tanh\beta_e`$. Let $E(a)$ sum $`\prod_{e\in B}a_e`$ over even bond sets $B$, and $N_{vw}(a)$ sum the same products over sets with odd vertices $v,w$. Their ratio $N_{vw}/E$ is the two-point function by expansion of $`\prod_e(1+a_e\sigma_x\sigma_y)`$.

For each two-source set select a shortest path $P$ between its sources, breaking ties deterministically. This path is simple. No bond of the set can join nonconsecutive vertices of $P$ since it would shorten it. Removing the path leaves an even set avoiding **all** bonds $D(P)$ induced by the vertices of $P$. The path and remainder determine the original set. Thus, as in Q, Lemmas 3.2–3.3,

```math
 G_L(v,w)\le\sum_{P:v\to w}u^{|P|}e^{-I(P,u)},\qquad
 I(P,u)=\log\frac{E(u)}{E(u\mathbf1_{D(P)^c})}
       =\sum_{e\in D(P)}\int_0^u\frac{C_e(s)}{1+sC_e(s)}\,ds.       \tag{3}
```

Here $C_e(s)$ is the correlation between the ends of $e$ with $e$ removed, other induced bonds at weight $s$, all remaining bonds at $u$. The identity follows by simultaneous differentiation of $\log E$, using $`E=E_{-e}+a_eN_{-e}`$ at each bond.

### The 100-site graph

Fix $u_0=187/877$ and $u\ge u_0$. For each induced bond take coordinates $(t,y,z)$ with hubs $(0,0,0),(1,0,0)$. Put a column of four sites $t=-1,0,1,2$ at each transverse point in $[-2,2]^2\cap\mathbb Z^2$. Keep the three axial bonds of each column except the hub bond. In every layer retain these transverse edges, with $a,b$ running through consecutive unit directions of the transverse square in cyclic order.

* Join the origin to each ray $a$, and $a$ to $2a$.
* Join each corner $a+b$ to $a$ and $b$.
* Keep the square on $a+b,2a+b,2a+2b,a+2b$.

There are $74+4\cdot32=202$ bonds. The graph embeds without collisions for the chosen tori. The ten specified sites are the two outer sites of the central column and the middle two sites on each of the four unit rays. Their marks are their indicators of membership in $P$. Mark every other site one. For $0\le s\le u_0$, give an edge weight $s$ when both ends have mark one, and $u_0$ otherwise. Every genuine induced edge in the comparison graph has weight $s$, and every other weight is at most the corresponding torus weight. By ferromagnetic monotonicity, if $`N_h,E_h`$ are the hub-source and even polynomials of this graph at pattern $h$,

```math
 I(P,u)\ge\sum_{e\in D(P)}\ell_{h(e)},\qquad
 \ell_h=\int_0^{u_0}\frac{N_h}{E_h+sN_h}\,ds.                    \tag{4}
```

Overlaps among these graphs cause no independence assumption. Each term bounds a different partial derivative in (3).

### Exact transfer and integration

At grid point $s=k u_0/42$, each bond spin factor is $`D+A_e\sigma_x\sigma_y`$, with $D=42\cdot877$ and $A_e=187k$ or $42\cdot187$. Fix the left hub to $+1$ and sum twice, once for each value of the right hub. The sum and difference of these two integers are $`2^{99}D^{202}(E_h,N_h)`$ in that order, by global spin-flip symmetry.

The transfer states are the 16 assignments to a column, ordered as the middle spin pair followed by the two end spins. Write $V_x$ for its axial product and $K_{xy}$ for the product across a transverse edge, with marks implicit. The end of a ray is summed by $`\sum_y K_{xy}V_y`$. The three extra columns of each outward square contribute to its inner corner $x$ the factor

```math
 \sum_z V_z\left(\sum_y K_{xy}V_y K_{yz}\right)^2.
```

The two intermediate columns are conditionally independent given opposite columns because the transverse edges between distinct outer squares are omitted. Sum each decorated inner corner between its two unit rays. Given the central column the rays now form a four-cycle with unary factors and pair matrices. Summing the two opposite intermediate rays and multiplying the two arc matrices entrywise before summing their ends closes the cycle. This is the contraction in the verifier. The dihedral symmetries and exchange of hubs leave 123 orbits of the 1,024 patterns. At $s=0$ the program also sums by directly enumerating the zero-mark spins and the right hub, then eliminating all remaining free spins independently.

On each of seven equal panels let $\langle\cdot\rangle$ denote its uniform average in coordinates $t\in[-1,1]$. Set $N=N_h$ and $B=N(E_h+sN)$. Cauchy–Schwarz gives

```math
 \left\langle \frac{N}{E_h+sN}\right\rangle
 \ \ge\ \frac{\langle N\rangle^2}{\langle B\rangle}
 \ \ge\ \frac{[(3N(-2/3)+2N(0)+3N(2/3))/8]^2}
                 {[B(-1)+4B(0)+B(1)]/6}.                       \tag{5}
```

Both polynomials have nonnegative coefficients in $s$, hence in the centered variable $t$ after substitution of the nonnegative panel midpoint and half-width. Odd moments vanish in all three rules. For degree $2j$ with $j\ge1$ the lower rule has moment $(3/4)(4/9)^j\le1/(2j+1)$, by equality at $j=1$ and induction. Simpson's moment $1/3$ is at least $1/(2j+1)$. Constants are exact. The polynomial $B$ is positive in the panel interior. If using the integer sums, the denominator product is $N(DE_h+187kN)$ with one compensating $D$ in the numerator. Multiply (5) by the panel length and floor in units $10^{-12}$ before adding. Call the resulting integer table $L_h$.

## 3. Counting contacts from both ends

For each interior vertex of an oriented $n$-step path let $a_i$ count its neighbors earlier in the path other than its predecessor, and $b_i$ count its later neighbors other than its successor. Thus $`d_i=a_i+b_i\le4`$ is its number of incident chords. Set

```math
 B_d=(0,1000,2000,3289,4578)_d,\quad
 F(P)=\sum_{i=1}^{n-1}B_{d_i}/2000,\quad b=5/4.
```

For all rooted paths of length $n\ge1$ we claim

```math
                       \sum_P b^{F(P)}\le6\cdot5^{n-1}.            \tag{6}
```

Choosing the first step uniformly among six and subsequent steps uniformly among unvisited neighbors gives a path probability $`6^{-1}\prod_i(5-a_i)^{-1}`$. Trapped walks simply lose mass. Therefore $`\sum_P\prod_i5/(5-a_i)\le6\cdot5^{n-1}`$. Reversal followed by translation of the new start to the root gives the same bound with $b_i$. The 15 integer comparisons

```math
 (5/4)^{B_{j+k}}\le [25/((5-j)(5-k))]^{1000},
 \qquad j,k\ge0,\quad j+k\le4
```

bound $b^{F(P)}$ by the geometric mean of the two path weights. Cauchy–Schwarz proves (6). This permits a larger local allowance when three or four chords meet one vertex, without assuming that the path grows independently from its two ends.

### Redistribution of the local costs

Here charges are integers in units $10^{-12}$. For a directed half-edge let $o$ indicate occupancy of the opposite axial neighbor and $j$ count occupied transverse neighbors at the same hub. Use type $t=j+5o$. At either end of a path edge with both endpoints interior, the other path neighbor is specified. The two such directions determine a shape as in Q, Definition 3.10.

| Shape | Other directions | $W_\tau$ | $10^6\Omega_\tau$ |
|---|---|---:|---:|
| S | both axial | 1127558275 | 998874 |
| A | one axial | 544046375 | 999457 |
| U | both transverse, equal | 544046375 | 999457 |
| T | both transverse, perpendicular | 94806903 | 999906 |
| Z | both transverse, opposite | 0 | 1000000 |

These are Q, Table 3. The following half-edge charges are new.

| $t$ | path $P_t$ | chord $C_t$ |
|---:|---:|---:|
| 0 | 0 | 0 |
| 1 | 4457490847 | 0 |
| 2 | 2907193683 | 2498223577 |
| 3 | 1458974468 | 2205594677 |
| 4 | 0 | 1162792184 |
| 5 | 4457490847 | 0 |
| 6 | 2907193683 | 2498223577 |
| 7 | 1649525419 | 2396145628 |
| 8 | 861351935 | 2024144119 |
| 9 | 87879025 | 1495392586 |

Take $\Gamma=8914981680$, $\Theta=1204741502$. The program verifies the following finite list.

* For each pattern and each possible ordered pair of occupied other directions, $`P_t+P_{t'}+W_\tau\le L_h`$. There are 6,400 rows.
* When each hub has at least two occupied specified sites, $`C_t+C_{t'}\le L_h`$. These 676 rows cover chords between interior vertices.
* At an interior vertex choose any subset of occupied neighbor directions and any two of them as path neighbors. For the other $d$ directions use chord charges. The sum $J$ of the two path charges and $d$ chord charges satisfies $2000(J-\Gamma)+\Theta B_d\ge0$. There are 240 rows.

The minimum slacks in these integer conventions are respectively $1,1,24078$. Define $\gamma=\Gamma/10^{12}$, $\theta=\Theta/10^{12}$ and $`w_\tau=W_\tau/10^{12}`$. Ignore the vertex charges of the two endpoints and all their lattice neighbors. At most 14 vertices are ignored. Every bond touching a remaining vertex has interior endpoints, so its charges fit the first two inequalities. Every triple still gets its middle-bond shape charge, including triples near the ends. All charges are nonnegative. Hence

```math
 I(P,u)+\theta F(P)\ge\gamma(n-13)_+ +\sum_{i=1}^{n-2}w_{\tau_i}.       \tag{7}
```

### Completing the lower bound

Set $U=1182583/250000$ and $`A(P)=\exp(-\sum w_{\tau_i})`$. The input from Q, Certificate 4.6(b), is $`\sum_P\prod_i\Omega_{\tau_i}\le C U^n`$ with $C$ independent of the torus. The paths are dominated by the same 16-step suffix automaton after lifting to $\mathbb Z^3$. We use exactly its five weights, checking $e^{-w}\le1-w+w^2/2\le\Omega\le1$. Thus $\sum_P A(P)\le CU^n$.

Put $t=\theta/\log b\in(0,1)$ since $`\log(5/4)>1/5`$. Hölder applied to $A^{1-t}(A b^F)^t$, with (6), gives

```math
 \sum_P A(P)e^{\theta F(P)}
 \le (CU^n)^{1-t}(6\cdot5^{n-1})^t
 \le C'[Ue^{497\theta/2000}]^n .
```

The last comparison uses $`(5/U)^{2000}<(5/4)^{497}`$. By (3) and (7) the susceptibility is at most

```math
 1+C'e^{13\gamma}\sum_{n\ge1}(uU e^{-x})^n,\qquad
 x=\gamma-497\theta/2000.
```

At $r=154204179/10^8$, the verifier checks $u\ge u_0$, $`x>0`$ and $`uU<1+x+x^2/2+x^3/6<e^x`$. This remains true on a right neighborhood. The uniform susceptibility criterion proves the strict lower bound in (1).

## 4. The upper-bound inputs in detail

Set $r_b=3775/2386$, $`r_*=r_b-12/10^{10}`$, $y=\log r$, $`y_b=\log r_b`$, and $\zeta=1/r$. The next argument uses Q's periodic shell formulation. Denote the seven sites of $\ell^1$ radius at most one by $I$, and the 18 sites of radius two by $\partial I$. The shell spin word is $b$, its marginal is $\mu_L$. Use $R_y(b)$ and $`Q_0>0`$ for Q's residual and zero-mode coefficient in equation (7.2). We fix the multipliers and evaluate the same row formulas at each $y$. Proposition 7.4 gives along any joint convergent subsequence

```math
                  0\le\lim\mu_L(R_y)+Q_0\lim q_L.                \tag{8}
```

The ingredients are 104 translation identities, four reflection-positivity squares, seven deletion inequalities and five spectral rows from the infrared bound. The residual is the signed linear combination specified there, with nonnegative multipliers for inequalities. The spectral rows include the nonzero-mode bound $`\lambda(k)\widehat G_L(k)\le 2+4/(r^2-1)-2G_L(e_1)`$ for $`\lambda(k)=2\sum_j(1-\cos k_j)`$. These row inequalities are valid at the new $`r_*`$ independently of the old numerical interval.

In the mixture of Q, Lemma 7.7, eight corner sources $`c\in\{\pm1\}^{\{\pm1\}^3}`$ and 18 field labels $f$ index normalized laws $\nu_{c,f,y}$ on shell words. Write $p_L(c,f)$ for their mixing probabilities. At $r_b$ we use the two estimates

```math
 \nu_{c,f,y_b}(R_{y_b})\le 10^{-9}H_{[c]}+\epsilon_0,\qquad
 \epsilon_0<10^{-10},\qquad \|R_{y_b}\|_\infty<71/1000.            \tag{9}
```

The first bound is Q, Certificate 7.11(a,b), using its high cap for **every** field word. The second norm bound is Q, Certificate 7.13(c) at the base point. The high caps and exact radius are the upper entries and radius of A's [fixed-point data](https://github.com/whyihaveyou/ising3d-critical-interval/blob/main/upper/new_endpoint/STAGE30_UPPER_REVIEW_3775_2386.json). Source bits are ordered by binary coordinates of cube vertices. Classes are under signed axis permutations and simultaneous spin reversal. Use the minimum eight-bit integer in each orbit.

| Class | 0 | 1 | 3 | 6 | 7 | 15 | 22 | 23 | 24 | 25 | 27 | 30 | 60 | 105 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $H$ | 12867 | -29557 | -360 | -14779 | -338 | -402 | -10316 | 602 | 51 | -27 | -359 | -3019 | -271 | -27142 |

Although several caps are positive, there is a constraint on how much mass can be placed on those classes. We strengthen that constraint next.

## 5. Improving source odds using nine exterior spins

Fix $`r=r_*`$. We show that flipping any one source has probability ratio at least $7/100$ after summing over field labels. The starting decomposition is that of Q, Lemmas 7.7 and 7.9. Each bond contributes 1 for agreement and $\zeta$ otherwise. At each corner $z$ replace the three outward bonds by a sum over a source bit. For source sign $s$ and $m$ of the three outward neighbors disagreeing with $s$, its contribution is

```math
 \alpha_s\,\zeta^{3\mathbf1_{\{\sigma_z\ne s\}}},
 \qquad \alpha_s=\frac{\zeta^m-\zeta^{6-m}}{1-\zeta^6}.
```

The coefficients are nonnegative. Summing the two contributions restores the original outward factors. Summing out the field labels of Q restores this same joint law of spins and corner sources.

For a flip at $z=(1,1,1)$ call the proposed sign favorable and fix the other seven sources. The other corners follow by symmetry. Set

```math
 F(x)=\frac{\zeta+x}{1+\zeta x},\quad
 l=F(\zeta^5),\quad
 a=F(\zeta^4 F(l^2\zeta^3)),\quad
 J=\frac{a^3+\zeta^3}{1+\zeta^3a^3},\qquad
 B_k=F(\zeta^{4-2k}F(l^5)).
```

These quantities are local to this section. Summing a spin with favorable-to-unfavorable odds $x$ across a single bond transmits odds $F(x)$, increasing in $x$.

Condition on spins outside a star consisting of $z$, the six first and six second points along its coordinate rays, and 21 leaves. In the graph with the corner outward bonds replaced, the three outer second points have five leaves each. The three inner second points are corners with two leaves each, their outward bonds already absorbed. The leaves are distinct, nonadjacent and each has five neighbors outside the star. No other corner's coefficient $\alpha$ involves a star spin. The program checks these incidences, which are unchanged for $L\ge12$.

Each leaf transmits odds at least $l$. In an inner arm, the neighboring corner has two leaves and its fixed source provides odds at least $\zeta^3$. Its first point has four other neighbors, giving another factor at least $\zeta^4$. Hence the inner arms jointly transmit odds at least $a^3$ to $z$. Summing the spin at $z$ against the two possible source columns gives a factor in the new-to-old ratio of at least $J$.

In outer arm $i$, let $k_i$ be the number of favorable spins among the four additional exterior neighbors of the first point. The arm would transmit odds at least $`B_{k_i}`$ to $z$ if the three original outward bonds were restored. The actual ratio $x$ of the two products of branch weights with those bonds restored and $\sigma_z$ fixed favorably or unfavorably is at least $`X=\prod_i B_{k_i}`$. It lies between $\zeta^3$ and $\zeta^{-3}$. By linearity of the above two-column decomposition the **source coefficient** ratio is $(x-\zeta^3)/(1-\zeta^3 x)$. This is increasing in $x$. Thus for each fixed exterior the summed new weight is at least the old weight times

```math
                   J\,\frac{X-\zeta^3}{1-\zeta^3X}.              \tag{10}
```

The statement as a weight inequality also covers exteriors of zero mass. For the finite arguments here $`X<\zeta^{-3}`$ since each $`B_k<\zeta^{-1}`$.

**Averaging step.** The three groups of four exterior neighbors contain nine distinct sites. Each pair of groups shares one site, there is no triple overlap and each group has two private sites. These nine are pairwise nonadjacent. None is a corner or occurs in any corner coefficient. Under the joint law with the old source vector fixed, conditional on all other spins, these sites retain their six original bonds and are independent. Each has favorable probability at least $p=\zeta^6/(1+\zeta^6)$. Consequently their marginal dominates independent Bernoulli indicators of parameter $p$ for every increasing test function. This conditioning is used only to bound their marginal under the old law. In (10) the star has already been integrated out.

The right side of (10) increases in all nine indicators. Its expectation under the old exterior law is therefore at least

```math
 \sum_{v\in\{0,1\}^{9}}p^{|v|}(1-p)^{9-|v|}
     J\frac{X(v)-\zeta^3}{1-\zeta^3 X(v)}
 > \frac{7}{100}.
```

Here $`k_i=v_{2i}+v_{2i+1}+v_{6+i}+v_{6+((i+1)\bmod 3)}`$ for $i=0,1,2$ in zero-based indexing. The floor of $10^9$ times this rational sum is 70664817. Summing the weight comparison proves the asserted source bound.

Let $p_i$ denote the total probability of class $i$, $n_i$ its size. Symmetry gives individual mass $`p_i/n_i`$. For each ordered pair of classes differing by one bit,
$`p_j/n_j-(7/100)p_i/n_i\ge0`$. Each triple $(i,j,w)$ in the table specifies a directed class change and its nonnegative multiplier.
~~~text
(0,1,378138) (3,1,41021) (6,22,52080) (7,3,2683)
(7,6,60850) (7,15,204) (22,105,53548) (23,22,110838)
(24,1,47866) (25,6,288663) (25,30,63627) (27,7,3029) (60,25,8300)
~~~
Adding these weighted inequalities to $`\sum_i p_i H_i`$ gives an upper bound on that sum. Enumerating the 256 words to determine sizes and verify the flips gives

```math
 \sum_i p_iH_i\ \le\
 \max_i\left[H_i+\frac{\sum_{j\to i}w-(7/100)\sum_{i\to j}w}{n_i}\right]
 =-\frac{147131}{400}<-367.                                    \tag{11}
```

We have constrained the probabilities at $`r_*`$. To use (9) we still need to control how much each conditional expectation changes from its value at the base point.

## 6. Moving the high caps a short distance

Use $`r_*\le r\le r_b`$, contained in $[1.582,1.583]$. Differentiate in $y=\log r=2\beta$. We first bound the slope of a conditional expectation in the seven-site inner set at a fixed shell word.

### Inner energy fluctuations

Let $H_I$ be the sum of spin products over the 36 bonds meeting $I$. Given the center spin the other six inner spins are independent, with local fields $h$ equal to the sum of five shell spins plus the center. Their contributions to $H_I/2$ have means and variances

```math
 M_j(r)=\frac j2\frac{r^j-1}{r^j+1},\qquad
 V_j(r)=\frac{j^2r^j}{(1+r^j)^2},\qquad j=|h|\in\{0,2,4,6\}.
```

On the indicated range $`V_j<2.04`$ and changing the center changes each mean by less than $1.2$. The verifier evaluates decreasing $V_j$ at the left endpoint and differences of consecutive increasing $M_j$ using opposite endpoints. The law of total variance gives

```math
  \mathrm{Var}(H_I/2\mid b)\le6(2.04)+\tfrac14(6\cdot1.2)^2<(5.1)^2 .
```

The derivative of a conditional expectation of a fixed bounded observable of norm at most one is its covariance with $H_I/2$, hence bounded by $s_0=5.1$ in absolute value.

### Residual and mixing-law slopes

We use the row definitions and normalizations of Q, §§6.2, 7.2 and Certificate 7.13(b). The verifier sums the absolute numerators from A's [row data](https://github.com/whyihaveyou/ising3d-critical-interval/blob/main/upper/STAGE21_ORDERED_780_493.json) with the $10^6$ factor in the denominator as in [the endpoint arithmetic](https://github.com/whyihaveyou/ising3d-critical-interval/blob/main/upper/new_endpoint/margin.py). The following bounds apply per row before multiplication.

| Row family | Count | Absolute multiplier sum less than | Bound on absolute slope |
|---|---:|---:|---:|
| Translation | 104 | 3.304 | $2s_0$ |
| Spectral | 5 | 20.613 | $`s_0+0.084(9+2s_0)`$ |
| Reflection | 4 | 0.05442 | $112(6s_0+9)$ |
| Deletion | 7 | 0.000391 | $32(2\cdot36+75)$ |

Here are the details behind the bounds.

* Translation rows subtract two conditional spin monomials. For spectral rows the normalized trigonometric polynomial has harmonic coefficient sum in absolute value at most one, since each cosine monomial has nonnegative harmonic coefficients summing to one. Q, Table 4 gives $`0<J_i^+<0.084`$. The spectral coefficient $c_0=2+4/(r^2-1)$ satisfies $`c_0+1<6`$ and $`|c_0'|=8r^2/(r^2-1)^2<9`$.
* For the four fixed reflection squares in Q the entries are spin products or have the doubled insertion $`c_0-\sigma_x\sigma_{\vartheta x}`$ of §7.2. Their norms are bounded by six with explicit derivative at most nine. The same normalized 112-component estimate as in Q, Certificate 7.13(b), gives the displayed bound by $`\|v\|_1^2\le112\|v\|_2^2`$.
* Each deletion row has the factor $`32\min_{b'}Z_I(b')/Z_I(b)`$ times a difference of a sign and a sign times a 150-bond comparison correlation. The ratio is at most one and has logarithmic slope at most 36, since $|H_I/2|\le18$. The comparison correlation has slope at most 75 by the covariance bound with its own half-energy. The minimum of finitely many smooth functions obeys the same Lipschitz estimate, using derivatives almost everywhere.

Taking the weighted sum with the exact multipliers gives $`|\partial_yR_y(b)|<420`$ almost everywhere. By (9) and $`y_b-y\le(r_b-r_*)/r_*`$ we have $`\|R_y\|_\infty<0.072`$ on the whole new interval.

For completeness the unnormalized mixture law in Q, equation (7.4), has factors $Z_I(b)$, $\xi^{d(b)}$ with at most 24 links, eight factors $\zeta^k+\zeta^{6-k}$, and up to six axial and twelve face field factors. Here

```math
 \xi=\frac{\zeta+\zeta^5}{\sqrt{(1+\zeta^6)(\zeta^2+\zeta^4)}},\qquad
 \eta=\frac{\zeta^2+\zeta^4}{1+\zeta^6},\qquad
 \rho_{\rm face}=\eta,\quad\rho_{\rm axial}=\eta^2\phi_3,
```

where $\phi_0=\zeta$ and $`\phi_{i+1}=(\zeta+\zeta^4\phi_i)/(1+\zeta^5\phi_i)`$. A nonzero polynomial in $\zeta=e^{-y}$ with nonnegative coefficients of degree at most $d$ has log derivative between $-d$ and zero. A ratio of two such polynomials has absolute log derivative at most $d$. The numerator and denominator degrees of $\phi_3$ are at most $1+3\cdot5=16$. Thus the unnormalized law $\Psi$ has absolute log derivative at most $18+24\cdot6+8\cdot6+6(12+16)+12\cdot6\le468$. Differentiating the normalized mean adds a covariance with this log derivative. By Cauchy–Schwarz the total absolute slope of each $`\nu_{c,f,y}(R_y)`$ is below $`420+468(0.072)<454`$.

Combine (9), (11) and this estimate at $`r_*`$. The uniform bound for every large even torus is

```math
 \mu_L(R_{\log r_*})\le
 -\frac{147131}{400}\,10^{-9}+\epsilon_0+
 454\frac{r_b-r_*}{r_*}
 <-2\cdot10^{-8}.                                                \tag{12}
```

Every limiting subsequence of $q_L$ has a further subsequence on which the bounded local quantities in (8) converge. Equation (8) forces the limit to be at least $`2\cdot10^{-8}/Q_0>0`$. The thermodynamic criterion gives $`m_+(\tfrac12\log r_*)>0`$, proving the upper bound in (1). The argument only needs positivity at this one rational $`r_*`$.

## 7. Comparison and limitations

Q, Theorem 1.1 gives the reference rational endpoints

```math
 r_-=\frac{275442362401406827838944754146320499627}
 {178669509598593172161055245853679500373},\qquad
 r_+=\frac{18874999999514449}{11930000000000000}.
```

The verifier checks strict nesting and (2) for all four rational endpoints. In $\beta$ units the lower endpoint rises by more than $0.00013338$, the upper endpoint falls by more than $0.00000000036$, and the interval width decreases by more than one percent. Almost all the reduction comes from the disordered side.

The collection's older walk-constant line is unnecessary here. The value 4.7114 was corrected by Clisby, Liang and Slade, [Self-avoiding walk enumeration via the lace expansion, §7.2](https://doi.org/10.1088/1751-8113/40/36/003), as also noted in Q, footnote 1. No such walk bound is used. This answers the interval-improvement task subject to the stated preprint inputs. The exact critical point and the scaling exponents remain undetermined.

### Attribution

The starting shortest-path argument, five shape weights, large transfer lemma, spectral and shell rows, base caps and multipliers come from [Qiu](https://arxiv.org/abs/2611.31872v1). Numerical input tables in the verifier are transcribed or regrouped from [Qiu's archive](https://doi.org/10.5281/zenodo.24487984), distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). All new contractions, allocations, two-direction growth estimates, nine-site average, class multipliers and continuation estimates are given above. The public problem is the [Physics Commons 3D Ising collection, Track 2](https://openrsi.foundation/openrsi-physics/ising-3d/).
