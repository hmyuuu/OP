# PC-1332 · Which part of a cavity overlap measures hyperuniformity?

**Rigorous partial answer.** There is a quantitative same-state relation for a *tail amplitude*. For the cell-count overlap with the original fluctuating cavity count retained, the excess at large radius under the mixing and local count assumptions in §3 satisfies

```math
 Q_N(R)=\frac{v}{|B_R|}\frac{1}{1+\rho\,\xi_c^d}
            +O\!\left(\frac{\log R}{R^{d+1}}\right).                     \tag{1}
```

Here $v$ is the volume of the central cell. A sharp one-sided version needs much less than mixing. If particles can instead be exchanged with a reservoir, the term in (1) need not be present. Increasing $\xi_c$ at fixed density **decreases** the leading amplitude in (1).

The radius at an appreciable fixed overlap is a different question. I prove local independent variation of $\xi_c$ and that radius on any finite temperature grid, conditional on specified regularity of a homogeneous Gibbs branch under finite-range perturbations. This construction allows many-body forces, with one Hamiltonian for the entire grid. In the **dilute** regime I prove independent variation with pair forces alone and give an example with opposite trends during cooling. In one of these pair models the direction of change on cooling reverses as the overlap threshold is lowered (§5.4). These results leave the actual crossover law in a specified supercooled glass former open.

## 1. Scope, protocol and comparison

[Torquato, §16.1, Eq. (284) and §17 in the arXiv version](https://arxiv.org/pdf/1801.06924) defines the direct-correlation length and asks about its relation to point-to-set (PTS) lengths. Write $`S_*=S(0)`$ for the limit from nonzero wave vectors in the infinite system. Throughout,

```math
 0<S_*<1,\qquad \chi=\rho S_*,\qquad
 H=\xi_c^d=\frac1\chi-\frac1\rho .
```

This uses the given Ornstein–Zernike identity. A fixed-total-number box's zero mode cannot be substituted. No compressibility measurement is required.

[Marcotte, Stillinger and Torquato](https://arxiv.org/abs/1210.0245) study cooling and a nonequilibrium index, including a one-component model. [Ozawa, Berthier and Coslovich](https://arxiv.org/abs/1705.10156) discuss a competition between amorphous order in parent fluids and uniformity in **jammed descendants**. Neither comparison supplies both measurements on the same equilibrium cooling path. [Krakoviack](https://arxiv.org/abs/1405.2715) analyzes the disconnected density correlations of partly pinned fluids, including a grand-canonical treatment. We distinguish two ways of conditioning and isolate a count contribution, including its sharp large-radius coefficient.

Take a stationary simple point process $\eta$ of intensity $\rho$, a ball $B_R$ of volume $V=\omega_d R^d$, and a fixed central cell $C\subseteq B_a$ of volume $`v>0`$ whose boundary has zero volume. Put $X=\eta(C)$, $p=\rho v$, $N=\eta(B_R)$. Define

```math
 \mathcal E_R=\sigma(\eta|_{B_R^c}),\qquad
 \mathcal F_R=\mathcal E_R\vee \sigma(N).
```

The center and geometric radius are chosen independently of the reference. Draw the reference from the bulk and a conditionally independent replica given the chosen information. Use the product $XX'/p$ and subtract $p$, its independent-bulk mean. This is the standard occupancy normalization when at most one particle fits. For soft particles we literally use counts. A finite average of equal-volume central cells is allowed in (1).

* $Q_N$ uses $\mathcal F_R$. Each realization preserves its own initial $N$, which fluctuates across references. This is also what freezing outside in a canonical box enforces before the thermodynamic limit.
* $Q_o$ uses $\mathcal E_R$ alone in an infinite bulk state with exchange allowed. A locally canonical thermodynamic limit does not erase the protocol distinction.

The cell choice follows the idea of [Hocky, Markland and Reichman, Eq. (1)](https://arxiv.org/pdf/1201.2888). Their supplementary material also reports density/composition matching and radii assigned using particle counts. Conditioning the reference sample on a prescribed count or adapting the radius to the count changes the calculation. [Berthier, Charbonneau and Yaida, §§II–IV](https://arxiv.org/pdf/1510.06320) sample the original interior particles at given radii but use a different overlap. Formula (1) is for the specified observable and sampling law. It does not directly give a coefficient for nearest-neighbor matching, overlap susceptibility, or preselected counts.

For either information field $\mathcal G$, let $m=E[X\mid\mathcal G]$. Conditional independence gives the identities

```math
 p Q_{\mathcal G}=\mathrm{Var}(m),\qquad
 p(Q_N-Q_o)=E\big[(E[X\mid\mathcal F_R]-E[X\mid\mathcal E_R])^2\big].   \tag{2}
```

Both curves are nonincreasing by projection, since for a smaller cavity one also knows the intervening annulus and can reconstruct the larger count. Use

```math
 \ell_\epsilon=\inf\{R\ge a:Q(R)\le\epsilon\}
```

as an explicit PTS length. The finite-grid result below also applies to the inputs of fits at finitely many radii.

## 2. A sharp lower bound without a Gibbs assumption

For any square-integrable, nonconstant real $\mathcal F_R$-measurable $Z$, the projection identity (2) and Cauchy–Schwarz give

```math
 pQ_N(R)\ \ge\ \frac{\mathrm{Cov}(X,Z)^2}{\mathrm{Var} Z}.    \tag{3}
```

The gap is exactly the squared norm of the part of $m-p$ orthogonal to $Z-EZ$. For $Z=N$ all quantities on the right are two-point data. More generally a linear statistic with weight constant inside the cavity is known. An exterior-only linear predictor can always use a weight zero there.

Suppose the centered covariance spectrum has density $\rho S(k)$ near zero with limit $`\rho S_*`$, and is a positive tempered measure elsewhere. Assume finite local second moments. Then

```math
 \boxed{\displaystyle \liminf_{R\to\infty}\frac{V Q_N(R)}v\ \ge\
       S_*=\frac1{1+\rho\xi_c^d}.}                                      \tag{4}
```

In particular no pure positive-rate stretched exponential can describe the ultimate decay for this protocol.

To prove (4), take real smooth compactly supported $\psi=1$ on the unit ball, $Z=\int\psi(x/R)\eta(dx)$. In the covariance formula use $`\widehat f(k)=\int e^{-ik\cdot x}f(x)\,dx`$ and spectral integration with factor $(2\pi)^{-d}$. The transform of the weight is $R^d\widehat\psi(Rk)$. Changing variables near zero and using Fourier inversion and Parseval gives

```math
 \mathrm{Cov}(X,Z)\to v\chi\psi(0)=v\chi,\qquad
 R^{-d}\mathrm{Var} Z\to \chi\int\psi^2 .
```

The part away from zero vanishes by rapid decay and temperedness. For a nonsmooth cell, mollify its indicator first, with boundary of zero volume, and use local second moments and bounded convergence. The cross integral is dominated using $|\widehat{1_C}|\le v$. Substitution in (3) and smooth cutoffs tending to the ball with $\int\psi^2\downarrow\omega_d$ prove (4). This taper avoids assuming that a sharp-window covariance converges merely from the existence of $`S_*`$.

## 3. Matching upper bound and the residual

Here are sufficient conditions at a **single** state. Distances are in fixed microscopic units.

1. Unit-cube counts have moments of all orders. For bounded observables $F,G$ on sets at distance $s$, with the support of $F$ covered by $m$ unit cubes and the other set possibly unbounded, assume

```math
 |\mathrm{Cov}(F,G)|\le K(1+m)^b e^{-c s}\|F\|_\infty\|G\|_\infty. \tag{5}
```

This concerns the original bulk law, with no count constraint on a cavity.
2. For separated translates of a fixed bounded test box, at distance greater than a fixed range, interiors are independent conditional on the rest. Their conditional count probabilities are functions of their respective exterior collars of that range. For some $`\delta>0`$, a positive fraction in expectation of the boxes have conditional probabilities of zero and one both at least $\delta$. These properties hold for an ordinary finite-range, finite-activity grand-canonical Gibbs fluid allowing voids and isolated insertions. They are hypotheses if phase selection imposes extra constraints.
3. Use the low-frequency spectrum in §2.

Under these conditions (1) holds. More precisely, writing $`M_x=E[\eta(x+C)-p\mid\mathcal F_R]`$, one has

```math
 \left\|M_0-\frac vV(N-\rho V)\right\|_2^2
       = O\!\left(\frac{\log V}{RV}\right),\qquad
 Q_o(R)=O(e^{-c'R}).                                                       \tag{6}
```

All constants may depend on the state. The proof needs neither a Gaussian field nor an assumed local central limit theorem.

### 3.1 Two consequences of mixing

In (5) one can replace the two sup norms by fourth-moment norms at the expense of a smaller exponential rate. Normalize the fourth norms and clip at $e^{cs/4}$. The discarded parts have second norm at most $e^{-cs/4}$ and the retained product costs at most $e^{cs/2}$. This also works for complex variables by separating components. In particular the variance of a count integral with weights bounded by one on $m$ cubes is $O(m)$, by summing the exponentially decaying cube covariances. Applying the bound to $X$ and the sign of its centered exterior conditional mean gives an exponential $L^1$ bound, hence an exponential $L^2$ bound by interpolation with the bounded fourth norm. This proves the open-cavity assertion.

For later use take a bounded compactly supported averaging kernel of integral one and let $D_x$ be the smoothed number density at $x$. Its integrated covariance is $\chi$, by (5) and the spectrum at zero. Likewise $\int\mathrm{Cov}(X,D_y)dy=v\chi$. Indeed the respective Fourier multipliers at zero are 1 and $v$, and the cross covariances are integrable. Therefore

```math
 \mathrm{Var}N=\chi V+O(R^{d-1}),\qquad
 \mathrm{Cov}(X,N)=v\chi+O(e^{-c'R}).                               \tag{7}
```

For the first identity integrate the smoothed covariance against the volume of intersection of two balls, which differs from $V$ by at most $O(R^{d-1}|y|)$ for displacement $y$. Undoing the smoothing changes the weight only in a bounded-width boundary layer. Its covariance with the full count is $O(R^{d-1})$ by the cube sum. The boundary error against $X$ is exponentially small.

### 3.2 The conditional profile is flat deep inside

We prove, for every fixed $`A>0`$, with a sufficiently large $L_A$,

```math
 \sup_{|x|\le R-L_A\log V}\|M_x-M_0\|_2=O(V^{-A}).                        \tag{8}
```

The two probes are in the **same** frozen cavity. For any exterior variable $|Z|\le1$ define $`T(F)=E[F Z e^{itN}]`$, $-\pi\le t\le\pi$. First we show that $T(\eta(x+C)-\eta(C))$ is smaller than any prescribed inverse power, uniformly in $Z,t,x$ with the corresponding margin.

For $|t|\ge V^{-1/3}$, place $n\asymp V$ test boxes in the ball, avoiding both probes, with disjoint separated collars. Call a box good if it satisfies the two probability bounds in condition 2. Except with probability $O(V^{-j})$ for any fixed $j$, at least a fixed positive fraction are good. Here are details of that concentration argument. The centered indicators have a sum with $2j$-th moment $O(n^j)$. For each fixed order $k\ge2$, their joint cumulant, defined by the partition sum

```math
 \kappa(Y_1,\ldots,Y_k)=
 \sum_\pi (|\pi|-1)!(-1)^{|\pi|-1}\prod_{B\in\pi}E\prod_{i\in B}Y_i ,
```

decays exponentially in the diameter of their locations. Indeed split at the longest edge of a minimal spanning tree, whose length is at least the diameter divided by $k-1$. The two groups are separated by at least this edge length between their locations, since a shorter crossing edge could replace the deleted one. Passing to their fixed collars costs only a constant in the exponential bound. Factor each mixed moment across this split using (5). The exactly factored cumulant vanishes by independence of the two groups (equivalently take the mixed coefficient in the logarithm of the moment generating polynomial). This leaves an exponentially small error. Summation with one location fixed is bounded, so each sum cumulant is $O(n)$. In the moment expansion into products of cumulants no singleton survives, giving the claimed bound and then the probability estimate by Markov's inequality.

Condition off the boxes. A good box has count characteristic function of squared modulus at most $1-2\delta^2(1-\cos t)$, by taking two independent draws. Multiplication yields $e^{-c_1 Vt^2}$ in modulus when enough boxes are good. The probes are outside those boxes. Cauchy–Schwarz handles the exceptional event using their second moments. This proves the high-frequency claim.

For $`|t|< V^{-1/3}`$, start with $F_0=\eta(x+C)-p$. Fix an integer $q$, set $h=K_0\log V$, $`J_j=\eta(B_{a+(j+1)h}(x))`$ and iterate for $`0\le j<q`$

```math
 F_{j+1}=(F_j-EF_j)(1-e^{-itJ_j}).
```

All balls lie inside the cavity with a large enough margin. Since $Ze^{it(N-J_j)}$ is supported outside the enlarged ball,

```math
 T(F_j)=EF_j\,T(1)+T(F_{j+1})
          +O\big((1+qh)^{db} e^{-c_2 h}\|F_j\|_4\big).                  \tag{9}
```

For fixed $q$, $`\|F_j\|_4\le C_q(|t|(1+qh)^d)^j`$ by $|1-e^{-iu}|\le |u|$, Hölder, the unit-cube moments and iteration starting with sufficiently high moments. The coefficients $EF_j$ are identical for $x$ and 0 by stationarity. On subtracting the two iterations all the $T(1)$ terms cancel. Taking $q$ large for the desired power, then $K_0$ large, proves the low-frequency claim.

Fourier inversion now bounds $`E[(\eta(x+C)-\eta(C))Z\,1_{\{N=n'\}}]`$ by the same arbitrary inverse power for every integer $n'$. Choose $Z$ separately for each $n'$ as the sign of the exterior conditional expectation of the count difference times that indicator. Summing for $n'\le V^2$ bounds the $L^1$ norm of $`M_x-M_0`$ there. The rest is negligible to arbitrary order by the moment bound $`\|N\|_j=O_j(V)`$ and Cauchy–Schwarz. Interpolating with the bounded fourth norm proves (8).

### 3.3 Spatial averaging and the length

Integrate $M_x$ over the ball eroded by $L_A\log V$ and divide by its volume $V'$. By (8) this gives $M_0$ up to $O_{L^2}(V^{-A})$. Before conditional expectation, the integral of translated centered counts is the centered number integral with weight equal to $v$ except within $O(\log V)$ of the boundary, between 0 and $v$ there and zero outside. Its difference from $v(N-\rho V)$ has variance $O(R^{d-1}\log V)$ by the cube sum. Projection contracts the norm, $N$ is known, and $V'/V=1+O(\log V/R)$. This proves (6). In squaring, use the exact cross term

```math
 E[M_0(N-\rho V)]=\mathrm{Cov}(X,N).
```

Equations (6) and (7) then give (1), including the stated error, and bound the gap in (3) with $Z=N$ by $O(\log V/(RV))$.

Consequently in the order of limits *fixed state, then vanishing threshold*, monotonicity and squeezing by $`(1\pm o(1))v S_*/V`$ yield

```math
 \boxed{\displaystyle
 \lim_{\epsilon\downarrow0}\epsilon\,\ell_\epsilon^d
        =\frac{v}{\omega_d(1+\rho\,\xi_c^d)} .}                          \tag{10}
```

For two temperatures at equal density and cell size the limiting ratio of the radii is the $d$-th root of the ratio of the two $`S_*`$'s. This is an inverse trend if $\xi_c$ grows. The order of limits matters. A small $`S_*`$, a large mixing scale or rare allowed insertions can push (1) far beyond accessible radii. The result gives no license to take a fixed experimental threshold through a glass transition using (10).

## 4. What happens at finite radii? A local independence theorem

Here is a separate result for a regular branch, valid at any density under its hypotheses. The construction varies the interaction **between models**, keeping it fixed as temperature changes within a model.

**Theorem.** Take a one-component hard core of diameter $`\sigma>0`$ and a bounded radial pair interaction outside the core, zero beyond $`b_0>\sigma`$, strictly of one sign almost everywhere just inside $b_0$. Take $C=B_a$, $`0<2a<\sigma`$. Fix a finite list of distinct positive inverse temperatures $\beta_i$ at the same density with $`0<S_{*,i}<1`$. At each temperature choose any finite list of distinct radii $`R>a`$. Under the branch assumptions below, the attainable vectors

```math
 \big( H_i,\ (Q_{N,i}(R))_{R\ \mathrm{chosen\ at}\ i}\big)_{i}
                                                                         \tag{11}
```

contain an open neighborhood of the reference vector. Perturbations may be chosen arbitrarily small for sufficiently small prescribed changes. In particular, one can hold all these overlap data exactly fixed while changing every $H_i$ independently. If the chosen radii include the threshold crossings, the same holds for those lengths. One can also hold the $H_i$'s fixed and move the crossings in either direction.

**Branch assumptions.** The reference states are stationary isotropic finite-activity Gibbs laws with the usual local grand-canonical specification and (5). For each finite list of the bounded, local, rotation-invariant energy densities $Y$ used below, assume that sufficiently small additions $\lambda\int Y_x dx$ and changes in log activity $u$ admit a homogeneous isotropic branch with regular equilibrium response. Here $Y_x$ denotes the translate to $x$. Concretely, local expectations and $\chi$ are $C^1$ with the integrated covariance and third-cumulant derivatives derived below, with the local Gibbs specification throughout the neighborhood. A sufficient condition is local convergence (for bounded local observables) of grand-canonical periodic Gibbs boxes throughout a neighborhood, with (5) uniform there and in box size using periodic distances. The neighborhood and mixing constants for this sufficient condition may depend on the **fixed** list of perturbations and their ranges. No uniformity as ranges increase is required. If a whole interval of supercooled states is required between the sampled temperatures, persistence of that branch along the interval is an additional physical hypothesis.

These are substantial assumptions. In particular a metastable liquid selected by excluding crystalline configurations through a global constraint need not have this specification or response. We do not establish these assumptions for a named glass former. The allowed perturbations are finite-range, permutation invariant and may involve many particles. A bounded local density yields an extensive perturbation, and after subtracting its value on the empty configuration its total magnitude is bounded by a constant times particle number. The hard core is unchanged.

### 4.1 Local response of the overlap

Work first at one temperature. Use $D_x$ from §3 with a radial kernel. For local observables define

```math
 \mathcal B(F,Y)=\int\mathrm{Cov}(F,Y_x)\,dx,\qquad
 \mathcal K(Y)=\iint \kappa(D_x,D_y,Y)\,dx\,dy.
```

Write $D=D_0$. The symmetric form $\mathcal B$ is positive semidefinite, as seen by taking the limiting covariance per volume of the spatial integrals over increasing cubes. In particular $\mathcal B(D,D)=\chi$. At fixed $u$ the derivatives with respect to $\lambda$ of $EF$ and $\chi$ are $-\beta\mathcal B(F,Y)$ and $-\beta\mathcal K(Y)$. The derivatives with respect to $u$ are $\mathcal B(F,D)$ and $\mathcal K(D)$.

For the sufficient condition above, differentiate the finite-box normalized weight $`\exp(uN_{\rm box}-\beta E_{\rm box})`$. Differentiating a covariance inserts a third cumulant. Use $`\int D_x dx=N_{\rm box}`$ on the torus and translation invariance to evaluate the variance per volume and its derivative. All required integral tails are uniformly negligible by the spanning-tree split in §3.2 for fixed bounded local factors. Thus values and derivatives converge pointwise. The derivatives are locally equicontinuous because a further differentiation introduces at most fourth cumulants with the same integrable bounds. This proves the $C^1$ formulas by integrating derivatives along parameter segments. In particular the variance per volume limit equals the integrated infinite-state covariance, hence the nonzero-wave-vector limit $\chi$. This argument avoids interchanging a large interaction range with the zero-wave-vector limit.

Since $`\partial_u\rho=\chi>0`$, adjust $u$ separately at each temperature to keep $\rho$ fixed. The response formulas at fixed density become

```math
 \partial_\lambda EF=-\beta\mathcal B_\perp(F,Y),\qquad
 \partial_\lambda H=\frac{\beta}{\chi^2}
  \left[\mathcal K(Y)-\frac{\mathcal B(D,Y)}{\chi}\mathcal K(D)\right],
 \quad
 \mathcal B_\perp(F,Y)=\mathcal B(F,Y)-
 \frac{\mathcal B(F,D)\mathcal B(D,Y)}{\chi}.                            \tag{12}
```

Put $`m_R=E[X\mid\mathcal F_R]`$. At the reference model this is local. It depends only on $N$ and the exterior within range $b_0$ of the cavity by the Gibbs specification. Define the fixed observable

```math
 B_R^{\rm obs}=2X m_R-m_R^2.
```

The response of $pQ_N$ at fixed $\rho$ is exactly the response of $E B_R^{\rm obs}$ with the observable held fixed. Indeed for any $\mathcal F_R$-measurable $g$,

```math
 E[2Xg-g^2]=E[m_R^2]-E[(m_R-g)^2].
```

In the perturbed state choose $g$ equal to the reference predictor. The conditional weight changes by an exponential tilt whose log oscillation is $O(|\lambda|)$ for fixed $R$ and finite perturbation range. Only the integral over centers that can see the cavity matters, and activity cancels at fixed count. The two predictors thus differ uniformly by $O(|\lambda|)$ on allowed configurations. The quadratic loss is second order. This reasoning applies at neighboring parameters too, and the conditional predictors and their derivatives are bounded local functions there by differentiation of the conditional ratios on the common allowed support. In particular the response is continuous. For clarity, along each fixed finite parameter list the derivatives of local expectation as linear functionals on bounded observables of a common window are locally bounded in operator norm. This follows directly under uniform mixing, or from the uniform boundedness principle applied to difference quotients and then to the continuous derivatives on a compact parameter neighborhood. Hence replacing the fixed score by a nearby one continuous in sup norm preserves continuity of the derivative. This argument accounts for the change of the re-equilibration law as well as the change of the reference law.

### 4.2 The overlap responses have full rank

For distinct chosen radii the matrix $`(\mathcal B_\perp(B_R^{\rm obs},B_{R'}^{\rm obs}))`$ is positive definite. We give the details because a rank assumption on measured overlaps could hide the central issue.

For a local density $F$ and a finite isolated pattern $P$, write

```math
 I_F(P)=\int [F_x(P)-F_x(\varnothing)]\,dx,\qquad
 J_F(y)=I_F(\{0,y\})-I_F(\{0\})-I_F(\{y\}).
```

Use the local Gibbs formula as the version of the predictor on isolated patterns. $J_D=0$. For $F=B_R^{\rm obs}$, $J_F(y)=0$ for $`|y|>2R+b_0`$. Indeed the score is zero with no particle in the ball, and a lone interior particle cannot be affected by the other point at these separations.

For $s=|y|$ just below $2R+b_0$, the only nonadditive contribution occurs with one particle in the ball near its edge and the other outside at center-distance $t$ just below $R+b_0$. The inside particle misses $C$, both cannot be inside, and the exterior point does not interact with any candidate position in $C$. Relative to the isolated inside particle, the predictor changes from $v/V$ to

```math
 \frac{v}{V+\int_{B_R}[\exp(-\beta U(|z-t e_1|))-1]dz},                  \tag{13}
```

where $U$ includes the hard core and $e_1$ is a unit vector. The integral samples only the outer sign-definite part of the interaction where it is nonzero. The intersecting cap has positive volume for $`t<R+b_0`$. The score changes by the difference of the negative squares. Its sign is fixed and strict on a positive-volume set of cavity centers because the balls of radii $R$ and $R+b_0$ about the two particles overlap. Thus $J_F$ is nonzero there. The same argument works for pure hard spheres with $b_0=\sigma$ and integrand $-1$ on the cap.

Take any nonzero linear combination of the scores and subtract any multiple of $D$, giving $F$. Use the largest radius with nonzero coefficient. Just inside its outer separation edge all smaller-radius $J$'s vanish, so $J_F$ is nonzero on a set of allowed separations of positive measure. Consequently at least one of the empty, single and two-particle patterns has integrated value different from another on sets of positive conditional probability.

To see that this implies $`\mathcal B(F,F)>0`$, pack a large observation cube with a positive density of disjoint fixed-size boxes separated by more than the interaction range and twice the support radius of $F$. Keep them away from the edge of the observation cube. Conditional on the complement the interiors are independent, and the spatial integral of $F$ splits into their separate contributions and a constant. Each box is large enough for the test patterns deep inside with an empty buffer wider than twice the support radius and the interaction range. The empty box and the buffered patterns have positive conditional weight for almost every exterior by finite activity, the hard core and finite allowed energies. Their changes of the integral are exactly the isolated changes above. Hence the expected conditional variance per box is strictly positive and is the same by stationarity. Summing gives a positive lower bound per observation volume. Minimizing over the subtracted density multiple gives the claimed positive definiteness by (12).

### 4.3 Separating the zero-wave-vector response

We use a product of distant local factors to isolate the response of the integrated density covariance. For bounded local factors $Y_j$, place their centers at distinct integer multiples of $L e_1$, multiply and average over the direction $e_1$ to obtain $Y^{(L)}$. The factors used here are radial. Write $`m_j=EY_j`$. For fixed radial $F$,

```math
 \begin{aligned}
 \mathcal B(F,Y^{(L)}) &=
    \sum_j \mathcal B(F,Y_j)\prod_{h\ne j}m_h+O(e^{-c'L}),\\
 \mathcal K(Y^{(L)}) &=
    \sum_j\mathcal K(Y_j)\prod_{h\ne j}m_h\\
    &\quad+2\sum_{j<l}\mathcal B(D,Y_j)\mathcal B(D,Y_l)
                           \prod_{h\notin\{j,l\}}m_h+O(e^{-c'L}).
 \end{aligned} \tag{14}
```

For a proof expand each moment into cumulant partitions, keeping the internal factors separate. In the covariance subtraction only partitions linking the external probe to an internal factor survive. For the third cumulant both external variables must be linked to the internal product, in the same block with an internal factor or in separate blocks each meeting the product. This follows directly by subtracting the partitions in which one of the three groups is disconnected. Any block with two internal locations is exponentially small by the diameter bound in §3.2. Integrating its external locations preserves exponential smallness, since half the exponential controls the separation and the rest is integrable in displacements from one internal point. Surviving blocks with one internal factor give exactly (14), with the two assignments of the external variables accounting for 2. Isotropy makes the directional average harmless.

Use $Y^{(L)}$ with factors $D-\rho,D-\rho$ and multiply by $1/2$. Then $\mathcal B(F,Y^{(L)}/2)=O(e^{-c'L})$ for every fixed local $F$, while $\mathcal K(Y^{(L)}/2)=\chi^2+O(e^{-c'L})$. By (12),

```math
 \partial_\lambda H=\beta+O(e^{-c'L}),\qquad
 \partial_\lambda Q_N(R)=O_R(e^{-c'L}).                                \tag{15}
```

This particular perturbation is just a radial pair shell after expanding the two smoothed densities and integrating over translations, up to a constant and a one-body term. It works at every sampled temperature at once. Distant pairs can carry appreciable integrated response with exponentially small first-order effects on fixed cavities. Related weak long-range interaction limits are classical, e.g. [Lebowitz and Penrose](https://doi.org/10.1063/1.1704821) and [Gates](https://doi.org/10.1016/0378-4371(75)90036-9). Equation (15) is a derivative at finite range with an explicit cavity comparison.

### 4.4 One Hamiltonian on the temperature grid

The reference laws at different temperatures are distinguishable by bounded radial local observables. Otherwise all local laws coincide by rotation averaging. Under the common law, on an empty exterior collar the relative conditional densities for two isolated particles at two sets of separations, one outside the interaction and one in the nonzero tail, would then have to agree. Their Boltzmann ratios differ at distinct $\beta$'s. For a target $i$, choose for each $j\ne i$ a radial local observable $A_{ij}$ rescaled and shifted to have mean 1 at $i$ and 0 at $j$.

Append **three** distant copies of each $A_{ij}$ to the list of factors in (14), all at distinct sites. At any other sampled temperature at least three means vanish, so both limits in (14) vanish. At $i$ use in turn the following original factors.

* For each radius use $`B_R^{\rm obs}-E_i B_R^{\rm obs}`$, with the predictor calculated at the target reference state. Its zero mean kills all the extra terms in the first line of (14). Thus the overlap-response block is the invertible matrix of §4.2 times $-\beta_i/p$.
* For the last column use the two centered densities and factor $1/2$ from (15). The two zeros kill all extra terms in both lines of (14), leaving a zero overlap column and $H_i$ derivative $\beta_i$ in the limit.

All these functions are fixed once built. No temperature parameter in the Hamiltonian is changed during cooling. The limiting Jacobian is block triangular within temperature and block diagonal across temperatures, with nonzero determinant. Hence some **finite** $L$ already has nonzero determinant. The inverse function theorem in the coefficients of these finitely many perturbations at that $L$ proves (11). There is no claim about the size of the resulting neighborhood.

For the threshold assertion, the fixed-count curve is continuous and strictly decreasing for $`R>a`$ in this class, including the bounded perturbations. For $`R_2>R_1`$ the finer information is the coarser information plus the annulus configuration. In the variational formula in §4.1 replace the optimal finer predictor by its value with an empty annulus (extended in $[0,1]$ wherever necessary). The resulting coarser predictor agrees except on an event of probability at most $`\rho |B_{R_2}\setminus B_{R_1}|`$, bounding the loss in $pQ$ and proving continuity. For strictness take a larger cavity with exactly one particle and empty surrounding collar wider than the interaction range. The particle has positive probability both in the annulus and in $C$. The finer predictor vanishes when the particle is in the annulus and has positive mean on the rest, giving strict projection gain. Thus an equality at a prescribed radius fixes the crossing exactly, and opposite small changes at that radius move the crossing to opposite sides (use continuity in the coefficients at bracketing radii).

In particular even normalized growth ratios can change at fixed sampled PTS data. With three or more distinct PTS lengths the sampled $\log \xi_c$ values can leave any exact straight-line fit to $\log\ell_\epsilon$, including one with model-dependent slope and intercept. The theorem does not exclude an approximate or asymptotic scaling inside a narrower class of interactions.

### 4.5 If the cavity exchanges particles

At fixed density the same fixed-score argument works for $Q_o$. The predictor is local by the finite-range specification, and the change of log activity now also enters the conditional tilt, with bounded count by packing. Thus (15) holds for $Q_o$ at every fixed radius as well. In particular a differentiable model-independent rule recovering $H$ from any finite list of these open-cavity overlaps would contradict (15) by the chain rule.

There is also an exact local statement that does not need a strict-crossing hypothesis. Let $P$ collect any finite set of open or fixed-count overlap values on the grid, including combinations of these protocols. In the space of all allowed local perturbation directions, the image of the derivative of $`(P,(H_i)_i)`$ is a linear subspace of a finite-dimensional space, hence closed. The last columns of §4.4 show that it contains every vector $(0,h)$. Therefore the $H_i$ add exactly $m$ independent rows to the rank of $P$, where $m$ is the number of temperatures. This remains true at a many-body base point with the same mixing and response hypotheses, provided the laws are still distinguishable by radial local observables.

If the rank of the overlap derivative is locally constant, hold $P$ fixed and vary all $H_i$ exactly nearby. Indeed choose finitely many perturbations realizing the rank of $P$ and the extra $m$ columns. Use an independent subset of the rows of $P$ and all the $H_i$ as local coordinates by the inverse function theorem. The omitted rows of $P$ have zero derivative in the $H_i$ coordinates throughout a small coordinate box by the rank condition, so remain constant there when the selected overlap rows are fixed. Such a rank condition holds, for example, at a point of maximal overlap rank in an open family satisfying the hypotheses, since an invertible minor stays invertible. We do not presume full overlap rank for open cavities or infer a tail like (1) for them.

## 5. A pair interaction with opposite cooling trends

Here we dispense with the regular-branch assumption, at the cost of working in a dilute fluid. The proof gives a sign result in every dimension, including three. Take diameter 1 hard spheres and set $a=1/4$, $R_0=2$. Use a fixed outer pair energy $w$ in energy units for which $t=\beta$. Define the shells

```math
 A=\{9/2<|y|<19/4\},\qquad B=\{6<|y|<7\}.
```

Consider two different pair models

```math
 w_-=-1_A+1_B,\qquad w_+=1_A .
```

For every sufficiently small fixed $`\rho>0`$ there is a common $`\epsilon>0`$ and a nonempty positive interval of $t$ on which **both** models have strictly increasing $\xi_c$ as $t$ increases. Model $-$ has strictly decreasing $\ell_\epsilon$, and model $+$ strictly increasing $\ell_\epsilon$. The threshold is fixed across temperatures and equals $`Q_N(R_0)`$ of the hard-sphere reference at that density. It tends to $8^{-d}$ in the dilute limit. These fluids provide a check on what is possible for particle correlations alone. They are not examples of glass formation.

### 5.1 Justification of low-density expansions

We include the needed convergence argument. We use the Kirkwood–Salsburg recurrence as in the approach of [Jansen](https://arxiv.org/abs/1807.10725) and give the bound for both signs of the outer potential below. Write $`e_t(y)=1_{\{|y|\ge1\}}\exp[-t w(y)]`$, $`f_t=e_t-1`$, and let $z$ be activity. Work first in periodic cubes of side greater than four times the interaction range. In a compatible configuration only a bounded number $P$ of particles can lie within range of any position, by disjoint balls of radius $1/2$. Thus inserting one allowed particle costs a factor of modulus at most $e^{|t|P}$. For real parameters the finite-volume factorial moment densities $r_n$ are bounded by $(z e^{|t|P})^n$, by direct insertion into the grand partition sum. They vanish on incompatible tuples. With $r_0=1$, $`X'=(x_2,\ldots,x_n)`$, they obey

```math
 r_n(x_1,X')=z\prod_{j=2}^n e_t(x_1-x_j)
  \sum_{k\ge0}\frac{1}{k!}\int \prod_{l=1}^k f_t(x_1-y_l)
                          r_{n-1+k}(X',y_1,\ldots,y_k)\,d\mathbf y.       \tag{16}
```

Indeed remove the first particle, keep its factors with the other specified particles, expand its product with the unlisted particles using $1+f_t$, and count ordered selections. On forbidden tuples set the output to zero.

On the sup norm over all compatible tuples of all positive orders, the linear part has norm at most

```math
 |z|\, e^{|t|P}\exp\!\left(\int |f_t|\right).
```

This is less than $1/2$ on a sufficiently small complex activity disk uniformly for $t$ in a fixed small complex disk. Iteration starting with zero positive orders gives a uniformly convergent analytic solution and agrees with the real finite-volume correlations. The coefficient of $z^m$ vanishes for $`n>m`$, since a step can reduce order by at most one. At any finite step only bounded neighborhoods of the input points are accessed, so coefficients stabilize locally as box size tends to infinity, and convergence is uniform on smaller disks. On fixed windows there is a packing bound, so factorial moment inversion is a finite inclusion-exclusion formula giving convergence in local total variation for real parameters. This constructs consistent stationary isotropic local laws. Their Gibbs conditional identities pass through the limit since the conditional kernels are local. The same iteration in free Euclidean space is rotation invariant.

For clarity, the connected pair function $`r_2(x,y)-r_1^2`$ has an exponentially small tail, uniformly in the boxes. Its coefficient of $z^m$ vanishes when the distance exceeds $7m$. This follows formally by expanding the logarithm of the grand partition sum with activity multiplied by $1+h(x)$. Each order is a sum of graphs with edges $f_t$, by expanding $\prod(1+f_t)$. Grouping by connected components exponentiates the sum over connected graphs (the factorial counts the label partitions). Two functional derivatives in $h$ select the two distinct roots in the connected sum, giving exactly the factorial covariance. A connecting path has at most $m-1$ edges of length at most 7. The geometric coefficient bound on a smaller activity disk follows from (16) by Cauchy's estimate, so summing from that minimal order proves the tail claim. In particular $\chi=z\partial_z\rho$ by finite-box number differentiation and passage to the limit using the integrable bound, including the diagonal self term. This use of equilibrium response is confined to the Gibbs calculation.

Equation (16) gives

```math
 \rho=z+z^2\int f_t+O(z^3),\qquad r_2(x,y)=z^2 e_t(x-y)+O(z^3).
```

Invert the first analytic series at zero. At fixed small positive density, uniformly for small $t$, we have

```math
 S_*=1+\rho\int f_t+O(\rho^2),\qquad H=-\int f_t+O(\rho).
```

These expansions can be differentiated in $t$ with the same remainder orders on smaller disks. Thus $`0<S_*<1`$ for small $\rho,t$ and

```math
 \left.\partial_t H\right|_0=\int w + O(\rho)>0                         \tag{17}
```

for both choices. The far shell has greater volume than the near one.

### 5.2 The other sign is decided by cavity geometry

For any bounded local observable $F$ held fixed on a window of bounded size, expansion in subsets of the observed points gives

```math
 EF=F(\varnothing)+\rho\int [F(\{x\})-F(\varnothing)]\,dx
   +\frac{\rho^2}{2}\iint e_t(x-y)\Delta_{xy}F\,dx\,dy+O(\rho^3),
```

where $`\Delta_{xy}F=F(\{x,y\})-F(\{x\})-F(\{y\})+F(\varnothing)`$.
Indeed the subset coefficients are inclusion-exclusion differences at the empty configuration, integrated against $r_n/n!$. The series on a fixed window stops by packing. The remainder has the same order after differentiation, uniformly for uniformly bounded observables on that window.

At $t=0$ use the reference score $F=B_R^{\rm obs}$ from §4.1. Its hard-sphere predictor depends on the count and the nearby exterior, independently of activity. The quadratic-loss identity applies here, since the bounded shell energy seen by the fixed cavity changes the conditional exponent uniformly by $O(t)$. Thus differentiating the **fixed** score suffices. Translating the two points together yields

```math
 \left.\partial_t Q_N(R)\right|_0=
   -\frac{\rho}{2v}\int w(y) J_{B_R^{\rm obs}}(y)\,dy+O(\rho^2).         \tag{18}
```

For $R=2$, $J=0$ on $B$ by the separation bound of §4.2. On $A$ the two particles cannot both be inside. For a nonzero interaction with the predictor the inside point must miss $C$ and the outside point is farther than $1+a$ from the center. Its excluded cap reduces the available volume, so $m_R$ increases and $-m_R^2$ decreases. There is positive measure of such centers and no contribution of the opposite sign. Thus $`J<0`$ throughout $A$.

One explicit uniform bound, with $\omega_d$ the unit ball volume, is

```math
 -J(y)\ \ge\ 2\omega_d (1/16)^d (v/V)^2 (1/64)^d,\qquad y\in A,\quad R=2. \tag{19}
```

Place the two particles at $0,s e_1$. Restrict cavity centers to the ball of radius $1/16$ about $(15/8)e_1$. Their distance from the outside point is at most $47/16$. The cap in the radius-2 cavity contains a ball of radius $1/32$ centered at distance $63/32$ from the cavity center toward the exterior point. Its volume fraction is $64^{-d}$. Use $(1-u)^{-2}-1\ge 2u$ for the excluded fraction $u$, and retain just this orientation of the two points.

It follows that (18) is negative for $w_-$, positive for $w_+$, for small enough $\rho$. These strict signs persist for radii in a neighborhood of 2 and small positive $t$. To justify that step, on a common bounded window the actual predictor at $R,t$ is a ratio of finite integrals over allowed mobile positions at the given count. Almost every sampled pattern has no particle on the moving boundary at a given limiting radius and has a positive-volume allowed set (strict hard-core inequalities almost surely). Dominated convergence applies as the radius and parameter vary, since the moving surfaces have volume zero. Derivatives of the predictor in $t$ are conditional covariances with a uniformly bounded local energy. Local densities and their derivatives converge in the integrated formulas by (16) and finite inclusion-exclusion. This proves joint continuity of the overlap and its $t$ derivative. At $t=0$ the one-point term above gives $Q_N(2)=v/V+O(\rho)$, using the isolated single-particle predictor $v/V$. By strict decrease and continuity in radius from §4.4 the crossing stays in the indicated neighborhood. Comparing two temperatures at the first crossing now proves the claimed strict trends along the interval.

### 5.3 Exact independent variation on a finite temperature grid with pair forces only

The dilute argument gives more than opposite slopes. Fix any distinct positive $`\beta_1,\ldots,\beta_m`$, and any finite radii $`a<R_1<\cdots<R_k`$ with $a=1/4$. There exist bounded, nonnegative, finite-range radial shoulders outside a unit hard core such that, at all sufficiently small common densities, (11) is locally onto **using changes of the shoulder heights alone**. Use the same radii at each temperature, taking the union if needed. The result also holds with the sampled radii replaced by the actual crossings of the fixed thresholds $`\epsilon_j=v/|B_{R_j}|`$.

Here is the construction. For each $j\le k$ choose $s_j$ just below $2R_j+1$, above $2R_j$, above 1, and above every $2R_l+1$ with $`l<j`$. Take $`s_{k+1}>2R_k+1`$. For the pure hard-sphere score write $`J_j(s)=J_{B_{R_j}^{\rm obs}}(s e_1)`$. By §4.2 the matrix

```math
 G=\begin{pmatrix}
 ( -J_j(s_h)/(2v))_{1\le j\le k,\,1\le h\le k+1}\\
 1\quad\cdots\quad 1
 \end{pmatrix}
```

is nonsingular. Its upper $k$ rows have a triangular first $k$ columns with nonzero diagonal and a zero last column.

Near each $s_h$ place $m$ disjoint thin concentric shells $A_{hl}$, $1\le l\le m$, of outer pair energy $l$, zero elsewhere outside the core. For example use radial intervals $`(s_h+2l\delta,s_h+(2l+1)\delta)`$ with sufficiently small $`\delta>0`$. Keep all heights as separate parameters. The proof of (16) works on any fixed bounded parameter neighborhood with the maximum range replacing 7 and the maximum energy in the insertion bound. It gives joint analyticity of the local laws and $\chi$ at small activity in the heights. At a fixed radius, the conditional predictor is also analytic locally in the heights on the common allowed support. Indeed the bounded number of relevant pairs gives a uniform small complex tilt for which the conditional normalizing ratio stays within $1/2$ of 1. Density inversion is regular at zero. All reference values satisfy $`0<S_*<1`$ at small positive density because the interactions are repulsive.

Divide each Jacobian column by its shell volume and each overlap row by $\rho$. For fixed shell widths, as $\rho\downarrow0$, the column for $A_{hl}$ at temperature $i$, in row order $`Q_N(R_j)`$ then $H$, tends to

```math
 \beta_i e^{-\beta_i l}
 \left(\left(-\frac{1}{2v|A_{hl}|}\int_{A_{hl}} J_{i,j,\delta}(y)\,dy\right)_{j=1}^k,\ 1\right)^{\!T}.                                  \tag{20}
```

Here $J_{i,j,\delta}$ is computed from the actual predictor for the shoulders. This follows from the same fixed-score differentiation as (18), now with the Boltzmann factor on the differentiated shell. The fixed-count predictor is independent of activity.

We justify the thin-shell limit even when two points can be inside a larger cavity. At each fixed radius the zero- or one-particle predictors converge to those for the pure hard core. For one particle with an exterior neighbor the change of either configuration integral is bounded by a constant times the total shell volume. With both points inside and no other particles nearby, the predictor integrates over two mobile positions, and the change is bounded by a constant times the cavity volume times the total shell volume. All required hard-core denominators are positive for almost every center where the indicated pattern occurs. In particular, two interior particles at separation $`s_h>1`$ in the limiting pattern have a positive-volume feasible set whenever both are strictly inside. For any sequence $s\to s_h$, the classification of the two positions as inside, outside, or in the cell is eventually constant for almost every center. The hard-core integrals are continuous there by dominated convergence. All score integrals have common bounded support and bounded integrands. Consequently $`J_{i,j,\delta}(s e_1)\to J_j(s_h)`$ along every such sequence as $\delta\to0$, giving the same limit for the shell averages. These arguments also allow radii tending to $R_j$.

The resulting matrix is, up to ordering, the tensor product of $G$ and $`(\beta_i e^{-\beta_i l})_{i,l}`$. The latter is a Vandermonde matrix in the distinct $e^{-\beta_i}$ with rows scaled by $`\beta_i e^{-\beta_i}`$. Thus first choose sufficiently small **positive** widths, then sufficiently small **positive** density. The actual Jacobian has full rank. The inverse function theorem proves the assertion. For the threshold variant, the isolated one-particle term gives $`Q_N(R)=v/|B_R|+O(\rho)`$ at each fixed $R$. Bracketing proves convergence of the crossings to $R_j$. The subset expansion has uniform remainder for radii in a compact neighborhood, and the continuity argument above at fixed widths gives (20) at those crossings as well. One freezes the reference crossing radii when taking the Jacobian. Strict decrease then fixes the lengths exactly when those overlaps are fixed.

**Conditional extension beyond low density.** For fixed sampling radii the rank test is an analytic determinant in the following precise sense. Let $U_0$ be any other bounded finite-range pair tail with the same core, and $U_1$ the shoulders just constructed. Include the interpolation $`U_0+s(U_1-U_0)`$ and the independent changes to the chosen shell heights. Suppose the finite grid observables admit a common real-analytic continuation in these parameters and density on a connected open region containing the dilute full-rank point and some denser states. The determinant for the height derivatives is analytic there and nonzero at the dilute point, hence its nonzero set is open and dense in this region by the identity theorem. For small density, analyticity along the compact interpolation follows directly from (16). Continuation to supercooled densities is an extra hypothesis. The argument gives no conclusion at a singularity or on a prescribed slice entirely contained in the zero set. It concerns finite-radius data and does not require the crossing radius itself to be analytic.

### 5.4 Sharpness and a reversal with threshold in the very same model

For completeness, (5) holds at sufficiently small activity in these continuum examples. Partition space into little cubes of diameter below 1, with at most one particle each. Each conditional one-cube distribution puts probability at most $`p_0=z\,|\text{cube}|e^{|t|P}`$ on nonempty configurations, by comparing to the empty weight. Two such distributions can be coupled with disagreement probability at most $p_0$ using their common mass at empty. They agree identically if all neighbors within interaction distance agree. Let $M$ bound the number of neighboring cubes and take $`\alpha=M p_0<1`$.

Here are details to obtain a bound independent of the size of the exterior set. Surround the support of a bounded $F$ by $h$ layers of neighbors, with a fixed exterior. Compare two Gibbs laws in this finite region with any two admissible exteriors. Start with a coupling of the two laws and repeatedly choose a uniform interior cube, resampling both conditional distributions as above. Each marginal is invariant by conditioning. If $d_i$ is the time-averaged probability of disagreement at cube $i$ over $n$ updates in a region of $K$ cubes, telescoping the one-step bound gives

```math
 d_i\le p_0\sum_{j\sim i}d_j+K/n ,
```

using 1 outside. Iterate $h$ times and send $n$ to infinity for this fixed region. Each support cube contributes at most $\alpha^h$ to the limiting upper bound. A union bound controls the difference of expectations by $`2\|F\|_\infty`$ times the number of support cubes times $\alpha^h$. For a separated observable $G$ choose $h$ proportional to the distance so that $G$ is exterior, and condition on that exterior. This proves (5). The compact temperature intervals in §5 can be chosen with uniform constants at sufficiently small density. The separated-box condition holds by the finite-range specification and positive probability of empty collars.

Thus the leading constant in (4) is attained by actual continuum fluids with $`0<S_*<1`$. Moreover, fix any two temperatures strictly ordered in the interval for model $+$. The colder sample has the **larger** radius at the threshold in §5 and the **smaller** radius at every sufficiently small positive threshold by (10) and (17). Its overlap exceeds the hotter overlap at the hot crossing and falls below it at sufficiently large radius. The two continuous curves must cross. This reversal requires no change of density, Hamiltonian, cell or count protocol between the two comparisons.

## 6. How to distinguish the effects in a supercooled sample

For matched states, a finite-radius diagnostic requiring no fit to the ultimate tail is

```math
 P(R)=\frac{\mathrm{Cov}(X,N)^2}{p\,\mathrm{Var}N},\qquad
 D_{\rm res}(R)=Q_N(R)-P(R).
```

Writing the regression slope as $b_R=\mathrm{Cov}(X,N)/\mathrm{Var}N$, we get

```math
 D_{\rm res}(R)=\frac1p E[(X-p-b_R(N-\rho V))(X'-p-b_R(N-\rho V))].
```

Take $P=b_R=0$ if the count variance vanishes. This follows by expansion because the replicas share their count. The residual is nonnegative and includes nonlinear count dependence and exterior information, including ordinary pair effects. It need not be monotone. For example, if at the hot crossing the cold curve has risen while $P$ has fallen, the increase in residual exceeds the measured drop in $P$. For more controls one can project jointly onto $N$ and exterior shell counts, using their covariance matrix in (3). Measuring $Q_o$ separately isolates the exact ensemble difference in (2).

**Finite-mixture variant.** For a fixed finite number of species, take total cell counts and condition on the whole vector of species counts as well as the marked exterior. Assume (5) for marked observables, and the separated-box property with positive probability that a good box gives each of the count vectors $`0,e_1,\ldots,e_m`$ probability at least $\delta$, where $e_j$ are unit vectors. The proof of (1) is unchanged in its coefficient with the total-number $`S_*`$. In §3.2 use $t\in[-\pi,\pi]^m$ and scalar products in the exponent. Squared modulus is at most $`1-2\delta^2\sum_j(1-\cos t_j)`$ on a good box, and in (9) the small factor is bounded by $|t|$ times the total local count. Fourier inversion now sums at most $(1+V^2)^m$ terms on the truncated event, still absorbed by arbitrary powers. Spatial averaging recovers the known **total** count. Neither these constants nor this argument are uniform in the number of species.

For the suggested swap experiment one should keep the same radius and center sampling across states and estimate $`S_*`$ by a thermodynamic small- $k$ extrapolation on those states. A polydisperse liquid has composition modes. Its total-number structure factor and a compressibility or volume-weighted spectral density are generally different observables. Preserving a list of sizes gives more conditioning information. Formula (3) still applies to total counts, but a one-component direct correlation or the matching upper proof cannot simply be assigned to a continuously marked system. [Ozawa et al.](https://arxiv.org/abs/1905.08179) test a configurational-entropy relation with PTS in swap-equilibrated systems, which involves a different input from $`S_*`$.

The results here constrain any proposed same-state law and explain a mechanism for decoupling. Equation (4) holds without assuming the supercooled branch is an ordinary Gibbs phase. Equality (1) and local independence (11) have their own extra hypotheses. The dilute construction supplies no evidence of glassy dynamics. No paired swap simulation or glass-specific crossover exponent is claimed.

## 7. Reproducibility and limits of the checks

Run `python3 -I -B -S verify_all.py` in the deliverable directory. All pass/fail calculations use integers and rational numbers with explicit exceptions. Decimal output is for display. The accompanying `verification_output.txt` captures stdout. The checks concern the following finite calculations.

* Independent half-filled Bernoulli occupations give equality $nQ_N=1/2$ at every checked size. A stationary binary Markov chain has transition matrix $`\frac14\left(\begin{smallmatrix}1&3\\3&1\end{smallmatrix}\right)`$. A transfer recursion counts all paths with two endpoints, interior count and central occupation, checked by direct enumeration at small sizes. The endpoints suffice for the exterior by the Markov property. The second eigenvalue $-1/2$ gives covariance $2^{-2}(-1/2)^{|j|}$, hence $`S_*=(1/2)(1-1/2)/(1+1/2)=1/6`$. The program checks the projection identities, independently summed pair covariances and a finite-size comparison at $n=255$.
* Rational geometry checks certify the sign bounds in (17)–(19) for $d=1,2,3,4$ after removing unit-ball volumes. They bound leading coefficients, without setting a numerical density cutoff.
* For (14) the program uses three independent-site test laws with a half-filled density probe $X$ and a binary marker of conditional mean $q+(X-1/2)/4$, $q=1/4,1/2,3/4$. It sums the product law with additive density and density-projected score probes to check the limiting six-column response, including the factor 2. This is a test of the factorization algebra.
* For (20) in one dimension take $R=2,17/8$ and $s=19/4,41/8,6$. In the interacting cases $`b=2R+1-s>0`$, the excluded interval length varies from 0 to $b$ at unit rate as the center moves. Both orientations give

```math
 J=2v^2\int_0^b\big[(2R)^{-2}-(2R-u)^{-2}\big]du
   =-\frac{2v^2 b^2}{(2R)^2(2R-b)}.
```

  The program checks the resulting nine-column limiting determinant with $e^{-\beta_i}=1/2,1/3,1/5$, after removing the nonzero row factors $\beta_i$.

The negative controls must fail before the verifier reports success. The discrete tests are independent checks of ingredients. They do not prove the continuum asymptotics or certify Gibbs regularity of a particular glass.
