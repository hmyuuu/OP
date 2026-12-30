# Signed fractions and simultaneous endpoints in the six-quark current for backward DVCS

**PC-10314 · Partial Result**

## 1. Result and scope

Write $r=p-q'$ and fix the skewness $0<\xi<1$. In the putative leading hard term, $r$ and $p'$ are replaced by lightlike momenta $P,B$, respectively, with $2P\cdot B=Q^2$ and $q=B-P$. We take the metric $+---$. The real photon is in the incoming collinear matrix element. The current to be matched then has external momenta

$$
 z_i P\ \longrightarrow\ y_i B,\qquad
 z_i=x_i/(2\xi),\qquad \sum z_i=\sum y_i=1,\qquad y_i>0 .
$$

The arrow denotes the two triples, without assuming a particular pairing. The $z_i$ can have either sign. Negative entries use crossing, with the same analytic open fermion line. We remove external spinor normalization factors, using good spinors annihilated by $\not P$ on the right and $\not B$ on the left. This is the coefficient convention in which the distributions, with no additional square roots of fractions, multiply the coefficient under flat simplex measures. Factors independent of the fractions will be suppressed.

We consider the connected, amputated, color-singlet to color-singlet vector-current matching kernel, with all three lines on each side active. We work in massless perturbative QCD, in Feynman gauge, with the electromagnetic interaction at the current vertex and no QED radiative corrections. The relevant QCD operators are the good-component projections of
$\epsilon_{abc}(Wq_1)^a(\lambda_1 n)(Wq_2)^b(\lambda_2 n)(Wq_3)^c(\lambda_3 n)$,
with straight fundamental gauge links on the null line to a common point and with the conjugate operator for the other direction. $n$ is dual to the respective collinear direction. Changing the external matrix element from vacuum–proton to photon–proton changes the support in the fractions. It leaves the QCD operator counterterm unchanged.

### Theorem

1. The strict leading-twist six-quark hard current is transverse to the $P,B$ plane to every perturbative order. Moreover, for $y$ interior, the Feynman denominators in any non-scaleless amputated massless graph for this current with the stated regulator prescription admit a common complex continuation from positive to signed $z$, including at intersections of crossover planes. In this continuation the graph Laurent coefficients are distributions in $z$. This is a statement about the collinearly projected graphs.
2. Through one loop relative to Born, the projected graphs and the Born terms folded with one three-quark counterterm have boundary values on the following class. Put $W(y)=y_1y_2y_3$, and take $1/2<\alpha\le1$.
   * The outgoing weight is bounded by $C W(y)^\alpha$.
   * The incoming weight can be any finite sum of compactly supported smooth functions and terms
     $$
       g(z)\prod_{i\in S}{\bf1}_{\sigma_i z_i>0}|z_i|^{\beta_i},
       \qquad \beta_i\ge\alpha,\quad \sigma_i=\pm1 ,
     $$
     on the real affine plane, with $g$ smooth of compact support and $S$ any subset. The empty product is allowed. In particular this includes nonzero smooth crossover values, one-sided power corrections and a positive-simplex term proportional to $z_1z_2z_3$ extended by zero. Regularity is required of the extension wherever the support ends.
   * For each such term, removing $\min y_i\lesssim\delta$ or any $|z_i|\lesssim\delta$ with $i\in S$ costs $O(\delta^\eta)$ for every $0<\eta<2\alpha-1$ at fixed perturbative scales. Use smooth scaled cutoffs for $z$. This estimate applies to each fixed Laurent coefficient through the finite part. For smooth nonvanishing crossover data there is **no** corresponding claim of smallness in a shrinking $z_i$ strip.
3. Taking the published positive-fraction open-index one-loop matching identity specified below as input, the UV-renormalized partonic poles equal the two operator subtractions also on this class, with the Feynman prescriptions. No additional pole supported on the crossovers can be appended in this continuation. Thus the subtracted order-$\alpha_s^3$ hard convolution exists on the stated class. The endpoint bounds in part 2 do not use the pole cancellation.

Here "through one loop" concerns the hard current, of Born order $\alpha_s^2$. We do not assume that the actual backward Compton amplitude is exhausted by that current, or that QCD supplies precisely the regularity above.

### Inputs and relation to earlier work

We use the usual perturbative Feynman rules, dimensional regularization in $D=4-2\epsilon$ (scaleless integrals set to zero), the Schwinger/Feynman parameter and Gaussian integration identities, and the spanning-tree and two-forest formulas for the Symanzik polynomials. The last two formulas are given in [arXiv:1002.3458, §4](https://arxiv.org/abs/1002.3458). Ordinary integration, holomorphic uniqueness and elementary polyhedral geometry will be used below. The finite combinatorial step is proved by exhaustive integer computation in §5.

The nontrivial external physics input for part 3 is [arXiv:2406.19994, Eqs. (4)–(9), text following (9) and supplement (17)–(20)](https://arxiv.org/pdf/2406.19994). Specifically, take the open-index good-spinor equality for the matched flavor and color tensor at **positive** external fractions, after coupling renormalization and in the same open-index subtraction scheme throughout,

$$
 {\rm PP}\, A^{(1)} =
 {\rm PP}\left[Z_B^{(1)}\star H^{(0)}
                     + H^{(0)}\star Z_P^{(1)}\right].
 \tag{1}
$$

PP extracts all negative Laurent powers, $H^{(0)}$ is the Born tensor, and $\star$ acts on the indicated legs, retaining the $D$-dimensional Dirac algebra before pole extraction. Use the operator convention $[O]_{\rm ren}=Z O_{\rm bare}$ of that calculation. We rely on the reported **pointwise tensor** cancellation. A check on a few moments or a single DA contraction would be insufficient. Any restriction of that input to a smaller set of tensor projections would correspondingly restrict part 3. We neither recalculate the full positive-fraction coefficients nor import factorization of a physical form factor. A second NLO calculation in a different operator treatment is [arXiv:2407.18724](https://arxiv.org/abs/2407.18724). The cited results are not used as endpoint estimates.

For context, [arXiv:hep-ph/0607130](https://arxiv.org/abs/hep-ph/0607130) proposes the photon TDA description. [arXiv:2103.01079, §§4.8, 6 and Appendix B](https://arxiv.org/pdf/2103.01079) describes operator evolution and prescriptions for the related Born kernels, including double poles. The additional problem treated here is the common **distributional** continuation of (1) and uniform one-loop bounds including joint limits of fractions and parameters. Pointwise finiteness by itself would imply neither.

## 2. Polarization and the common Feynman direction

Each open quark chain has an odd number of gamma matrices, counting propagator numerators. In the two light-cone projectors, $\not P$ and $\not B$ are strictly upper and lower block triangular respectively, and transverse gamma matrices are block diagonal. This follows by taking the two idempotents $\not P\not B/Q^2$ and $\not B\not P/Q^2$. Both the right incoming column and left outgoing row select the upper block. A nonvanishing chain thus has an even number of longitudinal slashes and an odd number of transverse ones. Three chains require odd total transverse parity. Closed traces and integrated loop tensors can only pair transverse indices, since all external momenta lie in the $P,B$ plane and the vector theory supplies metrics and momenta. A longitudinal free current index is impossible. The argument works before reducing evanescent structures and for negative fractions. Equivalently the hard tensor carries one transverse vector index. At fixed nonsingular fractions a transverse recoil or mass in the hard expansion costs at least one power of a hadronic scale over $Q$ by Taylor expansion. There is no uniform claim about the power correction at singular fractions.

Orient each cut by choosing the component **without** the current. If it has incoming set $I$ and outgoing set $J$, then
$$
 -K^2/Q^2=Z_I Y_J,\qquad Z_I=\sum_{i\in I}z_i,\quad Y_J=\sum_{j\in J}y_j .
 \tag{2}
$$
Empty factors yield identically zero invariants. Bridges have denominators proportional to $Z_IY_J-i0$. In a two-forest term the same expression multiplies a nonnegative parameter monomial in the second Symanzik polynomial $F$ (in units of $Q^2$). Thus every nonzero denominator polynomial relevant to crossing is a linear form $L(z)$ with nonnegative real coefficients. This also holds for any nonnegative column-stochastic redistribution of $z$.

Consider the domain in the complex sum-one plane on which the three entries lie in some common open half-plane through zero. Their sum 1 lies there too. The domain is star-shaped about $(1,1,1)/3$, each $L$ avoids the negative real cut and zero for nonzero coefficient vectors, and compact subsets give a uniform lower bound proportional to the sum of the coefficients. For real signed $z$, positive $D_i$ and $s=\sum D_i$, set
$$
 z(t)=z+i t(sz-D),\qquad
 L(z(t))=(1+i t s)L(z)-i t L(D).
 \tag{3}
$$
Dividing by $1+i t s$ puts all components in the lower half-plane. For $0<t\le1$,
$$
 |L(z(t))|\ \ge\ t L(D)/\sqrt{1+t^2s^2}.
 \tag{4}
$$
At a zero the imaginary direction is strictly negative. At a negative real value the approach is from below as well. This gives the Feynman sign even for $Z_{ij}=1-z_k$, where assigning a separate negative imaginary part to each $z_k$ while imposing a real sum would be inconsistent.

Here are details behind use of analytic continuation. On compact interior fraction sets at positive fractions, monomialize the parameter polynomials by ordering the weights of their monomials on logarithmic scale, triangulating each resulting rational cone and using its integral rays as monomial substitutions. A largest parameter is set to 1 projectively. Factoring off a lowest monomial leaves a polynomial bounded away from zero, since that monomial contributes a positive constant. For complex fractions the same lower bound holds locally by the common half-plane. Polynomial Gaussian numerators and powers of the first Symanzik polynomial pose no sign problem. Products of monomial powers continue meromorphically by subtracting Taylor polynomials at each zero face and integrating the subtracted Taylor terms. Independent propagator powers may first be used as regulators, dropping scaleless pieces as usual. For graphs defined by this dimensional prescription, each Laurent coefficient is holomorphic there. With $D_i=1$, (4) bounds the remaining normalized denominators from below by a constant times $t$ on any compact real $z$ set. The finitely many Taylor derivatives and logarithms for any fixed coefficient therefore cost at most a finite power of $1/t$. This proves the moderate growth needed in §7 at each fixed loop order, away from $y$ endpoints.

The boundary used here is the analytic Feynman boundary. One way to see the prescription locally is to compare at fixed real parameters all vanishing forms on a compact fraction patch. Their differentials have a common strictly negative direction by (3), including any coincident forms. Products of their inverse powers therefore have the same boundary with independent negative imaginary infinitesimals. Indeed, representing each inverse power by a damped positive-frequency integral with phase $-\lambda L$ for $\lambda\ge0$, the derivative of the total phase along the common direction is bounded below by a constant times $\sum\lambda$ for the potentially singular factors, after normalizing the forms. Integration by parts against a smooth test gives arbitrary decay. Smooth nonvanishing factors can be separated first. The representation begins with positive real parts of powers, and multiplication by the forms and differentiation in powers give the other powers and logarithms. For (3), damping near a zero is bounded by $\exp(-c t\sum\lambda)$, absorbing the factors from differentiating it. After monomial extraction this argument is uniform for normalized forms at $D_i=1$ by compactness, using finitely many patches. Parameter-face Taylor subtractions introduce only further such powers. This reasoning concerns the prescribed dimensionally regulated hard graphs. It does not deform an unexpanded hadronic loop momentum out of a Glauber region.

## 3. One-loop reduction to a finite inequality

First use a positive reference simplex $X$ for the incoming fractions. For the usual positive region $X=z$. For (3) it will be $D/s$, with $s$ bounded above and below and $|z_i|\le C D_i$. Thus absolute numerator bounds can use $X$, and a normalized denominator has the additional cost in (4). The corresponding outgoing reference is $y$. By permuting external labels, order each triple from smallest to largest independently. Use ratios of successive entries in $(0,1]$. For example
$$
 y=(uv,v,1)/(1+v+uv),\quad
 dy_1\,dy_2=\frac{v\,du\,dv}{(1+v+uv)^3}.
$$
Assign $v,u$ logarithmic weights $b,d\ge0$, giving weights $b+d,b,0$ to the entries. Write $a+e,a,0$ for the incoming weights. A subset sum has weight the minimum of the included entries, denoted $X(I)$ and $Y(J)$ **as weights** below, with empty minimum $+\infty$. In logarithmic measure the external Jacobians and linear endpoint weights $W(X)W(y)$ contribute degree $2E$, where
$$
 E=2b+d+2a+e .
$$

A one-loop graph consists of a cycle with $k$ propagators and attached trees. Label the cycle vertices $0,\ldots,k-1$, putting the bundle containing the current at 0. Slot $i$ is the propagator **leaving** vertex $i$. Route its momentum as $\ell+R_i$. For $i<j$ the difference $R_j-R_i$ is the sum at vertices $i+1,\ldots,j$, giving sets $I_{ij},J_{ij}$ without the current. With parameters $\lambda_i$ normalized to sum 1,

$$
 F=\sum_{i<j}\lambda_i\lambda_j Z_{I_{ij}}Y_{J_{ij}},\qquad
 M_i=R_i-\sum_j\lambda_j R_j=\sum_j\lambda_j(R_i-R_j).
 \tag{5}
$$

Completing the square shifts the loop numerators to a common fluctuation plus $M_i$. A term with $h$ contracted pairs of fluctuations gives metrics and a scalar proportional to
$\Gamma(k-2+\epsilon-h)F^{2-k-\epsilon+h}$.
This follows by integrating the Gaussian with $h$ factors inverse in the overall Schwinger scale and then integrating that scale. Overall constants cannot worsen endpoint powers. Bridges give one factor (2) in the denominator each.

Take the largest $\lambda$ as projective unit, so that $\min w_i=0$ for the weights of their ratios and the parameter measure in logarithmic coordinates contributes $\sum w_i$. Unweighting the sum-to-one normalization only introduces bounded units with bounded derivatives. Define
$$
 f=\min_{i<j}\{w_i+w_j+X(I_{ij})+Y(J_{ij})\}.
 \tag{6}
$$
For a longitudinal component along $P$ of $M_i$ use the minimum over $j$ of $w_j+X(I_{ij})$, symmetrizing the interval labels and ignoring $j=i$. For the $B$ component use $Y$ instead. A transverse mean vanishes. On a bridge use its respective subset degrees directly. A difference of momenta is bounded using the smaller degree. Contracted fluctuation pairs cost $f$ each, pairing $P$ with $B$ or two transverse components. Let $N$ denote the sum of these numerator costs, including the $hf$ from the scalar integral. Each allowed choice gives the degree at $\epsilon=0$

$$
 \Delta=\sum_i w_i+2E-(k-2)f
          -\sum_{\rm bridges}\big[X(I)+Y(J)\big]+N .
 \tag{7}
$$

For Born trees drop the cycle terms. A stronger degree means faster decay. We need a bound uniform in relative rates, because counting fractions at fixed loop parameters misses directions where (6) itself changes.

## 4. Why the finite test covers the numerators and graphs

Here and below a mask is a list of component assignments that might survive. Keeping extra terms is safe for a lower bound on degree.

**Trees and cycles.** Label the outgoing leaves 1,2,3 and incoming leaves 4,5,6, with a separate current leaf. A subtree has flux equal to its number of incoming minus outgoing quarks. A composite root is a quark if the flux is $\pm1$ and a gluon if zero. Other fluxes are forbidden. Recursively split the leaves into two children at a cubic vertex or three at a quartic vertex. A cubic vertex has zero or two fermion incidences, a quartic vertex none. A bare current leaf requires the quark vertex. A composite root carries one propagator. This is exactly `trees` in the verifier. For a bridge with vanishing invariant identically, the side without current would contain only incoming or only outgoing leaves. Flux permits at most one such leaf, so it could only be an external-leg correction (or a vacuum attachment). Amputation, scaleless massless bubbles and tadpoles remove these, with any local field counterterms proportional to Born. A tree with such a composite root is excluded.

At Born split the noncurrent leaves between the two quark ports of the current. At one loop removing the unique cycle leaves either one child per cycle vertex or two gluonic children at a four-gluon vertex. These are `bundles`. Enumerate cyclic orders rooted at bundle 0 up to reversal. The signed cycle quark flux entering the first vertex is $-1,0,1$ and changes at each vertex by its bundle flux. Impose the same vertex rules and closure. With distinct leaves, the self-reversed tail case is a two-edge cycle, where reversal interchanges and negates the two fluxes. Every connected one-loop topology of the specified type occurs by cutting off its trees in this way. Closed quark loops and the gluonic shapes supporting ghost loops are included. Not requiring particular flavors, nonzero color factors or a nonvanishing charge sum enlarges the test. The census counts labeled possibilities before selecting a physical pairing.

**Spin and metric rules.** Write $P,B,T$ for a vector along either null direction or transverse. A metric joins dual labels, with $P^*=B$, $B^*=P$, $T^*=T$. Use the two projector blocks of §2, numbered 0 and 1. A slash along $P$ has support $(0,1)$, along $B$ has $(1,0)$, and transverse has diagonal support. On a quark vertex label the row side by its block $s$ and column side by the complement of its block $t$, identifying $0,1$ with $P,B$. Then

* the vertex needs gluon or current label $s$ if $s=t$, and $T$ otherwise,
* an intervening quark propagator needs momentum component $s^*$ if $s=t$, and $T$ otherwise, since the two shared matrix indices now give support $(1-s,t)$,
* the incoming external port is $B$, the outgoing one $P$, and the current $T$.

These local rules are invariant under reversal of the chain with the corresponding interchange of port roles. `slash_check` checks the three support matrices. For three gluons choose two dual labels for the metric. The remaining leg contracts with the difference of the first two momenta, so needs the dual component of its label. For a quartic vertex allow any pairing into duals. A ghost loop is covered by assigning its ports transverse labels at every vertex, choosing those two for the metric and retaining the appropriate single ghost momentum. This overcounts its terms. A bridge carrying a transverse momentum component is zero. All transverse metric contractions and finite-dimensional spin or color factors left over can be bounded termwise, without assuming any cancellation.

`tree` propagates these rules up each tree. `terms` passes the next port label around the cycle and requires it to agree with the initial label at closure. Internally the code calls the edge **entering** vertex $h$ edge $h$, hence the conversion to slot $(h-1)\bmod k$ in `values`. For fixed labels, each factor has a list of possible momentum sources. Its mean cost uses the minimum, and it can participate in a fluctuation contraction if any source is on the cycle. Every transverse loop factor must be paired. For a fixed number of longitudinal contractions the cheapest assignment pairs off the largest mean costs on each side, leaving the smallest costs unpaired. Minimizing over that number gives `cost`. The sentinel 1000 is used for impossibility. The tested rays are binary with at most seven internal lines, so this exceeds any needed finite comparison. These rules bound genuine numerator terms even if different choices of minima cannot be attained simultaneously.

## 5. Finite lemma and certificate

**Lemma.** On every cone of linearity of (6), at every nonzero extreme ray with $\min w_i=0$, the primitive ray is binary and $a+e+b+d\le1$. For every mask term, $\Delta\ge1$ if $E>0$, and $\Delta\ge0$ otherwise. Equality at zero degree requires $f=1$. The four Born external rays have $\Delta\ge1$.

**Proof by exhaustive integer enumeration.** The hand-checkable reduction is as follows. In the nonnegative orthant of dimension $k+5$ with coordinates $(w,b,d,a,e,f)$ impose for each nonempty pair of sets
$$
 f\le w_i+w_j+X(I_{ij})+Y(J_{ij}).
$$
Because the order of each triple is fixed, these are linear inequalities. The graph of (6) is the union of the upper faces where at least one is tight. A projective chart $w_i=0$ is also a face. Thus the required rays are precisely obtained by retaining the upper rays with some $w_i=0$. This does not require sampling directions. On each such cone any particular expanded numerator monomial has linear degree, and minima of linear costs are concave. A lower bound on the rays therefore suffices everywhere by positive linear combination.

`rays` starts with the coordinate rays and inserts each inequality. Retain the nonnegative rays. For a positive and negative ray of heights $A,-D$ across the new plane, form $D r_+ + A r_-$ divided by the gcd if they span a two-face. These are all the new rays, by intersecting a pointed cone with a half-space (equivalently cut a bounded sum-one section along its edges). The minimal common face is obtained by imposing all common active equalities. It is a two-face precisely when there is no third extreme ray on it. Fewer than dimension minus two common equalities cannot suffice. The code implements this test with bit masks and recomputes the upper height independently in `heightmod`. All intermediate cones are full dimensional, since small positive $f$ and all large positive $w_i$ satisfy the cuts strictly.

The remaining loops of `verify_all.py` implement §§3–4 and check (7). If the part preceding $N$ already exceeds 2, $N\ge0$ suffices even for the reported mutations. The census is

| Cycle edges | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|
| Labeled cases | 2256 | 2916 | 2196 | 1368 | 648 | 144 |

Of 9,528 cases, 864 have empty masks. Of 101,208 graph–ray instances, the 94,608 on nonempty masks give

| Ray type | Outgoing pair | Outgoing single | Incoming pair | Incoming single | Internal only |
|---|---:|---:|---:|---:|---:|
| Tests | 12600 | 11316 | 12600 | 11316 | 46776 |
| Minimum degree | 1 | 1 | 1 | 1 | 0 |

There are 9,504 zero-degree internal tests, all with $f=1$. Of 288 labeled Born trees, 216 have surviving masks and minimum degree 1 in each external class. The attached standalone program is the finite part of the proof. Its checks raise an exception on any violation. This proves the lemma. $\square$

**A limiting tree.** For a direct check, let line 1 exchange with 2, then 2 with 3, then 3 absorb the current. The four bridge invariants in units of $-Q^2$ are $z_1y_1,(z_1+z_2)y_1,(z_1+z_2)(y_1+y_2),y_1+y_2$. The surviving fraction factor in the numerator is $y_1$ times 1. Indeed the first exchange is transverse, the right $\not P$ term on line 2 dies after anticommutation, and $\bar u(B)\gamma^\nu\not B=2B^\nu\bar u(B)$ selects the $\not P$ term on line 3. The resulting kernel has the factors
$$
 \frac{1}{z_1(z_1+z_2)^2}\,
 \frac{1}{y_1(y_1+y_2)^2}
$$
with (3) understood. The transverse bilinears on 1 and 2 can be chosen of opposite circular polarizations. Each successive pair color operator on the singlet acts by $-2/3$ from the fundamental color completeness relation. For the outgoing corner $y_1=\rho v,\ y_2=\rho(1-v)$ with $v$ bounded away from 0 and 1, the weighted radial integral is proportional to $\int d\rho\,\rho^{2\alpha-2}$. Thus the strict threshold $1/2$ matters already for graphwise absolute convergence. We infer no necessity for a charge- and spin-summed amplitude.

## 6. Integrated estimates, including the operator counterterms

### 6.1 Graphs

Triangulate the faces of §5 into simplicial cones using their own rays (for instance pull vertices in a polytope section). In one largest-parameter chart take logarithms of the $k-1$ parameter ratios and four external ratios with a minus sign. On a full-dimensional simplicial cone express this vector as a sum of the projected primitive rays times nonnegative coordinates $-\log u_j$. The ratios are now monomials in $0<u_j\le1$ and the logarithmic Jacobian is a nonzero constant. Projection drops $f$ and the fixed zero coordinate and is injective on that cone. Boundaries of the partition have zero measure.

For the positive reference, factoring off the lowest monomial of $F$ leaves a bounded unit bounded away from zero. In fact an interval realizing (6) throughout the cone gives a constant term after extraction, choosing the largest entry in each contributing subset. The same reasoning applies to each bridge. For complex (3), write each $z_i(t)$ as $X_i$ times a bounded complex coefficient, for $X=D/s$ as in §3. After extraction, (4) gives a lower bound $c t$ for the modulus of each unit. The bounded complex coefficients can be kept fixed in derivatives in **purely internal** coordinates. So can the external variables, since a ray with $E=0$ changes none of their ratios. The remaining units and their derivatives in these coordinates are bounded by powers of $1/t$ for each fixed derivative order, uniformly in the external ratios. The branch is the one of §2.

For each expanded term, the exponent with logarithmic measure on ray $j$ is at least
$$
 \Delta_j-(1-\alpha)E_j-\epsilon f_j
 \tag{8}
$$
in the sense that the real part uses $\Re\epsilon$. This includes the Jacobian and a weight $[W(X)W(y)]^\alpha$. On external rays $E_j=1$ or 2, so at $\epsilon=0$ the bound is at least $2\alpha-1$. The only marginal coordinates are internal, with $f_j=1$. For each such coordinate with actual degree zero, use
$$
 \int_0^1 u^{-\epsilon}h(u)\frac{du}{u}
 =-\frac{h(0)}{\epsilon}
   +\int_0^1 u^{-\epsilon}[h(u)-h(0)]\frac{du}{u}.
 \tag{9}
$$
Iterated differences gain a factor of every differenced coordinate by the mixed derivative bound. This holds with the external weights left untouched. One may start after Gaussian integration with $\Re\epsilon$ small negative for the parameter integrals, continuing the overall gamma factors separately. Equivalently (9) computes their meromorphic extension. Logs from Laurent expansion cost no fixed positive margin. Hence, even taking absolute values **after** the internal subtractions, integration of each Laurent coefficient with the reference weights is bounded by $C t^{-M}$ for some finite $M$ on $0<t\le1$. This estimate also holds with the extra factor
$$
 \big(\min_i\{X_i,y_i\}\big)^{-\eta},\qquad
              0<\eta<2\alpha-1 .
 \tag{10}
$$
Indeed the cost on each ray is at most $\eta$ by the binary external part of the lemma. In using monomial sectors with merely bounded external test factors, the parameter change can first be performed for absolutely integrable regulated parameter integrals. Equation (9) then acts only on internal coordinates. Equivalently one can disintegrate the sectors at fixed external logarithms, since those coordinates being subtracted never enter the external logarithms. This justifies applying the bounds also to absolute values of the resulting coefficient functions. No derivative of a DA in $y$ is required.

### 6.2 Folding with the correct signed-fraction kernel

For a pair $i,j$ let $M_{uv}$ replace $(z_i,z_j)$ by
$$
 ((1-u)z_i+v z_j,\ u z_i+(1-v)z_j)
$$
leaving the third entry fixed. The three-quark one-loop counterterm acting on a coefficient $H$ is a linear combination, with constant Dirac matrices, of the identity, the ordered operations
$$
 \int_0^1\frac{1-u}{u}\{H(M_{u0}z)-H(z)\}\,du ,
 \quad
 \int_{\substack{u,v\ge0\\u+v\le1}} H(M_{uv}z)\,du\,dv ,
 \tag{11}
$$
and the same on $y$. Explicitly in the convention of the cited Eq. (20), inside the common factor $-\alpha_s/(12\pi\epsilon)$ one has $-6$ times the identity, 4 times the first operation for each ordered pair, and $4{\bf1}+\Gamma_{ij}$ times the second for each unordered pair. $\Gamma_{ij}$ contracts antisymmetrized two-gamma matrices on slots $i,j$ in that convention. This spin tensor preserves the two good-spinor slots. Two transverse matrices and the antisymmetric longitudinal pair each act diagonally in the light-cone blocks. For a mixed longitudinal–transverse contraction one slot necessarily contains the slash annihilating its good spinor, which anticommutes through the transverse matrix. This also works on the outgoing row side. Thus the Born bounds used below survive the open-index counterterm, including its evanescent algebra.

For verification, at positive fractions the first pushforward has density $z_i'/[z_i(z_i-z_i')]$ for $0<z_i'<z_i$ with the plus subtraction. For the second put $p=z_i/(z_i+z_j)$. The new proportion $p'$ is an affine combination of $p,0,1$ with weights $1-u-v,u,v$. Its density under triangle area is
$$
 K(p',p)=\min\{p'/p,(1-p')/(1-p)\}.
$$
This follows by integrating the weight of $p$ from 0 to the smaller ratio, with unit Jacobian in that weight and $p'$. Conversion to the new fraction supplies $1/(z_i+z_j)$. These reproduce the cited positive kernel. In coordinate space (11) is just the transpose redistribution of the two light-ray coordinates in the Fourier phase. Its applicability for signed fractions uses the usual state-independent local renormalization of the Taylor tower of the light-ray operator, including total derivatives. To see uniqueness, on any polynomial of degree $n$ the operator gives a polynomial by locality and mixing at fixed total derivative count. Equality on the positive open simplex fixes that polynomial on the whole affine plane. Compactly supported distributions of the output fractions are determined by all polynomial moments (their Fourier transforms are entire). Here compact output support for fixed input is the usual light-ray segment support, also manifest in (11). We use this support and local-operator property as operator inputs, consistent with [the evolution discussion in §4.8](https://arxiv.org/pdf/2103.01079). In particular one should not substitute signed numbers in the step functions of the positive-simplex formula.

It remains to prove that using (11) on a singular Born kernel is legitimate. For any expanded Born term let $G(X,y)$ be its positive monomial majorant, using subset sums in the denominators and positive sums of the numerator choices.

Use product weights on each simplex with individual powers $\rho_i$ satisfying
$$
 0<\rho_i<1,\qquad \rho_i+\rho_j>1\quad (i\ne j).
 \tag{12}
$$
The Born lemma makes $G$ integrable against them, since the worst net singular degrees along single and pair rays are 1 and 3, against available degrees $1+\rho_i$ and $2+\rho_i+\rho_j$. These estimates suffice for (10). Bound the inverse minimum by the sum of the six inverse powers. For each summand start with $\alpha$ on each entry and subtract $\eta$ at just one, then lower all powers slightly so (12) holds strictly. For complex inputs (4) gives the majorant $C t^{-M_0}G(MX,y)$ for $H(M z(t),y)$ and likewise on the outgoing side.

Under the triangle operation, the pushforward of the weighted measure is bounded by a constant times itself. At fixed pair sum this reduces to
$$
 \int_0^1 p^{\rho_i}(1-p)^{\rho_j}K(p',p)\,dp
 \le C\min(p',1-p')\le C' (p')^{\rho_i}(1-p')^{\rho_j}.
$$
Use each branch of the minimum as an upper bound and $\rho_i,\rho_j>0$. For the ordered map set $r=1-u$. Its Jacobian is $r$ and the ratio of weights before to after is at most $r^{-\rho_i}$ since the recipient only increases. The bound $r^{-1-\rho_i}$ for the density ratio is integrable against $r\,dr$ near zero by (12).

Near $u=0$ the difference in (11) is essential. For $u<1/2$ every reference subset sum at $M_{u0}X$ is at least half its original value. Let $m$ be the smallest reference fraction on the transformed side. On $m\ge\sqrt u$, numerator and denominator sums change by at most $C u$ and all their original reference sizes are at least $m$. A telescoping product estimate using (4) thus bounds the difference by $C t^{-M_1}\sqrt u\,G(X,y)$, increasing $M_1$ to cover the inverse differences. On $m<\sqrt u$ use the two separate majorants. Decrease all the powers in (12) on that side by a small $\tau>0$ preserving the strict inequalities. This extracts at least a factor $u^{\tau/2}$ from the original weight there, and the ordered pushforward bound is uniform for $r>1/2$ with the lowered powers. Both gains suffice against $du/u$. This proves the integrated estimate with (10) for (11). It also gives holomorphy in the common domain for interior fractions. For instance, on compact interior reference sets the integrated positive majorants at individual points are bounded by comparing each nonnegative sum before and after redistribution to the corresponding sum at fractions $1/3$. The latter integral is finite by the same comparison on a neighborhood, using the separate majorants away from $u=0$ and the smooth difference near zero.

## 7. Boundary values and cancellation

Fix one incoming test term of §1. On each of its open sign chambers put $D_i=|z_i|$ for $i\in S$, and $D_i=1$ otherwise. Thus $s$ in (3) is uniformly positive and bounded on the compact support and $|z_i|\le C D_i$. In applying the preceding integral estimates, comparison with a positive reference simplex really is permitted even when the map $z\mapsto D/s$ loses rank. If $|S|\le2$, take the indicated $z_i$ as independent coordinates and bound the remaining integration by compactness. In the **bounds** replace the other $D_i$ by independent dummy variables in $[1,2]$ and average over them. All subset sizes remain comparable, and (4) with the original direction still supplies the same lower bound up to constants. Upper bounds on coefficients and internal derivatives are unchanged up to constants. The resulting three positive reference variables may be written as $s X_i$ with volume $s^2\,ds\,dX_1dX_2$ and $s$ bounded above and below. If $|S|=3$, then $z_i=\sigma_i X_i/(\sum_j\sigma_j X_j)$ and the denominator is bounded below on the support by $1/\sup s$. This change of coordinates has bounded Jacobian there. In either case the incoming powers are bounded by $C W(X)^\alpha$ with the nonsmall dummy factors harmless. A restriction to a cusp strip or a DA endpoint therefore gives a gain $C\delta^\eta$ from (10).

Let $K$ be any of the holomorphic Laurent coefficients above. Integrating $K(z(t),y)$ against the test data is bounded by $C t^{-M}$, also with the indicated tail gain. We give details on taking $t\downarrow0$, since neither an absolute integral at real signed fractions nor the omission of small symmetric strips is in general the Feynman distribution.

In two affine coordinates set $V=sz-D$. On a sign chamber $V$ is smooth up to the edges, with bounded derivatives on compact sets. For small $t$ holomorphy implies
$$
 \partial_t K(z+i t V,y)
   = i\,[(1+i t\,DV)^{-1}V]\cdot\nabla_z [K(z+i t V,y)] .
 \tag{13}
$$
Here $DV$ is the Jacobian on the plane. For $i\in S$, $V_i=(s-\sigma_i)z_i$, so the vector field on the right remains tangent to $z_i=0$ with component divisible smoothly by $z_i$. Indeed the normal row of $DV$ on that face is proportional to the same normal covector, hence so is the normal row of the inverse. This also follows by solving the $i$th row of the linear system. All needed derivatives are uniformly bounded for sufficiently small $t$. Thus after integrating by parts, any fixed number of $t$ derivatives leaves test functions with the original power bound. Derivatives hitting smooth scaled cutoffs at $|z_i|\sim\delta$ cost no net inverse power of $\delta$, by the same divisibility. One can first cut off all cusp faces, apply (13) on the interior, and then remove the cutoffs using the uniform tail estimates at each $t>0$. There is no boundary differentiation in $y$.

In particular the integrated function $I(t)$ and its derivatives through any fixed order $l$ satisfy $|I^{(j)}(t)|\le C_j t^{-M}$ with the **same** $M$, because all derivatives have been transferred to the test and smooth coefficients. The extra $\delta^\eta$ holds for tail tests as well. Taylor's formula from a fixed small $t_0$ down to $t$ with integral remainder of order $l>M$ gives a finite limit by domination with $u^{l-1-M}$ at zero. It preserves the tail gains and bounds the result by finitely many test seminorms. This proves the distribution assertion also for the interior all-order graphs of §2 using $S=\varnothing$. On patches away from the cusp faces the result is the common Feynman boundary of §2. Equivalently the result on the nonsmooth class is the cutoff limit of its action on smooth data. This removes a potential ambiguity from assigning values directly to nonsmooth functions at a multiple pole. The same reasoning with convex combinations of strictly positive directions away from those faces gives independence there, since differentiation in the interpolation parameter brings an extra $t$ and a transferable spatial derivative.

**Consistency on sums.** We spell out why different decompositions into the test terms give the same answer. Localize with a smooth partition near the planes $z_i=0$. At most two meet, and at a meeting they are independent coordinates. All powers off the local planes can be absorbed into smooth coefficients. Suppose a smooth coefficient of a term vanishes on a further coordinate face $z_j=0$, $j\notin S$, so locally contains a factor $z_j$. Its integral is unchanged in the limit if we cut out a strip of width $\delta$ there and treat it as two one-sided terms of exponent 1.

Indeed, for the discarded smooth strip choose $D_j=\delta$ in (3) and keep the other directions as before. For fixed $\delta>0$ this is equivalent by direction independence away from the original cusp faces and cutoff convergence at those faces. Work in a patch with one other coordinate bounded away from zero, so $s$ stays bounded below. On the strip $|z_j|\le C\delta$ the $j$ component of the field in (13) is $O(\delta)$, smoothly bounded after division by $\delta$ in the rescaled coordinate $z_j/\delta$. In these coordinates the field and all its fixed derivatives are bounded, since the rescaled $V_j$ is $s(z_j/\delta)-1$ and the other components remain smooth with bounded derivatives. The factor $z_j$ times the strip cutoff therefore retains a bound $C\delta$ under the transferred derivatives. This is at most $C\delta^\alpha$. The integration length $O(\delta)$ can be compared with the dummy integration $D_j\in[\delta,2\delta]$, exactly as in the preceding reference comparison. Thus (10) again gives $O(\delta^\eta)$. After removal of the strip the two prescriptions agree away from that face, proving the assertion.

Finally, on a product patch split the full test function in each local face coordinate into its trace times a smooth cutoff equal to 1 near zero and the remainder. Use product cutoffs so these linear splittings commute. Each trace kills the terms already carrying a power at that face. Each remainder either already carries that power or has a smooth factor vanishing there and can be treated as just proved. For each combination of trace and remainder choices there is now a common set of faces to cut out, independent of the original expression. The cutoff limit is linear in that component of the function. This proves consistency, including at intersections.

For fixed interior $y$ the difference of the two sides of (1), coefficient by coefficient, is holomorphic in the connected domain of §2. Vanishing on the positive open real simplex implies vanishing identically by the identity theorem, first on a polydisc by applying the one-variable theorem twice and then by continuation. If the positive input is supplied only for generic interior points, continuity there suffices. Taking the just-proved boundary and integrating over the outgoing fractions proves the same equality as a distribution. In particular an extra pole proportional to a delta function or its derivatives at a crossover would contradict the vanishing holomorphic difference. The continuation, the common sign, and control of the endpoint limit are all needed for this inference. A pointwise identity on the complement of the crossovers with no prescription would allow arbitrary such additions. Applying the bounds to the finite terms gives part 3, including any finite parts from multiplying pole factors by $D$-dependent Born tensors.

## 8. What this does and does not decide

For the stated class the DA endpoint strips of width $\Lambda/Q$ in the calculated hard convolution are suppressed by a positive power, up to fixed-order scale logarithms. For a smooth nonvanishing incoming crossover the distribution can instead probe its value or derivative at leading order. For example $(z_i-i0)^{-1}={\rm PV}(1/z_i)+i\pi\delta(z_i)$, and differentiating produces the double-pole rule. A nonzero imaginary part is compatible with a finite convolution. There is no proof here that physical photon TDAs satisfy these hypotheses or that their renormalization preserves this particular test class to all orders.

The pole equality removes a possible one-loop obstruction within the projected current. It does not classify the leading pinch surfaces of the unprojected Compton amplitude. In particular it leaves open configurations with fewer active hard quarks, soft spectators converting between the two directions, and the justification for contour deformations and soft-gluon cancellation in the presence of those spectators. No all-order endpoint estimate or Sudakov suppression of those regions has been obtained. Without that analysis, transversality of the strict six-quark coefficient does not imply a uniform longitudinal suppression for the physical amplitude. These are the remaining gaps in PC-10314.
