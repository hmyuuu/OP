## Roadmap Target

| Roadmap field | Details |
|---|---|
| **Collection** | [Yang–Mills (PC-141)](https://openrsi.foundation/openrsi-physics/#yang-mills) |
| **Track** | Track D · Continuum limit and identification |
| **Block ID** | [YM-D5 · 3D SU(2) mixed scalar and tensor moments](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D5/) |
| **Theory and regime** | Three-dimensional pure defining $SU(2)$ Wilson measure on periodic lattices. Includes the YM-D4 first-passage scales $a\to0$, $a\beta$ bounded above and away from zero, with physical sides bounded below. |
| **[Exact roadmap prompt](https://openrsi.foundation/openrsi-physics/data/yangmills.json)** | For the 3D pure $SU(2)$ lattice sequence of YM-D4, build the full symmetric stress tensor $T_{\mu\nu}$, with trace, operator-mixing and improvement terms, jointly with the scalar energy on common states, and prove the translation Ward identity with its contact terms. Show a nonzero spin-two two-point component at separated points: at timelike momentum the stress spectral tensor has nonzero weight on the transverse symmetric traceless polarizations. |
| **Roadmap contribution criterion** | Construct an additional renormalized operator and prove uniform mixed-moment estimates |
| **Partial scope** | Construct a local gauge-invariant insertion giving exact translation contacts for scalar plaquette words. Prove uniform mixed $L^{21/20}$ estimates in lattice normalization, an obstruction to an exact periodic divergence, a symmetric contact extension criterion and a conditional test for nonzero timelike spin two. |
| **What remains open** | Match the contact response in the continuum to one renormalized physical stress tensor, allowing finite-mesh corrections. Establish the required macroscopic bounds, mixing, and nonzero normalized Ward response on a common YM-D4 limit. |

---

# [PC-141] Solution: Exact scalar translation contacts and a spin-two test for the 3D Wilson theory (Yang–Mills Track D, Block YM-D5)

**Contributor** · Huai-Ming Yu

### Problem

PC-141 · [Yang–Mills](https://openrsi.foundation/openrsi-physics/#yang-mills) · Track D · Block YM-D5

## 1. What is constructed

In three dimensions the six outward links at a vertex meet twelve plaquettes. We use these links to change just **one** plaquette energy to first order, even in a word containing all the other energies. The resulting integration-by-parts insertion is singular on a rank-deficient set. Our main estimate proves enough inverse moments to remove the singular cutoff and control products of separated insertions.

Let $a$ be the spacing, $N_i\ge8$ the three integer periods, $`V=\prod_i N_i`$, and use normalized Haar on links with density proportional to

```math
 e^{-S},\qquad S=\sum_p\phi_p,\qquad \phi_p=\beta A_p,\quad
 A_p=1-\tfrac12\mathrm{tr} U_p. \tag{1}
```

Each face occurs once. We take $\beta\ge1$ with $`\log(2+\beta)/\max_i N_i`$ bounded. Constants may depend on this bound. Identify $SU(2)$ with unit quaternions, real part equal to half trace. Write $x_p$ for the plaquette midpoint. With $\mu$ the periodic state set

```math
 \mathcal E_a(f)=a^{-1}\sum_p f(x_p)(A_p-\mu A_p)
 =(a\beta)^{-1}\sum_p f(x_p)(\phi_p-\mu\phi_p). \tag{2}
```

A label $f$ may have separate values for each plaquette normal. Translations preserve the normal. Let $`D_j f(x)=[f(x+ae_j)-f(x-ae_j)]/(2a)`$ on each array. Use periodic tests, or compact tests in a lifted box with a buffer.

This matches the scalar convention of [Alpöge–Sussman, pinned YM3 II, lines 145–159](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L145-L159) and their [first-passage parameters](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L203-L213). We use the definitions. We do not assume the tentative manuscript's convergence theorems in the lattice argument. The [stress labels there](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L241-L257) map a curvature bilinear $B$ to $`S^{\rm geom}_{ij}=\delta_{ij}\mathrm{tr}B/2-B_{ij}`$. Its trace in three dimensions is $\mathrm{tr}B/2$. The constant multiplying this tensor in a physical Ward identity has to be matched separately.

**Theorem 1 (finite lattice).** There are real local gauge-invariant $J_{p,j}$ of mean zero, covariant under signed lattice permutations with the vector sign in $j$, such that for every polynomial $F$ of the plaquette energies,

```math
 \mu(J_{p,j} F)=\mu\left(c_{p,j}\,\partial_{\phi_p} F\right),
 \qquad c_{p,j}=(\phi_{p+ae_j}-\phi_{p-ae_j})/2 . \tag{3}
```

The derivative acts on the formal energy variables. The same holds for continuously differentiable functions on the finite product of energy intervals. For any fixed $k$ plaquettes with centers mutually more than $8a$ apart in periodic sup distance, and any fixed-degree polynomial $P$ with bounded coefficients in a fixed number of $\phi_q$ and components of $`\sqrt\beta\,\mathrm{Im}U_q`$ in any transported frames,

```math
 \sup_{a,\beta,N_i,p_\ell,q}
 \left\|P\prod_{\ell=1}^k J_{p_\ell,j_\ell}\right\|_{L^{21/20}(\mu)}<\infty . \tag{4}
```

Here $\mathrm{Im}$ denotes the three-vector quaternion part. Frames act by conjugation. The estimate allows overlapping curvature factors, including diagonal energies and off-diagonal products of two color vectors. Only the singular insertions require mutual separation.

For a vector test $v$ define the distributional insertion $`\mathcal J_a(v)=a^{-1}\sum_{p,j}v_j(x_p)J_{p,j}`$. Then

```math
 \mu\left(\mathcal J_a(v)\prod_{\ell=1}^m\mathcal E_a(f_\ell)\right)
 =-\sum_{\ell=1}^m\mu\left(\mathcal E_a\left(\sum_jD_j(v_j f_\ell)\right)
                        \prod_{i\ne\ell}\mathcal E_a(f_i)\right). \tag{5}
```

The normalization gives a minus derivative of the smearing when $v$ is constant near one insertion. The corresponding continuum convention is $`-\partial_i T_{ij}`$ for the divergence insertion when the right side represents translations of the field. The $D_j$ acts on the **product**, including the derivative of the vector test. Equation (4) concerns the local variables before summation. Section 5 explains how bounds for smeared scalar moments transfer to (5).

Section 8 shows that the exact contact rule on arbitrary local probes is incompatible with a periodic divergence at finite spacing. Sections 6–7 give two further results for separated stress data. They address the local contact ambiguity and detection of spin two without taking a spatial moment at infinity.

## 2. Uniform Wilson estimates

### 2.1 Exponential moments and a joint density bound

For each plaquette, uniformly in the stated regime,

```math
 \mu(e^{\phi_p/2})\le [Z(\beta/2)/Z(\beta)]^{1/V}\le C . \tag{6}
```

Halve that coupling and replicate the change by translations in each axis successively. Before replication in an axis of length $n$ the changed faces lie at just one coordinate in that axis. Cutting in that direction, the unmodified transfer $K$ on the gauge-invariant space is the product of two positive spatial half-weights sandwiching a tensor product of single-link central convolutions. Temporal links average the relative site gauge. Positivity and trace class follow by expanding $\exp(\beta\mathrm{tr}U/2)$ in positive multiples of tensor-power characters, with the dimension-weighted sum finite at the identity. See [Borgs–Seiler](https://doi.org/10.1007/BF01208780) for the periodic representation. For a modified temporal step the same proof gives a positive $K'$. For modified slice weights $F$ relative to the original weights use $K'=K^{1/2} F K^{1/2}$. In either case the integral is $\mathrm{Tr}(K'K^{n-1})$ and replication gives $\mathrm{Tr}(K'^n)$. Scalar Hölder in an eigenbasis of $K$ and Jensen on the diagonal of $K'$ give
$\mathrm{Tr}(K'K^{n-1})\le(\mathrm{Tr}K'^n)^{1/n}(\mathrm{Tr}K^n)^{1-1/n}$.
Iterate after dividing by the unmodified trace. Finally halving all remaining couplings can only increase the integral.

Write $`N=\max_i N_i`$. Gauge-fix a spanning tree. Requiring each of the $2V+1$ remaining links to be within quaternion chord $\beta^{-1/2}$ of identity gives
$Z(\beta)\ge e^{-CV}(c\beta^{-3/2})^{2V+1}$.
For an upper bound on $Z(\beta/2)$ choose a forest of the open vertical lines along the longest axis. Keep only vertical plaquettes between successive slices, omitting the closing step. These are $2V(1-1/N)$ independent Haar increments of the horizontal links under the reference law. Retain the initial value and change variables to successive group ratios on each line. Tree and forest gauge fixing preserve product Haar on the remaining links by conditional invariance. A single integral of $`\exp[-\beta(1-\mathrm{Re}U)/2]`$ is at most $C\beta^{-3/2}$ by the local three-dimensional Haar chart and positive cost outside. Thus the root of the ratio is at most $C\beta^{(3/2)(2/N+1/V)}$, which is bounded. Each $`w_p=\sqrt\beta\,\mathrm{Im}U_p`$ satisfies $`|w_p|^2\le2\phi_p`$ and has a uniform Gaussian tail.

For any fixed $m$ distinct links, their joint conditional law given all other links has density at most $(C\beta^{3/2})^m$ against Haar. Indeed the one-link weight with every other link fixed is $\exp(\beta q\cdot h)$ on $S^3$, $|h|\le4$. A cap of radius $\beta^{-1/2}$ around a maximizer has volume at least $c\beta^{-3/2}$ and costs a bounded exponent. The same supremum bound holds conditioning on fewer links by averaging, hence the joint statement by the chain rule.

### 2.2 The octahedral derivative

At a vertex $x$ orient its six incident links outward and denote them by $U_i$, $`i\in\{\pm1,\pm2,\pm3\}`$. The twelve faces through $x$ correspond to the pairs of nonopposite distinct rays. Choose an order per pair. Write the holonomy starting at $x$ as $`U_i H_{ij} U_j^{-1}`$, with $H_{ij}$ the two other links in the face path. Under $`U_i\mapsto e^{tX_i}U_i`$ with $X_i$ an imaginary quaternion, the derivative of the face energy is

```math
 \dot\phi_{ij}=\sqrt\beta\,(D(w)X)_{ij},\qquad
 (D(w)X)_{ij}= w_{ij}\cdot(X_i-X_j). \tag{7}
```

Here $D(w)$ is a real $12\times18$ matrix and is distinct from $D_j$. Reversing the pair reverses both signs. The six links affect no plaquette outside these twelve. For each pair choose one of its two exterior links. These twelve choices are distinct and none belongs to another star face at $x$. Given the unchosen links, the twelve holonomies are obtained from the chosen links by translations and inversions. Thus the density bound applies in their Haar coordinates. This holds jointly for the $k$ disjoint vertex neighborhoods in (4), since their chosen links do not enter one another's holonomies.

We need a lower-tail estimate for $\sigma(w)=\inf_{|y|=1}|D(w)^t y|$. Three right zero modes from gauge rotation at $x$ do not themselves obstruct row rank.

## 3. Inverse singular values on the octahedron

**Lemma 2.** For the stars just described and any $`0<p<58/27`$,

```math
 \mathbb E_\mu\prod_{\ell=1}^k \min(1,\sigma(w_\ell))^{-p}\le C_{p,k}. \tag{8}
```

*Reference estimate.* First take the twelve vectors $v_e$ independently as imaginary parts of Haar quaternions, without $\sqrt\beta$. Their density on the unit ball is proportional to $(1-|v|^2)^{-1/2}$. It belongs to $L^p$ for $`p<2`$. The mass of any ball of radius $d\le1$ is at most $C d^{5/2}$. Near the boundary integrate the inverse square root of distance to the sphere over thickness $O(d)$ with cross sections of area $O(d^2)$. Farther inside the density is $O(d^{-1/2})$. Both estimates also hold for independent uniform unit-ball vectors.

Put $\epsilon=2^{-m}$ with $m\ge1$. For the event $\sigma(v)\le\epsilon$, normalize a witnessing $y$ by its largest absolute coordinate so that this coordinate is $\pm1$. The new residual is at most $\sqrt{12}\epsilon$. Round every other component to an $\epsilon$-grid, keeping that largest one. Since the vectors are bounded, the rounded residual is at most $C\epsilon$ in every vertex component. Sort the rounded absolute values in decreasing order and let $`b_e=\max(\epsilon,|y_e|)`$ for these rounded coordinates.

**One tree.** Take a maximum-weight spanning tree by scanning edges in decreasing order of $b_e$. Given the other edges, the probability that the residual is $O(\epsilon)$ is bounded by

```math
 C\prod_{e\in T}(\epsilon/b_e)^{5/2}. \tag{9}
```

Sum the vertex residuals on one side of each fundamental cut. Only one tree variable remains there. Each restriction is a ball condition on that variable alone, and factors with $b_e=\epsilon$ need no bound.

**Two trees.** The first ten edges can be partitioned into two spanning trees. One finite proof is to label the rays $0,\ldots,5$ with opposite pairs $(0,1),(2,3),(4,5)$. For each of the $\binom{12}{2}=66$ omitted pairs, scan the $\binom{10}{5}=252$ five-subsets of the remainder. A set is a tree precisely when its five incidence columns have rank five. In each case at least one subset and its complement both pass. Counting unordered splits, 36 omitted pairs give 28 choices, 24 give 34 choices, and six give 36 choices. The checker also tests connectivity independently.

Take $p_0=27/14$. Delete one vertex from the residual vector, leaving dimension 15. If $`b_e>\epsilon`$ on the selected ten, each tree's contribution has $L^{p_0}$ density norm bounded by $`C\prod_{e\in T} b_e^{-13/9}`$. Its reduced incidence matrix has determinant $\pm1$ by leaf elimination, and $3(1-1/p_0)=13/9$. The two trees are independent. Young's convolution inequality puts their sum in $L^{27}$ since $2/p_0=1+1/27$. Integrating on a ball of radius $C\epsilon$ bounds the probability by

```math
 C\prod_{e\ {\rm in\ first\ ten}}(\epsilon/b_e)^{13/9}. \tag{10}
```

If a selected coefficient has size at most $\epsilon$, replace it by $\epsilon$ in this estimate. The deterministic change is $O(\epsilon)$, absorbed by increasing the ball radius. Condition on the remaining two edges in either case.

Use (9) to power $2/3$ and (10) to power $1/3$ by taking the geometric mean of upper bounds. To include the size of the net, round each $b_e/\epsilon$ up to $2^{l_e}$, $0\le l_e\le m$. For fixed bins and ordering, at most $C 2^{\sum l_e-m}$ choices are needed since one largest coordinate is fixed. At level $s=1,\ldots,m$ let $k_s$ count the indices with $l_e\ge s$. It is at least one. The greedy tree contains the rank of that edge prefix at this level. For $k=1,\ldots,12$ the minimum possible incidence ranks are, in order,

```math
 1,\ 2,\ 2,\ 3,\ 3,\ 4,\ 4,\ 4,\ 5,\ 5,\ 5,\ 5 .
```

These follow by enumerating the 4095 nonempty subsets, or using rank equal to six minus the number of components and maximizing edges in each component. With $r_k$ denoting these ranks, the saving in the power of two at each level, **including** the net cost, is at least

```math
 \frac53 r_k+\frac{13}{27}\min(k,10)-k+1\ \ge\ \frac{58}{27}. \tag{11}
```

The two endpoint cases $k=1,12$ attain the minimum. The finite ordering choices, rounding costs and at most $(1+m)^{12}$ bin lists give

```math
 \Pr(\sigma(v)\le2^{-m})\le C(1+m)^{12}2^{-58m/27}. \tag{12}
```

*Uniform passage to Wilson stars.* For simultaneous thresholds $2^{-m_\ell}$ set $`M=1+\sum_\ell m_\ell`$ and $R=C_k\sqrt M$ with constant large enough that the probability of any $`|w_e|>R`$ is at most $C_k 2^{-3M}$ by (6). When $\beta\le4R^2$, the joint density against Haar costs at most $C_k M^{18k}$. In Haar coordinates $`w=\sqrt\beta\,v`$, so (12) at each star suffices. When $`\beta>4R^2`$, restrict to the event $|w_e|\le R$. On both hemispheres the pushforward of each Haar measure to $w$ has density at most $C\beta^{-3/2}$ there, cancelling the conditional density cost. Scale each ball of radius $R$ to one and apply the unit-ball form of (12) with a volume loss $C_k R^{36k}$. Since $R\ge1$, rescaled thresholds are no larger. Thus the joint probability is bounded by a polynomial in $M$ times $2^{-(58/27)\sum m_\ell}$. For a zero index simply omit that constraint. Dyadic summation against $2^{p\sum m_\ell}$ proves (8), including almost sure full row rank.

## 4. Removing the inverse cutoff and proving Theorem 1

Fix a corner $x$ of $p$ and order the twelve faces at $x$. Let $e_p$ be the coordinate vector of that face. On the full-rank set define the vector field on the six links in the frame of (7) by

```math
 X_{x,p,j}=\frac{c_{p,j}}{\sqrt\beta}D^\dagger e_p,\qquad
 D^\dagger=D^t(DD^t)^{-1},\qquad
 J_{x,p,j}=X_{x,p,j}S-\mathrm{div}_{\rm Haar} X_{x,p,j}. \tag{13}
```

Set values arbitrarily, say zero, on the exceptional set. Average $J_{x,p,j}$ over the four corners to get $J_{p,j}$. By (7) we have $`X\phi_q=c_{p,j}\mathbf1_{q=p}`$ on **all** faces, and $XS=c_{p,j}$. The divergence is taken by differentiating each coefficient along its own invariant frame direction, since those directions preserve Haar. The minimum-norm right inverse transforms equivariantly under orthogonal changes of link frames and permutations of the rows. A site gauge at $x$ conjugates all the vectors in (7) by the same adjoint action. Other gauge rotations cancel in the holonomies. Haar divergence is preserved by such actions and by reorienting links. The average makes the selection of corner immaterial. These facts give the symmetries in Theorem 1.

Write $s=\min(1,\sigma(w))$. A unit frame derivative of $D$ is bounded by $C\sqrt\beta$. For a perturbation $E$ the derivative of the right inverse is

```math
 dD^\dagger[E]=-D^\dagger E D^\dagger+
 (I-D^\dagger D)E^t(DD^t)^{-1}. \tag{14}
```

This follows by the product rule. Its norm is at most $`2\|E\|/\sigma^2`$ since $D^\dagger D$ is an orthogonal projection. Each link derivative of $c_{p,j}$ is bounded by $`C\sqrt\beta(\sqrt{\phi_{p+ae_j}}+\sqrt{\phi_{p-ae_j}})`$ by (7) or the same single-link calculation. Consequently

```math
 |J_{x,p,j}|\le C(1+\phi_{p+ae_j}+\phi_{p-ae_j})s^{-2}. \tag{15}
```

To justify integration by parts, multiply $X$ by a Lipschitz cutoff zero for $\sigma\le\delta$ and one for $\sigma\ge2\delta$, of slope at most $2/\delta$. The smallest singular value is operator-norm Lipschitz, hence the extra divergence term is bounded by
$`C|c_{p,j}|\delta^{-2}\mathbf1_{\delta\le\sigma\le2\delta}`$.
It tends to zero in $L^1$ by (8) and (6), or just boundedness of $c$ at fixed regulator and (8) with $`p>2`$. The cutoff field is Lipschitz on the compact group, so integration by parts follows by smooth approximation in charts. Removing the cutoff proves (3), including mean zero.

For (4) expand the corner averages. By (8) the product of $s^{-2}$ over the chosen stars has bounded $L^{17/16}$ norm since $`17/8<58/27`$. Every polynomial factor left over has all fixed moments uniformly bounded by (6) and Hölder, regardless of overlaps. Because $`21/20<17/16`$, one more Hölder inequality proves (4).

Finally apply (3) to the word in (5). The derivative picks out $`f_\ell(x_p)/(a\beta)`$, and $`c_{p,j}/a=D_j\phi_p`$. Periodic summation by parts moves $D_j$ to the product $`v_j f_\ell`$ with a minus sign. The constant centering term cancels separately for each orientation by translation invariance. This proves (5).

### Several exact contacts and a finite-variance regularization

The numerator in (13) involves only the local action and the divergence. The singularity can also be avoided altogether at the cost of a controlled contact error. Let $J^{(\delta)}$ use the cutoff field just described. Suppose there are $k$ translates of such insertions with pairwise distances greater than $8a$. In the analogue of (3) for their product and any polynomial $F$ of the energies, each desired derivative acquires its corner-averaged cutoff. This follows by successive integration by parts, because the other vector fields, their divergences, their cutoffs and the other coefficients $c$ use disjoint links. With no cutoff the identity reads

```math
 \mu\left(F\prod_{\ell=1}^k J_{p_\ell,j_\ell}\right)
 =\mu\left(\prod_{\ell=1}^k c_{p_\ell,j_\ell}\,
          \partial_{\phi_{p_1}}\cdots\partial_{\phi_{p_k}}F\right). \tag{16}
```

The difference between these mixed expectations with and without cutoff is at most $C_{F,k}\delta^2$ for bounded-degree, bounded-coefficient polynomials involving a fixed number of energies. Indeed (8) at $17/8$ bounds the probability of a missing cutoff by $C_k\delta^{17/8}$. Apply Hölder with the remaining polynomial in $L^{17}$. At each positive cutoff the insertion is bounded at fixed regulator and (15) with $s$ replaced by $\max(s,\delta)$ gives $`\|J^{(\delta)}\|_2\le C\delta^{-2}`$ for $`0<\delta<1/2`$, including the derivative of the cutoff. We make no second-moment assertion for $J$ without a cutoff. This is a controlled regularization of the exact contact operator.

## 5. Smearing, contact signs and the limit

Set $v$ constant near the support of a single $f_\ell$ and zero near the rest. In (5) that slot receives $-v\cdot D f_\ell$. If $v$ is supported away from all scalar tests the response vanishes exactly. For a varying $v$ the limit at that slot is the distributional derivative applied to $v f_\ell$ with a minus sign on the derivative of the test, as required by a translated point insertion.

Here is a precise transfer of uniform macroscopic estimates. Suppose the centered scalar moments of order $m$ for supports inside fixed compact sets with pairwise distances at least $d/2$ obey a bound $`C_{m,d}\prod_i\|f_i\|_{C^r}`$, uniformly on the chosen common sequence, for some finite $r$. For supports separated by $d$ and $`a<d/4`$, (5) implies

```math
 \left|\mu\left(\mathcal J_a(v)\prod_i\mathcal E_a(f_i)\right)\right|
 \le C'_{m,d}\|v\|_{C^{r+1}}\prod_i\|f_i\|_{C^{r+1}} . \tag{17}
```

Indeed a central difference is an average of the corresponding first derivative. If the scalar moments converge on smooth separated tests, the left side before absolute values converges with $D_j$ replaced by $\partial_j$ in the right side of (5). The replacement error is $O(a^2)$ for fixed smooth tests by the stated bound and Taylor's formula. No estimates for stress insertions enter this implication. The scalar bound and limit in this paragraph are additional inputs. Uniformity of (4) alone would not control the large sums in (2).

When the scalar limit has smooth kernel $`G(y_1,\dots,y_m)`$ off its diagonals, the resulting right side as a distribution in the stress position $x$ is the point force
$`\sum_\ell \delta_{y_\ell}(x)\,\partial_{y_\ell,j}G`$.
Thus a compatible stress moment $M_{ij}(x;y)$ would solve

```math
 -\partial_i M_{ij}=\sum_{\ell=1}^m\delta_{y_\ell}\,\partial_{y_\ell,j}G .
 \tag{18}
```

Repeated tensor indices are summed. The two constructions below address precise questions about this equality. Neither assumes the identity $J=-\mathrm{div}T$ at finite cutoff.

## 6. When a symmetric separated moment has the required contacts

Fix a configuration of distinct scalar points $y_\ell$ in $\mathbb R^3$. Suppose the candidate symmetric kernel $M^0$ is locally integrable off them, smooth and conserved there, and has a finite power bound near each point. For example $|M^0|\le C|x-y_\ell|^{-q}$ with finite $q$ suffices. Let $\chi_\ell$ be a smooth compact cutoff one near $y_\ell$ and zero near the other points. For a constant vector $c$ and a skew matrix $B$ define

```math
 W_\ell(c,B)=
 \int M^0_{ij}(x)\partial_i\chi_\ell(x)
 \big[c+B(x-y_\ell)\big]_j\,dx . \tag{19}
```

These shell integrals are independent of the chosen cutoffs by conservation and symmetry.

**Theorem 3 (contact extension).** There exists a symmetric distributional extension satisfying (18) exactly if

```math
 W_\ell(c,B)=c\cdot\partial_{y_\ell}G
 \quad\text{for all }c,\ B^t=-B,\ \ell . \tag{20}
```

For **two scalar points** in a translation- and $O(3)$-covariant kernel the skew conditions hold automatically, so only the three force readings at either point are needed at that point. The conclusion concerns the given scalar moment. Compatibility across words is a separate issue.

*Proof.* Necessity follows by testing with $`\chi_\ell(c+B(x-y_\ell))`$. Its symmetric gradient vanishes near all the points and the skew term drops out everywhere. For sufficiency first extend each component using a compactly supported Taylor subtraction at each singularity. For a power $q$ subtract through any nonnegative order $r$ with $`r+4>q`$ in dimension three. The remainder times $M^0$ is locally integrable. This is a finite-order instance of distribution extension by subtraction, compare [Brunetti–Fredenhagen](https://arxiv.org/abs/math-ph/9903028). Use identical subtraction for symmetric entries. Write the residual of (18), desired right side minus the negative divergence of this extension, as a sum of point-supported vector distributions. Such distributions are finite jets, by their finite order on compact sets and Taylor expansion with shrinking cutoffs. By (20) each jet annihilates constant and infinitesimal rigid rotation fields about its own point.

For a vector test $u$, let $`e_{ij}(u)=(\partial_i u_j+\partial_j u_i)/2`$. A first derivative jet annihilating skew linear fields uses only $e(u)$. At every order $\ge2$ use the exact identity

```math
 \partial_a\partial_b u_c
   =\partial_a e_{bc}(u)+\partial_b e_{ac}(u)-\partial_c e_{ab}(u). \tag{21}
```

Additional derivatives commute with this formula. Thus the residual paired with $u$ equals a symmetric point-supported jet $H$ paired with $e(u)$. Since $\langle-\mathrm{div}H,u\rangle=\langle H,e(u)\rangle$, adding $H$ solves (18). A residual of order at most $r+1$ needs a stress correction of order at most $r$. The construction works locally uniformly over compact separated configurations when the power bounds and smooth dependence on the configuration hold with the corresponding derivatives. One can take disjoint radial cutoffs on each such neighborhood.

For two scalar points take the cutoff radial at the point in question, of radius smaller than their distance. Its torque is an alternating two-tensor invariant under the $O(2)$ stabilizer of the joining vector. The component in the perpendicular plane changes sign under a reflection, and the two remaining components transform as a planar vector, so every component vanishes. Restriction to proper rotations alone would omit the reflection argument.

**Ambiguity.** Two choices differ by a divergence-free symmetric point distribution. There are no such nonzero jets of order at most one. Constant tensor coefficients are detected by linear tests, and the first derivatives of $e(u)$ can be prescribed arbitrarily by quadratic tests using (21), or by the dimension count $3\cdot6=18=6\cdot3$ and injectivity of that identity. At order two the ambiguity has dimension six per point. Indeed there are $6\binom42=36$ homogeneous stress coefficients and $3\binom52=30$ homogeneous divergence coefficients. Surjectivity onto degree-three jets follows from (21). The six are realized by

```math
 H_{ij}=\epsilon_{iab}\epsilon_{jcd}\,\partial_a\partial_c(C_{bd}\delta_y),
 \qquad C=C^t . \tag{22}
```

They are conserved by antisymmetry. If their symbols vanish, evaluating at each coordinate axis forces each complementary $2\times2$ principal submatrix of $C$ to vanish. This proves injectivity. In particular, if a separated $M^0$ obeys a bound with $`q<5`$, the construction can use $r=1$ and is unique among extensions differing from that subtraction by jets of order at most one. No such power bound for the full hierarchy is asserted here.

## 7. A compact shell test for timelike spin two

We use the curl of the trace-adjusted tensor, related to the four-dimensional filter in [the argument of #693, Lemma 2 and Step 1](https://github.com/JHollenb/physics-commons-results/blob/1ea97df7f0575841cb8b8a5344927349856627cc/PC-141/continuum-criterion.md). The trace coefficient here is $1/2$. The compact potential below recovers a local shell flux using no limit at spatial infinity. We give its exact lattice correction as well.

Let $T$ be any symmetric tensor, $`M=T-\delta\,\mathrm{tr} T/2`$ and $`C_{ck}=\epsilon_{cbi}\partial_b M_{ik}`$. Thus $`T=M-\delta\,\mathrm{tr} M`$. For an arbitrary origin $y$ put $X=x-y$. With a smooth compact cutoff $\chi$,

```math
 \int T_{ij}\partial_i\chi
 =-\int C_{ck}\epsilon_{jkd}X_d\partial_c\chi . \tag{23}
```

The left side has free index $j$. Indeed
$`\delta_{ij}\partial_k\chi-\delta_{ik}\partial_j\chi =\epsilon_{ibc}\partial_b(\epsilon_{jkc}\chi)`$.
Pair with $M_{ik}$. From the potential $\epsilon_{jkc}\chi$ subtract the $c$-gradient of $`\epsilon_{jkd}X_d\chi`$, which leaves the curl unchanged. The remainder is $`-\epsilon_{jkd}X_d\partial_c\chi`$. Integration by parts gives (23). If $T$ is defined only around the shell, use the pointwise identity for the curl of this last potential and integrate only in that region. The stress moment may be read in the presence of spectator fields.

On a common lattice or on test functions on continuous space use $D_c$ in place of $\partial_c$ and $`A_c^0\chi(x)=[\chi(x+ae_c)+\chi(x-ae_c)]/2`$. Define $`C^a_{ck}=\epsilon_{cbi}D_b M_{ik}`$. The exact counterpart of (23) is

```math
 \sum_x T_{ij}D_i\chi
 =\sum_{x,c,k} C^a_{ck}
 \left[-\epsilon_{jkd}X_dD_c\chi
       -\epsilon_{jkc}(A_c^0-I)\chi\right]. \tag{24}
```

The bracket is componentwise in $c$ with summation over $d$. This follows from $`D_c(X_d\chi)=X_dD_c\chi+\delta_{cd}A_c^0\chi`$, commutation of differences and their skew adjointness. Take the shell in a lift with a two-step buffer, so that the product $X_d\chi$ is well defined periodically. All terms have support in that enlarged shell when paired against $T$. For the actual midpoint arrays use matrix-valued distributions, putting each entry at its own location, and apply the shifts by duality. This uses no identification of inequivalent midpoint lattices. A scalar improvement $`(D_iD_j-\delta_{ij}\sum_bD_b^2)F`$ adds $`D_iD_jF`$ to $M$ and contributes zero curl, identically at every mesh. The same holds with continuum derivatives.

**Theorem 4 (conditional spectral implication).** Suppose a common continuum reconstruction in $2+1$ dimensions has the following properties.

1. There are a real scalar $E$, a local symmetric conserved true tensor $T$, Euclidean covariance including reflections, and reflection positivity of separated words for every reflecting plane. The relevant separated moments are smooth and reconstruct the same fields with positive-energy vacuum spectrum.
2. For some distinct scalar points $y,z$, the shell translation reading of $T$ in the three-point function with $E(y)E(z)$ is nonzero for at least one $j$. In particular this holds if (20) holds for that pair and $\nabla_y G(y,z)\ne0$.
3. The stress vacuum two-point measure has the usual positive Lorentz-covariant mass-shell disintegration, including possible null and zero-momentum parts, with conserved symmetric amplitudes. Equivalently for the argument it suffices that the matrix densities on the nonzero orbits be positive, covariant under the little group and supported on conserved symmetric polarizations. Assume the Wick continuation intertwines the stress components and derivatives.

Then the timelike part of the stress two-point measure has **nonzero transverse symmetric traceless weight**. This conclusion is insensitive to scalar improvements. It does not imply a strictly positive threshold.

*Proof.* Take the shell separating $y$ from $z$ and use (23) in the three-point function. For some component the separated kernel $\langle C_{ck}(x)E(y)E(z)\rangle$ is nonzero at a point off the line through $y,z$. Indeed that line has zero three-dimensional volume, and the shell integrand is smooth. A plane strictly separates this $x$ from both $y,z$ because $x$ lies outside the closed segment. Choose small disjoint smearings keeping the mixed reading $B$ nonzero and preserving the strict separation. Write the reading as $\langle(\theta F)G_2\rangle$, with $\theta F$ the chosen curl insertion and $G_2$ the scalar pair on the other side. Here $\theta$ includes complex conjugation, adjoints and reflection of all tensor indices. Under an orthogonal reflection $R$ the dual curl has the extra factor $\det R$ in addition to $R$ on both indices. This follows from its Levi-Civita tensor. Reflection positivity gives

```math
 \langle(\theta F)F\rangle
 \ \ge\ \frac{|B|^2}{\langle(\theta G_2)G_2\rangle}>0 . \tag{25}
```

The denominator is finite by separation, and cannot vanish by Cauchy–Schwarz. Thus the curl has a nonzero vacuum vector tested at strictly separated supports. A contact distribution supported at coincidence cannot produce (25).

For the spectral step use Minkowski signature $(+--)$ and raise indices with the metric $\eta$. Up to the derivative factor and Wick basis changes the symbol on an amplitude $t$ is

```math
 \epsilon_{\alpha\beta\gamma}p^\beta
 \left(t^\gamma{}_\nu-\tfrac12\delta^\gamma_\nu
                   \mathrm{tr}_\eta t\right). \tag{26}
```

It kills $t=p\otimes p-p^2\eta$ since the adjusted tensor is $p\otimes p$. At a timelike rest momentum the conserved symmetric amplitudes are spatial $2\times2$ matrices. The scalar direction just described spans their trace. On the traceless subspace the symbol acts on the first spatial index by an invertible quarter-turn times the mass, up to sign. This is the timelike spin-two space. The statement uses both polarizations together and does not require their individual weights to be equal.

At nonzero null momentum take a transverse spacelike unit vector $e$, so that the conserved symmetric contravariant amplitudes lie in $`\mathrm{Sym}^2\mathrm{span}\{p,e\}`$. A null rotation fixes $p$ and sends $e$ to $e+t p$. Its action on these tensors is unipotent. Invariance of a positive matrix density $Q$ under $`U Q U^*=Q`$ makes the action on its range similar to a unitary via the positive square root of $Q$ on the range. A unipotent unitary is the identity. The only tensors fixed by all these translations are multiples of $p\otimes p$, killed by (26). At $p=0$ the derivative vanishes. Thus if the timelike traceless contribution vanished, the whole positive curl measure would vanish, contradicting (25). This proves the assertion. For general background on spectral decompositions see [Karateev](https://arxiv.org/abs/2012.08538). The null argument here uses only the disintegration assumed in item 3.

## 8. A finite-lattice limitation

### A uniform obstruction to an exact periodic divergence

**Proposition 5 (finite-mesh breaking).** There exist a constant $`c_*>0`$ uniform in the regime of Theorem 1 and a bounded continuously differentiable function of three adjacent parallel plaquette energies, with the same formula at every regulator, such that

```math
 \left|\mu\left(F\sum_p J_{p,j}\right)\right|\ge c_*,
 \qquad \|F\|_\infty\le1/2. \tag{27}
```

This statement holds for **any** insertion satisfying (3) on those functions. Since the sum of any periodic lattice divergence is identically zero, no such exact divergence can give these scalar contacts on every probe. A matching on smooth continuum tests must allow finite-mesh breaking terms. This is a restriction on the specified translation rule. It does not preclude other lattice rules or the continuum Ward identity.

*Proof.* Write $`Y_i=\phi_{p+iae_j}`$ for a face normal to $j$ and $i=-2,\ldots,2$. For $`0<\delta\le1/4`$ we first show

```math
 \Pr(Y_0\le\delta)\le C\delta^{3/2},\qquad
 \Pr(Y_0\le\delta/2,\ 1/2\le Y_1\le3/4,\ Y_{-1}\le1/8)
       \ge c_0\delta^{3/2}. \tag{28}
```

The first bound follows from the one-link density estimate and the Haar cap volume. For the second, select one link in each of the three parallel faces. No selected link occurs in either of the other two faces. Conditional on the remaining links use the three holonomies as the three Haar variables. The real part $u$ of a Haar quaternion has density $(2/\pi)\sqrt{1-u^2}$ on $[-1,1]$, by slicing $S^3$. Thus on $`0<Y<3/4`$ the reference density of $Y=\beta(1-u)$ is bounded above and below by constant multiples of $\beta^{-3/2}\sqrt Y$ uniformly for $\beta\ge1$. The target fiber therefore has Haar volume at least $c\beta^{-9/2}\delta^{3/2}$.

Choose a fixed $R\ge1$ large enough that with probability at least $1/2$ all faces incident to the selected links have energies at most $R$. This follows by (6) and a union bound on at most twelve faces. Call this event $B$. In each conditional fiber its Haar volume is at most $C_R\beta^{-9/2}$ by the three individual cap bounds. If the fiber meets $B$, compare one such configuration with **any** target configuration in the same fiber. The three changed links move by at most $(\sqrt{2R}+\sqrt{2})/\sqrt\beta$ each in chord, because multiplying or inverting with all other links fixed preserves chord distance to the original link. Each affected plaquette thus remains within $C_R/\sqrt\beta$ of identity by telescoping. Its new energy is bounded by a constant depending only on $R$. In the conditional density the part of the action involving the chosen links is nonnegative on $B$ and bounded above by a constant on the target. Hence the conditional target probability is at least $c_R\delta^{3/2}$ times the conditional probability of $B$. This is trivial also for fibers without $B$. Integrating proves (28).

Let $`d=Y_1-Y_{-1}`$, $h(u)=(1-u/\delta)_+^2$ on the nonnegative axis, $H(d)=d/(1+d^2)$, and $F=h(Y_0)H(d)$. By (3),

```math
 \mu\left(F\sum_p J_{p,j}\right)=
 \mu\left(h'(Y_0)\frac{d^2}{2(1+d^2)}
 +h(Y_0)H'(d)\frac{Y_2+Y_{-2}-2Y_0}{2}\right). \tag{29}
```

The first term is nonpositive everywhere. On the second event in (28) it is at most $-9/(146\delta)$ since $d\ge3/8$ and $h'\le-1/\delta$. Its expectation is therefore at most $-(9c_0/146)\delta^{1/2}$. The second term has absolute expectation at most $C'\delta^{3/4}$ by $|H'|\le1$, (6), Cauchy–Schwarz and the first bound in (28). Fix $\delta$ so small that $C'\delta^{1/4}\le9c_0/292$. This gives (27) with $`c_*=(9c_0/292)\sqrt\delta`$. In particular for any periodic divergence $B_{p,j}$ on these arrays, $`\|\sum_p(J_{p,j}-B_{p,j})\|_1\ge2c_*`$. The probe uses adjacent faces at the cutoff, so the bound cannot be transferred to fixed separated physical smearings by this argument.

## 9. What still has to be identified

The lattice result gives the contact side of the Ward identity exactly for the stated scalar probes. It applies even when an energy variable is repeated. For the stress side one must still construct the tensor with common normalization and exhibit the same shell readings. The [separated conservation statement in YM3 II](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L403-L423) concerns a different test geometry from a vector field constant and nonzero near an insertion. Conservation away from the insertions alone also holds for the zero tensor. It cannot fix the force in (20).

In particular, (3) is a change of variables tailored to scalar plaquette energies. Its action on other probes need not generate their translations. Equation (18) requires a separate identification with the stress divergence, and point-supported extensions constructed separately for different scalar configurations need not come from one operator. The local estimates in (4) do not supply the separated continuum stress limits, all counterterms or the hypotheses of Theorem 4. We do not assert removal of the tentative manuscript's remaining assumptions, uniqueness of a physical stress hierarchy, or an unconditional Yang–Mills spin-two spectrum.

STATUS: PARTIAL
