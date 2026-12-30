# PC-013176 · Two flat signs and an infrared comparison for the Ising cylinder

**Status — Proposed Full Solution.** This is a proof proposal for expert review. The estimates below, including the renormalization argument, are part of the proposal. The finite checks are not a certification of those estimates.

## 1. Claim and conventions

Use coordinates 1 around the cylinder and 2 along its axis. Work first in lattice units, with circumference $N$ even and end rows $0,M$. Suppose $aN\to W>0,\ aM\to H>0$. Write the exponent as
$$
 \beta\sum J_i\sigma_x\sigma_{x+e_i}
 +\beta\lambda\sum_X V(X)\sigma_X,\qquad
 \sigma_X=\prod_{x\in X}\sigma_x .
$$
Here $J_1,J_2>0$, the real potential is translation and axis-reflection invariant, $|X|$ even, and the range finite. Periodize horizontally and take terms contained in the cylinder. Constant terms are immaterial. Any spin-flip even function on a fixed finite neighborhood can equivalently be expanded in these monomials. Fix both rows to plus. Row shifts by bounded numbers of lattice spacings do not affect the answer. For free ends take ordinary open edges in direction 2.

**Theorem.** For sufficiently small $|\lambda|$ there is a locally unique bulk critical inverse temperature near the unperturbed one (a logarithmic specific-heat singularity in the pressure expansion specified in §7). There are $t\in(0,1)$ and nonzero real $Z_1,Z_2$, tending to the unperturbed horizontal high-temperature weight and to $1,1$, respectively, such that for either boundary condition $b=++$ or free,
$$
 a^{-m}\kappa_{\lambda,b}(E_{e_1'},\ldots,E_{e_m'})
 -\left(\prod_{\ell=1}^m Z_{i_\ell}\right)
 a^{-m}\kappa_{*,b}(E_{e_1'},\ldots,E_{e_m'})\ \longrightarrow\ 0.
 \tag{1}
$$
$E_e$ is the bond spin product, $i_\ell$ its direction, $m\ge2$, and the midpoints tend in physical units to distinct interior points. The star means the nearest-neighbor model with dimensionless couplings whose hyperbolic tangents are $t,u=(1-t)/(1+t)$, respectively. Its limits exist. Subtracting the actual expectations changes no cumulant in (1). Smallness can be chosen independently of the configuration, $m$ and the fixed positive aspect ratio.

The pivotal issue is the **relative** normalization of two partition functions. On a cylinder the fixed-plus partition function selects even winding of domain walls. We will show that all contributions sensitive to the flat sign, including those without insertions, can be compared at the last scale. We will also identify the two bulk tunings without assuming a microscopic duality of perturbed spin Hamiltonians.

Background and scope of inputs. The free-end result, the Schur variables and the boundary cancellation motivating this proof are in [the cylinder paper, Theorem 1.1, §2 and footnote 7](https://arxiv.org/abs/2006.04458) and [its companion, §2](https://arxiv.org/abs/2104.09328). A related local scale comparison for square-symmetric interactions is in [Conformal universality of bulk Ising correlations under weak interactions, §§5–7](https://github.com/openai/math/tree/main/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026). We do not invoke an extension of any of these theorems. We give the estimates used here. Apart from standard elementary analysis and linear algebra we use the following standard results.

* The classification of simple closed curves on the torus (an essential one is isotopic to a primitive straight curve, disjoint essential ones are parallel), the analogous cylinder fact, and the turning-number theorem for plane Jordan curves. Rounding corners, tangent degree in the flat frame is invariant under smooth isotopy.
* The finite-dimensional Brouwer fixed point theorem, the contraction mapping theorem, Cauchy's estimates and the Weierstrass theorem for locally uniform holomorphic limits.
* Standard Fourier inversion, including Poisson summation for smooth periodic multipliers, and the Riemann–Lebesgue lemma. The [BKAR tree interpolation identity](https://indico.math.cnrs.fr/event/7040/contributions/5965/attachments/3182/4191/cap2021-RivasseauFerdinand.pdf) is recalled with a proof below.

## 2. Two polygon expansions

Use a flat sign on each periodic coordinate. Write A for antiperiodic Grassmann fields and P for periodic ones. For a graph of bonds of even degree everywhere, let $(h_1,h_2)$ be its two mod-2 windings, omitting the second on the cylinder. The signs we use on graphs are
$$
 (-1)^{h_1h_2+p_1 h_1+p_2 h_2}, \qquad p_i={\bf1}_{\mathrm P}.
 \tag{2}
$$
On the cylinder the exponent reduces to $p_1 h_1$.

Here is the Grassmann convention. At every site use four generators $e,w,n,s$ in that order. Take the coefficient of the top monomial divided by its value at zero edge weights. The exponent is the sum of
$$
 ew+ns+(e-w)n+(e+w)s,\qquad
 x\, e_z w_{z+e_1},\qquad y\, n_z s_{z+e_2}.
 \tag{3}
$$
Terms crossing a periodic cut carry the field sign. Omit missing edges. This integral gives the even-graph polynomial with signs (2), also for edge-dependent weights. Indeed the on-site top coefficient is $-1$. In the normalized on-site integral the contractions in order $ew,ns,en,es,wn,ws$ are $-1,-1,1,1,-1,1$. At a four-leg site either noncrossing smoothing gives the full local answer, since in order $ewns$ the two turn pairings each contribute $-1$ and the straight pairing contributes $+1$. Thus take any embedded smoothing. For an oriented loop the sign before the cut signs is minus the product of the contractions from arrival leg to departure leg times the outgoing edge orientation signs (negative for left and down). This follows by writing the directed edge factors in cyclic order, moving the very first leg to the end and grouping the resulting adjacent pairs by site. If a loop revisits a site the chosen smoothing already includes the local permutation sign. The initial minus is the cyclic Grassmann permutation. Straight steps give 1, opposite turns undo each other, and four successive left turns give $-1$. Hence a loop has sign $-(-1)^{\mathrm{turning\ number}}$. A contractible loop gives plus and an essential loop minus before cut signs. The curve facts above give (2), since $h_1+h_2+h_1h_2$ is one on each nonzero mod-2 class. Normalized Gaussian integration with exponent $\phi^T A\phi/2$ has Wick covariance $-A^{-1}$ by expansion or completing the square. Its even moments are Pfaffians.

We will use the following two realizations, denoted F and D. Put $K_i=\beta J_i$ and allow an additive source on any marked bond.

* F uses $x=\tanh K_1,\ y=\tanh K_2$ on the primal graph. Multiply by $2^{\#\mathrm{sites}}\prod\cosh K_e$. Free ends use A. Choose a finite bond chain with boundary $X$ to represent each $\sigma_X$ as a product of bond spins. One can pair points and take rectangular paths in their bounding box. Average the choices over reflections, by splitting the term in the exponent, for covariance under both reflections. In expanding a product of insertions take the symmetric difference $S$ of all the chains. Relative to the even graph of occupations $n_e$ the extra weight is $\prod_{e\in S}(\tanh K_e)^{1-2n_e}$. This follows by toggling those high-temperature expansion indices before summing spins.
* D uses $x=\exp(-2K_2),\ y=\exp(-2K_1)$ on the crossing dual edges and multiplies by $\exp(\sum K_e)$. The dual cylinder has $M$ rows of faces. A broken bond is an occupied edge. Omit the constant horizontal bonds on the ends from the graph. Each $\sigma_X$ gives $\prod_{e\in S}(1-2n_{e^*})$ with the obvious convention for those constant bonds. Evenness at faces and even horizontal winding are necessary and sufficient to integrate the broken bonds to a spin field with both ends plus. Indeed start on the lower row, use the face equations for path independence and the constant lower row for the horizontal period. Transport to the upper row gives the winding parity. The field is unique. Thus take **half the sum of A and P before normalizing or taking logarithms**.

On a torus let $Z(b)$ be the spin sum with twist $b\in\mathbb F_2^2$ (transport the spins in each local term in a common lift). For the F polynomial the twist multiplies graphs by $(-1)^{b\cdot h}$, including the toggles, so F with sign (2) is a fixed invertible Walsh combination of these four spin sums. In particular AA is $\frac12\sum_b(-1)^{b_1b_2} Z(b)$. D with graph class $h$ counts half the spin sum with twist $(h_2,h_1)$ because of the global flip. Thus its AA polynomial including prefactors is **the same function**, also with sources. All four D choices likewise give an invertible combination. These statements concern finite polynomials and do not require positivity of a twisted Grassmann integral.

## 3. Reference Gaussian and a polynomial slicing

For either realization let $t$ for now be a trial horizontal graph weight, $u=(1-t)/(1+t)$. Use $T_i f(z)=f(z+e_i)$, missing values zero. In (3) complete the square in the first two variables at $(t,u)$. The horizontal block has upper entry $1+tT_1$ and the cross block is $\left(\begin{smallmatrix}1&1\\-1&1\end{smallmatrix}\right)$. The inverse of the horizontal block involves geometric series. After the triangular shift there is a massive horizontal pair and a vertical pair $\phi=(n,s)$ with skew operator
$$
 A(k)=\begin{pmatrix} i d&-b+uT_2\\ b-uT_2^*&-i d\end{pmatrix},
 \quad P=|1+te^{ik}|^2,\quad b=(1-t^2)/P,\quad d=2t\sin k/P .
 \tag{4}
$$
Here $T_1=e^{ik}$ and $P$ in formulas for multipliers is unrelated to the name of a sector. Write $v_1=2t/(1+t)^2,\ v_2=u$. Reflection of coordinate 1 acts on the four variables as $(iw,ie,in,-is)$, reflection of 2 as $(-ie,iw,is,in)$, with sites reflected. These preserve (3), including reflected edge monomials, and the induced actions on the last pair preserve (4).

Set $D=-PA^2$. Both $D$ and $PA$ have bounded lattice range. In the plane
$$
 D=2c_1(1-\cos k)+2c_2(1-\cos l),\qquad c_1=(1-u)^2,\quad c_2=(1-t)^2 .
 \tag{5}
$$
In the strip $1\le j\le M$ the plus component of $D$ has this Dirichlet tridiagonal matrix minus $c_2 B(k)$ on the last diagonal entry, $B=P/(1+t)^2\in(0,1]$. The minus component is reversed. These identities follow by squaring (4). The plus field thus has a zero ghost at 0, the minus field at $M+1$. Only these ghosts will be used.

Here and below constants are uniform for $t$ in a compact neighborhood of its unperturbed value. Take $D_0$ strictly above the spectra. For positive integer $r$ define
$$
 \cos\theta=1-2D/D_0,\qquad
 F_r(D)=\left(\frac{\sin(r\theta/2)}{r\sin(\theta/2)}\right)^{2q},
 \qquad q=20.
$$
It is a polynomial of degree $q(r-1)$, equals one at zero and $F_1=1$. Fix a sufficiently large integer $L$ and use $r=L^j$. Split the covariance $PA/D$ into
$$
 C_r= PA (F_r-F_{Lr})/D,\qquad G_r=PA F_r/D.
 \tag{6}
$$
$C_r=G_r-G_{Lr}$ is polynomial with range $\le C Lr$. Its matrix entries agree **exactly** with the lifted infinite ones away from the walls and wraps by that range. The sum up to but excluding $r$ is $C_{<r}=PA(1-F_r)/D$, of range $\le Cr$. All these high parts are defined even at a torus zero mode, where they vanish. On the infinite plane only the integrable inverse is needed.

The splitting is an exact integration rule. For any skew matrix $C$ define $\mathbf E_C$ by the Wick pairing rule, including when $C$ is singular. If $C=C'+C''$, substituting the sum of two mutually anticommuting fields and averaging them independently gives $\mathbf E_C$. Expanding a pairing assigns each of its edges to one of the two covariances, with unchanged permutation sign. This proves the claim on monomials. In particular the finite normalized sector integral equals repeated integration of shells followed by integration with $G_r$. With zero modes one leaves those generators for a final unnormalized integral as in §7.

### Scale estimates

For either slot allow $r^{1/2+d'}$ times a field with $d'=0,1,2$ ordinary unit lattice differences, including allowed ghosts. Use only stencils inside the strip with the stated ghosts, never a difference across the other edge. Use $Lr\le\min(N,M)$ for $C_r$ and $r\le\min(N,M)$ for $G_r$, omitting absent lengths. On a P cylinder also impose $r\le N/(1+\log^+(M/N))$ for $G_r$. We use $G_r$ on a torus only in AA. In these ranges the indicated slot covariances have Gram bounds independent of $r,L,N,M$. A Gram bound means a representation by inner products of two families of vectors of bounded norms. Any Wick Pfaffian is then bounded by a constant to the number of slots by the Gram determinant inequality applied to its square.

Here are details. For the strip the normalized plus eigenvectors are multiples of $\sin(lj)$ with $\sin((M+1)l)=B\sin(Ml)$, $0<l<\pi$. Rank-one monotonicity between $B=0,1$ puts mode $s$ between $(s-1/2)\pi/(M+1/2)$ and $s\pi/(M+1)$ for $1\le s\le M$. Normalizing costs at most $C/\sqrt M$ by summing the sine squares (equivalently use the Riemann sum at bounded $M\min(l,\pi-l)$ and the geometric series elsewhere). The minus eigenvectors are reflected. A difference costs $C(|k|+l)$, including at the allowed ghost. On the paired eigenspace $PA$ has norm $\sqrt{PD}$ and commutes with $D$. Split the absolute multiplier between the two slots and put its phase or partial isometry on one side. The squared vector norm is bounded by
$$
 C r^{1+2d'}\sum_{k,l}\frac1{NM}
 \frac{(|k|+l)^{2d'}}{|k|+l}
 (1+r(|k|+l))^{-2q}.
 \tag{7}
$$
Use integrals for infinite coordinates, absolute frequencies for periodic ones. Indeed $|F_r|\le C(1+r\sqrt D)^{-2q}$ and the same bound holds for the difference in (6). On a strip with P and $N\ll M$, the line $k=0$ would give an extra $(r/N)\log(M/N)$ for $G_r$. We specify precisely how to avoid an aspect-dependent smallness assumption. For **shells** use additionally $|F_r-F_{Lr}|\le C\min(1,(Lr)^2D)$, and take $Lr\le N,M$. Under this last restriction dyadic summation gives a uniform bound even on the zero line since below $1/N$ its contribution for $d'=0$ is at most $C(r/N)(Lr/N)^2$. With an infinite first coordinate there is no isolated zero line. On square tori with a periodic zero mode the high multiplier is zero there and the remaining frequencies obey the same count. For the **terminal** $G_r$ use $r\le c N/(1+\log^+(M/N))$ as well as $r\le\min(N,M)$, giving a uniform bound. In (7) the other modes are bounded by comparison with polar integration, since above $1/N$ and $1/M$ the normalized count in a ball of radius $s$ is $O(s^2)$, and the strip has a gap of order $1/M$. For AA there is a gap in both coordinates. These are the ranges intended in the Gram assertion. They leave a terminal scale proportional to $a^{-1}$ for every fixed shape.


## 4. A local integration estimate

We detail the norms and bounds because convergence of individual sector correlations would not bound errors in the sector weights.

An atom is a coefficient times an ordered product of an even number $n$ of slots as in §3, at specified offsets from a center. Use an integer radius $R\ge1$ covering the center and all stencils in the sup metric. Store offsets in a lift, using flat transport for fields. We may always take the smallest such radius, or retain a larger radius when recording a connected expansion. At scale $r$ the slots **include** the factors $r^{1/2+d'}$. Use the absolute sum of coefficients with weight
$$
                         h^n e^{\alpha R/r}.                       \tag{8}
$$
Here $h$ is a sufficiently large fixed constant and $\alpha>0$ a sufficiently small fixed constant. For backgrounds take the supremum of this sum over centers in any square of side $r$ in lattice sites. In the translation-invariant plane this is $r^2$ times the sum per center. For an edge list on the infinite strip also multiply by $e^{\alpha d(z)/r}$, where $d(z)$ is distance of the center to the nearer ghost row. For a marked list take the total sum, centering at a designated mark. Scalars are output separately with the same rules and $n=0$. One can use lists indexed by discrete labels with identical entries collected, hence complete weighted $\ell^1$ spaces (uniform local sums for backgrounds). We only need upper bounds on representations. All regroupings below are identities of polynomials after summing centers. Differences of lists are taken using the same conventions.

A step acts by
$$
                     U\mapsto\log {\bf E}_{C_r}\exp U(\phi+\chi),
 \tag{9}
$$
where the average acts on $\chi$. Remove scalars. Reexpress slots at scale $Lr$ and then use the exact rearrangements in §5 where specified. In finite volume (9) is a Taylor series at zero. Its bounds give equality of the exponentials by analyticity, independently of the volume. On infinite lattices use the connected coefficients per center. Here are the estimates we need.

1. Without rearrangement the map, including its scalar output, is analytic in a ball of fixed positive radius, with bounded first derivative and nonlinear part $O_L(\|U\|^2)$. The same holds with an edge input distinguished, in the edge norm for terms containing it. For a fixed number of labeled marks use a square-zero variable for each. Derivatives with any fixed set of labels are bounded multilinear maps with total-sum output. Normalizing each mark by an additional $L$ per step is allowed. The background ball is independent of the number of labels.
2. In a comparison with a quotient of period $N$, project a list by taking one copy per center in a period, with every offset transported, including long offsets. Provided $Lr$ is a small fraction of the period, the difference between stepping projected data and projecting the step is bounded by the same estimates times $C e^{-cN/(Lr)}$. This includes scalar densities. With multiple periods use the shortest. For marked comparisons, seeing a wall or connecting marks separated by distance $D_*$ gives the corresponding factor $C e^{-cD_* /(Lr)}$. A plane-to-strip background discrepancy at a wall is bounded in the edge norm. These statements apply to the raw step and to the local reorganizations as described in §5.
3. Terminal integration with no outgoing fields on a volume covered by $K$ scale squares has analytic logarithm and marked derivatives for background norm small enough in terms of $K$ and the Gram bound. No range bound is needed here.

**Proof of the bounds.** For $p$ input monomials the logarithm takes the connected Wick average divided by $p!$ in the ordered expansion. Multiply cross covariances by variables $s_{ij}$, leaving diagonal blocks unchanged. It is the sum over labeled trees of the derivatives once per tree edge, integrated over independent uniform $[0,1]$ edge weights, with $s_{ij}$ the minimum on the tree path. To see this, first do the same sum over forests with disconnected entries zero. For a monomial in the $s_{ij}$ use a multigraph with one edge per power. Process independent uniform edge weights in decreasing order, keeping edges joining different components. Given the kept edges and their weights, each remaining edge must have weight below the minimum on its path. Integrating gives exactly the forest formula at all ones, derivatives choosing copies. Factorization over components and the exponential formula give the tree assertion. The interpolation matrix with unit diagonal is positive semidefinite, being the integral of the connectivity matrices at thresholds. Thus interpolation preserves the Gram bound by tensoring with unit vectors.

Each tree edge chooses and contracts one slot at each endpoint. Remaining integrated slots form one Pfaffian, after choosing which slots are external. At a vertex of degree $b_i$ the choices of incident slots are at most $n_i^{b_i}$. Each surviving slot costs at most $h/\sqrt L$ and each integrated slot costs a fixed constant $C$ including the tree factors. Choose $L$ large and $h$ large so that $(C+h/\sqrt L)/h<1/2$. The spare geometric factor absorbs $n_i^{b_i}$ at cost $C^{b_i}b_i!$. The sum of $\prod b_i!$ over trees divided by $p!$ is at most exponential because for $p\ge2$ the Prüfer count gives $(p-2)!\sum_{\sum b_i=2p-2,\ b_i\ge1}\prod b_i$ before division, and the sum is bounded using the generating series $z/(1-z)^2$ at $1/2$.

Root at one input center, at the designated mark if present. Root a tree once, without summing over possible lifts. A child with radius $R_i$ has center within $R_i+CLr$ of the selected **parent slot**, up to a bounded stencil enlargement. Summing by shells of $R_i/r$ costs at most $C_L$ times the child's norm using a fraction of its exponential, since the number of scale squares is $O((1+L+R_i/r)^2)$. This costs no power of the parent radius per child. A marked child uses its total norm. The root sum on an output square costs at most $C L^2$ times the input bound. The output radius, and also displacement to any vertex, are bounded by
$$
                       C_0\sum_i R_i+C_0 p Lr .                   \tag{10}
$$
Use tree lifts, or fixed representatives of relative displacements when they are shorter. Constants in (10) are absolute for fixed stencil conventions. An edge weight at the root is paid by the marked edge vertex's depth and (10). By increasing $L$ the output exponentials consume less than half the input radius exponentials, and a factor constant to the power $p$. This proves absolute convergence with a geometric majorant. For finitely many marks the extra choices are polynomial in $p$ for fixed label set. One can also apply Cauchy estimates in separate small disks at backgrounds strictly inside the ball. The terminal assertion follows by the identical argument with total norm at most $K$ times the local norm and no surviving fields.

For the comparison statement, root the expansion in a common chart. If (10), enlarged to include one more covariance range and all stencils, is less than a small fraction of the period, each nonzero tree lifts uniquely relative to its root. Every remaining Pfaffian entry then agrees in that lift. Transport signs cancel on even input monomials and give just transport on the output. For the complementary terms bound each expansion separately. Reserve a further small fraction of the input exponentials and pay $e^{c p}$ from the geometric majorant to extract the asserted exponential by (10). The same argument applies to reaching a wall or another mark. In a strip, if a deep root differs from the plane, (10) must reach its depth up to a fixed factor. This pays the edge exponential directly by taking $L$ large. These arguments also work for terms with both a marked distance and a localized edge input by splitting the available exponentials. This proves the bounds.

### Microscopic preparation

For clarity we justify the initial data needed by (9). Near the unperturbed values, take the Gaussian (3) at $(t,u)$ and multiply the integrand by the changes of weight from §2. For a function $f$ of edge occupations on a set $S$, multilinearly expand it on $\{0,1\}^S$ and substitute for $n_e$ the corresponding reference edge bilinear **including its weight**. Indeed multiplying $1+t_e E_e^{\rm Gr}$ by $t_e E_e^{\rm Gr}$ selects precisely its occupied term. This rule is multiplicative on disjoint edge supports. For overlapping insertions first compute the common occupation function as in §2, with all toggles combined.

Here are explicit convergence details. Expand each interaction exponential as $\cosh(\beta\lambda V)(1+\tanh(\beta\lambda V)\sigma_X)$ and include one optional change $(x_e/t_e)^{n_e}-1$ per edge, where $x_e$ is the actual graph weight. Use the actual $x_e$ also in F toggle factors. All elementary supports are bounded, of bounded overlap, and the sum of absolute coefficients after substitution for a collection of $p$ choices is at most $(C_h\epsilon)^p$, where $\epsilon$ bounds the small coupling, weight changes and source sizes. This follows by expanding the multilinear interpolation on at most $Cp$ bits (cost at most $3^{Cp}$), with actual weights bounded away from zero. Disjoint connected components of the overlap graph multiply. Thus the correction is a gas of connected sets of choices, incompatible when touching or overlapping. Its logarithm has an absolutely convergent connected expansion. To see convergence, the number of size $p$ sets meeting a fixed elementary support is at most $C^p$ by a depth-first walk of a spanning tree. The absolute alternating sum over connected incompatibility graphs is bounded by the tree count by grouping graphs by their greedy spanning tree in a fixed edge ordering (optional edges cancel). For a rooted polymer of size $p$, the sum of absolute child weights times $e^{\mathrm{size}}$ is $\le p\sum_{s\ge1}(C_h'\epsilon)^s e^s\le p$. Then exponentiating unordered children and inducting on depth proves the rooted bound. Radius is at most a constant times total size, so the same holds with a reserved exponential. Include the elementary scalar prefactors separately. This proves locality, including exponential tails for winding or missing supports, by the same lifting argument. Fields at the cut are always transported in a common local lift.

Make a constant rescaling of the vertical variables by $z^{-1/2}$, $z$ near one, with its Berezin Jacobian, and complete the horizontal square at the reference weights, using the rescaled vertical variable in the shift. The remaining change of the reference vertical quadratic is $(z^{-1}-1)A$. Integrate the massive pair. Its covariance and the shift have absolutely exponential horizontal kernels by the geometric series for $(1+tT_1)^{-1}$. For the shift use the sum of the slot displacements to bound the radius, paying a fixed constant per slot in the preceding estimate. For the massive integral use the tree proof above at unit scale, with an exponentially decaying bound per tree edge in place of finite range. The Gram bound follows for instance by factoring an absolutely summable convolution against delta vectors. For comparison of non-tree entries use their periodized geometric series. When all offsets are short the difference is exponentially small in the period. Expanding one difference at a time by Pfaffian multilinearity costs at most a quadratic factor in the number of slots, with minors bounded by Gram. The input field weight can be taken arbitrarily large by first decreasing $\epsilon$, and the final $\alpha$ sufficiently small. This proves the asserted estimates at scale one, for background, edge differences, marked derivatives and scalars. At zero perturbation and matched parameters there is no background correction. In particular any background discrepancy just estimated carries the smallness of the parameter changes. One-mark terms need only be bounded. Their discrepancies and connected multi-mark terms have the distance exponentials.

For homogeneous changes at $\lambda=0$ the complete quadratic after the massive integral is exactly $z^{-1} A(x,y)$, by taking the Schur complement with the actual weights, where (4) uses $x,y$ instead of $t,u$. The scalar from this operation is independent of the remaining fields. This observation will supply the linearization, without an estimate of its sign by inequalities.

## 5. Rearrangements and linear estimates

We specify how lists are used so that neither a field-strength renormalization nor a boundary term of scale dimension zero is omitted.

### Plane

Use translation invariant backgrounds, symmetrized under the reflections in §3. Work with three local quadratic coordinates. In unscaled variables their operators (in the convention $\phi^T A\phi/2$) are
$$
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 \begin{pmatrix}\partial_1&0\\0&-\partial_1\end{pmatrix},\qquad
 \begin{pmatrix}0&\partial_2\\\partial_2&0\end{pmatrix},
 \qquad \partial_i=(T_i-T_i^{-1})/2 .
 \tag{11}
$$
At scale $r$ their coefficients are respectively mass times $r$, and the two ordinary kinetic coefficients. Indeed normalization of the slots and the per-square factor $r^2$ give exactly these coordinates. Their norm can be taken as the ordinary sum of absolute values, equivalent with fixed constants to (8) on the chosen representatives. The antisymmetric constant and symmetric first derivatives of a skew Fourier kernel invariant under the two reflections have exactly this form because horizontal reflection makes diagonal entries odd in $k$ and cross entries even, vertical reflection interchanges the diagonals with a minus and reverses $l$.

Use a remainder list with at least two total differences for two slots, at least one for four slots, and no restriction from six up. To put a raw list in this form use the following exact rules.

* Translate the first undifferentiated site of a quadratic to the center in the translation sum, swapping slots with sign if needed. For zero differences expand the other field at that site to first order using (11). The error is a sum of second differences with total coefficients $\le C(1+R)^2$. Indeed telescope along a shortest coordinate path, then telescope each first difference back to the initial central difference (forward minus central is half a second difference). With one difference do only the second telescope, costing $C(1+R)$. Collect the local terms after skew symmetrization. Equivalently, for a skew quadratic kernel use its value and first jet at momentum zero. All path choices may be averaged over the reflections.
* For four plain slots replace all fields by their values at the center and telescope the product one field at a time. The constant product vanishes with only two generators there. The result has one difference with coefficient sum $\le C(1+R)$.
* Leave the other remainder monomials unchanged. Use the representatives (11) as such on the next step. At the initial homogeneous Gaussian preparation one may collect quadratic kernels before these rules. In particular use the exact Schur formula for the part independent of $\lambda$. Its geometric horizontal series obeys the same estimates, also on projecting to a periodic lattice. Equivalently subtract the preparation at $\lambda=0$ and add back its explicit expression.

All output radii are $\le C(1+R)$ before any tightening. At the initial scale decrease the reserved exponential if needed. In a step the costs in normalized slots per extra difference are $(1+R)/(Lr)$, with $R$ now the raw output radius. By (10) polynomial factors of bounded order are absorbed in the spare exponentials and constants to the power $p$. Thus the analytic estimates survive the rearrangement. This produces a map on a direct sum of coordinate and list spaces even if a remainder has more than one representation. Only the specified rules are used to iterate.

At zero background the derivative is a **single** Wick average. On the three coordinates it acts by $\operatorname{diag}(L,1,1)$ modulo scalars. On the remainder the projection back to the remainder has norm $\le C/L$ with $C$ independent of large $L$. To check this, a linear term with $k$ surviving slots and $d$ surviving total differences after rearrangement costs $L^{2-k/2-d}$ times a bounded factor. The $L^2$ counts input centers, and new differences cost $(1+R/r)/L$ each since a single input has no tree displacements. The radius factors are absorbed by (8). The permitted remainder orders all have $k/2+d\ge3$. Summing slot choices preserves the power. To see this, factor out at most three powers of $L$ from the slot and difference factors, then bound the remaining binomial sum by a constant using $(C/h+L^{-1/2})^n$ (or evaluate the remaining nonpositive powers at a fixed sufficiently large $L_0$). The projection to the local coordinates is bounded by $C_L$. Choose $L$ to make the contraction $\rho<1/4$.

### One mark

Keep the center of a one-mark list fixed at its marked site. Multiply by $L$ per step in addition to changing slot normalization. For a quadratic without differences telescope just the constant term at this center. The distinguished term is $r\,\phi_+\phi_-$, denoted $E_r$, and all other nonconstant terms have $k/2+d\ge2$. Scalars are removed. The linear map in the splitting (distinguished, remainder) has blocks
$$
                         \begin{pmatrix}1&B_j\\0&D_j\end{pmatrix},
              \qquad \|B_j\|\le C_L,\quad\|D_j\|\le\rho .
 \tag{12}
$$
The same proof uses $L$ in place of $L^2$. The coefficient of a homogeneous infinitesimal coupling to bond products can also be read by summing the unscaled insertions over bonds. At the Gaussian starting point the limiting one-mark coefficient for a derivative in direction $i$ is
$$
                  b_i^0=\partial_{K_i}\big(y-(1-x)/(1+x)\big).
 \tag{13}
$$
Indeed at matched parameters the source derivative after the massive integration is just a scalar and a quadratic, obtained by differentiating the Schur complement even for inhomogeneous weights. It has no higher monomials. Taking its constant-field coefficient is the zero-momentum evaluation after summing translates. Further single Wick averages change only its scalar. One may use this explicit representation for the zero-perturbation derivative and use differences of preparations for the correction, just as for the background. The values in (13) are both positive for F and both negative for D.

### Strip

Run the background first on the horizontally infinite strip. Project a plane atom to centers whose distance to the ghost rows exceeds $K_0(R+1)$, for a sufficiently large fixed $K_0$, retaining all its fields. Call this operation $\Pi$. At any scale represent the strip background by $\Pi$ of the canonical plane list plus an edge list. Discarding terms of the initial preparation by this cutoff or changing the initial representation near a wall costs $O(\epsilon)$ in the edge norm by exponential locality.

Here is more detail on the comparison with $\Pi$. First compare the raw strip step on projected inputs with the raw plane step cut off by its output radius. Every mismatch is within (10) times a fixed constant of a wall, including the missing input centers. When comparing raw outputs, retain only terms with valid stencils on the strip side. Compute the terms missing from a restricted plane sum on the plane side before performing any subtraction. Thus §4 applies. Next compare cutting off before and after the plane rearrangement. For each raw term with its translates, perform the path identities at the retained deep centers, choosing $K_0$ large enough for all the stencils. A translation of the summation center by $O(R+1)$ changes its indicator only within $C(K_0)(R+1)$ of the wall. Replacing each resulting indicator by the prescribed cutoff for its output has the same property. Local terms may now be summed, including cancellations by skew symmetry, with the common unit cutoff. The discarded differences of indicators multiply only valid stencils on the side where that indicator is one. This bounds the defect in the edge norm by $C_L$ times the plane norm, using (10) and (8). The identical argument handles the initial rearrangement. No plane equivalence modulo translation has been applied indiscriminately at a wall.

On the edge remainder itself, after the raw step, a quadratic with no differences is always writable with one difference. For equal species subtract equality at one site and telescope between the sites. For opposite species telescope the plus field from ghost 0 if the nearer end is below and the minus field from ghost $M+1$ otherwise. This costs $\le C(1+d(z)+R)$, with radius of the same order, and uses only allowed stencils. Leave every other term as it is. Hence the derivative on the edge list at zero has norm $\le C/L$. Indeed the count of input squares in one output square with weight $e^{-\alpha d/(2r)}$ is $O(L)$ by summing the geometric series in perpendicular depth, and $k/2+d_{\rm diff}\ge2$ after this rule. The remaining depth and radius exponentials pay for the possible path. These estimates also cover strips thinner than an output square. The nonlinear estimates follow by (10) as before. Taking $L$ large once and for all, for edge norm $q_j$ and plane list $U_j$ we obtain
$$
 q_{j+1}\le \rho q_j+C_L\|U_j\|+
                   C_L(\|U_j\|+q_j)q_j .                       \tag{14}
$$
The norm of an edge list dominates its ordinary background norm. The argument does not impose a spin-flip symmetry on a boundary with prescribed spins.

## 6. Choosing the bulk parameters

Here and in what follows one may shrink all fixed small balls finitely many times. The plane recurrence is
$$
 h_{j+1}=D h_j+B_j w_j+f_j(h_j,w_j),\quad
 w_{j+1}=D_j w_j+g_j(h_j,w_j),\quad D=\operatorname{diag}(L,1,1).
 \tag{15}
$$
$h_j$ denotes the three coordinates, $w_j$ the remainder, $\|D_j\|\le\rho,\ \|B_j\|\le C_L$. The analytic remainders vanish to second order uniformly, by §§4–5. Fix $\rho<\gamma_0<\gamma<1$. For given small $w_0$ there is a unique small trajectory in norm $\sup_j \gamma_0^{-j}(|h_j|+\|w_j\|)$, with initial $h_0=\psi_t(w_0)$.

Indeed for prescribed forcing solve the second equation forward, then the first by
$$
              h_j=-\sum_{i\ge j}D^{j-1-i}(B_i w_i+f_i).
$$
These are bounded linear solution operators in that norm by geometric summation. Inserting the nonlinear terms is a contraction on a ball of radius $C\|w_0\|$. This proves analyticity in $w_0$, uniform quadratic Taylor bounds and continuity in $t$ of the initial graph. For the latter, finite-scale coefficients depend continuously on $t$ by the finite polynomials and the convergent expansions. Iterate the contraction from zero, using dominated convergence at each fixed index in the displayed sums and uniform convergence of the iterations. Use the same labels and paths for all $t$. The derivative of $\psi$ vanishes on quadratic remainders because a single Wick average there leaves only the same differentiated quadratic and a scalar.

Let $p=(\beta,t,z)$ vary about $p_0=(\beta_0,t_0,1)$, where $\sinh(2\beta_0 J_1)\sinh(2\beta_0 J_2)=1$ and $t_0=\tanh(\beta_0 J_1)=e^{-2\beta_0 J_2}$. The initial mismatch $h_0-\psi_t(w_0)$ is
$$
 \left( \frac{y-(1-x)/(1+x)}z,\ 
        \frac{2x}{z(1+x)^2}-v_1,\ \frac yz-v_2\right)
          +O(|p-p_0|^2+|\lambda|).
 \tag{16}
$$
This follows from the Schur identity and the quadratic-remainder observation. Its leading Jacobian is nonsingular. The first component has nonzero temperature derivative by (13) and no $t,z$ derivatives at the base point. The other two resolve $t,z$ because $v_1/v_2=2t/(1-t^2)$ is strictly increasing. Subtract the mismatch times the inverse base Jacobian from $p$. By (16) this continuous map takes the closed ball $|p-p_0|\le C|\lambda|$ into itself for a sufficiently large fixed $C$ and small coupling. Brouwer gives a zero. Hence for each realization
$$
                  \|U_j\|\le C|\lambda|\gamma_0^j,\qquad
                  q_j\le C|\lambda|\gamma^j .                     \tag{17}
$$
The second estimate follows from (14) by induction. We identify the tunings below. No assumption of parameter analyticity in a changing covariance is needed.

The one-mark derivative on this trajectory differs from (12) by $O_L(|\lambda|\gamma_0^j)$ in operator norm. Products of the unperturbed triangular matrices are uniformly bounded by the geometric series, and so are the perturbed products by expanding in the summable differences. The remainder tends to zero summably by forward iteration, and the distinguished coordinate has summable increments. Thus the scaled nonconstant plane mark at scale $r$ is
$$
                         b_i E_r+o(1)                             \tag{18}
$$
in marked norm, with $b_i\to b_i^0$ of (13) at $p_0$. For this continuity use the same geometric bounds and initial continuity. An arbitrary bounded lattice shift of the marked site makes no difference by the one-difference estimate.

## 7. Bulk test by a uniform temperature displacement

We give the test for each realization. It avoids having to identify two possibly different massless branches by formal perturbation theory. Keep the reference $t,z$ fixed at the chosen values, denote the chosen inverse temperature by $\beta_c$, and let $s$ be an additive change of $\beta$ in the **whole physical exponent**. Put $r_j=L^j$. Write $U_j(s)$ for the plane nonconstant list, and $U_j^{\rm f}(s)$ for the same iteration starting with only the added free mass $\mu J$ in (11), $\mu=\xi s$, for a real $\xi$ chosen below. In particular the latter has zero background at $s=0$. In scalar outputs count per site, including preparation, but leave out the reference Gaussian common to both.

### 7.1. Comparison through the scale $r|s|=O(1)$

There is a fixed $\eta>0$ such that the two lists are small and analytic on $|s|\le\eta/r_j$ and
$$
          \sup_{|s|\le\eta/r_j}
                \|U_j(s)-U_j^{\rm f}(s)\|\longrightarrow0.         \tag{19}
$$
Here are details of the uniformity in this claim. In the rescaled variable $\tau=r_j s$, the derivative at zero is propagated by the derivative of (15) divided by $L$. The mass coordinate is invariant at zero background. All other coordinates have geometrically contracting products after this division. More explicitly, in mass versus other coordinates the constant-background-zero step before division is upper triangular with diagonal $L$ and a block with uniformly bounded products (two identities over a contracting block). The perturbations are summable by (17). The argument of (18) therefore gives convergence to $\xi$ in the mass coordinate and zero elsewhere. At the base point $\xi=\partial_\beta(y-(1-x)/(1+x))\ne0$ since the preparation derivative is purely quadratic. The same summation shows continuity there, so $\xi$ stays bounded away from zero.

For the higher terms use absolutely summed Taylor coefficient norms on the $\tau$-disk of radius $\eta$, i.e. sum the norms times $\eta^n$. For series starting at order two, composition with $\tau/L$ costs $L^{-2}$ per step. Products of $k$ consecutive linearized steps before division are bounded by $C_L L^k$, also at the decaying background, by the preceding triangular estimate. Hence the forward solution with forcing on the higher series has norm bounded by $C_L\sum_{k\ge0} L^{-k}$ times the sup forcing, including the initial series. The bounded linear coefficients and analytic majorants of §4 imply higher series of size $O_L(\eta^2)$ since the initial tail is of this size, and at each step the nonlinear forcing is bounded by $C_L(C\eta+\|\mathrm{tail}\|)^2$. Induction with the forward bound proves the assertion for small $\eta$. For the difference of tails use the zero-background linear products. The forcing difference is bounded by a term tending to zero (differences of constant and linear terms, including the linearization change) plus $C_L\eta$ times the tail difference, by the same absolutely convergent majorants. Take a limsup in the summable forward bound and decrease $\eta$ to absorb the last term. This proves (19).

Let $d_j(s)$ be the difference of the two scalar outputs of step $j$ per site. Then $\sup_{|s|\le\eta/r_j}|d_j(s)|=o(r_j^{-2})$ by (19), the scalar estimate in §4 and translation invariance. An initial scalar difference is an ordinary analytic function of $s$. In particular for $r_j|s|\le\eta/2$,
$$
       |d_j(s)-d_j(0)-s d_j'(0)|\le o_j(1)|s|^2                   \tag{20}
$$
by Cauchy's estimate with bounded $o_j(1)$ tending to zero.

### 7.2. Terminal integration for the pressure

For $s\ne0$ real small, stop before step $j$ with $r=r_j$ the largest power satisfying $r|s|\le\eta/2$. Then $\eta/(2L)<r|s|\le\eta/2$. Take square tori of side $n\to\infty$ first, for this fixed $s,r$. For each of the four signs, the effective list equals the projection of the plane one plus a term tending to zero exponentially in $n/r$ in local norm. Indeed for the fixed finite number of steps use §4 inductively, retaining the difference from the projected canonical list as an ordinary unlocalized list. Translation identities remain exact on projecting with flat transport. The same comparison holds for scalar densities. The zero mode in PP is not used in high integrations. All these statements hold on a small complex disk about this $s$.

We recall the finite Gaussian algebra involved here. For a skew quadratic $B$ of sufficiently small norm, integrating $\exp((\phi+\chi)^T B(\phi+\chi)/2)$ in $\chi$ with covariance $C$ produces scalar $\det(1-CB)^{1/2}$ (branch one at zero) times the exponential with quadratic $B(1-CB)^{-1}$ in $\phi$. For invertible $C$ the new integration block is $-C^{-1}+B$. Dividing its Pfaffian by the original one gives the scalar, and subtracting its Schur correction gives $B+B(1-CB)^{-1}CB$. The normalized covariance with the added quadratic is $(1-CB)^{-1}C$. Polynomial continuity near zero and then the rational identities extend the rules to singular $C$ wherever the normalization is nonzero, with the scalar sign fixed by continuation along the expansion. Thus for the pure free-mass list the projected quadratic kernel at this point is exactly
$$
 Q=\mu J(1-C_{<r}\mu J)^{-1}.
$$
This follows by Gaussian completion, or by the geometric series for a two-external-leg chain. In Fourier space $C_{<r}=O(r)$ by (6) and the bound $|1-F_r|\le C\min(1,r^2D)$, so the inverse series converges for small $\eta$. The equality for the infinite-plane lists follows also by taking the large-torus limit at fixed $r$ in the absolutely converging expansion. Indeed the slot kernels are absolutely summable, and equality of quadratic forms identifies their skew symbols at every frequency by continuity. Their periodization consequently gives the exact symbol on every torus.

Absorb $Q$ into the remaining free integral. Relative to the **full** Gaussian integral with mass $\mu J$, the only effects left are the high scalar differences and the residual list of (19), including the vanishing finite-volume discrepancies. The normalized covariance for that residual is
$$
 (1-G_r Q)^{-1}G_r
            =(1-C_{<r}\mu J)\,[-(A+\mu J)^{-1}] F_r .            \tag{21}
$$
To verify the scalar bookkeeping, the free high scalar is the logarithm of the Gaussian factor from integrating the mass with $C_{<r}$. Its per-site limit is the plane free high scalar by the fixed-step comparison. One may subtract that exact finite scalar and use the exact $Q$ in the finite ratio. Formula (21) follows by multiplying on the right inside $1-G_r Q$ by $1-C_{<r}\mu J$. At the zero mode use the unnormalized Gaussian integral. Specifically, leave those two variables untouched in high integration, then integrate with the mass. Equivalently regularize the reference zero block by $\epsilon J$, keeping $C_{<r}=0$ there, and take $\epsilon\to0$ in the polynomial identity. The right hand side is regular. This explains why division by a massless PP partition function is unnecessary.

We detail the bounds ensuring convergence here even though the terminal torus can have arbitrarily many scale squares. In a sufficiently small relative complex neighborhood of the real $s$ above, for $p=(k,l)$ in the Brillouin zone,
$$
 |\det(A+\mu J)|\ge c(|p|^2+|\mu|^2).
$$
For real $\mu$ the determinant is $d^2+|-b+u e^{il}+\mu|^2$, with linear imaginary part $u l$ and real part $\mu+O(|p|^2)$ at zero. Away from zero use (5), then decrease the complex neighborhood by continuity with the same quadratic bound. For derivatives of order $m\le 6$ the inverse is bounded by $C_m(|p|+|\mu|)^{-1-m}$ by differentiating the inverse. Consequently (21) between normalized slots has a Gram bound and a position-space bound
$$
                     C_\eta (1+\operatorname{dist}/r)^{-5}.      \tag{22}
$$
For explicit details, on $|p|\ge1/r$ the derivatives of order $m\le6$ of $F_r$ are bounded by $C_m r^m(1+r|p|)^{-2q}$ using the sine quotient, $\theta\asymp |p|$ and $|\partial^a\theta|\le C_a |p|^{1-a}$ there. On $|p|\le1/r$ they are $O_m(r^m)$ by the even analytic sine quotient in $r^2D$ on bounded sets (or rescale $p$ by $1/r$). Likewise $C_{<r}$ has derivatives $O_m(r^{1+m})$ by the removable quotient at zero and the inverse bound elsewhere. Including the difference multipliers on two normalized slots of orders at most two, the symbol and its order-$m$ derivatives are bounded by $C_\eta r^{2+m}(1+r|p|)^{-2q+4}$. Integration and five integrations by parts give (22) in the plane. Periodize the summable bound on large tori. Splitting the undifferentiated matrix multiplier as in (7) gives the Gram estimate, using the same bound with matching slot orders on both sides.

The tree proof of §4 now works for the final vacuum logarithm per site with input norm small enough. In particular the Gram constant used for the binomial estimates can be independent of small $\eta$ since on real frequencies the unnormalized multiplier is bounded by $C F_r/(|p|+|\mu|)$, and the two-dimensional integral, or the sums for $n\gg r/\eta$, give the uniform version of (7). Choose $h$ to cover this bound from the start. The tree edge summation uses (22), with constants allowed to depend on $\eta$. Indeed summing a child center over scale squares at distance $br$ from a fixed parent slot costs a summable $\sum_b C(1+b)(1+(b-R_i/r-2)_+)^{-5}$, at most polynomial in $1+R_i/r$. There is no outgoing radius to pay. Thus the log correction per site is bounded by $C_\eta r^{-2}$ and is analytic. By (19) its required smallness holds for all sufficiently small nonzero $s$. The per-site limit is sector independent by dominated convergence. First truncate vertex count, radii and tree lengths, then every fixed cluster has its common plane limit. This argument also proves locally uniform convergence on a smaller disk. The free Gaussian log absolute value per site itself converges by Fourier integration because the determinant is nonzero there and a local real-analytic log branch can be used.

To pass to the physical pressure, the maximum absolute value of the four signed polynomials including prefactors is comparable by fixed constants to the maximum of the four spin partition sums, by §2. For real parameters each spin sum differs from the periodic one by at most a factor $e^{O(n)}$ in either direction, by locality along cuts. Thus the physical pressure equals the common limit just found. It is real analytic at every sufficiently close nonzero displacement, since the limiting correction is analytic there and real parts on the real axis suffice. At zero the pressure is continuous by the uniform Lipschitz bound on spin log partition functions per site (which also gives existence there from the punctured interval).

### 7.3. Singularity

The free log pressure per site, up to constants independent of $s$, is $\frac12\int\log\det(A+\mu J)\,dk\,dl/(2\pi)^2$. Its expansion at zero has the form
$$
                 C_0+C_1s+\frac{\xi^2}{4\pi v_1 v_2}
                                s^2\log(1/|s|)+O(s^2).           \tag{23}
$$
Indeed the determinant at zero mass is $v_1^2 k^2+v_2^2 l^2+O(|p|^4)$ near zero and the linear mass term is $O(\mu |p|^2)$. In the logarithm the latter contributes its linearization plus $O(\mu^2)$ after integration, since changing its denominator by $\mu^2$ costs $O(|\mu|^3\log(1/|\mu|))$. For the mass square the error of using the quadratic denominator in the log ratio is integrably $O(\mu^2)$, and polar integration gives (23).

The high scalar differences through the stopping scale contribute constant and linear terms plus $o(s^2\log(1/|s|))$ by (20) and Cesàro averaging. Extending their constant and linear sums to infinity costs $O(r^{-2}+|s|/r)=O(s^2)$ by Cauchy's estimate. The terminal correction is $O_\eta(s^2)$. Thus (23) holds for the physical pressure with possibly different constant and linear terms and remainder $o(s^2\log(1/|s|))$. This proves a singularity of the bulk pressure, without asserting a differentiated asymptotic for the remainder.

All radii used for this punctured neighborhood can be made uniform at small coupling because (17), the product and Taylor bounds in (19), convergence there by a geometric convolution with uniformly decaying forcing, and the lower bound on $|\xi|$ are uniform. For example, in (19) the linear error is bounded by a constant times $\delta^j$ for some $\delta<1$ by (17) and the triangular bounds. On the higher series choose $\delta<\delta'<1$ also with $L\delta'>1$. The forward bound in norm $\sup_j(\delta')^{-j}\|\cdot\|$ now uses $\sum_{k\ge0}(L\delta')^{-k}$, so the same absorption gives a uniform geometric error. The two tunings from (16) differ by $O(|\lambda|)$ and both describe the same spin pressure. Analyticity off the chosen center and (23) force their equality. This also proves local uniqueness in the sense stated in §1.

## 8. Projection, marks and sector normalization

Return to the critical branch. Use a finite cylinder of either sign or an AA square torus. For a torus omit the strip step. Write $P_N$ for horizontal projection of the strip, or double projection of the plane for a torus. The approximation at scale $j$ is $P_N$ of the canonical infinite-strip background (including its edge), or of the plane background. It is **the same list for both signs**, interpreted with their respective transport. Define the exact list by adding an ordinary error list to it. At the next step take the raw map on their sum, subtract the projection of the raw infinite step, and keep this difference without localization. The projected raw and projected rearranged steps agree as polynomials, by the translation identities and horizontal transport. Scalar errors are recorded separately.

Let $e_j$ be the ordinary local norm of the error. The estimates give, as long as $r_{j+1}$ is a sufficiently small fraction of $N,M$,
$$
  e_{j+1}\le K e_j+C|\lambda|\gamma^j e^{-cN/r_{j+1}},\qquad
  e_0\le C|\lambda|e^{-cN}.
$$
For the background, including vacuum, use the bounds on preparations in §4 with (16). The $K$ need not be a contraction. At $j$ the iterated forcing divided by $|\lambda|\gamma^j$ is bounded by a constant times
$$
                    \sum_{h\ge0}(K/\gamma)^h e^{-c (N/r_j)L^h}
                        \le C' e^{-c' N/r_j}.                  \tag{24}
$$
The same estimate covers the initial term after changing constants. This closes the small-ball induction. Each scalar discrepancy per output square has the same bound with the appropriate index shift. Hence **total** scalar discrepancies up to a stopping scale $r_k\asymp a^{-1}$ tend to zero. Indeed sum
$$
 C|\lambda|\sum_{j< k}(1+N/r_{j+1})(1+M/r_{j+1})
                         \gamma^j e^{-c'N/r_{j+1}}
$$
and the analogous initial term. With $h=k-1-j$ this tends to zero by dominated convergence at fixed shape. The common projected scalars can have arbitrarily large sums. The reference Gaussian partition functions have not been divided out of the sector combination. The reference rescaling Jacobian and all elementary factors common to the two signs can be suppressed.

Now take square-zero commuting variables $s_i$ for the insertions. All logs and exponentials involving them are finite Taylor operations after the constant term has been dealt with. At scale $r_j$ the original source shifts are $r_j s_i$, so a set $S$ of labels is multiplied by $L^{|S|}$ on passing to the next scale. Keep nonconstant lists and scalar coefficients for every nonempty label set. For a singleton subtract the scalar accumulated by its **infinite-plane** one-mark iteration, with this same rescaling. This is common to both signs. For larger sets subtract nothing. Singletons may be centered at the corresponding primal endpoint or the nearby graph endpoint, consistently in the infinite and finite calculation. At a finite step it is convenient to represent a singleton by the transported plane canonical one plus the raw difference, exactly as for backgrounds. All multisource terms use a fixed first label as center.

For precision, on the strip the transported plane singleton means $P_N\Pi$ applied at the fixed anchor, with $\Pi$ the depth cutoff of §5. There is no need to evaluate a field missing from the strip. In computing the defect, first cut the raw plane output by its radius and compare with the raw finite output. Then telescope the retained terms at their anchor and change the indicators to the prescribed ones for the rearranged terms. As in §5 an indicator difference requires the mark's depth to be $\le C(K_0)(R+1)$ in terms of the pre-telescope radius. Hence it is paid by the reserved exponential of the **input** radii and tree lengths from (10). This compares lists by an explicit polynomial identity. It avoids claiming smallness of the discarded tail in the very same weighted norm as its input. In the terminal comparison the retained part of a remainder has norm at most the plane remainder norm. The distinguished unit-radius term is always retained for sufficiently fine mesh.

Let $\Delta$ be the minimum of periods, distances to walls and pairwise mark distances in lattice units, ignoring absent constraints. It is bounded below by a positive constant times $a^{-1}$. Stop at the largest power $r_k$ below a sufficiently small fixed fraction of $\Delta$, also imposing the terminal condition after (7). Thus $a r_k$ is bounded above and below by positive constants depending on the fixed geometry and configuration.

We claim that at this scale, in total marked norms and scalar absolute values,

* each nonconstant singleton is $b_i E_{r_k}$ at its marked location plus $o(1)$, and its scalar after the common subtraction is $o(1)$;
* all coefficients with at least two labels, including scalars, are $o(1)$.

Here is the error propagation in detail. Compare with the plane canonical singleton lists and zero for all the other retained entries. In a single step their defect is bounded by
$$
                       C\epsilon_j e^{-c\Delta/r_{j+1}},
             \qquad \sup_j\epsilon_j<\infty,\quad\epsilon_j\to0 . \tag{25}
$$
Indeed any term containing a background has the small factor (17) or (24). The missing plane terms near the wall, the edge list and the winding discrepancy force the distance factor by §4, splitting the edge exponential when needed. For several distinct marks the tree must connect them. With no background, terms containing any of the remainders of (18) have their vanishing factor as well as the distance bound. With only point-supported $E_{r_j}$ terms the singleton raw map and scalar agree exactly with the plane ones and no two marks connect, because $CLr_j$ is shorter than the designated distances. Choose the stopping fraction with this strict margin. This last observation is essential since the distance exponential alone at the last step would not tend to zero. The preparation defect is exponentially small in $\Delta$ by §4. Any common scalar subtraction passes linearly through the next log since a constant factors out of the exponential.

For fixed $m$ the marked map on a bounded set is Lipschitz with a fixed constant $K_m$, by the multilinear bounds, including the label rescalings. Iterate (25) as in (24), with $K_m$ in place of $K$. The sum at any $l\le k$ is bounded by an initial $C K_m^l e^{-c\Delta}$ and
$$
                 C\sum_{h=0}^{l-1}K_m^h\epsilon_{l-1-h}
                                 e^{-c(\Delta/r_l)L^h}.
$$
This tends to zero uniformly for $l\le k$. Indeed for bounded $l$ use $\Delta\to\infty$, for $l\to\infty$ use dominated convergence. Apply up to the first possible exit from a unit neighborhood of the comparison lists to justify the bounded-set hypothesis. This proves the claim.

Only a bounded number of scale squares remain, for each fixed configuration. By (17), (24) and the terminal assertion of §4 the residual background may be deleted at cost $o(1)$ in the log and all the indicated derivatives. The common scalar-subtracted, reference-divided sector generating function therefore equals, coefficientwise,
$$
             {\bf E}_{G_{r_k}}\exp\!\left(\sum_i s_i b_{i_{\rm dir}}
                               r_k\,\phi_+(z_i)\phi_-(z_i)\right)+o(1).
 \tag{26}
$$
Here $i_{\rm dir}$ denotes the orientation of mark $i$. The positions can be chosen the same for the interacting and comparison calculation. In particular the constant coefficient is $1+o(1)$. This is a sector estimate, prior to combining A and P. On the D cylinder both reference weights are positive since the A polynomial sums positive graphs, and P is the ordinary high-temperature polynomial for nearest-neighbor spins with a negative seam, times positive factors. Thus combining (26) with their normalized reference weights incurs no loss. For the matched Gaussian spin model the identical argument gives (26) with $b_i$ replaced by (13) evaluated at the matched couplings. The scalar subtractions in the two calculations need not coincide, but within either one they are common to the sectors and at most linear in the sources. Taking the logarithm **after summation**, extracting degree $m\ge2$ and dividing by $(a r_k)^m$ proves (1) separately in each realization with that realization's $t$ and $Z_i=b_i/b_i^0(t)$. In the D case the star is the spin model whose dual weights are $t,u$. At criticality its primal high-temperature weights are precisely $t,u$.

## 9. Gaussian limits and identification of the remaining constants

We give details of existence to avoid assuming a conformal mapping theorem for the anisotropic annulus. For distinct sites in (26), $G_r$ can be replaced by the full inverse minus any high part of range shorter than their separation, since $C_{<r}$ then vanishes between them. At coincident sites only the self-contraction within one insertion occurs. A change of this entry common to all signs changes the generating function just by a common exponential linear in the labels, by Wick expansion. All the high parts at a mark are common when their ranges fit in the chart. Thus for taking the limit we can use $r=\lfloor c/a\rfloor$ in the low multiplier at all marks for a sufficiently small fixed $c>0$, regardless of rounding in the geometric stopping scales, and use $a^{-1}$ instead of $r_k$ for the insertion normalization. This argument is at the level of Wick polynomials with individual square-zero labels and applies also to the one-point *difference* between the two signs.

For that cutoff, $a^{-1}G_r$ at the marked sites has a limit. In the cylinder spectral sums $k=2\pi(j+\delta)/N$, $\delta=0,1/2$ for P,A and $l$ is as in §3. For fixed indices,
$$
 k/a\to 2\pi(j+\delta)/W,\qquad
 l_s/a\to (s-1/2)\pi/H .
$$
Indeed $B=1-O(k^2)$ and $\cos(Ml)\sin l=(B-\cos l)\sin(Ml)$, with the bounds for $l_s$ in §3. The normalized sine functions after multiplication by $\sqrt M$ tend to $\sqrt2\sin((s-1/2)\pi y/H)$ and its reflection. To obtain a matrix entry, apply $PA$ to the output eigenfunction in $F_r(D)/D$ (the scalar horizontal multiplier is understood). At interior sites the differences divided by $a$ tend to the corresponding derivatives, and the constant part $u-b=O(k^2)$ disappears after that division. $D/a^2$ tends to the quadratic form (5) in the rescaled momenta. $F_r$ tends to the $2q$-th power of $\sin X/X$ with $X=c\sqrt{\lim D/a^2}/\sqrt{D_0}$. The bounds (7) or the individual normalized mode bounds majorize these entries by a summable constant times $(1+|j|+s)^{-2q+1}$ for fixed shape and $c$. The AA torus proof is identical with plane waves. This proves convergence of all the Wick coefficients needed above.

### Relative weight

Let $R_{N,M}$ be the unperturbed P polynomial divided by A. For each $k$ the horizontal determinant cancels the denominator $P^M$ in the vertical determinant, by (4)–(5). More explicitly the determinant of the vertical pair equals the determinant of the plus block of $D$ divided by $P^M$ (use the scalar diagonal blocks in (4) and continuity). Since the full Pfaffian is positive in the graph normalization,
$$
  \log R_{N,M}=\tfrac12(\sum_{\rm P}-\sum_{\rm A})\log\left[
  c_2^M\frac{\sinh((M+1)\omega)-B\sinh(M\omega)}{\sinh\omega}\right],
 \quad \cosh\omega=1+(c_1/c_2)(1-\cos k).
 \tag{27}
$$
The bracket is the tridiagonal determinant by the two-term recursion, with its continuous value at zero. Put $v=\sqrt{c_1/c_2}=v_1/v_2$, $T=vH/W$. Splitting the logarithm after its constant term gives
$$
 M\omega+\log\frac{e^\omega-B}{2\sinh\omega}
   +\log\left(1+\frac{B-e^{-\omega}}{e^\omega-B}e^{-2M\omega}\right).
$$
The middle summand is continuous piecewise smooth with derivative of bounded variation, so its grid difference is $O(N^{-1})$ by Fourier summation. The Fourier coefficients of $\omega$ are $-v/(\pi n^2)+o(n^{-2})$ by the derivative jump $2v$ at zero. The grid difference selects $N\sum_{h\ne0}(1-(-1)^h)\widehat\omega(hN)$, giving $-\pi T/4$ after multiplying by $M/2$. In the last summand the fraction has modulus at most one and tends to one at zero. Exponential domination away from the zero mode gives
$$
 \lim\log R_{N,M}=-\pi T/4+
 \tfrac12\sum_{j\in\mathbb Z}
 \left[\log(1+e^{-4\pi T|j|})-
       \log(1+e^{-4\pi T|j+1/2|})\right].                       \tag{28}
$$
This finite real number supplies the reference mixing weights $1/(1+R), R/(1+R)$. By (24) and (26) the perturbed relative weight tends to exactly this ratio with its dressed $v$. In particular a single free-spin expectation would in general give the wrong prescription.

### Matching F and D

At the common temperature apply (26) in the AA square torus, where §2 gives exact equality, including the prefactors, of the two source polynomials. For two distinct points the limiting connected answer in either description is the Wick covariance of the continuum quadratic times $b_i b_j$. To read it locally, take physical square side tending to infinity with displacement $(X,Y)\ne(0,0)$ fixed. The low-multiplier sums become plane integrals by Riemann summation. The $1/|p|$ singularity is uniformly integrable in the sums by the half-grid gap and counting annuli, and the cutoff gives an integrable tail. The continuum inverse can be evaluated without the cutoff away from zero because all sufficiently small $c$ give the same off-diagonal answer by the finite-range argument, and as $c\downarrow0$ the multipliers converge in tempered distributions by dominated convergence on Schwartz tests. On any compact set away from zero the equality holds for all sufficiently small $c$, so the smooth off-diagonal kernel equals that distribution there.

In the plane the inverse symbol is
$$
 \frac{i}{v_1^2 k^2+v_2^2 l^2}
 \begin{pmatrix}v_1 k&v_2 l\\v_2 l&-v_1 k\end{pmatrix}.
$$
Differentiating the two-dimensional Laplace fundamental solution $-\log|x|/(2\pi)$ after stretching the axes, the negative determinant of its position-space cross block gives the answer
$$
       \frac{b_i b_j}{(2\pi v_1 v_2)^2}
          \frac{1}{X^2/v_1^2+Y^2/v_2^2}.                        \tag{29}
$$
The formula for the fundamental solution follows by flux through a circle. The equality for the same direction $i=j$ at $(1,0)$ and $(0,1)$ identifies $v_1/v_2$, hence $t$, by strict monotonicity. Now $|b_i|$ agree and their signs are opposite by continuity and (13). At matched critical couplings in F,
$$
 \partial_{K_1}(y-b(0))=2(1-t^2)/(1+t)^2=2u,\qquad
 \partial_{K_2}(y-b(0))=1-u^2 .
$$
In D, $y=e^{-2K_1}$ and $x=e^{-2K_2}$, so the derivatives in order are $-2u$ and $-4t/(1+t)^2=-(1-u^2)$. Consequently the ratios $Z_i$ agree for the two descriptions. The same argument identifies the parameters for any choices made in (16).

This proves (1), including the existence and sector prescription of its limits. In normalized graph variables the free A and projected fixed answers use the same critical Gaussian with opposite insertion signs and the weight prescription (28). This is the emergent nearest-neighbor duality assertion, with no assertion of exact spin-model duality at nonzero perturbation.

## 10. Scope of verification

There is no remaining gap claimed in the proposed argument. In particular the finite-range covariance estimates, the nonlinear local bounds, the pressure comparison and passage to the limit are analytical claims for review. The accompanying program checks finite identities and sensitivity to mutations, not those infinite-scale arguments. No result about spin scaling fields, uniqueness of all Gibbs states or interfaces is assumed or proved.

