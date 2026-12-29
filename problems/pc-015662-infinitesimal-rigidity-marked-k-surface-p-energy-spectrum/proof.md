# Recovering the scalar curvature variation from marked surface energies

**PC-15662 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Result

Let $(X,g)$ be a closed oriented hyperbolic three-manifold of curvature $-1$.
Fix $0<k<1$ and $p>0$. Use the markings in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015662/), including the choice of side. Write $S$ for a marked $k$-surface and integrate on its parameter surface, with multiplicity. Put $H=\tfrac12\operatorname{tr} B$ with $B=\nabla n$ positive. Using the sum of the principal curvatures instead just multiplies the data by $2^p$.

**Theorem.** If the marked first variations of $\int H^p\,dA$ all vanish on a smooth symmetric tensor $q$, then
$$
 q=\mathcal L_Vg+h,\qquad \operatorname{tr}_g h=0,\qquad \operatorname{div}_g h=0.
$$
In particular $D\mathrm{Scal}_g(q)=0$ pointwise. On variations conformal modulo diffeomorphisms the answer to the question is affirmative. These assertions hold for every fixed $p>0$, with no need to compare energies at different powers. They extend by constant rescaling to a base of curvature $-b^2<-k$ (multiply the family by $b^2$ and use $k/b^2$).

**Companion theorem.** At the same hyperbolic base, if $f\in C^\infty(X)$ and $\int_S f\,dA=0$ for every marking, then $f=0$.

Only markings arbitrarily close to Fuchsian are needed, in the sense that any fixed upper bound $1+\epsilon>1$ on quasicircle dilatation suffices. This refers to the entire family of such markings. A single equidistributing sequence would give much less information.

The proof uses the interaction between two changes of gluing along long cuffs. A signed sum of four closed-surface identities has an integrable limit on one plane. Rotating this identity eliminates transverse traceless tensors. In its second variation with respect to the two bends, one Jacobi field grows and the other decays. Their product has a leading term at infinity that can be read by translating a spherical function. The mean-curvature correction has faster decay in this test.

The theorem gives no injectivity claim on transverse traceless tensors (abbreviated TT) and leaves general variable-curvature bases untreated. It concerns the linear question in [Rigidity of the hyperbolic marked energy spectrum and entropy for $k$-surfaces (ALS), §1.4.1](https://arxiv.org/pdf/2412.14389), distinct from their nonlinear comparison theorems. The companion concerns the closed-surface question discussed in [§1.7.6 of the paper on surface Radon transforms](https://arxiv.org/pdf/2609.29470), using all near-round quasi-Fuchsian markings, without restricting to exactly round boundary circles.

## 2. First variations

Set
$$
 s=\sqrt{k},\quad c=1-s^2,\quad d_0=\operatorname{arctanh}s,\quad T=B-HI.
$$
Use $\Delta=\operatorname{div}\nabla$. A plane $P$ in $\mathbb H^3$ has parallel surface $P_{d_0}$ with $B=sI$ and metric $g_0=c^{-1}g_P$. Subscripts $n$ denote normal derivatives.

Let $M$ be the variation of $B$ due to $q$ with the immersion fixed. This is a smooth local linear expression in $q,\nabla q$ with coefficients depending on the surface through its two-jet, by differentiation of the normal and the Levi-Civita connection. For normal speed $v$ the total derivatives are
$$
 \dot B=M-\nabla^2 v+v(I-B^2),\quad
 a=\dot{dA}/dA=\tfrac12\operatorname{tr}_S q+2Hv,\qquad
 L_B v=-\operatorname{tr}((\operatorname{adj} B)M),
$$
$$
 L_B v=-(\operatorname{adj} B):\nabla^2v+2cHv. \tag{1}
$$
Here the Hessian is intrinsic with one index raised. These follow from the normal graph variation (the parallel flow has derivative $I-B^2$) and differentiation of the determinant. The positive zeroth-order term and ellipticity give invertibility on closed surfaces by the maximum principle and elliptic continuation. The implicit function theorem and the stated uniqueness of the representatives justify differentiation, including for immersions. Tangential variations integrate out. Gauge variations $\mathcal L_Vg$ vanish on the data by pullback along an isotopy.

Denote by $K'_q$ the variation of ambient sectional curvature on the fixed tangent plane. At a space form moving the plane and base point contributes zero. Gauss–Bonnet and $K_S=-c$ give $\int a=\int K'_q/c$. Thus a density for the derivative divided by $s^p$ is
$$
 K'_q/c+((H/s)^p-1)a+p(H/s)^{p-1}\dot H/s. \tag{2}
$$
At an umbilic point $\dot H=0$ by the determinant constraint. In general $2H\dot H=\operatorname{tr}(T\dot B)$.

There is a useful stronger cancellation for $q=2fg$. Now $M=f_n I-fB$ and $K'_q=2f-\Delta_S f-2Hf_n$. A density equal in integral to (2) is
$$
 A+G,\qquad A=\frac{2}{c}(f-H f_n),
$$
$$
 G=\frac p s(H-s)\big[f-f_n/s-(1+k)v/s\big]
       +R(H)a+R'(H)\dot H,\quad
 R(H)=(H/s)^p-1-p(H-s)/s. \tag{3}
$$
Indeed $\operatorname{div}(\operatorname{adj} B)=0$ by Codazzi, so (1) implies $\int (H f_n+cHv-kf)=0$. Taking half the trace in (1)'s shape formula gives
$\dot H=-Hf+f_n-\Delta_S v/2+(1+k-2H^2)v$.
In $\dot H+(H-s)a$, drop the Laplacian and subtract $(H f_n+cHv-kf)/s$. This gives exactly the bracket times $H-s$. Since
$$
 H-s=\frac{|T|^2}{2(H+s)},
$$
$G$ is quadratic in the shear $T$ with bounded smooth coefficients for bounded jets and $B$ close to $sI$. More precisely it is a sum of products of two shear entries and smooth expressions linear in the jets of $f,v$. Its quadratic term is just the first term of $G$ using $H-s\sim |T|^2/(4s)$.

We split
$$
 q=\mathcal L_V g+2fg+h,\qquad h\text{ TT}. \tag{4}
$$
For completeness, project the trace-free part of $q$ onto the image of $DV=(\mathcal L_Vg)^\circ$ by solving $D^*DV=D^*q^\circ$. The symbol of $D$ is injective, the right side is orthogonal to its kernel in the normal equation, and elliptic theory gives a smooth solution. The residual is trace-free and divergence-free. The scalar coefficient is unique since
$D\mathrm{Scal}(q)=4(3-\Delta)f$
by the scalar curvature variation formula at $\operatorname{Ric}=-2g$.

Use (3) on $f$ and (2) on $h$ throughout. For the companion theorem just use the density $f$. In particular the changes of densities by integration were made **on closed surfaces**.

### Removing the constant mode

We record the equidistribution input precisely. In the hyperbolic metric there are marked $k$-surfaces with dilatations tending to one whose normalized area measures lifted by the oriented normal tend to normalized Liouville measure. This is the Lowe–Neves sequence as used in [ALS, Theorems 2.12, 2.17 and §5.2.1](https://arxiv.org/pdf/2412.14389). In their laminar formulation the limit is Haar on the round leaves, which for the hyperbolic metric gives Liouville under the normal map. On the surfaces the intrinsic metric has constant curvature $-c$, so uniformizing area differs only by a constant factor. The normalizations here are probability normalizations.

On this sequence $B\to sI$ uniformly with locally uniform bounds of all fixed derivative orders in lifted charts. This follows from the smooth disk continuity for bounded quasicircle constant in [ALS, §2.1, Theorems 2.1–2.2 and §3](https://arxiv.org/pdf/2412.14389), or from the small-graph construction below using the almost round boundary parametrizations. Thus $v$ and its first two derivatives are uniformly bounded by (1), the maximum principle and local Schauder estimates. The mean of (2) in the limit is the space average of $D\mathrm{Scal}(q)/(6c)$, since averaging sectional curvature over planes gives scalar curvature divided by six, and the background is constant. Hence $\int_X f=0$. The same conclusion follows directly for the companion theorem.

## 3. Obtaining a plane identity from actual markings

We give the construction in detail since replacing a closed-surface hypothesis by arbitrary disk data without a realization argument would change the problem.

Fix an oriented hyperbolic plane $P$. We will use a pair of disjoint geodesics $l_1,l_2$ in it with four distinct endpoints, at **one** fixed positive distance. Call the side of each line away from the other its exterior. Rotate the exterior about $l_i$ in ambient three-space by a small angle $t_i$, leaving the middle fixed. Smooth in disjoint fixed narrow strips, by interpolating between the two immersions along the short ambient segments with a smooth cutoff in signed distance. Take the normal graph at height $d_0+u$ over this smoothed reference immersion, solving $\det B=k$ with $u$ uniformly small. Precise existence and estimates follow below. Write $D_{12},D_1,D_2,D_0$ for the chosen densities **including the area Jacobian relative to $g_P$** on these graphs, with both, either, or neither angle turned on. Use the bounded solution of (1) when required, and pull the ambient test fields back by an arbitrary orientation-preserving isometry of $\mathbb H^3$ before evaluating. We claim
$$
 \int_P (D_{12}-D_1-D_2+D_0)\,dA_P=0. \tag{5}
$$
The angles can be prescribed independently near zero. The integral is absolutely convergent as a difference. We first explain the geometry realizing this assertion.

### 3.1. Long cuffs with prescribed local frames

Here are the good-pants inputs we use, with the length convention that a cuff has length close to $R$.

* [Liu–Sun, §§2.1–2.4, in particular Theorems 2.3 and 2.4](https://arxiv.org/pdf/1610.03937) give the connection principle and the good-pants bounding theorem with prescribed boundary feet. We use their §2.4 refinement replacing the small parameter by $\eta/R$, for fixed small $\eta$ and sufficiently large $R$. See also [the refinement in the original virtual domination construction, §2](https://msp.org/gt/2015/19-4/gt-v19-n4-p10-s.pdf). Thus good cuffs have complex length within $2\eta/R$ of $R$, pants have half lengths within $\eta/R$ of $R/2$, and interior reduced shifts differ from $1$ by at most $\eta/R^2$. Boundary feet may be targeted to the same shift accuracy.
* [Kahn–Marković, Definition 2.2 and Theorem 2.2](https://arxiv.org/pdf/0910.5501) give a uniform **complex parameter disk** of quasi-Fuchsian representations when half lengths are $(R+\tau\zeta_C)/2$ and reduced shifts $1+\tau\xi_C/R$, $|\zeta_C|,|\xi_C|<1$. The reference at zero is the real marked gluing with cuffs $R$, shifts $1$, retaining the choices of lifts of the reduced twists. In particular errors $O(\eta/R),O(\eta/R^2)$ can be reached at $|\tau|=O(\eta/R)$ with radius independent of $R$. Matching the short branch of the half lengths is automatic for good pants on the same cuff.

We spell out consequences used here. For any such good curve one can obtain a closed assembly with that cuff and a prescribed incident foot up to $O(\eta/R^2)$. Apply the bounding theorem to two copies of the curve and two of its inverse. The mod-two obstruction vanishes by additivity (equivalently use the canonical lifts). Choose the opposite feet in matching pairs to implement shift $1$ with the opposite-side convention, and glue, keeping the required component. Opposite orientations are paired with the same parametrized geodesic. The foot lives modulo half length, exactly the ambiguity allowed by reduced twists. We can use a smaller error for the initial curve and increase the fixed tolerance by a constant when applying this construction to a new cuff of the assembly. All constants stay uniform as $\eta\to0$ along a diagonal sequence with $R\to\infty$ sufficiently fast.

One can start with a good curve whose lifted axis passes arbitrarily close to any prescribed directed line at a specified frame origin. Apply the connection principle from the frame to itself with length $R$ and a sufficiently small multiple of $\eta$ as tolerance parameter. In frame coordinates the returning element is $k_1 a_R k_2$ up to a length change $O(\eta/R)$, with rotations $k_j=I+O(\eta/R)$, by the initial and transported terminal frame estimates. Here $a_R$ is axial translation. Dividing a two-by-two matrix lift by $e^{R/2}$ shows that the large eigenvalue after division is $1+O(\eta/R)$ and both eigenlines are within $O(\eta/R)$ of the standard poles. This proves the assertion, including rotational holonomy. The foot can now be prescribed independently.

We describe a smooth reference immersion of the real assembly and the control of its frames **along the whole cuff**. The conjugating boundary maps on the real circle, after any triple normalization on source and image, differ from the identity inclusion by $O(|\tau|)$ in spherical distance, uniformly. Indeed the fixed points of the marked elements move holomorphically on the uniform disk, preserving distinctness, and are dense on the circle. After normalizing three such points, every other moving point omits $0,1,\infty$. Montel's theorem gives a uniform spherical derivative bound on a smaller disk. Passing by continuity from dense points gives the bound, also for arbitrary normalizing triples by approximation. The same argument works after source isometries, choosing the triple in the new frame.

For each point of the real plane send its visual probability on the circle through the boundary map and take the hyperbolic barycenter minimizing the integral of Busemann functions (increasing away from the ideal point). This is equivariant. In normalized local charts the undeformed barycenter is the point itself, with positive definite Hessian of the objective since the averaged Hessian is the average of $I-d b\otimes d b$. The measures are nonatomic with support on a circle image, so strict convexity gives uniqueness. Existence locally follows by the implicit function theorem. Indeed the visual densities and all their source derivatives vary smoothly on compact charts, while the Busemann gradients and their position derivatives are smooth in the ideal point there. Consequently on fixed balls the map differs in any fixed $C^m$ norm from the normalizing totally geodesic inclusion by $O_m(\eta/R)$. These estimates give an immersion and glue by equivariance.

For a cuff lift normalize two ideal endpoints to $0,\infty$ and a third point to $1$ in the local scale. The local comparison isometries then carry the real line axis exactly to the ambient cuff axis. Between consecutive unit intervals their longitudinal offsets and normal frame angles differ by $O(\eta/R)$ by the overlapping $C^1$ estimates. Thus offsets relative to unit speed and frame errors relative to parallel transport change by only $O(\eta)$ in a full turn. This control is why we use the refined tolerance.

To see the initial frame determined by a foot, consider the two neighboring cuff lifts of one hexagon on the chosen side. In the real comparison pants they have perpendiculars to the chosen axis at distance $R/2$ along it from one another. The complex lengths of these short perpendiculars in the actual pants are
$$
 2e^{-R/4}(1+O(\eta/R)+O(e^{-R/2})).
$$
Indeed the hexagon cosine law gives $\cosh d=(\cosh h_3+\cosh h_1\cosh h_2)/(\sinh h_1\sinh h_2)$ for half lengths $h_j$ near $R/2$, using the branch from the real pants. In upper half space put the axis at $0,\infty$, the midpoint of the long side at height one and the inward foot direction along the positive real axis. A perpendicular at height $a$ with real separation $d$ gives the neighboring endpoints $a\tanh(d/2),a\coth(d/2)$, by the perpendicular semicircle, with the same formulas by complex continuation for a complex displacement and rotation. At heights $e^{\pm R/4}$ these pairs converge to $\{0,1\},\{1,\infty\}$ respectively. The estimates also give these limits in the actual frame (a complex height accounts for the foot direction and half-length twist). The boundary map matches the labeled endpoints. Normalizing by the two poles and one endpoint tending to $1$ therefore identifies the midpoint and the incident plane up to $o(1)$. In particular targeting the foot a quarter length back from a desired midpoint realizes its frame. For any other selected cuff one may likewise target its parallel plane with an arbitrary small rotation, compensating any longitudinal offset by a shift in gluing the real domains. These conclusions hold modulo reversal of the surface orientation, which we choose consistently.

Across the first cuff, the two real hexagons with long-side midpoints separated by shift $1$ tend to two ideal triangles with vertices $0,\infty,1$ and $0,\infty,-e^{\pm1}$ (choose the direction once). Select opposite edges, for example $\{0,1\}$ and $\{-e^{\pm1},\infty\}$. The corresponding real cuff lifts converge to the required $l_1,l_2$. Their distance stays bounded above and bounded away from zero. The central assembly thus realizes this ordered configuration at any prescribed ambient placement, by the initial frame choice. For each selected cuff also take a separate auxiliary assembly with that same oriented axis and incident plane rotated by $t_i$, as just constructed. Choose the origin of the real gluing on each auxiliary cuff to align the axes at the closest-pair region. The error along a whole turn tends to zero. In particular the reference immersions on fixed-width strips match in any fixed jet norm up to $O(|t_i|)+o(1)$ after the identifications. No deformation of the lattice is used.

### 3.2. Isolating one encounter

Take finite covers of the real parameter surfaces before switching. We use [Scott's surface subgroup separability theorem, also described here](https://www.patelp.com/uploads/2/5/7/9/25792573/proc12031.pdf). A compact subset in the cover corresponding to a finitely generated subgroup embeds over the base in a finite cover. Indeed, for a compact lift set covering the subset, only finitely many translates meet that set, and the group elements outside the subgroup in this finite list can all be excluded. This use of separability is entirely in dimension two.

For the central surface first take the subgroup generated by the two translations of length $R$ along the chosen lifts. Its geometry admits the following explicit description. Write $o$ for the midpoint of the common perpendicular, and use the four perpendicular lines at parameters $\pm R/2$ from the respective feet. Their outer half-planes are disjoint for large $R$, since they shrink to four distinct ideal endpoints. The two translations pair them. The complement of their interiors is a fundamental region with the indicated boundary pairings. A reduced word takes the interior into the first letter's outer half-plane, and reduction of a point to the region terminates because each further nested side is separated from the previous side by a positive minimum distance between distinct sides. The two central segments give embedded closed curves in the quotient with just their respective endpoint identifications.

Here and below constants for these axes can be uniform since their four endpoints converge to distinct points. For $z$ on the first axis at signed parameter $u$, its distance to the second full line is at least $|u|-C$ (use $\sinh d=\sinh d_{12}\cosh u$). Every point of the first segment is at distance at least $R/2-C$ from the other pair of pairing lines. To see this last bound, the other pairing lines tend to endpoints separated from both ends of the first axis. The feet on them are $R/2+O(1)$ from $o$, and the distances from $o$ to the lines are $R/2+O(1)$ by the triangle inequality using the foot of the common perpendicular. Rays from $o$ to points on the first axis sufficiently far out make angles bounded away from zero with rays to those pairing lines. Apply the hyperbolic cosine rule, handling the bounded part by the triangle inequality. The same statements hold interchanging the two axes.

Consequently any path of length $\le 2D$, $D=10\log^2 R$, joining the two curves lies in the central disk of radius $5D+C$ about $o$. Indeed one can first unfold across the sides paired by the first translation into the cyclic stack of its translates of the region. To leave this stack one must reach a translate of an opposite pairing line, impossible at this distance from the first axis. To reach a copy of the second segment in this stack one must be within $2D+C$ longitudinally of its corresponding foot on the first axis. Translate back. This disk and even disks of any fixed multiple of $D$ embed for large $R$. On the auxiliaries use just the cyclic covers for the desired cuffs. Embed closed $100D$-neighborhoods of the indicated curves and the central connecting segment from these covers in finite covers by the preceding paragraph. Short paths in question cannot escape these neighborhoods. This also works if selected lifts originated from a single base cuff.

For each subset of the two indices cut and cross-glue the central and corresponding auxiliary surfaces along the selected geodesics of length $R$. Identify the positively directed axes by the chosen shifts, attaching the opposite half strips, and keep all components, including unused auxiliaries. The parameter metric remains hyperbolic. On a switched strip interpolate the two available full reference immersions by the fixed cutoff in §3, using their extensions from before cutting. Choose the strip width smaller than a tenth of the limiting separation and truncate the cutoff smoothly inside it. The strips are embedded and disjoint by the preceding construction. These maps descend smoothly to $X$ since the two lifted seam holonomies are equal and interpolation is equivariant. They are uniformly close in local jets to totally geodesic maps for small angles and large $R$, and converge on compact sets at the encounter to the indicated smoothed configurations. The references agree exactly on unchanged pieces outside the switched strips.

### 3.3. Uniform elliptic estimates

Here are details of the analysis for these reference immersions $F$. All norms are uniform local Hölder norms in fixed-radius lifted hyperbolic charts, using ambient isometries for normalization. Finitely many derivatives suffice, for example $C^{10,1/2}$ closeness of the references. Write
$$
 Y(x)=\exp_{F(x)}((d_0+u(x))n_F(x)).
$$
At a geodesic reference and $u=0$ the linearization of $\det B-k$ is $sc(-\Delta_P+2)$ by (1). The latter operator has a uniformly bounded inverse from $C^{m,\alpha}$ to $C^{m+2,\alpha}$ for fixed $m,0<\alpha<1$, by the maximum principle and interior Schauder estimates on lifts. On the whole plane solve by exhaustion with zero Dirichlet values and use local compactness. Uniqueness for bounded solutions follows by comparison with a small multiple of $\cosh(\operatorname{dist}(x,o))$, a positive proper solution of the homogeneous equation. The same comparison with a smaller power, for example exponent $1/2$, works under small coefficient perturbations. Thus these estimates require no bound on genus or injectivity radius.

For nearby references the residual at zero is uniformly small and the differential on a small $C^{m+2,\alpha}$ ball differs in operator norm uniformly little from that model, by the local graph formula (one can take $m=3$). Applying the model inverse and contraction gives the small solution, smooth dependence for smooth uniformly controlled parameter families, and positive principal curvatures close to $s$. On a plane with rotated exteriors the local graph coefficients depend smoothly in uniform norms on the angles. They are unchanged off the smoothing strips, since there the references differ by ambient isometries. Equation (1) on the resulting graphs has the same uniform inverse estimates after a constant normalization. Solutions and local derivatives converge on compact sets when the pointed reference immersions and ambient fields converge, by compactness and uniqueness of the bounded small solutions. Smoothness to higher local orders follows by elliptic regularity.

To check admissibility of the closed graphs, an intrinsic geodesic in the lifted reference surface maps to an ambient curve with geodesic curvature $\le\epsilon_0$ tending to zero with the reference error. Such a unit speed curve has endpoint distance at least $\sqrt{1-\epsilon_0^2}$ times its length. In fact the distance $r$ from its initial point satisfies
$$
 r''\ge \coth r(1-(r')^2)-\epsilon_0\sqrt{1-(r')^2},
$$
so $r'$ cannot cross below that threshold. This proves injectivity on the universal cover and a quasi-isometric embedding of the real hyperbolic plane (the induced and parameter metrics are uniformly close). It implies faithful holonomy and a quasicircle boundary by the boundary extension theorem for quasi-isometric embeddings of hyperbolic spaces and the quasisymmetric circle criterion. For clarity on the near-round assertion, one can also use the following direct argument. The normal endpoint maps on either side of the lifted reference are quasiconformal with distortion tending to one in the real parameter metric. Their conformal metrics are represented by $I_F((I\pm B_F)\cdot,(I\pm B_F)\cdot)$ from the light-cone formula $F\pm n_F$ in the hyperboloid model. They give the two complementary domains. Indeed the full normal exponential map is a diffeomorphism, since its pullback metric
$$
 dr^2+I_F((\cosh r I+\sinh r B_F)\cdot,(\cosh r I+\sinh r B_F)\cdot)
$$
is complete and locally isometric to $\mathbb H^3$. It is bilipschitz to the plane normal-coordinate model, so extends to a boundary homeomorphism. On the hemispheres this boundary map is precisely the endpoint maps, with the common equator determined by the plane embedding. Gluing across the round equator preserves the distortion bound by removability of a smooth arc for continuous quasiconformal gluing. The graph is homotopic to the reference, so it represents an allowed marking with the chosen side. The asserted uniqueness identifies it with the required surface. For the alternative justification of the almost-round bounds in §2, one can obtain an equivariant parametrization even if only a small-dilatation map of circles is given. Uniformize one complementary domain by a Riemann map from a hemisphere. The action in this parameter is Möbius by conformality. Extend the map to the other hemisphere by reflection, using on the target the conjugate of round reflection by a map of dilatation $K$ carrying the circle to the given curve. The boundary correspondence is continuous by the Jordan domain theorem. The extension has dilatation at most $K^2$ by gluing on the source circle. Triple normalization and compactness as $K\to1$ now give uniform local jet convergence of the barycenter immersion. The parameter quotient is compact since the uniformizing action is a closed surface group acting freely on the disk. The resulting small graph therefore gives the required closed representative.

We need an estimate stronger than qualitative convergence. When two configurations differ by one switch, cut them open at that switch and compare on the common pieces. For any $1<b<2$, by taking the reference errors sufficiently small the absolute difference of densities there is at most
$$
 C\sum_{l} e^{-b d(x,l)}. \tag{6}
$$
Here on a lift of either hyperbolic domain sum over lifts of the affected cuff or cuffs. The estimate includes the strips by enlarging $C$. It holds for bounded ambient fields with bounded derivatives to a fixed order, with linear dependence of $C$ on their norm.

To prove this, outside a fixed large strip the two graph heights solve the same local equation. Their difference satisfies a linear equation by integrating the differential, uniformly close after division to $-\Delta_P+2$. For one line and $d>0$,
$$
 (-\Delta_P+2)e^{-b d}=(2-b^2+b\tanh d)e^{-b d}.
$$
The coefficient is strictly positive beyond a fixed width and stays so under small perturbations since the Hessian is bounded by a multiple of the weight. The periodized sum converges locally, by packing in a lift for a fixed compact quotient, or by integration in the cyclic cover. More explicitly the number of lines meeting a radius $r$ ball is $O_R(e^r)$ by counting lifts of a fixed point on each cuff within $r+R$. All derivatives needed away from the lines converge as well. Compare the height difference with a multiple of the sum on the complement of the strips, where the boundary bound follows from the nearest summand. Interior estimates give the corresponding derivative bounds since the weight on a unit ball is comparable to its central value. Subtracting (1) now gives the same estimate for $v$ and its first two derivatives, using the positive margin of the supersolution to dominate the source from the height difference. This proves (6). One can restrict to components after cutting, using the periodization on the first surface since it is a supersolution there. On a plane with one line changed the same proof on the unchanged side uses a single summand and the growing barrier for comparison at infinity. On the opposite side the ambient fields need not agree after rotating an exterior.

In particular the integral of (6) where the distance to every affected cuff is at least $D$ is at most
$$
 C'R\int_D^\infty e^{-br}\cosh r\,dr=O(R e^{-(b-1)D}), \tag{7}
$$
by unfolding the sum. There is no factor involving the total area.

### 3.4. The limit of the signed sum

Identify the four integrals on the common cut pieces, ignoring the measure-zero cuts. At a point mark the minimum distance to a seam of type $i$ (central or auxiliary), over the four configurations. Where the minimum for either type exceeds $D$, group the four terms into two differences for that switch. By (7) the integral there tends to zero, partitioning by which type is distant.

The remaining set is inside the three corresponding disks of radius $20D+O(1)$ in the original pieces, using the foot on each auxiliary as center. Here is a path justification. Follow paths of length at most $D$ from the point to each type, allowing either gluing. If one meets both types it contains a segment from one type to the other inside the central cut surface. Otherwise the two paths up to their first seam concatenate to such a segment. In taking a segment between consecutive different types, intervening returns to the same type can be discarded. Only the central piece has both types. Its segment lies in the disk described in §3.2. Following back to the point stays in the indicated disks. Local gluing identifies the line coordinates in the model disks, so continuing across either cut preserves the plane coordinate and total path length bounds its displacement. The same argument covers infima by allowing an extra unit of length.

We can therefore integrate the signed sum on three aligned copies of a plane disk of radius $30D$ and discard the complement by (7), centering the aligned coordinates at $o$ (the auxiliary centers differ from it by bounded distances). No other seam lifts occur in these disks. Indeed the fundamental region in §3.2 contains the larger disk about $o$, and the only parts of the two quotient curves inside that region are their two segments. In each configuration regroup the cut copies into three sheets over the disk. More explicitly, denote the central disk and auxiliary disks by $C,A_1,A_2$ and the two disjoint exterior half-disks by $E_i$. Over a point of $E_i$ exchange the labels $C,A_i$ exactly when switch $i$ is on. Everywhere else keep the labels. These identifications extend over the cuts in the glued domains. Each sheet uses the same hyperbolic area in its coordinates, so regrouping preserves the sum, including in the interpolation strips.

The middle sheet has the stipulated exterior replacements. The sheet labeled $A_i$ depends locally only on switch $i$, even when both switches are on, since the two exterior half-disks are disjoint. On fixed compact sets the contributions from these latter sheets cancel in the limit by uniqueness and local convergence in §3.3. In taking this limit the lines in the common disk converge to $l_1,l_2$. They need not have exactly the limiting separation at finite $R$.

For uniform domination on the expanding disks apply the single-line barrier argument inside aligned disks of radius $95D$, still inside the embedded neighborhoods. Use the additional supersolution
$C(\cosh r/\cosh(95D))^{1/2}$ where $r=d_P(x,o)$ to cover the outer boundary values. Its model operator has a strictly positive margin, also adequate for the equation for $v$. On the middle sheet the references before and after switching can be different on the whole switched exterior. On the side away from that exterior the barrier estimate applies unchanged. On either other sheet use the switch of the *other* type, which changes nothing locally on the entire sheet. For the middle sheet at each point choose a line with the point on the non-exterior side and with distance at least $r-C$. To see this, take disjoint open neighborhoods of the two closed exterior arcs at infinity. In directions outside the neighborhood for a line, its signed hyperbolic sine of distance is $\le -C_1 e^r$ for large $r$, with $C_1>0$, by the linear coordinate formula in the hyperboloid model. Group by this switch, on the half-disk facing the other line. Thus the signed sum over sheets has bound
$$
 C(e^{-b r}+e^{-\gamma D})
$$
on the $30D$ disks. Here $\gamma=(95-30)/2>30$, so the boundary error integrates to zero. This proves (5) by dominated convergence and the closed-surface hypotheses. The argument also shows that its left side defines a continuous linear functional of bounded smooth test fields, bounded in a fixed finite uniform jet norm, with uniform integrable tails.

## 4. Isolating the scalar eigenfunctions

Equation (5) is valid with all ambient placements of the model. First average the lifted fields over rotations around any $z\in\mathbb H^3$. The average of $h$ is a smooth radial TT tensor. If its radial entry is $u(r)$ the other entries are $-u(r)/2$ and divergence gives $u'+3\coth r\,u=0$. Smoothness at the origin forces zero. We may interchange these averages with (5) by the bounds just proved and linearity of (1). More explicitly, bounded pointwise local convergence with uniform jet bounds suffices for the bounded solution to converge locally by compactness and uniqueness, and for the integral by its tail estimate. This also justifies averaging by finite sums. We are left with (5) on the spherical mean of $f$ around $z$. By placing the configuration before averaging, we can center this radial profile at **any** point of the model space independently of $z$.

For a real normalized eigenfunction $-\Delta_X \psi=\lambda\psi$, integrate these identities against $\psi(z)$ on $X$. The spherical mean operator at each radius is self-adjoint (reverse the geodesic using Liouville measure), and the spherical mean of $\psi$ satisfies the radial Laplace equation in $\mathbb H^3$. Hence, if $\langle f,\psi\rangle\ne0$, equation (5) holds at every center $y$ for
$$
 F_y(x)=\Phi_\lambda(d(x,y)),\qquad
 \Phi_\lambda(t)=\frac{\sinh(\sigma t)}{\sigma\sinh t},\qquad \sigma^2=1-\lambda. \tag{8}
$$
Use the continuous limit at $\sigma=0$. We take $\sigma\in[0,1)$ or purely imaginary for $\lambda>0$. The averaging is legitimate also at the center by smoothness of spherical means, and all uniform jet bounds follow by averaging isometric translates of the original smooth lifted field. We already removed $\lambda=0$. We will derive a contradiction for every $\lambda>0$.

## 5. The two bend derivatives

In this section $f=F_y$ with $y$ fixed and $\lambda>0$. Derivatives of every fixed order decay like $O_y(e^{-\delta r})$ on bounded normal neighborhoods of the plane, with any $0<\delta<1-|\Re\sigma|$, $r=d_P(x,o)$. The same bound holds along our rotating exteriors uniformly in the small angles. On either exterior we apply an isometry in a fixed compact family, and the smoothing moves points a bounded distance.

### 5.1. Fields on the parallel plane

Write $d_i$ for signed distance in $P$ to $l_i$, positive on the exterior, and choose the angle signs for outward positive normal variation. At zero angles the normal speeds $J_i$ of the graph surfaces satisfy
$$
 ( -\Delta_P+2)J_i=0,\qquad
 J_i=\frac{1+z_i(\arctan z_i+\pi/2)}{\pi},\quad z_i=\sinh d_i. \tag{9}
$$
Indeed the normal speed of the ambient rotation on the parallel plane is $\sinh d_i$. In the hyperboloid model the point is $\cosh d_0\,x+\sinh d_0\,n_P$, and the normal is $\sinh d_0\,x+\cosh d_0\,n_P$. Taking the inner product of the infinitesimal rotation with this normal gives the stated speed. Off the smoothing strip the remaining graph speed is bounded, and on the strip all speeds are bounded. The expression (9) solves the Jacobi equation by the one-variable formula $\Delta_P=(1+z_i^2)\partial_{z_i}^2+2z_i\partial_{z_i}$. It differs boundedly from $(z_i)_+$, so uniqueness follows from the bounded homogeneous comparison in §3.3. In particular on the far negative side it is $1/(3\pi z_i^2)+O(z_i^{-4})$, and on the far positive side it is $z_i$ plus the same decaying tail. These expansions can be differentiated in hyperbolic charts.

In what follows all unlabeled differential operators and contractions on the parallel plane use $g_0$, so $\Delta=c\Delta_P$. Put
$$
 S_i=-\nabla^2 J_i+cJ_i I,\qquad U=J_1J_2,\qquad L=-\Delta+2c .
$$
Here $S_i$ is the first shear variation. The coordinate functions $z_i$ have Hessian $cz_i I$. Consequently $S_i=O(e^{-2|d_i|})$ with fixed-order derivatives, and
$$
 S_1:S_2=O(e^{-2r}),\quad U=O(e^{-r}),\quad
 \nabla J_1\cdot\nabla J_2=-2cU+O(e^{-2r}),\quad
 \Delta U=O(e^{-2r}). \tag{10}
$$
For the gradient estimate choose the far negative line from §3.4, say line 2. Then $|z_2|\gtrsim e^r$ and $\nabla z_1\cdot\nabla z_2=c(z_1z_2+C_{12})$ with a constant by the hyperboloid formula. Use $z_2J_2'=-2J_2+O(e^{-4r})$, $z_1J_1'=J_1+O(1)$, with primes here denoting $z_i$ derivatives. This proves (10), including the differentiated bounds. In any open direction strictly inside the first exterior arc,
$$
 e^r U\longrightarrow C(\theta)>0 \tag{11}
$$
locally uniformly in direction, since $e^{-r}z_i$ tends to a nonzero value of the appropriate sign.

Locally express the varying surfaces as normal graphs of height $w$ over $P_{d_0}$, so $w_i=J_i$ at zero, and let $W=w_{12}$ denote the mixed derivative. These are jets at zero on the entire plane. A common nonzero graph radius in parameter space at all points is unnecessary. In normal coordinates the ambient metric is $dw^2+a(w)^2g_0$, $a(w)=\cosh w+s\sinh w$. To second order the mean curvature of a graph is
$$
 H=s+cw-\tfrac12\Delta w-scw^2+sw\Delta w+O_3.
$$
Indeed expanding half the divergence of $(\partial_w-a^{-2}\nabla w)/\sqrt{1+a^{-2}|\nabla w|^2}$, extending the graph function independently of the ambient height, cancels the two gradient-square terms in dimension two. The remaining terms are the expansion of $a'/a-\Delta w/(2a^2)$. As $H-s=|T|^2/(2(H+s))$, this gives
$$
 LW=(S_1:S_2)/s-4sc U,\qquad
 W=-2s U+O(e^{-b r})\quad (1<b<2). \tag{12}
$$
We justify the boundary condition for this last assertion. In the reference parametrization the height derivatives $u_i,u_{12}$ are bounded in uniform local norms by §3.3, and $u_i=O(e^{-2|d_i|})$ off its strip by (9). At a point with line 2 far negative, the reference does not vary with angle 2. Its first variation in angle 1 and all fixed local derivatives are $O(e^r)$, the growth bound for a rotational Killing field. In passing to normal graph coordinates, the mixed height stays bounded. The mixed position derivative consists of the bounded $u_{12}$ term and products of angle-1 coefficients $O(e^r)$ with $u_2$ or its derivatives $O(e^{-2r})$. Tangential reparametrization adds a product of the angle-1 tangential speed with $\nabla J_2$. The angle-2 tangential speed is zero there. This works symmetrically everywhere outside a compact set. Thus $W$ is bounded. By (10) the source for $W+2sU$ is $O(e^{-2r})$. Compare on the complement of a ball to $Ce^{-br}$ (the asymptotic coefficient is $c(2-b^2+b)>0$), using a growing barrier as before. Interior estimates give the same decay through two derivatives.

### 5.2. Differentiating the integral

We give convergence details because a formal differentiation of infinite individual energies would be invalid. Set both angles equal to $t$ in (5) and divide the difference by $t^2$. Choose $2-\delta<b<2$ and take the angles small enough for (6). In reference coordinates the graph height and its fixed local derivatives vary by $O(|t|)$ uniformly. Switching on the far negative line changes them by $O(|t|e^{-br})$ at the point, by the barrier proof with $O(|t|)$ boundary values. This estimate also holds for the derivative with respect to the other angle of this height difference. Indeed differentiate the two local equations on the common non-exterior side. The coefficients and their angle derivatives for the reference graph equation are uniformly bounded (isometric rotations outside the strips), and the source after subtraction is bounded by the same decaying height difference in local jet norms, with $O(|t|)$ boundary data by uniform smooth dependence. The positive margin in the barrier absorbs it. The same bounds hold on unit balls by increasing constants. For $v$ a change of the far line costs $O(e^{-br})$ by (6), without a factor $|t|$.

For $A$ or the companion density, subtract first in the far line and then in the other. Outside the far strip on the common side the density depends on the far angle only through the height jets. The mean value formula in those jets and the preceding differentiated estimate bound the divided difference by
$$
 C_y e^{-br}(1+e^r)e^{-\delta r}.
$$
Here $b+\delta-1>1$ exceeds the area growth exponent. The factor $e^r$ allows for one derivative of the near rotation acting on the ambient test field, including its normal derivative. For $G$ use $T=O(|t|)$, the far change of $T$ of order $O(|t|e^{-br})$, and the bounded coefficients of its quadratic expression in §2, whose far changes cost $O(e^{-br})$. Each far difference divided by $t^2$ is bounded by $Ce^{-br}$. On compact sets the coefficients involving $v$ converge by uniqueness and local compactness. No angle derivative of $v$ is needed. Hence the limit integrates the mixed coefficient, with the $G$ contribution, relative to $dA_0$, given by
$$
 \frac{p}{2s^2}(S_1:S_2)\,[f-f_n/s-(1+k)v_0/s], \tag{13}
$$
where $v_0$ solves (1) on $P_{d_0}$.

For the local part we may compute this coefficient in normal graph coordinates. To verify this, let $\pi$ denote the pointwise projection of the reference-parametrized graph to $P_{d_0}$ along normal fibers. At zero it is the identity. In the region with line 2 far negative, $\pi_2=0$ identically since only the normal height varies there at the undeformed plane. Also $\pi_1=O(e^r)$ and $\pi_{12}=O(e^{-r})$ by the product bounds used in (12) (the pure normal $u_{12}$ projects to zero). Thus the mixed derivative of pullback of the density differs there from its graph-coordinate derivative by the divergence of the base density times $\pi_{12}$ plus the divergence of the first density variation in angle 2 times $\pi_1$. The latter first variation is $O_y(e^{-(2+\delta)r})$. Globally this discrepancy is an exact form by differentiation of pullback of top forms, or by the coordinate change on each compact disk. More explicitly, use the homotopy formula for the first pullback derivative, $\pi^*(\dot\omega+ d\,\iota_{\dot\pi\circ\pi^{-1}}\omega)$, locally on each compact disk, and differentiate once more. Where $\pi_2=0$ in a neighborhood the boundary terms reduce to the two terms just given, and symmetrically where $\pi_1=0$. The resulting flux across a radius-$r$ circle is $O_y(e^{-\delta r})$. This proves the assertion. The quadratic $G$ term is unchanged since its orders zero and one vanish.

### 5.3. Leading scalar term

Temporarily omit $2/c$ in (3). Write $f,f',f'',f'''$ for the value and normal derivatives at $P_{d_0}$, and $F=f-s f'$ with $s$ held fixed in taking derivatives. Since $H-s$ contributes only $O(|S_1||S_2|)$ in mixed order, the local graph density, up to that contribution, is
$$
 a(w)^2 F(w)+\tfrac12 f|\nabla w|^2
 +s\nabla w\cdot(\nabla f+w\nabla f')
$$
through degree two. This uses the exact cancellation of the square root in $f_n\,dA$ and the gradients at fixed height. For the companion use $F=f$ and omit the last, gradient-linear term. Mixed differentiation gives
$$
 (F'+2sF)W+[F''+4sF'+2(1+s^2)F]U
 + f\nabla J_1\cdot\nabla J_2
 + s(\nabla W\cdot\nabla f+\nabla U\cdot\nabla f'). \tag{14}
$$
The last two gradient pairings in parentheses may be integrated by parts onto $W,U$ with vanishing boundary terms by (10), (12) and decay of $f$. They then have coefficients $O(e^{-br})$. Substituting (10), (12) into the remaining terms leaves, at order $U$,
$$
 F''+2sF'+2c(F-f).
$$
For $F=f-s f'$ this is
$$
 -\lambda F-\Delta f+s\Delta f'-2s^2\Delta f ,
$$
using $f''+2s f'+\Delta f=-\lambda f$ and its ambient normal derivative (the tangential Laplacian differentiates to $-2s\Delta$). For the companion it is $-\lambda f-\Delta f$. Move the tangential Laplacians onto $U$ by integration by parts with the same boundary justification. In the fast term $(F'+2sF)(W+2sU)$ for energy also replace $f''$ by $-2sf'-\lambda f-\Delta f$ and move $\Delta$ onto $W+2sU$. The differentiated estimate in (12) applies.

It follows, after restoring or dividing out constant factors, that the identity has the form
$$
 0=-\lambda\int_P U (f-\beta f')\,dA_0+\mathcal E(f),\quad
 \beta=s\ \text{for energy},\quad \beta=0\ \text{for the companion}. \tag{15}
$$
Here $\mathcal E$ is linear, an integral of bounded linear combinations of $f,f',v_0$ with coefficients $O(e^{-br})$, for any fixed $1<b<2$. There is no $v_0$ for the companion. All coefficients are independent of the center $y$. This description follows directly from (13)–(14) and $H_{12}=(S_1:S_2)/(2s)$. In particular the leading term is independent of $p$.

## 6. A translated test at infinity

We prove that (15) cannot hold for all centers when $\lambda>0$. This step avoids any assumption of spectral separation for surface periods.

In normal coordinates $(x,w)$ about the original plane $P$ put the center at $(y,\eta)$, $y\in P$. Let $\rho=d_P(x,y)$. Then the distance $t$ used in (8) satisfies
$$
 \cosh t=\cosh w\cosh\eta\cosh\rho-\sinh w\sinh\eta .
$$
Use the following two test families, obtained by applying differential operators to the center before setting $\eta=0$.
$$
 E_y=\left.[(\Delta_{P,y}-\sigma^2)^2-\sigma^2]\Phi_\lambda(t)\right|_{\eta=0},
 \qquad O_y=\left.\partial_\eta\Phi_\lambda(t)\right|_{\eta=0}. \tag{16}
$$
Equation (15) holds for both, by differentiation on compact center sets. Derivatives of (8) in the center have the same exponential bounds there, and the bounded inverse in (1) is continuous on the uniform Hölder spaces. In (16) $\Delta_{P,y}$ uses curvature $-1$.

For bounded $w$ both tests and their fixed derivatives in $w$ and local $x$ charts are $O(e^{-a\rho})$ for some $a>1$. For $O_y$ the extra factor is due to $\partial_\eta t=-\sinh w/\sinh t$. For $E_y$, at $\eta=0$ we have $t=\rho+\log\cosh w+O(e^{-2\rho})$. The two leading exponents are $m=-1\pm\sigma$. The radial plane Laplacian $\partial_\rho^2+\coth\rho\,\partial_\rho$ acts to leading order by $m^2+m=\sigma^2\mp\sigma$. Both are killed by the polynomial in (16). When $\sigma=0$ the linear polynomial in $\rho$ multiplying $e^{-\rho}$ is killed to leading order by the squared operator. All expansions differentiate with the indicated orders by the explicit distance formula. Smoothness at $\rho=0$ follows from (8).

For either test $v_0$ at $w=d_0$ also has a bound $C e^{-a'\rho}$ with $1<a'<\min(a,2)$. In (1) the operator is $sc(-\Delta_P+2)$ and the source has the preceding decay. Apply the radial barrier used in (12) about $y$. Constants are independent of $y$ by symmetry. In particular with $R_y=d_P(o,y)$,
$$
 \mathcal E(E_y),\ \mathcal E(O_y)=o(e^{-R_y}). \tag{17}
$$
To establish (17) we keep the full angular dependence of the distance in the estimate below.

For any radial kernel $K(\rho)$ bounded by $Ce^{-a'\rho}$, any $V(x)=O(e^{-r})$, and a ray along which $e^r V(x)$ has a continuous limiting angular profile with value $C_*$ (uniformly on a neighborhood of the ray), one has
$$
 \lim_{y\to\infty\text{ on ray}} e^{R_y}\int_P V(x)K(d_P(x,y))\,dA_P
    =2\pi C_*\int_0^\infty K(\rho)\sinh\rho\,d\rho. \tag{18}
$$
Indeed in polar coordinates at $y$ measured from the outgoing ray,
$\cosh r=\cosh R_y\cosh\rho+\sinh R_y\sinh\rho\cos\theta$.
For fixed $\rho$, $e^{R_y-r}$ tends to $(\cosh\rho+\sinh\rho\cos\theta)^{-1}$ and is at most twice that function. Its limiting angular average is one by the elementary Poisson kernel integral. Directions viewed from $o$ converge uniformly to the ray for fixed $\rho$. First average angularly and then apply dominated convergence in $\rho$, proving (18). For (17) take the absolute majorant $C e^{-br} e^{-a'\rho}$ from (15) and the estimates following (16). Apply (18) with $V=e^{-br}$, whose limiting profile vanishes since $b>1$.

We compute the radial masses (omitting $2\pi$) in (18). Let $M_E(w),M_O(w)$ denote the integrals against $\sinh\rho\,d\rho$. The eigenfunction equation in ambient normal coordinates and the vanishing radial boundary flux give
$$
 M''+2\tanh w\,M'+\lambda M=0.
$$
The even mass has $M_E'(0)=0$. At $w=0$, write $D=\partial_\rho^2+\coth\rho\,\partial_\rho$ and $u=\Phi_\lambda(\rho)$. Its mass up to radius $L$ is
$$
 \sinh L\,[(D u)'(L)-2\sigma^2u'(L)]
 +(\sigma^4-\sigma^2)\frac{\cosh(\sigma L)-1}{\sigma^2}.
$$
In fact $Du=-\lambda u-\coth\rho\,u'$ by the three-dimensional radial equation. With $C=\coth L$, $A=\cosh(\sigma L)$, $B=\sinh(\sigma L)/\sigma$, the displayed mass simplifies exactly to
$$
 \lambda+3(C^2-1)(A-CB).
$$
This tends to $\lambda$ also at $\sigma=0$, where $A=1$, $B=L$. For the odd mass substitute $\cosh t=\cosh w\cosh\rho$ in the integral of $-\sinh w\,\Phi'_\lambda(t)/\sinh t$. We obtain
$$
 M_E(w)=\lambda\frac{\cosh(\sigma w)}{\cosh w},\qquad
 M_O(w)=\tanh w\,\Phi_\lambda(|w|)
       =\frac{\sinh(\sigma w)}{\sigma\cosh w}. \tag{19}
$$
Their Wronskian is $\lambda/\cosh^2 w$, including $\lambda=1$ by continuity. Thus at least one of $M_E-\beta M_E'$ and $M_O-\beta M_O'$ is nonzero at $d_0$.

Apply (18) with $V=U$ along a ray strictly inside the first exterior arc. By (11) we have $C_*>0$. Recall $dA_0=c^{-1}dA_P$. Multiplying (15) by $e^{R_y}$ and using (17) gives for **both** masses
$$
 0=-2\pi c^{-1}\lambda C_* (M(d_0)-\beta M'(d_0)),
$$
contradicting (19). Hence $f$ has no positive Laplace mode. The constant mode was removed in §2, so completeness on the closed manifold proves $f=0$. This proves both theorems.

## 7. Scope and checks

The construction takes finite covers of the **parameter surfaces** and keeps the ambient manifold fixed. Small nonzero bends are essential. Only after taking the large-cuff limit at fixed angles do we send the angles to zero. The estimates allow the upper dilatation bound in §1 because the reference errors can be made arbitrarily small in this order. The scalar theorem uses a distinct family of test surfaces from a family restricted to totally umbilic representatives. Nothing here gives the missing TT injectivity or a corresponding switch construction at a variable-curvature metric.

The supplementary verifier checks algebraic identities in the proof, including the mixed graph terms and the radial mass calculation. Arguments about existence, separability, convergence, elliptic equations and marked representatives require the mathematical proof. No numerical enclosure of a finite sample of spectra is used as a substitute for those arguments.
