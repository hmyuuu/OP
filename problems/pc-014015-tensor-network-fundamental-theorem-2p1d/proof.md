# One tetrahedron and a regular surface suffice for a fiber 2-functor classification

**PC-14015 (PC-014015) • Fixed-point tensor-network theorem**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Work over the complex numbers with finite, bosonic, internal symmetries. Use the following version of “a suitable class” in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014015/).

* The lattice has a vertex spin and a link spin, with local parallel-transport and flatness constraints. The symmetry is the full fusion 2-category of matrix kernels for a fixed transitive pointed-module presentation, as in §2. Fix the identification with the specified symmetry throughout. Different realizations of the microscopic symmetry are not additional phase labels.
* The tensors copy the vertex spins, write one link spin deterministically from its two endpoints, and attach an **arbitrary** oriented triangle phase. The link table has to produce legal configurations. Neither the table nor the phase is supplied with virtual symmetry data. We compare states on connected, closed, ordered triangulated oriented surfaces. A single ordering of the abstract tetrahedron boundary suffices for the local tests.
* Phase equivalence means bounded-depth, bounded-range local unitary circuits on bounded-valence lattices, each gate preserving the constraint space and commuting there with the symmetry. The circuits may leave the tensor class between endpoints. Neutral product ancillas of bounded local dimension are allowed. Equality of states and phase equivalence are two different relations.

**Theorem.** For every group-theoretical fusion 2-category
$\mathcal C=\mathcal C(G,H,\pi,\psi)$, the following hold in this realization.

1. Two tensors give the same rays iff their link tables agree and their triangle phases differ by a virtual edge gauge. This fundamental theorem already holds with equality tested just on the tetrahedral sphere.
2. Invariance on that sphere under a single explicit surface, divided by its vacuum eigenvalue, implies invariance on every closed surface under the full symmetry. It forces a complementary subgroup $K$ and a trivialization of $\pi|_K$. Both are recovered from physical amplitudes. There is a corresponding virtual module functor.
3. The induced map
   $$
   \frac{\{\text{symmetric states in this class}\}}
        {\text{gatewise symmetric finite-depth circuits}}
       \ \longrightarrow\
   \frac{\{\text{fiber 2-functors }\mathcal C\longrightarrow 2\mathrm{Vect}\}}
        {\text{monoidal 2-natural equivalence}}
   $$
   is bijective. It also suffices for the lower bound to have circuits on an unbounded sequence of large regular triangulated tori. Every representative is short-range entangled in the ambient tensor product and has a symmetric commuting-projector parent with unique ground state and uniform gap on the physical space.

This includes empty cases within this family. By [Décoppet–Yu, Theorem 4.1.3](https://arxiv.org/pdf/2306.08117), **every fusion 2-category admitting a fiber 2-functor has such a presentation**. Thus the construction covers the entire nonempty target of the problem, including mixtures and non-invertible examples. If one defines the class of marked symmetry realizations by requiring a full kernel presentation, a non-group-theoretical category has no realization in the class and no fiber functor. The former emptiness is by definition. We prove no independent lattice no-go theorem for other realizations of those categories.

This is an exact classification for the class just specified. It makes no claim of completeness for arbitrary gapped paths, generic higher TNS, arbitrary actions by subcategories, or even all tensors on the same Hilbert space. In particular we do not require or prove 2-injectivity in the sense of [Delcamp–Kjær, §§3.4–3.6](https://arxiv.org/pdf/2611.12658). For context compare [Molnár et al., §§VI–VII](https://arxiv.org/pdf/1706.07329) and [Cirac et al., §3.1](https://arxiv.org/pdf/1903.09439).

## 2. Fixed symmetry, before choosing any state

### 2.1 Cochains and the categorical input

Write phases additively in $\mathbb T=\mathbb R/\mathbb Z$, with $[a]=\exp(2\pi i a)$ when acting on vectors. For a finite left $G$-set $Z$, use homogeneous cochains
$$
 f(u_0,\ldots,u_n;z)=f(gu_0,\ldots,gu_n;gz),\qquad u_i\in G,\ z\in Z.
$$
Write $d$ for alternating deletion starting with plus. These are cochains of the action groupoid. An ordinary homogeneous group cochain ignores $z$. We use normalized categorical cochains (zero on adjacent repetitions), allowing unnormalized tensor tables. Normalization does not affect cohomology. The usual normalization proof splits off the degenerate simplices by the successive degeneracy contractions. Equivalently one may use unnormalized cochains throughout and retain the unit isomorphisms. Positive real factors in multiplicative groupoid data can be discarded up to equivalence, since after logarithms real cohomology in positive degrees vanishes by averaging the extra first vertex.

Take $X=G/H,\ o=H,\ d\pi=0,\ \deg\pi=4$. Fix a 3-cochain $\Gamma_X$ with
$$
 d\Gamma_X=\pi,\qquad \Gamma_X|_{(H;o)}=\psi .
 \tag{1}
$$
Here restriction evaluates on tuples in $H$ at $o$. We recall a construction that will also be used for other transitive $Z=G/L$. Choose $s(z)L=z,\ s(L)=1$. At $L$ put $r(u)=u s(u^{-1}L)\in L$, a left $L$-equivariant retraction. For two vertex maps $a,b$ let
$$
 P_{a,b} f(u_0,\dots,u_{n-1})
 =\sum_{i=0}^{n-1}(-1)^i
 f(au_0,\ldots,au_i,bu_i,\ldots,bu_{n-1}).
$$
Here $au$ denotes $a(u)$. Paired faces cancel, giving
$dP+Pd=b^*-a^*$. At the basepoint use $r^*\psi+P_{r,\mathrm{id}}\pi$ and extend by equivariance. This proves (1) and also proves that restriction to one stabilizer induces an isomorphism in cohomology. On free orbits every positive-degree cocycle is therefore exact. For cochains on unconstrained tuples the contraction $If(u)=f(1,u)$ satisfies $dI+Id=1$ in positive degrees.

We spell out the categorical input to specify the symmetry and to fix variance. We use the pointed Morita description in [Décoppet–Yu, §§3.1–3.2 and proof of Theorem 4.1.3 and Corollary 4.1.4](https://arxiv.org/pdf/2306.08117). For the lattice use of module functors compare [Delcamp–Tiwari, §§3.3–3.6](https://arxiv.org/pdf/2301.01259). Here are the details of the dictionary used below.

* For $\mathcal D=2\mathrm{Vect}_G^\pi$, the module $\mathcal M_X$ of right modules for the subgroup algebra has one simple object per $x\in X$, with diagonal endomorphism categories $\mathrm{Vect}$ and zero off the diagonal. Indeed a graded module is transported freely along the right $H$-orbits of grades, hence determined on one grade per coset. Left multiplication permutes these simples. After choosing identifications, the remaining comparison for three successive group elements is a scalar. Its pentagon on four elements is (1), with the convention that the alternating product of the five face comparisons is the pentagonator. Restriction at the base simple is the subgroup algebra comparison. One can equally construct this module from (1) by permutation on the summands of $2\mathrm{Vect}^{X}$, identity pair comparisons and those scalar triple modifications. A change of pair comparisons adds a coboundary.
* A module functor $X\to Z$ is a matrix of finite semisimple categories. Its simple labels form a finite $G$-set $P\to X\times Z$ with source and target maps $s,t$. In bases of the simple lines the comparison for pairs of transports is a scalar cochain $c$ on $P$ with
  $$
  dc=t^*\Gamma_Z-s^*\Gamma_X. \tag{2}
  $$
  To see this, a linear 2-functor out of a direct sum of copies of $2\mathrm{Vect}$ is specified by the images of the rank-one generators. Equivariant transport gives equivalences between entries, hence permutations on simple labels. Comparing the two parenthesizations of three transports gives the four scalars $c_{123}-c_{023}+c_{013}-c_{012}$, with the target and source triple comparisons on opposite sides. This is (2). Conversely these data define the functor by linear extension. We orient the pair comparison to give (2). For a transformation between two such matrices with the same endpoints, the entries are vector spaces between simple labels with transport intertwining the comparisons. In particular its projective transport multiplier is the difference of the two $c$'s in the corresponding order. Modifications are intertwining linear maps. Composition of functors takes the fiber product of simple sets over the intermediate spin and adds $c$'s, by matrix multiplication with direct sum and Deligne product. These constructions include direct sums and all semisimple entries.
* With products in traversal order (first $P$, then $Q$), the endokernels of $X$ give $\mathcal C$. Indeed tensoring right modules on the right by a bimodule composes in this order. The inverse evaluates a module endofunctor at the free module, whose left algebra action induces the other bimodule action. Extension back agrees on free modules and hence on their separable summands. The physical operators below act on kets in traversal order, $T_{P Q}=T_Q T_P$, i.e. a right action. The fiber will be a **left** action by precomposition.
* The precise form of the cited classification we need is that fibers correspond to module equivalence classes of $\mathcal M_Y$, $Y=G/K,\ d\Gamma_Y=\pi$, for which $X\times Y$ is a free transitive diagonal $G$-set. Indeed under pointed Morita transport a fiber gives the module $\mathrm{Fun}_{\mathcal D}(\mathcal M_X,\mathcal M_Y)\simeq 2\mathrm{Vect}$. That the second module must come from a subgroup algebra, and the exact factorization criterion, are the substantive inputs from the cited theorem. Conversely in the free transitive case the equivalence to $2\mathrm{Vect}$ follows directly by evaluation at a single pair, using (2) and unique transport. Precomposition gives the fiber via $\mathrm{End}(2\mathrm{Vect})\simeq 2\mathrm{Vect}$ for linear endofunctors. Equivalence of the second modules is precisely an equivariant bijection of the simple sets matching the triple cochains up to an equivariant coboundary. In fact an equivalence is a permutation matrix with rank-one entries, so this follows in both directions from (2).

Thus there is no need to choose a sign convention for a separately tabulated conjugation correction. All transports below use $dP+Pd=b^*-a^*$. In particular $K$ acts freely transitively on $X$, $H$ acts freely transitively on $Y$, and $G=HK,\ H\cap K=1$ are equivalent descriptions of the free transitive condition on the product (with both actions as stated).

### 2.2 Physical action

On a closed oriented triangulation with vertex ordering, basis configurations have $q_i\in X$, $d_{ij}\in G$, with $d_{ji}=d_{ij}^{-1}$ and
$$
 q_i=d_{ij}q_j,\qquad d_{ij}d_{jk}=d_{ik}.
 \tag{3}
$$
We distinguish the link $d_{ij}$ from the cochain differential $d$. These local constraints define the physical Hilbert space inside a tensor product. For each face use local frames $d_{ij}=u_i^{-1}u_j$, and denote the ordered face orientation by $\epsilon_{ijk}=\pm1$. For a homogeneous cochain the auxiliary label at the face is $u_i q_i$, independent of $i$. Write $\int$ for the signed sum on triangles. The integral of an edge coboundary is zero.

For $P:X\to X$, preserve the links, sum over parallel simple labels $p_i=d_{ij}p_j$ with $s(p_i)=q_i$, output $t(p_i)$, and use weight
$$
     \left[\int c(u_i,u_j,u_k;u_i p_i)\right]. \tag{4}
$$
This is a local tensor contraction. Frame independence follows by equivariance. The diagonal identity kernel acts as identity. Stacking gives the composition above since the intermediate parallel spins are summed exactly once. The adjoint reverses endpoints and negates $c$.

For clarity, the same prescription includes lines and points. Cut the sheet into triangulated regions, using a parallel simple on each side of a seam. For a seam oriented with label $p$ on its left and $r$ on its right, contract transport from its end back to its start in the matrix entry of the line, with
$L_{01} L_{12}=[c_r(012)-c_p(012)]L_{02}$
in a common frame. Use the branching order for the transport matrix on an edge. When following a seam against that order use its inverse, with the dual convention on the opposite oriented line. In particular one does not replace an inverse transport by an unrelated comparison on a reordered simplex. At junctions contract the equivariant intertwiners. This is exactly the matrix naturality comparison above with this orientation. The equation is consistent by (2), since the two endpoints of the kernels coincide along a seam. For example, expanding the left region by the ordered triangle replaces seam edge 02 by 01 and 12. Its transport contributes the indicated difference, cancelling the change of sheet triangles. Subdividing a region in a changed frame contributes its target minus source triple comparison by (2). This last covariance will be used explicitly below. On a fixed lattice the transport and intertwiner rules give the line compositions and point compositions by ordinary matrix contraction.

For trivial holonomy write globally $d_{ij}=u_i^{-1}u_j,\ q_i=u_i^{-1}x$. At fixed $u$ the physical block is indexed by $x\in X$. Put
$$
 B_x(u)=\int \Gamma_X(1,u_i,u_j,u_k;x),\qquad
 B(u)=\mathrm{diag}([B_x(u)]) .
$$
Applying $dI+Id=1$ to (2) shows that (4) is
$$
       B(u)\,N_P\, B(u)^{-1},\qquad
       (N_P)_{x',x}=\#P_{x,x'} .                       \tag{5}
$$
In detail, a parallel label is a single label in this frame. On a face $c=I(dc)+d(Ic)$, and the edge terms cancel. This calculation also works with seams. Trivialize the seam vector spaces by transport to the common frame 1. The extra edge factor from $L_{1i}L_{ij}L_{1j}^{-1}$ has exponent $Ic_r-Ic_p$, cancelling the two residual edge terms. The remaining network is the contraction in frame 1, independent of $u$. Its matrix is invariant under simultaneous $G$-translation of source and target, by transporting all labels together (equivalently change the common frame in the calculation). Indeed $B_{gx}(gu)-B_x(u)$ is independent of $x$ by (1) on $(1,g,gu_i,gu_j,gu_k)$ and edge cancellation. Thus all row sums of the remaining matrix are constant.

The invariant ray condition we use is the vacuum eigenvalue condition, i.e. the scalar is this common row sum for a closed network. For a surface it is $|P|/|X|$. The regular test surface has $P=X\times X\times G$ with diagonal action. Use any solution of (2), which exists since the action is free. Parallel labels require trivial holonomy. On that sector $N_P=|G|\,\mathbf 1\mathbf 1^t$, where $\mathbf 1$ is the all-ones column. Dividing by $|G||X|$ therefore gives an orthogonal projector. Its range consists exactly of the vectors supported on trivial holonomy with
$$
              [ -B_x(u)]\,\Psi(u,x)\ \text{independent of }x .
              \tag{6}
$$
Here $\Psi(u,x)$ is the amplitude in the physical basis, so $\Psi(gu,gx)=\Psi(u,x)$. Equation (5) proves the equivalence with the full vacuum condition. In particular the test is independent of the state ansatz.


## 3. Fundamental theorem and extraction

The unknown tables are $D:X^2\to G$ and $F:X^3\to\mathbb T$. Form
$$
 |\Psi_{D,F}\rangle=|X|^{-|V|/2}
 \sum_{q\in X^V}
 \left[\int F(q_i,q_j,q_k)\right]
 |q\rangle\, |(D(q_i,q_j))_{i<j}\rangle .
 \tag{7}
$$
All assignments must obey (3). This is a two-dimensional TNS with physical copies at vertices, deterministic physical readout on edges and a scalar face tensor. For example, use a COPY tensor at each vertex, an edge tensor reading the two copies and passing the pair to both incident faces, and a face tensor on its three pair legs with the indicated phase on compatible pairs and zero elsewhere. These structural tensors and zero entries are fixed. For negative orientation take the complex conjugate of the phase. The virtual dimensions are independent of system size. Initialization in uniform vertex superpositions, controlled link writes and diagonal face gates prepare (7) in bounded depth by coloring the bounded-degree conflict graphs. This preparation uses the ambient product space.

### 3.1 Equality

All vertex strings occur. Equality on the tetrahedral sphere first gives identical link tables. The ratio of the two nonzero coefficients at a four-tuple is
$[d(F'-F)(q_0,q_1,q_2,q_3)]$, for the boundary orientation. For a constant tuple this ratio is 1, so a ray ambiguity disappears. Hence $F'-F=dL$, by inserting $o$ as first vertex. Conversely this changes each face by signed edge factors $[L(q_i,q_j)]$ that are diagonal on its virtual pair legs, inverse on the neighboring face. This is the claimed gauge and proves equality on all closed surfaces. On an open patch exactly the boundary factors remain.

### 3.2 The support forces an exact factorization

For every tuple, (3) implies
$$
       D(q,q')=s(q)^{-1}s(q'),\qquad
       s(q)=D(o,q),\quad s(o)=1,\quad s(q)q=o .
       \tag{8}
$$
This follows by using a triangle with first spin $o$, including repeated spin values. Thus $S=s(X)$ is a transversal for $H\backslash G$, containing 1. Here no closure under multiplication was required. In particular every term of (7) has trivial holonomy.

Take a tetrahedral tuple with frame $u_i=s(q_i)$ containing $1$ and an arbitrary $a\in S$. Its $x=o$ component is nonzero. By (6) the component at $x'=b^{-1}o$ is nonzero for every $b\in S$. The vertex with frame 1 now has spin $b^{-1}o$, hence representative $b$. The link from there to the vertex of frame $a$ forces that vertex's representative to be $ba$. Thus $S$ is closed under products. Finiteness makes it a subgroup $K$, automatically a complement. Conversely for a complement, (7) has support exactly on pure links with all $d_{ij}\in K$, with **all** parallel $X$-spins allowed there. In a frame with $u_i\in K$, changing $x=o$ to $k^{-1}o$ is precisely replacing the representative tuple by $ku_i$.

### 3.3 The phase forces a trivialization

Transfer $F$ to the table $f(u_i,u_j,u_k)=F(u_i^{-1}o,u_j^{-1}o,u_k^{-1}o)$ on $K$. It is still arbitrary. On the tetrahedral sphere (6) now says
$$
 df(ku)-df(u)=
  d(I\Gamma_X)(u;k^{-1}o)-d(I\Gamma_X)(u;o)
 =\Gamma_X(ku;o)-\Gamma_X(u;o).
$$
The last equality uses (1), so the two $I\pi$ terms cancel. Consequently
$$
           \omega(u)=\Gamma_X(u;o)-df(u),\qquad u\in K^4       \tag{9}
$$
is left $K$-invariant and $d\omega=\pi|_K$. The formula uses exactly the gauge-independent four-spin amplitude in §3.1. Conversely if (9) is invariant, the triangle table
$$
 f(k\,\cdot)-f-I\Gamma_X(\,\cdot\,;k^{-1}o)+I\Gamma_X(\,\cdot\,;o)
$$
is closed on unrestricted $K$-tuples, hence an edge coboundary. This is the virtual pull-through on a patch. Integration gives (6) for all surfaces. In passing between frames use the common shift of $B$ established in §2.2. Every solution $\omega$ occurs, since one may take
$$
           f=I\big(\Gamma_X(\,\cdot\,;o)|_{K}-\omega\big).
           \tag{10}
$$
The insertion here is on tuples, so no equivariance of the primitive is needed. In particular before phase equivalence the exact gauge classes are parametrized by actual trivializing cochains in the unnormalized complex and actual embedded complements.

### 3.4 Where the fiber acts

Set $Y=G/K,\ z=K$, extend $\omega$ to $\Gamma_Y$ as in §2.1, and consider the one-simple-per-entry matrix $J:X\to Y$ on the free orbit $X\times Y$. Solve $dc=\Gamma_Y-\Gamma_X$ there. At $(o,z)$ on tuples in $K$, $d(c+f)=0$. By insertion, $c+f$ is an edge coboundary there. Its primitive extends equivariantly to all pairs by first extending arbitrarily on the remaining tuples at $(o,z)$, then translating freely. Hence one can choose $c=-f$ on that slice exactly. For unnormalized data one can equivalently first perform the cohomological normalization by the symmetric gates in §4.1, or keep unit comparisons through this construction.

The restriction of the conjugate kernel weight with all output spins fixed to $z$ is exactly the amplitude in (7) on a simply connected patch with legal links in $K$. In fact the same holds on the whole closed surface. Parallel constant $z$ forces links in $K$, and parallel $X$-spins then force trivial holonomy because $K$ acts freely on $X$. Frames $s(q_i)$ take the common pair to $(o,z)$. Thus the bra of (7) is the fixed-output row of $J$, up to normalization. This explains the precomposition convention for fibers. Acting instead on kets takes adjoints, which are also available in the symmetry.

Here is the open-patch pull-through for an arbitrary surface $P$. Simple labels of $P J$ are triples $(x,p,y)$ with $s(p)=x$ and $y\in Y$, the intermediate spin being $t(p)$. The comparison of $P J$ minus that of $J$ is
$$
       b=c_P(p)+c_J(t(p),y)-c_J(x,y).
$$
The tuple arguments were suppressed. By (2), $db=0$. The triple action is free since it projects to $X\times Y$. Each orbit contains exactly one triple over $(o,z)$. Denote the orbit index by $m$. Choose an equivariant edge primitive $l$ with $dl=b$, for instance insert the unique group element taking that orbit's representative to the given triple as first tuple entry. On a connected patch with constant output $z$, parallel triples over a given parallel pair are exactly one choice per $m$. Indeed the group element carrying the base pair to the local pair is unique at every vertex and parallel transport relates those elements along links. The ratio of the corresponding weights is $[\int_{\partial}l]$. Thus the virtual action splits into copies of the original tensor with boundary leg changes and a single transmitted simple label $m$. The category of copies is $\mathrm{Vect}^{\{p:s(p)=o\}}$.

This computation is natural on seams. After these edge changes their projective multipliers cancel, leaving ordinary transport on the free pair orbit. Evaluating at $(o,z)$ yields a matrix of vector spaces, and point operators yield the linear maps of those entries. Equivalently evaluation there gives the equivalence
$\mathrm{Fun}_{\mathcal D}(\mathcal M_X,\mathcal M_Y)\simeq 2\mathrm{Vect}$
by first subtracting $c_J$ and then transporting along the unique arrows from the base pair. For two stacked sheets the simultaneous and successive splittings have matching copies by this same transport. Their edge primitives differ by a closed 1-cochain on a free orbit, hence by endpoint basis changes. Take the tensorator and its modifications by transporting precomposition through the evaluation equivalence, using the counit to identify a split matrix with the original one. For three or more factors both ways of contracting adjacent evaluation and inverse-evaluation pairs agree by naturality and the triangle identities, with the ordinary associativity of matrix composition. This supplies coherence without treating arbitrary endpoint phases as independent invariants. Changing the extension or the primitive gives equivalent data by the stabilizer restriction and free-orbit calculations. The virtual action so obtained is precisely the fiber in §2.1.

## 4. Realizing label equivalences and symmetric parents

### 4.1 A coboundary and a change of basepoint

At fixed $K$, if $\omega'=\omega+d\lambda$ with $\lambda$ left $K$-invariant, then $f'=f-\lambda$ up to edge gauge. On each triangle $\lambda$ depends only on the links, via $(1,d_{ij},d_{ik})$. Extend it arbitrarily off the $K$ links. Such phase gates individually commute with all symmetry operators since those preserve links. These gates also implement normalization of $\omega$ if necessary.

A frame change with fixed multipliers $r_i\in G$ is
$$
  u_i\mapsto u_i r_i^{-1},\qquad
  q_i\mapsto r_i q_i,\qquad d_{ij}\mapsto r_i d_{ij} r_j^{-1}.
  \tag{11}
$$
Dress the basis permutation by the phase
$\int P_{\mathrm{id},R}\Gamma_X(\,\cdot\,;x)$, where the upper vertex on each prism is $R u_i=u_i r_i^{-1}$ and $x=u_iq_i$ locally. This formula works with different frames on different triangles. The prism identity uses vertexwise choices, which agree on shared edges. For one changed vertex this is a star gate. It commutes with (4) since the change of its sheet weight is the integral of $P dc$, exactly the outgoing dressing minus the incoming dressing. With lines included, put $m=c_r-c_p$ along a seam with $p$ on the left. On a positively followed edge $ij$, use the transport comparison twice to get
$$
 L_{i i'}L_{i'j'}L_{j j'}^{-1}
   =[m(i,i',j')-m(i,j,j')] L_{ij}=[Pm(ij)] L_{ij}.
$$
The primes denote upper vertices. This cancels the remaining edge terms $Pc_p-Pc_r$ from the two regions. On a negatively followed edge use the inverse identity. Vertical transports cancel at the intertwiners. These computations apply on all holonomy sectors. All local phases can be extended diagonally to illegal inputs, and the permutation preserves legality in both directions.

Apply the single-vertex gates once at each vertex in boundedly many colors. The resulting phase may differ from the simultaneous prism by a link-only circuit. Indeed, on each base triangle the two prism chains have the same top and bottom and differ on side rectangles by corresponding differences of edge prisms. Fill these differences successively on edges and faces by coning in the full tuple complex, with consistent shared-edge choices. Concretely for the difference $Q$ of the two chain homotopies, $\partial Q+Q\partial=0$, construct $S$ with $Q=\partial S-S\partial$ by filling the cycle $Q\sigma+S\partial\sigma$ at each step, using the first lower vertex of $\sigma$ as cone point. This is equivariant and local. After summing, the difference evaluates $d\Gamma_X=\pi$ on the face fillings, independent of $x$. One can therefore implement exactly the simultaneous prism by symmetric gates.

For constant $r_i=h\in H$, write $R_h u=u h^{-1}$ and $a_h u=h u h^{-1}$. The new table has $K'=hKh^{-1}$, $f'(a_h u)=f(u)+P_{\mathrm{id},R_h}\Gamma_X(u;o)$. Substituting into (9) gives
$$
                a_h^*\omega'=\omega+P_{\mathrm{id},R_h}\pi|_K .
                \tag{12}
$$
This is precisely basepoint transport, modulo a coboundary. To check, keep $Y$ fixed and change $z$ to $hz$. The new restriction on the conjugate subgroup, pulled back by $a_h$, is $\Gamma_Y(u h^{-1};z)$. Subtracting the old restriction gives $P\pi+dP\Gamma_Y$. Since $H$ is transitive on $Y$, this treats every basepoint change. By §2.1 these moves and coboundaries exhaust fiber equivalences, without dividing by automorphisms of the specified symmetry. This proves surjectivity and the circuit upper bound.

### 4.2 Parent Hamiltonian

Penalize each link outside $K$ by its diagonal projector. At vertex $i$, let $E_i$ test that all incident links are in $K$. On $E_i$, average (11) for a single $r_i=k\in K$ with phase the change of the integrated $F$ on its star. Call this average $A_i$, extended by zero off $E_i$. Use vertex penalty $E_i-A_i$. The change of $F$ is the ratio of final and initial coefficients of the diagonal phase circuit. Thus these averages are conjugates by one diagonal circuit of averages of honest star permutations. At distinct vertices the permutations commute by left and right multiplication, and every link membership test is preserved. This proves all penalties are commuting projectors.

For symmetry, first take normalized $\omega$ and the normalized $f$ from (10). On the legal star with $E_i=1$ choose a frame with all its vertices in $K$, possible by flatness. Express the initial local spins with common label $o$ by left multiplying that frame by a common element of $K$. The table change on the star is $P df$ integrated over the star, since the outer boundary is fixed and the side prisms there are degenerate. By (9) it is the dressing in (11) minus $P\omega$. The latter is link-only by left invariance. Thus each update on the tested subspace is symmetric. For arbitrary $f$, edge gauge drops out of the integrated change, and changing $\omega$ by $d\lambda$ conjugates the updates by the symmetric link gates of §4.1. Indeed every incident triangle in a tested update has all links in $K$ before and after it. This proves the claim without a normalization assumption on the tensors.

When all links are in $K$, (3) and the free transitive action on $X$ force the unique links of (7) for each vertex assignment. The independent star permutations act transitively on those assignments, so the common zero space has dimension one, with vector (7). In units of the projector penalties the gap is at least one whenever there are excitations. This assertion concerns the constrained Hilbert space. There is also an ambient unique gapped parent by conjugating a product parent by the preparation circuit, with no symmetry assertion about illegal sectors.


## 5. Circuit lower bound

We give a finite-system argument. All depths, ranges and enlargements below are bounded independently of system size. Use tori with a regular triangular mesh, large embedded disks and connected exteriors of small disks. Equivalence on the full lattice family implies equivalence there. Each local gate is an ambient unitary supported on a bounded patch preserving the legal space, commuting on it with the symmetry. The proof only needs commutation with the regular test. We allow ancillary registers with trivial action, initialized and returned in fixed products (absorb changes of these products into on-site gates).

### 5.1 Lift a gate, retaining locality

Use the trivial-holonomy cover with variables $u_i\in G$ and a single external index $x\in X$. Simultaneous left translation on $u,x$ is redundant. Each physical orbit has size $|G|$ on this cover. Pulling amplitudes back and dividing by $\sqrt{|G|}$ is an isometry to invariant functions.

For a local gate choose a slightly larger disk with a collar untouched by the gate. Outside the disk the links and $q$'s do not change. Every legal output has trivial holonomy since generators can be taken outside. Given an input frame, lift the output uniquely by fixing the exterior frames, since parallel transport from the exterior determines all remaining frames and is path independent. The common $x$ is unchanged. This defines a block diagonal lifted gate $U_x$. More explicitly, fix exterior frames and $x$. Interior frames parameterize exactly the legal fillings with those exterior physical data in the pure sector, including crossing links as part of the filling. Distinct interior frames give distinct fillings by connectivity to the exterior. The physical gate is unitary on this block since it and its inverse fix the exterior and preserve legality. Its matrix elements involve only the affected spins, with delta functions on untouched spins and links. In the frame variables the latter fix the exterior frames and impose only local tests inside and across the collar. Thus $U_x$ is local, the lift respects products on pulled-back vectors, and
$$
                   U_{gx}=L_g U_x L_g^{-1}                 \tag{13}
$$
with $L_g$ simultaneous left translation of all frames. The same argument applies with ancillary indices.

For fixed exterior frames, distinct choices of $x$ give distinct physical exterior spins. Together they include the whole block on which the regular projector averages $x$ at fixed links. Hence commutation with that projector is valid on the cover even before restricting to invariant functions. After removing the phases in (5), a block diagonal matrix commutes with the all-ones matrix exactly when all its diagonal blocks coincide. Writing $\mathcal B_x$ for the diagonal circuit with exponent $B_x$, we obtain a **single local unitary**
$$
                       W=\mathcal B_x^{-1} U_x\mathcal B_x
                       \quad\text{independent of }x.        \tag{14}
$$
The conjugation enlarges support only by incident faces. Overlapping enlarged supports cost at most a bounded recoloring of each layer since separated lifts commute and the original gate supports can be taken disjoint within a layer. For an original layer the lifted disjoint gates commute as well because their two orders have the same matrix elements by uniqueness of the lift with common exterior frames, using a site outside both disks. Thus the circuit lift is bounded depth.

By (13) every $W$ commutes with
$$
               \mathcal B_{gx}^{-1} L_g\mathcal B_x .
               \tag{15}
$$
This operator is the same for **any** module set and common spin used to define the two diagonal circuits with the same $\pi$. Indeed the exponent on input $u$ is $B_x(u)-B_{gx}(gu)$. Alternating deletion on $(1,g,gu_i,gu_j,gu_k)$ gives $\int\pi(1,g,gu_i,gu_j,gu_k)$ after edge cancellation. This independence will allow us to turn (15) into an on-site action for the unbroken subgroup.

### 5.2 Separate the branches

Remove $\mathcal B_x$ on the cover. By (6) the resulting vector is independent of $x$, with equal-norm nonzero branches on configurations with all $u_i$ in a common left coset $aK$. Indeed the support condition is $u_i^{-1}u_j\in K$ and the lattice is connected. Each normalized branch is a product of uniform coset superpositions dressed by a bounded-depth diagonal circuit, by (7) and the definition of $B_x$. In particular distant local observations in a single branch factor exactly. Equation (15) permutes the branches by left translation.

Suppose a circuit carries state 1 to state 2. Its product of $W$'s carries the sum of input branches to the sum of output branches. Each input branch must separately go to a vector supported on a single output coset. Here are the details.

* The projector testing an output coset mismatch at any two sites has expectation zero. Pull it back through the circuit. Off-diagonal matrix elements between distinct input branches vanish because some site is outside both enlarged supports and the input coset supports there are disjoint. Positivity therefore gives zero expectation for each transformed branch separately.
* In a transformed branch the coset observations at two sufficiently distant sites are independent, and they agree with probability one. Their distributions are thus the same point mass. The other pair tests make that coset common to every site.

This yields an equivariant map of transitive $G$-sets $G/K_1\to G/K_2$. The two sets have the same size $|H|$, so it is bijective. Projection of the equality of the sums then gives equality of matched normalized branches up to phase. In particular the image of the $K_1$ branch is $hK_2$ for some $h\in H$, with $K_1=hK_2h^{-1}$. Compose on the output with (11) for this $h$. Its lifted right multiplication takes $hK_2$ to $K_1$. By (12) this only changes the representative of the output fiber. We may now compare the two branches on the same subgroup $K$.

### 5.3 Remove the common anomaly

Use $Y_1=G/K$ with $\Gamma_{Y_1}|_{(K;z)}=\omega_1$, after normalization via §4.1. Conjugate all $W$'s by $\mathcal B^{Y_1}_z$ on the left and its inverse on the right. By (15) and $kz=z$, each resulting local gate commutes with **on-site** $L_k$ for $k\in K$. On the $K$ branch, using $x=o$, the two endpoint triangle tables become
$$
 f_j-I\Gamma_X(\cdot;o)+I\Gamma_{Y_1}(\cdot;z)
     = I(\omega_1-\omega_j)
       \quad\text{up to an edge gauge},\qquad j=1,2 .
$$
This follows from (10). Thus a gatewise $K$-symmetric circuit would carry the uniform product on $K\subset G$ to the group cohomology state with cocycle $\alpha=\omega_1-\omega_2$. The full intermediate on-site space can still be $\mathbb C[G]$ with neutral ancillas.

### 5.4 Finite disk lemma

We prove the required obstruction, to avoid assuming a classification of 2D phases. The endpoint argument is related to the boundary index approach, e.g. [Sopenko, §3](https://arxiv.org/pdf/2101.00801).

**Lemma.** If gatewise on-site $K$-symmetric circuits of bounded depth and range do the transformation just described on arbitrarily large such tori, then $\alpha$ is a group coboundary.

Choose a left $K$-equivariant retraction $p:G\to K$ by choosing one representative per left $K$-orbit including 1. Define $D$ on the full space by the diagonal exponent $\int\alpha(1,p(u_i),p(u_j),p(u_k))$. Write $v$ for the product input, and $C$ for the hypothesized circuit. Then $D^{-1}C\,v=v$ up to phase. Take a large disk $R$ with a simple boundary and two well-separated arcs (one can use a large square with the mesh diagonals). Keep only the gates of $C$ wholly inside it and only the triangles of $D$ inside it. The vector
$$
                 \eta=E v,\qquad E=D_R^{-1} C_R
$$
is exactly product with the original factors away from a fixed-width boundary band. Indeed each sufficiently deep one-site marginal has the original pure value by the circuit light cone, and a pure marginal splits off. It is invariant under $V_g=D_R^{-1}L_g^R D_R$ since $C_R$ is gatewise symmetric. On **output** basis labels $w_i=p(u_i)$, the extra diagonal factor multiplying $L_g^R$ on its left has exponent
$$
       -\int_{\partial R}\alpha(1,g,w_i,w_j).
$$
This is the cocycle identity on $(1,g,w_i,w_j,w_k)$. Thus the restriction to the band, keeping the whole boundary phase and the on-site action in the band, fixes $\eta$, since all omitted product factors are invariant.

Truncate this band action to a long interval $I$ of the boundary, with endpoints $a,b$ far apart and complement long. Keep the on-site permutations in the corresponding band segment, including its two end columns, and the phase on the oriented interval edges. Call the resulting operator $V_g^I$. Choose the segment so that its two cuts cross the band within fixed-radius neighborhoods of the endpoints. The cocycle identity gives
$$
 V_g^I V_h^I = A_a(g,h) A_b(g,h)^{-1} V_{gh}^I,\qquad
 A_j(g,h)=[\alpha(1,g,gh,w_j)] .
 \tag{16}
$$
In fact the error per oriented edge is the first endpoint exponent minus the second, with reversed sign if the branching opposes the interval. At the first endpoint the associativity discrepancy
$$
 A_a(g,h) A_a(gh,l)
 \left(\mathrm{Ad}_{V_g^I}(A_a(h,l)) A_a(g,hl)\right)^{-1}
          =[\alpha(1,g,gh,ghl)]\,\mathrm{id}              \tag{17}
$$
follows by deletion on $(1,g,gh,ghl,w_a)$.

We justify why this scalar must be a coboundary. In $E^{-1}V_g^I E v$ all one-site marginals away from the cuts are those of $v$ because the local light cone sees either the entire band operation or identity. The only remaining subsystems lie in two bounded endpoint neighborhoods. They are independent since the circuit producing this vector from a product has bounded depth and they are far apart. Thus both residual factors are pure and can be reset by separate endpoint unitaries. Conjugating those resets by $E$ gives bounded endpoint unitaries $R_a(g),R_b(g)$ for which
$\widetilde V_g=R_a(g)R_b(g)V_g^I$ fixes $\eta$. The new first factor in (16) is
$$
 \widetilde A_a(g,h)=R_a(g)\,\mathrm{Ad}_{V_g^I}(R_a(h))\,
                      A_a(g,h)\,R_a(gh)^{-1}.
$$
To verify that the discrepancy with $\widetilde V$ in (17) is unchanged, substitute this formula and use
$\mathrm{Ad}_{V_g^I}\mathrm{Ad}_{V_h^I}=\mathrm{Ad}_{A_a(g,h)}\mathrm{Ad}_{V_{gh}^I}$
on the first neighborhood, where the second endpoint commutes. All neighborhoods can be enlarged a bounded number of times while staying separated. Since the product of the two new factors fixes $\eta$ and their expectations factor in the finite-depth state $\eta$, each has expectation of modulus one. Each therefore acts on $\eta$ by a scalar. Evaluating (17) on $\eta$ now writes its right hand side as the multiplicative coboundary or inverse coboundary of those first-end scalars. This proves the lemma.

The lemma forces $[\omega_1-\omega_2]=0$ after matching basepoints. By §§2.1 and 4 this is exactly equivalence of fibers. This completes the proof of the theorem.


## 6. Exact examples and how to check them

The following are applications, independent of the proof of the general result. All bar expressions in this section use inhomogeneous arguments, obtained from consecutive differences $u_i^{-1}u_{i+1}$. The verifier uses exact integers in units of $1/420$ of a turn.

| $G$ | $H$ | $\pi$ | based sections (8) | complements | labels before moving basepoint | fiber classes |
|---|---|---|---:|---:|---:|---:|
| $S_3$ | transposition subgroup | 0 | 4 | 1 | 3 | 3 |
| $S_3$ | alternating subgroup | $d\tau$ | 3 | 3 | 6 | 2 |
| $C_4$ | order-two subgroup | 0 | 2 | 0 | 0 | 0 |
| $C_2^2$ | first factor | $a_1 b_2 b_3 b_4/2$ | 2 | 2 | 4 | 2 |

The penultimate column already quotients by coboundaries. For the two $S_3$ rows the module cochain is respectively 0 or $\tau$ up to an equivariant coboundary. The verifier deliberately adds a spin-dependent coboundary. Here $\tau(t,t,t)=1/5$ for the transposition $t=(01)$ and is zero on all other bar triples. The noncentral transport in this example checks (12) even for a cohomologically trivial twist. For the last row take $\psi=0$.

Here is an elementary completeness check for the cohomology counts, so a roots-of-unity search alone is never used as an upper bound over $\mathbb T$. For $K=C_n$ write powers additively with generator 1 and representatives $0,\ldots,n-1$. For a normalized 3-cocycle $\beta$, set $s(a)=\sum_b \beta(a,b,1)$. Sum the cocycle equation at $(a,b,c,1)$ over $c$. The last two terms telescope and give $s(a+b)=s(a)+s(b)$. Thus $s(1)$ has order dividing $n$. The cocycles
$$
       \beta_j(a,b,c)=\frac{ja}{n}\left\lfloor\frac{b+c}{n}\right\rfloor
$$
give all $s(1)=j/n$, by the carry identity. For $s=0$ recursively choose a normalized 2-cochain $l$ with $l(a,b+1)-l(a,b)=\beta(a,b,1)$ starting at $b=0$. It closes around the cycle and $l(a,1)=0$, so $dl(a,b,1)=\beta(a,b,1)$. The cocycle equation with final argument 1 then forces $\beta-dl=0$. Also any coboundary pairs trivially with the bar cycle $\sum_i[1|i|1]$. This proves the count and the test of equivalence used in the code. A particular solution of $d\omega=\pi|_K$ translates the calculation to a torsor.

* In the first row the off-diagonal pairs in $X^2$ are one transitive orbit. The corresponding kernel exists by taking the target minus source of the module coboundary primitive. It is indecomposable since the orbit is transitive, and non-invertible since its count matrix has two ones per row (its square is twice the identity plus the same matrix). No nonnegative integer inverse exists. This is a genuinely non-invertible example. The complement is $C_3$ and inversion fixes all three cyclic bar pairings.
* In the second row the three order-two complements are conjugate by $H$. In the third row the only order-two subgroup is already $H$.
* In the last row use bits $(a,b)$ with the first bit least significant. This twist is the non-split $C_2[1]\cdot C_2[0]$ case of [Décoppet–Yu, Proposition 4.2.1 and Example 4.3.4](https://arxiv.org/pdf/2306.08117). The Postnikov cocycle is the product of three bits, nontrivial since a normalized bit-valued 2-coboundary in degree three vanishes at $(1,1,1)$. The complements are the second factor and the diagonal. Particular solutions are zero on the former and $1/4$ on the all-generator bar triple, zero otherwise, on the latter. The nonidentity element of $H$ fixes each subgroup but its prism shifts the pairing by $1/2$. Forgetting this correction would overcount. For the same $\pi$ with $H=1$, the signed shuffle of the first-factor 1-cycle and second-factor 3-cycle pairs to $1/2$, so no global trivialization exists.

`verify_all.py` constructs the physical tetrahedral basis independently of (9), sums over free tags in (4) by checking their phases agree, and compares the full regular block with the contracted amplitudes. It enumerates all sections in the table, checks the cochain equations, recovers each representative, and calculates orbits from physical prism updates. It also checks every single-vertex prism against the regular projector on the tetrahedral sphere for the three rows with complements, checks the virtual extension, its restriction and the regular-sheet edge primitive in §3.4, verifies the star action on the parent support and tests a torus seam-free sheet that flips the second bit. For that sheet the comparison in local frames is $a_{01}(b(u_1)+x)b_{12}/2$, with $x$ the common second-bit label and bit arithmetic in the numerator. The torus test uses one background for each pair of $H$-holonomies and all single-vertex changes of those backgrounds.

For each last-row complement the additional exhaustive grid has $4^8=65536$ unrestricted fourth-root face tables. Exactly 2048 pass the physical test, giving 32 tetrahedral rays with 64 gauges per ray. This grid count concerns actual tensors and rays, prior to quotienting by circuits. The endpoint identities (16)–(17) are checked over cyclic groups of orders 2, 3 and 4. Seven deliberately invalid tests must be rejected. The finite computations do not replace the categorical input, local circuit argument or proofs for unbounded lattices.

