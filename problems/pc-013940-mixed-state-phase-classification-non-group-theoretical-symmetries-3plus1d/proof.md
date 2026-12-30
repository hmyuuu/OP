# Linked membranes for a ternary one-form duality in three spatial dimensions

**PC-013940 · Partial Result**

## 1. Statements and scope

Fix an odd integer $n=2r+1$ and a **marked** one-form group $A=\mathbb F_3^n$. Use its dot product to identify $A$ with its dual. The duality on surface charges is

$$
V=A\oplus A,\qquad J(a,b)=(-b,a),\qquad
\omega((a,b),(c,d))=a\cdot d-b\cdot c.
$$

All unspecified vector dimensions are over $\mathbb F_3$. We call an element of $V$ a charge. The first slot will label a truncated symmetry and the second an electric loop. A marking means that channel gates preserve the given symmetry generators. We do not divide out by relabelings.

Here are two results with different hypotheses.

1. **A bulk obstruction with four tests.** For the standard Fourier gauging specified in §2, the dimensions on the first four connected sums of $S^2\times S^2$ cannot all be those of *any* connected finite 2-type gauge theory with ordinary cohomological action. This permits arbitrary fundamental group, action on the second homotopy group, Postnikov invariant and degree-five twist. In particular it excludes ordinary finite-group Dijkgraaf–Witten (DW) theory. The proof uses no completeness conjecture for minimal boundaries.
2. **An exact classification of a mixed-state observable.** On a cubic three-torus with the lattice gauging operator of §3, the possible sets of perfectly detectable membrane charges of duality-invariant neutral states are exactly
   $$
   \mathcal P_n=\{L\le V:\ JL=L,\ \omega(L,L)=0\}.
   $$
   The detector allows arbitrary bounded-width neutral changes near the rim, specified in §4. Necessity works even without a gap or a stabilizer hypothesis. Every value occurs on a family of explicit, genuinely mixed projectors with finite correlation and Markov lengths. For these representatives a missing charge has exactly zero signal even after optimizing the rim. The signal gives a directed obstruction to **arbitrary** finite-depth channels with gatewise strong one-form symmetry, hence also to any stronger gatewise condition including this one. We also compute a two-copy test and the full charge relation of canonical purification. In rank three there are 29 profiles. Distinct nonzero ones are pairwise incomparable.

The second statement is a lattice theorem independent of the continuum interpretation of the first. Both use the same one-form group, pairing and electric-magnetic rotation. The identification with a particular fully extended symmetry theory, including defect junctions, is **not** proved. Section 8 computes the corresponding bulk projections after gauging on simply connected spaces. Sections 9–10 distinguish two notions of duality compatibility for channels and explain what the results say about the proposed classification.

## 2. Bulk test by dimensions

### 2.1 Physical input

The framework is that of [the mixed-state proposal, §§2–3 and discussion](https://arxiv.org/abs/2612.02573). For the continuum application use the EM gauging construction of [the duality SymTFT, §6](https://arxiv.org/abs/2209.11062) and [the group-theoretical criterion, §§1–2 and 4](https://arxiv.org/abs/2307.14428). We specify the input precisely so that the numerical obstruction can also be read independently.

* Take $n$ copies of untwisted five-dimensional two-form $\mathbb Z_3$ gauge theory and gauge the **diagonal** order-four electric-magnetic symmetry. Assume an anomaly-free gauging with the usual invariant-sector prescription on simply connected space. There are no nontrivial spatial bundles for the gauged ordinary group there.
* On $M_m=\#^m(S^2\times S^2)$ the ungauged space is the functions on $H^2(M_m;A)=A^m\oplus A^m$. Take the generator to be the normalized Fourier transform for the intersection pairing. Equivalently assume it implements the Fourier exchange of the shift and character operators and fixes the filling state supported uniformly on one half of the hyperbolic basis. The exchange determines the implementer up to phase, since an operator commuting with all characters is diagonal and commuting also with shifts makes it constant. The normalized transform fixes that filling state by character orthogonality.
* For the application to the card we assume the usual SymTFT identification of this gauging with the self-duality symmetry, and that gauging to an ordinary finite 0-form symmetry would preserve the bulk up to invertible factors and give ordinary finite-group DW theory. An invertible factor has one-dimensional spaces. We make no claim that all higher gauge theories are finite 2-types or that this exhausts other notions of “group-theoretical.”

Put $q=3^n$, $\zeta=\exp(2\pi i/3)$. Rank three refers to $n=3$, the number of ternary one-form factors. The Fourier kernel is $q^{-m}\zeta^{x\cdot y'+y\cdot x'}$. Its trace is 1 by summing first over $y$ in $\zeta^{2x\cdot y}$. Its square is inversion with only the zero fixed point, its cube has trace 1. Thus the invariant dimension is

$$
d_m=\frac{q^{2m}+3}{4}. \tag{1}
$$

In particular $d_1=183$ for $n=3$. Already $d_1>1$ excludes ordinary DW, which has just the trivial spatial bundle with trivial automorphism phase on simply connected $M_1$. We prove a stronger distinction.

### 2.2 Moment identity for all cohomological 2-type theories

Let $T$ be a connected finite homotopy 2-type, $G=\pi_1T$, $B=\pi_2T$, with action of $G$ on the abelian group $B$. Fix any $\alpha\in H^5(T;\mathbb R/\mathbb Z)$. By finite gauge theory here we mean the sum over components of maps into $T$, weighted by the alternating homotopy cardinality of that component and the exponential of the integrated $\alpha$. Compare the partition function on $X_m=S^1\times M_m$, the trace of the identity. All twists enter the identity through bicharacters.
$$
Z_T(X_m)=\frac1{|G|}\sum_{g\in G} t_g^m,\qquad
t_g=|B^g|\,|\operatorname{rad}_R \beta_g|, \tag{2}
$$
where $B^g$ is the fixed subgroup and $\beta_g$ is a bicharacter on $B^g$, and $\operatorname{rad}_R$ denotes the right kernel. In particular $t_1=|B|^2$ and $|B^g|\le t_g\le |B|^2$.

We give the details. We use the trace axiom of a topological field theory and standard algebraic topology. The facts used here are the Postnikov description of a 2-type as a $K(B,2)$ fibration over $BG$ with obstruction in degree three, representability of degree-two cohomology by $K(B,2)$, the Hurewicz isomorphism in the first nonzero degree, and the homological cross product with its naturality and bilinearity. In the lifting calculation one can use cellular cochains. Choices over 2-cells differ by a local-system 2-cochain, the 3-cell obstruction changes by its coboundary, 1-cochains supply homotopies and 0-cochains supply second homotopies. There are no higher obstructions.

A based $G$ holonomy $g$ goes around the circle. The base map factors through $S^1$, so the degree-three obstruction vanishes and a reference lift comes from that circle. Write $B_g$ for the resulting local system. The set of components of lifts is a torsor over $H^2(X_m;B_g)$ and the homotopy groups of the lift space in degrees 1 and 2 are given by $H^1$ and $H^0$. Using the circle differential $g-1$ and the cellular model of $M_m$ with one 0-cell, $2m$ 2-cells and one 4-cell gives
$$
H^2=(B^g)^{2m},\qquad H^1=\operatorname{coker}(g-1),\qquad H^0=B^g.
$$
Kernel and cokernel have equal order. The fiber weight is therefore one per component. The ordinary base gauge sum is over conjugacy classes with weight $1/|C_G(g)|$, equivalently the group average. This weighting remains valid when automorphisms permute the components of lifts, by orbit-stabilizer (or the homotopy exact sequence of the fibration).

Set $D=B^g$. Over the circle the fibration has the mapping-torus model of the action of $g$ on $K(B,2)$. Indeed its monodromy is determined up to homotopy by the induced automorphism on $B$, by representability and simple connectivity of the fiber. Inclusion $D\to B$ is fixed, so using functorial Eilenberg–Mac Lane models gives a map
$$
S^1\times K(D,2)\longrightarrow T
$$
over the base loop. Composition with a spatial class in $H^2(M_m;D)$ realizes each lift component once, by restriction to a slice. Pull back $\alpha$ and integrate over the circle to obtain $\theta_g\in H^4(K(D,2);\mathbb R/\mathbb Z)$. For $g=1$ choose the constant base loop and a map independent of the circle, so $\theta_1=0$.

On one handle a class $(u,v)\in D^2$ is represented by adding two maps from the two spheres. Its fundamental class pushes to the addition map applied to $u\times v$, using $H_2(K(D,2);\mathbb Z)=D$. Evaluation of $\theta_g$ and exponentiation therefore gives a bicharacter $\beta_g(u,v)$. The pinch to the wedge of the handles preserves $H^2$ and sends the fundamental class to the sum of the handle classes, so their phases multiply. Summing one handle gives $\sum_{u,v}\beta_g(u,v)=|D|\,|\operatorname{rad}_R\beta_g|$. This proves (2).

### 2.3 Exclusion

Suppose (1) and (2) agree for $m=1,2,3,4$. Both zeroth moments are one. For uniform $g$, the expectation of $(t_g-1)^2(t_g-q^2)^2$ is zero by comparison with masses $3/4,1/4$ at $1,q^2$. Hence every $t_g$ is one of those two numbers, with the indicated frequencies. The maximum gives $|B|=q$. If $t_g=q^2$, then $g$ acts trivially on $B$. Conversely trivial action forces $t_g\ge q>1$. Thus the image on $B$ has order four. All its nonidentity elements satisfy $|B^g|=1$ and act without fixed points on $B\setminus\{0\}$. This would give $4\mid q-1$, impossible for odd $n$. The proof works for any such moment sequence with integer $q>1$ congruent to 3 modulo 4.

## 3. Lattice, local algebra and gauging

Use the oriented unit cubic lattice on a periodic torus of side $s$, taking $s\to\infty$. A site is an edge carrying $n$ qutrits. Let $F$ be the scalar edge space over $\mathbb F_3$, $e_i(x)$ its positive edge basis and $T_i$ translation by one unit in direction $i$. For cyclic $(i,j,k)$ define
$$
K e_i(x)=T_i\big[(T_j-1)e_k(x)-(T_k-1)e_j(x)\big],\qquad t=T_1T_2T_3.
$$
This sends an edge to the oriented rim of the perpendicular face based at $x+\hat i$. Taking transposes gives $K^T=t^{-1}K$. Thus $\operatorname{im}K$ is the space of plaquette boundaries and $C=\ker K=\ker K^T$ is the space of closed 1-cochains, including nonexact ones. These operators act componentwise on $F\otimes A$. We suppress tensor symbols, writing $af$ for the cochain with components $a_i f$.

In the computational basis, $X(x)$ shifts by $x$ and $Z(z)$ multiplies at $u$ by $\zeta^{z^T u}$. Impose all closed one-form shifts $X(c)$ for $c\in C\otimes A$ as symmetries. Write $P$ for their group average and $\mathcal H_0$ for the simultaneous $+1$ space. The neutral Pauli operators are
$$
W(x,y)=\zeta^{x^T K y/2} X(x)Z(Ky).
$$
Here $1/2$ is in $\mathbb F_3$. Indeed commuting with every closed shift requires $z\in C^\perp\otimes A=\operatorname{im}K\otimes A$. On $\mathcal H_0$ both labels are taken modulo closed cochains. The product phase for labels $u=(x,y)$ and $v=(x',y')$ is $\zeta^{-\lambda(u,v)/2}$ where
$$
\lambda(u,v)=x^T K y'-{x'}^T K y.
$$
It follows by direct multiplication. This form is nondegenerate on the quotient. The quotient Weyls are a trace-orthogonal matrix basis there, since the basis of normalized sums over closed-shift orbits identifies $\mathcal H_0$ with functions on $E=(F\otimes A)/(C\otimes A)$, with all shifts and characters available.

On that orbit basis use the gauging operator with matrix elements
$$
\langle [u]|\mathcal D|[v]\rangle=|E|^{-1/2}\zeta^{u^T K v},
$$
extended by zero off $\mathcal H_0$. This is the lattice Fourier gauging convention. For background on translation in these dualities see [the odd-prime lattice construction, Table II and §6](https://arxiv.org/abs/2607.21698). Character orthogonality gives the identities below.
$$
\mathcal D^\dagger\mathcal D=\mathcal D\mathcal D^\dagger=P,\qquad
Q(x,y)=(-t y,x),\qquad
\mathcal D W(u)\mathcal D^\dagger|_{\mathcal H_0}=W(Q u)|_{\mathcal H_0}.
$$
In fact input shifts become characters $Kx$, and a character $Ky$ becomes a shift $-ty$ since $K^T t=K$. The half phase makes the formula exact. Squaring the kernel gives the permutation $[v]\mapsto[-tv]$. Thus $Q$ preserves $\lambda$, $Q^2=-t$, and $\mathcal D^4$ on the neutral space is translation by $t^2$. We retain this translation throughout. By duality invariance of a neutral density matrix we mean $\mathcal D\rho\mathcal D^\dagger=\rho$ and $P\rho P=\rho$. This is a conjugation condition on the state.

## 4. Detecting charges with linked disks

### 4.1 Allowed rim changes

For a scalar disk cochain $f$ use the edges piercing a flat dual square with coefficient $+1$. Its boundary is represented by $K f$ up to the fixed displacement above. For $v=(a,b)$ write $W(v f)=W(af,bf)$. Define $\mathcal T_w(f)$ on $\mathcal H_0$ to be the span of $W(x,y)$ with **both** $x,y$ supported within distance $w$ of $\operatorname{supp}(K f)$, in the periodic maximum metric on edge origins. It is a unital star algebra by the Weyl rule. This uses local fillings for the $Z$ part. Allowing a freely winding electric loop as a change of rim would erase the second charge label.

Use all translates and positive normal directions of squares with tangential index intervals $[-R,R]$, $\lfloor s/12\rfloor\le R\le\lfloor s/10\rfloor$. Define
$$
m_\rho(v,f,w)=\max_{\substack{O\in W(v f)\mathcal T_w(f)\\\|O\|_{\mathcal H_0}\le1}}|\operatorname{Tr}(\rho O)|.
$$
For a sequence of states write $L(\rho)$ for those $v$ for which some fixed $w$ gives $\inf_f m_\rho(v,f,w)\to1$. This uniform convention is part of the theorem. Compactness gives the finite-size maximum.

Three geometric facts will be useful.

* $W(v f)$ normalizes the tube algebra because conjugation of a Weyl changes only its phase. Multiplying two charged spaces thus adds their labels, and adjoints negate them.
* For any fixed integer $j$, $(t^j-1)f$ equals a cochain near the rim modulo $C$. Put $\partial_i=T_i^{-1}-1$, which acts by forward differences on coefficients because $T_i$ translates the basis. Subtract the closed gradient with components $\partial_\ell f_i$ from $\partial_i f$. The remainder $\partial_i f_\ell-\partial_\ell f_i$ consists of signed plaquette evaluations of $f$. Then use $T_i-1=-T_i(T_i^{-1}-1)$ and telescope. This proves the assertion with our convention. In particular $Q$ carries a charged space into that for $Jv$ with a constant enlargement of $w$, and the inverse has the same property.
* There are two disks $f,g$ with rims separated by distance of order $R$ and $f^T K g=g^T K f=-1$. Use $f$ normal to axis 1 at coordinate 0 with the other intervals $[-R,R]$. Use $g$ normal to axis 2 at coordinate 0, with first interval $[-R,R]$ and third $[0,2R]$. In $Kg$ only the side at third coordinate zero pierces $f$, with sign $-1$. In $Kf$ only the side at third coordinate $R+1$ pierces $g$, also with sign $-1$. Translations by a bounded number of steps preserve these intersection numbers for large $R$. Rotate or translate this construction to give a partner for **each** tested disk. Since $K^T$ differs from $K$ by one diagonal step, either disk's local rim algebra commutes with the other disk and its local rim algebra for any fixed widths (also for widths $o(s)$). Thus any two operators from the respective charged spaces commute up to the common scalar $\zeta^{\omega(v,v')}$.

### 4.2 Necessity and channel bound

On a purification $\psi$ of $\rho$, a contraction of expectation modulus $1-\epsilon$ can be rephased so that $\|(O-I)\psi\|\le\sqrt{2\epsilon}$. This follows by expanding the square. For two such rephased contractions the error of either ordered product is at most the sum of the two errors. Applied to the same disk this proves additivity of $L(\rho)$, and zero and negatives are immediate. Applied to linked disks it forces the commutation scalar to be 1, since both products approach $\psi$. Hence $\omega(L,L)=0$. Invariance under $\mathcal D$ gives $JL=L$ by the second geometric fact. Neither argument assumes that optimizers are Pauli operators.

Consider a circuit of bounded-range channels of bounded depth in which **each Kraus operator of each gate** commutes with all $X(c)$, allowing product ancillas with trivial symmetry. It restricts to the neutral space. For a constant $h$ depending only on this circuit geometry,
$$
m_{\mathcal E(\rho)}(v,f,w)\ \le\ m_\rho(v,f,w+h). \tag{3}
$$
To see this, expand a local Kraus operator in the full tensor Pauli basis. Each term commutes with all closed shifts by independence of that basis under conjugation. Its $Z$ label is a cycle (testing exact shifts suffices for this). In a box containing the gate it is a sum of plaquette boundaries since a box contracts, so each term has a local $y$ filling in an enlarged box. One can equivalently sweep the cycle along successive coordinate directions to a point, adding the swept plaquettes. This argument applies to ancilla matrix entries. Gates far from the rim commute with the charged disk and its allowed changes, since $K f$ and $K^T f$ live at the rim. Their adjoints fix it by trace preservation. Nearby gates only multiply by neutral operators with local fillings. Layer by layer this thickens the tube by a bounded amount. Disjoint gates in one layer may be processed with far gates first. Taking the ancilla expectation preserves the resulting span. The adjoint restricted to the neutral space is unital completely positive, hence contractive (apply positivity to the two-by-two block with identity diagonal and a contraction off-diagonal). This proves (3).

Consequently the output profile is contained in the input profile. This remains necessary for approximations with trace norm error $o(1)$ on the neutral space. For the representatives below we will also obtain a witness of norm one on the **full** space, supported in a box containing the disk with a constant margin. By choosing $R$ large compared with circuit range and then taking $s$ large, this will even obstruct convergence on all fixed finite boxes.

## 5. Realizing every profile with exact duality

### 5.1 Hermitian geometry and a local lift

Identify $V$ with $\mathbb F_9^n$ by $z=a+i b$ with $i^2=-1$, so $J$ is multiplication by $i$. The Hermitian form $\langle z,z'\rangle=\bar z^T z'$ has imaginary part $\omega$. A $J$-stable space is $\mathbb F_9$-linear, and vanishing of the imaginary part on it implies vanishing of the real part by multiplying the second argument by $i$. Thus the desired spaces are exactly the totally Hermitian-isotropic ones, of dimension $k\le r$ over $\mathbb F_9$. In particular there is no invariant Lagrangian in the original symplectic space because its dimension over $\mathbb F_3$ would have to be odd.

We need lifts of enough isometries to act **exactly** on the lattice, despite $Q^2=-t$. Use real orthogonal color matrices and the unitary maps
$$
I-H+iH,\qquad H=uu^T/(u^T u),\quad u\in\mathbb F_3^n,\quad u^T u\ne0.
$$
They act transitively on totally isotropic flags of each dimension sequence. Here is an elementary proof.

On a pair of coordinates we can swap, multiply either by $i$, and use the displayed gate with $u=(1,1)$. Here and below, “real” means defined over $\mathbb F_3$. Nonzero elements of $\mathbb F_9$ have norm 1 or 2, and at each norm the four possible values differ by powers of $i$. For norm 1 of the pair, the patterns are $(1,0),(0,1),(2,2)$, with zero denoting a zero entry. The gate sends $(1,0)$ as a vector to $((1+i)/2,(i-1)/2)$ with both norms 2. Multiplication of the whole argument and result by $1+i$ interchanges the norms 1 and 2 and commutes with the gate, giving the reduction also for norm 2. For nonzero pairs of total norm zero the patterns are $(1,2),(2,1)$, related by swapping and phases. Thus a vector with at least three nonzero entries can be shortened by picking two of equal norm and combining them. A nonzero isotropic vector reduces to $(1,1+i,0,\ldots,0)$. Orthogonality to this vector forces the first pair of every other vector in the isotropic space to be proportional to that pair. Subtracting multiples and continuing on the remaining coordinates gives a common normal form, also for any flag by taking an adapted basis.

Choose a real totally isotropic subspace $R_k\subset A$ of dimension $k$, nested as $k$ increases. For existence, diagonalize the nondegenerate real dot form over $\mathbb F_3$ by splitting off vectors of nonzero norm (polarization). In dimension at least three, opposite diagonal signs give an isotropic pair sum, and three equal signs give an isotropic triple sum. A nonzero null vector $u$ has a partner $v$ with $u^T v=1$, made null by replacing $v$ by $v-(v^T v)u/2$. Split off this nondegenerate plane and iterate. It follows from flag transitivity that a product $U_0$ of our color operations sends $R_k+iR_k$ to any prescribed $L$, simultaneously for nested labels.

Replace a real matrix by its action in both slots and replace the phase gate by
$$
I-H+H Q.
$$
Call the product $U$. Every factor preserves $\lambda$ because the real projectors split orthogonal color sectors and $Q$ preserves $\lambda$. Each commutes with $Q$, and both it and its inverse have bounded range **in the two labels** independent of $s$. They act on full pairs and descend to the quotient by closed cochains. The label matrices of $U$ are polynomials in $t$ whose value at $t=1$ is $U_0$ in two-slot notation. By the translation identity in §4, $U(v f)$ equals $(U_0 v) f$ modulo closed cochains and bounded rim changes. We need no physical finite-depth implementation of $U$.

### 5.2 Projectors

Let $\mathcal B$ denote the quotient pair space $(F/C\oplus F/C)\otimes A$. Let
$$
S=U\big((F/C\oplus F/C)\otimes R_k\big)\subset\mathcal B.
$$
It is isotropic, $Q$-invariant, and its symplectic orthogonal $S^\perp$ is obtained by replacing $R_k$ by $R_k^\perp$ (ordinary dot orthogonal). On $\mathcal H_0$ set
$$
\Pi_S=|S|^{-1}\sum_{u\in S} W(u),\qquad
\rho_L=\Pi_S/\operatorname{Tr}\Pi_S ,
$$
with zero extension to the tensor product. Dependence on the chosen lift is implicit. Isotropy makes the sum a group average, and trace orthogonality gives
$$
\operatorname{rank}\Pi_S=3^{(n-2k)d},\qquad d=\dim(F/C)=2s^3-2.
$$
Indeed there are $3s^3$ edges, $s^3-1$ independent gradients, and three independent periods for closed cochains. The latter count follows by integrating on the periodic cover, where path independence follows by elementary plaquette moves, and recording the three changes around the periods. All states are mixed for $s\ge2$. Invariance under $\mathcal D$ follows from $QS=S$. In fact $\mathcal D$ cannot act by a scalar on the support. Undoing $U$ on labels shows that $Q$ still exchanges the two slots of the nonzero residual Weyl space $S^\perp/S$. Different residual labels give orthogonal restricted operators by the trace formula for the projector.

Here and below use $L^\perp$ for the $\omega$-orthogonal in $V$. It is $U_0(R_k^\perp+iR_k^\perp)$, with $(L^\perp)^\perp=L$. For every $v\in L$ the Weyl with label $U((U_0^{-1}v) f)$ is in $S$ and is a perfect witness in the allowed space with bounded tube width. Its full-space representative is supported in a bounded enlargement of the disk. Similarly each $v\in L^\perp$ has a unitary representative commuting with $\Pi_S$ made from $S^\perp$.

If $v\notin L$, choose $v'\in L^\perp$ with $\omega(v,v')\ne0$. A linked partner of charge $v'$ commutes with the density matrix, yet conjugates the whole tested space by a nontrivial scalar. Hence **every** expectation in it vanishes. This proves the converse, the claimed exact zero for widths $o(s)$ and the local version of the channel bound in §4. The argument is uniform whenever the disks are larger than the tube and lift ranges by a sufficient constant factor. In particular it still works for fixed $R$ and $s>12R$ even though the definition of the asymptotic profile only sampled macroscopic disks. With a bounded circuit geometry a missing output witness of expectation 1 versus 0 forces trace norm error at least 1 on its supporting box.

### 5.3 Local correlations and Markov length

In the full tensor Pauli space the stabilizer of the projector is obtained by including all $X(c)$ and the local lifts of generators of $S$. More explicitly use both slots of each edge with colors from a basis of $R_k$, apply $U$ and use the full $W$. Their products have no phase cocycle by isotropy, and averaging together with $P$ gives the stated projector. For $S^\perp$ one likewise has a bounded-range generating list of Weyl **labels**, now using $R_k^\perp$. A full Pauli label stabilizes (with its prescribed Weyl phase) exactly if it is neutral and commutes with the latter list. Indeed neutrality puts it in the quotient description and double orthogonality then puts it in $S$.

For separated fixed boxes any stabilizer supported on their union splits. Each restriction commutes separately with the local generators for $S^\perp$ and the gradient shifts, since no generator meets both. Its $Z$ label is therefore a cycle in a contractible box, hence bounds and commutes with all closed shifts. Each restriction is now a stabilizer by the preceding test. The symmetric Weyl phase factors on disjoint supports, so the reduced density matrix factors by Pauli expansion. This proves finite range of local connected correlations, including boxes increasing in size while contractible and well separated. No assertion of decorrelation for separated winding probes is needed.

Use the shield definition of [finite Markov length](https://arxiv.org/abs/2404.07251), with an inner contractible region $I$, a surrounding buffer $B_0$ and remaining exterior $O$, together the entire lattice. Take $I$ contained in a nonwrapping box, or more generally with all its edge cycles null-homologous in the torus. Every closed shift can be multiplied by gradient generators to clean it off $I$. Its restriction there integrates to a vertex potential because the periods on those cycles vanish. Extend the potential arbitrarily to the other vertices. Hence the stabilizer group is generated by elements supported in $I B_0$ or $B_0 O$ once the buffer exceeds the local generator diameter. In fact gradient shifts and lifted edge generators are local, and the cleaned shifts avoid $I$.

For any region $Y$ the entropy in units of $\log 3$ is $n|Y|-\dim S_Y$, where $S_Y$ is the space of full stabilizers supported there. This follows by taking the partial trace of the Pauli sum and counting the rank of the surviving group average. Consequently
$$
I_\rho(I:O\mid B_0)/\log 3
=\dim S_{\rm full}-\dim S_{I B_0}-\dim S_{B_0 O}+\dim S_{B_0}=0
$$
by the generation result and the intersection formula. At smaller buffer widths the bound $I(I:O\mid B_0)\le 2n|I|\log 3$ from subadditivity and the Araki–Lieb inequality suffices for a polynomial prefactor times an exponential. Thus these states meet the two length tests in the indicated geometry.

## 6. Two-copy data and the residual pairing

With the same contraction and tube convention replace the objective in $m$ by
$$
\frac{\operatorname{Tr}(\rho_L O\rho_L O^\dagger)}
     {\operatorname{Tr}(\rho_L^2)}
=\frac{\|\Pi_S O \Pi_S\|_{\rm HS}^2}{\operatorname{rank}\Pi_S}.
$$
It is at most one and attains one for each $v\in L^\perp$ by the commuting representatives. Outside $L^\perp$ choose a linked partner in $L$ with nonzero pairing. It acts as the identity on the support, so moving it through $O$ shows $\Pi_S O \Pi_S=0$. Thus the optimized one-copy and two-copy tests are exactly the indicators of $L$ and $L^\perp$ in the large disk regime.

In particular there is a precise difference between perfect expectation and preservation of the mixed support. The alternating pairing descends to the quotient and has zero radical there.
$$
L^\perp/L,\qquad \dim_{\mathbb F_3}=2(n-2k).
$$
This is a measurable residual charge space. On linked probes the commutation pairing is independent of representatives modulo $L$. On the full neutral Pauli quotient the corresponding space $S^\perp/S$ has dimension $2(n-2k)d$. These numbers describe an operator algebra and its linking, without assuming a classification of mixed topological order by such data.

There is also an exact version of the proposed folding relation at charge level. Vectorize $\Pi_S$ and normalize its Hilbert–Schmidt norm to obtain the canonical purification. Use the second copy in the conjugate convention, so $O_1\otimes\overline{O_2}$ acts by $O_1\Pi_S O_2^\dagger$. The perfectly detectable relation with independent tube changes is
$$
\mathcal R_L=\{(v_1,v_2): v_1,v_2\in L^\perp,\ v_1-v_2\in L\}. \tag{4}
$$
Indeed the overlap is proportional to $\operatorname{Tr}(\Pi_S O_1\Pi_S O_2^\dagger)$. Compression forces each charge into $L^\perp$. A linked probe from $L^\perp$ acting by simultaneous conjugation forces the difference into $L$. These zero tests hold termwise even for linear combinations of product operators. Conversely take the lifted unitary for $v_2$ and multiply it on the left by the lifted stabilizer for the difference to obtain the first operator. This gives overlap one. The relation is isotropic for $\omega\oplus(-\omega)$ since all cross terms with the difference vanish. It has dimension $\dim L^\perp+\dim L=2n$ and hence is Lagrangian. Its one-sided kernel recovers $L$ and its projections recover $L^\perp$. This checks the diagonal gluing prescription of [§3.7 of the proposal](https://arxiv.org/abs/2612.02573) for these observables.

For more detail on one-form probes let $E_0=\{b:(0,b)\in L\}$ and $N=\operatorname{pr}_1 L$. By $J$ invariance the corresponding other-axis groups are the same. Write $e=\dim E_0$. Then $E_0\subset N\subset E_0^{\perp_{\rm dot}}$, $\dim N=2k-e$. The tests give the following sets of $a$.

| Truncated symmetry probe | Perfect one-copy expectation | Perfect two-copy overlap |
|---|---|---|
| $(a,0)$ with neutral rim changes | $E_0$ | $N^{\perp_{\rm dot}}$ |
| $(a,b)$ with some electric dressing $b$ | $N$ | $E_0^{\perp_{\rm dot}}$ |

The last entry follows because the annihilator of $\operatorname{pr}_1 L^\perp$ consists of $b$ with $(0,b)\in (L^\perp)^\perp$. The extra labels detected by the two-copy test give a strong-versus-weak **probe diagnostic**. All closed shifts act strongly on the finite-volume states. Identifying these tests with thermodynamic unbroken symmetry categories would require a separate argument, especially for non-invertible defects.

## 7. Counting and the smallest nontrivial odd rank

A coordinate in $\mathbb F_9$ contributes norm $0,1,2$ with multiplicities $1,4,4$. The number of norm-zero vectors in dimension $l$ is $(9^l+2(-3)^l)/3$ by the three-term character filter. For odd $l$ subtracting the zero vector gives $(3^l+1)(3^{l-1}-1)$. Divide by eight for lines. The perpendicular modulo an isotropic line is a nondegenerate Hermitian space of dimension $l-2$. Every such space admits an orthonormal basis. A nonzero Hermitian form has a nonzero norm vector by testing sums with coefficients $1,i$, and rescaling is possible by surjectivity of the norm. Split off and repeat. Counting flags by extending a line and dividing by the number of lines in a $k$-space therefore gives
$$
|\mathcal P_{n,k}|=\prod_{j=0}^{k-1}
\frac{(3^{n-2j}+1)(3^{n-2j-1}-1)}{9^{k-j}-1}.
$$

For $n=3$ there are the zero space and 28 lines. A line meets the electric axis nontrivially exactly when it is the extension of a real null line. In three real coordinates all entries of a nonzero null vector must be nonzero (squares are 1), so there are $2^3/2=4$ such lines. For example take the real span extended over $\mathbb F_9$ of $(1,1,1)$. An example of the other kind is the $\mathbb F_9$-line through $(1,1+i,0)$.

| Type | Number | $k$ | $e$ | $\dim N$ | $\dim L^\perp/L$ | $\log_3\operatorname{rank}\Pi_S$ |
|---|---:|---:|---:|---:|---:|---:|
| Zero | 1 | 0 | 0 | 0 | 6 | $3d$ |
| Meets electric axis | 4 | 1 | 1 | 1 | 2 | $d$ |
| Disjoint from electric axis except zero | 24 | 1 | 0 | 2 | 2 | $d$ |

The 24 include the kind of transverse support relevant to symmetry-protected phases. Charge isotropy and invariant graphs were already central to [the earlier gapless analysis, §§3–4.2](https://arxiv.org/abs/2408.05585). The completeness theorem **for this optimized observable** includes mixed representatives, nontransverse cases, the channel obstruction and a purification relation derived from two-copy tests. Counting isotropic subgroups alone would not supply these conclusions.

## 8. The same labels in the gauged bulk

Here we can check more than a count of subgroups. Consider the freely chosen charge projectors in the **ungauged** Hilbert spaces, then restrict to the gauged Hilbert space on simply connected spatial four-manifolds. We prove that this restriction retains the inclusion test, compute a composition law, and compare the compressed bordism amplitudes with the reduction in §6. Projectors on state spaces alone do not specify local topological interfaces.

### 8.1 Charge projectors and their overlaps

Let $M$ be a closed oriented four-manifold and put $H=H^2(M;\mathbb F_3)$ of dimension $h$ with nonsingular intersection form $I$ by Poincaré duality. On functions on $H\otimes A$ use the same Weyl convention as §3, now with $K$ replaced by $I$ in a basis. Write the Weyls as $W_M$ and the normalized positive-sign Fourier transform for $I\otimes{\rm dot}$ as $F_M$. It acts on labels by $J$ without translation. For $L\in\mathcal P_n$ define
$$
P_L(M)=3^{-h\dim L}\sum_{u\in H\otimes L} W_M(u).
$$
These are orthogonal projections commuting with $F_M$ by the Weyl formula. On $M_m$ let $\widehat P_L$ be their restrictions to the invariant space of §2. For $L,T\in\mathcal P_n$, on either the original space or the invariant space,
$$
P_L P_T P_L =
3^{-h(\dim T-\dim(T\cap L^\perp))}\,P_{L+(T\cap L^\perp)}. \tag{5}
$$
In fact $P_L W_M(v)P_L$ vanishes unless $v\in H\otimes L^\perp$, by conjugating by the averaged Weyls. The fraction of terms left is $3^{-h(\dim T-\dim(T\cap L^\perp))}$. They commute with $P_L$, and combining the two normalized averages gives the indicated projection. The new subspace is isotropic and $J$-stable. This also proves (5) for $h=0$ directly.

There is a useful independent description on $M_m$. In each hyperbolic pair use coordinates $x,y\in A$ and take the **negative** Fourier transform in $y$ alone, with dual variable $b$. In the resulting functions on $V^m$, $F_M$ sends a function $p(x,b)$ to $p(b,-x)$, with indices of the handles suppressed. Indeed summation over $y$ sets the first input coordinate of the Fourier kernel to $b$. A charge $(a,c)$ on the first generator shifts $(x,b)$ by $(a,c)$. On the second generator it multiplies by $\zeta^{c\cdot x-a\cdot b}$.

These actions follow directly from the two off-diagonal entries of the hyperbolic form. Hence the range of $\widehat P_L$ consists of functions supported on $(L^\perp)^m$ that are constant on $L^m$ cosets and invariant under simultaneous $J$. In particular for $m\ge1$
$$
\operatorname{im}\widehat P_T\subseteq\operatorname{im}\widehat P_L
\ \Longleftrightarrow\ L\subseteq T,\qquad
\operatorname{rank}\widehat P_L=\frac{3^{2m(n-2k)}+3}{4}. \tag{6}
$$
For necessity use the indicator of $(T^\perp)^m$ and take orthogonals. Here $k=\dim_{\mathbb F_9}L$. For the rank, the quotient $(L^\perp/L)^m$ has only the origin fixed by any nonidentity power of $J$, since $J^2=-1$. All other orbits have length four.

Thus on $S^2\times S^2$ for $n=3$, the identity on 183 dimensions and **28 distinct rank-three subspaces** survive gauging. For any two different nonzero labels $L,T$, $T\cap L^\perp=0$ since otherwise their sum would be a totally isotropic Hermitian plane. Consequently $\widehat P_L\widehat P_T\widehat P_L=\widehat P_L/81$. In particular the compression to one such subspace of the test for any other has success probability $1/81$ for every normalized state supported there. This is a statement about the bulk test, without a claim about transition probabilities of boundary phases.

### 8.2 Compression of incidence kernels

We give a further consistency check using all compact oriented five-dimensional bordisms $W:M_-\to M_+$. For this paragraph use the **untwisted, ungauged** two-form theory with coefficient space $A$. Omit field-independent normalization and let $B_A(W)$ have entries 1 if the prescribed boundary cohomology classes extend and 0 otherwise. Indeed the restriction map is linear, so every nonempty fiber has the same size, and the higher gauge weights are independent of the fields. We call this the incidence kernel and leave its functorial normalization unspecified.

For a fixed lift word $U_0$ as in §5.1 there are isometries $j_M$ from functions on $H\otimes A'$, where $A'=R_k^{\perp_{\rm dot}}/R_k$, onto the range of $P_L(M)$, satisfying
$$
F_M j_M=j_M F'_M,\qquad
j_{M_+}^\dagger B_A(W) j_{M_-}=B_{A'}(W). \tag{7}
$$
Here $F'_M$ uses the induced nonsingular dot form. On $M_m$ the first identity therefore also intertwines the invariant projections. On the residual coefficient space $(A'\oplus A',J)$ the transformation $U_0$ identifies the charges with $(L^\perp/L,J)$.

To prove (7), write $D$ for the image of $H^2(W;\mathbb F_3)$ in $H^2(\partial W;\mathbb F_3)$. Then $D=D^\perp$ for the boundary intersection pairing $-I_-\oplus I_+$. Indeed by the long exact sequence of the pair $D$ is the kernel of the connecting map to $H^3(W,\partial W)$, and that map is adjoint up to sign to restriction under Poincaré–Lefschetz duality (the cup-product boundary formula). Thus $|D|^2=|H_-||H_+|$, where $H_\pm=H^2(M_\pm;\mathbb F_3)$. Fourier transform of its indicator with the boundary form is itself, by character orthogonality. The same holds with any nondegenerate coefficient form by tensoring the orthogonal-space identity. In operator notation $F_+ B_A(W) F_-^\dagger=B_A(W)$.

First take $L=R_k+iR_k$. Split $A$ into the $k$ hyperbolic color pairs constructed in §5 and an orthogonal copy of $A'$. On each pair embed by tensoring with the unit vector uniform along the first color and fixed at zero on the second. These are precisely the joint fixed conditions for shifts along $R_k$ and characters paired with $R_k$. Hyperbolic Fourier fixes this vector. The incidence kernel factors by color, and each pair contributes
$$
\frac{|D|}{\sqrt{|H_-||H_+|}}\cdot 1=1
$$
under compression. This proves (7) in the seed case.

For general $L$, compose these embeddings with the word implementing $U_0$ on the bulk Hilbert spaces. Real orthogonal matrices act by permutations of the configuration basis. Each phase gate is Fourier transform on the orthogonal summand along $u$ with its induced coefficient form, acting identically on the complement. By the Weyl exchange these implement exactly the indicated charge maps, including phases. They commute with total Fourier, and intertwine the incidence kernels by the boundary argument just given, applied to that summand. This proves (7). The identities compare untwisted amplitudes up to the omitted overall factors. They do not treat EM bundles on the bordism, even if its spatial ends are simply connected.

## 9. Which channel arrows are established?

**Strong one-form gates with global duality covariance.** For any nested pair $L_1\subset L_2$ choose the same $U$ by flag transitivity. Then $S_1\subset S_2$. Twirl over $S_1^\perp$ on the neutral space, i.e. average conjugations by all of its Weyls. It kills precisely the Weyl components outside $S_1$ by character orthogonality, so takes $\rho_{L_2}$ to $\rho_{L_1}$ with the correct normalization. The average commutes with conjugation by $\mathcal D$ there since $Q$ preserves $S_1^\perp$.

This is a local channel. Twirl independently over each of the bounded generators in §5.3 for $S_1^\perp$, with powers $0,1,2$ equally likely. The product is the uniform twirl, since conjugations commute and all fibers of the linear generating map have equal size. Full-space Weyl lifts commute with closed shifts. A bounded coloring into disjoint layers exists by the bounded number of overlapping generators per generator, using greedy coloring. Thus reverse inclusion is realized for common flag representatives. In rank three the only strict inclusions have $L_1=0$, with a unique maximally mixed neutral target, so the graph for **any** such selection of the 29 representatives consists of the identities and 28 downward arrows, by (3). The same graph holds if the global covariance requirement is dropped and only strong one-form gates are required. In higher rank no claim of equivalence of different lifts with the same profile is needed.

**Literal gatewise strong duality on this regulator.** Suppose additionally each local Kraus operator commutes with $\mathcal D$ (acting trivially on ancillas). On $\mathcal H_0$ it then commutes with translation by $t^2$. Translate that gate far from any given single-edge $X$ or elementary plaquette $Z$ generator. The translated gate commutes with the generator by disjointness, and its compression is identical to the original compression. This is possible for every large $s$, since the diagonal two-step translation has orbit length $s/\gcd(s,2)$. These generators span the entire matrix algebra under products and linear combinations on $\mathcal H_0$, by §3. Thus each compressed Kraus operator is scalar on the neutral system (apply the argument to each ancilla matrix entry). Commutation with the shifts guarantees that this sector is preserved throughout. Only the identity system channel results there, including with trivial ancillas. This obstruction depends on the lattice regulator and leaves the continuum question open. In particular the downward twirls do **not** prove sufficiency for strongly duality-symmetric gates. Equation (3) needs no such literal duality assumption.

## 10. What remains open

In the usual surface picture assume that the charges condensing before EM gauging form an additive set closed under inverses, have trivial pairwise linking, and are preserved by the unbroken EM rotation. Then their support necessarily belongs to $\mathcal P_n$. The detector realizes every such support and the expected symplectic reduction and diagonal gluing at the level of charges. The bulk obstruction ensures the standard Fourier example cannot be replaced by a cohomological 2-type DW theory. These are independent checks in a sector of the problem.

We have not constructed all algebra objects, or proved that all these supports lift to them in the gauged center. In particular the detector does not classify decorations involving the quantum-symmetry lines, flux sectors, higher multiplication and coherence data, or duality-breaking boundaries. It does not show that two states with the same profile are in the same phase. Matching the microscopic defect networks to a full fusion 3-category, computing the non-invertible strong and weak symmetry categories and mixed topological orders, and proving the proposed equivalence and channel ordering for that category remain open. No theorem about general gapped mixed states is used to deduce those identifications.

## 11. Scope of the finite checks

The accompanying verifier uses exact arithmetic. It enumerates the rank-three spaces independently of the counting formula, searches for the lifts using the stated generators, checks the charge reductions, folding and all pairwise bulk compressions on $S^2\times S^2$, and exercises the lattice Weyl and projector calculations on finite cells. It checks examples of the moment identities and linked geometry and rejects corrupted data. These tests are reproducible checks on signs, normalizations and finite instances. The all-size arguments, the general 2-type obstruction and the distinctions between channel conditions rely on the proofs above.
