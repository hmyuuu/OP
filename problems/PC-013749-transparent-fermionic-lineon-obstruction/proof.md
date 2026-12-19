# A transparent fermionic lineon and an obstruction to two-way local channels

## Result and scope

I use the strong-operator, or coherent, notion of excitation. It keeps track of the action of an open operator on the support of a density matrix, including its phase in interference experiments. This distinction is essential for an invisible excitation. In the example even the entire density matrix is unchanged by conjugation by the open transporter.

**Theorem.** There is a bosonic commuting Pauli Hamiltonian in three dimensions, with two qubits per cell and a uniform gap, and a bounded-depth local Pauli dephasing of a pure ground state with the following properties.

* The output has a sector of order two movable along one axis only. Its entire finite fusion module is transparent to all remaining single-system remote detectors. A lineon exchange has sign $-1$.
* Suppose the output and a product $`\bigotimes_i\sigma_i`$ can each be obtained from the other by finite-depth local quantum channels. Then some **individual mixed factor** occupies a positive fraction of the volume and itself admits a nontrivial point endpoint movable along a line and impossible to move freely in the transverse directions. In particular the product cannot consist of an arbitrary pure state, conventional mixed orders with fully mobile point excitations, and decoupled two-dimensional layers, in any combination.

The second assertion includes a single pure target, with no Hamiltonian assumption at all. The channels need only work on the two specified density operators. They need not invert one another on any other input, protect any prescribed excitation, preserve translations, or be Clifford. The obstruction uses the exchange sign. Mere loss of detectors would give no such argument.

The key step is to prepare each proposed product factor from a separate copy of the mixed state, then run the putative reverse channel. Pulling the exchange back through this circuit gives a local charge measurement on each doubled input. Independence of distant regions forces a definite charge on each copy. If they all vanished the arms of the exchange could be replaced by separate endpoint operations, giving the wrong sign. The remaining work is to locate those charges on the physical factors.

Here and below the theorem is for **exact** finite-depth channels on arbitrarily large periodic lattices, $L=2^m$, with uniform ranges and depths, local product work registers and local discards. Equivalently we can use bounded-depth unitary dilations with fresh local pure registers, by retaining the environments of all gates. There is no nonlocal shared randomness resource. All systems are bosonic. A layer can have arbitrary internal correlations and geometry, with $O(L^2)$ occupied cells per layer. In fact a uniform $o(L^3)$ bound suffices. The number of layers may grow. The proof is size by size for sufficiently large $L$. If the list of factors varies with $L$, the resulting forbidden endpoints have uniform microscopic bounds and unbounded separation.

### Operational meaning of the claims

For a state $\tau$ with support projection $S$, an operator action means $U S$, equivalently $U\sqrt{\tau}$. One can compute with the vector obtained by applying $U$ to the physical half of a purification, since equality there is precisely equality of actions. Reference degrees of freedom are **never** available to the physical operators. Product work registers may be included. The local Hilbert space and local circuit workspace have uniformly bounded dimension, as usual for a spin lattice. Overall phases of representatives are immaterial, with adjoints paired in statistical processes.

1. Point endpoints of an open string are bounded regions. For a separated pair we require a unitary representative on a bounded-width tube, and the same action representable away from any given ball missing the endpoints with a fixed microscopic buffer. We use boxes in the lattice sup metric, small compared with the system, allowing arbitrarily large such tests as $L$ grows. Avoidance is one ball at a time. In particular the string leaves no local trail, even on the state with a reference. Local changes at endpoints are allowed. Vacuum actions at separated endpoints include the span of products of operators in their separate bounded neighborhoods. A superselection distinction here will be witnessed by orthogonal subspaces of actions that cannot be connected by such local changes.
2. Motion is implemented by local operations extending the string while leaving the other endpoint alone. A necessary property for **fully mobile point excitations** in this algebra is that a nontrivial point charge which can be pair-created and hopped arbitrarily far along a line can also be taken arbitrarily far transversely, with bounded endpoint size and no leftover defects, away from its distant partner. Blocking a fixed number of cells is harmless. Even a single nonzero branch of such a transport will be allowed in the impossibility proof. This condition only concerns point endpoints, allowing also loop excitations. We will exhibit the offending unitary strings and bounded-step hops on the factor itself, without assuming that product superselection sectors split or that a channel induces a functor on them.
3. A remaining detector acts far away, with a definite vacuum action $D S=\lambda S$. Detection by a relative eigenvalue uses $D U S=\lambda' U S$. This covers arbitrary shapes and products, including limits of remote operators. The associated pairing is multiplication of relative phases, or addition of their arguments in $\mathbb R/\mathbb Z$. In our example we also check all single-system measurements. A weak symmetry preserving $\tau$ by conjugation but lacking a definite vacuum eigenvalue is not a strong detector. A comparison with a reference can distinguish coherent actions even when no physical detector can.

These conventions specify what is meant by fully mobile and by invisible in the question. No classification of conventional mixed orders is used. Section 6.2 treats vanishing global errors for the pure and layer comparison only. I do not treat quasi-local tails or a convention that identifies all actions giving the same conjugated density matrix.

## 1. The prism and its two framings

Write $R=\mathbb F_2[x^{\pm1},y^{\pm1},z^{\pm1}]$, with variables acting by unit translations. Use its periodic quotient $R_L$ when working on the torus. Put

```math
 g=1+x,\qquad p=1+y+y^2,\qquad f=z+p,\qquad
 H=(g\ \ f),\qquad k=(f,g)^t .
```

There are two edge types at every cell, a bond and a four-site interaction. Their incident vertices are the columns $h_e$ of $H$. Thus $H a$ is the boundary of an edge selection. Transpose on binary arrays means ordinary matrix transpose, including inversion of translations. Let $`K_0=k R_L`$. In the infinite Laurent ring

```math
 \ker H=kR .
 \tag{1}
```

Indeed $g$ is prime and does not divide $f$. The same argument works for the transposed complex. In particular a cycle supported in a nonwrapping box, with a margin for the finite differences, belongs to $K_0$. We need no assertion of exactness around the torus.

Choose a finite-range binary matrix $T$ with

```math
 T+T^t=H^t H,\qquad T_{ee}=0 .
```

This is possible since every column has even weight. Orient each unordered interacting pair once. For definiteness, compare the tuple of signed shortest relative displacements and ordered types with the reverse tuple lexicographically, for $L$ greater than twice the stencil diameter. For the corresponding single-qubit basis vectors write

```math
 P_e=X_e Z^{T e},\qquad \widetilde P_e=X_e Z^{T^t e},
 \qquad A_v=Z^{H^t v}.
```

A product $P(a)$ denotes the Pauli with labels $(a,Ta)$, up to phase. Use Hermitian involutions when required. The commutator signs of two $P$'s are

```math
 (-1)^{(Ha)\cdot(Hb)},\qquad
 [P_e,\widetilde P_{e'}]=0 .
 \tag{2}
```

Here the first expression gives the sign in interchanging the two operators. An $A_v$ measures the boundary bit at $v$ through its commutator.

For clarity there is a local consistent sign choice for closed operators. Use formal anticommuting Majoranas $\gamma_v^2=1$ in a calculation only. For each column of weight $w$ take the ordered product of its incident Majoranas in a fixed order of offsets, times $i^{w(w-1)/2}$, a Hermitian involution $m_e$. The signs on interchanging two such monomials are exactly (2), by even weight. The $`P_e\otimes m_e`$ are commuting involutions. For $Ha=0$ their product is $C(a)\otimes 1$, where $C(a)$ is a signed $P(a)$. Thus $C$ is multiplicative on cycles, with no negative identity relation, since the $X$ label is $a$. In particular the elementary $C(kv)$ are local bosonic operators. No physical fermions are needed.

Take

```math
 {\cal H}=-\sum_v A_v-\sum_v C(kv).
```

All terms commute. Averaging the signed group of $C(K_0)$ on the all-zero computational vector and normalizing gives a pure ground state $\psi_0$, since $H K_0=0$ and the identity contributes a nonzero amplitude. The gap is at least two. There is local topological indistinguishability. A Pauli $(a,b)$ of bounded support commuting with the terms has $Ha=0$. After stripping $C(a)$ using (1), the remaining $Z$ label is in $\ker k^t=\mathrm{im}H^t$ locally by the transposed argument. It therefore acts as a scalar. The $A$-defects of $P(a)$ cost two each, with no $C$-defects. Their restricted mobility is proved below.

Apply, once for every edge,

```math
 {\cal N}_e(\tau)=\tfrac12(\tau+\widetilde P_e\tau\widetilde P_e^\dagger).
```

The channels commute and a bounded coloring suffices for disjoint gates in each layer. The initial stabilizers consist of $C(K_0)$ and all $Z^b$ with $b\perp K_0$, by the orbit construction. The first group survives intact. Every nonzero extra $Z^b$ is removed by a twirl at an edge with $b_e=1$. Hence

```math
 \rho=\frac{\Pi}{\mathrm{Tr}\Pi},\qquad
 \Pi=|K_0|^{-1}\sum_{a\in K_0} C(a).
 \tag{3}
```

Its rank is at least $2^{L^3}$. The choice of logical state avoids inserting extra nonlocal stabilizers into (3).

## 2. Fusion, statistics and detection

The finite charge module generated by the open $P$'s is

```math
 {\cal Q}=R/(g,f)=\mathbb F_2[y^{\pm1},p^{-1}],
 \qquad x\mapsto 1,\quad z\mapsto p .
 \tag{4}
```

The quotient records finite endpoint patterns modulo those created locally. A bond string gives a pair separated along $x$. A transverse translation fixing a nonzero charge would require $y^a p^b=1$, hence $a=b=0$ by unique factorization. This is a lineon theory with no mobile transverse composites of nonzero charge. On the torus the analogous quotient is

```math
 {\cal Q}_L=\mathbb F_2[y]/(y^L+1).
 \tag{5}
```

Indeed $p^L=1$ there by Frobenius. Equalities between bounded patterns at a common origin in (5) lift to (4) for large $L$, by clearing fixed denominators and comparing degrees. The same holds inside a box of width $o(L)$. A bounded pattern zero in (4) has a bounded local preimage under $H$, uniformly for fixed size since there are finitely many patterns. These observations will also apply to localized syndromes below.

For $s$ a power of two,

```math
 f^s=1+y^s+y^{2s}+z^s.
 \tag{6}
```

Thus $f^{s-1}$ on the second type creates four well-separated endpoints. Take three arms meeting at the origin, two opposite long $x$-strings $A,C$ and this transverse operator $B$. Each pair of boundaries overlaps once. By (2)

```math
 C B^\dagger A^\dagger C^\dagger B A=-I .
 \tag{7}
```

The letters here are Hermitian Pauli representatives. This is the exchange in which the middle lineon can be replaced by the other three in (6) to clear the line. The reversed triple has the opposite sign, independently of rephasing. It is a statistical obstruction on the surviving actions, as the local-channel argument below will show.

Every $P(a)$ preserves $\Pi$ and commutes with the noise operators. Representatives differing by an elementary cycle agree up to phase on $\Pi$. In fact **a representative can avoid any prescribed box free of endpoints with a fixed buffer**. Here is the local calculation. For $a=(u,v)$ with $gu+fv=0$ in a slightly enlarged box, solve $g t=v$ by integration along $x$ there. Then $u+ft$ is independent of $x$ in the inner box. Cancel it by adding to $t$ an $x$-independent solution of $f t'=u+ft$, obtained recursively in $z$ since $f=z+p(y)$. For this finite rectangular problem one may extend the right side arbitrarily in $y$, solve row by row starting at the top with the needed exterior values, then restrict to the box with a stencil margin. Extend the resulting local $t$ to a torus array arbitrarily. Adding $kt$ clears both entries in the requested box. Allow a further fixed margin for $T$. This also works for the difference of two patterns identical near the box.

For every $D\Pi=\lambda\Pi$ we have $D P(a)\Pi=\lambda P(a)\Pi$, even without a support restriction on $D$. All ordinary outcome probabilities are unchanged because $P(a)\rho P(a)^\dagger=\rho$. Thus the pairing vanishes on this whole submodule, even against detectors of unbounded transverse extent. Before the noise, a product of $A_v$'s over a large box detects the charge at a single interior endpoint by parity. It lives near the boundary since both column weights are even. It loses its definite eigenvalue. The doubled checks used next to prove that these actions are distinct are not remaining physical detectors.

## 3. Local facts about actions on the projector

Let $\Omega=|\Pi\rangle\!\rangle/\sqrt{\mathrm{Tr}\Pi}$ be the vectorization of $\Pi$ in a physical and a conjugate reference copy. An operator written on the left acts on the physical copy. Work bits in a fixed product state can be adjoined. Extra local finite-dimensional registers can be embedded in qubits, extending gates unitarily. The following facts explain why arbitrary channels can be handled.

### 3.1. Local checks and absence of correlations across a buffer

The commuting doubled checks $`A_v\otimes A_v^*`$ and $`P_e\otimes P_e^*`$ fix $\Omega$, as do the left closed stabilizers. The state

```math
 |a,b\rangle=(X^a Z^b\otimes I)\Omega
```

has respective binary check syndromes

```math
 c=Ha,\qquad d=b+T^t a .
 \tag{8}
```

Distinct Pauli vectors are orthogonal unless proportional, since the Pauli expectation in (3) vanishes off its signed group up to phase. In particular the vectors provide an orthogonal basis after identifying repetitions on the space of physical actions. Ancilla computational labels can be included. For a transporter $P(a)$ the syndromes are $Ha,H^t Ha$.

If a vector made by a physical action has these checks unviolated outside separated bounded endpoint boxes, every nonzero Pauli component has $c,d$ supported in those boxes. At each box record the class of its part of $c$ in (5), with the actual position included. They sum to zero in each component. A change within a bounded neighborhood of just one endpoint can add only $H$ of a local array to its $c$. This remains true for linear combinations by Pauli expansion. For a doubled operation, either half contributes the same type of change to the first checks. These are orthogonal charge spaces, stable also under adding product work bits. This proves the promised nontriviality in (4) against arbitrary local endpoint operators. In particular a local pair of separated operations cannot implement the open lineon action.

This distinction already prevents direct realization of the same invisible, orthogonal pair action on a pure state with the full remote operator algebra. For a pure vector $\psi$, take $B$ to be the union of two disjoint endpoint neighborhoods and $F$ its complement. The span of endpoint operators on $\psi$ equals $`\mathcal H_B\otimes\mathrm{supp}\psi_F`$, by Schmidt decomposition and the fact that products span the algebra on $B$. An orthogonal pair vector would be detected by the reflection $`2\mathrm{proj}(\mathrm{supp}\psi_F)-I_F`$ on $F$. The neighborhoods may grow while separated for the pair above, by (8) and (5). This observation allows an arbitrary exterior detector for the pair. It does not assume that the reflection is a particular geometric braiding process. Crucially, it does not suffice for two-way inequivalence, since such channels need not preserve orthogonal pair actions.

We will use the exact factorization

```math
 \Omega_{B F}=\Omega_B\otimes\Omega_F
 \tag{9}
```

for a box $B$ (both copies), and **all** sites $F$ beyond a fixed buffer, provided $B$ has room to unwrap. Subscripts on states denote reductions. To see this, a doubled Pauli $`M\otimes N^*`$ has nonzero expectation precisely if both Paulis centralize the closed stabilizers and $MN^\dagger$ is a closed stabilizer up to phase. Indeed the expectation is the normalized trace of $\Pi M\Pi N^\dagger$. For support split between $B$ and $F$, centralization splits by locality of the generators. The label of $MN^\dagger$ is $(a,Ta)$ with $a\in K_0$. Both $Ha=0$ and the dressing equation split across the gap. By (1) the piece in $B$ lies in $K_0$, hence so does the rest. Each piece therefore acts on $\Omega$ by a scalar. This proves (9) by Pauli expansion, including the case of zero expectation. It holds for products of copies, and for any Pauli translate of the vector. In a bounded-depth circuit image the needed buffer just increases by a constant, by disjoint past light cones.

### 3.2. A local form for coherent superpositions

Consider a vector produced on $\Omega$ by a physical operator in a nonwrapping box of width $o(L)$, possibly with work bits. Suppose (8) and the work bits are vacuum away from a bounded number of well-separated endpoint boxes of fixed size. Suppose also that each endpoint class is definite. Pick a reference boundary $c^0$ with those classes in the boxes, and a reference $a^0$ with $Ha^0=c^0$ in a common nonwrapping box. Such a choice can start from any nonzero component and adjust each boundary locally by (4)–(5).

The vector belongs to the span

```math
 \left(\prod_{u\ \mathrm{endpoint}} O_u\right) P(a^0)\Omega ,
 \tag{10}
```

where each $O_u$ acts in a fixed enlargement of its endpoint, and the notation includes work registers in their initial state. In fact for a component $(a,b)$, $H(a+a^0)$ can be filled by a sum $H\ell$ of local endpoint fillings. Then $a+a^0+\ell$ is a finite cycle, hence in $K_0$. Also $b+Ta=d+H^t c$ is local to the endpoints. Strip the cycle on the right, absorbing signs in coefficients, to obtain (10). For vanishing classes one can take $a^0=0$. We only use (10) for strings or finite patterns in such boxes, so a torus logical operator is never silently stripped.

Here is a useful precise tensor interpretation of (10). For each endpoint let $B$ contain the permitted $O_u$, let $J$ be a fixed surrounding annulus, and let $F$ be the rest. For the pure background $P(a^0)\Omega$, (9) gives a product reduction on $BF$. By a change of basis on $J$, allowing an isometric embedding if necessary, the background splits into a pure vector on $B J_1$ and a pure vector on $J_2 F$. Indeed diagonalize the two reduced states and purify their product by separate Schmidt partners. Any two purifications are related by an isometry on the purifying support, as follows by matching Schmidt vectors. The local splitting can be fixed from the reduction on $BJ$ alone, since once its $B J_1$ marginal is pure that block factors in every extension.

Do this on disjoint neighborhoods, separately for each copy of the input. The **entire** span (10) now varies only on the endpoint blocks $B J_1$, leaving a fixed pure rest. If the actual vector is a bounded-depth unitary image of the original product of $\Omega$'s and work bits, its endpoint blocks at different endpoints have product reductions by (9). Their joint state is pure, so each endpoint block is pure, though different copies at that endpoint may be entangled. In the zero-class case the actual vector can therefore be made from the vacuum by separate unitaries in the endpoint neighborhoods, possibly using both halves. Local basis changes here are a proof device. A unitary on the block taking one vector to the other can be implemented on the neighborhood with extra local pure workspace, by extending the isometry and undoing the basis change.

## 4. Pulling back the exchange

Assume two-way channels as in the theorem. For **each** factor take a separate input copy of (3) and the forward channel followed by restriction to that factor. This prepares the product exactly. It is a mathematical test of the proposed conversions. All light-cone radii are uniform even if the number of copies grows, since these are disjoint parallel dilations. Denote the dilation for factor $i$ by $F_i$, retaining its unused output, and write $`F=\bigotimes_i F_i`$. Include the reverse channel's fresh registers as an additional pure factor, with an identity preparation or an unused independent input. Let $G$ dilate the reverse channel, acting only on the factors and its fresh registers. Use

```math
 |\mathcal V\rangle=\bigotimes_i |\Omega_i\rangle,\qquad
 W(a)= F^\dagger G^\dagger P(a) G F .
 \tag{11}
```

Each $\Omega_i$ includes initial work registers and the conjugate copy when needed. The circuits in (11) act only on the physical halves, tensoring by identities throughout. Every $W(a)$ is a unitary circuit of uniformly bounded depth, supported near the chosen edges regardless of their number. The output marginal before $P(a)$ is $\rho$. Hence changing $a$ by $K_0$ gives the same vector $W(a)\mathcal V$ up to phase. In particular the box avoidance calculation applies through the light cones.

For endpoints separated by more than a sufficiently large fixed constant, the following conclusions hold.

* All checks (8) on each copy and all initial work bits have their vacuum values away from fixed-radius endpoint boxes. For each check separately, choose a representative missing its light cone. This is an eigenvector statement, even for a non-Pauli $W$.
* The joint distribution of the measured $c$'s in distinct endpoint boxes is a product by (9) and the bounded depth of $W$. Their classes sum to zero by (8). Independent variables in an abelian group with deterministic sum are individually deterministic, by varying one value at a time in their joint support. This applies to the whole tuple of copies.
* The local reduced vector state in any fixed neighborhood of an isolated endpoint depends only on the endpoint there, once the other endpoints are sufficiently far. Indeed for two choices their relative Pauli has zero boundary nearby. Use a representative of the difference avoiding the enlarged neighborhood and multiply it **on the left** of the first operator. The phases in (2) do not matter. The two resulting vectors agree locally. The same reasoning applies to the background in (10) when its local boundary has been fixed.

Write $`b_i(u)\in{\cal Q}_L`$ for the resulting class on copy $i$ of one endpoint at $u$. It can be defined using a long $x$-pair anywhere. It is a translate of a pattern of uniformly bounded radius. No covariance of the channels was assumed.

**Some $b_i(u)$ is nonzero.** Otherwise take (7) with separations growing, for example of order $\sqrt L$. Write $`U_A,U_B,U_C`$ for the three pulled-back Hermitian involutions. By (10) and its tensor interpretation,

```math
 U_j\mathcal V=V V_j\mathcal V,\qquad j=A,B,C ,
 \tag{12}
```

where $V$ is the same unitary at the origin, since the local reduced states there coincide. $V_j$ is supported at the other endpoints of arm $j$. Absorb phases in $V_j$. These supports miss the other arms even after all fixed enlargements. The relation $`U_B V\mathcal V=V'_B\mathcal V`$ holds for $`V'_B=U_B V_B^\dagger U_B^\dagger`$, supported near the distant endpoints of $B$. It follows that

```math
 U_C U_B U_A\mathcal V=V_A V'_B V V_C\mathcal V
 =U_A U_B U_C\mathcal V .
```

This contradicts (7), which holds as an operator identity under conjugation. This is where the anomalous sign forces a surviving nonlocal charge through **any** such factorization.

## 5. Where can the nonzero charge go?

### 5.1. No pure factor can take it

Fix a long, nonwrapping $x$-pair with one endpoint $u$. Suppose $\sigma_i=|\psi\rangle\langle\psi|$. Expand $G^\dagger P(a)G$ across this factor and all others, acting on the product of their purifications. Contract the other factors against a bra giving a nonzero slice. On $i$ this gives an operator $K$ on the designated output alone, supported in the thickened string. In input coordinates $`M=F_i^\dagger K F_i`$ acts on the physical half with work bits. Its vector $M\Omega_i$ has exactly the charge classes above, since the checks and their spectral projections on this copy commute with slicing. By (10) it is a linear combination of local endpoint modifications of $P(a^0)\Omega_i$.

Apply $M$ and its complex conjugate on the two halves. This is nonzero. Indeed in coordinates $`F_i\otimes F_i^*`$ the original doubled vector factors as

```math
 |\psi\rangle\,|\psi^*\rangle\,|\text{rest}\rangle ,
```

by purity of both marginals, and the two actions give $K\psi$ and its conjugate. On the other hand

```math
 (M\otimes M^*)\Omega_i
 \ \in\ \mathrm{span}\{\text{operators in the endpoint neighborhoods acting on }\Omega_i\}.
 \tag{13}
```

To check this carefully, the expansion on the left half is an equality on its whole input support by vectorization. The conjugate equality holds on the right, by conjugate swap invariance of the projector vector with its work bits. The two substitutions can be made simultaneously because they concern separate input supports. The common background cancels since $`P(a^0)\otimes P(a^0)^*`$ fixes $\Omega_i$.

Conjugate (13) into the $`F_i\otimes F_i^*`$ coordinates and contract everything except the first designated factor against the nonzero conjugate output and the rest. The left side gives a nonzero multiple of $K\psi$. The right side lies in the span of operators near the separated endpoints applied to $\psi$, by expansion across the factors and bounded light cones. Tensor back the untouched purifying systems and undo the coordinate change. This places $M\Omega_i$ in the local endpoint span of the vacuum, forcing $b_i(u)=0$ by (8). This argument is independent of correlations or possible degeneracy in a hypothetical pure ground state.

### 5.2. A nonzero copy has volume support

The pair relation makes $b_i(u)$ independent of $x$, since any two positions on a line can be compared with a third far from both. Write

```math
 b_i(x_0,j,k_0)=y^j p^{k_0} q_{j,k_0}.
```

The $q$'s range over images of a fixed finite set of bounded Laurent patterns in (4). Use (6) at a **fixed** power of two $s$ large compared with the light cones and pattern sizes. The zero sum of the four classes gives, suppressing $i$ and writing $k_0=h$,

```math
 (q_{j,h}+q_{j,h+s})
 + y^s(q_{j+s,h}+q_{j,h+s})
 + y^{2s}(q_{j+2s,h}+q_{j,h+s})=0 .
 \tag{14}
```

Multiply by a common $y^D p^D$ to make all the bounded patterns ordinary polynomials of degree less than $s$. The three blocks have disjoint degrees and do not wrap for $`L>3s`$. Hence the four $q$'s coincide. In particular the array is periodic with step $s$ in both transverse directions. A nonzero value occurs at least $L^3/s^2$ times in space.

At any point farther than a fixed radius from the occupied sites of factor $i$, its $b_i$ vanishes. Indeed $G^\dagger P G$ uses no sites of that factor near the point, so conjugating by $F_i$ leaves its input checks there untouched. This proves the volume bound and excludes each decoupled layer separately. It does not require an assumption about how lines intersect a layer.

### 5.3. A charged factor actually has restricted point excitations

We give the extraction argument, since a charge on an auxiliary copy alone would not prove a mobility restriction on $\sigma_i$.

Fix $i$ and a line with $b_i\ne0$. Take long $x$-intervals $I=[u,v]$ on this line in an $o(L)$ window. All separations are larger than a fixed constant. Write $\Delta_I$ for the reduction of $W(I)\mathcal V$ to the **whole** doubled input copy $i$, including work bits. We use $I$ also for its bond selection. In coordinates $F_i$ on the physical half, call the designated output $D_i$, and all other systems $E_i$. Together these purify $\sigma_i$ before the string. Write $\Delta_0$ for that pure initial state. We switch coordinates as indicated, always retaining $E_i$.

Two facts suffice.

**(a) Localized purification.** In input coordinates $\Delta_I$ can be purified using a bounded register at each endpoint, with a fixed local way of appending the purification at any common endpoint of different intervals.

Here are details. In (10) choose at each endpoint and in each copy a fixed local boundary representing its class, for example a pattern from one nonzero component there. Any other choice in that class differs by a bounded filling as above, so one can use these choices simultaneously. The reference $P(a^0)$ is a product over copies. The local reduction of this background on an enlarged endpoint neighborhood is the same for every interval sharing that endpoint, by box avoidance. The annular splittings of Section 3.2 can thus be fixed there once and for all. After splitting, the full vector is a pure block at each endpoint times the unchanged pure rest of the background. Each block is independent of the distant endpoint, up to phase, by the local reduction statement of Section 4. The rest factors over input copies, since the background and the splittings do.

Tracing out the other copies therefore leaves a fixed mixed block at each end of copy $i$, tensored with its pure rest. Purify each mixed block separately in a local register and undo the splittings. This can equivalently be done by a fixed local channel on the doubled neighborhood that replaces the isolated block by its chosen purification with the extra register. This last operation is used to compare reductions mathematically. It is not a physical step in string construction. It has bounded support also in $F_i$ coordinates. Isometric splittings can be taken on the support of the annulus with unused local workspace. The new purified block stays in the original subspace because its marginal is unchanged.

**(b) Physical realization and hopping.** Let $|\Phi_I\rangle$ denote the purifications from (a) in $`D_i E_i`$ coordinates, with unused registers set to zero. There is a unitary on $D_i$ in a bounded-width tube about $I$, with the endpoint work registers, taking the initial purification to $\Phi_I$. The same action can avoid any prescribed test box away from the endpoints.

Indeed, before tracing out the other copies, in the $F$ coordinates the operation is $G^\dagger P(I)G$. It acts on the designated physical outputs alone, in that tube. Consequently $\Delta_I$ and $\Delta_0$ agree on the whole complement of the tube in $D_i$ **together with all of $E_i$**. The same holds with a test box in place of the complement, by choosing an avoiding representative. Purifying on additional registers at the ends leaves those equalities intact. Matching Schmidt vectors gives the asserted physical unitaries, which never touch $E_i$. In particular for a tube representative $U$ and an alternative $U'$ avoiding a long box in its interior, $U'^\dagger U$ is a closed strong symmetry on the input support with its initial work bits. It has $U$ as its open part through that box.

For intervals sharing $u$ and ending at $v,v'$, the relative full operation in $F$ coordinates is supported near the segment $vv'$, since the bond selections cancel on the overlap. Thus the two $\Delta$'s agree on the complement of that physical segment with all of $E_i$ retained. This equality persists after appending the common purification register at $u$, by the fixed local map in (a) disjoint from the segment. The other purification registers lie in the segment enlargement. Schmidt matching again gives a unitary there on $D_i$ and the registers only. Taking a fixed step size gives bounded local hops, starting with a sufficiently large but fixed initial pair. Interchanging the roles of the ends gives the other hops. If tests and moves need workspace it can be supplied at all sites in its zero state. Thus this is a family of point excitations of the individual factor in the operational sense above.

The hop can even be chosen independently of the distant partner. To see this, take on each copy a common normalized boundary pattern along this line, translated to the two ends, possible by longitudinal constancy. For the background use that pattern times the straight bond string. In doubled coordinates $\Phi_I$ is then the background on copy $i$ modified by fixed separate unitaries at the two ends including the purifying registers. This follows by mapping the pure background block to the chosen purified block in (a). Two neighboring intervals thus differ up to phase by a fixed unitary $J$ near the hop on the enlarged system, undoing one endpoint modification, changing the background by the short Pauli segment and applying the new modification. The reduction there before the hop is independent of the distant partner. For a physical hop $U$ obtained above, $|\langle J^\dagger U\rangle|=1$ on that initial vector, with both operators expressed in the same coordinates. This local equality holds for every sufficiently distant partner and gives the same hop up to phase.

**Transverse motion is impossible.** In input coordinates the purified pair remains in the definite nonzero class at $u$, since its reduction there has that property. Even a nonunitary physical operation away from $u$ preserves this class on every nonzero result, by the light cone of $F_i$. Bounded redressings at $u$ cannot change it either. If the new action has point endpoints only at $u,w$, its ability to avoid local test boxes forces all $c$'s outside fixed neighborhoods of $u,w$ to vanish just as in Section 4. This argument uses the original purification of $\sigma_i$ and the new physical representatives, with $F_i$ undone. In particular a test on a reference site needs no physical access to it. The class at $w$ must cancel the one at $u$ in (5).

Translate $u$ to the origin. The requirement is $q=y^a p^b q'$ where $(a,b)$ is the transverse displacement, $q\ne0$ is bounded and $q'$ ranges over bounded patterns. For displacements of order $o(L)$ this lifts to (4). For each pair of nonzero patterns there is at most one such $(a,b)$, by the two valuations at $y$ and $p$. Thus no unbounded transverse displacement in this window is possible with fixed endpoint size. The same checks rule out local annihilation. In particular an arbitrary conventional factor with only fully mobile point charges cannot be this factor. This conclusion uses actual localized actions on the factor, not an assumption that physical access to its purification is possible.

Combining Sections 4 and 5 proves the theorem.

## 6. Two refinements

### 6.1. The exchange parity is conserved at every site

In fact, at every $u=(x_0,j,h)$,

```math
 \sum_i q^{(i)}_{j,h}(1)=1\quad\text{in }\mathbb F_2 .
 \tag{15}
```

Evaluation is well defined since $p(1)=1$. Choose the transverse scale in (7) to be a sufficiently large power of two divisible by the period in (14), with all arms in a nonwrapping box. For each copy choose a bounded vertex pattern $r_i$ at the origin representing its position-normalized $q^{(i)}_{j,h}$. Its translates represent the classes at **all** endpoints of the three arms by (14) and longitudinal constancy. For each arm selection $a_j$, take the background Pauli with edge selection $`r_i a_j`$ on copy $i$, multiplying both entries by the polynomial. Its boundary is $`r_i H a_j`$. Write $R_j$ for the product of these Hermitian background Paulis over the copies.

On the doubled space replace $U_j$ by $`U_j\otimes R_j^*`$, where the second operator acts on the reference. These remain involutions. On the initial vector this amounts to applying $R_j^\dagger$ on the physical side **before** $U_j$, because $R_j$ preserves the projector. Equivalently, acting on $U_j\mathcal V$ on the reference flips the first checks by exactly the background boundary. Thus all endpoint classes cancel. The required local agreement at the junction still holds. In the relative operator the physical and reference parts can each be cleaned there, since the latter is an ordinary Pauli difference with zero boundary nearby and closed reference stabilizers also fix the initial vector. The opposite halves commute. The zero-class argument (10)–(12) therefore forces sign $+1$ for these corrected arms. The reference arms contribute the sign

```math
 (-1)^{\sum_i |r_i|\bmod 2}
```

by (2), because their common junction pattern has self-overlap $|r_i|$ and their other endpoints are disjoint. The physical sign is $-1$, proving (15). This refines the obstruction to one involving an odd charge on at least one of the individual mixed factors. No physical access to the reference was used.

### 6.2. Stability against vanishing errors for pure factors and layers

For the comparison with an arbitrary pure factor and arbitrary decoupled layers **without extra bulk mixed factors**, the no-go also holds if both global trace distances tend to zero, assuming uniformly bounded on-site dimensions including circuit workspace. Here is a compactness argument specifying the order of limits.

Fix the radii and depths. Choose, in order, the endpoint check boxes from the light cones, the constant filling radius for differences of bounded equal-class patterns, the larger neighborhoods of (10) including the buffers from (9), and the separations needed for independence and agreement there. Choose a fixed power of two $s$ much larger than all these constants and the degree bound in (14). It suffices to use $x$-pairs at integer distances between $s$ and $2s$, and the four-point patterns at scale $s$. All test strings, comparisons at common endpoints and box cleanings in this argument now involve only bounded neighborhoods. In particular equality at separations $s$ and $s+1$ implies longitudinal constancy by subtracting these steps. The exchange can use arms of length $s$.

For completeness consider any sequence of placements of one of these finite tests or a bounded cluster of comparisons as $L$ increases. Only boundedly many factor sites and hence boundedly many nontrivial factors enter its enlarged light cones. Indeed each occupied factor site has dimension at least two in a bounded-dimensional cell. Label these factors consistently within the test and pass to a subsequence fixing that finite incidence pattern. The separate-copy construction is locally accurate. On any such bounded reverse past cone the tensor of actual forward marginals differs from the intended tensor by at most the sum of their individual trace distances, which tends to zero. Applying the reverse circuit therefore gives all tested output marginals with vanishing error. In particular for a fixed cleaning cycle with signed unitary $C$, the vector error in replacing it by the identity has square $2-2\mathrm{Re}\langle C\rangle=o(1)$. Such cleanings may be chosen of fixed extent by extending the local solution by zero beyond its stencil.

Pass to a further subsequence on which the finitely many local circuit gates converge, using compactness of fixed-dimensional unitary groups. Use a fixed translation-invariant framing and ordering within the translated Majorana columns. The local doubled Pauli expectations stabilize in all fixed nonwrapping windows by (1), the trace test of (9) and the local cycle signs. To see the last point, a fixed finite cycle admits a fixed finite filling in (1), so its sign is given by the same finite product of elementary signed generators. Thus one may apply the limiting local gates in these same windows on every sufficiently large torus. The limiting vector identities about vacuum checks, reductions, and cleanings are exact there. Outside the bounded string supports and a stencil margin the checks are automatically vacuum. This use of local limits does not presume that a thermodynamic limit of pure states is pure.

In more detail, define the label for each copy at a site by a most probable normalized class of its measured $c$ on the positive length- $s$ pair. Copies absent from the relevant cone have zero label. In any of the limits just described, independence and zero total charge force a point mass, with the same label for every tested arm at that site. Bounded classes can be compared in (4) by (5). Hence for sufficiently large sizes these discrete labels obey the exact pair and four-corner relations simultaneously everywhere. Otherwise choose a sequence witnessing a violation and take this local subsequence, on which the maximizing labels are eventually the unique limiting labels. The same reasoning applied to the three arms precludes all their labels being zero, by (12). The support argument and (14) exclude every layer with a uniform subvolume bound.

Here is the additional purity check in this limit. If the pure factor has a nonzero label along a sequence, take the corresponding fixed pair test. Expand its reverse operator as $`\sum_\alpha K_\alpha\otimes B_\alpha`$ across the designated pure output and all other outputs using a fixed finite local matrix basis for the latter. Contract the others against the initial purifying bra times $B_\beta^\dagger$. Some such slice has norm bounded away from zero along a subsequence. Otherwise the scalar product of the full unit vector with itself, expanded by its finitely many bra terms, tends to zero. The resulting local $K$ and $`M=F_i^\dagger K F_i`$ have bounded norms and can be taken convergent. The limiting vector has the nonzero definite class, since projection onto a wrong class on this copy commutes with the bounded slice and the wrong-class norm tends to zero.

Apply (10) and the simultaneous substitutions of (13) to that limiting local operator on the original doubled inputs. The local endpoint expansion has uniformly bounded coefficients. For example expand in the fixed finite Pauli basis, discard canceled terms, and use the bounded fillings, with only phases introduced. Replacing the limiting gates and operators by the actual ones gives (13) up to $o(1)$ in vector norm with a bounded endpoint operator. In $`F_i\otimes F_i^*`$ coordinates the unperturbed input vector is within $o(1)$ of $`\psi_L\otimes\psi_L^*\otimes\chi_L`$, since projection onto each desired pure marginal succeeds with probability $1-o(1)$. Also $`\|K\psi_L\|`$ stays bounded below by the slice bound. The contraction in Section 5.1 thus yields $M\Omega_i$ within $o(1)$ of the local endpoint span, contradicting the nonzero limiting class. This proves the refinement. It gives no numerical trace-distance constant and makes no stability claim for arbitrary additional bulk mixed factors.

## 7. Comparison and scope of verification

The [Physics Commons problem PC-13749](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13749) suggests the X-cube model as an entry point. I use a different fracton parent. The single transverse polynomial and its Frobenius translates give the volume argument (14).

* The fermionic Fibonacci prism, its lineon splitting and the exchange process already appear in W. Shirley, [Fractonic order and emergent fermionic gauge theory](https://arxiv.org/abs/2002.12026), especially Eq. (27) and Fig. 10. The shear and axis convention here encode the three collinear sites and one off-axis site by $1+y+y^2+z$. I use an incidence-matrix realization and derive the properties needed here directly.
* R. Kobayashi, A. Prem and M. Yu, [Realizing Braided Fusion 2-Categories as (3+1)D Mixed-State Topological Orders](https://arxiv.org/abs/2610.03864v2), Sec. II A, use different framings for noise and transport of a mobile fermion. Their discussion raises the fracton question. Their categorical ansatz or a stronger local-reversibility equivalence would not by itself prove the assertion for the channels here.
* E. Wickenden, W. Shirley, A. Beaudry and M. Hermele, [Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders](https://doi.org/10.21468/SciPostPhys.20.4.106), Sec. 3, and E. Wickenden's [Perimeter Institute seminar](https://events.perimeterinstitute.ca/event/1918/) motivate testing all compatible remote geometries. The perfect-pairing results for planon-only systems are not being applied to lineons. We prove left degeneracy directly, with no conjecture about detectability in arbitrary pure states.
* Q. Qian's [Physics Commons submission 3154, revised result and review record](https://github.com/OpenRSI-Foundation/physics-commons/issues/3154) already gives dual-framing fracton constructions, including a twisted Haah model and a fermionic X-cube example, and a pure-state obstruction with extra mixed resources restricted to mixtures of shallow preparations. The revised claim explicitly leaves unrestricted conventional factors open. The construction principle, strong-action interpretation, and pure-state question therefore have substantial prior overlap. The result here uses a different target and a separate argument for arbitrary layers and the necessary restricted endpoint in a bulk mixed factor. It imposes no shallow-preparation decomposition on these factors. It neither improves the quantitative constant in that submission nor proves its remaining comparison for its particular Haah target.

**Finite checks.** Run `python3 -I -S -B verify_all.py` without optimization. The accompanying transcript is its stdout. The verifier uses binary elimination, Pauli phases modulo four, and finite support sets. It checks periodic complexes, signed relations, cancellation of the extra pure-state stabilizers, a lost shell detector, exchange, and instances of doubled factorization and the endpoint quotient. It also checks local cleaning by ranks, the degree-block argument, transverse translations, fractal growth and exchange parity. For finite tests it uses index order to orient interacting pairs and order Majoranas, a valid local dressing and sign convention for the finite algebra. Zero dressing and a wrong noise framing must both be rejected. These checks do not quantify over channels or prove the asymptotic results. Those are arguments in Sections 3–6.
