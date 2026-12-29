# From infinite braid image to encoded gates

**PC-015294 (PC-15294) · Full Solution (proposed mathematical proof)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and conventions

**Theorem.** Fix a simple object $X$ of a unitary modular fusion category. If the braid image on some tensor power is infinite, then there are isometries
$$
 E_q:(\mathbb C^2)^{\otimes q}\longrightarrow
 \operatorname{Hom}(1,X^{\otimes n(q)}),\qquad n(q)=O_X(q+1),
$$
independent of the circuit and precision. For an $L$-gate circuit $U$ on $q$ qubits, with gates from a fixed finite algebraic one- and two-qubit universal library, a classical polynomial-time compiler gives a braid $b$ with
$$
 \|\rho(b)E_q-E_q U\|_{\rm op}\le\epsilon
$$
up to a common phase. For $L,q\ge1$, $0<\epsilon<1$, a length bound in elementary crossings is
$$
 O_X\big(L(q+\log^2(2L/\epsilon))\big).
$$
The fixed library is absorbed into the constants. As usual one can first compile specified bounded-arity gates to such a library, with polynomial overhead in the bit precision for polynomial-time computable entries. No density hypothesis is needed. In particular the answer to the card is **yes**.

This is encoded gate universality as asked: it bounds leakage as well as logical error. It is not a claim about preparing an arbitrary codeword from vacuum pairs by braids, about readout, about deciding infinitude, or about uniform costs as the category varies. All auxiliary states are fixed parts of the isometry. There are no measurements, projections, or fresh ancilla supplies in the gate procedure. The paper posing the issue [1] distinguishes this question from exact invariant evaluation; see also [2] and [3].

Here is the route. First prove that some infinitesimal braid motion transfers a charge which another such motion can detect. We do not assume this motion lies in a semisimple ideal. Next use a finite spectator packet to realize vacuum compressions at the Lie algebra level. A double crossing then gives a charge-conditioned Hamiltonian. Using it in both directions produces a coupling between two nonabelian simple Lie ideals. On suitable local irreducible spaces this gives all two-block gates. Finally lift all blocks at once back to the original category.

Use strict tensor notation, suppress identity factors where unambiguous, compose right to left, and write $c_{a,b}:ab\to ba$, $M_{a,b}=c_{b,a}c_{a,b}$. We use the standard rigidity, coherence and semisimplicity calculus of fusion categories. In particular bending an input to an output with a cup is a linear isomorphism, inverse given by a cap. In a unitary fusion category write $d_a$ for positive dimension and use the normalized spherical trace on $\operatorname{End}(W)$:
$$
 \tau_W(D)=d_W^{-1}\sum_z d_z\operatorname{Tr}(D_z),\qquad
 \|D\|_2^2=\tau_W(D^*D).
$$
Here $z$ runs over simples, and $D_z$ acts on $\operatorname{Hom}(z,W)$. Tensoring by identities is isometric for this norm and the operator norm. Normalized partial trace is orthogonal projection onto the retained endomorphism algebra, by the trace pairing. All closures below are ordinary compact matrix closures, **not** projective closures.

For an ordered tuple of simple strands $T$ (also denoting its tensor product), let $\mathfrak g_T$ be the Lie algebra of the closure of its pure braid image on the whole object, and $\mathfrak s_T=[\mathfrak g_T,\mathfrak g_T]$. We use the closed subgroup theorem and the standard compact Lie algebra decomposition into center and compact simple ideals. Finite-index restrictions do not alter the Lie algebra: the closure is a finite union of cosets of the smaller closed subgroup. A finite direct sum representation projects onto the closures of all its summands by compactness, hence surjects also on Lie algebras and their derived algebras. In particular we may take tuples of arbitrary nonzero objects, decomposing each strand separately: by naturality pure braids act diagonally on these tuple summands, identically on repeated copies. We may tensor local Lie actions by identities, conjugate by braids to rearrange strands, and cable a strand into a whole packet. The last assertion uses the hexagons with parallel, untwisted cabling, and naturality for any specified summand of that packet.

We use the following standard structure theorems, with their roles explicit. A symmetric fusion category is $\operatorname{Rep}(H,z)$ with the parity braiding from a central involution (possibly trivial), and its even subcategory is Tannakian [4, Thm. 2.43]. De-equivariantizing a braided category by $\operatorname{Rep}(G)$ gives a braided $G$-crossed fusion category whose equivariantization recovers the original [4, Thm. 4.44; 5, §3]. The forgetful tensor functor is faithful and dominant. On a subcategory centralizing $\operatorname{Rep}(G)$ its image is in the neutral component and the functor there is braided. For a central Tannakian subcategory this is the ordinary braided quotient; in the unitary setting it can be taken unitary [6]. In particular removing the even part of the Müger center leaves center Vec or sVec: centralizers commute with this quotient [4, Prop. 4.30], and the quotient of $\operatorname{Rep}(H,z)$ by $\operatorname{Rep}(H/\langle z\rangle)$ is Vec or sVec (restriction to $\langle z\rangle$). The same last observation applies to the image of a symmetric subcategory when only its own even part is removed. The image subcategory, closed under summands, is stable under $G$ since the forgotten objects are equivariant. We use the noncentral crossed quotient only as a proof device in §§3–4.

## 2. Transfer across a cut

For $D\in\operatorname{End}(AB)$ decompose it through the canonical linear isomorphism
$$
 \bigoplus_u\operatorname{Hom}(A,Au)\otimes\operatorname{Hom}(uB,B)
 \longrightarrow\operatorname{End}(AB),\qquad a\otimes b\mapsto (1_A b)(a1_B).                 \tag{1}
$$
Bend the outer legs to see the ordinary resolution of a Hom space through simple objects. Call $u$ with nonzero component a transfer. Iterating from the left gives a basis with bonds $u_0=u_m=1$ and vertices $u_{i-1}T_i\to T_i u_i$. At cut $i$ this is precisely the decomposition (1) by $u_i$, since the partial vertex strings give bases of the two Hom spaces by the same resolution.

## 3. A determinant lemma for crossed colors

We prove the ingredient needed to rule out a torus. It is important not to assume integrality or that taking determinants on an arbitrary subspace preserves torsion. Compare the regular-object determinants under different hypotheses in [5, §4].

Work in a braided $G$-crossed fusion category $\mathcal D$ with finite $G$. Use simple representatives, positive Frobenius–Perron dimensions $d_a$, and the structures $\mu_g:g(a)g(b)\to g(ab)$, $\gamma_{g,h}:g(h(a))\to gh(a)$, $c_{a,b}:ab\to g(b)a$ for $a$ of degree $g$, as in [5, Def. 3.1]. Use the normalized fusion product
$$
 a*b=\sum_t N_{ab}^t\frac{d_t}{d_a d_b}\,t,\qquad
 p=\frac{\sum_a d_a^2 a}{\sum_a d_a^2}.
$$
It is associative and $p*a=a*p=p$ by Frobenius reciprocity and the dimension equation. Extend functions on tuples multilinearly to distributions.

Consider a colored braid between tensor products of simple summands of induced objects $I(a)=\bigoplus_h h(a)$, with each summand **tagged** by $h$. At a positive crossing the left simple of degree $g$ passes the right $h(b)$ by the crossed braiding followed by $\gamma_{g,h}(b)$, replacing the right tag by $gh$ and exchanging positions [5, (22)–(23)]. This permutes tagged tuples. For a word returning a given tuple to itself let $D_t$ be the matrix of the resulting map on total simple $t$ in $\mathcal D$.

**Lemma.** For every additive logarithm $\ell:\mathbb C^*\to(\mathbb R,+)$ (no continuity assumed),
$$
 \sum_t d_t\ell(\det D_t)=0.                                        \tag{2}
$$
In a finitely generated group of such returning words the same weighted sum of ordinary matrix traces vanishes on its closure Lie algebra.

**Proof.** It suffices first to take $\ell$ surjective. Indeed $\mathbb C^*/\mu_\infty$ is a rational vector space of dimension continuum (divisible, torsion free, cardinality continuum), as is $\mathbb R$; any prescription from an existing logarithm on a finite set extends to a surjection by extending bases. This applies to the finitely many determinants in any one instance of (2).

Use fusion tree bases built from bases of $\operatorname{Hom}(t,ab)$, and choices identifying $g(a)$ with its simple representative. For an isomorphism between based objects of common dimension $d$, take the sum in (2) divided by $d$, calling it the cost. Costs add in compositions. A direct sum averages costs with weights proportional to dimensions; reordering bases costs zero. Tensoring with an identity leaves cost unchanged, because the block for $t$ is repeated with multiplicities $N_{tb}^r$ and $\sum_r N_{tb}^r d_r=d_t d_b$. Applying $g$ in transported bases also preserves cost: it just relabels the simples. For composite arguments resolve them first into simples, using transported bases for functors of composite arguments. Naturality then replaces a product argument by its distribution $a*b$. These rules follow directly on multiplicity spaces, whether or not the category has a fiber functor.

Let $F(a,b,c)$ be the associator cost from $(ab)c$ to $a(bc)$. The pentagon gives
$$
 0=F(b,c,d)-F(a*b,c,d)+F(a,b*c,d)-F(a,b,c*d)+F(a,b,c).
$$
Substituting $p$ first yields $F=\delta B$ with $B(a,b)=F(p,a,b)$ and
$$
 \delta B(a,b,c)=B(b,c)-B(a*b,c)+B(a,b*c)-B(a,b).
$$
Change the binary tree bases by cost $B(a,b)$ (multiply all basis vectors at this vertex by a scalar of that logarithm). The new cost is $F-\delta B=0$, by source basis change minus target basis change. This is a coordinate convention, not a change of category.

Now the cost $m_g(a,b)$ of $\mu_g$ from the ordinary product basis on $g(a)g(b)$ to the transported basis on $g(ab)$ satisfies
$$
 m_g(b,c)-m_g(a*b,c)+m_g(a,b*c)-m_g(a,b)=0
$$
by monoidal coherence, since both associator costs vanish. Thus $m_g=\delta u_g$ with $u_g(a)=m_g(p,a)$ and $\delta u_g(a,b)=u_g(a)+u_g(b)-u_g(a*b)$. Change the chosen basis of each transported simple $g(a)$ relative to its representative by cost $-u_g(a)$: the source changes by the sum on the two inputs, the target by the fusion average. This kills $m_g$ without altering ordinary associators. Equivalently one changes the chosen embeddings of representatives into $g(a)$, resolving $g(ab)$ by $g$ of the binary embeddings followed on their inputs by these same choices.

Monoidality of $\gamma$ now makes its cost $j$ for each $g,h$ satisfy $j(a*b)=j(a)+j(b)$, using successively transported bases for $g(h(a))$. Hence $j=0$ by averaging the first entry with $p$. The crossed hexagon [5, (5)] similarly gives $r(a,b*c)=r(a,b)+r(a,c)$ for the cost of the crossed braiding, since it uses only associators and $\mu_g$ besides crossings. Averaging $b$ gives $r=0$. Thus every step on a tagged tuple costs zero, including rebracketing and inverse steps. On return the basis changes cancel, proving (5).

Finally write $d_t=\sum_i q_{it}\lambda_i$ in a rational basis of the span of the dimensions. Taking logarithms that extract each rational coordinate in the finite span of the determinant classes modulo torsion, (2) implies $\prod_t(\det D_t)^{M q_{it}}$ is torsion for each $i$, with $M$ a common denominator. These are ordinary continuous characters with **finite** image on the finitely generated group, hence trivial on the connected closure component. Differentiate and recombine with $\lambda_i/M$. This proves the trace assertion without passing a discontinuous logarithm through a limit. $\square$

## 4. Noncentralizing transfers must exist

**Lemma.** In any unitary braided fusion category with an infinite pure braid image on some tuple, there exist transfers $a,b$ of elements of (possibly different) $\mathfrak g_T$ at some cuts, with $M_{a,b}\ne1$.

**Proof.** Otherwise the fusion subcategory $\mathcal E$ generated by all transfers is symmetric: the centralizer of any collection is closed under fusion, subobjects and duality [4, §3]. Use the crossed quotient $F$ by its even part $\operatorname{Rep}(G)$ as in §1. Every transfer becomes copies of $1$ or copies of the same neutral invertible fermion $f$, with $c_{f,f}=-1$. If there is no odd part, disregard $f$. In the odd case $g(f)\simeq f$ for every $g\in G$. It is **not** necessary that $f$ centralize the rest of the quotient.

On $n$ strands restrict to the finite-index subgroup $K$ of pure braids returning **all** tags for all initial homogeneous degrees, as in [5, §7]. For clarity, at a positive crossing with current degrees $r,s$ the new degrees are $rsr^{-1},r$ and the second strand's tag is left multiplied by $r$; negative crossings invert the rule. The braid relation follows by substitution. This is a permutation action on finite data, and $K$ is finitely generated by finite index. For $\beta\in K$ let $B_\beta(W_1,\ldots,W_n)$ be its action on the identity-tagged summands of induced homogeneous objects of $\mathcal D$. Here and below $\mathcal D$ denotes the crossed quotient. These actions are natural for *all* morphisms of the $W_i$ in $\mathcal D$, by functorial induction. On a tuple of original objects $T_i$, every choice of summands $W_i\hookrightarrow F(T_i)$ gives an invariant tensor summand with exactly this action: extend each inclusion to $I(W_i)\to T_i$ by the equivariant structure (induction adjunction), and use braid naturality. This also proves that the action transported through a crossing between tuples is the usual conjugation on tagged summands; one can take the identity tag of the resulting simple instead by the same adjunction. All assertions about limits can be taken in the faithful image of endomorphism spaces; the crossed quotient need not have chosen orthonormal bases.

Let $D\in\mathfrak g_T$ and restrict $F(D)$ to a tuple of simples $W_i$ as above, writing $D_W$ for the result. By (1) at the first cut, with $W=W_1$, $R=W_2\cdots W_n$, this is of the form
$$
 D_W=1_W\otimes D_0+(t\otimes1_R)(1_W\otimes h),\qquad
 t:Wf\to W,\quad h:R\to fR.                                      \tag{3}
$$
Indeed apply the monoidal functor to (1), restrict by the split inclusions and retractions on each side, and bend the bond, using $f^*=f$. The space of $t$ is at most one-dimensional. We show the second term vanishes even if $fW\simeq W$.

Fix an isomorphism $s:fW\to W$ in that case. For $\beta\in K$ one has
$$
 B_\beta(fW,W_2,\ldots)=\xi_\beta(1_f\otimes B_\beta(W,W_2,\ldots))    \tag{4}
$$
for a scalar. Here is a verification to account for the crossed action. Use the equivariant tensor product $I(f)\otimes I(W)$ on the first strand and split that strand into two parallel strands. By the preceding adjunction this computes the left side on the indicated summands. The tag updates of the $W$ strand and the other strands are unchanged on deleting the $f$ line: $f$ has degree identity, and on being passed over its tag changes together with that of $W$. In particular both tags return. Identify every tagged $g(f)$ with $f$. Passing $f$ over a simple $V$ is its neutral half-braiding $z_V=c_{f,V}$, up to scalar. Passing $V$ over $f$ is a scalar times $z_V^{-1}$, because $Vf,fV$ are simple and isomorphic, including after identifying the new tag. The same holds for inverse steps. After removing these scalars the $f$ line can be slid to the far left throughout: at each intermediate word with prefix $P$ before $f$, identify $Pf$ with $fP$ by $z_P^{-1}$. The half-braiding identity cancels every step involving $f$, and naturality intertwines every other step on the prefix, even a morphism changing its simple factors. This proves (4). The neutral half-braiding used here is just the crossed hexagon at identity degree with the unit action identified.

By naturality for $s$, the left side of (4) is conjugate to $B_\beta(W,W_2,\ldots)$. Left tensoring by $f$ permutes simple labels and preserves multiplicity matrices up to bases. Taking the product of ordinary determinants over **all** simple sectors therefore gives $\xi_\beta^m=1$, $m=\sum_u\dim\operatorname{Hom}(u,WR)>0$. Consequently $B_\beta(W,\ldots)(s\otimes1)$ and $(s\otimes1)(1_f\otimes B_\beta(W,\ldots))$ agree up to one of finitely many phases. These closed alternatives are disjoint at the identity, so on differentiation
$$
 D_W(s\otimes1)=(s\otimes1)(1_f\otimes D_W).
$$
Take $t=s z_W^{-1}$ in (3). Naturality on $s$ and $z_f=-1$ give $t(s\otimes1_f)=-s(1_f\otimes t)$. Thus the second term anticommutes in this equation while the first commutes. The second term is zero.

To see that this forces a scalar, suppose $D_W=1_P\otimes D'$ where $P$ is a prefix and the remaining tuple is $W_j R'$. Move $P$ over the entire remaining tuple and then move $P$ back across $R'$ by the inverse crossings, making the transformed $W_j$ first. The first-strand conclusion applies to this conjugate: on the original side it is a conjugated pure-braid Lie element on a reordered tuple, and the crossings carry the chosen simple summands to simple summands by equivariance. Undo just the second move, which does not touch the new first factor. By crossed naturality for $D'$ the conjugate after the first move is $g(D')\otimes1_P$, with the tensorator identifying $g(W_j R')$ with $g(W_j)g(R')$, where $g$ is the degree of $P$. It thus factors as identity on $g(W_j)$ as well. Cancel the trailing $1_P$ by a linear contraction on that factor (insert $PP^*$ and retract onto the unit, normalized to compose to identity). Applying $g^{-1}$ gives $D'=1_{W_j}\otimes D''$. Iteration proves scalarity. This reasoning uses the naturality of the **whole** block crossing, not a factorization of $D'$ into site maps.

By (2) and its trace assertion on this tuple a scalar infinitesimal has to vanish: its coefficient is multiplied by $d_{W_1\cdots W_n}>0$. All tuple summands vanish, hence $D=0$ by faithfulness. Thus all pure braid closures are zero-dimensional compact Lie groups, hence finite, a contradiction. $\square$

## 5. Vacuum compression without measurements

For now let $\mathcal C$ have Müger center Vec or sVec. It is unitary braided, with the positive ribbon structure. A register $R$ is a fixed tuple, used on $V_R=\operatorname{Hom}(1,R)$. Products of vacuum registers embed isometrically in the joint vacuum sector by tensoring morphisms. A Hermitian matrix $H$ on one or several such spaces is **available** if, after adjoining finitely many fixed vacuum registers in specified unit vectors, $iH$ is the restriction of a pure-braid Lie element leaving this enlarged code invariant and acting with the auxiliary vectors unchanged. More precisely the intertwining equation is $D J=J iH$ for the isometric inclusion $J$. The available Hermitians form a real Lie algebra with bracket $i[H,K]$. Indeed take disjoint auxiliaries for the two lifts, extend by identities and braid whole registers to their required positions. On vacuum registers such permutations are ordinary tensor permutations by naturality on their unit morphisms. Conjugating the pure braids back gives pure braids. This argument also permits any finite family of available operations to be used on a common enlarged code. The algebra is a finite-dimensional vector subspace, thus closed; in particular Lie conjugations by its own exponentials and averages of these conjugations stay in it. A local algebra acts tensored with identities whenever more registers are present.

**Compression lemma.** For $D\in\mathfrak g_{AB}$ on two adjacent vacuum registers, its compression to $V_A\otimes V_B$ is available in the skew-Hermitian convention.

Here is the spectator construction. Let $P$ be a tuple containing each simple once and set $T=P^k$. For a simple $u$ let $Q_u(k)$ be the orthogonal projector on $uT$ onto the common fixed subobject of the pure loops taking the $u$ strand around individual spectator strands. Use the generators in which $u$ is passed positively across all preceding strands and back by inverse crossings, with a double crossing at the selected strand. Put $p_u(k)=\tau_{uT}(Q_u(k))$. If $u$ is nontransparent then $p_u(1)<1$, since some monodromy is nonidentity. Moreover
$$
 p_u(k)\le p_u(1)^k.                                                  \tag{5}
$$
Indeed the common fixed subobject lies in the intersection of the prefix projector $Q_u(k-1)\otimes1_P$ and the suffix projector obtained by bringing $u$ past the prefix $P^{k-1}$, applying $1\otimes Q_u(1)$ and undoing. The normalized trace of their product bounds the intersection trace from above (compress one projection by the other). Partial trace over the last $P$ of the suffix projector gives $p_u(1)$ times the identity by simplicity of $u$; the transport cancels. This proves (5), without assuming commutation.

Choose $k\ge1$ with $\sum_{u\text{ nontransparent}}d_u^2p_u(1)^k<1$. For each such $u$ take the image in $T$ of the bent inclusion $u^*\operatorname{im}(Q_u(k))\to T$. Its dimension is at most $d_u^2 d_T p_u(1)^k$. The sum of these images is proper by dimension additivity. Choose a simple subobject $Z\hookrightarrow T$ orthogonal to that sum. By rigidity
$$
 Q_u(k)(1_u\otimes Z)=0
$$
where $Z$ in a map denotes its inclusion. Indeed the adjoint projection onto $Z$ kills the bent inclusion, hence kills the original one on its $T$ leg. Use as spectator the normalized cup of this $Z$ with a dual strand $Z^*$, a fixed vacuum vector on $TZ^*$.

Place $T$ next to $A$ (one may arrange $B,A,T,Z^*$ initially by swapping whole registers, conjugating $D$ accordingly). Average $D\otimes1$ by conjugation over the compact closure of the same loops, cabling $A$ as the $u$ strand, and include also the full twist on $A$. The average is a pure-braid Lie element by linearity, invariance and closedness. On inputs with $A$ vacuum these loops act trivially; the full twist acts by a scalar independent of the spectator, since it is the twist of the total charge divided by the individual twists. Thus the action of the average on such inputs is the projection of the original output onto the same character: this is the elementary Haar projector, obtained by integrating the output action times the inverse input character. For nontransparent output charge $u$ of $A$ this projection vanishes by the choice of $Z$, since before averaging the spectator was untouched. A transparent fermion is excluded by its twist $-1$, and vacuum is retained unchanged. These are all possibilities. The original output on $AB$ had total vacuum, so retaining vacuum on $A$ retains vacuum on $B$ too. The average therefore acts on the enlarged code exactly as the desired compression. If the register order was changed, conjugate back. $\square$

No nonunitary operator in this construction is a physical step. In particular (5) gives a *finite* spectator choice for an exact invariant Lie restriction, not a postselection probability or a per-gate error floor.

## 6. From a transferred charge to a conditional Hamiltonian

Assume $\mathcal C$ as in §5 has infinite pure braid image on some tuple. Choose the two witnesses from §4. Given a witness $iH\in\mathfrak g_{UV}$, form the register
$$
 R=U^* U V V^*,\qquad \Omega_R=\text{normalized product of the two cups}.
$$
Here dual packets mean the reversed list of duals. Mark $U^*U$ and write $P_x$ for its total charge projectors on $V_R$. Extend $H$ on $UV$ by identities and restrict to $V_R$, still writing $H$. This is available and $P_1\Omega_R=\Omega_R$. By (1),
$$
 P_x H\Omega_R\ne0 \quad\Longleftrightarrow\quad x^*\text{ is a transfer of }iH.    \tag{6}
$$
Indeed the vectorization of (1) is, up to normalization, the decomposition of the joint vacuum into the $x,x^*$ sectors of $U^*U,VV^*$; the two vertex maps become multiplicity vectors by bending. No simple summand is lost. Since dualizing both labels preserves centralization, we obtain registers $A,B$, Hamiltonians $H_A,H_B$, and labels $a,b$ with
$$
 P_a H_A\Omega_A\ne0,\qquad Q_b H_B\Omega_B\ne0,\qquad M_{a,b}\ne1,       \tag{7}
$$
writing $P,Q$ for the respective projectors. In particular neither label is the unit. Move the marked packet of $A$ to its right boundary by a block braid, transporting all its data. The marked packets are now adjacent.

Conjugate the physical Lie lift of $iH_A$ by the double crossing $M$ between the marked packets. By §5 the vacuum compression (divide by $i$) is available. It is
$$
 K=\sum_y A_y\otimes Q_y,\qquad A_1=H_A.                              \tag{8}
$$
Sums over labels on a register omit zero projectors. In fact $M$ preserves the two packet labels. On the $B$ side the entire operation is natural in the marked packet and does nothing to the complement. For fixed $y$ it therefore leaves the two multiplicity spaces alone; the remaining $B$ vacuum contraction uses the unique normalized $y,y^*$ cup. This gives precisely (8), including Hermiticity of all $A_y$. For $y=1$ the crossing is trivial. Furthermore
$$
 P_x A_y\Omega_A=m_{xy} P_x H_A\Omega_A,\qquad
 m_{xy}=\tau_{xy}(M_{x,y}).                                          \tag{9}
$$
Indeed the initial $M^{-1}$ acts trivially on a vacuum marked packet of $A$. After $H_A$ and resolution into $x$, the double crossing contracts against the two normalized charge cups and caps on returning to both register vacua, exactly the normalized trace. Equivalently partial trace over $y$ is $m_{xy}1_x$ by simplicity. For $x=a,y=b$, $m_{ab}\ne1$ since $\|M_{a,b}-1\|_2^2=2-2\operatorname{Re}m_{ab}>0$. In particular
$$
 P_a (A_b-A_1)\Omega_A\ne0.                                         \tag{10}
$$
The reverse construction, conjugating $H_B$ by the same $M$, gives $K'=\sum_x P_x\otimes B_x$ with $Q_b(B_a-B_1)\Omega_B\ne0$.

**Extracting local coefficients.** Denote by $\mathcal L_A,\mathcal L_B$ the full available local Hermitian Lie algebras. Each $A_y$ is in $\mathcal L_A$: put $B$ in any fixed unit vector of $Q_y$ as an auxiliary register. We claim that for *every real linear functional* $\lambda$ on the span of the $A_y$,
$$
 D_B(\lambda)=\sum_y\lambda(A_y) Q_y\in\mathcal L_B.                   \tag{11}
$$
For any nonzero $C$ in that span take a maximal abelian subalgebra of $\mathcal L_A$ containing $C$. Average (8) by its local exponentials, using the compact closure. This orthogonally projects every coefficient onto the maximal abelian subalgebra, since its centralizer in $\mathcal L_A$ equals itself. It fixes $C$. Choose a simultaneous unit eigenvector with nonzero eigenvalue on $C$. Using this vector as a fixed auxiliary input of $A$ now realizes the functional “project then take that eigenvalue” on all coefficients at once. The resulting functionals separate points, hence span the dual, proving (11). This uses only linear operations and invariant restrictions of Lie elements; an expectation in an arbitrary leaking state would not suffice.

Consequently $K\in\mathcal L_A\otimes_{\mathbb R}\mathcal L_B$ as a matrix tensor (use a basis of the coefficient span and its dual). By (10) take $D_B$ in (11) with eigenvalues different at $b,1$. Using $K'$ the same way gives $D_A=\sum_x d_x P_x\in\mathcal L_A$ with $d_a\ne d_1$. Thus the iterated bracket of $K$ with $D_A\otimes1$ and $1\otimes H_B$ is nonzero: up to sign its value on $\Omega_A\otimes\Omega_B$ projected by $P_a\otimes Q_b$ is
$$
 (d_a-d_1)P_a(A_b-A_1)\Omega_A\otimes Q_b H_B\Omega_B.                \tag{12}
$$
Only $D_A$ needs to be used in this formula. In particular the joint available algebra contains a nonzero tensor in the product of the two **derived** local algebras, not just a sum of independent local motions.

## 7. Encoded controllability

Decompose the two compact derived algebras into simple ideals. Under the independent adjoint actions every product $\mathfrak h_A\otimes\mathfrak h_B$ of such ideals is irreducible over the reals: its complexification is the outer tensor product of two irreducible adjoint modules of complex simple algebras. They are pairwise inequivalent as modules for the full direct sum because their kernels distinguish the factors. Complete reducibility, or projection by the separate ideal Casimirs, now gives the **whole** product of some pair of ideals inside the joint available algebra by (12). The available locals include both factors individually.

Select a nontrivial irreducible subrepresentation $S$ of the first ideal on $V_A$ and $T$ of the other on $V_B$, fixing one copy in case of multiplicity. Each dimension is at least two; simple nonabelian Lie algebras have no nontrivial characters. These choices are local and independent. Only use the two ideals and their product, which preserve $S\otimes T$.

Their generated algebra on $S\otimes T$ contains all traceless Hermitian matrices. To see this complexify and write $\mathfrak a,\mathfrak b$ for the two complex matrix Lie images. For $Z\in\mathfrak a$, commutators of $Z^r\otimes\mathfrak b$ with $Z\otimes\mathfrak b$ span $Z^{r+1}\otimes\mathfrak b$ by perfectness. Starting also with the local action at $r=0$, polarization gives all symmetrized words on the first side. Interchanging adjacent letters costs a shorter word via the Lie bracket, so by induction all words occur. The unital associative algebra is $\operatorname{End}(S)$ by irreducibility (Burnside), giving $\operatorname{End}(S)\otimes\mathfrak b$. Reverse sides using $\mathfrak{sl}(S)$ as the perfect factor to get $\mathfrak{sl}(S)\otimes\operatorname{End}(T)$. Bracketing $Z\otimes U,Z\otimes V$ with $Z$ traceless and $\operatorname{Tr}Z^2\ne0$ and subtracting the traceless first part gives $1\otimes\mathfrak{sl}(T)$. This is all $\mathfrak{sl}(S\otimes T)$, proving the real claim by dimension and unitarity.

Take any two orthonormal vectors in each space. The traceless Hermitians on their four-dimensional product extended by zero therefore have available lifts **preserving that product** (the argument first restricted to $S\otimes T$, an invariant space). Take common auxiliary registers for a finite basis as in §5. Thus a single fixed pure braid closure acts on an invariant code for a Lie subalgebra surjecting onto $\mathfrak{su}(4)$. Taking brackets of the lifts, still preserving the code, ensures the surjection already holds inside the derived Lie algebra of the physical closure. In particular every logical $SU(4)$ gate has a lift in the connected compact semisimple derived group: take a traceless skew-Hermitian logarithm and exponentiate a preimage. This does **not** assert the whole braid closure preserves the code.

## 8. Physical strands and the compiler

Let $\mathcal B$ be the full fusion subcategory generated by the given $X$. Every simple in it occurs in a positive tensor power of $X$. For example the stochastic fusion matrix for multiplication by $X$ with entries $N_{iX}^j d_j/(d_i d_X)$ has strictly positive stationary distribution proportional to $d_i^2$. In a finite chain this precludes transient states, so the class reachable from the unit is irreducible and returns to the unit. Thus $X^*$ occurs as well, proving the assertion. In the invertible case images cannot be infinite in a modular category (the scalar self-exchange squares to a quotient of twists of finite order by Vafa's theorem); alternatively §4 itself rules this case out since only unit transfers are possible. Hence $d_X>1$ here.

Take the unitary central quotient $F:\mathcal B\to\mathcal C$ of §1. Its center is Vec or sVec, and $F(X)$ retains the infinite image by faithfulness. Passing to pure braids costs finite index. Decomposing the separate strands shows some simple tuple in $\mathcal C$ has infinite pure image. Apply §§4–7 there. Each simple used, including spectators and duals, embeds in some $F(X)^r$ by dominance and the power assertion. Pick these embeddings once. Parallel cabling implements every colored pure braid on the chosen strand subobjects, with no operations required to select them during the circuit.

Here is a useful detail about lifting vacuum states: one cannot simply assume $F$ is full. Let $h$ be the period of the irreducible fusion matrix above. Each simple $z$ occurs in powers only in a single residue modulo $h$, and for all sufficiently large lengths in that residue its multiplicity grows without bound. Indeed on a cyclic class the $h$-step stochastic matrix is primitive, and the probability from the unit at step $n$ is $N_{X^n}^z d_z/d_X^n$; along the allowed subsequence it has positive limit. Pad each fixed vacuum register after cabling to length divisible by $h$ if necessary: for a register of length $r$ whose quotient vacuum is nonzero, use $h-1$ extra such packets in fixed quotient vacuum vectors. They are idle. One can also pad the whole fixed auxiliary register this way.

For any $N$ so obtained, a multiple of $h$, decompose into original simples to obtain the unitary identification
$$
 \operatorname{Hom}_{\mathcal C}(1,F(X^N))\simeq
 \bigoplus_z\operatorname{Hom}_{\mathcal B}(z,X^N)\otimes
               \operatorname{Hom}_{\mathcal C}(1,F(z)).                \tag{13}
$$
The map from right to left is composition after $F$; orthogonal isometries resolving $X^N$ prove it is unitary. Only residue-zero $z$ occur; their duals also have residue zero by the unit in $zz^*$. Choose a **single constant** sufficiently large multiple $s$ of $h$ such that $X^s$ contains each such $z^*$ at least $\dim\operatorname{Hom}_{\mathcal C}(1,F(z))$ times. Embed the second factors in the corresponding multiplicity spaces and join $z,z^*$ by normalized cups. This is an isometry into $\operatorname{Hom}_{\mathcal B}(1,X^{N+s})$ intertwining every braid on the first $N$ strands, by (13). This is a global anchor, not a projection onto a preferred quotient sector. The encoding is the product of the fixed local code maps and auxiliary vectors followed by this isometry. It has a linear-size tensor description: resolve successive prefixes into simple objects with their binary fusion vertices, applying $F$ to those vertices in (13), and use the fixed maps on the final simple label.

For completeness we detail why Lie controllability here gives **efficient** words rather than just limits. Work on the fixed colored tuple for one $A,B$ pair and its common auxiliaries, before cabling. Write $\Gamma$ for its pure braid group image, $G$ for its compact closure, $G^0$ for the identity component and $S_0=[G^0,G^0]$. The latter is connected compact semisimple with the derived Lie algebra (standard compact Lie theory). The commutator subgroup of $\Gamma\cap G^0$ is dense in $S_0$ by continuity and density in the open component. It contains a finite subset generating densely by [7, Thm. 1.1] applied to this dense subgroup of the connected semisimple group $S_0$. Include inverses. Each is a fixed pure braid word, so costs a constant even after cabling.

We give details about finite constants to avoid a real-number advice assumption. For fixed fusion rules one can choose algebraic unitary fusion and braiding matrices. Indeed there are finitely many tensor equivalence classes by rigidity [8, Thm. 2.28], and finitely many braidings on each: a braiding gives a tensor section into the Drinfeld center sending a simple to a simple, and the isomorphism class of this lift determines its half-braiding since automorphisms of the underlying simple are scalars. The center is fusion. In unitary bases equivalences can be made unitary: after relabeling simples take the underlying linear equivalence on skeletal sums to be the identity; replace its tensorator by the unitary polar part. In a triple tensorator composite the positive part on the inner pair, tensored by identity, commutes with the outer tensorator by naturality in that argument (using the same skeletal tensor bifunctor); thus its unitary part is the composite of unitary parts. Coherence with the unitary associators and braidings passes to these parts. Equivalently use unitary uniqueness [9]. So the solutions of the finite polynomial unitary coherence and rigidity conditions occupy finitely many compact gauge orbits on the fusion and crossing data. Isolate the desired orbit by a small rational open box meeting no other orbit. Real closed field transfer gives an algebraic point, including inverse and duality data. This applies in particular to $\mathcal C$. The fixed unitary tensor functor in (13) may also be chosen algebraically in algebraic gauges: impose its finite coherence, unitarity, and braiding equations with its same multiplicities on simples. Faithfulness and dominance here follow from those multiplicities and semisimplicity. No equivalence to a particular original functor is required.

The matrix group $G$ is real algebraic over the real algebraic numbers. Indeed polynomials separate a point of the ambient unitary group outside $G$ from $G$: approximate a continuous right-$G$-invariant separating function uniformly by polynomials in real matrix coordinates and average over right translations by $G$, still a polynomial, then subtract its value at identity. In each bounded degree the polynomials vanishing on $G$ are the kernel of evaluations on the algebraic matrices of $\Gamma$, and finitely many rows span these constraints. Thus they have an algebraic-coefficient basis; use Noetherianity. The same proof applies to $S_0$ using its dense algebraic commutator words. For each member of a finite algebraic logical library in $SU(4)$, the existence of a lift in $S_0$ intertwining the code is a finite real polynomial feasibility assertion **simultaneously** in the lifts, the two local orthonormal frames and the common auxiliary unit vector. It has a solution by §7, hence an algebraic one by real closed field transfer. We can therefore take the code and target lifts algebraic. This is an existence proof of a compiler for fixed $X$, not a complexity bound on finding its constant data.

Apply [10, Thms. 1.2 and 1.4] to the finite inverse-closed alphabet in $S_0$, with exponent $2>\log_{(1+\sqrt5)/2}2$ and bounded distance since the group is compact. This gives polynomial classical time in the requested bits and length $O(\log^2(2/\delta))$ for operator error $\delta$ (a fixed smooth invariant metric bounds operator distance up to a constant). Approximation is on the entire fixed object. Extending by spectator strands, conjugating by register permutations and lifting via (13) do not increase the error.

Use $q$ registers of type $A$, one spare $B$ initialized to a code basis vector, and the fixed auxiliary tuple. Any two logical $A$ registers can interact by a logical swap into $B$, a gate on the other $A$ and $B$, then the inverse swap. Single-register gates use an idle partner. Include the required variants and determinant-adjusted swaps in the fixed library; scalar phases are immaterial. Route a selected register to the work area and back by whole-register braids at cost $O_X(q+1)$ per operation. This routing merely permutes vacuum factors; after undoing it the physical word is a braid of copies of $X$. Take $\delta=\epsilon/(3L)$; the telescoping bound against the ideal circuit on its successive invariant codes is at most $3L\delta$, since all approximate operations are unitary even on leaked vectors. Thus there is no reset step. This gives the asserted length and number of strands, completing the proof.

## 9. Verification and scope

This is a general argument, not an extrapolation from a computed braid image. It has no numerically estimated density, angles, Lie dimensions of physical anyons, or accuracy thresholds as inputs. `verify_all.py` rederives finite algebra identities and checks small exact linear-algebra models of the constructions, with paired negative controls. The models exercise the identities; they are not proposed new anyon categories. The universal statements about fusion categories, compact closures, Haar integrals, and asymptotics are mathematical proofs, not assertions that a Python program has formally verified those theorems. The most consequential steps for expert review are the tagged-summand determinant and fermion arguments (§§3–4), the support bound in §5, and the invariant restrictions in §6.

## References

1. N. Bridges and E. Samperton, [Towards a Complexity-Theoretic Dichotomy for TQFT Invariants](https://drops.dagstuhl.de/storage/00lipics/lipics-vol350-tqc2025/LIPIcs.TQC.2025.5/LIPIcs.TQC.2025.5.pdf), TQC 2025, discussion of classification problems (2) and (4).
2. E. Rowell, R. Stong and Z. Wang, [On Classification of Modular Tensor Categories](https://arxiv.org/abs/0712.1377).
3. E. C. Rowell and Z. Wang, [Mathematics of Topological Quantum Computing](https://arxiv.org/abs/1705.06206).
4. V. Drinfeld, S. Gelaki, D. Nikshych and V. Ostrik, [On braided fusion categories I](https://arxiv.org/abs/0906.0620), especially Theorems 2.43, 4.18, 4.44 and Proposition 4.30(iii).
5. J. Green and D. Nikshych, [On the braid group representations coming from weakly group-theoretical fusion categories](https://arxiv.org/abs/1911.02633), §§3–4, 7. Their integral regular-object result is not assumed for individual simple tuples here.
6. M. Müger, [Galois Theory for Braided Tensor Categories and the Modular Closure](https://arxiv.org/abs/math/9812040) and [Galois Extensions of Braided Tensor Categories and Braided Crossed G-Categories](https://arxiv.org/abs/math/0209093), the star-category crossed product construction.
7. E. Breuillard and T. Gelander, [On dense free subgroups of Lie groups](https://arxiv.org/abs/math/0206236), Theorem 1.1.
8. P. Etingof, D. Nikshych and V. Ostrik, [On fusion categories](https://arxiv.org/abs/math/0203060), Theorem 2.28.
9. D. Reutter, [Uniqueness of unitary structure for unitarizable fusion categories](https://arxiv.org/abs/1906.09710).
10. G. Kuperberg, [Breaking the cubic barrier in the Solovay–Kitaev algorithm](https://arxiv.org/abs/2306.13158), v2, Theorems 1.2 and 1.4.
