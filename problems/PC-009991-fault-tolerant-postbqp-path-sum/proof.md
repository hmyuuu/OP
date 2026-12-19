# A constant total fault fraction for postselected computation

## Result and conventions

Consider [Physics Commons PC-9991](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9991). I obtain an affirmative result in the standard PostBQP circuit model. Here are precise hypotheses, including the role of the input gate description.

**Theorem.** There is a deterministic polynomial-time compiler for circuits over any fixed finite algebraic gate library, with no lower bound assumed on the nonzero probability of the specified event. The same compiler construction works for polynomial-time approximable two-qubit gates given a polynomial precision bound $b$ with $\Pr(E)\ge 2^{-b}$. The input instance, including any classical input, is given to the compiler, and the specified event has a polynomial-size Boolean test. The compiled circuit uses only zero preparations, Hadamards, $Z,CZ,CCZ$, and final computational-basis measurements. It has constant depth. Its only classical operations are the two requested polynomial-time predicates on the readout.

For some absolute $`\epsilon>0`$, every coherent fault supported on at most $\epsilon S'$ spacetime wire locations, including trace-decreasing branches, gives exactly the *fault-free compiled conditional distribution* of the decision whenever the conditioning event survives. The fault-free event has positive probability. The compiled conditional probability is at least $3/5$ on yes instances and at most $2/5$ on no instances. The compiler need not preserve the numerical probability of the original postselection.

The circuit part of the proof actually protects **any pair of integer signed sums** specified by polynomial-size Boolean circuits. The compiled conditional weights are the **squares** of the two sums. The precision hypothesis enters only in reducing a quantum input to such sums. Exact rational gates with polynomial-bit descriptions also work, by clearing denominators.

PC-9991 does not specify how arbitrary unitaries are supplied. Mere positivity does not give a polynomial precision bound for arbitrary real-function descriptions. **Section 6 gives a separate affirmative result with positivity alone** when arbitrary uniformly polynomial-time approximable entries are allowed as gate descriptions on both sides. It uses a different two-qubit gate family and can make the postselection doubly exponentially rare. Sections 1–5 are independent of that convention and use a fixed finite output library. Their quantum size is at most cubic in the size of an auxiliary Boolean circuit for a single signed path contribution.

**Proof outline.** A path sum for the original circuit gives a Boolean computation of a sign. Convert the Boolean computation to a sum with a cubic exponent in three groups of variables. To protect it, encode a whole group along one axis of a three-dimensional array, with scalar controls on the other axes. A single coefficient tensor then specifies all cubic terms simultaneously. Each axis costs a factor of order $N$ in size and reduces the number of variables on which a fault can have an effect by a factor of order $N$. The reduction works on probability cross terms, so it preserves the relative weights even if the adversary arranges severe cancellation.

**Comparison.** Bafna, Nguyen and Zhang, [Gap Amplification for Local Hamiltonians with Combinatorial Soundness](https://arxiv.org/abs/2610.04952v1), §2.6, p. 16, raise the question about adversarial postselection. Their Definitions 3.17–3.22 and §4 concern deviations and distributed protocols with an edge budget. The theorem here uses a global circuit-location budget. Gay and Granha Jeronimo, [Fault-Tolerant Quantum Computation with a Constant Fraction of Adversarial Errors](https://arxiv.org/abs/2612.29299v1), hereafter GJ, Theorem 1.1, give a per-layer theorem with encoded inputs, free classical control and ideal decoding. It would be invalid to multiply their budget by the number of layers. I use the **code construction** in GJ, including their small source space, and adapt their §§8–9 algebra. I do not invoke their simulation theorem. The argument below uses vector-valued syndrome filling, a three-axis construction for arbitrary cubic sums, and cancellation in a doubled sum over paths. Neither a stochastic threshold estimate divided by $\Pr(E)$ nor independent repetition would justify the result. The general-soundness Hamiltonian implication discussed in the source is not proved here.

## 1. The coding input

All vector spaces, duals and tensor products are over $\mathbb F_2$ unless otherwise indicated. A word presentation is

```math
             H=A/B,\qquad B\subseteq A=\ker M\subseteq\mathbb F_2^l.
```

Its dual is $`H^*=B^\perp/A^\perp`$, with the ordinary dot product as physical pairing. A filling of a syndrome $s$ is any word mapped to $s$ by the check matrix. The following list specifies the external coding results used in the proof. A scale $N$ can be chosen within a fixed factor of any sufficiently large target. All constants below are independent of the scale.

1. There are three such spaces $`H_1,H_2,H_3`$ and their duals. Each has $l=O(N)$, $O(N)$ check rows and bounded row and column weights. Every representative of a nonzero class, including in the duals, has weight at least $\delta N$ for a constant $`\delta>0`$.
2. For **every** finite-dimensional binary vector space $U$, define weight on $U^l$ by counting nonzero positions. Every syndrome in the image of $M\otimes I_U$ has a filling of weight at most $L$ times its weight, for one constant $L$, also for the dual presentations.
3. There is a trilinear form $\tau(d,x,v)$ on $`H_1,H_2,H_3`$. It is represented on physical words by a sum of triples of bits with at most a constant number of triples incident to any one bit. On valid words it depends only on the classes. Write $`C=H_2,\ W=H_1^*`$, and

```math
                (F_v x)(d)=\tau(d,x,v).
```

There is a subspace $V\le H_3$ of dimension at most a constant $d_0$, such that $`\dim\sum_{v\in V}\mathrm{im}\,F_v\ge\alpha N`$ for constant $`\alpha>0`$.
4. On $H_3$ there are physical coordinate permutations inducing maps $T,U_0,J$, with $T^h=1$ for an odd $h$. Put

```math
 P_0=\sum_{i=0}^{h-1}T^i,\quad B_0=P_0+P_0 U_0 P_0,\quad
 V=\mathrm{im}(B_0+B_0 J B_0).
```

The permutations preserve both spaces of the presentation.

Here are details on sourcing and uniformity. These points matter because ordinary binary soundness alone would not justify item 2 and an exhaustive search for good binary matrices would not give the desired running time.

* For items 1, 3 and 4 use [GJ](https://arxiv.org/pdf/2612.29299v1), Theorem 5.4, specifically the principal covers in Theorem 15.3, Lemmas 15.6, 15.8, 16.2 and 16.13, and §16.7. This construction builds on Li, Li, Han and Liu, [Parallelizable and addressable transversal non-Clifford gates on good quantum LDPC codes](https://arxiv.org/abs/2609.26691v3). We need the rank of the span of the values after restricting one argument. No individual logical wire preparation is assumed.
* For item 2 use the **face block** inequalities in Gay and Granha Jeronimo, [Asymptotically Good Quantum Locally Testable Codes](https://arxiv.org/abs/2609.20780v2), Theorems 8.2 and 9.1 and the basis identification in the proof of Proposition 10.2. In the notation of [GJ](https://arxiv.org/pdf/2612.29299v1), Proposition 14.4 and Lemma 15.4, the two check maps are the differential in degree two and the transpose of the preceding differential. Before binary expansion the inequalities bound distance to the kernel by a constant times syndrome weight, counting occupied faces, for both the cochain and chain maps. The local product expansion hypothesis is **universal**, including for the dual local codes. It holds over every finite extension of the fixed coefficient field $E_0'$ of the construction. The complex, degrees, mixing bound and local expansion parameters stay fixed under extension, and the face constants in those two theorems are independent of extension degree. In particular one must use the face bounds before the binary conversion loss in Proposition 14.4.

  To see the implication explicitly, group the binary entries of each face using the fixed field basis, or its trace-dual basis for the transpose. For $`m=\dim U>0`$, combine the $m$ copies of each field entry in a basis of a degree- $m$ extension over $E_0'$. This intertwines the $m$ copies of the check map with its scalar extension, since all entries of the field matrix are in $E_0'$. A face is zero exactly when all its component positions are zero. Fill there and expand back. Each occupied face costs at most a fixed number of **original binary positions carrying $U$**, independent of $m$. This proves item 2. The zero-dimensional case is immediate.
* Here is a polynomial-time way to obtain the data, instead of the unrestricted enumeration at the end of GJ §16.7. Fix once and for all the finite base, local systems, bases and top cycle $\xi_Y$ of GJ Theorem A.1 and Proposition 16.11, and a sufficiently large starting even degree. This is a finite choice of constants for the existence of one uniform algorithm. At degree $j$ even, set $`R=2^j,\ G=\mathrm{SL}_2(\mathbb F_R)`$ and $`N=b_* |G|=b_* R(R^2-1)`$ with $`b_*`$ fixed. Consecutive scales have ratio at most 84. Enumerate the monic irreducibles of degree $j$ outside the fixed excluded places, at most $R$ candidates even before testing irreducibility.

  For clarity, one can store representatives of the finitely many base face orbits and the incidence labels between them in the fixed group $\Lambda$ of GJ Lemma 15.6. For a representative upper face list its actual subfaces as translates of the chosen lower representatives. The action is free on faces by parity preservation and vertex freeness. Thus in the principal cover one takes a copy of each representative for each $g\in G$, replacing a subface label $\lambda$ by right multiplication by its reduction $\vartheta_R(\lambda)$. The finitely many fixed quaternion elements reduce by the splitting in Lemma 15.6, using the embedded $\mathbb F_4$ and normalizing projective matrices by the unique square root of their determinant. Fixed denominators or exceptional primes can be excluded. Deck action is left translation. The pulled-back incidence maps, cup products and cycle from Proposition 16.11 use the same finite local tables on these lifts. This constructs the matrices, triples and actions of Theorem 15.3 in polynomial time. Finding a generator of the diagonal torus by enumeration and using the two other group elements of Lemma 16.2 also costs polynomial time in $R$.

  All sufficiently large such principal covers have the metric guarantees by Lemma 15.8 and the local hypotheses verified in §16.7. For each candidate compute the quotient maps, norm image and the rank in item 3 by Gaussian elimination. Pick a candidate meeting the dimension and rank thresholds of §16.7. Existence for every sufficiently large even $j$ follows from Proposition 16.11 and Lemmas 16.12–16.13. No search for the intermediate evaluation functions used to prove rank is required. The fixed constants here may be enormous. No size-dependent advice, minimum-distance test or efficient error decoder is needed.

In what follows only items 1–4 and this uniformity are used.

## 2. Sparse phase sums and the total fault budget

### 2.1 The logical description

We first specify a small language of sums. A variable is a vector in a tensor product of three spaces from item 1. Initially there are a bounded number of variables and a bounded number of phase terms, independent of $N$. One variable $o$ is retained as output. For a specified value of $o$, sum over the other variables the sign $(-1)^{P}$, where $P$ is a sum of binary multilinear forms. We will test and classify $o$ by two efficient predicates. Write $A(o)$ for this sum. The desired weights are $\sum_{o\in D}|A(o)|^2$ for the appropriate subsets $D$.

Each form is a tensor product, axis by axis, of the following forms, with the order of arguments chosen separately on each axis.

* The pairing of a space with its dual, optionally with a specified coordinate automorphism on one argument.
* The trilinear form $\tau$.
* Contractions with fixed arguments of the preceding forms.

The tensor product of forms of the same arity is defined on pure tensors by multiplication and on all inputs by multilinearity. An entire argument of such a product may also be fixed to an arbitrary tensor, including a sum of pure tensors. Its entries are compiler data. For example, contracting a product of three trilinear forms with one fixed tensor gives a bilinear form. The fixed tensor can have $O(N^3)$ entries. A term uses distinct variable occurrences, with separate copies tied by equality if necessary.

### 2.2 Expanding an axis

Replace each variable in $H\otimes U$ by $l$ variables with values in $U$, the product of the remaining axes. At this step each new position, even if vector-valued, is counted as one position. The valid words are $A\otimes U$, and two words represent the same value if they differ by $B\otimes U$. The empty product is $\mathbb F_2$. Replace each phase term along this axis by its physical formula. A fixed argument is lifted by any linear section of the quotient, leaving a fixed residual tensor at each position. Multilinearity allows one to do this without decomposing the tensor into separate phase terms for each pure summand. For each participating physical tuple, slice the fixed tensor at its indicated position. On valid words the new forms equal the old ones, first on pure tensors and then by linearity.

For example, if a fixed coefficient tensor $d\in H_1^{\otimes 3}$ is contracted into $\tau^{\otimes 3}$, the first expansion gives

```math
 \sum_{(i,j,k)\in\mathcal T} (\tau\otimes\tau)(\widehat d_i,x_j,v_k)
```

where $\mathcal T$ is the physical triple list, $\widehat d$ is the chosen lift along the first axis and $`x_j,v_k`$ are the two new lists of variables. Each position $j$ or $k$ occurs boundedly often. This formula applies even if $d$ has high tensor rank.

For each non-output word $w$ add an independently summed variable $`p_i\in U^*`$ per check row and add

```math
                      \sum_i \langle p_i,(Mw)_i\rangle
```

to the phase. Here and below $M$ acts on the word index. These pairings expand as one pairing for each matrix incidence. Summing over $p_i$ enforces a zero syndrome by character orthogonality. For the output words require validity directly in the final predicate and pass their quotient values to the old predicate. In particular this rule applies recursively to the growing list of output positions. It uses only matrix multiplication, membership and quotient coordinates by linear algebra. In a fault-free sum each word has exactly $|B\otimes U|$ representatives per logical value. Thus the expansion preserves the desired weights up to a common positive factor.

Apply this operation three times, including to the check variables of earlier expansions. At each step there are at most $O(N)$ new variables per old variable and every variable meets boundedly many terms. Indeed each old incidence expands with bounded incidence on the new positions, and the new parity checks have bounded row and column weights. This remains true for a dense fixed coefficient tensor, since only the bounded-incidence physical tuples of the original form are used. After the three steps there are $O(N^3)$ bits and bounded occurrence. All forms and all physical coefficients can be computed in polynomial time.

Prepare each bit in $|+\rangle$, apply the diagonal signs by gates of arity at most three, apply a Hadamard on every summed bit, and measure in the computational basis. Postselect zero on all summed bits and apply the nested output validity and original output tests. A greedy coloring of the intersection graph of the sign gates takes a constant number of colors by the incidence bound. Thus the circuit has constant depth and size $S'\le K N^3$, including preparation, measurement and even spacetime idles under the layered convention. There is no intermediate readout. The Hadamard normalizations multiply all weights by the same positive factor.

### 2.3 Removing defects from one expansion

Here is the robustness argument. Work with the *doubled sum* for an output set $D$. Use two independent copies of the summed variables and the same output variables in both, with the sign from one copy times the conjugate from the other. A defect means an arbitrary complex factor depending jointly on specified variables. There is no bound on its entries.

First observe a privacy property. For a set $I$ of fewer than $\delta N$ positions, the projections of $B$ and $A$ onto $I$ coincide. Otherwise a functional on these positions annihilates $B$ and does not annihilate $A$, contradicting item 1 for the dual. This equality survives tensoring with any $U$. Thus on a uniform representative of **any** logical word the marginal on $I$ is the same. This is an exact counting identity.

**One-step lemma.** Partition the new positions by parent, assigning check variables to the word they check, and keeping ket and bra parents separate except for shared outputs. For a sufficiently small constant $`\eta>0`$, mark every parent with more than $\eta N$ touched positions as bad. After contraction the doubled sum is the old doubled sum with a possibly complex factor depending only on the bad parents and their neighbors in the old phase hypergraph. This factor is independent of $D$. The rule holds for any number of parents of bounded incidence and a joint factor on their touched positions.

To prove the general rule, expand the joint factor as a linear combination of products of factors on the individual touched positions (point indicators suffice). Fix one term. Sum first over all new check variables. In a non-output block the syndrome must vanish except at touched checks. At a touched check the Fourier sum gives a function of its syndrome. Split the sum according to these syndrome values. For each realizable syndrome choose a fixed filling $e$. Then write the word as $w=a+e$, $a\in A\otimes U$. For outputs take $e=0$ because their measured words are checked for validity. For a good parent the support size of $e$ is at most $L\eta N$ by item 2. For a bad parent just bound it by $cN$, with $c$ an upper bound on $l/N$.

On the $a$'s the original phase descends exactly. Dividing the shifted sign by that sign introduces factors supported only on physical tuples meeting the fillings. A large filling in a bad block could meet many positions of a good neighbor. Let $B_+$ consist of the bad parents and all parents sharing an old phase term with one of them. For a parent outside $B_+$, all its neighbors have small fillings. If the maximum number of old neighbors including itself is $c_1$, and the maximum number of expanded phase incidences per new data position is $c_2$, then $`|B_+|\le c_1|\mathrm{bad}|`$ and the remaining factors at a parent outside $B_+$ touch at most

```math
                    (1+3c_1c_2L)\eta N
```

positions. Choose $\eta$ so this is strictly less than $\delta N$, using maxima over the three steps. For fixed logical variables, sum over independent valid representatives, sharing a single representative on each common output. In detail, the residual multiplier, up to a scalar from syndrome summation, has the form

```math
 \sum_{(b_j)\in\prod_j (B_j\otimes U_j)}
     f\left(\big((\sigma_j(u_j)+b_j)|_{I_j}\big)_j\right).
```

Here $u_j$ is the old value at parent $j$, $\sigma_j$ is a linear section, $I_j$ lists the remaining touched positions at that parent, and the fillings have been absorbed into $f$. The old doubled sign has already been pulled out of this sum. The privacy identity removes dependence on every logical variable outside $B_+$, even if the new factors also involve other parents. Within $B_+$ this sum can give an arbitrary function. Recombine all terms and syndromes. Their support bound uses the original touched set, and the resulting factor is independent of the choice of $D$. This proves the neighborhood rule.

In particular a defect on $t$ positions reduces to one on at most $c_1 t/(\eta N)$ positions. Applying this bound from the bottom three times leaves **no** dependence on any top variable if $`t<(\eta N/c_1)^3`$. Integer cardinalities give the last step. Consequently every such defective doubled sum is a scalar times the entire ideal doubled sum, with the same scalar for all output tests.

### 2.4 Coherent spacetime faults

Expand any fault on the specified wire locations in tensor products of single-wire Paulis in circuit order. This also follows by expanding an operator on the opened wires of the circuit in matrix units and then in Paulis. Coefficients may be vectors or operators on a private memory. On taking the unnormalized probability one has a linear combination of ket/bra pairs of Pauli histories, including cross terms. A trace-decreasing Kraus operator and a sum over Kraus operators are both included.

In a fixed history, move the faults at the ends of the circuit through the one-qubit Hadamards into the diagonal portion by Pauli conjugation. At a computational-basis assignment there, each $X$ translates a bit, and each $Z$ supplies a sign. Relabel output variables in each copy by the actual measured string so that the two copies again have a common output. On summed wires the initial plus and final plus bra allow the same sum over all bits. The changed signs divided by the original signs depend only on faulted bits and bits sharing one of their diagonal gates. Hence a pair with at most $f$ faults on each side has a joint defect on at most $c_3 f$ bottom positions for constant $c_3$. This also handles swaps of measurement outcomes by a fault immediately before measurement. Arbitrary local replacements of a bounded-arity gate would only change the constant.

Take, for example, $`\epsilon=(\eta/c_1)^3/(2Kc_3)`$. By §2.3 every pair gives the same multiplier for the total postselection weight and its accepting part. The multiplier can differ between pairs. After summing all pairs there is still one common multiplier, necessarily real and positive if the corrupted postselection has positive weight. Any normalization due to the adversary's own postselection cancels as well. This proves exact conditional invariance, even for a coherent sum of histories having different supports of the indicated sizes.

## 3. Obtaining scalar and vector variables by linear relations

This section supplies the logical variables needed in §2. The point of using only linear restrictions here is that they can be imposed along one tensor axis with the other axes unchanged.

Call a linear relation available if it can be described with boundedly many vector variables and linear equations using additions, the given coordinate actions, and maps from contracting one argument of $\tau$ with a fixed vector. An equation may be in any one full space or dual. Auxiliary variables may be existentially quantified. The number of terms in the equations and the number of equations are absolutely bounded, even when the vectors are long. Such relations compose, and membership in an image or kernel is available by introducing a preimage or setting the image to zero. Arbitrary linear maps between large spaces are **not** presumed available.

For implementation, sum each auxiliary variable uniformly and impose every equation by summing the sign of its pairing with a fresh unrestricted dual variable. For an equation $f=0$ in $D_0$ this gives $`|D_0|\mathbf 1_{f=0}`$. Each point in the projection of a consistent linear system has the same number of witnesses, the size of the kernel of the projection on its solution space. All resulting signs are forms allowed by §2.1. Tensoring a relation with an identity on spectator spaces works by tensoring each equation and its witnesses, since one can work in a basis of the spectators. In particular subspace restrictions imposed separately on the three axes intersect in the tensor product of the prescribed subspaces, as seen by extending a basis in each axis. A relation implementing a map on a subspace can be applied on one axis at a time. For multivalued relations whose output is defined modulo a kernel, one may use fresh lifts in each term provided that term is constant on the fibers. These assertions follow by splitting each surjection into a linear section plus its kernel.

### 3.1 A bounded source

Membership in $V$ is available. In item 4 the graph $y=P_0x$ is specified by

```math
              Ty=y,\qquad x+y=(I+T)z
```

with a witness $z$. Indeed $P_0$ is the identity on the fixed space, kills $\mathrm{im}(I+T)$, and $x+P_0x$ lies in that image by summing $x+T^ix$ over $i$. This uses odd $h$. The remaining operations of item 4 are a constant expression. This is the norm trick of GJ Proposition 9.4.

Select $a\in V$ maximizing $\mathrm{rank} F_a$. Put

```math
 Y=\mathrm{im}\,F_a,\quad K_0=\ker F_a,\quad
 P=\{v\in V:F_vK_0=0,\ F_v C\subseteq Y\}.
```

Then $\dim Y\ge\alpha N/d_0$ by summing the images at a basis of $V$. For $v\in P$ the rule $`G_v(F_a x)=F_v x`$ gives an endomorphism of $Y$, and $`G_a=I_Y`$. For a fixed $v$ this is an available graph, using $x$ as a witness. For a fixed $y\in Y$, $v\mapsto G_v y$ on $P$ is also available by fixing one preimage of $y$.

We use the following elementary compression repeatedly. On an already available bounded-dimensional source, an intersection of polynomially many linear conditions, each separately available with a bounded description, uses only boundedly many of them. Retain a condition exactly when it decreases the current dimension, testing by Gaussian elimination. This also works on a bounded number of copies of the source. Thus $P$ is available by testing on bases of $K_0$ and $C$. The preliminary slice argument up to this point follows GJ §8.2.

### 3.2 A field of scalars without nonlinear restrictions

We need a linear version of the scalar restriction. Let $`\mathcal P=\{G_v:v\in P\}`$. Form

```math
 \mathcal D=\{g\in\mathcal P:gu=ug\text{ for all }u\in\mathcal P\},
 \qquad \mathcal A=\{g\in\mathcal D:g\mathcal D\subseteq\mathcal D\}.
```

Here $\mathcal D$ is a commuting subspace containing the identity. The subspace $\mathcal A$ is a unital commutative algebra since $g h\in\mathcal D$ and $g h\mathcal D\subseteq\mathcal D$ for $g,h\in\mathcal A$. Its dimension is at most $d_0$.

The preimage of $\mathcal D$ in $P$ is available by testing $`G_v u y=u G_v y`$ on bases of $\mathcal P,Y$. In each test $u,y$ are fixed. For the preimage $S$ of $\mathcal A$, introduce a witness $w_u$ in the preimage of $\mathcal D$ for each member $u$ of a basis of $\mathcal D$. Impose

```math
                       G_v (u y)=G_{w_u} y
```

on a basis of $Y$. These are linear conditions on the **joint** bounded-dimensional source $`(v,(w_u)_u)`$. Compression before projecting out the witnesses proves availability of $S$.

There is an available subspace $`T_*\le Y`$ of dimension at least $2^{-d_0}\dim Y$ on which the image of $\mathcal A$ is a field $F$. Start with $Y$. If the image algebra on the current nonzero invariant subspace is not a field, it has two nonzero elements $g,h$ with $g h=0$. Indeed multiplication by a nonzero nonunit on this finite algebra has a nontrivial kernel. At least one of $\ker h,\ker g$ has at least half the current dimension, by $`\mathrm{im}\,h\subseteq\ker g`$. Restrict to that kernel, using fixed lifts in $\mathcal A$. It is invariant by commutativity and the dimension of the image algebra strictly decreases. Each kernel is an available restriction using the corresponding fixed $G_v$. This proves the assertion in at most $d_0$ steps.

The following three variable types now have the stated interpretations.

```math
\begin{array}{c|c|c}
\text{allowed subspace}&\text{surjective label map}&\text{ambient space}\\ \hline
 S &s\longmapsto p(s)=G_s|_{T_*}\in F&H_3\\
 X_*=\{x:F_a x\in T_*\}&x\longmapsto q(x)=F_a x\in F^k&C\\
 H_1&d\longmapsto r(d)\in (F^k)^*_{\mathbb F_2}&H_1
\end{array}
```

Choose an $F$-basis of $`T_*`$, so $`k=\dim_F T_*=\Omega(N)`$ since $`[F:\mathbb F_2]\le d_0`$. The map $r$ restricts a functional on $W$ to $`T_*`$ and is onto by extension of functionals. Crucially,

```math
                 \tau(d,x,s)=r(d)\big(p(s)q(x)\big).                 \tag{1}
```

To use a scalar as a vector supported on its first coordinate, choose $x_0$ with $`q(x_0)=e_1`$. The available equation $`F_a x=F_s x_0`$ gives $q(x)=p(s)e_1$. For a fixed scalar equal to one we use $a$. All fixed vectors, bases and preimages above can be found by binary linear algebra and enumeration on spaces of bounded dimension. For instance, to form an $F$-basis add cyclic $F$-spans until their sum is the entire space. There is no condition of the form $`G_v^2=G_v`$ on a variable $v$ in the linear gadgets.

## 4. Three axes give arbitrary trilinear coefficients

Use the same scale on the three axes. Write

```math
                  R_0=F\otimes F\otimes F.
```

This is a constant-dimensional commutative binary algebra with the product on simple tensors given by multiplying in each coordinate. A tensor variable denoted by a subset $`I\subseteq\{1,2,3\}`$ uses $`X_*`$ on the axes in $I$ and $S$ elsewhere. Its label ranges over $R_0^{[k]^I}$, with equal multiplicity, by the tensor product of the surjections in §3.2. In particular the empty set gives one element of $R_0$. We use the full ambient tensor spaces as summed variables and impose their subspace restrictions as in §3. The output, when present, is one such **ambient** variable and will be classified by its label. Auxiliary witnesses to its membership are summed.

For disjoint $I,J$, define the array $u\boxtimes v$ on $I\cup J$ by

```math
                (u\boxtimes v)_{\mathbf i}
                  =u_{\mathbf i|_I}v_{\mathbf i|_J}.
```

A missing axis in the union can be considered a dummy array index equal to 1, all other entries there being zero. The following two operations use just a bounded number of allowed terms.

1. **Pairing with an arbitrary functional.** In a variable of type $I$ and a variable of type $J$, each axis has either one vector and one scalar or two scalars. In the latter case convert one scalar to a vector in coordinate 1. Use (1) on each axis with the scalar and vector in the appropriate order. Contract the three remaining arguments with one fixed tensor in $H_1^{\otimes 3}$. This produces any specified binary linear functional of the full array $u\boxtimes v$. Indeed the tensor of the restriction maps $r$ is onto the full binary dual of $`T_*^{\otimes 3}`$, which contains all these functionals after padding. The identity follows on simple tensors by (1), hence everywhere by bilinearity. A unary functional uses a fixed all-unit scalar as the other argument.
2. **Enforcing a product.** To impose $w=u\boxtimes v$, with $w$ of type $I\cup J$, make the functional tensor in step 1 an unrestricted summed variable $D\in H_1^{\otimes 3}$. Use the same $D$ to pair with $w$ padded in exactly the same way, using the unit scalar on the other input. The two signs multiply to the character of the difference evaluated by $r^{\otimes 3}(D)$. Summation over $D$ gives zero unless the equality holds and a fixed factor otherwise. There is no choice of basis-dependent coordinate operation on a large logical vector in this procedure.

For variables $x,y,z$ of types $`\{1\},\{2\},\{3\}`$, introduce one variable $w$ of type $`\{1,2\}`$ and enforce $w=x\boxtimes y$. Pairing $w$ with $z$ realizes **every** sign

```math
                (-1)^{\sum_{i,j,l} \lambda_{ijl}(x_i y_j z_l)}
                                                        \tag{2}
```

for arbitrary binary functionals $\lambda_{ijl}$ on $R_0$. Lower-degree terms involving at most one input from each group are available directly. A whole list of coefficients for one pattern occupies one tensor, regardless of the number of nonzero entries. Every relation used to convert scalars or take lifts can be imposed on an entire tensor at once. All signs depend only on the indicated labels after those linear constraints have been imposed. This is why the kernel multiplicities do not bias the sum.

### 4.1 Boolean signed sums

We give the reduction explicitly to avoid assuming bit addressability over an extension field. There is a nonzero idempotent $e\in R_0$ such that $eR_0$ is a field. In fact if $F=\mathbb F_2[\theta]$ with minimal polynomial $f$, then $`F\otimes F\cong F[t]/f(t)`$ is a product of copies of $F$ since $f$ splits into distinct linear factors there. Tensor once more to get the assertion. One can find $e$ by enumeration in a constant-size ring. Choose a binary functional $\chi$ on $R_0$ nonzero on each field component, with $\chi(e)=1$. Then

```math
       \sum_{z\in R_0}(-1)^{\chi(z b)}
                  = |R_0|\mathbf 1_{b=0}.                          \tag{3}
```

Indeed a nonzero component of $b$ allows its product with $z$ to attain every element of that component separately.

Let two integer amplitudes be specified by a Boolean circuit on a decision input $b$ and path bits $u$,

```math
                      L_b=\sum_{u}(-1)^{g(b,u)} .
```

Use one wire variable $x_i$ for every input and gate value and a copy $y_i$ for each. Enforce $`y_i=x_i,\ e x_i=x_i,\ x_i y_i=x_i`$. These equations force precisely $`\{0,e\}`$. Impose the Boolean gates by polynomial equations using $`x_i y_j`$ for AND, addition for XOR, and $e+x_i$ for NOT. Constants use $0,e$. The sign is the unary $(-1)^{\chi(x_{\rm sign})}$. Each equation $b_l(x,y)=0$ is enforced by adding $`\chi(z_l b_l(x,y))`$ to the exponent, using independent coordinates of $z$ and (3). The sum of all these exponents has exactly the form (2) plus the permitted lower-degree terms. Choose the scale large enough for all wires and constraints. If their maximum count is $m_0$, the bound $`k\ge \alpha N/(2^{d_0}d_0^2)`$ and the bounded ratio of scales allow $N=O(m_0+1)$. Unused coordinates merely multiply the answer by a constant.

Retain a separate empty-type output variable $o$ and equate its label to the decision wire by (3) with a fresh multiplier coordinate of $z$. This extra term is a bilinear pairing on disjoint types. Require $o$ to be in its stated subspace and its label to be $0$ or $e$, accepting in the second case. For any such fixed ambient output, all label lifts and all linear witnesses contribute factors independent of the decision. For each assignment of the Boolean inputs the remaining Boolean wires are unique. Thus the top amplitude for each such output is a common nonzero constant times $L_b$, and the two output labels have the same number of representatives. The ideal conditional acceptance is exactly

```math
                       \frac{L_1^2}{L_0^2+L_1^2}.                  \tag{4}
```

A sum of values in $`\{-1,0,1\}`$ works too. Use one extra bit to give opposite signs for a zero and identical signs for either nonzero value, doubling both sums. This completes the compiler for integer signed sums. In particular there is no postselection on the computed answer alone. The test for valid readouts treats both answers alike.

## 5. From the given circuit to the two amplitudes

We use the double-path idea familiar from Aaronson, [Quantum Computing, Postselection, and Probabilistic Polynomial-Time](https://arxiv.org/abs/quant-ph/0412187), giving the precision and weight calculation here. Let $p_b$ be the joint probability of $E$ and decision $b$, and $`p=p_0+p_1>0`$. Intermediate measurements can be regarded as isometries copying the result to a fresh record in the computational basis, with the record never erased. Measuring the records at the end gives the same probabilities, since different records are orthogonal. Equivalently one can sum over separate measurement histories. Write $m\ge1$ for the resulting number of operations, padding if necessary. Given $p\ge2^{-\ell_0}$, approximate each local matrix by complex dyadics with a common denominator $2^s$ and operator error at most

```math
                        \Delta=2^{-\ell_0}/(1000m).
```

Entrywise precision of $s=\ell_0+O(\log(m+1))$ bits with a suitable constant suffices by bounded local dimensions. The norm error of the final vector is at most $(1+\Delta)^m-1\le2m\Delta$ by telescoping. Hence the squared norm $\widetilde p_b$ after each joint projector has error at most $`2m\Delta(2+2m\Delta)<p/100`$. The approximate vector need not be normalized.

For each $b$, the integer $2^{2sm}\widetilde p_b$ is a signed sum computable in the required form. Sum over a forward path and a conjugate path, with the same final basis word, imposing the record test and decision on this word. Multiply their $2m$ Gaussian-integer matrix numerators, conjugating on the second path, and take the real part. The imaginary parts cancel in pairs. A path specifies all intermediate strings, and inconsistent transitions give zero. The integer product has polynomial bit length. An additional register enumerating integers from zero up to a common power-of-two bound on the absolute product contributes its sign for indices strictly below its magnitude and zero otherwise. These comparisons, matrix lookups and integer operations have polynomial-size Boolean circuits, constructible by unrolling their polynomial-time algorithms. This gives the two $L_b$'s with one common multiplier as in §4.1.

For the promised larger side the estimate is at least $(2/3-1/100)p$, and for the other side it is at most $(1/3+1/100)p$. Consequently the probability of the correct answer in (4) is at least

```math
                    \frac{197^2}{197^2+103^2}>\frac35.
```

At least one amplitude is nonzero. This proves positivity and both gap claims, and §2.4 proves their invariance.

For completeness, a fixed algebraic library supplies the required bound automatically. Take the number field generated by its entries and their complex conjugates, of fixed degree $d$. Choose an integer $`D>0`$ making each scaled entry integral over $\mathbb Z$, for example by using common multiples of leading coefficients of integer defining polynomials. Indeed substitution of the leading coefficient times a root gives a monic integer polynomial. Then $\beta=D^{2m}p$ is a nonzero algebraic integer by the double path formula. All its conjugates have absolute value at most $B^m$ for a fixed $B\ge1$, by the fixed bound on conjugates of scaled entries and the constant branching per local operation on each path. The field norm is a nonzero integer, so $p\ge D^{-2m}B^{-m(d-1)}$. Here the norm is the product over the embeddings, equivalently the determinant of multiplication in the field, rational and integral for an algebraic integer. Fixed algebraic real and imaginary parts can be approximated by bisection on fixed isolating intervals of their square-free polynomials. Thus a linear precision bound is enough even under the promise of mere positivity. For varying rational entries one can instead take the product of the per-gate common denominators in the exact double sum.

## 6. If arbitrary entry algorithms are legal gate descriptions

Here is a separate resolution of the precision issue for a broader interpretation of “two-qubit unitary gates.” Assume that a permitted gate may be specified by a parameter string and a uniform algorithm approximating its entries to additive error $2^{-t}$ in time polynomial in the description length and $t$. The input gates have this property and the output may use the same convention. Suppose only that $`p>0`$. The following proof is independent of the coding input. It gives the required gap, with no assertion of exact invariance.

**A parameterized gate.** Let $s\ge 1$ be the full binary input description length, using an explicit gate list. Put $B=2^{s^2+10s+10}$ and $`u_i=2^{-B}p_i`$. Choose a real two-qubit unitary sending $|00\rangle$ to

```math
                 v=(u_0,u_1,\sqrt{1-u_0^2-u_1^2},0)^t .
```

For example take $`I-(e_0-v)(e_0-v)^t/(1-u_0)`$, where $e_0=(1,0,0,0)^t$. Since $`\|e_0-v\|^2=2(1-u_0)`$, this is a reflection with the asserted first column.

This gate has a polynomial-length description in the stipulated convention. Its parameter is the original circuit and event, and its algorithm is fixed. If $`t<B-10`$, use the matrix at $`u_0=u_1=0`$. Each entry changes by at most $32\cdot 2^{-B}$ since the denominator is at least $1/2$ and $`|1-\sqrt{1-u_0^2-u_1^2}|\le u_0^2+u_1^2`$. Otherwise, direct simulation of the input to $t+O(s+\log(t+2))$ bits of working precision costs polynomial time in $s+t$. Indeed there are $O(s)$ active wires and record bits, and one can use dyadic gate approximations as in §5 with exact integer arithmetic on the resulting vectors of length $2^{O(s)}$. In this regime $2^{O(s)}\le (t+2)^{O(1)}$ and $B=O(t+1)$. The square root is bounded away from zero and can be obtained by bisection. The compiler just writes the parameters of this one fixed family. It never evaluates a small relative error estimate of the two probabilities. This convention permits a gate whose meaningful digits require exponentially high precision, which explains the substantial difference from §5.

**Protection.** Use $m=100(s+1)$ disjoint copies of the gate on fresh pairs. The predicate $E'$ requires the first bit of every pair to be zero. The predicate $\mathrm{Acc}'$ takes strict majority of the second bits. The fault-free event has probability $`(u_0^2+u_1^2)^m>0`$. After projection the normalized one-copy state on the second bit is $`\psi=(p_0,p_1)^t/\sqrt{p_0^2+p_1^2}`$, giving the correct answer with probability at least $4/5$.

There are at most $K_0' m$ locations for an absolute constant $K_0'$. Take $\epsilon=1/(100K_0')$. For each fault history at most $m/100$ copies are touched. After projecting on $E'$, every resulting vector lies in the span of product basis vectors in $(\psi,\psi^\perp)^{\otimes m}$ with at most $m/100$ occurrences of $\psi^\perp$, tensored with any environment. This follows by expanding the touched factors, and remains true for coherent sums even with changing supports.

For each such product vector, write $W$ for the number of incorrect computational-basis bits. Independence gives

```math
           \Pr(W\ge m/2)\le 2^{-m/2}\mathbb E\,2^W
                    \le 2^{-m/2}(6/5)^m 2^{m/100}.
```

The number of these orthonormal product vectors is at most $(1+1/100)^m100^{m/100}$ by the binomial theorem. For a unit vector in their span, expand with environment coefficients. The squared norm after projecting onto an incorrect majority, including ties as possible errors, is at most the sum of the individual squared projection norms by Cauchy–Schwarz, since the coefficient squared norms sum to one. Thus the conditional error whenever $E'$ survives is at most

```math
      \left(\frac{200( (101/100)(6/5) )^{100}}{2^{50}}\right)^{m/100}
        <1/1000.
```

The bound holds for mixtures by linearity before normalization. This argument does not use noiseless computation between quantum gates.

If the output must be a fixed finite algebraic alphabet, §6 is inapplicable. The fixed-alphabet result of §§1–5 covers the usual PostBQP formulation and more generally the stated precision regime. In either convention a gate has to have a specified input representation for a polynomial-time compiler to be defined.

## Scope and verification

This gives a global positive fault fraction with polynomial overhead, using the final predicates explicitly allowed by the question. A fault can eliminate the postselected branch. The theorem concerns executions in which it survives. The predicates are deterministic readout functions, with no trusted feed-forward or intermediate classical computation. Arbitrary black-box real gates, a postselection set lacking a succinct test, or an external unknown quantum input are outside the finite-description theorem.

The accompanying verifier exercises the algebraic identities and small exact instances. The 15-position example uses evaluations of affine functions on the nonzero points of $\mathbb F_2^4$, masked by linear functions. The product of three affine functions has even sum over the full cube since every monomial misses at least one of the four coordinates. Deleting zero leaves the product of the constant terms, giving the physical cubic phase. The test compares all ordered pairs from a list of eight fault histories. Its negative control applies a logical phase on a summed word via the three points $1,2,3$ in binary, whose XOR is zero. This reverses the sign exactly on the class with constant term one and changes acceptance from $1/5$ to $1$. A separate test exercises nested output privacy on a smaller four-position mask. These are finite regression checks. The verifier does not construct the enormous asymptotic code family, establish the cited expansion results, or certify the full theorem by finite enumeration.
