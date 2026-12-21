# PC-90458 — A three-strand test, finite-group gauging and a fusion-rule obstruction

**Partial result.** Let $\mathcal C$ be a weakly integral braided fusion category over
$\mathbb C$. Write $I=\mathrm{Irr}(\mathcal C)$, $d_a=\mathrm{FPdim}(a)$,
$`D=\sum_a d_a^2`$ and $N_{ab}^c=[ab:c]$. Products of objects denote tensor products.
No unitarity or nondegeneracy is assumed.

The following are the results proved here, using the background theorems specified below.

1. **One scalar suffices.** On

```math
   H_a=\mathrm{Hom}(a,a\,a^*a)
```

   let $P_a$ be the rank-one projection through the unit in the first two inputs.
   Put $`A=\sigma_1^2,\ B=\sigma_2^2`$, $F_2=\langle A,B\rangle$ in $P_3$, and let
   $\rho_a$ denote the indicated colored action. Then

```math
     \boxed{\quad \mathcal C\text{ has Property F }
       \iff \left\{\Phi(w)=\sum_{a\in I}\mathrm{Tr}(P_a\rho_a(w)):
                   w\in F_2\right\}\text{ is finite.}\quad}                 \tag{1}
```

   Here $\mathrm{Tr}$ is the ordinary vector-space trace. Even constancy at
   $|I|$ on **some finite-index subgroup** suffices. In particular any failure
   would occur already on three strands, on $`a\oplus a^*`$ for some simple $a$
   of **integer** dimension. Section 3 gives an effective finite test and one
   word whose powers have infinitely many scalar values in case of failure.
2. **Centralizers and gauging.** For any fusion subcategory $\mathcal L$
   one has

```math
      \mathrm F(\mathcal C)\iff
           \mathrm F(\mathcal L)\ \text{and}\ \mathrm F(\mathcal L').
```

   Here the prime denotes the Müger centralizer in $\mathcal C$, the
   objects having identity double braiding with the indicated subcategory.
   For any Tannakian fusion subcategory $E=\mathrm{Rep}(G)$
   in $\mathcal C$ we obtain

```math
        \mathrm F(\mathcal C)\iff \mathrm F(E')\iff \mathrm F((E')_G).       \tag{2}
```

   The last category is the braided neutral component of the de-equivariantization.
   More broadly, F passes from any fusion subcategory of index less than
   $900$ to the whole category (less than $1800$ for modular categories).
   This works for nonabelian groups and noncentral $E$. For example, for modular
   $\mathcal C$ the condition $4\nmid D/|G|^2$ suffices, using Sun's
   odd and twice-odd theorem. The 2-part of $D$ here can be arbitrarily large.
3. **A bound from the fusion coefficients.** Define

```math
   R_x=\{a\in I:\max_c N_{xa}^c\ge2\},\qquad
   \mu(S)=\sum_{a\in S}d_a^2.
```

   Property F holds if

```math
       \max_x\mu(R_x)<\frac{899}{1800}D .
```

   For modular categories the fraction improves to $1799/3600$.
   Another sufficient condition is that for every pair $x,y$, possibly equal,
   the labels outside $`R_x\cup R_y`$ generate a subcategory of dimension
   greater than $D/900$. Section 5 gives smaller sets that may replace $R_x$.
   In a counterexample minimal under dimension divisibility there would be
   two labels whose repeated products together cover **all noninvertible
   labels**. In particular one row has repeated products of mass at least
   $(D-|I_{\rm inv}|)/2$, where $|I_{\rm inv}|=1$ or $2$.

The remaining problem is to force (1) for the unrestricted weakly integral case.
The reductions do not give an example of failure. The numerical constants
are sufficient bounds. Sharpness of those constants is unknown.

## 1. Inputs and four-point geometry

We give the arguments relative to the following explicit literature inputs.
In particular the arithmetic passage from compactness to finiteness uses a
recent preprint. The finite computations at the end do not certify these inputs.

* Weak integrality gives a canonical positive spherical structure and an integral
  adjoint subcategory at **every** complex embedding. Use
  [Etingof–Nikshych–Ostrik, Propositions 8.23–8.24](https://arxiv.org/abs/math/0203060)
  and the [Gelaki–Nikshych dimension grading, Theorem 3.10](https://arxiv.org/abs/math/0610726).
  The canonical structure is ribbon. Choose a number field for the split data
  and all needed bases, enlarging it as necessary. See
  [Godfard, Corollary 7.13](https://arxiv.org/abs/2406.07459).
* Use [Godfard, Theorem 3.19, Definition 3.15 and Proposition 3.27](https://arxiv.org/abs/2406.07459)
  and [semisimplicity, Theorem 1.1](https://arxiv.org/abs/2507.06318).
  Genus-zero blocks have compatible polarizable complex variations of Hodge
  structure of weight zero, unique up to label shifts. They respect permutations,
  sewing and the vacuum, including at nodal curves on the compactified stack
  with roots along the boundary. Pure braid representations are semisimple.
* Use the mirror normalization of [Sun, *Dyadic rotations and finite braid
  images in weakly integral braided fusion categories*](https://doi.org/10.5281/zenodo.25158215)
  ([version read](https://hexagonmath.org/2612.01718v1)), Lemmas 2.1, 2.2 and 3.1.
  The same preprint's Theorem A.1 gives relative compactness of categorical
  pure braid images at all finite places. Its Theorem 3.3 on integrality of
  normalized degrees is used in the fusion-rule test in §5. Its Theorem 1.1
  is used for the stated numerical gauging consequence. Neither of these last
  two theorems is needed for (1) or (2).

Here are the details of how we use the geometry. Fix one embedding and write
degree $j$ for type $(j,-j)$. Initially rational degrees suffice. All
two-point lines have degree zero. If $U^c_{ab}=\mathrm{Hom}(c,ab)$,
the perfect pairing with $`U^{c^*}_{b^*a^*}`$ by rigid duality pairs equal
degrees. The normalization restricts to subcategories. Put

```math
 m^c_{ab}(t)=\sum_j\dim(U^c_{ab})_j\,t^j \qquad(t>0).
```

Sewing gives an associative commutative product with these coefficients,
unit $1$, and coefficient of $1$ in $a\star b$ equal to
$`\delta_{a,b^*}`$. Reflection and moving a leg across the output give
$`m^c_{ab}=m^{c^*}_{b^*a^*}=m^b_{a^*c}`$.
At a fixed embedding all the $m$'s are constant if and only if the pure
braid actions are unitarizable. Indeed, a unitary system admits the all-zero
grading, which is already mirror normalized. Conversely, sewing then puts
every block in degree zero, where the polarization is definite.

Consequently **Property F is equivalent to constancy of all the $m$'s at
all embeddings**. For the arithmetic step, matrices at every finite place
are bounded by Theorem A.1, and are integral at almost all places by finite
generation. Thus their entries lie in one fractional ideal. If the images are
also bounded at every archimedean embedding, discreteness of the diagonal
lattice gives only finitely many matrices. The converse follows by averaging
and by preservation of finite group relations under embeddings. Decomposing
an arbitrary object into simples, the pure group preserves the ordered label
tuples and acts trivially on external multiplicities. The finite permutation
quotient then gives the assertion for the full braid group. The action by
composition on the endomorphism algebra has the same kernel, by evaluation
at the identity.

### The recoupling coefficient

For simples $a,b$, set

```math
 H(a,b)=\mathrm{Hom}(a^*,bb^*a^*)\simeq
 \mathrm{Hom}(1,abb^*a^*)\simeq\mathrm{End}(ab).
```

Use the real interval of four-point configurations from the tree $x$
fusing $`bb^*`$ to the tree $y$ fusing $`b^*a^*`$. Write $T$ for
transport along it. Take the usual compatible real frames, so $T$ is
the associativity identification. At $x$ the unit-channel line has vector
$u$ corresponding to $1_{ab}$. Its projection is $u\ell$ with
$\ell(u)=1$. Along the above identification the functional is
$`\ell(f)=\mathrm{Tr}_{\mathcal C}(f)/(d_a d_b)`$, by closing the
$b$-strand and using simplicity of $a$. Write $\pi_k^y$ for the
projection onto degree $k$ at $y$. We have

```math
  \ell T^{-1}\pi_k^y T u =
  \frac{\sum_c d_c\,\dim(U^c_{ab})_{k/2}}{d_a d_b}.                     \tag{3}
```

Indeed the identity in each channel is the inverse tensor of the perfect
pairing. For a homogeneous basis its dual basis has the same degrees, so the
degree $2j$ part is precisely the sum of the projections onto the degree
$j$ multiplicity spaces. Each has categorical trace $d_c$ times its rank.
This also proves that $Tu$ being in degree zero forces all $m^c_{ab}$
constant. The projection on the unit channel is intrinsic to the decomposition
at $x$, independent of a choice of spherical signs.

The block $H_a$ in (1) is $`H(a^*,a)`$. In particular the scalar construction
uses only the algebraic unit-channel projections at $x$. At a new embedding
we can use the positive structure afresh in (3).

### A fact about flat endomorphisms

We record the argument because an arbitrary change of tree need not preserve
the grading. Work on a compact smooth connected curve covering the four-point
moduli orbifold, killing finite boundary and frame monodromies. Such covers
can be taken inside any prescribed finite-index subgroup of the open
fundamental group. Indeed the open curve is $`\mathbb P^1-\{0,1,\infty\}`$.
Intersect the subgroup with the kernel of abelianization modulo a common
multiple of the root orders and fill the punctures. The three meridians have
classes $(1,0),(0,1),(-1,-1)$, so ramification orders are multiples of
all the required orders. Locally this is the pullback of the corresponding
root chart. The sewing extension gives the variation at the filled points.
We may lift the chosen interval together with both endpoints. In the
coordinates $0,z,1,\infty$ moving $z$ around 0 and 1 gives $A,B$.
Any changes of the frame section act by finite twist scalars and can be
killed simultaneously on the cover. Explicitly, the configuration of
three distinct ordered points $(p,q,r)$ in the plane has coordinates
$(p,r-p,(q-p)/(r-p))$ in
$`\mathbb C\times\mathbb C^\times\times(\mathbb C-\{0,1\})`$.
Thus $`P_3=\mathbb Z\times F_2`$ in these coordinates. The central
generator is a full twist and acts by a scalar on each simple-input,
simple-output block by balancing. In particular semisimplicity on
$P_3$ gives semisimplicity on $F_2$ block by block.

For a polarizable weight-zero variation there, the homogeneous pieces of
each global flat endomorphism are themselves flat. For completeness, apply
the following argument to the induced variation on endomorphisms. In the
positive Hodge metric write the flat connection as $D_0+\Psi$, with
$D_0$ metric and grading preserving, and
$\Psi=\theta+\theta^\dagger$ self-adjoint on real vectors. These are the
usual Hodge decomposition equations, with $\theta$ of type $(1,0)$
lowering degree by one. Flatness in degrees $-1,1$ gives
$`D_0\theta=D_0\theta^\dagger=0`$ as exterior derivatives. Since the Hodge
star on a curve acts by constants on these form types, $`D_0^*\Psi=0`$.
For a flat section $v$, $D_0v=-\Psi v$, so in a local orthonormal real
frame $`D_0^*D_0v=-\sum_i\Psi_i^2v`$. Integration gives
$`\|D_0v\|^2+\|\Psi v\|^2=0`$. Both form types of $\Psi$ therefore
annihilate $v$ separately. Each homogeneous component is flat as claimed.
In particular a flat projection homogeneous of degree zero at one point
has that property everywhere. Its graded ranks are constant by continuity.

## 2. Proof of the scalar test

The easy implication of (1) follows by taking the direct sum of the input
labels. Conversely, if $\Phi$ has finite range its right translates span a
finite-dimensional space of functions, since it is a matrix coefficient of
a finite-dimensional representation. Finitely many evaluations distinguish
the elements of this space (choose a basis in the span of the evaluation
functionals). The translates have only finitely many possible values on
these evaluations, so there are finitely many translates. The stabilizer
of $\Phi$ under translation has finite index, and $\Phi=|I|$ there.

Suppose then that $\Phi=|I|$ on a finite-index subgroup. The equations
hold after any field embedding. Fix one, and pass to a cover as above. Let
$\Gamma$ denote the resulting subgroup. Use the direct sum $V$ of the
blocks $H_a$ and one extra trivial line in degree zero. At $x$ take

```math
       v=((u_a)_{a\in I},1),\qquad
       L((z_a)_a,s)=\sum_a\ell_a(z_a)-|I|s .
```

We have $Lgv=0$ for $g\in\Gamma$, writing group elements for their
operators. Write $D_z(t)$ for multiplication by $t^j$ on degree $j$
at a point $z$, and use the direct sum transport $T$.

**The key operator**

```math
          Q(t)=T^{-1}D_y(t)T D_x(t)^{-1}
```

belongs to the complex linear span of the $\Gamma$-operators. To see
this, take any endomorphism $C$ commuting with $\Gamma$. It extends to a
global flat endomorphism. Its degree-shift components are flat by §1. Thus
conjugation by $D_x(t)$ and by $T^{-1}D_y(t)T$ have the same action on
this commutant, multiplying a degree- $j$ component by $t^j$. Hence
$Q(t)$ commutes with the commutant. Semisimplicity holds also on this
finite cover. For example, replace the subgroup by its finite-index normal
core and restrict each irreducible representation. Translates of a simple
submodule span the irreducible, yielding a semisimple restriction, and one
can average splittings over the finite quotient. Now the finite-dimensional
double commutant theorem gives the assertion (the span is a unital algebra).

It follows that $LQ(t)v=0$. Since $v$ has degree zero at $x$, (3) gives

```math
       \sum_{a,c,j}\frac{d_c}{d_a^2}\dim(U^c_{a^*a})_j\,t^{2j}=|I|
                  \qquad(t>0).                                           \tag{4}
```

All coefficients are nonnegative. Letting $t$ tend to zero and infinity
shows that all $`U^c_{a^*a}`$ have only degree zero. In **every** $H(a,b)$
the decomposition at $x$ consists of pairings of the $`bb^*`$ and
$`a^*a`$ channels, so the entire fiber there is now of degree zero.
Hodge numbers are constant. Apply (3) at $y$ for each $a,b$ to conclude
that all the $m$'s are constant. This works at every embedding, proving
(1).

This proof also applies when the inputs of (1) are restricted to the
simples of $\mathcal C_{\rm ad}$. Indeed it gives Property F for that
subcategory. Here is the passage back, which will also be useful below.

### Closure of the labels of degree zero

At one embedding let $N_a(t)$ be the multiplication matrix with entries
$m^c_{ab}(t)$. It is normal since $`N_a(t)^T=N_{a^*}(t)`$ and the matrices
commute. Their sum has all entries positive by rigidity. Its Perron line
gives simultaneous positive eigenvalues $r_a(t)$. By the positive
eigenvector and normality these are the operator norms of the individual
matrices. They give a character, with $`r_1=1,\ r_a=r_{a^*}`$ and

```math
                  r_a r_b=\sum_c m^c_{ab}(t)r_c .                        \tag{5}
```

They restrict to the corresponding positive character on any subcategory
(by the same Perron argument, or by using the character as a positive left
eigenvector). At $t=1$ they are $d_a$.

Let $K$ consist of the labels for which $N_a(t)$ is constant. Equivalently
$r_a(t)$ is bounded on $`0<t<\infty`$, since a bounded sum of rational powers
with nonnegative coefficients is constant. This is a fusion subcategory.
It contains the unit, is closed under duality and, for $a,b\in K$,
(5) bounds $r_c$ whenever $`N_{ab}^c>0`$. Any subcategory with Property F
lies in $K$, since on it the character is constant. Every trivalent
multiplicity with a label from $K$ in any position is constant by symmetry
and duality. If $\mathcal C_{\rm ad}\subset K$, then (5) for $`a,a^*`$
gives $`r_a^2=d_a^2`$ since all summands lie in $K$. Thus $K=\mathcal C$.
This is also the adjoint argument of Sun, §7.1.

Consequently the three-strand witness can be taken from the integral
adjoint subcategory. Its mixed inputs occur in $`(a\oplus a^*)^{\otimes3}`$.
For two strands the square of the generator acts on each simple ordered
input pair and simple output by a quotient of twists, of finite order
by [Vafa's theorem in the ribbon setting, Godfard, Proposition 2.17](https://arxiv.org/abs/2406.07459).
Thus two strands never detect a failure.

There is also a simple-object version across categories. From a failing
integral category $\mathcal B$ and witness $a$, take the braided
equivariantization of $\mathcal B\boxtimes\mathcal B$ by swapping factors.
For $`a\ne a^*`$, induce $`a\boxtimes a^*`$ along its two-element orbit.
The resulting object is simple, since after forgetting equivariance its two
inequivalent simple summands are interchanged. It is self-dual, by dualizing
the same orbit sum with the swapping action. On its cube a pure summand
carries $`\rho_a\otimes\rho_{a^*}`$ on the corresponding pair of output
spaces. The first factor has infinite projective image since its determinant
has finite image (the two generators have finite order). A tensor product
which is scalar has scalar invertible factors, so this summand has infinite
image. The forgetful functor is faithful braided. For $`a=a^*`$ the
original witness is already simple. Hence the forward conjecture would
follow from **just $B_3$ on self-dual simples of integral braided
categories**, allowing a change of category. The swap construction need
not preserve modularity.

## 3. An explicit finite search and a cyclic witness

This is a bound for specified algebraic category data. Let
$`b=\sum_a\dim H_a=\sum_{a,c}(N_{aa^*}^c)^2`$, take a common number field
of degree $d$, and put $s=db$. One can instead use just the adjoint
subcategory throughout, updating the sum and the target constant.
The direct sum representation, restricted to scalars over $\mathbb Q$,
has an invariant free $\mathbb Z$-lattice of rank $s$. Indeed the
translates of an initial lattice lie in a single fractional lattice by
the finite-place bounds in §1, so their sum is such a lattice.

In an integral basis let $G_3$ be the reduction of the image modulo 3,
and $`m=|G_3|\le\prod_{i=0}^{s-1}(3^s-3^i)`$. It suffices to check

```math
    \Phi(w)=|I|\quad\text{for words reducing to the identity modulo 3
       of length at most }(b+1)m-1 .                                    \tag{6}
```

Here length counts $A^{\pm1},B^{\pm1}$. Use the augmented representation
of §2 over the number field, tensored with the permutation representation
on $G_3$ by left multiplication. The coefficient starting and ending
at its identity basis vector is $(\Phi(w)-|I|)\mathbf1_{\bar w=1}$.
In dimension $n$ the span of a nonzero vector's translates is generated by
words of length at most $n-1$, because equality of two successive spans
implies stability. Hence (6) forces the identity on the entire finite-index
kernel. This is effective even without a precomputed lattice. With rational
matrices one repeatedly adds the generator and inverse translates of a
basis lattice until stabilization, guaranteed by the same fractional bound.

If (6) fails, **one such word $w$ already makes $\Phi(w^n)$ take
infinitely many values**. Write $M$ for its rational integral matrix.
If the sequence had finite range, it would be periodic from the start
by Cayley–Hamilton and invertibility (the recurrence on successive windows
is invertible). For a period $q$, the matrix $S=1+M+\dots+M^{q-1}$
is invertible. Indeed $M=1+3C$, and

```math
   S/q=1+\sum_{j=1}^{q-1}\frac{\binom{q-1}{j}}{j+1}3^j C^j
```

reduces to $1$ over $\mathbb Z_{(3)}$, since $`v_3(j+1)<j`$ for $j\ge1$.
Thus $M-1=(M^q-1)S^{-1}$ with $S^{-1}$ a polynomial in $M$.
Applying the scalar functional on powers gives $\Phi(w)=\Phi(1)$, a
contradiction. Here the scalar functional can be taken on the rational
matrix algebra of the image by restriction of scalars, or applied in each
coordinate of the number field. This proves the claim. No assertion about
practical size of the bound is intended.

## 4. Proof of gauging invariance

Use the [Drinfeld–Gelaki–Nikshych–Ostrik (DGNO) correspondence,
§4.4.4, Theorem 4.44 and Proposition 4.56](https://arxiv.org/abs/0906.0620).
Write $\mathcal C=\mathcal D^G$ for the equivariantization of a braided
$G$-crossed category $`\mathcal D=\bigoplus_g\mathcal D_g`$ and
$`\mathcal B=\mathcal D_e=(E')_G`$. Thus $E'=\mathcal B^G$.
The forgetful functor $E'\to\mathcal B$ is faithful braided and every
object downstairs is a summand of the image of its orbit induction.
Inclusions into tensor powers intertwine the braid actions by naturality.
This proves the second equivalence in (2). The implication from
$\mathcal C$ to $E'$ follows by restriction.

Assume now $\mathrm F(E')$. Fix simples $a,b$ and use $H(a,b)$.
At the first tree $x$ form the projection $P$ onto all intermediate
channels of $`bb^*`$ belonging to $E'$. This includes the unit.
We claim that $P$ has finite orbit under conjugation by the pure braid
group. After forgetting equivariance, split each ordered input into its
homogeneous components, retaining the entire corresponding tensor summand.
An elementary crossing sends the piece of degrees $g,h$ isomorphically
to that of degrees $ghg^{-1},g$. This follows from the crossed braiding
followed by the equivariance map on the second object. The inverse crossing
gives the inverse permutation. Also $P$ is precisely the sum of the
degree-tuple projections with the first two degrees multiplying to $e$.
Indeed the neutral part of an equivariant object is equivariant, since
conjugation fixes $e$, and its simple constituents are exactly the ones
from $E'$. The condition on tuples is invariant under simultaneous
conjugation, as are its translates by the crossing permutations.
Consequently each translated sum acts on the equivariant Hom space and
there are finitely many such sums. Individual degree projections need not
be equivariant.

Pass to a finite cover stabilizing $P$ and killing frame corrections.
At $x$, $P$ is homogeneous of degree zero by sewing. Its image has
only degree zero since each of the two trivalent spaces has a label from
$E'\subset K$. The flat endomorphism fact in §1 now shows that the
transported image at $y$ still has only degree zero. It contains $Tu$.
By (3), all $m^c_{ab}$ are constant. The argument applies at every embedding
(the crossed data can be transported as well, or one can transport the
finite orbit equations for the algebraic projection). This proves (2).

By DGNO Theorem 3.14 and Proposition 4.26,

```math
 \mathrm{FPdim}(\mathcal B)
   =D\,\mathrm{FPdim}(E\cap\mathcal C')/|G|^2 .                     \tag{7}
```

This is an integer dividing $D$ by the grading and equivariantization
formulas. Thus Sun's Theorem 1.1 applies whenever the right side is
indivisible by four. In particular **arbitrary iterated finite-group
gaugings of a braided category of odd or twice-odd dimension have
Property F**, irrespective of the prime factors or exponents introduced
in gauging. This includes neutral categories for which no weak
group-theoreticity assumption is made.

### Arbitrary centralizers and the index of $K$

We first work at just one embedding. Call a subcategory constant here if
all its trivalent multiplicities are concentrated in degree zero. This
is equivalent to being contained in $K$ by the restriction argument
after (5). The proof with $P$ above used only this condition on $E'$
at this embedding. Thus $E'\subseteq K$ implies $K=\mathcal C$.

We also need that a constant subcategory of index two in a subcategory
$\mathcal M$ makes $\mathcal M$ constant. Indeed, for a subcategory
$\mathcal N\subset\mathcal M$ put $k=\mathrm{FPdim}(\mathcal N)$
and $`R_{\mathcal N}=\sum_{a\in\mathcal N}d_a a`$. The ordinary regular
elements satisfy

```math
 (R_{\mathcal M}-R_{\mathcal N})^2=
 (\mathrm{FPdim}(\mathcal M)-2k)R_{\mathcal M}+kR_{\mathcal N}
```

by the dimension character and rigidity. At index two positivity forces
products of two simples outside $\mathcal N$ to be supported in
$\mathcal N$. Thus $\mathcal M_{\rm ad}\subseteq\mathcal N$ and the
adjoint argument of §2 applies within $\mathcal M$.

Now let $\mathcal L$ be any fusion subcategory. Put
$S=\mathcal L\cap\mathcal L'$, $Z=\mathcal L\cap\mathcal C'$,
and choose the even Tannakian part $E$ of the symmetric category $S$
by [DGNO, Theorem 2.43](https://arxiv.org/abs/0906.0620). Thus $Z\subseteq S$
and $`[S:E]\in\{1,2\}`$. Let $|\cdot|$ denote FP dimension here.
The join $\mathcal L\vee\mathcal L'$ is contained in $E'$. By DGNO
Theorem 3.14 and Lemma 3.38 the index is

```math
 \frac{|E'|}{|\mathcal L\vee\mathcal L'|}
   =\frac{D|E\cap Z|/|E|}{D|Z|/|S|}
   =\frac{[S:E]}{[Z:E\cap Z]}\le2 .
```

It is a positive integer by fusion-subcategory divisibility. If both
$\mathcal L$ and $\mathcal L'$ are constant, so is their join, since
$K$ is a fusion subcategory. Hence $E'$ is constant by the index-two
argument. The projection argument proves $K=\mathcal C$. Doing this
at all embeddings proves the arbitrary-centralizer equivalence in the
introduction. Restriction gives its reverse direction immediately.

Suppose now $K\ne\mathcal C$ at this embedding. Its centralizer
$K'$ cannot have Property F, since that would make both $K$ and
$K'$ constant here. Let $U=\mathcal C'$. As a symmetric category it
has F (the actions factor through symmetric groups), so $U\subseteq K$.
Take its even Tannakian part $U_0$, and put $`h=[U:U_0]\in\{1,2\}`$.
We have $U_0\subseteq K'$ and $U_0\subseteq (K')'$. De-equivariantize
$K'$ by $U_0$. The resulting category is braided and still fails F by
the faithful braided forgetful functor from the equivariantization. Its
dimension is exactly

```math
               \frac{|K'|}{|U_0|}=\frac{h D}{|K|}.
```

This is an integer. [Dong, Theorem 1.1](https://arxiv.org/abs/2103.04553)
and [Green–Nikshych, Theorem 7.2](https://arxiv.org/abs/1911.02633)
exclude every dimension less than $1800$ for this new failure. Thus
$|K|\le hD/1800$. In particular $h=1$ in the modular case.

In consequence, if $\mathcal A\subseteq\mathcal C$ has F and index
$i=D/|\mathcal A|$, then any failure for $\mathcal C$ yields a
failing dimension dividing $hi$, since $\mathcal A\subseteq K$
at the failing embedding. Thus $`hi<1800`$ suffices. So does the condition
that $hi$ have at most two repeated prime divisors, again by Dong.
For example any odd-dimensional subcategory of prime-power index suffices
by Sun's odd-dimensional result, regardless of the number of repeated
primes in that odd dimension.

## 5. A computable obstruction using the fusion table

For a vector of multiplicities $n=(n_c)$ define the finite set

```math
       L(n)=\left\{\sum_c k_c(n_c-k_c):0\le k_c\le n_c,\ k_c\in\mathbb Z\right\}.
```

Write $`L_{ab}=L((N_{ab}^c)_c)`$. Use also the following smaller sets
of potential partners

```math
 R_x^\circ=\{a:(L_{xa}\cap L_{x a^*})\setminus\{0\}\ne\varnothing\}.
```

In fact put $`J=\{x:x\in R_x^\circ\}`$. We prove the stronger statement

```math
 \neg\mathrm F(\mathcal C)\quad\Longrightarrow\quad
 \exists x,y\in J:\quad
 \left\langle I\setminus(R_x^\circ\cup R_y^\circ)\right\rangle
       \subseteq K\subsetneq\mathcal C,\qquad
 \mathrm{FPdim}(K)\le hD/1800 ,                                    \tag{8}
```

where $K$ is taken at some embedding and the brackets denote fusion
generation. Even if $x=y$ the condition is imposed. In particular, it
suffices for F that all the displayed generated subcategories have
dimension greater than $hD/1800$.

First fix an embedding and say the pair $a,b$ varies if some $m^c_{ab}$
is nonconstant. By integrality of Hodge degrees (Sun, Theorem 3.3), the
dimension of the odd-degree part of $H(a,b)$ at the split tree is

```math
                  2\sum_c k_c(N^c_{ab}-k_c),
```

where $k_c$ counts odd degrees in $U^c_{ab}$. If it is zero, the
entire variation has only even degrees. The off-diagonal pieces of the
connection move degree by one and so vanish. Then $Tu$ has degree
zero and (3) forces constancy for this pair. The same four external
labels can be paired as $`a,b^*`$ and their duals. By permutation and
sewing the odd dimension is identical. Consequently variation implies
$`b\in R_a^\circ\subseteq R_a`$.

Take an embedding where some entry varies. For a sign $`\epsilon\in\{1,-1\}`$
let $h_a^\epsilon$ be the largest exponent of $s$ appearing in any entry
of $N_a(s^\epsilon)$. It is nonnegative because of the unit column. As
$s\to+\infty$, $r_a(s^\epsilon)$ is bounded above and below by positive
constant multiples of $s^{h_a^\epsilon}$, by the matrix norm formula.
Also $`h_a^\epsilon=h_{a^*}^\epsilon`$. For a sign with
$`M=\max_a h_a^\epsilon>0`$ choose $x$ attaining $M$. For **every**
$a$ with $`h_a^\epsilon>0`$, equation (5) for $x,a$ forces variation
of this pair. Otherwise the right side is $O(s^M)$ and the left has
exponent $M+h_a^\epsilon$. In particular $x\in J$. Take the two
maximizers $x,y$, using the same one twice if only one sign occurs.
Every label outside $K$ has a positive exponent for some sign. This
proves the inclusion in (8), and §4 gives its dimension bound. In particular

```math
  2\max_z\mu(R_z^\circ)\ \ge\ \mu(R_x^\circ\cup R_y^\circ)
        \ \ge\ (1-h/1800)D ,
```

giving both fractions in the introduction.

There is a divisibility version. If $L$ denotes the subcategory on
the left in (8), a failing dimension $hD/|K|$ divides $hD/|L|$
by [ENO, Proposition 8.15](https://arxiv.org/abs/math/0203060).
Thus it is enough that **for every candidate pair** $hD/|L|$ belong
to a family closed under taking divisors on which F is known. For example,
one may allow unrestricted powers of two primes and exponent at most
one at all other primes, by Dong. This tests an index, so the other
prime powers in the original global dimension can be arbitrary.

A further inexpensive refinement is possible. If $a,b\notin J$, the
two diagonal pairs $`a^*,a`$ and $`b,b^*`$ have constant multiplicities
in the grading (the condition defining $J$ is duality invariant).
The first tree of $H(a,b)$ has only degree zero, so $a,b$ cannot vary.
By rotating the trivalent vertex, any **individual** varying channel
must therefore have at least two of its three labels in $J$.
In computing each loss set one may fix $k_c=0$ whenever fewer than two
of $a,b,c$, counted with repetition, lie in $J$. This is safe even
when a nonzero degree could otherwise have uniform odd parity, since the
argument gave degree zero in these channels.

### Divisibility-minimal failures

Given any failure, choose a failing category whose dimension $D$ is
minimal among the divisors of the original dimension admitting a failure.
All proper fusion subcategories have F.
The adjoint argument gives $\mathcal C=\mathcal C_{\rm ad}$, hence
integrality. Equation (2) excludes any nontrivial Tannakian subcategory
by (7). Deligne's symmetric-category theorem (DGNO Theorem 2.43) leaves
only $\mathrm{Vec}$ or $\mathrm{sVec}$ for the Müger center, since a
larger symmetric category contains a nontrivial even Tannakian part.
Every invertible object is transparent. Indeed its monodromy scalars on
simples are multiplicative on all fusion channels by the hexagon, hence
trivial on adjoints.

Let $U=\mathcal C'$. A proper subcategory $L$ not contained in $U$
has proper centralizer. Its symmetric center is at most $\mathrm{sVec}$,
so by the invertible observation $L\cap L'=L\cap U$. The dimension
formulas of DGNO Theorem 3.14 and Lemma 3.38 now imply $L\vee L'=\mathcal C$.
Both lie in $K$ at every embedding, an impossibility. Thus the only
proper subcategories are contained in $U$. At a failing embedding
$K=U$, so (8) gives the stronger mass assertion in the introduction.
The two remaining cases are a nonpointed simple integral modular category
and an integral slightly degenerate category with no proper subcategories
other than $\mathrm{Vec},\mathrm{sVec}$. Sun's Theorem 1.1 excludes
$4\nmid D$ in either case.

## 6. Comparison, limitations and checks

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3777)
asks for the full forward implication of the
[Naidu–Rowell conjecture](https://arxiv.org/abs/0903.4157).
[Galindo–Rowell–Ruan, Theorem 1.1 and Corollary 8.8](https://arxiv.org/abs/2611.27972v2)
give localization and the reverse implication. Localization alone supplies
no finiteness step in this proof. [Green–Nikshych, Theorem 7.2](https://arxiv.org/abs/1911.02633)
cover weakly group-theoretical braided fusion categories.
[Dong, Theorem 1.1](https://arxiv.org/abs/2103.04553) explains the proposal's
1799 cutoff for the particular dimension families it tests. That cutoff is
not a current lower bound on *unresolved* examples. For example the
[Burciu–Dong–Palcoux survey, v5, Theorem 2.1](https://hexagonmath.org/2611.00233v5)
reports a much larger sufficient range with square-full part less than
$216000^2$, with human verification pending. No step above uses that
computational bound.

The method builds on Sun's four-point recoupling, parity and finite-place
theorems. The steps contributed here are the use of the **double commutant**
to extract a single scalar test, the **finite orbit of neutral projections**
to lift through gauging, and the **two extremal rows** controlling the
fusion-rule obstruction. They reduce the number of strands and provide
sufficient conditions independent of a global dimension cutoff. No priority
claim about all other manuscripts is intended. The finite-place theorem
is a substantive preprint input. Without it, the arguments giving
unitarizability at all complex embeddings still work, but the implication
from that conclusion to finiteness here depends on it. In particular no
argument above proves that all weakly integral categories pass (6) or (8).

The accompanying standard-library verifier checks the following finite
parts with exact arithmetic. It is independent of any network or local
data files.

* In the Ising two-channel space the two pure generators are
  $`\zeta_8^{-1}Z,\zeta_8^{-1}X`$ in the vacuum basis, with $Z,X$ the
  Pauli matrices. Their finite action and the vacuum values can be checked
  as monomial matrices. This tests the pure subgroup, distinct from the
  proposal's full $B_3$ enumeration.
* In the untwisted double of $A_5$, take the 5-cycle conjugacy class of
  $`(1\,2\,3\,4\,5)`$ with trivial centralizer representation. This is the
  self-dual permutation bundle on its class $C$. In the
  [graded equivariant model of the double](https://arxiv.org/abs/math/0703274)
  the four-point vacuum space has basis the simultaneous conjugation orbits
  of $C^4$ with product one. A crossing acts by
  $(g,h)\mapsto(ghg^{-1},g)$. The two-cup vector is the indicator of
  $`g_1g_2=e`$, which forces $`g_3g_4=e`$. Its squared norm is $|C|^2$.
  Thus the individual scalar in (1) is the fraction of tuples in the
  original support also lying in its translate, counting actual tuples.
  On this block the neutral-pair projector for $E=\mathrm{Rep}(A_5)$
  is multiplication by that indicator. It generally has higher rank than
  the unit projection. The computation gives 45 distinct translates and
  scalar values $1,7/12,1/6$. This example at dimension $3600$ is
  already group-theoretical.
* For the Fibonacci negative control use the usual two-channel data of
  the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3777).
  For $z=\zeta_5,\ r=z+z^{-1}$, a diagonal change of basis gives
  $`F=\left(\begin{smallmatrix}r&r\\1&-r\end{smallmatrix}\right)`$,
  $R=\mathrm{diag}(z^{-2},-z^{-1})$.
  With $A=R^2,\ B=FAF$, $M=AB^{-1}$ has determinant one and
  trace $2-\sqrt5$. Its conjugate trace $`2+\sqrt5>2`$ excludes
  root-of-unity eigenvalues. The sequence $(M^n)_{11}$ satisfies the
  second-order characteristic recurrence with initial value one.
  A finite range would force periodicity by invertibility, impossible
  since neither characteristic root is a root of unity. This is a
  three-strand **pure** word. Fibonacci is outside the hypothesis.
* The program also checks the loss-set computation and the generation
  condition on the $A_5$ representation ring from its character table,
  reconstructs the arithmetic cutoff used for the index bounds,
  and tests the finite linear-span search used in (6) on a small integral
  example with a nontrivial congruence kernel. Expected failures are caught
  explicitly. These tests do not decide the unrestricted conjecture.
