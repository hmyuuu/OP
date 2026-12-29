# A linear obstruction to the symmetric-product link criterion

**PC-13195 (PC-013195) · Proposed Full Solution · Negative answer under the stipulated Floer hypotheses**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. The statement being decided

Fix the closed symplectic manifold $(M^{2n},\omega)$, with $n\ge 2$, once and for all. Use the orbifold
$$
Y_k=[M^k/S_k],\qquad p^*\omega_{Y_k}=\sum_{j=1}^k\operatorname{pr}_j^*\omega .
$$
In particular the form on the power is a **sum**. Write $\nu$ for the minimum-exponent Novikov valuation, with $\nu(0)=+\infty$. Constants in the characteristic-zero coefficient field have valuation zero when nonzero. On cohomology use the minimum of the coefficient valuations in a basis over this constant field. This is independent of that basis by applying the ultrametric inequality to both change-of-basis matrices.

**Theorem.** Choose a compatible $J$ on $M$ and a smooth real closed two-form $\rho$ representing $c_1(TM,J)$ in real cohomology. Take any **positive** $C$ satisfying
$$
 \rho(v,Jv)\ \le\ C\,\omega(v,Jv) \qquad(v\in TM).                 \tag{1}
$$
Such a finite constant exists by compactness of the unit tangent bundle for $\omega(\cdot,J\cdot)$. For every $k\ge 1$ and every admissible positive-valuation primary bulk $B$ as specified below, the following hold.

1. In $A=QH^*_{\rm orb}(Y_k;B)$, every nonzero idempotent $e$ such that $Ae=\Lambda e$ satisfies
   $$
   \nu(e)\ \le\ -\frac{nk}{C}.                                    \tag{2}
   $$
2. In the axiomatized setting of [L, §3.2], at **every** unitary Morse point $b$ of the disc potential of the symmetric product of a $k$-component Lagrangian torus link,
   $$
   \boxed{\displaystyle \nu\!\left(\det\operatorname{Hess}_b W_B\right)
                       \ \ge\ \frac{nk}{C}.}                     \tag{3}
   $$

Thus the answer to the [card's construction question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013195/) is **no**, even along an unbounded subsequence. Dividing (3) by $k$ gives the fixed positive lower bound $n/C$. The choices of links, bulk, critical points and valuation groups can all change with $k$. No density assumption enters.

**Scope and inputs.** References [Q], [L], [G] below use version-specific numbering. The card's references to the link criterion correspond to [L, Proposition 1.9, Proposition 2.10 and Corollary 2.11]. The relevant open–closed assumption is **Assumption 3.12 in §3.2** of [L]. The closed argument uses only primary orbifold quantum cohomology. The passage to (3) takes the Morse-point package of [L, §3.2] as in the question. Section 5 specifies exactly which identities it uses.

* The bulk in [L, (1), Proposition 1.9 and §3.1] is supported on fundamental classes of nonidentity sectors. We allow all such linear combinations. The closed proof also works for the entire primary even bulk space of [Q, §2.4], including untwisted insertions. For that generalization the link statement applies wherever the same §3.2 identities are assumed for the bulk in question. We do not assert a construction of Floer theory for additional bulk classes.
* Even means ordinary even cohomology on the inertia components, as in [Q, (6)] and [L, Remark 3.4]. In particular a twisted sector can be even for signs while having odd age-shifted degree. The notation $QH^*_{\rm orb}$ for the ambient space in the card does not introduce odd scalar deformation parameters into the cited theory.
* Unitary holonomies are Novikov units of valuation zero, equivalently of norm one, as also follows from the exponential coordinates in [L, §3.2]. A literal level set $\nu^{-1}(1)$ for the **additive** valuation, as printed near [L, Proposition 1.9], is not a multiplicative subgroup. We use the group convention. The Hessian is in logarithmic holonomy coordinates. At a critical point switching to the holonomy variables multiplies its determinant by a unit, by the chain rule. The same holds for an integral basis change.
* The rationality and period-group assumptions of the card are permitted throughout. No weighted expression in this proof requires adjoining a new Novikov exponent.

There is also a simple way to see why writing a general cohomology class in place of an even bulk cannot enlarge the closed algebra within these conventions. Formally substitute $B_++B_-$, its even and odd parts over the ordinary scalar field, into the symmetric marked-point sum [Q, (10)]. Terms with at least two copies of $B_-$ vanish by swapping those two marks and graded symmetry. Terms with exactly one have opposite output parity to the required one, since the virtual real dimension and the real sector dimensions are even. Therefore if this substitution defines a parity-preserving product, it coincides with the $B_+$ product. This observation does not define an odd-bulk Floer theory.

## 2. Sector degrees and the uniform geometric estimate

Put $D=2nk$ and $s=2C$. Use real cohomological degrees. For a class of ordinary degree $r$ on the sector of a permutation $g$ with $\ell$ cycles, **including fixed points**, write
$$
 d=r+2\operatorname{age}(g)=r+n(k-\ell).                         \tag{4}
$$
Indeed a cycle of length $m$ has weights $0,1/m,\ldots,(m-1)/m$, each with multiplicity $n$ on the complex tangent space. Its contribution to twice the age is $n(m-1)$. The inverse has the same age. The fixed locus has real dimension $2n\ell$, so the ordinary orbifold Poincaré form $\eta$ pairing inverse sectors pairs degrees $d,d'$ only if
$$
 d+d'=2n\ell+2n(k-\ell)=D.                                       \tag{5}
$$
Its nonzero normalizing constants and any finite group orders have valuation zero. The restriction to the parity-even part is nondegenerate since even and odd are orthogonal. See [Q, §2.1, (4)–(6)] for the grading and parity conventions.

Every nonidentity sector has minimum degree at least $n\ge2$. On the identity sector an even class of positive ordinary degree has degree at least two as well. We can omit the ordinary degree-zero untwisted bulk when multiplying even classes. Here are details of that convention.

For a connected target this insertion is a scalar multiple of the unit $1$. Primary invariants with an extra unit and at least three other markings vanish by the fundamental class axiom [G, Theorem 3.4.2, Point Axiom]. Forgetting that mark pushes the fundamental homology class of the domain moduli to zero by dimension. Equivalently, for the unital primary product of [Q, (9)–(10), Proposition 2.12], on even inputs $u,v$ one can use
$$
 \partial_{1}(u *_B v)=\partial_u(1 *_B v)=\partial_u v=0 .
$$
The formal derivatives mark one extra insertion, and relabeling that mark and the first input gives the middle equality. There is no parity sign here. One can multiply directions by a positive Novikov power and cancel it if needed. Characteristic zero then gives independence of the unit parameter. This second argument uses the standard flat unit $1 *_B v=v$ and symmetry of primary insertions. No comparison of two virtual cycle constructions is needed. For disconnected targets work on each connected component separately, since the domain is connected and degree-zero untwisted classes are locally constant. For the bulk of [L, (1)] this entire unit argument can be omitted.

We next bound the Chern number that appears in the virtual dimension formula. Compute the product using $J^{\times k}$, which is invariant under permutations. Independence of the compatible structure is [Q, Proposition 2.12 and the paragraph after Proposition 3.24]. The real orbifold first Chern class of $TY_k$ is represented by the descent of
$$
 \rho_k=\sum_{j=1}^k\operatorname{pr}_j^*\rho .
$$
Indeed pullback to the finite quotient atlas gives the direct sum tangent bundle. Real cohomology pulls back injectively by transfer. This uses the orbifold tangent bundle, with isotropy corrections accounted for separately in (4).

For a class $\beta$ with nonempty moduli of stable orbifold maps for this structure, let
$$
 E=\omega_{Y_k}(\beta),\qquad c=\langle c_1(TY_k),\beta\rangle .
$$
For each tangent vector in $M^k$, summing (1) gives the identical estimate with $\rho_k$ and the product symplectic form, with **the same $C$**. Pull it back on a complex tangent line of the domain via a local holomorphic lift and integrate. Orbifold chart multiplicities are the same for both forms. Equivalently one may integrate upstairs on the associated $S_k$-cover and divide both integrals by $k!$ [Q, §§2.2–2.3]. Sum on the normalization of a nodal source. Nodes and branch points add no area terms, and constant components give zero. This proves
$$
 E\ge 0,\qquad 2c\le s E.                                        \tag{6}
$$
The distinction between the orbifold Chern number in (6) and the degree of a desingularized bundle is important [Q, Remark 2.10]. Estimate (6) applies regardless of the genus or connectivity of any covering curve. Empty moduli contribute zero, so the estimate suffices for all product coefficients. No monotonicity assumption or uniform regularity of the product structure is required.

## 3. A filtration on the primary quantum product

Take a homogeneous constant-field basis $\{\phi_i\}$ of the parity-even algebra $A^+$, with $d_i=d(\phi_i)$. Write
$$
 \phi_i *_B\phi_j=\sum_l m_{ij}^l\phi_l .
$$
We claim
$$
 s\,\nu(m_{ij}^l)+d_l\ \ge\ d_i+d_j .                            \tag{7}
$$

Pair the product with a dual class of degree $D-d_l$. A primary term with $h$ bulk marks of shifted degrees $b_1,\ldots,b_h$ can be nonzero only if
$$
 d_i+d_j+D-d_l+\sum_{\alpha=1}^h b_\alpha
       =D+2c+2h .                                                \tag{8}
$$
In detail, the virtual complex dimension for genus zero with $3+h$ marks is $nk+c+h-\sum_{\rm marks}\operatorname{age}$. Equate twice this number to the sum of the ordinary insertion degrees and move the ages to the other side. This is [Q, Proposition 2.9 and (9)–(10)]. There is only one subtraction of the age corrections. Formula (8) is a support condition, so it does not require that the bulk-deformed ring be graded.

For a single monomial from the bulk coefficients let $U$ be the sum of its exponents. The term carries $T^{E+U}$ by [Q, (9)–(10)]. Here $U\ge0$, and each retained $b_\alpha\ge 2$ by §2. Rearranging (8) gives
$$
 s(E+U)+d_l-d_i-d_j
  =(sE-2c)+sU+\sum_{\alpha=1}^h(b_\alpha-2)\ \ge\ 0.              \tag{9}
$$
Every summand in each coefficient satisfies the bound, which therefore survives the Novikov sum, including cancellations. This proves (7), even if the positive bulk valuations approach zero as $k$ varies.

Define the real weight
$$
 w(x)=\min_i\{s\nu(x_i)+d_i\},\qquad x=\sum_i x_i\phi_i .
$$
Thus $w(0)=+\infty$ and $w(\lambda x)=s\nu(\lambda)+w(x)$ for nonzero scalars. By (7),
$$
 w(x *_B z)\ \ge\ w(x)+w(z).                                    \tag{10}
$$
Indeed each contribution $x_i z_j m_{ij}^l$ has weight in output slot $l$ at least the sum of the two input weights. Taking the minimum suffices.

## 4. Eigenlines and the pairing

Suppose $0\ne y\in A^+$ and $a *_B y=\lambda(a)y$ for all $a\in A^+$. The functional $\lambda$ is $\Lambda$-linear by bilinearity and $y\ne0$. For every homogeneous constant-field basis vector,
$$
 s\nu(\lambda(\phi_i))\ \ge\ d_i.                                  \tag{11}
$$
When the eigenvalue is nonzero, (10) gives $s\nu(\lambda(\phi_i))+w(y)\ge d_i+w(y)$, and $w(y)$ is finite. When the eigenvalue vanishes the claim holds automatically. The argument works equally for any homogeneous constant-field vector.

Let $\{\phi^i\}$ be the $\eta$-dual basis, with degrees $D-d_i$ by (5). The contraction
$$
 P(\lambda)=\sum_i\lambda(\phi_i)\lambda(\phi^i)
$$
satisfies
$$
 s\nu(P(\lambda))\ \ge\ D                                        \tag{12}
$$
by (11) on the two factors separately. In particular no upper bound on the size of the basis is needed. This is where the top degree forces growth with $k$.

**Proof of (2).** In a supercommutative algebra in characteristic zero an idempotent is even. Indeed, writing it as $a+b$ with $a$ even and $b$ odd gives $a^2=a$, $(2a-1)b=0$ and $(2a-1)^2=1$. The hypothesis $Ae=\Lambda e$ gives the eigenline with $y=e$. We have $\lambda(e)=1$. The ordinary orbifold pairing is Frobenius for the primary product by the symmetry of the three distinguished marks in [Q, (9)–(10)] with inverse-sector duality. Thus with $\tau=\eta(e,1)$,
$$
 \eta(e,a)=\eta(a *_B e,1)=\tau\lambda(a),\qquad
 e=\tau\sum_i\lambda(\phi^i)\phi_i,\qquad 1=\tau P(\lambda).
$$
Consequently $s\nu(\tau)\le-D$. Since the pairing with $1$ has constant coefficients, $\nu(e)\le\nu(\tau)$. This proves (2). In fact equality $\nu(e)=\nu(\tau)$ follows from the displayed expansion and (11), since $D-d_i\ge0$.

## 5. The link obstruction

Let $L$ be the product torus in the regular locus of $Y_k$ obtained from the link, of dimension $nk$. Disjointness allows each point in the unordered product to be labeled by its component. Use the Morse brane of the question. The following proof records the dependence on the link axioms separately from (2).

Take a volume class $v$ normalized by $\langle v,e_L\rangle_L=1$, where $e_L$ is the unit. Put $y=OC^0(v)$. The inputs from [L, Lemma 3.6, Theorem 3.7, Proposition 3.11, Assumption 3.12 and its listed consequences] are
$$
\begin{aligned}
 CO^0(a)&=\lambda(a)e_L,\\
 a *_B y&=\lambda(a)y,\\
 \eta(y,a)&=\lambda(a),\\
 \eta(y,y)&=Z,\qquad \nu(Z)=\nu(\det\operatorname{Hess}_b W_B)<+\infty .
\end{aligned}                                                     \tag{13}
$$
For clarity, the scalar closed–open image comes from the Morse Clifford algebra and its one-dimensional Hochschild cohomology. The module relation applied to $v$ gives the second identity. Adjointness with $v$ gives the third. The Cardy pairing with two volume inputs gives the trace $Z$, for which [L, Proposition 3.11] gives the same leading valuation as the Hessian determinant. An overall orientation sign on the trace would have valuation zero and would give the same estimate. The nonvanishing of $Z$ implies $y\ne0$.

For odd $a$, supercommutativity gives $a *_B a=0$. Acting twice on $y$ yields $\lambda(a)^2y=0$, so $\lambda(a)=0$. Thus $\eta(y,a)=0$ for every odd $a$, which proves $y\in A^+$. Apply §4. By duality and (13),
$$
 y=\sum_i\lambda(\phi^i)\phi_i,\qquad
 Z=\eta(y,y)=\lambda(y)=P(\lambda).
$$
Now (12) gives $s\nu(Z)\ge D$, exactly (3). This proof uses no valuation estimate for the open–closed map itself.

**Cross-check.** One may instead take the precise implication of [L, Corollary 3.15] as the link input. It produces a rank-one idempotent $e=y/Z$ with $\nu(e)\ge-\nu(Z)$. Combining with (2) gives
$$
 -\nu(\det\operatorname{Hess}_b W_B)\ \le\ \nu(e)\ \le\ -nk/C .
$$
This alternative only needs that implication, including its particular choice of coefficient valuation. Both proofs stop before any argument involving spectral defects, homogenization or periodic orbits.

## 6. Checks, limits and consequences

* **Threshold in dimension.** A transposition fundamental insertion has $b_\alpha=n$. In real dimension four the term $b_\alpha-2$ is exactly zero, which (9) permits. For surfaces it is $-1$. With small positive bulk exponents the argument then fails at (9), as it should in light of [L, §2.6]. Without bulk the same proof works for $n=1$. For a sphere of area $A_0$ one may choose $\rho=2\omega/A_0$, recovering $\nu(e)\le-kA_0/2$ in the undeformed setting of [L, Proposition 2.14].
* **Monotone calibration.** If $[\omega]=q c_1(TM)$ in real cohomology with $q>0$, take $\rho=\omega/q$ and $C=1/q$. The lower bound is $nkq$. If $c_1(TM)=0$ in real cohomology, take $\rho=0$ and arbitrarily small positive $C$. Then (2) excludes even a single such rank-one idempotent and (3) excludes even one such Morse point.
* **Limit of the conclusion.** The required $o(k)$ is impossible on any fixed target of the stated dimension. This rules out a proposed sufficient criterion. It neither precludes a Weyl law from other spectral classes or a different normalization nor decides a closing lemma. The analytic construction of the axioms in [L, §3.2] is outside the claim. A numerical Morse point of an unrelated formal potential without the stipulated Floer implications would not suffice for (13).

## 7. Exact checks accompanying the proof

The accompanying verifier checks polynomial identities for the degree, area, filtration and pairing estimates, and exercises finite examples and deliberate corruptions. Here is the algebra used for the finite test, so that the expected answers can be derived independently.

Let $t=T^{1/f}$ for a positive integer $f$, $R=t^p(1+t^b)$ with positive integers $p,b$, and $q=p/f$. In the ordered tensor product algebra
$$
 \Lambda[x_1,\ldots,x_k]/(x_j^{n+1}-R^{n+1}\ :\ 1\le j\le k)
$$
use the monomial basis $x^I$ for $0\le I_j\le n$, degree $2|I|$, and trace extracting $x_1^n\cdots x_k^n$. The dual of $x^I$ is $x^{\mathbf n-I}$, since a wrapped exponent cannot reach $n$. Each wrap costs valuation $(n+1)q$ and loses $2(n+1)$ degrees, saturating (7) with $s=2/q$. Evaluation at all $x_j=R$ gives
$$
 y=\sum_I R^{nk-|I|}x^I,\qquad
 Z=\eta(y,y)=(n+1)^k R^{nk},\qquad e=y/Z .
$$
Hence $y^2=Zy$, $\nu(Z)=nkq$ and $\nu(e)=-nkq$. These are algebraic sharpness tests for the inequalities. They do not model all sectors of an orbifold or certify any disc count. The argument for arbitrary $M$ and $k$ is in §§2–5.

## References

* **[Q]** [Orbifold Hamiltonian Floer theory for global quotients, arXiv:2502.11290v3](https://arxiv.org/pdf/2502.11290v3), in particular §§2.1–2.4 and the discussion after Proposition 3.24.
* **[L]** [Orbifold Floer spectral invariants, symmetric product links and Weyl laws, arXiv:2512.00454v1](https://arxiv.org/pdf/2512.00454v1), in particular §§1.4, 2.3–2.6 and 3.2.
* **[G]** [Orbifold Gromov–Witten theory, arXiv:math/0103156](https://arxiv.org/pdf/math/0103156), Theorem 3.4.2, for the extra untwisted unit.
