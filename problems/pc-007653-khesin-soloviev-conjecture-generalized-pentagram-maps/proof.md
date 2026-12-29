# An equal-jump map with exponential degree growth in dimension four

**PC-7653 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Statement and scope

Write \(T=T_{(1,1,2),(1,1,2)}\). Both incidence operations use the set
\(S=\{0,1,2,4\}\), with the signs and the origin exactly as in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007653/).
Let \(\mathcal P_n\) be the moduli space of twisted labelled \(n\)-gons in projective four-space with variable projective monodromy. Work birationally, over the complex numbers for degrees. The construction giving the lower bound is defined over the rationals and has real points in general position.

**Theorem.** For every even \(n\ge 6\), the first dynamical degree on the **full** space satisfies
\[
                  \lambda_1(T|\mathcal P_n)\ \ge\ 7+4\sqrt{3}.
\tag{1}
\]
On a particular invariant four-dimensional family the first dynamical degree is exactly \(7+4\sqrt{3}\), and §8 determines the rational invariant field of every positive iterate there. Consequently no positive iterate of \(T\) admits either of the following structures.

* A rational invariant Poisson tensor of generic rank \(2r\) and a complete set of \(4n-r\) independent pairwise commuting rational first integrals, for any \(r\).
* An algebraic fibration over the identity with general fiber dynamics birational to translations on abelian varieties, allowing finite component permutations and a further iterate.

The same exclusions hold for a birational lift to a generically finite algebraic cover. In the first statement it suffices that the data be rational on an open real chart, since the identities and generic ranks then complexify. This includes the symplectic case. In particular a spectral construction furnishing either type of complete integrability is impossible.

This gives a negative answer for the rational Liouville and algebraic translation interpretations of the conjecture. I use the conservative label **Partial Result** for the unrestricted question. The [explicit formulation, Conjecture 4.13](https://arxiv.org/pdf/1804.03737#page=18) does not impose rationality of every possible integral and bracket. The [smooth definition in §4.1](https://arxiv.org/pdf/1804.03737#page=13) has wider scope. This argument does not exclude purely smooth real integrability, local analytic structures without algebraic continuation, or a formal Lax equation without completeness. In particular no implication from complex degree growth to real metric chaos is used.

For a rational map of projective space, \(\deg\) denotes the common degree of reduced homogeneous coordinates and \(\lambda_1=\lim_{m\to\infty}\deg(T^m)^{1/m}\). The limit exists by submultiplicativity and is invariant under birational coordinate changes by the same inequality. For more general projective models we use the equivalent graph intersection definition in the reference in §7.3.

The idea is to study a polygon consisting of two interlaced orbits of one diagonal projectivity. Dualizing once changes the eigenvalues to their reciprocals. Keeping track of this change gives two different involutions on the same space. Resolving their divisors together introduces a delay of three half-steps in the degree calculation. Section 7 proves the link to rational integrability separately, without assuming an entropy test as a conjectural principle.

## 2. Two involutions from actual incidence

Let \(s_i=i,\ l_i=s_i^2\) for \(1\le i\le5\), \(D=\operatorname{diag}(l_i)\), and put
\[
 h_i=\frac{1}{\prod_{j\ne i}(l_i-l_j)},\qquad w_i=s_i h_i .
\]
Products and quotients of vectors below are coordinatewise. On the torus of \(\mathbb P^4\) with coordinate \(X\) put \(Y=1/X\) projectively. Take
\[
 v_{2q}=D^q{\bf1},\qquad v_{2q+1}=D^q(sX),\qquad q\in\mathbb Z .
\tag{2}
\]
This is a twisted \(n=2m\)-gon with monodromy \(D^m\). At \(X={\bf1}\) the vertices have entries \(s_i^j\) for vertex \(j\). Any five distinct such columns are independent by the generalized Vandermonde determinant, or by the bound of four positive zeros for a nonzero polynomial with at most five terms after clearing negative powers. Thus the general-position conditions needed below hold on a nonempty open set.

For any vector \(U\), define
\[
 M_j(U)=\sum_i w_i l_i^j U_i,\qquad
 c_k(U)=[M_{k+1}(U):M_k(U)],\qquad k=0,1.
\]
We write \(a=c_k(X), b=c_k(Y)\) as affine values when finite.
Write \(L(a)_i=l_i-a\), with \(L(\infty)_i=1\), projectively. In homogeneous notation \(L([p:q])_i=q l_i-p\). Define
\[
 F_k(X,Y)=(X',Y')=
 \left(Y\frac{L(b)}{L(a)},\ X\frac{L(a)}{L(b)}\right).
\tag{3}
\]
The two pencils \(a,b\) are preserved individually by \(F_k\), since
\[
 \sum_i w_i l_i^k L(a)_i X'_i=\sum_i w_i l_i^k L(b)_i Y_i=0,
\]
and the other equation is symmetric. On the open where both pencil values can be read back this proves involutivity. The open is nonempty, for example at \({\bf1}\), where \(a=b\) is \(-19/5\) for \(k=0\) and \(-245/19\) for \(k=1\). Equivalently, the graph construction in §4 proves the same assertion.

To check the reduction, the first hyperplane through vertices \(0,1,2,4\) has normal
\[
 P_{0,i}=h_i L(c_0(X))_i .
\]
Indeed \(\sum_i h_i l_i^j=0\) for \(0\le j\le3\) by interpolation, and the remaining incidence is the defining pencil equation. The next normal through \(1,2,3,5\) is
\[
 P_{1,i}=h_i L(c_0(Y))_i/(s_i X_i).
\]
The three odd vertices supply the interpolation conditions and the even vertex supplies \(l_i/(s_iX_i)=s_iY_i\). The dual sequence has two-step projectivity \(D^{-1}\). Normalize the even vector to \({\bf1}\) by a diagonal change of basis. Its odd parameter is \(s P_1/P_0=X'\) in (3) for \(k=0\), since the new square roots are \(1/s_i\).

With \(l_i^{-1}\) in place of \(l_i\), interpolation weights become
\[
 \widetilde h_i=(\prod_j l_j)l_i^3 h_i,\qquad
 \widetilde w_i=(\prod_j l_j)l_i^2 w_i.
\]
The new pencil value for \(U\) is \(M_1(U)/M_2(U)=1/c_1(U)\). The factors \(l_i^{-1}-1/c_1(U)\) have the same common coordinate multiplier \(1/l_i\) for both pencils, which cancels in the ratio. Dualizing again takes precisely the prescribed intersection. Hence the induced map is
\[
                             f=F_1\circ F_0 .
\tag{4}
\]
Incidence and these reductions are rational identities, so generic choices suffice throughout.

## 3. The model for divisor calculations

For clarity, all divisor operations can be done on a smooth open model that retains every divisorial valuation used here. Start with the closure \(B\) of the reciprocal graph in \(\mathbb P^4_X\times\mathbb P^4_Y\). It is given set-theoretically by all \(X_iY_i\) equal. Indeed off the torus the supports must be disjoint, and every disjoint pair is a limit by letting the common product go to zero, using its square root at indices missing on both sides.

For each nonempty proper subset \(A\subset\{1,\dots,5\}\) there is a boundary prime \(R_A\), with general supports \(A,A^c\) in that order. These are all 30 boundary primes by the support description. On their open strata a normalized common product \(t=X_iY_i\) is a transverse coordinate. Choose one unit coordinate on each side and solve the missing entries using \(t\). Thus \(B\) is smooth here and the missing coordinates vanish simply. The smaller strata have codimension at least two. Denote the two hyperplane classes by \(H_X,H_Y\). For any fixed \(j\),
\[
 H_X=\sum_{j\notin A} R_A,\qquad H_Y=\sum_{j\in A}R_A .
\tag{5}
\]
We use equality of classes for such formulas.

Inside the torus let
\[
 B_{kX}=\{M_k(X)=M_{k+1}(X)=0\}
\]
and define \(B_{kY}\) with \(Y\) instead. These are irreducible plane opens in their respective projections. There are two further centers \(Z_X,Z_Y\). We construct \(Z_X\) as the closure **in the torus** of the generic image of \(B_{0X}\) under \(F_1\). For \(X\) general there, \(c_1(X)=\infty\), \(b=c_1(Y)\), and the image is
\[
                 (U,V)=\left(Y(l-b),\,X/(l-b)\right).
\tag{6}
\]
Here \(l-b\) denotes the vector with entries \(l_i-b\). We have
\[
 M_1(U)=0,\qquad
 M_1(V)=bM_0(V),\qquad M_2(V)=bM_1(V).
\]
Generically \(M_0(U)M_2(U)\ne0\) and all three moments of \(V\) are nonzero. Thus (6) has a regular inverse \(F_1\) near the generic image. Moreover
\[
                      F_0(U,V)=(X/l,\,lY),
\tag{7}
\]
which runs over a dense open of \(B_{1X}\). The inverse there is regular as well. In particular \(Z_X\) is irreducible of dimension two and
\[
           B_{0X}\ \stackrel{F_1}{\longleftrightarrow}\ Z_X\
                    \stackrel{F_0}{\longleftrightarrow}\ B_{1X}
\tag{8}
\]
by local isomorphisms at general points. Exchanging \(X,Y\) gives the other chain. These moment conditions distinguish the six centers pairwise.

Here are exact witnesses for the generic qualifications. Set
\[
 u=(2,3,5,-191/9,101/9),\qquad x_i=u_i/w_i .
\]
Then \(\sum u_i=\sum l_i u_i=0,\ M_2(x)=2036\).
For \(Y=1/x\), the triple of moments is
\((195027767,1168409183,7967621927)/1058448093696000\).
Consequently \(b=7967621927/1168409183\) avoids all \(l_i\);
\(M_0(U), M_2(U)\) have respective numerators \(-2264627021,38890186229\) over \(14839731351446400\). Also \(M_0(V)=\sum_i u_i/(l_i-b)\ne0\), directly by substitution. For (7) use \(x/l\). The function `centers()` in the verifier checks the stated nonvanishings using fractions.

Retain the torus and the general boundary strata, discarding from the base any lower-dimensional boundary pieces where the center closures meet the boundary, and the intersections and singular loci of the centers. All discards have codimension at least two. Blow up the six remaining smooth disjoint centers. Denote the exceptional primes by \(E_{kX},E_{kY},G_X,G_Y\), the last two over \(Z_X,Z_Y\). Denote the resulting smooth variety by \(W\). We keep the same notation for the strict boundary primes and the pulled-back hyperplane classes. Equation (5) remains valid, since no center lies in a coordinate divisor. No properness of \(W\) is required. The projection to \(\mathbb P^4_X\) identifies the generic points of all its hypersurfaces with divisors on \(W\). In particular the coordinate hyperplane \(X_i=0\) corresponds to \(R_{\{i\}^c}\). Pushing divisors down by retaining just these noncontracted valuations and the torus hypersurfaces takes principal divisors to principal divisors.

## 4. Why the divisor calculation iterates

**Lemma.** Each \(F_k\) on \(W\) is an isomorphism in codimension one. In particular strict pullback of divisors is functorial for all words in the two maps.

**Proof.** Fix \(k\) and put \(d_i=w_i l_i^k\). We verify the assertion by locating the generic images of all prime divisors. A birational map and its inverse which match the codimension-one valuations this way induce mutually inverse permutations on them. This suffices also on our open model.

**Active pencil planes.** First use the graph of the two pencils over the torus, keeping \(a,b\) as independent projective coordinates subject to
\[
        \sum d_i L(a)_i X_i=0,\qquad \sum d_i L(b)_i Y_i=0.
\tag{9}
\]
We give details that prevent extra divisors over the simultaneous base locus. The two base planes \(B_{kX},B_{kY}\) meet in at most finitely many torus points. In the plane with coordinates \(u_i=d_i X_i\) and \(\sum u_i=\sum l_i u_i=0\), the other two equations after clearing denominators are
\[
 \sum_i d_i^2 \prod_{j\ne i}u_j=0,\qquad
 \sum_i l_i d_i^2 \prod_{j\ne i}u_j=0.
\]
The five lines \(u_i=0\) have no triple intersection, since any two columns \((1,l_i)^t\) are independent. On each line the common zeros are pairwise intersections. At \(u_i=u_j=0\) the linear terms of the two equations, up to the same nonzero factor, are \(d_i^2 u_j+d_j^2u_i\) and \(l_i d_i^2u_j+l_j d_j^2u_i\). They are independent. A common projective curve would have to meet a line and cannot pass through such an isolated zero. This proves the assertion.

The incidence space (9) is the graph closure set-theoretically. Its main part has dimension four, the pieces over one base plane have dimension three, and the piece over the finite intersection has dimension at most two. Every component of a locus cut out by two equations in this six-dimensional ambient space has dimension at least four. Off the intersection the graph is smooth, given locally by an ordinary blowup of the relevant two linear equations in the appropriate projection, or by the torus itself.

On the graph where \(a,b\notin\{l_i\}\), (3) keeping \(a,b\) unchanged is a regular involution by (9). Thus there is no loss of a prime on this open graph, even when one of the **output** pencils is indeterminate downstairs. The active exceptional primes are covered at their generic points, since the free pencil coordinate is arbitrary and the other is generically away from all \(l_i\) by §3. Removing the graph over the simultaneous base locus loses no prime. The additional four centers for \(W\) are away from the active planes at their generic points and exchanged in pairs by local isomorphisms as in (8). Blowing these up exchanges their exceptional divisors. More explicitly, a prime of the active graph meeting this open generically maps to a prime there, so cannot land in any of the extra codimension-two centers generically. On their blowups the new primes themselves correspond by the induced isomorphisms of normal spaces. This accounts for possible changes when passing from the graph to \(W\).

**A special value of a pencil.** Over the torus, the remaining primes to inspect have \(a=l_i\) or \(b=l_i\). The first is the proper transform of the irreducible hyperplane
\[
                   \sum_{j\ne i}d_j(l_j-l_i)X_j=0
\tag{10}
\]
on the torus. It has \(b\) generically defined and away from the five special values. For example \(X_i\) is free and the equations for the reciprocal pencil are nonconstant in \(1/X_i\) for all values except \(l_i\). At \(l_i\) the reciprocal equation is not identical on the four-term linear hyperplane in the other entries. To see this, approach a point on that hyperplane where precisely one of those entries vanishes, giving a single pole. Hyperplanes of the first pencil for distinct \(i\) are different.

The image has \(X'=e_i\), \(Y'_i=0\) and
\[
                 Y'_j=X_j(l_j-l_i)/(l_j-b)\quad(j\ne i).
\]
This dominates \(R_{\{i\}}\). Indeed \(b=c_k(Y')\) by the equation (10), and the pencil is generically defined. One may start with a general \(Y'\) on that coordinate hyperplane, compute \(b\), and recover the \(X_j\) for \(j\ne i\) by the displayed formula. They satisfy (10). The remaining coordinate is determined by
\[
              \frac{d_i(l_i-b)}{X_i}
                 =-\sum_{j\ne i}\frac{d_j(l_j-b)}{X_j}.
\]
For a direct nondegeneracy check, on the source of (10) vary \(X_i\) so that \(b\) varies. The sum \(\sum_{j\ne i} d_j X_j(l_j-l_i)/(l_j-b)\) giving the denominator moment of \(Y'\) has distinct poles and is not identically zero. The reconstruction is therefore defined generically and the image has dimension three. Equivalently the ten explicit recoveries in the verifier give witnesses. Since \(F_k\) is an involution, the two divisorial valuations are exchanged. Indeed a birational map sending the generic point of one prime dominantly to another identifies their discrete valuation rings by domination. The symmetric calculation with \(b=l_i\) exchanges that hypersurface with \(R_{\{i\}^c}\).

**Other boundary primes.** If \(2\le |A|\le3\), then both pencil values vary independently on \(R_A\), and generically avoid all \(l_i\). Formula (3) exchanges the supports and still preserves (9). To see that the new pencils are defined, the denominator moment of \(X'\) is
\(\sum_{i\in A^c}d_iY_i(l_i-b)/(l_i-a)\), nonzero generically as a function of \(a\) by its poles. The same holds for \(Y'\) varying \(b\). The inverse formula gives dominance onto \(R_{A^c}\). This exhausts the primes and proves the lemma. \(\square\)

## 5. A recurrence for actual reduced degrees

Write
\[
 L=H_X+H_Y,\qquad C=\sum_i(R_{\{i\}}+R_{\{i\}^c}),\qquad
 E_k=E_{kX}+E_{kY},\qquad G=G_X+G_Y.
\]
Here \(L\) without an argument denotes a divisor class. For \(P_k=F_k^*\), §4 gives
\[
\begin{aligned}
 P_k R_{\{i\}}&=H_X-R_{\{i\}}-E_{kX},\\
 P_k R_{\{i\}^c}&=H_Y-R_{\{i\}^c}-E_{kY},\\
 P_k R_A&=R_{A^c}\qquad (2\le |A|\le3).
\end{aligned}
\tag{11}
\]
For the first formula, the section (10) vanishes simply on \(R_{\{i\}}\) and generically on no other boundary prime, as one sees using the transverse product \(t\). It vanishes simply along \(B_{kX}\). No other blown-up center is contained in it, by the generic pencil values in §3 and the reciprocal moment test there. This gives precisely the class of the strict transform. The second formula is symmetric.

Since \(L=\sum_A R_A\), summation in (11) yields, with \(\Delta_k=5L-2C-5E_k\),
\[
\begin{array}{ll}
 P_k L=L+\Delta_k, & P_k C=C+\Delta_k,\\
 P_k E_k=E_k+\Delta_k, & P_k E_{1-k}=G,\qquad P_kG=E_{1-k}.
\end{array}
\tag{12}
\]
For the third equality use preservation of \(H_X-E_{kX}\) and \(H_Y-E_{kY}\), the classes of general pencil members. This also follows by applying \(P_k^2=1\) in (11). The last exchanges are (8).

Let \(\deg_X\) be the ordinary degree after pushdown to \(\mathbb P^4_X\). By (5) or reciprocal inversion,
\[
 \deg_X(H_X,H_Y,L,C,E_0,E_1,G)=(1,4,5,5,0,0,0).
\]
Only the five \(R_{\{i\}^c}\) among the boundary primes have nonzero degree, each one. For \(j\ge0\), write \(U_j=P_0P_1P_0\cdots\) with \(j\) alternating factors starting on the left with \(P_0\), with \(U_0=1\). This order is pullback for the successive half-steps starting with \(F_0\). Define \(D_j=\deg_X U_j L\). It is exactly the sum of the ordinary rational-map degrees of the output \(X\) and its reciprocal \(Y\), after cancellation. Indeed take general hyperplanes on both outputs, pull their divisors back on \(W\) using §4, then keep the hypersurfaces on \(\mathbb P^4_X\). At the generic point of every source hypersurface the output morphisms to projective space read the same values as the reduced rational maps, by the valuation criterion. Thus no fixed polynomial factor contributes. Equivalently, for each fixed word choose general hyperplanes avoiding the finitely many exceptional images of that word under the projections.

The degree of \(U_jC\) is also \(D_j\) because \(L-C\) is fixed. Set \(k=j\bmod2\), and write \(a_j,b_j,g_j\) for the degrees after \(U_j\) of \(E_k,E_{1-k},G\), respectively. Appending the next factor on the right and interchanging active and inactive labels gives
\[
 (D,a,b,g)\longmapsto
   (4D-5a,\ g,\ 3D-4a,\ b),\qquad (D_0,a_0,b_0,g_0)=(5,0,0,0).
\tag{13}
\]
The matrix satisfies \(z^4-4z^3+4z-1=(z^2-1)(z^2-4z+1)\) by multiplication. Hence
\[
 D_{j+4}=4D_{j+3}-4D_{j+1}+D_j,\qquad
 D_0,D_1,D_2,D_3=5,20,80,320 .
\]
The coefficient of \((2+\sqrt3)^j\) in the expansion of \(D_j\) is positive. In fact \(D_{j+2}-D_j\) starts at \(75,300\) and satisfies the order-two recurrence with polynomial \(z^2-4z+1\). Its leading coefficient is \((300-75(2-\sqrt3))/(2\sqrt3)>0\). Since coordinate inversion on \(\mathbb P^4\) has degree four,
\[
              \deg(f^m)\le D_{2m}\le5\deg(f^m).
\]
This proves \(\lambda_1(f)=\lim_m\deg(f^m)^{1/m}=7+4\sqrt3\).

## 6. Passage to full twisted moduli

For even \(n=2m\ge6\), a chart is obtained by normalizing the first six vertices to a projective frame and recording the remaining \(n-6\) vertices and monodromy in that frame. This is rational of dimension \(4(n-6)+24=4n\). The monodromy is determined by the sequence on this open since it maps one frame to another. One may use affine coordinates on the vertex factors and the trace-one chart on the projective matrix factor near a generic point of (2). To avoid any chart issue, choose the coordinate hyperplanes for the remaining vertices to miss their values at \(X={\bf1}\).

For either sign of \(S\), forming the corresponding normals is generically invertible by taking the opposite sign in the dual space. Each recovered intersection contains the original vertex, and the expected rank holds on an open by testing at \(v_j=(s_i^j)_i\). There the normals are successive diagonal translates with entries \(c_i s_i^{-j}\), all \(c_i\ne0\) by the same generalized Vandermonde test on the four chosen columns, also for \(-S\). The required four normals are independent. This proves birationality of \(T\) and also shows that the family passes through a point fixed in moduli, where the whole incidence construction is regular. At that point two dualizations give diagonal multiples of \(v_j\) by a common diagonal matrix, which commutes with monodromy.

Let \(A:\mathbb P^4\dashrightarrow\mathcal P_n\) insert (2) in this chart. It has a rational left inverse \(R\) along its image that can be given by rational formulas in the ambient coordinates. Normalize the matrix of monodromy to trace \(\sum_i l_i^m\) and call it \(N\). Use
\[
 Q_i(N)=\prod_{j\ne i}\frac{N-l_j^m{\rm Id}}{l_i^m-l_j^m},\qquad
 R_i=\frac{\ell(Q_i(N)v_1)}{s_i\,\ell(Q_i(N)v_0)}
\tag{14}
\]
as homogeneous output entries, using the normalized frame representatives. Here \(\ell\) is a fixed linear functional nonzero on each eigenline at the test point. Along the family these polynomials in \(N\) are exactly the spectral projectors, so the entries recover \(X\) up to a common scalar. The chosen trace and denominators are nonzero there generically. Thus \(A\) is birational onto the invariant family.

For every fixed \(j\) the composition \(R T^j A=f^j\) is defined at generic input. One can test regularity even at the fixed frame point just described. Thus the image of \(A\) meets the regular locus of the reduced formulas for \(T^j\). More explicitly, a homogeneous tuple with no common divisor on projective space cannot vanish simultaneously at a point where its projective rational map is regular. Locally take regular representatives with one entry a unit. The common multiplier would be a regular function vanishing there, giving a common codimension-one zero. Apply this in the chosen rational chart, compactified as projective space. Submultiplicativity now gives
\[
          \deg(f^j)\le\deg(R)\deg(T^j)\deg(A)
\]
in these fixed projective coordinates. This proves (1). The argument uses the symmetric family to bound the degrees on the ambient space. It requires no restriction of a putative complete set of integrals to that family, where independence could fail.

## 7. From complete rational integrability to degree one

We give the argument because polynomial growth observed in examples, or a conjectured Lax criterion, would not justify the conclusion. The following lemmas apply over \(\mathbb C\).

### 7.1. Realizing closed forms on a commutative group

**Lemma.** For a finite list of closed rational one-forms on an irreducible variety there exist a smooth dense open \(U\), a morphism \(p:U\to J\) to a commutative algebraic group, and invariant regular one-forms on \(J\) pulling back to the given forms.

**Proof.** Choose \(U\) smooth affine with the forms regular. We explain how to match a single form \(\alpha\), then use products. We use the [quasi-Albanese theorem and Lemma 3.11](https://arxiv.org/pdf/2402.04595#page=20). There is a morphism \(u:U\to A\) to a semiabelian variety inducing an isomorphism on \(H_1(-,\mathbb Z)\) modulo torsion. Here \(A\) is an extension of an abelian variety \(B\) by a torus \(K=(\mathbb C^*)^t\).

Integration of \(\alpha\) thus defines a period homomorphism \(H_1(A,\mathbb Z)\to\mathbb C\). On \(K\) these periods can be matched by an invariant form \(\omega\) on \(A\). Indeed linear combinations of \(dz_i/z_i\) have arbitrary periods on the coordinate circles, and a cotangent vector at the identity of \(K\) extends linearly to one of \(A\), then by translation to a regular invariant form. Such forms are closed by commutativity. The remaining periods factor through \(H_1(B,\mathbb Z)\) by the homotopy sequence of the torus bundle, since the fundamental groups of connected commutative Lie groups are abelian.

For precision we construct the additive extension that realizes the remaining period homomorphism \(\chi\). Write \(B^{an}=\mathbb C^g/\Lambda\). Form
\[
 B_\chi^{an}=(\mathbb C^g\times\mathbb C)/
       \{(\gamma,\chi(\gamma)):\gamma\in\Lambda\}.
\]
This is an analytic additive torsor over \(B^{an}\), with group law induced by addition. It is an algebraic group extension, as follows. The additive torsor is classified by \(H^1(B^{an},\mathcal O)\), so it algebraizes by [projective GAGA](https://www.numdam.org/item/AIF_1956__6__1_0/). The sum law is an isomorphism of additive torsors on \(B\times B\) from the sum of the two projected torsors to the pullback by addition. Such an analytic isomorphism is algebraic. Equality of torsor classes descends by the \(H^1\) comparison, and any discrepancy between isomorphisms is a global additive section, algebraic by \(H^0\) comparison. The inverse is treated with the negative torsor on \(B\), and the group identities follow analytically. This uses GAGA only on projective bases. The differential of the last coordinate upstairs descends to an invariant form \(\eta\) on this extension. It is algebraic since it is translation of its cotangent vector at the identity. Its period on a loop over \(\gamma\) is \(\chi(\gamma)\).

Lift \(U\to B\) algebraically to \(v:U\to B_\chi\). The pulled-back additive torsor is trivial since \(H^1(U,\mathcal O)=0\) on an affine variety. Now \(\alpha-u^*\omega-v^*\eta\) has zero periods. By [algebraic de Rham comparison](https://www.numdam.org/item/PMIHES_1966__29__95_0/) on smooth affine complex varieties it equals \(dh\) for a regular function \(h\) on \(U\). Use the product map \((u,v,h)\) to \(A\times B_\chi\times\mathbb G_a\) and the sum of the invariant forms, using the ordinary coordinate differential on the last factor. This proves the lemma. \(\square\)

### 7.2. An invariant closed coframe bounds degrees

**Lemma.** Suppose \(V\) is irreducible projective of dimension \(r>0\) and a birational self-map \(g\) fixes \(r\) closed rational one-forms individually, independent at the generic point. Then the degrees of the graphs of all \(g^j\) in a fixed product embedding are bounded.

**Proof.** Use §7.1 and write the forms as \(p^*\omega_i\). Shrink \(U\) so they give a coframe everywhere on \(U\). Let \(\delta(x)=p(gx)-p(x)\) on the open where this is defined. Each \(\delta^*\omega_i=0\), by additivity of invariant forms. Let \(J_0\) be the closure of the subgroup generated by the differences \(\delta(x)-\delta(y)\). All \(\omega_i\) vanish on its tangent spaces. To see this, take the closures of images of sums of \(h\) such differences as \(h\) increases. They are nested irreducible closed sets, stabilize by dimension, and their union is the closed subgroup in question. On the stabilized image the forms vanish by dominance and generic smoothness in characteristic zero, then everywhere by translation.

Fix any value \(\delta_0\) of \(\delta\). By telescoping, the graph of \(g^j\) on a dense open lies in
\[
        \{(x,y)\in U^2:\ p(y)-p(x)-j\delta_0\in J_0\}.
\tag{15}
\]
For fixed \(x\), a tangent vector in the \(y\)-fiber of (15) is annihilated by all \(p^*\omega_i\) and is zero. These fibers have dimension zero, so (15) has dimension at most \(r\). The graph closure in \(U^2\) is an irreducible component. The component degrees after projective closure are uniformly bounded. Indeed replace \(j\delta_0\) by a parameter in \(J\). This is a fixed algebraic family in \(U^2\times J\). On finitely many affine charts of the parameter and principal affine opens of the embedded \(U^2\), its equations have bounded degree in the two point variables after clearing chart denominators. Components meeting the chart are components of these equations there. The projective degree bound follows by the elementary Bézout inequality for components, using a chart meeting the generic point of each graph. The bound need not be uniform in the variety \(V\). \(\square\)

### 7.3. Applying the two lemmas

We use the [dynamical degree product formula, Theorem 1.1, Corollary 1.2 and §3](https://arxiv.org/pdf/0903.2621). In the case needed here one takes smooth projective models and resolves the rational fibration to a morphism. For a dominant self-map over the identity on a positive-dimensional base with positive-dimensional fibers, the first dynamical degree is the maximum of one and the first relative dynamical degree. The latter measures growth of the first graph multidegree on a very general fiber with the restricted polarization. In particular bounded graph degrees there give relative degree one. One can also see the fiber interpretation by intersecting the graph of each iterate over the base with a general fiber, then taking one target and the remaining source hyperplane factors on that fiber. Choose the base point outside the countably many bad sets for these intersections and restrictions. The graph on such a fiber is the closure of the graph on the open of definition, since a proper closed subset of the total graph has strictly smaller dimension on the general fiber or misses it. Birational changes of projective model and generically finite dominant semiconjugacies preserve \(\lambda_1\). These are external results on dynamical degrees. Resolution of singularities and of rational maps over \(\mathbb C\) is used in passing to these models.

Now let \(g\) be a birational map in dimension \(N\) with an invariant rational Poisson tensor of generic rank \(2r\) and \(N-r\) independent rational commuting invariants. Use their joint map to the closure of the image as the fibration. At a generic point the span of their differentials is isotropic for the alternating tensor on the cotangent space and has maximal dimension \(N-r\). It contains the kernel, and its image under the tensor has dimension \(r\). The Hamiltonian fields of the invariants thus span precisely the tangent to a general fiber. They are individually preserved by \(g\), and commute by the Jacobi identity. Choose \(r\) generically independent fields.

On a very general fiber the map permutes the finitely many components birationally. Pass to an iterate fixing the components, for instance the factorial of their generic number. On each component the dual coframe of the selected fields is invariant and closed. In fact its evaluations on the frame are constants and all frame brackets vanish, which gives zero exterior derivative on a basis. The fields and forms here are rational on the component, and may be used on its smooth projective model. Independence holds on all components of a very general fiber since the discarded locus has smaller generic fiber dimension. Section 7.2 bounds the graph degrees of the chosen iterate there. The product formula yields \(\lambda_1=1\), also for \(g\) since \(\lambda_1(g^q)=\lambda_1(g)^q\). If \(r=0\) the invariant map is generically finite and the same conclusion follows directly. For an abelian translation fibration, use the invariant coframe on each abelian fiber or bounded degrees of translations directly, including the case of a point base. The same dynamical degree comparison passes the obstruction to generically finite covers. This proves the theorem in §1. \(\square\)

### 7.4. Algebraic branches on a real open set

One can also allow components of the bracket and integrals that are single-valued real-analytic functions algebraic over the rational function field on a **connected forward-invariant real open chart** where the chosen iterate is regular and locally invertible. Indeed complex-valued real-analytic functions on a connected open set form a domain. In its fraction field adjoin all those components to the complex rational function field of the chart, obtaining a finite extension. Pullback by the iterate is an injection on this extension. The integrals are fixed, and the bracket matrix at the image is the Jacobian times the bracket matrix at the input times the transposed Jacobian. Thus pullback takes the field into itself, and is onto by finite dimension and its automorphism on the base field. This gives a birational lift on a model of that finite extension. The tensor defines a rational bracket upstairs by using the base chart coordinates as a separating transcendence basis. Their partial derivatives extend uniquely over the finite extension by differentiating minimal polynomials, agreeing with the analytic derivatives. The Jacobi, invariance, commutativity, independence and generic rank conditions consequently hold upstairs. Section 7.3 and the finite-cover comparison exclude such a structure as well.

## 8. The full rational invariant field on the four-dimensional family

The exponential growth coexists with a first integral. In this section all function fields are over \(\mathbb C\). Define
\[
 Q(U)=M_0(U)M_2(U)-M_1(U)^2
     =\sum_{i<j}w_i w_j(l_i-l_j)^2 U_iU_j,\quad
 P=Q(X)Q(Y),\quad B_*=M_1(X)M_1(Y),\quad H=P/B_* ,
\]
using \(Y_i=1/X_i\) exactly for Laurent polynomials. Use the names \(P,B_*\) only within this section.

**Proposition.** For every integer \(q\ge1\),
\[
                        \mathbb C(\mathbb P^4)^{f^q}=\mathbb C(H).
\tag{16}
\]
This concerns the restriction (4). In particular it says nothing about how many integrals on the full polygon space become dependent upon restriction.

**Invariance.** For \(F_0\), the identity \(L(a)X'=L(b)Y\) implies
\[
 M_2(X')-aM_1(X')=M_2(Y)-bM_1(Y).
\]
Thus \(Q(X')/M_0(X')=Q(Y)/M_0(Y)\). Multiply by the swapped identity and use preservation of \(a,b\), so \(M_1(X')M_1(Y')=ab M_0(X')M_0(Y')\). This proves invariance. For \(F_1\) the same vector identity gives
\[
 M_1(X')-aM_0(X')=M_1(Y)-bM_0(Y).
\]
Its sides are \(-Q(X')/M_1(X')\) and \(-Q(Y)/M_1(Y)\), respectively. This proves invariance under both involutions, and it is immediate for inversion \(\iota:X\mapsto Y\). The values at \({\bf1}\) and \((1,2,4,5,7)\) are \(1/15920100\) and \(-1751/110115891900\).

**A cubic on a hyperplane.** On \(\Pi=\{M_1(X)=0\}\simeq\mathbb P^3\) the polynomial
\[
                       K=(\prod_i X_i)Q(1/X)
\]
is an irreducible cubic. Indeed write \(u_i=w_i l_i X_i\), so \(\sum u_i=0\). The cubic is a sum of the square-free triple products with all coefficients nonzero. On the line retaining only a given triple of coordinates it restricts to a nonzero multiple of their product. Any linear factor \(\sum b_i u_i\) would restrict on each such line to a nonzero linear form vanishing where one of those three coordinates is zero. Thus in every triple of \(b_i\) two must agree, but all three cannot agree. The first condition allows at most two different values, and among five entries one value must then occur at least three times. This contradiction rules out a linear factor, which suffices for a cubic. By (6) the closure of \(Z_X\) in \(\Pi\) is contained in this cubic and has dimension two. It is therefore the entire cubic. At a general point of \(Z_X\), \(P\) and \(B_*\) vanish transversely, since \(Q(X)=M_0(X)M_2(X)\ne0\), \(M_1(Y)\ne0\), and the reduced cubic is generically smooth in \(\Pi\).

**Divisor constraints.** Let \(u\) be a nonconstant rational function fixed by \(F_0,F_1,\iota\). Write \(u=N/D\) with relatively prime Laurent polynomials of total degree zero (use the coordinates \(X_i/X_5\)). For a general constant \(c\) put
\[
                p(X)=(N-cD)(X)(N-cD)(1/X).
\]
Let \(\mathcal D\) be the strict transform of its zero divisor on the torus. It equals twice the zero divisor of \(u-c\) on \(W\), since the torus is invariant under inversion, \(N-cD\) is coprime to \(D\), and general \(c\) avoids zeros of \(u-c\) at the generic points of the finitely many boundary and exceptional primes. Thus \(\mathcal D\) is invariant under both pullbacks.

For each \(A\) put \(d_A=\max_\nu\sum_{i\in A}\nu_i\), with \(\nu\) running through the exponent vectors of \(p\). The support is centrally symmetric, so \(d_A=d_{A^c}\). The order of \(p\) on \(R_A\) is \(-d_A\), by the transverse parameter of §3. There is no generic cancellation among the lowest terms. Two exponents with equal subset sum differ by a vector of sum zero on each support separately, giving distinct characters on the two open projective coordinate tori unless the exponents coincide. Put \(d_i=d_{\{i\}}\). The orders on each pair of exceptional primes are equal by inversion. Calling them \(e_0,e_1,z\), respectively, the class is
\[
                 [\mathcal D]=\sum_A d_A R_A-e_0 E_0-e_1 E_1-z G.
\]
In comparing inversion-symmetric expressions in these symbols we can compare coefficients. Indeed a principal divisor supported on the displayed primes is the divisor of a torus character times a constant, because it has no zeros or poles in codimension one on the original torus, whose Laurent coordinate ring is factorial. Such divisors are anti-invariant under inversion.

Put \(s=\sum_i d_i\) in the next formula. By (11)–(12), the change of class under \(P_k\) is
\[
 (s-5e_k)(L-E_k)+
 2\sum_i(e_k-d_i)(R_{\{i\}}+R_{\{i\}^c})+
 (e_{1-k}-z)(E_{1-k}-G).
\]
It vanishes. Comparing first the middle-size subsets in \(L\), then the remaining coefficients for both \(k\), gives
\[
                d_i=e_0=e_1=z=:e\quad\text{for every }i .
\tag{17}
\]

**An induction.** Every inversion-symmetric Laurent polynomial of total degree zero with each exponent between \(-e\) and \(e\), vanishing to order at least \(e\) at all six centers, is a homogeneous polynomial of degree \(e\) in \(P,B_*\). This includes \(p\) by (17). For \(e=0\) it is immediate. For \(e>0\), multiply by \((\prod X_i)^e\) and restrict the resulting degree \(5e\) form to \(\Pi\). There it is divisible by
\[
                          (M_0(X)M_2(X)K)^e .
\]
Indeed the three distinct irreducible factors cut out the two plane centers and \(Z_X\) there, and order at the generic center in the ambient space implies at least that order on restriction. The two linear forms on \(\Pi\) are independent by the Vandermonde rank. The indicated product already has degree \(5e\), and is precisely the restriction of \((\prod X_i)^e P^e\). Subtracting a constant multiple of \(P^e\), possibly zero, therefore leaves a Laurent polynomial divisible by \(M_1(X)\). By inversion it is divisible also by \(M_1(Y)\). These are distinct prime Laurent factors, since inversion takes the linear form to a reciprocal linear form with a different zero set. For example the general point of \(Z_X\) separates them.

Divide the remainder by \(B_*\). The result is symmetric, with exponent bounds \(\pm(e-1)\) since the maximum and minimum exponents in each variable add under multiplication, \(B_*\) has extrema \(\pm1\), and \(P\) has exponents in \([-1,1]\). If the remainder is zero we are already done. At all six centers \(P\) vanishes by (6) and the plane equations, and \(B_*\) vanishes simply by the generic moment conditions. Thus the quotient satisfies the induction assumptions with \(e-1\). This proves the claim.

For two distinct general constants \(c,c'\) the supports used above are the same, avoiding the finitely many possible coefficient cancellations. Taking the ratio of their two polynomials \(p\) shows that \(((u-c)/(u-c'))^2\) is rational in \(H\). Thus \(u\) is algebraic over \(\mathbb C(H)\). Now any invariant of \(f^q\) has finite orbit under the group generated by \(F_0,F_1,\iota\), since the involutions conjugate \(f\) to \(f^{-1}\) and inversion commutes with them. Its orbit polynomial has coefficients fixed by all three, so it too is algebraic over \(\mathbb C(H)\).

**Relative algebraic closure.** At the exceptional prime \(G_X\) the residue of \(H\) is a projective coordinate on the generic exceptional line by the transversality just proved. The residue field is therefore \(\mathbb C(Z_X)(\overline H)\) with \(\overline H\) transcendental over \(\mathbb C(Z_X)\). The valuation is trivial on \(\mathbb C(H)\), hence on every algebraic subextension inside the function field. Indeed a nonzero algebraic element of positive or negative valuation would give a unique term of least valuation in its minimal polynomial. Residue thus embeds any such extension over \(\mathbb C(\overline H)\) into \(\mathbb C(Z_X)(\overline H)\). The latter is purely transcendental over \(\mathbb C(\overline H)\) by the plane parametrization (8). This leaves only the trivial algebraic extension and proves (16). \(\square\)

### 8.1. Varying the two-step monodromy

There is also an exact result on the full twisted period-two space if short periods are admitted as in the bi-infinite definition. This consequence is independent of the use of ordinary periods \(n\ge6\) in (1).

Allow the \(s_i\) to vary with \(s_1=1\), still with distinct nonzero \(s_i^2\). The same proofs of (4), (13) and (16) hold generically. All the nonvanishing requirements in the divisor construction are open conditions, witnessed at the chosen specialization. For example the plane witnesses \(u_i=w_i x_i\) are obtained by fixing the first three values and solving the two linear equations for the last two. The boundary and cubic arguments use only distinctness and nonzero coefficients. The finite divisor permutation rules then control **all** words without needing a fresh avoidance condition at each step. Over the algebraic closure of the field of the four free parameters the same algebraic arguments apply.

The resulting family with coordinates \((s_2,\ldots,s_5,X)\) maps generically finitely and dominantly to twisted period-two moduli. Indeed diagonalize the generic two-step monodromy, order its eigenvalues, normalize their common scale, choose square roots and use diagonal conjugation to set the first vertex equal to \({\bf1}\). The second vertex then determines \(X\) projectively. Only finite choices remain. Conversely the sequence generically determines monodromy by the frame argument of §6. The space has dimension eight. On this cover the map is over the identity in the four parameters with the fiber map (4). By the product and finite comparison formulas in §7, the first dynamical degree on period-two moduli is **exactly** \(7+4\sqrt3\).

For every positive iterate the rational invariant field there has transcendence degree **five** over \(\mathbb C\). On the cover the four parameters and \(H\) are independent invariants, and (16) over the algebraic closure of the parameter field gives the upper bound. Passing down a finite extension does not change this transcendence degree. The unique monic minimal polynomial over the downstairs field of an upstairs invariant has invariant coefficients, by applying the automorphism and uniqueness. Thus the invariant extension is algebraic. In particular a count of rational invariants alone would not exclude a complete system on this eight-dimensional space. The obstruction in §7 uses commutation and preservation of the bracket.

## 9. Context and verification limits

* The [2015 study, §§3 and 6](https://arxiv.org/pdf/1404.6221) describes generalized discrete integrability and the motivating three-dimensional height experiments. This argument leaves the indicated three-dimensional examples open. The [long-diagonal result](https://arxiv.org/abs/2203.07578) deals with a different incidence pattern.
* The [study of skew pentagram degree growth, §§1, 6–7](https://arxiv.org/pdf/2512.10062) uses restrictions to symmetric polygons to bound degrees and explains the obstruction for abelian translations. Its skew maps are planar, and equal lengths there have a different meaning. Here the selected equal tuple has three entries, and the map and the two half-step reductions are birational. The explicit construction of the two involutions, codimension-one model, degree recurrence and application to these equal jumps are the proposed new result.
* The verifier checks interpolation, two stages of incidence against independent cofactors, exact witnesses for the center computations, sample points on each boundary type, pullbacks on all boundary and exceptional symbols modulo the coordinate character relations, and the matrix identity. For §8 it checks the first integral at sample points, transversality at the indicated center witness and all 52 equality patterns for the cubic factor argument. In the divisor check, a character with exponents \(c_i\) summing to zero has orders \(-\sum_{i\in A}c_i\) on \(R_A\), so the singleton orders determine the rest. None of the six new valuations gives a nonzero order on a character.
* Independently it starts with a line \(X=(1+11t,3+19t,7+5t,13+29t,31+2t)\) over the field of 1,000,003 elements, computes both sides of (3) by clearing denominators, and divides each tuple by its polynomial gcd at every step. The resulting pairs through five half-steps are \((1,4),(7,13),(34,46),(148,172),(583,622),(2230,2290)\). Agreement is a finite cross-check. The all-iterate assertions follow from §§3–6 and the integrability obstruction from §7. The script does not certify the external theorems, the geometric genericity arguments or the absence of earlier literature.
