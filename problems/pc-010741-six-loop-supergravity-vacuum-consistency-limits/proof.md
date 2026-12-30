# What the five-loop vacuum relation can and cannot determine at six loops

**PC-010741 · Partial Result**

## 1. Problem and results

The counterterm equation in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010741/) gives \(6(D-2)-6=8\) for \(D^8R^4\), hence \(D_*=13/3\). In Euclidean loop integrals with ordinary quadratic propagators this means a net denominator degree of 13 in squared momenta. We investigate this candidate dimension. We make no inference of a pole from that equality.

Our physical inputs are the lower-loop critical dimensions in the problem and the **relative** five-loop target in [arXiv:1804.09311, Eqs. (6.9), (7.2) and Sec. VII B](https://arxiv.org/pdf/1804.09311). Write \(C,W\) for the unit-power cube and Wagner (crossed cube) five-loop vacuum residues at \(24/5\). Omitting an overall multiplier, the target is
\[
 48(C/48+W/16)= C+3W.
\]
We study the hard-subdiagram operation suggested there. Its extension to six loops is conjectural. The previously reported [scalar enumeration and direct deletion test, task 4349](https://risinghive.ai/t/4349) motivates distinguishing a graph deletion from an identity of integrated residues. We do not claim the two undotted scalar graphs as a discovery. We include quartic loop-momentum numerators, implement lower-loop integration by parts (IBP), and study the information lost under these operations.

**Theorem 1 (obstruction).** In the undotted class defined in §2, impose the one-loop degree bound. The maps restricting a numerator to its earliest four-loop supports at \(D=5\), taken together *before* summation, are injective on each graph, even without graph symmetry. Each of these restrictions gives an absolutely convergent angular integral. Hence any nonzero sum in this class with a common weak sign on Euclidean hard configurations has a **nonzero summed four-loop residue at 5**, below the required \(11/2\). This includes positive sums with squared real numerators. No IBP change of basis can eliminate that residue. Separately, imposing the two-loop degree bound graph by graph already leaves only zero, even with arbitrary signs.

**Theorem 2 (freedom after reduction).** Restrict to the six cubic graphs and to graph-invariant numerators obeying the one-loop bound. The resulting rational vector space has dimension 24. For *any* rational \(a,b\) there is a numerator assignment with
\[
                 W_5=aC+bW,\qquad W_3=0,
\]
where \(W_5\) sums the five-loop hard residues at \(24/5\) and \(W_3\) sums the premature three-loop hard residues at \(16/3\). The labels refer to hard loops, and both maps are defined precisely below. One may simultaneously prescribe **arbitrary algebraic maximal-cut data in the nine-dimensional image** of this space. Equality follows by explicit finite IBP identities. In fact, if the cuts are left free, one cubic graph alone suffices for every pair \((a,b)\). Section 6 gives a specific numerator on it for \((1,3)\).

The two tests in Theorem 2 do not impose the four-loop test in Theorem 1. In particular the single-graph example is not a proposed physical integrand. Neither theorem asserts independence of numerical periods.

## 2. Class of vacua and hard supports

Use connected vacuum graphs with six independent loops, vertices of valence at least three after suppressing series edges, and one power of each distinct propagator. Exclude bridges and edge momenta equal up to sign. We take parity-even scalar polynomials in Gram entries, with no dimension-specific Gram identities. The graph determines conserved flows \(q_e=v_e\ell\), where \(\ell\) is a column of six vector loop momenta and \(v_e\) is an integral row. Orient edges from smaller to larger vertex. Kruskal's algorithm in lexicographic edge order selects a spanning tree. Give the chords the six independent momenta in their edge order, and complete each by its return path along the tree. This is an integral basis of flows since subtracting the chord flows leaves a flow on a tree, hence zero.

For \(m\) edges put \(r=m-13\). A candidate with its overall coefficient absorbed into \(P\) has massless leading form
\[
                 F_G(P)=\frac{P(\ell_i\cdot\ell_j)}
                 {\prod_{e\in G}q_e^2},\qquad \deg_{\rm Gram}P=r .
\]
Homogeneity forces \(m\ge13\). Euler's equation gives \(m-5\) vertices and the valence bound gives \(m\le15\). Numerators containing cancellable factors are included. Graphs are counted up to isomorphism, and their numerator spaces form a direct sum of **presentations**. We do not quotient by six-loop IBP or identify a contact term across different parent graphs.

A hard support \(S\) is a union of simple cycles, with rank \(h\) equal to the dimension of flows supported there. Disconnected unions are allowed. Equivalently the support has no bridge on its used edges. Take a fundamental cycle basis of this subgraph and embed it in the original chord coordinates by a \(6\times h\) matrix \(B_S\). Define
\[
  d_S(P)=\deg_\lambda P\big((\ell+\lambda B_S p)_i\cdot
                              (\ell+\lambda B_S p)_j\big).
\]
The background vectors and hard vectors are independent formal variables. The hard count is \(hD-2|S|+d_S(P)\). We impose
\[
 d_S(P)\le 2(|S|-4)\quad(h=1).                                      \tag{1}
\]
Thus a box momentum drops out completely and a pentagon momentum has degree at most two. A shorter cycle forces the zero polynomial, so self-loops, parallel edges and triangles may be discarded. The optional stronger two-loop test is
\[
 d_S(P)\le 2(|S|-7)\quad(h=2).                                      \tag{2}
\]
These are bounds on polynomial degree before angular averaging. Only (1) is used in Theorem 2. Bounds of this kind are extra hypotheses on a representation. A violation is not a disproof of supersymmetry or of cancellations in a sum.

For \(h=3,4,5\) set \(b_h=8,10,12\), respectively. In the class enumerated below every rank-\(h\) support has at least \(b_h+r\) edges. For five loops the complement of any edge is such a support. Indeed the kernel of one edge flow has dimension five, and all other edges remain active because no two rows are proportional. Conversely the missing edges for a rank-five support annihilate a common hyperplane so there can be only one. The other two minima are verified by enumeration. These bounds also cover a hard subspace whose active edges carry additional cycles, by comparing to the full rank on that support.

At \(D_h=2b_h/h\) the only possible logarithm from this counting occurs for \(|S|=b_h+r\) and the entire momentum degree \(2r\) in hard vectors. Its numerator is precisely \(P|_S=P(B_Sp)\), with Gram evaluation understood. Define
\[
 W_h(G,P)=\sum_{\substack{S:\ h(S)=h\\|S|=b_h+r}}
 \mathcal R_{h,D_h}\left[\frac{P|_S}{\prod_{e\in S}(q_e|_S)^2}\right]. \tag{3}
\]
Here \(\mathcal R\) takes the coefficient of \(1/\epsilon\) at \(D_h-2\epsilon\), with common positive mass for IR separation. Equivalently we can retain formal symbols for residues subject to the identities proved in §4. Count each edge set once, keep all powers, and strip all soft propagators. In particular we do not multiply by any further graph symmetry factors. With numerator coefficients already assigned, this is an unweighted sum over subintegrals, as in the edge-removal examples of the five-loop paper. It is a specified projection of the vacuum presentation, not a theorem on soft limits of the scattering amplitude.

## 3. Enumeration and obstruction proof

The finite parts of the proof use the accompanying exact program. The algorithms, dimensions and a specification of every input are given here. An edge written as two digits has those endpoints. The full ordered graph lists are printed in the transcript.

Generate triangle-free cubic graphs on ten vertices. When processing vertex \(i\), choose its remaining neighbors among larger labels of unsaturated degree with no common neighbor with \(i\). Among as yet unprocessed vertices with equal current neighborhoods use the first labels, since permuting them fixes all assigned edges. Test isomorphism by all adjacency-preserving bijections, extending one vertex at a time. Generate the smaller graphs by one or two successive edge contractions keeping triangle-free outputs. This is exhaustive. Splitting a vertex of degree at least four into two adjacent vertices, each inheriting at least two old neighbors, preserves simplicity and cannot create a triangle. The sum of valences above three decreases by one. The inverse operation generates every case. The program verifies nonzero, distinct unsigned flows on all representatives.

Enumerate cycles by a walk from their least vertex in one of the two orientations. Starting with the empty set, for each cycle adjoin its union with every previously obtained set. Recompute the actual cycle rank by counting chords. To enforce a degree cap \(d\), substitute \(\ell+B_S p\) into each monomial and set to zero every coefficient containing more than \(d\) occurrences of hard-vector indices. For the four-loop restriction alone substitute just \(B_S p\) and require every coefficient zero. Gram entries are independent for the symbolic degree test. At four loops and integer dimension five the positive definite Gram cone has interior, so a nonzero restriction is also a nonzero function there. For automorphisms use the signed images of the chords as the substitution rows, and require the polynomial to be unchanged. A generating set suffices, obtained by closing the permutations already selected under products. All ranks are by rational elimination.

In the table \(U\) is the space under (1), \(V\) its invariant part, \(s\) counts the minimal four-loop supports, and \(K\) is the simultaneous kernel of the corresponding restrictions on the *whole* polynomial space. The ambient dimensions are \(231,21,1\) at \(m=15,14,13\).

| ID | \(m\) | Aut order | dim \(U\) | dim \(V\) | \(s\) | dim \(K\) | dim \(U\cap K\) | dim with (1),(2) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|0|15|48|6|2|11|2|0|0|
|1|15|20|0|0|10|2|0|0|
|2|15|4|9|5|10|1|0|0|
|3|15|20|1|1|10|2|0|0|
|4|15|8|31|11|10|1|0|0|
|5|15|120|159|5|10|0|0|0|
|6|14|16|3|2|8|0|0|0|
|7|14|2|1|1|8|0|0|0|
|8|14|8|3|1|8|0|0|0|
|9|13|16|1|1|6|0|0|0|
|10|13|12|1|1|6|0|0|0|

### Convergence and sign

For a four-loop restriction at \(D=5\), the proper hard subsets of ranks one through three all have strictly negative hard count.

* Rank one follows from (1).
* Rank two has \(|S|-d_S/2\ge6\). For \(|S|\ge6+r\) the total degree suffices. The remaining cases have six or seven edges, as checked by enumeration. The code checks that six edges have two independent boxes, and seven have a box and an independent cycle of length at most five. In the former case there is no dependence on either direction. In the latter the box direction drops out and the remaining degree is at most two. These facts also follow by listing the three path lengths of a theta graph with pairwise sums at least four.
* Rank three has \(|S|-d_S/2\ge8\) by the support minimum.

Restriction cannot increase these degrees. For an explicit convergence argument, take the annulus of unit to twice unit norm in the four independent Euclidean loop vectors. The singular sets occur where some edge forms vanish. Partition by increasing dyadic size of these forms, choosing independent forms greedily from smallest to largest as coordinates. Any prefix \(T\) of small forms of linear rank \(j\) costs \(5j\) powers of volume per common dyadic shrink and gains \(2|T|\) inverse powers. Its complementary flow space (all forms of \(T\) zero) has rank \(h=4-j\), with active support \(S\) disjoint from \(T\). In the adapted coordinates each numerator monomial contains at least \(2r-d_S\) powers of the small coordinates. This follows by bounding the degree along the complementary space. Thus the dyadic decay exponent is at least
\[
  5j-2|T|+2r-d_S\ \ge\ 2|S|-5h-d_S>0
\]
for nonempty shrinking prefixes. Rank four cannot shrink without leaving the annulus. There are only finitely many orders and bases, and the geometric sums over successive scale differences converge. The same argument applies to absolute values. The common mass can consequently be removed from the angular coefficient.

If the signed coefficients are absorbed into the numerators and all restrictions have a common weak sign for Euclidean vectors, a nonzero restriction contributes strictly with that sign. It is nonzero on an open set away from propagator zeros. The positive radial logarithm multiplies its angular integral by a positive factor. By the zero \(U\cap K\) column, some restriction is nonzero for any nontrivial presentation. This proves Theorem 1. In particular even allowing arbitrary positive weights for the two scalar graphs fails the four-loop test. This argument concerns actual integrals and does not depend on completeness of a symbolic reduction.

## 4. Residue calculus and regulator

We use ordinary dimensionally regularized Euclidean scalar integration defined by Schwinger parameters and continuation of Gaussian contractions. The measure per loop is \(d^D\ell/(2\pi)^D\). This definition fixes the overall convention for actual vacuum residues. It does not fix the amplitude prefactor. Write \(Q_e=q_e^2\), use \(Q_e+\mu^2\) in denominators with \(\mu>0\), and keep numerator polynomials massless. For an \(h\)-loop integral with positive integer powers \(a_e\), let
\[
 M(x)=\sum_e x_e v_e^t v_e,\quad A=\sum a_e,\quad
 \mathcal B_D(P,M)=\text{Gaussian Wick average of }P
 \text{ with covariance }\tfrac12 M^{-1}\otimes I_D.
\]
Every closed vector-index trace is evaluated as \(D\). Introducing parameters by the Gamma integral, scaling them by their sum and integrating that sum gives
\[
 \frac{(4\pi)^{-hD/2}\Gamma(A-r-hD/2)}
      {(\mu^2)^{A-r-hD/2}\prod_e\Gamma(a_e)}
 \int_{\sum x=1,\ x\ge0}
 \frac{\mathcal B_D(P,M(x))\prod_e x_e^{a_e-1}}
      {\det(M(x))^{D/2}}\,d^{m-1}x.                                 \tag{4}
\]
Here \(r\) always denotes the Gram degree of the particular numerator in the formula. The simplex measure eliminates the last coordinate. Standard Gamma and Gaussian identities and ordinary finite-dimensional linear algebra are the mathematical inputs. We explain below why the continuations and formal residue operations used here work.

In an ordered parameter sector use successive ratios \(t_i=x_i/x_{i+1}\le1\) after sorting small to large, scaling the largest to one before restoring the common scale. For a prefix \(T\) the leading exponent of \(t_{|T|}\) in \(\det M\) is the nullity \(h_T\) of all rows outside \(T\) in loop space. Indeed the determinant is a sum of squared minors times products of parameters. Choosing largest independent rows first minimizes all prefix counts at once. After factoring these powers the determinant is positive, bounded away from zero on the closed cube. The Jacobian with the parameter powers gives exponent \(\sum_{e\in T}a_e-1\) for that ratio up to smooth positive factors. Entries of \(M^{-1}\) are rational with integer shifts in those exponents. For any given prefix the inverse has at worst a simple pole in the ratio, with singular part supported on the nullspace of the outside rows. This follows by block inversion with the remaining ratios in the interior, since the small rows span the missing directions. The rational expressions after factoring the determinant show that the resulting order bounds hold simultaneously for all ratios. In a Wick product the negative shift is at most \(\lfloor d_S/2\rfloor\) for the active support \(S\subseteq T\) of that nullspace, since each singular covariance uses two hard indices.

This gives two useful conclusions.

1. For (1) at six loops the proper-sector exponents **plus one** are positive at \(13/3\). For rank one the bound is \(4-13/6\). For ranks two to five use \(6,8,10,12\) respectively minus \(13h_T/6\) by §3 and the support minima. Prefixes of nullity zero cost at least one. The program certifies even the weaker bound \(4/6\) using total numerator degree except for boxes and the six-edge two-loop case. Thus a candidate has at most a simple overall pole, with exact coefficient
\[
  \boxed{\displaystyle
  \mathcal R_{6,13/3}(F_G(P))=
     \frac{1}{6(4\pi)^{13}}\int_{\sum x=1}
     \frac{\mathcal B_{13/3}(P,M(x))}{\det M(x)^{13/6}}\,d^{m-1}x .}     \tag{5}
\]
The simplex has nonnegative coordinates. There is no assertion that the continued Wick average is positive for general numerators. A prefix with full nullity would have to contain all nonzero rows and thus is not proper. The same sector argument gives a regular angular factor for the four-loop restrictions of §3 and identifies its value with the Euclidean logarithmic coefficient there.

2. At \((h,D_0)=(5,24/5),(3,16/3)\), **even auxiliary reductions allowing worse proper power counting** have no proper dimensional pole. Taylor subtraction at a ratio endpoint continues each term by integrating monomials \(t^{z-1}\) as \(1/z\), leaving a remainder integrable to any desired finite order. Possible proper pole locations require \(h_T D_0/2\) integral for some \(0<h_T<h\). There is no such integer. Nullity zero gives no negative shift and positive powers plus one. This works for the intermediate integral families as long as their rows span loop space, which the charts below ensure. Thus the pole of a log-homogeneous term is at most simple, and terms lowered in overall momentum degree by two or more without increasing the UV count elsewhere have no pole at this dimension. In particular mass-squared corrections to homogeneous cancellations have no residue. An isolated self-loop factors off a one-loop tadpole after expanding the polynomial. Gaussian moments on the two factors cannot have poles here since each uses fewer than \(h\) loops. Such terms have zero residue.

For the IBP identities one can start with the Gaussian parameter prescription with independent auxiliary denominator powers assuring convergence. Gaussian differentiation of \(\ell_j^\nu\) times the integrand, summed over \(\nu\), gives a total derivative of zero integral. The equality also follows directly by Wick pairing the derivative with Gaussian factors, using \(M M^{-1}=I\), so it continues in \(D\). Continue the powers back to the desired values using the same sector expansion. Taking the residue, factors of \(D\) can be set equal to \(D_0\) because the poles are simple. With \([P;a]\) denoting a residue, the resulting relation is
\[
 0= D_0\delta_{ij}[P;a]+[(\ell_j\cdot\partial_{\ell_i})P;a]
     -2\sum_e a_e v_{ei}[(q_e\cdot\ell_j)P;a+\mathbf e_e].             \tag{6}
\]
Each use of \(Q_e=(Q_e+\mu^2)-\mu^2\) drops the lower-degree mass term by point 2. Changes of integral flow basis with determinant \(\pm1\) have unit Jacobian. This proves the analytic validity of the particular formal relations used at three and five loops. We make no use of an analogous unrestricted IBP argument at four loops in five dimensions, where the integrality test would fail.

## 5. Finite reduction and simultaneous ranks

All computations are over the rationals. The ranks below refer to the precise finite relations generated, without assuming they generate all relations between integrals. Row reduction can prove equality in the larger physical quotient because every generated row is valid there. Failure of an equality in the finite quotient alone would not prove inequality of actual numbers.

### Five-loop map

For each of the \(m\) choices of a missing edge, set its momentum to zero. Suppress degree-two endpoints, adding powers along the resulting paths. Route the resulting core on five chords. Substitute its signed edge flows into the original six chord positions. The program verifies the simultaneous substitution on *every* original edge. On any residual pair of equal unsigned momenta combine powers by contracting one edge and moving its powers to the other. This is an identity of the integrands since the remaining edge momenta parametrize the same flow lattice. An edge cancellation at fixed loop rank is a contraction, distinct from the original deletion.

Represent an integral by a multigraph core, a sorted list of extra denominator powers (dots), and a sorted monomial of scalar products. For each core use a spanning tree in stored edge order. Extend its distinct line squares to coordinates in the 15-dimensional Gram space by adjoining the nonpivot Gram entries after elimination. Independence and the inverse identities are checked in the program. Use these coordinates to expand numerator factors. Cancel squares, recursing to smaller cores as necessary. Identify isomorphic graphs allowing all permutations of parallel edges. Reduce the dot list to its least image and transform the numerator by the same signed flow map. The remaining stabilizer acts by linear identities. Contracted flow changes and their integral inverses are checked directly. These operations are implemented in `find`, `pinchmap`, `deleted`, `canon` and `reduce`.

For specificity, the following finite recipe suffices to reproduce the reduction. The supplied code fixes tie breaking in the choice of graphs and Gram coordinates.

* Register all deletion cores in graph and edge order, then reduce the 30 columns in table order. On a core of \(m'\) distinct lines with \(n\) dots use every monomial of degree \(m'+n-12\) in the added Gram coordinates, omitting negative degrees. Take one representative per dot orbit.
* For \(10\le m'\le12\) take stabilizer relations through two dots and the 25 equations (6) per seed through one dot. Include newly reached cores in that range. Then for \(9\le m'\le10\) take stabilizers through three dots and (6) through two. At each stage process the shortest available cores first, breaking ties by decreasing automorphism order and then registration order. Process higher dot counts first within a core.
* Finally take three-dot stabilizers and two-dot derivatives on these two 11-line cores, in the stated order.

~~~text
01 02 03 12 14 25 26 34 35 46 56
01 02 03 04 12 15 26 35 36 45 46
~~~

Use the largest line count, then largest number of dots, then least stored key as pivot priority. Clearing denominators, replacing a row by its primitive integer multiple, and swapping for a shorter pivot row preserve the row span. The last stage first substitutes the existing triangular identities into new rows. There are **11,094 pivots**. The two undotted 12-line cores identified by adjacency with the three-dimensional cube and the 8-cycle with opposite chords remain distinct formal symbols. Their automorphism orders are 48 and 16. These checks fix the ordering of \(C,W\) independently of their registration indices.

### Three-loop map

Rank-three minimal supports have \(8+r\) edges. On three independent loop vectors use the six squared differences of four points \(0,p_1,p_2,p_3\). For each support the verifier finds an integral unimodular substitution carrying every unsigned line to one of those six differences. It tries ordered triples of difference rows with signs, taking the first sign positive by global reversal. Use
\[
 2p_i\cdot p_j=p_i^2+p_j^2-(p_i-p_j)^2
\]
to reduce the entire restricted polynomial. Exponents may be zero or negative. Canonicalize by permutations of the four points, with translation to put the first at zero. Apply the nine (6) relations to each resulting exponent vector with unit numerator, interpreting a negative power as a numerator and using the product rule. Equivalently, a factor \((Q+\mu^2)^{-a}\) contributes the same derivative coefficient \(-2a\) for integral \(a\) of either sign. There are 12 seed labels and 54 labels including their derivatives. The verifier checks that the positive-power rows of each label span three directions, as needed in §4. The raw summed columns have rank 7 and the reduced columns have rank 1.

### Cut data and linear certificates

For each cubic graph take its polynomial modulo the homogeneous ideal generated by its fifteen \(q_e^2\). In Gram degree two this is ordinary linear reduction modulo all \(q_e^2(\ell_i\cdot\ell_j)\). Call the direct sum of these remainders \(T\). These are algebraic data on the simultaneous propagator equations, with no sewing conditions, integration contours or six-loop IBP. The six ranks in graph order are \(0,0,3,1,3,2\). In particular a zero \(T\) leaves room for contact terms.

Write \(J=(W_5,W_3)\) in the finite reduction. The tabulated ranks are obtained by concatenating the indicated coefficient columns before elimination.

| Domain | Dimension | \(W_5\) | \(W_3\) | \(J\) | \(T\) | \((J,T)\) |
|---|---:|---:|---:|---:|---:|---:|
| All cubic invariant columns |24|8|1|9|9|18|
| Graph 4 only |11|8|1|9|3|10|

For graph 4 the program solves the column systems for \((C,0)\) and \((W,0)\) separately, and substitutes both solutions back. This proves existence for every pair. On the full cubic domain
\[
 \dim T(\ker J)=\operatorname{rank}(J,T)-\operatorname{rank}J=9.
\]
Therefore the image of \(T\) on the kernel is its whole image. Add a kernel element to a particular solution to prescribe the cut. The program also constructs lifts with zero cuts. The solution set for the normalized target in this finite system has affine dimension \(24-9=15\), or 6 after fixing a reachable cut. No physical uniqueness or lower bound on the number of independent six-loop periods follows. This proves Theorem 2.

As a comparison the two scalar columns and the two target symbols together have rank four in this finite system. Counting only literal cube and crossed-cube deletions would also miss the numerator contributions in the constructive calculation.

## 6. One explicit six-loop numerator

Use graph 4, denoted \(H\), with the following sorted edges and independent chord momenta respectively.

~~~text
01 02 03 14 15 24 26 37 38 47 58 59 68 69 79
24 47 58 68 69 79
~~~

Number the chord momenta \(\ell_0,\ldots,\ell_5\) in that order. Introduce
\[
 (x_0,x_1,x_2,x_3)=(\ell_1,\ell_2+\ell_3,\ell_4-\ell_2,\ell_5).
\]
Take \(z\) to be the ten products \(x_i\cdot x_j\), \(i\le j\), in lexicographic index order. Set
\[
 P_H=\frac{25}{4015113780033304}\sum_{0\le a\le b<10} A_{ab} z_a z_b .
\]
The upper triangular entries are listed by rows, **without** any extra off-diagonal multiplier.

~~~text
0 0 0 0 -9709449314936454 -25866238302165367 -17089034512958487 -25866238302165367 -25866238302165367 -9709449314936454
9709449314936454 28788265880910480 25106392114256376 0 -2806192572197344 -17682059160507844 -8534412723139801 -31594458453107824 -18825873982323551
28788265880910480 28788265880910480 5728220150942457 11456440301884914 -17331825579025566 0 -46120091459936046 -23060045729968023
9709449314936454 25699416761805733 48926284032133390 10808516381025662 43198063881190933 20138018151222910 0
0 0 0 15837689545455787 37403599241854031 11856460381461790
-3629945032541784 -10066082637280912 24415489025828006 67547308418624494 20071773662828465
3273311710197326 -15794302788223369 7265742941744654 0
12207744512914003 24415489025828006 -1494136033569779
13701880546483782 0
0
~~~

The verifier substitutes these vectors, obtaining 98 nonzero six-vector Gram monomials. It checks (1), automorphism invariance, nonzero remainder modulo the line squares, zero reduced three-loop column and the reduced five-loop column \(C+3W\). The latter calculation deletes edges directly from \(P_H\), independent of the computation finding the abstract preimages. There is no additional division by \(|\mathrm{Aut}(H)|\). The large rational numbers result from choosing one solution of a linear system. They have no claimed special physical significance.

## 7. Reproduction and scope

Run the following command in the directory containing the verifier.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The verifier constructs graphs, polynomials, restrictions, changes of variables and identities internally using only integers and rational numbers. It accepts no input tables of reduced integrals. Its proof obligations include the vanishing kernels, the rank table, construction and substitution of lifts, and independent evaluation of the displayed witness. Nine deliberately corrupted tests must be rejected. For example, the last two use a wrong dimension in a diagonal derivative and add a second locally admissible numerator to the witness. The analytic arguments for continuation, sign, and power counting are given here and require mathematical review. The program does not verify any external amplitude computation.

The conclusions for the card are limited but distinct. The ratio observed at five loops is achievable in a numerator ansatz even alongside cancellation of the earliest three-loop residue. It cannot fix the algebraic maximal cuts, even if one imposes both tests exactly. On the other hand, common-sign presentations in this class cannot pass the four-loop test. A signed cancellation of the premature four-loop residue, the remaining lower-loop checks and their normalization, and the possibility of additional vacuum sectors all need to be studied. In particular the construction does not prove representation independence of (3), the existence of a basis obeying the proposed pattern, or its applicability to the six-loop amplitude.

The physical six-loop integrand or an equivalent dynamical determination of its coefficients is absent. No argument here excludes earlier counterterms, determines whether the physical linear combination of (5) vanishes, or fixes any later critical dimension. The exact \(D_c(6)\) and the physical leading pole coefficient remain open.
