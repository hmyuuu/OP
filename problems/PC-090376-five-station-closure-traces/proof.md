# Persistent ambiguity of five-station quadrilateral traces

## Result

For [PC-90376](https://github.com/OpenRSI-Foundation/physics-commons/issues/3376) I obtain

```math
1\thinspace 504 \le M_5 \le 403\thinspace 456.
```

The lower bound holds on a nonempty open set with every measured trace nonzero. The upper bound holds on a dense set of physical inputs and counts all their competitors, including competitors outside that set. The exact maximum remains open.

I use the problem and the [pinned note of Zhang and Cui](https://github.com/DelicateNorman/five-station-closures/blob/113230e9648b4289ebd344586d607fa594fda785/proof.md), especially its determinant reduction and descent in §§2–3. Their bounds are 256 and 810,496. The two changes here are a certified nonzero target with two physical determinant choices, and an intersection count that keeps all six column ratios of each unfixed row until the equations have been distributed.

Throughout, write $\tau(A)=\mathrm{tr}(A)/2$. The measured numbers are
$T_{ijkl}=\tau(V_{ij}V_{kj}^{-1}V_{kl}V_{il}^{-1})$ for distinct indices. Equivalence means $W_{ij}=\varepsilon G_i V_{ij}G_j^\dagger$ with a common sign. All labels are retained.

## 1. A shared physical target

Set $V_{0i}=V_{i0}=I$ for $i>0$. Prescribe the determinant on each of the other six upper edges to be the **same** $d\in\lbrace1,-1\rbrace$, and impose $V_{ji}=V_{ij}^\dagger$. All loop determinants are 1. Indeed a loop through 0 has two non-star edges in opposite exponent positions, and the others have two numerator and two denominator factors of determinant $d$.

Swapping the two columns of a square inverts its product. Swapping the two rows gives an inverse up to cyclic order. For determinant 1 both operations preserve the trace. Exchanging the row and column pairs conjugates the trace by reciprocity and cyclicity. Thus we can use the 15 complex coordinates with

```math
i<k,\qquad j<l,\qquad i<j,
```

where $i,k$ are the row pair and $j,l$ the column pair. There are 30 real coordinates, with the other ordered values fixed by these rules.

On **both** determinant choices take the same target

```math
t_{ijkl}=\frac{95000+\mathbf 1_{\,i+k\equiv j+l\pmod 5}}{100000}. \tag{1}
```

The 20 maps $v\mapsto av+b$ over $\mathbb F_5$, $a\ne0$, preserve (1). Conjugation of the quaternion coefficients defined below also preserves (1). We use these symmetries to generate candidates for the *same* labeled observations.

### Existence and regularity of 71 representatives

Use complex quaternion coordinates

```math
Q(a,b,c,e)=
 \begin{pmatrix}a+ib&c+ie\\-c+ie&a-ib\end{pmatrix}.
```

The determinant is $q\cdot q=a^2+b^2+c^2+e^2$ for the **bilinear** dot product. The adjugate is $q^\ast=(a,-b,-c,-e)$ and dagger is $\overline{q^\ast}$. Quaternion multiplication gives matrix multiplication and the scalar component is $\tau$. Coefficient conjugation commutes with multiplication, adjugation and dagger.

Take 48 real variables for the six upper quaternions. Let $F$ consist of the real and imaginary parts of the six equations $q\cdot q-d=0$ and the 15 equations $T_{ijkl}-t_{ijkl}=0$. In defining this polynomial on the ambient space use $d q^\ast$ in every non-star inverse position. This equals the inverse on the determinant equations. Reversal uses dagger even off that locus. Thus $F$ has 42 real components of degree at most four.

The standalone checker embeds 71 short starting vectors. The first 29 use $d=1$ and the other 42 use $d=-1$. Numerical search supplied guesses only. For reproducibility, I searched with unit complex quaternions, using damped least squares in the six real left tangent directions on each upper edge. Multiplication by $i$ on upper non-star edges, with dagger on the reverse, converts the unit parametrization to $d=-1$. A small change from constant $19/20$ to (1) helped isolate additional regular branches. No assumption about success rates or exhaustion enters the count.

For each starting vector the checker computes a rational center $x$, chooses 42 variable coordinates $C$ and computes a rational $42\times42$ matrix $R$. Freeze the six other coordinates at the center. With $J_C$ the selected derivative, the exact inequalities checked are

```math
\begin{aligned}
 \|x\|_\infty&\le9,& \|F(x)\|_\infty&\le10^{-40},\\
 \|R\|_\infty&\le10^{10},&
 \|I-RJ_C(x)\|_\infty&\le10^{-20}.
 \end{aligned} \tag{2}
```

Matrix norms are maximum absolute row sums. With $M=10^{64}$, the program uses integer numerators for $x,R,F,J$ with denominators $M,M,M^4,M^3$, respectively. The rounded elimination and four refinement steps merely propose the center and inverse. The checks in (2) use the resulting integers directly.

Here is the analytic guarantee for (2). On the coordinate box of radius 10 the derivative is Lipschitz with constant $10^6$ in these norms. A specified real component of a product of $m$ quaternions has at most $8^{m-1}$ signed real monomials counted with multiplicity. For each choice of the first $m-1$ quaternion basis indices and real or imaginary factors, the last one is determined. The fixed identities can be treated as constant factors. For $m=4$ the absolute sum of second derivatives per output is at most $8^3\cdot4\cdot3\cdot10^2=614400$. The determinant equations satisfy the same bound.

On the closed cube of radius $\rho=10^{-23}$ around $x_C$, the map $u\mapsto u-RF(u)$ with the other coordinates frozen has derivative norm at most

```math
10^{-20}+10^{10}10^6\rho<1/2.
```

Its displacement at the center is at most $10^{-30}<\rho/2$. It maps the cube into itself and contracts. At its fixed point $RJ_C$ is invertible, hence $R$ is invertible and $F=0$. The selected derivative there is invertible as well. The implicit function theorem therefore gives a local real section for arbitrary nearby values of the 15 complex coordinates with the six determinants held fixed.

### Separating the images by continuous invariants

For a root $h$ and distinct $h,i,j$ form

```math
U^h_{ij}=V_{ih}^{-1}V_{ij}V_{hj}^{-1}.
```

Its determinant is $d$ for **every** root. This follows from the prescribed determinants, also when $i$ or $j$ is 0 since $d^{-1}=d$. Under equivalence the transformation is

```math
U^h_{ij}\longmapsto
 \varepsilon (G_h^\dagger)^{-1} U^h_{ij}G_h^{-1}.
```

It scales determinants by $|\det G_h|^{-2}>0$. This distinguishes the two signs. Within a sign the scale must be 1, so polarization of the determinant gives invariants

```math
P^h_{ij,kl}=U^h_{ij}\cdot U^h_{kl}
 =\tfrac12\big(\det(U^h_{ij}+U^h_{kl})-\det U^h_{ij}-\det U^h_{kl}\big).
```

These are diagnostics for inequivalence, never additional measurements. The checker uses all roots and unordered pairs of directed chords with $i\ne k$ and $j\ne l$. The real and imaginary parts form a signature. The affine permutations of the five labels permute the indices of this signature, and coefficient conjugation conjugates its entries.

Use the same linear extensions of inverses as for $F$ to evaluate the signatures at the rational centers. A component is a scalar component of a product of six factors, since $u\cdot v=\tau(u v^\ast)$. Its Lipschitz constant on the box is at most $8^5\cdot6\cdot10^5<2\cdot10^{10}$. The error per real component at the certified root is therefore below $2\cdot10^{-13}$. All signature comparisons are integer comparisons with denominator $M^6$.

The checker keeps an image only if against **each** previously kept image of the same determinant sign, some real component differs by more than $10^{-10}$ at the centers. The error allowance proves strict separation at the roots. The count is

| Determinant $d$ | Certified representatives | Separated images |
|---:|---:|---:|
| $+1$ | 29 | 592 |
| $-1$ | 42 | 912 |
| Total | 71 | 1,504 |

This argument requires neither trivial permutation stabilizers nor a complete set of orbit invariants. Discarded images contribute nothing to the bound.

### Why the count persists in the original input space

The permitted symmetries act invertibly on the real space of normalized trace lists, by permuting coordinates and possibly conjugating them. For a symmetry $g$, a section $s$ produces the section $y\mapsto g\thinspace s(g^{-1}y)$ through the transformed center because (1) is fixed. Each transformed array still has $\det U^h_{ij}=d$ for every root, and all loop determinants remain 1. Thus the separation argument applies without requiring the permuted array to keep the original star. Intersect the finitely many section neighborhoods and shrink once more to keep all strict separations by continuity. This also avoids any need for a compactness assertion about the gain group.

Choose one of the exact certified roots with $d=1$. For any physical input sufficiently close to it, divide every upper edge by a local square root of its determinant near 1 and every reversed edge by the conjugate factor. Its normalized trace list lies in the common neighborhood. Apply every section to that same list and then restore to each array the input's removed edge factors. A fixed edgewise multiplication scales each ordered trace by the same prescribed scalar across all candidates and commutes with the gains and sign. It preserves inequivalence in both directions. This supplies a nonempty Euclidean open set of the original unrestricted physical arrays. All traces stay nonzero by (1) and continuity. This proves the lower bound.

## 2. Reduction for a generic upper bound

Temporarily use independent complex matrices in all 20 directed positions, with action $X_{ij}\mapsto A_i X_{ij}B_j^{-1}$. A square uses two rows and two columns of this bipartite graph. They must be disjoint as station sets since diagonal edges are absent.

For nonzero traces the ratio of the trace of a loop matrix to that of its inverse gives its determinant. The inverse uses the other column order. Consequently a competitor has edge determinant ratios $d_{ij}$ satisfying

```math
d_{ij}/d_{kj}=d_{il}/d_{kl}.
```

The row ratios are consistent on triples by using one column outside the three rows. They therefore have the form $a_i/a_k$, so $d_{ij}=a_i/b_j$. This is realized by determinants of row and column changes. Align every competitor to the original determinants this way, then divide all arrays by the **same** edgewise square roots of the original determinants. These operations preserve comparisons of complex orbits and reduce the count to $SL_2$ labels. For two such arrays the changes can be taken in $SL_2$, since connectivity makes every row and column determinant of a relating change equal, and a common scalar removes it.

In this independent model there are 30 complex coordinates, indexed by an unordered row pair and an unordered disjoint column pair. The map is dominant. Indeed the $d=1$ section above supplies an open subset of the real form in which swapping row and column pairs conjugates the output. This form is Zariski dense, since each pair of exchanged coordinates can be written $(u+iv,u-iv)$ with real $u,v$, an invertible complex linear change after complexification.

### Fix two rows completely

Set the four row-0 entries, $X_{12},X_{10}$ and one edge in each remaining row to $I$. These nine edges are a spanning tree, so the normalization follows by successive row and column changes with only simultaneous conjugation left. Write $A=X_{13}$ and $B=X_{14}$. The three traces on rows 0 and 1 determine

```math
\mathrm{tr} A,\qquad \mathrm{tr} B,\qquad
 \mathrm{tr}(A^{-1}B).
```

Generically they determine a unique pair up to conjugation. Choose one of the two distinct eigenvalues $\lambda$ of $A$ first and take $A=\mathrm{diag}(\lambda,\lambda^{-1})$. The last two traces determine both diagonal entries $a,c$ of $B$ by a nonsingular linear system. The off-diagonal product $ac-1$ is generically nonzero. A diagonal conjugation gives

```math
B=\begin{pmatrix}a&1\\ac-1&c\end{pmatrix}.
```

The centralizer of these two matrices consists only of scalars. The other eigenvalue order gives the same orbit. The exclusions are proper algebraic conditions on the triple of traces, as is also seen by taking $\lambda,a,c$ free with $\lambda\ne0,\pm1$ and $ac\ne1$.

For clarity about generic fibers, let $\lambda,a,c$ vary in this chart together with the nine free $SL_2$ labels in the last three rows. This is a smooth irreducible 30-dimensional variety mapping dominantly to the 30 traces, because the chart covers all orbits satisfying the triple conditions. Over $\mathbb C$ a dominant map of equal-dimensional smooth varieties has full rank on a nonempty Zariski open set. For instance Sard's theorem rules out rank deficiency everywhere since a dense constructible image contains an open set. The critical locus has dimension at most 29, so its image closure can be excluded. Thus **every** chart point over a generic target is regular. The first three outputs depend only on the first three variables, so the remaining 27 equations in the nine free matrices have nonsingular derivative with those first variables fixed. Fix one eigenvalue order for the given target. Each orbit contributes one isolated simple point in these remaining variables.

## 3. Counting with all six ratios of each row

For $r\in\lbrace2,3,4\rbrace$ let $C_r=\lbrace0,1,2,3,4\rbrace\setminus\lbracer\rbrace$. Keep all six ratios

```math
Y^r_{jl}=X_{rj}^{-1}X_{rl},\qquad j<l,\quad j,l\in C_r .
```

Reverse indices mean adjugation. The ratios on any spanning tree of the four column labels are three free $SL_2$ matrices. Every ratio is a product along the unique tree path and conversely the tree ratios reconstruct the row since one matrix was fixed to $I$.

Put each ratio in $\mathbb P^4$ as its four entries with a final coordinate 1. Let $Z_r$ be the projective closure of the row in the product of these six spaces. Its dimension is nine. The given affine image is closed in the common affine chart by the determinant and path equations, and is smooth and isomorphic to $SL_2^3$. Its complement in $Z_r$ has dimension at most eight.

By cyclicity the trace on rows $r,s$ and columns $j,l$ is

```math
\tau\big((Y^r_{jl})^{-1}Y^s_{jl}\big).
```

Each row $r$ gets six single-ratio hyperplanes from interactions with the two fixed rows. For each $b=0,1$ there is one for every column pair outside $\lbraceb,r\rbrace$. The remaining nine equations are each bilinear in the homogeneous coordinates of the same column pair on two unfixed rows, using adjugation for the inverse and the two homogenizing coordinates for the target term.

### Distribute the nine bilinear equations

On $Z_2\times Z_3\times Z_4$, keep the indicated degrees but first use generic single-ratio hyperplanes and replace each bilinear equation by the product of two independent generic hyperplanes, one on each of its two factors. A zero chooses a vanishing factor from every product. Assign that cut to the row of the chosen factor.

Only assignments giving **three** new cuts to each row can contribute. Otherwise one row gets more than nine cuts in all. The following facts justify using this factored system as an upper bound even if the original equations have components at infinity.

* For a fixed assignment, each row's prescribed hyperplane conditions are independent in their respective coefficient spaces at every point, since a projective coordinate vector is nonzero. Incidence dimension therefore excludes more than nine cuts on a row and excludes boundary points for nine cuts. On the smooth affine row, the incidence of nine cuts is smooth by the same parameter derivatives. Generic fibers are empty or finite and transverse by generic smoothness, or by Sard and constructibility. All these conclusions hold simultaneously for the finitely many assignments.
* No bilinear product can have both factors zero at such a solution. This would add a tenth cut on one row. Thus the factored system has only simple points, all affine, and the choices partition its points.
* In the full parameter space of hyperplanes and bilinear forms of the indicated degrees, systems with a boundary zero or a nontransverse zero form a closed exceptional set. Indeed use projective projection of the boundary incidence and the closure of the deficient-rank incidence on the smooth affine part. Any added limit there lies on the boundary or is still deficient. The good set is nonempty by the factored system. It is connected as a complex Zariski open in an affine space. Its point count is locally constant by compactness and the implicit function theorem, hence constant. Each isolated simple affine point of any specialized system persists under a sufficiently small perturbation to the good set. This proves the asserted upper bound.

### A separate spanning tree for each row of each assignment

For a row with nine cuts, let $L$ be the multiset of their column pairs, including the six fixed cuts. For a tree $H$ on its four columns define

```math
c_H(L)=\left[\prod_{e\in H} z_e^3\right]
 \prod_{\{j,l\}\in L}\left(\sum_{e\in\mathrm{path}_H(j,l)}z_e\right),
 \qquad c(L)=\min_H c_H(L).
```

The number of simple affine points for that row is at most $2^3 c(L)$. In the three tree matrices every cut is at most linear separately along its path, including reversed edges since adjugation is linear. In three copies of $\mathbb P^4$ the three equations $\det X=w^2$ each supply $2z_e$. The remaining factors supply the displayed path sums. Taking the coefficient of $\prod z_e^4$ gives the stated bound by multihomogeneous Bézout. Equivalently, split each equation of these degrees into general linear factors. Exactly four factors per block must vanish, giving precisely this coefficient and simple points. The perturbation argument just given applies in the product of projective spaces. The selected row points are simple in these coordinates since the tree parametrization is an affine isomorphism and the determinant equations are smooth there.

The minimum is legitimate **after** distributing the cuts. Each assignment is then three independent row problems. The different trees only provide bounds on their affine counts.

The verifier enumerates $2^9$ assignments and all 16 trees on each four-label set. There are 56 balanced assignments. Independently, around a directed triangle of rows the number assigned in the forward direction must be the same $k$ on each side, giving $\sum_{k=0}^3\binom3k^3=56$. The resulting coefficients are

| Sorted triple of row minima | Assignments | Weighted contribution |
|---|---:|---:|
| $(2,2,2)$ | 4 | 32 |
| $(2,2,3)$ | 36 | 432 |
| $(2,3,3)$ | 12 | 216 |
| $(3,3,3)$ | 4 | 108 |

Thus the generic complex orbit bound is

```math
2^9(32+432+216+108)=403\,456. \tag{3}
```

## 4. Descent and the open-set quantifier

All competitors over the generic normalized target have scalar complex stabilizer, since in the tree gauge a stabilizer must commute with $A,B$. This property is unchanged by multiplying each edge by a fixed nonzero scalar or changing gauge.

Suppose physical $V,W$ are in the same complex orbit, with $W_{ij}=A_iV_{ij}B_j^{-1}$. Taking the dagger of the reversed equation gives the same transformation using $B_i^{-\dagger},A_j^{-\dagger}$. The scalar stabilizer implies $B_i^{-\dagger}=z A_i$ and $A_i^{-\dagger}=z B_i$ for one common scalar $z$. Substitution gives $z=\bar z$. Thus $W_{ij}=z A_iV_{ij}A_j^\dagger$, which is the stated physical equivalence after absorbing $\sqrt{|z|}$ and keeping the common sign. So no counted complex orbit splits into several physical classes.

The excluded conditions can all be avoided on a dense set of physical inputs. For independent labels, the cover by $20$ nonzero scalars and $20$ determinant-one matrices mapping edgewise by $(s,X)\mapsto sX$ is finite and surjective since $s^2=\det(sX)$. By dominance the bad normalized targets pull back to a proper closed subset on the cover, also excluding zero measured traces. Its image below has smaller dimension, so one may even require all square-root choices to work. The physical locus is Zariski dense in the independent directed space by complexifying the real and imaginary upper entries and their dagger reversals. The proper algebraic exclusion therefore has empty Euclidean interior on the physical locus. Any nonempty open set in the definition of $M_5$ meets the good set. This proves the upper bound for the requested persistent count.

## Reproduction and limits

Run the following in the directory containing the files, using Python 3.10 or newer. The checker is self-contained and uses integer arithmetic and the standard library.

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > verification_output.txt

In addition to (2) and the signature and degree counts, the verifier evaluates the extended polynomials for all 120 orders at each center using explicit two-channel matrices. It independently recovers every signature component by polarizing matrix determinants. It checks the full derivative at one center of each sign by symmetric differences in each coordinate. This is exact because each single-coordinate degree is at most two. The negative controls displace one coordinate by $10^{-3}$ and attempt to count a duplicate signature. Both are rejected. The supplied output is the unedited verifier stdout.

The lower calculation proves existence on selected local branches. It does not exhaust the real fiber. The upper calculation uses generic sections of the prescribed degrees and allows complex branches. It does not compute the degree of the specialized trace map or settle how many of its branches can simultaneously be physical. These are the gaps that prevent a determination of the exact integer.
