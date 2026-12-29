# Six labelled internal gaps of the Penrose–Robinson triangle Laplacian

**PC-007506 · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Theorem.** Let $\Sigma$ be the spectrum of the positive combinatorial Laplacian on the infinite substitution triangle tile graph in [PC-7506](https://openrsi.foundation/openrsi-physics/commons/p/PC-007506/). Let $N(E)$ denote the integrated density of states per triangle, with $\varphi=(1+\sqrt5)/2$. Each closed interval in the first two columns lies in an internal spectral gap. The six gaps are distinct. The third column is the value of $N$ throughout the left interval. On the reflected interval the value is one minus this number.

| Excluded interval | Reflected interval | $N$ on left interval |
|---|---|---|
| $[1.332,1.358]$ | $[4.642,4.668]$ | $(46-27\varphi)/10$ |
| $[1.663,1.708]$ | $[4.292,4.337]$ | $(6-2\varphi)/10$ |
| $[2.672,2.678]$ | $[3.322,3.328]$ | $(45-25\varphi)/10$ |

All terminating decimals here denote exact rationals. These are certified subintervals, with no claim that their endpoints are gap edges. In particular there are at least seven spectral components, and no spectral interval has length as large as $1.332$.

**Method.** Count negative eigenvalues at two energy thresholds by eliminating degrees of freedom inside triangles, then along edges, then at vertices. A small perturbation on each local matrix is permitted. It can be charged back to the original operator uniformly in the size of the patch. After subdivision the counts reduce to a linear combination of just 17 frequencies. Agreement of the two exact bulk counts excludes all energies between the thresholds apart from explicit error margins. This avoids needing a uniform lower bound on distances from the spectra of finite sections, which can contain boundary states.

## 1. The graph and its finite pieces

Use the substitution of [arXiv:2209.01443, Definition 2.4, p. 7](https://arxiv.org/pdf/2209.01443#page=7), and the positive sign convention in the card. This is the triangle **tile** graph, model T1 of [arXiv:2407.20353, §6.1](https://arxiv.org/pdf/2407.20353#page=32). The proof applies to every full-plane tiling with the substitution language. Below we use only standard spectral theory, elementary geometry and finite-dimensional linear algebra. In particular no gap-labelling theorem or rate of spectral convergence is assumed.

Set $\varphi=(1+\sqrt5)/2$. Use labels $p,l,r$ for the apex and the two ordered base corners, with the order mirrored on the reflected prototile. Let 0 denote acute and 1 obtuse, with legs 1 and bases $\varphi^{-1},\varphi$. For each type the first picture of that shape in the source has the apex above the base and $l$ on the left. The order is part of the substitution, independent of whether the tile has positive or negative orientation in the plane. Number the sides $pl,lr,rp$ by $0,1,2$ in that order. Write $s(a,b)=a+(b-a)/\varphi$. On an inflated parent the diagram reads

| Parent | New points | Children in their own $p,l,r$ order |
|---|---|---|
| 0 | $d=s(p,r)$ | $0(l,r,d),\ 1(d,l,p)$ |
| 1 | $e=s(l,p),\ d=s(l,r)$ | $1(e,d,l),\ 0(d,p,e),\ 1(d,r,p)$ |

For instance the last child in the first row has opposite handedness to its parent. The cuts triangulate the two convex parents. In the basis of inflated leg vectors the squared length of the vector with coefficients $a,b$ is $\varphi^2(a+b)^2-L^2ab$, with $L$ the inflated base length. The checker verifies all child lengths with this formula.

Here and below a level $n$ triangle means the patch of unit tiles obtained by $n$ substitutions, the outside having been enlarged by $\varphi^n$. A reflection of a parent reflects its entire patch with the same combinatorial labels.

### Local incidence data

Record an internal edge by $(t,i,u,j,r)$, for sides $i,j$ of shapes $t,u$ with the smaller shape-side pair first. The bit $r$ is 1 when the directed sides are opposed. A vertex in the interior has a cyclic word of triples $tij$, one per incident triangle in cyclic order, entering along side $i$ and leaving along $j$. Use the least rotation over both directions of traversal, interchanging $i,j$ on reversal. Thus all the information for aligning a side from a vertex is retained.

The following table is also a small independent specification of the counting calculation. The last column gives $(a,b)$ for limiting frequency $(a+b\varphi)/10$ per triangle. The third column lists the objects contributed by one object in the next subdivision.

| ID | Shape, edge or word | Offspring IDs | $(a,b)$ |
|---|---|---|---|
|0|0|0 1 5|20, −10|
|1|1|1 0 1 3 5|−10, 10|
|2|00000|7|25, −15|
|3|00121|7|−30, 20|
|4|01010|2|10, −5|
|5|02100|4 8 14|20, −10|
|6|10100|4 8 14|−15, 10|
|7|11110|7 6 12|−5, 5|
|8|12120|7|10, −5|
|9|001 010 001 010 121 112|11|25, −15|
|10|001 010 121 112 121 112 121 112|13|−40, 25|
|11|002 101 110 020 002 101 110 101 110 020|16|65, −40|
|12|002 101 110 020 120 102|10|−15, 10|
|13|002 101 110 101 110 101 110 101 110 020|16|−105, 65|
|14|012 102 120 021|9|10, −5|
|15|101 110 101 110 101 110 101 110 101 110|16|47, −29|
|16|112 121 112 121 112 121 112 121 112 121|15|18, −11|

To derive the table, a triangle gives its children and their internal edges. An old internal edge gives the matched segments on it and, if split, a new full vertex. Match in side order, reversing one list for opposed directions. Equality of the ordered child lengths on both sides guarantees that cuts coincide. Concatenate the two fans of child corners at a split point, reversing one fan when the two parent directions agree. An old interior vertex simply concatenates child fans at the old corners, following the traversal. There are no other interior vertices. These rules, closed starting with the two triangles, are implemented by `offspring` and `catalog`. In particular the table is exhaustive by induction, including edges between different parents, and legal patches are edge-to-edge. In the plane the graph has degree three, so $\Delta=3I-A$.

For a single repeatedly substituted seed, count tiles, internal edges and interior vertices only. The table acts exactly on these counts, since the boundary of a parent patch stays on its boundary. The incidence matrix with offspring as columns is lower block triangular, with top block
$$
\begin{pmatrix}1&1\\1&2\end{pmatrix}
$$
of leading eigenvalue $\lambda=\varphi^2$. On the edge block, weighting coordinates by side lengths gives induced weighted column norm $\varphi$, since all segments cover an inflated side. On the word block the column norm is 1. Thus after division by the tile count there is a limit with the first two entries summing to 1. The table values satisfy the eigenvector equation at $\lambda$ and this normalization, which determines them uniquely. The ratio of the number of unit triangles to the number of level $n$ triangles tends to $\lambda^n$ for fixed $n$.

### Reflection and support

We recall the parity argument from the [public correction to issue 13933](https://github.com/gitchw/physics-commons-contributions/blob/ddf58b6fbd48c669286be77ec3f0227c3cf2a2bd/pc7509/proof.md). Traverse tiles counterclockwise. All side directions are multiples of $36^\circ$ from one fixed direction, by the triangle angles, reversal and connectedness. The direction index modulo two on a leg defines the tile colour. At the apex the turn is even in these units. The turn at a base corner is odd for 0 and even for 1. Hence from any side the colour equals its direction parity plus the indicator of length $\varphi^{-1}$, modulo two. Adjacent tiles have opposite colours. Changing signs on one class takes $\Delta$ to $6I-\Delta$, including for compressions with diagonal fixed at 3. The spectrum lies in $[0,6]$ by the degree bound and contains 0 by the Rayleigh quotient of disk indicators. Indeed the number of tiles meeting a radius $R$ disk is at least $cR^2$ by area and the boundary tiles number $O(R)$ by the bounded diameter and positive minimum area. Reflection gives 6.

Use the finite matrices $H_N=3I-A_N$ on a single level $N$ triangle, retaining the diagonal 3. Their normalized counting measures converge weakly to a probability measure $\nu$ with support exactly $\Sigma$. Here are details to specify all the infinite-volume input.

* For a fixed power, the normalized trace has a limit. Partition into level $m$ triangles for $N\ge m$ and delete their mutual edges. The fraction of sites within any fixed graph distance of these cuts is $O(\varphi^{-m})$ uniformly in $N$, by the area and perimeter bounds applied to each piece. Only those sites can change the diagonal of that power, uniformly bounded since all operator norms are at most 6. For fixed $m$ the separated trace has a limit by tile proportions. Let $m$ grow to obtain convergence. Polynomial approximation on $[0,6]$ gives weak convergence and independence of seed.
* Every fixed legal patch occurs up to isometry in every sufficiently large supertriangle. Indeed it lies in some supertriangle by legality, and both shapes occur in each next parent. Every tiling in question contains arbitrarily large complete supertriangles up to isometry, by embedding a sufficiently large disk patch in a substituted tile and taking the desired size subpiece at its centre. Thus each $H_N$ is an actual compression up to relabelling. For a continuous function supported away from $\Sigma$, approximate it uniformly by a polynomial. The polynomial diagonal agrees with that in the plane except within its degree of the boundary, a vanishing fraction. Since the function of the plane operator is zero, its limiting normalized trace is zero.
* Conversely, for $E\in\Sigma$ and $\rho>0$, take a unit vector of finite support with residual below $\rho/2$ at $E$, by the spectral theorem and density. Its support with a one-step collar occurs inside a fixed supertriangle of either shape if the level is large enough. Take one copy per such piece in a much larger patch. The copies are orthonormal, and each has spectral weight at least $3/4$ in $[E-\rho,E+\rho]$ for $H_N$ by the residual bound. Hence that closed interval has positive limiting mass by weak convergence. This proves the support assertion, including possible atoms.

Consequently an interval on which bulk counts agree, with a strict margin for errors at both ends, can be excluded from the spectrum. An estimate for a fixed finite patch alone would not imply this.

## 2. Counting by elimination with controlled backward error

For a real symmetric matrix $M$ let $n_-(M)$ count strictly negative eigenvalues with multiplicity. The following elementary facts are the basis of the certificate.

1. If an invertible leading block $L$ is eliminated, its negative index adds to that of the Schur complement $C-B^TL^{-1}B$ of $\left(\begin{smallmatrix}L&B\\ B^T&C\end{smallmatrix}\right)$. This follows by completing the square.
2. Adding a symmetric error to this complement is exactly equivalent to adding the same error, extended by zeros, to the trailing block **before** elimination. This identity iterates. Bounds on errors add along a sequence of eliminations and take a maximum on disjoint direct sums. No bound on the intermediate inverse norms is needed.
3. Deleting $k$ rows and the matching columns changes negative index by at most $k$ by interlacing. A rank $k$ perturbation has the same bound by restriction to its kernel.

All perturbation norms below are Euclidean operator norms. The absolute row sum maximum bounds this norm for symmetric matrices. We use $x>0$ for the adjacency probe, so the unperturbed matrix is $xI-A_N=H_N-(3-x)I$.

### 2.1. Integer Schur steps

Here $D=2^{56}$ is a grid denominator, unrelated to the graph degree matrix. The stored entries are integers representing their values divided by $D$. At a nonzero stored diagonal pivot $d$ with remaining stored row $a$ of length $m$, the exact update subtracts $a_i a_j/d$ in stored units. Instead use, for $i\le j$,
$$
h_i=\lfloor Da_i/d+1/2\rfloor,\qquad
q_{ij}=\lfloor h_i a_j/D+1/2\rfloor.
$$
Copy the upper triangle to the lower one by symmetry. The error per entry in real units is at most $(D+\max |a_j|)/(2D^2)$. Thus charge each step
$$
\frac{m}{D^2}\left\lceil\frac{D+\max |a_j|}{2}\right\rceil .
$$
For $m=0$ the charge is zero. Count a negative pivot exactly when $d<0$. By facts 1 and 2 the resulting count and remaining block are exact for a symmetric perturbation bounded by the accumulated charge. A zero pivot rejects the run.

The routine `ldl` batches the integer vector products using signed digits in base $2^W$, $W=160$, with the last column least significant. To read $s$ digits add the repeated offset $2^{W-1}$ and subtract it after extraction. For a rounded product, add the repeated bias $2^{W-1}+D/2$ to the lowest $s$ slots. The product check $|h_i|\max |a_j|<2^{W-2}$ keeps each biased coefficient in $[0,2^W)$. Shifting by 56 bits and masking to the low $W-56$ bits of each retained slot gives $q_{ij}+2^{W-57}$. Subtract the repeated $2^{W-57}$ as an integer to obtain the signed packed update. Higher columns in the integer representation outside the retained slots cannot affect them. Input magnitudes are below $2^{W-3}$. Each of fewer than $D$ updates adds at most $2^{W-2}/D+1$ in magnitude, leaving all signed digits strictly inside range. These bounds justify use of ordinary integer addition, subtraction and scalar multiplication on the packed rows. The code also compares the routine against a scalar rational implementation on signed test matrices.

### 2.2. Unit ports and the ten substitutions

Give every unit triangle three auxiliary variables called ports, one per side. Let $B$ be the tile-by-port incidence with a single 1 in each port column, so $BB^T=3I$. Let $P$ interchange the ports on opposite sides of each internal edge and act by $+1$ at an exterior port. Thus $P=P^{-1}$ and
$$
BPB^T=A_N+Q_N,
$$
where $Q_N$ is diagonal and supported on the boundary. Its rank is $O(\varphi^N)$. Write $b_N$ for the number of internal unit edges, so $n_-(P)=b_N$.

Consider the matrix
$$
\begin{pmatrix}xI&B\\ B^T&P\end{pmatrix}.
$$
Eliminating tiles leaves $P-\bigoplus R_0$ with $R_0$ the $3\times3$ matrix of all $1/x$. Round down on the grid and charge $3/D$. For levels $1$ through $n=10$, take the direct sum $R$ of the child responses, ordered by the displayed subdivision rule. Let $I$ list all ports along internal seams, $P_I$ the pairing permutation on those ports, and $E$ the remaining ports along the exterior sides. The local matrix is
$$
\begin{pmatrix}
P_I-R_{II}&-R_{IE}\\
-R_{EI}&-R_{EE}
\end{pmatrix}.
$$
Terms of the permutation on the exterior ports stay outside this calculation. Eliminate $I$ and take the **negative** of the trailing result as the new response. The count attached to the parent is the child counts plus the number of negative pivots minus $|I|/2$. Unit tiles start at zero. This subtracts the share of $n_-(P)$ from all internally paired ports used so far.

The code orders port lists along the directed sides and reverses them when the endpoint order reverses. The final port lengths are $(104,64,104)$ and $(104,169,104)$. Write $R_t$ for the two resulting responses, $c_t$ for the two counts, and $e_T$ for $3/D$ plus the sum over levels of the maximum charge for the two shapes. By fact 2 all rounded steps through this stage amount to an additive error $E_T$ on port coordinates with $\|E_T\|\le e_T$. In applying this to a large seed the number of occurrences does not multiply the bound, since at any given level the port sets for different pieces are disjoint.

### 2.3. Splitting the couplings between sides

Call the level 10 triangles macrotriangles. On their remaining ports write $\bigoplus R_t=R_{\rm diag}+R_{\rm cross}$, retaining the three full same-side blocks in $R_{\rm diag}$. For each corner, identified by adjacent sides $i,j$, order both side lists outward from the corner. Approximate the rectangular $ij$ block by $XY^T$ and use its transpose for $ji$. The construction in `factors` subtracts rounded outer products from the block. For a stored residual $Z$ with entry of maximal magnitude $w=|Z_{ab}|$, it takes $r=\lfloor\sqrt{wD}\rfloor$, the new stored column $\lfloor DZ_{\cdot b}/r\rfloor$ and the new stored column $\operatorname{sign}(Z_{ab})\lfloor DZ_{a\cdot}^T/r\rfloor$. The entry updates round to nearest on the grid. Only the residual bound matters. If there are $k$ columns and the block has dimensions $m,l$, the largest absolute row or column sum of the **true** residual is bounded by
$$
\frac{\max(\|Z_{\rm final}\|_\infty,\|Z_{\rm final}^T\|_\infty)+
\lceil k\max(m,l)/2\rceil}{D},
$$
where the norms in the numerator are maximum absolute row sums of stored integers. This includes the $k$ possible rounding errors per entry. The implementation stops when both stored norms are at most $\lfloor D/3000\rfloor$. Ties in the pivot magnitude use the lexicographically largest row and column indices. It processes the ordered pairs $(0,1),(1,2),(2,0)$ of sides of shape 0, then the same list for shape 1. This is the order of the six ranks printed in the transcript.

Introduce a distinct pair of groups of $k$ auxiliary variables at that corner. Couple $X$ to the first group from side $i$ and $Y$ to the second from side $j$. Let $U$ be the resulting port-by-auxiliary matrix and $J$ interchange each pair of groups. These auxiliary variables are disjoint even at a shared geometric vertex. Hence
$$
E_C=R_{\rm cross}-UJU^T,\qquad \|E_C\|\le e_C
$$
where $e_C$ is twice the largest preceding residual bound, since each side meets two others. A bound $u$ for $\|U\|$ is the larger of twice the maximum factor row sum and the maximum factor column sum, in absolute values in real units. Each row participates at two corners and each column belongs to just one factor.

After making this approximation, the matrix to process is
$$
\begin{pmatrix}
P_{\rm rem}-R_{\rm diag}&U\\
U^T&J
\end{pmatrix}. \tag{1}
$$
Indeed removing $J$ gives $P_{\rm rem}-\bigoplus R_t+E_C$. We must subtract $n_-(J)$, one per interchanged pair, from the final index.

### 2.4. Edge tables

The port block of (1) now separates over whole macroedges. At an internal edge of length $m$ in ports, align the two lists starting from the same endpoint. The matrix for the edge calculation is
$$
\begin{pmatrix}
-R_{ii}&I_m&U_1\\
I_m&-R'_{jj}&U_2\\
U_1^T&U_2^T&0
\end{pmatrix}. \tag{2}
$$
Here $U_1,U_2$ are the corresponding rows of $U$ restricted to the groups touched by this edge. They have the two groups at the starting end first, then the two at the other end, one per incident triangle at each end. In particular factors belonging to the far end must have their row order reversed. The contribution of $J$ is held out until the vertex calculation. Eliminate the first $2m$ rows. Record the signed count $c_e$ of negative pivots minus $m$, and the trailing matrix $F_e$. The subtraction accounts for the remaining part of $n_-(P)$. The maximum charge over the seven edge types is $e_E$. This is a bound on a single global symmetric perturbation of (1), because no group is used in two edge eliminations. Exterior macroedge ports can be left untouched.

### 2.5. Vertex bounds, including coupling to other vertices

The remaining corner matrix is $J$ plus all the $F_e$ contributions. Discard exterior ports and groups based at boundary vertices. Only $O(\varphi^{N-n})$ rows are removed with a constant depending on $n$, by the lengths of the three outer sides and the bounded sizes of the local matrices. The same estimate applies to the omitted boundary share of $n_-(J)$. At an interior vertex all incident macroedges have both triangles present.

For each end of an edge write its part of $F_e$ as a square local block $L$ and a rectangular block to the opposite end. Use as radii the absolute row sums of this rectangular block. The table key specifies each of the two incident triangles by the triple (shape, side on the edge, other side at this end), in the required order. Both orders are tabulated by simultaneous permutation. If a key repeats, use the first local block $L_0$ and enlarge each radius to cover the maximum, over all choices, of
$$
\sum_j |(L-L_0)_{ij}|+\sum_j |(F_{\rm opposite})_{ij}|.
$$
This avoids assuming the rounded edge elimination preserves any reflection symmetry.

For a full vertex word $w$ form $C_w$ as the direct sum of its reference end blocks plus the swaps of $J$ for its corners. Write $D_w$ for the diagonal of radii. For instance if the current triple is $(t,i,j)$ and the preceding one is $(u,r,s)$ the edge key is $((t,i,j),(u,s,r))$. The first group of this edge pairs with the second group of the next edge, for the same triangle's corner. Thus a cyclic change of starting point or reversal is accounted for by choice of order and permutation. The retained global matrix lies between
$$
\bigoplus_v (C_{w_v}-D_{w_v})
\quad\text{and}\quad
\bigoplus_v (C_{w_v}+D_{w_v})
$$
in quadratic form order. Indeed each absolute row sum of its symmetric difference from the central matrix is bounded by the corresponding radius. Apply $2|z_i z_j|\le |z_i|^2+|z_j|^2$ to each entry. Deleting a remote boundary group only decreases the necessary radius.

For both signs, run rounded elimination on
$$
C_w\ \pm\ (D_w+\sigma I),\qquad
\sigma=\lfloor D/100000\rfloor/D.
$$
Each result is exact for a perturbation of norm strictly below $\sigma$. Hence the two perturbed matrices still bracket the desired range. The verifier checks equal negative counts for both signs at every word and probe. The signed count $c_w$ is that common count minus half the matrix dimension, the corner share of $n_-(J)$. By monotonicity of negative index under form order, the sums of the computed counts bound the global index from both sides by the same number. The slack and errors of this last test need no transfer back to the energy variable.

For efficiency `chain` performs the vertex test on two open chains at a time. A chain retains the first group of its last edge followed by the second group of its first edge. At a join, insert the intervening swap and eliminate its paired groups. Keep the first group from the right chain and the second from the left. The last step closes the cycle by a swap and eliminates all remaining rows. This is just an ordering of the same elimination. The charge at a join is the maximum of the two disjoint input charges plus the new one.

## 3. Returning the errors to the original operator

This is the step that permits a genuine exclusion interval. In particular we do not infer a gap from constancy of two rounded counts on one finite graph.

Extend the macroport matrices by zeros on all earlier ports, including the rows of $U$. Before any elimination, take the enlarged matrix
$$
\mathcal M=
\begin{pmatrix}
xI & B & 0\\
B^T & P+E_T+E_C+UJU^T & U\\
0 & U^T & J
\end{pmatrix}
+
\begin{pmatrix}
0&0&0\\
0&G_{11}&G_{12}\\
0&G_{12}^T&G_{22}
\end{pmatrix},
\qquad \|G\|\le e_E .
$$
Here $G$ is the direct sum of the errors from the edge eliminations, supported on macroports and auxiliary groups. All the extra blocks after $E_T$ act only on coordinates left over after the triangle stage. Thus they pass unchanged through those eliminations. In particular $E_C+UJU^T=R_{\rm cross}$ cancels the cross blocks exactly and gives (1) with the edge error. Facts 1 and 2 guarantee the existence of these errors even if some unperturbed submatrix would have been singular. No unperturbed local inversion is asserted.

By the preceding elimination and the boundary rank bounds,
$$
n_-(\mathcal M)-b_N-n_-(J)
= \sum_{s=0}^{16} c_s\,m_s(N-n) + O(\varphi^N). \tag{3}
$$
Here $m_s(k)$ counts the objects of ID $s$ in the level $k$ subdivision, with internal edges and full vertices only. The implied constant is allowed to depend on the fixed $n=10$ and the probe. Every internal unit edge belongs either to the interior of one macrotriangle or to exactly one joined macroside. This explains the subtraction of precisely $b_N$ even near the exterior boundary. The omitted corner swaps contribute at most the boundary order.

Now eliminate the auxiliary block first. Since $e_E<1$, $J+G_{22}$ has the same inertia as $J$ and inverse norm at most $1/(1-e_E)$. The remaining port block is $P+H$, where
$$
\begin{aligned}
H&=E_T+E_C+G_{11}+UJU^T\\
 &\qquad -(U+G_{12})(J+G_{22})^{-1}(U+G_{12})^T,\\
\|H\|&\le e_T+e_C+\frac{e_E(1+u)^2}{1-e_E}=:\eta .
\end{aligned}
$$
Indeed the inverse differs from $J$ by at most $e_E/(1-e_E)$ in norm, and the two mixed products and the quadratic error contribute at most $(2u e_E+e_E^2)/(1-e_E)$ in addition to $e_E$ and the inverse difference term. All quantities on the right are evaluated as rationals.

The checker verifies $\eta<1$, so the port block still contributes $b_N$ negatives. Its elimination leaves
$$
H_N-(3-x)I-Q_N+Z_N,\qquad
\|Z_N\|\le\|B\|^2\frac{\eta}{1-\eta}
=\frac{3\eta}{1-\eta}=:\delta(x).
$$
Here $Z_N=B(P-(P+H)^{-1})B^T$. Dropping $Q_N$ changes the count by $O(\varphi^N)$. This proves that for each probe there exist symmetric perturbations of norm at most $\delta(x)$ on the original tile spaces such that
$$
\lim_{N\to\infty}
\frac{n_-(H_N-(3-x)I+Z_N)}{\dim H_N}
=\lambda^{-10}\sum_{s=0}^{16} f_s c_s=:L(x), \tag{4}
$$
with $f_s$ the frequencies in §1. In (4) the factor is $\varphi^{-20}=(2-\varphi)^{10}$. This accounts for the conversion from macrotriangles to unit tiles.

### From a pair of indices to a whole gap

Let $a=3-x_{\rm high}<b=3-x_{\rm low}$ and suppose both limiting indices equal $L$. Set $\delta_a=\delta(x_{\rm high})$, $\delta_b=\delta(x_{\rm low})$. By the min–max principle the normalized count of the original $H_N$ at or below $t$ is at least the perturbed strict count at $a$ for $t>a+\delta_a$. It is at most the perturbed strict count at $b$ for $t<b-\delta_b$. Thus at every continuity point of the limiting distribution in
$$
(a+\delta_a,\ b-\delta_b)
$$
the distribution function is $L$. Continuity points are dense and the function is nondecreasing, hence it is constant throughout this open interval. The support identity in §1 excludes every point of the interval. There is no assumption of atom-free spectrum and no interpolation of finite-matrix eigenvalues.

## 4. Numerical certificate and conclusions

The following integers are in the ID order of §1. They are recomputed from scratch. The error column is an upper bound for $10^6\delta(x)$, rounded up.

| $1000x$ | $c_0,c_1$ | $c_2,\ldots,c_8$ | $c_9,\ldots,c_{16}$ | Error | $10L(x)$ |
|---:|---|---|---|---:|---|
|1640|2513 4069|15 16 9 14 14 25 17|0 −2 3 0 3 −1 3 −5|1964|$46-27\varphi$|
|1670|2512 4068|14 16 10 15 14 26 17|−2 −4 8 3 8 −2 8 −5|1993|$46-27\varphi$|
|1290|3009 4874|13 11 7 14 14 18 10|2 6 −7 −2 −7 0 −7 10|1976|$6-2\varphi$|
|1339|2994 4853|24 23 15 25 25 37 22|2 6 −2 −2 −2 −2 −2 10|1965|$6-2\varphi$|
|320|4953 8021|20 19 12 18 18 30 19|2 6 10 6 10 2 10 10|1935|$45-25\varphi$|
|330|4953 8021|20 19 12 18 18 30 19|2 6 10 6 10 2 10 10|1969|$45-25\varphi$|

In particular all six allowances are **strictly** below $0.002$. For the first pair the nominal Laplacian thresholds are $1.330$ and $1.360$, leaving the entire closed interval $[1.332,1.358]$ in the open exclusion. The same calculation gives the other two lower intervals. Reflection of the finite matrices and weak convergence give the other three exclusions, with complementary labels since the intervals carry no mass.

The three displayed lower labels are strictly increasing in $(0,1/2)$. The checker compares them and their complements exactly in $\mathbb Q(\sqrt5)$. Equal labels at the probes establish each exclusion, while **different** labels between exclusions force spectral mass between them. Each exterior window also has positive mass. Hence the six exclusions lie in distinct bounded components of $\mathbb R\setminus\Sigma$. The seven remaining windows have lengths
$$
1.332,\quad0.305,\quad0.964,\quad0.644,\quad0.964,\quad0.305,\quad1.332.
$$
All exclusion endpoints are outside the compact spectrum, so every connected subset of $\Sigma$ has diameter strictly less than $1.332$ and $|\Sigma|<5.846$ for Lebesgue measure. There are at least seven spectral components. Even the two outer windows contain spectrum away from 0 and 6. Indeed a zero eigenfunction would be constant on the connected graph by the edge energy identity and hence zero in $\ell^2$. An isolated spectral point of a self-adjoint operator must be an eigenvalue, and reflection gives the corresponding assertion at 6.

This is a **Partial Result**. The certificate does not determine whether any remaining window contains even a short open spectral interval. It also leaves open whether $\Sigma=\overline{\operatorname{int}\Sigma}$ if the interior is nonempty. Six gaps do not imply infinitely many gaps, dense gaps, or zero spectral measure.
