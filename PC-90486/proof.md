# The order-nine case of the minimal-support AME frontier

## Result and scope

For an alphabet of nine symbols,

```math
                         \mathcal N(9)=10.
```

In particular there is **no** index-one array with $9^5$ rows, 11 columns and strength 5. The upper bound includes arbitrary nonlinear arrays. The problem of determining $\mathcal N(d)$ for every $d$ remains open.

This is a finite, computer-assisted proof. It uses one published classification input. Either of the following theorems suffices.

* **Direct route.** Egan and Wanless, [*Enumeration of MOLS of small order*](https://arxiv.org/abs/1406.3681), §2 and Table 6, row $n=9,\ k=6$, column *Paratopism*. There are 15 equivalence classes of sets of six mutually orthogonal Latin squares of order nine.
* **Alternative route.** Lam, Kolesova and Thiel, [*A computer search for finite projective planes of order 9*](https://doi.org/10.1016/0012-365X(91)90280-F). There are four projective planes of order nine up to isomorphism. The appendix gives the reduction and a checked orbit calculation.

Only the upper count in either theorem is needed. All representatives are constructed here. The accompanying Python program checks both reductions and all finite calculations after the respective published input. It does not rerun either global classification.

### Comparison with the problem statement

The [PC-90486 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3637) gives $10\le\mathcal N(9)\le16$ from extended Reed–Solomon and the strength-two bound. This comparison concerns the bounds displayed in the proposal, with no claim that 16 was the best available upper bound in all literature. The [problem catalogue](https://qiqc-op.com/problem/op_7a17786328198e24/) and [Bernal, Proposition 4](https://arxiv.org/abs/1807.00218) explain why the unrestricted length problem in dimension five suffices at $d=9$. [Kokkala and Östergård, Table 4](https://arxiv.org/abs/1504.06982) treats alphabet size eight. Here we prove the required order-nine length bound without a linearity hypothesis or a conjecture on MDS codes.

## 1. Arrays, shortening, and the lower bound

Write $A(n,k)$ for an array over nine symbols with $9^k$ rows in which every $k$ columns give all $9^k$ possible words once. Equivalently, distinct rows agree in at most $k-1$ places, by injectivity and equal cardinalities. Equivalence permits arbitrary permutations of rows and columns and independent permutations of symbols in each column. A column can be deleted while retaining strength $k$ when $`n>k`$ (puncturing). Fixing a symbol in a column, keeping only the corresponding rows and deleting that column gives $A(n-1,k-1)$ (shortening). Both facts follow by taking projections.

For $k=\lfloor n/2\rfloor$, an AME state with $9^k$ nonzero coefficients in local product bases yields such an array. Every diagonal entry of a $k$-party marginal is positive, so every word occurs and the support size forces uniqueness. Conversely, put amplitude $9^{-k/2}$ on each row. Complementary coordinates distinguish the rows since they contain at least $k$ coordinates, so the partial trace has zero off-diagonal entries. All diagonal entries are $9^{-k}$. This proves the required correspondence, also discussed by [Goyeneche et al., §IV](https://doi.org/10.1103/PhysRevA.92.032316).

If $n\ge11$, shorten $k-5$ times. The length left is $\lceil n/2\rceil+5\ge11$, so puncturing gives $A(11,5)$. Thus excluding this one array excludes every larger admissible number of parties.

Use $`K=\mathbb F_3[i]/(i^2+1)`$, writing $a+bi$ as the integer $a+3b$ with $`0\le a,b<3`$. The polynomial has no root in $\mathbb F_3$. Let $R_s(T)$ be the evaluation vectors on $T$ of polynomials

```math
                 f(X)=c_0+c_1X+\cdots+c_{s-1}X^{s-1}
```

over $K$, with $f(\infty)=c_{s-1}$ when that point is included. Put $`K^*=K\setminus\{0\}`$ and $`K^+=K\cup\{\infty\}`$. On any $s$ evaluation positions these vectors give bijective projections. A difference polynomial vanishing on $s$ finite points is zero. If one of the positions is infinity, its degree drops to at most $s-2$ and it still vanishes on $s-1$ finite points. In particular $R_5(K^+)$ gives $A(10,5)$.

We will force the following sequence for a hypothetical $A(11,5)$, working upward from its shortenings.

```math
\begin{array}{c|l}
\text{parameters} &\text{forced form up to equivalence}\\ \hline
(8,2)\text{ inside }(9,3)&R_2(K^*)\\
(9,3)&R_3(K)\\
(10,4)&R_4(K^+)\\
(11,5)&\text{impossible}.
\end{array}
```

## 2. Testing a shortening against the other rows

Suppose $A=A(m,r)$ is obtained by shortening $A(m+1,r+1)$ at one symbol. Delete that same coordinate from the full parent. The punctured parent consists of $A$ and $8\cdot9^r$ additional distinct rows. Each additional row belongs to

```math
 W(A)=\{w\in K^m:\ |\{j:w_j=a_j\}|\le r\text{ for every }a\in A\}.
```

Moreover, for each set of $r+1$ columns the additional rows must project bijectively onto the words missed by $A$ there. This imposes a joint coverage condition even when $`\lvert W(A)\rvert`$ is large. Relabeling $A$ by an equivalence causes no restriction since the same relabeling can be applied to the parent.

Here is the exhaustive computation of $W(A)$, used at all three stages. Start with the empty prefix and empty sets $`S_1,\ldots,S_r`$. At prefix length $j$, let $S_t$ consist of the row indices with at least $t$ matches so far. For every possible next symbol $x$, form $`B=\{a:a_{j+1}=x\}`$ using row indices. Skip this choice exactly when $B\cap S_r\ne\varnothing$. Otherwise append $x$ and update simultaneously by

```math
 S'_t=S_t\cup (B\cap S_{t-1}),\quad 1\le t\le r,\qquad S_0=\text{all row indices}.
```

At length $m$ output the word. Induction gives the stated meaning of the sets, and a skipped prefix already has too many agreements. Every permitted word appears on exactly one branch. The verifier uses integer bit sets for these operations.

### The fifteen possibilities at strength two

Choosing two columns of $A(8,2)$ as grid coordinates gives six Latin squares. Each pair of the squares is orthogonal by the two-column property. Conversely such squares give the array. The equivalence in §1 is exactly paratopism in the cited enumeration, so the direct classification theorem gives at most 15 cases.

For a reproducible list, take **F** to be $`R_2(K^*)`$. The other cases are generated by the following formulas. All list positions and indices start at zero. The constructions only supply arrays, and the verifier tests every two-column projection.

Define $\tau(x,b)=xb$ if $b$ is a square in $K$ (including zero), and $\tau(x,b)=x^3b$ otherwise. Construct three lists of blocks on $0,\ldots,90$, with entries of each block in increasing order.

* **H** starts with $`\{81,\ldots,90\}`$, followed by $`\{9x+y:y\in K\}\cup\{90\}`$ for $x\in K$, then $`\{9x+[\tau(x,m)+b]:x\in K\}\cup\{81+m\}`$ for $(m,b)\in K^2$ in lexicographic order. In point labels $9x+y$, both components are integer encodings. Brackets indicate encoding after field addition.
* **D** has block $t$ equal to the set of indices of H blocks containing $t$.
* **U** uses the point list $(x,y,1)$ in lexicographic order, followed by $(x,1,0)$ in order, then $(1,0,0)$. For $a,b\in\mathbb F_3^3$ not both zero, form the set of indices of points $p$ with $a\cdot p+\tau(i,b\cdot p)=0$. Discard duplicate blocks and sort the resulting tuples lexicographically.

For a label such as **D81/12**, choose block $B$ at index 81 of D and omit positions 1 and 2 in $B$. Rows are points outside $B$. For each remaining point $x$ of $B$, use a column whose entry at row $t$ is the index, among the nine other blocks through $x$ in list order, of the one containing $t$. Columns follow the order in $B$.

Two invariants certify inequivalence. In $s$ specified columns count sets of $r^2$ rows using just $r$ symbols in each of these columns. The rows form a full $r\times r$ grid on any two specified columns. Let $I$ be the sum of these counts for $(s,r)=(3,2)$ over triples. Let $J$ be the number of quadruples with count **36** for $(s,r)=(4,3)$. To compute a count, choose the first two specified columns as grid coordinates. For each choice of $r$ grid columns, group grid rows by the tuple of symbol sets seen in the other specified coordinates on those grid columns. Each group has at most $r$ rows by distinctness in one grid column. A group of size $r$ gives exactly one desired subarray, and this counts each once.

The last column below counts distinct triples in the **first three positions** of $W(A)$. All 648 missing triples are required. This test only needs to fail on one triple of column positions to rule out the case.

| Array | $I$ | $J$ | $`\lvert W(A)\rvert`$ | Triples covered |
|:---|---:|---:|---:|---:|
| F | 0 | 10 | 1296 | 648 |
| H0/01 | 0 | 3 | 0 | 0 |
| H0/09 | 0 | 6 | 0 | 0 |
| H1/01 | 1968 | 0 | 384 | 304 |
| H1/09 | 1536 | 0 | 408 | 272 |
| D0/01 | 1920 | 0 | 192 | 120 |
| D0/02 | 1776 | 0 | 384 | 312 |
| D81/01 | 3456 | 0 | 1080 | 504 |
| D81/12 | 2160 | 5 | 432 | 72 |
| U0/01 | 1512 | 0 | 324 | 252 |
| U0/03 | 1188 | 0 | 270 | 252 |
| U0/34 | 1080 | 1 | 0 | 0 |
| U0/36 | 1152 | 1 | 0 | 0 |
| U4/01 | 1152 | 0 | 84 | 75 |
| U4/12 | 1224 | 0 | 192 | 165 |

All 15 pairs $(I,J)$ are distinct. This exhausts the classes and leaves only **F** for any shortening of $A(9,3)$. In particular the 1080 candidates in D81/01 cannot supply the required 648 rows, since they miss 144 required triples on these positions alone.

## 3. The punctured parent of F

Normalize the shortening to $`A=R_2(K^*)`$. On the eight finite nonzero arguments put

```math
 P=R_3(K^*), \qquad Q=\{(f(x)/x)_{x\in K^*}:\deg f\le2\},
```

including the zero polynomial. Both are $A(8,3)$ arrays by the evaluation argument and symbol scalings. Their intersection is $A$, since $xg(x)=f(x)$ at eight points for two quadratics implies equality of the polynomials, forcing $g$ to have degree at most one. Thus $P\setminus A$ and $Q\setminus A$ give 648 words each in $W(A)$, exhausting it by the table.

For each triple of columns, pair the two words, one from each side, realizing each missed triple of symbols. This gives a bipartite graph on the 1296 words. The punctured parent must choose exactly one endpoint of each edge by the projection condition. The graph is connected. The finite check builds a dictionary from each projected triple to its word on each side, checks that the keys coincide and number 648 on each of the 56 column triples, and joins the equal keys. Starting at the lexicographically first word and repeatedly adding all neighbors reaches all 1296 vertices. There are 36,288 edges. No edge is counted twice since a nonzero polynomial $Xg-f$ of degree at most three cannot have four roots.

There is also an algebraic check of connectivity. Write a vertex on the first side as $u+vX+aX^2$, $a\ne0$. For a three-set $`S\subset K^*`$ with elementary symmetric functions $`s_1,s_2,s_3`$, the corresponding neighbor is

```math
                   (u-as_2)+(v+as_1)X+as_3/X.
```

Subtracting the two words and multiplying by $X$ gives $a\prod_{x\in S}(X-x)$. Following this edge and returning on a three-set $T$ with symmetric functions $t_j$ changes $a$ to $`a s_3/t_3`$. Taking $T=zS$ can reach any nonzero leading coefficient since cubing permutes $`K^*`$.

To connect all vertices with fixed $a$, take $`S=\{1,2,3\}`$ and $`T=\{1,5,7\}`$ in the integer encoding. Their symmetric triples are $(3,2,6)$ and $(1,6,6)$. Thus $`s_3=t_3`$, $`t_2-s_2\ne0`$, and $`s_1-t_1\ne0`$. The two-step moves using $zS,zT$ translate $(u,v)$ by

```math
              \big(a z^2(t_2-s_2),\,a z(s_1-t_1)\big).
```

Adding and subtracting the moves for $z,-z$ gives translations on the two individual axes. These span $K^2$ additively since the nonzero squares include $1$ and $i=(1-i)^2$. Hence all first-side vertices are connected, as are their neighbors.

The choice therefore alternates along paths and is exactly one whole side. The involution $v(x)\mapsto x v(1/x)$ preserves $A$ and interchanges $P,Q$. We may take the punctured parent to be $P$ with distinguished fiber $A$.

## 4. Recovering a deleted coordinate without a linearity assumption

The deleted column could a priori define an arbitrary partition of the polynomial vectors. The following argument controls it.

Suppose the punctured array is $R_s(T)$ and a column is appended retaining strength $s$. Identify a row with its coefficient vector $c\in K^s$. For a fixed new symbol let $g(c)$ be its zero-one indicator. For every nonzero vector $h$ whose polynomial vanishes on $s-1$ evaluation positions, each affine line in direction $h$ has exactly one element of this fiber. Indeed, on that line the $s-1$ positions are constant. The nine new symbols must be distinct.

Use one representative of each nonzero direction by scaling the last nonzero component to one. Use the same normalization for hyperplane normals $b$. Whenever $b\cdot h=0$ for one of the directions above, each hyperplane $b\cdot c=t$ splits into $9^{s-2}$ parallel such lines. Hence

```math
 H_b(t)=\sum_{c:\ b\cdot c=t}g(c)=9^{s-2}
```

for every $t$. Write $E$ for the set of normals for which there is no such $h$.

For fixed $z$, sum $H_b(b\cdot z)$ over all normalized normals. The term $g(z)$ is counted $(9^s-1)/8$ times. Any other $g(c)$ is counted $(9^{s-1}-1)/8$ times, by counting normals annihilating $c-z$. Subtraction gives

```math
  9^{s-1}g(z)=\text{constant}+\sum_{b\in E}H_b(b\cdot z),
```

where the constant is independent of $z$. This is an identity over the integers.

Here are all exceptional normals, with $e_j$ the coordinate vector for coefficient $c_j$. To reproduce the test, list $`h=(a_0,\ldots,a_{j-1},1,0,\ldots,0)`$ for $`0\le j<s`$ and every choice of the $a_i$. Retain those with exactly $s-1$ zero evaluations on $T$. From the full list of normals discard each $b$ for which any retained $h$ has zero dot product with $b$.

| $s$ | $T$ | Normals | Retained directions | $E$ |
|---:|:---|---:|---:|:---|
| 3 | $`K^*`$ | 91 | 28 | $`e_0,e_2`$ |
| 4 | $K$ | 820 | 84 | $e_3$ |

For an algebraic verification of this table, let $L$ be the functional with coefficient vector $b$. For $s=3$ put $M=L$. For $s=4$ fix $x\in K$ and put $M(p)=L((X-x)p)$. In both cases exceptionality requires

```math
 M((X-y)(X-z))=A-B(y+z)+Cyz\ne0
```

for distinct $y,z$ in a set of size eight, respectively $`K^*`$ or $`K\setminus\{x\}`$, with $(A,B,C)=(M(X^2),M(X),M(1))$. If $AC-B^2\ne0$, the solution $z=(By-A)/(Cy-B)$ is a permutation of the projective line. At most two of the eight inputs map outside the set, and at most two are fixed, since $Cy^2-2By+A$ is a nonzero polynomial. This contradicts exceptionality. Therefore $AC=B^2$.

For $s=3$ this says $`b_2 b_0=b_1^2`$. For $s=4$ the identity

```math
 (b_3-x b_2)(b_1-x b_0)=(b_2-x b_1)^2
```

holds for all nine $x$. Comparing coefficients gives $`b_3 b_1=b_2^2,\ b_3 b_0=b_2 b_1,\ b_2 b_0=b_1^2`$. In either case $b_0=0$ leaves just the leading-coefficient normal. Otherwise division by $b_0$ gives evaluation at $`b_1/b_0`$. An evaluation at a point of $T$ annihilates a polynomial with $s-1$ chosen roots including that point. Every evaluation off $T$, including infinity, is exceptional by the root bound. This proves the table.

For $s=3$ in §3, one fiber is already $c_2=0$. Each indicator is constant on that whole plane, with value either zero or one. In the identity the only potentially varying term there is $`H_{e_0}(c_0)`$, so it too is constant. Thus each fiber depends only on $c_2$. For $s=4$ the displayed identity immediately gives dependence only on $c_3$. In each case a fiber has size $9^{s-1}$ by the projection property, hence consists of precisely one level of the leading coefficient. A permutation of the new symbols recovers the leading coefficient itself.

This proves that every $A(9,3)$ is equivalent to $`R_3(K^*\cup\{\infty\})`$, and hence to $R_3(K)$. Indeed, use $X^2 f(1/X)$ to reverse the coefficients, invert the nonzero arguments, scale evaluations accordingly and send the infinity coordinate to zero.

## 5. The last two steps

Any $A(10,4)$ shortens to $A(9,3)$, which we can now normalize to $R_3(K)$. The search of §2 gives

```math
 |W(R_3(K))|=5832=9^4-9^3.
```

Every cubic with nonzero leading coefficient gives an outside word by the root bound. They already account for all 5832 possibilities. The parent needs every one of them, so its puncturing is $R_4(K)$. The second line of the normal calculation in §4 shows that **every** $A(10,4)$ is equivalent to $R_4(K^+)$.

Finally any $A(11,5)$ would shorten to this last array. The same search gives

```math
                        W(R_4(K^+))=\varnothing .
```

For clarity, these are the numbers of surviving prefixes, starting at length zero, in ascending encoding order of the arguments with infinity last.

| Shortening | Counts at successive lengths |
|:---|:---|
| $`R_2(K^*)`$ | 1, 9, 81, 648, 3888, 13608, 18144, 5832, 1296 |
| $R_3(K)$ | 1, 9, 81, 729, 5832, 29160, 23328, 29160, 11664, 5832 |
| $R_4(K^+)$ | 1, 9, 81, 729, 6561, 52488, 209952, 157464, 104976, 52488, 0 |

**Independent check of the finite evaluation counts.** For $R_s(T)$ on finite points, translating by a codeword sets the first $s$ entries of an outside word to zero uniquely. Its next entry must be nonzero and can be scaled to one. These operations preserve the agreement condition. Each normalized word gives $8\cdot9^s$ original words, with unique translation and scale. Enumerate the free tail of $0^s1$ and keep a word $w$ exactly when

```math
 \sum_{x\in S}\frac{w(x)}{\prod_{y\in S\setminus\{x\}}(x-y)}\ne0
       \qquad\text{for every } S\subseteq T,\quad |S|=s+1.
```

The sum is the leading coefficient of the interpolant of degree at most $s$ by the Lagrange formula. Vanishing is precisely an agreement with a polynomial of degree less than $s$ on $S$. This second test has at most $9^5$ tails in each case. It gives 2, 1, 1 survivors for $`(s,T)=(2,K^*),(3,K),(4,K)`$ respectively, confirming 1296, 5832 and 52,488 before infinity.

One can also see why the last 52,488 prefixes fail. They are exactly the evaluations of $aX^4+bX^3+\cdots$ with $a\ne0$, by the root bound and their count $8\cdot9^4$. The cubic interpolating this quartic on a four-set $S$ is obtained by subtracting $a\prod_{x\in S}(X-x)$, so its leading coefficient is $b+a\sum_{x\in S}x$. Translating a fixed four-set by $t$ changes its sum by $4t=t$ in $K$. Every symbol proposed at infinity therefore gives a fifth agreement with some extended cubic.

This contradicts the need for $8\cdot9^4$ outside words. Together with §1 it proves $\mathcal N(9)=10$.

**Coding consequence.** The maximum length at alphabet size nine is 10 for each fixed strength $2,3,4,5$, allowing nonlinear codes. Strength five was just proved. For strength four, an eleventh coordinate on $R_4(K^+)$ is impossible by §4. The only previously exceptional normal $e_3$ is now annihilated by the direction given by $X(X-1)$, which vanishes at $0,1,\infty$. With $E$ empty a fiber indicator would be constant. For strength three, extending $R_3(K)$ first forces the leading coefficient by §4 since the additional argument 0 removes $e_0$ via $X(X-1)$. A further coordinate is impossible since $X$ vanishes at $0,\infty$ and eliminates $e_2$. At strength two, for a fixed row each column supplies eight other rows agreeing there, disjoint across columns, so there are at most $80/8=10$ columns. The evaluation construction attains all four lengths.

## Appendix. Alternative verification of coverage of the fifteen cases

This section gives a separate derivation from the four-plane theorem. It can be omitted when using the direct class count.

### Completing the two missing columns

On the 81 rows of an arbitrary $A(8,2)$, join two distinct rows when they agree nowhere. Each row has $80-8\cdot8=16$ neighbors. Call the nine rows of a fixed column value a line. Two lines from different columns meet in one row.

For adjacent rows $x,y$, the sets of 64 other rows agreeing with each of them have intersection size $8\cdot7=56$, by choosing distinct agreement columns. They have $79-128+56=7$ common neighbors. For nonadjacent distinct rows, omit each other from their agreement sets. The remaining sets have size 63 each and intersection size $7+7\cdot6=49$, counting the seven other points on their common line and intersections off it. They have $79-126+49=2$ common neighbors.

The neighborhood of any $x$ induces a 7-regular graph on 16 vertices. Nonadjacent pairs within it have at most one common neighbor there, since they already share $x$. Three pairwise nonadjacent vertices would have closed neighborhoods in this induced graph with union of size at least $3\cdot8-3=21$, impossible. Hence the eight nonneighbors of any vertex there, excluding itself, form a clique. This saturates their degrees, and the other eight form a second clique.

Consequently every vertex of the original graph lies on exactly two cliques of size nine, and every edge belongs to exactly one. There are $81\cdot2/9=18$ such cliques. Their intersection graph is 9-regular and triangle-free. Indeed a triangle would require three distinct pairwise intersection points, forming a triangle in the original graph. Every such triangle lies in one clique by the neighborhood description, contradicting uniqueness on edges. For any adjacent pair in the intersection graph the two neighborhoods are disjoint independent sets of size nine. Hence this graph is $K_{9,9}$.

Each part thus gives a partition into nine cliques, and the two partitions meet one another in singletons. Each clique uses all nine symbols in each original column. Labeling by the two partitions extends the array to $A(10,2)$. In that array each pair of rows agrees exactly once. Adjoin one new point per column to all its lines and a single line $B$ through the ten new points. This is a projective plane of order nine by the line and row intersection properties. The original array is obtained by marking $B$ and the unordered pair of points of $B$ corresponding to the added columns, then using the rule of §2. Isomorphic marked planes give equivalent arrays.

### Checking all marked lines

The field plane has a single orbit on these markings. In the three-dimensional vector model, take representatives of the two marked points as the first two vectors of a basis, spanning the marked line, and extend the basis. A change of basis identifies any two markings. In affine coordinates $(u,v)$ the retained directions can be taken to have equations $u+xv=\text{constant}$, $`x\in K^*`$, giving **F**.

The program checks the block sizes and pairwise intersections of H, D and U. There are 91 blocks of size ten on 91 points, each two meeting once. No pair of points occurs twice and $91\binom{10}{2}=\binom{91}{2}$, so these are projective planes. For each proposed point permutation below it checks bijectivity and that the images of all blocks are blocks. Thus no assumption on the full automorphism groups is required.

* For H encode a point $9x+y$ as $v=(a,b,c,d)$ with $x=a+bi,\ y=c+di$. For a five-tuple of integer point labels $`(p_0,\ldots,p_4)`$, use the affine map $`v\mapsto p_0+\sum_{j=1}^4 v_j p_j`$ in these four ternary coordinates, numbering the components from one. Take $(78,50,60,68,33)$ and $(12,44,52,20,30)$. Map each point at infinity by the direction of the image of its line through the origin.
* For D use the induced permutations on H blocks.
* For U use the maps on triples $(x,y,z)\mapsto(y,z,x)$, $(x,y,z)\mapsto(x+y,y,z)$, and componentwise $a+bi\mapsto a+b(1+i)$. Normalize each output to the index of the unique listed $p$ such that the output equals $`(\tau(p_j,t))_{j=1}^3`$ for some $`t\in K^*`$. The 728 products are checked to be distinct.

Starting at each representative in the table, repeatedly apply the generators to the block and its two marked points, keeping the pair unordered. Reached sets are checked disjoint and exhaustive among $91\binom{10}{2}=4095$ markings per plane. The sizes in table order are

| Plane | Sizes |
|:---|:---|
| H | 40, 5, 3240, 810 |
| D | 405, 3240, 90, 360 |
| U | 78, 312, 78, 117, 702, 2808 |

The four planes are pairwise nonisomorphic, since their complete lists of possible array signatures $(I,J)$ are disjoint by §2. The four-plane theorem now establishes exhaustiveness independently of the six-MOLS count.

## Reproduction

Run `python3 verify_all.py` in the deliverable directory. The script uses standard-library Python and exact integers, checks all 252 lower-bound projections by elimination over $K$, and rejects optimized mode. Replacing the quartic coefficient at infinity by the cubic coefficient is a negative control. It fails on 14 projections. The recorded output is the unedited standard output of the verifier. The equivalence, shortening, coverage arguments and the hyperplane count are proved above.
