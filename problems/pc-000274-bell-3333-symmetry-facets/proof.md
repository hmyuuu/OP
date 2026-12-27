# PC-274 · A sharp symmetry bound and 147 facet classes

`Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver`

## Result and scope

Write a Bell inequality as a nonnegative slack $F$ on deterministic assignments. Say that it **separates outcomes** if, at each of the six settings, for each pair of distinct outcomes, some choice of the other five outputs makes the two slack values different. This property is independent of the coefficient convention. It excludes unused settings and inequalities obtained by treating two outcomes of any setting as a single outcome.

Let $G$ be the full group of setting and independent outcome permutations and party exchange, and let $s$ be the order of a facet's stabilizer in $G$, including the identity.

**Theorem.** Consider the local polytope in the full affine space of normalized no-signaling tables. Among its facets that separate outcomes, **exactly 147 classes have $s\ge5$**. They contain **68,514,336 labeled facets**. The largest possible $s$ for any facet separating outcomes is **24**, attained in a single class. Every other outcome-separating class outside the list has at least **839,808** labeled images.

| $s$ | Classes | Images per class | Labeled facets | Classes admitting exchange | Classes with a marginal component |
|---:|---:|---:|---:|---:|---:|
| 6 | 68 | 559,872 | 38,071,296 | 58 | 37 |
| 8 | 63 | 419,904 | 26,453,952 | 51 | 62 |
| 12 | 11 | 279,936 | 3,079,296 | 10 | 8 |
| 16 | 1 | 209,952 | 209,952 | 1 | 0 |
| 18 | 3 | 186,624 | 559,872 | 3 | 0 |
| 24 | 1 | 139,968 | 139,968 | 1 | 0 |
| **Total** | **147** | | **68,514,336** | **124** | **107** |

Exchange may be accompanied by relabelings. The marginal count uses the uniform centered decomposition defined below. In particular, the calculation permits marginal terms throughout.

**Limits.** The theorem leaves open the classes separating outcomes with $s\le4$ and the classification of facets with indistinguishable outcomes. It gives neither the unrestricted facet list nor the separate 200,000,000-class lower bound. Labeled images do not count as inequivalent classes.

## Reading the list

Run `python3 verify_all.py` with standard Python 3.10 or newer and assertions enabled. It uses one thread, integer arithmetic, and no input files. `verification_output.txt` contains the full stdout. The last table before `PASS` is the list of representatives. Each row starts with seven integers giving the class number, $s$, tight assignment count, maximum slack, number of simultaneous shift elements in the stabilizer as defined in Section 6, number of exchange elements and number of settings with a marginal component. The remaining 49 integers specify a $7\times7$ matrix $C$ in row-major order.

For each party use the indices $`*,00,01,10,11,20,21`$ where $xa$ denotes setting $x$ and outcome $a$. For Alice's deterministic string $`u\in\{0,1,2\}^3`$, let $`e_*(u)=1`$ and $`e_{xa}(u)=[u_x=a]`$. Use $v$ for Bob. The inequality on the requested full tables is

```math
 C_{**}+\sum_{xa} C_{xa,*}p_A(a|x)+\sum_{yb} C_{*,yb}p_B(b|y)
 +\sum_{xa,yb} C_{xa,yb}p(a,b|x,y)\ \ge 0 ,
```

where the sums use the six nonstar indices. Each marginal is the sum over the remote outcome at any fixed remote setting. Applying $G$ to the printed inequalities gives precisely the family in the theorem.

For example, the unique class with stabilizer order 24 has the following representative.

```math
\begin{pmatrix}
4&0&0&-2&0&0&-2\\
-1&-2&-1&2&1&2&1\\
-1&-1&-2&1&2&1&2\\
-3&4&2&1&-1&1&2\\
-3&2&4&2&1&-1&1\\
2&-2&-1&-1&-2&-1&1\\
2&-1&-2&1&-1&-2&-1
\end{pmatrix}
```

It has 81 tight vertices and maximum deterministic slack 6. The verifier checks the matrix entry by entry.

## 1. The slack cone

The homogeneous rows are $e(u)\otimes e(v)$. The seven one-party functions are independent by evaluating at $222$ and the six strings differing in one position. Thus their products have rank 49. Normalization and no-signaling allow reconstruction of every omitted entry by taking marginal differences and the total, so the affine dimension is 48. The verifier independently builds the equalities on the 81 cells and obtains rank 33. The 729 different deterministic assignments give vertices since a convex combination equal to a deterministic table must agree on every unit entry.

Let $E$ be the 49-dimensional space of functions $F(u,v)=e(u)^T C e(v)$ and $K=E\cap\mathbb R_{\ge0}^{729}$. For $`F\in K\setminus\{0\}`$, it defines a facet exactly when the homogeneous rows with $F=0$ have rank 48. Equivalently it spans an extreme ray of $K$. Indeed at rank 48 every nonnegative summand vanishes on the tight rows and is proportional to $F$. At lower rank we can perturb in both directions along a second function vanishing there, taking the step small enough at all positive entries. Normalize an extreme ray to relatively prime integer slack entries. Such a representative exists by the rational rank test. The group permutes entries, so preserving the facet is exactly preserving this vector.

For clarity, `extract` sets $`C_{**}=F(222,222)`$. Let $u^i$ be the string changing just the digit specified by $i=xa$ from the baseline $222$ to $a$, and define $v^j$ analogously. Then $`C_{i,*}=F(u^i,222)-C_{**}`$, with the analogous formula for $`C_{*,j}`$, and $`C_{ij}=F(u^i,v^j)-C_{i,*}-C_{*,j}-C_{**}`$. Agreement on these 49 independent evaluations determines the form on the full space.

The constant, the six single-setting centered components and the nine centered pair components give a direct sum in $E$. One obtains them by expanding in the constant and the two zero-mean contrasts at each setting. Each pair component has zero sum in either outcome separately. A single-setting component is the conditional mean of $F$ given that outcome minus the grand mean under uniform independent outputs. It is nonzero precisely when the three conditional sums differ. This definition avoids counting coefficients introduced merely by omitting outcome 2.

## 2. Three restrictions on a stabilizer

Let $W$ be the group on one party's nine setting-outcome labels preserving their partition into three triples. Then $|W|=6^4=1296$ and $|G|=2|W|^2=3,359,232$. Put $S=\mathrm{Stab}_G(F)$ and $P=S\cap(W\times W)$.

**Faithfulness.** If $F$ separates outcomes and is a facet, neither party acting alone can have a nonidentity symmetry. To see this, write

```math
 F(u,v)=c(v)+\sum_x f_x(u_x,v),\qquad \sum_a f_x(a,v)=0 .
```

These terms are unique and are in $E$. A one-sided symmetry moving $x$ to $z$ makes the two functions $`f_x,f_z`$ equal up to an outcome permutation for every $v$. In particular their minima over their own outcomes agree. Replace the coefficients of the two functions by $(2,0)$ or by $(0,2)$. For fixed $v$ the minimum over $u$ is unchanged in both cases since the choices are independent. Both replacements are valid, and their average is $F$. Each drops a setting on which $F$ depends, contradicting extremality. If all settings are fixed, a nontrivial outcome permutation already contradicts separation. The argument works on either party. Thus **both projections of $P$ are injective**.

The next two restrictions apply to a pair of local permutations fixing the settings individually.

* **Order three.** A nonidentity pair of order three moves at least one setting's outcomes on each side by faithfulness. Each moved triple is cycled. A centered interaction between a moved and an unmoved triple vanishes by invariance, since averaging the moved outcome gives zero. So $F$ is the sum of a function of the moved settings and a function of the rest. If both sets are nonempty, both functions are nonconstant by separation. Subtract their separate minima and add the nonnegative sum of the minima as a constant. This decomposes $F$ into nonnegative terms with independent variation, contrary to extremality. Hence **all six triples must be cycled**.
* **Order two.** Suppose just one Alice triple is flipped, and Bob flips the nonempty set $J$. Let $r$ on Alice's flipped triple and $t_y$ on each flipped Bob triple take $+1,-1$ on the interchanged outcomes and $0$ on the fixed outcome. The odd space on each such triple is one dimensional. Expansion in even and odd functions and invariance under the joint flip give

```math
  F=F_0+\sum_{y\in J} c_y r t_y,
```

  where $F_0$ is even under each individual flip. Indeed each term of $E$ uses at most one setting per party, so odd factors can only occur in these pairs. Fix which outputs are in each interchanged pair and all unaffected outputs. Choosing the signs for Bob independently minimizes the sum at $`-\sum_y |c_y|\,|rt_y|`$. Thus $`F_0-\sum_y |c_y|\,|rt_y|`$ is a valid slack in $E$. For each $c_y\ne0$ the remainder $`|c_y|\,|rt_y|+c_yrt_y`$ is $2|c_y|$ times the sum of two distinct joint cell indicators. Those are nonproportional nonnegative slacks. Extremality forbids any such remainder, and if all $c_y=0$ the Alice pair is indistinguishable. Therefore **at least two triples on each side must be flipped**.

The code checks the transport of centered contrasts on all of $W$. For every use of a splitting restriction, `check_split` checks the corresponding identities on a spanning set of invariant event sums. In the order-two case it checks the odd span by exact rank and checks the two-cell identities for both signs.

## 3. Why the finite subgroup search covers every case

By faithfulness, $|P|$ divides $1296=2^4 3^4$, and $[S:P]\le2$. We need only the following subgroups of $S$.

1. If $|P|\ge5$, use an order-eight or order-nine subgroup when the respective order divides $|P|$. Otherwise $|P|=6$ or $12$. For 12, an order-six subgroup suffices if present. In its absence we need the order-12 case with a normal Klein four subgroup and a nontrivial action by a group of order three.
2. If $|P|\le4$ and $|S|\ge5$, use all of $S$, with $|P|=3$ or $4$ and a party-exchanging coset.

Here are details of the elementary finite group facts needed for the enumeration. For order $p^k m$ with $p\nmid m$, let the group act by left multiplication on subsets of size $p^k$. Their number is $m\bmod p$ by taking the coefficient of $X^{p^k}$ in $(1+X)^{p^k m}$ modulo $p$. Some orbit has size prime to $p$, so its stabilizer has order divisible by $p^k$. Its free action by left multiplication on the subset makes the order divide $p^k$. This proves existence of a subgroup of the full prime power order. A finite nontrivial $p$-group has a central subgroup of order $p$ by counting conjugacy classes modulo $p$ and taking a power of a nonidentity central element. Induction on the quotient then gives a normal subgroup of index $p$.

At order 6 or 12 the number of order-three subgroups is $1\bmod 3$. Indeed conjugating them by one of them fixes only itself, as normalizing a different one would give a subgroup of order nine. The number is at most two or five respectively by disjointness off the identity. At order six this yields a normal subgroup of order three. At order twelve, if it is normal, adjoining an involution gives order six. Otherwise there are four order-three subgroups using eight nonidentity elements. The four remaining elements must be the unique subgroup of order four, hence normal. A cyclic group of order four has automorphism group of order two, so an order-three subgroup would centralize it and give an element of order six. For the Klein four group a trivial action would likewise give order six. The remaining action cycles the three nonidentity elements, giving the usual $A_4$ semidirect product.

### Local subgroups and pairings

`subgroups` starts at the identity. To obtain order $n$ by a normal extension of prime index $p$, take each representative $H$ of order $n/p$ and every $i\in N_W(H)\setminus H$ with $i^p\in H$. Form the union of $i^jH$ for $`0\le j<p`$. Keep one representative per conjugacy orbit under all 1296 elements. Conjugating the normal subgroup first shows this procedure omits no required extension. The successive $(n,p)$ are $(2,2),(3,3),(4,2),(6,2),(8,2),(9,3),(12,3)$, with the last restricted to the Klein four base and no element of order six.

| Local order | 1 | 2 | 3 | 4 | 6 | 8 | 9 | 12 restricted |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Conjugacy representatives | 1 | 5 | 4 | 9 | 20 | 7 | 5 | 1 |
| Actual subgroups | 1 | 135 | 49 | 567 | 675 | 459 | 49 | 27 |

A party-preserving subgroup in the search is the graph of an isomorphism $f:H\to K$ by injectivity. Choose both local groups up to independent conjugacy and allow their interchange. The code tries all images of generators having the correct orders, propagates along generator multiplications, and checks bijectivity and the multiplication table. For fixed $H,K$ it removes copies by pre- and post-composition with conjugations in their respective normalizers. These operations only relabel the original problem.

In the exchanging case choose one coset element $(u,v)\mapsto (a v,b u)$ with $a,b\in W$. Conjugating by $(1,a)$ puts it in the form $\tau(u,v)=(v,t u)$ with $t=ab$. Conjugation by $\tau$ normalizes $P$ and sends $(h,f(h))$ to $(f(h),t h t^{-1})$. The two projected groups therefore coincide. A common conjugation now puts that group $H$ in our list. The necessary and sufficient tests are

```math
  t\in H,\qquad f(t)=t,\qquad f^2(h)=t h t^{-1}\quad(h\in H).
```

The first two say $\tau^2\in P$, and the third gives normalization. The code tries every automorphism and every $t\in H$ satisfying them. No assumption that the exchange has order two is made.

## 4. Exact enumeration in each invariant space

For each generated subgroup $U$, partition the 81 joint events into orbits. At a deterministic assignment record, for each orbit, the number of its events that hold. Call the resulting matrix $A$ with 729 rows. Its column space is exactly $E^U$. Indeed raw event indicators span $E$ since they give marginals and constants by summation. Averaging any expression for an invariant function over $U$ writes it as a combination of orbit sums. Each row totals nine. Four bits per entry suffice for a lossless integer encoding.

If two outcomes of some setting give identical rows for every context, discard the entire space. Combine identical matrices, and inside each matrix keep one copy of each different row with the map back to all 729 assignments. An extreme ray of $K$ fixed by $U$ is necessarily extreme in $K\cap E^U$, since any decomposition there is also one in $K$. Thus it suffices to generate all nonnegative rays extreme in this reduced column space and apply the full test afterward.

### Exact double description

Let the reduced matrix have rank $r$. `initial` performs column elimination, using the first independent row positions as pivots. The nonzero pivot columns give a basis diagonal and positive on those positions. Hence with nonnegativity imposed only there, the basis rays generate precisely the initial cone. We keep slack vectors on **all** row positions throughout. Every intermediate cone is pointed and full dimensional in its $r$-dimensional span since the positive constant belongs to it.

At a new row $i$, keep old rays with nonnegative entry. For each old adjacent pair $`w_i<0<v_i`$, add the primitive vector proportional to $`v_i w-w_i v`$. This rule is exhaustive. A new ray on the cutting plane lies in the relative interior of a minimal old face. If the face is contained in the plane, extremality requires it to be one dimensional. Otherwise cutting through its relative interior drops dimension by exactly one, so a genuinely new ray comes from a two-dimensional face with opposite signs. Conversely each such face cuts to an extreme ray.

For two distinct old rays, the equations tight at both specify their minimal common face. The sum of the rays is strict at all other inequalities. The pair is adjacent exactly if no third ray satisfies all those equations, since a pointed two-dimensional cone has two rays and each face is generated by its rays. One can see the latter by slicing by the sum of pivot entries equal to one, which gives a bounded polytope. A common face of dimension two requires at least $r-2$ common tight rows. `dd` first applies this necessary filter, then tests for a third ray using incidence bit sets. `large_common` uses binary carry addition of incidence masks to do the same cardinality filter on many rays at once. Each mask bit represents a different ray.

To save repeated rank tests, `induced_perms` uses independent local centralizers of $H,K$ for a graph and the common diagonal centralizer of $H$ when $\tau$ is present. These commute with the generators, including $\tau$ since $t\in H$. The verifier checks the induced permutations on all preimages and explicitly partitions the generated ray set into orbits. For one representative per orbit it checks projected tight rank $r-1$, reconstructs all 729 slacks from the extracted matrix, tests separation and, when at least 48 zeros are available, computes the homogeneous tight rank in the original space. Only rank 48 passes. The elimination multiplies rows by nonzero integers and divides out common factors, so it computes rational rank exactly.

| Graph order | Exchange added | Graphs tried | After splitting | After separation test on space | Fresh matrices | Projected rays | Separating full facets | Retained centralizer orbits | Classes first encountered |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | no | 114 | 33 | 29 | 29 | 9,967 | 1,024 | 37 | 22 |
| 8 | no | 91 | 29 | 13 | 12 | 2,936 | 208 | 24 | 13 |
| 9 | no | 31 | 5 | 5 | 5 | 459 | 162 | 18 | 3 |
| 12 | no | 1 | 1 | 1 | 1 | 25 | 0 | 0 | 0 |
| 3 | yes | 16 | 8 | 8 | 8 | 22,839 | 10,782 | 192 | 58 |
| 4 | yes | 82 | 56 | 49 | 46 | 9,264 | 1,168 | 146 | 51 |

The 101 matrices give 45,490 rays and 13,344 passing occurrences, with repetitions across projections. There are 417 representatives before the final equivalence test. The last column depends on traversal order.

## 5. Exact equivalence, stabilizers and completion of the proof

For a primitive slack vector form the $9\times9$ integer matrix

```math
 M_{xa,yb}=\sum_{u_x=a,\ v_y=b} F(u,v)
```

using **all three** outcomes. This map intertwines relabelings with block-preserving row and column permutations and transposition. It is injective on $E$. A vector in its kernel is orthogonal to every joint event indicator, and these indicators span $E$. Hence two such matrices are equivalent exactly when the facets are equivalent. Row sums within a setting are three times the conditional sums used to count marginal components, and likewise for columns.

Here is the canonical form used by `canonical`.

1. For a row, sort the entries in each of its three triples, then sort the triples. The resulting signature is invariant under the column group.
2. Within each row block sort rows by signature, then sort blocks by their ordered lists of signatures. Enumerate all ways to break ties at both levels.
3. For each such row order sort the actual column vectors inside each block and then sort the three blocks. Take the least resulting tuple over the row orders and both orientations $M,M^T$.

Relabeling the input simply permutes the admissible choices. Every candidate comes from an actual relabeling, so equality of keys is sufficient as well as necessary. Within each column block the three vectors are distinct, and the three unordered blocks are distinct. A tie would give a nonidentity one-sided symmetry. This is also checked directly. Thus each row order and orientation gives a unique sorting permutation of the columns. The number of transformations attaining the chosen key equals the stabilizer order, since the set of transformations carrying the input to that matrix is a coset of its stabilizer. The signature restrictions exclude none of these transformations because the output has the required signature order.

As a second count, `stabilizer` tries both orientations and every one of the 1296 row permutations, matches the unordered column blocks to the original and then matches columns inside each block. For every match it checks the explicit transformation on all 729 slack entries. The counts agree class by class.

The resulting 147 keys give the first table by orbit-stabilizer, each orbit having $3,359,232/s$ elements. The number of classes with respectively $0,1,\ldots,6$ nonzero centered single-setting components is $(40,0,5,1,11,8,82)$. The 107 classes with at least one such component account for 48,988,800 labeled facets. The 124 classes admitting some party-exchanging symmetry account for 57,596,832 labeled facets.

Sections 2–3 guarantee that every qualifying facet is carried to one of the searched invariant spaces. Section 4 finds all qualifying rays in them. Conversely each retained facet separates outcomes and is fixed by the tested subgroup of at least six elements. The equivalence calculation removes repetitions exactly. This proves the census. Any remaining facet separating outcomes has $s\le4$, hence at least $3,359,232/4=839,808$ labeled images, and cannot exceed the exhibited maximum stabilizer. $\square$

## 6. Overlap with two specified symmetry families

These comparisons test membership up to **full** relabeling.

* The subgroup simultaneously permuting the three settings on both sides, with outcomes unchanged, is one of the tested graphs. For that exact subgroup the projected dimension is 12. Of 1,002 projected rays, 36 give outcome-separating full facets, all in a single class of order 12. This class has 279,936 labeled images.
* Let $d$ add $1\bmod 3$ to the outcome of every setting on both sides. Its conjugates are the $2^6=64$ pure shifts independently choosing either cycle on every triple. Conjugation by independent outcome permutations realizes all choices. By the stabilizer calculation 34 classes have such elements, two each, and together these classes have 16,936,128 labeled images. They exclude the preceding class. Counting pairs of a labeled facet and a fixing shift, every conjugate occurs equally often. Thus exactly $2\cdot16,936,128/64=529,254$ labeled facets in the theorem are fixed by the specified $d$. This also exhausts outcome-separating facets fixed by $d$ with stabilizer strictly larger than $\langle d\rangle$, since such an order is a multiple of three greater than three.

This leaves **112 classes and 51,298,272 labeled facets** outside both families. The [community issue 1291](https://github.com/OpenRSI-Foundation/physics-commons/issues/1291) is described in the supplied problem dossier as covering the simultaneous setting group and the shift with enlarged stabilizer, including lifts. I used that description for the scope comparison. I could not retrieve the issue or its code directly. The membership counts above are independent computations. Being outside those two families makes no claim about absence from larger partial catalogs.

## 7. Checks and relation to prior work

The verifier includes negative controls. A single joint cell is a facet but fails separation. Single-party positivity has projected homogeneous tight rank one in the one-dimensional marginal projection and full tight rank 42, so it fails the full test. Reversing cell positivity or adding a strictly positive constant is rejected. A square checks that diagonal pairs do not create rays. Explicit set intersections check the bit-count implementation. Lowering the constant in the order-24 example by one gives minimum slack $-1$. Scaling and an exchange combined with local permutations preserve the normalized class. The catalog check rejects removal, duplication, a perturbed entry, and substitution of a valid facet outside the family.

**Literature comparison.** The following are comparisons of scope. The computation imports no earlier list.

- [Collins–Gisin (2004), Eq. (42)](https://arxiv.org/pdf/quant-ph/0306129#page=7) provides $I_{3333}$ in a family of inequalities. As a concrete check, `cg_example` implements its negative in the convention above, putting the party with marginal penalties $2,1,0$ on rows. It separates outcomes, has 123 tight vertices of homogeneous rank 48, maximum slack 4 and stabilizer order two. It therefore illustrates a genuinely excluded case.
- [Bancal–Gisin–Pironio (2010), Secs. 2.1–2.2](https://arxiv.org/pdf/1004.4146) give the symmetry projection principle and explain why a projected facet can fail to lift. The present use of that principle is standard. The additional step here is the coverage argument over possible stabilizers, including twisted party exchanges.
- [Avis–Imai–Ito](https://arxiv.org/abs/math/0601375) study triangular elimination and symmetries of cut facets. The [two-party Bell application with Sasaki](https://arxiv.org/pdf/quant-ph/0505060) concerns two-valued measurements. Its large class count does not furnish the ternary milestone in this problem.
- [Cope–Colbeck, Sec. IV F](https://arxiv.org/pdf/1812.10017) report 21,170 classes here. [Jesus–Zambrini Cruzeiro](https://arxiv.org/pdf/2212.03212) give complete lists for several other scenarios, including $(3,2,3,3)$ and $(3,3,3,2)$ in their settings-first notation. [Liu et al., Appendix H](https://arxiv.org/pdf/2310.10600) report a tally-based lower bound of 4,801,183 classes from a partial list.
- Among recent preprints, [Staufenbiel (2026), Sec. 5.2](https://arxiv.org/pdf/2604.22859#page=4) reports over $1.29\times10^8$ classes by adjacency sampling, stopped for memory use. [Faleiro et al. (2026)](https://arxiv.org/pdf/2603.17030) study inequalities built from outcome equalities. [Zambrini Cruzeiro–Gisin (2026)](https://arxiv.org/abs/2611.37893) bound the number of indispensable settings on one side. Neither restriction is the joint separation and stabilizer condition used here.

The contribution claimed here is the exhaustive classification under these two conditions and its sharp stabilizer bound. I have not established priority for any individual inequality or compared the representatives against every sampled class.

