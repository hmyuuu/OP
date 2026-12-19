# A 4321-point code in dimension 16 and sharp bounds for adding points to fixed codes

**Scope.** This is partial progress on [Physics Commons PC-90122](https://github.com/OpenRSI-Foundation/physics-commons/issues/1665). Write $c(X)$ for the largest cosine between distinct vectors of $X$. I construct 4321 integer vectors with

```math
0.5052508702590439 < c(X) < 0.5052508702590440.
```

The [proposal's pinned experiments](https://github.com/sultan11th/kissing-number-16/tree/f1e9e3baa423d53a5ee01f816ecb3b59d28cf6b3) report $0.512082177483362$ after relaxation. The new construction removes more than 56.5% of that reported excess over $1/2$. It still has 267600 pairs above $1/2$. Neither a 4321-point kissing arrangement nor an upper bound of 4320 on the kissing number follows.

I also prove sharp obstructions to insertion. For a fixed set $S$ of unit vectors, define

```math
h_S(u)=\max_{x\in S}\langle u,x\rangle,\qquad
\rho(S)=\min_{\lVert u\rVert=1} h_S(u).
```

* For the Barnes–Wall shell, $\rho=1/\sqrt3$. This proves optimality of the proposal's single-vector baseline **with that shell fixed**. All minimizing directions are equivalent under shell symmetries.
* For the signed hyperplane constructions in Section 3 and for every member of [Takhanov's Latin-cube family, Definition 2](https://arxiv.org/abs/2611.00927), $\rho\ge 3/(4\sqrt2)$. This bound is sharp in both families. In either family at most 2048 new unit vectors can be added at cosine threshold $3/(4\sqrt2)$, and this many are attainable. In fact all the allowed directions for a given member have mutual cosines at most $1/2$.

Thus for these families there is a quantitative gap even after allowing the inserted vector to be completely arbitrary. The fixed-set conclusions also yield a necessary amount of motion. If the old directions are each moved through angle at most $\delta$ and a new point is added at threshold $1/2$, the spherical triangle inequality requires $\delta\ge \pi/3-\arccos\rho(S)$.

## 1. Exact near miss

Index 16 coordinates by the binary four-tuples, written as integers 0 through 15. Use $\oplus$ for bitwise addition modulo 2. The 30 hyperplanes $H$ are all solution sets of $a\cdot i=b$ over the binary field for nonzero $a$ and either bit $b$. Let $W$ act on each of the two consecutive two-bit digits by the table $(0,2,3,1)$ in input order $0,1,2,3$. Thus $W$ multiplies both digits by the same primitive element of the field of four elements.

The starting configuration is the odd version of the $480+3840$ construction in [Cohn and Li, Sections 2–3](https://arxiv.org/abs/2411.04916). In these coordinates it has all signed pairs of entries of magnitude 2 and the odd sign patterns of magnitude 1 supported on $H$. To identify the supports with the $4\times4$ description in Section 3 of that paper, label both the rows and the columns by binary pairs. A nonconstant affine function of just one pair selects two rows or two columns. A function varying in both pairs selects two opposite $2\times2$ subarrays after permuting rows and columns. This accounts for the 12 pair supports and 18 square supports.

The all-ones direction is a natural pole since no such hyperplane can carry all plus signs. Adding this direction before moving any points gives $6/\sqrt{128}=3/(4\sqrt2)$. I optimized coordinates shared under affine permutations of the two field digits, minimizing an upper bound on the cosines by sequential quadratic programming. The following simplified integer choices suffice by themselves. No optimality of the numerical search is assumed.

**Pair rows.** For each $`i<j`$ set $d=W(i\oplus j)$. The indices $i,j,i\oplus d,j\oplus d$ are distinct since $W$ has no nonzero fixed point and is invertible. Include the following first two rows once each, and the third row for both orders of $i,j$. The last column fills all remaining coordinates.

| Row | $i$ | $j$ | $i\oplus d$ | $j\oplus d$ | Elsewhere |
|---|---:|---:|---:|---:|---:|
| $++$ | 1 | 1 | 0 | 0 | 0 |
| $--$ | −1000 | −1000 | −1 | −1 | 1 |
| $+-$ | 200004421164663 | −200024226373301 | −2199310765929 | 104898583009 | −1047206091460 |

**Hyperplane rows.** For each $H$ and each sign choice on $H$ with odd number $k$ of minus signs, use the following entries.

| $k$ | Plus | Minus | Outside $H$ |
|---:|---:|---:|---:|
| 1 | 99992786350869 | −107050583995758 | −2000417060459 |
| 3 | 1 | −1 | 0 |
| 5 | 99508351191037 | −100915369873287 | −1161097328756 |
| 7 | 100000306237054 | −101412196992486 | −705945377716 |

For $k=5$ only, at the binary sum of the three plus indices replace the minus entry by $-100000193898026$. This index is in $H$ by affinity and differs from each of the three indices because they are distinct.

**Pole.** Include $(1,\ldots,1)$. The row count is $4\binom{16}{2}+30\cdot 128+1=4321$.

**Finite certificate.** For every unordered pair $x,y$ set $t=x\cdot y$ and $v=(x\cdot x)(y\cdot y)$. All norms are nonzero. Ignore nonpositive $t$ when maximizing. Compare $t^2/v$ by integer cross multiplication. In particular, writing

```math
A=332808514811763493601249082409,\qquad
B=1303707874186124460052667298224,
```

the finite computation gives the following counts.

| Test | Number of pairs |
|---|---:|
| All | 9333360 |
| $`t>0`$ and $`4t^2>v`$ | 267600 |
| $`t>0`$ and $4t^2=v$ | 140280 |
| $`t>0`$ and $`Bt^2>Av`$ | 0 |
| $`t>0`$ and $Bt^2=Av$ | 240 |

The pole paired with each of the $30\cdot 8$ rows of type $k=1$ gives the equality value, directly by the table. Thus $c^2=A/B$. In particular $`c<1`$ proves all rays distinct. The displayed decimal interval follows by squaring its rational endpoints.

The accompanying `vectors.txt` has one integer vector per line. Run `python3 -B -IS -W error verify_all.py` to regenerate the rows internally, compare the file if present and check every pair. The option `--vectors` emits just the coordinate file. As an independent check, the [proposal’s exact checker](https://github.com/sultan11th/kissing-number-16/blob/f1e9e3baa423d53a5ee01f816ecb3b59d28cf6b3/check_kissing.py) on that file reports $0.505250870259044$ rounded upward, attained at rows 481 and 4321, and the same violation count. The verifier also checks a failing perturbation and some finite details of the proofs below.

## 2. An eight-coordinate estimate

Suppose eight nonnegative numbers have largest value $a$, smallest value $m$, pair sums at most 3, and sum $s$ satisfying $s-2m\le 6$. Their sum of squares is at most 9.

Indeed, when $a\le 3/2$, sum $x^2\le (m+3/2)x-3m/2$ over the eight numbers. This gives at most $9-3m+2m^2\le9$. When $a\ge3/2$, the other seven are between $m$ and $3-a$. The same chord estimate bounds the total by

```math
a^2+(3-a+m)(6+2m-a)-7(3-a)m.
```

As a convex quadratic in $m$ on $[0,3-a]$ this is bounded by its endpoint maximum. The endpoint values are $9+(2a-3)(a-3)$ and 9.

Geometrically, suppose a vector $y$ has dot products at most $3/\sqrt2$ with all unit vectors $`(\pm e_i\pm e_j)/\sqrt2`$ in eight coordinates and all sign rows of one parity divided by $\sqrt8$. Its absolute coordinates satisfy these hypotheses. For the sign test, one can align every sign except possibly one at a smallest absolute coordinate. Thus $\lVert y\rVert^2\le9$.

## 3. Signed hyperplanes and optimal insertions

Take the 480 pair vectors with entries $\pm2$ and on each hyperplane take all sign rows of either one prescribed parity, possibly different on different hyperplanes. Normalize by $\sqrt8$. These are kissing arrangements. Two different supports of size eight meet in at most four places, sign patterns on the same support differ in at least two places, and the pair rows have dot product at most 4 with distinct rows before normalization.

Suppose $h_S(u)\le 3/(4\sqrt2)$ for a unit vector $u$. Put $`y_i=4|u_i|`$, so $\sum y_i^2=16$. For each hyperplane the eight-coordinate estimate applied to the restriction of $4u$ to those eight coordinates gives $`Q_H=\sum_{i\in H}y_i^2\le9`$. The complementary hyperplane gives $Q_H\ge7$.

Each coordinate, pair and triple of distinct coordinates occurs in 15, 7 and 3 hyperplanes respectively. Indeed the defining functional must vanish on zero, one or two independent differences, and the constant bit is then determined. Expanding using the first two counts gives

```math
8\sum_i(y_i^2-1)^2=\sum_H(Q_H-8)^2\le30.
```

Set $`D=16-\sum_i y_i=\frac12\sum_i(y_i-1)^2`$, so $0\le D\le15/8$ since $y_i+1\ge1$. Suppose $`D>0`$. Write $\max y_i=1+v$ and $\min y_i=1-w$. In each of the seven hyperplanes through a maximum and a minimum, the sum of the entries minus twice the minimum is at most 6 by the sign test. Summing using the triple count gives

```math
4(1+v)+3(16-D)-10(1-w)\le42,\qquad
v\le 3D/4-5w/2.
```

For $z=y_i-1\in[-w,v]$, use $z^2\le(v-w)z+vw$. Since $16w\ge D$, summation and the last bound give, with $s=w/D$,

```math
2D\le (16w-D)v+wD
\le D^2\left(-40s^2+\tfrac{31}{2}s-\tfrac34\right)
< D^2.
```

The quadratic has maximum $`481/640<1`$. This contradicts $D\le15/8$, proving $y_i=1$ throughout.

Thus all possible insertions are sign vectors divided by 4. On each hyperplane their sign parity must be opposite to the prescribed one, since exact agreement would give a dot product of $8/\sqrt{128}$. Conversely this condition gives exactly $6/\sqrt{128}$ by changing one sign. In binary notation these parity equations, if consistent, have $2^{16-5}=2048$ solutions. Their coefficient rows span the five-dimensional space of affine functions on the binary four-space, since they include all nonconstant affine functions. A nonzero difference of solutions has even weight and cannot have weight two because a hyperplane separates any two positions. Thus their minimum Hamming distance is at least four, proving mutual cosines at most $1/2$. For all odd parities the all-ones row works, proving sharpness.

## 4. The exact Barnes–Wall insertion threshold

For the all-even choice, which is the Barnes–Wall shell by [Cohn, Jiao, Kumar and Torquato, Section 6](https://doi.org/10.2140/gt.2011.15.2235), we can improve the preceding bound. We first describe the needed symmetries in unnormalized coordinates.

1. Affine changes of binary indices preserve the shell. So do coordinate sign flips specified by any Boolean polynomial of degree at most two. Its restriction to a hyperplane has even weight, as each monomial in three binary variables of degree at most two does. On a given affine two-plane these sign flips can prescribe all four signs, using affine coordinates $s,t$ there and the functions $1,s,t,st$.
2. Write the indices as $(p,q)$ in two binary two-spaces. On each of the four blocks of constant $q$ perform the same orthogonal transform with matrix entries $(-1)^{p\cdot p'}/2$. This preserves the shell, as can be checked in the following three cases.

   * A pair row within one block transforms to a pair row. A pair in two blocks gives signs of even parity on each of the two blocks, whose union is a hyperplane.
   * For a sign row supported on two whole blocks, the two block parities agree. An even four-sign pattern is a signed Walsh column before scaling and gives one entry of magnitude 2. An odd pattern differs from a constant pattern in one place. Up to overall sign its image is twice the first coordinate vector minus a Walsh sign column, which has even parity and first entry 1. The image therefore has odd parity. Thus the image again belongs to the shell.
   * Otherwise the support meets every block in two indices $`p_q,p_q+d`$ for a common nonzero $d$. One may choose $p_q$ affine in $q$ by solving the single affine equation for one bit of $p$. If the product of the two signs is $(-1)^{b_q}$, the transformed support is $p'\cdot d=b_q$. The four bits $b_q$ sum to zero modulo two, so they are an affine function of $q$ (the space of such functions has dimension three). Hence the new support is a hyperplane. For the common nonzero difference $d'$ of the two output indices within a block, their sign product is $(-1)^{p_q\cdot d'}$. Its product over all blocks is $+1$ by affinity.

Now suppose $h_S(u)\le 1/\sqrt3$. Work with $z=\sqrt6 u$, so $\lVert z\rVert^2=6$ and all unnormalized shell dot products are at most 4. Choose a shell symmetry maximizing the largest absolute coordinate $a$ of $z$. Such a maximum exists since the shell spans and its symmetry group acts faithfully on a finite set. Move this coordinate to index zero. On any binary two-plane through zero, align the four signs and use the transform above in coordinates adapted to that plane. Its first output on the plane is half the sum of absolute values. By maximality this is at most $a$, so the three other absolute values sum to at most $a$.

Write $b$ for the largest of the remaining 15 absolute values. We have $0\le b\le a$ and $a+b\le2$ from the pair rows. Fix its index $j$. The 14 indices other than $0,j$ split into seven pairs $i,i\oplus j$. By the two-plane inequality each pair of absolute values has sum at most $a-b$ and each entry is at most $b$. Consequently

```math
6\le a^2+b^2+7
\begin{cases}
2b^2 & 0\le b\le a/3,\\
b^2+(a-2b)^2 & a/3\le b\le a/2,\\
(a-b)^2 & a/2\le b\le a.
\end{cases}
```

Indeed the sum of squares at fixed sum is maximized by making the two entries as unequal as allowed. For any fixed $a$, each piece is convex in $b$, so it suffices to check $0,a/3,a/2,a$ when feasible and the cutoff $2-a$ when active. At the first four choices the bounds are respectively at most $4,6,16/3,2$, by $a+b\le2$. At the cutoff, each expression is convex in $a$ between consecutive breakpoints $1,4/3,3/2,2$, already checked. Only $(a,b)=(3/2,1/2)$ gives 6, and equality forces all 15 other magnitudes to equal $1/2$.

Each hyperplane through zero must now have odd sign parity in $z$, or the matching shell row has dot product 5. These hyperplane indicators span all affine functions. In fact they are $1+\ell$ for the nonzero linear forms $\ell$, and three forms $`\ell_1,\ell_2,\ell_1+\ell_2`$ with the first two independent give the constant 1 by summing their indicators. The sign difference from $(-3,1,\ldots,1)/2$ therefore has even parity on every hyperplane. Flipping exactly that difference preserves the shell. This proves equivalence of all equality cases.

Conversely, $(-3,1,\ldots,1)$ has squared norm 24 and maximum unnormalized dot product 8. There are 15 maximizing pair rows, $15\cdot7$ maximizing sign rows through zero, and 15 maximizing sign rows off zero. Hence the optimal fixed-shell cosine is exactly $8/\sqrt{24\cdot8}=1/\sqrt3$, with 135 maximizing pairs involving the added vector.

## 5. All Latin-cube constructions

### 5.1. Coordinates and a two-block bound

Here is [Takhanov's construction](https://arxiv.org/abs/2611.00927) with the axes relabeled. Use four blocks of four coordinates, each indexed locally by $0,1,2,3$. In each block let $C_0$ be the signed coordinate basis, and let $`C_1,C_2`$ be the vectors $(\pm1,\pm1,\pm1,\pm1)/2$ of even and odd sign parity respectively. Let $D_j$ for $j=1,2,3$ consist of the vectors $`(\pm e_k\pm e_l)/\sqrt2`$ for the pair $`\lbrace0,j\rbrace`$ or its complementary pair. Write $C,D$ for the respective unions of the three levels. Each level comprises four orthonormal axes with both signs. Distinct levels in the same union have absolute cross inner products $1/2$, and the absolute inner products between $C$ and $D$ are 0 or $1/\sqrt2$, directly from the coordinates.

Take the following three parts.

* $E$ consists of $C$ in each single block.
* For each pair of blocks $`i<j`$, choose a permutation $\pi_{ij}$ of the three $D$ levels. Take all rows $(d,d')/\sqrt2$ in those blocks from levels $q,\pi_{ij}(q)$ for each $q$. Call this part $Y_{ij}$.
* For each $C$ level $r$, choose a Latin cube $A_r$ on four axes per block. This is a set of 64 words of length four projecting bijectively onto any three positions. For each word, take its four indicated unit axes in the four blocks, with independent signs, and divide the row by two. Call this part $M_r$.

There are $96+6\cdot192+3\cdot1024=4320$ unit vectors. The kissing condition follows from the inner products just listed. For two rows of the same $M_r$, distinct words agree in at most two places and distinct signs on the same word lose at least two units in the sum before division by four. For a common $Y_{ij}$, changing the level changes both levels, while keeping the level allows a positive dot product contribution only on identical signed coordinates of the two-block tuple. Two different $Y$ supports share at most one block. A comparison of a $Y$ row with an $M$ row contributes at most $1/4$ per block, while an $E$ row against either contributes at most $1/2$ in its only block. The $E$ rows mutually satisfy the bound, as do rows from different $M$ levels.

For any two blocks, their two single-block parts and $Y_{ij}$ are isometric to the eight-coordinate set in Section 2. To see this, the orthogonal map

```math
(a,b,c,d)\longmapsto (a+b,a-b,c+d,c-d)/\sqrt2
```

interchanges $C$ and $D$. The three levels are preserved as a partition under this interchange by the orthogonality criterion. Within $C$, any permutation of levels is realizable by orthogonal maps. A single coordinate sign flip swaps $`C_1,C_2`$, and the four-coordinate Walsh transform swaps $`C_0,C_1`$ while preserving $C_2$. Thus after the interchange align the two $C$ level indices in the transformed $Y_{ij}$. The single-block parts and the aligned coordinate levels give all normalized signed pairs in eight coordinates. The other two levels give exactly the even half-sign patterns normalized to unit length.

Suppose $h_S(u)\le3/(4\sqrt2)$. Put $y=4u$, with blocks $y_i$ of lengths $s_i$. Section 2 gives $`s_i^2+s_j^2\le9`$ for every pair. Since $\sum s_i^2=16$, complementary pairs give $`s_i^2+s_j^2\ge7`$. Summing the three pair inequalities through any one index gives

```math
5/2\le s_i^2\le 11/2.
```

### 5.2. A four-dimensional estimate and equality of the block lengths

For $v$ in one block, let $P(v)$ be the sum over the three $C$ levels of the largest absolute projection onto their axes, and $L(v)$ the sum of the smallest absolute projections. We claim

```math
P(v)+L(v)/8\ge (3/\sqrt2)\lVert v\rVert,
```

with equality for nonzero $v$ exactly in the directions $D$.

By the symmetries of $C$ above and signed permutations, take a largest absolute projection over all levels as the first coordinate and order the others so $a\ge b\ge c\ge d\ge0$. The all-positive half-sign projection gives $a\ge b+c+d$. These symmetries preserve $D$, since signed permutations do and the Walsh transform sends every signed pair to a signed pair. Reading off the three maxima and minima yields

```math
P=2a+b+c,\qquad L=a-b-c+d.
```

The cone is generated by $(1,0,0,0),(1,1,0,0),(2,1,1,0),(3,1,1,1)$ with coefficients $a-b-c-d,b-c,c-d,d$. On these generators $8P+L=17a+7b+7c+d$ takes values $17,24,48,66$, respectively. Each is at least $12\sqrt2$ times the length, strictly except on the second ray. The triangle inequality proves the claim, and any vector in $D$ attains equality.

For each block index $j$ the Latin property lets us specify maximizing axes in all three other blocks, then choose all signs favorably. For each $r$ the sum of the four absolute projections is at most $3\sqrt2$ because the corresponding row contains the factor $1/2$ and $y=4u$. Replacing the forced projection at $j$ by the minimum and summing over $r$ gives

```math
\sum_{i\ne j}P(y_i)+L(y_j)\le9\sqrt2.
```

Average these four inequalities with weights $p_j$ equal to $1/9$ each plus an additional $5/9$ on one shortest block. Since $`p_i\ge(1-p_i)/8`$, the block estimate implies

```math
\sum_i(1-p_i)s_i=\tfrac89\sum_i s_i-\tfrac59\min_i s_i\le6.
```

Write $`\delta_i=s_i-2`$ and $`\epsilon=2-\min_i s_i`$. Then $`\sum\delta_i=-\sum\delta_i^2/4`$, so the last inequality gives $5\epsilon\le2\sum\delta_i^2$. If $`\epsilon>0`$, at most three deviations are negative, their total absolute value is at most $3\epsilon$, and the sum of positive deviations is no larger. Thus

```math
\sum_i\delta_i^2
\le 3\epsilon(\max_i\delta_i+\epsilon)
\le 3\epsilon(\sqrt{11/2}-\sqrt{5/2})
<\tfrac{12}{5}\epsilon,
```

a contradiction. Hence all $s_i=2$, and equality holds in every block estimate. We have proved that $`u=(d_0,d_1,d_2,d_3)/2`$ with $d_i\in D$.

### 5.3. Which directions work and how many are there?

Let $q_i$ denote the $D$ level of $d_i$. The single-block rows have dot product at most $1/(2\sqrt2)$ with $u$. The two-block rows meet the threshold exactly when $`\pi_{ij}(q_i)\ne q_j`$ on every edge, in the sense that the maximum on a permitted edge is $3/(4\sqrt2)$ and on a forbidden edge it is $1/\sqrt2$. Indeed a matched level contributes a maximum of 1 before the common factor $1/(2\sqrt2)$, and a mismatched one contributes $1/2$.

Each $d_i$ has absolute projection $1/\sqrt2$ on two axes of each $C_r$ and zero on the other two. Call the former two high. In $M_r$, a word permits a maximum dot product equal to its number of high positions times $1/(4\sqrt2)$. Thus the remaining test is that no word is high in all four positions. Three high positions can always be prescribed. In particular the threshold cannot be decreased.

We now count the possible directions. Use binary arithmetic in the rest of this section. For each axis $x$ of $C_r$ and each $j=1,2,3$, define a bit $f_{r,j}(x)$.

* On coordinate axes the bit is 0 on indices $0,j$ and 1 elsewhere.
* For either half-sign basis, take the representative with positive first coordinate. The bit indicates a negative sign in position $j$.

For a fixed $r$ these are the three different partitions into two pairs. Any two bits give a bijective labeling by binary pairs. The sum of all three bits is constant, equal to 0 for $r=0,1$ and 1 for $r=2$.

For $`d_i\in D_{q_i}`$ the high axes satisfy $`f_{r,q_i}(x)=b_{ir}`$ for a bit $b_{ir}$. The possible triples $`(b_{i0},b_{i1},b_{i2})`$ are the four even-parity triples, each specifying one axis of $`D_{q_i}`$ up to sign. To see this, write $\sigma$ for the bit indicating opposite signs on the two nonzero entries of $d_i$. Support on $0,q_i$ gives $(0,\sigma,\sigma)$ and complementary support gives $(1,\sigma,1+\sigma)$.

Fix a tuple $q$. For each $r$, the multiplicities of the sixteen four-bit patterns $`(f_{r,q_i}(x_i))_i`$ on $A_r$ sum to 8 on any two patterns differing in a single bit. This follows by projecting onto the other three positions, with two axis choices each. If the all-high pattern is absent, these multiplicities must alternate between 0 and 8 along edges of the binary cube. Equivalently, for some constant $c_r$,

```math
\sum_i f_{r,q_i}(x_i)=c_r\quad (x\in A_r),\qquad
\sum_i b_{ir}=1+c_r.
```

Conversely these equations exclude every all-high word. Given the first equations, the second ones have solutions in even-parity triples exactly when $`\sum_r c_r=1`$. If so there are $4^3$ choices, as the fourth triple is determined by the first three. The four signs give an additional factor of 16, for 1024 directions per successful tuple.

Two distinct successful tuples must differ at every block. Otherwise subtract their first equations for one basis. The sum of at most three functions on distinct positions is constant, forcing each function to be constant by the Latin projection property. But two different partition bits have nonconstant sum. Three successful tuples would therefore use all three levels in each block. Adding their first equations gives zero for the sum of the three constants at each $r$, since the sum of the three partition bits is constant and appears four times. Summing further over $r$ contradicts $`\sum_r c_r=1`$ for each of three tuples. This gives the upper bound $2\cdot1024=2048$.

In fact every successful direction attains the threshold on exactly 240 old points. In each $M_r$ there are $4\cdot8$ words with three high positions by the multiplicities above. The signs are forced in those positions and free in the last, giving 64 rows. Each $Y_{ij}$ has two choices of levels matching on exactly one side. There is one maximizing signed axis on that side and four choices on the other, giving eight rows per edge. The total is $3\cdot64+6\cdot8=240$.

For distinct tuples, each block dot product between the $d_i$ of two directions is at most $1/2$. For the same tuple, if any axis changes then at least two axes change by the bit sum equations. These blocks give zero dot product. If only signs change then at least one block gives $-1$. In all cases the two unit directions have inner product at most $1/2$.

Finally, on every edge swap levels 1 and 2 and fix 3. In each $A_r$ label the axes by $`(f_{r,1},f_{r,2})`$ and require the sum of the four labels to be $(1,1)$. This is Latin since any missing label is determined uniquely. Both constant tuples $q_i=1$ and $q_i=2$ pass the edge test and have $c_r=1$ at every level. Hence all 2048 directions occur together. This completes the sharp fixed-configuration result.

## Comparison with prior work

The proposal gives the numerical benchmark and a search for an extra point near the unchanged Barnes–Wall shell. The rigidity results of [Cohn, Jiao, Kumar and Torquato, Proposition 6.1](https://doi.org/10.2140/gt.2011.15.2235) and [Takhanov's Theorem 2](https://arxiv.org/abs/2611.00927) concern infinitesimal motions preserving the kissing inequalities. Here the fixed-set arguments address insertion and quantify the obstruction, while the explicit 4321-point construction allows the old points to violate those inequalities. [Cohn and Li](https://arxiv.org/abs/2411.04916) use odd signs and related binary codes for extensions in higher dimensions. All the bounds and constructions above concern dimension 16. The comparison is to the stated proposal baseline and makes no claim of global optimality for the near miss.
