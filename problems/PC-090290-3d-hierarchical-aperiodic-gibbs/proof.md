# A hierarchical finite-range model in dimension three

## Claim and scope

Here is a proposed affirmative solution of [PC-90290](https://github.com/OpenRSI-Foundation/physics-commons/issues/2863). The table is specified by a terminating integer algorithm. It is extremely large. No search through that table is needed in the proof. The auxiliary finite checks do **not** constitute a computer verification of the theorem.

Use the sup metric unless specified otherwise. A box $B_s(v)$ has integer sites at distance at most $s$ from $v$. Write $`B_s=B_s(0)`$. For the alphabet below the energy is one per site with at least one mismatching incident bond. Thus there is just one table on the translates of the seven-site star (Euclidean diameter 2). There is a unique invariant minimizing probability $\nu_0$. Every $y$ in its support has trivial period group. For every such $y$ and all sufficiently large finite $\beta$ the construction gives an extreme DLR probability with

```math
\sup_v \Pr(X_v\ne y_v)\le 2\exp(-\beta/4).
```

The sufficient threshold used below is $K^{500}$, where $K$ is the integer returned via the table search in Section 1. No uniform assertion over changes of the table is intended.

[Miękisz and Taati, §§4–6](https://arxiv.org/abs/2512.24436v2) ([journal](https://doi.org/10.1007/s10955-026-03727-7)) use a noisy update in four dimensions. Their blank trajectory also minimizes energy. Indeed, for **any** everywhere-defined translation-invariant deterministic finite-alphabet local update, spatially constant inputs give a map of a finite set into itself. A cycle gives a fully periodic minimizing trajectory for the zero/one update-error Hamiltonian. [Van Enter, Miękisz and Zahradník, §2](https://arxiv.org/abs/cond-mat/9711206) ([journal](https://doi.org/10.1023/A:1023299916107)) use infinite-range interactions and an inverse perturbation argument. Here we use one fixed table. The construction draws on the self-simulation and hole repair ideas of [Durand, Romashchenko and Shen](https://arxiv.org/abs/0910.2415). The additional counting requirement below is motivated by the strict boundary property of [Miękisz, §2](https://arxiv.org/abs/2611.16685).

The proof has two parts. The first builds a tiling in which local observables have **exactly constant sums** after a bounded number of extra substitutions. The second integrates cleanly separated islands in increasing order of scale. The constant sums control the change of the log partition functions already accumulated at smaller scales. The estimates use real conditional probabilities throughout.

## 1. The finite table

Here and below $`[m]=\{0,\ldots,m-1\}`$. A type $t$ consists of a nonempty subset $D_t$ of $[4]$ and six binary functions $b_{t,j}$ on $D_t$, one for each signed coordinate direction $j$. Extend the functions by zero off the subset. Search in order of increasing $n\ge 12$, with $K=2^n$, $M=K/8$. At each $n$ search the maps $`T:[K]^3\to\{\text{types}\}`$ lexicographically (coordinate order $x,y,z$, then membership bits and function bits in order $+x,-x,+y,-y,+z,-z$, arguments increasing, $`0<1`$). Use the first map passing the tests below, breaking any witness ties lexicographically. The alphabet consists of

```math
p=(q,d),\qquad q\in[K]^3,\quad d\in D_{T(q)}.
```

On the edge from $(q,d)$ to $(q',d')$ in positive direction $i$, require $q'=q+e_i\bmod K$ and $`b_{T(q),+i}(d)=b_{T(q'),-i}(d')`$. A mismatch means failure of either test. This specifies every energy including for illegal neighborhoods.

In a $K$-cube with coordinates fixed to their positions $u$, split the cube into $8^3$ copies (subcubes of side $M$) indexed by $c\in[8]^3$. Call this large cube a block. Enumerate the internally legal contents of each copy, checking just its internal bonds. Test the following finite conditions.

1. In each copy these contents can be bijectively indexed by the alphabet $p$. Across an internal copy face the two contents match exactly for equal indices. Across the outer face to the corresponding copy of the next block they match exactly for indices satisfying the original edge rule. Write $S(p)$ for the block with all copies indexed by $p$.
2. The sites within one lattice step of the outside of $S(p)$ (the outermost layer) are fixed independently of $p$ at the intersections of faces. On a single face they are determined by the **outgoing color** of $p$ there. This color is $`(q+e_i\bmod K,b_{T(q),+i}(d))`$ on a positive face and $(q,b_{T(q),-i}(d))$ on a negative face.
3. For each position $u$, the data digit $d_u$ of $S(q,d)$ there is a function either of $q$ alone or of $(T(q),d)$ alone. For fixed $q$ the histogram of $(T(u),d_u)$ over the block is independent of $d$.

Here is pseudocode spelling out the finite search. For a position with a fixed grid coordinate, one can enumerate just its digit. A histogram uses one counter for each type and each of the four possible digits. An equality test for a function of fewer inputs is a test for constancy on each fiber.

```text
for n = 12, 13, ... :
    enumerate all K^3-tuples T of the 65^4 - 1 types in order
    for each such T:
        P = list of its alphabet letters
        for each c in [8]^3:
            W[c] = all digit words in copy c passing the internal bond checks
        skip T if any length(W[c]) differs from length(P)
        for each tuple of 512 permutations ordering the W[c]:
            assign word number j in every copy to P[j]
            test condition 1 for every face and every pair of letters
            test conditions 2 and 3 on the assembled blocks for all letters
            if all tests pass: return n, T, ordered W
```

The type count follows by choosing absent or one of 64 tuples for each digit and excluding the empty domain. All tests, including the choices of bijections, are bounded loops at fixed $n$. We give the termination proof in detail because ordinary self-simulation, without the last test, would leave a bulk term in the thermal argument.

### 1.1 Implementation by local circuits

A lattice cell can implement any relation on six one-bit ports having one to four allowed tuples, using the type with these tuples numbered lexicographically starting at zero. Unused ports are zero. This includes blank, source, sink, copying, turning, branching, negation, constants, and a Boolean gate with two inputs and one output. A free bit has two choices. A check against a constant has one. Wires use equality. Values at internal sites of a deterministic circuit are unique once its inputs are fixed. Paths use adjacent sites with matching ports. Side-by-side unused ports always match. All of this uses exactly the type list above.

In each copy use the following circuits. A coordinate circuit takes $3n$ free bits $q$, computes $T(q)$, and delivers the bits of $q$ to all six sides, with the increment modulo $K$ on the relevant component at each positive **external** face. Internal faces receive $q$ unchanged. A separate data circuit receives the fixed-length binary description of $t=T(q)$ and has four possible input digits before its check. It checks $d\in D_t$. It sends the two bits of $d$ on internal faces and the respective $b_{t,j}(d)$ on external faces. Use both a bit and its complement on parallel tracks for each data output. Pad to two pairs by constants if necessary. Neighboring faces have aligned pins. Send no other variable information to the boundary. Terminate each output with a straight wire whose last cell has just the incoming and outgoing ports. This gives conditions 1 and 2. In particular, legality of the input digit is checked **inside** each copy. There is no free boundary input.

Here is how to make the data circuit satisfy condition 3. Use sixteen translated, equally oriented panels numbered around a loop. Each accepts two bits $a$ from the preceding panel and passes $a+1\bmod 4$ to the next. Each receives $t$. Each computes the validity bit $`1_{D_t}(a)`$ and all the specified data outputs, including the complementary versions. Gate choices within one copy are identical in the sixteen panels, including the gates giving the final pins. Only the connections **after** the pins vary. At panel zero check the validity bit against one and use the data outputs. At the other panels terminate the validity bit with an identical free sink and the complementary outputs with pairs of identical free sinks. The loop has a unique filling for each $a_0=d$, with $a_j=d+j\bmod4$.

Use four sides of four steps apiece with identical translated two-bit connections for the four steps on each side. For each fixed gate position of a panel, and each fixed position on a connection on one side, the four inputs over four successive panels run through all digits. Consequently their type-and-digit histograms summed over the four are fixed given $t$. The omitted validity sink would have received a one, independently of the allowed $d$. Every remaining pair of output sinks sees a zero and a one. On the selected outgoing paths use straight parallel pairs of equal length with the same types at corresponding positions, again contributing one of each. This proves the histogram assertion. All sites of the coordinate circuit, including delivery of $t$ to the panels, depend only on $q$. All remaining sites depend only on $(t,d)$. In particular the two classes of wires must not share any cells.

### 1.2 Layout and self-reference

We include implementation details establishing that the circuit description above can compute its own type map. Sizes here are existence bounds for the finite search, with no efficiency requirement. The points that matter are that the geometry can be addressed without evaluating any signals and that its local description takes much less time to compute than the number of available simulation steps.

We use the following elementary wiring facts.

* Finite diagrams of bounded degree at most six with assigned distinct pin directions can be laid out on a sufficiently refined three-dimensional cubical mesh in a box, with prescribed separated boundary terminals. Start with short separate stubs. Join their tips in pairs by disjoint polygonal arcs in the interior. To see existence, for each join use small convex balls along a path in the open region and choose intermediate points generically in consecutive balls. Hitting a previous segment excludes a set of volume zero for a generic next point, also for the final segment to a fixed tip. Rational points can be used by positive clearance away from the fixed endpoints. Approximate the arcs in disjoint tubes by axis steps on a fine mesh, deleting loops. Near a gate use the distinct axial stubs. The same argument works with fixed boxes removed and separated pins on those boxes. A binary tree of forks implements arbitrary finite fan-out.
* Fixed bundles of parallel lanes of variable width $O(n)$ can follow a fixed rectilinear path in a tube of width $O(n)$ with a larger constant. For a right angle use nested right angles in the turning plane or translated turns for separation normal to it. One can change the transverse direction of a row of lanes on a straight stretch. For example, along $x$ take lane $j$ from $(0,4j,0)$ to $(L,0,4j)$ by running to $x=4j+2$, moving first in $z$ then in $y$, then continuing in $x$, with $`L>4m+4`$ for $m$ lanes. The old and new straight stretches cannot meet the other bends (take $1\le j\le m$). Signed axes and offsets allow either ordering. Changing spacings or translating a row can also be done by a detour into a separate height $4j$ per lane, with up and down sections at opposite ends. Thus a constant number of ordered ranges of lanes can be carried between separated intervals of pins, including intervals along a computation edge. Start them normal to that edge in disjoint strips and separate the strips before routing. For instance adjacent intervals can first go to different heights, then run out parallel to the edge in distinct planes. All these tests of membership, lane number and turns are comparisons and arithmetic on the coordinates. Spacings can be enlarged by a fixed factor.

For clarity, place the selected panel at the center of the copy. Use straight paired rays parallel to each axis from its face pins to the matching copy face, with the same transverse offsets on opposite faces. Reserve small, separate central patches of the six panel faces for those pins. Choose the loop of panel centers to be a parallelogram with four equal steps on each side, panel zero at one corner. Use generic rational side vectors small enough to stay in the interior. None of the six axial rays then meets the polygon again (choose its plane to contain no axis). Thicken the vertices into small identically oriented cubes. Enlarge the selected rays to accommodate the pin offsets. For the four steps of any one side route the two carry wires by translation of one template. Here are more details on disjointness. Reserve identical incoming and outgoing stubs on each panel away from the ray patches. In disjoint small vertex neighborhoods connect the outgoing stubs to the direction of the next step and the incoming stubs to the direction of the previous step. Design these short approaches in the same local coordinates, reserving all four outgoing and all four incoming possibilities at once. Use a separate fork of geometric paths for the possible continuations of each stub, using only one continuation in the actual wiring. The eight signed approaches can use distinct pins on the neighborhood boundary, even when directions coincide up to sign. Use small separate offsets near the corresponding straight segments. The finite wiring fact applies inside the neighborhoods, avoiding all six reserved rays. Between neighborhoods use disjoint narrow tubes along the steps. This realizes the required translation property, including the closing step. The check and unused sinks are placed immediately beyond identical panel pins with space reserved for them. The inputs for $t$ use other pins. All remaining coordinate wiring can now avoid this finite diagram, using the third dimension. In particular no crossings with a data wire are needed. These choices can be made separately for the finitely many copy indices, with common face pin locations.

Here is a precise way to arrange the size dependence of the coordinate part. Reserve a separate interior box for a space-time circuit of a fixed universal deterministic tape machine. Its program is a binary string $e$ supplied also as data, padded with a length field to a range of $O(n)$ bits. Its other inputs are $n,c,q$. Use $P=n^{100}$ steps and a tape interval of length $4P+O(n)$ centered around the input. Require the program to return to an output range at the input end, with the six coordinate words and type description in consecutive fixed slots, and to freeze after halting. This convention is obtained by retaining a marked origin and using a stationary halt transition. The free sources for $q$ go directly on the initial row. All other initial bits are constants. Unread final outputs are terminated.

For the space-time mesh encode a cell by its tape symbol and a possible head and state. The next value is a fixed Boolean function of three adjacent cells, arbitrarily completed on impossible triples. Split the outputs into three copies for the consecutive successor cells. This gives a rectangular array of constant-size boxes. To implement the connections one may use a horizontal strip of identical boxes between successive rows. Each such box passes the middle word straight on and exchanges the two lateral words with the two neighboring boxes via separate aligned pins, then delivers the three words to the next row. Use blank end inputs and sink the extra outputs. There is room by the first wiring fact applied to each constant template. The initial and final strips are of the same form with sources and sinks or external pins. Thus finding the type of a site in this mesh uses division by fixed box sizes, a finite lookup, and, in the initial strip, possibly reading a bit of $e,n,c$. It never requires a machine step to be evaluated.

For example the whole fixed finite wiring diagram can be drawn first with dyadic box positions, clear tubes and rectilinear tracks, then scaled by $M$ (using sufficiently fine fixed dyadic mesh before scaling). Fixed gates and turns remain single cells with the stretches between them lengthened. Translated approaches and opposite output pins use exactly equal offsets. The $O(P)$-size computation fits inside its reserved box for large $n$. Its output intervals of $O(n)$ pins on the final row can exit through a clear half-box above that row, using the lane construction. Run their bundles through the reserved tubes to the face pins and type distribution tree. The latter has constant size since the type description has constant length. For individual fixed pins spaced on the large mesh use the spacing change described above. Variable bundles can be placed away from the edges of the copy faces and the straight data rays. These conventions require only a fixed list of templates, straight intervals and arithmetic with $n,P,M$ and fixed rational coefficients. In particular, for a site address of $3n$ bits, finding its type outside the computation array requires at most a fixed number of template tests and loops of $O(n)$ iterations over lanes, using elementary integer arithmetic on $O(n)$ bits. Inside the array the division and lookup described above suffice. The construction works with any padded program bits. Rounding is unnecessary on the fixed dyadic mesh for large $n$.

To spell out the diagonalization, fix this drawing scheme and universal machine **before** choosing $e$. There is a program which, given the supplied string, $n,c,q$, locates the physical site $q$ of the entire $K$-cube, determines its copy index from the top bits, and returns the type printed there by this scheme using the supplied string for the program constants. It also outputs the six coordinate words for the input copy $c$. This program is finite, since it only uses the fixed template descriptions just given. There is no call to itself. For any fixed supplied program length the time fits in $P$ for large $n$. For instance the address algorithm with school arithmetic, scanning lanes and input, uses $O(n^6)$ steps on work tapes (the template lists are fixed, and a multiplication or division on $O(n)$ bits takes at most $O(n^3)$ steps). A single tape can scan the used tape intervals per simulated step, with at most quadratic time overhead, and a fixed universal interpreter can do the same, searching a fixed program table per step. Returning and copying output fits in the same generous bound. Take $e$ to be the code of this program. For sufficiently large $n$ it fits, and the computed type is exactly the physical type $T(q)$. This proves termination of the search. In particular using a larger mesh needs no new program. None of the finite search tests requires testing a statement about unbounded computations.

## 2. Local consequences of the table

Call a site bad if its star has energy one, and write $B(x)$ for this set in configuration $x$. On any good box the coordinates give a common grid of blocks. Complete blocks decode uniquely to parent letters and adjacent complete blocks decode to matching neighbors. Conversely substitution on a legal patch preserves matching. In an infinite legal tiling this can be iterated forever. Such tilings exist by taking centered limits of iterated substitutions of any single letter. A period must be divisible componentwise by $K$, and after dividing by $K$ is a period of the decoded tiling. Thus only zero is a period.

We record three estimates. All constants here may be increased. We give loose bounds to make their dependence on the finite table clear.

**Local cancellation.** For any real local function $f$ read on $B_r$, $r\ge1$, there is a constant $c_f$ and a local function $g$ of radius at most $Ar$ such that

```math
g(x)=0\quad\text{if }B(x)\cap B_{Ar}=\varnothing,\qquad
\|g\|_\infty\le A r^3\|f\|_\infty,
\qquad A=K^{40}.
```

The difference $f-c_f-g$ is a sum of first lattice differences of bounded local functions. In particular in a sum over the lattice of the **change** under a finite modification one can use $g$ instead of $f$.

To prove this, write $`Uf(p)=\sum_u f(S(p)_u)`$ first for single-letter functions. By test 3, $Uf$ is a sum of a function of $q$ and a function of $(T(q),d)$. Thus $U^2 f$ depends only on $q$, and $U^3 f$ is constant. Now let $K^m\ge r$ with $m$ least nonnegative. Summing an $r$-local observable over an $m$-block gives a function of the $3^3$ letters around its parent position, by direct substitution. Summing this over the next block gives a single-letter function. Indeed the one-layer collar needed outside that block is determined by its index, by matching outgoing colors and test 2, with the edges and corners fixed. Three further levels give an identical sum on every block of side $L=K^{m+4}$. Divide by $L^3$ to obtain $c_f$. The argument only uses a legal collar of blocks and works on locally legal patches. Single-letter functions at letters without a legal collar can be extended arbitrarily, as all evaluations used in the sum have collars.

On each such block route $f-c_f$ from each site to its lower corner along coordinate paths in coordinate order. The divergence (outgoing minus incoming) equals $f-c_f$ by the zero sum. The flow on any edge is bounded by $`2L^3\|f\|_\infty`$. This defines local edge functions by decoding in a box of radius $100L$ around the edge, using zero if the box is not good. For this locality, at each decoding one loses less than two block widths at either end from rounding and taking a collar, so the total loss through level $j$ is at most $4K^j$ in original units. Overlapping good boxes give the same grid wherever the blocks and collars fit, by unique coordinates and decoding. Subtract this divergence and the constant from $f$ to get $g$. The stated bounds follow from $L\le K^5 r$. This also proves uniqueness of the invariant probability on legal tilings. Existence follows by averaging translates over growing boxes and taking a subsequential limit. The expectation of each cylinder indicator under any such probability is $c_f$, since invariant expectations annihilate differences. More generally, on an arbitrary finite locally matching region, extend its letters arbitrarily to the lattice and sum the identity there. Only sites within $Ar+1$ of the boundary can contribute to the sum of $g$, and the divergence sums to the flux across the boundary. Each boundary site accounts for at most $(2Ar+5)^3$ sites of the first kind. This gives a strict boundary bound for each fixed pattern, also if only occurrences fitting completely inside the region are counted. Since the energies are nonnegative and a legal tiling exists, the invariant minimizers are exactly those probabilities.

**Hole repair.** There is a translation-covariant local rule with the following property, for example with $C=K^{20}$. If there are no bad sites in $`B_{10C^2s}(v)\setminus B_s(v)`$, $s\ge1$, one can change only $B_{Cs}(v)$ and make the whole inner $B_{5C^2s}(v)$ good. The filling agreeing off $B_{Cs}(v)$ and good in $B_{5C^2s}(v)$ is unique. In particular a legal pattern there is left alone.

Here is a more detailed geometric proof, including uniqueness for larger replacement regions. Around a hole of radius $s$ the connected cubical annulus determines the grid. Decode all complete blocks disjoint from the hole, discarding the outer boundary strip. The suspect blocks meeting the hole lie within radius $s/K+2$ in parent units around the block containing the center. Outside that radius plus one, all parent stars are good. Iterate with integer hole radii $s'=\lceil s/K\rceil+3$ until the radius is at most 6. This takes at most $\lceil\log_K s\rceil+1$ steps, with the center always rounded to its containing block. For a hole of radius at most 6, use **one more** grid. In each block at most two consecutive copy positions in each axis can be touched. The untouched copies are connected by faces (the deleted copies are a rectangular corner, edge or interior box of side at most two in each axis). Indeed any point outside the deleted box can move in the other two coordinates to safe coordinate planes, and the safe planes intersect. They determine a common index. Across each block face there is an untouched pair, so the indices match. Replacing the touched copies by the prescribed contents now repairs the pattern, possibly changing good cells as well.

On lifting back substitute the repaired parents. Complete blocks outside the successive holes with unchanged parents agree exactly with their original contents. In original units, the affected region is within $20 K^{\lceil\log_K s\rceil+2}$ of the center, by summing the rounding errors and block widths. At each stage one needs only the blocks and adjoining collars inside the supplied annulus. More explicitly an input outer radius $R$ leaves at least $\lfloor R/K\rfloor-4$ of good outer radius after decoding, which is ample with the stated $C$. In more detail, one may put arbitrary placeholders on undecoded parent sites inside the next hole. Outside that hole the decoded stars are good, as every incident parent pair there comes from two complete blocks. The recursion only prescribes changes within the parent hole plus its repair neighborhood. When lifting, also rebuild any block meeting the old hole, even if its placeholder was unchanged. All these blocks are strictly inside the available domain with complete neighbors. At the interface the parent bonds match, and every unchanged neighboring block is already the substitution of its decoded parent. This shows that no new boundary defect is introduced. The repaired pattern can be kept unchanged near the outer boundary.

For uniqueness compare two good fillings differing only in a box of radius $a$ inside a good box of radius $R\ge 100K^2 a$, with $a\ge1$. The fine grid is identical from the common exterior. Decode on all complete blocks. The parent grid likewise agrees by the common decoded exterior, and so on. At level $j$ the possible differences lie only in blocks intersecting the original difference box, a rectangle of side at most $2a/K^j+2$ in level- $j$ units. The common domain extends to distance at least $R/K^j-4$ from the rounded center. At $j=\lceil\log_K a\rceil$ the rectangle has side at most four and complete enclosing blocks of the next level are available. One untouched copy forces agreement of each whole enclosing block, and substitution gives equality. Take $a=Cs$ for repair uniqueness.

## 3. Removal scales and the third estimate (entropy)

Fix

```math
h=K^{50},\quad D=K^{60},\qquad L_i=D^i,\quad H_i=hL_i,\qquad i=0,1,\ldots .
```

At step $i$ join bad sites at distance at most $H_i$. Remove every component $S$ of diameter at most $L_i$ by the repair above at its lexicographically first site $v$, with $s=L_i$. Call this map $R_i$. The changes are confined to $`B_{CL_i}(v)`$ and the inspection boxes are disjoint. Exactly $S$ disappears from the bad set there. The map is local of radius at most $5H_i$, since the small components can be detected by looking for candidates in $`B_{L_i}(v)`$ and checking their isolation. Let $E_i$ consist of configurations with no component removable at any step $`j<i`$ under the corresponding distance $H_j$. These sets are closed by local detection. Then $E_0$ is the full space and $`R_i(E_i)\subset E_{i+1}`$. Removal never splits an earlier component.

Given $x\in E_{i+1}$ the inverse choices are the following marked centers, with the empty choice allowed at every site.

* A mark specifies $S$ as above, connected at $H_i$, internally surviving every earlier test, and a replacement word on $`B_{CL_i}(v)`$. Require distance greater than $H_i$ from $S$ to $B(x)$, and require that precisely the new bad sites $S$ are created, checked on the changed box plus its one-step collar.
* Distinct marks must have their bad sets at distance greater than $H_i$.

These are exactly the inverse choices by repair uniqueness, independently in their separate boxes. The resulting configuration $w$ belongs to $E_i$. Given $w$ the marks and $x$ are unique. The same insertion rules can be used on arbitrary backgrounds, whether or not they belong to $E_{i+1}$, with no inverse assertion needed. Write $I_i(x,\eta)$ for insertion of the allowed marks $\eta$.

**Entropy estimate.** A nonempty mark has $m=|S|\ge 2^i$. For fixed background and center, the number of such marks of size $m$ is at most $\exp(K^{200}m)$.

Indeed every point of $S$ has at least $2^j$ points of $S$ within $3H_{j-1}$ for $1\le j\le i$. For the induction its $H_{j-1}$ component has diameter greater than $L_{j-1}$. Follow a chain to the first point at distance greater than $L_{j-1}/2$, at distance at most $2H_{j-1}$. The two preceding induction neighborhoods are disjoint since $`6H_{j-2}< L_{j-1}/2`$ (use singletons at step one). This proves the assertion. In particular, writing $N_r$ for the minimum number of radius- $r$ boxes covering $S$, a maximal packing gives

```math
N_{6H_{j-1}}\le m2^{-j}\qquad(1\le j\le i).
```

For the shapes build a spanning tree by merging components at distances $`H_0,\ldots,H_i`$ in order. There are at most $m2^{-j}$ edges first added at step $j$, since each preceding component has at least $2^j$ points by the same argument within it. Record the ordered rooted tree by its depth-first up/down bits and each edge by its level in unary and its three signed offsets in fixed widths for that level. This costs at most $`1000m(1+\log_2 h+\log_2 D)`$ bits, by summing the geometric series.

Here are details on counting replacement words. Use the following record of a partially good configuration. At any site $u$ at distance greater than $10K^j$ from its bad set, one can read the level- $j$ block containing it, its offset inside and the decoded letter. At level zero this is just a letter. This follows by complete-block decoding on the good box, as in Section 2. Within any cube of side $K^j$ with a good $10K^j$ collar all those readings use a single grid, and can be recorded by one offset and at most eight letters. For a site whose distance exceeds $10K^{j+1}$, the next reading determines the preceding one by substitution.

Apply this to the modified configuration inside $`B_{CL_i}(v)`$. All external defects are farther than $`H_i-CL_i`$. Record letters directly within distance $10$ of $S$. For each $j\ge0$ record the readings at the sites whose distances to $S$ are in $(10K^j,10K^{j+1}]$, stopping at the first upper endpoint covering the changed box. For a precise collar convention, partition into ordinary fixed cubes of side $K^j$ and in each used cube take a representative among the recorded sites. The good box of radius $10K^j$ about it covers all the readings needed in that cube with room for the total rounding loss $4K^j$. The selected sites are known from $S$. For the last scale $10K^j\le (C+2)L_i$ if used, so exterior defects cause no difficulty. Repeated substitution recovers the letters. There are at most $(30K)^3 N_{K^j}$ used cubes per scale, costing at most $100(j+1)\log_2 K$ bits apiece. The sum of $(j+1) N_{K^j}$ up to this stopping point is at most $10^6 m$. Indeed for $`j<52`$ use $m$, and on $`52+60(k-1)\le j<52+60k`$ use $m2^{-k}$ by packing for $1\le k\le i$. The last used $j$ is at most $21+60i$. Together these bounds prove the claimed entropy estimate.

## 4. Integrating one scale

We give details of the small conditional probability argument to avoid an assumption of independent errors. All bounds below hold, for example, for $\beta\ge K^{500}$. Put

```math
a=\beta/1000,\qquad b_i=a2^i,\qquad s_i=e^{-500 b_i}.
```

For configurations $x',x$ equal off a finite set use the notation

```math
\Delta F(x',x)=\sum_{u\in\mathbb Z^3}\sum_r
   (f_r(\tau_u x')-f_r(\tau_u x)),\qquad
(\tau_u x)_v=x_{u+v}.
```

Here $F$ denotes a list of local densities $f_r$. All lists below have summable norms times cubed radii, so that this expression converges absolutely. Write $\Delta N$ for the same operation on the bad-site indicator. We construct lists $`F_i=(f_{i,r})_{r\ge 1}`$ with

```math
\mathrm{rad}(f_{i,r})\le r H_i,\qquad
\|f_{i,r}\|_\infty\le e^{-b_i r}. \tag{1}
```

Use $`F_{<i}`$ and $F_{\le i}$ for concatenation. These lists are defined on the full shift.

Assume the earlier lists constructed. For fixed $x$ allow marks of scale $i$ in a finite set $\Lambda$ of centers, empty elsewhere, and give an allowed collection the positive weight

```math
\exp\left[-\beta\sum_{v\in\Lambda}|S_v|+
             \Delta F_{<i}(I_i(x,\eta),x)\right]. \tag{2}
```

The empty collection has weight one. Denote the sum by $Z_\Lambda(x)$. Use the same weight ratios for local changes in infinite collections, taking the relative difference on the two inserted configurations. Allowedness at a center depends on the background and other marks within $3H_i$. The conditional distribution at a center compares each choice to empty, leaving all other marks fixed. We compare kernels only on pairs of compatible environments. No interpolation through incompatible collections is needed.

**One-center estimates.** Inserting one allowed mark of size $m$ changes the $`F_{<i}`$ term by at most $m$. To see this replace each density of radius $R=rH_j$, $`j<i`$, by its local remainder from Section 2 in the difference sum. If $AR\le H_i/4$, every nonzero change is centered within $AR$ of $S$, since the changed sites are inside the repair box and the other defects are far away. Otherwise at most $(20AR)^3$ sites can see the change. Thus an upper bound is

```math
m\sum_{j<i,r\ge1}(20AR)^3 A R^3\,2e^{-b_jr}\le m.
```

This is the step where an ordinary volume estimate would fail. The empty choice has relative weight one. By the entropy bound the conditional probability of the union of all nonempty choices is therefore at most

```math
 \sum_{m\ge2^i}\exp[-(\beta-1-K^{200})m]\le s_i,
```

uniformly with the other compatible choices fixed.

We detail some numerical slack used below. For $r\ge1$, $j\ge0$, factors up to $10^{20}K^{500}(1+rH_j)^{20}$ are bounded by $\exp(b_jr/100)$, by taking logarithms and using $1+j\le 2^j$. For clarity, $`\sum_{j\ge0,r\ge1}e^{-b_jr/2}`$ is at most $`e^{-a/2}/(1-e^{-a/2})^2<1`$ by $2^jr\ge j+r$. Thus after absorbing these polynomial factors and summing, one can still extract a uniform lower bound on $0.49 b_j r$ in the negative exponent. We only need this estimate for fixed powers, never for exponentials in a volume.

If two compatible environments, including backgrounds and all other marks, agree out to distance $`\ell>10H_i`$ from the center, the lists of allowed marks there are the same. In the uncentered expression for the log ratio to empty a term of radius $R$ cancels in the comparison unless $R\ge\ell/4$. Indeed its support has to see both the changed box and the part where the inserted configurations can differ. Its total contribution to the comparison is at most $4(20R)^3 e^{-b_j r}$ in this case. For $`j<i`$ we have

```math
 b_j r\ge (D/2)^{i-j} b_i\,\ell/(4H_i).
```

Summation gives log ratio changes bounded by $`e^{-50 b_i\ell/H_i}`$. Normalizing positive weights with log changes at most $t\le1/2$ gives total variation distance at most $e^{2t}-1\le4t$.

In particular, differences in the environments at sites $u$ influence the conditional at $v$ by at most the **sum** over those sites of

```math
J_i(v-u)=\exp(-300 b_i-10 b_i |v-u|_\infty/H_i). \tag{3}
```

For nearest difference at distance $d\le 11H_i$ use the bound $2s_i$ from the common empty choice. For larger distances take $\ell=d-1$ above. Just the nearest summand suffices. The site $v$ itself is counted for a background difference there. Using the same bound for forced empty versus free at a site costs at most $s_i$ at that site. In the norm $`\|J\|_*=\sum_u e^{6b_i |u|_\infty/H_i}|J(u)|`$ we have $`\|J_i\|_*\le e^{-250b_i}`$, by summing three geometric series using $`|u|_\infty\ge |u|_1/3`$.

**Comparison and limits.** We supply the details of the conditional comparison used here. On a finite union of two sets of free centers, update the same uniformly chosen center in both systems with a maximal coupling of its two conditionals (put the common mass on equal choices). Start with the two prescribed marginals and take a stationary limit of time averages on the finite state space. Marginals are unchanged. The disagreement probabilities $p_v$ then satisfy

```math
 p\le J_i*p+J_i*1_{\{x\ne x'\}}+s_i1_{\{\text{different free sets}\}}
```

on the union, with the exterior disagreements prescribed if using fixed exterior marks. This follows by conditioning on updating $v$ and (3). With empty exteriors extend by zero elsewhere. Iterate the inequality and sum convolutions. The norm above is submultiplicative by the triangle inequality. In particular the effect from changes of backgrounds or free sets outside distance $\ell$ on a single marginal is at most

```math
 e^{-200b_i-6b_i\ell/H_i}. \tag{4}
```

In fact for empty exteriors the kernels multiplying the background and free-set difference indicators are respectively $`\sum_{k\ge1}J_i^{*k}`$ and $`s_i\sum_{k\ge0}J_i^{*k}`$, with the zeroth convolution power the unit mass at zero. Their combined weighted norm is at most $`(e^{-250b_i}+s_i)/(1-e^{-250b_i})`$. For fixed arbitrary compatible exterior marks at distance $`>\ell`$, use $p\le1$ there and the same series starting with $J_i$ for their effect. Finite-volume estimates apply to restrictions with such boundary data, since (2) is used in ratios and emptying the interior is always allowed.

Consequently finite free sets increasing to the full lattice have a unique limit $Q_i^x$. Indeed on any fixed finite set the union bound on the coupled disagreement gives the Cauchy property. The conditional kernels are continuous by the radius tails and the finite hard exclusions. The limit satisfies the finite-set conditional equations, by passing to limits for the ratios with a fixed exterior. These equations determine the limit uniquely by the arbitrary-exterior comparison. Its tail is trivial. Conditioning on any positive-probability tail event preserves those conditional equations and hence gives the same law. The limit varies continuously with $x$ by (4). Taking limits of the finite couplings also gives a coupling for two backgrounds with

```math
 p\le P_i*1_{\{x\ne x'\}},\qquad P_i=\sum_{k\ge1} J_i^{*k},\qquad
 \|P_i\|_*\le e^{-200b_i}. \tag{5}
```

In particular a finite background change results in only finitely many changed marks almost surely. All couplings needed with random backgrounds may be taken measurably. For example couple finite volumes conditionally as above, then take a weak subsequential limit of the joint laws with the backgrounds. Continuity and uniform local convergence give the required conditional marginals, and (5) passes to integrated bounds.

**Constructing the next list.** Order centers lexicographically. Let $\lambda_\Lambda(v,x)$ be minus the log probability of empty at $v$ in (2) restricted to centers in $\Lambda$ up to and including $v$. It lies in $[0,2s_i]$. Adding the centers successively shows

```math
 \log Z_\Lambda(x)=\sum_{v\in\Lambda}\lambda_\Lambda(v,x).
```

There is a limit $\lambda(v,x)$ using the whole lexicographic past, by (4), and it is translation covariant. Put $l_0=0$. For $r\ge1$ define $l_r(x)$ at zero with free set the lexicographic past including zero inside $`B_{rH_i}`$, with $x$ outside that box replaced by a fixed constant letter. Put $`f_{i,r}=l_r-l_{r-1}`$. For $r=1$ use $2s_i$. For $r\ge2$ the derivative bound for $-\log$ on $[1-s_i,1]$ and (4) give

```math
 |f_{i,r}|\le 2e^{-200b_i-6b_i(r-1)}\le e^{-b_i r}.
```

This proves (1) and the sum is $\lambda(0,x)$. For $x',x$ differing on a finite set, (4) bounds differences of the finite-volume increments by a summable exponential of the distance from that set, uniformly in $\Lambda$. Dominated convergence and (1) give

```math
 \lim_{\Lambda\uparrow\mathbb Z^3}
 [\log Z_\Lambda(x')-\log Z_\Lambda(x)]=\Delta F_i(x',x). \tag{6}
```

All functions used to center the next step are therefore translation covariant even though the chosen ordering is directional.

**Change of background and marks.** We make explicit a consequence of (6). Compare $(x,\eta)$ and $(x',\eta')$ with both pairs allowed, with finite background differences and a fixed replacement of a finite word of marks (same exterior marks). Write $w=I_i(x,\eta)$ and $w'=I_i(x',\eta')$. On the corresponding cylinders, restricted to where both choices are allowed, the measure of the primed marks under $Q_i^{x'}$ relative to the unprimed under $Q_i^x$ has density

```math
 \exp\left[
 -\beta(\Delta N(w',w)-\Delta N(x',x))+
 \Delta F_{<i}(w',w)-\Delta F_{\le i}(x',x)
 \right]. \tag{7}
```

Indeed the finite sum of changed mark sizes is the difference of bad counts in parentheses. In finite free volumes containing the changes, (2) gives the formula with the partition-function log difference in place of $\Delta F_i(x',x)$. Admissibility of the alternative given one allowed pair is checked within a fixed finite collar of the changes. All relative sums on the finite changes are bounded continuous functions of exterior marks on this event by (1), with bounds allowed to depend on the finite changes. Thus testing against cylinder functions and using (6) proves the density identity, also for any measurable restriction by equality of measures.

## 5. Infinite volume, local Gibbs equations and extremality

Fix $y$ in the support of the unique invariant minimizing measure. Start with $x_N=y$. For $i=N-1,\ldots,0$ draw $\eta_i$ from $`Q_i^{x_{i+1}}`$ and put $`x_i=I_i(x_{i+1},\eta_i)`$. Take a subsequential limit as $N\to\infty$ in the countable product, filling absent levels with $y$ and empty marks. Compactness here and for the invariant probability above follows by diagonal extraction of finite marginals and the usual consistent-cylinder construction. The local inverse rules and closed conditions give almost surely

```math
 x_i\in E_i,\qquad x_{i+1}=R_i x_i.
```

For every finite $n$, conditional on $x_n$ and all higher levels the lower levels are still given by the successive kernels, since these kernels are continuous on local test functions. In particular all levels and all marks are read from $x_0$. By the one-center estimates, uniformly in the initial height,

```math
 \sup_v\Pr((x_n)_v\ne y_v)\le
 \delta_n:=\sum_{i\ge n}(2CL_i+1)^3 s_i
 \le 2e^{-400 b_n}. \tag{8}
```

The inequality passes to the limit and implies the advertised bound for $X=x_0$.

### Local equations

For a finite change $w\mapsto w'$ write $`R^{[n]}=R_{n-1}\cdots R_0`$. Conditional on $x_n$, a fixed replacement of finitely many letters of $x_0=w$ by another fixed word, restricted to $R^{[n]}w'=R^{[n]}w$, has density factor

```math
                         e^{-\beta\Delta N(w',w)}. \tag{9}
```

Indeed each changed intermediate configuration and mark field differs only in a deterministic finite neighborhood by locality. Partition into word cylinders specifying those changes, including the old and new mark words in the finite neighborhoods. On each piece the transformation on marks is a fixed finite word replacement at each level, with the same marks outside, by the unique inverse description. Conversely any admissible transformed sequence with these words gives the prescribed replacement upon restricting to the corresponding local checks. Apply (7) successively starting at the top, or integrate on the common exterior marks from the successive conditional kernels. More explicitly for fixed upper pairs, (7) changes the measure on one exterior of marks with the specified words, and the same assertion applies to the next kernels for each such exterior. Induction gives the product on any measurable restriction. The log factors telescope, since the top backgrounds agree and $`F_{<0}`$ is empty. This proves (9).

For completeness the restricted transformations exhaust all finite replacements almost surely **in both directions**. For any prescribed finite support inside $B_t$, the differences after $n-1$ removals are inside $`B_{t+5\sum_{j<n-1} H_j}`$, contained in $`B_{L_{n-1}/10}`$ for large $n$. Almost surely $x_{n-1}$ agrees with $y$ on $`B_{20 H_{n-1}}`$ for all sufficiently large $n$, by (8) and the summable union bound. After the replacement the new bad sites in this region, if any, therefore form a single removable component near zero at step $n-1$. Its repair gives back the original pattern by uniqueness, because all the differences are inside the repair box and the original is good throughout the inspection box. If there is no new bad site, use the same uniqueness comparison directly. Other components and their repairs are unaffected by separation. Thus the top configurations agree eventually. This argument applies with either word as starting word. The equality events increase with $n$. Passing in (9) gives the unrestricted density for every fixed replacement. Conditioning on the exterior of any finite set, the ratios of the finitely many word probabilities are exactly the Boltzmann ratios (all weights are positive). Indeed the only affected stars are those meeting the set. This is the DLR specification at inverse temperature $\beta$.

### Extremality

Let $A_0$ be any Borel tail event for $x_0$. Membership is unchanged by finite modifications. For any fixed $x_1$, its inverse image under insertion is invariant under finite changes of the compatible marks, hence has probability zero or one by tail triviality of the mark law. For the tail measurability assertion, first erase the marks in any given finite box, which preserves compatibility. Test compatibility of this erased field and membership after insertion. The resulting exterior event agrees with the desired event on the compatible set. The limsup over growing boxes gives a single tail representative. Its conditional probability is a Borel function of $x_1$ and is unchanged under finite changes of $x_1$, by the finite-disagreement coupling (5). The insertion rules on arbitrary backgrounds let us make this assertion on the whole space. A Borel function unchanged by finite changes is tail measurable, by fixing arbitrary letters on each finite box. Iterating with the event that this probability is one shows that $A_0$ agrees almost surely with an event of $x_n$ for each $n$.

Take two independent copies of $x_n$. Under any coupling of upper states with maximal one-site disagreement probability $p$, (5) gives a coupling of the next lower states with maximal disagreement at most

```math
 p\left(1+(2CL_i+1)^3 e^{-200 b_i}\right).
```

Indeed disagreement at a site requires either the old disagreement there or a changed mark within the replacement radius. The product of these factors over $i\ge0$ is finite. Starting with $p\le2\delta_n$ and coupling downwards shows that the two bottom patterns agree on any fixed finite set with probability tending to one. Each marginal retains its prescribed conditional law given the two initial upper states (use a coupling at each step conditional on the upper pair). For any cylinder event $B$ at the bottom, the difference between $\Pr(A_0\cap B)$ and $\Pr(A_0)\Pr(B)$ is bounded by the probability of disagreement on the support of $B$. Indeed use the indicator read from the first top for $A_0$ and the second bottom for the independent test of $B$. Let $n$ tend to infinity. Independence from all cylinders gives independence from itself. Thus the bottom tail is trivial.

To see extremality directly, in a nontrivial convex decomposition into DLR laws the density of a component relative to the bottom law is bounded. For each finite box that density agrees almost surely with its conditional expectation outside the box, by the common finite-volume conditional laws. Taking the limsup of these exterior versions along increasing boxes gives a tail version and hence a constant. This proves extremality among all DLR probabilities.

Finally (8) is less than $1/2$ at level zero. At every site $y_v$ is the unique most probable symbol, so a period of the probability would be a period of $y$. There are none. Taking $Y=y$ deterministically gives the required coupling.

## Verification scope

Run `python3 verify_all.py` with optimization disabled. The program checks Boolean gate capacity, the four-digit cycle and all domain masks and single-port truth tables (even allowing arbitrary off-domain bits). This suffices for each output pair separately because all joint computations inside a panel are covered by the input counts. It enumerates all rectangular holes touching up to two consecutive copies per axis, checking connectivity and the face bound. It checks integer margins, illustrates the incidence argument on a six-position example, and tests the normalization identity on a two-level gas with exact rational arithmetic. The last two examples are tests of the algebra. Neither is a realization of the model. The negative controls drop the complementary output and the partition correction respectively. The circuit layout existence proof, finite search termination, the estimates for arbitrary scales and the infinite-volume argument are mathematical arguments above. The program does not instantiate the enormous search output or simulate a Gibbs state.

