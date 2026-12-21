# Review of Physics Commons #4507 · PC-90514

**Recommendation — accept the partial result with a prior-work correction.** I found no gap in the coefficient proof, the integer certificate or the two real-weight extensions. Neither criterion covers unrestricted four-terminal components. There is a close uncited predecessor that changes the description of what is new.

[Issue #4507](https://github.com/OpenRSI-Foundation/physics-commons/issues/4507) by Denis Titov, submitted 2026-12-21 at 09:59:16 UTC. I reviewed the [pinned directory](https://github.com/DTitovAI/physics-commons-research/tree/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal) at `12ef77969f63ace277d4323d47e055dba0e76ab7`. References to the author's files below use that version. The local `review.md` is this independent report.

## Priority and scope

[Schubr, *Connection events in weighted random forests and a conjecture of Çiçeksiz and Ravichandran*, ed. 1](https://research.luminaryoddities.org/LO-2026-0651/v/1) is dated December 16. The [Zenodo record](https://zenodo.org/records/25314800) was created December 17, before this submission. I opened the [paper](https://research.luminaryoddities.org/LO-2026-0651/v/1/files/Connection_Events_Random_Forests_ed1.pdf) and checked the following overlap.

* Theorems 1.1–1.2, p. 2, give the coefficient result at exterior component size **three** and its all-four-neighbors real-weight version. They already allow arbitrarily many components, independent weights, cyclic interiors such as triangles, and $K_{4,n}$ with extra marked edges.
* Lemma 2.1 and §§3–4, pp. 5–9, already use the partition product, pairs of forests, separation of the constant term, parallel and low-degree reductions, a local rank bound, replacement at rank one, a finite product check, and the three-terminal real-weight reduction. Schubr bounds the rank of a **nonzero** score by five. Titov bounds the rank of a **negative** score by four, contracts doubled incidences to the core as well, and groups several rank patterns in the same test.
* The added range is real. Arbitrarily many disjoint exterior copies of $K_4$ with every incidence to the four marks have exterior size four, and no choice of one extra vertex covers their internal edges. They also defeat the earlier small-core three-neighbor criterion since any untouched clique still sees all four marks. Conversely, $K_{5,n}$ with the marks in the five-side has an exterior star of order $n+1$, outside the size-four criterion for $n\ge4$. The five-side covers every edge. The same examples admit fully independent variables.

**Requested edit.** Cite [Schubr's size-three theorem](https://doi.org/10.5281/zenodo.25314800) in the issue's earlier work, `proof.md` L18–20 and the author's `review.md` L5–8. Describe the advance as increasing three to four and adding the five-vertex cover containing the marks. Credit the shared proof devices. The predecessor appears in the [official card data](https://openrsi.foundation/openrsi-physics/data/commons/p/4525.json) under `PC-090514`, even though the proposal's best-known summary omits it. The paper does not subsume the full result. I found no evidence from this overlap about the author's development process.

**Duplicate search.** I searched open and closed Physics Commons issues by both forms of the ID, #3807, the problem wording, “arboreal gas”, “Conjecture 6.2”, coefficient and connectivity terms, and checked the proposal and submission comments. Related solutions [#782](https://github.com/OpenRSI-Foundation/physics-commons/issues/782), [#1016](https://github.com/OpenRSI-Foundation/physics-commons/issues/1016) and [#1068](https://github.com/OpenRSI-Foundation/physics-commons/issues/1068) concern edge inclusion. That sign bounds a different quantity. Web searches for the conjecture, closure correlations, four-terminal components, vertex covers and the exact predecessor title led to the paper above. I also checked the [Luminary catalog](https://research.luminaryoddities.org/list/math/probability), [Purbhoo](https://arxiv.org/pdf/2612.21051), [Tang–Zhang](https://arxiv.org/pdf/2611.11993) and [Ayyer–Linusson–Ravichandran](https://arxiv.org/pdf/2509.18788). I found no earlier solution with the full size-four or marked five-cover conclusion. This is a scoped search, with no claim of global priority.

## Primary-source audit

I opened the sources directly. The four cited PDFs agree in byte counts and SHA-256 with the retrieval records in `trace.jsonl`. The hashes and replay results are in `verification_output.txt`.

| Source and location | Checked implication |
|---|---|
| [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90514), [catalog data](https://openrsi.foundation/openrsi-physics/data/commons/p/4525.json), [proposal #3807](https://github.com/OpenRSI-Foundation/physics-commons/issues/3807) | The card's title and statement match the recorded strings. The proposal body matches the trace digest. The target uses unrooted acyclic subsets, distinct marks, independent positive weights, and no conditioning. The four-cycle illustration in #3807 gives 15 forests, edge marginal and joint counts 7 and 3, and connection counts 8 and 5, hence $-4/225$ and $11/225$. |
| [Çiçeksiz and Ravichandran, §6, pp. 33–35](https://arxiv.org/pdf/2610.00549#page=35) | Conjecture 6.2 is the pointwise statement. Item 1 after Conjecture 6.3 gives the coefficient strengthening. Proposition 6.1 uses sufficiently large common weight with the graph after deletion connected. |
| [Schubr, *Closure correlations of matroids*, ed. 5](https://zenodo.org/api/records/25029196/files/Closure_correlations_ed5.pdf/content), pp. 2–4, 14–15, 18 | Equations (1)–(2) have exactly the category determinant used here. Theorem 1.5 is coefficientwise for multigraphs through ten vertices, including loops. Corollary 1.7 is pointwise. Its proof adds marked edges even when parallel. Definition 9.1 and Theorem 9.2(a) impose a common bulk edge weight and one scale per marked endpoint. |
| [Astra, Claude and Carbon, directed by Igor Kortchemski, Hexagon v1](https://hexagonmath.org/pdf/2612.02026v1), pp. 1–4, 10 | Theorem 1.3 gives $`D T_{\rm conn}\ge X_{12}X_{13}+X_{12}X_{23}+X_{13}X_{23}`$ for the five three-terminal weights, including zero activities. It follows from Theorem 3.1 with exactly three terminals. The second inequality of Theorem 1.5 gives the opposite weak sign conditional on no cross-connection. Equality is possible. |
| [Schubr, *Negative edge correlation across a three-terminal forest interface*, ed. 15](https://zenodo.org/api/records/25313022/files/Three_Terminal_Forest_Correlation_ed15.pdf/content), pp. 3–6, 8, 27, 31–32 | Theorem 1.2 treats cover size three even with marks elsewhere. Theorem 1.5(ii) requires at most three neighbors per exterior component and $`\lvert X\rvert+r\le10`$ with $r$ counting distinct triples. Lemma 2.1, §4, Lemma 21.1 and §21.4 give the upper defect bound, construction, linearity and rescaling used here. The size constraint is needed there to finish on ten vertices. The replacement itself has no such constraint. |

I checked the imported statements and their hypotheses. I did not rerun Schubr's full ten-vertex computation or the Hexagon Lean formalization. The independent enumeration below also covers the particular finite cases where the submission invokes Schubr's ten-vertex result. The pointwise extensions use the cited three-terminal inequalities as theorems.

## Line-by-line mathematical checks

Line numbers refer to the [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/proof.md).

**L7–18 — determinant and scope.** With $W=I_{11}$, $U=I_{10}+W$, $V=I_{01}+W$ and $Z=\sum I_{ij}$, expansion gives $`ZW-UV=I_{11}I_{00}-I_{10}I_{01}`$. The empty forest ensures $Z\ge1$ at nonnegative weights. The theorem concerns this polynomial before specialization. Removing a cover containing the marks leaves an independent set. After deleting just the four marks, any remaining edge meets the fifth vertex, so the claimed star and isolated vertices are exactly the possibilities up to parallel copies. Both bipartite examples have the required placement of marks.

**L20 — finite input.** Adjoin two new labeled edges $01,23$. The graph order is unchanged. Deleting both leaves exactly the original sampling ground set, and adding either to a forest creates a cycle exactly when its endpoints were joined. The marked edges can be parallel to original ones. This transfers the coefficient conclusion of Theorem 1.5 itself.

**L24–29 — ordered score.** Each exponent is 0, 1 or 2 by multiaffinity of each factor. For a fixed monomial the colors distinguish the ordered factors, so no global factor of two occurs. The displayed $D$ gives $+1$ on $(11,00)$, $-1$ on $(10,01)$ and zero elsewhere. In the negative case red misses the second pair and blue the first. Both forests therefore disconnect core vertices.

**L31–33 — contraction.** A doubled edge $uv$ is forced once per forest. In each color contracting it preserves components and subtracts one vertex and one edge, so the cycle excess is unchanged. Lifting uses the original labels of the remaining edges and restores $uv$. At most one endpoint is in the core, so no core labels coalesce. A loop with positive required exponent kills the whole term. Parallel labels of total exponent $k$ multiply the merged coefficient by $`k!/\prod_i k_i!`$, since the merged variable is their sum. For $`k>2`$ the coefficient vanishes. These observations also cover a cycle of forced edges and incidences that become parallel only after contraction.

**L34–37 — low degree and termination.** Work on the surviving support after merging parallel incidences and contracting doubles meeting the exterior. Isolates have one choice. A leaf is pendant in either color. With two distinct neighbors, the two opposite-color choices both delete as leaves. The monochromatic choices correspond bijectively to the two colors of a single replacement edge, including the case where that edge creates a cycle. Thus the result is twice the deleted coefficient plus one suppressed coefficient. A new parallel class can be merged again. A doubled core edge splits into two labeled singles with exactly two legal opposite-color assignments, requiring the stated half factor.

Each reduction before the final splitting decreases the number of exterior vertices or the number of labels. An exterior–exterior contraction stays in one component. Absorbing a vertex into the core can split its former exterior component. Suppression can link exterior neighbors only within their old component, and under a cover both neighbors are core vertices. The hypotheses persist. Double splitting is a final representation of core labels, so it creates no reduction loop.

**L41–51 — gluing and rank.** Pad pieces with missing core vertices as isolates and treat coincident representative edges as distinct copies. A forest with $s$ exterior vertices, $b$ core vertices, partition $p$ and $c$ components missing the core has $s+r(p)-c$ edges. When two forests glue, exterior-only components persist separately and the core partition is $p\vee q$. Substitution into edges minus vertices plus components gives $r(p)+r(q)-r(p\vee q)$. Zero is equivalent to acyclicity, independent of representative trees. This argument iterates since a cycle can never disappear under further gluing. Apply it separately to each color.

Summing the edge counts yields $`d=m-2s+c_R+c_B`$ for the surviving colorings, with $m$ counting all occurrences after double splitting. Each color of a negative state has at least two core blocks, so $d\le 2(b-2)$. Rank one means a unique pair block in just one color. Swapping colors preserves multiplicities and total rank, making the rank-one distribution a nonnegative sum of the six (or ten) complete one-edge distributions. No assertion about other ranks is needed.

**L55–57 — five-cover proof.** Use the order of the graph *after reductions*. At order at most ten use the finite result. Otherwise enlarge the cover to five if necessary. Each of at least six exterior vertices is a star with $k\ge3$ singly used incidences and minimum total rank $k-2\ge1$. Enlarging a cover can move edges into the core and leaves degrees of all remaining exterior vertices unchanged. Every direct single costs one. A negative state has budget six, forcing exactly six degree-three stars, no direct edges and rank one in every star. Summing those rank-one choices replaces the stars by six labeled edges on five vertices, with any parallel copies allowed. The finite theorem applies to the entire sum for every such graph. All omitted surviving terms score at least zero.

**L61–64 — constant and active terms.** For each piece write $`F_i=a_i e+R_i`$ with $e$ the pair of discrete partitions and $a_i\ge0$. The coefficient is the sum over subsets $S$ of

```math
\left(\prod_{i\notin S} a_i\right)D\left(\prod_{i\in S} R_i\right),
```

where $D$ acts linearly. No subtraction of an uncontrolled score occurs. Empty $S$ gives zero. At one active piece one may restore its constant because $D(e)=0$, giving a coefficient on at most eight vertices. With five or more active pieces every surviving product has rank at least five. With four, only four rank-one factors need checking, hence ordinary edge products suffice. The constants **must** remain as multipliers of smaller active sets.

**L65 — three active pieces.** The possible rank patterns at total at most four are $(1,1,1)$ and permutations of $(2,1,1)$. The former reduces to three ordinary edges. In the latter, a contributing rank-two factor needs $m\le2s+2$ and the other two become two labeled core edges. Repetition is allowed. Summing the entire rank-two part against both full edge distributions gives exactly the second family of local tests.

**L66 — two active pieces.** If one has $`m>2s+2`$, its least possible rank is at least three. With the other factor of rank one, replace only the latter by edges. Keeping *all* of the former is legitimate since it has no constant and the resulting coefficient on at most $4+s\le8$ vertices has the finite-input sign. Higher ranks of the other factor give total rank at least five. This also covers two dense pieces. Otherwise each factor is in the enumerated family or is a direct edge. Restrict both to ranks 1–3. An omitted active term has rank at least $4+1$, where a negative score is impossible. This does not license deleting the lower ranks.

**L70–77 — finite proof.** Independently verified below. The code retains some sums of ranks above four, which are harmless. The score of a retained product can depend on cancellations between different total ranks.

**L81–85 — real weights.** A separate network has fresh unmarked internal vertices and meets the rest only at the specified endpoints. A zero- or one-terminal network gives a positive scalar. For two terminals the separated weight $P_0\ge1$ and joined weight $P_1\ge0$ yield the scalar $P_0$ and edge $`P_1/P_0`$. This works even on an arbitrary edge of the starting graph, by reducing the network first.

For three terminals divide by the discrete weight $S_0\ge1$. Write $(1,h,j,k,C)$ in order of the discrete, $12,13,23$ and connected states, $E=hj+hk+jk$ and $\delta=C-E$. Hexagon Theorem 1.3 divided by $S_0^2$ gives $\delta\ge0$. Schubr Lemma 2.1 gives $\delta^2+E\delta\le hjk$. In particular the discriminant of the real nonnegative quadratic in his proof is $4(1+h+j+k+C)(\delta^2+E\delta-hjk)$, so this is the required upper bound.

When $\delta=0$ the triangle alone realizes the state, including zero pair weights. Otherwise $`h,j,k>0`$. The continuous function $t^3hjk-t^2E\delta-\delta^2$ is negative at zero and nonnegative at one. Take a root $`0<t\le1`$. With spoke weights $t^2(hj,hk,jk)/\delta$ the discrete weight is $\nu=1+t^2E/\delta=t^3hjk/\delta^2$. Dividing the three pair products and the triple product by $\nu$ gives $(th,tj,tk,t^2E+\delta)$. Add the triangle with weights $(1-t)(h,j,k)$. The connected weight gains $`[2t(1-t)+(1-t)^2]E`$ from distinct pair types, so it becomes $E+\delta$. Equal pair types in separate pieces would close a cycle. Thus all five normalized weights agree exactly.

The four sums scale by the same $`S_0/\nu>0`$ per replacement (use $\nu=1$ for the triangle alone), and the determinant by the square of the combined factor. In the four-mark case each new center is an exterior singleton and all untouched four-neighbor components have size at most four. In the five-core case every surviving exterior vertex is independent of the others, so that core covers every edge. This proves both extensions even at zero weights. No polynomial substitution preserving coefficient signs is needed or claimed.

## Certificate audit

I inspected [check.py](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/check.py) before execution. I copied the eight pinned files into a newly created disposable directory in `/tmp`, checked all seven manifest entries, and ran `python3 -B check.py` with assertions enabled on Python 3.14.7. It exited zero. `cmp` reported byte-for-byte equality with [checks.txt](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/checks.txt). No third-party file is included in the deliverables.

| Pinned code | Audit |
|---|---|
| L2–33 | Each merge tests equal existing components before uniting them. First terminal indices give canonical block labels, even with unused marks. A four-entry tuple is truthy even for the one-block partition. The split visits every labeled coloring once. The flag test implements the ordered determinant score. |
| L35–60 | Every four-point partition has a representative forest with at most three edges. Rank counts are $(1,6,7,1)$, hence 15 partitions. Squaring the rank polynomial gives $(1,12,50,86,61,14,1)$, and $12+50+86=148$. Block stars realize the partitions. Concatenation keeps multiplicity, and a failed join scores zero. The sparse row action is linear. |
| L62–76 | All simple internal edge subsets of size at least $s-1$ are tried. Repeated reachability passes suffice and the permutation set removes isomorphic copies. The one-vertex edgeless graph is included. |
| L78–91 | Internal degree $a\le3$ makes the lower bound $3-a$ valid without clipping. Terminal neighbor subsets enforce simplicity and the minimum degree. With fewer than two incidences a piece cannot join distinct terminals, so its positive-rank part vanishes. Multiple incidences to just one terminal are harmless. The edge cap is $2s+2\le10$. |
| L93–106 | Normalization uses all 24 terminal permutations simultaneously on all interior vertices. The vector lookup implements an inverse permutation action, which enumerates the same orbit because inverses are included. The six direct edges use four terminal slots each. Multiplicities of identical vectors are immaterial to a universal sign test, and pairs may repeat. |
| L108–112 | The two edges have four color assignments before cycle rejection, even for repeated endpoints. Against a rank-two vector this gives $6\cdot7/2=21$ multisets, with row entries bounded by 4. |
| L113–132 | For the pair test each entry of a signed row is bounded by left mass since $`\lvert D\rvert\le1`$. Each vector has mass at most $2^{10}$ before any projection loss. Every column dot product has absolute value at most $2^{20}$. The biased digits are in $[2^{20},3\cdot2^{20}]$, strictly inside base $2^{24}$. Linearity of the integer sum makes any temporary carries irrelevant. Bit 21 of the final digit detects sign. Subtracting one per digit cannot borrow and then the same bit detects strict positivity. Python precedence parses L125 as `(z & mask) == mask`. |
| L133–136 | Multiset numbers $\binom{8}{3}=56$ and $\binom{9}{4}=126$ are complete by commutativity. Individual copies remain distinguishable in coloring. |
| L138–162 | The two stars and the cyclic interior control agree with direct graph enumeration. The guard runs these before the certificate. The README's instruction to enable assertions matters because `-O` would remove even `assert __debug__`. |

### Independent reconstruction

`verify_review.py` contains no submitted code or data files. Run `python3 -IBS verify_review.py` with Python 3.10 or later. Python 3.12+ gives faster integer dot products. The optional `--pinned-dir DIR` verifies the fixed manifest, files and selected trace consistency without executing them. Both invocations passed. The script uses explicit failures independent of assertion optimization.

* It enumerates labeled internal graphs via all cuts, verifies isomorphism within degree classes for these small orders, and uses a **multiset of four interior-neighbor masks**, one per terminal. It also quotients the remaining automorphisms of the interior graph before computing states. A subset dynamic program computes each one-color forest, paired with its complementary subset. The independent partition lattice comes from recursive block insertion, and joins from minimum-rank common coarsenings with a rank-additivity check.
* It evaluates $`A_R(B_R-B_B)`$, the ordered expansion of $ZW-UV$, with the subscripts denoting colors. The difference from the submitted score is $`A_RA_B(B_R-B_B)`$, which cancels under simultaneous color swap. Every retained distribution is color-symmetric. The 148 ordered states fold to 77 unordered color pairs, including six diagonal states. Off-diagonal basis elements include both orientations. Integer scalar products on this basis need no packing. Symmetry of the bilinear form permits 15,840,006 upper-triangular evaluations, counting off-diagonals twice for ordered totals.
* For an additional equality test I converted each submitted partition to sorted bit masks, serialized each sparse vector as the Python representation of sorted triples of the two partitions and count, sorted the lines, and included a final LF. Both libraries have digest `1b3de1154896088add0820e0f9879a154ed08960b3b19bac5573ce6f825f8afe`. The digest is a cross-check separate from the sign calculation.

| Interior size | Labeled connected graphs | Skeletons | Representatives before extra symmetry | After extra symmetry | Cumulative distinct vectors with direct edges |
|---|---|---|---|---|---|
| 1 | 1 | 1 | 2 | 2 | 11 |
| 2 | 1 | 1 | 7 | 5 | 56 |
| 3 | 4 | 2 | 94 | 39 | 527 |
| 4 | 38 | 6 | 1,166 | 396 | 5,628 |

Exactly one vector is zero. Maximum projected mass is 560. The six direct edges are essential to the stated library count. Seeding only edges incident to terminal 3 reproduces the earlier 5,625 count and loses exactly $01,02,12$. The [author's log](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/log.md) describes the corrected behavior. The [selected trace](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/trace.jsonl) has matching snapshot hashes, latest versions of five files and two matching final-script runs. It does not establish a complete development history.

| Test | Total | Zeros | Minimum | Maximum |
|---|---|---|---|---|
| Ordered truncated pairs, $5628^2$ | 31,674,384 | 2,795,005 | 0 | 10,584 |
| Rank two with two labeled edges, $21\cdot5628$ | 118,188 | 42,689 | 0 | 136 |
| Three direct edges | 56 | — | 0 | 1 |
| Four direct edges | 126 | — | 0 | 4 |
| Reduced five-core multisets, including empty | 288,737 | — | 0 | 3,276 |

There are 28,879,379 strictly positive ordered products. The symmetrized difference product in the [author's review](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/review.md) L14 gives twice the ordered sum by color exchange, so its maximum is 21,168, as reported. I verified these numbers with integers. The auxiliary NumPy experiment itself is outside the pin.

**Additional finite coverage.** For a lone reduced piece the only potentially negative cases have $m-2s\le4$. I extended generation through that bound, including all ranks in its score. For a dense piece with one direct edge, only $m-2s=3$ needs testing. The independent totals were 43,776 single-piece checks and 83,952 dense-piece plus edge checks including all terminal relabelings. All passed. A lone direct edge scores zero.

On a five-vertex core, reduced supports have ten direct edge types of cost one, ten three-spoke star types of cost one, five four-spoke types of cost two and one five-spoke type of cost three. No higher degrees remain after merging. Repeated stars have fresh exterior centers, while repeated direct labels are colored separately. Core doubles are accounted for by their positive rescaling. The coefficients through degree six of

```math
(1-x)^{-20}(1-x^2)^{-5}(1-x^3)^{-1}
```

are $1,20,215,1641,9940,50719,226201$. The verifier tested each such multiset on the 52 partitions of five vertices using the full product. Higher costs cannot score negatively. This includes the small reduced instances and the six-star boundary. Graphs of order four can be padded with an isolated fifth vertex.

### Failing controls

The direct comparator floods the full graph and tests edges plus components against vertex count, retaining parallel multiplicity in the edge count. The following separate invocations of `--mutate` all exited 1 at the intended comparison. The transcript includes the deliberate failures.

| Mutation | Wrong value | Direct value | Witness |
|---|---|---|---|
| `rank2-only` | −1 | 1 | Stars on $012$ and $023$, with different centers |
| `allow-cycles` | 29 | 10 | Submitted triangle and separate star |
| `drop-constant` | 12 | 36 | Interior clique on $4567$ with incidences $40,51$ and direct edges $02,21,03$ |
| `omit-parallel-factor` | 1 | 2 | Forced $40$ and singles $42,02,13,14$, followed by contraction |
| `drop-forced-edge` | 1 | 2 | Same labels, deleting $40$ in place of contracting it |

The star breakdown is $+1$ at $(1,2)$, $+1$ at $(2,1)$, and $-1$ at $(2,2)$. No rank-three correction is needed in this particular example. The triangle and star give a separate test involving rank three. Feeding only the two stars' rank-two vectors to the submitted `packed` routine in the disposable copy also triggered the sign assertion at L125. In the clique example the inactive contribution is 24 and the active contribution 12. Leaf and degree-two identities additionally passed on every one of the 64 simple core supports.

## Editorial disposition

The only material editorial issue is the missing size-three predecessor. For precision, in `proof.md` L43 write “any acyclic coloring with doubled edges already expanded” and in L55 specify the reduced order. In the author's `review.md` L6 describe the conditional sign as nonpositive, allowing equality. These edits leave every inequality and the claimed partial scope intact.

VERDICT: Minor issues only
