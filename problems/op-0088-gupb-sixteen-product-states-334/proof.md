# OP-0088: no 16-state GUPB exists in C³ ⊗ C³ ⊗ C⁴

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result and scope

**Theorem.** Let A = B = C³ and C = C⁴. There are no 16 nonzero, mutually orthogonal product vectors
p_i = a_i ⊗ b_i ⊗ c_i such that every nonzero vector orthogonal to all of them is entangled across
A|BC, B|AC and C|AB.

So the answer to OP-0088 is **no**. Together with the known bounds this gives **17 ≤ m_min(3,3,4) ≤ 23**.
The projector construction from a GUPB therefore gives a genuinely entangled subspace of dimension at most 19 here.

- The proof covers all complex vectors. It assumes no symmetry, no real coordinates and no coefficient bound.
- It is computer-assisted. Lemmas 1–9 are proved by hand. They reduce the problem to a finite search on graphs.
  `verify_all.py` runs that search completely, in exact integer arithmetic.
- It does not decide whether 17, …, 22 rows are possible.
- The proof has not been peer reviewed or formalized in a proof assistant.

## Notation

There are 16 rows. For a site X with local vectors x_i, let d_X be the local dimension and D_X = 36/d_X the dimension
of the other two sites. Write y_i for the tensor product of the other two local vectors of row i. Put r_X = 16 − D_X.

| X | d_X | D_X | r_X |
|---|---:|---:|---:|
| A | 3 | 12 | 4 |
| B | 3 | 12 | 4 |
| C | 4 | 9 | 7 |

G_X is the graph on the rows with an edge ij when x_i ⊥ x_j. N_X(i) is the neighbourhood of i in G_X.
Rows are *X-adjacent* when they are joined in G_X, and *X-parallel* when x_i and x_j are proportional.
Suppose from now on that 16 rows with the GUPB property exist.

## Part 1. Structure lemmas

**Lemma 1 (rank).** Let S be a set of rows with span{x_i : i ∈ S} ≠ C^{d_X}. Then {y_j : j ∉ S} spans C^{D_X}.
In particular |S| ≤ r_X.

*Proof.* Take u ≠ 0 orthogonal to all x_i with i ∈ S. If the y_j with j ∉ S do not span, take w ≠ 0 orthogonal to all of them.
Then u ⊗ w is orthogonal to every row and is a product across X. This is a contradiction. A spanning set has at least D_X
elements, so 16 − |S| ≥ D_X. ∎

**Lemma 2 (saturation).** The degrees in G_A, G_B, G_C are exactly 4, 4, 7. Every pair of rows is orthogonal at exactly one site,
so the three graphs partition the edges of K₁₆. The rows outside N_X(i) have linearly independent y_j. The set N_X(i) spans the hyperplane x_i^⊥.

*Proof.* N_X(i) lies in x_i^⊥, so |N_X(i)| ≤ r_X by Lemma 1. Every other row is orthogonal to row i at some site, so 15 ≤ 4 + 4 + 7 = 15.
Equality holds everywhere. This gives the degrees and the partition. Outside N_X(i) there are exactly D_X rows and they span, so they are independent.
For the last claim, suppose N_X(i) spans less than x_i^⊥. Then N_X(i) ∪ {i} still spans a proper subspace and has r_X + 1 rows. This contradicts Lemma 1. ∎

The degree part is the known counting argument [1]. The saturation facts are also derived in the problem package.

**Lemma 3.** Rows i, j are X-parallel if and only if N_X(i) = N_X(j).

*Proof.* Parallel vectors have the same orthogonal vectors. Conversely, N_X(i) spans x_i^⊥ by Lemma 2, so it determines x_i up to a factor. ∎

**Lemma 4.** Two different rows are parallel at no more than one site.

*Proof.* Suppose i, j are parallel at X and Y, and let Z be the third site. Then x_i ⊗ y_i and x_j ⊗ y_j are proportional.
Take k ∈ N_X(i) = N_X(j). By Lemma 2, k is not Z-adjacent to i or j. So i and j both lie outside N_Z(k).
By Lemma 2 their X⊗Y vectors are independent. This is a contradiction. ∎

**Lemma 5 (connectivity).** G_A and G_B stay connected after deletion of any set T of at most 3 rows.

*Proof.* Let X be A or B. Suppose the rows outside T split into nonempty U, V with no X-edge between them.
Fix i ∈ U. Then V misses N_X(i), so the y_j with j ∈ V are independent by Lemma 2. The same holds for U.
A row of U and a row of V are not orthogonal at X, so their y vectors are orthogonal. Hence |U| + |V| ≤ D_X = 12 and |T| ≥ 4. ∎

**Lemma 6 (C³ rule).** Let X be A or B. If i, j are not X-parallel, all their common X-neighbours are X-parallel to each other.

*Proof.* They lie in the orthogonal complement of a 2-dimensional subspace of C³. This complement is one-dimensional. ∎

**Lemma 7 (C⁴ rule).** Let i, j be not C-parallel. Let a, b ∈ N_C(i) ∩ N_C(j) be not C-parallel.
Then every common C-neighbour of i, j is C-adjacent to every common C-neighbour of a, b. In particular the two sets of common neighbours are disjoint.

*Proof.* Put P = span(c_i, c_j) and Q = span(c_a, c_b). Both have dimension 2 and Q ⊆ P^⊥, so Q = P^⊥ in C⁴.
Common neighbours of i, j lie in P^⊥ = Q. Common neighbours of a, b lie in Q^⊥. These are orthogonal.
A nonzero vector is not orthogonal to itself, so no row is in both sets. ∎

## Part 2. The graphs G_A and G_B

An *A-class* is a class of A-parallel rows. By Lemma 3 it is a class of rows with equal neighbourhoods in G_A.
So G_A is described by its class graph Q, with weight w(x) equal to the number of rows in class x. The lemmas give these conditions:

1. The total weight is 16, and Q is connected.
2. The neighbours of every class have total weight 4.
3. Two different classes have at most one common neighbour class (Lemma 6). So Q has no 4-cycle.
4. Every class has at least two neighbour classes, because N_A(i) spans a 2-dimensional space (Lemma 2).
5. Deleting classes of total weight at most 3 leaves Q connected (Lemma 5).

**Lemma 8 (computation).** Up to isomorphism exactly 25 weighted graphs satisfy 1–5. Each class has weight at most 2. The same list holds for G_B.

*Method and coverage.* `classes()` starts with one class of largest weight. It repeatedly takes the first class v whose neighbour weight is below 4.
It gives v its missing neighbours in increasing index order: first classes that already exist, then new classes.
All classes with a smaller index are already complete, so only larger indices are needed. Every connected weighted graph has such a labelling.
A branch is cut only if a neighbour weight exceeds 4, the total weight exceeds 16, a 4-cycle appears, or a weight exceeds that of the root.
Conditions 4 and 5 are tested on complete graphs. A canonical form then removes isomorphic copies.
The verifier repeats the enumeration from a class of *smallest* weight. The search tree is different and the 25 graphs are the same. ∎

No claim is made that all 25 graphs have vectors in C³. This is not needed.

**Lemma 9 (C-parallel rows).** Let i, j be C-parallel. Then they are A-adjacent or B-adjacent.
Let α and β be the numbers of their common neighbours in G_A and G_B.
If they are A-adjacent, then β = α + 1 and α ≤ 1. If they are B-adjacent, then α = β + 1 and β ≤ 1.

*Proof.* Parallel rows are not C-adjacent, so they are adjacent at A or at B. Take the A-adjacent case. By Lemma 3, N_C(i) = N_C(j) has 7 rows.
Let R be the other 7 rows, without i and j. Every row of R is adjacent to i at A or B, and the same holds for j.
In R, row i has 3 A-neighbours and 4 B-neighbours, and so does j. All common A- or B-neighbours lie in R.
So 3 − α rows are A-adjacent to i and B-adjacent to j. Row j has 4 B-neighbours in R, so β = 4 − (3 − α) = α + 1.
By Lemma 4, i and j are not B-parallel. By Lemma 6 their β common B-neighbours are B-parallel to each other. By Lemma 8, β ≤ 2, so α ≤ 1.
The other case follows by exchange of A and B. ∎

## Part 3. The exhaustive search

Let τ_X be the number of X-parallel pairs. A and B have the same dimension, so we may exchange them. **Assume τ_A ≥ τ_B.**

Fix G_A as one of the 25 graphs and fix an order 0, …, 15 of its rows. A *pattern at level k* is the set of B-edges among rows 0, …, k−1.
It also fixes the C-edges, because all pairs that are not A- or B-edges are C-edges.
The search adds row k in every possible way: it runs over all sets of B-neighbours among the earlier rows that are not A-adjacent to k.
It rejects a choice only for the reasons below. Each reason is a consequence of the lemmas and remains valid for every extension.

**(R1) Degrees.** Each row must be able to reach exactly 4 B-neighbours, using later rows that are not A-adjacent to it.

**(R2) B-parallel pairs.** Rows i, j are certainly not B-parallel if a known row is B-adjacent to only one of them (Lemma 3),
or if they are A-parallel (Lemma 4). If two such rows have at least two common B-neighbours, those neighbours are B-parallel (Lemma 6). This has three consequences:

- There are at most two of these common neighbours (Lemma 8), and they must not be certainly non-parallel.
- Every other row is B-adjacent to both of them or to neither (Lemma 3).
- The number of such forced pairs is at most τ_B ≤ τ_A.

**(R3) The C⁴ rule.** Rows i, j are certainly not C-parallel in each of these cases:

- They are C-adjacent.
- They are A-parallel (Lemma 4).
- A known row is C-adjacent to only one of them (Lemma 3).
- The numbers in Lemma 9 can no longer be reached. Here α is known from G_A. The final β lies between its present value and that value plus the number of missing rows.

For pairs that are certainly not C-parallel, a violation of Lemma 7 among the known rows is rejected.

**Symmetry.** At level 7 let Γ be the group of permutations of rows 0, …, 6 that extend to automorphisms of G_A.
Suppose a solution exists for this G_A. Relabelling it by such an automorphism gives another solution for the same G_A.
So some solution has a level-7 pattern that is lexicographically smallest in its Γ-orbit. The search keeps only these patterns.
No prefix of that solution is rejected, so the search would reach level 16.

**Computation.** For all 25 graphs no pattern reaches level 16. In total 3,668,700 patterns are visited, and none has more than 14 rows.
This contradicts the existence of 16 rows and proves the theorem. ∎

A choice of row order and weaker pruning can only change the running time. They cannot create a false "no".
The order in the certificate is therefore not an assumption. The verifier checks that the certificate contains each of the 25 class graphs exactly once.

## Part 4. What the verifier checks

`verify_all.py` uses only the Python standard library. It has no input files, no floating-point arithmetic and no network access.

| Step | Check |
|---|---|
| Counting | Degrees (4,4,7) are forced. The pairs (α,β) of Lemma 9 are (0,1) and (1,2). |
| Lemma 8 | Two enumerations with different roots give the same 25 graphs. |
| Certificate | Its 25 graphs are exactly those of Lemma 8. |
| Search | Level counts match the certificate, and level 16 is empty for all 25 graphs. |

Controls that must pass:

- The code of Lemma 7 accepts 4,000 random sets of 16 points in C⁴.
- At level 6, for four graphs, the search has every pattern that a direct implementation of R1–R3 allows. The direct version tries all edge sets and uses no incremental data.

Controls that must fail:

- The same Lemma 7 code rejects many point sets in C⁵, where the lemma is false.
- Without R3 the same engine does reach 16 rows. It returns complete partitions with degrees (4,4,7) in which G_A and G_B satisfy Lemma 6. So the search is not empty by construction. These partitions violate Lemma 7.
- Changed certificates are rejected: a missing graph, a repeated graph, a flipped edge bit, a 4-regular graph outside the list, and an altered level count.

**Extra check during development.** `crosscheck/crosscheck.cpp` is a separate C++ program for the same search. It recomputes every rule from the full pattern at each step.
It does not use the symmetry step, the assumption τ_A ≥ τ_B, the bound of two on forced parallel neighbours, or the rule that a forced pair is seen by both or neither.
It also finds no pattern at level 16 for any of the 25 graphs. The proof does not depend on this program.

## References

1. F. Shi, G. Bai, X. Zhang, Q. Zhao, G. Chiribella, *Graph-theoretic characterization of unextendible product bases*, Phys. Rev. Research **5**, 033144 (2023), https://doi.org/10.1103/PhysRevResearch.5.033144. Source of the bound 16 for (3,3,4).
2. F. Shi, G. Bai, X. Zhang, Q. Zhao, L. Li, *A Minimum-Cardinality Genuinely Unextendible Product Basis in Three Qutrits*, https://arxiv.org/abs/2608.12785 (2026). Source of the 14-row seed behind the upper bound 23.

The descriptions of [1] and [2] are taken from the problem package (`proposal.md`, `sources.md`). The papers were not opened again here.
The package's `verify_proposal.py` was run again and confirms the 23-row example exactly. The theorem itself uses neither source.
