# Sharp cut bounds for transitive quadratic phases on eight ququarts

## Result and scope

[Physics Commons PC-859](https://openrsi.foundation/openrsi-physics/commons/p/PC-000859/) asks whether an eight-ququart pure state can have all four-party reductions equal to $I/256$. Call an unordered balanced cut **perfect** if this holds on one side. It then holds on both sides by the Schmidt decomposition. There are 35 cuts. **The unrestricted existence question remains open here.**

This note proves a sharp result for a continuous family, a quantitative gap for that family, and necessary symmetry conditions that hold for arbitrary amplitudes. The sharp upper bounds use a finite computation. A standalone verifier regenerates all of its inputs.

Use two labelled bits per party. With $\mathbb T=\mathbb R/\mathbb Z$, take the normalized state

```math
 \psi(x)=2^{-8}\exp\left(2\pi i\left[
    \sum_{i<j}\sum_{a,b=0}^1 t_{ia,jb}x_{ia}x_{jb}
       +\sum_i h_i(x_{i0},x_{i1})\right]\right).
 \tag{1}
```

Here $x$ runs through 16-bit strings, the $t$'s are arbitrary in $\mathbb T$, extended by edge symmetry, and the $h_i$'s are arbitrary local phases. We impose a symmetry on the **intersite coefficients**. A transitive permutation group on the eight sites preserves $t$, keeping the bit labels. Local terms may be removed by local unitaries. This includes states of form (1) invariant up to phase under the permutations, since the ratio $`\psi_{11}\psi_{00}/(\psi_{10}\psi_{01})`$ obtained by varying just two bits at distinct sites recovers $\exp(2\pi i t_{ia,jb})$ by a mixed difference.

**Theorem 1.** The maximum in (1) with transitive symmetry is **34 perfect cuts**. For a specified regular action the exact maxima are as follows. A regular action is transitive with trivial point stabilizers. The group acts by left translations.

| Group | Free intersite phases | Maximum out of 35 | Attaining mask | Exceptional cuts and binary matrix ranks |
|---|---:|---:|---:|---|
| $C_8$ | 15 | 34 | 10907 | $0246$ rank 4 |
| $`C_4\times C_2`$ | 17 | 34 | 4410 | $0257$ rank 4 |
| $D_8$ of order 8 | 19 | 34 | 19027 | $0123$ rank 4 |
| $Q_8$ | 15 | 34 | 2362 | $0257$ rank 4 |
| $`E_8=(C_2)^3`$ | 21 | **32** | 17679 | $0145,0246$ rank 4 and $0257$ rank 6 |

Here $E_8$ denotes only the additive group of $\mathbb F_8$. Four digits give the side containing site 0. Section 2 specifies every amplitude of the witnesses. The other minimal transitive actions in the enumeration, of order 32, each have maximum 8. All these cut bounds, including the quantitative bound below, persist under arbitrary local unitary images and party relabellings.

**Corollary.** In this transitive family some cut has trace distance at least $2^{-296}$ from $I/256$. Under $E_8$ translations this holds on at least three cuts. The size of the gap is conservative.

**Theorem 2.** For any AME(8,4), with arbitrary amplitudes, the group of pure party permutations preserving the state up to phase has order dividing 168. In particular it cannot contain a five-cycle. Even a five-cycle accompanied by arbitrary local unitaries on the cycle and up to one other site is impossible. With two other sites, the two local spectra are forced, up to individual scalar phases, to be the four nonidentity fifth roots of unity.

The symmetry hypothesis of Theorem 1 does not cover arbitrary symmetric tensors, nonsymmetric quadratic phases, or all pair potentials on four-letter alphabets. Theorem 2 needs no quadratic hypothesis. It leaves many possible symmetry groups, including the trivial group.

## 1. Exact cut equations

Fix four sites $S$, and use the eight bits in $S$ as row indices of the flattening. Each diagonal entry of the reduction is $1/256$. For two distinct rows with difference $`u\in\{0,1,-1\}^8`$, the internal phases on the summed side cancel, and those on the row side give an overall phase. The magnitude of the reduced off-diagonal entry is

```math
 2^{-16}\prod_{jb:\ j\notin S}
 \left|1+\exp\left(2\pi i\sum_{ia:\ i\in S}u_{ia}t_{ia,jb}\right)\right|.
 \tag{2}
```

Every nonzero such $u$ occurs. Thus every pair $(S,u)$ gives a necessary disjunction, called a clause in the verifier,

```math
     \bigvee_{jb:\ j\notin S} f_{jb}\cdot t=1/2\pmod 1.                 \tag{3}
```

The vectors $f_{jb}$ are formed by adding the signed coefficients $u_{ia}$ at the corresponding edge parameters. All clauses together are sufficient. Negating a form leaves its equation unchanged, a zero form is false, and repeats can be removed. The product test is the one used in the [quadratic-phase note](https://doi.org/10.5281/zenodo.24628490).

An important source of short clauses is an involution $z$ acting freely by translation. If $S$ is a union of its pairs and $u$ agrees on the two rows in each pair for each bit, the two columns paired by $z$ give the same form. These are four-column tests on pair sums. For central $z$ they are exactly the cut tests on four quotient sites, with the interaction from a source pair to a target bit summed over the two source sites. The equal-column observation works also for noncentral involutions.

## 2. Parameters and witnesses

Number sites $0,\ldots,7$. For $C_8$ use addition modulo 8, and for $E_8$ bitwise XOR. For the remaining three groups identify $a+4b$ with $r^a s^b$ and use

```math
 (a,b)(c,d)=(a+\epsilon^b c+\eta bd\bmod 4,\ b+d\bmod 2).
```

The pairs $(\epsilon,\eta)$ for $`C_4\times C_2,D_8,Q_8`$ respectively are $(1,0),(-1,0),(-1,2)$. The regular action of $D_8$ here differs from the order-16 symmetry group of an octagon.

For an edge with bit labels 0 and 1, orient it from bit 0 at $i$ to bit 1 at $j$. Use parameter number $\mathrm{label}(i^{-1}j)-1$, where subtraction of one is on the **integer label** of the group element. These are indices 0 through 6. For equal bit labels, form the increasing list $R$ of distinct $\min(d,d^{-1})$ for nonidentity $d$. Use the zero-based position of $\min(i^{-1}j,j^{-1}i)$ in $R$, offset by $7+a|R|$ for common bit $a$. Left translation takes the first endpoint to the identity, and for equal bits reversing the edge inverts the difference. This proves that the parameters cover exactly the edge orbits. The code checks this also by acting on every edge.

For each mask $m$ in the table choose $h_i=0$ and set parameter $k$ to $(\lfloor m/2^k\rfloor\bmod 2)/2$. Equation (3) becomes a binary test. The $8\times8$ matrix of mask bits across the cut has full binary rank precisely when no nonzero binary row combination is zero. This is equivalent to (3) for all row differences, since any nonzero ternary difference stays nonzero modulo 2. The verifier performs binary elimination on each of the 35 matrices. In fact binary matrix rank $q$ gives Schmidt rank $2^q$, since after removing row and column phases the rows are proportional to characters with exactly $2^q$ distinct frequencies. This proves all regular-action lower bounds.

## 3. Reduction to small permutation groups

Let $G\le S_8$ be transitive. Choose a Sylow 2-subgroup $H$ of $G$ containing a Sylow 2-subgroup of a point stabilizer. The orbit of that point under $H$ has size 8 by the index formula, since the full orbit has size $2^3$. By Sylow conjugacy in $S_8$, after relabelling we may work in the group of permutations of leaves of a complete binary tree of depth three induced by independently swapping children. Its order $2^7$ is the full 2-part of $8!$. It suffices to take subgroups minimal under inclusion among the transitive subgroups there.

The following small enumeration avoids a permutation-group database. Starting with the identity subgroup $K$, adjoin each coset $aK$ with $a\notin K,\ a^2\in K,\ Ka=aK$, taking its least indexed representative. This produces exactly the overgroups of twice the order. Every nontrivial finite 2-group has an index-two subgroup, so deduplication within each order loses no subgroups. Keep transitive groups containing no previously retained one.

| Order | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Subgroups | 1 | 43 | 167 | 215 | 111 | 31 | 7 | 1 |
| Minimal transitive | 0 | 0 | 0 | 32 | 0 | 3 | 0 | 0 |

For order 8 the verifier constructs the multiplication table using the orbit of 0, and checks an actual isomorphism to one of the five tables in Section 2. In table order the counts are $4,10,14,2,2$.

For each of the three order-32 groups, the pairs $`\{2i,2i+1\}`$ are permuted as a system. For every such pair and each outside site $j$, some element takes its first member to its second while fixing $j$. Both facts are checked on the actual permutations. Thus whenever one side contains a whole pair, the two corresponding bit-0 rows of the interaction matrix to the opposite side agree. Their difference makes (2) equal to $1/256$. Only the $2^4/2=8$ cuts splitting all four pairs can work. All eight work if within each matched pair the two equal-label edges have weight $1/2$ and all other edges have weight zero, by the full-rank test of Section 2.

It remains to prove the regular upper bounds.

## 4. Finite elimination with continuous free variables

Here is the exact procedure underlying the computer-assisted part. In particular, an irrational solution would be covered. A family has the parametrization

```math
 t=c/D+\sum_{\ell=1}^m r_\ell y_\ell,\qquad
 c,r_\ell\in\mathbb Z^n,\quad y_\ell\in\mathbb T.
 \tag{4}
```

Start with $c=0$ and the standard basis. The integer $D=2^{16}3^4 5^2 7^2$ is working storage for rational offsets only.

For one equation $f\cdot t=1/2$, set $v=f\cdot c\bmod D$ and $`a_\ell=f\cdot r_\ell`$. If $a=0$, the equation is identically true or identically false according as $v=D/2$ or otherwise. For $a\ne0$, by integer Euclidean operations on the list of directions reduce its entries to one nonzero pivot $u$ of absolute value $\gcd(a_\ell)$. In detail, replace $r_j$ by $`r_j-q r_i`$ and simultaneously $a_j$ by $`a_j-q a_i`$, reducing a nonmultiple to smaller absolute value. When the pivot divides all entries, subtract multiples of its direction to clear the other entries. These are invertible integral changes of coordinates on the parameter torus.

For pivot direction $p$, retain all other cleared directions and make $|u|$ children with new constant numerator

```math
    c+p\,\frac{D/2-v+kD}{u}\pmod D,\qquad 0\le k<|u|.           \tag{5}
```

These are exactly the roots of the scalar circle equation, also for negative $u$. The implementation checks divisibility of $D$ and $D/2-v$ by $u$ **before** division and raises on failure. It also checks that each split produces the gcd number of branches and substitutes every child into its original equation, testing its constant and all free directions. It never rounds a root or discards one for being off a grid. A success of the computation certifies that the chosen storage denominator sufficed throughout.

For a disjunction we keep the family if any equation holds identically, reject it if all are false, and otherwise branch over the union of the children of its nonconstant equations. Each branch step lowers $m$ by one. Repeating this with any unfulfilled clause must terminate. This proves by induction that the returned union is exactly the intersection with the imposed clauses, before symmetry reduction.

Implementation details relevant to replay follow.

* The recursive routine chooses among unresolved clauses by estimated child count. It resumes at the first unresolved clause, so all earlier clauses are already true on the whole family. Identical parametrizations reached again during that solve need no second visit. All calls intersect with the same list of clauses.
* For symmetry reduction, group automorphisms relabel sites and a simultaneous bit-label interchange relabels the two bits. On $E_8$ only automorphisms preserving $`\{1,2\}`$ setwise are used, for the reason in Section 5. To compare two parametrizations the verifier uses unit pivots, integer row operations and translations of the constant by directions. Each preserves (4). If no required unit pivot is available that comparison is skipped. A family is discarded only on an exact match to a symmetry image of a retained family. The **target property** is invariant, even when the shorter list of clauses used up to that point is asymmetric. Consequently existence of a solution of the target property within the current union is preserved.
* The ordered clause lists remove repetitions and sort by number of forms, then total absolute coefficient sum, then lexicographically. Some stages use only selected indices for efficiency. Each indexed clause is generated directly from (2). Skipping necessary tests can only enlarge the set left to exclude. The proof requires no assertion that the selected tests characterize all families meeting an intermediate cut condition.

## 5. Computation of the upper bounds

### Four actions with maximum 34

Use $z=4$ on $C_8$ and $z=2$ on the other three groups. All four are central involutions. First enforce the paired differences of Section 1 on all $z$-invariant cuts. Next take further differences on such cuts. For $C_8$ split these into the even sites and the remaining invariant cuts. For $D_8$ use $0246,0257,0123$ in order. For $D_8$ add paired differences for the two involutions 4 and 5. Where necessary finish with differences of weight at most five on cuts outside the first invariant list. Here weight means the number of nonzero bit entries. Ordinary tests use one representative per translation orbit of the row side, and one sign from $u,-u$.

These are the replay counts. In each entry $a/b$, $a$ is the number of families returned by (5) and the clause routine, and $b$ is the number retained after symmetry reduction. Counts need not be counts of disjoint sets. A dash denotes an unused stage.

| Action | Paired | Additional invariant stages | Other involutions | Other cuts |
|---|---:|---|---|---:|
| $C_8$ | 208/61 | 3356/1310, 1372/864 | — | 0 |
| $`C_4\times C_2`$ | 768/200 | 0 | — | — |
| $D_8$ | 192/52 | 1440/608, 5324/3280, 616/574 | 1148, 283 | 0 |
| $Q_8$ | 3072/272 | 0 | — | — |

Thus all four actions fail the 35-cut requirement.

### Why additive translations lose at least three cuts

View labels as vectors in $\mathbb F_2^3$ with XOR addition. Seven cuts are a linear plane and its other coset. Each of the other 28 belongs to an orbit of four cuts. Indeed a nonplane four-set has no nonzero translation preserving it, since a union of two parallel pairs is an affine plane. Its six pairwise sums are distinct and nonzero, since an equality of distinct pairs would make the four-set a plane. The one remaining nonzero translation takes it to its complement. Thus the stabilizer of its unordered cut has size two.

If at least 33 cuts work, every nonplane cut works, and we can omit two planes with all five remaining plane cuts required. Distinct planes are kernels of distinct nonzero linear functionals. Over $\mathbb F_2$ these are independent, so an invertible linear map can take the omitted pair to

```math
    0347,\qquad 0356.
```

The two vectors outside the union of these two linear planes are precisely 1 and 2. A linear map preserving $`\{1,2\}`$ preserves the pair of omitted planes, since the two omitted planes are exactly the two linear planes containing neither vector. All symmetry reductions in this case therefore preserve the required cuts.

Apply the paired tests for translations by 1 and 2. The four-sets preserved by each translation are precisely the unions of two of its pairs. The resulting cuts correspond to planes containing the respective vector, so none is omitted. This leaves 48 families after the first set of 72 clauses and 768 after the second. Symmetry reduction retains 60.

On the five required planes, generate the 80 distinct clauses having at most two forms. Of these, 44 already hold identically on every retained family. Solving the remaining 36 yields **1,024 points on each of the 60 families**. This step uses (5) with continuous free variables. The verifier now checks that every output has zero free directions and $4t=0$ in $\mathbb T^n$. Only at this point can the final tests be performed modulo 4.

The 22,680 distinct nonplane clauses leave zero points. To check many points at once, store both bits of each quarter numerator in separate integers with one bit position per point. For a fixed column the nonzero coefficients are signs, checked in the verifier. Negation modulo 4 toggles the high bit by the low bit. On addition the low bits add by XOR and their AND is the carry to the high bit. A form hits $1/2$ exactly at high bit one and low bit zero. Take a union across forms and an intersection across clauses. This completes the exclusion of 33 or more perfect cuts and hence the proof of Theorem 1.

## 6. A uniform gap without numerical tolerances

Consider all cuts for one of the first four regular actions, or any 33 cuts for $E_8$. If every row difference on those cuts had a column with its form at circle distance less than $2^{-37}$ from $1/2$, choose one such column per difference. With real lifts of the phase parameters this gives an integer matrix $F$ and a vector $b$ of half-integers with

```math
   \|Ft-b\|_\infty<2^{-37}.
```

Let $r$ be the rank of $F$. A bound $B$ for the squared norm of a row is obtained by using all $+1$ signs, since this maximizes every coordinate's absolute value. In table order the verifier obtains $12,12,10,12,8$. For the respective numbers $n$ of parameters one has

```math
   (r+1)B^{r/2}\le (n+1)B^{n/2}<2^{36}.
```

Choose $r$ independent rows and $r$ columns with nonzero minor. Each further row gives an integer relation on these $r+1$ rows via signed minors of the selected columns, with nonzero coefficient on the further row. The relation holds on all columns by rank. By Hadamard's inequality its coefficient sum in absolute values is below $2^{36}$. Its value on $b$ is a multiple of $1/2$ of absolute value less than $1/2$, hence zero. The argument includes rank zero with empty minor one. Thus the system $Ft'=b$ is exactly consistent over the reals, by first solving on the independent rows. This contradicts the corresponding upper bound.

Consequently for some difference every one of its eight columns has distance at least $2^{-37}$. For $0\le d\le1/2$, $\sin(\pi d)\ge2d$. Formula (2) gives an off-diagonal magnitude at least $2^{-8}(2^{-36})^8=2^{-296}$. The trace distance $`\frac12\|\rho_S-I/256\|_1`$ is at least that magnitude, by testing against the phase-adjusted Hermitian exchange of the two computational basis vectors indexing the rows. Complementary reductions have the same trace distance. On $E_8$ the argument works for every selection of 33 cuts, proving the three-cut claim. The order-32 case already has a larger obstruction in Section 3.

## 7. A symmetry obstruction for arbitrary amplitudes

In this section label the parties 1 through 8. The only state hypothesis is the AME condition. Denote the expectation of an operator by brackets and write $`P_gP_h=P_{gh}`$ for site permutations, with the rightmost permutation applied first. For any operator supported on at most four sites, expectation is normalized trace. In particular if $a$ moves at most four sites then

```math
       \langle P_a\rangle=4^{c(a)-8},
```

where $c(a)$ includes singleton cycles. Indeed, a basis word contributes to the trace exactly if it is constant on cycles.

Let $G$ be the group of permutations with $`P_g\psi=\lambda_g\psi`$, $|\lambda_g|=1$. Whenever $a$ and $ga$ each move at most four sites, their expectations differ by the factor $\lambda_g$. Hence $c(a)=c(ga)$, and $\lambda_g=1$ whenever such a comparison is possible. The test also applies to powers of $g$.

Here is a short proof of the order bound.

1. No nonidentity permutation moving at most four sites can belong to $G$, by comparing with the identity. An involution with three disjoint transpositions also fails. Choose $a$ to be one of them and compare a single transposition with a double one. Thus every involution acts freely. A Sylow 2-subgroup then acts freely, since a nontrivial point stabilizer in it would contain an involution. Its order divides 8.
2. A five-cycle $g=(12345)$ fails by taking $a=(12)$. The product $ga$ is a four-cycle. The two forced expectations are $1/4$ and $1/64$, which cannot have equal magnitudes. In fact any eigenstate of this five-cycle has maximum balanced trace distance at least $15/256$. If that maximum is $\delta$, each expectation differs from its maximally mixed value by at most $2\delta$, using a containing four-site marginal and operator norm one. Hence $4\delta\ge15/64$.
3. A subgroup of order 9 would be a Sylow 3-subgroup of $S_8$, conjugate to the one generated by two disjoint three-cycles, and so would contain a single three-cycle. This was excluded in step 1. By Cauchy's theorem step 2 also excludes any factor 5. Since $8!=2^7 3^2 5\cdot7$, we have $|G|\mid168$.

In particular, if $G$ is transitive its Sylow 2-subgroups act regularly. More explicitly, testing the small-support identity on all cycle types and all powers leaves only

```math
    1^8,\quad 2^4,\quad 3^2 1^2,\quad 4^2,\quad 6\,2,\quad 7\,1,\quad 8.
```

The verifier generates all 22 types and the small-support test permutations directly. The list is a necessary condition. No realization of these types by an AME(8,4) is asserted.

### Five-cycle with local unitaries

Suppose a unitary symmetry up to phase is a product of local unitaries times the cycle $(12345)$. Assume at least one of the three fixed sites has scalar local action. Absorb scalar phases and label this site 8. By changing local bases, the operator has the form

```math
       U=H_1 P_{(12345)} R_6 S_7.
```

Indeed, for factors $L_i$ after permutation, conjugation by $\bigotimes V_i$ changes the factor on site $i$ into $`V_i L_i V_{g^{-1}i}^\dagger`$. Choose the $V_i$'s successively around the cycle to remove four factors. Local basis changes preserve all marginal hypotheses.

For $U\psi=\lambda\psi$ and any factorization $U=AB$ with $A$ unitary we have $\langle B\rangle=\lambda\langle A^\dagger\rangle$. Use, for every unitary $V$ of size four,

```math
 A=P_{(12)}V_2R_6S_7,\qquad B=V_2^\dagger H_2 P_{(2345)}.
```

Each acts on at most four sites and $AB=U$. A single matrix inserted into a permutation cycle replaces its trace factor 4 by the trace of that matrix, by summing the basis indices around the cycle. Taking normalized traces and clearing the common denominator $4^4$ gives

```math
 \mathrm{Tr}(V^\dagger H)
  =\lambda\,\overline{\mathrm{Tr}(R)\mathrm{Tr}(S)}\,\mathrm{Tr}(V^\dagger).
```

The unitaries span all matrices, for example by the two-qubit Pauli basis. The trace pairing now gives $H=\lambda\overline{\mathrm{Tr}(R)\mathrm{Tr}(S)} I$, and $|\mathrm{Tr}(R)\mathrm{Tr}(S)|=1$.

Absorb $H$ into the eigenvalue. Now use $`A=P_{(123)}R_6`$, $`B=P_{(345)}S_7`$. The traces give equal absolute values, so $|\mathrm{Tr}(R)|=|\mathrm{Tr}(S)|=1$. This already excludes a scalar on either site. Taking the fifth power leaves $R^5\otimes S^5$ on two sites. A two-site unitary with the state as an eigenvector is scalar because its two-site reduction has full rank. Thus both fifth powers are scalar.

After rescaling by phases let the eigenvalue multiplicities for either local factor be $m_i$ at $\zeta^i$, $`0\le i<5`$, where $\zeta$ is a primitive fifth root. Write $`c_j=\sum_i m_i m_{i+j}`$ with cyclic indices. The squared trace magnitude gives $`\sum_j c_j\zeta^j=1`$. The minimal polynomial of $\zeta$ is $1+x+x^2+x^3+x^4$, so $`c_0-1=c_1=\cdots=c_4`$. Their sum after subtracting one is $4^2-1=15$, giving $`\sum m_i^2=c_0=4=\sum m_i`$. There are four distinct eigenvalues. Rotating the missing root to 1 proves Theorem 2. This argument leaves open the case with both specified nontrivial spectra and the case where all three fixed sites act nonscalarly.

## 8. Relation to the problem and previous results

* The [live problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-859) suggests looking for permutation symmetry. [IQOQI Problem 35](https://oqp.iqoqi.oeaw.ac.at/existence-of-absolutely-maximally-entangled-pure-states) places this in the wider existence question. The [seven-party classification](https://arxiv.org/abs/2608.01011) explicitly identifies the eight-ququart case as remaining open. [Huber and Grassl, Proposition 7](https://doi.org/10.22331/q-2020-06-18-284) relate the pure $((8,1,5))_4$ and $((7,4,4))_4$ quantum MDS existence questions. We have no general exclusion of the latter code.
* The [Zenodo quadratic-phase note](https://zenodo.org/records/24628490) gives (2), excludes octagon dihedral symmetry for real phases, reduces two other real problems to large finite grids, and reports eighth-root exclusions for cyclic and additive translations. The present proof treats the full circles of phases for both actions and the remaining transitive actions. Its sharp 32-cut statement for additive translations even permits two exceptional cuts.
* [Ball, Moreno and Simoens, Section 5.2](https://arxiv.org/abs/2401.06618) exclude the binary stabilizer case, including our half-turn subfamily, without the transitivity restriction. [Wójcik et al.](https://arxiv.org/abs/2603.18193) address canonical graph states over $\mathbb Z_d$. These results do not imply the real-parameter elimination here. Conversely the present theorem requires transitivity for its quadratic-phase conclusion. [Reinforcement learning results](https://arxiv.org/abs/2612.03319) and [Physics Commons Problem 78](https://openrsi.foundation/openrsi-physics/tasks/frontier-ame-8-4/) already report 34-cut examples. The new comparison is the optimum **within the stated symmetry classes**. No improved overall construction or minimum average purity is claimed.
* The [shadow inequalities](https://doi.org/10.1088/1751-8121/aaade5) alone give no contradiction in the following two-copy test. With $t$ minus signs in the local swap products, the unnormalized shadow sum for a hypothetical AME is

```math
  \sum_{a=0}^t\sum_{b=0}^{8-t}(-1)^a
   \binom ta\binom{8-t}b\,4^{-\min(a+b,8-a-b)} .
```

Indeed the expectation of a swap on a subset of two copies is the corresponding reduced purity. The product of commuting positive factors $I\pm\mathrm{Swap}_i$ has nonnegative expectation. Multiplying the sums by 256 gives $2950,0,1110,0,390,0,150,0,6$ in order. The obstruction here uses individual row orthogonality or actual state symmetries.
* The [aiXiv note on stabilizer obstructions](https://aixiv.online/abs/2612.06603) also discusses order-five actions, including symmetries of binary Pauli subgroups. Theorem 2 concerns a symmetry of the state vector up to phase. An automorphism of a stabilizer subgroup need not be such a symmetry. The proof here uses no Pauli subgroup size assumption or external classification of codes.

## 9. Reproduction and limits of verification

Use the accompanying Python 3.9+ standard-library verifier from the same directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -S -B verify_all.py > verification_output.txt
```

The supplied capture is the program's stdout. No external data, solver, randomness or floating-point arithmetic is used. Explicit exceptions enforce the checks, and optimized Python is refused. The negative control asks the verifier to accept the cyclic 34-cut witness as a 35-cut state and requires rejection for the correct reason. Other tests exercise nonprimitive and odd-denominator roots, a nonunit gcd pivot, and signed arithmetic on all triples modulo 4.

The finite work establishes the exclusions conditional on the elementary reductions proved above. This is a written computer-assisted proof with replayable checks, without a formal proof-assistant certificate. The unrestricted alternatives in PC-859 remain undecided.
