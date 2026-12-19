# PC-90091 — A certified exclusion through weight 34

**Result.** For the fixed code I obtain

```math
36 \le d_X=d_Z=d \le 48.
```

This improves the reported lower endpoint by two. The exact value remains open. The possible weights left by this argument are $36,38,40,42,44,46,48$.

The exclusion covers all weights up to 34 in a single tree and does not assume the earlier DistQLDPC exclusion through 32. Earlier closed submission [#2068](https://github.com/OpenRSI-Foundation/physics-commons/issues/2068) (`needs-changes`) noted overlapping algebraic observations (ranks, odd-degree parity, block structure) and an exclusion through weight 30; the present proof extends the exclusion through weight 34 with an independently replayable branch-tree certificate (verifying all `4,907,573,465` nodes and `769` zero-syndrome stabilizer leaves). I use the odd-row branching, stabilizer overlap and disjoint packing ideas described in the [DistQLDPC search documentation](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/README.md). Two features make this calculation practical. I choose a root by comparing its occupied neighbors under translation. I also count even checks that only one candidate from the packing can reach. All weights below are physical Hamming weights.

## Instance and upper bound

I used the two Tier 5 files at commit
[fae495b](https://github.com/guluchen/DistQLDPC/tree/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5),
specifically [Hx](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/BB_1080_4_34to48_Hx.txt)
and [Hz](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/data/matrices/tier5/BB_1080_4_34to48_Hz.txt).
The downloaded rows are saved sparsely in `input_rows.txt`, first X then Z. The verifier also constructs them from the shifts and checks both dense file digests. The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1167) and the [previous runs](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-225/lb-push/REPRODUCTION.md) give the reference interval $[34,48]$.

Write $`G=\mathbb Z_{18}\times\mathbb Z_{30}`$. Call the two halves $U,V$ and number $(t,i,j)$ by $540t+30i+j$, with $t=0,1$ respectively. Use the ordered lists

```math
a=((15,0),(0,13),(0,14)),\qquad b=((0,23),(9,0),(17,0)).
```

For $g\in G$, the six slots of $X_g$ are the three $`U_{g+a_i}`$ followed by the three $`V_{g+b_i}`$. Those of $Z_g$ are $`U_{g-b_i}`$ followed by $`V_{g-a_i}`$. Slots start at zero. Slot order matters for the certificate, but changes no matrix entry.

Binary elimination gives both ranks 538, and all X and Z check rows are mutually orthogonal across the two types. The following is the [published GH-146 X support](https://github.com/guluchen/DistQLDPC/blob/fae495bce77d6fff2cbb308aaca0676b45c8e98e/optimization/experiments/GH-146/witnesses/renamed-2026-11-07/BB_1080_4_34to48.X.w48.txt).

```text
14 28 37 51 80 140 182 186 200 242 258 268 314 320 328 343
380 403 422 426 440 463 475 479 482 498 508 521 531 535
568 585 586 641 642 744 746 817 818 819 820 924 966 997 998
1022 1069 1070
```

Its Z syndrome is zero. Adjoining it to the X rows raises their rank to 539. The involution

```math
J(t,g)=(1-t,-g)
```

takes $X_g$ to $Z_{-g}$ and vice versa. It is an isometry which takes the relevant kernels and row spaces onto each other. Hence $`d=d_X=d_Z`$, and $J$ gives the same rank and syndrome tests for a Z witness. Every column of each check matrix has weight three, so summing the syndrome equations rules out odd weights.

## Reduction to a rooted search

Suppose $d_X\le34$. Fix an X logical $L$ minimizing first its weight and then $|L\cap U|$. All following exclusions preserve at least one translate of such a minimizer.

1. **A first-half qubit exists.** With $U$ empty, every Z equation involves three V variables with the same first coordinate modulo 3. This gives three independent $180\times180$ blocks. The verifier eliminates each over $\mathbb F_2$, obtains nullity 12 and lists all $2^{12}-1$ nonzero combinations in each kernel. All three minima are 66.
2. **Overlap rule.** If an X row $g$ meets $L$ in $k$ places, toggling it changes weight by $6-2k$ and preserves the logical class. Thus $k\le3$. When $k=3$ and at least two selected sites are in $U$, toggling decreases $|L\cap U|$ by at least one. This is also impossible. These forbidden conditions are monotone on partial supports.
3. **No proper nonempty closed prefix.** If $\varnothing\ne S\subsetneq L$ has zero Z syndrome, then either $S$ is a smaller logical or $S$ is a stabilizer and $L\setminus S$ is a smaller logical.
4. **Logical test at closure.** Extend a basis of $\mathrm{row}H_Z$ to a basis of $\ker H_X$ with four more vectors. Store at each qubit the four corresponding bits. On a zero-syndrome support, the XOR of these labels vanishes exactly when the support is orthogonal to all of $\ker H_X$, equivalently when it belongs to $\mathrm{row}H_X$. The verifier builds and checks these vectors anew.

For each $q\in U$ and $i\in\{0,1,2\}$ there is exactly one Z row having $q$ in slot $i$. For a set $S$ containing $q$, let $m_i(q,S)$ be the greatest slot of any *other* occupied qubit in that row, with zero as the default. Rank a possible root by the lexicographic triple

```math
K(q,S)=(m_1(q,S),m_2(q,S),m_0(q,S)).
```

Translations permute both check families with their slots intact. Translate a maximizer of $K(q,L)$ among $q\in L\cap U$ to column 0. This preserves both minima because a translation permutes each half separately.

Start with $S=\{0\}$. In the first three splits use the rows of column 0 in slot order $1,2,0$. Two different Z rows intersect in at most one qubit, which the verifier checks by testing every pair. Therefore these three rows are still odd when first used. In each split take the possible partners in **descending slot order**, excluding earlier choices in later siblings. Consequently the child on the path to $L$ picks the largest occupied partner slot of that row. None of the larger partner slots can appear later, since all have been excluded. After these splits $K(0,L)$ is fixed and equals $K(0,S)$. Denote this fixed value by $`K_*`$.

The checker encodes the three digits in base six, with $m_1$ most significant. A partial score cannot decrease as sites are added. A branch may therefore close if any selected first-half qubit has score greater than $`K_*`$. It is enough on insertion to check the inserted site if in $U$ and the selected $U$ sites in its three rows. At depth four all selected sites are checked. We also forbid completing any pair in a Z row with its slot 1 occupied and another occupied slot $j\ne1$ greater than the first digit of $`K_*`$. This enforces only a necessary consequence of maximality. Both ways of selecting the two endpoints are covered.

## Bound using private even checks

At a node with selected set $S$, form the free set $F$ by removing selected qubits, sibling exclusions, sites forbidden by the overlap rule, and the forbidden pair completions above. For a Z row $r$ put $C_r=r\cap F$. An *odd* row has $|r\cap S|$ odd. Each odd row must have a selected completion in $C_r$, so an empty such set closes the branch.

Take a nonempty family $P$ of odd rows with pairwise disjoint $C_r$. Write

```math
p=|P|,\quad R=\bigcup_{r\in P} C_r,\quad e=34-|S|-p.
```

A completion must use at least $p$ qubits of $R$. Negative $e$ is impossible.

Call a Z row $x$ **private** to $q$ if $x$ is currently even and $x\cap R=\{q\}$. Let $c(q)$ be the number of these rows, and let $`d_r=\min_{q\in C_r} c(q)`$ for $r\in P$. Then every completion requires

```math
\max_{r\in P}d_r\le e,\qquad \sum_{r\in P}d_r\le 3e.
```

Indeed, choose one qubit of the completion in each packed set. Each private check of such a qubit must subsequently receive a qubit **outside** $R$. Even selecting more qubits inside $R$ cannot repair it. Private checks counted for different chosen qubits are distinct. At most $e$ outside qubits are available, each incident to just three checks, proving the sum bound. For a single chosen qubit $q$, no other qubit can meet two of its private checks, by the pairwise row intersection test. This proves the maximum bound. These arguments allow arbitrary extra choices inside a packed set.

## Proof tree and independent checking

The proof `tree34.bin` is a preorder tree with one bit per visited support, least significant bit first inside each byte. The root is the one-qubit state. The last byte has zero padding. A 1 requests a split. A 0 requires a local proof of closure. No totals or stored search decisions about validity are trusted.

* Order the Z rows by decreasing graph distance from the set of the root's three rows. Rows are adjacent when they share a qubit. Break ties by increasing original row number. This order is fixed throughout.
* For a split after the three root choices, take the odd row with fewest free sites, breaking ties by the fixed order. For each free candidate in descending slot order recurse after selecting it, then exclude it from later siblings. Every possible extension hits the chosen odd row, so the first candidate of that extension determines its child. This also covers extensions containing three or five free sites of that row. A forced root row with no free sites has no children.
* For a closure bit the checker requires a symmetry violation, an empty odd row, an impossible packing, or zero syndrome. For the packing it scans odd rows in the fixed order, retaining each whose free set is disjoint from all retained free sets. It computes the private costs from incidences of their union. Zero syndrome with a nonzero label makes verification of the exclusion fail. The checker rejects an unjustified leaf, a split beyond budget, an illegal split, premature EOF, nonzero padding or trailing data.
* Selecting a qubit changes the overlap rule only on its three X rows. The checker tabulates the invalid extensions of all 64 possible six-bit masks. Selection, exclusions and restoration are local to a branch. The checker counts incidences up to two with a fresh 64-bit timestamp per tested leaf. On a retained row, each candidate's other two rows are the only possible private checks. Thus it suffices to count those two incidences per candidate and test evenness. A later odd row is skipped exactly when it appears among those incidences for an earlier retained row. The generator can omit the private-cost test when $e\ge 10$ and split instead. The checker never accepts a leaf on that basis.

This is an induction proof over the supplied tree. A putative minimizing logical has a translate satisfying the root rule. Every split containing such an extension has a child containing it. Each accepted leaf excludes it by the preceding lemmas. No descent can continue beyond the budget.

The independent checker read **4,907,573,465 nodes** and reached the following counts.

| Record type | Count |
|---|---:|
| Split | 1,307,215,502 |
| Root symmetry exclusion | 96,816,253 |
| Odd row with no free site | 19,325,625 |
| Packing or private-check exclusion | 3,484,215,316 |
| Zero syndrome | 769 |

All 769 zero-syndrome leaves had zero logical label. This rules out the hypothesized minimizer. Even parity then gives the claimed 36 lower bound in both sectors.

The tree occupies 613,446,684 bytes. Its SHA-256 digest is `5752d8b8f318fa06e8df9e23c30298c3d1f45f04447259518a4c9b3a3d1f3935`. This digest identifies the file. Acceptance requires checking the tree itself.

## Replay and controls

From the directory containing `verify_all.py` run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 verify_all.py
```

The single Python file (Python 3.10 or newer) includes the instance, algebra, controls, and two separate single-threaded C++17 programs for the search and proof reader. The default uses `c++` or `CXX` (Clang or GCC on a POSIX system) to compile inside a temporary subdirectory. It reads the existing certificate, or regenerates a temporary copy if missing. Use `--generate fresh.bin` to retain a regenerated tree, `--tree path` to check a specified tree, or `--controls-only` for a short test. The generated tree is untrusted. The proof reader uses a separate implementation of masking, ranking and the packing test. It can check a tree without calling the full-size search. The optional `--pure` mode uses Python sets and direct elimination and needs an existing tree for the full case. It is much slower. The Python reference matched both complete control trees and the first 65,536 nodes of the full instance. The native proof reader checked the entire full-size tree.

The controls reduce the two shift coordinates modulo 9 and 15, respectively, giving a 270-qubit code. The second-half block minima there are 22. At cap 14 the tree closes. At 16 a false exclusion fails and the exact support is checked by syndrome and rank. Both small trees agree bit for bit with a separate Python reconstruction. For negative controls the checker rejects an early closure at depth four, a missing last byte and appended data. The algebra also rejects a damaged weight-48 witness and a genuine X stabilizer.

For this run the Python drivers streamed the tree to the independent reader while it was being written. Both native programs were single-threaded. I matched the reader source and both full-size input byte streams to the ones in the standalone verifier. The optional producer in the verifier omits progress diagnostics. An additional direct popcount of the saved certificate matched the reader’s split count. The file `verification_output.txt` concatenates verbatim stdout from `verify_all.py --controls-only` and the full proof reader. The same two stages run together by default. No summary count is used to accept an exclusion.

