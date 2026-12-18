# PC-5143 · Strong Unextendibility of Twelfth-Root $F_6 \otimes F_2$ Five-MUB Families in Dimension 12

This entry uses pure Python integer arithmetic (standard library only) to establish a rigorous exact negative partial result for [PC-5143](https://openrsi.foundation/openrsi-physics/commons/p/PC-005143/). It rules out extending any twelfth-root diagonal phasing of $F_6 \otimes F_2$ forming five mutually unbiased bases (MUBs) in $\mathbb{C}^{12}$—or any member of the six-parameter matched-pair unitary rotation families built from them—even by a **single** arbitrary complex vector. It does **not** bound the unrestricted maximum $N(12)$: $5 \le N(12) \le 13$ remains open.

## Main Theorem

Let $G = \mathbb{Z}_6 \times \mathbb{Z}_2$, let $F_G$ be its unitary character table (equivalently $F_6 \otimes F_2$), and for a phase vector $w \in \mathbb{T}^{12}$ set $A(w) = \mathrm{diag}(w) F_G$. Following the standard notion of strong unextendibility (e.g., [Hegde and Mandayam, arXiv:1508.05892](https://arxiv.org/abs/1508.05892); [Sun, arXiv:2610.12180](https://arxiv.org/abs/2610.12180)), call a set of MUBs *strongly unextendible* if no single unit vector in $\mathbb{C}^{12}$ is unbiased to every basis in the set.

**Theorem.**

1. **All 576 quintuples.** After normalizing $w_0 = 1$, up to scalar phases and column permutations (character multiplication), there are exactly 576 five-MUB families of the form $\lbrace I, A(w_0), A(w_1), A(w_2), A(w_3) \rbrace$ with every entry of each $w_a$ a twelfth root of unity (in fact every representative uses sixth roots only). None of these 576 quintuples admits even a single unbiased unit vector $x / \sqrt{12} \in \mathbb{C}^{12}$ (with arbitrary complex entries, not restricted to roots of unity).
2. **Six-parameter row-pair deformations.** Under affine row permutations of $G$, re-anchoring at any of the four phased bases, complex conjugation, and scalar/character quotients, the 576 quintuples form two disjoint orbits of size 288, represented by families A and B below. For each representative, the 12 rows split into six matched pairs on which every column of every $A(w_a)$ has entry ratio $\pm 1$. Applying any direct sum $U = \bigoplus_{\ell=1}^6 U_\ell$ of within-pair $2 \times 2$ unitaries that fix $(1,1)$ preserves mutual unbiasedness and keeps the five bases strongly unextendible (in fact, strong unextendibility persists for arbitrary within-pair unitaries $U_\ell$, since only the six pair-sum norm constraints are used). In particular, the one-parameter $\theta$-deformation of [Cárdenes Wuttig and Tindall, arXiv:2609.40311, §I.A, Eq. (S.1.3)](https://arxiv.org/abs/2609.40311) (pair $(1,6)$ of representative A) is strongly unextendible for every angle $\theta$.

Equivalently, the numerical search suggested as a first step on the `PC-5143` listing—optimizing for a sixth basis unbiased to the known five—cannot succeed, even for a single vector, anywhere in these families.

## Published vs. New

**Already published (credited, not claimed here):**

- The five-MUB construction $I, A(w_0), A(w_1), A(w_2), A(w_3)$ using sixth-root phases on $F_6 \otimes F_2$ and its one-parameter $\theta$-deformation in §I.A, Eq. (S.1.3) ([Cárdenes Wuttig and Tindall, arXiv:2609.40311, Eqs. 8–10](https://arxiv.org/abs/2609.40311)).
- The finite-ansatz counts (5,136 twelfth-root and 3,840 sixth-root bent vectors on $F_6 \otimes F_2$) and the statement that both finite ansätze stop at 5 bases ([QArena MUB board](https://qarena.ai/b/mub)).
- The known global bounds $5 \le N(12) \le 13$, which are unchanged by this result.

**New in this contribution:**

- Strong unextendibility of all 576 twelfth-root $F_6 \otimes F_2$ five-MUB quintuples against **arbitrary** complex vectors in $\mathbb{C}^{12}$ (strictly stronger than excluding a sixth basis inside the root-of-unity ansatz).
- Persistence of the obstruction under all six independent row-pair unitary rotations (a six-parameter family strictly containing Eq. (S.1.3)).
- Exact graph/orbit invariants (428 character classes, 702 edges, 576 triangles, 0 four-cliques, two disjoint orbits of size 288) and a standalone 434-term integer identity certificate (`obstruction12.json`) for the published one-parameter $\theta$-family.

**Novelty check (2026-12-18):** No prior strong-unextendibility proof for these dimension-12 families was found in the full TeX source of `arXiv:2609.40311`, the raw QArena MUB page, `arXiv:2610.12180`, an arXiv sweep of mutually unbiased bases papers since `2026-09-25`, all 3,109 GitHub issues/PRs of `OpenRSI-Foundation/physics-commons`, or the 1,575 accepted Physics Commons contributions (0 issues and 0 contributions reference `PC-5143`).

## Bases, Encoding, and Necessary Condition

Entries of the local witness `d12.json` are exponents of $\zeta = e^{i\pi/3}$, with the common factor $1/\sqrt{12}$ suppressed. Arrays are indexed by basis, column, and row. The coordinate basis $I$ is implicit.

For each nonstandard basis, the unnormalized inner product of two distinct columns must vanish. For two distinct nonstandard bases, every unnormalized inner product must have squared modulus $12$. `check_witness.py` counts exponent differences, computes squared moduli by cyclic convolution, and reduces the resulting integer polynomials modulo $\Phi_6(X) = X^2 - X + 1$ (or $\Phi_{12}(X) = X^4 - X^2 + 1$ when twelfth roots are supplied). This checks all 264 within-basis orthogonalities and 864 cross-basis squared overlaps exactly. Norms and unbiasedness to $I$ follow from the unit-modulus entries.

Rescale a putative extra unit vector by $\sqrt{12}$ and denote it by $x \in \mathbb{C}^{12}$. Unbiasedness to $A(w)$ means the unnormalized Fourier transform of $x \overline{w}$ has constant squared modulus $12$. Taking the inverse Fourier transform gives, for every $t \in G \setminus \lbrace 0 \rbrace$,

```math
C_{w,t}(x) = \sum_{k \in G} w_k \overline{w_{k+t}} \thinspace x_{k+t} \overline{x_k} = 0.
```

Unbiasedness to $I$ imposes $\vert x_k \vert = 1$ for every $k \in G$. No root-of-unity restriction is ever placed on $x$.

## Finite Reduction of the Input Configurations

First multiply all five bases on the left by $\mathrm{diag}(\overline{w_0})$. The coordinate rays are unchanged and the first phased basis becomes $F_G$. A scalar phase on each remaining basis sets its first row phase to $1$. For any two phases, unbiasedness is equivalent to flat Fourier magnitude of their pointwise quotient; call such a dephased vector *bent*.

`enumerate12.py` identifies $G \cong \mathbb{Z}_3 \times \mathbb{Z}_2^2$ via $(i,j) \mapsto (i \bmod 3, i \bmod 2, j)$. For each ternary coordinate, all $12^4$ four-entry blocks are transformed by the unnormalized Walsh matrix. At each of the four Walsh frequencies, the three block sums must give three Fourier outputs of squared modulus $12$; by Parseval, their input squared norms sum to $12$. The script prunes by that equality, checks all three outputs, and joins allowed triples across frequencies without sampling.

With $z = e^{i\pi/6}$, every sum is stored as $(a,b,c,d)$ in the basis $(1, z, z^2, z^3)$ using $z^4 = z^2 - 1$. Its squared modulus is

```math
(a^2 + b^2 + c^2 + d^2 + ac + bd) + (ab + bc + cd)\sqrt{3},
```

and multiplication by $z^4$ sends $(a,b,c,d) \mapsto (-a-c, -b-d, a, b)$. Thus every pruning check is exact integer arithmetic.

The exhaustive search finds **5,136** dephased twelfth-root bent vectors, of which **3,840** use sixth roots only (matching QArena). Multiplying by any of the 12 characters of $G$ permutes columns of the associated basis; quotienting by this action leaves **428** vertices. Joining two vertices when their quotient is bent gives a graph with **702** edges, **576** triangles, and **0** four-cliques. Every entry of every representative in all 576 triangles uses sixth roots only.

The 576 triangles split into two disjoint orbits of size 288 under affine row permutations of $G$ (which permute Fourier columns up to phases), complex conjugation, re-anchoring at any of the four phased bases, and scalar/character quotients. `enumerate12.py` verifies exact set equality. These are orbits under the stated group; they need not be inequivalent under all MUB equivalences.

## Two Representative Families and Six-Parameter Rotations

Label rows by $2i+j$ for $(i,j) \in \mathbb{Z}_6 \times \mathbb{Z}_2$, starting at $0$. In both representatives the first phase vector is identically $0$. The remaining three strings list exponents of $\zeta = e^{i\pi/3}$:

| Representative | Three phase strings | Matched row pairs |
| --- | --- | --- |
| A | `025224500054`, `055243500310`, `035523332553` | $(0,7),(1,6),(2,3),(4,10),(5,11),(8,9)$ |
| B | `000102250423`, `000240220204`, `000342030021` | $(0,1),(2,8),(3,9),(4,11),(5,10),(6,7)$ |

For each matched pair $(u,v)$ we have $2u = 2v$ in $G$ and $w_u / w_v = \pm 1$ for every one of the four phase vectors. Consequently every column of every $A(w_a)$ restricts on $(u,v)$ to a multiple of $(1,1)$ or $(1,-1)$. Applying any $2 \times 2$ unitary $U_\ell$ that fixes $(1,1)$ and multiplies $(1,-1)$ by an arbitrary unit-modulus phase preserves entry magnitudes and inner products across all four bases. Taking $U = \bigoplus_{\ell=1}^6 U_\ell$ yields a six-parameter family of five MUBs. Representative A with only pair $(1,6)$ rotated is the $\theta$-family of [arXiv:2609.40311, §I.A, Eq. (S.1.3)](https://arxiv.org/abs/2609.40311).

Pulling back a putative unbiased vector for the rotated bases by $U^\dagger$ preserves all original autocorrelations $C_{w_a,t}(x) = 0$ and preserves the norm within each matched pair:

```math
\vert x_u \vert^2 + \vert x_v \vert^2 = 2.
```

Only these six pair-sum equations (not the stronger individual constraints $\vert x_k \vert^2 = 1$) are used below, so the obstruction holds for every unitary acting within each matched pair.

## Linearization and Modular Rank Transfer

Work over $\mathbb{C}$. For matched pair $\ell = (u,v)$, write $\vert x_u \vert^2 = 1 + b_\ell$ and $\vert x_v \vert^2 = 1 - b_\ell$. Introduce formal coordinates $s = 1$, the six $b_\ell$, and the 21 products $q_{\ell m} = b_\ell b_m$ ($\ell \le m$). For each $r \in G$, define a matrix $M_r$ indexed by unordered pairs $a = (i,j)$ with $i+j=r$ (allowing $i=j$), whose physical entries are

```math
M_r[(i,j),(k,h)] = x_i x_j \overline{x_k x_h}.
```

Allocate one independent variable for each of the 438 oriented off-diagonal entries. If rows $i,j$ lie in pairs $\ell, m$ with signs $\epsilon, \eta \in \lbrace +1, -1 \rbrace$, the diagonal entry is $s + \epsilon b_\ell + \eta b_m + \epsilon \eta q_{\ell m}$. This yields a vector $Y$ of **466** coordinates:

1. Multiplying each $C_{w_a,t}(x) = 0$ ($a \in \lbrace 0,1,2,3 \rbrace$, $t \in G \setminus \lbrace 0 \rbrace$) by $x_j \overline{x_{j+t}}$ for each $j \in G$ pairs $(k+t,j)$ and $(k,j+t)$, both having sum $k+j+t$. This produces $4 \times 11 \times 12 = 528$ linear equations $LY = 0$.
2. The outer-product structure yields homogeneous quadratic relations: $s q_{\ell m} = b_\ell b_m$ (21 relations) and all $2 \times 2$ minors of every $M_r$ (4,377 relations, total 4,398).

Now linearize in the symmetric matrix $T = Y Y^T$ (ordinary transpose, no conjugation), imposing $LT = 0$ (both left and right) and the linearized quadratics. All coefficients lie in $\mathbb{Z}[\zeta]$. For any prime $p$ and root $z \in \mathbb{F}_p$ with $z^2 - z + 1 \equiv 0 \pmod{p}$, the map $\zeta \mapsto z$ is a ring homomorphism $\mathbb{Z}[\zeta] \to \mathbb{F}_p$. Any nonzero reduced minor lifts to a nonzero complex minor, so the complex nullity of the full linear system in $T$ is **at most** its modular nullity.

To compute the modular nullity compactly, choose a basis matrix $K$ for $\ker L$ over $\mathbb{F}_p$. Completing $K$ to a basis shows that the symmetric matrices satisfying $LT = 0$ are exactly $K R K^T$ with $R$ symmetric, and this map is injective. Restricting the quadratics to $Y = Ky$, collecting coefficients of $y_i y_j$ ($i \le j$), and performing sparse Gaussian elimination (`linear.py`) yields the rank of the quadratic equations on $R$—and hence a valid upper bound on the complex nullity of the entire system, even if $\mathrm{rank}(L)$ drops under reduction.

| Representative | Prime $p$ ($\zeta \mapsto z$) | $\mathrm{rank}(L)$ mod $p$ | $\dim \ker L$ | Symmetric vars | Additional rank | Remaining at most |
| --- | --- | --- | --- | --- | --- | --- |
| A | $31$ ($6$) | 445 | 21 | 231 | 213 | **18** |
| B | $31$ ($6$) | 446 | 20 | 210 | 192 | **18** |
| A | $7$ ($3$) | 445 | 21 | 231 | 213 | **18** |
| B | $7$ ($3$) | 445 | 21 | 231 | 213 | **18** |

## Exact 18-Dimensional Kernel at $s = 0$

The remaining 18 dimensions are exhibited explicitly over $\mathbb{Z}[\zeta]$ with $s = 0$. For each matched pair $\ell = (u,v)$, define $P_\ell$ by setting $q_{\ell\ell} = 1$, both off-diagonal entries between $(u,u)$ and $(v,v)$ to $1$, and every other coordinate to $0$ (in particular $s = 0$):

- Its only nonzero blocks are an all-ones $2 \times 2$ submatrix at $2u = 2v$ and a single entry $-1$ at $(u,v)$ in block $u+v$. Both have rank $1$, and all $s q_{\ell m} = b_\ell b_m$ vanish.
- In $LP_\ell$, only $t = v-u = u-v$ with $j \in \lbrace u, v \rbrace$ contributes; the two nonzero terms cancel because $w_u / w_v = \pm 1$. Hence $LP_\ell = 0$.
- The six matched pairs partition into three groups of two by their doubled label $2u$ (which distinguishes the three residues mod $3$ in the first coordinate). Pairs $\ell, m$ in different groups have disjoint nonzero blocks, so $P_\ell + P_m$ also satisfies every quadratic relation, and therefore $P_\ell P_m^T + P_m P_\ell^T$ lies in the kernel by polarization.

`rank12.py` checks all $6 + 3 \cdot 4 = 18$ vectors directly over $\mathbb{Z}[\zeta]$. The six squares $P_\ell P_\ell^T$ and twelve cross terms $P_\ell P_m^T + P_m P_\ell^T$ are linearly independent (inspecting the six $q_{\ell\ell}$ coordinates), so by the modular rank bound they **exhaust the entire complex kernel**. Every element of this kernel satisfies $T_{ss} = 0$, contradicting $T_{ss} = s^2 = 1$ for any physical vector $x$. This completes the proof for both orbits and all six-parameter row-pair rotation families.

*Remark (independent direct check).* In addition to the orbit reduction above, an independent audit verified all 576 triangles directly at $p = 10^9 + 9$ (with each triangle's own unique matching and six pair-sum constraints): 288 give $(445, 21, 213)$ and 288 give $(446, 20, 192)$, all with remaining dimension $\le 18$.

## Separate Direct Certificate for the Published $\theta$-Family

For representative A with only pair $(1,6)$ rotated (Eq. S.1.3 of `arXiv:2609.40311`), `check_obstruction.py` replays a redundant direct identity stored in `obstruction12.json` (434 integer tuples $(t, a, j, u, v)$ and a 167-bit positive integer scale $N$). Direct expansion in $\mathbb{Z}[\zeta]$ ($\zeta^2 = \zeta - 1$), using only $\vert x_k \vert^2 = 1$ for $k \notin \lbrace 1, 6 \rbrace$, verifies

```math
\sum (u + v\zeta) \thinspace C_{w_a,t}(x) \thinspace x_j \overline{x_{j+t}} = N \thinspace x_2 x_9 \overline{x_3 x_8}.
```

The left side vanishes for any unbiased vector while the right side has modulus $N > 0$, requiring no modular inference. The optional script `rebuild_obstruction.py` reconstructs `obstruction12.json` from scratch using two conjugate reductions of $\mathbb{Z}[\zeta]$ modulo $2^{521} - 1$ and rational reconstruction.

## Reproduction

Pure Python 3.10+ standard library (zero external packages, single-threaded):

```sh
OMP_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is recorded in [verification_output.txt](verification_output.txt) (ends in `PASS`). It verifies `d12.json` regeneration and exact cyclotomic checks, the full 5,136 / 3,840 / 428 / 702 / 576 / `[288, 288]` classification, six-pair deformations of A and B, the 18-dimensional $\mathbb{Z}[\zeta]$ kernel and modular ranks at $(p=31, z=6)$ and $(p=7, z=3)$, direct replay of `obstruction12.json`, a positive soundness control (a column of $A(w_3)$ satisfies all 396 equations of the first four bases and fails all 132 equations of the fifth), and 8 failing negative-control mutations.

To also reconstruct `obstruction12.json` from scratch in memory:

```sh
OMP_NUM_THREADS=1 python3 -IS -W error rebuild_obstruction.py
```

or pass `--rebuild` to `verify_all.py`.
