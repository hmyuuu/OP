# PC-10474: Bounded-Degree Limits of the Unitary-Group Positive-Definite Bound for MUBs

**STATUS: PARTIAL.** The unrestricted question — whether $B(d) = d + 1$ for every $d \ge 2$ — remains open.
This entry proves two exact cutoff results with zero external dependencies and zero floating-point arithmetic in the final verifier:

- **Theorem A (all $d \ge 2$, cutoffs $4 \le k \le 7$).** For every $d \ge 2$ and every $4 \le k \le 7$, $`B_{\le k}(d) = d + 1`$. For $d \ge 6$ and **every** complex Hadamard matrix $H \in \mathcal{H}(d)$, the $M \times M$ orbit measure $`\mu_{[H]}`$ is a feasible dual certificate through degree $7$, with zero slack on $`\pi_2 = (2, 0, \dots, 0, -2)`$.
- **Theorem B ($d = 6$, cutoffs $4 \le k \le 9$).** For $H = F_6$, $`T_{F_6} \succeq -\frac{1}{6} I`$ on $`E_4^M`$, hence $`B_{\le 8}(6) = B_{\le 9}(6) = 7`$. We also determine the full exact 131-dimensional spectrum of the normalized operator on $`E_4^M`$.

Theorem A contains BDK Theorem 1.10 ($`B_{\le 6}(6) = 7`$) as the case $d = 6$, extends it to all dimensions $d \ge 2$ and to odd degree $7$, and shows that every polynomial relaxation of degree $\le 7$ depends only on flatness ($`|H_{ij}|^2 = 1/d`$). Theorem B extends the $d = 6$ cutoff from degree $6$ to degree $9$. We also give an exact separation witness showing that $`\widehat{\mu}_{[H]}`$ becomes $H$-dependent starting at weight $8$, separating $F_6$ from Tao's order-6 matrix $S_6$ on both $`\pi_4`$ and $`\pi_5`$.

Primary source: A. S. Bandeira, N. Doppelbauer, and D. Kunisky, *Dual bounds for the positive definite functions approach to mutually unbiased bases*, [arXiv:2202.13259](https://arxiv.org/abs/2202.13259) (v1, 2022-02-27; hereafter BDK).

---

## 1. Setup, Degree Truncation, and the $`E_r^M`$ Criterion

Let $`V = \mathbb{C}^d`$ ($d \ge 2$), let $U(d)$ carry normalized Haar measure, and let $\mathcal{H}(d)$ be the set of flat (complex Hadamard) unitaries, i.e. $U \in U(d)$ with $`|U_{ij}| = 1/\sqrt{d}`$ for all $i, j$.

- **Primal bounds.** Let $B(d)$ be the infimum of $h(I)$ over real, continuous, positive definite functions $h : U(d) \to \mathbb{R}$ with $\int_{U(d)} h(U)\,dU = 1$ and $h(H) \le 0$ for all $H \in \mathcal{H}(d)$. Let $`B_{\le k}(d)`$ be the same infimum restricted to polynomials of total degree $\le k$ in the entries of $U$ and $`\overline{U}`$.
- **Feasibility for $0 \le k \le 3$ (empty set).** Let $`M = \mathbb{T}^d \rtimes S_d \subset U(d)`$ be the group of generalized permutation (monomial) matrices. Averaging any feasible $h$ independently on the left and right over Haar measure on $M$ preserves real-valuedness, positive definiteness, the Haar integral $1$, and nonpositivity on $`\mathcal{H}(d)`$ (since $`M \mathcal{H}(d) M = \mathcal{H}(d)`$). Left and right scalar phases remove unbalanced monomials ($a \ne b$ in $`U^{\otimes a} \otimes \overline{U}^{\otimes b}`$). Thus, for total degree $\le 3$, only constants and terms $`U_{ij} \overline{U}_{kl}`$ can survive. Independent row and column phases leave only $`|U_{ij}|^2`$, and permutations make their coefficients equal. By unitarity, $\sum_{i,j} |U_{ij}|^2 = d$ is constant, so the averaged function is identically equal to its Haar mean $1$, contradicting $h \le 0$ on the nonempty set $\mathcal{H}(d)$. Hence the feasible set is empty for $0 \le k \le 3$ (so $`B_{\le k}(d) = +\infty`$).
- **Upper bound for $k \ge 4$.** The normalized Kolountzakis–Matolcsi–Weiner (KMW) quartic (BDK Eq. (2)),

```math
h_0(U) = \frac{d + 1}{d - 1}\left(\sum_{i,j=1}^d |U_{ij}|^4 - 1\right),
```

  has total degree $4$, is real and positive definite, satisfies $`h_0(H) = 0`$ for every $H \in \mathcal{H}(d)$, has Haar average $1$ (since $\mathbb{E}\sum_{i,j}|U_{ij}|^4 = \frac{2d}{d+1}$), and attains $`h_0(I) = d + 1`$. Therefore $`N(d) \le B(d) \le B_{\le k}(d) \le d + 1`$ for every $k \ge 4$.
- **Orbit measure and Fourier compression.** For $H \in \mathcal{H}(d)$, let $`\mu_{[H]}`$ be the pushforward of $`\mathrm{Haar}(M) \times \mathrm{Haar}(M)`$ under $(m_1, m_2) \mapsto m_1 H m_2$ (BDK Definition 3.4). It is a probability measure supported on $\mathcal{H}(d)$. For each irreducible representation $\pi$ of $U(d)$, let $`\widetilde{V}_\pi`$ be the subspace of $M$-invariant vectors and $`\Pi_\pi`$ the orthogonal projector onto $`\widetilde{V}_\pi`$. Then (BDK §4.2)

```math
\widehat{\mu}_{[H]}(\pi) = \Pi_\pi \pi(H) \Pi_\pi.
```

- **Dual criterion (BDK Lemma 2.8) and Hermiticity.** A normalized real positive definite polynomial of degree $\le k$ expands as $`h(g) = 1 + \sum_{\pi \ne 1} \mathrm{tr}(A_\pi \pi(g))`$ with $`A_\pi \succeq 0`$ and $`h(I) - 1 = \sum_{\pi \ne 1} \mathrm{tr}(A_\pi)`$. If $`\widehat{\mu}_{[H]}(\pi)`$ is **Hermitian** and satisfies $`\widehat{\mu}_{[H]}(\pi) \succeq -\frac{1}{d} I`$ for every **nontrivial** irrep $\pi \ne 1$ occurring in $`U^{\otimes a} \otimes \overline{U}^{\otimes b}`$ with $a + b \le k$, then

```math
0 \ge \int h\,d\mu_{[H]} = 1 + \sum_{\pi \ne 1} \mathrm{tr}\!\left(A_\pi \widehat{\mu}_{[H]}(\pi)\right) \ge 1 - \frac{h(I) - 1}{d},
```

  which yields $`h(I) \ge d + 1`$. (Hermiticity is essential: here all low-degree blocks in Theorem A are real scalars, and the entire degree-8 Gram form for $F_6$ in Theorem B is proved exactly real and symmetric.)
- **Reduction to balanced tensors $`E_r^M`$.** Label irreps by non-increasing integer highest weights $w \in \mathbb{Z}^d$. Scalar phases in $M$ force $\sum_i w_i = 0$ on $`\widetilde{V}_w \ne 0`$. Since an irrep in $`U^{\otimes a} \otimes \overline{U}^{\otimes b}`$ satisfies $\sum_i w_i = a - b$, only balanced pairs $a = b \le r$ contribute through total degree $2r + 1$. Thus odd degree $2r + 1$ adds no new active irreps beyond even degree $2r$. Every highest weight $w$ with $\sum_i w_i = 0$ and $`\|w\|_1 = 2s \le 2r`$ appears in $`V^{\otimes s} \otimes (V^\ast)^{\otimes s}`$, which embeds $U(d)$-equivariantly into $`E_r := \mathrm{End}(V^{\otimes r})`$ via $`X \mapsto X \otimes \mathrm{id}_{V^{\otimes(r-s)}}`$. Hence:

> **(Star criterion.)** Let $`T_H(X) := \Pi_M(H^{\otimes r} X H^{\ast\otimes r})`$ act on the $M$-invariant subspace $`E_r^M`$, where $`\Pi_M`$ is the orthogonal projector onto $`E_r^M`$. If $`T_H`$ is Hermitian and $`T_H \succeq -\frac{1}{d} I`$ on $`E_r^M`$, then $`B_{\le 2r}(d) \ge B_{\le 2r+1}(d) \ge d + 1`$.

The subspace $`E_r^M`$ has an orthogonal basis $`P_O = \sum_{(I,J) \in O} |e_I\rangle\langle e_J|`$ indexed by $S_d$-orbits $O$ of pairs $(I, J) \in [d]^r \times [d]^r$ with identical entry multiplicities (equal content). Their squared Hilbert–Schmidt norms are $`D_{OO} = |O|`$, and the Gram matrix $`G_{O_1, O_2} = \langle P_{O_1}, T_H P_{O_2}\rangle_{\mathrm{HS}}`$ satisfies $`T_H \succeq -\frac{1}{d} I \iff G + \frac{1}{d} D \succeq 0`$ (provided $G$ is Hermitian). For $d \ge r$, grouping by the equality set-partition $\beta$ of the top word $I$ gives

```math
\dim E_r^M = \sum_{\beta \vdash [r]} \frac{r!}{\prod_{B \in \beta} |B|!},
```

which evaluates to $3, 16, 131$ for $r = 2, 3, 4$ (verified in `verify_all.py`, Part 2).

---

## 2. Theorem A: All $d \ge 2$ and $4 \le k \le 7$

Let $`\pi_j := \pi_{(j, 0, \dots, 0, -j)}`$ denote the $j$-th frame representation.

**Lemma A1 (Hadamard-independent frame eigenvalues).** *Let $`d \ge 3`$ and $`j \in \{2, 3\}`$. For every $`H \in \mathcal{H}(d)`$, $`\dim \widetilde{V}_{\pi_j} = 1`$ and $`\widehat{\mu}_{[H]}(\pi_j) = c_j(d)\,\Pi_{\pi_j}`$ with*

```math
c_2(d) = -\frac{1}{d}, \qquad c_3(d) = \frac{4}{d^2}.
```

*Proof.*
1. The decomposition $`\mathrm{End}(\mathrm{Sym}^j V) = \bigoplus_{\ell=0}^{j} \pi_\ell`$ is multiplicity-free (by Pieri's rule, or bihomogeneous harmonic decomposition). In the monomial basis, zero-weight operators are diagonal, and $S_d$-invariance forces them to be constant on occupation-type orbits. Thus for $d \ge j$, $`\dim \mathrm{End}(\mathrm{Sym}^j V)^M = p(j)`$, the partition number. Since $p(0), p(1), p(2), p(3) = 1, 1, 2, 3$, successive differences give $`\dim \widetilde{V}_{\pi_\ell} = 1, 0, 1, 1`$ for $\ell = 0, 1, 2, 3$.
2. For any unit vector $x \in V$, let $`E_x`$ be the rank-1 projector onto $`x^{\otimes j}`$ in $`\mathrm{Sym}^j V`$, and let $Q$ be the orthogonal projector of $`\mathrm{End}(\mathrm{Sym}^j V)`$ onto $`\pi_j`$. Then $Q$ commutes with $`\mathrm{Ad}(U)`$ for all $U \in U(d)$. Set $`F := \sum_{i=1}^d E_{e_i}`$ (which is $M$-invariant) and $`v := Q F \in \widetilde{V}_{\pi_j}`$.
3. Define $`\Phi(x, y) := \langle Q E_x, E_y \rangle_{\mathrm{HS}}`$. Since $`\Phi`$ is $U(d)$-invariant and phase-invariant, and $`\mathbb{CP}^{d-1}`$ is two-point homogeneous, $`\Phi(x, y) = \varphi(|\langle x, y \rangle|^2)`$ for a polynomial $\varphi$ of degree $j$. Because $`y \mapsto \Phi(x, y)`$ is fixed by the stabilizer of $[x]$ and orthogonal to all lower-degree summands $`\pi_0, \dots, \pi_{j-1}`$, $\varphi(t)$ is orthogonal to $1, t, \dots, t^{j-1}$ with respect to the Haar density $(d-1)(1-t)^{d-2}\,dt$ on $[0, 1]$. Hence $\varphi(t) = \kappa\,P_j^{(d-2, 0)}(2t - 1)$ with $\kappa = \varphi(1) / P_j^{(d-2,0)}(1) > 0$ (since the coherent projectors $`E_x`$ span $`\mathrm{End}(\mathrm{Sym}^j V)`$ and $Q \ne 0$).
4. Using $`Q = Q^\ast = Q^2`$, $`[Q, \mathrm{Ad}(H)] = 0`$, and $`\mathrm{Ad}(H) E_{e_l} = E_{h_l}`$ (where $h_l$ is the $l$-th column of $H$), we obtain

```math
\|v\|^2 = \langle QF, F \rangle_{\mathrm{HS}} = d\bigl(\varphi(1) + (d - 1)\varphi(0)\bigr),
```

```math
\langle v, \pi_j(H) v \rangle_{\mathrm{HS}} = \langle QF, \mathrm{Ad}(H)F \rangle_{\mathrm{HS}} = d^2 \varphi(1/d),
```

   where the second equality uses only flatness, $`|H_{il}|^2 = 1/d`$.

5. Using the explicit Jacobi representation (DLMF Eq. (18.5.E8)),

```math
P_j^{(d-2, 0)}(2t - 1) = \sum_{i=0}^{j} \binom{d - 2 + j}{i}\binom{j}{i} t^i (t - 1)^{j-i},
```

   exact polynomial arithmetic in $`\mathbb{Q}[d]`$ (`verify_all.py`, Part 1) verifies:
   - for $j = 2$: $`P_2(1) + (d-1)P_2(0) = \frac{1}{2}(d-1)(d+2)`$ (positive for $d \ge 2$), and $`d^2 P_2(1/d) = -\frac{1}{2}(d-1)(d+2)`$, so $`c_2(d) = d P_2(1/d) / (P_2(1) + (d-1)P_2(0)) = -1/d`$;
   - for $j = 3$: $`P_3(1) + (d-1)P_3(0) = \frac{1}{6}(d-2)(d-1)(d+3)`$ (positive for $d \ge 3$), and $`d^3 P_3(1/d) = \frac{2}{3}(d-2)(d-1)(d+3)`$, so $`c_3(d) = 4/d^2`$.

   In particular $v \ne 0$ spans the 1-dimensional space $`\widetilde{V}_{\pi_j}`$, and $`\widehat{\mu}_{[H]}(\pi_j) = c_j(d)\,\Pi_{\pi_j}`$. ∎

**Lemma A2 (exhaustion of $`E_3^M`$ for $d \ge 6$).** *Let $`d \ge 6`$. Among all nontrivial irreps $`\pi_w`$ with $`\sum_i w_i = 0`$ and $`\|w\|_1 \le 6`$, only $`\pi_2`$ and $`\pi_3`$ satisfy $`\widetilde{V}_w \ne 0`$.*

*Proof.* Every such irrep embeds in $`E_3 = V^{\otimes 3} \otimes (V^\ast)^{\otimes 3}`$. By the orbit formula, $`\dim E_3^M = 16`$ for $d \ge 3$. Direct Pieri branching of $`V^{\otimes 3} \otimes (V^\ast)^{\otimes 3}`$ for every $d \ge 6$ gives: tensoring with $`V^{\otimes 3}`$ produces shapes $(3)$, $(2, 1)$, and $(1, 1, 1)$ with multiplicities $1, 2, 1$; tensoring next with $`(V^\ast)^{\otimes 3}`$ (with dominant intermediate weights in $`\mathbb{Z}^d`$, where $d \ge 6$ prevents the positive and negative parts from colliding) yields multiplicities:
- $6$ for the trivial irrep $(0, \dots, 0)$ (since $`1^2 + 2^2 + 1^2 = 6`$),
- $9$ for $`\pi_2`$ (since there are $3$ placements of the single removal from $(3)$ or $(2, 1)$ paired with two bottom-coordinate decrements, giving $`3(1 + 2) = 9`$),
- $1$ for $`\pi_3`$ (the unique path from $(3)$ with zero removals and three bottom-coordinate decrements).

Checked directly by `verify_all.py`, Part 2 for $d = 6, 7, 8$. Each of these three irreps has $`\dim \widetilde{V} = 1`$ by Lemma A1 step 1, so together they account for $6 + 9 + 1 = 16 = \dim E_3^M$. Every other irrep occurring in $`E_3`$ therefore has $`\widetilde{V}_w = 0`$. ∎

**Theorem A.** *For every $`d \ge 2`$ and every $`4 \le k \le 7`$, $`B_{\le k}(d) = d + 1`$. For $`d \ge 6`$ and every $`H \in \mathcal{H}(d)`$, $`\mu_{[H]}`$ is a feasible dual certificate through degree $`7`$.*

*Proof.* For $k \ge 4$, the normalized KMW quartic $h_0$ gives $`B_{\le k}(d) \le d + 1`$. For $d \in \{2, 3, 4, 5\}$, $d$ is a prime power, so a complete set of $d + 1$ MUBs exists (BDK Proposition 1.3), giving $`B_{\le k}(d) \ge N(d) = d + 1`$. For $d \ge 6$ and any nontrivial irrep $\pi \ne 1$ occurring in polynomials of degree $\le 7$, Lemmas A1 and A2 imply that $`\widehat{\mu}_{[H]}(\pi)`$ equals $0$, $-\frac{1}{d}\Pi_\pi$, or $\frac{4}{d^2}\Pi_\pi$. Each is Hermitian and $\succeq -\frac{1}{d} I$. BDK Lemma 2.8 then gives $`B_{\le 7}(d) \ge d + 1`$. ∎

As an exact finite cross-check, `verify_all.py` (Part 3) computes the full $16 \times 16$ Gram matrix $`A = d^3 G`$ exactly by cyclotomic reduction for $F_6$, Tao's order-6 complex Hadamard matrix $S_6$ (arXiv:math/0306134), $F_7$, and $F_8$. The $2 \times 2$ phase cross-ratios modulo $6$ show that $F_6$ contains primitive 6th roots ($1, 5 \bmod 6$) whereas $S_6$ contains only cube roots ($0, 2, 4 \bmod 6$), so $F_6$ and $S_6$ are inequivalent under $M \times M$; yet both yield the exact same $16 \times 16$ Gram matrix at $r = 3$, and all four matrices have exact spectrum $`\{1^6, (-1/d)^9, (4/d^2)^1\}`$ on $`E_3^M`$.

---

## 3. Necessary Degree Threshold and Exact $H$-Dependence

- Because $`c_2(d) = -1/d`$ is achieved for every $H \in \mathcal{H}(d)$, the degree $\le 7$ dual has zero slack. Any primal polynomial $h$ achieving $h(I) < d + 1$ for $d \ge 6$ must have a nonzero component in some irrep with $`\|w\|_1 \ge 8`$.
- At $d = 6$, the five *new* weight-8 irreps listed in BDK Table 1 are $`(2,2,0,0,-2,-2)`$, $`(3,1,0,0,-1,-3)`$, $`(4,0,0,0,-2,-2)`$, $`(2,2,0,0,0,-4)`$, and $`(4,0,0,0,0,-4)`$. These describe the new weight-8 cases at $d = 6$, not all higher weights.
- **Exact $H$-dependence witness at $d = 6$ (`verify_all.py`, Part 5).** Using exact Eisenstein integer arithmetic in $`\mathbb{Z}[e^{i\pi/3}]`$, we compute the compressed trace $`\mathrm{tr}\,\widehat{\mu}_{[H]}(\pi_k)`$ for $k = 1, \dots, 5$ by subtracting the compressed trace on $`\mathrm{End}(\mathrm{Sym}^{k-1} \mathbb{C}^6)^M`$ from that on $`\mathrm{End}(\mathrm{Sym}^k \mathbb{C}^6)^M`$:

| $k$ (weight $2k$) | $F_6$ $`\mathrm{tr}\,\widehat{\mu}(\pi_k)`$ | Tao $S_6$ $`\mathrm{tr}\,\widehat{\mu}(\pi_k)`$ | Relation |
| :--- | :---: | :---: | :--- |
| $1$ (2) | $0$ | $0$ | Equal (Lemma A1) |
| $2$ (4) | $-1/6$ | $-1/6$ | Equal (Lemma A1) |
| $3$ (6) | $1/9$ | $1/9$ | Equal (Lemma A1) |
| $4$ (8) | $-19/360$ | $-5/72$ | **Separated** |
| $5$ (10) | $-1/30$ | $1/36$ | **Separated** |

  Notice that $F_6$ and $S_6$ agree through weight $6$, separate already at weight $8$ ($-19/360$ vs. $-5/72$, and the $F_6$ value $-19/360$ matches the exact quadratic trace in Theorem B below), and separate with opposite sign at weight $10$ ($-1/30$ vs. $1/36$).
- Combined with Theorem B below, at $d = 6$ any primal polynomial beating $7$ must have a nonzero component in an irrep with $`\|w\|_1 \ge 10`$.

---

## 4. Theorem B: Exact Certification for $d = 6$ and $4 \le k \le 9$

**Theorem B.** *For $`H = F_6`$, $`T_{F_6}`$ is Hermitian and satisfies $`T_{F_6} \succeq -\frac{1}{6} I`$ on $`E_4^M`$. Consequently, $`B_{\le 8}(6) = B_{\le 9}(6) = 7`$.*

*Proof (exact integer verification, `verify_all.py`, Part 4).*

1. **Orbits and basis sizes.** For $d = 6$ and $r = 4$, the $131$ orbits of zero-weight pairs in $[6]^4 \times [6]^4$ decompose by top-word multiplicity partition as:

| Top multiplicities | Orbits | Orbit size | Pairs |
| :--- | ---: | ---: | ---: |
| $(4)$ | $1$ | $6$ | $6$ |
| $(3, 1)$ | $16$ | $30$ | $480$ |
| $(2, 2)$ | $18$ | $30$ | $540$ |
| $(2, 1, 1)$ | $72$ | $120$ | $8{,}640$ |
| $(1, 1, 1, 1)$ | $24$ | $360$ | $8{,}640$ |
| **Total** | **$131$** | | **$18{,}306$** |

2. **Exact integer Gram matrix.** For $H = F_6$ with $\omega = e^{2\pi i/6}$, the matrix $A = 6^4 G$ has entries $`A_{O_1, O_2} = \sum_{(I,J)\in O_1, (K,L)\in O_2} \omega^{I\cdot K - J\cdot L}`$. Every entry is computed in exact integer arithmetic by reducing the residue histogram modulo the cyclotomic polynomial $`\Phi_6(x) = x^2 - x + 1`$, fixing one row label and one column label to $0$ by translation symmetry (multiplying by $6^2$). Both triangles are computed independently and verified to have zero imaginary part and exact symmetry $A = A^T$. (Indeed, negating row labels conjugates every phase, and swapping $O_1, O_2$ transposes the pairing.)
3. **Shifted integer matrix and exact Bareiss PSD proof.** Since $`T_{F_6} \succeq -\frac{1}{6} I \iff G + \frac{1}{6} D \succeq 0`$, we form the integer symmetric matrix

```math
X = 6A + 6^4 D = 6^4(6G + D).
```

   Its maximum entry magnitude is $`1{,}244{,}160`$, and its SHA-256 (row-major signed little-endian `int64`) is `07b9be8de9b912b459fbd185c86f7d4137530e8849eac2bfb3608193bbd5c5c5`. Bareiss fraction-free Schur elimination with exact divisibility checks (every remainder checked to be $0$, and a zero pivot accepted only when the entire remaining row is identically zero) preserves inertia by congruence and terminates with **rank $59$** and **nullity $72$**, proving $X \succeq 0$.
   *(Independent cross-check during development: with FLINT's monic characteristic polynomial $`p(x) = \det(xI - X)`$ of degree $`131`$, the shifted polynomial $`(-1)^{131} p(-x) = \det(xI + X)`$ has all nonnegative coefficients, with $`x^{72}`$ the lowest nonzero term. Since $`X`$ is real symmetric, this independently confirms $`X \succeq 0`$ with nullity $`72`$.)*

4. **Complete exact spectrum of the normalized operator.** Write $`\widetilde{T} = D^{-1/2} G D^{-1/2}`$. Exact integer rank computations confirm the kernel dimensions at six rational eigenvalues: $1$ (multiplicity $24$), $-1/6$ ($72$), $1/9$ ($16$), $1/90$ ($4$), $2/135$ ($9$), and $1/18$ ($4$), accounting for $129$ of $131$ dimensions. Note that Pieri branching (`verify_all.py`, Part 2) gives multiplicities $24, 72, 16$ for the trivial, $`\pi_2`$, and $`\pi_3`$ irreps in $E_4$ at $d = 6$, matching the first three eigenspaces exactly. Restricting $`D^{-1} G`$ to the $5$-dimensional subspace spanned by the five diagonal occupation-type projectors in $`\mathrm{End}(\mathrm{Sym}^4 \mathbb{C}^6)^M`$ and subtracting the three known lower-frame eigenvalues ($1, -1/6, 1/9$) isolates the remaining $2$-dimensional factor on $`\widetilde{V}_{\pi_4}`$: trace $-19/360$, determinant $-1/270$, characteristic polynomial $`x^2 + \frac{19}{360} x - \frac{1}{270}`$. Thus the full characteristic polynomial of $`\widetilde{T}`$ is

```math
(x - 1)^{24}\left(x + \frac{1}{6}\right)^{72}\left(x - \frac{1}{9}\right)^{16}\left(x - \frac{1}{90}\right)^{4}\left(x - \frac{2}{135}\right)^{9}\left(x - \frac{1}{18}\right)^{4}\left(x^2 + \frac{19}{360}x - \frac{1}{270}\right).
```

   The two irrational roots on $`\widetilde{V}_{\pi_4}`$ are $`(-19 \pm \sqrt{2281})/720`$. Since $`2281 < 101^2 = 10201`$, the smallest root strictly exceeds $(-19 - 101)/720 = -1/6$.

5. **Conclusion.** The star criterion gives $`B_{\le 8}(6) \ge B_{\le 9}(6) \ge 7`$, and the normalized KMW quartic $h_0$ gives the matching upper bound $7$. ∎

---

## 5. Exact Negative Controls and What Remains Open

**Negative controls (`verify_all.py`, Part 6).** Every control rejects as required:
1. **Non-flat unitary $`I_3 \otimes F_2 \in U(6)`$.** Each row has two squared entries equal to $1/2$ and four equal to $0$. Exact evaluation of $`P_3^{(4,0)}(2t - 1)`$ yields eigenvalue $-1/5 < -1/6$ on $`\pi_3`$, violating the dual lower bound and proving that Lemma A1 requires flatness.
2. **Stricter thresholds.** $`T_H \succeq -\frac{1}{d+1} I`$ is rejected by exact Bareiss elimination for $F_6, S_6, F_7, F_8$ at $r = 3$, and $`T_{F_6} \succeq -\frac{1}{7} I`$ is rejected at $r = 4$ (also triggered via `--fail-control`, exiting $1$).
3. **Indefinite matrices.** `psd_bareiss` rejects both `[[1, 2], [2, 1]]` and `[[0, 1], [1, 0]]`.

**What remains open.**
- Whether $B(d) = d + 1$ holds for non-prime-power dimensions $d$ (BDK Conjecture 1.11 / `PC-10474`).
- At $d = 6$: degrees $k \ge 10$ ($r \ge 5$, where $`\dim E_5^M`$ and the pair count grow rapidly and require symmetry reduction such as BDK Appendix D).
- At non-prime-power $d \in \{10, 12, 14, \dots\}$: degrees $k \ge 8$ ($r \ge 4$).
