# OP-0037: UDP does not imply UDA for Pauli measurements

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Result

**Main Theorem.** The implication "UDP ⇒ UDA" is false. For every n ≥ 8 there is a set S ⊆ 𝒫ₙ with I ∈ S such that

* any two different pure states have different data on S (UDP holds);
* some pure state has the same data on S as a full-rank mixed state of rank 2ⁿ (UDA fails; at n = 8 the mixed state has rank 256, and for every n > 8 Section 4 gives a full-rank mixed state with σ' ≥ I/(4096·2ⁿ⁻⁸) > 0, crediting @yuema137 for catching the rank-256 gap in the original Section 4 and providing the full-rank witness).

At n = 8 the scheme, the pure state and the mixed state are explicit. The scheme has |S₈| = 57 793 strings (identity included) and omits |T₈| = 7 743. For general n ≥ 8, Section 4 gives a scheme of size |Sₙ| = 57 792 · 4ⁿ⁻⁸ + 1 (231 169 strings at n = 9).

| n | does UDP ⇒ UDA hold for all S? | source |
|---|---|---|
| 1, 2, 3 | yes | n = 1, 2: argument in the problem statement; n = 3: Li–Sun–Zeng, Theorem 2 |
| 4, 5, 6, 7 | **open** | not settled here |
| ≥ 8 | **no** | this work |

The problem asks for a proof or disproof "for every n and S". The answer is a **disproof**.

**What is proved by hand, and what by computer.** UDP is proved by hand (Theorem 1). It covers all real coefficients, with no sampling. The failure of UDA is an exact rational certificate, checked by `verify_all.py` (Theorem 2).

---

## 1. Notation

For x, z ∈ F₂ᵏ let W(x,z) = XˣZᶻ on k qubits. This equals ± a Pauli string if x·z = 0, and ±i times one if x·z = 1. The number of Y's in the string is |x∧z|. So the string is a real symmetric matrix when that number is even, and an imaginary antisymmetric matrix when it is odd.

Cut n qubits into blocks of **odd** size k. Here only k = 1 and k = 3 are used. The strings on one block have these types.

| type | meaning | k = 1 | k = 3 |
|---|---|---|---|
| I | identity | {I} | 1 string |
| N | pure Z-type or pure X-type, not I | {Z, X} | 7 + 7 = 14 |
| M | even number of Y's, not I, not N | none | 21 |
| odd | odd number of Y's | {Y} | 28 |

The **reserve** R of a block is R = {I} for k = 1 and R = M for k = 3.

**The scheme.** For a list of blocks, S contains exactly:

1. the identity;
2. every string that has type *odd* in at least one block;
3. every string whose blocks are all in N, except **at most one** block, which is in R.

T is the set of all other strings, and K = span_ℝ T. As in the problem statement, UDP holds iff K has no element of rank two, and UDA holds iff every nonzero element of K has at least two positive and at least two negative eigenvalues.

Write Sym_D for the real symmetric D×D matrices. The even strings of a k-qubit block are a basis of Sym_{2ᵏ}. By rule 2, no string of T has an odd block. Therefore

  K ⊆ Sym_{2^{k₁}} ⊗ Sym_{2^{k₂}} ⊗ … ⊗ Sym_{2^{k_m}}.  (1)

So each H ∈ K is a real symmetric matrix, and it does not change under transposition of any single block.

A string e is said to **see** a matrix O if tr(eO) ≠ 0. A matrix is **N-invisible** if no string of N sees it.

---

## 2. UDP holds (hand proof)

**Theorem 1.** For every list of blocks of size 1 or 3, let H ≠ 0 lie in the right side of (1) and have rank ≤ 2. Then some string of rule 3 sees H. Hence K has no nonzero element of rank ≤ 2, and S has UDP.

### Lemma 1 (visibility)

*Let k be odd and let χ ∈ ℝ^{2ᵏ} be nonzero. Then some string of N sees χχᵀ.*

*Proof.* Suppose no string of N sees χχᵀ. The strings Zᶻ (z ≠ 0) give Σₐ(−1)^{z·a}χₐ² = 0. So χₐ² is constant, and after scaling χₐ = ±1. The strings Xᵇ (b ≠ 0) give Σₐ χₐχ_{a+b} = 0. Sum over all b, including b = 0:

  (Σₐ χₐ)² = Σ_b Σₐ χₐχ_{a+b} = 2ᵏ.

The left side is the square of an integer. For odd k, 2ᵏ is not a square. Contradiction. ∎

(For even k the lemma is false: bent functions are counterexamples, for instance (1,1,1,−1).)

### Lemma 2 (small supports)

*Let H ∈ Sym_p ⊗ Sym_q be nonzero with rank ≤ 2. Then there are subspaces A ⊆ ℝᵖ and B ⊆ ℝ^q, each of dimension ≤ 2, with H ∈ Sym(A) ⊗ Sym(B).*

*Proof.* A real symmetric matrix of rank ≤ 2 can be written H = xyᵀ + yxᵀ with complex vectors x, y. (Use uuᵀ−vvᵀ = ½[(u+v)(u−v)ᵀ+(u−v)(u+v)ᵀ], uuᵀ+vvᵀ = ½[(u+iv)(u−iv)ᵀ+(u−iv)(u+iv)ᵀ], and y = x/2 for rank one.) Read x and y as p×q matrices X, Y. For s ∈ ℂ^q put x(s) = Xs and y(s) = Ys. Invariance under transposition of the first factor says exactly

  x(s) ∧ y(t) = x(t) ∧ y(s) for all s, t.  (2)

*Case 1: rank X ≥ 2.* If x(t) = 0, then x(s) ∧ y(t) = 0 for all s. So y(t) is parallel to every x(s). Since rank X ≥ 2, y(t) = 0. Hence Y = LX for a linear map L on im X, and (2) becomes ξ ∧ Lη = η ∧ Lξ for ξ, η ∈ im X. Wedge with ξ: ξ ∧ η ∧ Lξ = 0. So Lξ ∈ span(ξ, η) whenever ξ, η ∈ im X are independent.

If dim im X ≥ 3, two different choices of η give Lξ ∈ span(ξ) for all ξ. So L = λ·1. Then (2) reads 2λ ξ∧η = 0, so λ = 0, Y = 0 and H = 0. Contradiction.

So dim im X = 2, and L maps im X into itself. The columns of X and Y lie in the 2-dimensional space im X. The rows of X and Y = LX lie in the 2-dimensional row space of X.

*Case 2: rank Y ≥ 2.* The same proof with x and y exchanged.

*Case 3: rank X ≤ 1 and rank Y ≤ 1.* Both the column spaces together and the row spaces together have dimension ≤ 1 + 1 = 2.

In all cases, the left support of H (the span of the ranges of all partial contractions (id⊗ω)H) lies in the column space, and the right support lies in the row space. H is real, so both supports are defined over ℝ with the same dimensions. ∎

**Two consequences.**

* (C1) For every e, the partial contraction H_e = (tr₁(e ·) ⊗ id)H lies in Sym_q and its range lies in B. So rank H_e ≤ 2. If H satisfies (1), then H_e satisfies (1) for the remaining blocks.
* (C2) If H = ±χχᵀ has rank one, then χ is a product vector. Indeed, invariance under transposition of the first factor says χ_{aα}χ_{bβ} = χ_{bα}χ_{aβ}. So all 2×2 minors of χ, read as a p×q matrix, are zero. Repeating this for all blocks gives χ = χ₁⊗…⊗χ_m with real χⱼ.

### Lemma 3 (one-block step)

*Let H ∈ Sym_{2ᵏ} ⊗ Sym_q be nonzero with rank ≤ 2, k odd. Then either*

* (a) *some e ∈ N on the first block has H_e ≠ 0, or*
* (b) *H = O ⊗ G with rank O = 2, rank G = 1, and O is N-invisible.*

*Proof.* Let 𝒪 ⊆ Sym(A) be the space of all partial contractions (id⊗ω)H. Suppose (a) fails. Then every O ∈ 𝒪 is N-invisible. By Lemma 1, 𝒪 contains no matrix of rank one. So dim A = 2. Also dim 𝒪 ≤ 2, because the 3-dimensional space Sym(A) contains rank-one matrices.

*Suppose dim 𝒪 = 2.* Let f₁, f₂ be a basis of A and write O = Σ o_{ij} fᵢfⱼᵀ with a symmetric 2×2 matrix o. Put g_a = (f₁(a), f₂(a)) ∈ ℝ². Then O_{aa} = g_aᵀ o g_a. The strings Zᶻ (z ≠ 0) do not see O. So O_{aa} does not depend on a. Hence every matrix g_a g_aᵀ − g_b g_bᵀ annihilates 𝒪 under the trace pairing. The annihilator of 𝒪 in the 3-dimensional space Sym₂ has dimension 1.

Since f₁, f₂ are independent, two of the vectors g_a, g_b are independent. Change the basis of A so that g_a = (1,0) and g_b = (0,1). The annihilator is then spanned by diag(1,−1). For any other index c,

  g_c g_cᵀ = diag(1,0) + s·diag(1,−1) = diag(1+s, −s).

The left side has determinant 0, so s ∈ {0, −1}, and g_c = ±(1,0) or ±(0,1). The space 𝒪 consists of all o with o₁₁ = o₂₂. It contains the matrix with all entries 1, that is O = (f₁+f₂)(f₁+f₂)ᵀ, which has rank one. Contradiction.

*So dim 𝒪 = 1.* Then H = O ⊗ G. Here O ≠ 0 is N-invisible, so rank O ≠ 1 by Lemma 1. From rank O · rank G ≤ 2 we get rank O = 2 and rank G = 1. ∎

### Lemma 4 (reserve strings)

*Let O ≠ 0 be in Sym_{2ᵏ} with rank ≤ 2, k ∈ {1, 3}. Then some string of N ∪ R sees O.*

*Proof.* For k = 1, N ∪ R = {X, Z, I} is a basis of Sym₂. For k = 3, N ∪ M is a basis of the traceless part of Sym₈. A matrix not seen by it is c·I, which has rank 8 or is 0. ∎

### Proof of Theorem 1

Induction on the number m of blocks. For m = 1 this is Lemma 4. Let m ≥ 2 and apply Lemma 3 to the first block.

* In case (a) there is e₁ ∈ N with H_{e₁} ≠ 0. By (C1), H_{e₁} has rank ≤ 2 and satisfies (1) on m − 1 blocks. By induction, a string e′ with at most one reserve block, and all other blocks in N, sees H_{e₁}. Then e₁ ⊗ e′ sees H and is a string of rule 3.
* In case (b), H = O ⊗ G with G = ±χχᵀ. The matrix G satisfies (1) on the other blocks. By (C2), χ = χ₂⊗…⊗χ_m. By Lemma 1, each χⱼχⱼᵀ is seen by some eⱼ ∈ N. By Lemma 4, O is seen by some e₁ ∈ N ∪ R. Then e₁⊗e₂⊗…⊗e_m sees H and is a string of rule 3.

An element of K is not seen by any string of S. So K has no nonzero element of rank ≤ 2. If two pure states had equal data, their difference would be such an element. ∎

---

## 3. UDA fails at n = 8 (exact certificate)

**Theorem 2.** Take n = 8 with blocks 3 + 3 + 1 + 1. Then |S| = 57 793, S has UDP, and S does not have UDA.

UDP is Theorem 1. For UDA we give a pure state ψ and a density matrix σ > 0 with equal data on S.

**The pure state.** Let

  φ = (−9, 5, 5, 5, 5, 5, 5, 5)/16, ψ = φ ⊗ φ ⊗ |00⟩.

The norm is right, since 81 + 7·25 = 256. The expectations of φ on one 3-qubit block are

| strings | Zᶻ, z ≠ 0 (7) | Xˣ, x ≠ 0 (7) | XˣZᶻ of type M (21) | odd (28) |
|---|---|---|---|---|
| value | p_z = 7/32 | p_x = 15/64 | p_m = −35/64 | 0 |

(For the strings with two Y's, XˣZᶻ is minus the Pauli string. The sign is the same for ψ and σ, so it plays no role.)

**The mixed state.** On 3 qubits let 𝐈 be the identity and let 𝐳, 𝐱, 𝐦 be the sums of Zᶻ (z ≠ 0), Xˣ (x ≠ 0), and XˣZᶻ (type M). Set

  σ = (1/256) [ U⊗|00⟩⟨00| + V⊗|01⟩⟨01| + V⊗|10⟩⟨10| + Q⊗|11⟩⟨11| ],

where U, V, Q are 64×64 matrices of the form Σ c_{ab} a⊗b with a, b ∈ {𝐈, 𝐳, 𝐱, 𝐦} and c_{ab} = c_{ba}. (The script calls Q "T".) All coefficients below are divided by 1024.

| | 𝐈𝐈 | 𝐈𝐳 | 𝐈𝐱 | 𝐈𝐦 | 𝐳𝐳 | 𝐳𝐱 | 𝐳𝐦 | 𝐱𝐱 | 𝐱𝐦 | 𝐦𝐦 |
|---|---|---|---|---|---|---|---|---|---|---|
| U | 2622 | 912 | 976 | −604 | 286 | 300 | −328 | 315 | −363 | −84 |
| V | 358 | 142 | 142 | 58 | 90 | 90 | 36 | 90 | 36 | 16 |
| Q | 758 | 268 | 268 | −90 | 90 | 90 | −90 | 90 | −90 | −90 |

**Equal data.** Both ψψᵀ and σ are diagonal in the last two qubits. So all strings with X or Y there give 0 for both. Both matrices are real symmetric on each 3-qubit block. So all strings with an odd block give 0 for both. The remaining strings of S have qubit part Q₁Q₂ ∈ {I,Z}², and rule 3 leaves these conditions. (Let p be the φ-value of a type.)

| qubit part | strings of S on the 3-qubit blocks | condition on coefficients |
|---|---|---|
| II | only 𝐈𝐈 (the trace) | U + 2V + Q = 4 |
| ZI and IZ | N⊗N | U − Q = 4·p_a·p_b |
| ZZ | N⊗N, N⊗M, M⊗N | U − 2V + Q = 4·p_a·p_b |

They hold. For example:

* trace: 2622 + 2·358 + 758 = 4096 = 4·1024;
* 𝐳𝐳: 286 − 90 = 196 = 1024·4·(7/32)², and 286 − 180 + 90 = 196;
* 𝐳𝐱: 300 − 90 = 210 = 1024·4·(7/32)(15/64);
* 𝐱𝐱: 315 − 90 = 225 = 1024·4·(15/64)²;
* 𝐳𝐦: −328 − 72 − 90 = −490 = 1024·4·(7/32)(−35/64);
* 𝐱𝐦: −363 − 72 − 90 = −525 = 1024·4·(15/64)(−35/64).

(The qubit parts ZI and IZ have one reserve block already. That is why N⊗M does not appear there.) The script also compares all 65 536 expectation values directly, without using this table.

**Positivity.** Exact rational elimination shows that U − 𝐈/16, V − 𝐈/16 and Q − 𝐈/16 are positive definite: all 64 pivots are positive in each case. So σ ≥ I/4096 > 0. Its trace is 1. It is a density matrix of rank 256, so it is not pure.

**Conclusion.** ψψᵀ and σ have equal data on S, and σ ≠ ψψᵀ. So UDA fails. ∎

In terms of inertia: H = ψψᵀ − σ lies in K. It is negative definite on the orthogonal complement of ψ, and it has trace zero. So its inertia is exactly (n₊, n₋) = (1, 255). By Theorem 1, no element of the same K has rank two. This is the format the problem statement asks for in a disproof.

---

## 4. All n ≥ 8 (full-rank extension, crediting @yuema137)

*Revision note.* The original version of this section omitted $\{P \otimes Z^c : P \in T_8, c \in \mathbb{F}_2^r\}$ and used $\sigma \otimes |0\cdots 0\rangle\langle 0\cdots 0|$, which establishes the UDP/non-UDA disproof for all $n \ge 8$ but has rank $256$ rather than full rank $2^n$ when $n > 8$. We thank **@yuema137** (issue #11451 review) for identifying this rank-$256$ caveat, proving that no full-rank witness exists in the original §4 kernel for $n > 8$, and giving the full-rank witness construction below (together with a $(3,3,1,\dots,1)$ block repair of size $235\,777$ at $n=9$). Below we adopt @yuema137's full-rank witness on an even simpler $n$-qubit scheme $S_n$ of size $57\,792 \cdot 4^{n-8} + 1$ ($231\,169$ at $n=9$).

Let $S_8, T_8, K_8, \psi, \sigma$ be as in Section 3, and set $r = n - 8 \ge 0$ and $m = 2^r$. Define the $n$-qubit scheme $S_n$ by retaining the global identity together with every non-identity string of $S_8$ tensored with any $r$-qubit Pauli string:
$$
  S_n = \{I_{2^n}\} \cup \{P \otimes Q : P \in S_8 \setminus \{I_8\},\ Q \in \mathcal{P}_r\}, \qquad |S_n| = 57\,792 \cdot 4^r + 1.
$$
The omitted set is
$$
  T_n = \mathcal{P}_n \setminus S_n = \{P \otimes Q : P \in T_8,\ Q \in \mathcal{P}_r\} \cup \{I_8 \otimes Q : Q \in \mathcal{P}_r \setminus \{I_r\}\},
$$
so the kernel $K_n = \operatorname{span}_{\mathbb{R}} T_n$ is
$$
  K_n = \bigl(K_8 \otimes \mathrm{Herm}(m)\bigr) \oplus \bigl(\mathbb{R} I_8 \otimes \mathrm{Herm}_0(m)\bigr),
$$
where $\mathrm{Herm}_0(m)$ is the real space of traceless $m \times m$ Hermitian matrices.

* **UDP holds.** Let $H \in K_n$ have $\operatorname{rank}(H) \le 2$. For any vector $|\alpha\rangle \in \mathbb{C}^m$, consider the $256 \times 256$ compression
  $$
    H_\alpha := (I_8 \otimes \langle\alpha|)\, H\, (I_8 \otimes |\alpha\rangle).
  $$
  Since every $Q \in \mathcal{P}_r$ is Hermitian, $\langle\alpha|Q|\alpha\rangle \in \mathbb{R}$, so $H_\alpha = M_\alpha + c_\alpha I_8$ with $M_\alpha \in K_8$ and $c_\alpha \in \mathbb{R}$. Because $K_8$ and $I_8$ both lie in $\mathrm{Sym}_8 \otimes \mathrm{Sym}_8 \otimes \mathrm{Sym}_2 \otimes \mathrm{Sym}_2$, so does $H_\alpha$, and $\operatorname{rank}(H_\alpha) \le \operatorname{rank}(H) \le 2$. Moreover, for blocks $(3, 3, 1, 1)$ every rule-3 string $P$ has at least one 3-qubit block in $N$, hence $P \in S_8 \setminus \{I_8\}$ is traceless; therefore $\operatorname{tr}(P H_\alpha) = \operatorname{tr}(P M_\alpha) + c_\alpha \operatorname{tr}(P I_8) = 0$. By Theorem 1, $H_\alpha = 0$ for every $|\alpha\rangle \in \mathbb{C}^m$. By complex polarization of the sesquilinear map $(\alpha, \beta) \mapsto (I_8 \otimes \langle\alpha|)H(I_8 \otimes |\beta\rangle)$,
  $$
    4\,(I_8 \otimes \langle\alpha|)H(I_8 \otimes |\beta\rangle) = H_{\alpha+\beta} - H_{\alpha-\beta} - i H_{\alpha+i\beta} + i H_{\alpha-i\beta} = 0
  $$
  for all $|\alpha\rangle, |\beta\rangle \in \mathbb{C}^m$, hence $H = 0$. Thus $K_n$ has no nonzero element of rank $\le 2$, and $S_n$ has UDP.

* **UDA fails with a full-rank mixed state (@yuema137's witness).** Let $P_0 = |0\cdots 0\rangle\langle 0\cdots 0|$ on the last $r$ qubits. Take the pure state $\rho' = (\psi\psi^T) \otimes P_0$ and the mixed state
  $$
    \sigma' = \sigma \otimes P_0 + \frac{1}{4096\,m}\, I_8 \otimes (I_m - m P_0) = \left(\sigma - \frac{I_8}{4096}\right) \otimes P_0 + \frac{1}{4096\,m}\, I_{2^n}.
  $$
  Since $\sigma \ge I_8/4096$ (Section 3), we have $\sigma' \ge I_{2^n}/(4096\,m) > 0$, so $\sigma'$ is strictly positive definite of **full rank $2^n$**, with $\operatorname{tr}(\sigma') = \operatorname{tr}(\sigma) + \frac{256}{4096 m}(m - m) = 1$. Finally, $I_m - m P_0 \in \mathrm{Herm}_0(m)$ is traceless and $\psi\psi^T - \sigma \in K_8$, so
  $$
    \rho' - \sigma' = (\psi\psi^T - \sigma) \otimes P_0 - \frac{1}{4096\,m}\, I_8 \otimes (I_m - m P_0) \in K_n.
  $$
  Hence $\operatorname{tr}(O\rho') = \operatorname{tr}(O\sigma')$ for every $O \in S_n$, and $\rho' - \sigma'$ has exact inertia $(1, 2^n - 1, 0)$.

This proves the Main Theorem with a full-rank mixed state for every $n \ge 8$. ∎

---

## 5. Why it works

* A rank-two element of K must pass the test of Lemma 3 in every block. This forces it to look like a product state in all blocks but one. The strings in N see every real product state, so they catch it.
* The mixed state does not have to look like a product. The data of φ on N are weak: Σ_{e∈N} p_e² = 7(p_z² + p_x²) = 2947/4096 < 1. Every real 3-qubit stabilizer state has at least 1 here, by Lemma 1. This gap leaves room for a mixed state.
* The scheme satisfies the two necessary conditions of Li–Sun–Zeng. T contains a commuting quartet with product ±I, and T is not commuting. The script finds examples of both.

---

## 6. What remains open

* **n = 4, 5, 6, 7.** This work does not decide these cases. The smallest n with a separation is between 4 and 8.
* **Numerical hints only (not certified, not used above).** Floating-point searches were run during this work. For n = 4 and 5 every exact zero that was found was a rank-two collision. For several block lists of the family above with n ≤ 7, the search for a mixed partner stopped at a positive distance. Modified 6- and 7-qubit schemes with fewer reserve strings gave small distances, but not zero. These searches prove nothing about n ≤ 7.
* **Size of S.** The 8-qubit scheme is not claimed to be minimal. No attempt was made to make |S| small.
* **Robustness.** Theorem 1 says that different pure states have different data. It does not give a lower bound for the difference.

---

## 7. Comparison with the literature

* **C. Zhang, X. Zhu, B. Zeng, PRA 109, 022425 (2024).** As quoted in the problem statement, they report numerical agreement of UDP and UDA in tested schemes, including n = 4 (106 strings) and n = 5 (393 strings). There is no conflict: the counterexample here has n = 8.
* **J. Wu et al., PRA 112, 062421 (2025).** As quoted in the problem statement, they study uniqueness for one given target state. Here UDP is a property of the whole scheme.
* **H. Li, B. Sun, B. Zeng, arXiv:2610.12320v1 (October 2026).** They prove UDA for n ≥ 3 when T has no commuting quartet with product ±I (Theorem 1), equivalence at n = 3 (Theorem 2), and equivalence for commuting T at any n (Theorem 3). Section VI says: "The central open question is whether UDP implies UDA for every Pauli measurement scheme." The Main Theorem answers this question in the negative. The kernel criteria used here are their Eqs. (6) and (7).
* **What is new here, to the author's knowledge:** the block scheme S, Lemmas 2–4 and Theorem 1, and the exact 8-qubit certificate. Lemma 1 is the standard fact that bent functions exist only in even dimension. Only the preprint above was consulted directly, in part. No systematic search for later work was done, so priority should be checked before submission.

---

## 8. Verification

Run `python3 verify_all.py`. It needs only the Python 3 standard library, uses one thread, and takes a few seconds. Its output is in `verification_output.txt`.

| claim | how it is checked |
|---|---|
| block types, \|S\|, membership of all 3 920 detection strings | exhaustive |
| Lemma 1 for k = 1, 3 | exhaustive over all sign vectors, plus the hand proof |
| Lemmas 2, 3 and Theorem 1 | **hand proof**; the script only tests Lemma 2 on exact examples |
| Lemma 4 | dimension count |
| equal data of ψ and σ | all 65 536 strings, exact integers |
| σ > 0 | exact rational pivots |
| extension | exact check of all 231 169 retained strings and full rank 512 at n = 9; the general case is Section 4 |

Negative controls, all exact:

* even block size k = 2: the bent vector (1,1,1,−1)/2 is invisible to N, so Lemma 1 fails;
* reserve strings removed from S: an explicit rank-two collision appears, so UDP fails;
* one datum of σ changed by 1/262144: the comparison detects it;
* indefinite matrices: the positivity test rejects them.

One extra block tests 300 random maximal commuting groups. It is marked SANITY and is not part of the proof.
