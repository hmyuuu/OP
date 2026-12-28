# Six bases for the two-qubit marginals of three qubits: partial results on OP-0054

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: PARTIAL.** The question for six *arbitrary* bases stays open here, so `6 <= M_min <= 7` is unchanged.
What is proved:

| Class of bases | Result |
| --- | --- |
| All vectors factor across one common cut `ab\|c` (vectors may be entangled inside `ab`) | six fail; the minimum is exactly **7** |
| All vectors fully product (any orthonormal product basis, feed-forward or not) | six fail; the minimum is exactly **7** |
| Every basis is a stabilizer basis up to its own local unitary | the minimum is exactly **9** |
| Each basis is fully product or stabilizer up to a local unitary, mixed freely | six fail |
| Six arbitrary bases | necessary conditions only (Theorem 4) |

## 1. Notation

Write a Hermitian operator on three qubits in the 64 Pauli strings. Let `P_1, P_2, P_3` project onto the strings of weight 1, 2, 3.
These spaces have dimensions 9, 27, 27. Let `P_ab` project onto the 9 strings that act on exactly the pair `ab`.
Let `T` be the weight-3 space. Let `S' = R1 + S`, so `dim S' = 37` and all operators are `S' ⊕ T`.

For a unit vector `φ`, let `l_q` in `R^3` be the Bloch vector of qubit `q`, `t_ab` in `R^{3x3}` the pair part, and `t` in `R^{3x3x3}` the weight-3 part of `φφ*`.
Coefficients are `<φ|P|φ>`. Let `A_1, A_2, A_3` be the sums of squared coefficients of weight 1, 2, 3.

For a basis `B_i`, let `D_i` be the 7-dimensional space of traceless real combinations of its projectors.
For a list of vectors `Φ`, let `V(Φ)` be the real span of the projectors `φφ*`.

**Lemma 0 (count).** Let `M` bases be sufficient, let `V` be the span of all their projectors, and let `u = dim P_3(V)`. Then `37 + u = dim V <= 7M + 1`. For `M = 6` this gives `u <= 6`. If `M = 6` and `u = 6`, then the sum `D_1 + ... + D_6` is direct.

*Proof.* Sufficiency means `S' ⊆ V`. The kernel of `P_3` on `V` is `V ∩ S' = S'`. So `dim V = 37 + u`. Also `V = R1 + ΣD_i`, and `dim ΣD_i <= 7M`. For `M = 6`, `u = 6` the traceless part of `V` has dimension 42 = 6·7, so the sum is direct. ∎

**Lemma 1 (weights).** Every pure three-qubit state has `A_2 = 3` and `A_1 + A_3 = 4`. Hence `A_3 >= 1`, with equality exactly for product states.

*Proof.* For `{a,b,c} = {1,2,3}`, the marginals `ρ_ab` and `ρ_c` have equal purity:
`(1 + |l_a|² + |l_b|² + |t_ab|²)/4 = (1 + |l_c|²)/2`.
Sum over `c`. This gives `3 + 2A_1 + A_2 = 6 + 2A_1`, so `A_2 = 3`.
Purity of the state gives `1 + A_1 + A_2 + A_3 = 8`. Each `|l_q| <= 1`, so `A_1 <= 3`. Equality means that all three marginals are pure, so the state is a product. ∎

## 2. The contraction lemma

**Lemma 2.** Let `Φ` be a finite set of unit vectors `φ_x = ψ_x ⊗ c_x` that all factor across the cut `ab|c`. Here `ψ_x` is any pure state of `ab`. Then

`dim P_ab(V(Φ)) <= dim P_3(V(Φ))`.

*Proof.* Let `C_x` be the correlation matrix of `ψ_x`, and let `n_x` be the Bloch vector of `c_x`. Then `|n_x| = 1`.
The pair part of `φ_x` on `ab` is `C_x`. The weight-3 part is `C_x ⊗ n_x`.
Each set `{n : n·n_x = 0}` is a plane. Finitely many planes do not cover `R^3`. Choose `n` with `n·n_x ≠ 0` for all `x`.
Contract the third index with `n`. This is a linear map on `T`. It sends `C_x ⊗ n_x` to `(n·n_x) C_x`.
So it maps `P_3(V(Φ)) = span{C_x ⊗ n_x}` onto `span{(n·n_x) C_x} = span{C_x} = P_ab(V(Φ))`. A linear map does not raise dimension. ∎

**Theorem 1.** Suppose that all vectors of `M` sufficient bases factor across one common cut. Then `M >= 7`. The bound is attained. So the minimum is exactly 7 in this class, and also in the smaller class of fully product bases.

*Proof.* Sufficiency gives `dim P_ab(V) = 9`. Lemma 2 gives `u >= 9`. Lemma 0 gives `7M + 1 >= 46`, so `M >= 45/7 > 6`.
The seven settings in the problem statement are fully product and sufficient. The verifier rechecks this exactly. ∎

This covers, for example, every adaptive scheme that measures the same qubit in some basis, possibly chosen by the outcome of a joint measurement on the other two. It also covers product bases that no feed-forward scheme can realize.

*Remark (n qubits).* The same proof works for the `(n-1)`-body marginals of `n` qubits with fully product vectors. It gives `u >= 3^{n-1}` and `M >= (4^n - 1 - 3^n + 3^{n-1})/(2^n - 1)`. For `n = 2` this is 3, which the settings `XX, YY, ZZ` attain.

## 3. Stabilizer bases

An *LU-stabilizer basis* is `(U_1⊗U_2⊗U_3)` applied to a stabilizer basis. The local unitary may differ from basis to basis.

**Lemma 3.** For an LU-stabilizer basis, `D_i` is the direct sum of its weight-1, weight-2 and weight-3 parts. Their dimensions `(d_1, d_2, d_3)` are `(3,3,1)`, `(1,3,3)` or `(0,3,4)`. The first type is fully product.

*Proof.* For a stabilizer basis, `D_i` is spanned by the 7 non-identity Pauli strings, up to sign, of a maximal commuting group. So `D_i` is graded by weight.
Each vector of the basis has coefficient `±1` on exactly these strings. Lemma 1 gives `d_2 = A_2 = 3` and `d_1 + d_3 = 4`.
The weight-1 strings in a commuting group act on distinct qubits, so `d_1 <= 3`.
If `d_1 >= 2`, say `A` on qubit 1 and `B` on qubit 2 are in the group, then every group element has `1` or `A` on qubit 1, and `1` or `B` on qubit 2. Maximality then puts a weight-1 string of qubit 3 in the group. So `d_1 = 3` and all vectors are product. This leaves `d_1` in `{0, 1, 3}`.
A local unitary acts as a rotation on each Bloch index. It preserves the weight spaces and all three dimensions. ∎

**Theorem 2.** If every basis in a sufficient list is LU-stabilizer, the list has at least 9 members. Nine is attained.

*Proof.* `P_2(V)` has dimension 27 and each basis supplies 3. So `M >= 9`. The nine settings `ABC` with `A, B` in `{X,Y,Z}` and `C` fixed by a Latin square suffice: each pair string occurs once, and all weight-1 strings occur. ∎

**Theorem 3.** No sufficient list of six bases consists only of fully product bases and LU-stabilizer bases.

*Proof.* Suppose there is one. Let `s` bases be LU-stabilizer but not fully product, and let `p = 6 - s` be fully product.
Let `V_p` be the sum of `D_i` over the product bases, and `V_s` the sum over the others.

1. Apply Lemma 2 to the three cuts. This gives `dim P_2(V_p) <= 3 dim P_3(V_p) <= 3u <= 18`. Also `dim P_2(V_p) <= 7p`, and `dim P_2(V_s) <= 3s`.
2. Since `P_2(V)` has dimension 27, we need `18 + 3s >= 27` and `7(6-s) + 3s >= 27`. So `s >= 3` and `s <= 3`. Hence `s = p = 3`.
3. Now all bounds in step 1 that were used are equalities: `dim P_2(V_p) = 18`, `dim P_2(V_s) = 9`, `u = 6`, and the sum `P_2(V_p) + P_2(V_s)` is direct.
4. By Lemma 0 the six spaces `D_i` are in direct sum. So `dim V_p = dim V_s = 21`.
5. Let `K_p` and `K_s` be the kernels of `P_2` on `V_p` and `V_s`. Then `dim K_p = 21 - 18 = 3`. By step 3, the kernel of `P_2` on `V_p + V_s` is `K_p + K_s`.
6. This kernel contains the whole weight-1 space, because `S ⊆ V_p + V_s`. So `dim P_1(K_p) + dim P_1(K_s) >= 9`.
7. We have `dim P_1(K_p) <= 3`. By Lemma 3, `V_s` is graded, and its weight-1 part has dimension at most `3·1 = 3`. So `dim P_1(K_s) <= 3`.

The sum is at most `6 < 9`. This is a contradiction. ∎

## 4. What six arbitrary bases must satisfy

**Theorem 4.** Suppose that six orthonormal bases are sufficient. Then:

1. `u <= 6`: the weight-3 parts of all 48 vectors lie in one space of dimension at most 6.
2. For each cut `ab|c`, at least three of the 48 vectors are entangled across that cut.
3. At least nine of the 48 vectors are not fully product. They occur in at least two bases.
4. At most three of the bases are LU-stabilizer.
5. At least one basis is neither fully product nor LU-stabilizer.

*Proof.*
(1) is Lemma 0.
(2) Let `Φ_0` be the vectors that factor across the cut, and let `ε` be the number of the others. Then `9 = dim P_ab(V) <= dim P_ab(V(Φ_0)) + ε <= u + ε <= 6 + ε`.
(3) Let `Φ_p` be the fully product vectors and `ε` the number of the others. Lemma 2 on three cuts gives `27 <= 3u + ε <= 18 + ε`. So `ε >= 9`, and one basis has only 8 vectors.
(4) If `k` bases are LU-stabilizer, then `27 <= 3k + 7(6-k) = 42 - 4k`. So `k <= 3`.
(5) is Theorem 3. ∎

In particular, five fully product bases plus one arbitrary basis always fail.

## 5. Why this does not finish the problem

Lemma 2 is false without the factorization hypothesis. Take the GHZ state with stabilizers `XXX, -XYY, -YXY, -YYX, ZZ1, Z1Z, 1ZZ`, all 8 vectors of its basis, and the local bases `XXX, XYY, YXY, YYX`.
All weight-3 parts lie in the 4-dimensional span of `XXX, XYY, YXY, YYX`. But the pair parts on `12` span `XX, XY, YX, YY, ZZ`, which is 5 dimensions. The verifier checks this example.

**Conjecture (not proved).** If the projectors of a set of pure three-qubit states span a space that contains `S'`, then that space has dimension at least 46. Equivalently, `u >= 9` without any product hypothesis.

By Lemma 0 this would give `M_min = 7`. Only `u >= 7` is needed for that. The evidence below is floating-point and heuristic. It is not part of any proof and `verify_all.py` does not use it.

- Free optimization over `N` pure states, with a ridge parameter `λ`. The scaled error settles as `λ -> 0` for `N = 46` (one start). It keeps growing for `N = 45` (56 random starts) and `N = 43` (one start).
- Hill climbing over sets of the 1080 stabilizer states. The best value of `dim V - u` was 29, 33, 35, 37 for `u = 6, 7, 8, 9`. The value needed is 37.
- Six-basis searches, both free and with imposed symmetry (18 cyclic symmetry types), found no solution with bounded coefficients.

For 43 states and for six bases the error itself still decreases slowly with `λ`, while the coefficients grow. This suggests that degenerate limits come close. If so, a proof cannot rest only on an inequality that is stable under limits. Lemma 2 avoids this because it uses `n·n_x ≠ 0` for a finite set.

## 6. Verification

Run `python3 verify_all.py`. It uses only the standard library and exact integer or rational arithmetic. It checks the finite facts and the examples used above, tests the lemmas on exact random instances, and runs negative controls. The general statements rest on the written proofs, not on the random instances.
