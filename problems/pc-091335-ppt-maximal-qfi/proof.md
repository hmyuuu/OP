# OP-0034: quantum Fisher information of PPT probes

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Status

**This is a partial result. Conjecture 1 for equal ancillas, `F_Q <= B_d` for all PPT probes, is neither proved nor refuted here.**

Write `s = sqrt(d)`, `B_d = 16s/(1+s)`, `T = sqrt(1+s+s^2)`. Let `p` be the weight of the probe in the qubit sectors `00,11`.

| Result | Scope | Status |
|---|---|---|
| **Theorem 1.** `F_Q <= B_d`, sharp | PPT probes with no coherence between sectors `{00,11}` and `{01,10}` | proved |
| **Theorem 2.** `F_Q <= 16((T-1)/s)^2 < B_d + 4/(s(1+s)^2)` | all PPT probes, all `d` | proved |
| **Theorem 3.** `F_Q <= B_d` unless `0 < p - s/(1+s) < 1/((1+s)(1+s+s^2))` | all PPT probes, all `d` | proved |
| **Theorem 4.** `B_min(dA,dB)` is *not* an upper bound for unequal ancillas | `(dA,dB) = (1,2), (2,3)` | exact certificates |
| `F_Q <= B_d` for all PPT probes with `dA = dB = d >= 2` | the conjecture | **open** |

Theorem 2 fixes the asymptotic deficit. For every `d`,

    B_d <= max F_Q < B_d + 4 d^(-3/2),   so   16 - max F_Q = 16/(1+sqrt d) - O(d^(-3/2)).

| d | B_d (attained) | Theorem 2 upper bound |
|---|---|---|
| 2 | 9.372583 | 9.697661 |
| 3 | 10.143594 | 10.366456 |
| 4 | 10.666667 | 10.833990 |
| 9 | 12.000000 | 12.069151 |
| 100 | 14.545455 | 14.548591 |

## 0. Setup

Let Alice's ancilla have dimension `dA` and Bob's `dB`. Put `D = dA dB`. Theorems 1-3 hold for all `dA, dB` with `s = sqrt(min(dA,dB))`. The problem is the case `dA = dB = d`.

Put `J = H/2`. It equals `1, 0, 0, -1` on the qubit sectors `00, 01, 10, 11`. Put `a(rho) = F_Q(rho,H)/16`. Define

    q   = Tr rho_{01,01} + Tr rho_{10,10},     p = 1 - q,
    C   = rho_{00,11}  (a D x D matrix),       c = ||C||_1  (trace norm),
    nu  = p - 2c.

`rho >= 0` gives `c <= sqrt(Tr rho_00 Tr rho_11) <= p/2`, so `nu >= 0`. Also `2c + nu + q = 1`. `G` denotes the transpose on Bob's ancilla for a `D x D` matrix. It denotes the transpose on `BB'` for the full state.

**Variational formula.** For Hermitian `X`, `2Tr(rhodot X) - Tr(rho X^2) = F_Q - Tr(rho (X-L)^2)`, where `L` is a Hermitian solution of `(rho L + L rho)/2 = rhodot`. A solution exists because `rhodot` vanishes on `ker rho x ker rho`. This includes states with zero eigenvalues. With `X = 4Y`,

    a(rho) = max over Hermitian Y of  Tr rho( i[J,Y] - Y^2 ).                      (0)

**Unnormalised pure vectors.** Let `psi` have squared norm `n` and let `delta = (J - <J>)psi`. Then
`<psi|i[J,Y]|psi> = -2 Im<delta|Y psi> <= ||delta||^2 + ||Y psi||^2`. So the right side of (0) is at most `||delta||^2`. If the sectors `00`, `11`, `{01,10}` of `psi` have norms `x, y, z`, then

    <psi| i[J,Y] - Y^2 |psi>  <=  phi := (x^2+y^2) - (x^2-y^2)^2/n,   n = x^2+y^2+z^2.   (1)

If `rho = sum_i |psi_i><psi_i|`, then (0) and (1) give `a(rho) <= sum_i phi_i`. In particular `a(rho) <= p`.

## 1. Lemma 1: the PPT coherence bound

**Lemma 1.** Let `V` be a unitary on `C^dA x C^dB`. Then `(V^G V^G†)^G <= dB * 1`. For every PPT probe, `2c <= s q` with `s = sqrt(min(dA,dB))`.

*Proof.* Write `V = sum_ij V^{ij} x |i><j|` in Bob's basis. Then `V^G V^G† = sum_{i,j,l} V^{ij} V^{il}† x |j><l|`. Its partial transpose `K` has the `(l,j)` block `sum_i V^{ij} V^{il}†`. Take a vector `x = sum_l x_l x |l>` and put `t^i_{jl} = V^{ij}† x_l`. Then

    <x|K|x> = sum_{i,j,l} <t^i_{jl}, t^i_{lj}>
            = sum_{i,j,l} ||t^i_{jl}||^2 - (1/2) sum_{i,j,l} ||t^i_{jl} - t^i_{lj}||^2.

The first sum is `<x| Tr_B(VV†) x 1 |x> = dB ||x||^2`. This proves the first claim.

The `(01,10)` block of `rho^G` is `C^G`. Its `(01,01)` and `(10,10)` blocks are `rho_01^G` and `rho_10^G`. Choose a unitary `V` with `Tr(C V†) = c`. Test `rho^G >= 0` on the operator with blocks `r^(-1/2) V^G` in sector `01` and `-r^(1/2) 1` in sector `10`, where `r = sqrt(dB)`:

    2c = 2 Re Tr( C^G (V^G)† )
       <= (1/r) Tr( rho_01^G V^G V^G† ) + r Tr rho_10
        = (1/r) Tr( rho_01 (V^G V^G†)^G ) + r Tr rho_10
       <= r (Tr rho_01 + Tr rho_10) = sqrt(dB) q.

The last step uses `rho_01 >= 0`. Exchanging Alice and Bob preserves `J`, `q`, `c` and the PPT condition. So the bound also holds with `sqrt(dA)`. QED

## 2. Lemma 2: Fisher information from the coherence norm

Define `Phi(c,nu,q) = 2c + nu q/(nu+q)`, with the last term `0` when `nu+q = 0`.

**Lemma 2.** Every density matrix (PPT or not) satisfies `a(rho) <= Phi(c,nu,q)`.

*Proof.* **Step 1: a canonical decomposition.** Write `rho = R R†`. Let `R_+`, `R_-`, `R_0` be the rows of `R` in the sectors `00`, `11`, `{01,10}`. Then `C = R_+ R_-†`. Take the polar form `C = P V` with `P = (CC†)^(1/2)` and `V` unitary. Put `r = V R_-` and `M = r r†`. Then `R_+ r† = C V† = P >= 0`.

`P` is Hermitian and vanishes on `ker r† = (range M)^perp`. So `range P` lies in `range M`. Let `Lambda = M^(-1/2) P M^(-1/2)` on `range M`. It is positive semidefinite, with eigenvalues `lambda_k` and orthonormal eigenvectors `g_k`. Write `r = M^(1/2) W` with `W` a partial isometry onto `range M`. The vectors `e_k = W† g_k` are orthonormal. Put `f_k = M^(1/2) g_k`. Then

    r e_k = f_k,     R_+ e_k = R_+ r† M^(-1/2) g_k = P M^(-1/2) g_k = lambda_k f_k.

Complete `{e_k}` to an orthonormal basis. The added vectors `e` satisfy `r e = 0`, so `R_- e = 0`. The columns `psi_i = R e_i` give `rho = sum_i |psi_i><psi_i|`. Each `psi_i` has sector norms `x_i, y_i, z_i`. For the first group `x_k = lambda_k ||f_k||` and `y_k = ||f_k||`. For the added group `y = 0`. Hence

    c = Tr P = Tr(R_+ r†) = sum_k lambda_k ||f_k||^2 = sum_i x_i y_i.

**Step 2: one vector.** Put `c_i = x_i y_i`, `nu_i = (x_i - y_i)^2`, `q_i = z_i^2`, `n_i = 2c_i + nu_i + q_i`. Since `(x^2-y^2)^2 = nu(nu+4c)`,

    Phi(c_i,nu_i,q_i) - phi_i = 2 c_i nu_i (nu_i + 2q_i) / ((nu_i+q_i) n_i) >= 0     (both sides are 0 if nu_i = 0).

**Step 3: the sum.** The function `h(nu,q) = nu q/(nu+q)` is superadditive, because

    h(a+c, b+e) - h(a,b) - h(c,e) = (ae - bc)^2 / ((a+b)(c+e)(a+b+c+e)) >= 0.

The numbers `c_i`, `nu_i`, `q_i` sum to `c`, `nu`, `q`. So `a(rho) <= sum phi_i <= sum Phi_i <= Phi(c,nu,q)`. QED

## 3. Theorem 1: the conjecture without inter-sector coherence

**Theorem 1.** Let `rho` be PPT and commute with `Z x Z x 1`. Equivalently, its blocks between `{00,11}` and `{01,10}` vanish. Then `F_Q <= 16s/(1+s)`. The bound is attained for every `dA, dB`.

*Proof.* Now `rho = rho_pm + rho_0`. Decompose the two parts separately. The part `rho_0` contributes nothing. Apply Lemma 2, in its homogeneous form, to `rho_pm`, whose `q` is `0`. This gives `a <= 2c`. By Lemma 1, `a <= s q = s(1-p)`. Also `a <= p`. Adding `s` times the second bound to the first gives `(1+s) a <= s`.

For attainment, let `m = min(dA,dB)` and embed the known state `rho_*` of Pal et al. for dimension `m`. It has no inter-sector coherence and `F_Q = 16 sqrt(m)/(1+sqrt(m))`. QED

Two more classes satisfy `F_Q <= 16s/(1+s)` with inter-sector coherence allowed:

- `nu = 0`, that is `||rho_{00,11}||_1 = p/2`. Then `a <= 2c <= s q` and `a <= p`.
- `p <= s/(1+s)`. Then `a <= p`.

## 4. Theorems 2 and 3: all PPT probes

**Theorem 2.** Every PPT probe satisfies `F_Q <= 16 R(s)`, where

    R(s) = ((T-1)/s)^2,   T = sqrt(1+s+s^2),
    R(s) - s/(1+s) = 1/( (1+s)^2 (X+2T) ) < 1/(4 s (1+s)^2),   X = (2s^2+3s+2)/(1+s).

*Proof.* If `q >= 1/(1+s)`, then `a <= p <= s/(1+s)`. Now let `q < 1/(1+s)`, so `s q < 1-q`. If `q = 0`, then `c = 0` by Lemma 1 and Lemma 2 gives `a <= 0`. Let `q > 0`. For fixed `q`, substitute `nu = 1-q-2c` in `Phi`. Then `d Phi/d(2c) = 1 - q^2/(nu+q)^2 >= 0`. So `Phi` is largest at the largest allowed value `2c = s q`. There `nu + q = 1 - s q`, and

    a <= (1+s) q - q^2/(1 - s q).                                                  (2)

Put `y = q/(1 - s q)`. The right side of (2) is `((1+s)y - y^2)/(1 + s y)`. Let `y* = (T-1)/s`, the positive root of `s y^2 + 2y = 1+s`. Then `R = y*^2 = (1+s-2y*)/s`, and

    R (1+sy) - (1+s) y + y^2 = (y - y*)^2 >= 0.

This proves `a <= R`. For the excess, `R - s/(1+s) = (X-2T)/s^2` and `X^2 - 4T^2 = s^2/(1+s)^2`. Finally `X > 2s` and `T > s`. QED

**Theorem 3.** A PPT probe with `F_Q > 16s/(1+s)` must satisfy

    s/(1+s)  <  p  <  s/(1+s) + 1/( (1+s)(1+s+s^2) ).

It must also have nonzero coherence between `{00,11}` and `{01,10}`, and `0 < nu < q/s`.

*Proof.* Since `a <= p`, we need `p > s/(1+s)`. Write `q = (1-t)/(1+s)` with `0 < t <= 1`, so `p = (s+t)/(1+s)`. The case `q = 0` (`t = 1`) has `a = 0`. Otherwise (2) applies, and `1 - s q = (1+st)/(1+s)`. The right side of (2) exceeds `s/(1+s)` exactly when

    (1+s)(1-t)(1+st) - (1-t)^2 - s(1+st) = t - t^2 (1+s+s^2) > 0,

that is, when `t < 1/(1+s+s^2)`. This is the window. The coherence statement is Theorem 1, and `nu > 0` is the first class after it.

For `nu < q/s`, suppose `nu >= q/s`. Then `1-a >= 1-Phi = q + nu^2/(nu+q)`. Lemma 1 gives `s(1-a) - a >= s q + s nu^2/(nu+q) - 2c - nu q/(nu+q) >= nu(s nu - q)/(nu+q) >= 0`. So `a <= s/(1+s)`, a contradiction. QED

## 5. Theorem 4: why the remaining step is delicate

The proof of Theorem 1 uses only `s = sqrt(min(dA,dB))`. It is natural to guess that `16s/(1+s)` bounds all PPT probes for all `dA, dB`. That guess is false.

**Theorem 4.** There are explicit rational PPT probes with

| (dA,dB) | bipartition | certified `F_Q` | `B_min(dA,dB)` |
|---|---|---|---|
| (1,2) | 2 x 4 | `> 16 * 0.5007 = 8.0112` | `8` |
| (2,3) | 4 x 6 | `> 16 * 0.5863 = 9.3808` | `16(2 - sqrt 2) = 9.37258...` |

*Proof.* `verify_all.py` stores integer matrices `rho` (up to trace) and real antisymmetric `K`. Exact elimination shows `rho > 0` and `rho^G > 0`. The witness `X = 4iK` in (0) gives the stated lower bounds. The comparison with `sqrt 2` is an exact rational inequality. QED

**Consequences.**

1. Dropping the inter-sector coherence *does* lose generality. The two probes above need it, by Theorem 1. A symmetrisation argument that removes it cannot be valid for all `dA, dB`.
2. A proof of the conjecture must use `dA = dB`, or both dimensions, in an essential way.
3. Theorem 4 does **not** refute Conjecture 1. The (2,3) probe embeds in `d = 3`, where `B_3 = 10.1436`.
4. Lemmas 1 and 2 alone cannot prove the conjecture. The numbers `q = 3/7, 2c = 3/7, nu = 1/7` satisfy both lemmas for `s = 1` and allow `a = 15/28 > 1/2`.

## 6. What remains open

The conjecture is now equivalent to excluding a violation inside the window of Theorem 3. The missing inequality must bound `2c + nu q/(nu+q)`, or replace it, using the blocks `rho_{00,01}, rho_{00,10}, rho_{11,01}, rho_{11,10}` and the condition `dA = dB`.

*Uncertified numerical evidence.* An alternating search (optimal `Y`, then a PPT semidefinite step) was run from random starts for `d = 2, 3, 4`. No run exceeded `B_d` beyond rounding error. Most runs at `d = 2, 3` reached `B_d`; some runs at `d = 3, 4` stopped lower. This is not a proof and no theorem uses it.

## 7. Comparison with the literature

- Pal, Toth, Bene and Vertesi, *Phys. Rev. Research* **3**, 023101 (2021), [arXiv:2002.12409](https://arxiv.org/abs/2002.12409), constructed the states attaining `B_d` and stated the conjecture. The construction and the attainment in Theorem 1 are theirs. In the parts of the arXiv HTML version that were consulted, no upper bound for PPT states beyond the general variance bound was found, and unequal ancillas were not discussed.
- Toth and Vertesi, *Phys. Rev. Lett.* **120**, 020506 (2018), [arXiv:1709.03995](https://arxiv.org/abs/1709.03995), found PPT states numerically, with values matching `B_d` at `d = 2,...,6`. They also list a 2 x 4 PPT state that beats the separable limit in a three-qubit setting (2.0033 against 2). So metrological usefulness of 2 x 4 PPT states was already known. The new content of Theorem 4 is the exact certificate for this `H` and the failure of the `min(dA,dB)` formula, including (2,3).
- The variational formula and the variance bound on Fisher information are standard.
- The literature check was limited to these papers. No priority claim is made for Lemmas 1 and 2.

## 8. Verification

Run `python3 verify_all.py` (Python 3.8 or later, standard library, single thread, under one second). It uses rational arithmetic in every test. It exits with code 0 only if all checks pass.

- **Certified by computation alone:** Theorem 4.
- **Proved above, with exact checks of identities and instances:** Lemmas 1 and 2, and Theorems 1, 2 and 3. Random instances support these proofs but do not replace them.
- **Negative controls:** a missing outer transpose in Lemma 1, an untwisted variant of `rho_*`, the Bell state, deleted inter-sector coherence, and a corrupted certificate.
