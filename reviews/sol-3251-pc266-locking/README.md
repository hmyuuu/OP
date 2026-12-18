# Review of Physics Commons [#3251](https://github.com/OpenRSI-Foundation/physics-commons/issues/3251) (PC-266)

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

**Submission:** "One classical bit can lock any fraction below half of both two-way distillation rates at once" by DelicateNorman (X. Zhang, Z. Cui).
**Pinned materials:** [`DelicateNorman/pc-266-fraction` at `a31d1f8`](https://github.com/DelicateNorman/pc-266-fraction/tree/a31d1f8bb2e81609634f383ea0537f3bc2365900).
**Line numbers** below refer to `submission/proof.md` at that commit.

## Verdict: **Confirmed correct**

I checked every step in §§2–6. I found no gap and no error. Each constant holds. The cited sources say what the submission says they say. The notes at the end are editorial only. None of them changes the result.

## 1. Reproduction (`OMP_NUM_THREADS=1`)

| File | SHA-256 | Status |
|---|---|---|
| `submission/proof.md` | `ac698275…b01b1ae5` | pinned |
| `submission/check.py` | `4f1df644…a5c16` | pinned |
| `check_output.txt` | `e0abb5a9…b15df5` | reproduced byte for byte (saved as [pinned_check_output.txt](pinned_check_output.txt)) |

The pinned `check.py` checks identities only; it does not compute LOCC rates. The authors state this in their README.

## 2. Step-by-step check of the proof

**§2 reduction (lines 23–65). Correct.**
- Monotonicity of $F_R(a,c)=W_{a,c}R(\xi_{a,c})$ under interval inclusion (line 45). Alice announces which copies have a depth in the subinterval. The kept copies are i.i.d. $\xi_{a',c'}$, so $R(\xi_{a,c})\ge (W_{a',c'}/W_{a,c})R(\xi_{a',c'})$. Security against a purification gives security against any extension, including the announcement. This is valid for both $D$ and $K$.
- Endpoint: $F_R(t)=b^{-t}k=k/M$ (line 48). The proof only needs the lower bound $R(\xi_{t,t})\ge k$.
- Eq. (3), line 51. $W_{0,t}\le2$. Also $w_j/(M/b^j+1)=1/(M+b^j)\le1/M$ for each of the $t+1$ depths. From $k\ge4M(\log M+1)$ we get $k\ge16$, so $\log(d+1)\le5k/4$. Then $\tfrac43[\tfrac{k}{2M}+\tfrac{5(t+1)k}{2M}]\le4(t+1)k/M$ holds for every $t\ge0$.
- Erasure step (line 55). Erase the last prefix digit of $\xi_{i+1,t}$, then shift the depth $j\mapsto j-1$. The result is exactly $\xi_{i,t-1}$. This needs weights with a constant ratio $w_{j+1}/w_j$, as the text says ("because the weights are geometric"). The base $b^{-j}$ gives $W_{i,t-1}=bW_{i+1,t}$. That is where the factor $1/b$ comes from (line 60). The erased digit is uniform and independent of the depth and the shorter prefix.
- Common step (line 63). Each quotient is at least 1. The product over both rates and all $t$ steps is at most $[4(t+1)]^2$. So at one step the product of the two quotients is at most $[4(t+1)]^{2/t}$, and so is each quotient. The two rates share the same index $i$. This is the point that separate telescoping would miss. The "$1+\delta$" count is also correct.
- Numbers (line 18). $260\cdot5^{32}<6^{32}$ is equivalent to $260^{1/32}<1.2$. This gives a residual of less than 0.6 for $b=2$ and less than 0.3 for $b=4$, i.e. losses above 40% and 70%.
- $b=4$ (line 65). The four Bell states sit on two qubits, both at Alice. Alice can tell them apart locally. When one qubit is traced out, the other is $I/2$. So the claim correctly says "one qubit", not "one classical bit".

**§3 shield (lines 67–106). Correct.**
- $S=U_{L_0}$ and $T=U_{L_1}$ are LYQ End Matter B, Eqs. (B1)–(B2). Eq. (4) is LYQ Eq. (22) and (B3).
- Every $A_i(\cdot)$ is a representation of $G$, because $S^2=T^2=I$. All the $A_i$ commute.
- The registers $Z$ give $\operatorname{Tr}\prod_{i\in J}P_{i,h_i}=D_s/q^r$. So $\sigma_i$, $\rho_J$ and $\tau_J$ in Eq. (5) all have trace 1.

**§4 cancellation (lines 108–148). Correct.**
- Eq. (6). Fourier expansion gives $\sigma_i^\Gamma=\omega+N^{-1}\sum_{u\ne0}W_u\otimes C_{ue_i}$. It also gives $\tau_J^\Gamma=N^{-1}\sum_{\mathrm{supp}\subseteq J}W_{\sum u}\otimes C_{\mathbf u}$. The singleton terms and the constant terms cancel as stated.
- $\operatorname{Tr}F=\sum2^{-w(\mathbf u)}$ and $N\|F^\Gamma\|_\infty\le q^M$ follow from Eq. (4).
- Eq. (7). For support size $s\ge2$, the exact block factor is $1-(1-2^{1-s})/8\le15/16$. One $F$ covers every $J$, because the sum in $F$ runs over all words, not only those supported in $J$.
- Eq. (8). This uses $|W\otimes C|=I\otimes|C|$, $\pm B_h^\Gamma\preceq I_q/d$ and $P_{i,h}^\Gamma\succeq0$.

**§5 collective test (lines 151–200). Correct.**
- Eq. (9). $\det(L_r-(r-1)I\pm dA)$ equals $1+d(r+1)$ or $1+d(3r-1)$. With $V\preceq I$ and the tensorization step on line 170, this proves (9).
- Truncation. Chebyshev with non-identical Bernoulli$(1/(r_i+1))$ variables gives $1-a_n\le n^{-1/3}/4$.
- $\|Z-\xi\|_1\le2(1-a_n)$. Also $\langle w|\otimes_iL_{r_i}|w\rangle\le\prod r_i\,(d+1)^{2\ell}$.
- Geometric mean with exponents $(1/4,3/4)$. From $4\cdot15^{22}<16^{22}$ we get $q^M(15/16)^{m/4}<d^{-2}$ for $m=88(M+1)k$. So Eq. (10) holds.

**§6 key rate (lines 203–222). Correct.**
- The null input is the same flag law tensored with $\omega^{\otimes n}$. It is a product across A:B, so the conditional independence in LYQ Eq. (2) and Lemma 1 still applies.
- The flags are at Alice. So the diagonal flag blocks of $\hat Q$ keep $0\preceq Q,Q^\Gamma\preceq I$.
- The three events (Markov on $z$; actual acceptance; empirical means within $n^{-1/4}$) together have probability at least $1/2-o(1)$. So a suitable flag sequence exists.
- Taking logs of (10) gives (2). The bound covers joint processing of different $J$. The proof never assumes additivity across states.

## 3. Literature claims (checked against primary sources)

- **LYQ, [arXiv:2612.26590v1](https://arxiv.org/abs/2612.26590v1)** (16 Dec 2026).
  - Theorem 1 says "a single classical bit per copy can lock any fixed fraction below one third of both distillation rates", with $U_{k,\theta}/k\to2/(3(1-\theta))$.
  - The page 5 Discussion leaves the optimal fraction open and notes that always measuring the row recovers half the yield in LYQ's own example.
  - Lemma 1, Eqs. (9)–(23), End Matter A (A1)–(A6) and End Matter B (B1)–(B7) match.
- **#2360** proof at commit `5e6c026`. Its §4 contains $W_z=P\otimes P^{\mathsf T}$, matching line 115.
- **#133, #923, #2634.** All exist, are closed, and have the scopes stated.
- No other PC-266 issue claims a fraction above 1/3. So "improvement of the published record" (1/3 → 1/2 for one classical bit) is accurate.

## 4. Independent checks: [verify_review.py](verify_review.py) (ends with `PASS`)

Written from the proof text without reusing `check.py` (requires NumPy):
0. When `DelicateNorman/pc-266-fraction` (`a31d1f8`) is cloned into `ext/pc-266-fraction`, verifies pinned hashes and replays `check.py` byte for byte; otherwise skips step 0 and runs all independent checks 1–7.
1. Checks Eq. (4) by SVD for all $(a,c)$ and builds the LOCC product eigenbases of $S$ and $T$ from the stated readouts.
2. Computes the block factor exactly ($k=1$, $s=1,2,3$).
3. Explicit small instance ($k=1$, $M=2$, $m=1$, $N=4096$, six random assignments): checks Eq. (5) traces, Eq. (6) entry by entry, $\operatorname{Tr}F$ and $\|F^\Gamma\|$, $P^\Gamma\succeq0$, and (8a), (8b), (9) eigenvalues. **Mutation:** removing $F$ fails (8a) for every assignment.
4. Checks the $2\times2$ step of (9) with $V$ for $r\le40$ and $d\le2^{10}$. **Mutation:** replacing $(d+1)^2$ by $d^2$ fails.
5. Checks prefix-mixture erasure with exact rationals for $b=2,3,4$. **Mutation:** non-geometric weights $1/(j+1)$ fail.
6. Checks the constants in (1), (3) and (10).
7. Tests the common-step lemma on 2000 random profile pairs.

Run: `OMP_NUM_THREADS=1 python3 -I -B verify_review.py` (~6 s; verbatim output saved in [verification_output.txt](verification_output.txt)).

## 5. Editorial notes (do not affect the verdict)

- Some symbols are reused: $J$ (index subset and $L_0+L_1$), $W$ (weight sum, Bell character $W_v$, and $\mathcal W_J$), and $T$ (observable and transcript).
- The retention argument on line 45 and the countable-history argument on line 209 are standard sketches; a sentence on the quota and abort error would complete line 45.
- Line 55 says "because the weights are geometric"; it could note that the base $b$ is needed only for the factor $1/b$ on line 60, not for the relabeling.
- As the authors state, the proof shows existence among $t$ candidates at astronomically large dimensions ($M=2^{64}$ or $4^{64}$ at $t=64$). Optimality and the residual rates of LYQ's row/column states remain open.
