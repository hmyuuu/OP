# PC-11808 · Partial result: weighted projective 2-designs from 32, 32 and 62 orthonormal bases in d = 20, 21, 33

Huai-Ming Yu (Independent researcher, [hmyuuu](https://github.com/hmyuuu)) · Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), [QingyunQian](https://github.com/QingyunQian))

## 0. Problem and result

Problem ([PC-11808](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11808)). Let d be such that neither d nor
d+1 is a prime power. Find the least number m(d) of orthonormal bases $\{e_{aj}\}_{j}$ of $\mathbb C^d$ with
probabilities $p_a > 0$, $\sum_a p_a = 1$, such that, with $P_{aj} = e_{aj}e_{aj}^*$,

$$\sum_{a,j} \frac{p_a}{d}\, P_{aj}\otimes P_{aj} = \frac{2\,\Pi_{\rm sym}}{d(d+1)}. \tag{0}$$

**Theorem.** $m(20)\le 32$, $m(21)\le 32$, $m(33)\le 62$.

The best earlier upper bounds are 33, 38 and 68 (Section 5). The bound $m(d)\ge d+1$ (Roy–Scott 2007,
Theorem 3.3) is not improved. No exact minimum is determined.

## 1. Construction (Roy–Scott 2007, Theorem 4.2)

Let A and B be finite abelian groups, $|A| = d$, $|B| = n$, and $f: A\to B$ a map. Write $\hat A$, $\hat B$ for the
character groups. Take these n+1 bases of $\mathbb C^A$:

- basis 0: the standard basis $\{e_x\}$, probability $p_0 = 1/(d+1)$;
- basis $\beta$ for each $\beta\in\hat B$: vectors $v_{\beta,\alpha}(x) = \alpha(x)\,\beta(f(x))/\sqrt d$, $\alpha\in\hat A$,
  probability $p_\beta = d/((d+1)n)$.

Each basis $\beta$ is $D_\beta F_A$ with $D_\beta = \mathrm{diag}(\beta\circ f)$ and $F_A$ the normalized Fourier
matrix of A, so it is orthonormal. In (0) every vector gets weight $w = p_a/d$: $w_0 = 1/(d(d+1))$ for a standard
vector and $w_1 = 1/((d+1)n)$ for a twisted Fourier vector. The weights sum to $d w_0 + nd\, w_1 = 1$.

The map f is **differentially 1-uniform (d1u)** if for every $a\ne0$ the map $x\mapsto f(x+a)-f(x)$ is injective.

## 2. Exact criterion

**Lemma 2.1 (frame potential; Roy–Scott 2007, Theorem 2.3 with t = 2).** Let $u_k$ be unit vectors in
$\mathbb C^d$ with weights $w_k>0$, $\sum_k w_k = 1$. Put $\Phi = \sum_{k,l} w_k w_l |\langle u_k,u_l\rangle|^4$. Then
$\Phi \ge 2/(d(d+1))$, with equality if and only if $\sum_k w_k (u_ku_k^*)^{\otimes 2} = 2\Pi_{\rm sym}/(d(d+1))$.

*Proof.* Let $T = \sum_k w_k (u_ku_k^*)^{\otimes2}$ and $D = d(d+1)/2 = \mathrm{tr}\,\Pi_{\rm sym}$. Then
$\mathrm{tr}\,T^2 = \Phi$. Each $(u u^*)^{\otimes 2}$ is a rank-one projector inside the symmetric subspace, so
$\mathrm{tr}(T\Pi_{\rm sym}) = \sum_k w_k = 1$. Hence
$\|T - \Pi_{\rm sym}/D\|_F^2 = \Phi - 2/D + 1/D = \Phi - 2/(d(d+1)) \ge 0$, with equality if and only if
$T = \Pi_{\rm sym}/D$. ∎

**Lemma 2.2.** For the construction of Section 1, let
$E = \#\{(x_1,x_2,x_3,x_4)\in A^4 : x_1+x_2 = x_3+x_4,\ f(x_1)+f(x_2) = f(x_3)+f(x_4)\}$
(the additive energy of the graph of f). Then

$$\Phi = \frac{3d + E}{d^2(d+1)^2}.$$

*Proof.* There are three kinds of pairs.
(i) Standard–standard: $|\langle e_x,e_y\rangle|^4 = [x=y]$. Contribution $d\,w_0^2 = 1/(d(d+1)^2)$.
(ii) Standard–twisted, both orders: $|\langle e_x, v\rangle|^4 = 1/d^2$. Contribution
$2\cdot d\cdot nd\cdot w_0w_1/d^2 = 2/(d(d+1)^2)$.
(iii) Twisted–twisted: $\langle v_{\beta,\alpha}, v_{\beta',\alpha'}\rangle = S(\alpha'\bar\alpha, \beta'\bar\beta)/d$ with
$S(\gamma,\delta) = \sum_{x\in A}\gamma(x)\,\delta(f(x))$. For fixed $(\gamma,\delta)$ there are $dn$ quadruples
$(\alpha,\alpha',\beta,\beta')$. Expanding $|S|^4$ and using $\sum_{\gamma\in\hat A}\gamma(t) = d[t=0]$ and
$\sum_{\delta\in\hat B}\delta(s) = n[s=0]$ gives $\sum_{\gamma,\delta}|S(\gamma,\delta)|^4 = dn\,E$. Contribution
$w_1^2\cdot dn\cdot dnE/d^4 = E/(d^2(d+1)^2)$.
Adding (i)–(iii) gives the formula. ∎

**Lemma 2.3.** $E \ge 2d^2-d$, with equality if and only if f is d1u.

*Proof.* The quadruples with $(x_3,x_4) = (x_1,x_2)$ or $(x_2,x_1)$ always count. There are $2d^2-d$ of them.
Take any other quadruple and put $a = x_3 - x_1 = x_2 - x_4$. If $a = 0$ then $(x_3,x_4) = (x_1,x_2)$. If $x_4 = x_1$
then $(x_3,x_4) = (x_2,x_1)$. So $a\ne0$, $x_1\ne x_4$, and $f(x_1+a)-f(x_1) = f(x_4+a)-f(x_4)$: f is not d1u.
Conversely, if $f(u+a)-f(u) = f(x+a)-f(x)$ with $a\ne0$, $u\ne x$, then $(u,\,x+a,\,u+a,\,x)$ is a quadruple of
neither kind. ∎

**Theorem 2.4.** The n+1 bases of Section 1 satisfy (0) if and only if f is d1u.

*Proof.* By Lemma 2.2, $\Phi = 2/(d(d+1))$ if and only if $E = 2d(d+1) - 3d = 2d^2-d$. Apply Lemmas 2.1 and 2.3. ∎

This is Roy–Scott Theorem 4.2 for this weighting, with a different proof. The proof is exact: `verify_all.py`
(stage 2) counts E with integers and compares $\Phi$ with $2/(d(d+1))$ as fractions.

**Remark 2.5 (general twisted Fourier families).** Take the standard basis with probability $p_0$ and bases
$D_iF_A$ ($D_i = \mathrm{diag}(\phi_i)$, $|\phi_i| = 1$) with probabilities $p_i>0$. Comparing entries of (0) in the
standard basis shows: (0) holds if and only if $p_0 = 1/(d+1)$, $\sum_i p_i = d/(d+1)$, and for each $a\ne0$ the d
vectors $(\sqrt{p_i}\,\psi_i(x))_i$, $\psi_i(x) = \phi_i(x+a)\overline{\phi_i(x)}$, are pairwise orthogonal. The two weight
conditions are needed; orthogonality alone is not enough. With $\phi_\beta = \beta\circ f$ and equal weights this is
again the d1u condition. The unequal-weight experiments (`sparse_*.py`, `structured_*.py`) use this form.

## 3. The bases are pairwise different

So the design uses exactly n+1 different bases. A standard vector and a twisted vector have overlap
$1/\sqrt d < 1$. Suppose two twisted bases $\beta\ne\beta'$ define the same basis. Then
$|S(\gamma,\delta)| = d$ for some $\gamma$, with $\delta = \beta'\bar\beta \ne 1$. So $\delta(f(x)) = c\,\overline{\gamma(x)}$ for
all x, and $\delta(f(x+a)-f(x)) = \overline{\gamma(a)}$ does not depend on x. Fix $a\ne0$. The d values
$f(x+a)-f(x)$ are distinct (d1u) and lie in one coset of $\ker\delta$. So $|\ker\delta|\ge d$. But
$|\ker\delta| = 1$ when n is prime, and $|\ker\delta|\le n/2$ in general. All maps here have n prime
(31, 61, 79, 97) or $n < 2d$ (d = 14, n = 20). So all bases are different. `verify_all.py` (stage 3) also
checks this numerically: for the designs, the largest overlap between different twisted bases is at most 0.43.

## 4. The maps

Values $f(0), f(1),\dots$ for $A = \mathbb Z_d$; B is $\mathbb Z_q$ (= $(\mathbb F_q,+)$, q prime, except $q = 20$ for $d = 14$). Files in `submission/`.

| d | file | B | bases | f |
|---|---|---|---|---|
| 20 | `d20_F31_cyclotomic.json` | Z31 | 32 | f(2k) = 15^k, f(2k+1) = 11·15^k (mod 31) |
| 21 | `d21_Z31_even.json` | Z31 | 32 | f(-x) = f(x), from a SAT search |
| 33 | `d33_F61_cyclotomic.json` | Z61 | 62 | f(ε + 11j) = c_ε·47^j (mod 61) |
| 34 | `d34_F79_cyclotomic.json` | Z79 | 80 | f(ε + 17j) = c_ε(−1)^j — not an improvement |
| 38 | `d38_F97_cyclotomic.json` | Z97 | 98 | f(ε + 19j) = c_ε(−1)^j — not an improvement |
| 14 | `d14_Z20.json` | Z20 | 21 | SAT search (`d1u_sat.py`); matches Scott's count, not an improvement |

- d = 20: `1, 11, 15, 10, 8, 26, 27, 18, 2, 22, 30, 20, 16, 21, 23, 5, 4, 13, 29, 9` (15 has order 10 mod 31).
  Two more 32-basis maps for d = 20 are in `submission/`.
- d = 21: `0, 22, 12, 8, 25, 7, 30, 18, 23, 16, 19, 19, 16, 23, 18, 30, 7, 25, 8, 12, 22`.
- d = 33: c_0..c_10 = `1, 2, 24, 54, 50, 6, 34, 48, 21, 4, 45` (47 has order 3 mod 61).
- d = 34: c_0..c_16 = `1, 3, 9, 27, 2, 6, 18, 38, 8, 68, 33, 28, 31, 17, 45, 44, 10`.
- d = 38: c_0..c_18 = `1, 5, 25, 28, 43, 21, 8, 40, 7, 34, 70, 36, 65, 49, 51, 88, 71, 2, 44`.

**Cyclotomic maps (structure of the d = 20, 33, 34, 38 maps).** Let $h\ge2$, $e = d/h$, $h \mid q-1$,
$\zeta\in\mathbb F_q^*$ of order h, and $f(\varepsilon + je) = c_\varepsilon\zeta^j$ ($0\le\varepsilon<e$,
$c_\varepsilon\in\mathbb F_q^*$). Then $f(x+a)-f(x) = \lambda_{\varepsilon,a}\zeta^j$ with
$\lambda_{\varepsilon,a} = c_{\varepsilon'}\zeta^{j'} - c_\varepsilon$, where $\varepsilon + a = \varepsilon' + j'e$ (mod d).
Because $h\ge2$, a value $\lambda = 0$ would repeat 0 h times. So f is d1u if and only if, for each $a\ne0$, the e
numbers $\lambda_{\varepsilon,a}$ are nonzero and lie in distinct cosets of $\langle\zeta\rangle$ in $\mathbb F_q^*$.
The case h = d is Roy–Scott Prop. 4.4; h = d = q−1 is their Prop. 4.3. The cases $2\le h<d$ were not found in the
sources. The form $f(x+e) = \zeta f(x)$ alone does not make f d1u; the coset condition must be checked.

## 5. Comparison with earlier results

| d | lower bound | published record | Physics Commons #2999 (2p+1) | this work |
|---|---|---|---|---|
| 20 | 21 | 33 (Scott, in McConnell–Gross 2008, table (7)) | 47 | **32** |
| 21 | 22 | 38 (same) | 47 | **32** |
| 33 | 34 | 68 (Roy–Scott 2007, table after Prop. 4.4) | 75 | **62** |
| 34 | 35 | 104 (Roy–Scott) | **75** | 80 |
| 38 | 39 | 112 (McConnell–Gross Thm 6) | **83** | 98 |

#2999 (Q. Qian, accepted): standard basis plus 2p bases
$U_t(j,l) = \exp(2\pi i(jl/d + tj^2/p + tj/(2d)))/\sqrt d$, p the first odd prime $\ge d$ (giving 47, 47, 75, 75, 83
bases for d = 20, 21, 33, 34, 38). A separate variant with p = d−1 (when d−1 is an odd prime, giving 39 bases
for d = 20 and 75 for d = 38) is due to the first independent review and is checked numerically only (no proof;
the #2999 argument uses indices below p). `verify_all.py` checks all these counts and a negative control
(d = 33, p = 31). #3041 (accepted): for d = 14, 21 bases is the minimum inside two Fourier families. This work does
not improve d = 14, 34 or 38.

## 6. Searches for d1u maps (restricted negative results)

These statements are about d1u maps, i.e. about the construction of Section 1. **They give no lower bound on m(d).**

**Lemma 6.1 (elementary).** If d is even and $f: A\to B$ is d1u, then $|B|\ge d+1+t_2(B)$, where $t_2(B)$ is the
number of elements of order 2 in B.
*Proof.* Take $a\in A$ of order 2 and $g(x) = f(x+a)-f(x)$. Then $g(x+a) = -g(x)$. If $g(x) = 0$ or $2g(x) = 0$,
then $g(x+a) = g(x)$ with $x+a\ne x$: not injective. So g takes d distinct values outside $\{b: 2b=0\}$. ∎
For d = 20 this excludes every B of order ≤ 20, but not $\mathbb Z_{21}$ or $\mathbb Z_{22}$.

**Exact search for d = 20** (`d1u_exact.c`, complete depth-first search with forward checking; outputs in
`runs/exact/`). The abelian groups of order 20 are Z20 and Z2×Z10. The only abelian groups of order 21 and 22 are
Z21 and Z22. Symmetry breaking (`normalization=2`): shifting $x$ and $f$ sets $f(0) = 0$; for cyclic $B = \mathbb Z_n$ with $|A| > n - \varphi(n)$ (here $20 > 21 - 12 = 9$ and $20 > 22 - 10 = 12$), the 20 distinct values of $x \mapsto f(x+e_1) - f(x)$ include a unit $w \in \mathbb Z_n^\times$, so replacing $f(x)$ by $w^{-1}(f(x+t)-f(t))$ preserves d1u and sets $f(0)=0$, $f(e_1)=1$.

| A → B | result | nodes | time |
|---|---|---|---|
| Z2×Z10 → Z21 | no d1u map | 728,620,217 | 780 s |
| Z2×Z10 → Z22 | no d1u map | 2,046,222,355 | 1,926 s |
| Z20 → Z21 | no d1u map | 3,701,104,683 | 3,439 s |
| Z20 → Z22 | no d1u map | 6,508,374,462 | 5,937 s |

With Lemma 6.1 (which excludes every B of order ≤ 20), this complete computer search (single run) shows:
**for d = 20, every d1u map from an abelian group of order 20 needs |B| ≥ 23, so the construction of Section 1
gives at least 24 indexed bases.** This work uses |B| = 31 (32 bases). The orders 23–30 are not searched. This is
a statement about the construction only, not a lower bound on m(20).

The program reproduces Scott's result for d = 14: no d1u map from Z14 into any of the 11 abelian groups of
order 14–19 (`runs/exact14/`). A second independent review got the same node counts for all 11 groups.

**Cyclotomic family** ($A = \mathbb Z_d$, $h\ge2$; `runs/cyclo_complete.txt`). Complete searches with no solution:
d = 20: (q, h) = (23,2), (25,2), (25,4), (27,2), (29,2), (29,4); d = 21: (25,3), (29,7), (31,3). For d = 21 and
q = 23, 27, 32 no $h\ge2$ exists. So the least q+1 in this family is 32 for d = 20 and 38 for d = 21. The 32-basis
d = 21 map is outside this family.

**Symmetric SAT searches** (`sym_sweep.py`, B = Z_n, n ≤ 30). Three symmetry types: f(ux) = m f(x) (u ≠ 1),
f(x+v) = m f(x) (m ≠ 1), f(x+v) = f(x) + w. d = 20: 391 UNSAT, 5 unknown at 120 s (f(x+10) = −f(x) into Z21, Z23,
Z25, Z27, Z29); at 1200 s Z21 is UNSAT, Z25 and Z27 unknown, Z23 and Z29 not rerun. d = 21: 351 UNSAT, 11 unknown.

## 7. What is not claimed

- No new lower bound. $m(20)\ge22$ would mean that no complete set of 21 mutually unbiased bases exists in
  $\mathbb C^{20}$ (Roy–Scott Theorem 3.3).
- No improvement for d = 14, 34, 38.
- The searches of Section 6 say nothing about designs that are not of the form of Section 1.

## 8. How the checks map to the proof

| `verify_all.py` stage | what it checks | section |
|---|---|---|
| 1 exact | f is d1u | 1, 2.3 |
| 2 exact | E = 2d²−d and Φ = 2/(d(d+1)) as fractions | 2.1–2.4 |
| 3 float | Σ\|S\|⁴ = dnE, Parseval, bases different | 2.2, 3 |
| 4 float | Φ and orthonormality from all vectors | 1, 2.1 |
| comparison | #2999 counts and a failing control | 5 |

Sources: [sources.md](sources.md).
