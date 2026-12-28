# Sources and derivations

## 1. Sources and what was opened

| Source | Checked | Used for |
|---|---|---|
| Gross, Audenaert, Eisert, *J. Math. Phys.* **48**(5), 052104 (2007), [10.1063/1.2716992](https://doi.org/10.1063/1.2716992) | Crossref: `journal-article`. The DOI resolves to pubs.aip.org. Sections II.C, III, IV.C and Table I read as arXiv:quant-ph/0611002 | Conjecture 4, bound 65, 72-gate group, criterion for a 2-design |
| Roy, Scott, *Des. Codes Cryptogr.* **53**(1), 13–31 (2009), [10.1007/s10623-009-9290-2](https://doi.org/10.1007/s10623-009-9290-2) | Crossref: `journal-article`. Read in part as arXiv:0809.3813v1 | Theorem 8, Corollaries 19 and 20, Table 2, qubit minimum 12 |
| Scott, *J. Phys. A* **41**(5), 055308 (2008), [10.1088/1751-8113/41/5/055308](https://doi.org/10.1088/1751-8113/41/5/055308) | Crossref: `journal-article`. Sections 5 and 7 read as arXiv:0711.1017 | Use in process tomography, equiangular condition at 65, remark on weighted designs |
| Maggi, Lupo, Pascazio, *Phys. Scr.* **101**(30), 305201 (2026), [10.1088/1402-4896/ae59bf](https://doi.org/10.1088/1402-4896/ae59bf) | Crossref: `journal-article`. Read in part as arXiv:2509.17127v2 | It states the conjecture as a proved bound |

**Limit of this check.** The journal PDFs were not opened. The text was read in arXiv versions. A printed version can differ. This matters for [2], because [4] cites the printed version for the bound $d^4-d^2$.

Chau, *IEEE Trans. Inf. Theory* **51**, 1451 (2005) first gave the subgroup of order 8 used in the 72-gate design. I did not open this paper. It is cited as reported in [1] and [2].

### Key passages

- [1], Conjecture 4: "The Clifford bound $d^4-d^2$ is a lower bound for the cardinality of any unitary 2-design." Next sentence: "While we were not able to prove this conjecture, an estimate which equals the Clifford bound in leading order is established below."
- [1], Theorem 5: a unitary 2-design has at least $d^4-2d^2+2$ elements.
- [1], Table I, row $d=3$: $K=72$.
- [2], Table 2, row $d=3$, $t=2$: lower bound 65, smallest known group design 72.
- [2], Section 7: the 12-point $U(2)$ design "is minimal for unweighted designs; but there exists a weighted 11-point U(2) 2-design".
- [2], Corollary 20: the bound of Theorem 8 also holds for weighted designs.
- [3], Section 5: "Although no unweighted unitary 2-designs of smaller size were found by Gross et al., weighted unitary 2-designs can surpass this record." This refers to $d=2$. Section 7: "further reductions should be expected in higher dimensions".
- [4], introduction: the Clifford bound "followed as a special case" of the bound by Roy and Scott.

**Why the statement in [4] does not settle the question.** Theorem 8 of [2] gives $d^4-2d^2+2$ for $t=2$. That is 10 for qubits and 65 for qutrits. Corollary 20 extends it to weighted designs. A weighted qubit design with 11 gates exists, so this method cannot give 12. Two later papers quote the bound as $D(d,1,1)$ or $d^4-2d^2+2$: arXiv:2503.17091 and arXiv:2603.02659, Lemma 2.

## 2. The lower bound 65

Let $s_{jk}=|\mathrm{tr}(U_j^\dagger U_k)|^2$. For a 2-design the averages of $s$ and $s^2$ over all pairs are the Haar values 1 and 2. So the average of $(8s-7)^2$ is $128-112+49=65$. The pairs $j=k$ have $s=9$ and give $65^2$ each. All other terms are $\ge0$. Hence $65^2/N\le65$, which is $N\ge65$.

**Equality.** At $N=65$ every pair $j\ne k$ has $s=7/8$. I also computed a linear program with all characters of $PU(3)$ up to a cutoff. On a grid it gave 65.01 for four cutoffs. The grid does not contain the point that matters, so this is consistent with 65 and gives no improvement.

## 3. Symmetry theorem

**Theorem.** Let $X$ be a qutrit 2-design with $N$ gates. Let $V$ be a gate of order $n$ up to phase with $VX=X$ up to phases. Then

- $N\ge66$ for $n=2$,
- $N\ge72$ for $n=3$,
- $N\ge68$ for $n=4$,
- $N\ge17n\ge85$ for $n\ge5$.

The same holds for $XV=X$, because the inverse gates also form a 2-design.

**Proof.**

1. Let $R(U)$ be the real $8\times8$ matrix of $U$ on traceless Hermitian matrices. Take the 65 functions $1$ and $R_{ab}(U)$. Under the Haar measure they are orthogonal. All products of two of them are second-moment functions. So they are orthogonal on $X$ too, with nonzero norm. Hence they are linearly independent on $X$.
2. $V$ acts on functions by $f(U)\mapsto f(VU)$. No gate is fixed by a left multiplication that is not trivial. So $X$ consists of $m=N/n$ orbits of size $n$. The functions on $X$ contain each character of $\mathbb Z_n$ exactly $m$ times.
3. $R(VU)=R(V)R(U)$. So the 65 functions contain the character $\chi$ exactly $8a_\chi$ times, plus one for the trivial character. Here $a_\chi$ is the multiplicity of $\chi$ in $R(V)$. This gives $m\ge8a_0+1$ and $m\ge8a_\chi$ for $\chi\ne0$.
4. Let $V=\mathrm{diag}(\zeta^p,\zeta^q,\zeta^r)$. The characters in $R(V)$ are $0,0$ and the six differences of $p,q,r$. So $a_0\ge2$ and $N\ge17n$ for every $n$. This gives 68 for $n=4$ and at least 85 for $n\ge5$.
5. For $n=2$, two exponents agree. Then $a_0=4$ and $N\ge2\cdot33=66$.
6. For $n=3$, either two exponents agree, so $a_0=4$ and $N\ge99$. Or all differ, so $a_\chi=3$ for both nontrivial characters and $N\ge3\cdot24=72$. ∎

**Consequences for $N\le71$.**

- $n$ divides $N$. So $n=2$ is possible only for 66, 68, 70 and $n=4$ only for 68.
- A group of order $N$ is invariant under all its own left multiplications. Each number from 65 to 71 has a prime factor $p\ge3$. So such a group has an element of order $p$ (Cauchy). This contradicts the theorem. So no group works.
- A union of left cosets of a group $H$ has all $V\in H$ as symmetries (right multiplications). So $H$ can only have elements of order 1, 2 or 4. Then the order of $H$ is a power of 2 that divides $N$. This is 1, 2 or 4.
- For $N=68$ and $n=4$ the exponents must all differ, because $a_0=4$ would give $N\ge132$. Up to a phase and a change of basis, $V$ is then the Fourier gate $F$ of Section 4. So the search with $\langle F\rangle$ in Section 5 covers this case in full generality.

The verifier computes the bound for all orders 2 to 71 and all exponents. As a separate test I computed the rank of the 65 functions on random invariant sets. It first reaches 65 at $N=66,72,68,85$ for the orders 2, 3, 4, 5. This matches the formula. The theorem uses only linear independence. So it also holds with unequal probabilities.

The theorem says nothing about two-sided symmetries $U\mapsto VUW^\dagger$ with both factors nontrivial.

## 4. The known design

$X$ shifts the basis states, $Z=\mathrm{diag}(1,\omega,\omega^2)$, $F_{jk}=\omega^{jk}/\sqrt3$ and $S=\mathrm{diag}(1,1,\omega)$, with $\omega=e^{2\pi i/3}$. The 72 gates are generated by $X$, $Z$, $F$ and $SFS^{-1}$. The last two generate a group of order 8 modulo $X$ and $Z$. For one fixed gate, 8 overlaps $|\mathrm{tr}|^2$ are 0, 63 are 1, and one is 9. So the mean of $|\mathrm{tr}|^4$ is $(63+81)/72=2$.

## 5. Numerical search

**Method.** I minimized the excess $\frac1{N^2}\sum|\mathrm{tr}|^4-2$ with a damped Gauss–Newton method over $U(3)$. The symmetry was imposed exactly. A run counts as a design if the excess is below $10^{-18}$.

**Left symmetry, all orbits free.**

| Group | $N$ | Starts | Designs | Smallest excess |
|---|---|---|---|---|
| order 9, $\langle X,Z\rangle$ | 72 | 565 | 388 | 0 |
| order 6, permutations | 72 | 1259 | 1172 | 0 |
| order 6, permutations | 66 | 1210 | 0 | 0.0826 |
| order 4, $\langle F\rangle$ | 72 | 291 | 12 | 0 |
| order 4, $\langle F\rangle$ | 68 | 457 | 0 | 0.0519 |
| order 4, diagonal signs | 72 | 97 | 0 | 0.1250 |
| order 4, diagonal signs | 68 | 103 | 0 | 0.1608 |
| order 3, $\langle X\rangle$ | 72 | 297 | 24 | 0 |
| order 3, $\langle X\rangle$ | 69 | 299 | 0 | 0.0397 |
| order 3, $\langle X\rangle$ | 66 | 108 | 0 | 0.0826 |
| order 2 | 72 | 121 | 0 | 0.0312 |
| order 2 | 70 | 73 | 0 | 0.0473 |
| order 2 | 66 | 22 | 0 | 0.0999 |

The rows with order 3 or 6 below 72 are excluded by the theorem. They show that the search behaves as expected. In each group with zeros at $N=72$, I checked the last design found. It has the overlaps of the known group. I did not test whether all designs found are equivalent.

**Two-sided symmetry.** Random subgroups of pairs $(V,W)$ from finite groups (Clifford group, order 168, icosahedral, dihedral), with orbits of any size:

| $N$ | 65 | 66 | 67 | 68 | 69 | 70 | 71 | 72 |
|---|---|---|---|---|---|---|---|---|
| Starts | 96 | 311 | 212 | 218 | 207 | 291 | 173 | 1376 |
| Designs | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 31 |

The success rate at 72 is only about 2%, and it depends on the group. So the zeros in this table are weak evidence.

**No symmetry.** 132 starts at $N=72$ found no design. The smallest excess was 0.064. A search without symmetry is therefore not evidence for any size.

**Unequal probabilities.** I ran 291 starts at 66 to 71 gates with free orbit weights. They found no design. At 78, 84 and 90 gates it found designs. In the printed examples the weights of some orbits add up to 1/72 in pairs, or are close to zero. This suggests that these solutions are the 72-gate design with repeated gates. I did not prove this.

A short program, independent of the one used for the tables. Arguments: symmetry order (1 to 4), $N$, number of starts.

```python
import sys, numpy as np
from scipy.optimize import minimize
n, N, starts = map(int, sys.argv[1:])          # symmetry order 1, 2, 3 or 4; size; starts
rng = np.random.default_rng(0); m = N // n
a = {1: [0,0,0], 2: [0,0,1], 3: [0,1,2], 4: [0,1,2]}[n]
H = [np.diag(np.exp(2j*np.pi*k*np.array(a)/n)) for k in range(n)]
def f(x):
    Z = (x[:9*m] + 1j*x[9*m:]).reshape(m,3,3); W,s,V = np.linalg.svd(Z); U = W@V
    val, G = 0, 0
    for h in H:
        t = np.einsum('iab,jab->ij', U.conj(), h@U); p = abs(t)**2
        val += (p*p).sum()/(m*m*n)
        G = G + 8*np.einsum('ij,iab->jab', p*t, h.conj().T@U)/(m*m*n)
    K = np.einsum('iba,ibc,idc->iad', W.conj(), G, V.conj())
    K = (K - K.conj().transpose(0,2,1))/(s[:,:,None]+s[:,None,:])
    g = W@K@V
    return val-2, np.concatenate([g.real.ravel(), g.imag.ravel()])
r = [minimize(f, rng.normal(size=18*m), jac=True, method='L-BFGS-B',
     options=dict(maxiter=4000, maxfun=5000, ftol=1e-15, gtol=1e-9)).fun for _ in range(starts)]
print(n, N, 'zeros:', sum(v < 1e-9 for v in r), 'of', starts, ' smallest excess:', min(r))
```

Output of a test run: `4 72 60` found 8 designs, `3 72 40` found 1, `4 68 60` found none (smallest excess 0.0597). Each run took a few seconds.

## 6. What the verifier shows

- **Exact:** the 72-gate design by overlaps and by all fourth-order moments, the bound 65, the symmetry bounds for diagonal $V$ of order 2 to 71, and the qubit example with 12 gates.
- **Written proof only:** steps 1 to 3 of Section 3. Every $V$ is diagonal in some basis, so the diagonal case is enough.
- **Not checked by the verifier:** the numerical searches and the claims quoted from papers.
- **Not decided:** $N=65,\dots,71$.
