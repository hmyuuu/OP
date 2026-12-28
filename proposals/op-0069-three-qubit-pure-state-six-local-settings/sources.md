# Sources and derivations

## 1. Sources and what was opened

| Source | Checked | Used for |
|---|---|---|
| Carmeli, Heinosaari, Schultz, Toigo, *Eur. Phys. J. D* **69**(7), 179 (2015), [10.1140/epjd/e2015-60230-5](https://doi.org/10.1140/epjd/e2015-60230-5) | Crossref: `journal-article`. Section 7 read as arXiv:1504.01590 | Four local settings fail for two qubits |
| Ma, Jackson, Zhou, Chen, Lu, Mazurek, Fisher, Peng, Kribs, Resch, Ji, Zeng, Laflamme, *Phys. Rev. A* **93**(3), 032140 (2016), [10.1103/PhysRevA.93.032140](https://doi.org/10.1103/PhysRevA.93.032140) | Crossref: `journal-article`. Theorem 2, Section V and Corollary 1 read as arXiv:1601.05379v1 | 19 local settings for three qubits, 7 for two |
| Wang, Shang, *Chin. Phys. B* **27**(10), 100306 (2018), [10.1088/1674-1056/27/10/100306](https://doi.org/10.1088/1674-1056/27/10/100306) | Crossref: `journal-article`. **Only the abstract was read** | Five product bases for two qubits |
| Li, Sun, Zeng, arXiv:2610.12320v1 (8 October 2026), preprint | Theorems 1 and 2 with proofs | Criterion for Pauli settings on three qubits |
| González Avella et al., arXiv:2510.16117v1 (2025), preprint | Section IV, Observation 1 | $2n+1$ local settings for almost all states |

**Limit.** The journal PDFs were not opened. The text was read in arXiv versions. A printed version can differ.

### Key passages

- [1], Section 7: "we will show that even four product bases are not enough." There, a product basis is built from one basis per qubit. This is a local setting as defined here. The two families of axes may contain repetitions.
- [2], Corollary 1 lists 7 and 19 settings, and Section V says: "It is possible for even better results to be obtained by including knowledge of settings in the first optimization."
- [2] proves a stronger property for its settings: the data also exclude mixed states. The question here concerns pure states only.
- [3], abstract: "16 projections onto the tensor products of Pauli eigenstates" are "arranged into five orthonormal bases". Two different local settings have no outcome vector in common, so five local settings have 20 different projections. Hence these five bases are not five local settings.
- [5], Section IV: the 7 bases for three qubits. Observation 1: the method fails when vanishing weights disconnect the graph, and these states "are a set of null measure".

## 2. Criterion

Let $\psi\ne\phi$ be pure states with equal data. Then $Q=|\psi\rangle\langle\psi|-|\phi\rangle\langle\phi|$ is nonzero, traceless and Hermitian, has rank 2, and has zero data. Conversely, let $Q$ be such a matrix. Its nonzero eigenvalues are $\lambda$ and $-\lambda$. So $Q/\lambda$ is the difference of two orthogonal pure states with equal data.

## 3. Lower bound 5 for three qubits

Take four local settings on three qubits. Keep the axes of qubits 1 and 2. By [1] there is an ambiguous matrix $q$ for these two qubits. Set $Q=q\otimes|0\rangle\langle0|$. It is traceless and Hermitian and has rank 2.

- If $J$ contains qubit 1 or 2, the expectation value of $Q$ is a number times an expectation value of $q$, which is zero.
- If $J=\{3\}$, it is a number times $\mathrm{Tr}\,q=0$.

So the four settings fail. The verifier shows one exact example.

## 4. Certificates for five and seven settings

**Method.** Let $K_1,\dots,K_m$ span the traceless Hermitian matrices with zero data, and let $A(y)=\sum_iy_iK_i$. If $A$ has rank at most 2, its nonzero eigenvalues are $\pm\lambda$, so $2A^3=\mathrm{Tr}(A^2)A$. Choose Hermitian matrices $L_i$ and set $L(y)=\sum_iy_iL_i$. Define

$$f(y)=\mathrm{Tr}\bigl[(2A^3-\mathrm{Tr}(A^2)A)\,L(y)\bigr].$$

Suppose that $f(y)=z^TPz$ with $P$ positive definite, where $z$ lists all products $y_iy_j$. If $A(y)$ has rank at most 2 then $f(y)=0$, so $z=0$ and $y=0$. Hence no ambiguous pair exists.

| Qubits | Settings | $m$ | Size of $P$ |
|---|---|---|---|
| 2 | $(z,z)$, $((1,-1,1),(1,1,1))$, $((1,1,1),(1,-1,0))$, $((0,1,-1),y)$, $(y,(1,-1,-1))$ | 4 | 10 |
| 3 | the seven settings of the proposal | 26 | 351 |

$P$ and $L$ were found by semidefinite programming (CVXPY with Clarabel, and SCS). For seven settings the program maximized $t$ in $f(y)\ge t|y|^4$ (as a sum of squares) with $\|L\|\le1$, for orthonormal $K_i$. It gave $t=0.0033$ with solver residuals below $2\times10^{-7}$. The matrices were then averaged over the cyclic symmetry and rounded.

**What the verifier proves exactly.**

1. The $K_i$ are linearly independent and have zero data. Their number is the full dimension (rank count).
2. $f$ is expanded with integer arithmetic. The rounded $P$ is corrected so that $f=z^TPz$ holds exactly.
3. $P$ is positive definite. Floating point only proposes an integer matrix $C$. The exact statement is that $P-CC^T/2^{60}$ is strictly diagonally dominant with positive diagonal.

A second function evaluates $f$ by direct matrix products at 20 integer points. All values are positive.

**File format for `--certificate`.** JSON with `qubits`, `settings` (integer axes), `kernel`, `L` and `P`. Numbers are integers or strings such as `"3/7"`.

- `kernel`: $m$ lists with the $4^n-1$ coefficients of $K_i$ in the Pauli words.
- `L`: $m$ lists with $4^n$ coefficients of $L_i$. The identity comes first.
- `P`: symmetric matrix over $z=(y_iy_j)$, $i\le j$, in lexicographic order.
- Pauli words are ordered as `itertools.product(range(4), repeat=n)`, with 0, 1, 2, 3 for $I,X,Y,Z$.

This test is sufficient, not necessary. A valid set could need a certificate of higher degree.

**File format for `--ambiguous`.** JSON with `qubits`, `settings` and `Q`. An entry of `Q` is a number or a pair `[re, im]`.

## 5. Pauli axes: the minimum is 13

By [4, Theorem 2], a set of Pauli measurements on three qubits identifies every pure state if and only if the omitted words contain no four distinct commuting words with product $\pm I$. There are 945 such four-sets. A setting measures every word that agrees with it on its support.

- **Necessity is checked independently.** For commuting $a,b,c,d$ with $abcd=sI$, the matrix $a+b+c+sd$ is traceless and has rank 2. The verifier tests this for all 945 sets.
- **Search.** A complete branching search shows that no 12 of the 27 Pauli settings meet all four-sets. Thirteen do: XXZ, XYX, XYY, XYZ, XZX, YXX, YXY, YXZ, YZX, YZY, ZXZ, ZZX, ZZY.

The bound "12 fail" therefore does not depend on [4]. The statement "13 suffice" does.

## 6. Pairs of GHZ type

Let $Q=\mathrm{Re}$-part of $e^{i\varphi}|u_1u_2u_3\rangle\langle u_1^\perp u_2^\perp u_3^\perp|$. All expectation values with fewer than three axes vanish. The value for the axes $(a_1,a_2,a_3)$ is proportional to $\mathrm{Re}\bigl[e^{i\varphi}\prod_ja_j\cdot w_j\bigr]$. Here $w_j=x_j+iy_j$, with $x_j,y_j$ orthonormal and orthogonal to the Bloch vector of $u_j$. This leaves 7 real parameters and one equation per setting.

For two qubits this family is enough. If the axes of each qubit span $\mathbb R^3$, a zero-data matrix is $\sum T_{ij}\sigma_i\otimes\sigma_j$. It has rank 2 exactly when $T$ has singular values $(s,s,0)$, which is the GHZ type (Bell type). For three qubits other pairs can exist, so tests of sufficiency must use all $Q$.

## 7. Numerical searches

| Test | Pairs tested | Sets | Result |
|---|---|---|---|
| 6 random settings | GHZ type | 956 | all ambiguous |
| 6 random settings | all | 434 | all ambiguous |
| 7 random settings | GHZ type | 693 | all ambiguous |
| 7 random settings | all | 474 | all ambiguous |
| 8 random settings | all | 40 | no ambiguous pair found; smallest residual $10^{-9}$ |
| 6 settings, directed, no symmetry | GHZ type | 5,823 | all ambiguous; at least 72% of starts converge |
| 6 settings, directed, 4 symmetry types | GHZ type | 35,013 | all ambiguous; at least 55% of starts converge |
| 5 settings, directed, cyclic symmetry | GHZ type | 6,718 | all ambiguous; at least 90% of starts converge |
| the seven settings, without one of them | all | 7 | all ambiguous |

A pair counts as ambiguous when the sum of squared data differences is below $10^{-16}$. In the directed searches the limit is $10^{-20}$. Typical values are $10^{-28}$ or less. The directed search changes the axes at random and keeps a change if fewer starts of a damped Newton iteration converge to a pair. The symmetry types are: a cyclic shift of the qubits, with or without a turn of the axes; the same turn on every qubit; and an exchange of two qubits.

For the seven settings of the proposal the smallest residual is $5.07\times10^{-5}$. The same value was found from three seeds with more than 1,500 starts each.

**Scope.** These are numerical observations. They prove nothing about six settings.

### Search code

This program tests all pairs. It needs NumPy and SciPy and was run as shown. It prints $5.07\times10^{-5}$ for the seven settings and values below $10^{-29}$ after any one of them is removed, and for five random sets of six.

```python
import itertools, numpy as np
from scipy.optimize import least_squares
P = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]

def bases(settings):                        # rows: conjugated outcome vectors of all settings
    out = []
    for s in settings:
        B = np.eye(1)
        for a in s:
            a = np.array(a) / np.linalg.norm(a)
            B = np.kron(B, np.linalg.eigh(sum(a[k] * P[k + 1] for k in range(3)))[1].conj().T)
        out.append(B)
    return np.vstack(out)

def residual(x, M):                         # Q = |u><v| + |v><u| with orthonormal u, v
    u, v, w, t = x.reshape(4, -1)
    u, v = u + 1j * v, w + 1j * t
    return np.concatenate([((M @ u).conj() * (M @ v)).real,
        [(u.conj() @ v).imag, np.vdot(u, u).real - 1, np.vdot(v, v).real - 1]])

def smallest(settings, starts=60, seed=0):
    rng, M = np.random.default_rng(seed), bases(settings)
    d, best = M.shape[1], 9
    for _ in range(starts):
        r = least_squares(residual, rng.normal(size=4 * d) / (2 * d) ** .5, args=(M,), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        best = min(best, 2 * r.cost)
        if best < 1e-24: break
    return best

if __name__ == "__main__":
    turn = lambda s: [(s[k][2], s[k][0], s[k][1]) for k in (2, 0, 1)]
    A, B, C = [(3,-1,3),(1,0,-3),(-2,-1,-2)], [(1,2,0),(-3,-2,3),(-1,-2,-3)], [(-2,1,2),(2,-2,1),(1,2,-2)]
    seven = [A, turn(A), turn(turn(A)), B, turn(B), turn(turn(B)), C]
    print("seven settings", smallest(seven))
    for i in range(7): print("without", i + 1, smallest(seven[:i] + seven[i + 1:], 400))
    rng = np.random.default_rng(1)
    print("random six", [smallest(rng.normal(size=(6, 3, 3)), 200) for _ in range(5)])
```
