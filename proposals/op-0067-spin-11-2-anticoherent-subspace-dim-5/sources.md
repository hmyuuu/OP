# Sources and derivations

## 1. Sources and what was opened

| Source | Checked | Used for |
|---|---|---|
| Serrano-Ensástiga, Chryssomalakos, Martin, *Phys. Rev. A* **111**(2), 022435 (2025), [10.1103/PhysRevA.111.022435](https://doi.org/10.1103/PhysRevA.111.022435) | Crossref: `journal-article`. Sections III, V, VI, Fig. 2 and Appendix D read as arXiv:2404.15548v3 | Bound (52), numerical values, link to optimal mixed probes, examples (D1), (D7), (D10) |
| Pereira, Paul-Paddock, *J. Math. Phys.* **58**(6), 062107 (2017), [10.1063/1.4986413](https://doi.org/10.1063/1.4986413) | Crossref: `journal-article`. Section 5 read as arXiv:1610.05841v2 | Corollary 2, the value ⌊s+1⌋ |
| Chryssomalakos, Flores-Delgado, Guzmán-González, Hanotel, *Phys. Rev. A* **113**(6), L060404 (2026), [10.1103/mrmh-yrmh](https://doi.org/10.1103/mrmh-yrmh) | Crossref: `journal-article`. Read in part as arXiv:2606.04681 | Protection from rotations. The statement that the scaling is not known |

**Limit of this check.** The journal PDFs were not opened. The text was read in arXiv versions.

### Key passages

- [1], Section V: "Our numerical results show that the Corollary 2 in Ref. [28], stating that the largest 1-AC subspace of spin j states has dimension ⌊j + 1⌋, is not tight." (Ref. [28] there is Pereira and Paul-Paddock.)
- [1], Section VI: Eq. (52) "gives a stricter bound" $k_{\max}\le\lfloor j\rfloor$ for order 1.
- [1], Fig. 2: at $2j=11$ the dot is at 4 and the bound is at 5 (read from the figure). The text gives the range $j\le17/2$. The figure has points up to $2j=19$.
- [1], Table I: an optimal mixed probe needs an anticoherent support. This holds for the fidelity criterion and for the Cramér–Rao criterion.
- [2], Corollary 2: "Let s ≥ 1. Then the largest 1-anticoherent subspaces of the spin s states have dimension ⌊s + 1⌋." This contradicts Section 2 below for every $s\ge1$. For $s=1$ it would give dimension 2.
- [3], Supplement: "it is not known in general how the maximal achievable q scales with s for an arbitrary k".

## 2. The bound $k\le j$

This is a short independent proof of the order-1 case of Eq. (52) in [1].

Let $D=2j+1$ and let $P$ be the projector on an anticoherent subspace of dimension $k$. Write $P=\sum_LP_L$, where $P_L$ is the tensor part of rank $L=0,\dots,2j$. Let $A_L=\mathrm{Tr}\,P_L^2\ge0$.

1. $A_0=k^2/D$ and $\sum_LA_L=\mathrm{Tr}P^2=k$. Also $A_1=0$, because $\mathrm{Tr}(PJ_a)=0$.
2. For each $L$: $\sum_aJ_aP_LJ_a=[j(j+1)-\tfrac12L(L+1)]P_L$.
3. $PJ_aP=0$ gives $0=\sum_a\mathrm{Tr}(PJ_aPJ_a)=\sum_L[j(j+1)-\tfrac12L(L+1)]A_L$. So $\sum_LL(L+1)A_L=2j(j+1)k$.
4. $L(L+1)\le2j(2j+1)$ gives $2j(j+1)k\le2j(2j+1)(k-k^2/D)$. This is $k\le j$. ∎

**Equality.** If $k=j$, then $A_L=0$ except for $L=0$ and $L=2j$.

**At $j=11/2$, $k=5$.** The slack in step 4 is $2jk(j-k)=27.5$, so other ranks are allowed. The bound gives no contradiction. A linear program with all recoupling identities and with the time-reversed projector is also feasible at $k=5$ and infeasible at $k=6$. This was a floating-point calculation. The verifier checks the exact form of the simple bound only.

## 3. Dimension $k=j$ is impossible for integer $4\le j\le10$

Let $N=2j$ and index the states $m=j-i$ by $i=0,\dots,N$. Assume $k=j$.

**Step 1.** By Section 2, $P=\frac jD\,1+S$, where $S$ is a Hermitian tensor of rank $2j$. $P^2=P$ gives

$$S^2=\beta S+\gamma,\qquad \beta=\frac1D,\quad \gamma=\frac{j(j+1)}{D^2}.$$

**Step 2.** The tensors of rank $2j$ are exactly the matrices

$$S_{il}=(-1)^l\sqrt{\tbinom Ni\tbinom Nl}\;t_{i-l}.$$

There are $2N+1$ free numbers $t_d$, which is the right dimension. The verifier checks the Casimir condition for each $d$ at $j=4,5,6$. For general $j$ this is the Wigner–Eckart theorem with the stretched Clebsch–Gordan coefficients. Hermiticity means $t_{-d}=(-1)^d\,\overline{t_d}$.

**Step 3.** Put $x_d=|t_d|^2\ge0$. The diagonal element $i$ of $S^2=\beta S+\gamma$, divided by $\binom Ni$, is

$$\sum_l\tbinom Nl\,x_{|i-l|}-(-1)^i\beta\,t_0=\gamma\Big/\tbinom Ni .$$

**Step 4.** We can rotate the subspace so that $t_N=0$. Reason: under a rotation with spinor parameters $(a,b)$, $t_N$ becomes a homogeneous polynomial of degree $2N$ in $(a,b)$. Such a polynomial has a zero on the sphere of spinors.

**Step 5.** The equations of Step 3 with $x_N=0$ and $x_d\ge0$ have no solution. The certificate is a list of integers $y_0,\dots,y_j$ with

- $\sum_iy_i\sum_{l:|i-l|=d}\binom Nl\ge0$ for $d=0,\dots,N-1$,
- $\sum_i(-1)^iy_i=0$,
- $\sum_iy_i/\binom Ni<0$.

Multiply equation $i$ by $y_i$ and add. The left side is $\ge0$ and the right side is $<0$. This is a contradiction. ∎

| $j$ | $y_0,\dots,y_j$ |
|---|---|
| 4 | −1, 8, 1, −5, 3 |
| 5 | −1, 10, 0, −6, 5, 0 |
| 6 | −1, 12, 0, −3, 7, −3, 0 |
| 7 to 10 | in `verify_proposal.py` |

At $j=2$ and $j=3$ no certificate can exist, because dimension $j$ is reached there. The linear program was also infeasible in floating point for $j=11$ and $12$.

## 4. Explicit subspaces

- **$j=11/2$, $k=4$.** The vectors are in `proposal.md`. Vectors 1 and 2 are exchanged by $m\to-m$, up to signs. So are vectors 3 and 4. The levels are $m=\frac{11}2,\frac52,-\frac72$ with weights 4, 1, 7 and $m=\frac92,\frac32,-\frac32$ with weights 8, 11, 35.
- **$j=5$, $k=4$.** $|0\rangle$, $|5\rangle+|{-5}\rangle$, $\sqrt2|3\rangle+\sqrt3|{-2}\rangle$, $\sqrt3|2\rangle-\sqrt2|{-3}\rangle$.
- **$j=4$, $k=3$.** $|4\rangle+|{-4}\rangle$, $|2\rangle+|{-2}\rangle$, $|0\rangle$.
- **$j=5/2$, $3$, $9/2$.** Eqs. (D1), (D7) and (D10) of [1]. The verifier checks (D7) and (D10).
- **$j=7/2$, $k=3$.** I have only numerical subspaces, with squared error near $10^{-32}$. Fig. 2 of [1] shows the same value. The upper bound 3 is proved.

## 5. Numerical search

Objective: the sum of squares of the independent real entries of $V^\dagger V-1$ and $V^\dagger J_aV/s$, with $s^2=j(j+1)/3$. Method: Levenberg–Marquardt with complex $V$.

| $j$ | $k$ | starts | zeros | smallest value |
|---|---|---|---|---|
| 11/2 | 5 | 5346 random | 0 | 0.0636 |
| 11/2 | 5 | 5008 cyclic | 0 | 0.0636 |
| 4 | 4 | 1562 random, 905 cyclic | 0 | 0.111 |
| 5 | 5 | 402 random | 0 | 0.174 |
| 13/2 | 6 | 369 random | 0 | 0.0909 |
| 7 | 6 | 250 random, 620 cyclic | 0 | 0.0394 |
| 9/2 | 4 | 22688 random | all | below 1e-30 |
| 5 | 4 | 24837 random | all | below 1e-30 |

- "Cyclic" means that each start vector uses levels $m$ in one residue class mod $n$, for random $n=2,\dots,2j$. The iteration keeps this symmetry. Every nontrivial finite rotation symmetry contains a cyclic one. So the starts sample all types of finite rotation symmetry, but they do not prove that no symmetric solution exists.
- The rows for $j=4$ and $j=5$ with $k=j$ are now proved cases. They show that the search behaves as expected.
- A second optimizer (SciPy `least_squares`, 21 starts) also found no zero for $j=11/2$, $k=5$. Its smallest value was 0.126. It counts each off-diagonal entry twice.
- All values found agree with $k_{\max}=\lfloor2j/3\rfloor+1$ for $2\le j\le17/2$. This is only an observation. For $j=11/2$ it gives 4.

Core of the search code:

```python
import numpy as np
def spin(D):
    j=(D-1)/2; m=j-np.arange(D); s=np.sqrt(j*(j+1)/3)
    Jp=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1).astype(complex)
    return [(Jp+Jp.conj().T)/2/s,(Jp-Jp.conj().T)/2j/s,np.diag(m).astype(complex)/s]
def solve(D,K,rng,it=400):
    L=[np.eye(D,dtype=complex)]+spin(D); iu=np.triu_indices(K,1); g=np.arange(K); I=np.eye(K)
    pack=lambda M:np.concatenate([M[...,g,g].real,M[...,iu[0],iu[1]].real,M[...,iu[0],iu[1]].imag],-1)
    res=lambda V:np.concatenate([pack(V.conj().T@A@V-(I if q==0 else 0)) for q,A in enumerate(L)])
    V=np.linalg.qr(rng.normal(size=(D,K))+1j*rng.normal(size=(D,K)))[0]
    E=np.eye(D*K).reshape(D*K,D,K); E=np.concatenate([E,1j*E]); Eh=E.conj().transpose(0,2,1)
    r=res(V); f=r@r; mu=1e-2
    for t in range(it):
        J=np.concatenate([pack((lambda X:X+X.conj().transpose(0,2,1))(Eh@(A@V))) for A in L],-1)
        G=J.T@J; old=f
        for _ in range(12):
            x=J@np.linalg.solve(G+mu*np.eye(len(r)),r)
            W=V-(x[:D*K]+1j*x[D*K:]).reshape(D,K); q=res(W)
            if q@q<f: V,r,f=W,q,q@q; mu=max(mu/5,1e-13); break
            mu*=4
        else: break
        if f<1e-26 or (t>80 and old-f<1e-8*f): break
    return f,V
```

## 6. What the verifier shows

- **Exact:** the subspaces in Section 4 except $j=5/2$ and $j=7/2$, the identity in step 2 of Section 2 for $2j\le12$, the bound for $2j\le40$, and the certificates in Section 3.
- **Written proof only:** Step 4 of Section 3 and the general form of Step 2.
- **Not decided:** the question at $j=11/2$.
