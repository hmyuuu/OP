# Sources and derivations

## 1. Sources and what was opened

| Source | Checked | Used for |
|---|---|---|
| Scott, *J. Phys. A: Math. Theor.* **41**(5), 055308 (2008), [10.1088/1751-8113/41/5/055308](https://doi.org/10.1088/1751-8113/41/5/055308) | Crossref: `journal-article`, IOP. The DOI resolves to IOPscience. Section 5.1 and Table I read as arXiv:0711.1017. | The open gap 21 to 24. The weighted bounds. The solved case of 2-designs |
| Elzenaar, Waldron, *J. Combin. Des.* **33**(6), 222–234 (2025), [10.1002/jcd.21979](https://doi.org/10.1002/jcd.21979) | Crossref: `journal-article`, Wiley. Sections 3, 6.4 and 7 read as arXiv:2405.19353v1. | Numerical sizes 23 (weighted) and 24 (equal norms) |
| Hughes, Waldron, *Linear Algebra Appl.* **608**, 84–106 (2021), [10.1016/j.laa.2020.08.010](https://doi.org/10.1016/j.laa.2020.08.010) | Crossref record. Table 1 read in the authors' preprint. | Earlier entry for this case: "23" and ">23" |
| Hardin, Sloane, *J. Combin. Theory A* **68**, 481–485 (1994), [10.1016/0097-3165(94)90118-X](https://doi.org/10.1016/0097-3165(94)90118-X) | Crossref record. Only the abstract of DIMACS report 93-54 was seen, in a search result. | First weighted 23-point design |
| Roy, Scott, *Des. Codes Cryptogr.* **53**(1), 13–31 (2009), [10.1007/s10623-009-9290-2](https://doi.org/10.1007/s10623-009-9290-2) | Crossref record. Sections 3 and 7, Table 2 read as arXiv:0809.3813. | Bound 20 and size 24 for qubit 3-designs. 12 is minimal for 2-designs |
| Zhu, *Phys. Rev. A* **96**(6), 062336 (2017), [10.1103/PhysRevA.96.062336](https://doi.org/10.1103/PhysRevA.96.062336) | Crossref record. Read in part as arXiv:1510.02619v2. | Clifford group as a "minimal 3-design" |
| Cohn, Conway, Elkies, Kumar, *Exp. Math.* **16**, 313–320 (2007), [10.1080/10586458.2007.10129008](https://doi.org/10.1080/10586458.2007.10129008) | Crossref record. Section 4 read as arXiv:math/0607447. | Five-parameter family of 48-point 7-designs on $S^3$ |
| Boyvalenkov, arXiv:2004.00659 (2020) | Theorems 4.1 and 5.2 read. | Bound 20, and why 20 is not reached |
| Cheng, Yu, arXiv:2612.03094 (December 2026, preprint) | Read in part, through a reading agent. | Closest recent result. It proves that 5-designs on $S^3$ need 24 points. It does not treat 7-designs |

**Limit of this check.** The journal PDFs were not opened. The text was read in arXiv or author versions. The preprint version of a paper can differ from the printed one.

### Key passages

- Scott, Table I, row $t=3$: Delsarte 20, lower bound 21, upper bound "23 (24)". The caption says that values in parentheses are for unweighted designs. Footnote f: the projective Clifford group is an unweighted PU(2) 3-design.
- Scott, Section 5.1: PU(2) $t$-designs are the same as antipodal $(2t+1)$-designs on $S^3$ with twice as many points.
- Elzenaar and Waldron, Table 1, row $t=3$, $d=4$: $n_w=23$, $n_e=24$, with the caption "as calculated numerically". Example 6.1: the 24-point designs form "an infinite family".

## 2. Equivalence used in the statement

For $U=r_0I+i(r_1X+r_2Y+r_3Z)$, the matrix elements of $U^{\otimes3}\otimes\bar U^{\otimes3}$ span the homogeneous polynomials of degree 6 in $r$. So a 3-design is a set whose averages of all degree-6 monomials agree with $S^3$.

Let $M_e$ be the average of $r^e$ over the set and $m_e$ the average over $S^3$. By the multinomial theorem

$$\sum_{|e|=6}\binom6e(M_e-m_e)^2=\frac1{N^2}\sum_{j,k}(r_j\cdot r_k)^6-\frac5{64}\ \ge0 .$$

The value $5/64$ is the average of $x_0^6$ over $S^3$: $\frac{1\cdot3\cdot5}{4\cdot6\cdot8}$. Since $|\mathrm{tr}(U_j^\dagger U_k)|=2|r_j\cdot r_k|$, this is the known criterion that the average of $|\mathrm{tr}|^6$ equals 5.

## 3. Exact proof of the lower bound 21

Put $s=(r_j\cdot r_k)^2$ and

$$f(s)=\Big(s-\tfrac1{120}\Big)^2\Big(s-\tfrac5{13}\Big)^2\Big(\tfrac{571}{390}-s\Big).$$

1. $f\ge0$ on $[0,1]$.
2. Expand $f=\sum_{k=0}^5 f_{2k}Z_{2k}$, where $Z_{2k}(x)=U_{2k}(x)/(2k+1)$, $U_n$ is the Chebyshev polynomial of the second kind, and $s=x^2$. Then $f_0>0$, $f_8=0$, $f_{10}<0$.
3. For weights $w_j$ with sum 1, $\sum w_jw_kZ_{2k'}(r_j\cdot r_k)\ge0$ for every order. For a 3-design it is 0 for the orders 2, 4 and 6.
4. So $f(1)\sum w_j^2\le\sum w_jw_kf\le f_0$. With $\sum w_j^2\ge1/N$ this gives

$$N\ \ge\ \frac{f(1)}{f_0}=\frac{5249312768}{255460381}=20.548\ldots$$

Higher degrees (up to 80 on a grid) did not improve this value numerically.

## 4. An exact weighted design with 23 gates

This shows that the condition of equal probabilities matters. I derived this form from numerical solutions. It may be equivalent to the published one of Hardin and Sloane. I did not compare them.

Use $z_1=r_0+ir_1$ and $z_2=r_2+ir_3$. Take

- 4 gates $(0,e^{ik\pi/4})$, $k=0,1,2,3$, each with probability $\frac1{24}$;
- 15 gates $(e^{i\alpha},e^{i\beta})/\sqrt2$ with $6\alpha\equiv0$ and $3\alpha+5\beta\equiv0$ modulo $2\pi$, taken up to a common sign, each with probability $\frac2{45}$;
- 4 gates $(e^{i\chi/2},0)$ with $\chi=0,\ \pi,\ \pm\arccos\frac14$ and probabilities $\frac1{36},\ \frac1{20},\ \frac2{45},\ \frac2{45}$.

**Proof.** Check the averages of $`z_1^a\bar z_1^b z_2^c\bar z_2^d`$ with $a+b+c+d=6$. The Haar value is $\frac{a!\,c!}{(a+c+1)!}$ if $a=b$, $c=d$, and 0 otherwise.

- *Radial part.* The total weights of the three groups are $\frac16,\frac23,\frac16$. The averages of $|z_1|^2,|z_1|^4,|z_1|^6$ are $\frac12,\frac13,\frac14$, as required. The mixed averages also agree.
- *Phases.* On the 15 gates, $e^{i(m\alpha+n\beta)}$ averages to 1 if $(m,n)$ is in the lattice generated by $(6,0)$ and $(3,5)$, and to 0 otherwise. With $|m|+|n|\le6$ only $(0,0)$ and $(\pm6,0)$ are in the lattice. The term $(\pm6,0)$ contributes $\frac23\cdot\frac18=\frac1{12}$.
- The 4 gates in the $z_2$ plane have no phase average for $0<|n|\le6$.
- The 4 gates in the $z_1$ plane give 0 for $m=\pm2,\pm4$ and $-\frac1{12}$ for $m=\pm6$. This cancels the term above. ∎

The verifier repeats this with rational numbers.

## 5. No group of order 21, 22 or 23

Up to phase, a finite group of qubit gates is a finite rotation group. For the orders 21, 22, 23 it is cyclic, or dihedral of order 22. The average of $|\mathrm{tr}\,U|^6$ is 20 for the cyclic groups and 10 for the dihedral group. A 3-design needs 5.

## 6. A family of 24-gate designs

The 24 Clifford gates split into six groups of four on the Hopf fibres. Cohn et al. note for the corresponding 48 points that the six octagons "can be rotated independently to yield a five-dimensional family of 7-designs". The verifier rotates one fibre by the angle with cosine $\frac35$ and confirms exactly that the result is a 3-design and is not a group. At a random numerical solution, the linearized equations also have a five-dimensional kernel beyond rotations.

## 7. Numerical search

Two programs were used. The first fits the 84 moments with a least-squares method. It used 811, 1561 and 739 starts for $N=21,22,23$. No start reached zero. The smallest values were $8.98824\times10^{-4}$, $2.39453\times10^{-4}$ and $1.27937\times10^{-4}$. Separate runs with other seeds gave the same minima. For $N=24$ all 382 starts reached zero.

The short program below is independent of the first. It finds the same minima from 40 starts for each size, in less than a minute.

```python
import sys, numpy as np
from scipy.optimize import minimize
N, starts = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(0)
def f(x):
    q = x.reshape(N, 4); n = np.linalg.norm(q, axis=1, keepdims=True); u = q / n
    G = u @ u.T; g = 12 * (G**5 @ u) / N**2
    return (G**6).sum() / N**2 - 5/64, ((g - (g*u).sum(1, keepdims=True) * u) / n).ravel()
best = min(minimize(f, rng.normal(size=4*N), jac=True, method="BFGS",
                    options={"gtol": 1e-10, "maxiter": 3000}).fun for _ in range(starts))
print(N, "smallest excess of the mean of s^3 over 5/64:", best)
```

Shorter runs (about 100 to 165 starts each) also found no equal-probability solution for $N=25,\dots,29$. Solutions exist again at $N=30$ and 31. This is not needed for the problem.

**Weighted search.** With free probabilities the search finds solutions at $N=23$ in every start and none at 20, 21 or 22.

**Semidefinite relaxation.** I set up a three-point relaxation of Bachoc–Vallentin type. It uses the design equations and the positivity of the distribution of distinct triples. The result was read from the solver without a certificate:

| Total degree | $N=21$ | $N=22$ | $N=23$ |
|---|---|---|---|
| 14 | margin $-3\times10^{-4}$ | about 0 | about 0 |
| 16 | margin $-1.0\times10^{-3}$ | about 0 | about 0 |
| 18 | not run | about 0 | about 0 |

A clearly negative margin suggests that the size is impossible. As a control, the same program gives $-1.8\times10^{-4}$ at degree 16 for a 2-design with 11 equal gates. That case is known to be impossible (Reznick 1995, cited by Scott). At degree 12 and above the solver often reported reduced accuracy. Runs at degree 20 did not finish within the time limit.

## 8. What the verifier does and does not do

- It checks the benchmarks, the lower bound, the group cases and the negative controls. All decisive checks use exact arithmetic. One check of the 23-point coordinates uses floating point and is only a cross-check.
- It does not repeat the numerical searches or the semidefinite relaxation.
- It does not decide $N=21,22,23$.
- The candidate mode was tested on inputs that must be rejected. No accepted example can be shown, because no design below 24 is known. The same exact routine accepts the 24-gate design.
