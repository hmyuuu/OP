# Sources, proofs and file format

Notation: $p$ is an odd prime, $\omega=e^{2\pi i/p}$. $D_u$ with $u\in\mathbb F_p^2$ are the Weyl–Heisenberg displacement operators. The $p+1$ bases correspond to the $p+1$ lines through the origin of $\mathbb F_p^2$. $\chi$ is the Legendre symbol.

## 1. A MUB-balanced state has minimum uncertainty (known, [1,2])

In dimension $d$, let $P_{m,j}$ be the $d(d+1)$ projectors of a complete MUB set and $p_{m,j}$ the probabilities in $\psi$. They form a projective 2-design, so $\sum_{m,j}p_{m,j}^2=2$. If the list does not depend on $m$, then $\sum_jp_{m,j}^2=2/(d+1)$ for every $m$. A basis vector has the lists $(1,0,\dots)$ and $(1/d,\dots,1/d)$, so it is not balanced.

## 2. Symmetry theorem (new, not reviewed)

**Theorem.** Let $p\equiv1\pmod 4$ be prime and let $\psi$ be MUB-balanced. Let $S$ be the group of Clifford unitaries and antiunitaries, modulo phases, that fix $\psi$ up to a phase. Then $S$ does not act transitively on the $p+1$ bases.

**Proof.** Modulo phases, the extended Clifford group is $\mathbb F_p^2\rtimes \mathrm{ESL}(2,p)$. Here $\mathrm{ESL}(2,p)$ is the group of matrices with determinant $\pm1$, and determinant $-1$ belongs to antiunitaries.

*Step 1: no displacements.* A nontrivial $D_u$ has $p$ distinct eigenvalues, and its eigenvectors are vectors of one of the bases. If $S$ contained $D_u$, then $\psi$ would be a basis vector. That contradicts Section 1. So $S$ maps one-to-one onto a subgroup $H$ of $\mathrm{ESL}(2,p)$.

*Step 2: reduce to $\mathrm{PSL}(2,p)$.* Since $p\equiv1$ mod 4, there is $\iota\in\mathbb F_p$ with $\iota^2=-1$. The scalar matrix $\iota I$ has determinant $-1$ and fixes every line. So the image $\bar H$ of $H$ on the lines lies in $\mathrm{PSL}(2,p)$. Suppose $\bar H$ is transitive. Then $p+1$ divides $|\bar H|$.

*Step 3: list the subgroups.* By Dickson's theorem, $\bar H$ is one of the following.

- **A subgroup that fixes a line.** It is not transitive.
- **A subgroup of the dihedral group of order $p-1$.** It is too small.
- **A subgroup of the dihedral group of order $p+1$.** Transitivity forces the whole group, acting regularly. Then no element except the identity fixes a line. But this group has even order, so it contains an involution. An involution of $\mathrm{PSL}(2,p)$ lifts to a matrix with square $-I$ and eigenvalues $\pm\iota\in\mathbb F_p$, so it fixes two lines. Contradiction.
- **$A_4$.** Then $p+1$ divides 12, so $p=5$.
- **$S_4$.** Then $p+1$ divides 24, so $p=5$. But $S_4\subset\mathrm{PSL}(2,p)$ needs $p\equiv\pm1$ mod 8. Excluded.
- **$A_5$.** Then $p+1$ divides 60, so $p=5$ or $p=29$. For $p=5$ this is the whole group $\mathrm{PSL}(2,5)$.
- **$\mathrm{PSL}(2,p)$.**

*Step 4: only unitaries matter.* Let $H_0=H\cap \mathrm{SL}(2,p)$, the unitary part. Its image $\bar H_0$ has index at most 2 in $\bar H$. The groups $A_4$, $A_5$ and $\mathrm{PSL}(2,p)$ have no subgroup of index 2, so $\bar H_0=\bar H$. This group contains an involution, whose lift to $H_0$ has square $-I$. So $-I\in H_0$, and $H_0$ is the full preimage $K$ of $\bar H$ in $\mathrm{SL}(2,p)$.

*Step 5: centre the state.* The element of $S$ above $-I$ is a displaced parity. Since 2 is invertible mod $p$, a displacement moves it to the parity operator itself. Replace $\psi$ by the displaced state. This keeps it balanced and keeps the action on the bases. Every unitary element $(u,G)$ of $S$ commutes with the element above $-I$, because $-I$ is central in $K$ and $S\to H$ is one-to-one. This gives $u=-u$, so $u=0$. So $\psi$ is a common eigenvector of the Weil unitaries $U_G$, $G\in K$. It spans a one-dimensional representation of $K$.

*Step 6: exclude the three cases.* For $p\equiv1$ mod 4, the Weil representation is a true representation, and $\mathrm{Tr}\,U_G=\chi(\det(G-I))=\chi(2-\mathrm{tr}\,G)$ when $G$ has no eigenvalue 1.

- **$K=\mathrm{SL}(2,p)$.** The Weil representation is a sum of two irreducible parts, the even and odd vectors, of dimensions $(p\pm1)/2\ge2$. There is no one-dimensional part.
- **$K=\mathrm{SL}(2,3)$, $p=5$.** Every one-dimensional representation is trivial on the commutator subgroup $Q_8$. So $\psi$ is fixed by $Q_8$. The elements of $Q_8$ are $I$, $-I$ and six matrices of trace 0. The dimension of the fixed space is $\frac18(5+\chi(4)+6\chi(2))=\frac18(5+1-6)=0$.
- **$K=\mathrm{SL}(2,5)$, $p=29$.** This group is perfect, so $\psi$ is fixed by all of it. The class sums are as follows.

| Order of $G$ | Number | Trace | Character |
|---|---|---|---|
| 1 | 1 | 2 | 29 |
| 2 | 1 | −2 | $\chi(4)=1$ |
| 4 | 30 | 0 | $\chi(2)=-1$ |
| 3 | 20 | −1 | $\chi(3)=-1$ |
| 6 | 20 | 1 | $\chi(1)=1$ |
| 5 | 12 + 12 | 5, −6 | $\chi(-3)=-1$, $\chi(8)=-1$ |
| 10 | 12 + 12 | −5, 6 | $\chi(7)=1$, $\chi(-4)=1$ |

The total is $29+1-30-20+20-24+24=0$. So no vector is fixed. $\square$

**What is used without proof here.** Dickson's list of subgroups of $\mathrm{PSL}(2,p)$, the irreducibility of the two Weil parts, and the character formula are standard. The verifier tests the character formula numerically for all of $\mathrm{SL}(2,5)$ and for 400 random elements of $\mathrm{SL}(2,29)$. It also evaluates the sums above.

**What the theorem does not say.** It does not exclude a balanced state with a smaller symmetry group, or with none.

## 3. The state in dimension 9 (new, not reviewed)

The bases are the computational basis and, for $m\in\mathbb F_9$, $|b_{m,j}\rangle=\frac13\sum_x\omega^{\mathrm{Tr}(mx^2+jx)}|x\rangle$. Here $\omega=e^{2\pi i/3}$, $\mathbb F_9=\{a+bi\}$, $i^2=-1$ and $\mathrm{Tr}(a+bi)=2a$.

The state is $\psi=(|0\rangle-\omega(|1\rangle+|{-1}\rangle)-\omega^2(|i\rangle+|{-i}\rangle))/\sqrt5$.

The verifier works in the Eisenstein integers $\mathbb Z[\omega]$, without rounding. It checks three facts.

1. The ten bases are orthonormal and mutually unbiased.
2. Every basis gives four zeros and five values $1/5$. The sum of squares is $1/5=2/(9+1)$, as Section 1 requires.
3. Exactly 120 of the 720 elements of $\mathrm{SL}(2,9)$ fix $\psi$ up to a phase. They act transitively on the ten bases.

Fact 3 explains the example. It is the kind of symmetry that Section 2 excludes for primes $p\equiv1$ mod 4.

**Relation to the published conjecture.** The abstract of [2] conjectures that the construction there "yields all such states in odd prime power dimension". That construction gives balanced states only for $d\equiv3$ mod 4. The state above is a counterexample for $d=9$. It does not affect the conjecture for prime dimensions.

## 4. Candidate file format

A JSON object with these fields:

| Field | Meaning |
|---|---|
| `p` | a prime with $p\equiv1$ mod 4 |
| `modulus` | coefficients of a rational polynomial $f$, constant term first |
| `omega` | $\omega$ as a polynomial in $x$ modulo $f$ |
| `conjugate` | the complex conjugate of $x$ as a polynomial in $x$ modulo $f$ |
| `root` | `[re, im]`, an approximation of the root of $f$ that $x$ stands for |
| `psi` | $p$ entries, each a polynomial in $x$ modulo $f$; no normalization needed |

Coefficients are integers or strings such as `"-3/7"`. Use an irreducible $f$. Otherwise equal numbers can have different polynomials, and a correct state can be rejected.

Example of the syntax. This is a basis vector for $p=5$, so it is **rejected**:

```json
{"p": 5, "modulus": [1,1,1,1,1], "omega": [0,1], "conjugate": [0,0,0,0,1],
 "root": [0.30901699, 0.95105652], "psi": [[1],[0],[0],[0],[0]]}
```

**Why acceptance is a proof.** The program checks exactly that $\omega$ is a primitive $p$-th root of unity. It checks that `conjugate` defines a ring map of order at most 2 that inverts $\omega$. It then compares the $p+1$ sorted lists of $p\,|\langle b|\psi\rangle|^2$ as elements of $\mathbb Q[x]/(f)$. Equal elements stay equal at every root of $f$. Two steps use floating point with a wide margin. One confirms that `conjugate` really is complex conjugation at the given root, by Smale's alpha test. The other confirms $\psi\ne0$. If $\omega$ goes to another primitive root, the set of bases does not change.

**Why the format loses no generality.** For fixed $p$ and fixed orderings, the conditions are polynomial equations in the real and imaginary parts of $\psi$, with real algebraic coefficients. If they have a real solution, they have one with algebraic coordinates (Tarski). All entries, $\omega$ and their conjugates then lie in one number field that is closed under complex conjugation.

## 5. Numerical search (evidence only)

The cost is the squared mismatch between the $p+1$ sorted lists and their mean list. Each random start is minimized by the Levenberg–Marquardt method. A start counts as a hit when the cost is below $10^{-20}$.

**All states**

| $p$ | Starts | Hits | Smallest cost |
|---|---|---|---|
| 5 | 103,600 | 0 | 0.00184 |
| 7 (control) | 26,400 | 162 | rounding level |
| 11 (control) | 20,800 | **0** | 0.0038 |
| 13 | 16,400 | 0 | 0.0071 |
| 17 | 2,800 | 0 | 0.0096 |

States do exist for $p=11$, but this search misses them. So the last two rows are weak evidence.

**States fixed by one Clifford unitary of order $n$ (up to a phase).** Order 2 means even or odd states. Up to Clifford equivalence, each order was sampled in all its eigenspaces.

| $p$ | Order: starts | Hits |
|---|---|---|
| 7 (control) | 2: 9,200; 3: 13,700; 4: 13,645; 8: 316 | 1,228; 0; 2,239; 45 |
| 11 (control) | 2: 46,700; 3: 9,600; 4: 12,800; 5: 15,600; 6: 15,631; 12: 342 | 375; 28; 221; 0; 2,903; 31 |
| 19 (control) | 4: 4,900; 5: 6,300; 10: 10,912; 20: 229 | 0; 10; 12; 12 |
| 5 | 2: 21,000; 3: 21,004; 4: 10,812; 6: 521 | 0 |
| 13 | 2: 67,900; 3: 29,000; 4: 13,200; 6: 19,800; 7: 57,796; 12: 3,553; 14: 1,249 | 0 |
| 17 | 2: 16,400; 3: 6,600; 6: 12,900; 9: 17,622; 18: 358 | 0 |
| 29 | 3: 2,300; 5: 4,000; 15: 9,808; 30: 204 | 0 |
| 37 | 19: 14,408; 38: 260 | 0 |

The smallest cost in the $p\equiv1$ rows is 0.0018 for $p=5$ and 0.0022 for the others. States fixed only by an antiunitary were not searched separately. The runs used NumPy, one thread each. The verifier contains a small standard-library version: `--search P N`.

## 6. Literature audit

| Source | What was read | Use |
|---|---|---|
| Amburg, Sharma, Sussman, Wootters, *J. Math. Phys.* **55**, 122206 (2014), [10.1063/1.4904317](https://doi.org/10.1063/1.4904317) | arXiv:1407.4074v3 | Poses the question (Sections I and VI). Eq. (49) gives the known states, rebuilt here for $p=3,7,11,19$. |
| Erratum, *J. Math. Phys.* **56**, 039901 (2015), [10.1063/1.4916675](https://doi.org/10.1063/1.4916675) | Crossref record only, **text not read** | Eq. (49) was checked independently, so nothing here depends on the erratum. |
| Appleby, Bengtsson, Dang, *Quantum Inf. Comput.* **15**, 1261 (2015), [10.26421/QIC15.15-16-1](https://doi.org/10.26421/QIC15.15-16-1) | arXiv:1409.7987v2 | "remains open" (Section 11); conjecture (abstract and Section 12). |
| Andersson, Bengtsson, Blanchfield, Dang, *J. Phys. A* **48**, 345301 (2015), [10.1088/1751-8113/48/34/345301](https://doi.org/10.1088/1751-8113/48/34/345301) | arXiv:1412.8181 | "In dimension 5 MUB-balanced states presumably do not exist". No proof. |
| Dang, PhD thesis, [arXiv:1508.02703](https://arxiv.org/abs/1508.02703) | Section 3.9 | For $d\equiv1$ mod 4, eigenvectors of basis-cycling maps are not balanced (numerical). |
| McNulty, Weigert, *Quantum* **10**, 2051 (2026), [10.22331/q-2026-04-01-2051](https://doi.org/10.22331/q-2026-04-01-2051) | arXiv:2410.23997, passages on balanced states | Recent review. No result for $d\equiv1$ mod 4. |
| Reinhart, Simanek, *Anal. Math. Phys.* **16**, 32 (2026), [10.1007/s13324-026-01170-1](https://doi.org/10.1007/s13324-026-01170-1) | arXiv:2408.06472 | Balanced states for *pairs* of bases. Does not treat complete sets. |

The DOI records were confirmed through Crossref. The published journal versions were not opened, only the arXiv versions listed above.

**Search for later answers (29 December 2026).** I ran several web searches and four arXiv searches ("MUB-balanced"; "balanced states" with "mutually unbiased"; "minimum uncertainty states" with "mutually unbiased"; "rotationally invariant" with "mutually unbiased bases"). I also read the titles of papers that cite [1] and [2] on Semantic Scholar. I found no balanced state and no proof of nonexistence for $d\equiv1$ mod 4.

## 7. Candidates that were rejected

- **Do three orthonormal bases identify every pure state in dimension 4?** Posed as open in *Eur. Phys. J. D* **69**, 179 (2015). Huang and Kim, [arXiv:2607.27719v3](https://arxiv.org/abs/2607.27719) (2026 preprint), answer it with no. Their abstract says that exactly four bases are required.
- **Do semi-SIC measurements exist for $d\ge3$?** Posed as open in *Phys. Rev. Lett.* **126**, 100401 (2021). A short argument gives no. Let $E_x$ be the $d^2$ rank-one elements with $\mathrm{Tr}E_xE_y=b$ for $x\ne y$, and $a_x=\mathrm{Tr}E_x$. Inverting the Gram matrix gives $\sum_xE_x\otimes E_x/(a_x^2-b)=\mathrm{SWAP}+\kappa\,Y\otimes Y$ with $Y=\sum_xE_x/(a_x^2-b)$. The left side vanishes on antisymmetric vectors. So the products $y_iy_j$ of eigenvalues of $Y$ are equal for all $i\ne j$. For $d\ge3$ this forces $Y\propto I$. With two different traces, the elements of larger trace would then sum to a multiple of $I$. But there are fewer than $d$ of them, so this is impossible. This argument has not been reviewed.
