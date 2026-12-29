# OP-0084: proof that 76 ≤ m(4) ≤ 88

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 0. Result and scope

A set $S$ of four-qubit Pauli strings contains the identity. It *identifies every pure state* if two different pure states never give the same averages $\langle P\rangle$, $P\in S$. $m(4)$ is the smallest $|S|$.

> **Theorem 1.** The 88 strings in `certificate.json` identify every pure state of four qubits. So $m(4)\le 88$.
>
> **Theorem 2.** Every set that identifies every pure state of four qubits has at least 76 strings, identity included. So $m(4)\ge 76$.

| | Before (`proposal.md`) | Here |
|---|---|---|
| Upper bound | 99 proved, 88 numerical | **88 proved** |
| Lower bound | 71, using the published $m(3)=31$ | **76 proved**, without a cited three-qubit result |

**Not settled.** The question "is $m(4)\le 87$?" stays open. The value of $m(4)$ is one of 76, 77, …, 88. Section 5 gives numerical evidence for 88. That evidence is not a proof.

**What is computer-assisted.** Theorem 1 uses an exact integer certificate. Theorem 2 uses three exhaustive searches on three-qubit strings (Lemmas 4, 5 and 7). `verify_all.py` does all of them. It accepts or rejects in integer or rational arithmetic only. Floating-point numbers only choose the branching order in two searches, and the order cannot change a result.

These results have not been peer reviewed.

## 1. Notation and two known facts

- $P_p$ is the Pauli string with label $p\in\mathbb F_2^8$ and $\langle p,q\rangle\in\mathbb F_2$ is the symplectic form. $\langle p,q\rangle=0$ means that $P_p$ and $P_q$ commute.
- $S'=S\setminus\{I\}$, $s=|S'|$, and $T$ is the set of omitted strings.
- $a^\perp$ is the set of labels that commute with $a$.
- A *commuting group* $L$ is a maximal isotropic subspace (dimension $n$ for $n$ qubits). There are 135 for $n=3$ and 2295 for $n=4$.
- $N(a)$ is the number of strings in $S'\setminus\{a\}$ that commute with $a\ne0$.

**Fact A (rank two).** $S$ identifies every pure state if and only if no matrix $H=\sum_{p\in T}a_pP_p$ with real $a_p$ has rank two. *Proof.* A difference of two different pure states with equal data is such an $H$. Conversely, such an $H$ is traceless with eigenvalues $\pm\lambda$, so $H/\lambda$ is a difference of two orthogonal pure states with equal data. ∎

**Fact B (generation).** If $S$ identifies every pure state, then $S'\cap L$ generates $L$ for every commuting group $L$. *Proof.* If not, a nonzero linear map $f:L\to\mathbb F_2$ vanishes on $S'\cap L$. Take a joint eigenstate of $L$ with signs $\varepsilon(p)$. The signs $\varepsilon(p)(-1)^{f(p)}$ belong to an orthogonal joint eigenstate. Strings outside $L$ have average zero in both. Strings in $S\cap L$ have equal averages. ∎

Both facts are in `sources.md`, Sections 1 and 2. We call a set *generating* if it satisfies the conclusion of Fact B for every $L$.

## 2. Upper bound (Theorem 1)

### 2.1 Relations that hold for rank two

Take labels $g,q_1,q_2$ and set $q_3=g+q_1+q_2$, $Q_i=P_{q_i}$. For $H=\sum_pa_pP_p$ define

$$C_{g,q_1,q_2}(a)=\tfrac1{16}\bigl[t_1t_2t_3-t_1t_{23}-t_2t_{31}-t_3t_{12}+t_{123}+t_{132}\bigr],$$

where $t_i=\mathrm{Tr}(HQ_i)$, $t_{ij}=\mathrm{Tr}(HQ_iHQ_j)$ and $t_{ijk}=\mathrm{Tr}(HQ_iHQ_jHQ_k)$.

**Lemma 1.** If $\mathrm{rank}\,H\le2$, then $C_{g,q_1,q_2}(a)=0$.

*Proof.* The bracket is $\mathrm{Tr}\bigl[\sum_{\pi\in S_3}\mathrm{sgn}(\pi)\,\pi\,(H\otimes H\otimes H)(Q_1\otimes Q_2\otimes Q_3)\bigr]$, up to the naming of the two 3-cycles, which have the same sign. The operator $\sum_\pi\mathrm{sgn}(\pi)\pi\,H^{\otimes3}$ is six times $H^{\otimes 3}$ restricted to the antisymmetric subspace. That is $6\,\wedge^3H$. Its entries are the $3\times3$ minors of $H$, so it is zero. ∎

$C$ is a real cubic polynomial with integer coefficients. Each of its monomials $a_pa_qa_r$ satisfies $p+q+r=g$. We restrict it to $H$ in the span of $T$, that is, $a_p=0$ for $p\in S$.

The older certificate for 99 strings uses only $H^3=\tfrac12\mathrm{Tr}(H^2)\,H$. The $3\times3$ minors give many more relations. This is why the method now works at 88.

### 2.2 The certificate

The file gives:

1. the 88 strings, and two linear maps of $\mathbb F_2^8$ that generate a group $G$ of order 20;
2. 1948 integers $c_j$ with labels $(g_j,q_{1j},q_{2j})$, $g_j\in T$. They define the quartic polynomial
$$N(a)=\sum_jc_j\,a_{g_j}\,C_{g_j,q_{1j},q_{2j}}(a);$$
3. symmetric integer matrices $M_\beta$ for 95 blocks $\beta$. One block $\beta_0$ has the index set $\{a_p^2:p\in T\}$. The others have index sets $\{a_pa_{p+g}\}$ for one $g\neq0$, with all pairs commuting or all pairs anticommuting.

By Lemma 1, $N(a)=0$ whenever $H$ has rank at most two.

### 2.3 Averaging over the symmetry

The verifier checks that each generator preserves the symplectic form and preserves $S$. Each $h\in G$ then has signs $\varepsilon_h(p)$ such that $P_p\mapsto\varepsilon_h(p)P_{h(p)}$ respects products. This is an automorphism of the full matrix algebra that respects the adjoint, so it is $X\mapsto UXU^\dagger$ for a unitary $U$. It preserves rank and it preserves the span of $T$. The transpose also does this. It multiplies $a_p$ by $(-1)^{x\cdot z}$ for $p=(x|z)$.

Suppose that some $a\neq0$ gives $H$ of rank two in the span of $T$. For a quartic monomial $\mu=a_pa_qa_ra_t$ with $p+q+r+t=0$, let $y(\mu)$ be the average of $\mu$ over the images of $a$ under $G$ and under $G$ followed by the transpose. Then:

- **(i)** $y(N)=0$, because each image has rank two.
- **(ii)** $y(\mu)=\pm y(h\mu)$, with the sign $\varepsilon_h(p)\varepsilon_h(q)\varepsilon_h(r)\varepsilon_h(t)$. Another choice of the signs $\varepsilon_h$ differs by a character of $\mathbb F_2^8$. A character is trivial on labels that sum to zero. So the sign is well defined and $y$ is invariant.
- **(iii)** The transpose multiplies $\mu$ by $(-1)^{\langle p,q\rangle+\langle p,r\rangle+\langle q,r\rangle}$. If this is $-1$, then $y(\mu)=0$.
- **(iv)** The matrix $Y_\beta$ with entries $y(\text{index}_i\cdot\text{index}_j)$ is an average of matrices $zz^T$. So $Y_\beta\succeq0$. Also $Y_{\beta_0}\ne0$, because its trace is the average of $\sum a_p^4>0$.

By (ii) and (iii), each $\mu$ has $y(\mu)=\sigma(\mu)\,y_k$. Here $k$ is its class and $\sigma(\mu)\in\{0,\pm1\}$. There are 5491 classes with $\sigma\neq0$.

### 2.4 The exact check

Let $w_\beta>0$ be the orbit size of $g$ (1 for $\beta_0$). Let $N_k$ be the coefficient of $y_k$ in $y(N)$, let $G_k$ be the coefficient of $y_k$ in $\sum_\beta w_\beta\langle M_\beta,Y_\beta\rangle$, and let $D_k=\sum_\beta w_\beta\cdot\#\{\text{entries of class }k\text{ in }\beta\}$. Define the rational correction $E_\beta$ with entries $\sigma\,(N_k-G_k)/D_k$. Then, identically in $y$,

$$\sum_\beta w_\beta\langle M_\beta+E_\beta,Y_\beta\rangle=\sum_kN_ky_k=y(N).$$

The verifier computes an integer $\delta$ that is at least every absolute row sum of $E_\beta$ (the largest $\delta$ is 37). It then proves $M_\beta-\delta I\succ0$ by fraction-free elimination: all leading principal minors are positive integers. So $M_\beta+E_\beta\succ0$ for every block.

*End of the proof.* By (iv), the left side is strictly positive: the block $\beta_0$ gives a positive term and no term is negative. By (i), the right side is zero. This is a contradiction. So no rank-two $H$ exists, and Fact A gives Theorem 1. ∎

*How the certificate was found.* The search used a semidefinite program in floating point on the quotient by the relations. The proof does not use that search.

## 3. Lower bound: local lemmas

From here on, $S'$ is any generating set for four qubits.

**Reduction to three qubits.** Fix $a\ne0$. The quotient $a^\perp/\langle a\rangle$ is the label space of three qubits. Its commuting groups are $L/\langle a\rangle$ for the 135 groups $L\ni a$. Let $R_a$ be the image of $S'\cap a^\perp\setminus\{a\}$. A nonzero linear map on $L/\langle a\rangle$ lifts to a map on $L$ that vanishes on $a$. Since $S'\cap L$ generates $L$, some string of $S'$ other than $a$ is not in its kernel. So **$R_a$ is a generating set for three qubits**.

A *double* of $a$ is a pair $\{p,p+a\}\subset S'$. If $a$ has $c_a$ doubles, then $N(a)=|R_a|+c_a$.

**Lemma 4 (computer search).** A generating set $R$ for three qubits has $|R|\ge30$. If $|R|=30$, at least two strings of $R$ commute with at most 10 other strings of $R$. If $|R|=31$, at least one does.

*Proof.* Let $|R|\le31$. Each string lies in 15 of the 135 groups. The average of $|R\cap L|$ is at most $15\cdot31/135<4$. Each $|R\cap L|\ge3$. So some $L$ has $|R\cap L|=3$, and this triple is a basis of $L$. The symplectic group is transitive on pairs (group, ordered basis); the verifier checks this. So we may fix $L$ and the triple. The verifier then runs a complete branch search over the other strings. It prunes with one more fact: the 63 strings split into 9 disjoint groups in at least 960 ways, and for each split the nine numbers $|R\cap L_i|$ sum to $|R|\le31$. The search has 339,349 nodes. It lists 720 sets of size 30, 24,600 of size 31 and none smaller. All satisfy the claim. ∎

**Lemma 5 (computer search).** If $a\notin S'$, then $N(a)\ge37$.

*Proof.* Each of the 135 groups $L\ni a$ has $|S'\cap L|\ge4$. Each string $p\ne a$ that commutes with $a$ lies in 15 of them. So $N(a)\ge 135\cdot4/15=36$. Suppose $N(a)=36$. Then each $S'\cap L$ is a basis of $L$. Write $a^\perp=\langle a\rangle\oplus W$ with $W\cong\mathbb F_2^6$. For $q\in W\setminus0$ let $x_q\in\{0,1,2\}$ be the number of strings of $S'$ among $q,q+a$. If $x_q=1$, let $\epsilon_q\in\mathbb F_2$ say which one is present. On each three-qubit group $L'$ the values $x_q$ sum to 4. A basis allows only these patterns:

- Four labels with $x_q=1$. Their images span $L'$ and have exactly one dependency: all four sum to zero, or three of them do. The lifted strings are independent if and only if the sum of $\epsilon_q$ over that dependency is 1.
- One label with $x_q=2$ and two with $x_q=1$. The three labels are independent.

Two labels with $x_q=2$ are impossible, because $q+(q+a)+q'+(q'+a)=0$. By symmetry one group can be fixed to one of three patterns. The verifier searches all assignments $x$ and solves the linear equations for $\epsilon$ over $\mathbb F_2$. No solution exists (2,959 nodes). ∎

**Lemma 6.** If $s\le74$ and $a\in S'$, then $N(a)\ge32$.

*Proof.* Let $a\in S'$, and let $b\in S'$ commute with $a$, $b\neq a$, $a+b\notin S'$. Let $D_b$ be the number of strings of $S'\setminus\{a,b\}$ that commute with both $a$ and $b$. A string commutes with all three of $a,b,a+b$ or with exactly one of them. Hence
$$|S'\cap a^\perp|+|S'\cap b^\perp|+|S'\cap(a+b)^\perp|=s+2(2+D_b).\tag{1}$$
The left side is $(N(a)+1)+(N(b)+1)+N(a+b)$, and $N(a+b)\ge37$ by Lemma 5. By Lemma 4, $N(\cdot)\ge30$ on $S'$.

- *$N(a)=30$.* Then $|R_a|=30$ and $a$ has no double. By Lemma 4 some $b$ has $D_b\le10$. Equation (1) gives $31+31+37\le s+24$, so $s\ge75$.
- So $N(\cdot)\ge31$ on $S'$. *$N(a)=31$.* Either $|R_a|=31$ without a double, or $|R_a|=30$ with one double. In the first case Lemma 4 gives $b$ with $D_b\le10$. In the second case Lemma 4 gives two candidates, and at least one is not in the double. The double adds at most one string to its count, so $D_b\le11$. Equation (1) gives $32+32+37\le s+26$, so $s\ge75$. ∎

**Lemma 7.** For every $a\ne0$, at least 23 strings of $S'$ anticommute with $a$.

*Proof.* Let $U$ be the set of strings in $S'$ that anticommute with $a$, and $t=|U|$.

*Step 1: three qubits.* For $\bar a\neq0$ there are 120 groups $L'\not\ni\bar a$. Each has four strings that anticommute with $\bar a$. A set of strings that anticommute with $\bar a$ and meets all 120 blocks has at least 11 strings. The verifier proves this by a complete search for 10 strings (4,517 nodes).

*Step 2.* Let $b\in a^\perp\setminus\{0,a\}$. Let $L\ni b$ be a group with $a\notin L$. The map $\langle a,\cdot\rangle$ is nonzero on $L$, so $S'\cap L$ contains a string of $U$. This string commutes with $b$. Now pass to $b^\perp/\langle b\rangle$. The images of $U\cap b^\perp$ meet all 120 blocks of Step 1 for $\bar a=a+\langle b\rangle$. So $|U\cap b^\perp|\ge11$. A string of $U$ that anticommutes with $b$ commutes with $a+b$. The same bound for $a+b$ gives $t\ge22$.

*Step 3: $t\neq22$.* If $t=22$, then $|U\cap b^\perp|=11$ for all these $b$. So $F(b)=\sum_{u\in U}(-1)^{\langle u,b\rangle}$ is 0 for $b\in a^\perp\setminus\{0,a\}$. Also $F(0)=22$ and $F(a)=-22$. So $\sum_{b\in a^\perp}F(b)^2=968$. On the other hand this sum is $128$ times the number of pairs $(u,v)\in U^2$ with $u+v\in\{0,a\}$. That is at least $128\cdot22=2816$, a contradiction. ∎

## 4. Lower bound: counting (Theorem 2)

By Fact B it is enough to show that every generating set has $s\ge75$. Suppose $s\le74$. Define the excess
$$e(a)=N(a)-32\ \ (a\in S'),\qquad e(a)=N(a)-37\ \ (a\notin S').$$
By Lemmas 5 and 6, $e(a)\ge0$ for all 255 labels $a\neq0$.

**First moment.** Each string commutes with 126 others, so $\sum_aN(a)=126s$. Therefore
$$X:=\sum_ae(a)=126s-32s-37(255-s)=131s-9435\ge0,$$
which gives $s\ge73$. Only $s=73$ and $s=74$ remain.

**Second moment.** Let $A$ be the $255\times255$ commutation matrix with zero diagonal. The verifier checks $A^2=63I-2A+63J$. Let $f$ be the indicator of $S'$. Then $N=Af$ and
$$\sum_aN(a)^2=63s-2\sum_{a\in S'}N(a)+63s^2 .$$
Insert $N=32+e$ on $S'$ and $N=37+e$ outside. Subtract $74X$. The result is
$$\Sigma:=\sum_{a\notin S'}e^2+\sum_{a\in S'}(e^2-8e)=63s-64s+63s^2-1024s-1369(255-s)-74X.\tag{2}$$

**Upper limits.** By Lemma 7, $N(a)\le s-23$ for $a\notin S'$ and $N(a)\le s-24$ for $a\in S'$. So $e\le s-60$ outside $S'$ and $e\le s-56$ on $S'$.

**Case $s=73$.** $X=128$ and (2) gives $\Sigma=2272$. Outside $S'$, $e\le13$ and $e^2\le13e$. On $S'$, $e\le17$ and $e^2-8e\le9e$. So $\Sigma\le13\cdot128=1664$. Contradiction.

**Case $s=74$.** $X=259$ and (2) gives $\Sigma=2183$.

*Parity.* Let $v$ be the sum of all labels in $S'$. The number of strings in $S'$ that anticommute with $a$ is $\equiv\langle v,a\rangle$ mod 2. So $N(a)+[a\in S']\equiv s+\langle v,a\rangle$, and in both cases $e(a)\equiv s+1+\langle v,a\rangle=1+\langle v,a\rangle$ (mod 2). If $v\ne0$, then $e$ is odd on the 127 nonzero $a$ with $\langle v,a\rangle=0$. If $v=0$, then $e$ is odd on all 255.

*Bound.* Outside $S'$, $e\le14$. On $S'$, $e\le18$. Let $\phi(e)$ be $e^2$ or $e^2-8e$ respectively. For $1\le e$ in these ranges, $\phi(e)\le1+15(e-1)$ and $\phi(e)\le15e$. Use the first bound on the $k$ labels where $e$ must be odd, and the second on the rest. This gives $\Sigma\le k+15(259-k)$. For $k=127$ this is $2107$. For $k=255$ it is $315$. Both are below $2183$. Contradiction.

So $s\ge75$ and $m(4)\ge76$. ∎

## 5. What remains open

**Gap.** Sizes 76 to 87 are not decided. Lemma 6 fails at $s=75$, where equality in (1) becomes possible.

**Evidence that 88 is the exact value (numerical, not a proof).**

- Simulated annealing on the covering problem of Fact B ran 120 times with two schedules. 87 runs ended at 87 non-identity strings. None reached 86.
- The 86 sets of 87 strings that I compared (83 from annealing, 3 from symmetric integer programs) show only six different counting profiles. The certified set has the most symmetric profile (symmetry group of order 20).

If the smallest generating set has 87 non-identity strings, then Theorem 1 gives $m(4)=88$ at once. A "no" answer to the question therefore needs only a lower bound for this covering problem.

**A limit of the method.** Averages of small local minima do not reach 88. For example, the 126 strings that commute with a fixed omitted string can be covered with 37 strings in the numerical search, so Lemma 5 cannot be raised.

## 6. References

1. X. Ma et al., *Pure-state tomography with the expectation value of Pauli operators*, Phys. Rev. A **93**, 032140 (2016), [arXiv:1601.05379](https://arxiv.org/abs/1601.05379). Values $m(2)=11$ and $m(3)=31$. Lemma 4 proves the three-qubit lower bound again.
2. C. Zhang, X. Zhu, B. Zeng, *Variational approach to unique determinedness in pure-state tomography*, Phys. Rev. A **109**, 022425 (2024), [arXiv:2305.10811](https://arxiv.org/abs/2305.10811). Numerical value 106 for four qubits.
3. H. Li, B. Sun, B. Zeng, *Quartic Certificates for Pure-State Tomography with Pauli Measurements*, [arXiv:2610.12320](https://arxiv.org/abs/2610.12320) (2026).
4. OP-0084 materials: `proposal.md`, `sources.md`, `verify_proposal.py`. Source of Facts A and B, the bounds 71 and 99, and the weighted quartic certificate that Section 2 extends.

I used references 1 to 3 as described in the OP-0084 materials. I did not run a new literature search.
