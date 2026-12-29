# OP-0077: the counting bound for strongest nonlocal product sets is reached at d = 5, and it is asymptotically exact

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status: PARTIAL RESULT.** The question "is $N(d)=L(d)$ for every $d\ge3$?" stays open for $d\ge6$.
The results below settle the first open case ($d=5$) and the leading order for all $d$.

---

## 1. Results

Notation is that of the problem. $N(d)$ is the smallest size of a strongest nonlocal set of mutually orthogonal product states in $\mathbb C^d\otimes\mathbb C^d\otimes\mathbb C^d$.
$L(d)$ is the least $n$ with $n(n-1)\ge 3\lceil (d^4-1)/2\rceil$. It is known that $N(d)\ge L(d)$ (Section 2).

> **Theorem 1 (first open case).** $N(5)=L(5)=32$. Also $N(3)=12$ and $N(4)=21$. In all three cases a minimum set exists that is invariant under the cyclic shift $(a,b,c)\mapsto(c,a,b)$. For the next case, $45=L(6)\le N(6)\le48$.

> **Theorem 2 (the bound is asymptotically exact).**
> $$\lim_{d\to\infty}\frac{N(d)}{d^2}=\sqrt{\tfrac32},\qquad\text{so}\qquad \lim_{d\to\infty}\frac{N(d)}{L(d)}=1 .$$

> **Theorem 3 (one more level).** $N(d+1)\le N(d)+6d+14$ for every $d\ge4$. In particular $N(7)\le 98$.

Theorem 1 answers the question "are 32 states enough for $d=5$?" with **yes**.
Theorem 2 proves the weaker statement $N(d)/d^2\to\sqrt{3/2}$ that the problem lists as open.
The best general family listed in the problem has $6d^2-18d+24$ states. Theorem 2 lowers the leading constant from $6$ to $\sqrt{3/2}\approx1.2247$, and no smaller constant is possible.

**What is not proved.** Theorem 2 is an existence theorem. It uses a random colouring and generic vectors, and it gives no practical value of $d$ from which the ratio is close to 1. It does not show $N(d)=L(d)$ for any $d\ge6$. It also gives no $d$ with $N(d)>L(d)$.

**What is computer-assisted.** Theorem 1 uses exact integer and modular arithmetic on explicit sets (`verify_all.py`). Theorems 2 and 3 are proved by hand in Sections 4–7. The program tests their building blocks on small instances, as a check only.

---

## 2. Preliminaries

"Joint party BC" means that B and C measure together. For a state $i$ put
$w_i^{A}=b_i\otimes c_i$, $w_i^{B}=a_i\otimes c_i$, $w_i^{C}=a_i\otimes b_i$.
A pair $\{i,j\}$ is **A-useful** if $\langle a_i|a_j\rangle\ne0$. B-useful and C-useful are defined in the same way.
For an operator or a sesquilinear form $X$ write $X(u,v)=\langle u|X|v\rangle$.

**Span test** (Li and Wang [1], Theorem 3). *Every orthogonality-preserving measurement of BC is trivial if and only if the only operators $X$ on $\mathbb C^d\otimes\mathbb C^d$ with*
$$X(w^A_i,w^A_j)=0\quad\text{for all ordered A-useful pairs } i\ne j \tag{1}$$
*are the multiples of $1$.*

*Proof.* An effect $E$ preserves orthogonality iff $\langle a_i|a_j\rangle\langle w_i|E|w_j\rangle=0$ for $i\ne j$, that is, iff $E$ satisfies (1). So if (1) has only scalar solutions, every such $E$ is scalar. Conversely, the solution space of (1) is closed under the adjoint and contains $1$. If it contains a non-scalar operator, it contains a non-scalar Hermitian $H$, and $\frac12 1\pm\epsilon H$ is a nontrivial measurement for small $\epsilon$. ∎

**Lower bound** (from the problem statement). A useful pair gives two operators $|w_i\rangle\langle w_j|$, $|w_j\rangle\langle w_i|$. They are traceless. So each joint party needs at least $\lceil(d^4-1)/2\rceil$ useful pairs. A pair of orthogonal product states is orthogonal for at least one party, so it is useful for at most two joint parties. Hence $n(n-1)\ge3\lceil(d^4-1)/2\rceil$ and $N(d)\ge L(d)=\sqrt{3/2}\,d^2+O(1)$.

**Adding states never hurts.** If a set satisfies the span test, each larger orthogonal set satisfies it too, because (1) only gets more equations.

**Generic parameters.** Several vectors below depend on parameters. The parameters are elements of finitely many complex vector spaces and unitary groups. This parameter space is a connected real-analytic manifold. A real-analytic function on it that is not identically zero vanishes only on a set of measure zero. So finitely many conditions of the form "$f\ne0$" hold together for almost all parameters, if each one holds at one point. The points may differ. We say "for generic parameters". A linear system whose coefficients are real-analytic in the parameters has, for generic parameters, a solution space of the smallest dimension that occurs at any parameter point.

---

## 3. Proof of Theorem 1

$L(3)=12$, $L(4)=21$ and $L(5)=32$: for $d=5$, $3\lceil624/2\rceil=936$, $31\cdot30=930<936\le 992=32\cdot31$.

The upper bounds are explicit. `verify_all.py` lists orbit representatives `C3`, `C4`, `C5` with Gaussian-integer entries. The full sets are the cyclic orbits. For $d=5$ there are 10 orbits of length 3 and two fixed states $e_1\otimes e_1\otimes e_1$ and $g\otimes g\otimes g$ with $g=(0,0,11+7i,17-5i,1-14i)$, so $30+2=32$ states.

The program checks all $\binom{32}{2}=496$ pairs for orthogonality in integer arithmetic. It then computes the rank of $\{|w_i\rangle\langle w_j|\}$ over useful ordered pairs, for each of the three joint parties, modulo a prime $P\equiv1\pmod 4$ with $i\mapsto\sqrt{-1}$. Reduction modulo $P$ is a ring homomorphism on $\mathbb Z[i]$, so the rank modulo $P$ is at most the true rank. The computed rank is $624=5^4-1$ for each joint party. All these operators are traceless, so the true rank is also 624 and the solutions of (1) are the scalars. So $N(5)\le32=L(5)$. The cases $d=3,4$ are the same with ranks $80$ and $255$.

For $d=6$ the list `C6` has 16 orbits of length 3. The 48 states are orthogonal and the rank for BC is $1295=6^4-1$. The set is invariant under the cyclic shift, so the ranks for AC and AB are the same. Hence $N(6)\le48$. ∎

(For $d=5$ each joint party has 318 useful pairs, and 312 are necessary. The set was found by a local search over sets with cyclic symmetry. The search is not part of the proof.)

---

## 4. The windmill lemma

Let $A'=A_1\oplus A_2\oplus A_3$ and $C'=C_1\oplus C_2\oplus C_3$ be orthogonal sums of nonzero finite-dimensional spaces. Write $A_{12}=A_1\oplus A_2$, and so on. Assume
$$\dim A_1\le\dim C_{12},\quad \dim A_3\le\dim C_{23},\quad \dim C_3\le\dim A_{12},\quad \dim C_1\le\dim A_{23}. \tag{2}$$
The **windmill** $\Theta$ is the union of four tiles of vectors $a\otimes c$:

| Tile | Rectangle | Vectors |
|---|---|---|
| $T_1$ | $A_1\otimes C_{12}$ | $c$ runs over an orthonormal basis of $C_{12}$; each $c$ has its own $a\in A_1$ |
| $T_2$ | $A_{12}\otimes C_3$ | $a$ runs over an orthonormal basis of $A_{12}$; each $a$ has its own $c\in C_3$ |
| $T_3$ | $A_3\otimes C_{23}$ | $c$ runs over an orthonormal basis of $C_{23}$; each $c$ has its own $a\in A_3$ |
| $T_4$ | $A_{23}\otimes C_1$ | $a$ runs over an orthonormal basis of $A_{23}$; each $a$ has its own $c\in C_1$ |

The bases and the other vectors are the parameters. The rectangles are pairwise orthogonal, and orthogonal to the **centre** $A_2\otimes C_2$. So $\Theta$ is an orthogonal set, and it is orthogonal to the centre. Its size is
$$|\Theta|=\dim A'+\dim A_2+\dim C'+\dim C_2 .\tag{3}$$
The definition and (2) keep their form if we exchange the roles of $A$ and $C$ (exchange $T_1\leftrightarrow T_4$, $T_2\leftrightarrow T_3$, and the indices $1\leftrightarrow3$ on one side). So each statement below also holds with $A$ and $C$ exchanged.

**Lemma 1.** *For generic parameters the following holds.*

*(a) If $X$ is an operator on $C'$ with $X(c,c')=0$ for all distinct $a\otimes c,\ a'\otimes c'\in\Theta$ with $\langle a|a'\rangle\ne0$, then $X$ is a scalar.*

*(b) Let $\hat a\in A'$ be a nonzero vector (from a fixed finite list) and let $\ell$ be a linear or antilinear functional on $C'$ with $\ell(c)=0$ for all $a\otimes c\in\Theta$ with $\langle a|\hat a\rangle\neq0$. Then $\ell=0$ on $C_1$ and on $C_3$. If also the projection of $\hat a$ to $A_1\oplus A_3$ is not zero, then $\ell=0$ on $C'$.*

*Proof.* For generic parameters: the vectors $c$ of $T_2$ span $C_3$ and those of $T_4$ span $C_1$, by (2). Two vectors $a,a'$ from tiles whose $A$-spaces are not orthogonal satisfy $\langle a|a'\rangle\ne0$, except when both are members of the same orthonormal basis ($T_2$ or $T_4$).

(b) If $P_{A_1}\hat a\ne0$, generically all $a$ in $T_1$ satisfy $\langle a|\hat a\rangle\neq0$. So $\ell=0$ on a basis of $C_{12}$. If $P_{A_3}\hat a\ne0$, then $T_3$ gives $\ell=0$ on $C_{23}$ in the same way. If $P_{A_{12}}\hat a\ne0$, generically no basis vector in $T_2$ is orthogonal to $\hat a$, so $\ell=0$ on $C_3$. If $P_{A_{23}}\hat a\neq0$, $T_4$ gives $\ell=0$ on $C_1$. Since $\hat a\neq0$, one of $P_{A_1}\hat a,P_{A_{23}}\hat a$ is not zero, so $\ell=0$ on $C_1$. One of $P_{A_{12}}\hat a,P_{A_3}\hat a$ is not zero, so $\ell=0$ on $C_3$. The last claim follows from the first two sentences.

(a) $T_1$ alone: $X|_{C_{12}}$ is diagonal in the basis $(c_j)$ of $C_{12}$. $T_3$ alone: $X|_{C_{23}}$ is diagonal in the basis of $C_{23}$. $T_3$ against $T_4$ (common space $A_3$): $X(C_1,C_{23})=0$ and $X(C_{23},C_1)=0$. $T_1$ against $T_2$ (common space $A_1$): $X(C_{12},C_3)=X(C_3,C_{12})=0$. So $X|_{C_{12}}=\sum_j\xi_j|c_j\rangle\langle c_j|$ commutes with the projection $\Pi$ to $C_1$. This gives $(\xi_j-\xi_l)\langle c_j|\Pi|c_l\rangle=0$. Since $C_1,C_2\ne0$, generically $\langle c_j|\Pi|c_l\rangle\neq0$ for all $j\ne l$. So $X|_{C_{12}}$ is a scalar. In the same way $X|_{C_{23}}$ is a scalar. Both agree on $C_2\ne0$. All blocks between $C_1,C_2,C_3$ are zero. So $X$ is a scalar. ∎

---

## 5. The completion theorem

This theorem adds a few states to a set that is "good on a main part".

**Setting.** Each party's space is a main space plus extra levels: $A=H_A\oplus E_A$, $B=H_B\oplus E_B$, $C=H_C\oplus E_C$. Here $\dim H_A=\dim H_B=\dim H_C=D_0$ and $\dim E_A=\dim E_B=\dim E_C=e\geq1$, and each $E$ has a fixed orthonormal basis. We call its basis vectors $e_w$ **extra levels**. All $3e$ extra levels are put in one linear order. The first three are $z_0\in E_A$, $x_0\in E_B$, $y_0\in E_C$, in this order. For an extra level $w$ let $A'(w)$ be $A$ without the extra levels of A that come before $w$. Define $B'(w),C'(w)$ in the same way.

$S$ is a finite set of product states. A state **touches** $w$ if its local vector for the party of $w$ has a nonzero $e_w$-component.

For each $w$, say $w\in E_B$, we choose decompositions $A'(w)=A_1\oplus A_2\oplus A_3$ and $C'(w)=C_1\oplus C_2\oplus C_3$ as in Section 4 with (2). (For $w\in E_A$ and $w\in E_C$ use the other two parties in the same way. The two parties play symmetric roles.) Some levels $w\ne z_0,x_0,y_0$ are declared **filled**. For filled $w$ we require $A_2\subset H_A$, $C_2\subset H_C$, and we let $F_w=\{a\otimes e_w\otimes c\}$, where $a$ and $c$ run over orthonormal bases of $A_2$ and $C_2$. Let $F$ be the union of all $F_w$. Put $U_A(w)=A'(w)$ if $w$ is filled and $U_A(w)=A_1\oplus A_3$ if not. Define $U_B,U_C$ in the same way.

**Hypotheses.** We state (H2)–(H5) for the joint party BC. The same is required for AC and AB, with the parties renamed.

- **(H1)** $S$ is an orthogonal set. No state of $S$ touches $z_0,x_0,y_0$ or a filled level. If $i\in S$ touches $w\in E_B$, then the projections of $a_i$ to $A'(w)$ and of $c_i$ to $C'(w)$ lie in $A_2$ and $C_2$. (Same for $w\in E_A,E_C$.)
- **(H2)** For every $w\in E_B\cup E_C$: the vectors $w_i^Q:=P_{H_B}b_i\otimes P_{H_C}c_i$, taken over all $i\in S$ that do not touch $w$ and have $P_{U_A(w)}a_i\neq0$, span $Q:=H_B\otimes H_C$.
- **(H3)** For $w\neq w'$ in $E_B\cup E_C$: neither $A_1(w')$ nor $A_3(w')$ is orthogonal to $U_A(w)$.
- **(H4)** There is a set $\mathcal P_A$ of A-useful pairs of $S$ such that for each $\{i,j\}\in\mathcal P_A$ at least one of the following holds. Either $P_{H_B}b_i\perp P_{H_B}b_j$ and no level of $E_B$ is touched by both, or $P_{H_C}c_i\perp P_{H_C}c_j$ and no level of $E_C$ is touched by both.
- **(H5)** The only operators $Y$ on $Q$ with $Y(w_i^Q,w_j^Q)=0$ for all ordered pairs with $\{i,j\}\in\mathcal P_A$, and $Y(b\otimes c,b'\otimes c')=0$ for all distinct $e_z\otimes b\otimes c,\ e_z\otimes b'\otimes c'\in F_z$, $z\in E_A$ filled, are the scalars.
- **(H6)** There are orthonormal $h,h''\in H_A$ and a unit vector $h'\in H_B$ with: at $z_0$, $E_B\subset B_2$ and $E_C\subset C_2$; at $x_0$, $(E_A\ominus e_{z_0})\oplus\mathrm{span}(h,h'')\subset A_2$ and $E_C\subset C_2$; at $y_0$, $(E_A\ominus e_{z_0})\oplus\mathbb Ch''\subset A_2$ and $(E_B\ominus e_{x_0})\oplus\mathbb Ch'\subset B_2$.

**New states.** For each extra level $w$ let $J_w$ be the windmill of the chosen decomposition, with $e_w$ as the vector of the party of $w$. For example $J_w=\{a\otimes e_w\otimes c: a\otimes c\in\Theta(w)\}$ for $w\in E_B$. Let $J=\bigcup_wJ_w$. Let $K$ be the four **link states** (up to normalisation)
$$\kappa_\pm=(e_{z_0}\pm h)\otimes e_{x_0}\otimes e_{y_0},\qquad \kappa'_\pm=h''\otimes(e_{x_0}\pm h')\otimes e_{y_0}.$$

**Theorem 4.** *Under (H1)–(H6), $S\cup F\cup J\cup K$ is, for generic windmill parameters, an orthogonal set of product states that is strongest nonlocal in $A\otimes B\otimes C$.*

### 5.1 Orthogonality

- **$J_w$ and $J_{w'}$, same party:** $e_w\perp e_{w'}$. **Different parties**, $w$ before $w'$: the states of $J_{w'}$ have local vectors in spaces without $e_w$.
- **$F_w$ and $J_w$:** $F_w$ is in the centre of the windmill. **$F_w$ and $J_{w'}$ or $F_{w'}$, $w\ne w'$:** if the parties are equal, $e_w\perp e_{w'}$. If not, the vector of $F_w$ for the party of $w'$ is in $H$, so it is orthogonal to $e_{w'}$.
- **$S$ and $F_w$:** $S$ does not touch $w$. **$S$ and $J_w$:** a state of $S$ that does not touch $w$ is orthogonal to $e_w$. If it touches $w$, (H1) puts its projection in the centre, and the vectors of $J_w$ lie in $A'(w)$, $C'(w)$ and are orthogonal to the centre.
- **$K$ and $S$:** $S$ does not touch $x_0$ or $y_0$. **$K$ and $F$:** a filled level is none of $z_0,x_0,y_0$. If it is in $E_A$ or $E_B$, its $e_w$ is orthogonal to the A-vectors or B-vectors of $K$. If it is in $E_C$, $e_w\perp e_{y_0}$.
- **$K$ and $J_w$, $w\notin\{z_0,x_0,y_0\}$:** all vectors of $J_w$ are orthogonal to $e_{z_0},e_{x_0},e_{y_0}$ (these levels come first, or belong to the same party as $w$). If $w\in E_A$ or $w\in E_B$, the C-vector is orthogonal to $e_{y_0}$. If $w\in E_C$, the C-vector $e_w\perp e_{y_0}$.
- **$K$ and $J_{z_0}$:** $\kappa_\pm$ has BC-part $e_{x_0}\otimes e_{y_0}$ in the centre by (H6). $\kappa'_\pm$ has $h''\perp e_{z_0}$. **$K$ and $J_{x_0}$:** $J_{x_0}$ has A-vectors orthogonal to $e_{z_0}$. So only the projections $h\otimes e_{y_0}$ and $h''\otimes e_{y_0}$ matter, and both are in the centre. **$K$ and $J_{y_0}$:** the B-vectors of $J_{y_0}$ are orthogonal to $e_{x_0}$. So $\kappa_\pm$ is orthogonal to it. For $\kappa'_\pm$ only $h''\otimes h'$ matters, and it is in the centre.
- **Inside $K$:** $\kappa_+\perp\kappa_-$ and $\kappa'_+\perp\kappa'_-$ because $h,h'$ are unit vectors. $\kappa_\pm\perp\kappa'_\pm$ because $h''\perp e_{z_0},h$.

### 5.2 The joint party BC

Let $X$ be an operator on $B\otimes C$ that satisfies (1) for the whole set. We decompose
$$B\otimes C=Q\oplus\bigoplus_{x\in E_B}P_x\oplus\bigoplus_{y\in E_C}P_y,\qquad P_x=e_x\otimes C'(x),\quad P_y=B'(y)\otimes e_y .$$
This is an orthogonal decomposition: $e_x\otimes e_y$ is in exactly one of $P_x,P_y$, namely in the one whose level comes first.

**Step 1: $X|_{P_x}$ and $X|_{P_y}$ are scalars.** Two states of $J_x$ have the same B-vector $e_x$. Apply Lemma 1(a) to $J_x$ for $P_x$, and to $J_y$ for $P_y$.

**Step 2: the blocks of $X$ between different $P$'s are zero.** Take different $w,w'\in E_B\cup E_C$. Write $P_w=\{e_w\}\otimes G_w$ where $G_w$ is $C'(w)$ or $B'(w)$. Take $j'\in J_{w'}$ whose A-vector $a'$ satisfies $P_{U_A(w)}a'\ne0$. The states of $J_w$ (and $F_w$) are orthogonal to $j'$. So $X(e_w\otimes g,\cdot\,)$ vanishes on the BC-part of $j'$ for each $a\otimes g\in\Theta(w)$ with $\langle a|a'\rangle\ne0$. If $w$ is not filled, Lemma 1(b) with $\hat a=P_{A'(w)}a'$ shows that this holds for all $g\in G_w$. If $w$ is filled, Lemma 1(b) shows it for $g$ in the first and third part and, if $P_{A_1\oplus A_3}\hat a\neq0$, for all $g$. If $P_{A_1\oplus A_3}\hat a=0$, then $P_{A_2}\hat a\ne0$. So some basis vector $a$ of $A_2$ has $\langle a|\hat a\rangle\neq0$, and $F_w$ contains $a$ with every basis vector $g$ of the second part. So the statement holds for all $g\in G_w$ again. Finally, by (H3) all $a'$ in the tiles $T_1$ and $T_3$ of $J_{w'}$ satisfy $P_{U_A(w)}a'\neq0$ for generic parameters. Their partner vectors are bases of parts 12 and 23, so they span $G_{w'}$. Hence $X(P_w,P_{w'})=0$.

**Step 3: the blocks of $X$ between $P_w$ and $Q$ are zero.** Take $i\in S$ that does not touch $w$, with $P_{U_A(w)}a_i\ne0$. It is orthogonal to the states of $J_w,F_w$ through the party of $w$. As in Step 2, $X(e_w\otimes g,\,w_i^A)=0$ for all $g\in G_w$. Decompose $w_i^A$ into its components in $Q$ and in the $P$'s. The component in $Q$ is $w_i^Q$. The components in $P_{w'}$, $w'\neq w$, do not contribute by Step 2. The component in $P_w$ is zero, because $i$ does not touch $w$. So $X(e_w\otimes g,w_i^Q)=0$. By (H2) these $w_i^Q$ span $Q$. The adjoint blocks vanish in the same way.

**Step 4: $X|_Q$ is a scalar.** By Steps 1–3, $X=X_Q\oplus\bigoplus_w\xi_w1_{P_w}$. Let $\{i,j\}\in\mathcal P_A$. Then
$$0=X(w_i^A,w_j^A)=X_Q(w_i^Q,w_j^Q)+\sum_w\xi_w\langle P_{P_w}w_i^A|P_{P_w}w_j^A\rangle .$$
Assume the first case of (H4). Then the B-vectors have orthogonal components in $H_B$ and in each line $\mathbb Ce_x$. Each $P_w$ is a product of a subspace of $C$ or a line $\mathbb Ce_y$ with a B-space that is a line $\mathbb Ce_x$ or a sum of $H_B$ and some lines $\mathbb Ce_x$. So each term of the sum is zero. The second case is the same with C. So $X_Q(w_i^Q,w_j^Q)=0$. The states of $F_z$, $z\in E_A$, all have the A-vector $e_z$ and BC-parts in $Q$. So $X_Q$ satisfies both conditions of (H5) and $X_Q=\xi_Q1_Q$.

**Step 5: all scalars are equal.** The unknowns are now the $1+2e$ numbers $\xi_Q,\xi_x,\xi_y$. They satisfy the linear equations (1), with coefficients that are real-analytic in the parameters. By the remark in Section 2 it is enough to find *one* parameter point where the equations force all unknowns to be equal. (Steps 1–4 hold for generic parameters, and $\xi_Q=\xi_x=\xi_y$ is always a solution.) We use $J_{z_0}$. All its states have the A-vector $e_{z_0}$, so all its pairs are A-useful. Its windmill is in $B'(z_0)\otimes C'(z_0)=B\otimes C$.

- *Tile $T_2$, rectangle $B_{12}\otimes C_3$.* By (H6), $B_{12}\supset E_B$, so $B_{12}=E_B\oplus(B_{12}\cap H_B)$ and $C_3\subset H_C$. Also $B_1\subset H_B$, so $B_{12}\cap H_B\ne0$. Choose all C-vectors equal to one unit vector $\nu\in C_3$. Choose the basis of $B_{12}$ to be the discrete Fourier transform of an orthonormal basis of $B_{12}$ that is adapted to $E_B\oplus(B_{12}\cap H_B)$. The equations say that the operator $\sum_x\xi_x|e_x\rangle\langle e_x|+\xi_QP_{B_{12}\cap H_B}$ has zero off-diagonal entries in the Fourier basis. So all differences of its eigenvalue list have zero nontrivial Fourier coefficients, and the operator is a scalar. Hence $\xi_x=\xi_Q$ for all $x\in E_B$.
- *Tile $T_1$, rectangle $B_1\otimes C_{12}$.* Choose all B-vectors equal to one unit vector $\mu\in B_1\subset H_B$ and the Fourier basis in $C_{12}\supset E_C$. In the same way $\xi_y=\xi_Q$ for all $y\in E_C$. (Here $\mu\otimes e_y\in P_y$.)

So $X$ is a scalar.

### 5.3 The joint parties AC and AB

Steps 1–4 are the same after a renaming of the parties. Only Step 5 changes, because $z_0,x_0,y_0$ do not play symmetric roles.

**AC.** The pieces are $Q$, $P_z=e_z\otimes C'(z)$ and $P_y=A'(y)\otimes e_y$. All states of $J_{x_0}$ have the B-vector $e_{x_0}$. The windmill is in $(A\ominus e_{z_0})\otimes C$. By (H6), $A_2\supset E_A\ominus e_{z_0}$ and $C_2\supset E_C$, and so $A_1\subset H_A$, $C_3\subset H_C$. As above, $T_2$ gives $\xi_z=\xi_Q$ for $z\ne z_0$, and $T_1$ gives $\xi_y=\xi_Q$ for all $y$. For $z_0$ use the B-useful pair $\kappa_+,\kappa_-$: $X((e_{z_0}+h)\otimes e_{y_0},(e_{z_0}-h)\otimes e_{y_0})=\xi_{z_0}-\xi_{y_0}=0$, because $e_{z_0}\otimes e_{y_0}\in P_{z_0}$ and $h\otimes e_{y_0}\in P_{y_0}$.

**AB.** The pieces are $Q$, $P_z=e_z\otimes B'(z)$ and $P_x=A'(x)\otimes e_x$. All states of $J_{y_0}$ have the C-vector $e_{y_0}$. The windmill is in $(A\ominus e_{z_0})\otimes(B\ominus e_{x_0})$. As above $\xi_z=\xi_Q$ for $z\neq z_0$ and $\xi_x=\xi_Q$ for $x\ne x_0$. The C-useful pair $\kappa'_\pm$ gives $\xi_{x_0}=\xi_Q$, because $h''\otimes e_{x_0}\in P_{x_0}$ and $h''\otimes h'\in Q$. The C-useful pair $\kappa_\pm$ gives $\xi_{z_0}=\xi_{x_0}$, because $e_{z_0}\otimes e_{x_0}\in P_{z_0}$ and $h\otimes e_{x_0}\in P_{x_0}$. ∎

---

## 6. Proof of Theorem 3

Let $d\ge4$. Let $S$ be a strongest nonlocal set in $(\mathbb C^d)^{\otimes3}$ with $N(d)$ states. Take $H_A=H_B=H_C=\mathbb C^d$ and $e=1$. There are only the levels $z_0,x_0,y_0$, and none is filled.

Choose orthonormal $h,h''\in H_A$ and a unit $h'\in H_B$ in general position. Use these second parts: at $z_0$, $B_2=\mathbb Ce_{x_0}$, $C_2=\mathbb Ce_{y_0}$; at $x_0$, $A_2=\mathrm{span}(h,h'')$, $C_2=\mathbb Ce_{y_0}$; at $y_0$, $A_2=\mathbb Ch''$, $B_2=\mathbb Ch'$. In each case split the rest of each space generically into parts 1 and 3 with $\dim(\text{part }1)=\lfloor\cdot/2\rfloor$ and $\dim(\text{part }3)=\lceil\cdot/2\rceil$. The rests have dimensions $(d,d)$, $(d-2,d)$, $(d-1,d-1)$. All parts are nonzero because $d\ge4$, and (2) holds.

*Check of the hypotheses.* (H1), (H4) (with $\mathcal P$ all useful pairs) and (H6) are clear, because $S$ touches no extra level. For (H4) note that A-useful orthogonal states have $b_i\perp b_j$ or $c_i\perp c_j$. (H5) is the span test for $S$. (H2): the span test implies that the vectors $w_i$ span $Q$. (If $q\perp$ all $w_i$, then $|q\rangle\langle q|$ solves (1).) For generic $h,h'',h'$ no local vector of $S$ lies in $\mathrm{span}(h,h'')$ or is parallel to $h''$ or $h'$, since these are finitely many vectors and $d\ge3$. So all $i\in S$ are allowed in (H2). (H3): the spaces $U$ and the parts 1, 3 in $H$ are nonzero. A part 1 or 3 that is orthogonal to $U(w)$ lies in the second part of $w$. For generic choices this does not happen. (For A: $U_A(x_0)^\perp=\mathrm{span}(h,h'')$, $U_A(y_0)^\perp=\mathbb Ch''$. The parts at $x_0$ are orthogonal to $h''$. The parts at $y_0$ are generic subspaces of $h''^\perp$, so they are not equal to $\mathbb Ch$. For B: $U_B(z_0)=H_B$, $U_B(y_0)^\perp=\mathbb Ch'$, and a generic nonzero subspace of $H_B$ is not in $\mathbb Ch'$. For C: $U_C=H_C$ in both cases.)

By (3) the windmills have $2(d+1)+2$, $\;d+(d+1)+3$ and $2d+2$ states. With the 4 link states the number of new states is $(2d+4)+(2d+4)+(2d+2)+4=6d+14$. Theorem 4 gives $N(d+1)\le N(d)+6d+14$. For $d=6$: $48+50=98$. ∎

---

## 7. Proof of Theorem 2

We must show $\limsup N(d)/d^2\le\sqrt{3/2}$. Put $\beta=\sqrt{2/3}$ and $p_0=1-\beta\approx0.1835$. Then $1/\beta=\sqrt{3/2}$ and
$$p_0^2-2p_0+\tfrac13=0. \tag{4}$$

**Idea.** We build states in groups. A group of states spans a block $B_\beta\otimes C_\gamma$ but has $\sqrt{3/2}$ times more states than the dimension of the block. This excess allows one third of all pairs to be orthogonal for A, one third for B and one third for C, with almost no pair wasted. The colouring must be arranged so that the useful pairs still span each block of operators.

### 7.1 Parameters, types and groups

Fix $\varepsilon\in(0,\beta/4)$, a large prime $L$, a large integer $M$, and $r=\lfloor\sqrt{(\beta-2\varepsilon)M}\rfloor$. Let $q$ be an integer that will tend to infinity. Put $p=qr$ and $P=Mp$.

A **label** of party A is $\alpha=(\hat\alpha,\tilde\alpha)\in\mathbb Z_L\times\{1,\dots,M\}$. Labels $\beta,\gamma$ of B and C are the same kind of pairs. The main space is
$$H_A=\bigoplus_\alpha A_\alpha\cong\mathbb C^L\otimes\mathbb C^P,\qquad \dim A_\alpha=p,\qquad D_0=LMp=LMqr,$$
and in the same way for $H_B,H_C$. ($\mathbb C^L$ carries the first entry of the label.)

A **type** is a triple $s=(\alpha_s,\beta_s,\gamma_s)$ of labels with $\hat\alpha_s+\hat\beta_s+\hat\gamma_s=0$ in $\mathbb Z_L$. Let $\mathcal T$ be the set of types. $|\mathcal T|=L^2M^3$. The **zone** of $s$ is $\zeta(s)=(\hat\beta_s,\hat\gamma_s)\in\mathbb Z_L^2$. *Any two* of the three labels determine the zone. This is important below.

An **A-group** is a pair $g=(\beta,\gamma)$. It contains the $M$ types $(\alpha,\beta,\gamma)$ with $\hat\alpha=-\hat\beta-\hat\gamma$. Put $V_g=B_\beta\otimes C_\gamma$, so $\dim V_g=p^2=r^2q^2$ and $Q=\bigoplus_gV_g$. B-groups $(\alpha,\gamma)$ and C-groups $(\alpha,\beta)$ are defined in the same way. Each group lies in one zone.

Two zones are **good** for each other if $\hat\alpha,\hat\beta,\hat\gamma$ are *all* different between them. Otherwise the pair of zones is **bad**. (A zone with itself is bad.)

### 7.2 The colouring

We give each pair $\{s,t\}$ of different types a colour $\chi(s,t)\in\{A,B,C\}$ such that

- **(K1)** $\chi=A\Rightarrow\alpha_s\neq\alpha_t$, $\ \chi=B\Rightarrow\beta_s\ne\beta_t$, $\ \chi=C\Rightarrow\gamma_s\neq\gamma_t$;
- **(K2)** for any two A-groups $g,h$ in mutually good zones, one of them, say $g$, contains at least $r^2$ types $s$ such that $\#\{t\in h:\chi(s,t)\ne A\}\ge r^2$. The same holds for B-groups with colour B and for C-groups with colour C.

**Lemma 2.** *For given $\varepsilon,L$ and all large $M$, such a colouring exists.*

*Proof.* If the zones of $s,t$ are bad for each other, choose any colour allowed by (K1). One exists because $s\neq t$. Now consider pairs in mutually good zones. Each colour is allowed there. Fix a linear order of the zones. The **tail** of the pair is the type with the smaller zone. For two groups in mutually good zones all pairs between them have their tail in the same group, for all three kinds of groups.

Choose independent random variables as follows. For each tail type $s$ and each label value:
$\epsilon^1(s,\alpha)\in\{B,C\}$, $\epsilon^2(s,\beta)\in\{A,C\}$, $\epsilon^3(s,\gamma)\in\{A,B\}$, all uniform. Also coins $\zeta_A(s,\beta,\gamma)$, $\zeta_B(s,\alpha,\gamma)$, $\zeta_C(s,\alpha,\beta)$ that equal 1 with probability $\theta=4p_0\approx0.734$. For the pair with tail $s$ and other type $t=(\alpha,\beta,\gamma)$ define three events:

- event A: $\epsilon^2(s,\beta)=A$, $\epsilon^3(s,\gamma)=A$, $\zeta_A(s,\beta,\gamma)=1$;
- event B: $\epsilon^1(s,\alpha)=B$, $\epsilon^3(s,\gamma)=B$, $\zeta_B(s,\alpha,\gamma)=1$;
- event C: $\epsilon^1(s,\alpha)=C$, $\epsilon^2(s,\beta)=C$, $\zeta_C(s,\alpha,\beta)=1$.

Two of these events never happen together, because they need different values of a common $\epsilon$. If event $X$ happens, the colour is $X$. If no event happens, choose the colour independently with these probabilities, where $\eta=\frac{6p_0-1}{3(1-\theta)}\approx0.127$ and $p_1=1-p_0-\eta\approx0.690$:

| | $(\epsilon^1,\epsilon^2,\epsilon^3)$ | possible event | P(A) | P(B) | P(C) |
|---|---|---|---|---|---|
| 1 | $(B,A,A)$ | A | $p_0$ | $\eta$ | $p_1$ |
| 2 | $(C,A,A)$ | A | $p_0$ | $p_1$ | $\eta$ |
| 3 | $(B,A,B)$ | B | $\eta$ | $p_0$ | $p_1$ |
| 4 | $(C,A,B)$ | none | $1/3$ | $1/3$ | $1/3$ |
| 5 | $(B,C,A)$ | none | $1/3$ | $1/3$ | $1/3$ |
| 6 | $(C,C,A)$ | C | $\eta$ | $p_1$ | $p_0$ |
| 7 | $(B,C,B)$ | B | $p_1$ | $p_0$ | $\eta$ |
| 8 | $(C,C,B)$ | C | $p_1$ | $\eta$ | $p_0$ |

Fix a tail $s$ and an A-group $h=(\beta,\gamma)$ in a good zone. The $M$ types $t\in h$ differ in $\alpha$. Condition on $\epsilon^2(s,\beta),\epsilon^3(s,\gamma),\zeta_A(s,\beta,\gamma)$. If event A happens, it happens for all $t\in h$. We then call $s$ *inactive* on $h$. This has probability $\theta/4=p_0$. Assume that $s$ is active on $h$. Then the colours of $(s,t)$, $t\in h$, are independent, and each is A with probability exactly $p_0$:

- $(\epsilon^2,\epsilon^3)=(A,A)$, rows 1, 2: $\frac12(p_0+p_0)=p_0$;
- $(A,B)$, rows 3, 4: $\frac12\big((1-\theta)\eta+\frac13\big)=\frac12\big(\frac{6p_0-1}{3}+\frac13\big)=p_0$;
- $(C,A)$, rows 5, 6: the same value;
- $(C,B)$, rows 7, 8: $(1-\theta)p_1=(1-4p_0)(1-p_0)-\frac{6p_0-1}3=4p_0^2-7p_0+\frac43=p_0$, by (4).

The table gives the same four values for colour B with the variables $(\epsilon^1,\epsilon^3)$ (rows 3,7; 1,5; 4,8; 2,6), and for colour C with $(\epsilon^1,\epsilon^2)$ (rows 6,8; 5,7; 2,4; 1,3).

Call $s$ *good for $h$* if it is active and at least $(\beta-2\varepsilon)M$ of the $t\in h$ have colour $\ne A$. For active $s$ this number is a sum of $M$ independent indicators with mean $\beta M$. By Hoeffding's inequality $s$ is good with probability at least $\beta-e^{-2\varepsilon^2M}\ge\beta-\varepsilon$ for large $M$. For different $s$ in the tail group $g$ these events are independent, because all variables carry the index $s$. By Hoeffding's inequality again, fewer than $(\beta-2\varepsilon)M$ of the $M$ types $s\in g$ are good for $h$ with probability at most $e^{-2\varepsilon^2M}$. There are at most $3(LM)^4$ pairs of groups. For large $M$ the sum of the failure probabilities is below 1. Since $r^2\le(\beta-2\varepsilon)M$, (K2) holds with positive probability. ∎

From now on $\varepsilon,L,M,r,\chi$ are fixed, with $M$ so large that also $M-2\ge r^2$.

### 7.3 The set S

**Connector levels.** For each unordered pair $\{s,t\}$ with $\chi(s,t)\ne A$, and for each single type ($s=t$), take one extra level $e^A_{st}\in E_A$. Let $u_s^A$ be the normalised sum of all $e^A_{st}$ that carry the index $s$. Then for $s\ne t$
$$\langle u^A_s|u^A_t\rangle=0\iff\chi(s,t)=A, \tag{5}$$
and if $\chi(s,t)=A$, no level is touched by both $u^A_s$ and $u_t^A$. Define $u^B_s,u^C_s$ in the same way.

**States.** For each type $s$ choose generic linear isometries
$$W^A_s:\mathbb C^q\to A_{\alpha_s}\oplus\mathbb Cu^A_s,\quad W^B_s:\mathbb C^q\to B_{\beta_s}\oplus\mathbb Cu_s^B,\quad W_s^C:\mathbb C^q\to C_{\gamma_s}\oplus\mathbb Cu^C_s .$$
(These are parametrised by unitary groups.) With the standard basis $f_x$, $x\in\mathbb Z_q$, let
$$S=\{\,W^A_sf_x\otimes W^B_sf_y\otimes W^C_sf_{x+y}\;:\;s\in\mathcal T,\ x,y\in\mathbb Z_q\,\},\qquad |S|=L^2M^3q^2 .$$

**$S$ is orthogonal.** For one type, two different pairs $(x,y)$ differ in at least one of $x,y$, and $W^A_s,W^B_s$ are isometries. For two types with $\chi(s,t)=A$, (K1) gives $A_{\alpha_s}\perp A_{\alpha_t}$ and (5) gives $u^A_s\perp u^A_t$. The colours B and C are the same.

**Usefulness.** If $\chi(s,t)\neq A$, then for generic isometries *all* pairs $i\in s$, $j\in t$ are A-useful. Indeed $\langle a_i|a_j\rangle=m+n$, where $n$ is a product of $\langle u_s^A|u_t^A\rangle\neq0$ and two nonzero coefficients. If we multiply the $u_s^A$-component of $W_s^A$ by a phase, $n$ changes and $m$ does not. So $m+n$ is not identically zero.

**Spanning.** For generic isometries the following holds. *(G) For every A-group $h$ and every $r^2$ types $t\in h$, the vectors $w_j^Q=P_{H_B}b_j\otimes P_{H_C}c_j$, over all states $j$ of these types, span $V_h$.* To see this, it is enough to find one parameter point for each choice. Split $B_\beta$ and $C_\gamma$ into $r$ coordinate blocks of dimension $q$. Give the $r^2$ types the indices $(k,l)\in\{1,\dots,r\}^2$. Let $W^B$ and $W^C$ of type $(k,l)$ map $f_x$ to the $x$-th basis vector of block $k$ and block $l$. The map $(x,y)\mapsto(y,x+y)$ is a bijection of $\mathbb Z_q^2$. So type $(k,l)$ gives all product basis vectors of block$_k\otimes$block$_l$. The same holds for B-groups and C-groups, because $(x,y)\mapsto(x,x+y)$ and $(x,y)\mapsto(x,y)$ are bijections.

**Consequence.** *Let $Y$ be an operator on $Q$ with $Y(w_i^Q,w_j^Q)=0$ for all $i\in s,\ j\in t$ (both orders) with $\chi(s,t)\neq A$ and $s,t$ in mutually good zones. Then $Y(V_g,V_h)=0$ for all A-groups $g,h$ in mutually good zones.* Proof: by (K2) we may assume that $g$ contains $r^2$ types $s$, each with $r^2$ types $t\in h$ of colour $\ne A$. Fix a state $i$ of such an $s$. By (G) for $h$, $Y(w_i^Q,\cdot)=0$ on $V_h$. By (G) for $g$, these $w_i^Q$ span $V_g$. The order $(h,g)$ is the same. $\qquad(6)$

### 7.4 The filled levels

It remains to control $Y$ on pairs of bad zones. Write $H_B=\mathbb C^L\otimes\mathbb C^P$ and $H_C=\mathbb C^L\otimes\mathbb C^P$. Let $\omega=e^{2\pi i/L}$ and let $\chi_\kappa=L^{-1/2}\sum_{\hat\beta}\omega^{\kappa\hat\beta}e_{\hat\beta}\in\mathbb C^L$ be the Fourier basis.

*A set of differences.* Let $w_*=\lceil\sqrt L\rceil$ and $\mathcal D=\{0,1,\dots,2w_*-1\}\cup\{jw_*:1\le j\le\lceil L/w_*\rceil+1\}\subset\mathbb Z_L$. Then $|\mathcal D|\le3\sqrt L+4$. Each $m\neq0$ in $\mathbb Z_L$ is a difference $\lambda-\kappa$, $\lambda,\kappa\in\mathcal D$, with at least two different values of $\lambda$. Indeed, represent $m$ by an integer in $[1,L-1]$ and write $m=jw_*-i$ with $0\le i<w_*$ and $1\le j\le\lceil L/w_*\rceil$. Take $(\lambda,\kappa)=(jw_*,i)$ and $((j+1)w_*,i+w_*)$.

*Zone sets.* Split $\mathbb Z_L$ into four sets of nearly equal size. The six unions of two of them are $\Gamma_1,\dots,\Gamma_6$. Each pair of elements of $\mathbb Z_L$ is in some $\Gamma_\mu$, and $|\Gamma_\mu|\le L/2+2$.

*Levels.* For each party take 12 filled levels. For $z\in E_A$ the centre $B_2\otimes C_2$ and the product basis of $F_z$ are, for $\mu=1,\dots,6$:

- $F^{1,\mu}$: $\ b=\chi_\kappa\otimes e_y$ ($\kappa\in\mathcal D$, $y\le P$), $\ c=e_{\hat\gamma}\otimes e_{y'}$ ($\hat\gamma\in\Gamma_\mu$, $y'\le P$);
- $F^{2,\mu}$: $\ b=e_{\hat\beta}\otimes f_y$ ($\hat\beta\in\Gamma_\mu$), $\ c=\chi_\kappa\otimes f_{y'}$ ($\kappa\in\mathcal D$), where $(f_y)$ is the Fourier basis of $\mathbb C^P$.

For the other parties use the same sets with the names changed.

**Lemma 3.** *Let $Y$ be an operator on $Q$ with $Y(V_g,V_h)=0$ for all $g,h$ in mutually good zones, and $Y(v,v')=0$ for any two different vectors $v,v'$ of the same $F^{1,\mu}$ or $F^{2,\mu}$. Then $Y$ is a scalar.*

*Proof.* Write $Y$ as blocks $Y_{(\hat\beta,\hat\gamma),(\hat\beta',\hat\gamma')}$, which are operators on $\mathbb C^P\otimes\mathbb C^P$. A block can be nonzero only if $\hat\beta=\hat\beta'$ or $\hat\gamma=\hat\gamma'$ or $\hat\beta+\hat\gamma=\hat\beta'+\hat\gamma'$.

(i) *Blocks with $\hat\gamma\ne\hat\gamma'$ are zero.* Take $\mu$ with $\hat\gamma,\hat\gamma'\in\Gamma_\mu$ and put $\delta=\hat\gamma-\hat\gamma'\ne0$. The nonzero blocks have $\hat\beta'=\hat\beta$ or $\hat\beta'=\hat\beta+\delta$. Put $Z_\tau(m)=\sum_{\hat\beta}\omega^{m\hat\beta}Y_{(\hat\beta,\hat\gamma),(\hat\beta+\tau,\hat\gamma')}$ for $\tau\in\{0,\delta\}$. The vectors in $F^{1,\mu}$ with $\hat\gamma$ and with $\hat\gamma'$ are different, so all their equations hold. They say, for all $\kappa,\lambda\in\mathcal D$, that $Z_0(\lambda-\kappa)+\omega^{\lambda\delta}Z_\delta(\lambda-\kappa)=0$. For each $m\in\mathbb Z_L$ there are two values $\lambda\neq\lambda'$ with $\lambda-m,\lambda'-m\in\mathcal D$. (For $m=0$ take any two.) Since $L$ is prime, $\omega^{\lambda\delta}\ne\omega^{\lambda'\delta}$. So $Z_0(m)=Z_\delta(m)=0$ for all $m$. By Fourier inversion the blocks are zero.

(ii) *Blocks with $\hat\beta\neq\hat\beta'$ are zero.* The same proof with $F^{2,\mu}$.

(iii) Only the blocks $Y_{\hat\beta\hat\gamma}:=Y_{(\hat\beta,\hat\gamma),(\hat\beta,\hat\gamma)}$ are left. $F^{1,\mu}$ with $\hat\gamma=\hat\gamma'$ and $\kappa\ne\lambda$ gives $\sum_{\hat\beta}\omega^{m\hat\beta}Y_{\hat\beta\hat\gamma}=0$ for all $m\ne0$. So $Y_{\hat\beta\hat\gamma}$ does not depend on $\hat\beta$. With $\kappa=\lambda$ we get that $Y_{\hat\beta\hat\gamma}$ is diagonal in the basis $e_y\otimes e_{y'}$. In the same way $F^{2,\mu}$ shows that it does not depend on $\hat\gamma$ and is diagonal in the basis $f_y\otimes f_{y'}$. An operator $\sum\phi(y,y')|e_ye_{y'}\rangle\langle e_ye_{y'}|$ has entries $P^{-2}\hat\phi(\cdot)$ in the Fourier basis, where $\hat\phi$ is taken at the index difference. They vanish off the diagonal only if $\phi$ is constant. So $Y$ is a scalar. ∎

### 7.5 The decompositions and the hypotheses of Theorem 4

$E_A$ consists of $z_0$, the 12 filled levels, the connector levels, and **dummy** levels. Dummy levels are touched by no state of $S$. $E_B,E_C$ are built in the same way. Their number is chosen so that all three have the same dimension $e$. The smallest possible value is $e_{\min}\leq13+\frac12|\mathcal T|(|\mathcal T|+1)$, and each $e\ge e_{\min}$ is possible. Note that $e_{\min}$ does not depend on $q$. We always take $q$ so large that $P\ge e$. The order of the levels is $z_0,x_0,y_0$, then any order.

We describe the parts for $w\in E_B$ (parties A and C). $E'_A,E'_C$ are the extra levels in $A'(w),C'(w)$.

- **$w$ not filled.** $A_2=E'_A\oplus A_2^H$ and $C_2=E'_C\oplus C_2^H$ with coordinate subspaces $A_2^H\subset H_A$, $C_2^H\subset H_C$ of *equal* dimension $m$. For a connector $w=e^B_{st}$, $A_2^H$ is a sum of two label blocks that contains $A_{\alpha_s}$ and $A_{\alpha_t}$. $C_2^H$ is a sum of two blocks that contains $C_{\gamma_s},C_{\gamma_t}$. So $m=2p$. For $x_0$: $m=2$, and $A_2^H=\mathrm{span}(h,h'')$ with two fixed coordinate vectors $h,h''$ of $H_A$. For all other unfilled levels $m=1$. At $y_0$ take $A_2^H=\mathbb Ch''$ and $B_2^H=\mathbb Ch'$ with a coordinate vector $h'$ of $H_B$. The remaining $D_0-m$ coordinates of $H_A$ are split into $A_1,A_3$ of dimensions $\lfloor\frac{D_0-m}2\rfloor,\lceil\frac{D_0-m}2\rceil$, and in the same way for $H_C$. Condition (2) holds, because $\lceil\frac{D_0-m}2\rceil\le\lfloor\frac{D_0-m}2\rfloor+m$.
- **$w$ filled.** $A_2,C_2\subset H$ are the centre from 7.4. One of them is $\mathrm{span}\{\chi_\kappa:\kappa\in\mathcal D\}\otimes\mathbb C^P$. The other is $\mathbb C^{\Gamma_\mu}\otimes\mathbb C^P$. Let $\delta P$ and $gP$ be their dimensions, $\delta=|\mathcal D|$, $g=|\Gamma_\mu|$. The complement of the first in $H$ is spanned by $\chi_\kappa\otimes\mathbb C^P$, $\kappa\notin\mathcal D$. Split these $L-\delta$ indices into $\lfloor\cdot/2\rfloor$ for part 1 and $\lceil\cdot/2\rceil$ for part 3. Split the $L-g$ zones outside $\Gamma_\mu$ in the same way. Add $E'_A$ to $A_1$ and $E'_C$ to $C_1$. Since $e\le P$, (2) follows from
 $\frac{L-\delta}2+1\le\frac{L-g}2-\frac12+g$, $\ \frac{L-\delta+1}2\le\frac{L-g}2+g$, $\ \frac{L-g+1}2\le\frac{L-\delta-1}2+\delta$, $\ \frac{L-g}2+1\le\frac{L-\delta}2+\delta$, which are true for large $L$, because $g,\delta\geq3$. The same inequalities cover the case with A and C exchanged.

**Check of the hypotheses** (for BC; the others are the same).

- **(H1)** $S$ is orthogonal and does not touch $z_0,x_0,y_0$ or filled levels. The level $e^B_{st}$ is touched only by the types $s,t$. Their A-vectors are in $A_{\alpha}\oplus E_A$ with $\alpha\in\{\alpha_s,\alpha_t\}$, so the projection to $A'(w)$ is in $A_2$. The same holds for C.
- **(H2)** Let $w\in E_B\cup E_C$. If $w$ is a connector of types $s,t$ (for B or C), then $U_A(w)$ is the sum of all label blocks of $H_A$ except two, and these two contain the labels of $s,t$. Each A-group has $M$ types with different labels $\alpha$. So at least $M-2\ge r^2$ of its types have their block in $U_A(w)$ and do not touch $w$. Their $a_i$ have nonzero $H_A$-components for generic isometries. By (G) the $w_i^Q$ span each $V_h$. If $w$ is not a connector, $S$ does not touch it. If it is filled, $U_A(w)=A'(w)\ni P_{H_A}a_i\neq0$. If not, $U_A(w)$ is $H_A$ without at most two coordinates, and $P_{U_A(w)}a_i\neq0$ for generic isometries, because $p\ge3$.
- **(H3)** For unfilled $w$ the orthogonal complement of $U_A(w)$ in $H_A$ has dimension at most $2p$. For filled $w$, $U_A(w)\supset H_A$. For all $w'$, the spaces $A_1(w')\cap H_A$ and $A_3(w')\cap H_A$ have dimension larger than $2p$ if $L$ is large. So they are not orthogonal to $U_A(w)$.
- **(H4)** $\mathcal P_A$ is the set of pairs $i\in s,j\in t$ with $\chi(s,t)\ne A$ and $s,t$ in mutually good zones. If $\chi(s,t)=B$, then $B_{\beta_s}\perp B_{\beta_t}$, and $u^B_s,u^B_t$ touch no common level. If $\chi(s,t)=C$, the same holds for C.
- **(H5)** is (6) together with Lemma 3.
- **(H6)** holds by the choice of the parts.

So Theorem 4 applies. $S\cup F\cup J\cup K$ is a strongest nonlocal set in $(\mathbb C^d)^{\otimes3}$ with $d=LMqr+e$.

### 7.6 The count

Given $d$ large, take $q=\lfloor(d-e_{\min})/(LMr)\rfloor$ and $e=d-LMqr$. Then $e_{\min}\le e<e_{\min}+LMr$, so $e$ is bounded and $P=Mqr\ge e$ for large $d$. Every large $d$ is covered. The number of states is

- $|S|=L^2M^3q^2\le\dfrac M{r^2}\,d^2$, because $d\geq LMqr$;
- $|F|\le36\cdot|\mathcal D|P\cdot\max_\mu|\Gamma_\mu|P\le36\,(3\sqrt L+4)(\tfrac L2+2)\,\dfrac{d^2}{L^2}$, because $d\ge LP$;
- $|J|\le3e\cdot4d$ by (3), and $|K|=4$.

So
$$\limsup_{d\to\infty}\frac{N(d)}{d^2}\le\frac M{r^2}+\frac{36(3\sqrt L+4)(L/2+2)}{L^2}.$$
Let $M\to\infty$. Then $M/r^2\to1/(\beta-2\varepsilon)$. Then let $L\to\infty$ through the primes and $\varepsilon\to0$. The right side tends to $1/\beta=\sqrt{3/2}$. With $N(d)\ge L(d)=\sqrt{3/2}\,d^2+O(1)$ this proves Theorem 2. ∎

---

## 8. Scope and remarks

- **Proved:** $N(5)=32$ (the bound is reached in the first open case); $45\le N(6)\le48$; $N(d)=(1+o(1))L(d)$; $N(d+1)\le N(d)+6d+14$ for $d\ge4$.
- **Open:** whether $N(d)=L(d)$ for each $d\ge6$. The next open case is $d=6$: are 45, 46 or 47 states enough? Searches at 45 states that ran for up to about 25 minutes per seed reached rank 1222 of 1295 at best. This is not evidence that 45 is impossible. A value of $d$ with $N(d)>L(d)$ is not excluded by anything here. Theorem 2 shows that a difference $N(d)-L(d)$, if it exists, is $o(d^2)$.
- **Consequence for the cost of no entanglement.** With entangled states the minimum is $d^2+1$, as stated in the problem (its source [5]). So the ratio of the two minima tends to exactly $\sqrt{3/2}$.
- **Not peer reviewed.**

## 9. Reference

1. M.-S. Li and Y.-L. Wang, *Bounds on the smallest sets of quantum states with special quantum nonlocality*, Quantum **7**, 1101 (2023), [arXiv:2202.09034](https://arxiv.org/abs/2202.09034). Used only for the origin of the span test. A proof is given in Section 2.

The problem statement (issue #12944 and its `sources.md`) is the source of the lower bound $L(d)$, of the values $N(3)=12$, $N(4)=21$, and of the comparison figures $6d^2-18d+24$ and $d^2+1$.
