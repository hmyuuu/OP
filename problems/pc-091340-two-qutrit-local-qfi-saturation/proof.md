# Two qutrits always reach the quantum precision limit without communication

**Problem.** OP-0075, issue [#12580](https://github.com/OpenRSI-Foundation/physics-commons/issues/12580).

**Status: FULL SOLUTION. The answer is YES.** The proof covers every pair of orthogonal vectors $\psi,\phi\in\mathbb C^3\otimes\mathbb C^3$. It uses no genericity assumption and no numerical input.

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

---

## 1. Results

All local measurements (LMs) below are rank-one. The limit rule of the problem statement is used for the Fisher information.

**Theorem 1 (two qutrits).** Let $|\psi_\theta\rangle\in\mathbb C^3\otimes\mathbb C^3$ be normalized and $C^1$ in $\theta$, with $F_Q(\theta_0)>0$. Then an LM without communication reaches the quantum limit at $\theta_0$. Alice can use a projective measurement (3 outcomes). Bob needs at most 6 outcomes. The roles of Alice and Bob can be exchanged.

Theorem 1 is a special case of a statement about operators.

**Theorem 2 (qutrit + qudit).** Let $d\ge2$. Let $W$ be any Hermitian operator on $\mathbb C^3\otimes\mathbb C^d$ with $\mathrm{Tr}\,W=0$. Then there are an orthonormal basis $e_1,e_2,e_3$ of $\mathbb C^3$ and finitely many vectors $f_1,\dots,f_l\in\mathbb C^d$ with

$$\sum_j|f_j\rangle\langle f_j|=1,\qquad \langle e_if_j|W|e_if_j\rangle=0\quad\text{for all }i,j .$$

One can take $l\le d^2-3$ if $d\ge3$, and $l=2$ if $d=2$. The vector $e_1$ can be any unit vector with $\langle e_1|\mathrm{Tr}_BW|e_1\rangle=0$.

**Corollary 3.** Every pure state of a qutrit and a qudit, of any finite dimension $d\ge2$, with $F_Q(\theta_0)>0$ has an LM that reaches the quantum limit.

**What is not claimed.**
- The smallest sufficient number of Bob outcomes for two qutrits is not determined. Projective LMs fail for some states [1]. So the smallest $l$ that works for all states, with Alice projective, is 4, 5 or 6.
- Systems with both local dimensions at least 4 are not treated.
- The "strict rule" of [1] (Eq. 23 there) also demands $D=0$ whenever $C=0$. The problem uses the limit instead. Under the strict rule some two-qubit states already fail [1].

**Idea of the proof.** Fix Alice's basis. Bob then faces three traceless Hermitian matrices $L_1,L_2,L_3$. Bob's POVM can fail to exist. But then the triple $(L_1,L_2,L_3)$ carries a sign $\pm1$. The sign cannot change along a continuous path of failing triples. It flips when two of Alice's outcomes are exchanged. Alice can exchange two outcomes by a continuous path that keeps all the $L_i$ traceless. So Bob's POVM must exist somewhere on this path.

---

## 2. Reduction to an algebraic condition

Write $\partial_\theta|\psi_\theta\rangle=i\alpha|\psi\rangle+|\phi\rangle$ at $\theta_0$, with $\alpha$ real and $\langle\psi|\phi\rangle=0$. Then $F_Q=4\langle\phi|\phi\rangle$, so $\phi\ne0$.

For a rank-one outcome put $C=\langle ef|\psi\rangle$, $D=\langle ef|\phi\rangle$ and $c(\theta)=\langle ef|\psi_\theta\rangle$. The Fisher term is $4[\mathrm{Re}(\bar c\,c')]^2/|c|^2$, and it is taken as 0 where $c=0$. Completeness gives $\sum|D|^2=\langle\phi|\phi\rangle$.

**Lemma 1.** If $\mathrm{Im}(\bar CD)=0$ for all outcomes, then the classical Fisher information tends to $F_Q$.

*Proof.* We show that every term tends to $4|D|^2$.
- $C\neq0$: the limit is $4[\mathrm{Re}(\bar C(i\alpha C+D))]^2/|C|^2=4[\mathrm{Re}(\bar CD)]^2/|C|^2=4|D|^2$.
- $C=0$, $D\ne0$: with $\delta=\theta-\theta_0$ we have $c=D\delta+o(\delta)$ and $c'\to D$. The limit is $4|D|^2$.
- $C=D=0$: the term is at most $4|c'|^2\to0$. ∎

(The converse also holds [1,2]. It is not needed.)

Now $\bar CD=\langle ef|\phi\rangle\langle\psi|ef\rangle$. So $\mathrm{Im}(\bar CD)=\langle ef|W|ef\rangle$ with

$$W=\frac{|\phi\rangle\langle\psi|-|\psi\rangle\langle\phi|}{2i},\qquad W=W^\dagger,\qquad \mathrm{Tr}\,W=\mathrm{Im}\langle\psi|\phi\rangle=0 .$$

**Hence Theorem 2 with $d=3$ implies Theorem 1, and Theorem 2 implies Corollary 3.** The exchange of roles follows by applying Theorem 2 to the swapped state.

---

## 3. Notation for Bob's problem

For an orthonormal basis $e=(e_1,e_2,e_3)$ of Alice put $L_i=\langle e_i|W|e_i\rangle$ (partial expectation). This is a Hermitian $d\times d$ matrix. Let $M_A=\mathrm{Tr}_BW$. Then $\mathrm{Tr}M_A=0$ and $\mathrm{Tr}L_i=\langle e_i|M_A|e_i\rangle$.

From now on a **triple** $\mathbf L=(L_1,L_2,L_3)$ means three *traceless* Hermitian $d\times d$ matrices. Write $X(f)=\langle f|X|f\rangle$. Define

$$S(\mathbf L)=\{f\in\mathbb C^d:\ \|f\|=1,\ L_1(f)=L_2(f)=L_3(f)=0\}.$$

The triple is **solvable** if $1=\sum_jw_j|f_j\rangle\langle f_j|$ for finitely many $w_j>0$ and $f_j\in S(\mathbf L)$. The vectors $\sqrt{w_j}f_j$ are then the POVM that Theorem 2 needs.

**Separators.** The set $S(\mathbf L)$ is compact. Suppose that $\mathbf L$ is not solvable. Then $1/d$ is not in the compact convex hull of $\{|f\rangle\langle f|:f\in S(\mathbf L)\}$. The separation theorem gives a Hermitian $Q'$ with $Q'(f)<\mathrm{Tr}(Q')/d$ on $S(\mathbf L)$. Subtract the trace part. So there is a **separator**: a traceless Hermitian $Q$ with

$$Q(f)<0\quad\text{for all }f\in S(\mathbf L).$$

(If $S(\mathbf L)$ is empty, every traceless $Q$ is a separator.) For a separator $Q$ define the compact convex set of density matrices

$$K(\mathbf L,Q)=\{\rho\ge0:\ \mathrm{Tr}\rho=1,\ \mathrm{Tr}\rho L_i=0\ (i=1,2,3),\ \mathrm{Tr}\rho Q\ge0\}.$$

It contains $1/d$, because all four matrices are traceless.

---

## 4. Lemmas

**Lemma 2 (small rank).** Let $D\neq\emptyset$ be the set of density matrices $\rho$ with $m$ conditions $\mathrm{Tr}\rho X_j=0$ and $n$ conditions $\mathrm{Tr}\rho Y_k\ge0$. Then $D$ contains an element of rank $r$ with $r^2\le1+m+n$.

*Proof.* $D$ is compact and convex, so it has an extreme point $\rho$. Let $H$ be its support and $r=\dim H$. The real space $\mathrm{Herm}(H)$ has dimension $r^2$. If $r^2>1+m+n$, there is $X\ne0$ in $\mathrm{Herm}(H)$ with $\mathrm{Tr}X=\mathrm{Tr}XX_j=\mathrm{Tr}XY_k=0$ for all $j,k$. Then $\rho\pm\varepsilon X\in D$ for small $\varepsilon>0$. So $\rho$ is not extreme. ∎

**Corollary (zero diagonal).** Let $X,X'$ be traceless Hermitian on $\mathbb C^n$. There is an orthonormal basis in which both have zero diagonal.

*Proof.* The set $D$ with $\mathrm{Tr}\rho X=\mathrm{Tr}\rho X'=0$ contains $1/n$. Lemma 2 gives $r^2\le3$, so $r=1$. This is a unit vector $g$ with $X(g)=X'(g)=0$. The blocks of $X,X'$ on $g^\perp$ are traceless. Repeat. ∎

**The sign.** Let $H\subset\mathbb C^d$ have dimension 2, with orthonormal basis $h_1,h_2$. Let $\sigma_1,\sigma_2,\sigma_3$ be the Pauli matrices in this basis. Put

$$\Delta_{\mathbf L}(H)=\det\bigl[\mathrm{Tr}(L_i|_H\,\sigma_k)\bigr]_{i,k=1}^3 ,$$

where $L_i|_H$ is the $2\times2$ compression to $H$. A unitary change of basis rotates $(\sigma_1,\sigma_2,\sigma_3)$ by an element of $SO(3)$. So $\Delta_{\mathbf L}(H)$ depends only on $H$ and $\mathbf L$. It is continuous in both.

**Lemma 3 (nondegeneracy).** Let $Q$ be a separator of $\mathbf L$ and $\rho\in K(\mathbf L,Q)$. Then $\mathrm{rank}\,\rho\ge2$. If $\mathrm{rank}\,\rho=2$ and $H$ is the support of $\rho$, then $\Delta_{\mathbf L}(H)\ne0$, and $\rho$ is the only element of $K(\mathbf L,Q)$ supported in $H$.

*Proof.* If $\rho=|f\rangle\langle f|$, then $f\in S(\mathbf L)$ and $Q(f)\ge0$. This is a contradiction.

Let the rank be 2. Suppose that $\Delta_{\mathbf L}(H)=0$. Then some real combination $X=\sum_k x_k\sigma_k\neq0$ on $H$ has $\mathrm{Tr}XL_i=0$ for $i=1,2,3$. Also $\mathrm{Tr}X=0$. Replace $X$ by $-X$ if necessary, so that $\mathrm{Tr}XQ\ge0$. Since $X$ is traceless and nonzero, it has a negative eigenvalue. So there is a largest $t>0$ with $\rho+tX\ge0$. At this $t$ the matrix $\rho+tX$ is in $K(\mathbf L,Q)$ and has rank 1. This contradicts the first part.

If $\rho'\ne\rho$ is another element supported in $H$, then $X=\rho'-\rho$ is a nonzero traceless matrix on $H$ with $\mathrm{Tr}XL_i=0$. So $\Delta_{\mathbf L}(H)=0$, a contradiction. ∎

For $\rho\in K(\mathbf L,Q)$ of rank 2 with support $H$, let $s(\rho)=\mathrm{sign}\,\Delta_{\mathbf L}(H)\in\{1,-1\}$.

**Lemma 4 (constancy).** Let $Q$ be a separator of $\mathbf L$. Then $s$ takes the same value on all rank-two elements of $K(\mathbf L,Q)$.

*Proof for $d=2$.* By Lemma 3 there is only one such element.

*Proof for $d=3$.* Let $V$ be the real space of traceless Hermitian $X$ with $\mathrm{Tr}XL_i=0$ for $i=1,2,3$. Then $\dim V\ge8-3=5$. Let $\mathcal B$ be the set of density matrices in $1/3+V$. It is a compact convex set. The point $1/3$ is in its interior relative to $1/3+V$. The relative boundary of $\mathcal B$ is the set of its singular elements. For each unit vector $v\in V$ the ray $1/3+tv$ meets the boundary at exactly one $t=\tau(v)>0$, and $\tau$ is continuous. So $v\mapsto1/3+\tau(v)v$ is a homeomorphism from the unit sphere of $V$ onto the set of singular elements of $\mathcal B$.

Since $\mathrm{Tr}Q=0$, we have $\mathrm{Tr}[(1/3+\tau(v)v)Q]=\tau(v)\,\mathrm{Tr}(vQ)$. So the singular elements of $K(\mathbf L,Q)$ correspond to the unit vectors $v$ with $\mathrm{Tr}(vQ)\ge0$. This is a closed hemisphere, or the whole sphere. Both are connected, because $\dim V\ge2$.

A singular element of $K(\mathbf L,Q)$ has rank exactly 2 by Lemma 3. So the set of rank-two elements is connected. On this set the support $H$ is a continuous function of $\rho$, and $\Delta_{\mathbf L}(H)$ is continuous and never zero. So its sign is constant. ∎

(The proof for $d\ge4$ is in Section 6. It is not needed for two qutrits.)

**Lemma 5 (the sign belongs to the triple).** Let $\mathbf L$ be not solvable. Then the value of $s$ is the same for all separators. Call it $\mathrm{sgn}(\mathbf L)$.

*Proof.* The value exists for each separator $Q$: Lemma 2 with $m=3$, $n=1$ gives an element of $K(\mathbf L,Q)$ with $r^2\le5$, so $r\le2$, and Lemma 3 gives $r=2$. Let $Q_0,Q_1$ be two separators. The set $K(\mathbf L,Q_0)\cap K(\mathbf L,Q_1)$ contains $1/d$. Lemma 2 with $m=3$, $n=2$ gives an element with $r^2\le6$, so again $r=2$. This element has one sign and belongs to both sets. Use Lemma 4. ∎

**Lemma 6 (local constancy).** Let $\mathbf L^{(n)}\to\mathbf L$, where all these triples are not solvable. Then $\mathrm{sgn}(\mathbf L^{(n)})=\mathrm{sgn}(\mathbf L)$ for all large $n$.

*Proof.* Let $Q$ be a separator of $\mathbf L$. Then $Q$ is a separator of $\mathbf L^{(n)}$ for all large $n$. Otherwise there are, for infinitely many $n$, vectors $f_n\in S(\mathbf L^{(n)})$ with $Q(f_n)\ge0$. A limit point $f$ is in $S(\mathbf L)$ and has $Q(f)\ge0$, a contradiction.

Suppose that the claim is false. Pass to a subsequence with $\mathrm{sgn}(\mathbf L^{(n)})=-\mathrm{sgn}(\mathbf L)$. Choose rank-two $\rho_n\in K(\mathbf L^{(n)},Q)$ with supports $H_n$. Pass to a subsequence with $\rho_n\to\rho$ and $H_n\to H$. Then $\rho\in K(\mathbf L,Q)$ and $\rho$ is supported in $H$. By Lemma 3 its rank is 2, so $H$ is its support and $\Delta_{\mathbf L}(H)\neq0$. But $\Delta_{\mathbf L^{(n)}}(H_n)\to\Delta_{\mathbf L}(H)$. So the signs agree for large $n$, a contradiction. ∎

**Lemma 7 (swap).** If $\mathbf L=(L_1,L_2,L_3)$ is not solvable, then $\mathbf L'=(L_1,L_3,L_2)$ is not solvable and $\mathrm{sgn}(\mathbf L')=-\mathrm{sgn}(\mathbf L)$.

*Proof.* $S(\mathbf L')=S(\mathbf L)$. The separators and the sets $K$ are the same. The determinant $\Delta$ changes sign, because two rows are exchanged. ∎

---

## 5. Proof of Theorem 2

**Step 1: Alice's path.** Since $\mathrm{Tr}M_A=0$, there is a unit vector $e_1$ with $\langle e_1|M_A|e_1\rangle=0$. Fix any such $e_1$. The block of $M_A$ on $e_1^\perp$ is a traceless $2\times2$ matrix. By the corollary of Lemma 2 there is an orthonormal basis $e_2,e_3$ of $e_1^\perp$ in which this block has zero diagonal. Multiply $e_3$ by a phase, so that $\langle e_2|M_A|e_3\rangle$ is purely imaginary. For $t\in[0,\pi/2]$ let

$$e_1(t)=e_1,\qquad e_2(t)=\cos t\,e_2+\sin t\,e_3,\qquad e_3(t)=-\sin t\,e_2+\cos t\,e_3 .$$

This is an orthonormal basis for every $t$. Also

$$\langle e_2(t)|M_A|e_2(t)\rangle=\sin2t\ \mathrm{Re}\langle e_2|M_A|e_3\rangle=0,\qquad \langle e_3(t)|M_A|e_3(t)\rangle=-\sin2t\ \mathrm{Re}\langle e_2|M_A|e_3\rangle=0 .$$

So $L_i(t)=\langle e_i(t)|W|e_i(t)\rangle$ is traceless for all $i$ and $t$, and $\mathbf L(t)$ is a continuous path of triples. At the end, $e_2(\pi/2)=e_3$ and $e_3(\pi/2)=-e_2$. Therefore

$$\mathbf L(0)=(L_1,L_2,L_3),\qquad \mathbf L(\pi/2)=(L_1,L_3,L_2).$$

**Step 2: some triple on the path is solvable.** Suppose that $\mathbf L(t)$ is not solvable for every $t\in[0,\pi/2]$. By Lemma 6 the function $t\mapsto\mathrm{sgn}(\mathbf L(t))$ is locally constant on the interval, so it is constant. By Lemma 7, $\mathrm{sgn}(\mathbf L(\pi/2))=-\mathrm{sgn}(\mathbf L(0))$. This is a contradiction. So $\mathbf L(t_*)$ is solvable for some $t_*$. The basis $e(t_*)$ and the vectors $\sqrt{w_j}f_j$ satisfy Theorem 2.

**Step 3: number of outcomes.** Let $r$ be the dimension of the real span of $L_1(t_*),L_2(t_*),L_3(t_*)$.
- $d\ge3$, $r=3$. The matrices $|f_j\rangle\langle f_j|$ are in the space $\{X:\mathrm{Tr}XL_i=0\}$, which has dimension $d^2-3$. By Carathéodory's theorem for cones, $1$ is a positive combination of at most $d^2-3$ of them.
- $d\ge3$, $r\le2$. Two traceless matrices span all the $L_i$. The corollary of Lemma 2 gives a common zero-diagonal orthonormal basis. So $d\le d^2-3$ outcomes are enough.
- $d=2$. Take one $f\in S(\mathbf L(t_*))$ and a unit vector $f^\perp$ orthogonal to it. Since $\mathrm{Tr}L_i=0$, also $f^\perp\in S(\mathbf L(t_*))$. So $l=2$.

For $d=3$ this gives $l\le6$. ∎

By Section 2, Theorem 1 and Corollary 3 follow. For $d=3$ only Sections 2–5 are used. **The two-qutrit question is answered: yes.**

---

## 6. Lemma 4 for $d\ge4$

Fix $\mathbf L$ and a separator $Q$, and write $K=K(\mathbf L,Q)$. For a subspace $G\subset\mathbb C^d$ let $K_G$ be the set of $\rho\in K$ supported in $G$. By Lemma 2, applied to matrices on $G$, and by Lemma 3, every nonempty $K_G$ contains an element of rank 2.

**Claim $P(m)$, for $2\le m\le d$.** For every $G$ of dimension $m$, $s$ is constant on the rank-two elements of $K_G$.

$P(d)$ is Lemma 4. $P(2)$ holds by the uniqueness in Lemma 3. Let $m\ge3$ and assume $P(k)$ for all $k$ with $2\le k<m$. Let $\dim G=m$ and $K_G\ne\emptyset$. Let $\partial$ be the set of $\rho\in K_G$ with $\mathrm{rank}\,\rho<m$.

*An extension of $s$ to $\partial$.* Let $\rho\in\partial$ have support $F$. Then $2\le\dim F\le m-1$ and $K_F\ni\rho$. Let $s(\rho)$ be the common sign of the rank-two elements of $K_F$. This is well defined by $P(\dim F)$. For $\rho$ of rank 2 it is the old value.

*The extension is locally constant.* Let $\rho_n\to\rho$ in $\partial$. It is enough to find a subsequence with $s(\rho_n)=s(\rho)$. Choose rank-two $\eta_n\in K$ supported in $\mathrm{supp}\,\rho_n$. Then $s(\eta_n)=s(\rho_n)$. Choose $G_n\subset G$ of dimension $m-1$ that contains $\mathrm{supp}\,\rho_n$. Pass to a subsequence with $\eta_n\to\eta$ and $G_n\to G'$. By Lemma 3, $\eta$ has rank 2. So the supports of $\eta_n$ converge to the support of $\eta$, and $s(\eta_n)=s(\eta)$ for large $n$. Both $\eta$ and $\rho$ are supported in $G'$. By $P(m-1)$ the sign is constant on the rank-two elements of $K_{G'}\supset K_{\mathrm{supp}\rho}$. So $s(\eta)=s(\rho)$.

*$\partial$ is connected.* If $K_G$ has no element of rank $m$, then $\partial=K_G$ is convex. Otherwise let $\mathcal B$ be the set of density matrices on $G$ with $\mathrm{Tr}\rho L_i=0$. It is a compact convex set in an affine space of dimension at least $m^2-4\ge5$. Its elements of rank $m$ form its relative interior, and its singular elements form its relative boundary.
- Suppose that some $\rho_*\in\mathcal B$ of rank $m$ has $\mathrm{Tr}\rho_*Q=0$. Radial projection from $\rho_*$, as in the case $d=3$, identifies $\partial$ with a closed hemisphere or a whole sphere. So $\partial$ is connected.
- Suppose that there is no such $\rho_*$. The elements of rank $m$ form a convex set, and one of them has $\mathrm{Tr}\rho Q\geq0$. So all have $\mathrm{Tr}\rho Q>0$. They are dense in $\mathcal B$. So $\mathrm{Tr}\rho Q\ge0$ on $\mathcal B$, and $\partial$ is the whole relative boundary. This is a sphere of dimension at least 4, so it is connected.

So $s$ is constant on $\partial$. Every rank-two element of $K_G$ is in $\partial$, because $m\ge3$. This proves $P(m)$. ∎

---

## 7. Remarks

**The path is necessary.** A single basis of Alice with $\langle e_i|M_A|e_i\rangle=0$ is not always enough. Take $L_k=\tfrac12(0\oplus\sigma_k)$ on $\mathbb C\oplus\mathbb C^2$ for $k=1,2,3$. For $f=(f_1,u)$ the vector $(L_1(f),L_2(f),L_3(f))$ has length $|u|^2/2$. So the only common zero is $f=(1,0,0)$, up to a phase, and Bob has no POVM. A separator is $Q=\mathrm{diag}(-2,1,1)$. The rank-two state is $\mathrm{diag}(0,\tfrac12,\tfrac12)$, and the sign is $+1$.

This failure is stable. Let $L_k=\tfrac12(0\oplus\sigma_k)+R_k$ be traceless Hermitian with $\sum_k\|R_k\|_F^2<1/9$. If $\|f\|=1$ and $Q(f)\ge0$, then $|u|^2\ge2/3$. So $|(L_k(f))_k|\ge\tfrac13-(\sum_k\|R_k\|_F^2)^{1/2}>0$. Hence $Q$ is still a separator. The verifier uses states of this kind. Both ends of the path provably fail, and a certified LM exists between them.

**A constructive search.** Let $\mathbf L(a)$ and $\mathbf L(b)$ be not solvable, with opposite signs. Test the midpoint. It is solvable, or it has a sign. In the second case keep the half with opposite signs at its ends. The intervals shrink to a point $t_*$. By Lemma 6, $\mathbf L(t_*)$ is solvable. The certified LMs near the obstruction were found in this way.

**The example of [1].** For $A=\mathrm{diag}(\sqrt2,1,1)/2$ and $B=\mathrm{diag}(i\sqrt2,-i,-i)/2$, source [1] shows that no projective LM works, and gives an LM with 3 + 4 outcomes. This agrees with Theorem 1: Alice is projective and Bob has $4\le6$ outcomes.

---

## 8. What the verifier checks

`python3 -I -B verify_all.py` uses only the Python standard library. It runs 39 checks. All are exact rational arithmetic, except check 30, which is marked "float". The verifier does **not** replace the proof. It tests the ingredients and instances of it:

- the identities of Sections 2 and 3, the basis independence of the sign, and its flip under a swap;
- the swap path of Section 5 (zero diagonal of $M_A$, exact exchange of $L_2,L_3$ at the end);
- the obstruction of Section 7, and the constancy of the sign on random rank-two states;
- 16 fixed rational inputs with a certified *exact* LM: 12 two-qutrit states, 2 operators $W$ of generic form on $\mathbb C^3\otimes\mathbb C^3$, and 2 on $\mathbb C^3\otimes\mathbb C^4$;
- 9 negative controls that must be rejected.

*How an exact LM is certified.* Alice's basis is rational. Each Bob vector is an exact zero of $L_1,L_2,L_3$ inside a ball of radius $2^{-100}$ around a rational point. A Newton–Kantorovich test in rational arithmetic proves this. The weights solve a linear system of size $d^2-3$. An exact error bound proves that it is invertible and that all weights are positive. The other 3 coordinates of $\sum_jw_j|f_j\rangle\langle f_j|=1$ follow from $\mathrm{Tr}XL_i=0$.

---

## 9. References

1. S. Zhou, C.-L. Zou and L. Jiang, *Saturating the quantum Cramér–Rao bound using LOCC*, Quantum Science and Technology **5**, 025005 (2020), [doi:10.1088/2058-9565/ab71f8](https://doi.org/10.1088/2058-9565/ab71f8). Read as [arXiv:1809.06017v3](https://arxiv.org/abs/1809.06017). Used for context: the algebraic condition (Section IV, Lemma 2), the result for $A,B\in\mathbb C^{2\times d}$, the example (Eq. 27), and the open question at the end of Section IV.
2. J.-X. Liu, J. Yang, H.-L. Shi and S. Yu, *Optimal local measurements in single-parameter quantum metrology*, Physical Review A **111**, 022436 (2025), [doi:10.1103/PhysRevA.111.022436](https://doi.org/10.1103/PhysRevA.111.022436). Read as [arXiv:2310.00285v2](https://arxiv.org/abs/2310.00285). Used for context: the condition (Eq. 7) and the two-qubit result.

The arXiv pages and their HTML full texts were opened on 29 December 2026. The journal pages were not opened. The proof does not depend on these sources. It uses only standard facts: separation of convex sets, extreme points of compact convex sets, and Carathéodory's theorem.
