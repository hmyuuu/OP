# OP-0068 (#12181): translation symmetry of exact qutrit 2-designs with fewer than 72 gates

**Status: PARTIAL RESULT.** The question "is there an exact qutrit 2-design with 65 to 71 gates?" stays open.
This text proves that such a design has almost no translation symmetry. It does not raise the general lower bound 65.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## 1. Results

A *design* is a set $X\subset U(3)$ of $N$ gates, distinct up to phase, that is an exact unweighted unitary 2-design.
A *left symmetry* of $X$ is a class $[V]\in PU(3)$ with $VX=X$ up to phases. The left symmetries form a group $H$. Right symmetries are defined in the same way.

> **Main Theorem.** Let $X$ be a design with $65\le N\le 71$. Then its group $H$ of left symmetries is trivial, or it has order 2 and $N\in\{68,70\}$. The same holds for right symmetries.

The new parts are:

- **Theorem 3.** At $N=68$ no group of order 4 is possible, cyclic or Klein. This decides the case "$N=68$ with a symmetry of order 4", which the problem statement lists as a useful step.
- **Theorem 4.** At $N=66$ a left symmetry of order 2 is impossible.

| $N$ | orders of $V\ne1$ left by the count of Section 2 | orders left now |
|---|---|---|
| 65, 67, 69, 71 | none | none |
| 66 | 2 | **none** |
| 68 | 2, 4 | **2** |
| 70 | 2 | 2 |

**Corollary.** Let $X$ be a design with $N<72$. If $X$ is a union of cosets $gK$ of a nontrivial finite group $K\subset PU(3)$, or of cosets $Kg$, then $|K|=2$ and $N\in\{68,70\}$. (For cosets $gK$, every element of $K$ is a right symmetry; for $Kg$, a left one.)

Two smaller results: Proposition 1 bounds all overlaps, and Theorem 5 restricts the symmetries $U\mapsto VUW^\dagger$.

**What is not proved.** Nothing here excludes a size $N\in\{65,\dots,71\}$ for sets without symmetry. The cases $N=68$ and $N=70$ with one left symmetry of order 2 are also open.

## 2. Tools

Write $g=UW^\dagger$ for $U,W\in X$, and $s(g)=|\mathrm{tr}\,g|^2$.

**(T1) Design means.** Let $f(U)$ be a linear combination of products of at most two entries of $U$ and equally many entries of $\bar U$. Then $\frac1N\sum_{U\in X}f(U)=\int f$. For fixed $W$ the function $U\mapsto f(UW^\dagger)$ has the same form. So $\frac1N\sum_{U\in X}f(UW^\dagger)=\int f$.

**(T2) Cofactors.** For $g\in U(3)$ we have $\overline{g_{ij}}=\mathrm{cof}_{ij}(g)/\det g$. So $\overline{g_{33}}\det g=g_{11}g_{22}-g_{12}g_{21}$. Also $g_{22}^3/\det g=g_{22}^2\,\overline{(g_{11}g_{33}-g_{13}g_{31})}$. So cubic expressions divided by $\det g$ are functions of the type in (T1).

**(T3) The 65 functions.** Let $R(U)$ be the real $8\times8$ matrix of $U$ on traceless Hermitian matrices. The functions $1$ and $\sqrt8R_{ab}$ are orthonormal for the Haar measure. Products of two of them are of the type in (T1). So they are orthonormal in $L^2(X)$ with the normalized counting measure. Their kernel is $1+8\,\mathrm{tr}(R(U)R(W)^T)=1+8(s-1)=8s(g)-7$. So $P=\frac1N(8s-7)$ is a projection of rank 65 on $\mathbb C^X$, and $N\ge65$.

**(T4) Kernels.** If $T$ is a unitary representation and $\Pi$ is an orthogonal projection, then $K(U,W)=\mathrm{tr}(\Pi T(U)T(W)^\dagger\Pi)$ is a positive semidefinite (PSD) kernel. The complex conjugate and the entrywise product of PSD kernels are PSD. For a PSD kernel, $\sum_{U,W}K(U,W)\ge0$.

**Proposition 1.** Let $N=65+r$. For all $U\ne W$ in $X$: $\ \frac{7-r}8\le|\mathrm{tr}(U^\dagger W)|^2\le\frac{7+r}8$.
For $N=66$ every overlap is $3/4$ or $1$. The set splits into two halves of 33 gates: $3/4$ inside a half, $1$ between the halves.

*Proof.* $Q=1-P$ is a projection of rank $r$ with constant diagonal $r/N$. So $|Q_{UW}|\le r/N$, which is $|8s-7|\le r$. For $r=1$, $Q=yy^T/66$ with real $y$, and $y_U^2=1$. So $7-8s=y_Uy_W=\pm1$. Constants lie in the range of $P$, so $\sum y_U=0$. ∎

**Lemma 2 (counting; see `sources.md`, Section 3).** Let $V$ be a left symmetry of order $n$. Let $a_\chi$ be the multiplicity of the character $\chi$ of $\mathbb Z_n$ in the adjoint action of $V$. Then $N/n\ge 8a_0+1$ and $N/n\ge8a_\chi$ for $\chi\neq0$. So $N\ge66,72,68$ for $n=2,3,4$ and $N\ge17n$ for $n\ge5$. For $n=4$ and $N=68$, $V$ has three different eigenvalues.

*Proof.* Left multiplication by $V$ has no fixed gate, so every character occurs exactly $N/n$ times in $L^2(X)$. Since $R(VU)=R(V)R(U)$, the 65 independent functions contain $\chi$ exactly $8a_\chi+\delta_{\chi0}$ times. Always $a_0\ge2$, so $N\ge17n$. If two eigenvalues of $V$ agree, then $a_0\geq4$ and $N\ge33n$. This gives $66$ for $n=2$. For $n=3$ with three different eigenvalues, $a_1=a_2=3$ and $N\ge72$. For $n=4$, $33\cdot4=132>68$, so the eigenvalues differ. ∎

**Reduction to Theorems 3 and 4.** $H$ acts freely on $X$, so $|H|$ divides $N\le71$. By Lemma 2 its elements have order 1, 2 or 4, so $|H|$ is a power of 2. A nontrivial $H$ needs $N\in\{66,68,70\}$, and then $|H|\le4$, with $|H|=4$ only for $N=68$. Theorem 3 excludes $|H|=4$. Theorem 4 excludes $N=66$. For right symmetries, use $X^\dagger$, which is also a design. This proves the Main Theorem.

## 3. Theorem 3, Klein four-group at $N=68$

> **Theorem 3.** A design with $N=68$ has no group of left symmetries of order 4.

Let $H$ be the Klein group. Lift two generators to $A,B\in SU(3)$. Then $AB=\lambda BA$ with $\lambda^3=1$ (determinant) and $\lambda^2=1$ ($A^2$ is scalar). So $A$ and $B$ commute. In a common eigenbasis $H$ consists of the classes of $\mathrm{diag}(\pm1,\pm1,\pm1)$. Replace $X$ by its image in this basis. We use representatives of determinant 1.

**Pair conditions.** $X$ has 17 orbits. Each of the four characters of $H$ has a 17-dimensional space in $L^2(X)$. In the adjoint representation each character has multiplicity 2. So the 65 functions of (T3) fill the trivial character ($1+16=17$). They leave one dimension in each of the other three (16 of 17).

Let $g=UW^\dagger$ with $U,W$ in different orbits, and let $a,b,c$ be its diagonal entries. The part of $s(g)=|a+b+c|^2$ with trivial character is $|a|^2+|b|^2+|c|^2$. The other parts are $2\mathrm{Re}(a\bar b)$, $2\mathrm{Re}(b\bar c)$ and $2\mathrm{Re}(a\bar c)$.

- Trivial character: the kernel $8(|a|^2+|b|^2+|c|^2)-7$ is a multiple of the projection on *all* functions constant on orbits. It vanishes between different orbits. So $|a|^2+|b|^2+|c|^2=\tfrac78$.
- Other characters: on 17 orbit representatives, $17\,\delta_{UW}=8\cdot2\mathrm{Re}(a\bar b)+y_Uy_W$ with a real vector $y$. At $g=1$ this gives $y_U^2=17-16=1$. So $\mathrm{Re}(a\bar b)=\pm\tfrac1{16}$. In the same way $\mathrm{Re}(b\bar c)=\pm\frac1{16}$ and $\mathrm{Re}(a\bar c)=\pm\frac1{16}$.

**Angles.** The numbers $a,b,c$ are not 0. Put $c_1=\cos\angle(a,b)=\pm\frac1{16|ab|}$, $c_2=\cos\angle(b,c)$, $c_3=\cos\angle(a,c)$. The third angle is the sum of the first two. So $1-c_1^2-c_2^2-c_3^2+2c_1c_2c_3=0$. Multiply by $|abc|^2$:
$$|abc|^2=\frac{|a|^2+|b|^2+|c|^2}{256}\pm\frac{2}{4096}=\frac{7\pm1}{2048},\qquad\text{so } |abc|\le\tfrac1{16}.$$

**Mean value.** $f(g)=abc/\det g$ is of type (T1) by (T2). Its Haar mean is $\frac16$. It is unchanged by $H$. The orbit of $W$ itself gives $f=1$. So the mean of $f$ over the other 16 orbits is $\frac1{16}\left(\frac{17}6-1\right)=\frac{11}{96}>\frac1{16}$. This contradicts $|f|\le\frac1{16}$. ∎ (Klein case)

## 4. Theorem 3, cyclic group at $N=68$

Let $H=\langle V\rangle$ with $V$ of order 4. By Lemma 2 its eigenvalues differ. Three different elements of $\mathbb Z_4$ are always a shift of $\{0,1,2\}$. So, up to phase and basis, $V=\mathrm{diag}(1,i,-1)$.

**Pair conditions.** The adjoint multiplicities are $a_0=a_1=a_2=a_3=2$. So again the trivial character is full and each other character misses one dimension. For $g=UW^\dagger$ between different orbits, with diagonal entries $a,b,c$:

1. trivial character: $|a|^2+|b|^2+|c|^2=\frac78$;
2. character $-1$: $8\cdot2\mathrm{Re}(a\bar c)=\pm1$, so $|a||c|\ge\frac1{16}$;
3. character $i$: $8|b\bar a+c\bar b|=1$. Here the missing vector $u$ is complex with $|u_U|^2=17-16=1$.

Set $B=|b|^2$. Then $|a|^2+|c|^2=\frac78-B$. By item 2, $|a|^2+|c|^2\ge\frac18$. So $B\le\frac34$. Also $b\ne0$ by item 3.

**Mean values.** The functions $|b|^2$ and $b^3/\det g$ are of type (T1). They are unchanged by $V$, because $b\to ib$ and $\det V=-i=i^3$. Their Haar means are $\frac13$ and $0$. Both equal 1 on the orbit of $W$. So over the other 16 orbits
$$\langle B\rangle=\frac{17/3-1}{16}=\frac7{24},\qquad\langle\mathrm{Re}(b^3/\det g)\rangle=-\frac1{16},\qquad \Big\langle\mathrm{Re}\tfrac{b^3}{\det g}+\tfrac7{16}B\Big\rangle=\frac{25}{384}. \tag{1}$$

**Pointwise bound.** Scale $g$ by a phase so that $\det g=1$. Let $\kappa=\bar b^2ac$ and $M=B(\frac78-B)-\frac1{64}$.

- Square item 3: $\frac1{64}=B(|a|^2+|c|^2)+2\mathrm{Re}(b^2\bar a\bar c)$. So $\mathrm{Re}\,\kappa=-M/2$.
- $|\kappa|^2=B^2|a|^2|c|^2\le\frac14B^2(\frac78-B)^2$. So $(\mathrm{Im}\,\kappa)^2\le h^2:=\frac{B(7/8-B)}{128}-\frac1{16384}$.
- By (T2), $ac-\bar b=g_{13}g_{31}$. Rows and columns are unit vectors, so $|g_{13}|^2+|g_{31}|^2=1-|a|^2-|c|^2+B=\frac18+2B$. So $|ac-\bar b|\le B+\frac1{16}$. Since $\kappa-\bar b^3=\bar b^2(ac-\bar b)$, we get
$$|\kappa-\bar b^3|\le B^2+\tfrac B{16}.$$

Write $\bar b^3=x+iy$. The three facts imply
$$\Big(x+\frac M2\Big)^2+\max(0,|y|-h)^2\le\Big(B^2+\frac B{16}\Big)^2,\qquad x^2+y^2=B^3,\quad B\le\tfrac34. \tag{2}$$

**Lemma.** Every solution of (2) with $h^2\ge0$ satisfies $x+\frac7{16}B<\frac1{16}$.

This is an inequality in two real variables ($\sqrt B$ and the angle). `verify_all.py` proves it by subdivision with outward-rounded integer interval arithmetic. (Floating-point estimate of the supremum: $0.0532$.)

But $\frac1{16}=\frac{24}{384}<\frac{25}{384}$. This contradicts (1). ∎

## 5. Theorem 4, order 2 at $N=66$

> **Theorem 4.** A design with $N=66$ has no left symmetry of order 2.

**Setup.** Up to phase and basis, $V=\mathrm{diag}(-1,-1,1)\in SU(3)$. Replace each gate by a multiple of determinant 1, with $VX=X$ exactly. For $g=UW^\dagger$ put
$$\alpha=g_{11}+g_{22},\quad\beta=g_{33},\quad B=|\beta|^2 .$$
Left multiplication by $V$ maps $(\alpha,\beta)$ to $(-\alpha,\beta)$. There are 33 orbits.

**Pair conditions.** The $V$-even functions among the 65 are $1+8\cdot4=33$. They fill the even part of $L^2(X)$. The odd ones are $32$ of $33$. The missing odd function $\sigma$ is real with $\sigma^2=33-32=1$, and $\sigma(VU)=-\sigma(U)$. From each orbit take the representative with $\sigma=1$. Call this set $Y$, $|Y|=33$. The even part of $\mathrm{tr}\,R(g)=|\alpha+\beta|^2-1$ is $|\alpha|^2+B-1$. The odd part is $2\mathrm{Re}(\alpha\bar\beta)$. So for $U\ne W$ in $Y$
$$|\alpha|^2+B=\tfrac78,\qquad \mathrm{Re}(\alpha\bar\beta)=-\tfrac1{16}. \tag{3}$$
By (T2), $\bar\alpha=\alpha\beta-(g_{13}g_{31}+g_{23}g_{32})$. With Cauchy–Schwarz,
$$|\alpha\beta-\bar\alpha|\le1-B. \tag{4}$$

**Three equalities.** The functions
$$e_1=1-2B-2|\alpha|^2+3\bar\alpha^2\bar\beta,\qquad e_2=|\alpha|^2-\tfrac{1+B}2,\qquad e_3=\bar\alpha^2\beta^2-\beta^3$$
are of type (T1) by (T2) ($\det g=1$). They are $V$-invariant, with Haar mean 0 and value 3 at $g=1$. So for each $W\in Y$: $\sum_{U\in Y,U\ne W}e_j(UW^\dagger)=-3$.

**Four PSD kernels on $Y$.**

- $\overline{k_1}=3\alpha\beta^2-2\beta\bar\alpha$: the trace of $\mathrm{Sym}^3(g)$ on the span of $e_1e_3^2,\ e_2e_3^2$. Value 2 at $g=1$.
- $\overline{k_2}=4\beta^3-5B\beta^3+15\alpha^2\beta^4-20|\alpha|^2\beta^3+6\bar\alpha^2\beta^2$: the trace of $\mathrm{Sym}^6(g)$ on the span of $e_1^2e_3^4,\ e_1e_2e_3^4,\ e_2^2e_3^4$. Value 3 at $g=1$.
- $k_3=\bar\beta^3\left(\frac{10}3-\frac{35}3B+\frac{28}3B^2\right)$. Value 1 at $g=1$.
- $k_4=\bar\beta(1-5B+5B^2)\cdot(33\,\delta_{UW}-L)$ with $L=6\bar\alpha^2+6\bar\beta^2-3\beta$. Value $33-27=6$ at $g=1$.

*Formulas for $k_1$ and $k_2$.* Write $g=\begin{pmatrix}M&u\\v&\beta\end{pmatrix}$ with a $2\times2$ block $M$. Then $\mathrm{tr}M=\alpha$ and, by (T2), $\det M=\bar\beta$ and $w:=vu=\alpha\beta-\bar\alpha$. Cayley–Hamilton gives $g^3=\tau g^2-\bar\tau g+1$ with $\tau=\alpha+\beta$. Its $(3,3)$ entry gives $vMu=\alpha w+1-B$. A monomial $m\,e_3^n$ with $m$ of degree $l$ in $e_1,e_2$ is mapped to $m(Me_i+v_ie_3)\cdot(u+\beta e_3)^n$. Collect the terms by the number $j$ of factors $e_3$ that go to $u$:

- $\overline{k_1}$ ($l=1,n=2$): $\beta^2\,\mathrm{tr}M+2\beta\,vu=3\alpha\beta^2-2\beta\bar\alpha$.
- $\overline{k_2}$ ($l=2,n=4$): $\beta^4(\alpha^2-\bar\beta)+4\beta^3(\alpha w+vMu)+6\beta^2w^2$. Here $\alpha^2-\det M$ is the trace of $\mathrm{Sym}^2(M)$. Expansion gives the formula above.

*Why they are PSD.* For $k_1,k_2$ use (T4).

For $k_3$ and the first factor of $k_4$: let $\mathcal H_{p,q}$ be the space of harmonic polynomials on $\mathbb C^3$ of bidegree $(p,q)$, with a $U(3)$-invariant inner product. Its reproducing kernel $K(v,w)$ on unit vectors is PSD and $U(3)$-invariant. For $w=e_3$ it is a harmonic polynomial of $x_3,\bar x_3$ and $t=|x_1|^2+|x_2|^2$. The Laplace equation is a one-step recursion in powers of $t$, so this polynomial is unique up to a factor. The factor is positive, because $K(w,w)>0$. For $(p,q)=(2,5)$ and $(2,3)$ the polynomials on the unit sphere are $\bar x_3^3\left(\frac{10}3-\frac{35}3B+\frac{28}3B^2\right)$ and $\bar x_3(1-5B+5B^2)$, with $B=|x_3|^2$. (Restore the bidegree with factors $|x|^2$.) Take $v=U^\dagger e_3$ and $w=W^\dagger e_3$. Then $x_3$ is $\beta$ or $\bar\beta$, by the convention for the inner product. Both choices give PSD kernels.

For the second factor of $k_4$: consider the 9 entries $g_{ij}$, scaled by $\sqrt3$, and the 36 matrix coefficients of $\mathrm{Sym}^2(\bar g)$, scaled by $\sqrt6$. They are orthonormal for the Haar measure of $SU(3)$. All products $f\bar f'$ of two of them are of type (T1). For the mixed products use (T2). So these 45 functions are orthonormal in $L^2(X)$. The $V$-even ones are $3+4\cdot6=27$ functions. On $Y$ they form a $33\times27$ matrix $\Phi$ with $\Phi^\dagger\Phi=33\cdot1$. So $33\cdot1-\Phi\Phi^\dagger$ is PSD. The entries of $\Phi\Phi^\dagger$ are $3\beta+6\left(\bar\alpha^2-\beta+\bar\beta^2\right)=L$. Here $\bar\alpha^2-\beta$ is the conjugate of the trace of $\mathrm{Sym}^2$ on the span of $e_1^2,e_1e_2,e_2^2$. The product of the two factors is PSD by (T4).

**Certificate.** Take
$$(y_1,y_2,y_3,y_4\,|\,x_1,x_2,x_3)=\tfrac1{1000}(57,\,70,\,497,\,376\ |\ 312,\,232,\,-283),$$
$$F=\mathrm{Re}\left[\frac{y_1k_1}2+\frac{y_2k_2}3+y_3k_3+\frac{y_4k_4}6+\frac{x_1e_1+x_2e_2+x_3e_3}3\right]\quad(U\ne W).$$
The sum of the seven coefficients is $S=\frac{1261}{1000}$.

*Lower bound.* PSD gives $\sum_{U\ne W}\mathrm{Re}\,k_i\ge-33\,k_i(1)$ on $Y\times Y$, and $y_i\ge0$. The equalities give $\sum_{U\ne W}\mathrm{Re}\,e_j=-33\cdot3$. So $\sum_{U\ne W}F\ge-33\,S$. There are $33\cdot32$ pairs. So $F\ge-S/32$ for at least one pair.

*Upper bound.* **Lemma.** $F<-S/32$ for all $(\alpha,\beta)$ with (3) and (4).

By (3), $\alpha\bar\beta=-\frac1{16}\pm i\sqrt{B(\frac78-B)-\frac1{256}}$. So $F$ depends on $\sqrt B$, the angle of $\beta^3$ and a sign. Complex conjugation removes the sign. With $G=\mathrm{Re}(\alpha^2\beta)$, condition (4) becomes $2G\ge(\frac78-B)(1+B)-(1-B)^2$. `verify_all.py` proves the Lemma on this two-dimensional region by subdivision with outward-rounded interval arithmetic and a mean value form. (Floating-point estimate of the gap: $0.0025$.)

The two bounds contradict each other. ∎

## 6. Two-sided symmetries

> **Theorem 5.** Let $X$ be a design with $65\le N\le71$. Let $U\mapsto VUW^\dagger$ be a symmetry of $X$ up to phases. Let the pair $([V],[W])\in PU(3)^2$ have prime order $p$, with $f$ fixed gates (up to phase). Then $p\in\{2,3,5,7,13\}$, and $(p,f)$ is in this table.

| $N$ | $p=2$ | $p=3$ | $p=5$ | $p=7$ | $p=13$ |
|---|---|---|---|---|---|
| 65 | 1 | 2, 5 | 0 | 2 | 0 |
| 66 | 0, 2 | 0, 3, 6 | – | 3 | – |
| 67 | 1, 3 | 1, 4, 7 | 2 | 4 | – |
| 68 | 0, 2, 4 | 2, 5, 8 | 3 | 5 | – |
| 69 | 1, 3, 5 | 0, 3, 6, 9 | 4 | 6 | – |
| 70 | 0, 2, 4, 6 | 1, 4, 7, 10 | 0, 5 | 0, 7 | – |
| 71 | 1, 3, 5, 7 | 2, 5, 8, 11 | 1, 6 | 1, 8 | – |

These entries pass a necessary count. The theorem does not say that such designs exist.

*Proof.* Let $m=(N-f)/p$ be the number of free orbits. $L^2(X)$ contains each nontrivial character of $\mathbb Z_p$ exactly $m$ times, and the trivial one $m+f$ times. Scale $V,W$ so that $V^p=W^p=1$. Let $a_\psi,a'_\psi$ be the adjoint multiplicities of $V$ and $W$. The 65 independent functions contain $\chi$ with multiplicity $A_\chi=\delta_{\chi0}+\sum_\psi a_\psi a'_{\chi-\psi}$. (The signs of the characters of $W$ do not matter, because $a'_{-\psi}=a'_\psi$.) So $A_\chi\le m$ for $\chi\ne0$, and $A_0\le m+f$. If $f>0$, then $VU\sim UW$ for some $U$. So $V$ and $W$ have the same spectrum up to a shift, and $a=a'$.

*Case $p\ge17$.* If $f=0$, then $A_0\ge1+a_0a'_0\ge5$. But $m\le71/17<5$. If $f>0$, take $\psi\ne0$ with $a_\psi\ge1$. Then $A_\psi\ge2a_0a_\psi\ge4$. So $m\ge4$ and $4p<71$, which leaves $p=17$, $m=4$, $f=N-68\le3$. But if $a_0=2$, then $\sum_{\psi\ne0}a_\psi=6$ and $A_0=1+\sum a_\psi^2\ge1+4+6=11>m+f$. If $a_0\geq4$, then $A_0\ge17>m+f$.

*Case $p\le13$.* There are finitely many spectra. `verify_all.py` lists all of them and applies the inequalities. ∎

## 7. What the verifier checks

`python3 -I -B verify_all.py` uses only the standard library and one thread. The decisions use exact rational, cyclotomic and integer interval arithmetic. One extra transcription test uses floating point; no proof step depends on it.

- **Exact Haar means.** It builds the known 72-gate design in $\mathbb Q(e^{2\pi i/3})$ and checks that the mean of $|\mathrm{tr}|^4$ is exactly 2. By [1, Theorem 2] this set is a 2-design. So its averages of functions of type (T1) are the Haar means used above.
- **Counts.** Lemma 2 for $n\le71$, and the table of Theorem 5 for $p\le13$.
- **Section 4.** The Lemma, by interval subdivision.
- **Section 5.** The formulas for $k_1$, $k_2$, $L$ at 12 exact points of $SU(3)$; the Laplace equation for $k_3$, $k_4$; the Lemma, by interval subdivision.
- **Negative controls.** 71 gates of the design, false stronger bounds, a missing constraint, a missing kernel and a wrong coefficient must all fail.

The 12 points are a second test of the formulas for $k_1,k_2,L$. Section 5 derives them.

**Written proof only:** all orbit, projection and positivity arguments.

## 8. Remarks on $N=65$ (not a result)

At $N=65$ all overlaps are $7/8$ [2, end of Section 5]. I also tested semidefinite conditions on triples of gates numerically. All runs that converged were feasible. So they give no exclusion of $N=65$, and I claim nothing about that case.

## Sources

1. D. Gross, K. Audenaert, J. Eisert, *Evenly distributed unitaries: On the structure of unitary designs*, J. Math. Phys. **48**, 052104 (2007), [arXiv:quant-ph/0611002v2](https://arxiv.org/abs/quant-ph/0611002). Opened in the arXiv version: Theorem 2 (frame potential), Conjecture 4 ($d^4-d^2$), Theorem 5 ($d^4-2d^2+2$).
2. A. Roy, A. J. Scott, *Unitary designs and codes*, Des. Codes Cryptogr. **53**, 13–31 (2009), [arXiv:0809.3813v1](https://arxiv.org/abs/0809.3813). Opened in the arXiv version: Theorem 8, Corollary 19 and the remarks after it on tight 2-designs, Corollary 20.

The problem statement, Lemma 2 and its table come from the files `PROBLEM.md` and `sources.md` of issue #12181.
