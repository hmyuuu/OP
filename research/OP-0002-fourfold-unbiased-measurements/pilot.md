# A four-outcome obstruction for the Hadamard–Clifford construction

**Supporting partial analysis for review.** No four-outcome triple from Theorem 7 of [Designolle and Farkas](https://arxiv.org/pdf/2609.20728v1#page=5) can be extended by a fourth measurement to an algebraically fourfold unbiased tuple. This includes arbitrary multiplicities in the Clifford representation. The argument allows an unrestricted fourth measurement on the same space. It leaves other triples and other outcome counts undecided.

The paper tests a particular fourth measurement in Appendix C. The observation here is that once the first three measurements are fixed, the fourfold equations anchored at the first measurement are **linear in each unknown fourth effect**. The calculation below shows that for this family their unique solution is $I/4$.

## 1. Normalizing the triple

Use indices from 0 to 3. Write $P_a$ for projection onto coordinate $a$ in $\mathbb C^4\otimes\mathbb C^r$. By Eqs. (11)–(13) of [the paper](https://arxiv.org/pdf/2609.20728v1#page=5), the other two measurements have blocks

```math
(Q_b)_{ij}=\frac{h_{ib}h_{jb}}4 I_r,\qquad
(R_c)_{ij}=\frac{\widetilde h_{ic}\widetilde h_{jc}}4 E_i E_j^\ast .
```

Here $H$ and $\widetilde H$ are real Hadamard matrices of order four and the $E_i$ are unitaries satisfying

```math
E_i E_j^\ast+E_j E_i^\ast=2\delta_{ij}I_r,\qquad
E_i^\ast E_j+E_j^\ast E_i=2\delta_{ij}I_r .
```

We can take both Hadamards equal to

```math
H_4=\begin{pmatrix}
1&1&1&1\\
1&-1&1&-1\\
1&1&-1&-1\\
1&-1&-1&1
\end{pmatrix}.
```

Indeed, row signs of $H$ can be applied by a single diagonal unitary on the first factor, preserving $P$ and changing the same rows of $\widetilde H$. Absorb any remaining row signs of $\widetilde H$ into the $E_i$. Column signs disappear in the projectors and column permutations relabel outcomes. After making the first column and first row positive, each remaining column has exactly one positive entry below the top. Those entries occupy different rows by orthogonality. This proves the reduction independently for the two matrices.

Right multiplication of every $E_i$ by $E_0^\ast$ leaves all projectors unchanged. Now $E_0=I_r$ and the last three matrices are skew-adjoint unitaries that anticommute in pairs. Hence $J=E_1 E_2 E_3$ is a self-adjoint involution commuting with all three. In each eigenspace $J=\epsilon I$ we have $E_3=-\epsilon E_1 E_2$.

On that eigenspace, $E_2$ maps the $+i$ eigenspace of $E_1$ unitarily to the $-i$ eigenspace and its square is $-I$. Pair each orthonormal basis vector $v$ of the former with $E_2v$. These invariant planes have identical matrices for the first two generators. Applying this description also to the explicit pair below shows that, after a common unitary change of basis on the second factor, every plane has the form

```math
(E_0,E_1,E_2,E_3)=(I_2,U,V,sW),\qquad s\in\lbrace +1,-1\rbrace ,
```

```math
U=\begin{pmatrix}0&i\\i&0\end{pmatrix},\quad
V=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
W=UV=\begin{pmatrix}i&0\\0&-i\end{pmatrix}.
```

The sign is $s=-\epsilon$. Thus the three measurements split into eight-dimensional summands of two types. We impose **no block structure** on an additional effect.

## 2. The linear equations

Let $X$ be one outcome projector of a hypothetical fourth measurement. In the equation anchored at $P_a$, substituting $I/4$ for $X$ works because each ordering of $Q_b,R_c$ occurs three times, and the triple identity gives

```math
\frac34 P_a(Q_bR_c+R_cQ_b)P_a=\frac{6}{4^3} P_a .
```

Subtract this solution and write $Y=X-I/4$. Consider an arbitrary block $Z$ of $Y$ mapping a summand of sign $t$ to one of sign $s$, including different copies of the same sign. Put $q=4Q_b$ on either summand and $r_s=4R_c^{(s)}$, $r_t=4R_c^{(t)}$. After multiplying by 16, the necessary equation is the vanishing of diagonal block $(a,a)$ of

```math
(qr_s+r_s q)Z+Z(qr_t+r_t q)+qZr_t+r_s Zq .
```

For each $(s,t)$ this is a complex linear map $M_{st}$ with 64 input entries. There are $4^3$ choices of $(c,a,b)$ and four entries per selected block, giving 256 output entries. All four values of $c$ are used. The row for coordinates $i,j\in\lbrace 2a,2a+1\rbrace$ and column for $Z_{uv}$ has coefficient

```math
(qr_s+r_s q)_{iu}\delta_{vj}+\delta_{iu}(qr_t+r_t q)_{vj}
+q_{iu}(r_t)_{vj}+(r_s)_{iu}q_{vj}.
```

This specifies the entire integer calculation. Complex conjugation enters the Gram matrix, never the unknown $Z$.

## 3. Exact certificate and consequence

For each sign pair, `verify_all.py` constructs $M_{st}$ over the Gaussian integers, checks a dense probe against the six ordered products, and verifies that $G_{st}=M_{st}^\ast M_{st}$ has real integer entries. Fraction-free elimination with a remainder check at every division yields

| Signs | Determinant of the 64 by 64 Gram matrix |
| --- | --- |
| Equal | $2^{384}3^{47}11^{18}19^{15}$ |
| Opposite | $2^{452}3^{28}5^{12}61^{12}$ |

An independent check applies the six products directly to every matrix unit modulo 101. The map $i\mapsto 10$ respects $i^2=-1$ in this field. Adjoint blocks are formed using the skew-adjoint generators before reduction. A nonzero maximal minor after reduction proves the corresponding Gaussian integer minor is nonzero. With all four third-setting outcomes the rank is 64 for every sign pair. This gives a second certificate of injectivity.

Every block $Z$ therefore vanishes. Consequently $X=I/4$, which fails $X^2=X$ on every nonzero space. This contradicts the projector requirement. Heredity in [Theorem 3, item 1](https://arxiv.org/pdf/2609.20728v1#page=4) gives the same requirement even if one begins with general positive effects.

The computation verifies the finite linear maps. The normal form, reduction to all ordered pairs of summands, and consequence for arbitrary multiplicities are the mathematical steps for review. In particular, the proof uses the specified third measurement. It gives no exclusion for the first two measurements with an unrestricted choice of the third.

## 4. Independent check of the fourth-moment benchmark

Let $S$ sum one projector from each of four settings. Expand $\mathrm{Tr}(S^4)$ by the number of distinct settings in each word. Single-setting terms contribute $4r$. For each pair, 12 two-setting words reduce cyclically to trace $r/n$ and the two alternating words give $r/n^2$. Each three-setting subset contributes $36r/n^2$ in total. To see this, fix the repeated letter. Four cyclically separated arrangements reduce by the pair identity. The eight adjacent arrangements group into four reversed-order pairs, each contributing $2r/n^2$ by the triple identity. There are three choices of repeated letter. Finally, grouping the 24 distinct-letter words by first letter and using cyclicity and idempotence gives $24r/n^3$ at order four. Thus order four requires

```math
\mathrm{Tr}(S^4)=r\left(4+\frac{72}{n}+\frac{156}{n^2}+\frac{24}{n^3}\right).
```

At $n=4$ and $r=2$ this is $257/4$. For the explicit quadruple in [Appendix C, Eq. (C3)](https://arxiv.org/pdf/2609.20728v1#page=16) the checker instead counts 192 strings with trace 64 and 64 with trace 65. Their average is exactly $257/4$. Testing only the average would accept this false witness.
