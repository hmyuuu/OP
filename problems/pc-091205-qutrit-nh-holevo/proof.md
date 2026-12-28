# The sharp Nagaoka–Hayashi to Holevo ratio for four qutrit parameters

**Problem:** OP-0032, Physics Commons issue #10787.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

**Theorem.** Over all positive definite qutrit states and all four linearly independent traceless Hermitian tangents,

```math
R_{3,4}=\sup_{\rho,D}\frac{C_{\rm NH}}{C_{\rm H}}=\frac{5+\sqrt5}{2}=3.6180339\ldots
```

This is a full solution of the stated question. The lower bound is the family already given in the proposal (Section 5). The new part is the matching universal upper bound (Sections 1–4). The proof does not decide whether a full-rank model attains the value (Section 6).

**Constants.** Throughout, $c=\frac{5+\sqrt5}2$ and $\delta=\sqrt5-2$. They satisfy

```math
2+\frac{2}{1+\delta}=c=1+\frac{2}{1-\delta}. \tag{0}
```

**Notation.** $`\|\cdot\|_1`$ is the trace norm. For vectors $`w_1,\dots,w_4\in\mathbb C^3`$ let $Y_w$ be the real $6\times4$ matrix whose columns are the $w_i$ under $\mathbb C^3\cong\mathbb R^6$. Put

- $`N(w)=\|Y_w\|_1`$, the sum of the singular values of $Y_w$,
- $`|w|^2=\sum_i\|w_i\|^2`$,
- $`\omega_w=\bigl(\mathrm{Im}\langle w_i,w_j\rangle\bigr)_{ij}`$, a real antisymmetric $4\times4$ matrix.

An orthogonal change $`w_i\mapsto\sum_jO_{ij}w_j`$ preserves $N$, $|w|^2$ and $`\|\omega_w\|_1`$.

**Plan of the upper bound.**

1. Dualize over $L$. This gives a function $f(\tau)$ that is subadditive in an auxiliary positive matrix $\tau$. The case needed is $\tau=1$.
2. Split $\tau=1$ into pieces of rank at most two without losing anything in the Holevo cost.
3. For rank two, a parity argument gives a basis in which one column has real rank at most three.
4. Two elementary singular-value inequalities finish the proof.

---

## 1. Dual form

Fix $`\rho>0`$ and any Hermitian $`X=(X_1,\dots,X_4)`$. Let $`f(X)=\min_L\sum_i\mathrm{Tr}(\rho L_{ii})`$ over block-symmetric $L$ with Hermitian blocks and $L\succeq XX^\dagger$. Let $`h(X)=\mathrm{Tr}Z+\|\mathrm{Im}Z\|_1`$.

**It suffices to prove $`f(X)\le c\,h(X)`$ for every $X$.** Then $`C_{\rm NH}\le f(X)\le c\,h(X)`$ for every locally unbiased $X$. The infimum over $X$ gives $`C_{\rm NH}\le c\,C_{\rm H}`$.

Let $\mathcal S$ be the set of $12\times12$ matrices $S\succeq0$ with $3\times3$ blocks $S_{ii}=1$ and $`S_{ij}=-S_{ji}`$ for $i\ne j$. It is compact and convex.

**Lemma 1.** $`f(X)=\max_{S\in\mathcal S}\sum_{ij}\mathrm{Tr}\bigl(X_i\sqrt\rho\,S_{ij}\sqrt\rho\,X_j\bigr)`$.

*Proof.* The primal is a semidefinite program. It is bounded below by $0$, and $L=\lambda 1$ with large $\lambda$ is strictly feasible. So the dual optimum is attained and there is no gap. The dual variable is $W\succeq0$ with $W-1_4\otimes\rho$ orthogonal to all block-symmetric $L$ with Hermitian blocks. Since

```math
\mathrm{Tr}(WL)=\sum_i\mathrm{Tr}(W_{ii}L_{ii})+\sum_{i<j}\mathrm{Tr}\bigl((W_{ij}+W_{ji})L_{ij}\bigr),
```

this means $W_{ii}=\rho$ and $`W_{ij}=-W_{ji}`$. The dual objective is $`\mathrm{Tr}(WXX^\dagger)=\sum_{ij}\mathrm{Tr}(X_iW_{ij}X_j)`$. Write $`W_{ij}=\sqrt\rho S_{ij}\sqrt\rho`$. $\square$

For $\tau\succeq0$ on $\mathbb C^3$ define

```math
f(\tau)=\max_{S\in\mathcal S}\sum_{ij}\mathrm{Tr}\bigl(X_i\sqrt\rho S_{ij}\sqrt\rho X_j\,\tau\bigr),\qquad
Z(\tau)_{ij}=\mathrm{Tr}(X_i\rho X_j\tau),\qquad
h(\tau)=\mathrm{Tr}Z(\tau)+\|\mathrm{Im}Z(\tau)\|_1 .
```

$Z(\tau)$ is Hermitian, positive semidefinite and linear in $\tau$. $Z(1)$ is the transpose of $Z$. Hence $f(1)=f(X)$ and $h(1)=h(X)$. A maximum of linear functions is subadditive:

```math
f(\tau+\tau')\le f(\tau)+f(\tau'). \tag{1}
```

Both $f$ and $h$ are continuous in $\tau$.

**Lemma 2 (rank one).** If $\tau=gg^\dagger$ and $`w_i=\sqrt\rho X_ig`$, then $f(\tau)\le N(w)^2$.

*Proof.* Factor $S=U^\dagger U$ with $`U=[U_1\cdots U_4]`$. For real $a$ let $`U(a)=\sum_ia_iU_i`$. The block conditions give $U(a)^\dagger U(a)=|a|^2 1$. The value for this $S$ is $`\|\sum_iU_iw_i\|^2`$. Take a unit vector $m$ along $`\sum_iU_iw_i`$. Then

```math
\Bigl\|\sum_iU_iw_i\Bigr\|=\sum_i\mathrm{Re}\langle U_i^\dagger m,w_i\rangle .
```

The real-linear map $a\mapsto U(a)^\dagger m$ from $\mathbb R^4$ to $\mathbb R^6$ has norm at most one. By duality of the operator and trace norms the sum is at most $`\|Y_w\|_1`$. $\square$

## 2. Reduction to rank at most two

**Lemma 3.** There are $\tau_k\succeq0$ of rank at most two with $`\sum_k\tau_k=1`$ and $`\sum_kh(\tau_k)=h(1)`$.

*Proof.* For a real antisymmetric $4\times4$ matrix $\omega$ put

```math
\omega_\pm=(\omega_{12}\pm\omega_{34},\ \omega_{13}\mp\omega_{24},\ \omega_{14}\pm\omega_{23})\in\mathbb R^3 .
```

Then $`|\omega_\pm|^2=\frac12\|\omega\|_F^2\pm2\,\mathrm{Pf}\,\omega`$. If the canonical form of $\omega$ has blocks $\alpha,\beta$, then $|\omega_\pm|=|\alpha\pm\beta|$. Therefore

```math
\|\omega\|_1=2(|\alpha|+|\beta|)=2\max(|\omega_+|,|\omega_-|). \tag{2}
```

Let $\Phi(\tau)=\mathrm{Im}Z(\tau)$, with parts $\Phi_\pm(\tau)$. These are linear in $\tau$. Changing the sign of one index $i$ exchanges $|\omega_+|$ and $|\omega_-|$. So assume $`|\Phi_+(1)|\ge|\Phi_-(1)|`$. Choose a unit $n\in\mathbb R^3$ with $`\Phi_+(1)=|\Phi_+(1)|\,n`$; any $n$ works if $\Phi_+(1)=0$. Define

```math
\mathcal C=\{\tau\succeq0:\ \Phi_+(\tau)=\lambda n,\ \lambda\ge|\Phi_-(\tau)|\}.
```

This is a closed convex cone and $1\in\mathcal C$. By (2), $`\|\Phi(\tau)\|_1=2\,n\cdot\Phi_+(\tau)`$ on $\mathcal C$, which is linear. So $h$ is additive on $\mathcal C$. The slice $`\{\tau\in\mathcal C:\mathrm{Tr}\tau=1\}`$ is compact and convex. By Minkowski's theorem $1$ is a finite sum of elements $\tau_k$ on extreme rays of $\mathcal C$.

An extreme ray has rank at most two. Suppose instead $`\tau>0`$ spans one. Let $`\mathcal L=\{\kappa\in\mathrm{Herm}(3):\Phi_+(\kappa)\in\mathbb Rn\}`$. Its real dimension is at least $9-2=7$. The linear map $`\kappa\mapsto(n\cdot\Phi_+(\kappa),\Phi_-(\kappa))`$ from $\mathcal L$ to $\mathbb R^4$ has a kernel of dimension at least $3$. Pick $\kappa$ in this kernel that is not a multiple of $\tau$. For small $`\varepsilon>0`$ both $\tau\pm\varepsilon\kappa$ lie in $\mathcal C$. They are not proportional and their mean is $\tau$. This contradicts extremality. $\square$

By (1) and Lemma 3 it remains to show

```math
f(\tau)\le c\,h(\tau)\quad\text{for every }\tau\text{ of rank two.} \tag{3}
```

Ranks one and zero follow by continuity. Then $`f(1)\le\sum_kf(\tau_k)\le c\sum_kh(\tau_k)=c\,h(1)`$.

## 3. A vector killed by some $X(a)$

**Lemma 4.** Let $Q:\mathbb C^2\to\mathbb C^3$ be injective and let $`X_1,\dots,X_4`$ be Hermitian $3\times3$ matrices. There are a unit $\eta\in\mathbb C^2$ and a unit $a\in\mathbb R^4$ with $`\sum_ia_iX_iQ\eta=0`$.

*Proof.* Over $\mathbb{CP}^1$ consider the real vector bundle $E$ with fibre

```math
E_\ell=\{\varphi:\ell\to\mathbb C^3\ \text{complex linear},\ (Q\eta)^\dagger\varphi(\eta)\in\mathbb R\ \text{for }\eta\in\ell\}.
```

Each $X_i$ gives a section $`\varphi_i(\eta)=X_iQ\eta`$, because $(Q\eta)^\dagger X_iQ\eta$ is real.

Decompose the target orthogonally into three parts: the line $Q\ell$, its complement $\ell'$ inside $`\mathrm{ran}\,Q`$, and the fixed line $`(\mathrm{ran}\,Q)^\perp`$. In the first part $\varphi(\eta)=rQ\eta$ with $r$ real. So

```math
E\cong\underline{\mathbb R}\oplus\mathrm{Hom}(\ell,\ell')\oplus\mathrm{Hom}(\ell,\underline{\mathbb C}).
```

Here $\ell$ is the tautological line, with $c_1=-1$. The sum $\ell\oplus\ell'$ is trivial, so $c_1(\ell')=+1$. The two complex line bundles have $c_1=2$ and $c_1=1$. Hence $w_2(E)=2+1=1\pmod 2$, so $w_2(E)\ne0$.

Suppose the claim fails. Then $`\varphi_1,\dots,\varphi_4`$ are linearly independent at every point. They span a trivial rank-four subbundle of the rank-five bundle $E$. So $E\cong\underline{\mathbb R}^4\oplus\Lambda$ with $\Lambda$ a real line bundle over a sphere. $\Lambda$ is trivial because the sphere is simply connected. Then $w_2(E)=0$, a contradiction. $\square$

The parity matters. For $d=2$ and three parameters the corresponding bundle is $\underline{\mathbb R}\oplus\mathrm{Hom}(\ell,\ell')$ with $c_1=2$. The three Pauli matrices never drop rank there.

## 4. Two column inequalities and the end of the upper bound

**Lemma 5.** For any $`u_1,\dots,u_4\in\mathbb C^3`$: $`\ N(u)^2\le c\bigl(|u|^2+\delta\|\omega_u\|_1\bigr)`$.

*Proof.* Let $`s_1\ge s_2\ge s_3\ge s_4`$ be the singular values of $Y_u$. First we show

```math
\|\omega_u\|_1\ge2s_3s_4. \tag{4}
```

This is trivial if $s_4=0$. Let $`s_4>0`$. After an orthogonal change of the index, $`u_i=s_io_i`$ with $o_i$ real-orthonormal in $\mathbb C^3\cong\mathbb R^6$. Then $\omega_u=\Sigma J\Sigma$ with $\Sigma=\mathrm{diag}(s_i)$ and $`J_{ij}=\mathrm{Im}\langle o_i,o_j\rangle`$. Let $O$ be the real span of the $o_i$. Since $\dim(O\cap iO)\ge4+4-6=2$, $O$ contains $\zeta$ and $i\zeta$ for some unit $\zeta$. Let $\mu,\mu'\in\mathbb R^4$ be their coordinate vectors in the basis $o_i$. They are orthonormal and $\mu^TJ\mu'=\mathrm{Im}\langle\zeta,i\zeta\rangle=1$. Put $\xi=\Sigma^{-1}\mu$ and $\xi'=\Sigma^{-1}\mu'$. Then $\xi^T\omega_u\xi'=1$. For antisymmetric $\omega$,

```math
|\xi^T\omega\xi'|\le\|\omega\|_{\rm op}\,|\xi\wedge\xi'|\le\tfrac12\|\omega\|_1\,|\xi\wedge\xi'| ,
```

because nonzero singular values of $\omega$ come in pairs. Also $`|\xi\wedge\xi'|\le\|\wedge^2\Sigma^{-1}\|=1/(s_3s_4)`$. This proves (4).

Now set $`b=\frac{s_1+s_2}2`$ and $`x=\frac{s_3+s_4}2`$. Then $`s_1^2+s_2^2\ge2b^2`$. Since $`\delta<1`$ and $`s_3s_4\le x^2`$,

```math
s_3^2+s_4^2+2\delta s_3s_4=4x^2-2(1-\delta)s_3s_4\ge2(1+\delta)x^2 .
```

By Cauchy–Schwarz and (0),

```math
N(u)^2=4(b+x)^2\le\Bigl(2+\frac2{1+\delta}\Bigr)\bigl(2b^2+2(1+\delta)x^2\bigr)\le c\bigl(|u|^2+\delta\|\omega_u\|_1\bigr).\qquad\square
```

**Lemma 6.** Let $`v_1,\dots,v_4\in\mathbb C^3`$ be linearly dependent over $\mathbb R$. Then $`N(v)^2\le c\bigl(|v|^2-\delta\|\omega_v\|_1\bigr)`$.

*Proof.* Now $s_4=0$. As before $\omega_v=\Sigma J\Sigma$, with $J$ an antisymmetric $3\times3$ matrix. $J$ is a compression of the complex structure, so $`\|J\|_{\rm op}\le1`$ and $`\|J\|_F^2\le2`$. An antisymmetric $3\times3$ matrix has two equal nonzero singular values, so $`\|\omega_v\|_1=\sqrt2\|\omega_v\|_F`$. Moreover $`\|\omega_v\|_F^2=\sum_{ij}s_i^2s_j^2J_{ij}^2\le s_1^2s_2^2\|J\|_F^2\le2s_1^2s_2^2`$. Hence $`\|\omega_v\|_1\le2s_1s_2`$. Set $`x=\frac{s_1+s_2}2`$. Then

```math
s_1^2+s_2^2-2\delta s_1s_2=4x^2-2(1+\delta)s_1s_2\ge2(1-\delta)x^2 .
```

By Cauchy–Schwarz and (0),

```math
N(v)^2=(2x+s_3)^2\le\Bigl(\frac{2}{1-\delta}+1\Bigr)\bigl(2(1-\delta)x^2+s_3^2\bigr)\le c\bigl(|v|^2-\delta\|\omega_v\|_1\bigr).\qquad\square
```

**Proof of (3).** Let $\tau=QQ^\dagger$ with $Q:\mathbb C^2\to\mathbb C^3$ injective. Take $\eta,a$ from Lemma 4 and complete $\eta$ to an orthonormal basis $(\eta^\perp,\eta)$ of $\mathbb C^2$. Put $g_1=Q\eta^\perp$ and $g_2=Q\eta$. Then $`\tau=g_1g_1^\dagger+g_2g_2^\dagger`$. Define $`u_i=\sqrt\rho X_ig_1`$ and $`v_i=\sqrt\rho X_ig_2`$. Since $`\sum_ia_iv_i=0`$, Lemma 6 applies to $v$. Also

```math
Z(\tau)_{ij}=\langle u_i,u_j\rangle+\langle v_i,v_j\rangle,\qquad h(\tau)=|u|^2+|v|^2+\|\omega_u+\omega_v\|_1 .
```

Using (1), Lemma 2, Lemmas 5 and 6, the triangle inequality and $`0<\delta<1`$:

```math
\begin{aligned}
f(\tau)&\le N(u)^2+N(v)^2\\
&\le c\bigl(|u|^2+|v|^2+\delta\|\omega_u\|_1-\delta\|\omega_v\|_1\bigr)\\
&\le c\bigl(|u|^2+|v|^2+\delta\|\omega_u+\omega_v\|_1\bigr)\le c\,h(\tau).
\end{aligned}
```

This proves (3). So $`C_{\rm NH}\le\frac{5+\sqrt5}2C_{\rm H}`$ for every admissible model. $\blacksquare$

## 5. Matching sequence

This is the family from the proposal. It is repeated so that the proof is complete. Let $`0<s<1`$, $`t>0`$, $G=\mathrm{diag}(t,t,1)$, $N=1+2t^2$, $\rho=G^2/N$, $x=(1+s)/2$ and

```math
X_1=x(\sigma_1\oplus0),\quad X_2=x(\sigma_2\oplus0),\quad X_3=\mathrm{diag}(1,-s,(s-1)t^2),\quad X_4=t(E_{13}+E_{31}).
```

With $e=(1,0)^T$ let

```math
U_i=\begin{pmatrix}\sigma_i&0\\0&-\sigma_ie\end{pmatrix}\ (i\le3),\qquad U_4=\begin{pmatrix}0&e\\1_2&0\end{pmatrix},\qquad F=\sum_iU_iGX_i .
```

Direct multiplication gives these facts.

- $`U_i^\dagger U_j+U_j^\dagger U_i=2\delta_{ij}1`$.
- $F$ has first three rows $`t\,\mathrm{diag}(A,B,C)`$ and zero last row. Here $A=3+s$, $B=1+2s$, $C=(2-s)t$.
- $`H_i=\frac12(GU_i^\dagger F+F^\dagger U_iG)`$ satisfies $\mathrm{Tr}H_i=0$ and $`\mathrm{Tr}(H_iX_j)=c_i\delta_{ij}`$, with all $`c_i>0`$:

```math
(c_1,c_2,c_3,c_4)=t^2\bigl(x(A+B),\,x(A+B),\,A+sB+(1-s)tC,\,A+tC\bigr).
```

- $\mathrm{Tr}(\rho X_j)=0$ and $\mathrm{Im}Z=0$.

So $`D_i=H_i/c_i`$ are admissible independent tangents and $X$ is locally unbiased for them. Hence

```math
N\,C_{\rm H}\le N\,\mathrm{Tr}Z=t^2\bigl[3+2s+2s^2+(2-2s+s^2)t^2\bigr].
```

Let $(Y,L)$ be **any** NH candidate and $`V=[U_1G\cdots U_4G]`$. Block symmetry of $L$ cancels the skew-Hermitian blocks of $V^\dagger V$. So

```math
N\sum_i\mathrm{Tr}(\rho L_{ii})=\mathrm{Tr}(VLV^\dagger)\ge\|VY\|_F^2\ge\|F\|_F^2+2\sum_i\mathrm{Tr}\bigl(H_i(Y_i-X_i)\bigr)=\|F\|_F^2=t^2(A^2+B^2+C^2).
```

At $s=(\sqrt5-1)/2$ the quotient of the two bounds simplifies exactly to

```math
\frac{C_{\rm NH}}{C_{\rm H}}\ \ge\ c-\frac{t^2}{\sqrt5\,\bigl(1+\frac35(1-s)t^2\bigr)}\ >\ c-\frac{t^2}{\sqrt5}.
```

Let $t\downarrow0$. Every $`t>0`$ gives a full-rank state. Together with Section 4 this proves $R_{3,4}=\frac{5+\sqrt5}2$. $\blacksquare$

## 6. Remarks

**Where the golden ratio comes from.** In the limit the family saturates each step. The singular values are $(1,1,x,x)$ for $u$ and $(x,x,s)$ for $v$. With $s=(\sqrt5-1)/2$ one has $x=(1+s)/2=1/(1+\delta)$ and $s/x=1-\delta$. These are the equality ratios in Lemmas 5 and 6.

**Weights.** A fixed positive definite weight matrix gives the same constant. It can be absorbed by a linear change of the four parameters.

**Not proved here.**

- Whether some full-rank model attains the supremum. The question asks only for the supremum. Floating-point searches at fixed spectra of $\rho$ gave maxima that stay below $c$ and approach it as $\rho$ becomes pure. That is evidence, not proof.
- The analogous constants for other dimensions or parameter counts. Lemma 4 uses four parameters and a target of dimension three, and its parity condition fails in some other cases.

## 7. Comparison with the literature

- A. Das, L. O. Conlon, J. Suzuki, S. K. Yung, P. K. Lam and S. M. Assad, *Holevo Cramér-Rao bound: How close can we get without entangling measurements?*, Quantum **9**, 1867 (2025), [doi:10.22331/q-2025-09-30-1867](https://doi.org/10.22331/q-2025-09-30-1867). Theorem 1 gives $R_{3,4}\le4$. Page 13 states that the qutrit value for four parameters is open and reports $3.25$.
- The OP-0032 proposal gave the lower bound $(5+\sqrt5)/2$ used in Section 5. It left the upper bound at $4$.
- This note lowers the upper bound from $4$ to $(5+\sqrt5)/2$, which closes the gap.

The source review of 28 December 2026 in the proposal package found no earlier determination of this value. One further web search on that day also found none. A search cannot prove priority. The definitions and page references above follow the proposal package; the article was not re-read for this note.

## 8. Verification

Run `python3 verify_all.py` (standard library, single-threaded, a few seconds). Accepted checks use only exact arithmetic and rational one-sided bounds for square roots. The parts are:

1. the constants (0) and both scalar inequalities as positive semidefinite forms over $\mathbb Q(\sqrt5)$, with null vectors that show tightness;
2. every identity of Section 5 as a polynomial identity in $(s,t)$, and the exact deficit at three sample values of $t$;
3. formula (2) on integer matrices, and the kernel dimension used in Lemma 3;
4. the clutching degrees $2$ and $1$ of Lemma 4, plus an independent count of one nondegenerate zero for an explicit family;
5. Lemmas 5 and 6 and inequality (3) on random rational data;
6. explicit rational matrices $L$ for four full-rank models near the extremal regime, with $L-XX^\dagger\succeq0$ checked by exact elimination and cost at most $`c\,h(X)`$.

Parts 1 and 2 are exact proofs of the algebra they cover, apart from the sampled deficit. Parts 3, 5 and 6 are consistency tests on finite samples. The universal statements rest on the proofs above. The negative controls reject the following: a smaller constant, a missing imaginary term, a wrong sign in $U_4$, an additive splitting outside the cone, an even-parity case of Lemma 4, a basis without a kernel vector (which gives $4$), and a corrupted $L$.

**Tools.** Claude (Anthropic) was used for the derivation, numerical exploration and drafting. The supporting numerics used PyTorch, CVXPY and Clarabel. The verifier does not depend on them.
