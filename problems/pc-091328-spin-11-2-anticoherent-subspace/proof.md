# The largest anticoherent subspace of a spin 11/2 has dimension 4

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Problem:** OP-0067, https://github.com/OpenRSI-Foundation/physics-commons/issues/12177

**Status: FULL SOLUTION.** The answer is **no**. A five-dimensional anticoherent subspace does not exist at $j=11/2$.

## 1. Results

A subspace $V\subset\mathbb C^{2j+1}$ with projector $P$ is anticoherent if $PJ_xP=PJ_yP=PJ_zP=0$. Let $k_{\max}(j)$ be the largest dimension of such a subspace.

**Theorem 1.** A spin $11/2$ has no anticoherent subspace of dimension 5. Hence $k_{\max}(11/2)=4$.

**Theorem 2.** A spin $13/2$ has no anticoherent subspace of dimension 6. Hence $k_{\max}(13/2)\le5$.

- The proofs cover all complex subspaces. No symmetry is assumed.
- Theorem 2 is an extra result of the same method. It does not say if dimension 5 exists at $j=13/2$.
- The proof is computer-assisted. The last step is one exact evaluation with rational numbers. `verify_all.py` does it.

**Consequence.** By [1], the support of an optimal mixed probe $\rho$ for rotations about an unknown axis is anticoherent. So at $j=11/2$ the rank of $\rho$ is at most 4, and $\mathrm{Tr}\,\rho^2\ge1/4$.

**Idea.** Assume that $P$ exists. We write 18 quantities that are $\ge0$, because $P\ge0$ and $1-P\ge0$. Each one is a cubic polynomial in $P$. We add multiples of equations that $P$ must satisfy. The sum is then a negative number plus a very small remainder. This is a contradiction.

The known bound $k\le\lfloor j\rfloor$ uses only quadratic invariants of $P$. It allows $k=5$. The cubic invariants are the new part.

## 2. Notation

Let $j$ be a half-integer (not an integer), $D=2j+1$, and let $P$ be a projector of rank $k$ with $PJ_aP=0$.

**Tensor operators.** For $0\le L\le2j$ and $|M|\le L$ let

$$\langle m|T_{LM}|m'\rangle=(-1)^{j-m}\sqrt{2L+1}\begin{pmatrix}j&L&j\\-m&M&m'\end{pmatrix}.$$

These real matrices are an orthonormal basis: $\mathrm{Tr}\,T_{LM}^\dagger T_{L'M'}=\delta_{LL'}\delta_{MM'}$. Also $T_{LM}^\dagger=(-1)^MT_{L,-M}$. $T_{1a}$ is a multiple of a spherical component of $J$.

**Components.** Let $c_{LM}=\mathrm{Tr}\,T_{LM}^\dagger P$, $P_L=\sum_Mc_{LM}T_{LM}$ and $A_L=\sum_M|c_{LM}|^2=\mathrm{Tr}P_L^2$. Then:

- $P=\sum_LP_L$ and $\overline{c_{LM}}=(-1)^Mc_{L,-M}$.
- $c_{00}=k/\sqrt D$ and $A_0=k^2/D$.
- $\sum_LA_L=\mathrm{Tr}P^2=k$.
- $c_{1a}=0$, because $\mathrm{Tr}\,PJ_a=\mathrm{Tr}\,PJ_aP=0$.

**Cubic invariants.**

$$y_{abc}=\sum_{x+y+z=0}\begin{pmatrix}a&b&c\\x&y&z\end{pmatrix}c_{ax}\,c_{by}\,c_{cz}.$$

If two labels are exchanged, $y_{abc}$ gets the factor $(-1)^{a+b+c}$. Any $y$ with a label 1 is zero.

**Lemma 1.** $|y_{abc}|\le\sqrt{A_aA_bA_c}\le k^{3/2}$.

*Proof.* Apply Cauchy–Schwarz to the sum over $(x,y)$. This gives $|y|^2\le A_aA_b\sum_{x,y}\big|\sum_z(\begin{smallmatrix}a&b&c\\x&y&z\end{smallmatrix})c_{cz}\big|^2$. By orthogonality of the $3j$ symbols the last sum is $A_c/(2c+1)$. Every $A_L\le k$. ∎

**Rational normalization.** The triangle coefficient is

$$\Delta(abc)^2=\frac{(a+b-c)!\,(a-b+c)!\,(-a+b+c)!}{(a+b+c+1)!}.$$

By Racah's formula each $6j$ symbol is a product of four $\Delta$ and a rational number. We write

$$\begin{Bmatrix}a&b&c\\d&e&f\end{Bmatrix}=\Delta(abc)\Delta(aef)\Delta(dbf)\Delta(dec)\;w\begin{Bmatrix}a&b&c\\d&e&f\end{Bmatrix}.$$

In the same way a $9j$ symbol is the product of the six $\Delta$ of its rows and columns and a rational number $w\{\cdot\}$. Put

$$N_L=\sqrt{2L+1}\,\Delta(jjL),\qquad B_L=\Delta(jjL)^2A_L,\qquad\hat y_{abc}=\Delta(abc)\,N_aN_bN_c\;y_{abc}.$$

The $3j$ symbol with a zero label gives $\hat y_{0LL}=(-1)^L\frac kD B_L$. Also $B_0=k^2/D^2$ and $B_1=0$.

## 3. Quantities that are not negative

Let $V_L$ be the space of spin $L$ and $c=(c_{LM})\in\bigoplus_LV_L$. For a total spin $J$ let $|L;JM\rangle\in V_L\otimes\mathbb C^D$ be the coupled states of spin $L$ and spin $j$. Take real numbers $x_L$. Put

$$\xi_M=\sum_L\frac{x_LN_L}{\Delta(LjJ)}\,|L;JM\rangle,\qquad
S^X_J(x)=\frac1{2J+1}\sum_{M=-J}^J\langle\xi_M|\,\big(|c\rangle\langle c|\otimes X\big)\,|\xi_M\rangle .$$

**If $X\ge0$, then $S^X_J(x)\ge0$.** We use $X=P$ and $X=Q=1-P$. Both are projectors.

**Lemma 2.**

$$S^P_J(x)=\sum_{L,L',K}x_Lx_{L'}(-1)^{j+J+L+L'}\,w\begin{Bmatrix}L&L'&K\\j&j&J\end{Bmatrix}\hat y_{LL'K},\qquad
S^Q_J(x)=\sum_L\frac{x_L^2\,B_L}{\Delta(LjJ)^2}-S^P_J(x).$$

*Proof.* First take $X=P$. Fix $L,L',K$. The term with $P_K$ is a trilinear form in $(c_L,c_{L'},c_K)$. For $c_{L'}$ we use $\overline{c_{L'q}}=(-1)^qc_{L',-q}$. The sum over $M$ makes the form invariant under rotations.

The space of invariant trilinear forms on $V_L\otimes V_{L'}\otimes V_K$ has dimension 1 or 0. It is spanned by $y_{LL'K}$. So the term is $\kappa\,y_{LL'K}$ with a constant $\kappa$. One monomial with a nonzero $3j$ symbol fixes $\kappa$. The result is $\kappa=(-1)^{j+J+L+L'}\sqrt{2K+1}\,\{\begin{smallmatrix}L&L'&K\\j&j&J\end{smallmatrix}\}$ times the two prefactors of $\xi_M$. This is the usual recoupling formula. The $\Delta$ and $N$ factors combine to $\hat y$.

For $X=1$ the same argument gives $\sum_M\langle\xi_M|(|c\rangle\langle c|\otimes1)|\xi_M\rangle/(2J+1)=\sum_L\frac{x_L^2N_L^2}{\Delta(LjJ)^2}\frac{A_L}{2L+1}$. This is the first sum in $S^Q$. ∎

## 4. Equations that $P$ satisfies

**From $P^2=P$.** For every $K$,

$$E_K:=\mathrm{Tr}(P^2P_K)-\mathrm{Tr}(P_K^2)=0 .$$

**From $PJ_aP=0$.** For all $K,R$ with $|K-R|\le1$,

$$G_{KR}:=\sum_{q,a,r}\begin{pmatrix}K&1&R\\q&a&r\end{pmatrix}\mathrm{Tr}\big(PT_{1a}P\,T_{Kq}\big)\,\mathrm{Tr}\big(P\,T_{Rr}\big)=0 .$$

**Lemma 3.** For $j=11/2$ and $j=13/2$, and all pairs $(K,R)$ used below,

$$E_K=\sum_{a,b}(-1)^{2j+a+b+K}\,w\begin{Bmatrix}a&b&K\\j&j&j\end{Bmatrix}\hat y_{abK}-\frac{B_K}{\Delta(jjK)^2},$$

$$\hat G_{KR}:=\frac{-N_R}{N_1N_K\Delta(K1R)}\,G_{KR}=\sum_{a,b}(-1)^{b+R}\,w\begin{Bmatrix}a&b&R\\j&j&1\\j&j&K\end{Bmatrix}\hat y_{abR}.$$

*Proof.* The parts with fixed $a,b$ are invariant trilinear forms in $(c_a,c_b,c_K)$ and in $(c_a,c_b,c_R)$. So each part is a constant times $y$. One monomial with a nonzero $3j$ symbol fixes the constant. The values are

- $(-1)^{2j+a+b+K}\sqrt{(2a+1)(2b+1)(2K+1)}\,\{\begin{smallmatrix}a&b&K\\j&j&j\end{smallmatrix}\}$ for $\mathrm{Tr}(P^2P_K)$,
- $-(-1)^{b+R}\sqrt{3(2K+1)(2a+1)(2b+1)}\,\Big\{\begin{smallmatrix}a&b&R\\j&j&1\\j&j&K\end{smallmatrix}\Big\}$ for $G_{KR}$. ∎

**The constants in Lemmas 2 and 3 are checked exactly.** For every label set that the proof uses, the verifier computes the coefficient of one or two monomials directly from the Clebsch–Gordan and tensor matrix elements. It compares this with the formula. All square roots are common factors and cancel, so the comparison uses only rational numbers. By the uniqueness argument, one monomial is a proof for that label set. The verifier makes 11929 such comparisons for $j=11/2$ and 13337 for $j=13/2$.

## 5. Proof of Theorem 1

Take $j=11/2$, $D=12$, $k=5$. Assume that $P$ exists. The appendix gives 18 vectors $x^{(t)}$, each with a type $X_t\in\{P,Q\}$ and a spin $J_t$. It also gives numbers $\lambda_K$ and $\mu_{KR}$. All of them are finite decimals, so they are exact rational numbers. Put

$$\Phi=\sum_{t=1}^{18}S^{X_t}_{J_t}\big(x^{(t)}\big)+\sum_K\lambda_KE_K+\sum_{K,R}\mu_{KR}\hat G_{KR}.$$

**Lower bound.** Each $S\ge0$ by Section 3. Each $E_K$ and $\hat G_{KR}$ is 0 by Section 4. So $\Phi\ge0$.

**Value.** Insert Lemmas 2 and 3. Use $\hat y_{0LL}=(-1)^L\frac kDB_L$, $B_0=k^2/D^2$ and $B_1=0$. Then collect equal terms:

$$\Phi=-\eta+\sum_{L=2}^{11}\beta_LB_L+\sum_{2\le a\le b\le c\le11}\gamma_{abc}\,\hat y_{abc}.$$

The numbers $\eta,\beta_L,\gamma_{abc}$ are rational. The exact calculation gives:

1. $\gamma_{abc}=0$ if $a+b+c$ is odd. These terms cancel because $y$ is then antisymmetric.
2. $\eta=1.340309\ldots\times10^{-6}$.
3. The other coefficients are not exactly zero, because the decimals are rounded. By Lemma 1 and $A_L\le k$,

$$\Big|\sum_L\beta_LB_L+\sum\gamma_{abc}\hat y_{abc}\Big|\le\sum_L|\beta_L|\,k\,\Delta(jjL)^2+\sum|\gamma_{abc}|\,k^{3/2}\,\Delta(abc)N_aN_bN_c<2.1\times10^{-10}.$$

The square roots in the last sum are replaced by rational upper bounds.

So $\Phi\le-1.3403\times10^{-6}+2.1\times10^{-10}<0$. This contradicts $\Phi\ge0$. Hence dimension 5 is impossible.

**Larger dimensions.** Every subspace of an anticoherent subspace is anticoherent. So dimensions $\ge5$ are all impossible.

**Dimension 4 exists.** The problem statement gives this example (vectors not normalized):

$$\begin{aligned}
&2|\tfrac{11}2\rangle+|\tfrac52\rangle+\sqrt7|{-\tfrac72}\rangle,&&\sqrt7|\tfrac72\rangle-|{-\tfrac52}\rangle+2|{-\tfrac{11}2}\rangle,\\
&\sqrt8|\tfrac92\rangle-\sqrt{11}|\tfrac32\rangle+\sqrt{35}|{-\tfrac32}\rangle,&&-\sqrt{35}|\tfrac32\rangle+\sqrt{11}|{-\tfrac32}\rangle+\sqrt8|{-\tfrac92}\rangle.
\end{aligned}$$

The verifier checks all matrix elements of $J_z$ and $J_-$ in it exactly. So $k_{\max}(11/2)=4$. ∎

## 6. Proof of Theorem 2

Take $j=13/2$, $D=14$, $k=6$. The argument is the same. The certificate has 19 squares. Its decimals are in `CERT_13` in `verify_all.py`. The exact calculation gives $\Phi\le-3.9217\times10^{-4}+4.8\times10^{-7}<0$. ∎

## 7. Scope and checks

- **Proved here:** Theorems 1 and 2.
- **Taken from the problem statement:** the four-dimensional example. It is checked again here.
- **Not decided here:** if dimension 5 exists at $j=13/2$, and $k_{\max}(j)$ for larger $j$.
- **How the certificate was found.** I solved a small semidefinite program for the invariants $A_L$ and $y_{abc}$. The search used floating-point numbers. The proof does not depend on it.
- **The margin is small, but it is exact.** The remainder is about 6700 times smaller than $\eta$. In floating point, the same program is feasible at the non-physical value $k=4.999$. So this method excludes $k=5$ only just. Exact arithmetic is therefore necessary, and it is used.
- **Independent cross-check.** The verifier also computes $\Phi$ directly from $12\times12$ matrices, without Lemmas 2 and 3. For a random Hermitian matrix with trace 5 and no rank-1 part it gives $-1.340310\times10^{-6}$. The polynomial predicts this value. This part uses floating point and is not part of the proof.
- **Consistency at $k=4$.** On the four-dimensional example all equations hold and all squares are $\ge0$. The certificate does not exclude $k=4$, as it must not.

**Run:** `python3 -I -B verify_all.py`. Only the Python standard library is needed. It takes about 3 seconds. It makes 36 checks. 19 of them are negative controls, and each wrong input is rejected.

## 8. References

1. E. Serrano-Ensástiga, C. Chryssomalakos and J. Martin, *Quantum metrology of rotations with mixed spin states*, Phys. Rev. A **111**, 022435 (2025), [doi:10.1103/PhysRevA.111.022435](https://doi.org/10.1103/PhysRevA.111.022435). Opened as [arXiv:2404.15548v3](https://arxiv.org/abs/2404.15548). It gives the bound $k_{\max}\le\lfloor j\rfloor$ (Eq. 52 and the text after it), $\mathrm{Tr}\,\rho^2\ge1/k_{\max}$, and numerical values of $k_{\max}$ for $j\le17/2$ (Fig. 2).
2. R. Pereira and C. Paul-Paddock, *Anticoherent subspaces*, J. Math. Phys. **58**, 062107 (2017), [doi:10.1063/1.4986413](https://doi.org/10.1063/1.4986413). Opened as [arXiv:1610.05841v2](https://arxiv.org/abs/1610.05841). Corollary 2 states the largest dimension $\lfloor s+1\rfloor$. This disagrees with [1] and with Theorem 1.

The journal versions were not opened.

## Appendix. The certificate for $j=11/2$, $k=5$

**Squares.** Each line is one vector $x^{(t)}$. The line `P 3/2 : 4:7.68e-01 ...` means $X=P$, $J=3/2$, $x_4=0.768\ldots$. Labels that are not listed have $x_L=0$.

```text
P 3/2 : 4:7.6857214160e-01 5:-2.0329825970e+00 6:1.1035061695e-01 7:-3.5273418462e+00
P 3/2 : 4:1.0638797494e+00 5:-9.5872806464e-02 6:-2.7065356876e-01 7:1.7354599094e+00
P 7/2 : 2:5.9857618011e-02 3:-2.4457666855e-01 4:-5.0014883760e-02 5:-9.0057489460e-02 6:-3.1839595515e-02 7:-1.2620677873e-02 8:4.2332218994e-02 9:1.8149289287e-02
P 7/2 : 2:8.2619843952e-02 3:-3.1387697214e-02 4:9.6474736546e-02 5:3.1293220604e-02 6:4.4429202759e-02 7:1.8328777586e-02 8:-6.0906029334e-02 9:-1.0769681974e-01
P 7/2 : 2:-2.4951152534e-02 3:1.4887476636e-02 4:5.2824186262e-02 5:-7.0584118134e-02 6:-1.7985510942e-02 7:-1.5255295799e-02 8:2.0920109009e-02 9:5.1874637014e-02
P 9/2 : 2:1.2810518629e-01 3:-9.6817660298e-02 4:5.6614801550e-02 5:-1.6948884347e-02 6:-1.9492500359e-02 7:6.5937231551e-02 8:-2.1322009510e-02 9:-3.4888916248e-03 10:-2.3109543274e-02
P 9/2 : 2:-4.2748572619e-02 3:-2.6590395142e-02 4:-2.1723832612e-02 5:-1.0800606055e-01 6:-1.8960034511e-02 7:-2.8367464649e-03 8:-2.5763834741e-02 9:1.9244482811e-02 10:-3.5672243624e-02
P 9/2 : 2:-3.0039424729e-02 3:-3.3461627005e-02 4:5.6305893466e-03 5:1.5352809591e-02 6:-2.6341092262e-03 7:-7.9993043262e-03 8:-3.9460067938e-03 9:-3.1626514020e-03 10:-5.1168936822e-03
P 13/2 : 2:3.1474880611e-02 3:-8.8845590854e-02 4:-3.1759822104e-03 5:-1.2930947306e-02 6:8.5463118538e-04 7:-4.4787293573e-04 8:-4.7599187221e-03 9:4.3850293085e-03 10:-2.3913150353e-03 11:9.8773456412e-04
P 13/2 : 2:-3.6195422330e-02 3:1.6151708777e-03 4:3.3376424327e-02 5:-2.1487779813e-02 6:-3.9784440539e-03 7:4.5948089822e-03 8:-2.1737388043e-03 9:8.9690297779e-04 10:-1.1724808488e-03 11:8.1302378585e-04
P 15/2 : 2:-9.0691800234e-02 3:3.7968621977e-02 4:-8.0298191124e-03 5:-1.1555875148e-02 6:1.8293600276e-02 7:-2.3032812312e-03 8:7.6239649908e-03 9:-2.1505070459e-03 10:3.0025973982e-04 11:6.1087414823e-04
P 15/2 : 2:3.6182988805e-02 3:-6.2269441954e-02 4:-1.2282317373e-02 5:-2.9213074005e-02 6:4.4223752847e-03 7:5.0697384410e-03 8:2.0194238830e-03 9:-5.4131820254e-04 10:2.9837220506e-04 11:1.7022580923e-04
P 17/2 : 3:3.3052786266e-02 4:5.4178537569e-02 5:-6.8531171583e-03 6:-1.5638490628e-02 7:2.5556703472e-03 8:-5.5790055338e-03 9:3.1887409709e-03 10:-2.0821174977e-03 11:4.9147915202e-04
P 17/2 : 3:-4.7050266535e-03 4:1.2990322184e-02 5:-4.4193157302e-04 6:1.6917317898e-03 7:1.0862124238e-03 8:5.2109164712e-04 9:-1.5504431409e-04 10:1.3976795142e-04 11:-4.2109198197e-05
P 19/2 : 4:9.3507771275e-03 5:-2.8186603366e-03 6:-3.9291552554e-03 7:-7.8425447758e-03 8:-4.7133892682e-03 9:-2.6369170926e-03 10:-1.0477869440e-03 11:-1.5975307989e-04
Q 13/2 : 2:8.4554698146e-03 3:1.3136263427e-02 4:1.8441160449e-02 5:-3.1182372772e-02 6:3.5745935632e-02 7:-3.3012620922e-02 8:1.9329222003e-02 9:-1.4686468935e-02 10:8.1365095094e-04 11:1.8852376980e-03
Q 15/2 : 2:-9.3637985589e-02 3:4.0888405817e-02 4:1.2469611915e-02 5:4.0639628041e-03 6:1.7722630324e-02 7:-1.4713465687e-02 8:1.0274545490e-02 9:-6.0551119242e-03 10:4.1498320066e-03 11:-1.2494163076e-03
Q 15/2 : 2:1.2617924993e-03 3:1.0101087687e-02 4:7.3092577320e-03 5:-1.6528567815e-04 6:-2.6634004361e-04 7:7.7505511703e-04 8:-2.6861631646e-04 9:2.1511928428e-04 10:-1.0128624442e-04 11:2.8618293704e-05
```

**Multipliers.** The line `e K` gives $\lambda_K$. The line `g K,R` gives $\mu_{KR}$.

```text
e 0 : -8.5906269495e-03
e 2 : -5.9797512362e-04
e 3 : 2.6277824831e-03
e 4 : 3.1574258459e-03
e 5 : 1.5095918460e-03
e 6 : 9.6644915601e-04
e 7 : -5.3556889559e-05
e 8 : -1.4567426916e-03
e 9 : -1.6920582003e-03
e 10 : -1.0908391911e-03
e 11 : 4.8000182215e-04
g 1,0 : -8.4114837523e-05
g 1,2 : 4.4378064641e-04
g 2,3 : -4.7278182794e-04
g 3,2 : 1.3547344230e-05
g 3,4 : -2.6355216918e-04
g 4,3 : -2.3402994696e-06
g 4,5 : 6.2566726434e-05
g 5,4 : 3.4619377715e-06
g 5,6 : -7.0676471698e-05
g 6,5 : -1.6772436288e-06
g 6,7 : 3.3751196686e-05
g 7,6 : -8.7612234369e-06
g 7,8 : -1.6608276119e-05
g 8,7 : 1.5356134584e-05
g 8,9 : 4.1729152226e-06
g 9,8 : -1.5059749600e-05
g 9,10 : 1.1009012139e-05
g 10,9 : 1.6524199876e-05
g 10,11 : -1.0262058622e-05
g 11,10 : 9.9115082793e-06
```
