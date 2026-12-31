# PC-9648 — Exact fourth moments and weak anticoncentration for linear-mode bipartite Gaussian BosonSampling

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claim type: Partial Result.** This is not a full solution. The #P-hardness question of PC-9648 stays open (see §8).

---

## 0. Summary

PC-9648 asks if this problem is #P-hard: estimate $|\mathrm{Per}(V)|^2$ to additive error
$\varepsilon = \prod_i s_i!\prod_j t_j!/(D\cdot\mathrm{poly}(n))$ on at least 3/4 of the random inputs $(U,S,T)$.
Here $U$ is Haar on $U(m)$, $m\ge 2.1n$, $D=\binom{m+n-1}{n}$, and $S,T$ are independent uniform occupation strings.

The proof of any such hardness claim needs an anticoncentration statement for this ensemble. Otherwise the estimator "output 0" may already meet the error target. The source paper [BBD+] (v2, 2025) left anticoncentration open for every BosonSampling variant. Two 2026 preprints have since treated it with the same representation-theoretic method that we use: [KKZO26] and [MTM+26]. **[KKZO26] already proves weak anticoncentration for this exact ensemble** (their Prop. 6). Section 0.1 lists exactly what is prior work and what is new here. This document proves the following exact results. They hold for **every** $m\ge 2$ and every $n\ge 1$. In particular they hold in the regime $m\ge 2.1n$ of the card.

* **Theorem A (exact second moment).** For every pair $(S,T)$: $\mathbb E_U|\mathrm{Per}(V)|^2=\prod_i s_i!\prod_j t_j!/D$.
  So the card's error scale is exactly $\mathbb E_U|\mathrm{Per} V|^2/\mathrm{poly}(n)$, for every pair.
* **Theorem B (exact fourth moment, collisions allowed).** For every pair $(S,T)$:
  $$\mathbb E_U|\mathrm{Per}(V)|^4=\Big(\prod_i s_i!\prod_j t_j!\Big)^2\sum_{\substack{0\le J\le n\\ J\equiv n\ (2)}}\frac{a_J(S)\,a_J(T)}{d_{(n+J,\,n-J)}(m)},\qquad a_J(S)=\frac{2J+1}{2}\int_{-1}^{1}P_J(x)\prod_{i=1}^{m}P_{s_i}(x)\,dx .$$
  $P_k$ is the Legendre polynomial. $d_{(p,q)}(m)$ is the dimension of the $U(m)$ irrep with two-row Young diagram $(p,q)$.
* **Theorem C (averaged moment ratio).** Let $R(S,T)=\mathbb E_U|\mathrm{Per}V|^4/(\mathbb E_U|\mathrm{Per}V|^2)^2$. Then for every $m\ge2$, $n\ge 1$:
  $$\bar R(n,m):=\mathbb E_{S,T}\,R(S,T)=\sum_{k=0}^{\lfloor n/2\rfloor}t_k(n,m)\;<\;n+1 ,$$
  with an explicit closed form for each $t_k$. Each $t_k(n,m)$ increases strictly in $m$ (within each parity class of $m$). As $m\to\infty$, $\bar R(n,m)\to n+1$. This limit is the Aaronson–Arkhipov value for Gaussian matrices.
* **Corollary D (weak anticoncentration with the explicit constant $1/(n+1)$; the qualitative statement is prior work, [KKZO26] Prop. 6).** For every $\theta\in[0,1)$, every $m\ge 2$, $n\ge 1$:
  $$\Pr_{U,S,T}\Big[\,p_U(S,T)\ge \frac{\theta}{D^2}\Big]=\Pr_{U,S,T}\Big[|\mathrm{Per}V|^2\ge\theta\,\frac{\prod s_i!\prod t_j!}{D}\Big]\;\ge\;\frac{(1-\theta)^2}{\bar R(n,m)}\;>\;\frac{(1-\theta)^2}{n+1}.$$
  Also, for every $K\ge1$, at least a $1-1/K$ fraction of pairs $(S,T)$ satisfy $\Pr_U[\,|\mathrm{Per}V|^2\ge\theta\,\mathbb E_U|\mathrm{Per}V|^2]>(1-\theta)^2/(K(n+1))$.
* **Corollary F (collision entropy).** $\mathbb E_U\sum_{S,T}p_U(S,T)^2=\bar R(n,m)/D^2<(n+1)/D^2$. So $\mathbb E_U H_2(p_U)>2\ln D-\ln(n+1)$.
* **Proposition E (averaging over $S$ is needed).** For $S=n e_1$ and collision-free $T$, $\Pr_U[|\mathrm{Per}V|^2\ge\theta\,\mathbb E_U|\mathrm{Per}V|^2]\le \rho_n/\sqrt\theta$, with an exact Gamma-function formula for $\rho_n$. For $m=\lceil 2.1n\rceil$ and every even $n\in[10,200]$ we verify $\rho_n^2<e^{-0.14n}$ rigorously. So pointwise anticoncentration fails for some pairs. The averaging over $S,T$ in Corollary D cannot be removed. (This is related to [KKZO26] Eq. (98), which bounds the moment ratio for a single source; our bound is on the probability itself.)

`verify_all.py` checks every identity above with exact rational arithmetic. Theorems A and B are also checked against an independent ground truth: Weingarten calculus. Check 13 compares our formulas with the published closed form of [MTM+26] (Theorem 1, Eq. (40)) for a collision-free input. They agree exactly in all 75 tested cases ($1\le n\le8$, $n\le m\le13$).

### 0.1 Prior work and what is new (read this first)

**Prior work, not claimed here:**
* The decomposition $\mathrm{Sym}^n\otimes\mathrm{Sym}^n\cong\bigoplus_k S_{(2n-k,k)}$ and the Schur-lemma formula for $\mathbb E_U p^2$ for any input and output. See [KKZO26] Eq. (20) and Prop. 1, Eq. (30); [MTM+26] Lemma 1 and Prop. 2, Eq. (33), which credit [ADKH25]; and, for collision-free minors, [Nez21]. Step 1 of our Theorem B is this formula.
* Theorem A (Schur orthogonality). This is standard.
* **Weak anticoncentration for this ensemble.** [KKZO26] Sec. VI.2, Eq. (53), treats Scattershot / Twofold Scattershot Boson Sampling postselected to $n$ photons per leg. With $d=m$ sources this is exactly the card's distribution. Their Prop. 6, Eq. (97), proves $\mathrm{AC_{SBS}}(m,n,m)=\Omega(mn/(m+n))$ and $O(\sqrt{mn})$, and states that the distribution "weakly anticoncentrates when d=m". Their $\mathrm{AC_{SBS}}$ (Eq. (96)) is our $\bar R(n,m)$. So the qualitative content of Corollary D is theirs. [KKZO26] says that it does not cover "Bipartite Gaussian Boson Sampling". However, the postselected bipartite distribution of [BBD+] Eq. (20) coincides with their Eq. (53) at $d=m$.
* The failure of anticoncentration when all photons enter one mode is related to [KKZO26] Eq. (98). There, for $d=1$, $\mathrm{AC_{SBS}}(m,n,1)\ge\exp(\Theta(n))$ when $m=\Omega(n)$.

**New here (to the best of our search; see README):**
1. **Legendre closed form for every pair** (Theorem B, Steps 2–3). The overlaps $\langle SS|P_{(n+J,n-J)}|SS\rangle$ equal $a_J(S)=\frac{2J+1}2\int_{-1}^1P_J\prod_iP_{s_i}$. The route is an exact Casimir identity $C_{U(m)}=C_{U(2)}+(m-2)N$ and per-mode spins $j_i=s_i$. [KKZO26] computes the same overlaps with bosonic swap operators and an algorithm. [MTM+26] uses $\mathfrak{sl}_2$ ladder maps for a collision-free input. We found no Legendre or Gegenbauer expression in either paper.
2. **The sharp uniform bound $\bar R(n,m)<n+1$ for every $m\ge2$, $n\ge1$** (Theorem C). Each term increases strictly in $m$, and $\lim_{m\to\infty}\bar R=n+1$. This sharpens the upper bound $O(\sqrt{mn})$ of [KKZO26] Prop. 6 to an explicit, non-asymptotic constant. No bound that is uniform in $m$ can be smaller, because $\bar R\to n+1$. Together with their lower bound, it gives $\bar R=\Theta(n)$ when $m=\Theta(n)$.
3. **The explicit Paley–Zygmund constant $(1-\theta)^2/(n+1)$, uniform in $m$** (Corollary D). It equals the Aaronson–Arkhipov Gaussian constant.
4. **A direct probability bound for pointwise failure** (Proposition E). It uses the half-moment $\mathbb E\sqrt X$, not the moment ratio.
5. **An independent exact consistency check** between the bipartite formulas and [MTM+26] Theorem 1.

---

## 1. Model and notation

$m\ge2$ modes per half, $n\ge1$ photons per half. Let $\Phi_{m,n}$ be the set of occupation tuples $S=(s_1,\dots,s_m)\in\mathbb Z_{\ge0}^m$ with $\sum s_i=n$. Then $D:=|\Phi_{m,n}|=\binom{m+n-1}{n}$.
For a matrix $A$, let $A[S|T]$ be the $n\times n$ matrix in which row $i$ of $A$ appears $s_i$ times and column $j$ appears $t_j$ times. The card's matrix is $V=U[S|T]$.

**Bosonic Fock space.** We use the polynomial (Bargmann) model. $\mathrm{Sym}^n(\mathbb C^m)$ is the space of homogeneous degree-$n$ polynomials in $x_1,\dots,x_m$. The inner product is $\langle x^A,x^B\rangle=\delta_{AB}\prod_i A_i!$. The Fock state is $|S\rangle=x^S/\sqrt{\prod s_i!}$; these $D$ states form an orthonormal basis. $a_i^\dagger$ is multiplication by $x_i$, and $a_i=\partial/\partial x_i$. A matrix $A\in GL(m)$ acts by $\varphi(A)f(x)=f(A^{\mathsf T}x)$, that is, $\varphi(A)\,x_j=\sum_i A_{ij}x_i$. For $U$ unitary, $\varphi(U)$ is unitary. $\varphi$ restricted to $\mathrm{Sym}^n$ is the irreducible representation $(n)$ of $U(m)$.

**Lemma 1 (amplitudes).** $\langle S|\varphi(A)|T\rangle=\mathrm{Per}(A[S|T])/\sqrt{\prod_i s_i!\prod_j t_j!}$.

*Proof.* $\varphi(A)|T\rangle=\prod_j(\sum_iA_{ij}x_i)^{t_j}/\sqrt{\prod t_j!}$. Expand the product of $n$ linear forms, one form for each column of $A[S|T]$. The coefficient of $x^S$ is $\mathrm{Per}(A[S|T])/\prod_i s_i!$: each assignment of the $n$ factors to the $n$ row slots is counted $\prod s_i!$ times. Then $\langle S|\cdot\rangle$ multiplies this coefficient by $\|x^S\|^2/\sqrt{\prod s_i!}=\sqrt{\prod s_i!}$. ∎ *(Verified: Check 1, 661 exact cases.)*

**The bipartite GBS probability.** Prepare $m$ two-mode squeezed vacua with one common squeezing $r$. Condition on $n$ photons in each half. The two-mode squeezed vacuum is $\propto\sum_k\tanh^k r\,|k\rangle|k\rangle$ for each pair. On the sector with $n$ photons per half, the weight $\tanh^n r$ is common to all terms. So the conditioned state is $D^{-1/2}\sum_{S\in\Phi_{m,n}}|S\rangle|S\rangle$. Now apply $\varphi(U)$ to the second half. The amplitude of outcome $(S,T)$ is $D^{-1/2}\langle T|\varphi(U)|S\rangle=D^{-1/2}\mathrm{Per}(U^{\mathsf T}[S|T])/\sqrt{\prod s_i!\prod t_j!}$. The matrix $U^{\mathsf T}$ is again Haar-distributed, so we rename it $U$. The probability of the outcome $(S,T)$ is then
$$p_U(S,T)=\frac{|\langle S|\varphi(U)|T\rangle|^2}{D}=\frac{|\mathrm{Per}\,U[S|T]|^2}{D\prod_is_i!\prod_jt_j!}.$$
This is the formula on the card. It is also Eq. (20) of [BBD+] with $|\mathcal S_{m,n}|=D$. We write $X(S,T):=|\langle S|\varphi(U)|T\rangle|^2=D\,p_U(S,T)$.

---

## 2. Theorem A (exact second moment)

**Theorem A.** For all $S,T\in\Phi_{m,n}$: $\mathbb E_U X(S,T)=1/D$. Equivalently, $\mathbb E_U|\mathrm{Per}V|^2=\prod s_i!\prod t_j!/D$ and $\mathbb E_U\,p_U(S,T)=1/D^2$.

*Proof.* $\varphi|_{\mathrm{Sym}^n}$ is an irreducible unitary representation of dimension $D$. Schur orthogonality gives $\int|\langle e|\varphi(U)|f\rangle|^2dU=1/D$ for unit vectors $e,f$. ∎

*Remarks.* (i) For each fixed $U$, $\sum_Tp_U(S,T)=1/D$ and $\sum_Sp_U(S,T)=1/D$, because $\varphi(U)$ is unitary. So both marginals of $p_U$ are exactly uniform. (ii) So the card's error $\varepsilon$ equals $\mathbb E_U|\mathrm{Per}V|^2/\mathrm{poly}(n)$ for **every** pair $(S,T)$, not only on average. *(Verified: Check 2 uses exact rational orthogonal matrices for the unitarity sums. Check 4 compares Theorem A with the Weingarten value in 64 cases.)*

---

## 3. Representation-theory lemmas

Let $W=\mathrm{Sym}^n(\mathbb C^m)\otimes\mathrm{Sym}^n(\mathbb C^m)$. Model $W$ as the bihomogeneous polynomials of degree $(n,n)$ in $x_1..x_m$ (copy $a$) and $y_1..y_m$ (copy $b$). Write $c_{1,i}=a_i$ and $c_{2,i}=b_i$.

**Lemma 2 (two-row dimensions).** By the hook-content formula [EC2], $d_\lambda(m)=\prod_{\square\in\lambda}(m+c(\square))/h(\square)$. For $\lambda=(p,q)$ this gives $d_{(p,q)}(m)=\frac{p-q+1}{p+1}\binom{p+m-1}{p}\binom{q+m-2}{q}$.
*(Verified: Check 9 compares the closed form with the hook-content product in 1050 cases.)*

**Lemma 3 (Pieri).** For $m\ge2$, $W\cong\bigoplus_{k=0}^{n}V_{(2n-k,k)}$ as a $U(m)$-representation. Each summand appears once (multiplicity-free).
*(This is Pieri's rule [FH] with $\lambda=(n)$, $k=n$: the horizontal strips of $n$ boxes added to the row $(n)$ give exactly $(2n-k,k)$, $k=0..n$, each once. Irreps with more than $m$ rows vanish, and two-row diagrams need $m\ge2$. Check 9 verifies $\sum_kd_{(2n-k,k)}=D^2$. Check 6 verifies, for small cases, that the spectral projectors of the Casimir have traces $d_{(2n-k,k)}$.)*

**Lemma 4 (Casimir identity).** Let $E_{ij}=a_i^\dagger a_j+b_i^\dagger b_j$ (generators of $U(m)$). Let $F_{\alpha\beta}=\sum_ic_{\alpha i}^\dagger c_{\beta i}$ (generators of the commuting $U(2)$). Let $C_m=\sum_{ij}E_{ij}E_{ji}$, $C_2=\sum_{\alpha\beta}F_{\alpha\beta}F_{\beta\alpha}$, and $N$ the total photon number. Then $C_m=C_2+(m-2)N$.

*Proof.* Use $c\,c'^\dagger=c'^\dagger c+[c,c']$ to normal-order:
$C_m=\sum c_{\alpha i}^\dagger c_{\beta j}^\dagger c_{\alpha j}c_{\beta i}+mN$ and
$C_2=\sum c_{\alpha i}^\dagger c_{\beta j}^\dagger c_{\beta i}c_{\alpha j}+2N$.
The annihilators commute, so the two quartic sums are equal. ∎

**Lemma 5 (Casimir eigenvalue).** $C_m$ acts on an irrep $V_\lambda\subseteq W$ as the scalar $c_\lambda=\sum_i\lambda_i(\lambda_i+m+1-2i)$.

*Proof.* $C_m$ commutes with all $E_{ij}$, so by Schur's lemma it is a scalar on $V_\lambda$. Write $C_m=\sum_iE_{ii}^2+\sum_{i<j}(E_{ii}-E_{jj})+2\sum_{i<j}E_{ji}E_{ij}$. Apply it to a highest-weight vector ($E_{ij}v=0$ for $i<j$, $E_{ii}v=\lambda_iv$). The result is $\sum\lambda_i^2+\sum_{i<j}(\lambda_i-\lambda_j)=\sum_i\lambda_i(\lambda_i+m+1-2i)$. ∎

**Lemma 6 (isotypic projectors are total-spin projectors).** Let $\mathbf J$ be the $SU(2)$ spin built from $F$: $J_z=(F_{11}-F_{22})/2$, $J_+=F_{12}$, $J_-=F_{21}$. On $W$ we have $N=2n$ and $C_2=N^2/2+2\mathbf J^2$. Therefore $C_m=2n^2+2n(m-2)+2\mathbf J^2$. For $\lambda=(2n-k,k)$, Lemma 5 gives $c_\lambda=4n^2-4nk+2k^2+2nm-2n-2k$. This equals $2n^2+2n(m-2)+2J(J+1)$ with $J=n-k$. The values $J(J+1)$, $J=0..n$, are distinct. So the $U(m)$-isotypic projector $P_{(2n-k,k)}$ on $W$ equals the spectral projector $\Pi_{J=n-k}$ of $\mathbf J^2$.

*Proof.* $F_{11}^2+F_{22}^2=N^2/2+2J_z^2$ and $F_{12}F_{21}+F_{21}F_{12}=2(J_x^2+J_y^2)$. The rest follows from Lemmas 3–5. ∎ *(Verified: Check 6 tests $C_m=C_2+(m-2)N$ on every basis monomial. It also tests $\prod_k(C_m-c_k)=0$ through the projector traces, for $(n,m)\in\{(1,2),(2,2),(2,3),(3,2),(2,4),(3,3)\}$.)*

**Lemma 7 (two-mode rotation amplitude).** Let $R_\beta=\begin{pmatrix}\cos\frac\beta2&-\sin\frac\beta2\\ \sin\frac\beta2&\cos\frac\beta2\end{pmatrix}$ act on one mode pair $(a,b)$. Then $\langle s,s|\varphi(R_\beta)|s,s\rangle=P_s(\cos\beta)$.

*Proof.* By Lemma 1, the amplitude is the coefficient of $x^sy^s$ in $(cx+\sigma y)^s(-\sigma x+cy)^s$, with $c=\cos\frac\beta2$ and $\sigma=\sin\frac\beta2$. This coefficient is $\sum_r\binom sr^2(-1)^rc^{2(s-r)}\sigma^{2r}=\sum_r\binom sr^2(\tfrac{x+1}2)^{s-r}(\tfrac{x-1}2)^r$ with $x=\cos\beta$. That sum is the explicit form of $P_s(x)$: DLMF 18.5.8 with $\alpha=\beta=0$, together with $P_n=P^{(0,0)}_n$ (DLMF 18.7.9). ∎ *(Verified: Check 7 tests the explicit sum for $s\le20$, and tests the permanent amplitude at three rational Pythagorean angles for $s\le4$.)*

*Consequence (Wigner $d^J_{00}$).* For a single mode pair with $2J$ photons, the space $\mathrm{Sym}^{2J}(\mathbb C^2)$ is the irreducible spin-$J$ representation, and $|J,J\rangle_{ab}$ is its $J_z=0$ vector. The operator $\varphi(R_\beta)$ equals $e^{-i\beta J_y}$ (up to the sign convention of $\beta$, and the result is even in $\beta$). So Lemma 7 says $d^J_{00}(\beta)=P_J(\cos\beta)$. We do not need this fact from outside.

---

## 4. Theorem B (exact fourth moment with collisions)

**Theorem B.** For all $S,T\in\Phi_{m,n}$ and $m\ge2$:
$$\mathbb E_U X(S,T)^2=\sum_{\substack{0\le J\le n\\J\equiv n\,(2)}}\frac{a_J(S)a_J(T)}{d_{(n+J,n-J)}(m)},\qquad a_J(S)=\frac{2J+1}2\int_{-1}^1P_J(x)\prod_iP_{s_i}(x)\,dx.$$
Also $a_J(S)\ge0$, $\sum_Ja_J(S)=1$, and $a_J(S)=0$ for $J\not\equiv n\pmod 2$.

*Proof.* **Step 1 (twirl).** $X^2=|\langle S|\varphi(U)|T\rangle|^4=|\langle SS|\varphi(U)^{\otimes2}|TT\rangle|^2$. Let $\mathcal T(Y)=\int\varphi(U)^{\otimes2}Y\varphi(U)^{\dagger\otimes2}dU$. This operator commutes with the $U(m)$ action. By Lemma 3, $W$ is multiplicity-free. So Schur's lemma gives $\mathcal T(Y)=\sum_\lambda\mathrm{Tr}(P_\lambda Y)P_\lambda/d_\lambda$. Hence
$$\mathbb EX^2=\langle SS|\mathcal T(|TT\rangle\langle TT|)|SS\rangle=\sum_\lambda\frac{\langle SS|P_\lambda|SS\rangle\langle TT|P_\lambda|TT\rangle}{d_\lambda}.$$
**Step 2 (spin).** By Lemma 6, $\langle SS|P_{(2n-k,k)}|SS\rangle=\|\Pi_{J}\,|SS\rangle\|^2$ with $J=n-k$, so $\lambda=(n+J,n-J)$.
**Step 3 (Legendre).** $e^{-i\beta J_y}=\bigotimes_i\varphi(R_\beta)_{(a_i,b_i)}$ is a product over modes. Also $|SS\rangle=\bigotimes_i|s_i,s_i\rangle_{a_ib_i}$. Lemma 7 gives $\langle SS|e^{-i\beta J_y}|SS\rangle=\prod_iP_{s_i}(\cos\beta)$. Now $|SS\rangle$ has $J_z=0$, and $e^{-i\beta J_y}$ commutes with $\mathbf J^2$. Inside the spin-$J$ isotypic space, the $J_z=0$ vectors are $|J,0\rangle\otimes|\alpha\rangle$. On these vectors $e^{-i\beta J_y}$ has matrix element $d^J_{00}(\beta)\delta_{\alpha\alpha'}=P_J(\cos\beta)\delta_{\alpha\alpha'}$ (Lemma 7, consequence). So
$$\prod_iP_{s_i}(x)=\sum_{J}\|\Pi_J|SS\rangle\|^2P_J(x),\qquad x\in[-1,1].$$
This is a polynomial identity. Legendre orthogonality ($\int P_JP_{J'}=\frac{2}{2J+1}\delta_{JJ'}$) gives $\|\Pi_J|SS\rangle\|^2=a_J(S)$. Then $a_J\ge0$ and $\sum_J a_J=\||SS\rangle\|^2=1$. Parity: $P_s(-x)=(-1)^sP_s(x)$. ∎

*Verification.* Check 5 compares Theorem B with an independent Weingarten computation [CS06] of $\mathbb E|\mathrm{Per}V|^4$. It covers 64 cases with $n=2,3$, $m=2,\dots,5$, and collisions on both sides. Check 6 compares $a_J(S)$ with the Casimir projectors, built explicitly in Fock space. Check 8 verifies the expansion, $a_J\ge 0$ and $\sum a_J=1$.

*Sanity limits.* (i) $n=1$: $R=2m/(m+1)$, which is $\mathbb E|U_{11}|^4/(\mathbb E|U_{11}|^2)^2$. (ii) Collision-free $S,T$, $m\to\infty$: $R\to n+1$. This is the Aaronson–Arkhipov fourth moment of Gaussian permanents ([AA13], Lemma 8.8: $\mathbb E[P_n^2]=n+1$ for $P_n=|\mathrm{Per}X|^2/n!$). It follows from Theorem C's limit below, because $S,T$ are then collision-free. (iii) $S=T=ne_1$: $a_J=\delta_{Jn}$, so $R=D^2/\binom{m+2n-1}{2n}$. At $m=\lceil2.1n\rceil$ this is exponentially large: 19.04 at $n=4$, 899.9 at $n=8$, 54294 at $n=12$.

---

## 5. Theorem C (average over $S,T$: the ratio is below $n+1$)

Let $R(S,T)=D^2\,\mathbb E_UX^2$ (by Theorem A, $R=\mathbb EX^2/(\mathbb EX)^2$). Let $\bar a_J=D^{-1}\sum_Sa_J(S)$.

**Lemma 8 (Gegenbauer average).** $\sum_{S\in\Phi_{m,n}}\prod_iP_{s_i}(x)=C^{(m/2)}_n(x)$.
*Proof.* $\sum_{s\ge0}P_s(x)z^s=(1-2xz+z^2)^{-1/2}$ [DLMF 18.12.11]. Take the product over the $m$ modes: $(1-2xz+z^2)^{-m/2}=\sum_nC_n^{(m/2)}(x)z^n$ [DLMF 18.12.4]. Compare the coefficients of $z^n$. ∎

**Lemma 9 (closed form).** For $0\le k\le\lfloor n/2\rfloor$:
$$D\,\bar a_{n-2k}=\frac{(m/2)_{n-k}\,((m-1)/2)_k\,(n-2k+\tfrac12)}{(\tfrac12)_{n-k+1}\,k!}.$$
*Proof.* $D\bar a_J=\frac{2J+1}2\int P_JC_n^{(m/2)}$ (Lemma 8). This is the coefficient of $P_J=C^{(1/2)}_J$ in the connection formula DLMF 18.18.16. In DLMF notation that formula reads $C^{(\mu)}_n=\sum_\ell\frac{\lambda+n-2\ell}{\lambda}\frac{(\mu)_{n-\ell}}{(\lambda+1)_{n-\ell}}\frac{(\mu-\lambda)_\ell}{\ell!}C^{(\lambda)}_{n-2\ell}$. Put $\mu=m/2$ and $\lambda=1/2$, and use $(\tfrac12)_{j+1}=\tfrac12(\tfrac32)_j$. The DLMF coefficient becomes exactly the displayed expression. ∎ *(Check 8 verifies Lemmas 8 and 9 directly: by enumerating $S$ for $n\le6$, $m\le5$, and by exact integration for $n\le12$, $m\le14$.)*

S and T are independent. So
$$\bar R(n,m)=\mathbb E_{S,T}R=D^2\sum_J\frac{\bar a_J^2}{d_{(n+J,n-J)}}=\sum_{k=0}^{\lfloor n/2\rfloor}t_k(n,m),\qquad t_k=\frac{(D\bar a_{n-2k})^2}{d_{(2n-2k,2k)}(m)}.$$

**Theorem C.** For all $n\ge1$, $m\ge2$: $\bar R(n,m)<n+1$. Also $\lim_{m\to\infty}\bar R(n,m)=n+1$.

*Proof.* **(i) Monotonicity.** Write $p=2n-2k$, $q=2k$. Use $(x+1)_j/(x)_j=(x+j)/x$ and Lemma 2:
$$\frac{t_k(n,m+2)}{t_k(n,m)}=\frac{(m+p)^2(m+q-1)^2}{m^2(m-1)^2}\cdot\frac{m(m+1)\,m(m-1)}{(m+p)(m+p+1)(m+q)(m+q-1)}=\frac{(m+p)(m+q-1)(m+1)}{(m-1)(m+p+1)(m+q)}.$$
Numerator minus denominator equals $m(p+q)+2pq+q-p\ge 2(p+q)+2pq+q-p=p+3q+2pq>0$ for $m\ge2$, because $p\ge 1$. So $t_k(n,m)$ increases strictly along $m,m+2,m+4,\dots$.

**(ii) Limit.** $(m/2)_{n-k}((m-1)/2)_k\sim(m/2)^n$, and $d_{(p,q)}(m)\sim\frac{p-q+1}{p+1}\frac{m^{p+q}}{p!\,q!}$. Use $(\tfrac12)_j=(2j)!/(4^jj!)$ and simplify:
$$t_k^\infty:=\lim_{m\to\infty}t_k(n,m)=\frac{2n-4k+1}{2n-2k+1}\cdot\frac{c_k}{c_{n-k}},\qquad c_i:=\binom{2i}{i}4^{-i}.$$
From (i), $t_k(n,m)<t_k^\infty$ for every finite $m\ge2$.

**(iii) Telescoping.** Claim: $\sum_{k=0}^Kt_k^\infty=(2K+1)c_K/c_{n-K}$. It holds for $K=0$. Use $c_{K-1}=c_K\frac{2K}{2K-1}$ and $c_{n-K+1}=c_{n-K}\frac{2n-2K+1}{2n-2K+2}$:
$$(2K+1)\frac{c_K}{c_{n-K}}-(2K-1)\frac{c_{K-1}}{c_{n-K+1}}=\frac{c_K}{c_{n-K}}\cdot\frac{(2K+1)(2n-2K+1)-2K(2n-2K+2)}{2n-2K+1}=\frac{c_K}{c_{n-K}}\cdot\frac{2n-4K+1}{2n-2K+1}=t_K^\infty.$$
At $K=\lfloor n/2\rfloor$: if $n$ is even, the sum is $(n+1)\cdot1$. If $n$ is odd, it is $n\,c_K/c_{K+1}=n\cdot\frac{2K+2}{2K+1}=n+1$. So $\sum_kt_k^\infty=n+1$, and $\bar R(n,m)<n+1$. ∎

*(Check 10 verifies the ratio identity exactly for 9744 triples $(n,k,m)$. Check 11 verifies the telescoping identity for $n\le120$ and $\bar R<n+1$ on 1230 pairs. The negative control `bound_n` shows that $n$ in place of $n+1$ fails, so the constant is sharp as $m\to\infty$.)*

**Exact values at the card's scaling** $m=\lceil2.1n\rceil$ (Check 12, truncated decimals): $\bar R=1.5,\ 3.538,\ 7.688,\ 14.714,\ 28.765,\ 42.815$ for $n=1,4,10,20,40,60$. The increments are close to $0.69$ per photon. The linear growth $\bar R=\Omega(n)$ at $m=\Theta(n)$ is proved in [KKZO26] Prop. 6. The slope $\approx0.69$ is our numerical observation only.

---

## 6. Corollaries

**Corollary D (weak anticoncentration).** For every $\theta\in[0,1)$:
$$\Pr_{U,S,T}\big[p_U(S,T)\ge\theta/D^2\big]\ge\frac{(1-\theta)^2}{\bar R(n,m)}>\frac{(1-\theta)^2}{n+1}.$$
*Comparison.* For i.i.d. Gaussian matrices, [AA13] Theorem 8.6 (weak anti-concentration) gives $\Pr[|\mathrm{Per}X|^2\ge\alpha\,n!]>(1-\alpha)^2/(n+1)$. Corollary D gives the same constant for the bipartite linear-optical ensemble, uniformly in $m\ge2$ and with collisions.

*Proof.* Fix $(S,T)$. Paley–Zygmund for $X\ge0$ gives $\Pr_U[X\ge\theta\mathbb EX]\ge(1-\theta)^2(\mathbb EX)^2/\mathbb EX^2=(1-\theta)^2/R(S,T)$. By Theorem A, $X\ge\theta\mathbb EX$ is the same as $p_U\ge\theta/D^2$. Average over $(S,T)$. Since $1/R$ is convex, Jensen gives $\mathbb E[1/R]\ge1/\mathbb E R=1/\bar R$. Then apply Theorem C. ∎

**Corollary D′ (most pairs).** By Markov's inequality, $\Pr_{S,T}[R(S,T)\ge K\bar R]\le1/K$. So for at least a $1-1/K$ fraction of pairs, $\Pr_U[p_U(S,T)\ge\theta/D^2]>(1-\theta)^2/(K(n+1))$. With $K=4$, this holds for at least 3/4 of the pairs $(S,T)$.

**Corollary F (the output distribution is spread out).** For each pair, $\mathbb E_Up_U(S,T)^2=\mathbb E_UX^2/D^2=R(S,T)/D^4$. There are $D^2$ pairs, so $\mathbb E_U\sum_{S,T}p_U(S,T)^2=D^2\cdot\mathbb E_{S,T}R/D^4=\bar R/D^2<(n+1)/D^2$. By Jensen, $\mathbb E_UH_2(p_U)\ge-\ln\mathbb E_U\sum p^2>2\ln D-\ln(n+1)$. Here $H_2$ is the collision (Rényi-2) entropy. The maximum possible value is $2\ln D$.

**Proposition E (pointwise anticoncentration fails for some pairs).** Let $S=ne_1$ and let $T$ be any pattern. Row 1 of $U$ is uniform on the unit sphere of $\mathbb C^m$, so $(|U_{1j}|^2)_j\sim\mathrm{Dirichlet}(1,\dots,1)$. Also $X=\frac{n!}{\prod t_j!}\prod_j|U_{1j}|^{2t_j}$. The Dirichlet moment $\mathbb E\prod w_j^{\alpha_j}=\Gamma(m)\prod\Gamma(\alpha_j+1)/\Gamma(m+\sum\alpha_j)$ gives:
$$\rho^2:=\frac{(\mathbb E\sqrt X)^2}{\mathbb EX}=D\,\frac{n!}{\prod t_j!}\cdot\frac{\Gamma(m)^2\prod_j\Gamma(t_j/2+1)^2}{\Gamma(m+n/2)^2}.$$
Markov's inequality on $\sqrt X$ gives $\Pr_U[X\ge\theta\mathbb EX]\le\rho/\sqrt\theta$. For collision-free $T$ and even $n$, $\rho^2=D\,n!\,((m-1)!)^2(\pi/4)^n/((m+n/2-1)!)^2$. Check 12 proves $\rho^2<e^{-0.14n}$ for $m=\lceil2.1n\rceil$ and every even $n\in[10,200]$. It uses exact rationals with $\pi\le 3.14159266$ and a Taylor lower bound for $e^{0.14}$. *(Asymptotic remark, from Stirling, not proved for all $n$: with $m=\alpha n$, $\frac1n\ln\rho^2\to(\alpha+1)\ln(\alpha+1)+\alpha\ln\alpha-(2\alpha+1)\ln(\alpha+\tfrac12)+\ln\frac\pi4\approx-0.1448$ at $\alpha=2.1$.)* So the uniform averaging over $S,T$ in the card is essential. Concentrated inputs such as $S=ne_1$ are exponentially rare ($\Pr_S=m/D$ for "all photons in one mode").

---

## 7. What this means for PC-9648

1. **Error scale.** By Theorem A, the target error $\varepsilon=\prod s!\prod t!/(D\,\mathrm{poly}(n))$ is exactly $\mathbb E_U|\mathrm{Per}V|^2/\mathrm{poly}(n)$, for every pair $(S,T)$.
2. **A necessary condition for the conjecture.** If $\Pr_{U,S,T}[|\mathrm{Per}V|^2<\varepsilon]\ge3/4$, then the estimator "output 0" solves the problem. If the problem were then #P-hard under $\mathrm{BPP^{NP}}$ reductions (the notion used in [BBD+]), we would get $\mathrm{P^{\#P}}\subseteq\mathrm{BPP^{NP}}$. By Toda's theorem this collapses the polynomial hierarchy. So the conjecture needs $\Pr[|\mathrm{Per}V|^2\ge\varepsilon]>1/4$, which is a strong-anticoncentration statement. Corollary D gives the **weak** form with an explicit constant: probability $>(1-\theta)^2/(n+1)$, with $\theta=1/\mathrm{poly}(n)$. Weak anticoncentration itself was first proved for this ensemble by [KKZO26]. It does not reach the constant 1/4. [KKZO26]'s lower bound $\bar R=\Omega(mn/(m+n))$ shows that no fourth-moment (Paley–Zygmund) argument can reach a constant fraction for this ensemble when $m=\Theta(n)$. In contrast, for standard BosonSampling with a collision-free input, [MTM+26] Corollary 2 and [KKZO26] Result 2 give a constant fraction in the linear regime. Averaging over the input pattern $S$ is what makes $\bar R$ grow.
3. **Standard use of weak anticoncentration.** In Stockmeyer-type arguments, weak anticoncentration turns additive-error estimates at the sampling scale into multiplicative-error estimates, on a $1/\mathrm{poly}(n)$ fraction of instances. Corollary D gives this fraction explicitly as $\ge (1-\theta)^2/(n+1)$, uniformly in $m\ge2$.
4. **Why the averaging matters.** Proposition E and §4(iii) show that $R(S,T)$ can be exponentially large, and that pointwise anticoncentration fails for concentrated $S$. Theorem C shows that these pairs are rare enough that the average ratio stays below $n+1$.

---

## 8. Open gaps (stated plainly)

* **The main conjecture is not proved.** We do not prove #P-hardness at the sampling scale. The best known hardness for this ensemble is additive error $e^{-5n\log n-O(n)}$ with failure probability $1/\mathrm{poly}(n)$ (Theorem 8 of [BBD+], stated there for $m=O(n)$). The robustness gap from $e^{-5n\log n}$ to $1/(D^2\mathrm{poly}(n))$ stays open.
* **Strong anticoncentration is not proved.** The fourth-moment method alone cannot give a constant fraction above $1/4$ when $\bar R$ grows with $n$. The numerics in §5 indicate $\bar R\approx0.69n$ at $m=\lceil2.1n\rceil$. Strong anticoncentration needs higher moments or a different method. Sixth moments involve $\mathrm{Sym}^n{}^{\otimes3}$, which is not multiplicity-free, so our method does not extend directly.
* **External inputs used without our own proof:** Pieri's rule (Lemma 3), the hook-content formula (Lemma 2), DLMF 18.5.8 / 18.12.4 / 18.12.11 / 18.18.16, the Dirichlet moment formula, Schur orthogonality, and the Paley–Zygmund inequality. All are classical. Check 9 tests the dimension inputs for small cases. Check 8 tests the DLMF connection formula against direct integration for $n\le12$. Check 6 tests Pieri's decomposition for small cases.
* **Novelty is incremental.** See §0.1. The weak-anticoncentration conclusion and the Schur-lemma moment formula are prior work ([KKZO26], [MTM+26]). Our new content is the Legendre closed form, the sharp uniform constant $n+1$ with monotonicity in $m$, and Proposition E. We did not read Appendix D of [KKZO26] (their explicit bounds, Prop. 12). It may contain sharper explicit constants than the main-text Prop. 6 that we compare with.

---

## 9. References (verified online, 2026-12-31; see README.md for URLs)

* [BBD+] A. Bouland, D. Brod, I. Datta, B. Fefferman, D. Grier, F. Hernandez, M. Oszmaniec, *Complexity-theoretic foundations of BosonSampling with a linear number of modes*, arXiv:2312.00286 (v2, 19 Mar 2025); Phys. Rev. X **16**, 021059 (2026), DOI 10.1103/xc7b-sjm5. Sec. 7: bipartite GBS, Eq. (20), Conjecture 4, Theorems 7–8. Sec. 6: anticoncentration is Conjecture 2; the paper says it "remains open to prove anticoncentration for any variant of BosonSampling".
* [KKZO26] Z. Kolarovszki, Á. Kaposi, Z. Zimborás, M. Oszmaniec, *General framework for anticoncentration and linear cross-entropy benchmarking in photonic quantum advantage experiments*, arXiv:2604.15258 (v1 16 Apr 2026, v2 20 Nov 2026). We read v2 in HTML: Eq. (20), Prop. 1 Eq. (30), Sec. VI.2 Eq. (53)–(54), Eq. (96), Prop. 6 Eq. (97), Eq. (98), Result 2. We did not read Appendix D.
* [MTM+26] H. Mhiri, H. Thomas, L. Monbroussou, U. Chabaud, Z. Holmes, E. Kashefi, *Boson sampling beyond the dilute regime: second moments and anti-concentration*, arXiv:2604.14323 (v1, 15 Apr 2026). Read: Lemma 1, Prop. 2 Eq. (33), Theorem 1 Eq. (40), Theorem 2 Eqs. (42)–(44), Corollary 2 Eq. (46).
* [ADKH25] M. Arienzo, D. Grinko, M. Kliesch, M. Heinrich, *Bosonic randomized benchmarking with passive transformations*, PRX Quantum 6, 020305 (2025), as cited in [MTM+26] for the decomposition. We did not open this paper.
* [AA13] S. Aaronson, A. Arkhipov, *The computational complexity of linear optics*, Theory of Computing **9**(4), 143–252 (2013), DOI 10.4086/toc.2013.v009a004, arXiv:1011.3245. Lemma 8.8 and Theorem 8.6 in §8.3.
* [CS06] B. Collins, P. Śniady, *Integration with respect to the Haar measure on unitary, orthogonal and symplectic group*, Commun. Math. Phys. **264**, 773–795 (2006), DOI 10.1007/s00220-006-1554-3, arXiv:math-ph/0402073. Weingarten function: Prop. 2.3, Eq. (9). Integration formula: Cor. 2.4, Eq. (11).
* [Nez21] S. Nezami, *Permanent of random matrices from representation theory: moments, numerics, concentration, and comments on hardness of boson-sampling*, arXiv:2104.06423.
* [GBA+22] D. Grier, D. J. Brod, J. M. Arrazola, M. B. de Andrade Alonso, N. Quesada, *The complexity of bipartite Gaussian boson sampling*, Quantum **6**, 863 (2022), DOI 10.22331/q-2022-11-28-863, arXiv:2110.06964.
* [DLMF] NIST Digital Library of Mathematical Functions: Eq. 18.5.8, 18.7.9, 18.12.4, 18.12.11, 18.18.16, Table 18.3.1 (Legendre $h_n=2/(2n+1)$), Table 18.9.1 (recurrences used in `verify_all.py`).
* [EC2] R. P. Stanley, *Enumerative Combinatorics* Vol. 2, Cor. 7.21.4 (hook-content formula), as quoted in Stanley, arXiv:0807.0383. We did not inspect the book.
* [FH] W. Fulton, J. Harris, *Representation Theory*, §6.1 (Pieri's rule for $S_\lambda V\otimes\mathrm{Sym}^kV$), as quoted in Gudim, arXiv:1410.0427, §2.3. We did not inspect the book.
