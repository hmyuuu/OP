# PC-3295 — Partial Result

**An energy-weighted RPA sum rule for every exact ground state of the 3D mean-field Fermi gas, and the RPA static structure factor mode by mode**

Contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Status: **Partial Result** (not a Full Solution). The pointwise conjecture of PC-3295 stays open. Section 8 lists exactly what is proved and what is not.

---

## 0. Summary

The card asks for the occupation defect of the exact ground state at each momentum $q$, with precision $o(1/(k_F e(q)))$ near the Fermi surface. We do not prove that. We prove a weaker, exact statement about the true ground state. It is the first rigorous statement about the momentum distribution of the true ground state at the RPA order that we know of.

**Theorem 1 (informal).** Assume the card's hypotheses: $\hat V\ge 0$, radial, nonincreasing, and summable. Then every exact ground state $\Psi$ satisfies
$$
\sum_{q\in\mathbb Z^3} e(q)\,\bigl|n_\Psi(q)-\mathbf 1_{B_F}(q)\bigr| \;=\; \sum_{q\in\mathbb Z^3} e(q)\, n^{\rm RPA}(q) \;+\; o(k_F),
$$
uniformly over all normalized ground states. The same holds for every state whose energy is within $o(k_F)$ of $E_{\rm GS}$. The right-hand side is of exact order $k_F$. Here $n^{\rm RPA}$ is the *discrete* RPA defect of Benedikter–Lill–Naidu (BLN, arXiv:2511.03654), and $e(q)$ is their energy distance to the Fermi surface. The weighted sum covers both sides of the Fermi surface: particles ($q\notin B_F$) and holes ($q\in B_F$).

**Theorem 2 (informal).** Assume $\sum_k\hat V_k|k|<\infty$ and fix $k_0$ with $\hat V_{k_0}>0$. Then every exact ground state has the RPA static structure factor at mode $k_0$, to leading order:
$\langle\rho_{k_0}^*\rho_{k_0}\rangle_\Psi = |L_{k_0}| - \Sigma^{\rm RPA}_{k_0} + o(k_F^2)$, and $\Sigma^{\rm RPA}_{k_0}\asymp k_F^2$.

The method has three parts:

1. An exact Hellmann–Feynman sandwich in the coupling constant (Prop. 2.3). It holds at every finite $k_F$.
2. A new exact identity (Lemma 3.1). It shows that the BLN momentum-distribution formula and the Christiansen–Hainzl–Nam (CHN) correlation-energy formula are Hellmann–Feynman partners: $\sum_q e(q)n^{\rm RPA}(q) = E_{\rm bos}-\partial_\mu E_{\rm bos}$.
3. The published ground-state energy theorems of CHN, used as external inputs at three couplings.

---

## 1. Setting, definitions, external inputs

### 1.1 Model (card PC-3295; BLN §1; CHN23 §1.1)

$\mathbb T^3=\mathbb R^3/(2\pi\mathbb Z^3)$. $B_F=\{q\in\mathbb Z^3: |q|\le k_F\}$ and $N=|B_F|$. The Hamiltonian on $\bigwedge^N L^2(\mathbb T^3)$ is
$$
H_N(\mu)=H_{\rm kin}+\mu\,k_F^{-1}H_{\rm int},\qquad H_{\rm kin}=\sum_{j}(-\Delta_{x_j}),\qquad H_{\rm int}=\sum_{i<j}V(x_i-x_j).
$$
The card's Hamiltonian is $H_N:=H_N(1)$. We use $\hat V_k=\int_{\mathbb T^3}V(x)e^{-ik\cdot x}dx$, so $V(x)=(2\pi)^{-3}\sum_k\hat V_k e^{ik\cdot x}$. This is the convention of both BLN and CHN. Put $\|\hat V\|_1:=\sum_{k\neq0}\hat V_k$.

The zero mode $\hat V_0$ adds the constant $\mu k_F^{-1}(2\pi)^{-3}\hat V_0 N(N-1)/2$ on $\bigwedge^N$. This constant is linear in $\mu$. It also appears in $E_{\rm FS}(\mu)$, so it cancels in every quantity below. Without loss we put $\hat V_0=0$ when we apply CHN24, which assumes no zero mode.

**Hypotheses.**

- **(H2) — the card's class.** $\hat V_k=\hat V_{-k}\ge 0$. $\hat V$ is radial and nonincreasing on $\mathbb Z^3_*$: $\hat V_k\ge\hat V_l$ if $0<|k|\le|l|$. Also $\|\hat V\|_1<\infty$. We read "radially decreasing" in CHN24 Assumption 1.1 as this non-strict monotonicity.
- **(H1) — the CHN23 class.** $\hat V_k=\hat V_{-k}\ge 0$ and $\sum_{k}\hat V_k|k|<\infty$.

Under either hypothesis $V$ is bounded and continuous. $H_N(\mu)$ is self-adjoint on $D(H_{\rm kin})$, is bounded below, and has compact resolvent. Ground states therefore exist, and the ground space has finite dimension. $E(\mu):=\inf\sigma(H_N(\mu))$.

**Fermi sea.** $\psi_{\rm FS}=\bigwedge_{p\in B_F}u_p$. Define $T_{\rm FS}=\sum_{p\in B_F}|p|^2$, $W_{\rm FS}=\langle\psi_{\rm FS},k_F^{-1}H_{\rm int}\psi_{\rm FS}\rangle$, and $E_{\rm FS}(\mu)=T_{\rm FS}+\mu W_{\rm FS}$. This function is **affine in $\mu$**. The correlation energy is $E_c(\mu):=E(\mu)-E_{\rm FS}(\mu)$.

**Momentum distribution.** For normalized $\Psi\in D(H_{\rm kin})$, $n_\Psi(q)=\langle\Psi,a_q^*a_q\Psi\rangle\in[0,1]$ and $\sum_q n_\Psi(q)=N$.

**Energy distance (BLN §1.1, definition of $e(q)$).** Let $\mu_0:=\inf_{p\in B_F^c}|p|^2-\tfrac12$ and $e(q):=\bigl||q|^2-\mu_0\bigr|$.

**Defect and weighted defect.** $\delta n_\Psi(q):=|n_\Psi(q)-\mathbf 1_{B_F}(q)|$ and $K(\Psi):=\sum_q e(q)\,\delta n_\Psi(q)$.

**Lunes (BLN §1.1; CHN23 §1.1).** $L_\ell=B_F^c\cap(B_F+\ell)$, $\lambda_{\ell,p}=\tfrac12(|p|^2-|p-\ell|^2)$, and $g_\ell=k_F^{-1}\hat V_\ell/(2(2\pi)^3)$.

**RPA functions.** For $\ell\in\mathbb Z^3_*$ and $t\ge0$ define
$$
S_\ell(t)=\sum_{p\in L_\ell}\frac{\lambda_{\ell,p}}{t^2+\lambda_{\ell,p}^2},\qquad x_\ell(t)=2g_\ell S_\ell(t)=\frac{\hat V_\ell k_F^{-1}}{(2\pi)^3}\sum_{p\in L_\ell}\frac{\lambda_{\ell,p}}{\lambda_{\ell,p}^2+t^2}.
$$
Also define $F(x)=\log(1+x)-x$ and $G(x)=\log(1+x)-\frac{x}{1+x}$.

**Discrete RPA defect (BLN §1.1, the two defining formulas, transcribed).** For $q\in B_F^c$:
$$
n^{\rm RPA}(q)=\sum_{\ell\in\mathbb Z^3_*}\mathbf 1_{L_\ell}(q)\,\frac1\pi\int_0^\infty\frac{g_\ell\,(t^2-\lambda_{\ell,q}^2)(t^2+\lambda_{\ell,q}^2)^{-2}}{1+2g_\ell\sum_{p\in L_\ell}\lambda_{\ell,p}(t^2+\lambda^2_{\ell,p})^{-1}}\,dt .
$$
For $q\in B_F$, the same expression with $q$ replaced by $q+\ell$ inside the indicator and inside $\lambda$. Write $f_\ell(p):=\frac{g_\ell}{\pi}\int_0^\infty\varphi_{\lambda_{\ell,p}}(t)\,w_\ell(t)\,dt$, with $\varphi_\lambda(t)=\frac{t^2-\lambda^2}{(t^2+\lambda^2)^2}$ and $w_\ell=\frac1{1+x_\ell}$. Then:

- $n^{\rm RPA}(q)=\sum_\ell\mathbf 1_{L_\ell}(q)f_\ell(q)$ for $q\notin B_F$;
- $n^{\rm RPA}(q)=\sum_\ell \mathbf 1_{L_\ell}(q+\ell)f_\ell(q+\ell)$ for $q\in B_F$.

*Remark on the case split.* BLN Theorem 1.1 splits cases by $|q|\ge k_F$ versus $|q|<k_F$. Their defining formulas split by $q\in B_F^c$ versus $q\in B_F$. The two splits differ only at $|q|=k_F$, and there the outside formula gives $0$. We follow the membership split $q\in B_F$, which is consistent with $\mathbf 1_{B_F}$.

**RPA correlation energies (CHN23 §1.2, formula for $E_{\rm corr}$; CHN24 §1.1).** With coupling $\mu$:
$$
E_{\rm bos}(\mu)=\frac1\pi\sum_{\ell\in\mathbb Z^3_*}\int_0^\infty F\bigl(\mu x_\ell(t)\bigr)\,dt,\qquad
E_{\rm ex}(\mu)=\mu^2\,\frac{k_F^{-2}}{4(2\pi)^6}\sum_{k\in\mathbb Z^3_*}\sum_{p,q\in L_k}\frac{\hat V_k\hat V_{p+q-k}}{\lambda_{k,p}+\lambda_{k,q}}.
$$
Define also
$$
\kappa_{\rm RPA}:=\sum_q e(q)\,n^{\rm RPA}(q),\qquad Q:=\frac1\pi\sum_{\ell}\int_0^\infty x_\ell(t)^2\,dt .
$$

### 1.2 External theorems used (all checked in the primary sources; see §10)

- **(E1)** CHN23, Theorem 1.3 [arXiv:2106.11161v3; Forum Math. Pi 11 (2023) e32]. Assume $\hat V_k\ge0$, $\hat V_{-k}=\hat V_k$, and $\sum_k\hat V_k|k|<\infty$. Then for all $\epsilon>0$: $\inf\sigma(H_N)=E_{\rm FS}+E_{\rm corr}+O(k_F^{1-\frac1{94}+\epsilon})$. Here $E_{\rm corr}$ is $E_{\rm bos}(1)$ above (CHN23 §1.2: sum over $k\in\mathbb Z^3_*$, prefactor $1/\pi$, $F(x)=\log(1+x)-x$).
- **(E2)** CHN24, Corollary 1.3 with Assumption 1.1 [arXiv:2405.01386v2; J. Amer. Math. Soc. 40 (2026) 235–316]. Assumption 1.1 reads: $\hat V_k=\hat V_{-k}\ge0$, radially decreasing on $\mathbb Z^3_*$, and $\hat V_k\le C_V|k|^{-2}$. Then for $\beta=1$ and every $\epsilon>0$: $\inf\sigma(H_N)=E_{\rm FS}+E_{\rm corr,bos}+E_{\rm corr,ex}+O(k_F^{5/6+\epsilon})$. Here $E_{\rm corr,bos}=E_{\rm bos}(1)$ and $E_{\rm corr,ex}=E_{\rm ex}(1)$.
- **(E3)** CHN23, Proposition A.1 (appendix "Lattice Estimates and Riemann Sums"). For all $k\in\mathbb Z^3_*$ and $-1<\beta\le0$: $\sum_{p\in L_k}\lambda_{k,p}^\beta\le C\,k_F^{2+\beta}|k|^{1+\beta}$ if $|k|<2k_F$, and $\le C\,k_F^3|k|^{2\beta}$ if $|k|\ge2k_F$. The constant $C$ depends only on $\beta$. We use $\beta=-\tfrac12$ and call the constant $C_A$.
- **(E4)** CHN23, Proposition A.2. $\sum_{p\in L_k}\lambda_{k,p}^{-1}\le C_B k_F$ with $C_B$ independent of $k$ and $k_F$.

Each $O(\cdot)$ in (E1)/(E2) is applied to **one fixed potential at a time**: $\mu V$ for $\mu\in\{1-h,1,1+h\}$, or $V^{(\pm h)}$ in §7. We never need uniformity in $\mu$. (E1) and (E2) apply to $\mu V$ because the hypotheses are invariant under positive scaling of $V$.

---

## 2. Exact facts at every finite $k_F$

**Lemma 2.1 (kinetic identity).** For every normalized $N$-particle $\Psi\in D(H_{\rm kin})$:
$$
\langle\Psi,H_{\rm kin}\Psi\rangle-T_{\rm FS}=\sum_q e(q)\,\delta n_\Psi(q)=K(\Psi)\ge0 .
$$

*Proof.* $\langle H_{\rm kin}\rangle-T_{\rm FS}=\sum_q|q|^2(n(q)-\mathbf 1_{B_F}(q))$. This sum converges absolutely, since $\sum|q|^2n(q)<\infty$. Also $\sum_q(n(q)-\mathbf 1_{B_F}(q))=N-N=0$, so we may subtract $\mu_0\sum_q(n-\mathbf 1_{B_F})$. This gives $\sum_q(|q|^2-\mu_0)(n(q)-\mathbf 1_{B_F}(q))$. By Lemma 2.2(a), $|q|^2-\mu_0>0$ and $n-\mathbf 1_{B_F}=n\ge0$ for $q\notin B_F$. Also $|q|^2-\mu_0<0$ and $n-1\le0$ for $q\in B_F$. So each term is $e(q)\,|n(q)-\mathbf 1_{B_F}(q)|$. $\square$

**Lemma 2.2 (lattice facts).**

- (a) $\sup_{B_F}|q|^2\le\inf_{B_F^c}|p|^2-1$, so $e(q)\ge\tfrac12$ for all $q$.
- (b) For $p\in L_\ell$: $\lambda_{\ell,p}\ge\tfrac12$, and $e(p)+e(p-\ell)=2\lambda_{\ell,p}$.
- (c) $L_\ell\ne\emptyset$, and $\lambda_{\ell,p}\le|\ell|k_F+\tfrac12|\ell|^2$ on $L_\ell$.

*Proof.* (a): squared norms of lattice points are integers, and $|q|\le k_F<|p|$. (b): $p\notin B_F$ and $p-\ell\in B_F$. Then $e(p)=|p|^2-\mu_0$ and $e(p-\ell)=\mu_0-|p-\ell|^2$. Their sum is $|p|^2-|p-\ell|^2=2\lambda_{\ell,p}$, which is a positive integer, hence $\ge1$. (c): pick $p\in B_F$ that maximizes $p\cdot\ell$. If $p+\ell\in B_F$, then $(p+\ell)\cdot\ell>p\cdot\ell$, which contradicts the choice of $p$. So $p+\ell\in L_\ell$. Next, $\lambda_{\ell,p}-\tfrac12|\ell|^2=\ell\cdot(p-\ell)\le|\ell|k_F$. $\square$

**Proposition 2.3 (Hellmann–Feynman sandwich).** Let $h\in(0,1)$, $\delta\ge0$, and let $\Psi$ be normalized with $\langle\Psi,H_N(1)\Psi\rangle\le E(1)+\delta$. Put $D_+=\frac{E_c(1+h)-E_c(1)}h$ and $D_-=\frac{E_c(1)-E_c(1-h)}h$. Then
$$
E_c(1)-D_--\frac\delta h\;\le\;K(\Psi)\;\le\;E_c(1)-D_++\delta\Bigl(1+\frac1h\Bigr).
$$
In particular, for every ground state ($\delta=0$): $E_c(1)-D_-\le K(\Psi)\le E_c(1)-D_+$. Moreover $E_c$ is concave.

*Proof.* Put $w:=\langle\Psi,k_F^{-1}H_{\rm int}\Psi\rangle-W_{\rm FS}$. By Lemma 2.1, $\langle\Psi,H_N(\mu)\Psi\rangle=E_{\rm FS}(\mu)+K+\mu w$. Hence $K+w\le E_c(1)+\delta$, and in fact $K+w=E_c(1)+\delta'$ with $0\le\delta'\le\delta$. The variational principle gives $E_c(\mu)\le K+\mu w=E_c(1)+\delta'+(\mu-1)w$ for every $\mu$.

- At $\mu=1+h$: $w\ge(E_c(1+h)-E_c(1)-\delta')/h$. So $K=E_c(1)+\delta'-w\le E_c(1)-D_++\delta'(1+1/h)$.
- At $\mu=1-h$: $w\le(E_c(1)+\delta'-E_c(1-h))/h$. So $K\ge E_c(1)-D_-+\delta'-\delta'/h\ge E_c(1)-D_--\delta/h$.

Concavity: $E(\mu)$ is an infimum of affine functions of $\mu$, and $E_{\rm FS}$ is affine. $\square$

---

## 3. The RPA side: an exact Hellmann–Feynman identity

**Lemma 3.2 (elementary inequalities, $x\ge0$).**

- $F'(x)=-\frac{x}{1+x}$ and $F''(x)=-\frac1{(1+x)^2}\in[-1,0)$.
- $F(x)-xF'(x)=G(x)$.
- $G'(x)=\frac{x}{(1+x)^2}\ge0$.
- $\frac{x^2}{2(1+x)^2}\le G(x)\le\frac{x^2}2$ and $|F(x)|\le\frac{x^2}2$.

*Proof.* Differentiate. Each inequality holds at $x=0$. The differences have derivatives $\frac{x^3+2x^2}{(1+x)^2}$, $\frac{x^2}{(1+x)^3}$ and $\frac{x^2}{1+x}$, all $\ge0$. (Verifier S3a–S3c, S3h.) $\square$

**Lemma 3.3 (sign and size of each RPA term).** Let $g_\ell>0$. Then $0<f_\ell(p)\le\frac{g_\ell}{2\pi\lambda_{\ell,p}}$. Consequently, for all $q$:
$$
0\le n^{\rm RPA}(q)\le\frac{\|\hat V\|_1}{16\pi^4\,k_F\,e(q)} .
$$
If $\hat V_\ell>0$ for every $\ell\ne0$, then $n^{\rm RPA}(q)>0$ for every $q$.

*Proof.* $-t/(t^2+\lambda^2)$ is an antiderivative of $\varphi_\lambda$ (S3e). So $\int_0^\infty\varphi_\lambda=0$ and $\int_\lambda^\infty\varphi_\lambda=\frac1{2\lambda}$. Since $L_\ell\ne\emptyset$, $x_\ell$ is strictly decreasing, so $w_\ell$ is strictly increasing with values in $(0,1]$. The functions $\varphi_\lambda$ and $w_\ell-w_\ell(\lambda)$ have the same sign. So $\int\varphi_\lambda w_\ell=\int\varphi_\lambda(w_\ell-w_\ell(\lambda))>0$. Also $\varphi_\lambda w_\ell\le0$ on $[0,\lambda]$, so $\int\varphi_\lambda w_\ell\le\int_\lambda^\infty\varphi_\lambda=\frac1{2\lambda}$.

For the bound on $n^{\rm RPA}$: Lemma 2.2(b) gives $\lambda_{\ell,q}\ge e(q)/2$ for $q\notin B_F$, and $\lambda_{\ell,q+\ell}\ge e(q)/2$ for $q\in B_F$. Also $\sum_\ell g_\ell=k_F^{-1}\|\hat V\|_1/(16\pi^3)$.

Full support: for $q\notin B_F$ we have $q\in L_q$. For $q\in B_F$ take $\ell=m e_1$ with $m>2k_F$; then $q+\ell\in L_\ell$. $\square$

(This gives an explicit constant in BLN's bound in Remark 1 after their Theorem 1.1, $|n^{\rm RPA}(q)|\le Ck_F^{-1}e(q)^{-1}$, for summable $\hat V$. It also shows that $n^{\rm RPA}\ge0$.)

**Lemma 3.1 (exact identity: BLN momentum distribution ↔ CHN energy).** Assume $\|\hat V\|_1<\infty$ and fix $k_F$. All series below converge absolutely, $E_{\rm bos}$ is $C^2$ on $[0,\infty)$, and
$$
\kappa_{\rm RPA}=\sum_q e(q)\,n^{\rm RPA}(q)=\frac1\pi\sum_{\ell\in\mathbb Z^3_*}\int_0^\infty G(x_\ell(t))\,dt=E_{\rm bos}(1)-E_{\rm bos}'(1),\qquad |E''_{\rm bos}(\mu)|\le Q .
$$

*Proof.*

*Step 1: regroup by lunes.* All terms are nonnegative (Lemma 3.3), so Tonelli's theorem allows any regrouping. The map $q\mapsto p=q+\ell$ is a bijection from $\{q\in B_F:q+\ell\in L_\ell\}$ to $L_\ell$. So
$$
\kappa_{\rm RPA}=\sum_\ell\sum_{p\in L_\ell}\bigl(e(p)+e(p-\ell)\bigr)f_\ell(p)=\sum_\ell\sum_{p\in L_\ell}2\lambda_{\ell,p}f_\ell(p)\quad\text{(Lemma 2.2(b))}.
$$
This is finite: $2\lambda f\le g_\ell/\pi$, so the total is $\le N\sum_\ell g_\ell/\pi$.

*Step 2: write the lune sum as a derivative.* By S3d, $\frac{d}{dt}\frac{t\lambda}{t^2+\lambda^2}=-\lambda\varphi_\lambda(t)$. So $\sum_{p\in L_\ell}2\lambda_p g_\ell\varphi_{\lambda_p}(t)=-\frac{d}{dt}\bigl(t\,x_\ell(t)\bigr)$. Hence
$$
\sum_{p\in L_\ell}2\lambda_pf_\ell(p)=\frac1\pi\int_0^\infty\frac{-(t x_\ell)'}{1+x_\ell}\,dt .
$$

*Step 3: pointwise identity.* For every $t$ (S3g; the logarithms cancel):
$$
G(x_\ell(t))=\frac{-(tx_\ell)'}{1+x_\ell}+\frac{d}{dt}\Bigl[t\log\bigl(1+x_\ell(t)\bigr)\Bigr].
$$
The boundary term vanishes at both ends: $0\le t\log(1+x_\ell)\le t\,x_\ell\le t\cdot2g_\ell\sum_p\lambda_p/t^2\to0$ as $t\to\infty$, and it is $0$ at $t=0$. Each piece is integrable: $G(x)\le x^2/2$ and $x_\ell\le\min(x_\ell(0),A_\ell t^{-2})$. Therefore $\sum_p2\lambda_pf_\ell(p)=\frac1\pi\int_0^\infty G(x_\ell)\,dt$.

*Step 4: compare with the energy.* For fixed $k_F$, $\int_0^\infty S_\ell^2\,dt=\frac\pi2\sum_{p,q\in L_\ell}(\lambda_p+\lambda_q)^{-1}\le\frac\pi2N^2$ (S3f, and $\lambda\ge\frac12$). So $\sum_\ell\int x_\ell^2\le2\pi N^2\sum_\ell g_\ell^2<\infty$, that is, $Q<\infty$. The bounds $|\partial_\mu F(\mu x)|=\frac{\mu x^2}{1+\mu x}\le\mu x^2$ and $|\partial_\mu^2F(\mu x)|=\frac{x^2}{(1+\mu x)^2}\le x^2$ allow differentiation under $\sum_\ell\int$ (dominated convergence). This gives $E_{\rm bos}'(1)=\frac1\pi\sum\int F'(x_\ell)x_\ell$ and $|E''_{\rm bos}|\le Q$. Finally $F(x)-xF'(x)=G(x)$ (Lemma 3.2). $\square$

**Lemma 3.4 (uniform second-derivative bound; uses (E3)).** For $k_F$ large:
$$
Q\le\frac{C_A^2}{256\pi^6}\,k_F\sum_{\ell\ne0}\hat V_\ell^2|\ell| .
$$
The sum is finite under (H1), where it is $\le\sup\hat V\cdot\sum\hat V_\ell|\ell|$. It is finite under (H2), where it is $\le8\|\hat V\|_1^2$ by Lemma 6.1.

*Proof.* $\frac1\pi\int x_\ell^2=2g_\ell^2\sum_{p,q}(\lambda_p+\lambda_q)^{-1}\le g_\ell^2\bigl(\sum_p\lambda_p^{-1/2}\bigr)^2$, because $\lambda_p+\lambda_q\ge2\sqrt{\lambda_p\lambda_q}$. By (E3) with $\beta=-\frac12$, $\bigl(\sum_p\lambda_p^{-1/2}\bigr)^2\le C_A^2k_F^3|\ell|$ for $|\ell|<2k_F$. For $|\ell|\ge2k_F$ the bound is $C_A^2k_F^6|\ell|^{-2}\le C_A^2k_F^3|\ell|/8$. Finally $g_\ell^2=k_F^{-2}\hat V_\ell^2/(256\pi^6)$. $\square$

---

## 4. Main theorem

**Theorem 1.** Assume (H1) or (H2). Let $R(\mu):=E_c(\mu)-E_{\rm bos}(\mu)-E_{\rm ex}(\mu)$. Here $E_{\rm ex}:\equiv0$ under (H1), and under (H1) we use (E1). Let $\rho_h:=\max_{\mu\in\{1-h,1,1+h\}}|R(\mu)|$.

(i) *(Exact inequality, every $k_F$.)* For every $h\in(0,\frac12]$, $\delta\ge0$, and every normalized $\Psi$ with $\langle\Psi,H_N\Psi\rangle\le E_{\rm GS}+\delta$:
$$
\bigl|K(\Psi)-\kappa_{\rm RPA}\bigr|\le E_{\rm ex}(1)+\frac h2\bigl(Q+2E_{\rm ex}(1)\bigr)+\Bigl(1+\frac2h\Bigr)\rho_h+\delta\Bigl(1+\frac1h\Bigr).
$$

(ii) *(Asymptotics.)* Let $\delta=\delta(k_F)=o(k_F)$. Then
$$
\lim_{k_F\to\infty}\frac1{k_F}\sup\Bigl\{\bigl|K(\Psi)-\kappa_{\rm RPA}\bigr|:\ \|\Psi\|=1,\ \langle\Psi,H_N\Psi\rangle\le E_{\rm GS}+\delta\Bigr\}=0 .
$$
This holds in particular uniformly over all normalized ground states. Equivalently:
$$
\sum_{q\notin B_F}e(q)\,n_\Psi(q)+\sum_{q\in B_F}e(q)\bigl(1-n_\Psi(q)\bigr)=\sum_{q}e(q)\,n^{\rm RPA}(q)+o(k_F).
$$

(iii) *(Non-triviality.)* Assume $\hat V\not\equiv0$ on $\mathbb Z^3_*$ and pick $\ell_0$ with $\hat V_{\ell_0}>0$; under (H2) take $\ell_0=e_1$. For $k_F\ge\max(\sqrt3,|\ell_0|)$:
$$
\frac{k_F}{\pi}\,G\!\Bigl(\frac{\hat V_{\ell_0}}{1080\pi^2}\Bigr)\le\kappa_{\rm RPA}\le\frac Q2\le C_Vk_F .
$$
So (ii) determines the leading order of $K$. If $\hat V\equiv0$ on $\mathbb Z^3_*$, then $K=\kappa_{\rm RPA}=0$ trivially.

*Proof.*

(i) Apply Prop. 2.3 with $E_c=\mathcal E+R$, where $\mathcal E:=E_{\rm bos}+E_{\rm ex}$. By Lemma 3.1, $\mathcal E$ is $C^2$ with $|\mathcal E''|\le Q+2E_{\rm ex}(1)$ on $[1-h,1+h]$. Note $E_{\rm ex}(\mu)=\mu^2E_{\rm ex}(1)$. Taylor's theorem gives $\mathcal E(1)-\frac{\mathcal E(1\pm h)-\mathcal E(1)}{\pm h}=\mathcal E(1)-\mathcal E'(1)\mp\frac h2\mathcal E''(\xi_\pm)$. Lemma 3.1 gives $\mathcal E(1)-\mathcal E'(1)=\kappa_{\rm RPA}+E_{\rm ex}(1)-2E_{\rm ex}(1)=\kappa_{\rm RPA}-E_{\rm ex}(1)$. The $R$-terms contribute at most $|R(1)|(1+\frac1h)+\frac{|R(1\pm h)|}h\le(1+\frac2h)\rho_h$.

(ii) Fix $h$. By (E1) or (E2), applied to the three fixed potentials $(1-h)V$, $V$, $(1+h)V$, we get $\rho_h\le C_{h,\epsilon}k_F^{1-\theta+\epsilon}$, with $\theta=\frac1{94}$ under (H1) and $\theta=\frac16$ under (H2). Under (H2), Lemma 6.1 shows that (H2) implies Assumption 1.1. Next, $Q\le C_Qk_F$ (Lemma 3.4), and $E_{\rm ex}(1)\le C_Xk_F^{-1}$ (Lemma 6.2). Hence $\limsup_{k_F}k_F^{-1}\sup_\Psi|K-\kappa_{\rm RPA}|\le\frac h2C_Q$. Let $h\downarrow0$.

(iii) Lemma 5.3, and $G\le x^2/2$. $\square$

**Corollary 4.1 (no uniform over- or under-shoot of the RPA profile).** In the setting of Theorem 1(ii) with $\hat V\not\equiv0$:
$$
\inf_{q:\,n^{\rm RPA}(q)>0}\frac{\delta n_\Psi(q)}{n^{\rm RPA}(q)}\le1+o(1).
$$
If moreover $\hat V_\ell>0$ for all $\ell\ne0$, then also
$$
\sup_q\frac{\delta n_\Psi(q)}{n^{\rm RPA}(q)}\ge1-o(1).
$$
Both hold uniformly in $\Psi$.

*Proof.* Let $r_-$ be the infimum. Then $K\ge r_-\kappa_{\rm RPA}$. For the supremum $r_+$ under full support (Lemma 3.3), $K\le r_+\kappa_{\rm RPA}$. Now divide by $\kappa_{\rm RPA}\ge ck_F$ and use Theorem 1(ii). $\square$

**Corollary 4.2 (consistency with the BLN trial state).** The trial state $\Psi_N$ of BLN Theorem 1.1 has energy $E_{\rm GS}+O(k_F^{5/6+\delta})$. Theorem 1(ii) therefore applies to it, and $K(\Psi_N)=\kappa_{\rm RPA}+o(k_F)$. This is an independent consistency check between the CHN energy and the BLN momentum distribution. Lemma 3.1 is its exact finite-$k_F$ form.

---

## 5. Lower bound on $\kappa_{\rm RPA}$ (self-contained)

**Lemma 5.1 (exact f-sum rule).** For every $k\in\mathbb Z^3_*$: $\sum_{p\in L_k}\lambda_{k,p}=\frac12|k|^2N$, and $|B_F\setminus(B_F+k)|=|L_k|$.

*Proof.* Let $A=B_F+k$. Then $\sum_{A}p\cdot k-\sum_{B_F}p\cdot k=N|k|^2$, and the common part $A\cap B_F$ cancels. Because $B_F=-B_F$, the map $p\mapsto u=k-p$ is a bijection from $B_F\setminus A$ to $L_k$. So $\sum_{B_F\setminus A}p\cdot k=|k|^2|L_k|-\sum_{L_k}u\cdot k$. Hence $N|k|^2=2\sum_{L_k}p\cdot k-|k|^2|L_k|=2\sum_{L_k}\lambda_{k,p}$. (Verifier S1e, S1f.) $\square$

**Lemma 5.2.** $N\ge\frac{4\pi}3\bigl(k_F-\frac{\sqrt3}2\bigr)^3$. Hence $N\ge\frac\pi6k_F^3$ for $k_F\ge\sqrt3$.

*Proof.* The cubes $p+[-\frac12,\frac12]^3$, $p\in B_F$, cover the ball of radius $k_F-\frac{\sqrt3}2$. The cubes are disjoint and have volume $1$. For the second claim, $k_F-\frac{\sqrt3}2\ge\frac{k_F}2$ when $k_F\ge\sqrt3$. (S2a–b check every step of $N$ exactly for $k_F^2\le620$.) $\square$

**Lemma 5.3.** Let $\hat V_{\ell_0}>0$ and $k_F\ge\max(\sqrt3,|\ell_0|)$. Then $\kappa_{\rm RPA}\ge\frac{k_F}\pi G\bigl(\frac{\hat V_{\ell_0}}{1080\pi^2}\bigr)$.

*Proof.* Put $T=|\ell_0|k_F+\frac12|\ell_0|^2\le\frac32|\ell_0|k_F$. For $t\in[T,2T]$, Lemma 2.2(c) gives $t^2+\lambda^2\le5T^2$. With Lemma 5.1, $S_{\ell_0}(t)\ge\frac{|\ell_0|^2N}{10T^2}\ge\frac{2N}{45k_F^2}$. So $x_{\ell_0}(t)\ge\frac{2\hat V_{\ell_0}}{16\pi^3k_F}\cdot\frac{2N}{45k_F^2}\ge\frac{\hat V_{\ell_0}}{1080\pi^2}$ (Lemma 5.2). Now $G$ is increasing and $\ge0$, all other terms of $\kappa_{\rm RPA}$ are $\ge0$, and $T\ge k_F$. $\square$

---

## 6. The hypothesis classes

**Lemma 6.1.** $\#\{j\in\mathbb Z^3_*:|j|\le r\}\ge r^3/8$ for $r\ge1$. Hence (H2) implies $\hat V_k\le8\|\hat V\|_1|k|^{-3}\le8\|\hat V\|_1|k|^{-2}$. So (H2) implies CHN24 Assumption 1.1 with $C_V=8\|\hat V\|_1$, and $\sum\hat V_k^2|k|\le8\|\hat V\|_1^2$.

*Proof.* For $1\le r<3.63$ the set contains the six unit vectors, and $6\ge r^3/8$. For $r\ge\sqrt3$, let $a=\lfloor r/\sqrt3\rfloor$. The cube $\{-a,\dots,a\}^3$ lies in the ball, and $2a+1\ge\frac{2r}{\sqrt3}-1\ge\frac r{\sqrt3}$. So the count is $\ge\frac{r^3}{3\sqrt3}-1$, and this is $\ge\frac{r^3}8$ for $r\ge3$. By monotonicity, $\hat V_k\cdot\frac{|k|^3}8\le\sum_{0<|j|\le|k|}\hat V_j\le\|\hat V\|_1$. (S2c checks the count exactly for $|j|^2\le2000$.) $\square$

**Lemma 6.2 (exchange term is negligible for summable $\hat V$; uses (E4)).** $0\le E_{\rm ex}(1)\le\frac{C_B\|\hat V\|_1^2}{8(2\pi)^6}\,k_F^{-1}$.

*Proof.* $\frac1{a+b}\le\frac14(\frac1a+\frac1b)$, and $\sum_{q}\hat V_{p+q-k}\le\|\hat V\|_1$ (with $\hat V_0:=0$). So $\sum_{p,q\in L_k}\frac{\hat V_{p+q-k}}{\lambda_p+\lambda_q}\le\frac12\|\hat V\|_1\sum_p\lambda_p^{-1}\le\frac12\|\hat V\|_1C_Bk_F$. Multiply by $\frac{k_F^{-2}}{4(2\pi)^6}$ and sum $\hat V_k$ over $k$. $\square$

---

## 7. Theorem 2: the RPA static structure factor of the exact ground state, mode by mode

Let $\rho_k=\sum_pa_p^*a_{p+k}$, so that $H_{\rm int}=\frac1{2(2\pi)^3}\sum_k\hat V_k(\rho_k^*\rho_k-N)$ (CHN23 §1.1). Also $\langle\psi_{\rm FS},\rho_k^*\rho_k\psi_{\rm FS}\rangle=|L_k|$ (CHN23 §1.1), and $\rho_{-k}=\rho_k^*$ commutes with $\rho_k$.

**Theorem 2.** Assume (H1). Fix $k_0\ne0$ with $\hat V_{k_0}>0$. Put $y(t)=k_F^{-1}(2\pi)^{-3}S_{k_0}(t)$ and
$$
\Sigma^{\rm RPA}_{k_0}:=\frac{2(2\pi)^3k_F}{\pi}\int_0^\infty\frac{\hat V_{k_0}\,y(t)^2}{1+\hat V_{k_0}y(t)}\,dt .
$$
Then, uniformly over normalized $\Psi$ with $\langle\Psi,H_N\Psi\rangle\le E_{\rm GS}+o(k_F)$:
$$
\langle\Psi,\rho_{k_0}^*\rho_{k_0}\Psi\rangle=|L_{k_0}|-\Sigma^{\rm RPA}_{k_0}+o(k_F^2).
$$
Moreover, for $k_F\ge\max(\sqrt3,|k_0|)$ and with $y_*=\frac1{1080\pi^2}$:
$$
16\pi^2k_F^2\,\frac{\hat V_{k_0}y_*^2}{1+\hat V_{k_0}y_*}\le\Sigma^{\rm RPA}_{k_0}\le\frac{\hat V_{k_0}C_A^2}{2(2\pi)^3}k_F^2|k_0| .
$$
So the RPA correction is of the same order $k_F^2$ as $|L_{k_0}|$.

*Proof.* Let $V^{(s)}$ have Fourier coefficients $\hat V_k+s(\delta_{k,k_0}+\delta_{k,-k_0})$, with $|s|\le h\le\hat V_{k_0}/2$. These potentials satisfy (H1). Then $H^{(s)}=H+s\,k_F^{-1}(2\pi)^{-3}(\rho_{k_0}^*\rho_{k_0}-N)$, and $E^{(s)}_{\rm FS}$ is affine in $s$ with slope $k_F^{-1}(2\pi)^{-3}(|L_{k_0}|-N)$. The argument of Prop. 2.3 shows that $w:=k_F^{-1}(2\pi)^{-3}\langle\Psi,(\rho_{k_0}^*\rho_{k_0}-|L_{k_0}|)\Psi\rangle$ satisfies $\frac{E_c(h)-E_c(0)-\delta}h\le w\le\frac{E_c(0)-E_c(-h)+\delta}h$.

By (E1), $E_c(s)=E_{\rm bos}^{(s)}+R(s)$. Only the terms $\pm k_0$ of $E_{\rm bos}$ depend on $s$, and $S_{-k_0}=S_{k_0}$ because $L_{-k}=-L_k$ and $\lambda_{-k,-p}=\lambda_{k,p}$. So $E^{(s)}_{\rm bos}-E^{(0)}_{\rm bos}=\frac2\pi\int[F((\hat V_{k_0}+s)y)-F(\hat V_{k_0}y)]\,dt$. Its $s$-derivative at $0$ is $-\frac2\pi\int\frac{\hat V_{k_0}y^2}{1+\hat V_{k_0}y}$. Its second derivative is bounded by $Y:=\frac2\pi\int y^2\le\frac{C_A^2}{2(2\pi)^6}k_F|k_0|$, by (E3) as in Lemma 3.4. Hence
$$
\Bigl|w+\tfrac2\pi\int\tfrac{\hat V_{k_0}y^2}{1+\hat V_{k_0}y}\Bigr|\le\tfrac h2Y+\tfrac2h\rho_h+\tfrac\delta h=\tfrac h2O(k_F)+C_hO(k_F^{1-\frac1{94}+\epsilon})+o(k_F)/h .
$$
Multiply by $(2\pi)^3k_F$ and let $h\downarrow0$ after $k_F\to\infty$.

Bounds on $\Sigma^{\rm RPA}_{k_0}$: the function $y\mapsto\frac{\hat Vy^2}{1+\hat Vy}$ is increasing. On $[T,2T]$, with $T\ge k_F$, the proof of Lemma 5.3 gives $y\ge y_*$. For the upper bound, $\frac{\hat Vy^2}{1+\hat Vy}\le\hat Vy^2$. $\square$

*Remark.* For small $\hat V_{k_0}$, $\Sigma^{\rm RPA}_{k_0}\approx\hat V_{k_0}k_F^{-1}(2\pi)^{-3}\sum_{p,q\in L_{k_0}}(\lambda_p+\lambda_q)^{-1}$. This is second-order perturbation theory: a repulsive mode suppresses density fluctuations. Under (H2) alone, a single-mode perturbation breaks radial monotonicity. One can perturb a whole shell $\{|k|=r\}$ when $\hat V$ has strict gaps there, which gives the shell-summed structure factor. We do not pursue this.

---

## 8. What is proved, what is not

**Proved rigorously, self-contained, at every finite $k_F$:**

- Lemma 2.1 (kinetic identity).
- Lemma 2.2 (lattice facts).
- Prop. 2.3 (Hellmann–Feynman sandwich, for all ground states and approximate ground states).
- Lemma 3.1 (the exact identity $\kappa_{\rm RPA}=E_{\rm bos}-E_{\rm bos}'$).
- Lemmas 3.2, 3.3 (positivity and an explicit bound for $n^{\rm RPA}$).
- Lemma 5.1 (exact f-sum rule).
- Lemmas 5.2, 5.3, 6.1.

**Proved conditionally on published external theorems (E1)–(E4):**

- Theorem 1(ii), Theorem 1(iii) upper bound, Corollaries 4.1, 4.2, Theorem 2, and the $Q$ and $E_{\rm ex}$ bounds (Lemmas 3.4, 6.2).

We did not re-derive (E1)–(E4). We quote them from the arXiv versions named above. Theorem numbers refer to those versions; the published numbering may differ.

**Not proved (the open core of PC-3295):**

- The pointwise statement $\delta n_\Psi(q)=n^{\rm RPA}(q)+o(1/(k_Fe(q)))$, uniformly for $||q|-k_F|\le1$. Theorem 1 controls **one linear functional**, the $e$-weighted $\ell^1$ sum, of the defect. It does not control the defect pointwise, and it does not localize the defect to the shell $||q|-k_F|\le1$. Corollary 4.1 is the only pointwise-type consequence.
- No convergence rate is claimed. Suppose the error constants in (E1)/(E2) were uniform for $\mu$ near $1$; CHN24 Theorem 1.2 states such uniformity for the lower bound only. Then $h=k_F^{-\theta/2}$ would give $|K-\kappa_{\rm RPA}|=O(k_F^{1-\theta/2+\epsilon})$, that is, $O(k_F^{11/12+\epsilon})$ under (H2). This is a conditional remark only.

**Why the pointwise question needs more.** Hellmann–Feynman applied to the single-mode perturbation $\epsilon a_q^*a_q$ gives $n(q)\in[\partial_+E,\partial_-E]$. But extracting $o(1/(k_Fe(q)))$ needs energies to precision $o(\epsilon/(k_Fe(q)))$. That is far below the $O(k_F^{5/6+\epsilon})$ precision of (E2). This is the obstruction already noted in BLN Remark 4 after Theorem 1.1. Our functional $K$ escapes it because it is the derivative of the energy in a parameter, the coupling, that changes the energy at order $k_F$.

A natural extension is a CHN-type energy theorem for perturbed dispersions $|q|^2+\epsilon\phi(q)$. It would give $\sum_q\phi(q)(n(q)-\mathbf1_{B_F}(q))$ for a family of $\phi$, and hence weak convergence of $e(q)\delta n_\Psi$ to the RPA profile on the scale of the Fermi surface. This is a precise target for future work. We do not claim it.

**Novelty statement.** The Hellmann–Feynman (adiabatic) method itself is standard. To our knowledge, based on searches of arXiv and of public Physics Commons issues (no prior PC-3295 solution exists), three things here are new:

- the exact identity of Lemma 3.1, linking the BLN discrete momentum-distribution formula to the CHN discrete correlation energy;
- the resulting statements about the **true** ground state (Theorem 1, Theorem 2);
- the f-sum lower bound (Lemma 5.3).

---

## 9. Verification map (`verify_all.py`)

| Verifier block | Claims |
|---|---|
| S1a–g | Lemma 2.2 (a)–(c); Lemma 5.1. Exact, for $k_F^2\in\{2,3,5,6,7.5,10\}$ and all $\ell$ in a box with $|\ell|$ up to beyond $2k_F$. |
| S1h | Lemma 2.1, on 40 random exact rational $N$-particle occupation profiles. |
| S2a–c | Lemmas 5.2 and 6.1, on every step of the counting function, $k_F^2\le620$ and $|j|^2\le2000$. |
| S3a–h | Lemma 3.2; the calculus identities of Lemmas 3.1 and 3.3 (symbolic polynomial identities). |
| S4a–f | Lemma 3.1 end to end, with rigorous interval quadrature. Instance: $k_F^2=2$, $N=19$, $g_\ell=\frac12$ on $|\ell|^2=1$ and $\frac14$ on $|\ell|^2=2$. Result: $\pi\kappa_{\rm RPA}$ computed literally from the BLN defining formulas lies in $[30.8520,30.8767]$; $\pi(E_{\rm bos}-E_{\rm bos}')$ lies in $[30.8472,30.8817]$. Also positivity and the $1/(2\lambda)$ bound (Lemma 3.3), and the f-sum lower bound on $x_\ell$ (Lemma 5.3). |
| S5a–j | Prop. 2.3 and Lemma 2.1 on a genuine truncated fermionic Hamiltonian: 1D ring, 11 modes, $N=5$, momentum-zero sector of dimension 32. Certified eigenvalue enclosures (exact $LDL^T$ inertia), certified nondegeneracy, and Davis–Kahan observable enclosures. |
| S6 | 14 negative controls, all detected. Among them: missing factor 2 in $x_\ell$; half-lattice sum; holes dropped; $\kappa=E_{\rm bos}$ instead of $E_{\rm bos}-E'_{\rm bos}$; wrong reference energy; wrong f-sum constant; wrong counting constants; reversed sandwich inequalities; unshifted kinetic weight. |

The verifier cannot check the external theorems (E1)–(E4). These are quoted results.

---

## 10. References (each checked in the primary source on 2026-12-31)

- [Card] Physics Commons PC-3295 (PC-003295), https://openrsi.foundation/openrsi-physics/commons/p/PC-003295/. The checker scope is quoted in README.md.
- [BLN] N. Benedikter, S. Lill, D. Naidu, *Momentum Distribution of a Fermi Gas with Coulomb Interaction in the Random Phase Approximation*, arXiv:2511.03654 (v1 5 Nov 2025; v2 30 Jul 2026). Used: §1.1 definitions ($L_\ell$, $\lambda_{\ell,p}$, $g_\ell$, $n^{\rm RPA}$, $e(q)$), Theorem 1.1, Remarks 1, 3, 4 after it.
- [BGLL] N. Benedikter, E. L. Giacomelli, A. B. Lauritsen, S. Lill, *Mesoscopic Observables of the Dilute Fermi Gas at Low Energy*, arXiv:2602.12067. Card source; not used in the proofs.
- [BL25] N. Benedikter, S. Lill, *Momentum distribution of a Fermi gas in the random phase approximation*, J. Math. Phys. 66, 081901 (2025), doi:10.1063/5.0268726 (arXiv:2310.02706).
- [CHN23] M. R. Christiansen, C. Hainzl, P. T. Nam, *The Random Phase Approximation for Interacting Fermi Gases in the Mean-Field Regime*, Forum Math. Pi 11 (2023) e32, doi:10.1017/fmp.2023.31; arXiv:2106.11161v3. Used: §1.1–1.2 (model, $E_{\rm FS}$, lunes, factorized $H_{\rm int}$, formula for $E_{\rm corr}$), Theorem 1.3, Propositions A.1, A.2.
- [CHN24] M. R. Christiansen, C. Hainzl, P. T. Nam, *The Correlation Energy of the Electron Gas in the Mean-Field Regime*, J. Amer. Math. Soc. 40 (2026) 235–316, doi:10.1090/jams/1080; arXiv:2405.01386v2. Used: Assumption 1.1, Corollary 1.3, the definitions of $E_{\rm corr,bos}$ and $E_{\rm corr,ex}$.
- [CHN23b] M. R. Christiansen, C. Hainzl, P. T. Nam, CMP 401 (2023) 1469–1529, doi:10.1007/s00220-023-04672-2. This is the upper bound entering (E2).
