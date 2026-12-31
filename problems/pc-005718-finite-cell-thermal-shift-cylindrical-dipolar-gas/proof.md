# PC-5718 — Partial Result (revision 1): exact sum-rule thresholds for the finite-cell contrast crossing; the conditional thermal-shift bracket is withdrawn

**Card.** PC-5718 (`PC-005718`): *Ab-initio low-temperature shift of the modulation boundary in a cylindrical dipolar gas.*
**Live card.** https://openrsi.foundation/openrsi-physics/commons/p/PC-005718/
**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Claim type.** **Partial Result.** This is not a Full Solution. No new path-integral (PIMC) or ground-state (PIGS) Monte Carlo data is produced here.

---

## 0. Summary

The card asks for the scattering length $a_s$ at which the axial density contrast falls through $0.4$. It asks for this at $T=0$ and at $T\lesssim0.57\,\mu$K, in the same 300-atom cell ($L_x=40r_0$). It also asks whether the shift is a bulk effect or a finite-size crossover.

**Revision 1** answers three reviewer points. It makes these changes:

- **Point 1 (hypothesis H1).** H1 was the RPA form $\chi^{-1}(k^*)=s(a_s-a_*)$ at the contrast-0.4 crossing. Sec. 6 examines H1 and finds that it fails at the crossing. In mean field with a continuous transition, the crossing lies **below** $a_*$, where $s(a_s-a_*)<0$. The crossing does not move toward $a_*$ when $N$ grows. A certified variational model shows this for the card's parameters (Theorem 8). The old Theorem 4 is therefore **withdrawn**. The shift bracket, the $1/L_x$ law, the zero-bulk-shift conclusion and the intercept reading of the protocol are all withdrawn with it. No replacement bracket is claimed.
- **Point 2 (two estimators).** Sec. 7 proves that **no two-sided relation exists** between the first-harmonic contrast $\hat C_1$ and the max–min contrast $C_{\rm mm}$ of arXiv:2610.23687 (Proposition 10). Only a one-sided bound holds. The comparison with the paper's $7.00\,a_0$ shift is removed everywhere.
- **Point 3 (prior work).** Theorems 1 and 2 are **known**. With $A=\rho_{-k}/\sqrt N$ they follow from the Falk–Bruch inequality (H. Falk and L. W. Bruch, Phys. Rev. **180**, 442 (1969)), in the form of Lemma 4.2 and Corollary 4.3 of J. E. Björnberg and D. Ueltschi, arXiv:2204.12896, Sec. 4.1. Sec. 4 now states this. A table separates known results from the new parts.

What remains, with its status:

1. **Known inequalities (Sec. 4).** For the full Hamiltonian in the cell: $k_BT\chi(k)\le S(k)\le\sqrt{E_k\chi/2}\,\coth\!\big(\beta\sqrt{E_k/2\chi}\big)$ (Falk–Bruch). Weaker consequences: $S\le k_BT\chi+E_k/(6k_BT)$ (Theorem 1) and $S^2\le\frac12E_k\chi$ at $T=0$ (Theorem 2).
2. **Exact threshold theorem (Sec. 5, new application).** A first-harmonic contrast $\hat C_1\ge c$ needs $S(k^*)\ge Nc^2/4$. At $T=0$ it needs $\chi(k^*)\ge N^2c^4/(8E_{k^*})=5836.1\,\varepsilon_0^{-1}$ in the card's cell. Hence the exact $\chi^{-1}$ is pinned in $(0,\,1.714\times10^{-4}\,\varepsilon_0]$ wherever $\hat C_1\ge0.4$ at $T=0$.
3. **H1 examined (Sec. 6, new).** Exact: $\chi>0$ always, and H1 with $N$-independent parameters would force the crossing to $a_*$ from above as $N^{-2}$ ($T=0$). Mean field: the crossing sits at a fixed distance below $a_*$. In a certified two-mode quasi-1D eGPE model of the card's tube, $a_*\in[24.90,24.92]\,a_0$ and the $\hat C_1=0.4$ point lies in $(23.8,24.0)\,a_0$. There $\chi^{-1}_{\rm RPA}\le-8.03\times10^{-4}\,\varepsilon_0<0$. The window is the same for $N=300,600,1200$.
4. **Estimators (Sec. 7, new but elementary).** $\hat C_1\le4C_{\rm mm}/[\pi(1-C_{\rm mm})]$, and nothing else. $C_{\rm mm}=0.4$ allows any $\hat C_1\in[0,0.8489]$.
5. **Parameter audit (Sec. 2).** Unchanged. The card is internally consistent.

What stays open (Sec. 10): the $T=0$ ab-initio crossing itself, and any quantitative split of the published shift into bulk and finite-size parts.

---

## 1. Sources (each checked online on 2026-12-31)

| Item | Value used | Primary source |
|---|---|---|
| Card text | $N=300$ $^{162}$Dy, $\omega_\perp=2\pi\times5050$ Hz, $L_x=40r_0$, $r_0=3a_{dd}$, $a_{dd}=129.2a_0$, $n_{1D}\approx365\,\mu$m$^{-1}$, contrast threshold 0.4, $f_s$ threshold 0.1, $T\lesssim0.57\,\mu$K | https://openrsi.foundation/openrsi-physics/commons/p/PC-005718/ |
| Posing paper | J. Sánchez-Baena, R. Bombín, J. Boronat, *Finite-temperature phase diagram of dipolar bosons in a cylindrical setup*, arXiv:2610.23687v1, 16 Oct 2026 | https://arxiv.org/html/2610.23687v1 (full body text read) |
| Falk–Bruch | H. Falk and L. W. Bruch, *Susceptibility and Fluctuation*, Phys. Rev. **180**, 442–444 (1969), Iss. 2, published 10 April 1969, DOI 10.1103/PhysRev.180.442 | https://journals.aps.org/pr/abstract/10.1103/PhysRev.180.442 and https://api.crossref.org/works/10.1103/PhysRev.180.442 |
| Falk–Bruch, modern statement | J. E. Björnberg and D. Ueltschi, *Reflection positivity and infrared bounds for quantum spin systems*, arXiv:2204.12896 (v2, 7 Dec 2022), Sec. 4.1: Eqs. (4.4), (4.10), (4.13), (4.14), Lemma 4.2, Corollary 4.3 | https://arxiv.org/abs/2204.12896, https://arxiv.org/html/2204.12896v2 |
| LHY term | $\gamma_{QF}=\frac{32}{3}g\sqrt{a_s^3/\pi}\,(1+\frac32\epsilon_{dd}^2)$ (Eq. 5); energy $\frac25\gamma_{QF}|\psi|^5$ (Eq. 8) | R. N. Bisset, R. M. Wilson, D. Baillie, P. B. Blakie, Phys. Rev. A **94**, 033619 (2016), arXiv:1605.04964 |
| Quasi-1D interaction | $\tilde U(k_z)=\frac{2a_s\hbar^2}{ml^2}+\frac{2a_{dd}\hbar^2}{ml^2}\{\frac{3[Qe^Q{\rm Ei}(-Q)+1]}{1+\eta}-1\}$, $Q=\frac12\sqrt\eta k_z^2l^2$, dipoles perpendicular to the tube (Eq. 2) | P. B. Blakie, D. Baillie, L. Chomaz, F. Ferlaino, Phys. Rev. Research **2**, 043318 (2020), arXiv:2004.12577 |
| $C_6$ of Dy | isotropic $C_{6,00}=-2.27(3)$ a.u.; "C6 coefficients ranging from -2277 to -2271 a.u." | H. Li et al., J. Phys. B **50**, 014005 (2017), arXiv:1607.05628v1 |
| $h,\hbar,k_B,m_u,a_0,E_h$ | CODATA 2022 | NIST, physics.nist.gov/cuu |
| $m(^{162}$Dy$)$ | $161.926\,8056(20)$ u | NIST Atomic Weights and Isotopic Compositions |

Only the LHY form of Bisset et al. is used for the LHY term. Blakie et al. (2020) also print a quasi-1D coefficient $g_{\rm QF}$. A direct transverse integral of Bisset's Eq. (8) over the Gaussian gives a coefficient with an extra factor $1/\pi$ relative to the printed $g_{\rm QF}$. This revision does not use the printed $g_{\rm QF}$. It uses the direct integral (Sec. 6.4).

Exact quotes from arXiv:2610.23687v1 used here:

- Polarisation: "which corresponds to a fully polarized system along the $z$-axis", with "periodic boundary conditions (PBC) along the $x$-axis".
- Contrast: "$C=\frac{\rho_{\rm max}-\rho_{\rm min}}{\rho_{\rm max}+\rho_{\rm min}}$", with $\rho(x)=\int dy\,dz\,|\Psi|^2$. "The modulational transition takes place when $C$ becomes zero as the scattering length is increased. We find the values of the scattering length in the transition from the eGPE calculations to be $a=42.37$ $a_0$ for $L_x=40r_0$ and $a=44.18$ $a_0$ for the optimized box length $L_{\rm opt.}=29$ $r_0$."
- Order of the transition (Sec. IV): "Therefore, for our parameters of choice, we can conclude that the transition is of continuous nature. This is in agreement with our eGPE calculations at zero temperature."
- Cell: "Our choice for $L_x$ is motivated by the PIMC results of Ref. [11], which show a two-droplet supersolid with a typical separation between droplets of $d\simeq20r_0$."
- Threshold: "we set a threshold of $C=0.4$ to separate the modulated and fluid phases."
- Main comparison: "$a_{\rm PIMC}=49.37\pm0.95$ $a_0$ at $T\simeq0.5T_c$ and $a_{\rm eGPE}=44.18$ $a_0$ at $T=0$".

The paper does not describe how its PIMC density histogram is built (alignment, averaging, binning). It gives no eGPE table or curve of $C$ against $a$ in the text.

---

## 2. Parameter audit (verifier Sec. A; exact interval arithmetic)

| Quantity | Value |
|---|---|
| $r_0=3\cdot129.2\,a_0$ | $20.510908$ nm |
| $n_{1D}=N/L_x$ | $365.6590$–$365.6591\ \mu$m$^{-1}$ (card: "about 365") ✓ |
| $\varepsilon_0=\hbar^2/(mr_0^2)$ | $\varepsilon_0/k_B=7.120842$–$7.120843\ \mu$K |
| $\tau=k_BT/\varepsilon_0$ at $572$ nK | $0.080327$–$0.080328$ |
| $\tau$ at $T_c=1.1\ \mu$K | $0.154476$–$0.154477$ |
| $l_\perp/r_0$, $(l_\perp/r_0)^2$ | $5.420428$, $29.38104$–$29.38105$ |
| $\hbar\omega_\perp/\varepsilon_0$ | $0.034035$–$0.034036$ |
| $C_6=0.02978\,\varepsilon_0r_0^6$ | corresponds to $C_6=2277.093$–$2277.094$ a.u. |

**Finding A ($C_6$).** The paper's $C_6=0.02978$ is the 4-significant-figure value of $C_6=2277$ a.u. That is the upper edge of the range $2271$–$2277$ a.u. in Li et al. It is not the isotropic $2.27\times10^3$ a.u., which gives $0.02969$. The difference changes only the fitted $C_{12}$. The card's model is internally consistent.

**Finding B (what the paper compares).** The paper compares PIMC at $L_x=40r_0$ with eGPE at $L_{\rm opt}=29r_0$. The difference is $5.19\pm0.95\,a_0$. The same-cell difference is $49.37-42.37=7.00\pm0.95\,a_0$. The two numbers also come from different criteria: eGPE uses $C\to0$, PIMC uses $C=0.4$. This is an arithmetic statement about the paper's numbers only. Revision 1 does **not** compare any result of this work with these numbers (Sec. 7.3).

---

## 3. Set-up and definitions

$H=\sum_i\big[-\tfrac{\hbar^2}{2m}\nabla_i^2+\tfrac12m\omega_\perp^2(y_i^2+z_i^2)\big]+\sum_{i<j}V(\mathbf r_i-\mathbf r_j)$ on $[0,L)\times\mathbb R^2$, periodic in $x$. $V$ is the paper's Eq. (2): $C_{12}r^{-12}-C_6r^{-6}+\frac{C_{dd}}{4\pi}\frac{1-3\cos^2\theta}{r^3}$, with any periodic convention for the dipolar term. The results need only one property: **$V$ and the trap are multiplication operators** in position space. $H$ is bounded below, has discrete spectrum, and $e^{-\beta H}$ is trace class.

For $k=2\pi n/L\neq0$:

- $\rho_k=\sum_{j=1}^N e^{-ikx_j}$; it is bounded, $\|\rho_k\|\le N$.
- $S(k)=\langle\rho_k\rho_{-k}\rangle/N$ (Gibbs state at $T>0$; ground state at $T=0$).
- $F(k,\tau)=\langle e^{\tau H}\rho_ke^{-\tau H}\rho_{-k}\rangle$, $0\le\tau\le\beta$.
- $\chi(k)=\frac1N\int_0^\beta F(k,\tau)\,d\tau$: the static (Kubo) density response per particle, in units of 1/energy.
- $E_k=\hbar^2k^2/2m$.

**Estimators.** A converged PIMC run samples closed paths $x_j(\tau)$. Two random variables are used:

- single slice: $X_1=\sum_je^{-ikx_j(\tau_0)}$ at one fixed slice $\tau_0$ (PIGS uses the middle slice);
- centroid: $X_c=\frac1\beta\int_0^\beta\sum_je^{-ikx_j(\tau)}d\tau$ (bead-averaged histogram).

**Intrinsic profile and first-harmonic contrast.** For each sample, shift all $x_j$ by $d=-\arg(X)/k$. The first Fourier coefficient then becomes real and equal to $|X|$. Fold onto the circle of length $\lambda=2\pi/k$, average the folded profiles to get $\bar\rho(y)$, and normalise to $f(y)=\lambda\bar\rho(y)/N$ (mean 1). Its first Fourier coefficient is $A=\mathbb E|X|/N$. The **first-harmonic intrinsic contrast** is $\hat C_1:=2A$. If $f=1+2A\cos ky$, then $\hat C_1$ equals the max–min contrast $C_{\rm mm}=(f_{\max}-f_{\min})/(f_{\max}+f_{\min})$. In general it does not (Sec. 7).

---

## 4. Known inequalities (Theorems 1 and 2 are consequences of Falk–Bruch)

### 4.1 Spectral lemmas (standard)

**Lemma 1 (spectral form).** Let $\{|m\rangle,E_m\}$ be the eigenbasis of $H$, $p_m=e^{-\beta E_m}/Z$ (at $T=0$, $p_m=\delta_{m0}$), $a_{ml}=|\langle m|\rho_k|l\rangle|^2/N\ge0$ and $\omega_{ml}=E_l-E_m$. Then
$$S(k)=\tfrac12\sum_{m,l}a_{ml}(p_m+p_l),\qquad \chi(k)=\sum_{m,l}a_{ml}\frac{p_m-p_l}{\omega_{ml}} ,$$
where a term with $\omega_{ml}=0$ means $\beta p_m a_{ml}$. Every term of $\chi$ is $\ge0$.

*Proof.* $F(k,\tau)=\sum_{m,l}p_m e^{-\tau\omega_{ml}}|\langle m|\rho_k|l\rangle|^2$ and $\int_0^\beta e^{-\tau\omega}d\tau=(1-e^{-\beta\omega})/\omega$, with $p_me^{-\beta\omega_{ml}}=p_l$. For $S$: $\rho_k$ and $\rho_{-k}$ are commuting multiplication operators, so $S(k)=S(-k)$, and $S$ is the mean of the two equal sums. $(p_m-p_l)/\omega_{ml}\ge0$ because $p$ decreases with energy. ∎

**Lemma 2 (f-sum rule).** $\sum_{m,l}a_{ml}(p_m-p_l)\,\omega_{ml}=\frac1N\langle[[\rho_k,H],\rho_{-k}]\rangle=2E_k$.

*Proof.* Only the kinetic term fails to commute with $\rho_k$, and $[p_x,e^{\pm ikx}]=\pm\hbar k\,e^{\pm ikx}$. The term $\langle[H,\rho_k\rho_{-k}]\rangle$ vanishes because ${\rm Tr}\,e^{-\beta H}[H,B]=0$. ∎ (Verifier B6.)

**Lemma 3 (scalar bound).** For $y>0$: $1\le y\coth y\le1+y^2/3$.

*Proof.* Compare the power-series coefficients of $y\cosh y$ and $(1+y^2/3)\sinh y$. The coefficient of $y^{2n+1}$ is $1/(2n)!$ on the left and $1/(2n+1)!+\frac13/(2n-1)!$ on the right. After multiplication by $(2n+1)!$ the claim is $3\le 2n+1$ for $n\ge1$, and $n=0$ gives equality. ∎ (Verifier B1, B2.)

### 4.2 The Falk–Bruch inequality

Björnberg and Ueltschi (arXiv:2204.12896, Sec. 4.1) absorb $\beta$ into the Hamiltonian, $H_{\rm BU}=\beta H$. They define the Duhamel inner product (Eq. 4.4)
$$(A,B)=\frac1Z\int_0^1 ds\;{\rm Tr}\big[e^{-(1-s)H_{\rm BU}}A^*e^{-sH_{\rm BU}}B\big],$$
and the function $\Phi(s)=\sqrt s\coth(1/\sqrt s)$ (Eq. 4.13). They prove:

- Eq. (4.10): $\frac12\langle A^*A+AA^*\rangle\ge(A,A)$.
- **Lemma 4.2 (Falk–Bruch):** $\dfrac{2\langle A^*A+AA^*\rangle}{\langle[A^*,[H_{\rm BU},A]]\rangle}\le\Phi\!\Big(\dfrac{4(A,A)}{\langle[A^*,[H_{\rm BU},A]]\rangle}\Big)$.
- **Corollary 4.3:** $\frac12\langle A^*A+AA^*\rangle\le\frac12\sqrt{(A,A)\,\langle[A^*,[H_{\rm BU},A]]\rangle}+(A,A)$.

They attribute Lemma 4.2 to Falk and Bruch (Phys. Rev. **180**, 442 (1969)), and independently to Dyson, Lieb and Simon (1978). The APS abstract of Falk–Bruch states bounds that relate static isothermal susceptibilities to mean-square fluctuations, with lower bounds that contain the first frequency moment of a spectral density. Björnberg and Ueltschi state Sec. 4.1 for bounded $H$. Their proof uses only the spectral representation and Jensen's inequality. For our unbounded $H$ with bounded $A$, Lemma 1 gives that representation, so the same proof applies.

**Lemma 4.0 (the dictionary).** Put $A=\rho_{-k}/\sqrt N$, so $A^*=\rho_k/\sqrt N$. Write $g=\frac12\langle A^*A+AA^*\rangle$, $b=(A,A)$ and $c=\langle[A^*,[H_{\rm BU},A]]\rangle$. Then
$$g=S(k),\qquad b=k_BT\,\chi(k),\qquad c=2\beta E_k .$$

*Proof.* $g=S$ by Lemma 1 ($\rho_{\pm k}$ commute, $S(k)=S(-k)$). For $b$, insert eigenstates: $\int_0^1 ds\,e^{-(1-s)\beta E_m-s\beta E_l}=(e^{-\beta E_l}-e^{-\beta E_m})/(\beta(E_m-E_l))$. This gives $b=\sum a_{ml}(p_m-p_l)/(\beta\omega_{ml})=k_BT\chi$. For $c$, the Jacobi identity and $[\rho_k,\rho_{-k}]=0$ give $[\rho_k,[H,\rho_{-k}]]=[[\rho_k,H],\rho_{-k}]$, so $c=\beta\cdot2E_k$ by Lemma 2. ∎ (Verifier B8 checks the pair integral with convexity bounds; mutant N15 with a wrong factor fails.)

Inserting Lemma 4.0 into Lemma 4.2 gives the **sharp Falk–Bruch form** for the density:
$$S(k)\;\le\;\sqrt{\tfrac12E_k\chi(k)}\;\coth\!\Big(\beta\sqrt{E_k/2\chi(k)}\Big).\tag{FB}$$
The single-mode Bogoliubov–Feynman spectrum, $S=(E_k/\varepsilon)\coth(\beta\varepsilon/2)$ and $\chi=2E_k/\varepsilon^2$, gives equality. (Verifier B9: FB holds on 40 random spectra with certified margin; the two-level spectra and the single mode saturate it; mutant N14, which drops the $\coth$, fails.)

The inequality does not depend on the normalisation of $A$: $g$, $b$ and $c$ all scale by $|\alpha|^2$ under $A\to\alpha A$.

### 4.3 Theorems 1 and 2 are known

**Theorem 1 (known; finite-$T$ sandwich).** For $T>0$ and $k\ne0$:
$$k_BT\,\chi(k)\le S(k)\le k_BT\,\chi(k)+\frac{E_k}{6k_BT}.$$

*Status and proof.* The lower bound is Eq. (4.10) of Björnberg–Ueltschi with Lemma 4.0. The upper bound is a weakening of Falk–Bruch. Lemma 3 with $y=1/\sqrt s$ gives $\Phi(s)=\coth(y)/y\le s+\frac13$. Then Lemma 4.2 gives $4g/c\le4b/c+\frac13$, i.e. $g\le b+c/12=k_BT\chi+\beta E_k/6$. ∎ The original submission gave a term-by-term proof (Lemma 1 + Lemma 3 + Lemma 2). That proof is correct, but the result is not new. (Verifier B4, B10; mutant N16.)

**Theorem 2 (known; $T=0$ bound).** In the ground state, $S(k)^2\le\frac12E_k\,\chi(k)$.

*Status and proof.* Corollary 4.3 with Lemma 4.0 gives $S\le k_BT\chi+\sqrt{E_k\chi/2}$ at every $T>0$. Theorem 2 is its $T\to0$ limit. A direct proof avoids the limit: at $T=0$ Lemma 1 gives $S=\sum_lb_l$, $\chi=2\sum_lb_l/\omega_l$, $E_k=\sum_lb_l\omega_l$ with $b_l=\frac12(a_{0l}+a_{l0})$, and Cauchy–Schwarz gives $(\sum b)^2\le(\sum b\omega)(\sum b/\omega)$. ∎ (Verifier B5, B7, B10.)

### 4.4 Estimator lemmas (standard)

**Lemma 4 (estimator moments).** In the Trotter limit, $\mathbb E|X_1|^2=N\,S(k)$ and $\mathbb E|X_c|^2=N\,k_BT\,\chi(k)$.

*Proof.* $|X_1|^2$ is diagonal in positions at one slice. For $X_c$, $\mathbb E|X_c|^2=\beta^{-2}\iint F(k,|\tau-\tau'|)\,d\tau d\tau'=\beta^{-1}\int_0^\beta F\,d\tau$ by cyclicity. ∎ This is the standard imaginary-time relation between the centroid density and the static response. It is not claimed as new.

**Lemma 5 (moments of $|X|$; Jensen and Hölder).** (i) $\mathbb E|X|\le(\mathbb E|X|^2)^{1/2}$. (ii) $\mathbb E|X|\ge(\mathbb E|X|^2/\kappa)^{1/2}$ with $\kappa:=\mathbb E|X|^4/(\mathbb E|X|^2)^2$. For a circular complex Gaussian, $\kappa=2$ and $\mathbb E|X|=\sqrt{\pi/4}\,(\mathbb E|X|^2)^{1/2}$. (Verifier B3.)

### 4.5 What is known and what is new

| Item | Status |
|---|---|
| Lemmas 1, 2, 3, 4, 5 | Standard (spectral representation, f-sum rule, elementary series bound, imaginary-time identity, Jensen/Hölder). |
| Theorem 1, lower bound | **Known**: Bogoliubov–Duhamel inequality, Björnberg–Ueltschi Eq. (4.10), with $A=\rho_{-k}/\sqrt N$. |
| Theorem 1, upper bound; inequality (FB) | **Known**: Falk–Bruch (1969), Björnberg–Ueltschi Lemma 4.2, with $\Phi(s)\le s+\frac13$. |
| Theorem 2 | **Known**: $T\to0$ limit of Björnberg–Ueltschi Corollary 4.3. |
| Theorem 3 and its numbers (Sec. 5) | **New application**: known inequalities applied to the first-harmonic intrinsic contrast estimator in the card's cell. |
| Corollary 3.1 ($\chi^{-1}$ pin), Proposition 6 (what H1 forces) | **New**, elementary consequences of Theorem 3. |
| Theorem 8 (certified two-mode model) | **New model computation**; rigorous only inside the stated model. |
| Propositions 9, 10 (estimator relation) | Elementary; stated because the reviewer asked for the relation. |
| Parameter audit | New checks of the card's numbers. |

---

## 5. Threshold theorem (exact; a new application of Sec. 4)

Fix the cell, a mode $k^*\ne0$ and a threshold $c\in(0,1)$. "Crossing" means $\hat C_1=c$.

**Theorem 3.**
(a) $T=0$, single slice (PIGS): $\hat C_1\ge c$ implies $S(k^*)\ge Nc^2/4$, and therefore $\chi(k^*)\ge\chi^{\rm nec}_0:=N^2c^4/(8E_{k^*})$.
(b) $T>0$, single slice: $\hat C_1\ge c$ implies $k_BT\chi(k^*)\ge Nc^2/4-E_{k^*}/(6k_BT)$.
(c) $T>0$, centroid: $\hat C_1\ge c$ implies $\chi(k^*)\ge Nc^2/(4k_BT)$.
(d) $T>0$, either estimator: if the kurtosis is $\le\kappa$, a crossing implies $\chi(k^*)\le\kappa Nc^2/(4k_BT)$. If in addition $\hat C_1$ increases with $\chi$, then $\chi(k^*)\ge\chi^{\rm suff}_T:=\kappa Nc^2/(4k_BT)$ is enough for $\hat C_1\ge c$.

*Proof.* (a)–(c): Lemma 5(i) gives $c\le2(\mathbb E|X|^2)^{1/2}/N$. Use Lemma 4 with Theorem 2 (a) or Theorem 1 (b, c). (d): Lemma 5(ii) gives $\mathbb E|X|^2\le\kappa N^2c^2/4$. Lemma 4 and $k_BT\chi\le S$ finish it. ∎

**Numbers for the card's cell** (verifier C1). $N=300$, $c=0.4$, $k^*=2\pi\cdot2/L_x$ (two periods of $20r_0$, following the paper's Ref. [11]), $E_{k^*}/\varepsilon_0=\pi^2/200=0.049348$, $T=572$ nK:

| quantity (units $1/\varepsilon_0$) | value |
|---|---|
| $\chi^{\rm nec}_0$ ($T=0$) | $5836.1$ |
| $\chi^{\rm suff}_T$, $\kappa=2$ | $298.77$ |
| $\chi^{\rm nec}_T$, centroid | $149.38$ |
| $\chi^{\rm nec}_T$, single slice | $148.11$ |
| ratio $\chi^{\rm suff}_T/\chi^{\rm nec}_0$ | $0.05119$ ($\kappa=2$); $0.07679$ ($\kappa=3$) |

This table compares **susceptibilities** at the two crossings. It does **not** give a shift in $a_s$. A shift needs a model of $\chi(k^*;a_s)$. The old Theorem 4 used H1 for that, and H1 is withdrawn (Sec. 6).

**Corollary 3.1 (exact pin of $\chi^{-1}$).** At every state with $\hat C_1\ge c$:
$$0<\chi(k^*)^{-1}\le\frac{8E_{k^*}}{N^2c^4}\ (T=0),\qquad 0<\chi(k^*)^{-1}\le\frac{4k_BT}{Nc^2}\ (T>0,\ \text{centroid}).$$
In the card's cell these are $1.714\times10^{-4}\,\varepsilon_0$ and $6.694\times10^{-3}\,\varepsilon_0$ (single slice: $6.752\times10^{-3}\,\varepsilon_0$). At fixed $n_{1D}$ and $k^*$ the first bound scales as $N^{-2}$ and the second as $N^{-1}$ (verifier C2; mutant N22).

*Proof.* Positivity is Lemma 1. The upper bounds are Theorem 3(a, c). ∎

**Corollary 3.2 (large cells).** Suppose $\chi(k^*)$ stays bounded, uniformly in $N$ at fixed $n_{1D}$, on a range of $a_s$. Then for large $N$ there is no crossing in that range: $\hat C_1\le2\sqrt{S/N}$ and $S$ stays bounded by Theorem 1 (or by Theorem 2 at $T=0$). So for large $N$ a fixed-threshold crossing can occur only where $S(k^*)/N\ge c^2/4=0.04$, that is, where the structure factor grows like a Bragg peak.

**Property of $\hat C_1$ only.** For a Gaussian fluid with $S(k^*)=1$, Lemma 5 gives the floor $\hat C_1=\sqrt{\pi S/N}=0.102$ at $N=300$. The original submission compared this with the paper's plateau $C\simeq0.3\pm0.05$. That comparison mixed the two estimators. It is removed (Sec. 7).

---

## 6. Hypothesis H1 examined; Theorem 4 withdrawn (reviewer point 1)

### 6.1 What was claimed

The original Sec. 6 assumed **H1**: on an interval of $a_s$ that contains the crossings at $T=0$ and at $T$, $\chi(k^*;a_s,T)^{-1}=s\,(a_s-a_*(T))$ with the same $s>0$ at both temperatures. Here $a_*$ is the RPA instability point of the uniform state. From H1 and Theorem 3 the original Theorem 4 derived a bracket $\Delta_{\rm fs}\in[2.41,5.08]\,u_{\rm eff}\,a_0$ for the "estimator-induced" shift, a $1/L_x$ law for it, the statement that a zero bulk shift is not excluded, and a protocol that read the intercept of a $1/L$ fit as the bulk shift.

The reviewer pointed out that, in mean field with a continuous transition, contrast 0.4 occurs **below** $a_*$, where $s(a_s-a_*)<0$, and does not approach $a_*$ as $N$ grows. This section confirms that objection in three ways.

### 6.2 Exact facts

**Proposition 5.** The exact $\chi(k^*)$ is positive (Lemma 1). So H1 with $s>0$ can hold only at $a_s>a_*$. Under H1 every crossing satisfies $a_{\rm cell}>a_*$. (Verifier D1; mutant N17.)

**Proposition 6 (what H1 would force).** Assume H1 with $s$ and $a_*$ independent of $N$ at fixed $n_{1D}$ and $k^*$. Let $a_N$ be a crossing in the $N$-atom cell. Then, by Corollary 3.1,
$$0<a_N(0)-a_*(0)\le\frac{8E_{k^*}}{sN^2c^4},\qquad 0<a_N(T)-a_*(T)\le\frac{4k_BT}{sNc^2}\ \ (\text{centroid}).$$
So H1 forces every crossing onto the fluid side, converging to $a_*$ as $N^{-2}$ at $T=0$ and as $N^{-1}$ at $T>0$. The old "$1/L_x$ law" was this consequence of H1. It was not an independent result.

### 6.3 Mean field: the crossing lies below $a_*$ and does not move with $N$

**Proposition 7 (general mean field).** Take any mean-field energy per particle at fixed $n_{1D}$ (eGPE, or a variational restriction of it) on functions of period $\lambda=2\pi/k^*$. Then:

1. The functional depends on $n_{1D}$, $k^*$ and the transverse shape. It does not depend on $N$. A cell with $N=300$, $600$ or $1200$ at the same $n_{1D}$ holds 2, 4 or 8 copies of the same period. So the mean-field contrast curve $C_{\rm MF}(a_s)$ and its 0.4-point $a_{\rm MF}(0.4)$ are the same for every $N$.
2. The second derivative of the energy of the uniform state along the $k^*$ mode is proportional to $\chi_{\rm RPA}^{-1}(a_s)$, with a positive factor (Sec. 6.4 gives it explicitly: $e'(0)=2\chi^{-1}_{\rm RPA}$). For $a_s<a_*$ the uniform state is a saddle point, and the minimiser is modulated.
3. If the transition is continuous, then $C_{\rm MF}(a_s)\to0$ as $a_s\uparrow a_*$ and $C_{\rm MF}=0$ for $a_s\ge a_*$. Hence every point where $C_{\rm MF}=0.4$ satisfies $a_{\rm MF}(0.4)<a_*$, and there $\chi_{\rm RPA}^{-1}<0$.

For the card's system the paper itself states that the transition "is of continuous nature", "in agreement with our eGPE calculations at zero temperature". So in the paper's own eGPE, the point where $C=0.4$ lies strictly below $42.37\,a_0$ ($L_x=40r_0$), at a distance that does not depend on $N$.

**Landau form** (verifier D2). Near a continuous transition write $e(A)=s(a_s-a_*)A^2+bA^4$, $b>0$, with $\hat C_1=2A$. The minimiser for $a_s<a_*$ has $A^2=s(a_*-a_s)/2b$. So $\hat C_1=c$ at
$$a_{\rm MF}(c)=a_*-\frac{bc^2}{2s},\qquad \chi^{-1}_{\rm RPA}\big(a_{\rm MF}(c)\big)=-\frac{bc^2}{2}<0 .$$
$N$ does not appear. (Mutant N18: a crossing at $a_*+bc^2/2s$ is not a stationary minimum.)

Propositions 6 and 7 contradict each other for large $N$. H1 puts the crossings on the fluid side and drives them to $a_*$. Mean field keeps them at $a_{\rm MF}(c)<a_*$ for all $N$. Since the mean-field picture is the paper's own (continuous transition), H1 is not justified at the crossing.

### 6.4 A certified variational model for the card's tube

**Model.** Units $r_0$ and $\varepsilon_0$ ($\hbar=m=1$). Dipoles along $z$, tube along $x$. Transverse Gaussian $|\chi_\perp|^2=e^{-\rho^2/\sigma^2}/(\pi\sigma^2)$ with **fixed** width $\sigma^2=\frac94l_\perp^2=66.107\,r_0^2$ (close to the uniform-state optimum at $a_s\approx24$–$25\,a_0$). $n_1=N/L_x=15/2\,r_0^{-1}$, $a_{dd}=r_0/3$, $\epsilon_{dd}=a_{dd}/a_s$.

- Quasi-1D interaction (Blakie et al. 2020, Eq. 2 at $\eta=1$; also obtained by integrating $g[1+\epsilon_{dd}(3\cos^2\alpha-1)]$ against $e^{-k_\perp^2\sigma^2/2}$):
  $$\tilde V(k)=\frac{2}{\sigma^2}\Big[a_s+a_{dd}\Big(\tfrac12-\tfrac32Q(q)\Big)\Big],\quad q=\tfrac12k^2\sigma^2,\quad Q(q)=qe^qE_1(q).$$
- LHY (Bisset et al. Eqs. 5 and 8, integrated over the Gaussian): energy per particle $\Lambda\,\langle(n/n_1)^{5/2}\rangle$ with
  $$\Lambda=\tfrac4{25}\gamma_{QF}\frac{n_1^{3/2}}{(\pi\sigma^2)^{3/2}}=\frac{512}{75\pi}\,a_s^{5/2}\Big(1+\tfrac32\epsilon_{dd}^2\Big)\frac{n_1^{3/2}}{\sigma^3}.$$
- Two-mode ansatz: $\psi=\sqrt{n_1}\,\big(\sqrt{1-x}+\sqrt{2x}\cos k^*x\big)$, $0\le x\le\frac13$ (then $\psi\ge0$). Its density is $n_1[1+2\sqrt{2x(1-x)}\cos k^*x+x\cos2k^*x]$, so $\hat C_1=2\sqrt{2x(1-x)}$.

The energy per particle, up to an $x$-independent constant, is
$$e(x)=E_{k^*}x+2n_1x(1-x)\tilde V(k^*)+\tfrac{n_1}4x^2\tilde V(2k^*)+\Lambda\,[M_5(x)-1],$$
with $M_5=c^5+10c^3x+\frac{15}2cx^2$ and $c=\sqrt{1-x}$ (the period average of $(c+\sqrt{2x}\cos)^5$). Its derivative is
$$e'(x)=E_{k^*}+2n_1\tilde V(k^*)(1-2x)+\tfrac{n_1}2x\tilde V(2k^*)+\tfrac{15}4\Lambda\,\frac{2(1-x)^2-x^2}{\sqrt{1-x}},$$
and $e'(0)=E_{k^*}+2n_1\tilde V(k^*)+\frac{15}2\Lambda=2\chi^{-1}_{\rm RPA}(k^*)$.

**Theorem 8 (certified, inside this model).** With interval arithmetic (verifier D3–D6):

1. $q(k^*)\in[3.262267,3.262268]$, $Q(k^*)\in[0.798184,0.798195]$; $q(2k^*)\in[13.04906,13.04907]$, $Q(2k^*)\in[0.933015,0.933024]$. The enclosure uses $Q(q)=q\int_0^\infty e^{-t}/(q+t)\,dt$. The integrand is convex, so the midpoint rule is a lower bound and the trapezoid rule an upper bound. The tail is at most $e^{-40}/(q+40)$.
2. **RPA instability:** $2\chi^{-1}_{\rm RPA}(24.90\,a_0)\in[-1.76,-1.52]\times10^{-5}$ and $2\chi^{-1}_{\rm RPA}(24.92\,a_0)\in[1.77,2.01]\times10^{-5}\,\varepsilon_0$. $\chi^{-1}_{\rm RPA}$ increases with $a_s$. So $a_*\in(24.90,24.92)\,a_0$.
3. **Crossing:** let $x_c\in[0.02041684,0.02041685]$ solve $\hat C_1(x_c)=0.4$. At $a_s=23.8\,a_0$, $e'<0$ on $[0,x_c]$. At $a_s=24.0\,a_0$, $e'>0$ on $[x_c,\frac13]$. Since $\partial_{a_s}e'(x)>0$ on $[0,\frac13]$, these signs hold for all $a_s\le23.8$ and all $a_s\ge24.0$. Hence **every minimiser has $\hat C_1>0.4$ for $a_s\le23.8\,a_0$ and $\hat C_1<0.4$ for $a_s\ge24.0\,a_0$.** The model's 0.4-point lies in $(23.8,24.0)\,a_0$, at least $0.90\,a_0$ below $a_*$.
4. At that point $\chi^{-1}_{\rm RPA}\le\chi^{-1}_{\rm RPA}(24.0\,a_0)\in[-8.042,-8.030]\times10^{-4}\,\varepsilon_0<0$. H1 would need this to be positive (mutants N19, N20).
5. The same intervals come out for $(N,L_x)=(300,40r_0)$, $(600,80r_0)$, $(1200,160r_0)$ (D6; mutant N21). The crossing does not approach $a_*$ as $N$ grows.

*Proof of the monotonicity in $a_s$.* $\partial_{a_s}\tilde V=2/\sigma^2>0$ at every $k$. The coefficients of $\tilde V(k^*)$ and $\tilde V(2k^*)$ in $e'$ are $2n_1(1-2x)\ge\frac23n_1$ and $\frac{n_1}2x\ge0$ on $[0,\frac13]$. $\Lambda\propto a_s^{5/2}+\frac32a_{dd}^2a_s^{1/2}$ increases. $M_5'(x)=\frac{15}4[2(1-x)^2-x^2]/\sqrt{1-x}\ge\frac{15}4\cdot\frac79>0$ on $[0,\frac13]$. The verifier checks the identity for $M_5'$ and the formula for $M_5$ in exact arithmetic. ∎

The comparison is direct. At the model's crossing, $\chi^{-1}_{\rm RPA}\approx-8\times10^{-4}\,\varepsilon_0$. By Corollary 3.1, the exact $\chi^{-1}$ in any state with $\hat C_1\ge0.4$ at $T=0$ lies in $(0,1.714\times10^{-4}]\,\varepsilon_0$. The linear RPA form has the wrong sign there.

**Cross-check with a richer ansatz (non-rigorous).** `scratch/variational_tube.py` (floating point, stdlib only) uses the same model with a cosine series of 10 harmonics. It gives a continuous transition. $\hat C_1=0.4$ at $24.483\,a_0$ and $C_{\rm mm}=0.4$ at $24.449\,a_0$, which are $0.43$ and $0.46\,a_0$ below $a_*=24.909\,a_0$. Near $a_*$, $\hat C_1^2$ is close to linear in $a_*-a_s$, as the Landau form predicts. The two-mode ansatz fixes the second harmonic, so it overestimates the gap ($1.02\,a_0$). The sign and the $N$-independence are the same in both.

**Limits of the model.** The model's $a_*\approx24.9\,a_0$ is far from the paper's 3D eGPE value $42.37\,a_0$. A single Gaussian width cannot follow the transverse compression inside droplets, and the LHY uses $\mathcal Q_5\approx1+\frac32\epsilon_{dd}^2$. So the model gives no number for the card. It shows the structure that the reviewer described, for the card's own $n_{1D}$, $\omega_\perp$ and $k^*$. The general statement (Proposition 7 with the paper's own "continuous" eGPE) does not depend on this model.

### 6.5 Conclusion for point 1: withdrawals

H1 fails at the contrast-0.4 crossing in mean field, and it is incompatible with the mean-field picture for large $N$. No rigorous domain is known in which H1 holds **at the crossing**. Therefore revision 1 **withdraws**:

1. the old Theorem 4 and the bracket $\Delta_{\rm fs}\in[2.41,5.08]\,u_{\rm eff}\,a_0$ (and $[5.5,11.6]\,a_0$ at $u_{\rm MF}$), with all its table rows and the $T=100$ nK numbers;
2. the statement that the finite-size part of the shift scales exactly as $1/L_x$;
3. the statement that "a zero bulk shift is not excluded" by the published numbers;
4. the protocol step that reads the intercept $\Delta a_{\rm bulk}$ of a fit $a_{\rm cell}(T,L)-a_{\rm cell}(0,L)=\Delta a_{\rm bulk}+B/L$ as the bulk shift.

The slope $s$, $u_{\rm eff}$ and $u_{\rm MF}$ were model inputs of Theorem 4 only. They are no longer used. No replacement bracket is offered.

---

## 7. First-harmonic contrast versus max–min contrast (reviewer point 2)

Let $f\ge0$ be a profile on one period with mean 1. Write $A$ for the modulus of its first Fourier coefficient, $\hat C_1=2A$, and $C_{\rm mm}=(f_{\max}-f_{\min})/(f_{\max}+f_{\min})$.

**Proposition 9 (one-sided bound; this is Lemma 6 of the original).**
$$\hat C_1\le\frac{4\,C_{\rm mm}}{\pi\,(1-C_{\rm mm})},\qquad\text{equivalently}\qquad C_{\rm mm}\ge\frac{\pi\hat C_1}{4+\pi\hat C_1}.$$

*Proof.* Let $D=f_{\max}-f_{\min}$ and $\mu=(f_{\max}+f_{\min})/2$. After a shift, $A=\frac1\lambda\int(f-\mu)\cos ky\,dy\le\frac D2\cdot\frac2\pi=D/\pi$. From $f_{\min}\le1$ and $f_{\max}=f_{\min}(1+C_{\rm mm})/(1-C_{\rm mm})$ we get $D=2C_{\rm mm}f_{\min}/(1-C_{\rm mm})\le2C_{\rm mm}/(1-C_{\rm mm})$. ∎ (Verifier E3 on 120 random histograms with rigorous trigonometric enclosures.)

**Proposition 10 (no two-sided relation exists).**
(i) For every $C\in(0,1)$, $f=1+C\cos2ky$ has $C_{\rm mm}=C$ and $\hat C_1=0$. So no bound $\hat C_1\ge h(C_{\rm mm})$ with $h(C)>0$ exists.
(ii) For every $A\in(0,\frac12]$, $f=1+2A\cos ky+(1-2A)\cos3ky$ is $\ge0$, has $f(0)=2=f_{\max}$ and $f(\lambda/2)=0$. So $C_{\rm mm}=1$ while $\hat C_1=2A$. No bound $C_{\rm mm}\le h(\hat C_1)$ with $h<1$ exists.

*Proof.* Direct evaluation; for (ii), $f\ge1-2A-(1-2A)=0$. ∎ (Verifier E1, E2; mutants N23, N24.)

**Consequences.**

1. $C_{\rm mm}=0.4$ only gives $\hat C_1\in[0,0.8489]$, and the lower end is attained. A $\hat C_1$-based crossing and a $C_{\rm mm}$-based crossing therefore cannot be mapped onto each other without further information about the profile.
2. Inside a restricted family a two-sided relation can exist. For the two-mode ansatz of Sec. 6.4, $C_{\rm mm}=\hat C_1/(1+x)\in[\frac34\hat C_1,\hat C_1]$ (verifier E4). This does not transfer to the paper's PIMC histograms. Their profiles are not in that family, and the paper does not state its alignment or binning. The estimators also differ in averaging: a single-configuration or unaligned histogram includes noise that $\hat C_1$ removes by alignment.
3. **The comparison of any number of this work with the paper's $7.00\,a_0$ shift is removed** (old Summary item 5 of proof.md and old README item 4). Point 1 already removes the bracket that was compared. Point 2 means that, even with a valid bracket for $\hat C_1$, no comparison with the $C_{\rm mm}$-based shift would follow.

---

## 8. What this answers, and a protocol without the withdrawn readings

**Rigorous statements that remain.**

- At $T=0$, any state with $\hat C_1\ge0.4$ in the card's cell has $S(k^*)\ge12$ and $\chi(k^*)\ge5836.1\,\varepsilon_0^{-1}$ (Theorem 3).
- At $572$ nK, a centroid crossing needs $\chi\ge149.38\,\varepsilon_0^{-1}$. With kurtosis $\le2$, a crossing also has $\chi\le298.77\,\varepsilon_0^{-1}$ (Theorem 3(d)). So the response at a $572$ nK crossing is at most $0.0512$ times the minimum response at a $T=0$ crossing. This is a statement about $\chi$, not about $a_s$.
- For large cells, a fixed-threshold crossing can only occur where $S(k^*)/N\ge c^2/4$ (Corollary 3.2).
- H1 does not describe the crossing (Sec. 6). The location of the crossing relative to $a_*$, and its $N$-dependence, must come from a computation of the modulated state, not from fluid-side linear response.

**Answer to "bulk boundary or finite-size crossover?"** This work does not settle it. It shows only that the old estimate of the finite-size part was not valid.

**Protocol (revised).** These steps assume no finite-size law and read no intercept as a bulk shift.
1. Use the same estimator at every temperature, preferably $\hat C_1$ (Sec. 3). Record $S(k^*)$ (single slice) and $\chi(k^*)$ (centroid, Lemma 4) as well. Then Theorem 3 and Corollary 3.1 can be checked on the data.
2. Run PIGS at $T=0$ and PIMC at $T\in\{0.15,0.3,0.45,0.57\}\,\mu$K, with $L_x\in\{40,80,120\}r_0$ at $n_{1D}=365\,\mu$m$^{-1}$ and about 8 values of $a_s$ in $[40,52]\,a_0$.
3. Report $a_{\rm cell}(T,L)$ for each estimator, with its own error. Report $S(k^*)/N$ against $L$ at fixed $a_s$. A Bragg peak means $S/N\to$ const. Decay of $S/N$ means the order is not long-ranged, and then a fixed-threshold crossing need not converge as $L\to\infty$.
4. Compare $T=0$ and $T>0$ only at fixed $L$ and with the same estimator. Any extrapolation in $L$ must use a form that the data support. This work does not supply one.
5. Keep $f_s>0.1$ on the supersolid–superfluid branch, as the card asks.

**Heuristic remark, not proved and not used.** The infinite tube is one-dimensional for translational order. At $T>0$ (and, for quantum 1D systems, possibly at $T=0$), true crystalline long-range order may be absent, so $S(k^*)/N\to0$ for every $a_s$. If so, the "modulation boundary" of the infinite tube is a crossover. A proof for this Hamiltonian is not given here.

---

## 9. Exact versus approximate

| Statement | Status |
|---|---|
| Lemmas 1–5, Theorems 1–2, inequality (FB) | **Known exact results** (Sec. 4.5), valid for the card's full Hamiltonian in the finite cell. |
| Theorem 3, Corollaries 3.1–3.2, Propositions 5, 6, 9, 10 | **Exact.** Theorem 3(d) is conditional on the kurtosis bound and monotone contrast. Proposition 6 is conditional on H1, and it is used only to show what H1 implies. |
| Proposition 7 | **Exact within mean field**, given a continuous transition (the paper states this for its eGPE). |
| Theorem 8 | **Rigorous within the stated two-mode quasi-1D eGPE model** (interval arithmetic). The model is not the card's microscopic Hamiltonian, and its $a_*$ differs from the 3D eGPE value. |
| `scratch/variational_tube.py` | **Non-rigorous** floating-point cross-check of Theorem 8 with a richer ansatz. |
| Old Theorem 4, $\Delta_{\rm fs}$ bracket, $1/L_x$ law, zero-bulk-shift statement, intercept reading | **Withdrawn** (Sec. 6.5). |
| 1D no-LRO remark | **Heuristic.** Not used. |
| Parameter audit | Exact rational/interval arithmetic. |

## 10. Open gaps

- **G1.** No $T=0$ ab-initio (PIGS/DMC) value of the 0.4-crossing in the $40r_0$ cell is produced. This is the main task of the card.
- **G2.** No valid estimate of the finite-size part of the published shift exists after the withdrawal of Theorem 4. A replacement would need the modulated-state response, for example from a finite-$N$ fluctuation theory around the eGPE droplet state, or from QMC data.
- **G3.** The location of the paper's own $C=0.4$ eGPE point below $42.37\,a_0$ is not computed. The paper gives no eGPE contrast curve, and a 3D eGPE solver is outside this stdlib-only work. Theorem 8 gives the location only in a quasi-1D model.
- **G4.** The paper's estimator (max–min of a histogram; alignment and binning not stated) is not $\hat C_1$. By Proposition 10 the two cannot be related without more information.
- **G5.** The difference between eGPE and exact $T=0$ results is not bounded here.
- **G6.** The superfluid-fraction side of the card ($f_s>0.1$) is not analysed beyond the protocol.

## 11. Reproduction

`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` runs 30 positive checks and 25 negative-control mutations, in exact rational or outward-rounded interval arithmetic, with no floating point. It exits 0 only if every check passes and every mutation is detected. Its stdout is stored byte for byte in `verification_output.txt`. Two runs give identical output (SHA-256 `ffbf58c7e6f46fe25ae05b70a052caf333f3cf2a650bbe77a8eb0dcda604ca0d`).

Mutations tied to the reviewer points: N14–N16 (point 3: Falk–Bruch form, Duhamel factor, reduction to Theorem 1); N17–N22 (point 1: sign of $\chi$, Landau location, two-mode crossing location, sign of $\chi^{-1}_{\rm RPA}$ at the crossing, $N$-independence, $N$-law forced by H1); N23–N24 (point 2: no two-sided relation); N25 (model enclosure).

The optional cross-check `python3 -I -B scratch/variational_tube.py` takes about 10 s and prints the numbers quoted in Sec. 6.4.
