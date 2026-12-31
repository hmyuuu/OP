# PC-5718 — Partial Result

**Card.** PC-5718 (`PC-005718`): *Ab-initio low-temperature shift of the modulation boundary in a cylindrical dipolar gas.*
**Live card.** https://openrsi.foundation/openrsi-physics/commons/p/PC-005718/
**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Claim type.** **Partial Result.** This is not a Full Solution. No new path-integral (PIMC) or ground-state (PIGS) Monte Carlo data is produced here.

---

## 0. Summary

The card asks for the scattering length $a_s$ at which the axial density contrast falls through $0.4$. It asks for this at $T=0$ and at $T\lesssim 0.57\,\mu$K, in the same 300-atom cell ($L_x=40r_0$). It also asks if the shift is a bulk effect or a finite-size crossover.

This document gives five results.

1. **Exact sum-rule sandwich (Theorem 1, Theorem 2).** For the static structure factor $S(k)$ and the static density response $\chi(k)$ of the full many-body Hamiltonian in the cell:
   $$k_BT\,\chi(k)\;\le\;S(k)\;\le\;k_BT\,\chi(k)+\frac{E_k}{6k_BT}\quad(T>0),\qquad S(k)^2\le \tfrac12E_k\,\chi(k)\quad(T=0),$$
   with $E_k=\hbar^2k^2/2m$. These are exact. They use only the f-sum rule.
2. **Exact estimator identities (Lemma 4).** Two estimators measure the intrinsic (centre-aligned) first-harmonic contrast $\hat C_1$. The single-slice estimator has second moment $N S(k)$. The bead-averaged (centroid) estimator has second moment $N k_BT\chi(k)$.
3. **Threshold theorem (Theorem 3).** $\hat C_1=c$ at $T=0$ needs $\chi(k^*)\ge N^2c^4/(8E_{k^*})$. At $T>0$, $\chi(k^*)\ge \kappa Nc^2/(4k_BT)$ is already enough. Here $\kappa$ is the kurtosis of the estimator. For the card's cell at $572$ nK with $c=0.4$ and $\kappa=2$, the $T>0$ value is $0.0512$ times the $T=0$ value. This is a factor of 19.5.
4. **Conditional shift bracket (Theorem 4).** Assume that $\chi^{-1}(k^*)$ is linear in $a_s$ near the boundary, with the same slope at both temperatures (RPA/Bogoliubov form). Then the finite-cell $0.4$-crossing moves to larger $a_s$ on heating by an amount $\Delta_{\rm fs}$ that is **not** a bulk effect. $\Delta_{\rm fs}$ has rigorous lower and upper bounds. In the card's cell at $572$ nK, $\Delta_{\rm fs}\in[2.41,\,5.08]\,u_{\rm eff}\;a_0$. Here $u_{\rm eff}=\sigma^2/[l_\perp^2(1+\lambda)]$ is one model parameter. The mean-field Gaussian width gives $u_{\rm MF}\approx2.28$. $\Delta_{\rm fs}$ goes to zero exactly as $1/L_x$ at fixed axial density.
5. **Consequence for the published comparison.** arXiv:2610.23687 reports $a_{\rm PIMC}=49.37\pm0.95\,a_0$ at $T\simeq0.5T_c$. It reports $a_{\rm eGPE}=42.37\,a_0$ ($L_x=40r_0$) and $44.18\,a_0$ ($L_{\rm opt}=29r_0$) at $T=0$. The shift from the estimator alone ($\Delta_{\rm fs}$) is of the same size as the reported same-cell shift $7.00\pm0.95\,a_0$. With $u_{\rm eff}=u_{\rm MF}$, a bulk shift of zero is **not excluded**. So the published numbers do not yet show a bulk "thermal promotion" of modulation. The test that decides this is the $1/L_x$ extrapolation in Sec. 7.

What stays open (Sec. 9): the T=0 ab-initio boundary itself, the true value of $u_{\rm eff}$ (LHY and beyond-RPA effects), and the kurtosis $\kappa$ at the crossing. Each of these needs new QMC data.

---

## 1. Sources (each checked online on 2026-12-31)

| Item | Value used | Primary source |
|---|---|---|
| Card text | $N=300$ $^{162}$Dy, $\omega_\perp=2\pi\times5050$ Hz, $L_x=40r_0$, $r_0=3a_{dd}$, $a_{dd}=129.2a_0$, $n_{1D}\approx365\,\mu$m$^{-1}$, contrast threshold 0.4, $f_s$ threshold 0.1, $T\lesssim0.57\,\mu$K | https://openrsi.foundation/openrsi-physics/commons/p/PC-005718/ |
| Paper | J. Sánchez-Baena, R. Bombín, J. Boronat, *Finite-temperature phase diagram of dipolar bosons in a cylindrical setup*, arXiv:2610.23687v1 [cond-mat.quant-gas], 16 Oct 2026 | https://arxiv.org/abs/2610.23687 (full HTML text read) |
| $C_6$ of Dy | isotropic $C_{6,00}=-2.27(3)$ a.u. (Table 6); "C6 coefficients ranging from -2277 to -2271 a.u." | H. Li, J.-F. Wyart, O. Dulieu, S. Nascimbène, M. Lepers, J. Phys. B **50**, 014005 (2017), arXiv:1607.05628v1 |
| $h$ | $6.626\,070\,15\times10^{-34}$ J Hz$^{-1}$ (exact) | NIST CODATA 2022, physics.nist.gov/cgi-bin/cuu/Value?h |
| $\hbar$ | $1.054\,571\,817\ldots\times10^{-34}$ J s (exact; used as $h/2\pi$) | …/Value?hbar |
| $k_B$ | $1.380\,649\times10^{-23}$ J K$^{-1}$ (exact) | …/Value?k |
| $m_u$ | $1.660\,539\,068\,92(52)\times10^{-27}$ kg | …/Value?u |
| $a_0$ | $5.291\,772\,105\,44(82)\times10^{-11}$ m | …/Value?bohrrada0 |
| $E_h$ | $4.359\,744\,722\,2060(48)\times10^{-18}$ J | …/Value?hr |
| $m(^{162}$Dy$)$ | $161.926\,8056(20)$ u | NIST Atomic Weights and Isotopic Compositions, ele=Dy |

The CODATA uncertainties are at most $3.1\times10^{-10}$ relative. They do not affect any digit given here. The verifier treats the quoted digits as exact rationals.

Exact quotes from arXiv:2610.23687v1 that this work uses:

- Contrast definition: "$C=\frac{\rho_{\rm max}-\rho_{\rm min}}{\rho_{\rm max}+\rho_{\rm min}}$ … The modulational transition takes place when $C$ becomes zero as the scattering length is increased. We find the values of the scattering length in the transition from the eGPE calculations to be $a=42.37$ $a_{0}$ for $L_{x}=40r_{0}$ and $a=44.18$ $a_{0}$ for the optimized box length $L_{\rm opt.}=29$ $r_{0}$."
- Noise floor: "showing a steep decline followed by a plateau with some peaks reaching up to $C\simeq 0.3\pm 0.05$. This is due to the statistical fluctuations in a single PIMC simulation, which give rise to a small finite contrast even for the case of an homogeneous phase. In view of this, for practical reasons, we set a threshold of $C=0.4$ to separate the modulated and fluid phases."
- Main comparison: "we find the scattering length values $a_{\rm PIMC}=49.37\pm 0.95$ $a_{0}$ at $T\simeq 0.5T_{c}$ and $a_{\rm eGPE}=44.18$ $a_{0}$ at $T=0$ for the supersolid-superfluid transition."
- Open question: "fully addressing this question will require to perform ab-initio calculations at temperatures lower than $0.5T_{c}$ or at zero temperature, which go beyond the eGPE and may yield significant quantitative corrections to mean-field results".
- Superfluid estimator: "$f_{\rm s}=\rho_{\rm s}/\rho=\frac{mk_{B}T}{N\hbar^{2}}\langle\textbf{W}^{2}\rangle$".

A search of GitHub issues in `OpenRSI-Foundation/physics-commons` for `PC-5718`, `PC-05718` and `PC-005718` found no issue about this card. (The only hits are unrelated: issue #5718 about PC-90402, and #5630.)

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

**Finding A (C6).** The paper's $C_6=0.02978$ is the 4-significant-figure value of $C_6=2277$ a.u. That number is the upper edge of the range $2271$–$2277$ a.u. in Li et al. It is not the isotropic $C_{6,00}=2.27\times10^3$ a.u., which gives $0.02969$. This difference is small. It changes only the $C_{12}$ needed for a given $a_s$, because $C_{12}$ is fitted to $a_s$ by a T-matrix. The card's microscopic model is therefore internally consistent.

**Finding B (comparison).** The paper compares PIMC at $L_x=40r_0$ with eGPE at $L_{\rm opt}=29r_0$, which gives a shift of $5.19\pm0.95\,a_0$. In the same cell the eGPE number is $42.37\,a_0$, and the shift is $7.00\pm0.95\,a_0$. The two methods also use different criteria. The eGPE uses $C\to0$, which is noise-free mean field. The PIMC uses $C=0.4$, which is above a noise floor. This work explains, with sum rules, why the second difference gives a positive shift by itself.

---

## 3. Set-up and definitions

$H=\sum_i\big[-\tfrac{\hbar^2}{2m}\nabla_i^2+\tfrac12m\omega_\perp^2(y_i^2+z_i^2)\big]+\sum_{i<j}V(\mathbf r_i-\mathbf r_j)$ on $[0,L)\times\mathbb R^2$. The axis $x$ is periodic. $V$ is the paper's Eq. (2): $C_{12}r^{-12}-C_6r^{-6}+\frac{C_{dd}}{4\pi}\frac{1-3\cos^2\theta}{r^3}$. In the periodic cell, use the periodic (Ewald) form of the dipolar term or any other convention. The results below need only one property: **$V$ and the trap are multiplication operators** in position space. $H$ is bounded below and has a discrete spectrum. $e^{-\beta H}$ is trace class.

For $k=2\pi n/L\neq0$:

- $\rho_k=\sum_{j=1}^N e^{-ikx_j}$. It is a bounded operator, $\|\rho_k\|\le N$.
- $S(k)=\langle\rho_k\rho_{-k}\rangle/N$. Here $\langle\cdot\rangle$ is the Gibbs state at $T>0$ or the ground state at $T=0$.
- $F(k,\tau)=\langle e^{\tau H}\rho_ke^{-\tau H}\rho_{-k}\rangle$ for $0\le\tau\le\beta$.
- $\chi(k)=\frac1N\int_0^\beta F(k,\tau)\,d\tau$. This is the static (Kubo) density response per particle, in units of 1/energy.
- $E_k=\hbar^2k^2/2m$.

**Estimators.** A converged PIMC run samples closed paths $x_j(\tau)$. Two natural random variables are:

- single-slice: $X_1=\sum_je^{-ikx_j(\tau_0)}$ for one fixed slice $\tau_0$ (PIGS uses the middle slice),
- centroid: $X_c=\frac1\beta\int_0^\beta\sum_je^{-ikx_j(\tau)}d\tau$ (the bead-averaged histogram).

**Intrinsic profile and first-harmonic contrast.** For each sample, shift all $x_j$ by $d=-\arg(X)/k$. Then the first Fourier coefficient becomes real and positive, equal to $|X|$. Fold the result onto the circle of length $\lambda=2\pi/k$. The shift is defined modulo $\lambda$, so the folded profile is well defined. Average the folded profiles to get $\bar\rho(y)$. Normalise it to $f(y)=\lambda\bar\rho(y)/N$, which has mean 1. Its first Fourier coefficient is
$$A=\mathbb E|X|/N .$$
Define the **first-harmonic intrinsic contrast** $\hat C_1:=2A$. If $f$ has only a first harmonic, $f=1+2A\cos ky$, then $\hat C_1$ is exactly the max–min contrast. In general the max–min contrast of $f$ is $C_{\rm mm}=(f_{\max}-f_{\min})/(f_{\max}+f_{\min})$.

---

## 4. Exact lemmas

**Lemma 1 (spectral form).** Let $\{|m\rangle,E_m\}$ be the eigenbasis of $H$. Let $p_m=e^{-\beta E_m}/Z$ (at $T=0$, $p_m=\delta_{m0}$). Let $a_{ml}=|\langle m|\rho_k|l\rangle|^2/N\ge0$ and $\omega_{ml}=E_l-E_m$. Then
$$S(k)=\tfrac12\sum_{m,l}a_{ml}(p_m+p_l),\qquad \chi(k)=\sum_{m,l}a_{ml}\frac{p_m-p_l}{\omega_{ml}} .$$
A term with $\omega_{ml}=0$ means $\beta p_m a_{ml}$ in $\chi$.

*Proof.* $F(k,\tau)=\sum_{m,l}p_m e^{-\tau\omega_{ml}}|\langle m|\rho_k|l\rangle|^2$. Also $\int_0^\beta e^{-\tau\omega}d\tau=(1-e^{-\beta\omega})/\omega$ and $p_me^{-\beta\omega_{ml}}=p_l$. This gives the formula for $\chi$. For $S$: $S(k)=\sum p_ma_{ml}$. Also $S(-k)=\sum_{m,l}p_ma_{lm}=\sum_{m,l}p_la_{ml}$. The operators $\rho_k$ and $\rho_{-k}$ are multiplication operators, so they commute. Hence $S(k)=S(-k)$, and $S$ is the mean of the two sums. ∎

**Lemma 2 (f-sum rule).** $\sum_{m,l}a_{ml}(p_m-p_l)\,\omega_{ml}=\frac1N\langle[[\rho_k,H],\rho_{-k}]\rangle=2E_k$.

*Proof.* Expand $\sum_l$ by completeness. The result is $\frac1N\langle\rho_k[H,\rho_{-k}]+\rho_{-k}[H,\rho_k]\rangle$. This differs from $\frac1N\langle[[\rho_k,H],\rho_{-k}]\rangle$ by $\frac1N\langle[H,\rho_k\rho_{-k}]\rangle$, and that term is zero because ${\rm Tr}\,e^{-\beta H}[H,B]=0$. Only the kinetic energy fails to commute with $\rho_k$. Use $[p_x,e^{\pm ikx}]=\pm\hbar k\,e^{\pm ikx}$. Then $[[\rho_k,T],\rho_{-k}]=N\hbar^2k^2/m$. ∎
(Verifier B6 checks this identity exactly for a free particle on a ring, with 200 random momentum distributions, some not symmetric.)

**Lemma 3 (scalar bounds).** For $x>0$, let $h(x)=\frac x2\coth\frac x2$. Then $1\le h(x)\le1+x^2/12$.

*Proof.* Put $y=x/2$. Both claims are $y\cosh y\ge\sinh y$ and $y\cosh y\le(1+y^2/3)\sinh y$. Compare the coefficients of $y^{2n+1}$. On the left the coefficient is $1/(2n)!$. On the right of the lower bound it is $1/(2n+1)!$, which is smaller. On the right of the upper bound it is $1/(2n+1)!+\frac13\cdot1/(2n-1)!$ for $n\ge1$. Multiply by $(2n+1)!$. The upper claim becomes $2n+1\le1+\frac{(2n+1)2n}3$, which is $3\le2n+1$. This is true for $n\ge1$, and $n=0$ gives $1\le1$. All coefficients are non-negative, so the series inequality holds for every $y>0$. ∎
(Verifier B1 checks the coefficients for $n\le400$ and the algebraic step. B2 checks $h$ on a grid with interval $\exp$.)

**Theorem 1 (finite-T sandwich).** For every $T>0$ and every $k\ne0$:
$$k_BT\,\chi(k)\le S(k)\le k_BT\,\chi(k)+\frac{E_k}{6k_BT}.$$

*Proof.* In Lemma 1, for each pair with $\omega=\omega_{ml}\ne0$, the ratio of the $S$-term to the $k_BT\chi$-term is $\frac{\beta\omega}2\coth\frac{\beta\omega}2=h(\beta|\omega|)$, because $(p_m+p_l)/(p_m-p_l)=\coth(\beta\omega/2)$. Pairs with $\omega=0$ have ratio exactly 1. Lemma 3 then gives term by term $k_BT\chi_{ml}\le S_{ml}\le k_BT\chi_{ml}+\frac{\beta}{12}a_{ml}(p_m-p_l)\omega_{ml}$. Add all terms and use Lemma 2. ∎
(Verifier B4 checks this on 40 random spectra with rigorous interval exponentials. B7 checks the single-mode Bogoliubov case.)

**Theorem 2 (T=0 bound).** In the ground state, $S(k)^2\le\frac12E_k\,\chi(k)$.

*Proof.* At $T=0$, Lemma 1 gives $S=\sum_lb_l$, $\chi=2\sum_lb_l/\omega_l$ and $E_k=\sum_lb_l\omega_l$, with $b_l=\frac12(a_{0l}+a_{l0})$ and $\omega_l=E_l-E_0>0$. If there is weight at $\omega=0$, then $\chi=\infty$ and there is nothing to prove. Cauchy–Schwarz gives $(\sum b)^2\le(\sum b\omega)(\sum b/\omega)$. ∎
The single-mode (Feynman–Bogoliubov) case $S=E_k/\varepsilon_k$, $\chi=2E_k/\varepsilon_k^2$ gives equality.

**Lemma 4 (estimator moments).** In the Trotter limit, $\mathbb E|X_1|^2=N\,S(k)$ and $\mathbb E|X_c|^2=N\,k_BT\,\chi(k)$.

*Proof.* $|X_1|^2$ is a diagonal function of the positions at one slice. Its path-integral average is $\langle\rho_k\rho_{-k}\rangle$. For $X_c$: $\mathbb E|X_c|^2=\beta^{-2}\int_0^\beta\!\int_0^\beta F(k,|\tau-\tau'|)\,d\tau d\tau'$. By cyclicity $F$ depends only on $\tau-\tau'$ modulo $\beta$, so this is $\beta^{-1}\int_0^\beta F\,d\tau=Nk_BT\chi$. ∎

**Lemma 5 (moments of $|X|$).** For any random variable $X$:
(i) $\mathbb E|X|\le(\mathbb E|X|^2)^{1/2}$ (Jensen);
(ii) $\mathbb E|X|\ge(\mathbb E|X|^2)^{3/2}/(\mathbb E|X|^4)^{1/2}=(\mathbb E|X|^2/\kappa)^{1/2}$, with $\kappa:=\mathbb E|X|^4/(\mathbb E|X|^2)^2$ (Hölder with exponents $3/2$ and $3$ on $|X|^{2/3}\cdot|X|^{4/3}$).
For a circular complex Gaussian, $\kappa=2$ and $\mathbb E|X|=\sqrt{\pi/4}\,(\mathbb E|X|^2)^{1/2}$. (Verifier B3 checks (i) and (ii) exactly on 300 samples.)

**Lemma 6 (max–min versus first harmonic).** For any non-negative profile $f$ with mean $1$ and real first coefficient $A\ge0$: $C_{\rm mm}\ge\pi A/(2+\pi A)=\pi\hat C_1/(4+\pi\hat C_1)$.

*Proof.* Let $D=f_{\max}-f_{\min}$ and $\mu=(f_{\max}+f_{\min})/2$. Then $A=\frac1\lambda\int(f-\mu)\cos ky\,dy\le\frac D2\cdot\frac1\lambda\int|\cos ky|\,dy=D/\pi$. Also $f_{\min}\le1$, so $f_{\max}+f_{\min}=2f_{\min}+D\le2+D$. Hence $C_{\rm mm}\ge D/(2+D)\ge\pi A/(2+\pi A)$, because $x\mapsto x/(2+x)$ increases. ∎
No upper bound on $C_{\rm mm}$ in terms of $A$ exists, because higher harmonics can raise $C_{\rm mm}$. For this reason the theorems below are stated for $\hat C_1$. This work proposes $\hat C_1$ as the "consistent intrinsic density estimator" that the card asks for.

---

## 5. Threshold theorem (exact)

Fix the cell, a mode $k^*\ne0$ and a threshold $c\in(0,1)$. "Crossing" means $\hat C_1=c$.

**Theorem 3.**
(a) $T=0$, single-slice (PIGS): a crossing implies $S(k^*)\ge Nc^2/4$. It therefore implies $\chi(k^*)\ge \chi^{\rm nec}_0:=N^2c^4/(8E_{k^*})$.
(b) $T>0$, single-slice: a crossing implies $k_BT\chi(k^*)\ge Nc^2/4-E_{k^*}/(6k_BT)$.
(c) $T>0$, centroid: a crossing implies $\chi(k^*)\ge Nc^2/(4k_BT)$.
(d) $T>0$, either estimator: if the kurtosis is $\le\kappa$, then a crossing implies $\chi(k^*)\le\kappa Nc^2/(4k_BT)$. If the contrast increases with $\chi$, then $\chi(k^*)\ge\chi^{\rm suff}_T:=\kappa Nc^2/(4k_BT)$ is enough for $\hat C_1\ge c$.

*Proof.* (a)–(c): Lemma 5(i) gives $c=2\mathbb E|X|/N\le2(\mathbb E|X|^2)^{1/2}/N$. Then use Lemma 4 with Theorem 2 (for a) or Theorem 1 (for b, c). (d): Lemma 5(ii) gives $c\ge2(\mathbb E|X|^2/\kappa)^{1/2}/N$, so $\mathbb E|X|^2\le\kappa N^2c^2/4$. Lemma 4 and $k_BT\chi\le S$ (Theorem 1) give the result. ∎

**Numbers for the card's cell** (verifier C1). $N=300$, $c=0.4$, $k^*=2\pi\cdot2/L_x$ (two droplets, spacing $20r_0$, as in the paper), $E_{k^*}/\varepsilon_0=\pi^2/200=0.049348$, $T=572$ nK:

| quantity (units $1/\varepsilon_0$) | value |
|---|---|
| $\chi^{\rm nec}_0$ ($T=0$) | $5836.1$ |
| $\chi^{\rm suff}_T$, $\kappa=2$ | $298.77$ |
| $\chi^{\rm nec}_T$, centroid | $149.38$ |
| $\chi^{\rm nec}_T$, single slice | $148.11$ |
| ratio $\chi^{\rm suff}_T/\chi^{\rm nec}_0=2\kappa E_{k^*}/(Nc^2k_BT)$ | $0.05119$ ($\kappa=2$); $0.07679$ ($\kappa=3$) |

**Meaning.** At $572$ nK, a $0.4$ contrast in the 300-atom cell can come from a density response that is 13 to 20 times smaller than the minimum response that gives the same contrast at $T=0$. In both cases the cause is the finite cell. In the thermodynamic limit at fixed $n_{1D}$, $\chi^{\rm nec}_0\propto N^2$ and $\chi^{\rm suff}_T\propto N$. If $\chi(k^*)$ stays finite, both crossings disappear as $N\to\infty$, and $\hat C_1\le2\sqrt{S/N}\to0$. So **a crossing of a fixed contrast threshold in a fluid is always a finite-size crossover**. A bulk modulated phase needs $S(k^*)/N\not\to0$ (a Bragg peak). That is the quantity to track against $L_x$.

Note on the reported noise floor. Suppose the paper's plateau $C\simeq0.3\pm0.05$ came from $\hat C_1$. Then Theorem 3 would need $S(k^*)\ge N(0.25)^2/4\approx4.7$ in phases the paper calls homogeneous. A weakly correlated fluid has $S\approx1$ and floor $\hat C_1\approx\sqrt{\pi/N}\approx0.10$ (Gaussian case). So the paper's max–min histogram estimator is probably noisier than $\hat C_1$, or the "homogeneous" states already have a strong soft-mode peak. This work cannot tell which, because the paper does not publish its estimator details.

---

## 6. Conditional shift bracket

**Hypothesis H1 (RPA soft mode).** On an interval of $a_s$ that contains the crossings at $T=0$ and at $T$:
$$\chi(k^*;a_s,T)^{-1}=s\,\big(a_s-a_*(T)\big),\qquad s>0\ \text{the same at both temperatures}.$$
Here $a_*(T)$ is where the mean-field (RPA) response diverges, that is, the bulk modulational instability. In Bogoliubov/RPA, $\chi^{-1}=\chi_0^{-1}+n_{1D}\tilde V_{1D}(k^*)$ with $\tilde V_{1D}=\frac{4\pi\hbar^2(a_s+a_{dd}F(k^*\sigma))}{m\,2\pi\sigma^2}$ for a Gaussian transverse density $\propto e^{-\rho^2/\sigma^2}$. This gives
$$s=\frac{2n_{1D}\hbar^2}{m\sigma^2}(1+\lambda),$$
where $\lambda$ collects the extra $a_s$-dependence of the LHY term. Write $u_{\rm eff}=\sigma^2/[l_\perp^2(1+\lambda)]$.

**Hypothesis H2.** The kurtosis of $X$ at the $T>0$ crossing is at most $\kappa$. Gaussian fluid: $\kappa=2$.

**Theorem 4.** Under H1 and H2, let $a_{\rm cell}(T)$ be a crossing point. Then
$$a_{\rm cell}(T)-a_{\rm cell}(0)=\big[a_*(T)-a_*(0)\big]+\Delta_{\rm fs},$$
$$\frac{4k_BT}{s\kappa Nc^2}-\frac{8E_{k^*}}{sN^2c^4}\;\le\;\Delta_{\rm fs}\;\le\;\begin{cases}\dfrac{4k_BT}{s\,Nc^2}&\text{centroid},\\[2mm]\dfrac{4k_BT}{s\,(Nc^2-2E_{k^*}/(3k_BT))}&\text{single slice}.\end{cases}$$
If the $T=0$ reference is the noise-free mean-field boundary $a_*(0)$ (an eGPE $C\to0$ point), drop the $-8E/(sN^2c^4)$ term.

*Proof.* Under H1, $a_{\rm cell}-a_*=1/(s\chi)$ at the crossing. Theorem 3(a) gives $0<a_{\rm cell}(0)-a_*(0)\le 8E/(sN^2c^4)$. Theorem 3(b,c) gives the upper bound on $a_{\rm cell}(T)-a_*(T)$. Theorem 3(d) gives the lower bound. Subtract. ∎

$\Delta_{\rm fs}$ is positive. It grows linearly in $T$. It goes to zero as $1/N\propto1/L_x$ at fixed $n_{1D}$. When $L$ grows, $k^*$ stays fixed by using $n^*=2L/(40r_0)$. In reduced units the leading term is $\Delta_{\rm fs}\approx\frac{2\tau\,u_{\rm eff}(l_\perp/r_0)^2}{(n_{1D}r_0)\,Nc^2}r_0$. **It does not depend on $k^*$.**

**Numbers** (verifier C3–C7, $N=300$, $c=0.4$, $\kappa=2$, $T=572$ nK, in $a_0$):

| $u_{\rm eff}$ | $\Delta_{\rm fs}$ centroid | $\Delta_{\rm fs}$ single slice |
|---|---|---|
| 1 | $[2.410,\,5.083]$ | $[2.410,\,5.126]$ |
| 3/2 | $[3.616,\,7.624]$ | $[3.616,\,7.689]$ |
| 2 | $[4.821,\,10.165]$ | $[4.821,\,10.252]$ |
| $u_{\rm MF}=2.2824$ | $[5.502,\,11.600]$ | $[5.502,\,11.700]$ |

- Finite-size scaling ($u_{\rm eff}=1$, centroid upper bound): $5.083$, $2.542$, $1.271\,a_0$ at $L_x=40,80,160\,r_0$. This is exactly $\propto1/L_x$ (C5).
- At $T=100$ nK ($u_{\rm eff}=1$): $[0.314,\,0.889]\,a_0$. The effect becomes small but does not vanish at the lowest temperatures (C6).
- PIMC($T$) against eGPE($T=0$) in the same cell, $7.00\pm0.95\,a_0$ (C7):
  - $u_{\rm eff}=1$: $\Delta_{\rm fs}\in[2.541,5.083]$, so the bulk shift lies in $[0.97,\,5.41]\,a_0$.
  - $u_{\rm eff}=u_{\rm MF}$: $\Delta_{\rm fs}\in[5.799,11.600]$, so the bulk shift lies in $[-5.55,\,2.15]\,a_0$. **Zero is inside.**
  - These windows do not yet include the unknown difference $\delta_{\rm eGPE}$ between the eGPE value and the exact $T=0$ value of $a_*(0)$. The paper itself says that $T=0$ ab-initio calculations "may yield significant quantitative corrections to mean-field results" (its Ref. [16]: F. Böttcher et al. 2019, *Dilute dipolar quantum droplets beyond the extended Gross-Pitaevskii equation*). This work does not bound $\delta_{\rm eGPE}$.

**Mean-field width $u_{\rm MF}$** (verifier C2). Use the Gaussian ansatz $\phi\propto e^{-\rho^2/2\sigma^2}$. The transverse energy per particle, in units of $\hbar\omega_\perp$, is $\frac1{2u}+\frac u2+\frac\gamma u$, with $u=\sigma^2/l_\perp^2$ and $\gamma=n_{1D}(a_s+a_{dd}/2)$. The $+a_{dd}/2$ is the average of $3\cos^2\alpha-1$ over transverse wavevectors at $k_x=0$, for dipoles perpendicular to the tube. The minimum is at $u^2=1+2\gamma$. This gives $u=2.2670$, $2.2824$, $2.3260$ at $a_s=42.37$, $44.18$, $49.37\,a_0$. The LHY term widens the tube, which increases $\sigma^2$. It also increases $s$ through $\lambda>0$. These two effects partly cancel. This work does not compute them (open gap G2).

---

## 7. What this answers, and the protocol that would finish the card

**Answer to "bulk phase boundary or finite-size crossover?"** For any fixed contrast threshold in a fixed finite cell, the crossing contains a finite-size part $\Delta_{\rm fs}$. This part is positive, proportional to $T$, and proportional to $1/L_x$ (Theorem 4, under H1–H2). A fluid crossing is always a finite-size crossover (Theorem 3). Under H1–H2, the size of $\Delta_{\rm fs}$ in the card's cell is of the same order as the whole published shift. Therefore the present data do not separate a bulk thermal shift from an estimator effect.

Heuristic remark, not proved here: the infinite tube is one-dimensional for translational order. At $T>0$, Peierls–Landau arguments exclude true crystalline long-range order in 1D when the interaction tail decays faster than $1/x^2$; the transverse-averaged dipolar tail decays as $1/x^3$. If that applies here, then $S(k^*)/N\to0$ for every $a_s$ at $T>0$, and the $T>0$ "modulation boundary" of the infinite tube is a crossover in all cases. The mean-field $a_*(T)$ is then only a mean-field instability point. A rigorous Mermin–Wagner-type proof for this Hamiltonian (with the $r^{-12}$ core and the trap) is not given here.

**Protocol that would turn this into a Full Solution.**
1. Use $\hat C_1$ (Sec. 3) with the same estimator type at all temperatures. Record $S(k^*)$ and $\chi(k^*)$ directly. $\chi$ comes free from the centroid estimator, by Lemma 4.
2. Run PIGS at $T=0$ and PIMC at $T\in\{0.15,0.3,0.45,0.57\}\,\mu$K. Use $L_x\in\{40,80,120\}r_0$ at $n_{1D}=365\,\mu$m$^{-1}$. Use about 8 values of $a_s$ in $[40,52]\,a_0$.
3. Fit $1/\chi(k^*)$ against $a_s$ at each $T$ to test H1 and to measure $s$. Measure $\kappa$ from the same samples to test H2.
4. Report $a_{\rm cell}(T,L)$ and fit $a_{\rm cell}(T,L)-a_{\rm cell}(0,L)=\Delta a_{\rm bulk}(T)+B(T)/L$. Check $B$ against Theorem 4. A non-zero intercept $\Delta a_{\rm bulk}(T)$ is the answer to the card.
5. Track $S(k^*)/N$ and the axial stiffness $f_s$ against $L$, as the card asks. A Bragg peak means $S/N\to$ const. A crossover means $S/N\sim1/L$. Keep $f_s>0.1$ on the supersolid–superfluid branch.

---

## 8. Exact versus approximate

| Statement | Status |
|---|---|
| Lemmas 1–6, Theorems 1–3 | **Exact theorems** for the card's full microscopic Hamiltonian in the finite cell. They need converged (Trotter-limit) sampling only through the meaning of the estimators (Lemma 4). |
| Theorem 4 | **Exact conditional theorem.** It is exact given hypotheses H1 (linear $\chi^{-1}$ in $a_s$ with a $T$-independent slope) and H2 (kurtosis $\le\kappa$). |
| Slope $s=2n_{1D}\hbar^2(1+\lambda)/(m\sigma^2)$, $u_{\rm MF}$ | **Model input** (RPA/Bogoliubov plus Gaussian variational width). Not a theorem. $\lambda$ (LHY) is not computed. |
| $\Delta_{\rm fs}$ numbers | Rigorous interval enclosures **given** $u_{\rm eff}$, $\kappa$, $N$, $c$, $T$. |
| Statement that zero bulk shift is not excluded | Follows from the table at $u_{\rm eff}=u_{\rm MF}$, $\kappa=2$. It needs the model value of $u_{\rm eff}$. |
| 1D no-LRO remark | **Heuristic.** Not proved, and not used anywhere else. |
| Parameter audit (Sec. 2) | Exact rational/interval arithmetic from verified constants. |

## 9. Open gaps (honest list)

- **G1.** No new $T=0$ ab-initio (PIGS/DMC) value of the $0.4$-crossing in the $40r_0$ cell is produced. This is the main computational task of the card, and it is not done here. A converged run with 300 atoms is far beyond a stdlib-only, single-threaded, exact verifier.
- **G2.** $u_{\rm eff}$ (the tube width and the LHY slope correction $\lambda$) is known only at the mean-field Gaussian level. The bracket for $\Delta_{\rm fs}$ is linear in $u_{\rm eff}$.
- **G3.** H1 (linear $\chi^{-1}(a_s)$ with the same slope at $T=0$ and $T$) and H2 ($\kappa\le2$) are not proved for the microscopic model. Both can be measured in the QMC data (protocol step 3).
- **G4.** The paper's own contrast estimator (max–min of a histogram, alignment not stated) is not $\hat C_1$. Lemma 6 gives only a one-sided link. So the numbers in Sec. 6 apply to the paper's crossing only as an estimate.
- **G5.** The difference between eGPE and exact $T=0$ results ($\delta_{\rm eGPE}$) is not bounded here.
- **G6.** The superfluid-fraction side of the card ($f_s>0.1$ at the boundary) is not analysed beyond the protocol.

## 10. Reproduction

`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` runs 22 positive checks and 14 negative-control mutations, all in exact or interval arithmetic. It exits 0 only if all checks pass and every mutation is detected. Its stdout is stored byte for byte in `verification_output.txt`.
