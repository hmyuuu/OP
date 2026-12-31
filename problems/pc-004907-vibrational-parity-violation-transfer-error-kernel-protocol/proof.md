# PC-4907 — Proofs and derivations

**Problem.** PC-4907 (PC-004907), *Scalable relativistic wavefunction methods for vibrational parity violation in chiral molecules*.
**Claim type.** Partial Result. This file does **not** contain new relativistic coupled-cluster calculations. See §7 for the open gaps.
**Contributor.** Huai-Ming Yu (Independent researcher), solver.

Notation. One enantiomer is fixed. The PV potential along one vibrational coordinate is $E_{\rm PV}(q)$. The vibrational states $\psi_n$ come from the parity-conserving potential $V(q)$. Their densities are $\rho_n=|\psi_n|^2$. The quantity the problem asks for is the transition difference

$$T_{n\to n'}[E_{\rm PV}] \;=\; E^{\rm PV}_{n'}-E^{\rm PV}_{n},\qquad E^{\rm PV}_n=\int E_{\rm PV}\,\rho_n\,dq ,$$

and the enantiomeric frequency difference is $\Delta\nu=2T/h$ (problem page; Ginges & Borschevsky, arXiv:2611.07997, Eq. 36).
"Verified by check Xn" refers to the line with that label in `verification_output.txt`.

---

## 1. Theorem 1 — Transfer identity and a sharp error bound for the transition difference

**Setting.** One dimension. $\rho_n,\rho_{n'}$ are probability densities with finite first moments. $F_n(q)=\int_{-\infty}^q\rho_n$. Let $\delta(q)$ be an error curve: the difference between two electronic-structure levels, for example a smaller and a larger basis, or HF and CCSD. Assume $\delta$ is absolutely continuous with $\|\delta'\|_\infty=L<\infty$.

**Statement.**
1. (Transfer identity) $T[E+\delta]-T[E]=\int\delta\,(\rho_{n'}-\rho_n)\,dq=-\int\delta'(q)\,\big(F_{n'}(q)-F_n(q)\big)\,dq.$
2. (Offset invariance) A constant $\delta\equiv c$ gives zero transition error.
3. (Bound) $|T[E+\delta]-T[E]|\le L\cdot W_1(\rho_n,\rho_{n'})$, with $W_1=\int|F_{n'}-F_n|\,dq$.
4. (Sharpness) For every pair of densities, some $\delta$ with $L=1$ reaches equality.

**Proof.** (1) Write $D=\rho_{n'}-\rho_n$ and $G=F_{n'}-F_n$, so $G'=D$ and $G(\pm\infty)=0$. Integration by parts on $[-R,R]$ gives $\int_{-R}^R\delta D=[\delta G]_{-R}^{R}-\int_{-R}^R\delta' G$. Since $|\delta(q)|\le|\delta(0)|+L|q|$, the boundary term is bounded by $(|\delta(0)|+LR)\,|G(\pm R)|$. Also $R\,|G(R)|\le\int_R^\infty |s|(\rho_n+\rho_{n'})ds\to0$, and the same holds at $-R$. So the boundary term vanishes as $R\to\infty$. (2) If $\delta'=0$, the integral in (1) is zero. (3) $|\int\delta' G|\le L\int|G|$. (4) Take $\delta'=-\operatorname{sign}G$. Then $-\int\delta' G=\int|G|$. ∎

**Discrete form, checked exactly.** On a grid the same argument is summation by parts: $\sum_i\delta_i D_i=-\sum_{i<N-1}(\delta_{i+1}-\delta_i)G_i$. Checks C1–C4 confirm the identity, offset invariance, the bound and the sharpness in exact rational arithmetic on 6 random rational density pairs. Mutation E8 (an off-by-one cumulative sum) breaks C1.

**Corollary 1a (moment form).** If $E_{\rm PV}(q)=\sum_k b_kq^k$ over the region where the densities are not negligible, then
$$T_{n\to n'}=\sum_{k\ge1} b_k\,\Delta M_k,\qquad \Delta M_k=\langle q^k\rangle_{n'}-\langle q^k\rangle_n ,$$
and an electronic error $\delta b_k$ moves $T$ by exactly $\sum_{k\ge1}\delta b_k\,\Delta M_k$. **$b_0=E_{\rm PV}(q_e)$ has weight zero.** This is what Sunaga & Saue (arXiv:2107.00682, §4.2) asked for: their CCSD benchmark is of $E_{\rm PV}$ at a fixed geometry. They wrote: "the protocol calculates a vibrational shift … rather than an absolute electronic PV energy as here. Further study is therefore required to judge the performance of the computational protocol." Corollary 1a gives the exact answer: the benchmark target must be $(b_1,b_2,\dots)$ weighted by the vibrational kernel $\Delta M_k$. The error of $b_0$ is irrelevant.

**Remark (several modes).** The moment form holds unchanged for a multi-mode polynomial $E_{\rm PV}(\mathbf q)=\sum_\alpha b_\alpha\mathbf q^\alpha$ with multi-index moments. A multi-dimensional analogue of item 3 would need Kantorovich–Rubinstein duality. We did not re-verify that duality from a primary source, so we do not claim item 3 in more than one dimension.

---

## 2. Theorem 2 — Exact vibrational layer for a Morse mode

**Setting.** $V(x)=D(1-y)^2$ with $y=e^{-ax}$, reduced mass $\mu$, and $\lambda=\sqrt{2\mu D}/(a\hbar)$. Let $u=1-y$ (the Morse coordinate), $\nu=n+\tfrac12$ and $w=1-\nu/\lambda$. Bound states exist for $n<\lambda-\tfrac12$.

**Statement.** For every bound state $n$:
1. $\langle u\rangle_n=\langle u^2\rangle_n=\nu/\lambda$ (exact).
2. $m_k=\langle y^k\rangle_n$ obeys the exact recursion ($a=D=1$, $\varepsilon=E_n/D=1-w^2$)
$$(2k+2)\,m_{k+2}=(4k+2)\,m_{k+1}+\Big[2k(\varepsilon-1)+\frac{k^3}{2\lambda^2}\Big]m_k,\qquad m_0=1,\ m_1=w .$$
3. $\langle u^3\rangle_n=1-\tfrac14 w\big(6-2w^2+\tfrac{1}{2\lambda^2}\big)$. Hence $\langle u^3\rangle_1-\langle u^3\rangle_0=\dfrac{3}{\lambda^2}-\dfrac{3}{2\lambda^3}$.
4. If $E_{\rm PV}=p_0+p_1u+p_2u^2$, then $E^{\rm PV}_n=p_0+(p_1+p_2)\,\nu/\lambda$. The levels are **exactly linear in $n$**, and $T_{n\to n'}=(p_1+p_2)(n'-n)/\lambda$ for all overtones.
5. On the class in item 4, the second-order perturbative formula
$$T_{0\to1}\approx\frac{\hbar}{2\mu\omega}\Big[P^{(2)}-\frac{P^{(1)}V^{(3)}}{\mu\omega^2}\Big],\qquad P^{(k)}=\frac{d^kE_{\rm PV}}{dx^k}\Big|_0,\ V^{(3)}=\frac{d^3V}{dx^3}\Big|_0$$
is **exact**. This is the formula printed by Darquié et al. (arXiv:1007.3352, §V) for $\Delta\nu_{\rm PV}=2T$ in energy units. It is exact only if $P^{[n]},V^{[n]}$ are read as $n$-th **derivatives**. If they are read as literal Maclaurin coefficients (coefficient of $q^n$), the harmonic term comes out too small by a factor 2 and the anharmonic term by a factor 6 (check E3).

**Proof.** (1) The energies are $E_n=D-(\sqrt D-\nu/c)^2$ with $c=\sqrt{2\mu}/(a\hbar)$, $\lambda=c\sqrt D$. Hellmann–Feynman in $D$ at fixed $a,\mu$ gives $\langle(1-y)^2\rangle=\partial E_n/\partial D=\nu/(c\sqrt D)=\nu/\lambda$. Ehrenfest ($\langle V'\rangle=0$, with $V'=2Day(1-y)$) gives $\langle y\rangle=\langle y^2\rangle$. Then $\langle u^2\rangle=1-2\langle y\rangle+\langle y^2\rangle=1-\langle y\rangle=\langle u\rangle$, so both equal $\nu/\lambda$.
(2) The 1-D hypervirial relation for a stationary state and a smooth $f$ is $2\langle f'(E-V)\rangle-\langle fV'\rangle+\frac{\hbar^2}{4\mu}\langle f'''\rangle=0$. (The sign of the last term was fixed on the harmonic ground state with $f=q^3$, and check E2 confirms the opposite sign fails.) Put $f=y^k$, $f'=-ky^k$, $f'''=-k^3y^k$, $V=(1-y)^2$, $V'=2y-2y^2$, $\hbar^2/(4\mu)=1/(2\lambda^2)$. Collect powers of $y$.
(3) Put $k=1$ in (2): $4m_3=6w+(-2w^2+\tfrac1{2\lambda^2})w$. Then $\langle u^3\rangle=1-3m_1+3m_2-m_3=1-m_3$. With $t=\nu/\lambda$ this is $\tfrac32t^2-\tfrac12t^3-w/(8\lambda^2)$. Subtract $n=0$ from $n=1$.
(4) Follows from (1).
(5) Take $\hbar=1$. $u'(0)=a$ and $u''(0)=-a^2$, so $P^{(1)}=ap_1$ and $P^{(2)}=a^2(2p_2-p_1)$. $V''(0)=2Da^2=\mu\omega^2$, $V'''(0)=-6Da^3$, and $\hbar/(\mu\omega)=1/(\lambda a^2)$ because $\hbar\omega=2D/\lambda$. Substitution gives $(p_1+p_2)/\lambda$, which is item 4 for $n=0\to1$. ∎

**Independent exact check.** The eigenfunctions are $\psi_n\propto z^{s}e^{-z/2}L_n^{(2s)}(z)$ with $z=2\lambda y$ and $s=\lambda-n-\tfrac12$. So $\langle z^k\rangle=\sum_{ij}c_ic_j\Gamma(2s+k+i+j)/\sum_{ij}c_ic_j\Gamma(2s+i+j)$. Every Gamma ratio is a rising factorial, so this is rational for rational $\lambda$. Check A1 confirms that these moments equal the recursion (2) for $k\le6$ on 30 states with 5 values of $\lambda$ (including non-half-integer $\lambda$). The recursion uses $\varepsilon$, so A1 also checks the energy formula. A2–A6 check items 1, 3, 4, 5 exactly. E1 (wrong exponent $s$), E2 (wrong hypervirial sign), E3 (literal-coefficient reading) and E4 (wrong sign of the cubic constant) all fail as required.

**Meaning for the problem.** This is a vibrational step with no grid error. If $E_{\rm PV}$ is fitted in powers of $u$ instead of $x$, the averages are exact rational numbers. The only error left is the electronic error, which goes through Theorem 1. The $u^3$ term is the first term that adds overtone non-linearity. Its weight $3/\lambda^2$ against $(p_1+p_2)/\lambda$ gives the exact criterion for when the cubic PV coefficient matters: $|3p_3/((p_1+p_2)\lambda)|$.

---

## 3. Theorem 3 — Harmonic + cubic vibrational kernel (dimensionless normal coordinate)

**Setting.** $H=\tfrac{\omega}{2}(p^2+q^2)+g\,q^3$, with $q$ the dimensionless reduced normal coordinate ($g=\phi_{qqq}/6$). Expand to first order in $g/\omega$.

**Statement.** $\langle q\rangle_n=-\tfrac{3g}{\omega}(n+\tfrac12)$ and $\langle q^3\rangle_n=-\tfrac{g}{\omega}\big[\tfrac{15}{2}(n^2+n)+\tfrac{11}{4}\big]$. The even moments do not change at first order. So for $0\to1$: $\Delta M_1=-3g/\omega$, $\Delta M_3=5\,\Delta M_1$, $\Delta M_2=1+O((g/\omega)^2,\phi_4)$, $\Delta M_4=3+O(\cdot)$, and
$$T_{0\to1}\simeq (b_1+5b_3)\,\Delta M_1+b_2\,\Delta M_2+3b_4 .$$
With $b_3=b_4=0$ and $\Delta M_2=1$, this is the Darquié et al. formula written in dimensionless units ($b_1\Delta M_1=-3gb_1/\omega$).

**Proof.** Ehrenfest: $\langle V'\rangle=\omega\langle q\rangle+3g\langle q^2\rangle=0$. Hypervirial with $f=q^2$: $4E\langle q\rangle-3\omega\langle q^3\rangle-7g\langle q^4\rangle=0$. Insert the zeroth-order values $\langle q^2\rangle=n+\tfrac12$, $\langle q^4\rangle=\tfrac32(n^2+n+\tfrac12)$ and $E=\omega(n+\tfrac12)$. ∎
Checks B1–B5 recompute every coefficient from first-order Rayleigh–Schrödinger sums in exact arithmetic. They use the similarity transform $S={\rm diag}(\sqrt{n!})$, which makes the ladder matrices integer. E5 ($\Delta M_3=3\Delta M_1$) fails as required.

---

## 4. Theorem 4 — Conditioning of the transition difference

Write $T=H+A$ with $H=b_2\Delta M_2+b_4\Delta M_4$ (harmonic part) and $A$ the rest (anharmonic part). Define $\kappa=(|H|+|A|)/|T|$. If the electronic method gives $H$ and $A$ with relative errors at most $\varepsilon$, then $|\delta T|/|T|\le\kappa\varepsilon$. The bound is sharp: equality holds for $\delta H=\varepsilon|H|\operatorname{sign}T$ and $\delta A=\varepsilon|A|\operatorname{sign}T$. (Triangle inequality.) So a correlated benchmark must converge the curve derivatives to $\varepsilon_T/\kappa$, not to $\varepsilon_T$. Darquié et al. stated the sign cancellation qualitatively. $\kappa$ makes it quantitative.

---

## 5. Proposition 5 — Test on published quasi-relativistic data (empirical, not a theorem)

**Data.** Brück, Sahu, Gaul & Berger, arXiv:2102.09897v2. C–F stretch $\nu_4$ of (S)-CHBrClF, CHClFI, CHBrFI, CHAtFI. Units are $10^{-12}$ cm$^{-1}$. We use the HF $E_{\rm PV}$ fit coefficients $b_0..b_4$ (Table II), the LDA coefficients (Table S23), the independent gradient-fit coefficients (Tables II, S23), the "Full 1D" vibrational averages (Table IV) and the 3-point curvatures (Table S24). The HF and LDA averages use the **same** vibrational wavefunctions (CCSD(T) force field, Table S7 caption). So HF→LDA is a clean "change of electronic method at fixed kernel". This is the situation the problem asks about for basis and correlation.

**Results (all exact or interval arithmetic; check labels in brackets).**
* [D1, D2] The transcription cross-checks pass. **A sign discrepancy in the source:** Table S23 gives LDA CHBrFI $b_4=-0.003719(4)$ (energy fit) but $a_3/4=+0.00372(5)$ (gradient fit). We cannot decide which sign is correct. D9 shows that the conclusions of D5 and D7 hold for either sign. The D6 value of $\Delta M_2$ for CHBrFI does depend on it (1.0997 as printed, 1.0082 if flipped).
* [D3] HF and LDA disagree on $E_{\rm PV}(q_e)$ by 1.99 to 3280 units. In all four molecules they even disagree in sign. The transition differs by only 0.2–0.7 % of that disagreement. This is Theorem 1(2) on real data.
* [D4] Harmonic/anharmonic cancellation: $\kappa=3.10$ (CHBrClF HF), 2.23 (CHClFI HF), 2.00 (CHBrFI HF), 1.44 (CHAtFI HF). CHAtFI-LDA has no cancellation ($\kappa=1.000$).
* [D5] Method transfer. Fit one number ($\Delta M_1$) on the HF transition only, with $\Delta M_2=1$, $\Delta M_3=5\Delta M_1$, $\Delta M_4=3$. Then predict the LDA transition from the LDA coefficients. The relative-error enclosures (with fit uncertainties and rounding propagated) are [−2.8,−1.5] %, [−1.3,−0.7] %, [−2.0,−1.7] % and [−5.4,−4.7] %. The real HF→LDA change of $T$ is up to 35 % (CHBrFI). So the kernel picks up the method change to within 1–5 %.
* [D6] Joint kernel per molecule from HF+LDA: $\Delta M_1=0.176$–$0.209$ and $\Delta M_2=1.070$–$1.100$ for all four molecules. The C–F stretch kernel is close to universal across the series.
* [D7, D8] Leave one molecule out: the mean kernel of the other three reproduces all 8 published transitions within 10 % (worst −9.97 %, CHBrFI HF). The harmonic-only kernel ($\Delta M_1=0$, $\Delta M_2=1$) gives the wrong sign in 6 of 8 cases (E10 confirms that it fails the 10 % test).
* [D10] The curvature from 3 analytic-gradient points at $q=\pm0.125,0$ (Table S24) matches $2b_2$ of the 17-point global fit within 1.74 %.

**Why D6 is plausible.** By Theorem 3, $\Delta M_1=-3g/\omega\approx0.2$ means $\phi_{qqq}\approx-0.4\,\omega$. $\Delta M_2-1\approx0.09$ has the size of a second-order term in $(g/\omega)^2$ plus a quartic constant. We did **not** check this against the cubic constants in Tables S12–S15: the units in the header of those tables could not be read with confidence from the PDF, so we did not use them.

---

## 6. The proposed method ("kernel-factorized protocol", KFP) and its error budget

1. **Vibrational kernel (cheap level).** Compute $\Delta M_\alpha$ for the target transition from an anharmonic force field (DFT or CCSD(T)). Use the exact Morse layer (Theorem 2) where it applies, or perturbation theory (Theorem 3). Multi-mode terms enter as multi-index moments.
2. **Electronic derivatives (expensive level: 4c/X2C relativistic CCSD or CCSD(T)).** Compute only $b_1,b_2$ (and $b_3$ if $|3b_3/b_1|$ is not small; Theorem 2 item 3 / Theorem 3). Use a 3–5 point stencil or analytic gradients near $q_e$. D10 shows that 3 local points give the curvature to <2 %. **$b_0$ is never needed** (Theorem 1). A full 17-point curve at the CC level is replaced by 3–5 points.
3. **Transition.** $T=\sum b_\alpha\Delta M_\alpha$.
4. **Error budget (rigorous given the inputs).** $|\delta T|\le\sum_\alpha|\delta b_\alpha|\,|\Delta M_\alpha|+\big|\sum_\alpha b_\alpha\,\delta(\Delta M_\alpha)\big|+L_{\rm res}W_1$. Here $L_{\rm res}$ is the slope of the part of $E_{\rm PV}$ not captured by the polynomial (Theorem 1). Basis or correlation convergence is reported on the single number $T$, and the needed accuracy on $b_\alpha$ is $\varepsilon_T/\kappa$ (Theorem 4).
5. **Benchmark design.** On a small molecule where full relativistic CC curves are possible, the test that matters is whether $\sum\delta b_\alpha\Delta M_\alpha$ predicts the change of $T$ between levels. D5 does exactly this test with HF→LDA as the change.

---

## 7. What is proved, what is not

**Proved (exact):** Theorems 1–4 (Theorem 1 item 3 in one dimension only). All identities are checked in exact rational arithmetic, and each mutation used as a negative control fails.
**Empirical:** Proposition 5. It covers 4 molecules, one mode (C–F stretch), quasi-relativistic ZORA HF/LDA data, and the 1-D treatment only.
**Not done (open):**
* No relativistic coupled-cluster calculation of any kind was run. There is no demonstration on a heavy-element complex. There is no basis or correlation convergence study of our own. These are the core of PC-4907 and remain open.
* Multi-mode effects: Brück et al. (Table IV) report 2-D changes of the transition of up to −105 % (CHAtFI, LDA). Our framework holds formally for several modes (multi-index moment form), but the demonstration is 1-D.
* The 6 %/10 % tolerances in D5/D7 are empirical. Their source is the kernel truncation (second-order $\Delta M_2$ corrections). We do not have a proved bound for it.
* The sign discrepancy in Table S23 (LDA CHBrFI $b_4$) is not resolved.
* Item 3 of Theorem 1 for more than one dimension depends on Kantorovich–Rubinstein duality, which we did not verify from a primary source.
