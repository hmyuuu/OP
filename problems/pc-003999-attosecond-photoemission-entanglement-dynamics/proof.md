# PC-3999 — Real-time ion–photoelectron entanglement from asymptotic photoelectron density matrices

**Card:** PC-3999 (`PC-003999`). Experimental measurement of real-time attosecond entanglement dynamics during photoemission.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Classification:** **Partial Result** (theory and protocol). This is not a Full Solution. The card asks for an *experimental* time trace. No new experimental data is given here.

---

## 0. Summary

The card asks this question. Can measurements give the build-up of ion–photoelectron entanglement on an attosecond time scale? It names three routes. One route is "appropriately calibrated retrieval from asymptotic spectra" with a justified purity assumption.

This document makes that route rigorous for single-photon ionization in a stated model. It gives these results:

1. **Theorem 1 (causal truncation, exact).** The transient electron reduced density matrix (RDM) at time *t* is ρ_e(t) = P_t ρ_e(∞) P_t. Here P_t is the projector onto emission times s ≤ t. The identity is exact in the model. It holds for mixed ensembles too (Lemma M), so it does not need the purity assumption.
2. **Theorem 2 (closed form).** The normalized ion RDM is a Hadamard product, ρ_ion(t) = D̂ ∘ G(t). D̂ is a static dipole-overlap matrix. G_kl(t) is the characteristic function of the truncated emission-time distribution at the ion level spacing Δ_kl. Only the temporal intensity envelope I(s) = |f(s)|² enters. Write f(s) = √I(s) e^{iφ(s)}. Then the trace is independent of the *temporal* phase φ(s) at fixed I(s). It is **not** independent of the *spectral* phase. A spectral chirp keeps the spectrum but stretches I(s). Example: a 100 as transform-limited Gaussian, chirped to 200 as with the same spectrum, raises C(∞) for Ar 3s⁻¹/3p⁻¹ from 0.5306 to 0.9515.
   * **Lemma S (spin singlet, Ar J = 0; §3).** The target is a closed-shell spin singlet and the dipole operator does not act on spin. So ion spin and photoelectron spin form a singlet, and D̂ = D̂^orb ⊗ ½1₂. With angle-resolved detection and unresolved electron spin, D̂ has rank 2, S_L⁰ = 1/2, and the full ion–photoelectron linear entropy is S_L(t) = 1/2 + p_{3s} p_{3p} C(t). The curve 2 p_{3s} p_{3p} C(t) is the linear entropy of the **spin-summed energy (orbital) density matrix** ρ_e^orb = Tr_spin ρ_e. It equals the full ion–photoelectron linear entropy only under spin-resolved detection.
3. **Theorem 3 (time–energy entanglement bound).** The dynamical linear entropy obeys S_L(t) − S_L⁰ ≤ σ_t² Σ_{k≠l} |D̂_kl|² Δ_kl²/ħ² ≤ 2 σ_t² Var_p(ε)/ħ². Here σ_t is the spread of emission times up to t. There is also a matching lower bound. So entanglement grows like the emission-time variance in units of the ion beat period.
4. **Proposition 4 (non-monotone build-up).** For a flat-top pulse the entanglement reaches its maximum inside the pulse and then *decreases*. This is certified with interval arithmetic.
5. **Proposition 5 (identifiability).** Photoelectron spectra and asymptotic purity do **not** determine the transient trace (an exact time-reversal counterexample). The phase-resolved RDM (KRAKEN / mixed-FROG) does determine it, up to a time origin.
6. **Theorem 6 (witness without a perfect purity assumption).** For a separable state, Tr ρ_AB² ≤ Tr ρ_e². So S_L(ρ_e(t)) > 1 − Tr ρ_AB(t)² certifies entanglement.
7. **Theorem 7 (robustness).** If the dipoles are flat only to a relative error η, the reconstruction error is at most 8η(1 + √(F(∞)/F(t))). A common Wigner delay gives only a time shift.
8. **Design numbers (certified intervals).** For a Gaussian pulse with 200 as FWHM of the temporal intensity I(s), the Ar⁺ 3s⁻¹/3p⁻¹ pair reaches 1 − |G(∞)|² ∈ 0.95146… Its beat period is 306.8 as. So this preparation has a true attosecond build-up. The Kr⁺ spin–orbit pair reaches only 1 − |G(∞)|² < 0.008. So spin–orbit pairs are not useful for an attosecond trace.

All finite checks are in `verify_all.py`. It uses exact rational arithmetic and interval arithmetic only.

---

## 1. Model and assumptions

Units: ħ = 1 unless stated. Time *s, t*. Energies *E, ε*.

* **A1 (weak field, first order).** The XUV field is F(t) = Re[f(t) e^{−iωt}]. f is a complex envelope with ∫|f|² < ∞. Ionization is treated in first-order perturbation theory with the rotating-wave approximation. Ground-state depletion and multiphoton terms are neglected.
* **A2 (channel picture, distinguishable electron).** The target starts in a pure state |g⟩ with energy E_g (closed shell, J = 0, as for He, Ar, Kr, Xe). The ion has levels |k⟩ with energies ε_k, k = 1..K. The ion levels may carry internal labels. The photoelectron states are |E, ν⟩. E is the asymptotic kinetic energy. ν collects angular and spin labels. The continuum Hamiltonian h_e is the same for all channels (no interchannel coupling after the pulse). Exchange antisymmetry between the photoelectron and the ion electrons is ignored. This is the usual ion ⊗ electron bipartition.
* **A3 (flat dipoles).** ⟨k; E, ν| d |g⟩ = d_{kν}. It does not depend on E over the relevant energies.
* **A4 (wide-band continuum).** The continuum variable E is extended to all of ℝ. This is the same "negligible spectral variation, not too close to threshold" condition that Berkane et al. use (arXiv:2407.14139).
* **A5 (post-selection on ionization).** Entanglement is evaluated for the normalized ionized part of the state. KRAKEN and mixed-FROG only see ionized events, so this is the measured object.

**Amplitudes.** Put Ω_k = ω + E_g − ε_k. This is the centre kinetic energy of channel k. Define the channel emission-time amplitude φ_k(s) = f(s) e^{−iΩ_k s}. In the interaction picture, A1–A4 give

  a_{kν}(E, t) = −i d_{kν} ∫_{−∞}^{t} φ_k(s) e^{iEs} ds.                    (1)

Let 𝓕 : L²(ℝ_s) → L²(ℝ_E), (𝓕u)(E) = (2π)^{−1/2} ∫ u(s) e^{iEs} ds. 𝓕 is unitary. Let Θ_t be multiplication by the indicator 1{s ≤ t}. Then

  a_{kν}(·, t) = −i √(2π) d_{kν} 𝓕(Θ_t φ_k).                                (2)

The ionized joint state at time t is Ψ(t) = Σ_{k,ν} |k⟩ ⊗ |ν⟩ ⊗ a_{kν}(·, t). It is not normalized. The norm² is the ionization yield up to t.

Schrödinger and interaction pictures differ by the local unitary e^{−iH_ion t} ⊗ e^{−ih_e t}. Local unitaries do not change the spectra of the reduced density matrices. So every entanglement quantity below is the same in both pictures.

---

## 2. Theorem 1 — causal truncation

Define the orthogonal projector P_t = 𝓕 Θ_t 𝓕^{−1} on L²(ℝ_E). Write P_t also for P_t ⊗ 1_ν.

**Theorem 1.** Assume A1–A4. For every t:

(a) Ψ(t) = (1_ion ⊗ P_t) Ψ(∞).

(b) ρ_e(t) = P_t ρ_e(∞) P_t. Here ρ_e = Tr_ion |Ψ⟩⟨Ψ| (not normalized).

(c) In the emission-time representation ρ̌ = 𝓕^{−1} ρ 𝓕, the kernel ρ̌_e(t)(s, s') is ρ̌_e(∞)(s, s') for s, s' ≤ t, and 0 otherwise.

(d) Ψ(t) is equal to the asymptotic state that the truncated pulse f·Θ_t makes.

*Proof.* (a) From (2), a_{kν}(·, t) = −i√(2π) d_{kν} 𝓕 Θ_t φ_k. Also a_{kν}(·, ∞) = −i√(2π) d_{kν} 𝓕 φ_k. So a_{kν}(·, t) = 𝓕 Θ_t 𝓕^{−1} a_{kν}(·, ∞) = P_t a_{kν}(·, ∞). (b) Take the partial trace over the ion of (1 ⊗ P_t)|Ψ(∞)⟩⟨Ψ(∞)|(1 ⊗ P_t). The ion factor is the identity, so the projector comes out on both sides. (c) Conjugate (b) by 𝓕. Then P_t becomes Θ_t. (d) In (1), the truncated pulse f·Θ_t gives the integral ∫_{−∞}^{∞} f(s)Θ_t(s) e^{…} ds. This is the same integral as ∫_{−∞}^{t}. After the pulse the interaction-picture amplitudes are frozen. ∎

**Lemma M (mixtures and jitter).** Take any ensemble of A1–A4 states with weights w_i. Each member can have its own pulse (shape, delay, CEP). All members use the same laboratory time origin. Then ρ̄_e(t) = P_t ρ̄_e(∞) P_t.

*Proof.* Theorem 1(b) holds for each member with the same P_t. The map ρ ↦ P_t ρ P_t is linear. ∎

So the *transient electron RDM* is always available from the asymptotic one under A1–A4. The purity assumption is needed only to *read* the purity of ρ_e(t) as entanglement. Theorem 6 removes that need when a joint-purity budget is known.

*Relation to prior work.* Berkane et al. (arXiv:2407.14139, Eqs. 7–10) build the same spectro-temporal truncation from Schmidt modes. They follow Desrier et al., PRA 98, 053406 (2018). They test it numerically on a 2D model molecule. Theorem 1 states the exact conditions under which that construction is not an approximation. It works on the RDM directly, with no Schmidt decomposition. Lemma M extends it to mixed ensembles. *Verifier: checks A1, A4, A6. They use an exact rational unitary in place of 𝓕 on a 6-bin emission-time grid with 3 ion levels and 2 angular channels.*

---

## 3. Theorem 2 — Hadamard form, emission-time characteristic function

Define:
* the intensity I(s) = |f(s)|² and the cumulative intensity F(t) = ∫_{−∞}^t I;
* the truncated emission-time distribution w_t(s) = I(s) 1{s ≤ t}/F(t); let X, X' be independent and identically distributed with law w_t;
* the dipole Gram matrix D_kl = Σ_ν d_{kν} conj(d_{lν}), D̂ = D/Tr D, and p_k = D̂_kk (branching ratios);
* the level spacings Δ_kl = ε_k − ε_l;
* G_kl(t) = E[e^{iΔ_kl X}] = F(t)^{−1} ∫_{−∞}^t I(s) e^{iΔ_kl s} ds.

**Theorem 2.** Assume A1–A5. Then:

(a) ρ_ion(t)/Tr ρ_ion(t) = D̂ ∘ G(t). Here ∘ is the entrywise (Hadamard) product.

(b) If the joint ionized state is pure (true under A1–A5 for a pure target and one deterministic pulse), then
  Tr ρ̂_e(t)² = Tr ρ̂_ion(t)² = Σ_{k,l} |D̂_kl|² |G_kl(t)|².

(c) S_L(t) := 1 − Tr ρ̂_e(t)² = S_L⁰ + Σ_{k≠l} |D̂_kl|² (1 − |G_kl(t)|²). Here S_L⁰ = 1 − Σ_{k,l} |D̂_kl|² is the static (angular/spin) part.

(d) 1 − |G_kl(t)|² = 2 E[ sin²(Δ_kl (X − X')/2) ].

(e) ρ̂_ion(t), and so S_L(t), depend on the pulse only through the temporal intensity envelope I(s) = |f(s)|². Write f(s) = √I(s) e^{iφ(s)}. Then ρ̂_ion(t) and S_L(t) are independent of the temporal phase φ(s) at a fixed temporal intensity envelope I(s). This covers the carrier–envelope phase and any temporal chirp φ(s). They are **not** independent of the spectral phase of f (see the remark after the proof).

*Proof.* (a) (ρ_ion)_kl = Σ_ν ⟨a_{lν}(t), a_{kν}(t)⟩ = 2π D_kl ⟨Θ_t φ_l, Θ_t φ_k⟩ by Parseval. Now conj(φ_l) φ_k = I(s) e^{i(Ω_l − Ω_k)s} = I(s) e^{iΔ_kl s}. So (ρ_ion)_kl = 2π D_kl F(t) G_kl(t). The trace is 2π F(t) Tr D. (b) For a pure bipartite state the two reduced density matrices have the same nonzero spectrum (Schmidt). Then use |(D̂∘G)_kl|² = |D̂_kl|²|G_kl|². (c) Use G_kk = 1. (d) |E e^{iΔX}|² = E E' e^{iΔ(X−X')} = E cos(Δ(X−X')), by symmetry in X ↔ X'. Then use 1 − cos x = 2 sin²(x/2). (e) In (a), the pulse enters only through conj(φ_l) φ_k = |f(s)|² e^{iΔ_kl s}. The factor e^{iφ(s)} cancels against its conjugate. So only I = |f|² appears in G, and D̂ does not depend on the pulse. ∎

*Remark on Theorem 2(e): temporal phase versus spectral phase.* The invariance in (e) holds at a **fixed temporal intensity envelope** I(s). A spectral phase does not keep I(s) fixed. Take a spectral amplitude f̃(ω) = exp(−qω²) with q = a + ib, a > 0. The spectrum |f̃(ω)|² = exp(−2aω²) does not depend on the spectral chirp b. But f(s) ∝ exp(−s²/(4q)), so I(s) ∝ exp(−s² Re(1/q)/2). The intensity variance is σ² = 1/Re(1/q) = (a² + b²)/a = σ₀² + b²/σ₀², with σ₀² = a. So b² = 3a² doubles σ and the FWHM at the same spectrum. For Ar⁺ 3s⁻¹/3p⁻¹ (§9), a 100 as transform-limited Gaussian gives C(∞) ∈ (0.5306, 0.5307). The same spectrum chirped to 200 as gives C(∞) ∈ (0.9514, 0.9515). So spectral chirp changes S_L(t). The converse also holds: a temporal phase φ(s) at fixed I(s) changes the spectrum, and so the photoelectron spectrum, but does not change S_L(t). This agrees with Proposition 5: the trace is set by the emission-time distribution, not by the spectrum. A temporal phase that broadens the spectrum makes A3/A4 (flat dipoles over the band) harder to meet. The invariance is a statement inside the model A1–A5. *Verifier: H1–H5; negative controls N12–N14.*

*Remarks.*
* With angle-resolved detection at a fixed direction Ω̂ **and** a resolved (post-selected) electron spin, the electron index ν takes one value. Then D is rank one: D_kl = d_k conj(d_l), |D̂_kl|² = p_k p_l and S_L⁰ = 0. With angle-resolved detection and **unresolved** electron spin, D is not rank one. For a J = 0 target the ion and photoelectron spins form a singlet, D̂ has rank 2 and S_L⁰ = 1/2 (Lemma S below). Angle-integrated detection keeps |D̂_kl|² ≤ p_k p_l (Cauchy–Schwarz on the Gram matrix). Then S_L⁰ > 0 comes from angular and spin entanglement. That part is present from the first instant.
* For two energy levels (any degeneracies): S_L(t) = S_L⁰ + κ (1 − |G(t)|²), with κ = 2 Σ |D̂_kl|² over cross-level pairs. Below, C(t) := 1 − |G(t)|² is called the *dynamical coherence loss*.
* Gaussian intensity I ∝ exp(−s²/(2σ²)): |G(∞)| = exp(−Δ²σ²/2), so C(∞) = 1 − exp(−Δ²σ²). The FWHM of I is T = 2σ√(2 ln 2).
* Kr⁺ example (single p₀ hole, flat radial dipoles, spin–orbit ion levels): |1,0⟩|↑⟩ = √(2/3)|3/2,1/2⟩ − √(1/3)|1/2,1/2⟩. In each spin sector κ_sector = 2·(2/3)(1/3) = 4/9. With the two spin sectors averaged, S_L(t) = 1/2 + (2/9)C(t). The static 1/2 is hole–electron spin entanglement. A real Kr experiment also makes p_{±1} holes, with other weights. The formula above is only the p₀ sector.

*Verifier: A2, A3, A5 (exact equality on the discrete model), B1 (identity (d), exact), G5.*

### 3.1 Lemma S — spin singlet structure for a J = 0 target

**Lemma S.** Assume A1–A5 and in addition:
* the target ground state is a closed-shell spin singlet (¹S₀, J = 0, as Ar);
* the dipole operator does not act on spin;
* the ion levels are one-hole doublets, and their energies do not depend on spin (LS picture, no spin–orbit splitting; for Ar this treats 3p⁻¹ as one level, see the note below).

Write each ion state as (orbital state a, spin σ) and each photoelectron label as ν = (orbital/angular label μ, spin τ). Then:

(a) Ψ(t) = Φ_orb(t) ⊗ |S = 0⟩. Here Φ_orb(t) is the ion-orbital ⊗ electron-orbital state of Theorem 1 with spinless dipoles d_{aμ}. |S = 0⟩ = (|↑⟩_ion|↓⟩_e − |↓⟩_ion|↑⟩_e)/√2.

(b) D̂ = D̂^orb ⊗ ½1₂, where D̂^orb is the normalized Gram matrix of the d_{aμ}. So rank D̂ = 2 rank D̂^orb.

(c) ρ_e(t) = ρ_e^orb(t) ⊗ ½1₂, where ρ_e^orb = Tr_spin ρ_e is the **spin-summed energy (orbital) density matrix**. A detector that does not resolve electron spin measures ρ_e^orb(E, E').

(d) The full ion–photoelectron linear entropy is S_L(t) = 1/2 + ½ S_L^orb(t). Here S_L^orb(t) = 1 − Tr ρ̂_e^orb(t)² obeys Theorem 2(c) with D̂^orb in place of D̂.

(e) Angle-resolved detection at a fixed direction Ω̂, two ion levels 3s⁻¹ and 3p⁻¹ (any orbital sublevels m). Then D̂^orb has rank one, D̂ has rank 2, and
  S_L⁰ = 1/2,  S_L(t) = 1/2 + p_{3s} p_{3p} C(t),  S_L^orb(t) = 2 p_{3s} p_{3p} C(t).
S_L(t) runs from 1/2 at the start of the pulse to 1/2 + p_{3s} p_{3p} C(∞) ≤ 1/2 + p_{3s} p_{3p}.

(f) Spin-resolved detection. Post-select the photoelectron spin on a state |τ⟩. Then the ion spin is the orthogonal state |τ̄⟩, the conditional joint state is Φ_orb(t) ⊗ |τ̄⟩|τ⟩, and the ion–photoelectron linear entropy is S_L^orb(t). In case (e) it is 2 p_{3s} p_{3p} C(t), with S_L⁰ = 0.

*Proof.* (a) The ground state has total spin S = 0. The dipole operator does not act on spin, so the ionized part also has S = 0. An ion doublet and an electron spin-1/2 couple to S = 0 only in the singlet. The orbital amplitudes d_{aμ} do not depend on spin, and the energy wave functions a_k(E, t) depend only on the level k. So the spin factor is the same for every term and factors out. (b) D_{(aσ),(bσ')} = Σ_{μ,τ} d_{aμ} conj(d_{bμ}) s_{στ} s_{σ'τ} with s_{↑↓} = −s_{↓↑} = 1/√2, s_{↑↑} = s_{↓↓} = 0. The spin sum is ½δ_{σσ'}. (c) The partial trace of |S = 0⟩⟨S = 0| over the ion spin is ½1₂. The orbital and spin factors are in a product, so ρ_e = ρ_e^orb ⊗ ½1₂. (d) Purity is multiplicative over tensor products: Tr ρ̂_e² = Tr (ρ̂_e^orb)² · Tr(½1₂)² = ½ Tr (ρ̂_e^orb)². So S_L = 1 − ½(1 − S_L^orb) = ½ + ½ S_L^orb. Φ_orb is a pure state of the Theorem-2 type, so Theorem 2(c) applies to it. (e) At a fixed direction the orbital electron label μ takes one value. Then D^orb_{ab} = y_a conj(y_b) has rank one. Put p_{3s} = Σ_{a ∈ 3s}|y_a|²/Σ_a|y_a|² and p_{3p} = 1 − p_{3s}. By Theorem 2(b) and G = 1 inside a level, Tr (ρ̂_e^orb)² = p_{3s}² + p_{3p}² + 2 p_{3s} p_{3p} |G(t)|² = 1 − 2 p_{3s} p_{3p} C(t). Then use (d). The bound uses C ≤ 1. (f) The singlet gives ⟨τ|_e |S = 0⟩ = ±|τ̄⟩_ion/√2. The conditional state is a product in spin, so only the orbital factor contributes. ∎

*Notes.*
* Theorem 2 itself is unchanged. It holds with k running over all ion states including spin, and ν including the electron spin. Lemma S only makes D̂ explicit. With unresolved spin, S_L⁰ ≥ 1/2 always, because Σ|D̂|² = ½ Σ|D̂^orb|² ≤ ½.
* What a spin-unresolved KRAKEN / mixed-FROG measurement reconstructs, via Theorem 1, is ρ_e^orb(t). Its linear entropy is S_L^orb(t), the **linear entropy of the spin-summed energy (orbital) density matrix**. It is not the full ion–photoelectron linear entropy. The full value follows from Lemma S(d), S_L(t) = 1/2 + ½ S_L^orb(t), under the assumptions of Lemma S. S_L^orb(t) equals the full ion–photoelectron linear entropy only under spin-resolved detection (f).
* Entanglement witness. If the orbital parts are entangled, then ion and photoelectron are entangled. (Tracing out a local subsystem on each side keeps a separable state separable.) So Corollary 6a may be applied to ρ_e^orb(t), with ε(t) the impurity budget of the orbital joint state.
* Ar 3p⁻¹ fine structure. The ²P_{3/2}–²P_{1/2} splitting (1431.58 cm⁻¹, beat period 23.3 fs) is neglected in Lemma S. Spin–orbit coupling mixes spin and orbit in the ion, so the singlet product (a) is then not exact. On the attosecond scale the effect is small: the fine-structure pair alone reaches only C(∞) ≈ 5.24 × 10⁻⁴ at 200 as (§9 table, row 1). This size estimate is not a certified error bound.

*Verifier: S1–S6 (exact model with ion orbital states 3s, 3p_{m=−1,0,1}, ion and electron spin, six emission-time bins, energy basis via the exact Cayley unitary); negative controls N15–N17.*

---

## 4. Theorem 3 — time–energy entanglement bound

Let σ_t² = Var(X) under w_t. Let L_t be the length of the smallest interval that holds the support of w_t (L_t may be ∞).

**Theorem 3.** Under the hypotheses of Theorem 2(c):

  Σ_{k≠l} |D̂_kl|² Δ_kl² σ_t² (1 − Δ_kl² L_t²/12)  ≤  S_L(t) − S_L⁰  ≤  σ_t² Σ_{k≠l} |D̂_kl|² Δ_kl²  ≤  2 σ_t² Var_p(ε).

Here Var_p(ε) = Σ_k p_k ε_k² − (Σ_k p_k ε_k)². In SI units, replace Δ by Δ/ħ and Var_p(ε) by Var_p(ε)/ħ².

*Proof.* Put Y = X − X'. Then E[Y²] = 2σ_t² and |Y| ≤ L_t.
Upper: sin²(y/2) ≤ y²/4. With Theorem 2(d), 1 − |G_kl|² ≤ 2·(Δ_kl²/4)·2σ_t² = Δ_kl² σ_t².
Lower: for 0 ≤ u ≤ √3, sin u ≥ u − u³/6 ≥ 0. So sin² u ≥ u²(1 − u²/6)² ≥ u²(1 − u²/3). For u > √3 the right side is negative. So sin²(y/2) ≥ (y²/4)(1 − y²/12) for all real y. Next, y²(1 − c y²) ≥ y²(1 − c L²) when y² ≤ L² and c ≥ 0. So 1 − |G_kl|² ≥ (Δ_kl²/2)·E[Y²]·(1 − Δ_kl² L_t²/12) = Δ_kl² σ_t² (1 − Δ_kl² L_t²/12).
Sum with weights |D̂_kl|². Last step: |D̂_kl|² ≤ D̂_kk D̂_ll = p_k p_l, since D̂ is a Gram matrix. Then Σ_{k≠l} p_k p_l (ε_k − ε_l)² = 2 Var_p(ε). ∎

**Corollary 3a (design rule / speed limit).** Suppose a dynamical entanglement S_L − S_L⁰ ≥ s must be reached by time t. Then the emission-time spread must satisfy σ_t ≥ ħ √(s / (2 Var_p ε)). For two levels: σ_t ≥ (ħ/Δ) √(s/κ).

**Corollary 3b (early-time law).** If Δ_max L_t → 0, then S_L(t) − S_L⁰ = σ_t² Σ_{k≠l} |D̂_kl|² Δ_kl² · (1 + O(Δ_max² L_t²)). In words, entanglement grows like the variance of emission times measured in units of the ion beat period.

*Interpretation.* The photoelectron carries "which-time" information about when the ion was formed. The ion levels dephase at rate Δ. So emission-time spread becomes ion–electron entanglement. Theorem 3 makes this exact, with both bounds.

*Verifier: B3, B4, B5 on the discrete model with certified angles (B2). C3 and C4 check the continuous flat-top case on 60 grid points. G1 checks the Gaussian case.*

---

## 5. Proposition 4 — non-monotone build-up

**Proposition 4.** Take a flat-top intensity, I = const on [t₀, t₀ + T]. For t₀ < t ≤ t₀ + T:
  |G(t)| = |sinc(Δ(t − t₀)/2)|, with sinc x = sin x / x, and C(t) = 1 − sinc²(Δ(t − t₀)/2).
If T ≥ 9/Δ, then C(t₀ + 2π/Δ) = 1 (the maximum). Also C(t₀ + 9/Δ) < 0.96, with a certified value 0.952811598… So S_L(t) is not monotone in t. The ion–electron entanglement *falls* during the pulse.

*Proof.* w_t is uniform on [t₀, t]. So G(t) = e^{iΔ t₀}(e^{iΔ(t−t₀)} − 1)/(iΔ(t − t₀)). Its modulus is |sinc(Δ(t−t₀)/2)|. sin π = 0 gives C = 1. The value at Δ(t − t₀) = 9 is certified by interval evaluation of sin(9/2). ∎

*Smooth pulses (numerical observation only, not certified).* A floating-point scan found only tiny overshoots. For a Gaussian with Δσ = 2: max C ≈ 0.98256 versus C(∞) ≈ 0.98168. For sin² intensity the relative overshoot was ≤ 6 × 10⁻⁵ in the scanned range. So a clearly non-monotone trace needs sharp pulse edges, as from FEL or spectral-filter shaping. This paragraph is **not** part of the certified results.

*Verifier: C1, C2; negative control N6.*

---

## 6. Proposition 5 — what data identify the trace

**Proposition 5.** Assume A1–A5.
(a) Let f be real and f_rev(s) = f(−s). Both pulses give the same photoelectron spectra ρ_e(∞)(E, E) and the same asymptotic purity. Their transient traces S_L(t) can differ.
(b) The phase-resolved asymptotic RDM ρ_e(∞) determines S_L(t) for all t, up to the choice of time origin.

*Proof.* (a) |𝓕[f(−·) e^{−iΩ·}](E)| = |conj(𝓕[f e^{−iΩ·}](E))| because f is real. So the spectra agree. |G_kl^{rev}(∞)| = |∫ I(−s) e^{iΔs} ds|/F = |conj(∫ I(u) e^{iΔu} du)|/F. So the asymptotic purities agree. Exact example: Δ = π. I = (1 on [0,1), 2 on [1,2)) and its reverse (2 on [0,1), 1 on [1,2)). Both give π²|G(∞)|² = 4/9. At t = 3/2, π²|G|² = 1 for the first pulse and 8/5 for the reversed one. (b) Theorem 1(b) gives ρ_e(t) from ρ_e(∞). The time origin enters only through P_t. A global shift s → s + τ conjugates ρ_e(∞) by e^{iEτ}. ∎

So spectra-only data and purity-only data cannot reconstruct the build-up. A measurement of the energy coherences ρ_e(E, E') with a fixed phase reference (KRAKEN, mixed-FROG) is necessary. Under A1–A5 it is also sufficient. In the time-reversal example, the time-domain diagonal ρ̌_e(∞)(s, s) ∝ I(s) tells the two pulses apart.

*Verifier: D1–D3; negative control N7.*

---

## 7. Theorem 6 — witness without a perfect purity assumption

**Theorem 6.** For every separable state ρ_AB on a finite or separable Hilbert space,
  Tr ρ_AB² ≤ min(Tr ρ_A², Tr ρ_B²).

*Proof.* Write ρ_AB = Σ_i q_i α_i ⊗ β_i, with q_i ≥ 0 and α_i, β_i density operators. Then Tr ρ_AB² = Σ_{ij} q_i q_j Tr(α_iα_j) Tr(β_iβ_j). Each factor Tr(XY) of two density operators is in [0, 1]. It is ≥ 0 because both are positive. It is ≤ 1 by Cauchy–Schwarz and purity ≤ 1. Drop the β factor (it is ≤ 1, and the α factor is ≥ 0). This gives Σ q_i q_j Tr(α_iα_j) = Tr ρ_A². The B side is the same. ∎
(This is the Rényi-2 case of the entropic separability criterion of Horodecki & Horodecki, PRA 54, 1838 (1996). The proof is here so the document is complete.)

**Corollary 6a (operational witness).** Suppose the ionized joint state at time t has purity Tr ρ_AB(t)² ≥ 1 − ε(t). If the reconstructed S_L(ρ̂_e(t)) > ε(t), then ion and photoelectron are entangled at time t.

Lemma M guarantees that the reconstructed ρ̂_e(t) is correct even for mixed ensembles. So only a *budget* ε(t) is needed, not exact purity. The criterion is sufficient, not necessary. The verifier gives a Werner state with p = 1/2. It is entangled but not detected (E3).

*Verifier: E1–E3; negative control N8.*

---

## 8. Theorem 7 — robustness and calibration

**Theorem 7 (non-flat dipoles).** Let the true dipoles be d_{kν}(E) = d_{kν}(1 + η_{kν}(E)) with sup_{k,ν,E} |η_{kν}(E)| ≤ η. Let S_L^true(t) be the true transient linear entropy. Let S_L^rec(t) be the one from P_t ρ_e(∞) P_t, where ρ_e(∞) is the true asymptotic RDM. Assume pure joint states. Then
  |S_L^rec(t) − S_L^true(t)| ≤ 8η (1 + √(F(∞)/F(t))).

*Proof.* Let Ψ₀(t) be the flat-model state with dipoles d_{kν}. By Theorem 1, Ψ₀(t) = (1 ⊗ P_t)Ψ₀(∞) and ‖Ψ₀(t)‖² = 2π Tr D · F(t).
In first order, the true transient amplitude is d_{kν}(E) times the truncated integral. So ‖Ψ_true(t) − Ψ₀(t)‖ ≤ η ‖Ψ₀(t)‖. This holds per (k, ν) block, and the blocks are orthogonal.
Also Ψ_rec(t) = (1 ⊗ P_t)Ψ_true(∞) and ‖P_t‖ ≤ 1. So ‖Ψ_rec(t) − Ψ₀(t)‖ ≤ η ‖Ψ₀(∞)‖ = η r_t ‖Ψ₀(t)‖, with r_t = √(F(∞)/F(t)).
For nonzero vectors, ‖u/‖u‖ − v/‖v‖‖ ≤ 2‖u − v‖/‖u‖.
For unit vectors ψ, φ: ‖ψψ* − φφ*‖₁ = 2√(1 − |⟨ψ,φ⟩|²) ≤ 2‖ψ − φ‖. The partial trace does not increase the trace norm. |Tr ρ² − Tr σ²| = |Tr (ρ − σ)(ρ + σ)| ≤ 2‖ρ − σ‖₁. So the purity is 4-Lipschitz in the joint unit vector.
Combine the two distances to Ψ₀ with the triangle inequality: 4·2η + 4·2η r_t. ∎

The constant 8 is crude. On the exact test pairs in the verifier, the worst observed ratio |ΔP|/‖ψ − φ‖ is about 0.73, against the proven 4 (F1). The factor √(F(∞)/F(t)) is the honest message. Reconstruction is *ill-conditioned at early times*, when little of the pulse has acted. η must bound the dipole variation over every energy that the truncated amplitudes reach. Sharp truncation spreads the spectrum, so this is a strong requirement.

**Proposition 7b (common Wigner delay is a pure time shift).** Let d_{kν}(E) = d_{kν} e^{iEτ}, with the same τ for all channels. Then S_L^rec(t) = S_L^true(t − τ) for every t.

*Proof.* The true transient state is (1 ⊗ e^{iEτ}) Ψ₀(t). This is a local unitary of the flat-model state, so S_L^true(t) = S_L^flat(t), the flat-model value. Multiplication by e^{iEτ} is the delay u(s) ↦ u(s − τ) under 𝓕. So P_t e^{iEτ} 𝓕φ = e^{iEτ} 𝓕 Θ_{t−τ} φ. Then Ψ_rec(t) = (1 ⊗ e^{iEτ}) Ψ₀(t − τ), so S_L^rec(t) = S_L^flat(t − τ) = S_L^true(t − τ). ∎

Channel-dependent Wigner delays τ_k ≠ τ_l are **not** covered by an exact result here. That is an open gap (§10).

---

## 9. Specified preparation and protocol (proposal, not executed)

**Recommended preparation: argon, 3s⁻¹ and 3p⁻¹ channels, one isolated attosecond pulse.**
Splitting: Ar⁺ 3s3p⁶ ²S_{1/2} − 3s²3p⁵ ²P_{3/2} = 108721.537 cm⁻¹ (uncertainty 0.012 cm⁻¹; NIST ASD ver. 5.12, see §9.1). Then Δ = 2πc ν̃ = 20.47935 rad/fs and the beat period 2π/Δ = 1/(c ν̃) ∈ (306.8, 306.9) as. These are certified intervals from the exact SI value of c.

Certified C(∞) = 1 − exp(−Δ²T²/(8 ln 2)) for Gaussian intensity FWHM T (verifier section G). T is the FWHM of the temporal intensity I(s), whatever the spectral phase. A chirped pulse enters at its actual, stretched T, not at its transform limit (Theorem 2(e) and the remark after it). For example, the 100 as and 200 as columns of the Ar 3p⁻¹–3s⁻¹ row can have the same spectrum.

| ion pair | 2π/Δ | T = 100 as | T = 200 as | T = 500 as | T = 2 fs |
|---|---|---|---|---|---|
| Ar⁺ ²P_{3/2}–²P_{1/2} | 23.30 fs | 1.31e-4 | 5.24e-4 | 3.27e-3 | 0.0511 |
| Kr⁺ ²P_{3/2}–²P_{1/2} | 6.21 fs | 1.84e-3 | 7.35e-3 | 0.0451 | 0.522 |
| Xe⁺ ²P_{3/2}–²P_{1/2} | 3.17 fs | 7.08e-3 | 0.0280 | 0.163 | 0.942 |
| Ar⁺ 3p⁻¹–3s⁻¹ | 306.8 as | 0.5306 | 0.9515 | ≈1 | ≈1 |
| He⁺ 1s–2s (n = 2 shake-up) | 101.3 as | 0.9990 | ≈1 | ≈1 | ≈1 |

Reading: only pairs with Δ ≳ 1/σ, that is splittings of order 10 eV, show a build-up that lasts some hundreds of attoseconds. Spin–orbit pairs need femtosecond pulses (Theorem 3 makes this a hard bound in the model). He shake-up builds up fast, but κ ≤ 2p₀p₁ is small, because the shake-up branching is small.

### 9.1 Level data (checked against NIST ASD)

Every level energy used in §9 and in `verify_all.py` was checked on 2026-12-31 against the live NIST Atomic Spectra Database. Each value below is copied verbatim from the ASD tab-delimited output. Each energy is measured from the ion ground level, which ASD lists at 0.

Citation: A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team (2024), *NIST Atomic Spectra Database* (ver. 5.12), https://physics.nist.gov/asd, DOI https://doi.org/10.18434/T4W30F. Accessed 2026-12-31.

Query URL pattern (energy levels; replace `<SP>` with `Ar+II`, `Kr+II`, `Xe+II` or `He+II`):
`https://physics.nist.gov/cgi-bin/ASD/energy1.pl?de=0&spectrum=<SP>&units=0&format=3&output=0&page_size=15&multiplet_ordered=0&conf_out=on&term_out=on&level_out=on&unc_out=1&j_out=on&submit=Retrieve+Data`

| spectrum | level (ASD notation) | energy (cm⁻¹) | ASD uncertainty (cm⁻¹) | ASD reference code |
|---|---|---|---|---|
| Ar II | 3s2.3p5 ²P°_{1/2} | 1431.5831 | 0.0008 | L15349 |
| Ar II | 3s.3p6 ²S_{1/2} | 108721.537 | 0.012 | L15349 |
| Kr II | 4s2.4p5 ²P°_{1/2} | 5370.10 | not listed | not listed on this row (ground level: L12196) |
| Xe II | 5s2.5p5 ²P°_{1/2} | 10537.01 | not listed | L6925 |
| He II | 2s ²S_{1/2} | (329179.762313) | 0.000009 | L19200 |

ASD puts the He II value in parentheses. The ASD level-data help page (https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html) says that parentheses mark energies from ab-initio calculation. ASD lists He II 2p ²P°_{1/2} at (329179.2939406) cm⁻¹. This is 0.468 cm⁻¹ below 2s. The difference changes no certified digit in the table above.

The check corrected two values in the earlier draft. (1) Ar II 3s3p⁶ ²S_{1/2} was 108722.62 cm⁻¹; the NIST value is 108721.537 cm⁻¹. The Ar 3s/3p row moves by less than 1 × 10⁻⁵ in C(∞): C(∞) = 0.530619 at 100 as and 0.951460 at 200 as. (2) The He⁺ row used the 2s energy but was labelled 2p. It is now labelled 1s–2s.

The only other physical constant is the speed of light, c = 299 792 458 m/s. This value is exact in the SI. The Ar 3s Cooper-minimum position "about 42 eV" in step 1 below is an approximate literature value. It is not an ASD quantity, and no certified result uses it.

**Protocol.**
1. Ionize Ar with a single attosecond pulse whose band is far from the 3s Cooper minimum (about 42 eV). This keeps A3 reasonable. Measure the angle-resolved branching p_{3s}, p_{3p} at the detection direction.
2. Measure the phase-resolved photoelectron RDM ρ_e(∞)(E, E') with KRAKEN (or mixed-FROG). Cover both photolines and use one common IR reference. Then the emission-time axes of both lines are on the same clock. Without spin resolution this is the spin-summed energy (orbital) RDM ρ_e^orb(∞)(E, E') (Lemma S(c)). Optional variant: add spin-resolved detection (for example a Mott or VLEED spin polarimeter after the energy analyser). Then the measured conditional RDM carries the full ion–photoelectron entanglement (Lemma S(f)), at a large cost in count rate.
3. Model test: under A1–A4 the time-domain diagonal ρ̌_e(∞)(s, s) must be proportional to the XUV intensity I(s). Compare with an independent streaking / FROG-CRAB measurement of I(s). Use the agreement to set a dipole-flatness budget η.
4. Compute ρ_e^orb(t) = P_t ρ_e^orb(∞) P_t (Theorem 1; P_t acts on the energy variable only, so it commutes with the spin sum) and its purity. This gives S_L^orb(t), the linear entropy of the spin-summed energy (orbital) density matrix. Report it under that name. Check it against the closed form 2 p_{3s} p_{3p} C(t) (Lemma S(e)) and the bounds of Theorem 3 applied to D̂^orb. The full ion–photoelectron value is S_L(t) = 1/2 + ½ S_L^orb(t) (Lemma S(d)). This last step uses the singlet assumptions of Lemma S; it is not a separate measurement.
5. Report the trace with the error band 8η(1 + √(F(∞)/F(t))) (Theorem 7). Claim entanglement at time t only where S_L^orb(t) exceeds the impurity budget ε(t) of the orbital joint state (Corollary 6a with the witness note after Lemma S).

Expected result for T = 200 as (FWHM of I(s)), angle-resolved, unresolved electron spin (Lemma S(e)):
* Measured quantity: the linear entropy of the spin-summed energy (orbital) density matrix, S_L^orb(t) = 2 p_{3s} p_{3p} C(t). It rises from 0 to 2 p_{3s} p_{3p} · 0.9515 < 0.4758.
* Full ion–photoelectron linear entropy: D̂ has rank 2 (spin singlet) and S_L⁰ = 1/2. S_L(t) = 1/2 + p_{3s} p_{3p} C(t) rises from 1/2 to 1/2 + p_{3s} p_{3p} · 0.9515 < 0.7379.
* With spin-resolved detection, the ion–photoelectron linear entropy is 2 p_{3s} p_{3p} C(t), from 0 (Lemma S(f)).

Most of the rise happens within about ±σ = ±85 as of the pulse centre. The bounds 0.4758 and 0.7379 use p_{3s} p_{3p} ≤ 1/4 (verifier S6).

---

## 10. What is exact, what is approximate, open gaps

**Exact (mathematical theorems, given the stated assumptions):** Theorem 1, Lemma M, Theorem 2 (with 2(e) in the corrected form: temporal-phase independence at fixed I(s), not spectral-phase independence), Lemma S, Theorem 3, Proposition 4 (with certified numbers), Proposition 5, Theorem 6, Theorem 7, Proposition 7b.

**Physical approximations (the model, not proven to hold for real atoms):** A1 (first order, RWA, no depletion); A2 (no interchannel coupling after the pulse, no exchange, a fixed ion ⊗ electron bipartition during the pulse); A3 (flat dipoles); A4 (wide-band continuum); A5 (post-selection). Lemma S adds: spin-independent dipoles and no ion spin–orbit splitting (for Ar, 3p⁻¹ fine structure neglected). For Ar 3s⁻¹, strong configuration interaction (3s⁻¹ ↔ 3p⁻²nl satellites) and the Cooper minimum challenge A2 and A3. The level energies in §9 are NIST ASD ver. 5.12 values, checked against the live database on 2026-12-31 (§9.1). Their stated uncertainties (≤ 0.012 cm⁻¹ where given) do not affect any certified digit.

**Open gaps.**
1. **No experimental time trace.** The card's main request is not met. This is a Partial Result.
2. Channel-dependent Wigner delays and energy-dependent dipoles: only the crude bound of Theorem 7 is proven. A sharp, data-driven correction is open.
3. A rigorous treatment beyond A2. Postionization interchannel coupling makes the "transient bipartition" itself ambiguous during the pulse.
4. The joint-purity budget ε(t) for a real apparatus (jitter, finite resolution, KRAKEN retrieval error) is not derived here.
5. Smooth-pulse overshoot (§5) is a numerical observation only.
6. Spin. Without spin-resolved detection, the reconstructed curve is the linear entropy of the spin-summed energy (orbital) density matrix. The full ion–photoelectron value then rests on the singlet assumptions of Lemma S. The fine-structure correction for Ar 3p⁻¹ is only estimated, not bounded.
7. Novelty: I did not find Theorems 2(e), 3, Propositions 4, 5 or Theorem 7 in the sources I checked. These were the card's sources and the closely related literature known to me. The search was not exhaustive. The asymptotic Gaussian ion-coherence factor exp(−Δ²σ²/2) is known in substance from earlier attosecond decoherence work (for example Pabst et al., PRL 106, 053003 (2011)). Theorem 1 restates in exact form the construction of Berkane et al. (arXiv:2407.14139).
