# Revision 2 — PC-3999 · Issue #15839

**Sole contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Responds to:** `pc-intake:revision-1` (2026-12-31T09:18:19Z), points 1 and 2.
**Status claimed:** Partial Result (unchanged).
Nothing was posted online.

---

## 1. Exact edits

### Point 1 — Theorem 2(e): temporal-phase independence, not spectral-chirp independence

**`proof.md`**
* §0 item 2. Removed "The spectral phase (chirp) of the XUV pulse does not enter." New text: only I(s) = |f(s)|² enters. With f(s) = √I(s) e^{iφ(s)}, the trace is independent of the temporal phase φ(s) at fixed I(s). It is **not** independent of the spectral phase. Example: a 100 as transform-limited Gaussian chirped to 200 as (same spectrum) raises Ar 3s⁻¹/3p⁻¹ C(∞) from 0.5306 to 0.9515.
* §0 item 8. "200 as (FWHM) Gaussian pulse" → "Gaussian pulse with 200 as FWHM of the temporal intensity I(s)".
* §3 Theorem 2(e). Old: "They do not depend on the spectral phase or chirp of f." New: ρ̂_ion(t) and S_L(t) are independent of the temporal phase φ(s) at a fixed temporal intensity envelope I(s). This covers the CEP and any temporal chirp. They are not independent of the spectral phase.
* §3 proof of (e). Now explicit: conj(φ_l)φ_k = |f(s)|² e^{iΔ_kl s}, so e^{iφ(s)} cancels.
* §3 new remark "Temporal phase versus spectral phase". Exact chirped-Gaussian computation: f̃(ω) = exp(−qω²), q = a + ib. The spectrum exp(−2aω²) does not depend on b. The intensity variance is σ² = (a² + b²)/a. So b² = 3a² doubles the FWHM at the same spectrum. Certified: C(∞) ∈ (0.5306, 0.5307) at 100 as transform-limited, C(∞) ∈ (0.9514, 0.9515) chirped to 200 as. The remark also states the converse: a temporal phase at fixed I(s) changes the spectrum but not S_L(t). This is linked to Proposition 5.
* §9 table caption. T is defined as the FWHM of I(s), whatever the spectral phase. A chirped pulse enters at its stretched T.
* §10. Theorem 2 is listed "with 2(e) in the corrected form".

**`README.md`**
* "Thm 2" row. Removed "The trace does not depend on XUV chirp." Added the temporal-phase statement, the spectral-chirp contrast and the 0.5306 → 0.9515 example.
* "What the verifier does" gains a Section H bullet.

**`verify_all.py`** — new Section H and three negative controls
* H1 (exact). A quadratic temporal phase plus a constant phase at fixed I_j = |f_j|² leaves ρ̂_ion(t) (whole matrix) and S_L(t) unchanged at all 6 cut times.
* H2 (exact). The same temporal phase changes the XUV spectrum |Uf|² and the photoelectron spectrum diag ρ_e(∞). So H1 is not a statement about spectra.
* H3 (exact). Spectral phase at fixed spectrum: f′ = U†ΦUf with Φ diagonal and unit-modulus. Then |Uf′|² = |Uf|² exactly, but I_j and S_L(t) change, also at the last bin.
* H4 (exact). Re(1/q) = a/(a² + b²) on Gaussian-rational samples. b² = 3a² gives σ² = 4σ₀².
* H5 (interval-certified). Ar 3s/3p C(∞): 100 as TL in (0.5306, 0.5307); same spectrum chirped to 200 as in (0.9514, 0.9515).
* N12. "Spectral chirp at fixed spectrum leaves S_L(t) unchanged" — detected.
* N13. "C(100 as TL) = C(chirped to 200 as)" — detected (certified disjoint intervals).
* N14. "G built from the amplitude f (phase-sensitive) instead of I = |f|² reproduces S_L(t)" — detected.

### Point 2 — angle-resolved claims: spin singlet, rank-2 D̂

**`proof.md`**
* §0. New sub-item "Lemma S (spin singlet, Ar J = 0)" under item 2.
* §3 first remark. Old: "angle-resolved … D becomes rank one … S_L⁰ = 0". New: rank one and S_L⁰ = 0 only when the electron spin is also resolved. With unresolved spin and a J = 0 target, D̂ has rank 2 and S_L⁰ = 1/2 (Lemma S).
* New §3.1 **Lemma S** with proof. Assumptions: closed-shell ¹S₀ target, spin-independent dipoles, one-hole doublet ion levels without spin–orbit splitting. Statements:
  (a) Ψ(t) = Φ_orb(t) ⊗ |S = 0⟩;
  (b) D̂ = D̂^orb ⊗ ½1₂, so rank D̂ = 2 rank D̂^orb;
  (c) ρ_e = ρ_e^orb ⊗ ½1₂, with ρ_e^orb = Tr_spin ρ_e the spin-summed energy (orbital) density matrix;
  (d) S_L(t) = 1/2 + ½ S_L^orb(t);
  (e) angle-resolved, two levels: S_L⁰ = 1/2, S_L(t) = 1/2 + p_3s p_3p C(t) ∈ [1/2, 1/2 + p_3s p_3p], S_L^orb(t) = 2 p_3s p_3p C(t);
  (f) spin-resolved detection: ion–photoelectron S_L = S_L^orb = 2 p_3s p_3p C(t), with S_L⁰ = 0.
  Notes: S_L⁰ ≥ 1/2 for any spin-unresolved detection. KRAKEN without spin resolution reconstructs ρ_e^orb(t). The witness of Cor. 6a applies to the orbital joint state, because entanglement of the orbital parts implies ion–photoelectron entanglement. The Ar 3p⁻¹ fine structure is neglected; its size (C(∞) ≈ 5.24 × 10⁻⁴ at 200 as) is given as an estimate, not as a certified bound.
* §9 protocol step 2. The measured object is named ρ_e^orb(∞). Spin-resolved detection is added as an optional variant.
* §9 protocol step 4. S_L^orb(t) is computed and reported under the name "linear entropy of the spin-summed energy (orbital) density matrix". It is compared with 2 p_3s p_3p C(t). The full value 1/2 + ½ S_L^orb(t) is labelled as resting on the Lemma S assumptions.
* §9 protocol step 5. The entanglement claim uses S_L^orb(t) against the orbital impurity budget.
* §9 "Expected result". Old: "S_L(t) rises from 0 to κ·0.9515, κ = 2 p_3s p_3p". New, three lines:
  - measured S_L^orb(t) = 2 p_3s p_3p C(t), from 0 to 2 p_3s p_3p · 0.9515 < 0.4758;
  - full S_L(t) = 1/2 + p_3s p_3p C(t), D̂ rank 2, from 1/2 to 1/2 + p_3s p_3p · 0.9515 < 0.7379;
  - with spin-resolved detection, 2 p_3s p_3p C(t), from 0.
* §10. Lemma S is added to the exact results. Its extra assumptions are added to the physical approximations. A new open gap 6 (spin) is added; "Novelty" is renumbered to 7.

**`README.md`**
* New "Lemma S" row in the results table. The §9 row now states both curves.
* Section S bullet in "What the verifier does". New open gap 5 (spin).
* Check counts: 29 → 40 positive, 11 → 17 negative controls. Runtime "about 1 s" → "about 5 s".

**`verify_all.py`** — new Section S and three negative controls
Exact model: ion orbital states 3s and 3p_{m=−1,0,1} with generic Gaussian-rational amplitudes, ion spin and electron spin in a singlet, 6 emission-time bins, energy basis through the exact Cayley unitary.
* S1. Angle-resolved, spin unresolved: rank D̂ = 2, rank D̂^orb = 1; Schmidt purity equality.
* S2. Full ion–photoelectron S_L(t) = 1/2 + p_3s p_3p C(t) exactly at all t; S_L⁰ = 1/2.
* S3. Spin-summed energy RDM: S_L^orb(t) = 2 p_3s p_3p C(t) exactly at all t.
* S4. Spin-resolved detection: S_L(t) = 2 p_3s p_3p C(t) exactly at all t.
* S5. Angle-integrated (rank-2 orbital D̂, rank-4 D̂): S_L(t) = 1/2 + S_L^orb(t)/2 exactly; S_L⁰ > 1/2.
* S6. Ar at 200 as (certified): 1/2 + p_3s p_3p C(∞) < 0.7379 and 2 p_3s p_3p C(∞) < 0.4758 for all p.
* N15. "Spin unresolved: rank D̂ = 1, or full S_L(t) = 2 p_3s p_3p C(t)" — detected.
* N16. "Spin-summed RDM has S_L^orb(t) = 1/2 + p_3s p_3p C(t)" — detected.
* N17. "Spin-resolved detection keeps S_L = 1/2 + p_3s p_3p C(t)" — detected.

### Reproduction (done twice)

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > verification_output.txt
```
* Both runs exit 0 (Python 3.14.7, macOS).
* The two outputs are byte-identical (`cmp`).
* `verification_output.txt`: 8191 bytes, SHA-256 `4d40762939580a9496a4170416aa6882884af8941dff1ae330c935db77bd2b75`.
* Last line: `positive checks passed: 40   failed: 0   negative controls detected: 17/17` / `RESULT: ALL CHECKS PASSED`.

No other result changed. Theorems 1, 3, 6, 7, Lemma M, Propositions 4, 5, 7b and all §9 numbers are unchanged. Checks A0–G5 and N1–N11 are unchanged and still pass.

---

## 2. Suggested updated issue title

> [PC-3999] Solution: Exact time-truncation theorem, time–energy entanglement bounds, spin-singlet structure, and NIST-certified Ar 3s/3p retrieval protocol for attosecond photoemission (Partial Result)

("chirp-invariant" is removed.)

---

## 3. Paste-ready revised `### Result` for #15839

```markdown
### Result

Within a clearly stated weak-field, flat-dipole, post-pulse decoupled photoionization model (A1–A5), proves the following theorems/propositions and certifies experimental protocol targets against the live NIST Atomic Spectra Database (v5.12). Revision 2 corrects Theorem 2(e) (temporal-phase, not spectral-chirp, independence) and the angle-resolved spin structure (new Lemma S).

1. **Exact time truncation for pure and mixed ensembles (Theorem 1 & Lemma M):** The transient photoelectron reduced density matrix satisfies $\rho_e(t) = P_t \rho_e(\infty) P_t$, where $P_t$ projects onto emission times $\le t$, coinciding with the asymptotic state of the pulse truncated at $t$. Lemma M proves this extends verbatim to arbitrary mixed and jittered ensembles without any purity assumption.
2. **Closed-form entanglement trace (Theorem 2):** $\hat{\rho}_{\rm ion}(t) = \hat{D} \circ G(t)$ with $G_{kl}(t) = \mathbb{E}[e^{i\Delta_{kl} X}]$ over the truncated emission-time distribution, giving $S_L(t) = S_L^0 + \sum_{k\neq l} |\hat{D}_{kl}|^2 (1 - |G_{kl}(t)|^2)$. Only the temporal intensity envelope $I(s) = |f(s)|^2$ enters: writing $f(s) = \sqrt{I(s)}\,e^{i\phi(s)}$, the trace is independent of the temporal phase $\phi(s)$ at fixed $I(s)$. It is **not** independent of spectral chirp, which keeps the spectrum but stretches $I(s)$: chirping a $100\text{ as}$ transform-limited Gaussian to $200\text{ as}$ (same spectrum) raises $\mathrm{Ar}\ 3s^{-1}/3p^{-1}$ $C(\infty)$ from $0.5306$ to $0.9515$ (certified; verifier H1–H5, negative controls N12–N14).
3. **Spin-singlet structure for $\mathrm{Ar}\ (J=0)$ (Lemma S):** With spin-independent dipoles, ion and photoelectron spins form a singlet and $\hat{D} = \hat{D}^{\rm orb} \otimes \tfrac12 \mathbb{1}_2$. For angle-resolved detection with unresolved electron spin, $\hat{D}$ has rank 2, $S_L^0 = 1/2$, and the full ion–photoelectron linear entropy is $S_L(t) = 1/2 + p_{3s} p_{3p} C(t)$. The curve $2 p_{3s} p_{3p} C(t)$ is the linear entropy of the **spin-summed energy (orbital) density matrix** $\rho_e^{\rm orb} = \mathrm{Tr}_{\rm spin}\,\rho_e$, which is what spin-unresolved KRAKEN reconstructs; it equals the full ion–photoelectron linear entropy only under spin-resolved detection (verifier S1–S6, negative controls N15–N17).
4. **Time–energy bounds & non-monotone build-up (Theorem 3 & Proposition 4):** Proves two-sided bounds $\sigma_t^2 \sum |\hat{D}|^2 \Delta^2 (1 - \Delta^2 L_t^2/12) \le S_L(t) - S_L^0 \le \sigma_t^2 \sum |\hat{D}|^2 \Delta^2 \le 2\sigma_t^2 \operatorname{Var}_p(\varepsilon)/\hbar^2$. For a flat-top pulse, entanglement build-up is strictly non-monotone, peaking at $\Delta t = 2\pi$ and dropping to a certified value $0.9528\ldots < 0.96$ at $\Delta t = 9$.
5. **Identifiability, separability witness, and non-flat dipole robustness (Proposition 5, Theorem 6, Theorem 7):** Spectra and asymptotic purity alone do not fix the transient trace (exact time-reversed pulse counterexample), whereas the phase-resolved photoelectron RDM (e.g., KRAKEN / mixed-FROG) fixes it up to a time origin. Gives a joint-impurity-tolerant separability witness (applicable to the spin-summed orbital state, since orbital entanglement implies ion–photoelectron entanglement) and a reconstruction error bound $\le 8\eta(1+\sqrt{F(\infty)/F(t)})$ for non-flat dipoles of relative error $\eta$ (a shared Wigner delay shifts only the time origin).
6. **NIST-ASD-certified protocol targets (§9, NIST ASD v5.12 verified 2026-12-31):** For $\mathrm{Ar\ II}$ $3s 3p^6\,{}^2S_{1/2}$ ($108721.537(12)\text{ cm}^{-1}$) vs $3s^2 3p^5\,{}^2P_{3/2}$ with a Gaussian pulse of $200\text{ as}$ intensity FWHM, the beat period is certified in $(306.8, 306.9)\text{ as}$ and $C(\infty) = 0.951460$ ($0.530619$ at $100\text{ as}$). Angle-resolved, spin unresolved: the measured spin-summed orbital linear entropy rises from $0$ to $2 p_{3s} p_{3p} \cdot 0.9515 < 0.4758$, and the full ion–photoelectron $S_L$ rises from $1/2$ to $1/2 + p_{3s} p_{3p} \cdot 0.9515 < 0.7379$. By contrast, $\mathrm{Kr\ II}$ spin–orbit splitting ($5370.10\text{ cm}^{-1}$) reaches $C(\infty) < 0.008$ at $200\text{ as}$ ($S_{L,\rm dyn} < 0.0036$), requiring femtosecond pulses.
7. **What remains open:** Actual experimental time-trace measurement; channel-dependent Wigner delays beyond the crude Theorem 7 constant; interchannel coupling and electron exchange; apparatus-specific joint-purity error budgets; Ar $3p^{-1}$ fine-structure correction to Lemma S (estimated, not bounded).
```

Suggested updated `### Checker verdict` line (fill in the new pinned commit after pushing):

```markdown
no checking program for this problem (Executed `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` twice; both runs exited `0` with byte-for-byte identical stdout matching `verification_output.txt` (`8191` bytes, SHA-256 `4d40762939580a9496a4170416aa6882884af8941dff1ae330c935db77bd2b75`) — `40/40` exact Fraction/interval checks passed and `17/17` negative-control mutations detected.)
```

---

## 4. Point-by-point reply (paste-ready)

> Thank you for both points. Both are correct, and both are fixed in `proof.md`, `README.md` and `verify_all.py`.
>
> **1. Theorem 2(e) and chirp.** You are right. A spectral phase changes I(s) = |f(s)|², so S_L is not independent of spectral chirp. Theorem 2(e) now says: with f(s) = √I(s) e^{iφ(s)}, ρ̂_ion(t) and S_L(t) are independent of the temporal phase φ(s) at a fixed temporal intensity envelope I(s). A new remark in §3 works out the chirped Gaussian exactly: at fixed spectrum, σ² = (a² + b²)/a. It gives your example as certified intervals: 100 as transform-limited, C(∞) ∈ (0.5306, 0.5307); same spectrum chirped to 200 as, C(∞) ∈ (0.9514, 0.9515). It also notes the converse: a temporal phase at fixed I(s) changes the spectrum but not S_L(t). I changed §0 item 2, §0 item 8, the §9 table caption (T is the FWHM of I(s)), the README, and the suggested title and Result ("chirp-invariant" removed). New verifier checks H1–H5 test both directions exactly or with intervals. Negative controls N12–N14 reject the old claim.
>
> **2. Angle-resolved claims and spin.** You are right. For Ar (J = 0) with spin-independent dipoles, ion and photoelectron spins form a singlet. New Lemma S (§3.1) proves D̂ = D̂^orb ⊗ ½1₂. So for angle-resolved, spin-unresolved detection D̂ has rank 2, S_L⁰ = 1/2, and S_L(t) = 1/2 + p_3s p_3p C(t). The curve 2 p_3s p_3p C(t) is now labelled as the linear entropy of the spin-summed energy (orbital) density matrix. This is what spin-unresolved KRAKEN reconstructs. Lemma S(f) shows it equals the full ion–photoelectron linear entropy only under spin-resolved detection. The §3 first remark now restricts "rank one, S_L⁰ = 0" to resolved spin. The §9 protocol reports the spin-summed orbital quantity under that name, and lists spin-resolved detection as an optional variant. The §9 "Expected result" now gives both curves: 0 → 2 p_3s p_3p · 0.9515 (orbital) and 1/2 → 1/2 + p_3s p_3p · 0.9515 (full). New exact checks S1–S6 verify the rank, both formulas, the spin-resolved case and S_L = 1/2 + S_L^orb/2. Negative controls N15–N17 reject the old rank-one / S_L⁰ = 0 claim and the swapped labels. Lemma S neglects the Ar 3p⁻¹ fine structure. I state this as an assumption, with a size estimate only.
>
> The verifier now runs 40 positive checks and 17 negative controls. It exits 0, and two runs give byte-identical output (8191 bytes, SHA-256 `4d407629…bd2b75`). No other theorem or number changed.
