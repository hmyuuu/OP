# PC-4013 (PC-004013): exact structure, background, and data-driven bounds for parity violation in neutral samarium

**Status: Partial Result.** This is not a Proposed Full Solution. This work does **not** compute the electronic PV amplitude factors with a new many-body (CI) calculation. That central numerical task stays open. The document proves exact structural theorems and derives data-driven bounds and error-propagation formulas. These results change how the published numbers must be used. Two of them correct claims in arXiv:2605.22318: the polarisation observables (§5) and the size of the hyperfine-induced background (§7). §6 adds exact structure and independent numbers to that paper's treatment of hyperfine × weak-charge leakage. It does not refute that treatment.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The script `verify_all.py` checks every exact identity and every quoted number. It uses only the standard library and runs with no network. It uses exact rational and complex-surd arithmetic, and outward-rounded rational intervals. Check labels (A1, B3, …) refer to its output in `verification_output.txt`.

**Revision 2 (reply to `pc-intake:revision-1`).** Three changes. (1) §3: the Cs comparison is now reduced amplitude against reduced amplitude. The factor is 2.6, not "more than 6". §3 now credits the Lucas et al. (1998) abstract for the upper limits on H_PNC matrix elements and for the conclusion about electroweak tests. (2) §6: the word "refutation" is withdrawn. arXiv:2605.22318 says the line is free of NSI-PV "to first order" (v3), and its κ already contains κ_hfs. §6 now lists what is new relative to that term. (3) §5: the statement "linear light gives no PV signal" is restricted to the two proved cases. A polarised ground state gives a first-order PV rotation with linear light (Theorem 5(iv)). New checks: C9, F8, F9, G3, H5. New negative controls: N10, N11.

---

## 0. Conventions and inputs

* Reduced matrix elements follow Edmonds: ⟨j m′|T^k_q|j m⟩ = (−1)^{j−m′} (j k j; −m′ q m) ⟨j‖T^k‖j⟩. Thus ⟨I‖I‖I⟩ = √(I(I+1)(2I+1)) (check B1).
* Phases are the standard time-reversal-invariant ones. Ordinary E1 (Stark) and M1 amplitudes are real. PV-induced E1 amplitudes are imaginary (iζ). Vector-polarisability terms carry a factor i. This is the convention behind R = Im(E1_PV/M1).
* H_NSD = (G_F/√2)(κ/I) α·I ρ(r) and H_NSI = (G_F/2√2) Q_W γ5 ρ(r), as in arXiv:2605.22318 and arXiv:2612.05092.
* arXiv:2605.22318 has three versions: v1 (21 May 2026), v2 (28 May 2026) and v3 (8 Sep 2026). The equation numbers cited here, Eqs. (2), (3), (4), (21), (27), (29) and (35), are the same in v2 and v3. v3 adds two things that §6 uses. First, the words "to first order" in the sentence on NSI-PV. Second, an estimate of the hyperfine mixing with the close levels ⁷F₁ and ⁵D₁, Eqs. (36)–(56) in Methods Sec. ".3". Unless marked "v3", quotes and numbers are from v2.
* Q_W(Z,N) = −2[Z(2C_1u + C_1d) + N(C_1u + 2C_1d)] with C_1u = −0.1887 and C_1d = 0.3419. This gives Q_W(¹⁴⁹Sm) = −81.745, Q_W(¹⁴⁷Sm) = −79.765, and −83.179 for natural Sm. These values are needed only to ~1 %.

| Input | Value | Source |
|---|---|---|
| 4f⁶6s² ⁷F_J, J = 0…6 | 0, 292.58, 811.92, 1489.55, 2273.09, 3125.46, 4020.66 cm⁻¹ | NIST ASD (Sm I) |
| 4f⁶6s² ⁵D₁, ⁵D₂, ⁵D₃ | 15914.55, 17864.29, 20195.76 cm⁻¹ | NIST ASD |
| 4f⁶6s² ⁵D₀ | 14564.90(2) cm⁻¹ | arXiv:2605.22318 |
| odd J = 1: ⁹G₁°, ⁹F₁°, ⁷G₁°, ⁵D₁°, ⁷D₁° | 13999.50, 14863.85, 15650.55, 16112.33, 16690.76 cm⁻¹ | NIST ASD |
| CI [9spdfg]: ⁵D₀ and the same five J = 1 states | 15848; 11789, 12751, 13485, 13961, 14386 cm⁻¹ | arXiv:2605.22318, Table 2 |
| R = Im(E1_PV/M1) at 662, 628, 611, 569, 558 nm | 2.1(1.8), −7(16), −6(8), −17(30), −6(12) ×10⁻⁸ | Lucas et al., PRA 58, 3457 (1998), abstract |
| \|M1\| of the 662-nm line | 0.47 μ_B | Lucas et al., as quoted in arXiv:2612.05092 |
| \|M1\| of ⁷F₀→⁵D₁ (628 nm), ⁷F₁→⁵D₀ (701 nm) | 0.13–0.160 μ_B; 0.27–0.325 μ_B | arXiv:2605.22318, Table 3 |
| A(⁷F₁), ¹⁴⁷Sm | −33.493 MHz | Childs & Goodman, PRA 6, 2011 (1972), via arXiv:1509.04422 |
| μ(¹⁴⁷Sm), μ(¹⁴⁹Sm), I | −0.8090(14), −0.6677(11) μ_N; I = 7/2 | IAEA nuclear-moments database |
| Q(¹⁴⁹Sm) | +0.075(8) b | IAEA nuclear-moments database (recommended) |
| E2′ estimate, Cs reference values | 8×10⁻¹⁰ (Q/b) e a₀; Cs NSD 5×10⁻¹³ κ e a₀, Cs M1 4×10⁻⁵ μ_B | arXiv:2605.22318, Eq. (27) and text |
| Cs 6s–7s E1_PV | 0.8977×10⁻¹¹ (−Q_W/N) e a₀. This is the m = ½ component ⟨7s ½\|d_z\|6s ½⟩. Per unit \|Q_W\|: 1.151×10⁻¹³ (component); √6 × 1.151×10⁻¹³ = 2.82×10⁻¹³ (reduced, Edmonds) | standard Cs value |
| close-level hfs × NSI estimate | \|C\| = 1.02×10⁻⁴\|μ\| (Eq. 46); ⟨⁷F₀\|d_PV,z\|⁵D₁⟩ = 9.30×10⁻¹³(−Q_W/N) i e a₀ (Eq. 52); "effective δκ_hfs ≈ 0.004"; κ ≈ 0.08; (−Q_W/N) = 0.93 | arXiv:2605.22318 **v3**, Methods Sec. ".3" |
| r_rms(¹⁴⁷Sm), r_rms(¹⁴⁹Sm) | 4.9892, 5.0134 fm | Angeli & Marinova, via arXiv:2605.22318 |
| f(⁷F₀→⁹G₁°), f(⁷F₀→⁹F₁°) | 12.5×10⁻⁴, 28.2×10⁻⁴ | Komarovskii 1970 / Blagoev 1977, via arXiv:1509.04422 |
| NSD reduced amplitude ⟨⁵D₀ I‖d_NSD‖⁷F₀ I⟩ | ≈ 3×10⁻¹³ iκ e a₀ ("within an order of magnitude"); spread 2.25×10⁻¹⁴ to 3×10⁻¹³ | arXiv:2605.22318, Eq. (2)/(24), Table 4 |

---

## 1. Assignment of the five optical-rotation lines (checks A1–A3)

**Proposition 1.** The five lines measured by Lucas et al. are the following M1 lines inside the 4f⁶6s² configuration:

| λ (nm) | transition | σ (cm⁻¹) | λ_air computed (nm) | next candidate |
|---|---|---|---|---|
| 662 | ⁷F₂ → ⁵D₁ | 15102.63 | 661.95 | 22.1 nm away |
| 628 | ⁷F₀ → ⁵D₁ | 15914.55 | 628.18 | 11.9 nm away |
| 611 | ⁷F₃ → ⁵D₂ | 16374.74 | 610.53 | 17.2 nm away |
| 569 | ⁷F₁ → ⁵D₂ | 17571.71 | 568.94 | 11.2 nm away |
| 558 | ⁷F₄ → ⁵D₃ | 17922.67 | 557.80 | 10.9 nm away |

*Proof.* The verifier lists all M1-allowed pairs ⁷F_J → ⁵D_J′ (|ΔJ| ≤ 1, not 0–0). It converts to air wavelengths with the Edlén (1966) formula. Each measured wavelength matches exactly one pair within 0.5 nm. The next pair is at least 10.9 nm away. ∎

All five lines have |ΔJ| = 1. The 662- and 628-nm lines share the upper level ⁵D₁. The 611- and 569-nm lines share ⁵D₂. The new 701-nm line ⁷F₁ → ⁵D₀ (14272.32 cm⁻¹) shares its upper level with the 0 → 0 line.

---

## 2. Spectator-core theorem: PV in 4f⁶6s² → 4f⁶6s² lines is a pure correlation effect (checks K1–K3)

Write the atom as a 4f⁶ "core" (plus closed shells) and a valence pair. The valence angular momentum is J_v.

**Assumptions.**
* (S1) The even states are |c⟩ ⊗ |6s² ¹S₀⟩. So J_v = 0.
* (S2) D (the E1 operator), H_NSI and the electronic part of H_NSD act only on the valence electrons. H_NSI is a valence scalar. D and the NSD electronic vector K are valence vectors.
* (S3) The odd-parity Hamiltonian H_odd is rotationally invariant and commutes with J_v².

**Theorem 2.**
(a) Under (S1)–(S3), every NSI E1_PV amplitude between 4f⁶6s² levels is exactly zero. This holds for all lines, including the five measured lines.
(b) Assume also that the core is a pure spectator: H_odd = H_c ⊗ 1 + 1 ⊗ H_v, with the same H_c that fixes the even core states. Then every NSI and every NSD amplitude between 4f⁶6s² levels with different core states is zero. This includes the ¹⁴⁹Sm ⁷F₀ → ⁵D₀ NSD amplitude.

*Proof.* (a) H_NSI is a valence scalar. It maps 6s² (J_v = 0) to odd states with J_v = 0. The resolvent G(E) = (E − H_odd)⁻¹ commutes with J_v², so it keeps J_v = 0. The final step needs ⟨6s²|d_q|J_v = 0⟩. This is zero by the Wigner–Eckart theorem, because (0 1 0) is not a triangle. In the other time order, D takes 6s² to J_v = 1. G keeps J_v = 1. H_NSI, a scalar, keeps J_v = 1, so it cannot return to 6s². Both terms vanish.
(b) With H_odd = H_c ⊗ 1 + 1 ⊗ H_v, we get G(E) = Σ_c |c⟩⟨c| ⊗ (E − E_c − H_v)⁻¹. All operators have the form 1 ⊗ (valence). So each amplitude contains the factor ⟨c_f|c_i⟩ = 0. ∎

**Exact check.** Section K builds a rotationally invariant model. It has four core states (J_c = 0, 0, 1, 1) and the valence states 6s², (6s6p)J_v=0 and (6s6p)J_v=1. The odd space has 32 states. The verifier inverts (E − H_odd) exactly in Gaussian-rational arithmetic.
* K1: with no core–valence coupling, every amplitude is 0.
* K2: with a J_v-conserving, core-changing coupling, all NSI amplitudes are 0, but the NSD 0 → 0 amplitude is not.
* K3: a J_v-breaking coupling switches on the NSI "F → D" amplitudes.
* Negative control N5 confirms that the check detects the change.

**Corollary 2.1 (anatomy of the amplitudes).** Every nonzero PV amplitude on the five lines and on the 0 → 0 line comes only from one of these:
* (i) J_v-breaking core–valence interactions in the odd states, for example 4f–6s and 4f–6p exchange (the ⁹G°, ⁹F°, ⁷G° terms are LS-coupled through the core spin);
* (ii) core–valence coupling that changes the 4f⁶ state, which is needed for ⁷F → ⁵D;
* (iii) operator parts that act on the core: 4f → 5d E1 combined with 4f⁶6s6p / 4f⁵5d6s² configuration mixing in the odd states, and core polarisation (RPA);
* (iv) J_v ≠ 0 admixtures (4f⁶6s5d, 4f⁶5d²) in the even states.

In alkali-like systems, the one-electron s–p₁/₂ mixing gives the leading amplitude. Here no such term exists. **The electronic factors k_ℓ and 𝒮 are therefore controlled entirely by correlation.** Their uncertainty is at least as large as the spread between correlation treatments. The published NSD values (Table 4 of arXiv:2605.22318) span 2.25×10⁻¹⁴ to 3×10⁻¹³ iκ e a₀, a factor 13. The theorem explains why the result is so sensitive to the correlation model. It is also consistent with the fact that all five measured R values are compatible with zero.

---

## 3. What the five measured R values constrain (checks G1–G3)

The conversion rule is

  Q_W = R_ℓ |M1_ℓ| / k_ℓ,  with k_ℓ ≡ E1_PV,ℓ / Q_W (the electronic factor, e a₀ per unit Q_W).

The error budget is (δQ_W/Q_W)² = (δR/R)² + (δM1/M1)² + (δk/k)². The measured R values are all consistent with zero. The best relative error is δR/R = 0.86 (662 nm). So the data cannot constrain Q_W. Instead, they constrain atomic theory. With the Standard-Model Q_W of natural Sm (−83.18), at 95 % CL (|R| + 1.96σ):

| line | \|R\|₉₅ | \|E1_PV\| bound (e a₀) | \|k\| bound (e a₀ per \|Q_W\|) | k needed for a 2σ Q_W signal | bound / threshold in units of reduced Cs |
|---|---|---|---|---|---|
| 662 nm ⁷F₂→⁵D₁ | 5.63×10⁻⁸ | 9.66×10⁻¹¹ | 1.17×10⁻¹² | > 7.42×10⁻¹³ | 4.1 / 2.6 |
| 628 nm ⁷F₀→⁵D₁ | 3.84×10⁻⁷ | 2.24×10⁻¹⁰ | 2.70×10⁻¹² | > 1.82×10⁻¹² | 9.6 / 6.5 |
| 611 nm ⁷F₃→⁵D₂ | 2.17×10⁻⁷ | (M1 not published) | — | — | — |
| 569 nm ⁷F₁→⁵D₂ | 7.58×10⁻⁷ | (M1 not published) | — | — | — |
| 558 nm ⁷F₄→⁵D₃ | 2.96×10⁻⁷ | (M1 not published) | — | — | — |

All E1_PV, M1 and k values in this table are reduced matrix elements (Edmonds). R is the same for reduced and single-component amplitudes, because E1 and M1 are both rank 1 between the same two levels.

**Proposition 3.** A 2σ detection of the Standard-Model Q_W from the 662-nm data alone would need |k_662| > 7.4×10⁻¹³ e a₀ (reduced). This is 2.6 times the reduced Cs 6s–7s factor (check G2).

*Like-for-like comparison.* The Cs value 0.8977×10⁻¹¹ (−Q_W/N) e a₀ is the m = ½ component ⟨7s ½|d_z|6s ½⟩. In the Edmonds convention of §0, ⟨½ ½|d_z|½ ½⟩ = (½ 1 ½; −½ 0 ½)⟨‖d‖⟩, and (½ 1 ½; −½ 0 ½)² = 1/6 exactly (check G3). So the reduced Cs factor per unit |Q_W| is √6 × 0.8977×10⁻¹¹/78 = 2.82×10⁻¹³ e a₀. The 662-nm threshold 7.42×10⁻¹³ is 2.63 times this value. The 95 % ceiling 1.17×10⁻¹² is 4.1 times it. For 628 nm the two factors are 6.5 and 9.6. Revision 1 compared the reduced k_662 with the Cs m = ½ component. That gave "more than 6 times", which was wrong by the factor √6. Negative control N10 repeats that mismatched comparison and fails the like-for-like check.

**Relation to Lucas et al. (1998).** The abstract of Lucas et al. already contains the main physics conclusion of this section. It says: "The values of R are not significantly greater than those already reported for the heavy elements bismuth, lead, and thallium, and we conclude that the samarium transitions do not offer the prospect of a critical test of electroweak theory." It also says: "Upper limits on the matrix elements of H_PNC between the upper levels of the transitions and their close-lying opposite-parity neighbors are derived from the results." So the conclusion that these five lines do not test the weak charge is theirs, not ours. We have read only the abstract, not the full paper. Relative to the abstract, our bounds add four things:
* They bound the full electronic factor k_ℓ = E1_PV,ℓ/Q_W. This is the sum over all intermediate states. The H_PNC limits of Lucas et al. are on single matrix elements to the close-lying neighbours, a mixing-model quantity. A CI calculation gives k_ℓ directly. So a future CI result can be compared with our ceilings without a model of which levels dominate.
* They are normalised per unit Q_W, with the Standard-Model Q_W of natural Sm. They give the k needed for a 2σ Q_W signal, and compare it like for like with Cs (2.6× at 662 nm).
* Theorem 2 explains the null result. Each F → D amplitude is a pure correlation effect.
* The 628-nm ceiling is used again in §6, as an empirical bound on one branch of the hyperfine × NSI leakage of the ¹⁴⁹Sm 0 → 0 line.

**Conclusion (conditional).** If a future calculation gives |k_662| < 7.4×10⁻¹³ e a₀ (and |k_628| < 1.8×10⁻¹² e a₀), the published measurements give no 2σ Q_W constraint. By Theorem 2, an F → D factor exists only through correlation. We therefore expect, but do not prove, that |k_662| is not 2.6 or more times the reduced Cs value. In that case the quantitative content of the five measurements is the ceiling |k| on the electronic factors, listed above. Any future CI result must satisfy these ceilings. The data then constrain the atomic theory; they do not test the weak charge.

---

## 4. The ¹⁴⁷,¹⁴⁹Sm ⁷F₀ → ⁵D₀ amplitude: single-operator theorem (checks B1–B5)

Let |i, M⟩ = |⁷F₀⟩ ⊗ |I M⟩ and |f, M⟩ = |⁵D₀⟩ ⊗ |I M⟩, with F = I = 7/2. Take zeroth order in the hyperfine interaction and in any external-field J-mixing.

**Theorem 4.**
(a) Any purely electronic transition operator of rank k ≥ 1 has zero matrix elements between the two states. This removes the NSI E1_PV, M1, E2, and the vector and tensor Stark amplitudes, to all orders in electron correlation.
(b) The Stark amplitude is exactly α₀ (E·ε) 𝟙.
(c) The NSD amplitude is exactly 𝒟 (ε·I) on the 8-dimensional nuclear space. One electronic constant 𝒟 fixes all ΔM = 0, ±1 components:
  𝒟 = ⟨⁵D₀ I‖d_NSD‖⁷F₀ I⟩ / √(I(I+1)(2I+1)) = (1/3) Σ_n[…],
  where Σ_n[…] is the bracket of Eq. (21) of arXiv:2605.22318.

*Proof.* (a) ⟨0‖T^k‖0⟩ ∝ (0 k 0; 0 q 0) = δ_k0 (check B5). (b) The Stark operator Σ_ab ε_a E_b Y_ab is a product of two rank-1 operators. Its parts have rank 0, 1, 2, and only rank 0 survives. (c) Write H_NSD = Σ_p (−1)^p K_p I_−p. The electronic operator Y_qp = d_q G K_p + K_p G d_q is a product of two rank-1 operators. Between J = 0 states only its rank-0 part survives: ⟨f|Y_qp|i⟩ ∝ δ_p,−q. So the amplitude for d_q is (constant) × I_q. The constant does not depend on q. Its relation to the reduced matrix element follows from ⟨I‖I‖I⟩ (B1). The prefactor of Eq. (21) is √(I(I+1)(2I+1)(2I+1)²) {1 0 1; I I I}² = (1/3)√(I(I+1)(2I+1)). For I = 7/2 this is √14, which agrees with Eq. (22) (check B3; negative control N7). ∎

**Numbers (B4).** With the published 3×10⁻¹³ κ e a₀, 𝒟 = 2.673×10⁻¹⁴ κ e a₀. The stretched component is |⟨I,I|d_z|I,I⟩| = I𝒟 = 9.354×10⁻¹⁴ κ e a₀. The published spread maps to 𝒟 ∈ [2.0×10⁻¹⁵, 2.7×10⁻¹⁴] κ e a₀. Define 𝒮 ≡ 𝒟/κ.

---

## 5. PV–Stark interference on a J = 0 → J = 0 line (checks C1–C9)

By Theorem 4, the leading amplitude operator is A = α₀(E·ε)𝟙 + iζ(ε·I), with α₀ and ζ real. Let s ≡ i ε × ε* be the photon-spin vector. It is zero for linear polarisation.

**Theorem 5.**
(i) A†A = α₀²|E·ε|² + α₀ζ (E × s)·I + O(ζ²). The same first-order term appears in AA† (C1).
(ii) The excitation rate is W = Tr(ρ_g A†A). Its PV-odd part is α₀ζ (E × s)·⟨I⟩_g. With **linear** light it is zero for **every** ground-state density matrix, including Zeeman-resolved (single-M) preparation (C2; negative control N2 shows the role of the factor i).
(iii) The excited-state density matrix is ρ_e = Aρ_gA†. If ρ_g ∝ 𝟙 (unpolarised atoms), its PV-odd part is α₀ζ (E × s)·I/(2I+1). This is a ⁵D₀ nuclear orientation along E × s. With linear light and unpolarised atoms it is zero. So, for unpolarised atoms, **no probe of any kind** can see a PV-odd signal (C3).
(iv) With linear light and a *polarised* ground state, the PV-odd part is iα₀ζ(E·ε)[ε·I, ρ_g] (C4). Then A ≈ α₀(E·ε) exp(iθ ε·I) with θ = ζ/(α₀ E·ε). This is a PV rotation, by angle θ about ε, of the nuclear polarisation transferred to ⁵D₀.

**Scope of the linear-light null result.** Theorem 5 proves "no leading-order PV signal with linear light" in exactly two cases:
* the excitation rate, for every ground-state density matrix (ii; check C2);
* every observable of ⁵D₀, for unpolarised atoms, ρ_g ∝ 𝟙 (iii; check C3).

The statement does **not** hold for a polarised ground state. By (iv), linear light on a polarised ⁷F₀ gives a first-order PV rotation, by angle θ about ε, of the nuclear polarisation transferred to ⁵D₀ (check C4). Check C9 gives an explicit case: ground-state orientation along x and linear ε = (3/5, 4/5, 0) give a nonzero first-order ⁵D₀ orientation along z, while the PV-odd rate stays zero. Negative control N11 applies the unrestricted claim to this case and fails, as it must.

*Proof.* Expand the products. The cross term is iα₀ζ[(E·ε*)(ε·I) − (E·ε)(ε*·I)]. Use a × (b × c) = b(a·c) − c(a·b). This gives iα₀ζ[E × (ε × ε*)]·I = α₀ζ (E × s)·I. The verifier checks each identity as an exact 8×8 matrix identity, for I = 7/2, with several complex polarisations, fields and density matrices. ∎

**Consequence for the scheme of arXiv:2605.22318.** That paper proposes the invariants (3), (ε·B)(ε·E×B), with "ε … linear polarization", and (4), (ε_p·ε_pr)(ε_p·E×ε_pr), as pump–probe. Theorem 5 shows that, at zeroth order in J-mixing, both coefficients are **exactly zero** for this line in the proved cases: the rate for any ground state, and every ⁵D₀ observable for unpolarised atoms. (With a polarised ground state, linear light gives the first-order rotation of Theorem 5(iv). That signal depends on the ground-state polarisation vector, not on the invariants (3) and (4).) In the proved cases, the two invariants appear only through J-mixing. Two mechanisms do this:
* Hyperfine mixing (⁷F₀ ↔ ⁷F₁ admixture η_hf ≈ (0.6–1.3)×10⁻⁴, §7, check F1) gives a nuclear vector polarisability iβ′(E×ε)·I. Then ρ_e gets β′ζ{(E×ε)·I, ε·I}. An alignment probe sees exactly the Eq. (4) invariant, with coefficient 112 ζβ′ for I = 7/2 (C7).
* Zeeman mixing (η_Z = 3.20×10⁻³ (B/T) for ⁷F₀ and 4.90×10⁻⁴ (B/T) for ⁵D₀, check F5) gives an electronic term iβ_B((E×ε)·B̂). The per-M rate then has the Eq. (3) invariant multiplied by M (C8). So it also needs M-selective detection.

So, with linear light and unpolarised atoms, the signal is suppressed by about η β_v/α₀ ≈ 10⁻⁴–10⁻³, where β_v is a neighbouring-line vector polarisability. For unpolarised atoms, the unsuppressed observable is α₀ζ (E × s)·I. It needs elliptical or circular light together with either (a) nuclear orientation of ⁷F₀, or (b) detection of the ⁵D₀ nuclear orientation along E × s. Option (b) works with unpolarised atoms. A circularly polarised or Zeeman-resolved probe of ⁵D₀ can detect this orientation. With an oriented ⁷F₀, a second unsuppressed route exists: linear light, and detection of the PV rotation of Theorem 5(iv).

**Hyperfine-induced M1′ (C5, C6).** Add m(k̂ × ε)·I with real m, as in §7. With linear light, ρ_e gets −ζm (k̂·I): an E-independent PV orientation along k̂. An alignment probe cannot see it. With circular light, the rate gets the circular dichroism −(2/3)ζm I(I+1)(2I+1)(k̂·s).

---

## 6. Hyperfine × weak-charge (NSI) leakage into the 0 → 0 amplitude (checks D1–D4, F2–F3, F8–F9)

**What arXiv:2605.22318 says.** v3 (main text) says that the transition "is free from NSI-PV contributions to first order". v2 says "is free from NSI-PV contributions". Both versions write κ = κ_A + κ_ax + κ_hfs, Eq. (29). There, κ_hfs "originates from the combined action of the spin-independent weak interaction and the hyperfine interaction" (Methods Sec. ".3", Eq. (35)). So the paper already counts a hyperfine × weak-charge term inside κ. It does not claim that this term is absent. Revision 1 called Theorem 6 a refutation of the paper. That word is withdrawn. Theorem 6 is consistent with the paper. The new content relative to κ_hfs is listed at the end of this section.

**Theorem 6.** Work to first order in H_NSI and in H_hfs = Σ_k T^(k)·M^(k).
(a) The electric-quadrupole (k = 2) and magnetic-octupole (k = 3) parts give zero NSI leakage.
(b) The magnetic-dipole part (k = 1) gives a leakage of exactly the form 𝒟_hf (ε·I). This is the same operator as the NSD signal. So no polarisation, M or Zeeman analysis can separate the two. The experiment measures κ_eff = κ_A + κ_ax + κ_hf^Sm, with κ_hf^Sm = 𝒟_hf/𝒮 ∝ Q_W μ_I/I × (electronic factor).

This includes every time ordering: mixing of the initial state (class A), mixing of the final state (class B), and hyperfine action between odd intermediate states (class C). The short-range Flambaum–Khriplovich term (Eq. 35 of arXiv:2605.22318) is part of the same structure.

*Proof.* The electronic operator in every ordering is a product of d (rank 1), h_W (rank 0) and T^(k) (rank k), joined by rotationally invariant resolvents. Between J = 0 states only its rank-0 part survives, which requires k = 1 (check D3). Then the argument of Theorem 4(c) gives a q-independent multiple of M^(1)_q ∝ I_q. ∎

**Branch formulas (exact; checks D1, D2, D4; negative control N4).** The verifier builds the product space |J = 1, m⟩ ⊗ |I M⟩ explicitly. It finds:
* class A (even J = 1 states a mixed into ⁷F₀):
  𝒟_hf^(A) = (1/3) Σ_a ⟨⁵D₀‖d^NSI‖a⟩⟨a‖T^(1)‖⁷F₀⟩ / (E_a − E(⁷F₀));
* class B (even J = 1 states b mixed into ⁵D₀):
  𝒟_hf^(B) = (1/3) Σ_b ⟨⁵D₀‖T^(1)‖b⟩⟨b‖d^NSI‖⁷F₀⟩ / (E_b − E(⁵D₀)).

The factor 1/3 is independent of I (checked for I = 3/2, 5/2, 7/2, 9/2). It is the same factor as in Eq. (21) of arXiv:2605.22318.

**Numbers.** Define the electronic factor of the 701-nm line, k₇₀₁ ≡ ⟨⁵D₀‖d^NSI‖⁷F₁⟩/Q_W. The ⁷F₁ term (292.58 cm⁻¹ above ⁷F₀) then gives (F2)

  |κ_hf^(A)| = c_A · |k₇₀₁/𝒮|,  c_A(¹⁴⁹Sm) ∈ [7.34, 15.68]×10⁻⁴,  c_A(¹⁴⁷Sm) ∈ [8.79, 18.29]×10⁻⁴.

For comparison, the Flambaum–Khriplovich term is κ_hf^FK = −4.69×10⁻³ (¹⁴⁹Sm) and −5.63×10⁻³ (¹⁴⁷Sm). The class-A leakage equals it when |k₇₀₁/𝒮| ≈ 3–6.4 (both isotopes). Both amplitudes go to the same upper state ⁵D₀, so an O(1–10) ratio is plausible. The class-A leakage is therefore not negligible. It is a known-structure correction of order 10⁻³–10⁻², against κ ≈ 0.1. (arXiv:2605.22318 v3 estimates δκ_hfs ≈ 0.004 for the ⁷F₁ and ⁵D₁ branches together.) The 701-nm line can calibrate it: k₇₀₁ can be measured (optical rotation or Stark interference on ⁷F₁ → ⁵D₀) or computed in the same CI run as 𝒮.

The ⁵D₁ term (1349.65 cm⁻¹ above ⁵D₀) involves the **measured** 628-nm line. With |R₆₂₈|₉₅ = 3.84×10⁻⁷ and |M1₆₂₈| ≤ 0.160 μ_B, |E1_PV(⁷F₀→⁵D₁)| ≤ 2.24×10⁻¹⁰ e a₀. Then |𝒟_hf^(B)| ≤ 1.07×10⁻¹⁵ e a₀, which gives |κ_hf^(B)| ≤ 0.040 with the central NSD value (F3). This is a direct use of a measured optical-rotation ratio as a constraint on the NSD extraction. The bound uses the assumption |spin-dipolar part| ≤ ½ for the ⁵D term (§10). Class C and the 4f⁶6s5d (J = 1) admixtures into ⁵D₀ are not evaluated here.

**What is new relative to κ_hfs of arXiv:2605.22318.**
* *The term in Eq. (35) is short-range.* It is the Flambaum–Khriplovich term. v3 says it "incorporates the contribution of high-energy single-particle electron excitations". v2 contains only this term. Our κ_hf^FK = −4.69×10⁻³ (¹⁴⁹Sm) reproduces its value −0.0047.
* *Long-range J = 1 branches.* The low-lying J = 1 levels ⁷F₁ (class A) and ⁵D₁ (class B) give a long-range leakage that Eq. (35) does not contain. Relative to v2, these branches are new. Relative to v3 they are not: v3 estimates both, Eqs. (36)–(55), and finds "effective δκ_hfs ≈ 0.004".
* *Exact structure (new relative to v2 and v3).* Theorem 6 proves that every time ordering gives exactly 𝒟_hf(ε·I), the operator of the NSD signal, for all ΔM components. So only a calculation or an auxiliary measurement, not a polarisation or Zeeman analysis, can remove the leakage. The k = 2 and k = 3 hyperfine parts give zero. The branch factor is exactly 1/3 for any I (D1–D4). v3 evaluates the z component and adds the result to κ; Theorem 6 shows that this is valid for every component.
* *Independent number for the ⁷F₁ branch (new).* Elliott–Stevens algebra with the measured A(⁷F₁) gives η_hf ∈ [6.17, 13.19]×10⁻⁵ (F1). The v3 value |C(¹⁴⁹Sm)| = 1.02×10⁻⁴|μ| = 6.8×10⁻⁵ is inside this bracket (F8). The bracket also shows why the mixing is not small: the orbital and spin-dipolar parts cancel in A(⁷F₁) but add off the diagonal (§7).
* *Empirical bound on the ⁵D₁ branch (new, but weak).* The measured R₆₂₈ gives |κ_hf^(B)| ≤ 0.040 with no calculated PV amplitude. The v3 calculated amplitude is about 150 times below our empirical ceiling (F9). So this bound is a model-independent consistency check. It does not improve the v3 estimate.
* *Isotope ratio (new).* The leakage does not cancel in ¹⁴⁷Sm/¹⁴⁹Sm (§8, H3). With the v3 values δκ_hfs ≈ 0.004 and κ ≈ 0.08, the residual in the ratio is ≈ 1.0×10⁻². This is more than 4 times the shift from doubling the anapole coupling (H5). So the long-range term must be calculated and subtracted before the ratio is used.
* *Still open in both works:* class C (hyperfine action between odd intermediate states) and 4f⁶6s5d (J = 1) admixtures into ⁵D₀.

---

## 7. Off-diagonal hyperfine element, admixtures, and the hyperfine-induced M1′ (checks E1–E5, F1–F7)

**Proposition 7 (Elliott–Stevens algebra, exact).** For a pure ⁷F term of f⁶ (L = S = 3), H_hfs = P[L + X − κ_cp S]·I. Here X is the Elliott–Stevens spin-dipolar vector with ξ = (2l+1−4S)/[S(2l−1)(2l+3)(2L−1)] = −1/135, and κ_cp is the core-polarisation parameter.
* ξ = −1/135 reproduces the electron-level spin-dipolar operator −√10 Σ_i (s_i C²_i)^(1) in the stretched Slater determinant (value 1/3; checks E1, E2; negative control N3).
* A_J = P[(1 − κ_cp)/2 + ξ(24 − 3J(J+1)/4)] for J = 1…6 (E3). Hence A(⁷F₁) = P(1/3 − κ_cp/2).
* ⟨⁷F₁‖L‖⁷F₀⟩ = −⟨⁷F₁‖S‖⁷F₀⟩, ⟨⁷F₁‖X‖⁷F₀⟩ = (1/6)⟨⁷F₁‖S‖⁷F₀⟩, and |⟨⁷F₁‖S‖⁷F₀⟩| = 2√3 (E4). Hence |⟨⁷F₁‖T‖⁷F₀⟩| = 2√3 |P|(5/6 + κ_cp).
* For ⁵D (L = S = 2): ⟨1‖L‖0⟩ = −⟨1‖S‖0⟩ and |⟨1‖S‖0⟩| = √6 (E5).

The verifier checks these in the explicit 49-state space |m_L⟩ ⊗ |m_S⟩, with exact surd arithmetic.

**Key point.** In the diagonal constant A(⁷F₁) the orbital part (1/2) and the spin-dipolar part (−1/6) cancel strongly. In the off-diagonal element they add (5/6). So "the hyperfine constants of 4f⁶6s² are small" does **not** imply small ⁷F₀–⁷F₁ mixing. The ratio |⟨⁷F₁‖T‖⁷F₀⟩|/|A₁| = 2√3(5/6+κ_cp)/(1/3−κ_cp/2) lies between 8.7 and 18.0 (from E3 and E4).

**Numbers for ¹⁴⁹Sm** (κ_cp ∈ [0, 1/4]; 1 % hyperfine anomaly allowed):
* A(⁷F₁) ∈ [−28.02, −27.27] MHz;
* |⟨⁷F₁‖T‖⁷F₀⟩| ∈ [236, 505] MHz;
* the F = I matrix element W ∈ [541, 1157] MHz;
* the admixture η_hf = W/ΔE ∈ [6.17, 13.19]×10⁻⁵ (F1).

The bracket κ_cp ∈ [0, 1/4] corresponds to ⟨r⁻³⟩_eff(4f) ∈ [4.54, 7.31] a₀⁻³.

**Hyperfine-induced M1′ (F4, F6, F7; negative control N9).** The same algebra as Theorem 6 gives the M1′ amplitude m(k̂ × ε)·I. The ⁷F₁ branch uses ⟨⁵D₀‖μ‖⁷F₁⟩ = 0.27–0.325 μ_B. Adding the ⁵D₁ branch:

  m(¹⁴⁹Sm) ∈ [1.66, 7.00]×10⁻⁶ μ_B per unit I, so reduced M1′ ∈ [6.8, 28.7]×10⁻⁸ e a₀.

arXiv:2605.22318 writes: "Of primary concern is the E2 amplitude that arises due to the hyperfine-interaction-induced mixing". It describes the hyperfine-induced M1 as suppressed, without a number. Its E2′ ≈ 8×10⁻¹⁰ (Q/b) e a₀ is ≈ 6×10⁻¹¹ e a₀ for ¹⁴⁹Sm. **The ⁷F₁-mediated M1′ is larger by a factor 1.0×10³ to 5.4×10³ (F6).** It is the dominant hyperfine-induced background amplitude. Now use the paper's own Cs numbers (NSD 5×10⁻¹³ κ e a₀, M1 4×10⁻⁵ μ_B). The NSD-to-hyperfine-background ratio of Sm is then 0.30–1.29 times that of Cs (F7). It is not "more than two orders of magnitude larger" (Sec. 2.5 and Conclusion of arXiv:2605.22318), nor "three orders of magnitude larger" (its Introduction in v1 and v2; v3 reads "more than two orders of magnitude larger"). The effective ratio R₀₀ = 𝒟/m is 1.0–4.5×10⁻⁷ for κ = 0.1 and the central NSD value.

---

## 8. The ¹⁴⁷Sm/¹⁴⁹Sm ratio: what cancels and what it measures (checks H1–H5)

r = 𝒟(147)/𝒟(149) = [κ_eff(147)/κ_eff(149)] × [𝒮(147)/𝒮(149)].

* **Nuclear size (H1).** 𝒮 ∝ R^β with β = −0.235 ± 0.05 (the Sm value of arXiv:2612.05092, R_rms convention; ±0.05 is our bracket). δR/R = −4.83×10⁻³. So 𝒮(147)/𝒮(149) − 1 ∈ [0.89, 1.38]×10⁻³. Isotope shifts of the energy denominators are ≲ 3×10⁻⁴ (shifts ≲ 0.1 cm⁻¹ against denominators ≥ 299 cm⁻¹; an estimate, not checked by the verifier).
* **Hyperfine leakage (H3).** κ_hf^Sm ∝ μ_I Q_W does not cancel. The residual is δr/r = (κ_hf^long/κ)(¹⁴⁹Sm) × [0.195, 0.205]. A 10 % long-range leakage gives a 2 % shift in r. With the v3 close-level estimate (δκ_hfs ≈ 0.004, κ ≈ 0.08), the shift is (0.97–1.03)×10⁻². This is more than 4 times the anapole-doubling shift of H2 (check H5).
* **Physics content (H2).** Use the single-particle κ model of arXiv:2605.22318 (Eqs. 30–35; valence f₇/₂ neutron, K = −4). Then r_κ = 0.9852–0.9856. Doubling the anapole coupling g_n changes r by only (1.6–2.3)×10⁻³. Both isotopes have the same valence orbital. So **the ratio is almost blind to the weak meson–nucleon coupling.** It cancels the atomic theory, but it also cancels most of the anapole physics. It tests isotope-dependent nuclear structure (N = 85 vs N = 87) and the μ-dependent hyperfine terms.
* **Absolute anapole (H4).** κ_A = κ_eff − κ_ax − κ_hf, and κ/κ_A ∈ [1.915, 1.917]. So δκ_A/κ_A = 1.92 δ𝒮/𝒮. A 50 % anapole determination needs 𝒮 to 26 % or better. The present 𝒮 is known to about a factor 10.

---

## 9. Level-separation benchmark (checks J1–J2)

| state | E_n − E(⁵D₀): exp | CI | E_n − E(⁷F₀): exp | CI | CI/exp |
|---|---|---|---|---|---|
| ⁹G₁° | −565.40 | −4059 | 13999.50 | 11789 | 0.842 |
| ⁹F₁° | +298.95 | −3097 | 14863.85 | 12751 | 0.858 |
| ⁷G₁° | +1085.65 | −2363 | 15650.55 | 13485 | 0.862 |
| ⁵D₁° | +1547.43 | −1887 | 16112.33 | 13961 | 0.867 |
| ⁷D₁° | +2125.86 | −1462 | 16690.76 | 14386 | 0.862 |

**Proposition 9.** The CI spectrum puts ⁵D₀ above all five J = 1 intermediates. Experiment puts it between ⁹G₁° and ⁹F₁°. So four of the five R₂-term denominators of Eq. (21) change sign. The dominant ⁹F₁° denominator is +298.95 cm⁻¹ in experiment and −3097 cm⁻¹ in CI. The R₁ denominators are 13–16 % too small. Once experimental energies are used, the denominators contribute < 10⁻⁴ relative uncertainty (J2). So the full NSD uncertainty sits in the matrix elements ⟨⁵D₀‖H_NSD‖n⟩ and ⟨n‖d‖⁵D₀⟩. These come from a CI wavefunction whose ⁵D₀ lies in the wrong spectral neighbourhood. The ⁹F₁° and ⁹G₁° terms have opposite-sign denominators (+299, −565 cm⁻¹), so they partly cancel. Experimental E1 inputs for the R₂ sum are |⟨⁹G₁°‖d‖⁷F₀⟩| = 0.1714 e a₀ and |⟨⁹F₁°‖d‖⁷F₀⟩| = 0.2499 e a₀, from the measured oscillator strengths.

---

## 10. Open gaps, assumptions, external dependencies (honest list)

1. **Not solved:** no new CI/CI+MBPT/CI+RPA computation of 𝒮 or of the five k_ℓ. Those numbers, with controlled uncertainty, are the card's central request. They remain open.
2. The values of R, and the two statements credited in §3, come from the abstract of Lucas et al. (1998). We checked the abstract on the APS page. We did not read the full paper, which may contain more results that overlap with §3. The line assignment is ours (Proposition 1). It is unique to within 0.5 nm.
3. The off-diagonal hyperfine element uses the pure-LS Elliott–Stevens operator and the bracket κ_cp ∈ [0, 1/4]. Intermediate coupling of ⁷F₀ and ⁷F₁ (94–95 % purity in NIST) is not included. A ±1 % hyperfine anomaly is assumed.
4. κ_hf^(A) is given as c_A × (k₇₀₁/𝒮). The ratio k₇₀₁/𝒮 is not computed. Class-C terms and the 4f⁶6s5d admixtures into ⁵D₀ are not evaluated.
5. The class-B bound assumes that the spin-dipolar part of the ⁵D off-diagonal element is at most ½ of the orbital part. It also uses the theoretical M1(628) of arXiv:2605.22318.
6. The M1′ estimate uses the theoretical M1(⁷F₁→⁵D₀) = 0.27–0.325 μ_B (arXiv:2605.22318). The Sm/Cs background comparison uses that paper's own Cs inputs.
7. §8 uses the single-particle κ model and the coupling constants of arXiv:2605.22318. Real open-shell nuclei can differ. The H2 conclusion holds only within that model.
8. Theorem 5 assumes the standard T-invariant phase convention. Theorems 4–6 are exact consequences of rotational invariance. Their only physics inputs are J = 0 for both levels and the multipole ranks of the operators.
9. Theorem 2 holds under assumptions (S1)–(S3). The real atom violates them; that is its content. The theorem says which interactions generate the amplitude.
10. Checks F8, F9 and H5 use the v3 numbers as printed (Eqs. (46), (52), δκ_hfs ≈ 0.004, κ ≈ 0.08). F9 takes Eq. (52) as one Cartesian component of a J = 0 → J = 1 amplitude, so reduced = √3 × component.
11. The Cs comparison in §3 uses the Edmonds reduced convention for both atoms. It ignores the uncertainty of the Cs value (below 1 %).

## 11. References

* Lucas, Warrington, Stacey, Thompson, "Search for parity nonconserving optical rotation in atomic samarium", *Phys. Rev. A* **58**, 3457 (1998) (abstract; https://journals.aps.org/pra/abstract/10.1103/PhysRevA.58.3457).
* Aramyan et al., arXiv:2605.22318, "Shielded inner-shell transitions in atomic samarium for tests of fundamental physics": v2 (28 May 2026) for all numbers unless marked; v3 (8 Sep 2026) for the words "to first order" and Methods Sec. ".3", Eqs. (36)–(56).
* Roberts, Dzuba, West, Flambaum, arXiv:2612.05092, "Theoretical Study of Samarium for Atomic Parity Violation and New Physics Searches".
* Zhou, Qu, Li, Wang, arXiv:1509.04422 (quoting Childs & Goodman, *Phys. Rev. A* **6**, 2011 (1972), and Komarovskii/Blagoev f-values).
* NIST Atomic Spectra Database, Sm I energy levels.
* IAEA Nuclear Moments database (¹⁴⁷Sm, ¹⁴⁹Sm).
* arXiv:2605.07826 (review; card source).
* Elliott & Stevens (1953); Abragam & Bleaney, *Electron Paramagnetic Resonance of Transition Ions* (Elliott–Stevens hyperfine operator).
* Edmonds, *Angular Momentum in Quantum Mechanics* (conventions).
