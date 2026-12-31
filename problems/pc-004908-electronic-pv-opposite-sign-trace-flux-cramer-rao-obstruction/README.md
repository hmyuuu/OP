# PC-4908 (PC-004908) — Opposite-sign PV state shifts for electronic parity-violation spectroscopy

**Claim type: Partial Result.** This is not a Proposed Full Solution. No molecule is given that meets every requirement of the problem.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver (sole contributor).

**Problem page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-004908/ (read 2026-12-31).
**Posed in:** J. Ginges, A. Borschevsky, *Atomic Parity Violation: Standard Model Tests*, arXiv:2611.07997 (2026), §6.2.

## The problem in one paragraph

In a chiral molecule, the weak interaction shifts each level by E_PV. The mirror-image molecule has the opposite shift. For an electronic line g → e, the two enantiomers differ by Δν_PV = 2(E_e − E_g)/h. If E_g and E_e have opposite signs, the magnitudes add. The problem asks for a heavy-element chiral molecule and an addressable line with this property. It also asks for vibrational averaging, frequency, strength, linewidth, interconversion barrier and sensitivity.

## Results (proofs in `proof.md`)

1. **Theorem 1 — zero trace.** H_PV has zero trace on any spin-complete model space. This holds for Pauli- or ZORA-type Hamiltonians, where H_PV is purely spin-dependent (Brück, Sahu, Gaul, Berger, JCP 158, 194109, Eq. 16). So the first-order PV shifts of all states of such a model sum to zero, for any spin–orbit strength. If one state has a nonzero shift, a state of the opposite sign must exist. Corollary: E_PV(ground) = −Σ E_PV(other model states). This is a free internal check for state-interaction calculations.
2. **Proposition 2 — exact S0/T1 model.** The SO-active T1 component has a shift exactly opposite to the ground state, to all orders in SO: E_PV(g) = −2a·b/√(Δ²+4|a|²) = −E_PV(e). The other two T1 components have zero shift. For this line, hΔν_PV = −4E_PV(g), twice the ground-state enantiomer splitting.
3. **Theorem 3 — antisymmetric PV flux.** To leading order in SO, the summed shift of each spin-free multiplet is Σ_N F_MN, with F_MN = 2Re Tr(P_M H_PV P_N H_SO)/(E_M − E_N) = −F_NM. Corollary: if one partner dominates the flux, |F_GE| > max(|R_G|, |R_E|), then G and E have opposite signs, and |S_E − S_G| ≥ 2|F_GE| − |R_G| − |R_E|.
4. **Lemma 4 — vibrational averaging.** An explicit inequality tells if a vertical sign survives averaging. Exact harmonic moments: ⟨E⟩_v = c₀ + c₂(v+½) + c₄(6v²+6v+3)/4.
5. **Audit (Proposition 5).** Published relativistic EOM-CCSD values (Kuroda et al. PRA 105, 012820; Kuroda, Sunaga, Senami JPSJ 92, 124301) already contain vertical opposite-sign pairs. The authors did not note this. Computed here:

| pair (vertical) | Δν_PV = 2(E_e−E_g)/h | line ν | Δν/ν |
|---|---|---|---|
| CHFClBr GS→1a | 2.896 Hz | 4.960 eV | 2.42e−15 |
| CHFClI GS→1a | 12.62 Hz | 3.667 eV | 1.42e−14 |
| CHFBrI GS→1a / 2a | 12.49 / 17.75 Hz | 3.577 / 3.578 eV | 1.44e−14 / 2.05e−14 |
| H2Se2 (φ=90°) GS→ES1a | 290.6 Hz | not reported | — |
| H2Te2 (φ=90°) GS→ES1b | 3135 Hz | not reported | — |
| H2Te2 (φ=45°) GS→ES1b | 771.1 Hz | not reported | — |

6. **Obstruction (Proposition 6).** The CHFXY upper states are C–I n→σ*-type states. Such states are repulsive: in iodomethanes these bands "lead predominantly to cleavage of the C–I bond" (Kapnas et al. 2017). The measured CH2ICl band at 298 K (Rattigan et al. 1997) has FWHM ≥ 1.473 × 10^14 Hz. A self-contained Cramér–Rao bound then needs **N ≥ 2.455 × 10^25 detection events (≈ 41 mol), per enantiomer**, to resolve the CHFClI shift at 1σ. Δν/FWHM ≤ 8.6 × 10^−14. So the vertical opposite-sign pairs in the literature are **not addressable**. The real open problem is opposite signs on **bound, narrow** levels.

## What remains open (see `proof.md` §7)

- No candidate with a bound upper level and computed shifts. This is the core of a full solution.
- Theorems 1–3 are proved for spin-separable (Pauli/ZORA-type) Hamiltonians. The extension to 4c/X2C-mmf is open.
- No real-molecule vibrational averaging. No verified transition strengths or barriers.
- The CHFClI upper-state assignment is inferred by analogy with CH2ICl. No CHFClI spectrum was found.
- No prior statement of Theorem 1 was found in the sources checked. It is elementary, so one may exist.

## Files

| file | content |
|---|---|
| `README.md` | this summary |
| `proof.md` | full proofs, the audit, the obstruction, gaps, source log |
| `verify_all.py` | stdlib-only exact verifier (Fractions and Gaussian rationals; ln 2 enclosed in a proved interval). No network, single thread. |
| `verification_output.txt` | exact stdout of the command below |

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The script was run twice, and the two outputs are byte-identical (exit code 0 both times). Runtime is under 1 s.
- SHA-256 of `verification_output.txt`: `73c889ee48a4ff00254a5fec40e034d602a51062c039ca32c39bc5b9e73f683e`
- SHA-256 of `verify_all.py`: `d341cbdaad7268595a1ea95b88b5142ef61359206990647f30f08c01293c2f09`
The verifier checks, in exact arithmetic:
- consistency of the CODATA 2022 constants;
- Theorem 1 in a 15-determinant full-CI space and in a spin-complete space of complex orbitals;
- the S0/T1 spin structure, using S² eigen-checks;
- Proposition 2 in closed form;
- the flux antisymmetry and zero-sum over 6 clusters;
- the harmonic moments;
- every Δν_PV in the table;
- the SHA-256-pinned CH2ICl spectrum and the photon-number bound.

**Negative controls:** 11 mutations, all detected:
spin-scalar H_PV, T-odd SO, a dropped state, a wrong gap, a symmetric flux denominator, a wrong zero-point moment, a missing factor 2, a flipped published sign, a wrong E_h/h, a tampered spectrum, and a wrong ln 2 bound.

## Sources (all read online; details and hashes in `proof.md` §8)

- Ginges & Borschevsky, arXiv:2611.07997 (posing source).
- Kuroda, Oho, Senami, Sunaga, arXiv:2108.01228 = Phys. Rev. A 105, 012820 (2022).
- Kuroda, Sunaga, Senami, arXiv:2211.12010v2 = J. Phys. Soc. Jpn. 92, 124301 (2023).
- Brück, Sahu, Gaul, Berger, arXiv:2102.09897 = J. Chem. Phys. 158, 194109 (2023).
- Kapnas et al., Phys. Chem. Chem. Phys. 19, 31039 (2017), accepted version (White Rose eprint 124025).
- Rattigan, Shallcross, Cox, J. Chem. Soc. Faraday Trans. 93, 2839 (1997), via the MPI-Mainz UV/VIS Spectral Atlas data file.
- NIST CODATA 2022: E_h/h, E_h in eV, e, h, c, N_A.

GitHub issue search for PC-4908 / PC-04908 / PC-004908 in OpenRSI-Foundation/physics-commons found no issue for this problem. Nothing was posted online.
