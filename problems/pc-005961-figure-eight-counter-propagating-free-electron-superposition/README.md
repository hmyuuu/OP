# PC-5961 (PC-005961) — Partial Result

**Card:** Experimental preparation of high-energy free electrons in a coherent superposition of counter-propagating wave packets. Posed in arXiv:2507.09243.

**Type of submission:** **Partial Result.** This is not a Full Solution: the card asks for an experiment, and no experiment was done.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is new

1. **A figure-eight layout that needs no electrostatic mirror.** A splitter S sends arm U to a dipole at T and arm D to a dipole at B. The two dipoles have opposite polarity. They send U down and D up the same segment between T and B. Both arms then go to a recombiner R on the far side. Each dipole is a non-reciprocal separator: one magnet turns U in *and* turns D out. At 100 keV a 2 mm bend radius needs 0.559 T. An electrostatic bend at that radius would need about 92 MV/m.
2. **Theorem 1 (exact, full quantum, all orders).** The rotation C₂ₓ about the S–R axis is a symmetry of the layout. It forces:
   - an exactly 50:50 split;
   - simultaneous arrival at the crossing;
   - exactly opposite longitudinal momenta ⟨p_z⟩_D = −⟨p_z⟩_U at equal kinetic energy;
   - a central fringe pinned on the axis.

   This holds for any perturbation that keeps the symmetry, for example common-mode coil-current noise or gun high-voltage drift. It also holds for open systems: populations stay symmetric while coherence decays.
3. **Theorem 2 (exact certificate).** For any detection effect, the fringe peak-to-peak amplitude is at most 2|ρ₊₋|, where ρ₊₋ is evaluated *at the crossing time*. Noise after the crossing that never moves amplitude between arms can only lower the fringe. So a measured fringe certifies the off-diagonal element the card asks for. The bound is tight.
4. **Theorem 3 (first-order eikonal).** The second symmetry ΠₓT, together with C₂ₓ, makes the loop's oriented area zero and its time-weighted centroid balanced. As a result, the phase has **zero first-order response to any uniform static E, B, gravity, or rotation**. The first magnetic residual is the gradient ∂B_y/∂x. The tolerance for 0.1 rad is 0.34 nT/m. A Sagnac-type layout would instead need uniform-field stability below 0.69 pT.
5. **Mirror no-go (Prop. 7).** A one-sided mirror 1 mm from the crossing gives a visibility factor exp(−2.77×10⁶) for 0.3 eV FWHM. The path-length tolerance for V ≥ 0.9 is 0.39 µm.
6. **Theorem 4 (Coulomb model) and a negative finding.** For counter-propagating electrons, the cross-arm pair phase is K·asinh(γX/d) with K = α(1+β²)/β. Its variation with the meeting point is at most K·ln(1/(1−η)). This bound does not depend on L, d, or γ; at 100 keV, K ln 2 = 0.0120 rad. The model reproduces the 0.51 rad example in arXiv:2507.09243. **But:** the same-arm co-moving pair phase α(L−s)/(βγ²s) is still ∝ 1/s. The Kitagawa–Ueda twisting strength changes from −0.049 to −0.113 rad between s = 0.1 m and 0.5 m. Counter-propagation alone therefore does *not* remove Coulomb separation noise in free space (proof.md, Remark 4.3).

## Files

| file | content |
|---|---|
| `proof.md` | design, theorems with proofs, coherence budget, protocol, open gaps, references |
| `verify_all.py` | standalone verifier. Python stdlib only, no network, single thread. Exact `Fraction` arithmetic plus outward-rounded dyadic intervals (2⁻²⁰⁰) for sqrt, ln, asinh, π. 44 main checks and 11 negative-control mutations, all of which must be detected |
| `verification_output.txt` | exact stdout of the command below |

Run:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

It exits with code 0 and prints `SUMMARY: 44/44 main checks passed; 11/11 negative-control mutations detected.` Its output is byte-identical to `verification_output.txt`. It runs in under 1 s.

## What the verifier proves and what it does not

- **Exact (Fraction):** the polygon geometry and its symmetry maps; equal arm lengths; crossing at the centre at the same time with opposite directions; zero oriented loop area; centroid balance; first moments; magnet polarity routing; spin-bend pairing; the fringe formula; the |M_DU| ≤ ½ bound; the contraction lemma on 120 Kraus instances; the Lorentz-invariance identities.
- **Interval-enclosed:** all kinematics and budget numbers, given that the measured CODATA 2022 constants lie in their ±3σ bands.
- **Not proven by the verifier:** the general theorems. They are proved in `proof.md`; the verifier checks finite instances. Also not covered: electron-optical ray tracing, fringe fields, Johnson-noise decoherence, splitter inelastic losses, and any experiment.

## Constants (read from NIST CODATA 2022 on 2026-12-31)

- Exact: c, h, e.
- Measured: m_e = 9.1093837139(28)×10⁻³¹ kg; m_ec² = 0.51099895069(16) MeV; α = 7.2973525643(11)×10⁻³; ε₀ = 8.8541878188(14)×10⁻¹² F/m; a(Si) = 5.431020511(89)×10⁻¹⁰ m.
- The verifier cross-checks m_e (kg) against m_ec² (eV) and ε₀ against e²/(2αhc).
- Energy spreads (0.3 and 0.7 eV FWHM), the beam current (1 pA), and the geometry (X = 6 mm, H = 8 mm) are **illustrative design inputs**, not constants.

## Remaining open gaps

1. The experimental demonstration itself.
2. A full electron-optical design with aberrations and fringe fields.
3. Tolerances for asymmetric magnet drift and misalignment.
4. Johnson-noise decoherence near pole pieces.
5. Splitter inelastic background.
6. Theorems 3 and 4 are first-order eikonal results.
7. Suppressing same-arm Coulomb phases, which is needed before the geometry helps spin squeezing.

See proof.md §11.

## Competing work

The live card lists no submissions. A GitHub search of `OpenRSI-Foundation/physics-commons` for `PC-5961`, `PC-05961`, and `PC-005961` found no related issue or PR on 2026-12-31. Nothing was posted online.
