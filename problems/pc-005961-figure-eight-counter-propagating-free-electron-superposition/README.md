# PC-5961 (PC-005961) — Partial Result

**Card:** Experimental preparation of high-energy free electrons in a coherent superposition of counter-propagating wave packets. Posed in arXiv:2507.09243.

**Type of submission:** **Partial Result.** This is not a Full Solution: the card asks for an experiment, and no experiment was done.

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What changed in this revision

- **The layout now closes.** The first version used a polygon that did not fit the 19 mrad splitter or the 2 mm bend radius. It is replaced by a central orbit with drifts, circular bends, and a true 16 mm straight segment. Section 5 and Section 9 of `proof.md` are recomputed. Some tolerances became much stricter.
- **The Coulomb analysis is now for this device.** Same-arm and cross-arm pairs use the same line, the same transverse offset, and the same end points. The 1 m / 1 mm parallel-line numbers are withdrawn. One literature benchmark (0.51 rad) is kept and labelled as such.

## What the submission contains

1. **A figure-eight layout that needs no electrostatic mirror.** A Si(220) crystal S splits the beam by ±19.278 mrad. After a 50 mm drift the arms are 1.93 mm apart. Dipoles with 10 mm radius (0.112 T) turn them to 36.87°. Two main dipoles T and B with 2 mm radius (0.559 T) and opposite polarity send U down and D up the same 16 mm straight segment. The left half is the mirror image and ends on a second crystal R. The solved leg is 11.063 mm, S and R are at x = ±67.849 mm, and each arm is 159.468 mm long. Four quadrupoles (f = 3.13 mm) on the orbit remove the first-order energy dispersion at R.
2. **Theorem 1 (exact, full quantum, all orders).** The rotation C₂ₓ about the S–R axis is a symmetry of the layout. It forces:
   - an exactly 50:50 split;
   - simultaneous arrival at the crossing;
   - exactly opposite longitudinal momenta ⟨p_z⟩_D = −⟨p_z⟩_U at equal kinetic energy;
   - a central fringe pinned on the axis.

   This holds for any perturbation that keeps the symmetry, for example common-mode coil-current noise or gun high-voltage drift. It also holds for open systems: populations stay symmetric while coherence decays.
3. **Theorem 2 (exact certificate).** For any detection effect, the fringe peak-to-peak amplitude is at most 2|ρ₊₋|, where ρ₊₋ is evaluated *at the crossing time*. Noise after the crossing that never moves amplitude between arms can only lower the fringe. So a measured fringe certifies the off-diagonal element the card asks for. The bound is tight.
4. **Theorem 3 (first-order eikonal).** The second symmetry ΠₓT, together with C₂ₓ, makes the loop's oriented area zero and its time-weighted centroid balanced. As a result, the phase has **zero first-order response to any uniform static E, B, gravity, or rotation**. The first magnetic residual is the gradient ∂B_y/∂x. The tolerance for 0.1 rad is 0.012 nT/m. A Sagnac-type layout would instead need uniform-field stability below 0.14 pT. Relative vibration between magnets must stay well below 0.1 pm (T alone along x: 0.037 pm for 0.1 rad). We do not show how to reach this.
5. **Mirror no-go (Prop. 7).** A one-sided mirror 1 mm from the crossing gives a visibility factor exp(−2.77×10⁶) for 0.3 eV FWHM. The path-length tolerance for V ≥ 0.9 is 0.39 µm.
6. **Coulomb phases in the closed device, with a negative finding.**
   - Theorem 4: on the common segment the cross-arm phase is K·asinh(γX/b) with K = α(1+β²)/β. Its variation with the meeting point is at most K·ln(1/(1−η)); K ln 2 = 0.0120 rad.
   - Theorem 5: on the whole layout, C₂ₓ gives Φ_UU = Φ_DD and Φ_UD = Φ_DU. Only χ = Φ_same − Φ_cross depends on the arms.
   - Numbers on the real lines and arcs (offset 1.5 µm for both pair types): from s = 4 mm to 15 mm, Φ_same goes from 0.373 to 0.109 rad, Φ_cross from 0.438 to 0.253 rad, and χ from −0.065 to −0.144 rad.
   - **Negative finding:** the logarithmic bound holds on the segment only. On the whole device, counter-propagation does *not* remove the dependence on the electron separation.
   - At the proposed 1 pA, the Coulomb visibility loss is about 8×10⁻⁵ in this model, so the single-electron experiment is not limited by it.

## Files

| file | content |
|---|---|
| `proof.md` | design, theorems with proofs, coherence budget, protocol, open gaps, references |
| `verify_all.py` | standalone verifier. Python stdlib only, no network, single thread. Exact `Fraction` arithmetic, outward-rounded dyadic intervals (2⁻²⁰⁰), and binary64 quadrature for the parts marked [NUMERICAL]. 59 main checks and 21 negative-control mutations, all of which must be detected |
| `verification_output.txt` | exact stdout of the command below |
| `REVISION_REPLY.md` | point-by-point reply to the reviewer |

Run:

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

It exits with code 0 and prints `SUMMARY: 59/59 main checks passed; 21/21 negative-control mutations detected.` Two runs gave output byte-identical to `verification_output.txt`. It runs in about 10 s.

## What the verifier proves and what it does not

- **Exact (Fraction):** both orbits integrated from S through the magnets end on R; splitter and recombiner angles; the 16 mm segment; joints and pole outlines; both symmetry maps on lines and arcs; equal arm lengths; zero loop area; centroid balance; M_z = 0; zero dispersion at R; spin-bend pairing; the fringe formula; the |M_DU| ≤ ½ bound; the contraction lemma on 120 Kraus instances; the Lorentz-invariance identities. The exact geometry uses one rational splitter angle inside the enclosure of sin⁻¹(λ/d₂₂₀).
- **Interval-enclosed:** kinematics, lengths, areas, moments, tolerances, and segment-only Coulomb phases, given that the measured CODATA 2022 constants lie in their ±3σ bands.
- **Numerical, not enclosed:** the nonlinear off-energy trace and the whole-device Coulomb phases. They are tested against closed forms, a finer rule, and symmetry.
- **Negative controls for the two reviewer points** include: the original polygon angle and segment; a 40 mm drift; the wrong splitter angle; no quadrupoles; the original Remark 4.3 geometry; the 1 m / 1 mm phase; the segment bound used for the whole device.
- **Not proven by the verifier:** the general theorems. They are proved in `proof.md`; the verifier checks finite instances. Also not covered: full electron-optical ray tracing, fringe fields, vibration of real mounts, screening by pole pieces, Johnson-noise decoherence, splitter inelastic losses, and any experiment.

## Constants (read from NIST CODATA 2022 on 2026-12-31)

- Exact: c, h, e.
- Measured: m_e = 9.1093837139(28)×10⁻³¹ kg; m_ec² = 0.51099895069(16) MeV; α = 7.2973525643(11)×10⁻³; ε₀ = 8.8541878188(14)×10⁻¹² F/m; a(Si) = 5.431020511(89)×10⁻¹⁰ m.
- The verifier cross-checks m_e (kg) against m_ec² (eV) and ε₀ against e²/(2αhc).
- Energy spreads (0.3 and 0.7 eV FWHM), the beam current (1 pA), the beam radius (1 µm rms), and the chosen dimensions (50 mm drift, 10 mm and 2 mm radii, sin ψ = 3/5, 16 mm segment) are **illustrative design inputs**, not constants.

## Remaining open gaps

1. The experimental demonstration itself.
2. A full electron-optical design with fringe fields, aberrations, and vertical focusing. The present optics magnifies strongly.
3. Sub-0.1 pm relative stability of the magnets, and tolerances for unequal magnet currents.
4. Johnson-noise decoherence near pole pieces.
5. Inelastic background from the two crystals, and radiation in the bends.
6. Theorems 3, 4, and 5 are first-order results on prescribed orbits in free space.
7. The twisting strength depends on the electron separation, so this layout alone is not a useful Coulomb squeezer.

See proof.md §11.
