# Revision summary — Physics Commons #15238 (PC-8550), revision 2

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Reviewer point 1: crystal A model against published magnetization of pure Sr₂RuO₄

**Decision: the crystal A three-manifold model (version 1, proof.md Section 5) is withdrawn as an explanation of pure Sr₂RuO₄.** The reviewer's numbers are confirmed by exact enclosures.

### What was checked

1. **Source.** [Minakata and Maeno, arXiv:cond-mat/0101367v1, Fig. 1](https://arxiv.org/pdf/cond-mat/0101367v1#page=6) shows SQUID (MPMS) DC magnetization $M/H$ at $H=10$ kOe for (a) H∥c and (b) H∥ab, including pure Sr₂RuO₄. The PDF is 431,235 bytes, SHA-256 `366a87dcba5bc5c748291338d23bffb9355a06cc0f07b75d763813ad05a97789`. Fig. 1 is vector art, so I read the symbol coordinates directly from the page-6 content stream. The calibration comes from the tick strokes. The pure-crystal series are the '+' symbols in (a) (509, two sweeps) and the open triangles in (b) (311).
2. **Published rise, pure crystal.** I took all symbols with certified temperature in 1.75–2.25 K and in 9.5–10.5 K. The largest low-window value minus the smallest high-window value is 0.1400 (H∥c) and 0.0767 (H∥ab), in $10^{-3}$ emu/mol. With a pad of 0.02 on each symbol the bounds are **≤ 0.1800** and **≤ 0.1167**. This confirms "about 0.15 or less in either direction".
3. **Model magnetization.** The TF width fixes $\rho m_c$ through the point-dipole rate $\lambda_{\rm sat}=\gamma_\mu\mu_0\rho m_c\,2\pi/(9\sqrt3)$. This gives $\mu_0M_{\rm sat}\in[97.615,97.630]$ µT, whatever the split between density and moment. The molar volume comes from the neutron lattice constants of Gardner et al., Physica C 252, 303 (1995), Table 2, and is $V_m\in[57.08,57.53]$ cm³/mol. Then the saturated $M/H$ at 10 kOe is $[0.4434,0.4470]\times10^{-3}$ emu/mol. The longitudinal polarizations are eq. (11a) for H∥c and eq. (11b) for an in-plane field at any angle.
4. **Model rise, 10 K to 2 K, exact enclosures** ($10^{-3}$ emu/mol):
   * H∥c: [0.2985, 0.3009]. The reviewer gave 0.30.
   * H∥[100]: [0.4283, 0.4319]. The reviewer gave 0.43.
   * H∥[110]: [0.2946, 0.2971].
5. **Window-robust comparison.** A new lemma (proof.md Section 5.2) shows that both polarizations decrease strictly with $T$ at 1 T. So for any $T_{\rm lo}\le2.25$ K and $T_{\rm hi}\ge9.5$ K the model rise is at least **0.2871** for H∥c. For every in-plane direction it is at least **0.2762**. The in-plane value is certified over all angles with 200 rational cells in $\tan(\phi/2)$.
6. **Result.** The model rise is at least **1.59 times** (H∥c) and **2.36 times** (H∥ab, any in-plane direction) the padded published rise. This assumes that the host susceptibility does not fall on cooling. Without pads, the numbers are 0.30 against 0.14 and 0.29–0.43 against 0.077.

### Why it cannot be rescued within the stated model

Consistency would need at least one of these, or a combination with the same total effect:

* The host susceptibility falls on cooling from about 10 K to about 2 K by at least 0.107 (H∥c) and 0.159 (H∥ab) in $10^{-3}$ emu/mol. That is about 10% and 16% of its value. I know of no evidence for this in pure Sr₂RuO₄.
* The muon coupling per moment is at least 1.59 and 2.36 times the point-dipole value. That is outside the model and not supported here.
* Crystal A has a Curie-like term much larger than the published pure crystal.

The H∥c conflict survives per-symbol digitization pads up to 0.0735, which is 26 drawing units. It also survives any temperature mismatch within the windows and the full molar-volume interval.

The preprint (arXiv:2611.27240v1, Sec. IV B 3) reports dc magnetization at 10 mT and 1 T on pieces of the μSR growth rods (its Fig. S4). For sample A it estimates about 600 ppm SrRuO₃ and 1.3% Sr₃Ru₂O₇ signatures. The Supplementary Information is not in the arXiv v1 PDF or source. I checked both. So crystal A's own curve could not be compared. The preprint also states that the low-temperature relaxation increase is seen in all samples, including the sample with the weakest impurity signatures. A crystal-specific rescue therefore would not explain pure Sr₂RuO₄.

### Withdrawn with the model

* The half-occupation temperatures (1.20–8.51 K).
* The predicted ≈ 98 µT magnetization step near 180 mT. The issue body called this "falsifiable"; it is no longer claimed.
* The extra TF targets at 300 and 500 mT.
* The README statement that the model "lies within 1.86 plotted half-bars of all 49 points" as evidence. The in-sample residual table is kept only as a description of the withdrawn curve.

### Unchanged (byte-identical verifier lines)

* **Crystal B, independent-spin exclusion.** $C_B$ is at least 2.561 at two bars. The critical bar multiplier is 2.436.
* **Crystal A, model-independent contrast (3).** $C_A$ is at least 2.622.
* **Crystal B moment caps.**
  * Upward class, two bars: $M\in(8.87,8.89)\,\mu_B$.
  * Either-direction class, two bars: $M\in(3.40,3.41)\,\mu_B$.
  * Deleting any one temperature: $M>5.02$ and $M>1.54$.
  * Finite budget $W=45$: $M\in(12.87,12.88)$. $W=60$: $M\in(10.78,10.80)$.
* **Crystal B energy span.** At 200 mT the span exceeds 3.74 K.
* **LF bound.** At least 42.107% of the 0.075 mT rate comes from half-fields below 1 mT. This is tight within 0.013 points.

These are necessary conditions. Magnetization data can only remove more models from the reweighting class. No combined magnetization bound for that class is claimed. A guide for future realizations: in the point-dipole normalization, the padded H∥c bound allows at most 13.61 rate units of fully polarized c-axis width to appear between the windows at 1 T. The withdrawn model has 22.55–22.56.

## Verification

* Command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`. It is stdlib-only, offline and single-threaded, and runs in under 1 s.
* `verification_output.txt` equals that command's stdout byte for byte.
* New code: the `MAG` table (47 Fig. 1 symbols in the two windows, with panel calibrations), `parse_mag`, `inplane` and `magnetometry`. All of it uses rational arithmetic with outward-rounded exponential enclosures.
* There are now **12 negative controls**: the 8 of version 1 plus 4 new ones. Each must fail with its stated reason:
  1. assume a 2.5-fold non-dipolar muon coupling;
  2. pad the Fig. 1 symbols by 0.08;
  3. move a 2 K magnetization symbol to 2.4 K;
  4. stop the in-plane angle scan before [110].
* The lemma of Section 5.2 is a continuous argument. The script uses it but does not prove it.

## Suggested issue updates

**Title:** [PC-8550] Partial Result: Exclusion of arbitrary independent-spin polarization models on Sr₂RuO₄ crystal B, conditional moment bounds (≥ 8.87 μ_B / 3.40 μ_B) and LF spectral bound; crystal-A three-manifold model withdrawn after magnetization check

**"Which open part" paragraph:** Partial result on PC-8550. It audits all 82 normal-state TF and 11 LF μSR measurements digitized from arXiv:2611.27240v1 Figs. 5 and 6b. It excludes arbitrary mixtures of independent polarizing spins on crystal B, even with arbitrary separate nonnegative field and temperature backgrounds. It derives sharp moment-cap and LF spectral-weight bounds. Version 1 proposed a three-manifold defect model for crystal A. Revision 2 withdraws it. At 10 kOe its width-fixed magnetization rise between about 10 K and 2 K is at least 1.59× (H∥c) and 2.36× (H∥ab) the padded published rise of pure Sr₂RuO₄ in arXiv:cond-mat/0101367 Fig. 1. Open: the microscopic defect species, crystal B's 1 K peak, and any explicit occupancy model consistent with bulk magnetization.

**Suggested reply:**

> Thank you. Point 1 is addressed by withdrawal. I digitized the vector symbols of Fig. 1 of arXiv:cond-mat/0101367. The pure-crystal rise at 10 kOe from about 10 K to about 2 K is 0.140 (H∥c) and 0.077 (H∥ab), in 1e-3 emu/mol. With 0.02 pads the bounds are 0.180 and 0.117. Exact enclosures confirm your estimates for the model: 0.2985–0.3009 (H∥c) and 0.4283–0.4319 (H∥[100]). Along [110] the value is 0.2946–0.2971. A new monotonicity lemma bounds every temperature pair in the windows: the model rise is at least 0.287 (H∥c) and 0.276 (any in-plane direction). That is at least 1.59× and 2.36× the published bound. Reconciliation would need a host susceptibility that falls by ≥ 0.107 and ≥ 0.159 on cooling, a non-dipolar coupling ≥ 1.59× and ≥ 2.36× the point-dipole value, or a crystal-specific Curie term. I assume none of these. The model, its 180 mT step and its TF targets are withdrawn as an explanation of pure Sr₂RuO₄. The crystal-B exclusion, the moment caps (8.87 / 3.40 μ_B), the A contrast and the LF bound are unchanged; their verifier lines are byte-identical. verify_all.py now has 12 rejected negative controls. The preprint's Fig. S4 (dc magnetization of the μSR rods) is not in the arXiv files. Numerical 1 T curves for crystal A would allow a crystal-specific check.
