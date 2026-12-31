# PC-1278 (PC-001278) — Partial Result

**Problem.** Relativistic coupled-cluster calibration of vibrational parity-violating shifts in heavy-metal chiral complexes. The card is at https://openrsi.foundation/openrsi-physics/commons/p/PC-001278/

**Contributor.** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Status claimed.** **Partial Result.** This is not a Full Solution. No relativistic coupled-cluster (CC) shift is computed for compound 10 (Re=O stretch, 1012 cm⁻¹; HF −1.585 Hz, DFT −0.102 Hz) or for any other complex. That calculation needs a relativistic CC code and HPC resources, and neither was available. The CC number remains open.

## Results

The full statements and proofs are in `proof.md`.

1. **Exact Morse moment theory (Theorem 1).** For the Morse variable u = 1 − e^(−aq), every ⟨u^k⟩_n is a polynomial in m = n + ½ and t = 1/λ, where λ = ω_e/(2ω_e x_e). In particular ⟨u⟩ = ⟨u²⟩ = m/λ. Two independent exact routes agree: the hypervirial recursion and Laguerre-polynomial integrals.
2. **The second-order PV-shift formula is exact (Theorem 2).** Take the formula printed in Darquié et al. (2010): Δν ≈ (ħ/μω_e)[P^[2] − P^[1]V^[3]/(μω_e²)]. Read P^[n] and V^[n] as derivatives. Then the formula is **exact**, with no higher-order correction, for a Morse potential and E_PV quadratic in u: hΔν = 2(c₁ + c₂)/λ. Read as strict Taylor coefficients, it is not exact.
3. **Overtone test (Corollary 3).** hΔν(0→2) − 2hΔν(0→1) = 2(c₃ + c₄)(3/λ² − 9/(2λ³)). The 0→2 shift is exactly twice the 0→1 shift for u-quadratic E_PV. This matters because the planned experiment uses a two-photon v = 0→2 transition.
4. **CC-ready stencil (Theorem 4).** The shift is 2Σ_j w_j E_PV(u_j). Three CC single points are enough, and three is the minimum. The weights are exact and rational. The error bounds are |δ(hΔν)| ≤ 2Σ|w_j|ε_j, with Σ|w| = 2/(λr²), plus closed-form truncation coefficients.
5. **The HF/DFT gaps are shape errors (Theorem 5).** Suppose HF and DFT each differed from CC only by a scale factor within the worst deviation in the Sunaga & Saue (2021) CCSD benchmark, ε_bench = 497/2166 ≈ 0.2295. Then the HF/DFT pairs for compounds 5, 10, 10b and 12 would be impossible. For compound 10, a scale-only explanation needs ε ≥ 1483/1687 ≈ 0.879, and the minimum shape error is 0.891 Hz. In Saleh et al. (2018), where the vibration is identical by construction, HF vs B3LYP flips sign in 2 of 4 modes. All 8 method pairs there fail the scale test. So equilibrium CC benchmarks cannot calibrate these shifts. CC must be evaluated along the mode.
6. **Factorial decomposition and precision budget (Proposition 6, Corollary 7).** The PV-method effect at fixed vibration is 0.328–0.955 Hz for B3LYP→HF and ≤ 0.131 Hz for B3LYP→PBE. A CC single point must be accurate to **0.185 Hz** to settle HF vs DFT for compound 10, and to **0.011 Hz** to separate B3LYP from PBE.

## Files

- `proof.md`: theorems, proofs, data tables, protocol, open gaps and sources.
- `verify_all.py`: standalone, stdlib-only, zero-network, single-threaded verifier. It uses exact `Fraction` arithmetic, with rigorous rational interval brackets only for √ and ln. It runs 38 checks and 12 negative-control mutations, and all 12 must be caught.
- `verification_output.txt`: the exact stdout of the command below.

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

It exits with code 0 and ends with `VERDICT: ALL CHECKS PASSED`. The run takes under 1 s.

## Exact vs approximate

- **Exact theorems:** Theorems 1, 2 and 4, Corollary 3, Theorem 5(a–c) as conditional statements, and the Proposition 6 arithmetic.
- **Model assumptions:** 1-D mode with no intermode coupling, as in the source protocol. First order in the PV operator. Morse potential for the rational weights.
- **Empirical inputs:** published tables, transcribed and checked by internal consistency (check D1). Using ε_bench from H₂X₂ for Re complexes is an assumption. The compound-10 conclusion holds for any ε < 0.879.
- **Open:** the CC numbers themselves, the error of the Morse model for real potentials, triples, Breit, QED and intermode coupling.

## Primary sources checked

- Darquié et al., *Chirality* 22, 870 (2010), doi:10.1002/chir.20911, arXiv:1007.3352: Table II and the formula on p. 10.
- Sunaga & Saue, *Mol. Phys.* 119, e1974592 (2021), doi:10.1080/00268976.2021.1974592, arXiv:2107.00682: Table 1, read from the TeX source.
- Saleh et al., *PCCP* 15, 10952 (2013), doi:10.1039/C3CP50199J, arXiv:1507.08900: eq. (1).
- Saleh et al., *Chirality* 30, 147 (2018), doi:10.1002/chir.22785, arXiv:1803.02770: Table 2.

The bibliographic metadata was checked against Crossref. A GitHub search of OpenRSI-Foundation/physics-commons found no issues or PRs for PC-1278, PC-01278 or PC-001278 at the time of writing. Nothing was posted online.
