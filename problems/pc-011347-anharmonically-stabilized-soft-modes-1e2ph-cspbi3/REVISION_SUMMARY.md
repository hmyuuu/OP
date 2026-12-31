# Revision 2 summary · PC-11347 · issue #14802

Sole contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Review point 1: long-range dipole (LO–TO) term in the thermal fit

**Finding: the review is correct.** The revision-1 thermal fit had no dipole term. The harmonic baseline had one. So the comparison $F$ vs $H$ was not like for like.

**Why the MD has no LO–TO splitting (verified at the source).**
- The size-8, T600 member of Zenodo 10.5281/zenodo.21339416 (Fransson, Erhart; CC BY 4.0) carries its own `run.in` and GPUMD log. Tar byte offsets and SHA-256 digests are in proof.md §4.3.
- The log reports GPUMD 3.8 and "the NEP3 potential", with radial cutoff 8 Å and angular cutoff 4 Å.
- GPUMD v3.8 `src/force/nep3.cu` and `nep3.cuh` contain no Ewald, Coulomb, charge or dipole term.
- Certified on the stored data at q=(0,0,1)/8: the top frequency of $C^{-1}$ is [2.18907, 2.18908] THz. The harmonic $H$ gives [3.91159, 3.91160] THz. This matches the 2.19 vs 3.91 THz in the review.

**Fix (proof.md §3.2, §4.3).**
- The harmonic baseline is $H=J(D-L)+L=J(D)+\Delta L$, with $\Delta L=L-J(L)$. $\Delta L$ is its only long-range term.
- The thermal stiffness is now $K_\lambda=C^{-1}+\lambda\,\Delta L$, with $\lambda=1$ for $F$. Then $K_1=H+[C^{-1}-J(D)]$. $F$ and $H$ carry the same long-range term. Only the short-range part changes.
- The models $I$ and `diag` keep the harmonic projectors. They use $f^2=1/c_a+\operatorname{tr}(P_a\Delta L)/\operatorname{rank}P_a$.
- Certified properties at $\lambda=1$:
  - $\Delta L=0$ at all eight $2^3$ corners. The M and R tilt values are unchanged.
  - The acoustic branch is kept. The lowest frequency at q=(0,0,1)/8 is [0.17183, 0.17184] THz. $C^{-1}$ gives 0.16974 and $H$ gives 0.17004 THz.
  - The LO branch is restored. The top frequency at q=(0,0,1)/8 is [3.57210, 3.57211] THz.

**Why not the literal $C^{-1}+L$ from the review.**
- $L$ has an on-site constant part. It cancels in $J(D-L)+L$ but not in $C^{-1}+L$.
- The Rayleigh quotient of $L(\Gamma)$ on a uniform translation is [2.52215, 2.52216] THz², not zero. So the acoustic sum rule fails. At q=(0,0,1)/8 the acoustic branch rises to [0.74961, 0.74962] THz.
- With the standard on-site sum-rule term added, the lowest squared frequency at q=(0,0,1)/8 is [−2.44443, −2.44442] THz². That variant is unstable.
- For transparency, $C^{-1}+L$ is still certified as the diagnostic `plusL`. It gives $\Gamma_2(1.5k_BT)$ of 11.1325–11.1354 ps⁻¹ and an all-energy ratio to $H$ of [0.0545, 0.0988]. This is the "substantial change" seen in the review. It is not used, because it violates the sum rule.

**Updated certified enclosures (600 K, 8³ grid).**

| Model | Area (THz) | $\Gamma_2(1.5k_BT)$ (ps⁻¹) | Loss (%) |
|---|---:|---:|---:|
| $H$ cut 0.1 THz (unchanged) | 0.561093–0.561094 | 140.8298–140.8593 | 22.258–22.567 |
| $I$ insert, rev. 2 | 0.650612–0.650613 | 153.6509–153.6832 | 23.804–24.131 |
| $F$ full, rev. 2 ($\lambda=1$) | 0.337230–0.337231 | 60.6812–60.6944 | 11.007–11.171 |
| $F$ rev. 1 ($\lambda=0$, `nodip`) | 0.313676–0.313677 | 52.5470–52.5587 | 9.682–9.828 |
| $F$ with $\lambda=1/2$ (`half`) | 0.315570–0.315571 | 54.2225–54.2344 | 9.957–10.107 |

- **Uniform bound.** $\Gamma_{2,F}(E)/\Gamma_{2,H}(E)\in[0.3736,0.5154]$ for all $E\ge0$. So "30–42%" becomes **"37–52%"**. The qualitative result stands: the rate decreases at every electron energy.
- **Dipole weight.** For $\lambda=0,\,1/2,\,1$ the envelopes are [0.3125, 0.4170], [0.3274, 0.4546] and [0.3736, 0.5154]. All lie below 1.
- **Stability.** $K_\lambda$ is positive definite on all 34 stars for every $\lambda\in[0,6/5]$. This is certified at 0 and 6/5, then follows by convexity. At $\lambda=5/4$ the star (1,1,2)/8 has lowest squared frequency [−0.00132, −0.00131] THz². The data do not fix $\lambda$. This is stated as a limitation.
- **Other changed numbers.**
  - Time halves: ratios [0.3845, 0.5590] and [0.3658, 0.5006].
  - Full fit relative to the 0.05 and 0.2 THz controls: at most 0.4232 and 0.9403.
  - On the 4³ subgrid the area rises 18.66% while the rate ratio stays ≤ 0.9022.
  - Frozen-mode 300 K test: loss 6.188–6.323%.
  - Unchanged: archive control 9.707–9.913%, tilt frequencies, extra star areas, 696 inserted modes.

**Verifier.**
- Embedded data arrays and digests are unchanged.
- New code: exact rational covariance inverse, $\Delta L$ with a corner-identity check, stiffness eigen-certificates, an error budget for projected stiffness (proof.md §6) and dipole diagnostics.
- Three new negative controls, 12 in total. Each fails as required:
  - omit the dipole term in the fit;
  - add $L$ without corner subtraction;
  - overcount with $\lambda=5/4$.
- `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py` exits 0 in about 70 s. Its stdout matches `verification_output.txt` byte for byte.
- Independent check: a separate floating-point pipeline reproduces every certified row. It shares only the matrix inputs.

**Not done / limits.**
- A sharp real-space truncation of $L$ at the 8 Å NEP cutoff was explored in floating point only. It made the transverse acoustic branch imaginary, so it is not used or certified.
- The converged room-temperature change remains open.
- A direct test of $\lambda$ needs MD with explicit long-range electrostatics.

## Suggested issue-body update

Replace the second bullet of **Result** with the following.

> Updating all retained phonon frequencies and eigenvectors, with the harmonic baseline's long-range dipole term $L-J(L)$ added to the thermal stiffness (revision 2), reduces the two-phonon scattering rate to **37–52%** of the harmonic-cutoff rate at every electron kinetic energy in the model. The spectral area is `0.33723–0.33724 THz`, the rate `60.68–60.70 ps^-1` and the mobility loss `11.00–11.18%`. The revision-1 fit without the dipole term gave 30–42%.

Update the first bullet's insertion numbers to `0.65061–0.65062 THz`, `153.65–153.69 ps^-1` and `23.80–24.14%`.
