# Verification log · PC-5962 · Submission #4455

## 2026-12-21 · Initial calculation

The original submission evaluated the two material designs and a finite grid for the optical pair. The old loss split used survival without an aperture to attribute inelastic removal. The revision below supersedes that allocation and the grid-based optimum.

## 2026-12-23 · `pc-intake:revision-1`

Copied the editable files into the revision workspace. The eight entries in the original directory's `SHA256SUMS` all passed after revision. No issue or comment was posted.

### Sources checked

* Opened [Y. Yang et al., arXiv:1808.03363](https://arxiv.org/pdf/1808.03363#page=18). Checked the switch definition on p. 9, grating and aperture on pp. 11–14, attenuation and parameters on p. 16, and the figure and caption on pp. 18–19. Viewed both curves in Fig. 4(a,b) and read the embedded image at the same pass counts used by the calculation. Section 3 of the proof records the pixel calibration, approximate values and carbon crossing discrepancy. The reported 55% and 63% concern switching.
* Opened the complete [J. F. M. van Rens thesis, TU/e, 2019](https://pure.tue.nl/ws/files/133422586/20190919_van_Rens.pdf#page=154). Checked printed p. 137, page 154 of the 176-page PDF. Equation (10.29) supplies the order weights, Eq. (10.30) relates modulation to laser-induced phase, and the next paragraph gives the optimum near 1.84. The proof credits that result and certifies the maximum over the half-line.

### Calculation checks

* Summed the material and aperture flux drops on every pass, including the final projection. Independently bounded the geometric sums with exact rational intervals. Carbon gave (0.266854, 0.010501) and gold gave (0.180316, 0.031211), in inelastic and aperture order.
* As a separate numerical cross-check, summed the transmitted intensities in blocked orders from −20 through +20 excluding 0 and +1 on each pass. The cumulative aperture losses were 0.010500793557375 and 0.031211238865334. Both agreed with the flux-drop calculation within $3\times10^{-15}$. The proof and standalone verifier do not rely on this cutoff.
* Certified the best exactly equal output with a final attenuator by checking counts 0–51 and 0–18, respectively, and bounding the remaining counts by geometric decay. Used a first-derivative sign bracket and a decreasing Bessel envelope for the optical result.

### Replay

Python 3.14.7, standard library only. Used `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. The [README](README.md) gives the commands.

| Run | Observed result |
|---|---|
| `python3 -B -IS -W error verify_all.py` | Exit 0, `STATUS: PASS` |
| Two clean replays | Both matched each other and [verification_output.txt](verification_output.txt) byte for byte |
| `--negative-control-loss` | Exit 1, both totals conserved, all four channel values rejected |
| `--negative-control` | Exit 1, 99% gold claim rejected |
| `--negative-control-grid` | Exit 1, exact optimum at 1.8412 rejected |
| `-O` and `-OO` | Exit 2 each, optimized execution refused |

The positive transcript has SHA-256 `98b47da591feeba6438161e13af30214608f6e09fceb4de7f2722fb8e84a4351`.
