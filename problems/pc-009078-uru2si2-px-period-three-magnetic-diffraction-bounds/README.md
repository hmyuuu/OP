# PC-9078 · Testing period-three uranium order in URu₂Si₂₋ₓPₓ

**Partial Result** · [PC-009078, Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-009078/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the plateau tells us

**The ordering vector and uranium arrangement at $x=0.10$ remain undetermined.** The [published comparison, Figs. 4–5](https://arxiv.org/pdf/1704.05025) reports a one-third magnetization step. Even a perfectly calibrated one-third mean would allow both period-three up–up–down (UUD) stripes and other modulations. The [Rh diffraction study](https://pure.uva.nl/ws/files/29406960/Magnetic_structure_in_a_U.pdf) explicitly allows an alternative two-wave fit. [The parent compound](https://arxiv.org/pdf/1611.01321) has high-field intensity near a different vector. I found no matching high-field magnetic structure determination in the public sources checked for the P sample.

This work gives quantitative tests for these alternatives, with exact limiting configurations. It contains no new experimental data.

## Main result

Let $m$ denote the static longitudinal uranium moment, bounded by $|m|\le C$, and let $M$ be its mean. Write $P_q$ for the absolute magnetic power summed over the four distinct positions $(\pm q,0,0)$ and $(0,\pm q,0)$ in conventional reciprocal units. Correct for form factor and polarization and count equivalent reflections only once. For **arbitrary stationary textures**, including coherent waves, mixtures and unequal moments,

$$
 P_{2/3}+\frac{100}{75/2+15\sqrt5}\,P_{3/5}\ \le\ \frac43 C(C-M).
$$

At $M=C/3$ the two endpoints and the entire straight boundary are attainable. Divide the powers by the variance budget $8C^2/9$ to obtain fractions $f_3,f_{10}$. The parent-like star can carry at most **71.0411%** of this budget. The period-three star can carry **100%**, and reaching that endpoint forces UUD, up to orientation and translation. The required $C$ cannot be read off from the step alone.

| Observable or question | Result in [proof.md](proof.md) |
|---|---|
| Both stars, including controlled variation in the local mean | Section 3 gives six sharp boundary inequalities at the target mean and explicit periodic and mixed witnesses. |
| How close to UUD is the texture? | Section 4 bounds the mean absolute error of a locally fitted UUD stripe, in units of $2C$, by $1-f_3$. It also bounds the fraction of imperfect boxes for fixed-length moments. |
| Unresolved or displaced peaks | Section 5 gives conservative finite-window bounds and a resolution correction. The test centered at $0.6$ allows detuning. |
| Can a squared wave hide its harmonics? | Section 6 shows that for exact ten-class axial Ising mixtures the stronger of the second and third harmonics must reach at least $7.8689\%$ of the fundamental. A stronger two-channel test holds with a count constraint. For general textures the bounds concern filtered powers. |
| Unknown cap or coherent two-axis order | Section 7 relates corrected local-line moments to the coherent arm strengths and gives a cap-independent error estimate under additional probe assumptions. |

The principal advance is a **sharp joint restriction and a converse in real space**. The proof uses the two primitive increments $1/3$ and $3/10$ on the body-centered uranium lattice. It reduces simultaneous intensity optimization to 286 count triples and real-space stability to six assignments on nine residue classes. The general inequalities extend beyond periodic trial states. The origin, calibration requirements and known limitations of each test are given in the proof.

## Verification

Run from this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) runs offline in one process and one thread using integers, rational arithmetic and exact comparisons in $\mathbb Q(\sqrt5)$. It checks the finite parts of the proof, including 1,024 harmonic subsets, 512 nine-site arrays, 19,683 eighteen-site residue counts, all six boundary planes, explicit extremizers, polynomial identities and numerical enclosures. Each of the 15 `REJECT` lines denotes a deliberately false mutation caught by the verifier. [verification_output.txt](verification_output.txt) is the complete stdout. A nonzero exit or a surviving mutation is a failure.

The analytic reductions, limits and physical assumptions are presented for expert review. The verifier does not determine whether the specimen obeys them. Measurements at the plateau with a common normalization, both axial directions and an independent cap or suitable local information are still needed.

## Public record check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009078/) was open and marked as requiring measurement when checked. Searches of the public Physics Commons repository for [PC-9078](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9078%22), [PC-09078](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-09078%22), [PC-009078](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009078%22) and title terms found no competing issue for this card. This is a search result as of the date above, with no claim of exhaustive priority.
