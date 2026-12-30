# A planar calibration of magnetic leakage in single-isotope atomic parity violation

**Partial Result** · [Physics Commons PC-8173 (PC-008173)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008173/) · 2026-12-30

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

A magnetic-dipole amplitude can mimic the weak electric-dipole signal on the $6S_{1/2}\to5D_{3/2}$ transition of $^{138}\mathrm{Ba}^+$. I construct a transverse optical field whose entire electric quadrupole signal vanishes along the beam axis, yet whose magnetic field there biases the apparent weak amplitude by nearly **4%** in an explicit synthetic example. Even an arbitrarily fine axial calibration misses it.

The proposed remedy uses 11 positions in a plane for the magnetic field and six additional positions for the electric reference. It uses the complex amplitudes on resolved quadrupole lines. A second illumination determines the magnetic nuisance coefficient from the ion itself. For a narrow double cone of plane waves the magnetic reconstruction error scales as the sixth power of angular aperture. A four-direction lower bound proves that power is sharp for the separable filters defined in the proof. A separate impossibility theorem rules out universal exact reconstruction from any finite set of electric and symmetric-gradient samples.

**The card remains open.** No new ion data were taken. The numerical result is a conditional design bound for a weak-to-E2 ratio, and the test field is synthetic.

| Quantity | Verified result |
|---|---:|
| Apparent fractional bias in the axial example | $>0.03999687$ |
| Fractional error after planar correction in the same noiseless example | $<6.764\times10^{-8}$ |
| Worst fractional ratio error on the joint good event and acceptance | $\le0.0026096308$ |
| Probability of reporting outside that bound under the model | $\le0.034599742$ |
| Binary outcomes in the fixed schedule | 359,200,000 |
| Interrogation alone at $3\times10^7$ rad/s normalization | about 648 single-ion days |

The probability statement allows refusal to report. It does not give coverage conditional on an arbitrary selection of successful runs. The example has acceptance probability above 0.9999 with ideal fixed compensation and zero biases. The proof accounts for counting noise, nonlinear inversion, magnetic subtraction, E2 reference transfer, field reconstruction and bounded residual errors. It assumes the transfer and optical limits can be certified independently. In particular the example budget permits only $10^{-11}$ outside-cone amplitude mass and $4\times10^{-12}$ normalized coherent error per science zero-change line. No apparatus validation is supplied. The signed ratio requires no absolute E2 matrix element. A separate absolute-amplitude inference would need its uncertainty, as quantified in Section 7. No weak charge is extracted.

## Files and reproduction

* [proof.md](proof.md) gives the observable, obstructions, planar formula, restricted optimality theorem, finite-sample proof, physical assumptions and sources.
* [verify_all.py](verify_all.py) checks the numerical certificate and nine failing negative controls with standard-library rational and outward interval arithmetic. It is single-threaded and needs no data files or network.
* [verification_output.txt](verification_output.txt) contains exact standard output from the first command below.

Run in this directory with Python 3.9 or newer. The second command checks byte equality with the recorded output.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The computations verify formulas and numerical margins within the stated model. The analytic arguments and experimental hypotheses require expert review.

## Public status and related work

On 2026-12-30 the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008173/) agreed with the supplied card and identified a need for new experimental observations. Searches of the public repository across issue titles, bodies and comments for [PC-8173](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8173%22), [PC-08173](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08173%22) and [PC-008173](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008173%22) returned no matches. A broader atomic parity violation search found other cards. This limited search cannot establish priority.

The construction draws on the [Ba ion M1 measurements and E2 polarization diagnostics](https://arxiv.org/abs/1610.04321). It studies resolved amplitudes, a different observable from the [entangled-ion light-shift proposal](https://doi.org/10.1103/cgsc-gqnq). The detailed comparison and limitations appear in Sections 7–8 of the proof.
