# PC-7614 · Spin fluctuations and superconductivity in URhGe and UGe₂

**Partial Result** for [PC-007614](https://openrsi.foundation/openrsi-physics/commons/p/PC-007614/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

The measured relaxation curves constrain **how** a spin-fluctuation mechanism could explain the transition. A direct transfer of the UCoGe rate prescription fails several tests.

* **UGe₂.** On the high-pressure side, the plotted normal-state $1/(T_1T)$ rises while the line-selected superconducting temperature falls. On the other side, a new three-pressure inequality rules out using the entire measured rate as the signal of a single overdamped mode with fixed parameters in the model of [Sections 3–4](proof.md). The Landau-damped version forces $T_c(0.95\,\mathrm{GPa})\ge0.1528$ K at the mean rates, against a reported nondetection down to about 0.05 K. This test also allows a softening energy scale and a normal self-energy. A large pressure-independent background permits a fit, which predicts a roughly halved characteristic energy between 1.20 and 1.30 GPa. The background and energy change require independent measurements.
* **URhGe.** [Section 6](proof.md) uses two undoped relaxation channels to calculate the reentrant transition with orbital suppression. Each simple law misses part of the observed field dependence. Under the stated field and orbital bounds a coupling proportional to the corrected echo rate at 11 and 11.5 T requires a common effective cutoff below 1.314 K. The paper gives predictions for two field registrations and inverts the high-field data to obtain targets for future NMR.

The strongest result is the conditional exclusion, including the proof of concavity after the odd angular projection and the conversion from a nuclear rate. The constructive pressure fit used all the targets. Its parameters are not independently measured. UGe₂ longitudinal echo data are not resolved here by magnetic phase at the required pressures. The pure URhGe NMR series used ends at 12 T, before that experiment's estimated reorientation field. Its continuation is clearly marked. No microscopic mechanism is uniquely identified.

## Files and reproduction

* [proof.md](proof.md) contains the physical assumptions, proofs, data tables, comparison to earlier work, source links and open tests.
* [verify_all.py](verify_all.py) contains all digitized inputs, interval calculations and eight negative controls.
* [verification_output.txt](verification_output.txt) is the complete stdout of the following command, with no surrounding text.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison, run the following command from this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The script uses only the Python 3 standard library, has no network or file input and creates no workers. Rational arithmetic rounds interval endpoints outward on a $10^{-22}$ grid. Square roots use integer square roots. Logarithms use binary reduction and a positive series for the inverse hyperbolic tangent with a geometric remainder. Exponentials use halving, a bounded Taylor tail and squaring. Printed endpoints round outward again. The last line reports success only after the unmodified calculation passes and all eight mutations fail at their designated checks. These mutations change a marker, interchange transition bands, loosen the nondetection limit, allow faster softening, remove the fitted background, replace the odd projection, reverse echo ordering and remove the orbital cost.

The verifier checks the numerical consequences of the transcription and the stated hypotheses. It does not prove the analytic lemmas, authenticate the papers or assign statistical confidence to graphical readings. The analytical arguments are given in the paper.

## Source audit

The principal numeric inputs are [UGe₂ Fig. 8 and transition text](https://arxiv.org/pdf/cond-mat/0412311#page=7), [URhGe Fig. 10](https://arxiv.org/pdf/1503.04520#page=5) and [URhGe sample 1a Figs. 2 and 4](https://arxiv.org/pdf/0808.2500#page=2). The [zero-field echo paper](https://da.lib.kobe-u.ac.jp/da/kernel/0100481848/0100481848.pdf#page=5) is used for polarization, site sensitivities and the limits of phase attribution. The [UCoGe paper](https://arxiv.org/pdf/2109.14426#page=5) supplies the comparison being tested. The following fingerprints identify the PDF versions used for the figure coordinates. They are not required to run the verifier.

| arXiv | bytes | SHA-256 |
|---|---:|---|
| cond-mat/0412311 | 368223 | `035639b484242797d531587f80f851eb3255358d54f6201f49478211098dd786` |
| 1503.04520 | 369111 | `502636deebd19a1cc9c6a4ac276c09862d481e38dface9ad302daeafcc1de14e` |
| 0808.2500 | 513635 | `ceda6fde2d18e6580d3bec3c26aef958b56fd223f14880e33a7cee7a531dbc85` |

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007614/) displayed open status on 30 December 2026. Searches of titles, bodies and comments in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for each of `PC-7614`, `PC-07614` and `PC-007614` returned no matches. A separate URhGe search found issues on other cards. This is a dated search result. It cannot establish priority. Nothing was submitted or posted.

