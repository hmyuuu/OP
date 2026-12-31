# Can an underdoped cuprate film show Sondheimer oscillations above $T_c$?

**Partial Result · PC-8355 / PC-008355 · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**The existing bulk evidence leaves a substantial gap.** In a four-pocket transport model, a published 85 K Hg1201 measurement implies $t\tau<0.119$ meV ps, where $t$ is interlayer hopping and $\tau$ the relaxation time. A ten-spacing film in this model would need **$t\tau>0.316$ meV ps** for even a 10 ppm return signal in longitudinal resistivity. The upper bound requires an absolute bulk calibration. Comparing the two bounds assumes that the bulk limit survives in the film. The 10 ppm target is an explicit sensitivity example.

The [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008355/) remains open. No underdoped film is shown to realize the required parameters. The work supplies a test of the calibration, necessary conditions for visibility, and a conditional example for a different band and lifetime.

## Results and where to check them

| Result | Conditions and interpretation | [Derivation](proof.md) |
|---|---|---|
| Minimum worst residual between 0.07529 and 0.07530 Ω cm (tension with preprint-derived parameter box) | All 42 values in the [Hg1201 Figure 1e data](https://static-content.springer.com/esm/art%3A10.1038%2Fs41567-025-03032-2/MediaObjects/41567_2025_3032_MOESM1_ESM.zip) **confined to the preprint-derived ranges $K\in[1.0716,1.2864]$ and $U\in[2.4,2.8]$**. Any mixture in that rectangle still has a maximum error above 0.060 Ω cm. With $K$ and $U$ unconstrained, Eq. (2) fits all 42 readings to $\approx 0.020\,\Omega\,\text{cm}$ ($K\approx 1.795$, $U\approx 1.153$, $r\approx 0.371\,\Omega\,\text{cm}$), though that $K$ conflicts with the Yamaji-angle caliper. | §§2–3, Eqs. (5)–(6) |
| Largest vertical mean free path below $0.36c$ | Uses the near-parallel measurement with an allowed discrepancy of 0.080 Ω cm, four equal pockets, the absolute conductivity formula, **and the upper limits $U\le 2.8$ and $K\le 1.2864$**. Here $c$ is one layer spacing. The discrepancy allowance is a sensitivity choice. | §3.3 |
| Return correction below $8\times10^{-14}$ of bulk zero-field resistivity for $d\ge10c$ | Conditional on that path bound surviving in the film. Includes arbitrarily many reflections and unequal faces at normal field. | §§4–5 |
| Optimal three-cycle error margin between 15.301 and 15.303 ppm | A seven-reading test on each of two thicknesses in ratio 5 to 6. Applies to the reconstructed complex conductivity with $\mu B_*\le2.8$. Includes all mixtures of flight times. | §6 |
| Longitudinal residual above 15 ppm in alternating directions | Separate optimistic example for $25c$ and $30c$ at 85 K. Uses $t=3$ meV, $\tau=0.55$ ps, $m=1.66m_e$, $E_F=50$ meV and at most 10% specularity per face. Three cycles end near 64.87 T and 54.06 T. The conventional thermal factor is below $2\times10^{-12}$. | §7 |

The two parts-per-million results use different normalizations and mobility regimes. A residual is measured against the specified model background. A margin is the largest per-reading complex error that preserves the alternating signs. The strongest reason for caution is the measurable mismatch between the angular model and the [published bulk data](https://www.nature.com/articles/s41567-025-03032-2). The optimistic parameters from the [cuprate proposal](https://arxiv.org/abs/2602.11252) have yet to be demonstrated together in this geometry.

## Reproduction

Run from the directory containing the four files with standard Python 3.10 or newer. The verifier is single-threaded, reads no files, makes no network calls and uses only the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) encloses the numerical claims with rational and interval arithmetic. [verification_output.txt](verification_output.txt) is the exact standard output, including eight rejected negative controls. To compare without creating a second output file, use

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[proof.md](proof.md) states the model and external dependencies, derives the inequalities, gives the experimental test, and distinguishes what can be verified arithmetically from what still requires measurements. The source table is embedded in the verifier. All angles and 42 numerical readings were compared directly with the publisher's archive.

## Public status check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008355/) was open when checked on 30 December 2026. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments found no competing issue for `PC-8355`, `PC-08355` or `PC-008355`. A subject search found unrelated issues. These checks cannot establish absolute priority.
