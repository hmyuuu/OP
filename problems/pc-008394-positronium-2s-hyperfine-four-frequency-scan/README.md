# PC-8394 · Field-free 2S hyperfine interval of positronium

**Partial Result** | PC-008394 | 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What was established

The microwave that flips the spin also drives electric transitions off resonance. In the specified decaying positronium model, even near an electric node, this changes where the two-photon count rates on opposite sides of the resonance agree. At a 5 G peak magnetic drive and about 60 V/cm residual peak electric field, one such crossing lies **5.60–5.65 MHz below** the field-free interval. The target uncertainty is only 0.25 MHz.

[The paper and proof](proof.md) derive a four-frequency scan that uses different detunings at two powers to match magnetic saturation. Each bound below has its own assumptions.

| Result | Conditions |
|---|---|
| Combined zero lies within **28 kHz** of the bare interval | Periodic dipole dynamics with loss, arbitrary common mixtures over the field region in Eq. (8), within the specified search window |
| Combined zero lies within **66 kHz** | Additional per-tone deviations up to 0.000015 in accepted yield, including the fixed-node standing wave in Section 6 |
| At least **3.41 times** the 12-week exposure for 0.25 MHz local statistical precision | Separate two-state design model, benchmark rates, first-order cancellation for every local saturation in an interval |
| Finite-sample rule with at least 95% coverage at 0.25 MHz radius | Specified independent Poisson model and very large exposures in Section 7 |

The first two bounds concern a noiseless frequency discriminator. They do **not** include counting error or all physical systematics. The third is a lower bound for a restricted class of measurements. The last is a conservative sufficient count budget. Even its smallest exposure corresponds to about 29 years at the benchmark rate.

**No transition was observed in this work.** No measured frequency or total experimental uncertainty is claimed. The theoretical 25 424.67 MHz is used as a scan reference. The [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008394/) remains open and requires an experiment.

## Reproduce

Run in the directory containing these four files with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded, offline and standard-library only. It reads no data files. [verification_output.txt](verification_output.txt) is the captured standard output. To compare without creating another file, use

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The checker constructs trial solutions using fixed-point integers, then certifies them using exact residuals in the full periodic equations. It includes harmonics outside the solved range, the second triplet orientation that can feed a singlet cascade, and rational polynomial range bounds over continuous parameter boxes. The two-state optimization and Poisson bounds are checked separately. A successful run must reject seven mutations, including removal of the electric drive, incorrect combinations of the four rates, insufficient exposure and an overly optimistic statistical bound. A rejected sufficient test by itself need not disprove a changed experimental design.

## Evidence and originality

The problem status and statement were checked on the live card. Searches of the public [Physics Commons issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-8394](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8394%22), [PC-08394](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08394%22) and [PC-008394](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008394%22) returned no matching issues on 30 December 2026. A separate title search for positronium found other problems. A dated search cannot establish priority.

The [proposal](https://arxiv.org/pdf/1805.05886) and [apparatus thesis, Sections 4.4 and 4.6.1](https://www.research-collection.ethz.ch/server/api/core/bitstreams/558f3e19-1633-4998-8ee4-1040f98eac76/content) motivate the benchmark. [Combined error signals at two powers](https://doi.org/10.1103/PhysRevApplied.14.024001) are established. The proposed advance is the necessary and sufficient saturation grouping for distribution-independent first-order cancellation, its sharp within-group statistical optimum, and a residual-certified test of the resulting settings on the driven 2S annihilation observable. The proof gives the source locations, symbolic arguments and limitations. The physical inputs and applicability to a real beam require independent review.

