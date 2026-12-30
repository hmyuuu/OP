# Which NaK₂ Raman lines start in a trimer, and how much can they transfer?

**[PC-8934 · PC-008934](https://openrsi.foundation/openrsi-physics/commons/p/PC-008934/) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Read the proof and measurement protocol](proof.md) · [Offline verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Result in brief

The strongest result tied to existing ²³Na⁴⁰K₂ data is a sharp three-field test for the origin of a candidate two-colour line. A second result relates a measured loss spectrum to the best coherent transfer possible in a specified multilevel model. The work does **not** establish that a particular optical line reaches the rovibrational ground state. No deep-trimer gas or phase-space density (PSD) was measured.

### Distinguishing a weak trimer from an unbound pair

Let Y(B) be the corrected Stokes frequency minus pump frequency of a tracked line in kHz, with magnetic field B in gauss. Using the ten measured weak-trimer binding energies in [DataS1.xls, Fig2](https://zenodo.org/records/7247988), the proof gives an exact worst-case threshold for the error in each Raman center. The model allows the background shifts to have unknown offset and slope, with a bound on curvature. It uses explicit binding-energy uncertainty boxes.

For a curvature bound of **100 kHz/G²** and center errors up to **60 kHz**, compute

$$
C=Y(45.27)-\frac{28}{43}Y(44.37)-\frac{15}{43}Y(46.95).
$$

| Proposed entrance | Necessary condition |
|:--|:--|
| Free NaK + K | C ≤ 195.6 kHz |
| Weak NaK₂ trimer | C > 230.2 kHz |

In the gap, neither explanation fits. For this curvature bound, the exact uniform discrimination threshold is **68.650238… kHz** per center. At or above it, even all ten fields can give identical observations under both hypotheses. Section 2 proves this for the full range of curvature bounds with explicit ambiguity witnesses. The assumed bounds need independent calibration. This test cannot by itself identify the final vibrational level.

### Choosing and testing a transfer pathway

For two stable endpoints coupled to a stationary, reciprocal manifold of lossy excited states, measure the minimum m and maximum M of the normalized weak-pump depletion rate as two-photon detuning is scanned at a fixed pump carrier. Within that model, the supremum of one-way population over arbitrary pulse shapes and durations is the supremum over carriers of

$$
\frac{\sqrt M-\sqrt m}{\sqrt M+\sqrt m}.
$$

Sections 3–4 prove the upper bound and construct pulses approaching it. They also show when the result depends on unbounded detuning and why reciprocity matters. A carrier with M ≥ 81m meets the 80% asymptotic test. The published [free-bound loss features](https://arxiv.org/pdf/2307.15917) do not supply this two-colour measurement.

Sections 5–6 give a finite-pulse example. **If** the calibrated response, damping, error, geometry and gas assumptions there hold, an 18.419 μs pulse at a 100 nK design point transfers over 73.3% to the addressed branch and retains over 70.9% of the input kinetic PSD under the fourth-moment condition. These numbers are conditional bounds. The [published optical model](https://arxiv.org/pdf/2508.18010) uses potassium-39 in its rovibrational calculation. Its predicted lines have not been treated as potassium-40 measurements.

Section 7 gives sharp bounds for recovering the one-way yield from one and two filtered round trips, including inhomogeneity within velocity bins. It specifies the independent assignment, density and velocity measurements still required. Section 8 discusses related results and what is new here. Expert review of originality and experimental applicability remains necessary.

## Reproduce

Use Python 3.9 or later in this directory. The program uses the standard library, one thread, rational arithmetic and rigorous enclosures. It reads no input files and uses no network.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare stdout with the supplied record, run the same command piped to `cmp - verification_output.txt`. A successful comparison prints nothing. The verifier checks the field envelope and witnesses, algebraic identities, numerical budgets and 12 deliberately invalid mutations. The workbook values are embedded after rounding. Source authentication, analytic reasoning and the experimental hypotheses are outside the automated checks.

## Public status check

On 30 December 2026 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008934/) was open and required experimental evidence. Searches of titles, bodies and comments in the public Physics Commons issue tracker returned no matching issues for [PC-8934](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-8934%22%20in%3Atitle%2Cbody%2Ccomments), [PC-08934](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-08934%22%20in%3Atitle%2Cbody%2Ccomments) or [PC-008934](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-008934%22%20in%3Atitle%2Cbody%2Ccomments). Search coverage is limited to indexed public work.
