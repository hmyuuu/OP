# PC-8798 · Recoil dependence in lattice B → π and Bₛ → K form factors

**Partial Result** for [Physics Commons PC-008798](https://openrsi.foundation/openrsi-physics/commons/p/PC-008798/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

Allowing an arbitrary constant matching factor for each of the temporal and spatial currents still leaves a shape discrepancy. The test uses published physical-limit values with their correlations. It requires no shared curve parametrization. The Fermilab/MILC values themselves come from published BCL fits.

| Comparison | Tested q² values in GeV² | Minimum quadratic discrepancy | Lower bound allowing table rounding |
|---|---|---:|---:|
| Fermilab/MILC vs JLQCD, pion | 19.15, 26.40 | 10.82–10.826 | 8.60 |
| Fermilab/MILC vs RBC/UKQCD 2023, kaon | 20.8, 23.4 | 19.15–19.157 | 17.00 |

Under the fixed Gaussian summary model these bounds use two and three coordinates respectively. The kaon test stays inside the high-q² region and uses no invented vector datum at 20.8. A second pion test ending at 23.65 also rejects constant matching at the 2.5% level in this model.

[The analysis](proof.md) derives a lower limit on the size of a temporal correction and a necessary response to an omitted vector pole for polynomial-reproducing fits. It also compares three-source fits with a recoil-dependent shift allowed on one source. For kaons, the conditional uncertainty sets for f₀(20.8) fall in **[0.5745, 0.6266] or [0.6462, 0.7199]** depending on where that shift is allowed. These are sensitivity results for a stated model family. They do not define a model-independent lattice average.

The microscopic origin remains open. Published summaries cannot determine whether an apparent bias comes from the continuum and mass extrapolation, recoil-dependent current matching, correlation estimates or another part of the analysis.

## Reproduce

Run in this directory with Python 3.10 or later, using only the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The [verifier](verify_all.py) is single-threaded, offline and self-contained. It uses exact rational arithmetic, validated square-root and conformal-variable enclosures, continuous gain bounds and eight negative controls. Compare stdout with [verification_output.txt](verification_output.txt). The final line starts with `PASS`. The program evaluates its embedded tables without opening any data file.

[proof.md](proof.md) gives primary sources, assumptions, mathematical proofs, conditional fit examples and limitations. The transcript includes predicted values and conditional covariance matrices. The local rounding bounds apply to the specified tests. Joint fits use the nominal rationalized tables.

## Scope of the source check

The live card was open when checked on 2026-12-30. Public [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) searched by title, body and comments under PC-8798, PC-08798 and PC-008798 returned no matches. A search cannot establish priority. No online submission was made.
