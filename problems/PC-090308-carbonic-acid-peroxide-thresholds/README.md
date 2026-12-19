# PC-90308 — Connected H-Transfer Threshold at m/z 62 (12.561059 eV) and Exact Coproduct/Profile Bounds on Peroxide Pathways

**Partial result** for [PC-90308](https://github.com/OpenRSI-Foundation/physics-commons/issues/2214) (Physics Commons).

## Headline result

For the proposed four-peak appearance-energy test (`m/z = 62, 78, 112, 46`) in `#2214`, we establish a connected ab initio rearrangement route for `m/z 62` and exact thermodynamic/profile constraints on the other three peaks:

1. **Connected intramolecular H-transfer route for `m/z 62`:** Starting from neutral *cis,cis*-carbonic acid ($(a, b) = (1, 1)$, zero additional waters), ionization to the doublet parent `P` (`10.888142 eV`) followed by four-center O2 $\to$-O1 hydrogen transfer over doublet saddle `S` (`-2202.8 cm⁻¹`) to *cis,trans*- $`[\mathrm{H_2CO_3}]^{+\bullet}`$ `Q` (`10.885102 eV`) gives electronic threshold **`12.561059 eV`** (residual `+0.161059 eV` inside the allowed `12.1–12.7 eV` window; downhill mode-following branches connect `S` to `P` within `0.0003272 Å` and to `Q`).
2. **Exact bounds on published `m/z 78` peroxide profiles:** Under closed rounding ($\pm 0.0005\text{ eV}$) of Dias et al. (`doi:10.1021/jacs.6c07627`, Table S1), all 16 published second saddles (`n = 0..15` extra waters) exceed the `10.5–11.1 eV` window; the bare O–O candidate costs `13.604 eV` before precursor adjustment.
3. **Coproduct-energy bounds for `m/z 112` and `m/z 46`:** Computing exact minimum neutral coproduct energies over arbitrary cluster sizes and all 89 nominal C/H/O formulas shows `m/z 112` requires at least `4.964 eV` of stabilization for $`\mathrm{CH_4O_6^+}`$ under the reference conditions, and excludes two bare $`\mathrm{CH_2O_2^+}`$ minima for `m/z 46` across the specified final inventories and precursors.

Finding matching connected routes for `m/z 78, 112, 46` remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact stationary energies, gradient/mode diagnostics, downhill mode-following branches, closed rounding intervals for all 16 Dias et al. water-cluster profiles, exact minimum neutral coproduct energy LP/enumeration across all 89 nominal C/H/O formulas, and negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof and electronic-structure tables
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`274` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
