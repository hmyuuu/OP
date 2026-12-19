# PC-4260 — Conserved CuO5-pyramid bilayer loop-current model for detwinned YBCO6.6

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-4260
- **Field:** Condensed matter physics / magnetism / neutron scattering
- **Claim:** Complete solution (**Yes** — constructs an explicit periodic, locally conserved, zero-transport-current bilayer $\mathrm{CuO}_5$ loop-current pattern reproducing all eight digitized detwinned polarized neutron intensities at $(1,0,0), (0,1,0), (1,0,1), (0,1,1)$ in the ideal single-twin model, achieving the provably optimal minimax discrepancy `1.07%` (`0.01067`) at the reported 94:6 twin ratio, surviving basal-oxygen buckling, and proving a sharp higher-harmonic obstruction for infinitely thin straight bonds that is resolved by a finite-width orbital profile)

## Main result

On the orthorhombic bilayer $\mathrm{CuO}_5$ square-pyramid lattice of $`\mathrm{YBa}_2\mathrm{Cu}_3\mathrm{O}_{6.6}`$ ($`(a,b,c) = (3.82, 3.87, 11.7)\,\text{\AA}`$, bilayer separation $0.28c$, apical height $0.20c$), spanning all 18 periodic zero-net-transport current modes (using only closed Cu–O–O triangles with separate zero transport per layer and zero net cell dipole):

1. **Exact single-twin interpolation & provably optimal 94:6 twin fit:** Reproduces all eight digitized $X, Y$ magnetic intensities at $100, 010, 101, 011$ from Mangin-Thro–Li–Sidis–Bourges (PRL 118, 097003, Fig. 3) in the ideal single-twin model (`0` error), and attains the provably smallest possible maximum absolute discrepancy `0.01066961` (`1.07%` of $X_{100}$) under the reported 94:6 incoherent twin mixing. Predicts all $Z$-channel intensities (giving $\sqrt{Z/Y} = 0.678$, projected tilt $34.1^\circ$ at $100$) and negative- $L$ asymmetries.
2. **Higher-harmonic obstruction for thin bonds & finite-width resolution:** Proves that infinitely thin straight bonds force $`Y_{200}/X_{100} \ge 0.15248371`$ and $`X_{102}/X_{100} \ge 0.20788826`$ from the measured $L=0$ anisotropy and geometry alone. With a common finite-width orbital profile ($\lambda = 2$), the fit is preserved while $`X_{200}/X_{100} < 0.004`$ and every $|L| \ge 2$ intensity on both rods is $`< 0.005`$ (with an axial-null variant also extinguishing $00L$).
3. **Buckling stability:** Proves analytically and verifies numerically (for basal-oxygen buckling fractions $-3/200, -3/250$) that the fit survives small symmetric basal-oxygen buckling.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational + outward interval arithmetic, rejects `-O`): verifies all harmonic and $L$-identities across all 18 periodic basis currents, exact single-twin and 94:6 minimax fits, thin-bond lower bounds, direct bond-by-bond Fourier & neutron polarization projections, buckling tests, and rejects 2 negative controls (broken bond rejected by Kirchhoff test; conserved planar control rejected by tilt test).

## Contents

- [proof.md](proof.md) — Self-contained derivation, full current table, higher-harmonic theorem, and buckling analysis
- [verify_all.py](verify_all.py) — Standalone exact/interval verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature and experimental digitization references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files
