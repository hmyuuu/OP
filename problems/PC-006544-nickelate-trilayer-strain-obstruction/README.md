# PC-6544 — Conditional geometric strain target, structural rotation obstruction, and electronic-structure gap for trilayer nickelate films

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6544
- **Claim:** Partial result (`partial result` — reproducible conditional analysis of trilayer Ruddlesden–Popper nickelate films; no ambient-pressure superconducting film transition is claimed)

## Summary

Using exact rational/interval arithmetic on the digitized figures of Puphal et al. (`arXiv:2610.38959v1`), Jiang et al. (`arXiv:2606.20941v1`), and Zhao & Botana (`arXiv:2412.04391v4`), we establish:

1. **Geometric strain target:** Mapping the bulk pressure benchmark (17.2–18.9 GPa) to in-plane area compression gives a screening window of roughly `-3.0%` to `-3.6%` (`a` in `3.702`–`3.730` Å), which is not reached by SLAO films near `-2.3%`.
2. **Structural obstruction:** Compression suppresses the density-wave transition in La4Ni3O10 films, but persistent inner-layer in-plane octahedral rotations (`I4/mcm`-like state) remain on SLAO rather than reaching the bulk superconducting `I4/mmm` symmetry; a conditional quartic screening bound remains strictly positive (`> 3.10`, or `> 1.17` with 5 meV / 1° allowance).
3. **Electronic-structure obstruction under pure compression:** At the M point, the 30 GPa mean level (`1.071`–`1.156` eV) and hopping (`0.722`–`0.840` eV) remain separated from the `-3%` compressed film box (`0.617`–`0.694` eV; `0.555`–`0.701` eV) by `> 0.376` eV in mean level, persisting up to a critical direct-diagonal correction cap of `0.225378308` eV.
4. **Scope:** Scientifically conditional screening bounds only; no ambient-pressure film transition or validated oxygen / La–Pr composition window is established.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`/`-OO`, includes 5 rejected negative controls and optional `--audit-pdfs` landmark check).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
