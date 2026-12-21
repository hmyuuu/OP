# PC-90498 — Partial Result (Sharp Triangular-Enclosure Bound for Regular Tetrahedra Sharing a Vertex)

- **Problem:** [PC-90498](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90498)
- **Claim:** `partial result` (proves the exact maximum is **20** for copies of the $60^\circ$ equilateral spherical triangle $T = T(1/2)$ admitting a triangular enclosure — even down to $T(0.5102)$ — derives quantitative forced vertex excursions $`> 0.238^\circ`$ for 21 pieces and $`> 0.581^\circ`$ for 22 pieces, and proves Theorem 2 local/nontriangular-tile obstructions; general unrestricted packings without an enclosure hypothesis remain open)

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Verifies the icosahedron, disk-perimeter closure checks (perimeters 4, 6, 8), all 7 pure vertex counts, inverse-chord-price bounds at $q = 0.5, 0.5102, 0.5249$, and both failing negative controls.

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
