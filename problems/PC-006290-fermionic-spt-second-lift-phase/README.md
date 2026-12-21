# PC-6290 — Second-lift variation formula, lower-skeletal continuum evaluations, and antiunitary narrowing for (3+1)D Kitaev-chain fSPTs

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6290
- **Claim:** Partial result (`partial result` — proves the general second-lift variation formula, continuum evaluations on 2- and 3-skeletal backgrounds, $\mathbb{RP}^4$ antiunitary narrowing, and documents a local projector-order discrepancy in `arXiv:2512.25069`; the absolute microscopic phase and full 4D lattice-equivalence proof remain open)

## Summary

1. **General second-lift variation formula:** Proves that changing the fermionic tangential lift twice produces a sign determined by $n_2$ and the two lift changes, including on unorientable manifolds.
2. **Continuum evaluations & antiunitary narrowing:** Determines the full sign on backgrounds factoring through a 2-complex and the squared phase on a 3-complex; on $\mathbb{RP}^4$ narrows the $\mathrm{Pin}^+$ antiunitary response to four odd powers of the Brown invariant (fixing its fourth power), and reduces time reversal with an extra unitary $\mathbb{Z}_2$ to two projective-space values.
3. **Microscopic dimer check & source discrepancy:** Documents that reading the six projector orders literally in `arXiv:2512.25069` gives the wrong parity in 24 of 64 untwisted local configurations, while reversing one pair restores the parity rule in all 256 cases.

## Reproducing

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library exact-integer verifier (checks superhexagon paths, split-group obstruction, both negative controls, and rejects `-O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [sources.md](sources.md)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)
