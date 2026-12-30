# PC-91211: Disproof that UDP implies UDA for Pauli measurement schemes for all n >= 8

Promoted from staged `OP-0037` (proposal #10881).

## Revision (2026-12-30, crediting `@yuema137`)
Following review feedback from `@yuema137` on issue #11451 (noting that the original §4 lift had rank 256 rather than full rank $2^n$ for $n > 8$ and providing a full-rank witness), §0 and §4 of `proof.md` and `verify_all.py` have been updated to the full-rank extension scheme $S_n = \{I_{2^n}\} \cup ((S_8 \setminus \{I_8\}) \otimes \mathcal{P}_{n-8})$ of size $|S_n| = 57\,792 \cdot 4^{n-8} + 1$ ($231\,169$ at $n = 9$), paired with `@yuema137`'s full-rank witness $\sigma' \ge I_{2^n}/(4096 \cdot 2^{n-8}) > 0$.

## Reproducibility
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```
