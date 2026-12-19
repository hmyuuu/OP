# PC-90298 · Sharp $K = 12$ bound for full-support three-check nine-qubit codes

- **Problem:** [PC-90298](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90298) — *Does a nine-qubit distance-three quantum code of dimension thirteen exist?*
- **Status:** Partial result (builds beyond accepted [#3039](https://github.com/OpenRSI-Foundation/physics-commons/issues/3039), which excluded four independent commuting Pauli checks and left seven three-check patterns open)
- **Scope:** Unrestricted nine-qubit distance-three codes (no purity, additivity, or graph assumption). The unrestricted existence of a `((9, 13, 3))_2` code remains open.

## Headline results

- **Sharp subclass theorem ($K_{\max} = 12$):** Any nine-qubit distance-three quantum code admitting three independent scalar Pauli checks that collectively cover all nine qubits (or have a site of local binary rank 1) has dimension at most **12**. The Yu–Chen–Lai–Oh `((9, 12, 3))_2` CWS code realizes row 2 and attains this bound sharply.
- **Six newly eliminated patterns:** Eliminates 6 of the 7 three-check patterns left open by [#3039](https://github.com/OpenRSI-Foundation/physics-commons/issues/3039) — rows 7, 8, 10, 11 (four-error compression-rank bound), row 2 (eight-commuting-Pauli integer rounding: 13 vs. 15), and row 3 (noncommuting average + exact 12,288-coefficient two-projector PSD certificate giving certified lower bound $68337037/400000000 > 0$). Also certifies two two-check exclusions (`h=2` rows 5 and 6) and re-verifies all six earlier three-check exclusions.
- **Row-0 obstruction & barrier:** For the sole surviving three-check pattern (row 0, with one unused qubit and local rank 2 on the other eight), proves sector-dimension/projection restrictions, rules out invariance under both extra sector Paulis (`dimension bound 8`, defect max `0` on 1,752 labels), and supplies an exact rational scalar-relaxation witness (defect $13/16$, rounding sum $61/4$) explaining why scalar inequalities stop there.

*Provenance note:* As documented in [proof.md](proof.md) and [sources.md](sources.md), the scalar weight tables for the five previously excluded rows 1, 4, 5, 6, and 12 match the pinned [#3039 `weights.json`](https://github.com/DelicateNorman/pc-90298/blob/094389c86c1f88bfaee99240137e0cca4705b9c4/submission/weights.json) after label conversion and sign convention; row 9 uses a distinct certificate found here.

## Reproducing

Python 3.11+ standard library only (single-threaded):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
```

The output matches [verification_output.txt](verification_output.txt) byte for byte, confirms the Yu–Chen–Lai–Oh $K=12$ code across all 352 Paulis, and rejects the deliberately added 13th same-sector graph word (failing 13 errors). Running with `-O` exits immediately without skipping checks.

## Files

- [proof.md](proof.md) — full proofs, syndrome classification, row-3 PSD derivation, and row-0 obstruction
- [verify_all.py](verify_all.py) — standalone exact integer/`Fraction` verifier with embedded certificates
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened references and `#3039` weight-table provenance
- [log.md](log.md) — work log and audit refinements
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
