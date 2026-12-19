# Verification and workflow log — PC-2258

- **Target:** PC-2258 (Applicability of discrete local inherent-structure excitation levels to realistic glass-formers)
- **Solver workflow:** Single-threaded empirical audit of Zenodo 7117711 + analytical pinned-glass no-gap theorem + standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with negative control.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py` (offline embedded mode); stdout matched `verification_output.txt` on all 32 verification lines (with the expected offline-mode notice header). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (345 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
