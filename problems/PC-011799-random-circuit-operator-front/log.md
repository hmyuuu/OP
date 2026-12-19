# Verification and workflow log — PC-11799

- **Target:** PC-11799 (Operator-norm propagation in one-dimensional Haar random circuits)
- **Solver workflow:** Single-threaded analytic derivation + standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with 2 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (12 lines, all `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (665 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
