# Verification and workflow log — PC-10357

- **Target:** PC-10357 (Equal-time roughness at the multidimensional inviscid Burgers–KPZ fixed point)
- **Solver workflow:** Single-threaded analytic derivation + standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with 2 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (10 lines, all `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (419 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
