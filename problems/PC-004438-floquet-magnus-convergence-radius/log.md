# Verification and workflow log — PC-4438

- **Target:** PC-4438 (Radius of convergence of the Magnus expansion for periodically driven interacting lattice systems in the thermodynamic limit)
- **Solver workflow:** Single-threaded analytical proof + standalone Python 3 stdlib exact-rational / fixed-point integer verifier (`verify_all.py`) with negative control.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (37 lines, `All finite certificates PASS.`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (628 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
