# Verification and workflow log — PC-5459

- **Target:** PC-5459 (Dopant localization versus diffusive delocalization below the Néel transition in the 2D square-lattice Ising t–J_z model)
- **Solver workflow:** Single-threaded analytical derivation + standalone Python 3 stdlib exact-arithmetic verifier (`verify_all.py`) with 2 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (11 lines, `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors; `SHA256SUMS` sealed and `check_entry.py` passed.
