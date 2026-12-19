# Verification and workflow log — PC-6114

- **Target:** PC-6114 (Scaling normalizing-flow Boltzmann generators to large particle numbers in deeply supercooled liquids)
- **Solver workflow:** Single-threaded analytic derivation + standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with 3 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (15 lines, all `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (636+ math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
