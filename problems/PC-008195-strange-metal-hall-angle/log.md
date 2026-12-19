# Verification and workflow log — PC-8195

- **Target:** PC-8195 (A quadratic inverse Hall angle in a microscopic Yukawa–SYK model at finite temperature)
- **Solver workflow:** Single-threaded analytical construction, $C^1$ weak-coupling continuation proof, and standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with 3 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (20 lines, `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors; `SHA256SUMS` sealed and `check_entry.py` passed.
