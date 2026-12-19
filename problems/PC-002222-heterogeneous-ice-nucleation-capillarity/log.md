# Verification and workflow log — PC-2222

- **Target:** PC-2222 (Validity of classical nucleation theory contact-angle scaling on chemically active surfaces)
- **Solver workflow:** Single-threaded capillarity proofs + reanalysis of `arXiv:1611.06266` + standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with 3 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (32 lines, `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors; `SHA256SUMS` sealed and `check_entry.py` passed.
