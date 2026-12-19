# Verification and workflow log — PC-5700

- **Target:** PC-5700 (Exact equality of backbone and Fortuin–Kasteleyn three-point structure constants R_BB(g) = R_FK(g) along the tricritical 2D Potts branch)
- **Solver workflow:** Single-threaded analytical derivation + standalone Python 3 stdlib exact-arithmetic verifier (`verify_all.py`) with 4 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (15 lines, `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (450 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
