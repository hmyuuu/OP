# Verification and workflow log — PC-4813

- **Target:** PC-4813 (Physical Hamiltonians where sample-based diagonalization bypasses SCI level crossings)
- **Solver workflow:** Single-threaded construction, proof, and standalone Python 3 stdlib exact-arithmetic verifier (`verify_all.py`) with 2 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (36 lines, `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (337 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
