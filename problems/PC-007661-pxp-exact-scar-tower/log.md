# Verification and workflow log — PC-7661

- **Target:** PC-7661 (Convergence of the iterative Hermitian PXP scar deformation)
- **Solver workflow:** Single-threaded analytical construction, $O(k^3 9^{-k})$ interaction-norm proof, all-orders residual-generation proof, and standalone Python 3 stdlib exact-arithmetic verifier (`verify_all.py`) with 2 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (31 lines, `PASS`, covering all even rings through $N = 24$). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors; `SHA256SUMS` sealed and `check_entry.py` passed.
