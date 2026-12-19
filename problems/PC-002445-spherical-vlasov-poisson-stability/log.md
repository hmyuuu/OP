# Verification and workflow log — PC-2445

- **Target:** PC-2445 (Rigorous existence of exponentially growing linear modes for non-monotone gravitational Vlasov–Poisson equilibria)
- **Solver workflow:** Single-threaded analytical disproof + standalone Python 3 stdlib exact-arithmetic verifier (`verify_all.py`) with 3 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (11 lines, `All exact checks passed.`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors; `SHA256SUMS` sealed and `check_entry.py` passed.
