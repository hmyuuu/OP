# Verification and workflow log — PC-1466

- **Target:** PC-1466 (Local monopole fluctuations in projected kagome Dirac spin-liquid wave functions)
- **Solver workflow:** Single-threaded analytical proof, integer-bounded large-torus variance certification ($N = 48, 108, 192$), exact complete spin sums ($N = 12, 18$), and 24-chain 48-site VMC in standalone Python 3 stdlib (`verify_all.py`) with negative control.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (41 lines). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (439 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
