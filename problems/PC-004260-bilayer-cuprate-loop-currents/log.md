# Verification and workflow log — PC-4260

- **Target:** PC-4260 (Consistent CuO5-pyramid loop-current model for tilted intra-unit-cell magnetism in bilayer cuprates)
- **Solver workflow:** Single-threaded analytical construction, higher-harmonic obstruction proof, buckling analysis, and standalone Python 3 stdlib exact/interval verifier (`verify_all.py`) with 2 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (67 lines, `PASS all checks`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (261 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
