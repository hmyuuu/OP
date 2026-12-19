# Verification and workflow log — PC-2607

- **Target:** PC-2607 (Anomalously high low-temperature fragility of supercooled liquids under SWAP dynamics below T*swap)
- **Solver workflow:** Single-threaded PDF coordinate extraction/audit, interpolation-free fragility proofs, and standalone Python 3 stdlib exact-rational verifier (`verify_all.py`) with 3 negative controls.
- **Independent replay:** Copied `verify_all.py` into an isolated `/tmp` directory and executed `python3 -B -IS -W error verify_all.py`; stdout matched `verification_output.txt` byte-for-byte (68 lines, `PASS`). Confirmed `python3 -O verify_all.py` exits with code 1.
- **Formatting & integrity checks:** GFM math check passed with 0 errors (180 math blocks in `proof.md`); `SHA256SUMS` sealed and `check_entry.py` passed.
