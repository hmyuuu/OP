# PC-13359: Direct compilation of the Sun–Vidick QMA oracle proof for a classical verifier

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-13359
- **Status:** Complete solution (`full solution` — direct classical-verifier compiler for the Sun–Vidick local CSS block and proximity tests from oblivious state preparation and collapsing hashes, without quantum homomorphic encryption)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Direct classical-verifier compiler without QHE (Main Theorem):** Assuming post-quantum oblivious state preparation (OSP) and collapsing hash functions, we compile the Sun–Vidick QMA oracle proof (`arXiv:2606.09588`, §§8–10) directly into a plain-model interactive argument with a fully classical verifier, communication $\le p(\lambda, \log(2+n))$, and verifier runtime $\le (1+n)p(\lambda, \log(2+n))$ for a fixed polynomial independent of witness size and QMA verification time. Honest provers run in QPT given polynomially many copies of a valid witness, with negligible completeness and computational soundness errors.
2. **Batched constant-gap and original-order variants:** The main batched protocol reveals the measured physical word early, checks all prefix/suffix checkpoints with a single sampled parity row using at most $2w$ bit queries, and achieves a constant soundness gap; a second variant (§4) preserves Sun–Vidick's original block order and three test branches.
3. **Functional weakening of QHE:** QHE implies OSP via a small homomorphic EPR measurement, whereas OSP is already known from plain trapdoor claw-free functions (Bartusek–Khurana `arXiv:2411.04234`). No homomorphic evaluation is used (a functional weakening; no strict cryptographic separation is claimed).

## Files

- `proof.md` — Full compiler specification, soundness proof (batched and original-order variants), assumption comparison, and scope.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier covering CSS logical decoding, 1,048,576 word-pair checks, operator Parseval identities, 16 two-qubit Pauli rules, and 5 negative controls.
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
