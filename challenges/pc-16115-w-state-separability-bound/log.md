# Log (redacted)

Date: 2026-12-28. One agent session. All computations were single-threaded.

1. Read the brief. Downloaded the public repository, the site data and all issues.
2. Removed the brief's exclusion list and problems with an existing challenge. Read the statements that carry numbers or formulas in quantum information, estimation, measurement and control.
3. Checked and dropped other candidates. Examples:
   - PC-14206 (ontological overlap): 0.69, 2/d and 0.15% all match arXiv:1412.6213 and arXiv:1609.01558.
   - PC-15097 (two-Pauli channel): the antidegradable range 1/6 ≤ p ≤ 1/2 is correct.
   - PC-15823 (process fidelity): the linear bound was re-derived and is correct.
   - PC-90332 (Gaussian heralding): probability 0.81 and error √(47/1728) are correct.
   - PC-5965 (superradiant sensing): the coefficient 0.41 was not found in the text of the two sources opened. Not pursued.
4. PC-16115: re-derived the product-qubit extension of the W bound. It is correct.
5. Computed W-state thresholds with a numerical witness search. Results for κ: 1.99999 (m = 2), 1.73203 (m = 3), 1.63298 (m = 4), 1.58100 (m = 5). These match √(2m/(m−1)).
6. Found the closed-form witness and the proof for all m.
7. Found the published four-qubit value 0.0926 in Table 1 of arXiv:2210.10054, a source of the card. Found 0.093 in arXiv:2112.08055.
8. Looked for the original papers. PRA 101, 012308: abstract only. QIP 21, 76: publisher error.
9. A numerical search for the four-qubit Dicke state with two excitations gave κ ≈ 1.5, or ε ≈ 0.0857. No proof was found. The draft does not use this number.
10. Wrote `verify_challenge.py`. First run passed. Then removed a needless guard against `-O` and moved one test vector closer to the witness's zero. The second run passed with exit code 0.
11. Repeated the duplicate search and fetched the card again. The sentence is still live and unreported.

Nothing was posted online.
