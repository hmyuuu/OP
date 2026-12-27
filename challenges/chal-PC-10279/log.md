# Audit log · CHAL-0009 · PC-10279

28 December 2026, Asia/Taipei. This redacted activity summary records the public sources, actions and results of a Codex-assisted audit. No issue was submitted.

## Selection and source checks

1. Read the brief, then the public repository index and challenge form. Filtered out the named exclusions and topics assigned elsewhere. Screened Founding and Community material on quantum information, measurement and tomography. This was a targeted review.
2. Reproduced the local bound 3 for PC-1409 over all 729 deterministic assignments. Checked PC-90573 against [Bădescu and O'Donnell, Theorem 4.3](https://arxiv.org/pdf/1905.01542#page=14). Neither check produced a challenge.
3. Compared the numerical GHZ entry for PC-10279 with the related PC-1739 record. Checked the public page, JSON, and rendering condition at revision `23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23`. The stronger paper is in PC-10279's bibliography. The only numerical progress entry stops at 16 settings.
4. Read both versions of the 22-setting table, the corrected 16-setting paper and the journal erratum. Verified the white-noise coefficient, the absence of a factor of two in the measurement angles, and the implication from a full-correlation violation to failure of a model for all probabilities. Dates and page references are in [sources.md](sources.md).

## Duplicate and correction checks

Read-only searches of `OpenRSI-Foundation/physics-commons` on 28 December 2026 included open and closed issues. Both GitHub REST responses below returned `total_count=0` and `incomplete_results=false`. The searches had no state qualifier restricting them to one state.

| Query within the repository | All-state result |
|---|---:|
| [Problem number](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+is%3Aissue+%22PC-10279%22&state=all) | 0 |
| [Problem number and challenge marker](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+is%3Aissue+%22PC-10279%22+%22%5BChallenge%5D%22&state=all) | 0 |

The GitHub connector also returned no matches for `"PC-010279"`, `"PC-10279" in:title,body,comments` or `"GHZ" in:title label:type:challenge`. A separate search for PC-1739 found [solution #9068](https://github.com/OpenRSI-Foundation/physics-commons/issues/9068). It addresses the ordering of two states and uses a 16-setting GHZ inequality. It does not correct PC-10279. The pinned catalogue still contains the omission.

## Computation

- Used one thread with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. All computations were small and in memory.
- Verified matching SHA-256 digests for the two uncompressed supplemental files. Checked both full integer rows and local bounds against the script. For each reported quantum value, subtracting $`m^2\sum_j f_j X^j`$ from the supplemental polynomial gave zero remainder modulo the cyclotomic polynomial of order $2m$.
- Tested the signed-shift and Fourier bounds on three four-setting rows, $(3,1,0,-1)$, $(-3,5,0,-5)$ and $(1,0,0,0)$. Direct enumeration of all $2^{12}$ triples for each gave the same maxima of 36, 84 and 8.
- Ran `python3 -I -B -S verify_challenge.py` with Python 3.14.7. For 22 settings the code covered 4,194,304 sign words via 95,326 shift orbits. Rigorous bounds left 1,398 pairs for exact optimization over the third party. Both local maxima matched the supplement. The strict separation at $v=983/2000$ passed. See [verification_output.txt](verification_output.txt).
- The defect is a missed published improvement in the machine-readable numerical record. No claim is made to have determined the exact threshold.
