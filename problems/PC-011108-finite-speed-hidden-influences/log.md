# Research and Verification Log — PC-11108

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed the PC-11108 problem statement and primary sources (Bancal et al. Nature Physics 2012 / `arXiv:1110.3795`, Li et al. `arXiv:2608.05271`, Del Santo & Gisin `arXiv:2610.37854`).
2. Verified exact algebraic sum-of-probabilities certificates for $7 - S = 8I$ (CL + NS) and $9 - S = 2\sum m P_{ij}$ (NS alone), plus sharp extremizers $Q_{fg}$ with $S(Q_{fg}) = 5 + 2f + 2g$.
3. Proved global optimality of the tensor-product quantum maximum $`S_* \in (7.34814709889656282198, 7.34814709889656282200)`$ via Schur-complement reduction and exact integer Bernstein-basis positivity covers.
4. Constructed a two-orientation linear station geometry covering all unknown inertial frames and finite superluminal speeds, proved the sharp timing-mismatch bound ($421/60$ uniform grid threshold over 709 shifts/axis), and derived finite-sample Bernstein tail bounds with a 1,280-contrast coarse NS audit.
5. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits with code `1`.
