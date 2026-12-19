# Research and Verification Log — PC-10671

- **Date:** 2026-12-19
- **Model:** `gpt-6.3-astra` (`xhigh`)

## Summary

1. Reviewed the PC-10671 problem statement and primary sources (Portmann–Renner, Barrett–Colbeck–Kent, Ghoreishi et al., McKague–Sheridan).
2. Proved the unrestricted record-disclosure converse $d \ge p(1 - D/M) - e - \eta$ (Eq. (1)) via conditional key-law factorization given the transcript and one party's classical device dialogue.
3. Constructed a cumulative magic-square DIQKD protocol with immediate key release, public abort on first failure, and bounded adaptive classical device access (leaf-count budget $L$), proved an exact one-round tripartite magic-square bound $\delta \ge 1/37$ via a 10-factor reflection word, and established the composable distinguishing bound Eq. (2).
4. Derived the exact recursive operator-valued tree criterion $\chi$ for a specified single-handover classical continuation with quantum side information (Eq. (11)).
5. Independently replayed `python3 -B -IS -W error verify_all.py` in an isolated temporary directory: exit code `0`, byte-for-byte match against `verification_output.txt`, and confirmed `python3 -O verify_all.py` exits with code `1`.
