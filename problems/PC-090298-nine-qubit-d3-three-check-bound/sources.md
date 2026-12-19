# Sources · PC-90298

- **Proposal #2883:** https://github.com/OpenRSI-Foundation/physics-commons/issues/2883 — *Does a nine-qubit distance-three quantum code of dimension thirteen exist?*
- **Accepted partial result #3039 (Zhang & Cui):** https://github.com/OpenRSI-Foundation/physics-commons/issues/3039 — pinned proof at https://github.com/DelicateNorman/pc-90298/blob/094389c86c1f88bfaee99240137e0cca4705b9c4/submission/proof.md and `weights.json` at https://github.com/DelicateNorman/pc-90298/blob/094389c86c1f88bfaee99240137e0cca4705b9c4/submission/weights.json.
  - *Weight-table provenance:* After label conversion and sign convention, the scalar weight tables for rows 1, 4, 5, 6, and 12 in `verify_all.py` match `#3039`'s `weights.json` exactly. Row 9 uses a distinct certificate found here. Rows 2, 3, 7, 8, 10, and 11, both `h=2` exclusions, and the row-0 obstruction are new.
- **Anglès Munné & Huber (2026):** https://arxiv.org/pdf/2603.19901 — *SDP bounds on quantum codes: rational certificates*, Table 1 (unrestricted interval $12 \le K \le 13$).
- **Rigby, Olivier & Jarvis (2019):** https://arxiv.org/pdf/1907.04537 — *Heuristic construction of codeword stabilized codes*, §III.B and Table III (eight nine-vertex graph classes attaining $K=12$, none attaining $K=13$ in CWS search).
- **Yu, Chen, Lai & Oh (2008):** https://arxiv.org/pdf/0704.2122 — *Nonadditive quantum error-correcting code*, Eqs. (2), (6)–(7) (explicit pure `((9, 12, 3))_2` CWS code and its three scalar Pauli stabilizers).
