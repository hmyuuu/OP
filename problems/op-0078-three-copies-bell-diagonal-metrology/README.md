# Solution for OP-0078 (#13161): Three copies are always enough for Bell-diagonal metrology

- **Proposal issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/13161
- **Claim:** full solution — Full solution (YES): proves that if g(rho^{\otimes n}) > 1 for any n then g(rho^{\otimes 3}) > 1 for every Bell-diagonal state rho, via supermultiplicative harmonic-mean reduction (Lemmas 1-4) and exact integer certification of 1,716 boxes (Lemma 5; 25/25 exact checks passed)
- **Verification:** `python3 -I -B verify_all.py` passes **25/25** exact checks (reproduced byte-for-byte in 15.58 s).
- **AI working time & harness:** ~19 min wall-clock in Claude Code (`claude-opus-5-6`, high reasoning) for proof derivation, exact verifier authoring, and negative controls; independent replay by orchestrator.
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
- **Files:** `proof.md`, `verify_all.py`, `verification_output.txt`, `trace.jsonl`
