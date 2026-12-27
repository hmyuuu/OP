# CHAL-0019 audit log

28 December 2026, Asia/Taipei. This is a selected record of the AI-assisted audit. It contains public evidence and reproducible checks. No private conversation export is included.

## Screening

Read BRIEF.md first. Applied its cumulative exclusions before selecting cards. Screened Founding and Community entries for quantum information, measurement and tomography. Kept estimation, metrology and control outside the audit. The [catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) reported a generation time of 2026-12-24T09:56:37Z. Used full statements and the best-known-result field for candidate checks.

| Check | Outcome |
|---|---|
| PC-1409, three-qutrit Bell functional | Enumerating all 729 deterministic assignments recovered the local bound 3. |
| PC-11819, biased trines | The signs agree with [Eqs. (10a)–(10c)](https://arxiv.org/pdf/2008.10100v2#page=5). |
| PC-10978, projective simulation with an ancilla | [Table II](https://arxiv.org/pdf/2511.04446#page=10) gives the two quoted numerical upper bounds. |
| PC-90162, classical shadows | Direct Pauli enumeration matched the stated Clifford benchmark at 8, 9 and 10 qubits. |
| PC-90307, quantum state exclusion | The two stated formulas disagree even on the card's noncommuting full-rank benchmark. |

## Verification and scope

1. Located the disputed equality in the catalog. Checked the full-rank domain, the sign in both operator inequalities and the order of the two optimizations in the [first PDF](https://arxiv.org/pdf/2309.03723v2#page=27).
2. Tested a three-state qubit example with two swapped diagonal states. The SDP and the weighted problem have different exact values. [README.md](README.md) gives the two-sided calculation.
3. Checked the [second PDF](https://arxiv.org/pdf/2407.13728v4#page=14) and found the same equality. Checked the source dates against the version histories and publication records. The browser could not render the live problem page, so a direct read-only request verified that the HTML still contains the equality.
4. Repeated the comparison on the card's noisy trine. Matching feasible and dual certificates give the SDP value. A feasible trial for every weight vector gives a strictly smaller ceiling for the second expression. The uniform-weight case tests the quasiconvexity claim directly.
5. Searched GitHub across open and closed issues and inspected the matching threads. The [source notes](sources.md) document the queries and matches.
6. Ran [verify_challenge.py](verify_challenge.py) locally with one thread and captured [verification_output.txt](verification_output.txt). All decisions use exact comparisons. No hidden test, answer key, gated package or third-party checker was needed.

The issue draft asks for a correction to one equality. No public issue was created and no external message was sent.
