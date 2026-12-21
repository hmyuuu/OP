# PC-14334: Delegating quantum computation under assumptions weaker than one-way functions without quantum PCP

- [Physics Commons problem PC-14334](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14334)
- **Submission** [Physics Commons #3794](https://github.com/OpenRSI-Foundation/physics-commons/issues/3794), full solution with an alternative proof and an explicit honest-prover preparation guarantee.
- **Verification** In the submission directory, `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte. Running with `-O` exits nonzero by design.

## Result

Assume succinct computationally swap-binding quantum state commitments (QSCs). Every QMA promise problem admits a plain-model interactive quantum argument with negligible completeness and soundness errors. Total communication and verifier quantum work are each bounded by $`\mathrm{poly}(\lambda)\,\mathrm{polylog}(n+2)`$. Classical verification takes polynomial time. The binding and soundness assumptions use matching polynomial-size quantum adversaries with quantum advice and instance lengths polynomially bounded in $`\lambda`$.

[Gunn, Ju, Ma and Zhandry](https://arxiv.org/abs/2210.05138) obtain succinct QSCs from one-time quantum encryption with short classical keys, which in turn follows from pseudorandom unitaries. No one-way function, random oracle or quantum PCP conjecture is required. The result gives no unconditional separation from one-way functions.

## Comparison with accepted issue #2856

Bo Chen’s [accepted #2856](https://github.com/OpenRSI-Foundation/physics-commons/issues/2856) already gives the theorem, the delegation application and the protocol at these asymptotic costs. Both protocols commit to CSS blocks before the basis choice, return one block root at a time for a fresh report root, and end on a point, parity-row or final classical proximity check. Both proofs compare neighboring checkpoints on unchanged trees, excluding the returned block, and telescope the resulting bounds. See [Chen’s pinned proof](https://github.com/bochencs/pc14334-succinct-qma-argument-swap-binding-qsc/blob/c5fb3028702dd9ab6ae0a174bec0e67d028a2e48/PROOF.md) and [our comparison](proof.md#comparison-with-accepted-physics-commons-issue-2856).

The contributions of #3794 are in the preparation guarantee and the soundness proof.

1. **Original witnesses (§1).** Chen assumes copies of an exact satisfying witness for the reduced relation, with perfect completeness in the ideal circuit model. Here the honest prover builds amplified circuit histories from polynomially many copies of a good witness for the original QMA verifier. For BQP decisions the prover prepares everything from the public instance and circuit. No witness is supplied. Completeness error is negligible.
2. **Effect-based repair (§§3 and 5).** Chen uses binary projectors, a private bit guess in the readout and a separate workspace check. Here an arbitrary efficient binary experiment defines the score, with fresh work. Repair preserves its expectation up to a chosen loss after an independent projective measurement with up to three outcomes. The readout records invalid, valid zero or valid one directly.
3. **One extraction per iteration (§4).** Chen archives all newly reached nodes on a direct win and compares hybrids indexed by node across the run. Here a successful test with a missing protected leaf adds one node, the first missing node on one requested path. The swap comparison ends after that repair and one score evaluation. For requests that miss the challenged node, Chen already specifies an identity oracle program. We explicitly execute the requested check outside the oracle under the complementary coherent control. Requests reaching the node use the validity-gated oracle.

## Verification scope

The finite checks below support the identities and parameter bounds used in [the proof](proof.md). Both paths in the guarded-gate example pass through the tested parent. The case of a path missing the challenged node is justified analytically in §4. The asymptotic security reduction and the honest preparation argument require mathematical review.

## Files in the submission repository

- `proof.md` — Protocol, comparison with #2856, honest preparation, repair and extraction lemmas, soundness proof, and parameter budget.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier checking 273 repair tails / 768 estimator histories, 65,536 CSS logical measurement effect entries, 1,024 guarded-gate columns, exact soundness-loss inequalities ($`43981002146955/36028797018963968 < 1/4`$ at $`h=1/128`$), and 3 negative controls.
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Pinned sources for the comparison and primary literature.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.
