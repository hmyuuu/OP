# PC-13357 · One-message arguments from a robust Fourier-weight test

**Partial Result** for [Physics Commons PC-013357](https://openrsi.foundation/openrsi-physics/commons/p/PC-013357/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Theorem 1 in the proof](proof.md#1-result-and-scope) gives a one-message QROM argument for a family of local Hamiltonian problems. A polynomial-time prover uses **one copy** of a low-energy state. The message has length polynomial in $\log(n+\lambda+2)$, with independent instance length $n$ and security parameter $\lambda$. The verifier takes polynomial time. Soundness is for fixed NO instances against polynomial-query provers with arbitrary computation and no oracle-dependent advice.

For example, take constant-locality Pauli terms using only $I,X,Z$, with bounded total absolute weight incident to each site. On $m$ sites normalize the total absolute coefficient weight to at most $m$ and require an energy gap of at least $m/\operatorname{polylog}(2+n)$. The theorem allows the slightly larger class specified in §1. It gives negligible errors for witnesses in the low-energy spectral subspace, and explains a constant-gap convention for a QMA energy verifier. The large-instance protocol uses a classical message. The small-instance branch sends the original quantum witness when it already fits the communication bound. The polynomial exponents are large.

**What remains open.** The proof does not give a construction for every QMA language. Ordinary inverse-polynomial relative gaps fall outside the guarantee. Section 7 exhibits the failure of the needed neighborhood overlap estimate at small gap. A witness-preserving reduction to the tests in Theorem 2 would suffice. No such reduction or quantum PCP conjecture is assumed.

## Proof guide

The key issue is that a short proof of correct classical computation cannot by itself check a long list of claims about a random oracle. A verifier can afford to sample only a few of them.

| Part of [proof.md](proof.md) | What it establishes |
| --- | --- |
| §2 | A local projection estimate and a moment expansion give the required exponentially small overlap and high completeness with one witness. |
| §§3–4 | Folded evaluations use a near-linear number of segments. Each auxiliary answer is one field element, so a few wrong answers change the redundancy in a controlled set of directions. The two coherent decoding steps still work. |
| §5 | The enlarged list bound and a Fourier cutoff yield soundness even for pairs consistent with slightly corrupted answers. |
| §6 | A classical assignment tester checks the oracle-free part. Sampling checks the oracle records. A compressed random-oracle argument transfers the resulting guarantee to one Merkle root and a short set of openings. |

The new argument builds directly on the trine measurement, coherent sampler and cutoff method in [Classical Verification of Quantum Computation without Structure, §§4–6](https://arxiv.org/pdf/2612.25138v2). Section 1 of the proof distinguishes those ingredients from the changes made here.

## Reproduction

Run in the directory containing the four files with Python 3.10 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

To check byte equality with the [saved stdout](verification_output.txt), run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) uses exact integers, rational numbers and finite fields. It is deterministic, single-threaded and offline, with no third-party libraries. The ten lines marked **EXPECTED FAIL** are deliberate mutations. Each must fail at its designated invariant. An unexpected pass or a different failure stops the script with an error.

The checks include all one-bit coordinate-oracle tables for a trine block, small perturbed syndromes, translated redundancy error sets, recording-oracle identities, tiny Merkle transitions and inequalities at several parameter scales. These are finite checks of the derivation. The general security proof, asymptotics and use of the classical assignment tester require mathematical review.

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013357/) was marked open. Searches of the public issue tracker across titles, bodies and comments returned no matching issues under [PC-13357](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-13357%22+in%3Atitle%2Cbody%2Ccomments), [PC-013357](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-013357%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0013357](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-0013357%22+in%3Atitle%2Cbody%2Ccomments). This records a search result and does not establish priority.

## Literature

The following sources put the result in context.

- [Probabilistically Checking Quantum Proofs, with Interaction](https://arxiv.org/pdf/2606.09588#page=5), Theorem 1.1 and Definition 8.5, gives a QMA qIOP with polynomial communication and polylogarithmic round and query counts. The verifier returns portions of the quantum witness to the prover.
- [Succinct Arguments for QMA in the Quantum Random Oracle Model](https://arxiv.org/pdf/2609.37429#page=56), Theorems 1–2 and Construction 8.2, obtains succinct communication under public-query soundness. Step 3(b)(ii), parts B–H, sends the query locations to the prover, obtains openings, and returns registers for the update. Revealing query locations does not eliminate those transmissions.
- [On Removing Interaction from Quantum Proofs](https://arxiv.org/abs/2609.38387) states in its abstract that generic Fiat–Shamir-like compilers with sufficiently small errors in the QROM would imply QMA = BQP. The [problem record](https://openrsi.foundation/openrsi-physics/commons/p/PC-013357/) identifies the straightline setting for Ξ-protocols. The universality and straightline hypotheses limit the implication. It leaves room for a construction tailored to a particular verifier.
- [Classical Verification of Quantum Computation without Structure](https://arxiv.org/pdf/2612.25138#page=82), Protocol 5 and Theorem 9.2, gives a classical one-message QROM argument for QMA using polynomially many independent witness copies. The message includes a code message and its oracle-derived bit string. The theorem takes instance length at most the security parameter. This does not establish the requested communication bound with independent parameters.
- The research draft [Classical Verification of Quantum Computation in the Random Oracle Model](https://hexagonmath.org/pdf/2612.03011v3#page=3), Theorem 2 and §1.2, also gives a classical one-message approach via codewords. It explicitly leaves succinctness and a single unknown witness unresolved.
