# PC-15480 · Bounded occurrence for constant-gap local Hamiltonians

**Partial Result** for [PC-015480, Constant-gap quantum PCP on bounded-degree local Hamiltonians](https://openrsi.foundation/openrsi-physics/commons/p/PC-015480/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main claim

[Theorem 1 and Corollary 2](proof.md) give a randomized reduction **from arbitrary interaction degree to bounded degree** for the average of local effects. For each fixed locality and fixed positive promise gap, the reduction preserves locality and at least half the promise gap. Every run respects the output degree cap. YES inputs always map to YES. NO inputs map to NO with probability at least 15/16.

Consequently the bounded-degree question and the general constant-gap quantum PCP conjecture in the same Hamiltonian convention are equivalent under bounded-error quantum instance reductions. Successful runs may return different instances. Section 6 shows how to compose reductions even when the first one succeeds with probability only 2/3.

**What remains open.** No unconditional reduction from QMA to either constant-gap problem is given. The constants can be very large. The argument gives neither an efficient witness encoder nor amplification from inverse-polynomial accuracy.

## Where to check the argument

| Location in [proof.md](proof.md) | Claim to inspect |
| --- | --- |
| Sections 2–3 | A single partition, computed from degrees and supports, approximates every input state's specified marginals by a mixture of states factoring between whole degree bands. The total error is bounded by charging each incidence across all shifts. |
| Sections 4–5 | One replica per band gives a common decoding channel. Independent samples and private replacements for overfull occurrences control every output state. The same random tape works with high probability for all matrices on the given supports. |
| Section 6 | The threshold and success-probability calculations use ordinary bounded-error decision preservation. |
| Section 7 | A family of Bell pairs forces energy loss at least 1/(16W) for every shift of the ideal width-W grid. This lower bound concerns that construction alone. |
| Section 8 and Appendix A | Prior work, followed by an explicit bounded-degree reduction to bipartite two-local effects, allowing one-site fields. The appendix uses rational real and imaginary matrix entries. |

The degree bound in Theorem 1 is exponential in the grid width. The output term and qubit counts are linear in the input term count at fixed parameters. The two-local step further shrinks the constant gap by a known positive factor.

## Reproduction

Run from the directory containing the four files with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To check the stdout bytes against [verification_output.txt](verification_output.txt), run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is deterministic, single-threaded and standalone. It uses only the Python standard library, integers, rational arithmetic and a rational enclosure of log 2. It reads no data files and makes no network calls. The ten lines marked `REJECT` are intentional. Each mutated calculation must fail its designated invariant. An unexpected pass, a different failure or a failed positive check terminates the run with an error.

The finite checks include Pauli reconstruction, a conditional-information stopping calculation, shifted grids with compressed multiplicities, all 1,024 tapes of a small repair example, a sparse coherent state on 25 qubits, moment word counts, Bell projector bounds, and the normalization and failure budgets. For the appendix, the script checks 480 parity identities and brackets a noncommuting example by exact symmetric elimination in a 64-dimensional sector. The other sectors are related by Pauli conjugation and mediator relabeling. The small exhaustive repair test deliberately uses a reduced cap so that rerouting occurs. The theorem's constants are checked separately.

These calculations test identities, bounds and failure modes. The general proof, including the quantifiers over all states and arbitrary input sizes, is analytical.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015480/) displayed open status when checked on 2026-12-30. Searches of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-15480](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-15480%22), [PC-015480](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-015480%22) and [PC-0015480](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-0015480%22) returned no matching issue. The public-record and literature checks cannot establish priority or substitute for independent review.
