# Sublinear qubit routing through one central qubit

**Suggested issue title**  
[New problem] Can a star route arbitrary qubit permutations in sublinear Hamiltonian time?

The [proposal](proposal.md) asks whether a hub shared by every interaction imposes a linear time cost even when all its couplings can run simultaneously. The [published article](https://doi.org/10.1103/7b1x-hjcy) explicitly leaves this open in [its final discussion paragraph](https://journals.aps.org/prxquantum/pdf/10.1103/7b1x-hjcy#page=16).

| File | Use |
| --- | --- |
| [Proposal](proposal.md) | The 12 fields of the [current issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) in order |
| [Sources](sources.md) | Journal verification, mathematical scope, searches and duplicate checks |
| [Activity record](log.md) | Redacted account of AI assistance and verification |
| [Finite verifier](verify_all.py) | Standalone Python, with no dependencies or data files |
| [Verification output](verification_output.txt) | Unedited standard output of the passing run |

Nothing was submitted. The Materials URL and contributor identity are blank. Both confirmation and both credit choices remain unchecked for human review. The trajectory refers to the local log, which would need to accompany any future submission.

## Reproduce

Use Python 3.8 or newer in the directory containing the six files.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -ISB verify_all.py > replay.txt
cmp replay.txt verification_output.txt
```

A normal run exits 0 if all positive certificates pass and every negative control fails for its expected reason. The command `python3 -ISB verify_all.py --reject hub` exits 1 because the leaves land correctly but the originally unknown hub qubit changes. The other independent failures are `leaf-link`, `ancilla`, `norm`, `duplicate`, `budget`, `orientation`, `phase`, `scalar` and `many-leaves`. Unexpected acceptance in this mode exits 2. A normal run raises an error if any negative test is accepted.

## What is certified

**Exact pulse identities.** The code represents a computational basis vector by its bit string, with the hub at bit zero. Durations are counted in units of $\pi/2$. For each tested SWAP or CNOT matrix $G$, integer and rational arithmetic verifies that $G$ is a real symmetric involution and $P=(I-G)/2$ is a nonzero orthogonal projector. The spectral theorem gives $e^{-i\pi P}=I-2P=G$. Thus the two pulse implementations below have no rounding errors.

- A hub SWAP uses the edge term $-S$ and the one-site term $I_0$, each of norm one. Their sum is $2P$ for $G=S$. Time $\pi/2$ implements $S$ exactly. Dropping the scalar term leaves $iS$, which the strict unitary check rejects.
- A CNOT uses one edge projector $P$ for time $\pi$. Fan-out applies the hub-controlled CNOT to several leaves. Fan-in applies several leaf-controlled CNOTs to the hub. Within either pulse the CNOTs commute, so their affine projectors commute and the exponential of the sum factors exactly. The checker verifies commutation for every basis input on two distinct edges sharing a hub. This covers any pair by renaming the leaves.

**Serial upper bound.** A cycle $(0,a_1,\ldots,a_k)$ is implemented by swapping the hub with $a_1,\ldots,a_k$ in that order. A cycle $(a_1,\ldots,a_k)$ on leaves uses the same list followed by $a_1$ again. Fixed points need no action. There are at most $\lfloor n/2\rfloor$ nontrivial leaf-only cycles. The total number of pulses is at most $n+\lfloor n/2\rfloor$.

Breadth-first search enumerates the graph of configurations joined by one hub SWAP. The verifier compares its distances with the constructive words for every permutation on one through seven leaves, including permutations moving the hub. Through five leaves it also replays every computational basis column for every destination order. For six and seven leaves the test uses the induced site permutation and the proved local identity. The diameter in the output is specific to serial SWAP words. It gives no time lower bound for simultaneous Hamiltonian controls.

**Overlapping interactions.** For a leaf pair with bits $a,b$ and a fully occupied hub with bit $h$, run fan-out, fan-in, fan-out, fan-in. The successive triples are

$$
(h,a,b)\to(h,a\oplus h,b\oplus h)\to
(h\oplus a\oplus b,a\oplus h,b\oplus h)\to
(h\oplus a\oplus b,b,a)\to(h,b,a).
$$

Both edges are active throughout each pulse. The verifier tests this exchange on disjoint pairs of leaves in succession for stars with 2, 4, 6, 8 and 10 leaves. It compares all output basis columns, including phases. Linearity extends the equality to every input state. These examples take linear time. Driving all four leaves in one such block instead of two pair blocks fails because it adds their total XOR to each leaf.

**Scope.** The checker accepts a finite family of pulses with analytically known propagators. Its interface is `verify(destination, pulses, budget)`. The destination at index $j$ is the output site of input $j$. Pulse triples give the kind, affected leaves and strength. The library supports unit strengths, with signs fixed by the pulse kind. A valid general protocol may use other controls. Deciding the asymptotic question requires a proof for the full model in the proposal.
