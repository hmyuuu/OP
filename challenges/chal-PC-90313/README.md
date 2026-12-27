# PC-90313 · Distributed compression of pure-state ensembles

**The classical rate benchmark is missing a product-state hypothesis.** Two equiprobable Bell signals have identical local density matrices. Testing those matrices for collinearity admits the rate pair $(0,1)$, even though Alice must send at least half a qubit per signal. For a code at Alice’s rate zero, the average squared fidelity tends to zero.

[The draft](challenge.md) proposes a one-sentence repair to “Best known result” and proves the bound for arbitrary block lengths. It leaves the general compression question and the accepted solution alone.

## Reproduce the check

From this directory, using Python 3.9 or newer, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IB verify_challenge.py | diff -u verification_output.txt -
```

An empty diff means the run matches the saved output. The [verifier](verify_challenge.py) uses standard-library rational and integer arithmetic without network access. It checks the marginals, the average entropies, the disputed rate pair and all four two-copy sign words. For the last check, each party applies a Hadamard on its second qubit, then a controlled X from the second to the first. Sending the first pair preserves both labels in orthogonal Bell states. The decoder can read them and prepare the original two pairs. This achieves $(1/2,1/2)$ exactly.

The finite examples in [the output](verification_output.txt) illustrate the converse. The proof for every encoder and every zero-rate sequence is in the draft. [Sources](sources.md) give the precise PDF pages and duplicate searches. [The audit log](log.md) records the checks and their limits.

## Draft status

No issue was posted. The publication and credit consent boxes are left for the contributor. The log summarizes this AI-assisted audit. A full session export is outside the supplied materials.
