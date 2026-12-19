# OP-0013 · Can the interchange spectrum reveal triangles?

[Read the draft](proposal.md) · [Check the mathematics](sources.md) · [Inspect the searches](log.md) · [See the exact output](verification_output.txt)

The candidate is the full-spectrum part of [Boris Shapiro’s Question 4](https://arxiv.org/pdf/2610.14373v1#page=18). All edge rates are one. The task is to prove that equal spectra force equal triangle counts for arbitrary finite simple graphs, or exhibit one exact counterexample. A graph with ten or more sites would be needed for a counterexample.

**Review finding.** The offline calculation confirms the separation result in Theorem 9. It also uncovers three incorrect intermediate counts in Table 1 for nine vertices. [The source audit](sources.md#the-nine-vertex-discrepancy) gives a short proof that the first disputed count is impossible and explains how to reproduce all three. This discrepancy leaves the general question open. No matching Commons question or later resolution was found in the searches on 19 December 2026.

## Reproduce the finite checks

Use Python 3.10 or newer in this directory. The script uses only the standard library, one process and one thread. It reads no external data. The full run was tested with Python 3.14.7.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
```

To compare against the supplied transcript without overwriting it, run

```sh
python3 -I -B -S verify_all.py > replay.txt && cmp verification_output.txt replay.txt
```

The optional `--quick` flag runs the two printed examples and 14 controls only. A successful full run ends with `PASS` after reporting the Table 1 discrepancy. Unexpected counts, any incorrect example or a control accepted in error cause a nonzero exit.

## Scope of verification

- [verify_all.py](verify_all.py) counts return words using integer arithmetic, checks the fourth-moment formula, enumerates graph types through nine sites and independently counts the required types by averaging over permutations. It directly checks all 744 nine-site graphs whose moments through order eight coincide with those of another graph.
- Its internal graph-pair parser expects a JSON object with exactly `n`, `G` and `H`. The order is a positive integer. Both graphs use lists of two distinct integer endpoints in `1..n`. Reversing an edge leaves it the same edge. Missing vertices are isolated. The script supplies its own test inputs. The internal screening routine can reject a proposed pair or defer it for a full spectral proof.
- [verification_output.txt](verification_output.txt) is the full run’s unedited standard output. The verifier establishes a finite baseline. A universal proof or certified counterexample still requires review.

## Draft status

Nothing has been posted. The [live submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) asks for personal attribution and consent. Those fields remain for the proposer. The research log is an audit summary, with no public trajectory link or public materials URL. Only these six review files belong to the package.
