# Proposal #13863 · Partial Result

**Every nontrivial bipartite causal facet with binary or silent outcomes is violated by a qubit process, for any finite number of settings.** The construction also covers arbitrary outcomes if one party has at most two settings, if one party has at most one active setting, or if a local deterministic strategy saturates the facet.

The full arbitrary-outcome question remains open here. Section 7 proves that there are facets where the paper's two-message construction cannot be applied. It gives no upper bound against other quantum strategies.

## Files

* [proof.md](proof.md) gives the facet characterization, construction, proofs, finite reduction and its limits.
* [verify_all.py](verify_all.py) reproduces the exact finite checks using only Python 3's standard library.
* [verification_output.txt](verification_output.txt) records a successful run.

## Reproduction

Run from this directory.

```sh
python3 verify_all.py
```

The default run requires all positive checks to succeed and all seven corrupted inputs to be rejected for their expected reasons. It exits with status zero on success. To see a failing control directly, run for example

```sh
python3 verify_all.py --negative loop
```

Each name below selects a separate test expected to exit nonzero.

| Argument | Defect |
|---|---|
| `psd` | Process with a negative eigenvalue |
| `loop` | Positive operator with a forbidden two-output term |
| `choi` | Instrument with incorrect partial trace |
| `bound` | Bound violated by a causal strategy |
| `rank` | Valid biased lazy inequality with insufficient saturating rank |
| `message` | Corrupted forward bit |
| `gap` | Process parameter giving no strict violation |

## What is checked

The finite remainder of the binary proof has 27 records counted with repetitions. The verifier checks every record by exact rank and Born probabilities. It also counts **600** nontrivial labelled facets for two versus three binary settings and **46,932** for three versus three. It verifies witnesses by relabelling orbit, checks the entire two-by-three set a second way, and tests the multi-outcome examples and the obstruction's probability estimate. No packages, downloaded data, random seed or numerical tolerances are used.

The infinite results rely on the mathematical arguments in [proof.md](proof.md). The verifier handles the finite cases and certificates.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

