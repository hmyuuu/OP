# OP-0024 · Can an 11-anyon phase have a Chern–Simons parent?

**Ready for proposer review.** This offline package contains one problem about gapped interfaces in two-dimensional topological matter. No issue has been posted. The [draft](proposal.md) asks for a proof or counterexample to the rank-11 instance of [The Anyon Atlas, Appendix D](https://arxiv.org/pdf/2610.25439v1#page=69).

The key distinction is the direction of condensation. The phase B11-00119 admits no nontrivial condensation within itself. Its possible origin by condensation from some larger stack remains open in the literature searched on 21 December 2026. The authors report excluding parent ranks through 10,000. Their large example illustrates the limits of the current tests.

## What is included

| File | Purpose |
|---|---|
| [proposal.md](proposal.md) | Issue draft following the [Physics Commons form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). A single integer matrix and the twists give compact input for arithmetic checks. Versioned associator and braiding data specify the exact category. |
| [sources.md](sources.md) | PDF page references, conventions, certificate theorem and independent calculations |
| [log.md](log.md) | Research history, live uniqueness checks and nearest matches |
| [verify_all.py](verify_all.py) | Standalone Python 3.9+ standard-library verifier with eight core negative controls and five draft mutations |
| [verification_output.txt](verification_output.txt) | Unedited standard output of the full offline command below |
| [evidence](evidence/) | Small Atlas inputs, issue-search results, scan counts and optional reproducibility scripts |

## Reproduce

Run in the directory containing this README. The first invocation needs only the Python file. The second also checks the issue text and the small reference exports. Neither command uses the network.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_all.py
python3 -I -B verify_all.py --proposal proposal.md --evidence evidence
```

The expected exit status is zero. Each `REJECT (expected)` line means a deliberately bad input failed for the specified reason. Accepting such an input, rejecting it for the wrong reason, or failing a baseline identity terminates the run with a nonzero status. The full run also works with Python optimization enabled.

The script recomputes the modular identities, the fusion table, a compact generator and its determinant, the associator block sizes, the internal condensation obstruction and the rank of the example in (D.4). With the small exports it compares every fusion coefficient and tests every braiding block. **A passing run leaves the proposed problem open.** It does not reclassify all small parents, certify every associativity equation or decide Witt equivalence.

## Audit and release notes

* [Catalog search results](evidence/catalogs.txt) and [GitHub search results](evidence/issues.json) document what was returned. For an updated scan, the three live JSON URLs are in [the log](log.md). With those snapshots and `issues.json` in the same directory, `python3 -I -B check_catalogs.py` from that directory reproduces the scan. Issue results are a separate dated snapshot.
* The printed problem fixes archive identities. The optional network script `evidence/check_f_archive.py` streams the 940,036,472-byte F archive using curl in sequential chunks. It is independent of the offline verifier. No downloaded Python code is executed.
* Contributor identity, licensing and credit consent remain for the human proposer. The research log is a summary. Keep the original session available for any requested redacted export. The package contains no authorization to publish.
