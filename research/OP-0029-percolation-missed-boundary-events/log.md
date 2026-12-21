# OP-0029 work log

21 December 2026, UTC. This is a redacted record of actions and observations. It contains no personal filesystem paths or account data. All external requests were reads. No issue, comment, repository change or file was published.

## Selection and screening

- Began with the supplied brief and checked the [live issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [project guidance](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt). Used the literature-based form.
- Searched recent arXiv work on percolation, lattice walks, hard-core fluctuations, exclusion processes and random sequential adsorption. The [first Lee–Yang zero question](https://arxiv.org/pdf/2612.02542) already appeared as [PC-90127](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90127). A [2025 variance conjecture](https://arxiv.org/pdf/2505.13396#page=5) had a [2026 paper claiming its resolution](https://arxiv.org/pdf/2604.01717#page=4).
- By 13:23 a promising [multi-floor TASEP question](https://arxiv.org/pdf/2603.13610#page=21) had passed the catalog search. The all-state issue search caught [#4479](https://github.com/OpenRSI-Foundation/physics-commons/issues/4479) asking exactly that question. Dropped it. Also set aside the [ladder question](https://arxiv.org/pdf/2611.14718#page=20) because [PC-90274](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90274) lists an apparent resolution in its background sources.
- Returned to [Flammant, Conjecture 2.2](https://arxiv.org/pdf/2609.03492v2#page=3). Read the model, planar result, relaxation and discussion directly in the PDF and checked the version history. Searches included the ID, exact revised title, author with “percolation”, “proof”, “counterexample”, “increasing events”, “boundary vertex”, “gluing”, “Kozma Nitzan” and “cluster function”. Checked arXiv full-text results, web results and targeted searches for public records on Zenodo and GitHub.
- Compared the [December cluster inequality](https://arxiv.org/pdf/2612.12949v1#page=1) with the full vertex-indexed events. Excluded the common-target special case as a standalone question. No resolution of the general problem surfaced.

## Live uniqueness audit

The sandbox DNS failure on the first catalog read was followed by a successful approved read of all three public JSON files. Kept the snapshots separate from the proposed materials. Parsed all records with Python, including source and solution fields. Examined percolation titles, keyword contexts and the closest statements. Counts, hashes, search terms and exclusions are in [the source audit](sources.md).

By 13:30, the GitHub connector had returned 65 issues for “percolation” with both states included. A separate closed-only request had a transport failure and succeeded on retry. Compared the issue numbers from the two state filters with the unrestricted set, also for “bond percolation”. Both unions matched exactly. The ID and surname were each checked in both states, including explicit title, body and comment searches.

The following issue numbers form the 65-result snapshot, in numeric order.

    89 98 221 353 519 528 550 573 621 720 769 947 1234 1256 1260
    1327 1633 1678 1852 1857 1902 1909 2071 2160 2196 2258 2304 2409
    2454 2546 2550 2551 2598 2628 2648 2686 2816 2877 3108 3165 3181
    3487 3622 3678 3709 3715 3762 3807 3868 3900 4069 4095 4105 4112
    4168 4195 4252 4331 4418 4428 4429 4430 4501 4510 4602

## Verification design

Use exact product weights. For each edge state, make all conditional events share one uniform random variable to attain the minimum union probability. A five-leaf star distinguishes the general question from the stronger common-target bound. The paper's relaxed example with 25 edges gives a separate check that arbitrary increasing events cannot stand in for connectivity.

## Offline replay and final checks

At 13:32–13:35 I ran the example suite and repeated it with optimization enabled on Python 3.14.7. All computations ran single-threaded. Main shell commands were

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py > verification_output.txt
python3 -I -B -S -O verify_all.py | cmp - verification_output.txt
```

- The star has hit probability $31/32$, unconditional success $13/16$ and conditional failure $5/31$. The parallel-edge and shared-randomness cases gave $1/10$ and $1/12$ respectively.
- The fixed-origin $K_{3,3}$ check covered 512 edge sets and 378 choices of boundary and common target. It compared transitive closure with graph traversal.
- In the relaxed model at $n=5$, $\varepsilon=1941/32768$ and the conditional success probability was $1779879/7425919$. Applying the outer-face bound to this relaxation failed as intended.
- All 15 negative controls were rejected for the expected reasons. I also sent the [example](README.md) through the command-line interface. It returned 0. Changing the failure field to $25/384$ and submitting JSON with a duplicate key separately each returned 1.
- Compared the 12 section headings and their order with the live form. Confirmed four unchecked boxes, local links, the two cited version IDs, the displayed limit, star value, planar bound, catalog digests and byte-for-byte stdout with and without Python optimization. I also searched the returned titles and bodies of 96 distinct topic and surname hits for the source names and IDs. No match appeared.

| Local artifact | SHA-256 |
|---|---|
| [Checker](verify_all.py) | 7c010be442ccf8a0486ae887d8059be9a87db4b08595e163ab965e3b86e88a3a |
| [Verbatim stdout](verification_output.txt) | 9e77e392aee1f664581dd39e698f0b5f41a28c5f1aa698f1f7bf359813e2f5ac |

The uniform limit remains a question for a proof or a counterexample sequence. No claim of a solution or of permission to publish is made.
