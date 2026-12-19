# Review log for #3420

All times below are UTC on 19 December 2026. This log records a read-only review of external sources. No issue, comment, pull request or Git push was made. The seven review files at the workspace root are self-contained apart from the optional replay. Exclude the entire `pinned/` directory from distribution.

## Target and review search

At 09:39 I checked [#3420](https://github.com/OpenRSI-Foundation/physics-commons/issues/3420) and [#3412](https://github.com/OpenRSI-Foundation/physics-commons/issues/3412) through GitHub. The title, contributor, problem, claim and materials links agree with the requested target. #3420 is closed with `type:solution`, `accepted` and `no-checker`. The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/3420#issuecomment-7863752535) describes the status as AI-checked. Neither of its two comments was an independent review.

At 09:49 I repeated the open and closed issue search. Starting with `repo:OpenRSI-Foundation/physics-commons is:issue label:"type:solution-review"`, I used each of these filters.

| Additional filter | Result |
| --- | --- |
| `"3420" in:title,body,comments` | 0 |
| `"PC-13547" in:title,body,comments` | 0 |
| `"1fcd91335344c8e7983a90efe5d00e17245acda4" in:title,body,comments` | 0 |
| `created:>=2026-12-19T07:00:07Z` | 14 reviews, all of other submissions |

An earlier cross-check of the newest 100 labeled reviews extended back to 18 December, before #3420 opened. The unfiltered problem-number search found the solution itself. No competing indexed review was visible at the search time. Later submissions and indexing delays are possible.

## Pin and integrity

At 09:39–09:41 I fetched both solutions by their issue-linked commit IDs with GitHub’s file API in base64 mode. I decoded bytes without newline conversion, compared `git hash-object` with the returned blob IDs and verified both manifests. I used the [Git commit object](https://api.github.com/repos/DTitovAI/physics-commons-research/git/commits/1fcd91335344c8e7983a90efe5d00e17245acda4) and [recursive Git tree](https://api.github.com/repos/DTitovAI/physics-commons-research/git/trees/90dc483490cc13a56f97e2127708b8f632f57986?recursive=1) for the additional target checks.

| Object | Verified value |
| --- | --- |
| [Commit](https://github.com/DTitovAI/physics-commons-research/commit/1fcd91335344c8e7983a90efe5d00e17245acda4) | `1fcd91335344c8e7983a90efe5d00e17245acda4` |
| Parent | `717b8d417fd70f3e32e0cb03cc1926e81030eca8` |
| Root tree | `90dc483490cc13a56f97e2127708b8f632f57986` |
| Target subtree | `62b97844863fd253fdf6591188e76eedf8719b10` |
| [Manifest blob](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/SHA256SUMS) | `db9dd1ed6297cbdcd4b57ce3f14a763bbefdcb6f` |
| Manifest SHA-256 | `2b648286895b305661f25c04292704296449cd85e0b6ee874631d525aef4e21e` |
| Replay and expected SHA-256 | `679e82ba42549fc4301a2c0f5ea049f8e5b1eb7d6774af9af8a636ee8d4ab17a` |

The recursive reply was complete with 2,389 entries. I rebuilt 353 tree objects in Git order with mode, name and raw child ID. For the target directory I recomputed all eleven blob IDs from the downloaded bytes. For unrelated subtrees I used the listed blob IDs. I reproduced the unsigned commit hash using the tree, parent, returned identities, UTC timestamps with `+0000` and a final message newline. This verifies content identity. There is no signature-based authorship verification. Private identity fields are omitted from this report.

All ten entries in `SHA256SUMS` matched, covering README, the five substantive Markdown files, log, trace, Python diagnostics and expected output. The manifest cannot include its own digest, so the verifier pins that digest separately. The [earlier solution at `9f193f39e43d5191cf8f4f8f00d55798d4caf164`](https://github.com/DTitovAI/physics-commons-research/tree/9f193f39e43d5191cf8f4f8f00d55798d4caf164/pc-13546-thermal-couplings) passed all eight listed hashes and nine Git blob comparisons.

## Reproduction

The direct run at about 09:40 used CPython 3.12.14 and NumPy 2.3.5. I used an isolated virtual environment under `pinned/`. The command sequence below is equivalent to the direct subprocess capture, which used a monotonic wall timer around the child including interpreter startup and NumPy import.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3.12 -m venv --without-pip pinned/venv
uv --cache-dir pinned/uv-cache pip install --python pinned/venv/bin/python numpy==2.3.5
(cd pinned/pc-13547-unknown-support && shasum -a 256 -c SHA256SUMS)
(cd pinned/pc-13547-unknown-support && ../venv/bin/python -B check.py) > pinned_check_output.txt
cmp pinned_check_output.txt pinned/pc-13547-unknown-support/checks.txt
```

Exit zero, no stderr. The direct run took 0.254070 seconds and produced nine lines, 635 bytes, identical to [the pinned output](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/checks.txt). The author’s tests cover a shifted identity, derivative, shell expansions, graphs, two controls and a disconnected new edge. They provide finite diagnostics. The [review](README.md) checks the analytic steps separately.

## Independent checks

I read the five named files in full, including all displayed equations. I checked the source claims against the [primary references](sources.md) and compared the earlier proof, measurement argument and diagnostics. I also searched for work on unknown-support bounded-degree Gibbs learning at arbitrary temperature. The comparison is limited to the located sources. It is not a guarantee of novelty.

At 09:50 I reran the final script. A Python 3.12.14 run with `-B -I -S` took 1.519 seconds and Python 3.14.7 took 1.440 seconds. Both reproduced [verification_output.txt](verification_output.txt) byte for byte without site packages. Optimized execution refused with `RuntimeError("Run without -O")`. The pinned run took 3.032 seconds including the standalone tests, hashing, a NumPy check, an unmodified replay of 0.247 seconds and all mutations. Runtime varies with load.

| Independent test | Coverage |
| --- | --- |
| `thermal` | 486 normalized diagonal residuals down to step $2^{-48}$ using `expm1`, a finite lower bound on each ratio, signed time quadrature for (2), reversed shift and zero temperature parameter controls |
| `local_game` and `recursive_game` | All 64 first replies in a two-site diagonal game, then a four-site game with two discretionary rounds, one buffer, branch-specific consistent replies and mandatory old slot |
| `incidence` | 64,009 ordered pairs of degree-two graphs on five sites. 49,876 trial-only misses and 25,344 misses with separately grown balls. Additional zero-slot, boundary degree and threshold tests |
| `shells` and `catalog` | Signed nested integration against a three-dimensional rotation formula for noncommuting terms, an active derivative at a zero slot, 960 scalar bounds, 381 projections of walks on a path |
| `conflicts` and `controls` | Exact rational mask enumeration on 1,024 graphs, 12,625 independent sets and 3,975 shared-neighbor errors from multiplying marginals. Eight joint moments on a phased three-qubit GHZ state |
| `resources` | 52 geometric stage allocations and 279 one-site binomial Bayes calculations |

The toy games use restricted alphabets and a fixed numerical residual cutoff. The numbers in these checks do not estimate the theorem’s uniform constants. The schedule check sums the complete mask distribution, avoiding Monte Carlo variability.

### Mutations of the verified author script

All edits were applied to separate in-memory copies of [check.py](https://github.com/DTitovAI/physics-commons-research/blob/1fcd91335344c8e7983a90efe5d00e17245acda4/pc-13547-unknown-support/check.py). Each subprocess had to exit with an assertion failure at the listed calling line. A syntax error, import error or unrelated failure would fail the verifier.

| Edited line | Change | Rejected at line |
| --- | --- | --- |
| 34 | Reverse the thermal shift | 43 |
| 54 | Reverse the tangent sign | 55 |
| 77 | Reverse the nested commutator | 95 |
| 138 | Remove the truth-neighbor addition | 140 |
| 180 | Conjugate the second readout weight | 182 |
| 194 | Exclude a common competitor twice | 195 |
| 203 | Drop the proposed disconnected link | 209 |

The [verifier](verify_review.py) accepts either the folder containing the target or the target itself. It verifies the pinned manifest and subtree before running Python code from the supplied files. With GitHub’s two additional JSON replies named `pinned/commit.json` and `pinned/tree.json`, it also reconstructs the repository trees and commit. Fetching these optional replies is unnecessary for the ordinary replay. They remain private working material.


## Final validation

The standalone capture and script passed the final rerun and lint check. Pandoc’s GitHub-flavored Markdown parser recognized all 273 inline expressions and nine displays across the three documents. I checked local links, pinned file anchors and the absence of email addresses in the review files. Separate in-memory one-byte changes to the manifest, script and trace each triggered rejection before subprocess execution.
