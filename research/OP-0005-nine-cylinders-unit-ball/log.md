# Research and verification record

19 December 2026. Times are UTC. One local proposal was prepared. Nothing was posted.

## Selection and open status

The first packing lead overlapped [PC-90112](https://github.com/OpenRSI-Foundation/physics-commons/issues/1241) and its [existing work on truncated octahedra](https://github.com/OpenRSI-Foundation/physics-commons/issues/1353). It was discarded.

The selected question has a fixed threshold and a finite witness. A second research pass identified the missing insertion case. I checked the versioned PDFs directly, including the direction of the conjecture, the index shift between the ring and the total number, and the parallel-line exception. The [source record](sources.md) gives page locations and digests.

Literature and full-text searches included both titles, `2610.13972`, `2611.00251`, author surnames, `Conjecture 13.1` with `cylinders`, `eight-cylinder ring`, `ninth cylinder`, `insertion`, `R_9`, `0.619914`, `unit ball` and `unit sphere`. I checked for subsequent proofs, counterexamples and improved bounds, including the [public insertion project](https://github.com/vltanh/lean4-cylinder-insertion/blob/946f90cf9b265a29d373c1f3b92ea84972ecbcd4/docs/insertion/ROADMAP.md). Increasing the radius for eight, inserting a tenth at the nine-ring radius, and proving an asymptotic estimate all leave this fixed nine-cylinder test unanswered. No resolution surfaced in the sources checked.

## Live duplicate checks

Each pass used independent GETs of [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json). I searched all sections of the decoded data, including statements, source metadata, community material and solutions. Counts below are snapshots and the catalogs overlap.

| Source | First pass | Second pass |
|---|---|---|
| Founding catalog | 11:04:11, 5,548 problem records | 11:10:43, same bytes |
| Contributions | 11:04:13, 416 problem records and 1,734 solutions | 11:10:44, same bytes |
| [GitHub issues](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=asc) | Completed 11:07:24, 3,385 distinct issues, 1,699 open and 1,686 closed, through #3586 | Completed 11:10:57, 3,391 distinct issues, 1,705 open and 1,686 closed, through #3592 |

Both catalogs returned HTTP 200 on both passes. SHA-256 digests of the raw responses were

- Founding — `f443436ce7ffc20a4cae310f3132ee02832deacd41aa5eec6a89fbb6f13ab6a3`
- Contributions — `5af6c4db3e7d90fc1bc623be6ae72b90d19ae8df8310a414f54c20f35214d7e3`

I followed pagination at 100 items per page with `state=all`, sorted by creation time ascending, omitted pull requests and scanned every issue title and body. A final [update check](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=updated&direction=asc&since=2026-12-19T11:09:00Z) at 11:13 covered #3591, #3592 and #943. None matched. Separate repository searches with `is:issue in:title,body,comments` covered indexed comments in both states. The local proposal ID scout also returned no issue or accepted solution twice. A temporary search rate limit during the second pass cleared on retry.

The local scans used case folding, Unicode decomposition and accent removal. Both IDs were searched separately on GitHub and as alternatives allowing punctuation variants locally. I checked `Matić`, `Matic`, `Radoičić`, `Radoicic`, `Spomer`, `Glazyrin`, plus `Kuperberg`, `Firsching`, `Ogievetsky` and `Shlosman`. Topic searches included `cylinders`, `cylinder packing`, `packing of cylinders`, `parallel ring`, `cylinder insertion`, `eight-cylinder`, `nine cylinders`, `ninth cylinder`, `unit cylinders`, `tangent lines`, `lines tangent` and `skew lines`. I also searched for cylinder terms near tangency, ring, insertion, unit ball or unit sphere in either order.

| Match in full records, second pass | Founding | Contributions | Issue titles and bodies |
|---|---:|---:|---:|
| Either arXiv ID | 0 | 0 | 0 |
| Any of Matić, Radoičić or Spomer | 0 | 0 | 0 |
| Glazyrin | 1 | 1 | 1 |
| Plural word `cylinders` | 36 | 8 | 24 |

I checked the following potentially confusing matches, including short and zero-padded IDs for the closest topics.

- The Glazyrin hits all trace to [PC-100 and issue #1890](https://github.com/OpenRSI-Foundation/physics-commons/issues/1890), concerning a matrix bound in a dark matter problem.
- [PC-674](https://openrsi.foundation/openrsi-physics/#commons/p/PC-674) uses cylinder packings as a tag for the trajectories of moving disks. [Issue #962](https://github.com/OpenRSI-Foundation/physics-commons/issues/962) concerns a random gas.
- [PC-90254, #1281](https://github.com/OpenRSI-Foundation/physics-commons/issues/1281), [#2645](https://github.com/OpenRSI-Foundation/physics-commons/issues/2645) and [#2673](https://github.com/OpenRSI-Foundation/physics-commons/issues/2673) concern acoustic scattering from planar arrays of cylinders.
- [PC-90362, #3360](https://github.com/OpenRSI-Foundation/physics-commons/issues/3360) and [#3400](https://github.com/OpenRSI-Foundation/physics-commons/issues/3400) concern molecular conductance in a duct. [#260](https://github.com/OpenRSI-Foundation/physics-commons/issues/260) concerns granular protection and [#1616](https://github.com/OpenRSI-Foundation/physics-commons/issues/1616) uses cylindrical lattices.

No matching proposal, accepted solution or pending duplicate was found. The finding is limited to the snapshots, indexed search results and dates above.

## Construction and replay

- All computations set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. Numerical discovery used NumPy 2.5.5 and SciPy 1.18.1, with one worker. I maximized a common lower bound on the 36 squared distances using SLSQP with quaternion variables. The first 180 starts yielded a feasible radius above 0.605. A second search of 1,150 perturbed rings used seed 271829. Its zero-based start 135 supplied the saved example. Another 720 local starts yielded no material increase. These searches offer no upper bound.
- I normalized the quaternions, rotated the first frame to the identity, rounded the components after multiplying by a billion, and replaced the first row by the identity. The saved integers alone specify the certificate. Exact evaluation by both the axis and relative quaternion formulas confirms all 36 comparisons. An extra 1,000 integer-quaternion pair tests agreed and 800 signed quadratic-integer comparisons matched an integer-square-root check.
- I ran `python3 -B -IS -W error verify_all.py` twice and compared standard output byte for byte with [the saved output](verification_output.txt). The eight-ring contacts pass. The nine-line example fails at the requested radius as required. The checker also rejects a repeated line, an intersecting line, malformed rows, invalid numbers and a zero quaternion. The CLI returned exit 1 for the near miss and malformed inputs. Optimized mode failed as intended.
- I compared the draft headings with the [live issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and ran local draft and math validation. Confirmation and credit consent are reserved for the proposer under the [Contributor Terms](https://openrsi.foundation/openrsi-physics/#terms). There is no public materials or trajectory URL.
