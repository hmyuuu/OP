# OP-0093 · Can 43 phase states suffice in dimension seven?

[Issue draft](ISSUE_BODY.md) · [Exact verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

**Open question.** Can a uniform ensemble of 43 seven-level states with equal basis amplitudes reproduce the two-copy average of independent random phases? Equivalently, can all 903 pairs have squared overlap $6/49$? The unrestricted minimum lies between 43 and 48. The accompanying checks determine the minimum **within subgroup and coset constructions** to be 48.

## Literature check

Crossref [metadata](https://api.crossref.org/works/10.22331/q-2024-12-03-1546) and the [publisher](https://quantum-journal.org/papers/q-2024-12-03-1546/) agree on Iosue, Mooney, Ehrenberg and Gorshkov, *Quantum* **8**, 1546 (3 December 2024), DOI [10.22331/q-2024-12-03-1546](https://doi.org/10.22331/q-2024-12-03-1546), [arXiv:2311.13479](https://arxiv.org/abs/2311.13479). The [journal PDF](https://quantum-journal.org/papers/q-2024-12-03-1546/pdf/) gives the rank and weight constraints on p. 8, isolates seven coordinates on p. 10 (Corollary 3.7) and asks about saturation for every dimension on p. 16 (§5), explicitly discussing 43 points. This proposal takes that first outstanding case. The prime-power condition is on $d-1$ as in §3.1 and §5. The $d+1$ wording on p. 12 conflicts with those sections.

I screened the publisher's 13 citation entries updated 31 December 2026, including repeated versions, and searched arXiv for projective toric designs, phase designs, Sidon sets and designs, flat ETFs, equiangular tight frames and the Singer–Zauner gap. The most relevant checks were the following.

- [Jasper and Mixon](https://arxiv.org/abs/2501.14938), Table 1, row 7, give the Bose parameters for 48 phases plus seven basis rays. The displayed marks in the draft were found by enumeration.
- [Yang, Chen and Zhu](https://arxiv.org/abs/2606.20003) connect phase designs to measurements and give constructions based on entire bases. [Misawa](https://arxiv.org/abs/2602.19757) and [Arman et al.](https://arxiv.org/abs/2606.01376) construct spherical designs.
- [Fickus, Jasper and Mixon](https://arxiv.org/abs/2605.28738), Theorem 1, exclude the open interval above the endpoint for equiangular tight frames. [Lin and Li](https://arxiv.org/abs/2611.40682) analyze gate certification. The parameters of [Zhang and Cao](https://arxiv.org/abs/2612.40311), 24 December 2026, do not give a flat $(7,43)$ frame.

No resolution of the arbitrary-phase case surfaced. This is a dated literature assessment, subject to indexing delays.

## Duplicate screen · 1 January 2027 UTC

| Public input | Coverage |
|---|---|
| [Main catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,756 unique full problem records, 80,484,877 decompressed bytes. Count agrees with [live counter](https://openrsi.foundation/openrsi-physics/data/commons/count.json). |
| [In-house problems](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 of 85 records, 915,881 bytes |
| [Repository index](https://github.com/OpenRSI-Foundation/physics-commons/blob/792b1f151e12305acb4f2cac9840ccdaff01a12a/problems/index.json) | 11,272 of 11,272 records, 9,331,778 bytes matching the Git tree. Overlaps the website. The two extra PC IDs 90474 and 90510 concern collider data. |
| [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) | 17,626 unique issues, 1,973 open and 15,653 closed, through #17835. All 177 cursor pages fetched, 176 × 100 plus 26. The terminal page reported no successor and the total matched the API. |

All JSON downloads were read through EOF. The catalog was processed one record at a time. GitHub GraphQL supplied issue numbers, states, titles and full bodies in reverse creation order without a state filter. Counts refer to issues, excluding pull requests. Search covered normalized text and literal identifiers, including the DOI, arXiv ID, all four surnames, projective toric and phase designs, random phase ensembles, equal-modulus states, flat and equiangular tight frames, Sidon and perfect difference sets, Singer–Zauner and variants of 43 rays, states, vectors and outcomes.

**No duplicate or near-duplicate found.** The DOI gave no match. The arXiv ID appeared in two solution bodies. Both were reviewed.

- [#3041](https://github.com/OpenRSI-Foundation/physics-commons/issues/3041) addresses PC-11808, which counts entire orthonormal bases and excludes prime-power dimensions. Its group-orbit obstruction assumes an orthonormal basis, impossible among 43 rays with nonzero pairwise overlaps.
- [#7197](https://github.com/OpenRSI-Foundation/physics-commons/issues/7197) concerns gate certification for PC-15825 in the strict range $d^2-d+1<N<d^2$. [#11021](https://github.com/OpenRSI-Foundation/physics-commons/issues/11021) classifies related equality conditions with qutrit examples.
- [PC-90413](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90413) minimizes a target group for graph Sidon sets in dimensions excluding seven. PC-10476 concerns approximate designs from bases. PC-90002 asks about SICs with $d^2$ rays. Surname-only matches included an optical-chain question (PC-90273) and state transfer (PC-2715).

## Reproduction

Run from this directory with Python 3.10 or later. The program uses only the standard library, no network and a single thread.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

- Integer Laurent exponents check the 43-column argument, including all 505 moment frequencies. Rational arithmetic checks the conditional Haar completion. The rank argument itself is given in the issue.
- Exact reduction modulo cyclotomic polynomials checks all fourth-order phase monomials for the tight examples in dimensions 2–6, the 48-point witness and a 49-point quadratic-phase reference. The smaller examples also pass the pairwise test.
- For a subgroup, coordinate ratios are characters. A repeated character makes two columns proportional even after translation or weighting. Thus the seven coordinates relative to the first must give seven marks in the dual group with distinct ordered differences. The verifier generates all abelian invariant factors for orders 43–47, translates one mark to zero, then visits each increasing subset once, pruning only irreversible collisions. The final count is zero in every case and 56 for cyclic order 48 with zero included.
- Fourteen separate mutations must fail at their intended checks. The program does not search unrestricted phases. A second execution matched the recorded stdout byte for byte.

## Preparation record

Codex retrieved the [official form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), checked the publication and later work, compared the catalog and issues, derived the overlap test, enumerated witnesses and ran the independent finite checks. The draft preserves the form labels and sole proposer. Publication and credit permissions remain unchecked for the contributor. No submission was made.
