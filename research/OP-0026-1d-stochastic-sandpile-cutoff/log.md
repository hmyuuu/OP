# OP-0026 screening log · 21 December 2026

All activity was read-only online. The local brief was read first. No issue, comment, attachment or other material was posted. This summary records decisions, queries and reproducible checks. Times are approximate UTC.

## 11:54–12:00 · Selection

I searched recent arXiv work on exact spin-model bounds, percolation, exclusion processes and sandpiles. I discarded the Ising graph-cover candidate after matching [issue #1709](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709) by author and topic. Its bare identifier query had missed the versioned link. This prompted separate version searches and a second pass over proposal titles and bodies.

I selected [Conjecture 5.4 of Campailla et al.](https://arxiv.org/pdf/2612.07571v1#page=23) because it isolates one numerical limit with a clear negation and a matching finite model. The stronger conjecture immediately above it would add a density identification. I verified the primary PDF against the [arXiv version record](https://arxiv.org/abs/2612.07571v1). Direct PDF text was available for all cited pages. A separate screenshot request failed, so no claim depends on a screenshot.

## 11:55–12:02 · Live catalogues

All three public JSON requests returned HTTP 200 after sandbox DNS failed and a read-only network retry succeeded. The decoded responses were parsed in full. The founding response reported a generation field of 2026-12-17T20:44:03Z. Community activity reported an update on 2026-12-21. Dates embedded in the responses differ from retrieval time.

| Live source | Scope | Records with sandpile term | Records with both mixing time and cutoff |
|---|---|---:|---:|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,669 problems plus metadata | 4 | 3 |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 537 problems, 2,178 solutions, 4 revisions, 1 review and activity | 2 | 2 |
| [Additional collection](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems plus metadata | 0 | 0 |

I scanned all top-level sections, including nested statements, sources, results and metadata, with Unicode case folding and accent removal. Search terms included `2612.07571` (also matches version suffixes), `Campailla`, `Kaiser`, `Sava-Huss`, `Überbacher`, `Uberbacher`, `Ueberbacher`, `sandpile`, `Manna`, `toppl`, `SSM`, `driven-dissipative`, `mixing time` and `cutoff`. Multiword patterns allowed spacing and hyphen variants. Neither the identifier nor any surname matched any of the three complete files. The broad terms are noisy, especially ultraviolet cutoffs and strong spatial mixing. The table counts records per collection, so some accepted problems occur in two rows.

These SHA-256 digests identify the decoded HTTP bodies in table order.

```text
d3b3643ccdf2e02b5423d3fba2f736fb7d87bf9e2f31c9c9c1c5c3ed97a486aa
237d0f73b1a59fde548b4db72a52eaa3cb3f034af148b94d7572ac44b752b3a5
4247d7b39091bc02a3a25cd06edf4345b0d0eb97e66ded801c3e666c8376b00f
```

### Near matches reviewed

- [PC-7381](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7381) also asks about total variation cutoff. It uses activated random walk, where isolated walkers can sleep and arrivals wake sleepers, in lattice balls of dimension at least two. Here a toppling moves a pair in a one-dimensional interval.
- [PC-1137](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1137) and [PC-5214](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5214) concern density and number variance in activated random walk.
- [PC-90336](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90336) and [issue #3091](https://github.com/OpenRSI-Foundation/physics-commons/issues/3091) concern decidability for a deterministic periodic square-lattice pile. [#3359](https://github.com/OpenRSI-Foundation/physics-commons/issues/3359) addresses that decision problem. [PC-2140](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2140) and [#3101](https://github.com/OpenRSI-Foundation/physics-commons/issues/3101) concern mechanisms of neural avalanches.
- [PC-90366](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90366) concerns the number of macroscopic observables needed during equilibration. [PC-90358](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90358) and [#3319](https://github.com/OpenRSI-Foundation/physics-commons/issues/3319) concern a segregation column. Neither concerns a driven sandpile.

## 11:59–12:09 · GitHub issues, state=all

I ran searches in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with `is:issue in:title,body,comments` and quoted terms. The GitHub connector exposes open and closed as explicit states. I searched without a state filter and checked the union of separate open and closed searches for the key terms. There was no date limit on these queries.

| Term, one query per alternative | Open | Closed |
|---|---|---|
| sandpile | #3091 | #3359, #3101 |
| sandpiles | #3091 | #3359 |
| 2612.07571, 2612.07571v1, 07571v1, 261207571 | 0 | 0 |
| Campailla, Kaiser, Sava-Huss, Sava Huss, Überbacher, Uberbacher, Ueberbacher | 0 | 0 |
| stochastic sandpile, stochastic sandpiles, sand pile, sand-pile, Manna, toppling, topplings, mixes in linear time | 0 | 0 |

A combined all-state search for `"mixing time" "cutoff"` returned #127, #137, #307, #406 and #3319, on Ising scan comparison, fluid mixing or the segregation column. The combined `"driven-dissipative" "cutoff"` query returned zero.

I also searched `is:issue in:title problem` in daily UTC windows from 4 December, the preprint date, through the 21 December check. I split the four days reaching 100 results into six-hour windows and retried one failed request successfully. The resulting 1,003 unique records comprised 752 open and 251 closed issues. I scanned their titles and bodies for the identifier, author names, sandpile, toppling, Manna model and nearby mixing-time/cutoff word pairs. Only #3091 and #3319 matched. No overlap was found. This additional pass covers indexed titles containing “problem” during that period.

## Literature status and validation

Representative web and full-text searches included `"2612.07571" "cutoff" sandpile proof`, `"stochastic sandpile" "cutoff" "mixing" interval`, `Campailla Kaiser Sava-Huss stochastic sandpile mixing time sharp lower bound`, and `"Manna" "mixing times" "sandpile" cutoff`. I checked for later results through 21 December. Search results included the source and related work on other dynamics, including activated random walks. I found no proof, disproof or stronger result settling this cutoff limit. Indexing delays and unpublished work remain possible.

The finite checks use one Python process with all three thread limits set to 1. I tested malformed copies of the draft separately. Replacing the bound, the Field heading or the denominator threshold produced exit status 1 in each case. The built-in tests also require each deliberate error to be rejected for its expected reason. The saved transcript is the unedited output of the complete positive run with those controls.

**Decision** — Ready to propose for expert review as an open problem. No proof of cutoff is claimed. Proposer details and consent remain for the contributor.
