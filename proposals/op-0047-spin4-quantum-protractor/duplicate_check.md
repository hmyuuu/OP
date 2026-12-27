# Duplicate screen for the spin-4 protractor

**Result on 28 December 2026, Asia/Taipei — zero matching problems found.** The comparison covers the existence of a pure spin-4 state uniform in the three Cartesian angular-momentum bases. I counted the equivalent nine-angle single-use discrimination task, and would also have counted a general classification explicitly including this case.

## Data and method

I retrieved the two public JSON catalogs by HTTP GET and parsed them in memory. A second retrieval before drafting gave identical SHA-256 digests. The refresh times below are UTC on 27 December 2026.

| Snapshot | UTC | Bytes | Contents |
| --- | --- | ---: | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 19:16:48 | 60,661,749 | 11,264 problem records, generated 2026-12-24T09:56:37Z |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 19:16:59 | 27,789,388 | 1,190 problems, 6,225 solutions, 2 revisions, 6 reviews. Activity updated 2026-12-27. |

SHA-256 digests in table order

```text
cd213b073f96a98a921d978a325c98bfa216df2a767783b2bfc9127fb82e803a
977b0008254d59f77defabe87d2c3cbb457d1928f87b0b48ce6c93f496e558da
```

Each catalog test used all quoted phrases in a row as literal substrings of the same complete record, including nested references, after case folding, NFKD normalization and stripping combining marks. I also checked ancillary sections. In the founding data, combinations that matched only across multiple `community_own` entries dropped out when I tested each of the 88 entries separately. No review or revision matched. The catalogs can overlap.

For the [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22protractor%22) I used the GitHub connector with `topn=100` and appended each table query to the following prefix.

```text
repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments
```

For **both states** (`state:all` coverage), the connector uses an omitted state filter (`state=null`). I separately ran all 44 queries with `state=open` and `state=closed`. For every row, the union agreed with the unrestricted result by issue number and state. I also reran all 44 unrestricted searches before drafting and obtained unchanged sets. No search reached the cap. A literal `state:all` placed inside GitHub's search string lost even the positive control `"quantum metrology"`, so I used the verified union. GitHub indexes punctuation and comments differently from a local literal match.

The table reports F for founding problems, P for contribution problems and S for contribution solutions. The three right columns count GitHub issues. The full DOI, suffix, arXiv ID, surnames and title are from the published paper that poses the problem.

| Search phrases | F | P | S | Open | Closed | All |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `"10.22331/q-2024-09-03-1459"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"q-2024-09-03-1459"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"2310.13045"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Piotrak"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Kopciuch"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Dezhang Fard"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Fard"` | 2 | 0 | 2 | 0 | 0 | 0 |
| `"Smolis"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Pustelny"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Korzekwa"` | 0 | 0 | 0 | 0 | 1 | 1 |
| `"perfect quantum protractors"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"protractor"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"protractors"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"rotosensor"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"rotosensors"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"anticoherence"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"anticoherent"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"spin-4" "rotation"` | 0 | 0 | 0 | 9 | 49 | 58 |
| `"spin 4" "rotation"` | 0 | 0 | 0 | 9 | 49 | 58 |
| `"spin-four" "rotation"` | 0 | 0 | 0 | 2 | 16 | 18 |
| `"spin four" "rotation"` | 1 | 0 | 0 | 2 | 16 | 18 |
| `"angular momentum" "unbiased"` | 2 | 0 | 0 | 1 | 1 | 2 |
| `"angular momentum" "uniform distribution"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"angular momentum" "uniform superposition"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"perpendicular axes" "rotation"` | 1 | 0 | 0 | 0 | 4 | 4 |
| `"orthogonal axes" "rotation"` | 1 | 1 | 0 | 0 | 3 | 3 |
| `"rotation sensing"` | 0 | 0 | 0 | 0 | 1 | 1 |
| `"rotation estimation"` | 0 | 0 | 0 | 1 | 0 | 1 |
| `"angle estimation" "spin"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"three spin components"` | 1 | 0 | 0 | 0 | 2 | 2 |
| `"spin components" "uniform"` | 8 | 2 | 1 | 1 | 16 | 17 |
| `"rotation angles" "spin"` | 2 | 0 | 1 | 0 | 2 | 2 |
| `"rotation axis" "spin"` | 6 | 0 | 0 | 2 | 15 | 17 |
| `"spin" "flat" "three bases"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"spin" "three axes" "basis"` | 0 | 0 | 0 | 1 | 1 | 2 |
| `"rotation" "nine angles"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"rotation" "unknown axis"` | 0 | 0 | 0 | 0 | 1 | 1 |
| `"quantum metrology" "rotation"` | 5 | 0 | 0 | 3 | 1 | 4 |
| `"quantum metrology"` | 29 | 5 | 1 | 13 | 13 | 26 |
| `"quantum protractor"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"spin-4" "unbiased"` | 0 | 0 | 0 | 3 | 3 | 6 |
| `"three perpendicular axes"` | 0 | 0 | 0 | 0 | 1 | 1 |
| `"spin" "angle discrimination"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"spin" "three orthogonal bases"` | 0 | 0 | 0 | 0 | 0 | 0 |

## Disposition of nearby results

After removing duplicates between query rows, I screened **143 issue titles** (28 open and 115 closed). I checked the bodies of nearby results. No returned body contained `protractor`, `Piotrak`, `2310.13045` or the DOI suffix.

- [Issue 10836](https://github.com/OpenRSI-Foundation/physics-commons/issues/10836) was the sole `"rotation estimation"` hit. It fixes two Bell pairs and a noisy channel, then asks whether a bound on Bayesian mean square error is attained. Here there is one noiseless spin-4 probe, a discrete angle and an axis-dependent readout.
- [Issue 10944](https://github.com/OpenRSI-Foundation/physics-commons/issues/10944) asks about Fisher information for powers of a fixed generator. [Issue 1443](https://github.com/OpenRSI-Foundation/physics-commons/issues/1443) seeks robust control pulses for spin 1/2. [Issue 7076](https://github.com/OpenRSI-Foundation/physics-commons/issues/7076) treats four-electron squeezing with losses.
- [Issue 4029](https://github.com/OpenRSI-Foundation/physics-commons/issues/4029) concerns algebraic unbiasedness of four measurements. The protractor requires one vector unbiased in three fixed bases. The bases need not be mutually unbiased. [Issue 3014](https://github.com/OpenRSI-Foundation/physics-commons/issues/3014) on PC-5646 concerns spatial-mode teleportation.
- [Issue 8850](https://github.com/OpenRSI-Foundation/physics-commons/issues/8850), the sole Korzekwa result, concerns catalyst dimension for work extraction. The catalog hits for `Fard` belong to PC-3764 and PC-90458 and their solutions 6296 and 4496, about area laws and braided fusion categories.
- [Issue 4475](https://github.com/OpenRSI-Foundation/physics-commons/issues/4475) treats Casimir torque and [issue 5304](https://github.com/OpenRSI-Foundation/physics-commons/issues/5304) reviews Thomson minima. The five founding hits combining quantum metrology and rotation concern Wigner negativity, electron squeezing, nanorotor torque, Markovian emitters and interaction-free measurements. PC-90359 asks about two X-ray scans.

## Prior proposals

I examined the titles or statements of all 24 entries in [hmyuuu/OP at the checked commit](https://github.com/hmyuuu/OP/tree/3dad922e57f5df6fe8adbc708be18da65530b8cb/proposals). The local commit matched the live remote HEAD, with a clean proposals directory. This covered OP-0008 through OP-0014 and OP-0030 through OP-0046, including the two lowercase directory names. A text search across their proposal files for the identifier, DOI suffix, lead surname, `protractor` and `spin-4 ` returned no hits. The closest were OP-0036 and OP-0045, described above, plus OP-0035 and OP-0042 on measurement incompatibility. Neither incompatibility problem asks for a probe or an angle discrimination strategy.

This screen is limited to the public snapshots, indexed issues and prior proposals available at the check time. New or unindexed material could change the result.
