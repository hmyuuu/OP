# Duplicate check for reading one of three trits from a qutrit

**Zero duplicate problems found on 28 December 2026 (Taipei).** I screened for the one-qutrit, three-trit random access code with uniform inputs, uniform query and unrestricted decoding POVMs. I counted an equivalent spectral bound, a question asking for its optimum, or a broader problem explicitly covering this value as a duplicate.

## Live Physics Commons catalogs

The first topic search on 27 December at 20:04 UTC used both live JSON files. The feeds changed during research, including an increase from 6,225 to 6,249 solution records. I ran the detailed searches again at 20:18–20:19, 20:21 and 20:24 UTC. These last three reads agreed byte for byte. The final reads were on 28 December in Taipei.

| Live file | Final read on 27 December 2026 (UTC) | Problems | SHA-256 of response body |
| --- | --- | ---: | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 20:24:37 | 11,264 | `9e2bae3f4b8b8f616cfd78e76708f0f8280084e51dae60341549dbdd59a81ad7` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 20:24:43 | 1,190 | `1e16d0fbc49b3f751174f2debad4cd7cfa488a2edf0931a6e5527c0e9de715e3` |

I searched each complete JSON problem record, using the founding list and the values of the contributions dictionary. The two collections overlap. Matching was case-insensitive with word boundaries, collapsing hyphens, dashes and whitespace to spaces in both fields and search strings. Separate quoted terms in one row must all occur in the record.

I also searched the founding community collections (88 own records, 15 activity entries, two solutions and two revisions), and the contributions file’s 6,249 solutions, two revisions, six reviews and 15 activity entries. Neither primary identifier occurred in those collections. The additional random-access and QRAC hits were [#3063](https://github.com/OpenRSI-Foundation/physics-commons/issues/3063) and [#3285](https://github.com/OpenRSI-Foundation/physics-commons/issues/3285), both on PC-4370.

## GitHub issues, open and closed

I searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with the GitHub search API using `is:issue` without a state restriction, then ran the CLI with its explicit `--state all` option at 20:20 UTC and repeated the central queries at 20:24 UTC. To reproduce an issue search, substitute a table entry for the quoted search expression.

```sh
gh issue list --repo OpenRSI-Foundation/physics-commons --state all \
  --search '"qutrit" "random access"' --limit 1000 --json number,title,state
```

Counts below are raw matching problem records and CLI issues before inspecting relevance. No CLI query reached its limit.

| Query | Founding | Contributions | Issues, both states |
| --- | ---: | ---: | ---: |
| `"10.22331/q-2025-02-25-1643"` | 0 | 0 | 0 |
| `"2312.14142"` | 0 | 0 | 0 |
| `"Farkas"` | 15 | 5 | 36 |
| `"Miklin"` | 2 | 0 | 3 |
| `"Tavakoli"` | 5 | 1 | 14 |
| `"Farkas" "Miklin"` | 0 | 0 | 0 |
| `"random access"` | 6 | 0 | 4 |
| `"random access code"` | 0 | 0 | 1 |
| `"random access codes"` | 1 | 0 | 1 |
| `"QRAC"` | 1 | 0 | 0 |
| `"QRACs"` | 1 | 0 | 0 |
| `"quantum RAC"` | 0 | 0 | 0 |
| `"three trits"` | 0 | 0 | 0 |
| `"3 trits"` | 0 | 0 | 1 |
| `"three MUBs"` | 2 | 0 | 0 |
| `"qutrit" "random access"` | 0 | 0 | 0 |
| `"qutrit" "decoding"` | 3 | 0 | 13 |
| `"qutrit" "retrieval"` | 0 | 0 | 9 |
| `"qutrit" "mutually unbiased"` | 5 | 2 | 8 |
| `"0.697146"` | 0 | 0 | 0 |
| `"0.69715"` | 0 | 0 | 0 |
| `"0.69853"` | 0 | 0 | 0 |

The [qutrit title search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22qutrit%22+in%3Atitle) gave 60 titles, including open [#11002](https://github.com/OpenRSI-Foundation/physics-commons/issues/11002) and closed [#462](https://github.com/OpenRSI-Foundation/physics-commons/issues/462). I checked those titles for alternatives to the paper’s vocabulary. API and CLI tokenization returned different counts for some phrases. For example the API returned five results for `"three trits"`, all on domino tilings, and two for `"three MUBs"`, on PC-90148 and PC-10476. Both searches returned zero hits for the DOI and paper ID.

I also checked related works listed in `sources.md`. The secondary identifiers `2111.08890`, `10.1103/PhysRevA.106.042418`, `2604.21274` and `2606.12700` returned zero matches across the table’s three collections. The identifiers `2607.10414` and `2612.05055` each appeared in PC-4370 via its recorded solution, with no separate CLI matches. Pairing `"random access"` with each of Miao, Akibue, Kondo, Tan, Jafar and Suzuki gave no additional candidates beyond #3285 and [#4078](https://github.com/OpenRSI-Foundation/physics-commons/issues/4078), which concerns quantum games with efficient provers.

## Closest matches reviewed

- [PC-90448 / #3554](https://github.com/OpenRSI-Foundation/physics-commons/issues/3554) takes the **maximum** over outcome strings and seeks a universal **lower** bound for projectors. Here the objective is the **mean** over all 27 strings and the proposed bound is an **upper** bound for arbitrary POVMs. A large eigenvalue for one string cannot settle that mean.
- [PC-90446 / #3537](https://github.com/OpenRSI-Foundation/physics-commons/issues/3537) imposes polynomial identities on four projective settings. [PC-13541 / #8702](https://github.com/OpenRSI-Foundation/physics-commons/issues/8702) and [#10913](https://github.com/OpenRSI-Foundation/physics-commons/issues/10913) optimize noise thresholds for two or four qutrit settings. None scores retrieval of a uniform trit.
- [PC-4370 / #3285](https://github.com/OpenRSI-Foundation/physics-commons/issues/3285) uses binary sign words to study sequential Bell correlations. [PC-2373 / #2141](https://github.com/OpenRSI-Foundation/physics-commons/issues/2141) and [PC-4802 / #2748](https://github.com/OpenRSI-Foundation/physics-commons/issues/2748) concern information causality in Bell experiments. [PC-2476 / #10582](https://github.com/OpenRSI-Foundation/physics-commons/issues/10582) concerns a post-quantum communication model.
- [PC-90108 / #1235](https://github.com/OpenRSI-Foundation/physics-commons/issues/1235) asks for simulation of a real qubit with a classical trit. [PC-10476 / #3049](https://github.com/OpenRSI-Foundation/physics-commons/issues/3049) optimizes approximation to a projective design. [PC-90148 / #1804](https://github.com/OpenRSI-Foundation/physics-commons/issues/1804) asks for equal entanglement spectra across ten two-qutrit bases.

## Existing proposals and limits

The [proposer’s directory](https://github.com/hmyuuu/OP/tree/main/proposals) matched the 26 local proposals, OP-0008 through OP-0014 and OP-0030 through OP-0048. The two unlabelled folders cover Hamiltonian routing on a star and transmission eigenvalues near a dispersive cloak pole. The closest entry is OP-0042, the four-setting incompatibility question in #10913. OP-0037 asks about state identification and OP-0046 concerns a bipartite measurement. None asks for a random access score. The separate OP-0049 brief covers metrology.

This is a dated negative search result. Search indexing, vocabulary differences, later submissions and unpublished work can limit coverage.
