# Duplicate check for six-call qutrit transposition

**Result on 28 December 2026, Asia/Taipei — zero matching problems found.** The test was whether an entry already asks for the unrestricted, exact, deterministic single-use cost of transforming an unknown qutrit gate into its transpose in fixed causal order, or an equivalent or broader question covering that cost. A six-call feasibility question and a six-versus-seven minimum are equivalent here.

## Live Physics Commons catalogs

Read both public JSON files directly, first around 19:10 UTC on 27 December and again at 19:15:50–19:16:16 UTC before drafting. The bytes were unchanged. These times fall on 28 December in Taipei. The counts below use the actual lengths of the problem collections, including community records. The collections overlap.

| Live file | Problems scanned | SHA-256 of the response body |
| --- | ---: | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,264 | `cd213b073f96a98a921d978a325c98bfa216df2a767783b2bfc9127fb82e803a` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,190 | `977b0008254d59f77defabe87d2c3cbb457d1928f87b0b48ce6c93f496e558da` |

Searched all fields in each serialized problem record, including titles, statements, citations and attached activity. Also checked the separate founding community collections and the contribution file's 6,225 solutions, 2 revisions and 6 reviews. Matched identifiers and phrases case-insensitively and surnames as whole words. For broader screening, combined the stem `transpos` with any of `qutrit`, `querie`, `query`, `black box`, `unknown unit`, `unknown gate` or `oracle call`, allowing hyphens as spaces.

## GitHub issues in both states

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with the GitHub issue search connector using `is:issue` and no open/closed filter. Repeated the core searches before drafting with the CLI's explicit **`--state all`** and rechecked titles and Chen matches at 19:18 UTC. A reproducible read-only query is

```sh
gh issue list --repo OpenRSI-Foundation/physics-commons --state all \
  --search '"qutrit" "transposition"' --limit 100 --json number,title,state
```

For each row below substitute the query shown, putting each identifier, name or phrase in double quotes. Each figure is the raw number of matched problem records or CLI issues. Search tokenization and stemming can give different matches in the connector and CLI. The screening covered both sets.

| Search | Founding problems | Contribution problems | CLI issues, both states |
| --- | ---: | ---: | ---: |
| `10.1103/drp2-rzzw` | 0 | 0 | 0 |
| `2405.07625` | 0 | 0 | 0 |
| `2610.12664` | 0 | 0 | 0 |
| `2510.07100` | 0 | 0 | 0 |
| `2612.39346` | 0 | 0 | 0 |
| Odake | 0 | 0 | 0 |
| Yoshida | 21 | 5 | 42 |
| Murao | 4 | 1 | 6 |
| Grinko | 1 | 0 | 6 |
| Ozols | 2 | 1 | 10 |
| Yu-Ao Chen | 0 | 0 | 0 |
| qutrit transposition | 0 | 0 | 0 |
| transposing unknown | 0 | 0 | 0 |
| unitary transposition | 0 | 0 | 2 |
| unknown unitary | 0 | 0 | 0 |
| unknown qutrit | 0 | 0 | 0 |
| 0.998243 | 0 | 0 | 0 |

The common surname `Chen` alone matched 982 founding and 55 contribution problem records. Its unqualified issue search reached the connector's 100-result cap. I therefore searched `"Chen" "transposition"` (43 CLI issues), `"Chen" "unknown unitary"` (3 connector results), `"Chen" "qutrit" "unitary"` (9 connector results), and both proposal types. The CLI searches `"Chen" "new problem" in:title,body` and `"Chen" "newly posed problem" in:title,body` returned 78 and 25 issues with a limit of 1,000.

Additional CLI searches included `"qutrit" "transposition"` (29), `"qutrit" "queries"` (6), `"transposition" "queries"` (8), `"forward calls"` (0), `transposition in:title` (4), `transposing in:title` (0), `"transpose" in:title` (10) and `qutrit in:title` (58). The connector and catalogs were also searched for unitary inversion, quantum comb, unitary transpose, forward queries, black-box unitary and catalytic transposition. The DOI and all four arXiv IDs had zero hits in the extended catalog records and both issue searches.

## Nearby results examined

- [PC-90809 / #6353](https://github.com/OpenRSI-Foundation/physics-commons/issues/6353) concerns the negative spectrum produced by a positive map on one part of a state. The proposed target is the physical channel of a transposed **gate**. The input state itself is never transposed.
- [#1797](https://github.com/OpenRSI-Foundation/physics-commons/issues/1797) asks about transpose-degradability of a channel. There is no repeated black-box gate.
- [PC-10980 / #9847](https://github.com/OpenRSI-Foundation/physics-commons/issues/9847) asks for the structure of unitary processes with several slots. Our six ordered slots all receive the same unknown operation and have a specified target.
- [PC-14163 / #9539](https://github.com/OpenRSI-Foundation/physics-commons/issues/9539) gives access to matrix entries and an NP oracle. [PC-15745 / #6577](https://github.com/OpenRSI-Foundation/physics-commons/issues/6577) uses a skew-unitary transpose in an entropy problem. Neither studies the required forward-call count.
- [#3692](https://github.com/OpenRSI-Foundation/physics-commons/issues/3692) counts Toffoli gates for finite subgroup arithmetic. [PC-90515 / #3814](https://github.com/OpenRSI-Foundation/physics-commons/issues/3814) studies synthesis of four-mode unitaries with phase masks and Fourier mixers.

## Existing proposer topics and limits

Compared the [live proposal directories](https://github.com/hmyuuu/OP/tree/main/proposals) with the local drafts and the exclusion list. All 24 directories were covered, OP-0008–0014 and OP-0030–0046. The closest control entries concern dissipative spectral reachability (OP-0033) and Hamiltonian routing time on a star (OP-0030) or a general graph (OP-0040). OP-0037 concerns state identifiability, and OP-0042 and OP-0046 concern measurements. OP-0047's brief concerns estimation and metrology. The present objective is to implement a gate transformation with a bounded number of calls.

This is a dated negative search result. Indexing delays, different vocabulary and later work remain possible. The research record in `sources.md` addresses whether the mathematics has since been settled.
