# Duplicate screening

## Coverage and controls

The [Physics Commons contribution rules](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) and [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) distinguish a question identified as open in the literature from a newly posed question. For duplicate screening, both categories and any subsequent solutions matter.

The initial live catalog reads on 27 December 2026 at 19:45 UTC (28 December in Taipei) returned the following data. The two problem collections can overlap.

| Catalog | Records | SHA-256 of the JSON response body |
|---|---|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,264 problems | `376256237be52f5a5f16e1bf5fb86ed4ae212c55d0994d4451797602677272c3` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,190 problem records, 6,225 solution records, 6 reviews and 2 revisions | `63d4620b9be899827f1597a91a59f7533f3623bb32161cf5e1a06a660e8e1f2a` |

An [all-state GitHub search for “metrology”](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22metrology%22) returned 36 issues, including 16 open and 20 closed. Examples were [#10944](https://github.com/OpenRSI-Foundation/physics-commons/issues/10944) and [#7906](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906). This control matters because inserting the literal string `state:all` into the GitHub search query produced a false zero. Omitting the state filter searches both states, equivalent to `gh issue list --state all`.

The [prior proposals directory](https://github.com/hmyuuu/OP/tree/4a72de6b50b971b76f507e931899ddf762ef564f/proposals) contained 26 proposals, OP-0008 through OP-0014 and OP-0030 through OP-0048. The two directories without descriptive names cover Hamiltonian routing on a star (OP-0030) and transmission eigenvalues in a dispersive cloak (OP-0031). OP-0048 concerns transposing an unknown qutrit gate using six forward calls.
