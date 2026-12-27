# Audit log for PC-90460

**28 December 2026, Asia/Taipei.** Read-only research and local verification. No public submission or message was sent.

## Selection

Read the assignment brief first and excluded its listed problem numbers. Screened the Founding and Community material within quantum information, measurement and tomography. Kept estimation, metrology and control outside the audit. Cross-checks included Bell coefficients, a published tomography matrix, channel conventions and accepted community updates. Selected PC-90460 because substituting its own benchmark into two earlier converse bounds directly changes the reported gap.

## Evidence checks

1. Located the last example in the `best_known` field of the official catalogue and confirmed the same claim in the accepted [proposal #3600](https://github.com/OpenRSI-Foundation/physics-commons/issues/3600). The original question asks for the exact capacity. Only the best-known comparison is challenged.
2. Recomputed the card's single-mode achievable rate and twisted data-processing upper bound. Both reproduce the displayed numbers when rounded to nearest. Used outward rounding for the proposed replacement bracket.
3. Opened the three primary PDFs listed in `sources.md`. Checked intensity versus amplitude, bath versus added photons, the vacuum convention, total energy, error criterion and logarithm base. Verified publication or posting dates. The cited finite-energy preprint already existed when the problem was proposed.
4. Checked the direction of the operational inclusion. The unassisted code may use an arbitrary joint decoder and entangled input across uses. The assisted theorem allows local memory and the same total budget, so it includes that entire class.
5. Substituted the rational inputs before taking logarithms. Cleared denominators in the entropy exponents. The exact comparisons give $`F<7/10<\log_2(4000/2187)<9/10<U_4`$. Independently enclosed the displayed decimals using a convergent series with a rational remainder bound.

## Duplicate and fix checks

Searched issues in `OpenRSI-Foundation/physics-commons` across all states. The GitHub search interface uses an omitted state filter for all states. Repeated both main queries with separate open and closed filters.

| Query | Open | Closed |
| --- | ---: | --- |
| `"PC-90460"` | 0 | #3600, #4537, #5031 |
| `"PC-90460" "[Challenge]"` | 0 | 0 |

Unquoted `PC-90460` and `PC-90460 "[Challenge]"` gave the same all-state results. The padded ID `"PC-090460"` found only #4537. Adding `"[Challenge]"` found none. The query `"90460" label:"type:challenge"` also found none. A search for `"0.979145"` returned only #3600. No matches appeared for `"0.681966"`.

Read each of the three issue bodies and both comments on each. The acceptance comment on #3600 assigns PC-90460. [#4537](https://github.com/OpenRSI-Foundation/physics-commons/issues/4537) reports progress in a small-noise regime. [#5031](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031) became PC-90632. Neither the public listing, its community result, the revision list nor the issue discussions showed a correction of this upper endpoint. No duplicate challenge or maintainer fix was found in the records checked.

## Reproduction

Used one process and the Python standard library, with the thread limits in `README.md`. The offline script checks arithmetic and strict inequalities. It does not retrieve references or automate literature review. The only evidence used is public.

This log summarizes the audit. It does not contain a session export. License and credit choices remain with the contributor.
