# PC-90399 redacted investigation log

Codex-assisted audit on 2026-12-27 UTC, starting at 17:40 (2026-12-28 in Taipei). This is a condensed record of the tools, tests and results. It omits private paths, session identifiers and unrelated output. It is not a full session export. [Sources and hashes](sources.md) identify the public inputs.

## Selection and source checks

1. Read the audit brief first. Retrieved the public issue form, GitHub catalogue index and full statements from `data/commons_founding.json`. Filtered out the excluded IDs. Screened control, sensing and estimation cards across both collections.
2. Compared candidate claims against public material. For example, the primary [thermal state transfer PDF](https://arxiv.org/pdf/2608.19315), p. 5, explicitly states the reported $L^{3\gamma/2}$ gap after Eqs. (24) and (25) in its cooling discussion. A GitHub search for the apparent Lindblad normalization issue in PC-3840 found an earlier closed challenge. Neither lead was used.
3. Reviewed the Rydberg preparation and slice-selective pulse criteria. For PC-90399, read the card, proposal #1443, discussion, v1.1 README, `spec.json`, frontier summary and `checker.py` through GitHub. The card names this public checker even though the catalogue category is expert review. The two frontier tests both require $T'\le T$.
4. Inspected `verify_pulse` and the `--pulse` plus `--frontier` path. The former returns rounded fields. The latter uses them for eligibility. From the public #3580 materials, selected the 160-slice pulse at the largest `rx90` reference duration. Its substantial energy saving leaves the duration comparison as the only constraint that changes.

## Reproduction and controls

The initial Python environment lacked NumPy. Retrieved the [NumPy 2.4.2 wheel metadata](https://pypi.org/pypi/numpy/2.4.2/json) and checked the macOS arm64 CPython 3.14 wheel against SHA-256 `7cdde6de52fb6664b00b056341265441192d1291c130e99183ec0d4b110ff8b1` before unpacking it in isolation. All numerical runs were sequential, with OMP, OpenBLAS, Rayon, Accelerate, MKL and NumExpr thread limits set to 1.

- By 17:45 UTC, the first witness run of `python3 -B checker.py --spec spec.json --pulse witness.json --frontier frontier_summary.json` returned exit 0. The report had `duration_T=44.0`, `energy=12.850053` and `improves_frontier=true`. Its sole listed point was `rx90_T44_N160.json`.
- Exact check with Python `fractions.Fraction` gave $T'=92274689/2097152=44+2^{-21}$. Parsing as binary64 and converting back to a rational produced the same number. Its energy, from the decimal arrays, was approximately 12.850052919539. At every reference duration the first inequality in each alternative fails.
- Repeated the command with the unmodified input and with $44+2^{-20}$. The original passed. The longer control failed only the comparison. Each run evaluated 422,696 cells and certified both bands.
- By 17:47 UTC, a diagnostic copy of `checker.py` had been run on the same three inputs. At lines 355–356 the only substitutions were `round(energy, 6)` to `energy` and `round(float(T), 6)` to `float(T)`. The original upstream files remained intact.

| Input | Unmodified exit | Diagnostic duration field | Diagnostic exit | Diagnostic continuum |
|---|---|---|---|---|
| Original | 0 | 44.0 | 0 | true |
| Witness | 0 | 44.00000047683716 | 1 | true |
| Longer | 1 | 44.000000953674316 | 1 | true |

## Cross-checks

- At 17:47 UTC, ran `verify_challenge.py --upstream` on the hash-checked v1.1 files. Saved its three complete CLI reports in [verification_output.txt](verification_output.txt). Ran the offline audit and compared `--emit` byte for byte with the original witness.
- Searched GitHub across open and closed issues for the ID alone, the ID with challenge text, the padded ID, and related terms. Read the relevant comments and checked upstream history and pull requests. The only padded-ID challenge concerned a display issue. See [the search record](sources.md#duplicate-and-fix-search).
- By 17:49 UTC, downloaded the four pinned public files directly and compared each with its GitHub connector copy. All four matched. Retested the issue's commands on those files and observed exits 0, 0, 1. Both modified pulse files matched the earlier inputs byte for byte. A second full replay from the downloads reproduced the complete output file byte for byte.

Only public inputs were used. No hidden test, private key or unpublished solution was needed. Nothing was submitted online.
