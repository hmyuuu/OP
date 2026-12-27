# Redacted AI audit log

28 December 2026, Asia/Taipei. This is a condensed record of the audit's tool calls and observed results. It omits local paths, account metadata, unrelated catalogue entries and long tool returns. No public issue was created. The current session history supplied visible assistant text only, so this record uses the tool inputs and outputs observed during the run. It is not a native session export.

## Selection

1. Read `BRIEF.md` first. Limited work to the assigned quantum estimation, sensing and control topics. Applied the eight problem exclusions before candidate selection and kept measurement theory and tomography out of the audit. Set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1` throughout.
2. Used GitHub `fetch_file` on `OpenRSI-Foundation/physics-commons` for `README.md` and `.github/ISSUE_TEMPLATE/challenge-problem.yml`. A retry returned the template with ten form fields. Retrieved [index.csv](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/problems/index.csv), the public site index and [tags](https://openrsi.foundation/openrsi-physics/data/commons/text.json). Filtered titles, summaries and tags for Fisher information, metrology, Hamiltonian routing, feedback control and other terms in scope.
3. Read selected Founding and Community statements together with their listed progress. Examples included PC-384 and PC-90633 on channel estimation, PC-5965 and PC-6934 on interferometry, PC-360 and PC-6974 on coherent cooling, PC-90121 and PC-90399 on pulse control, and PC-6178 and PC-90612 on star routing. This was a targeted screen. A newer solution listed separately on a card did not by itself count as a record error.
4. Checked that PC-90612 asks for exact worst-case permutation routing with unrestricted one-site strengths. PC-6178 instead fixes a paired permutation and bounded terms and allows error. No challenge was inferred from the common graph.

## Reproducible source comparison

- Read `data/commons/index.json` and the site's `cnFull` function. The card lookup was `json.load(open("p308.json"))["PC-006178"]`. The source roles were `posed` for 2402.07990 and `restated as open` for 2505.16948. The rendering code displays each role directly.
- Opened the ring and bottleneck papers as PDFs using the web reader. Checked the outlook of both ring versions and the preprint and journal versions of the routing discussion. Downloaded the four public PDFs for independent extraction. `pdftotext -layout` located the ring outlook on p. 15 and the journal article's Fig. 3, proof of Theorem 4, Corollary 1 and discussion on pp. 6, 12 and 14–15. Inspected the rendered journal p. 12 via `pdftoppm -singlefile -f 12 -l 12 -r 115 -png journal.pdf page12` to check the signs, denominator and order of the inequalities in Eqs. (44)–(46).
- Checked the strongest apparent objection. The ring outlook does mention routing. Its proposal is about applying a method more broadly. The star paper explicitly identifies the ring work as methodological inspiration on p. 3 and makes its own extension conjecture on p. 15. The graph, target permutation and control restriction distinguish the two.
- The APS record for the ring paper returned `article:published_time` of 2024-05-10 and [Crossref](https://api.crossref.org/works/10.1103/PhysRevA.109.052419) returned `[[2024, 5, 10]]` under `published.date-parts`. The routing paper's journal PDF gives 15 January 2026 on p. 1.
- Ran `python3 -I -B -S verify_challenge.py --snapshot .` against the downloaded inputs, then `python3 -I -B -S verify_challenge.py --live` against the public endpoints. Both exited 0. The stored live output is in `verification_output.txt`. A new snapshot run piped to `diff -u verification_output.txt -` produced no differences.

## Duplicate and maintainer check

Used GitHub `search_issues` with repository `OpenRSI-Foundation/physics-commons` and limit 100. The connector accepts open or closed as explicit filters. Omitting the state filter searches both, equivalent to `state=all`. The two states were also checked individually for the main ID. All queries below used `is:issue`.

| Search terms | State | Observed matches |
|---|---|---|
| `"PC-6178" in:title,body,comments` | all | #6943 only |
| `"PC-6178" in:title,body,comments` | open | 0 |
| `"PC-6178" in:title,body,comments` | closed | #6943 only |
| `"[Challenge]" "PC-6178" in:title,body,comments` | all | 0 |
| `"PC-006178" in:title,body,comments` | all | 0 |
| `"star-graph qubit routing" in:title,body,comments` | all | #6943 only |
| `label:type:challenge "6178" in:title,body,comments` | all | 0 |
| `label:type:challenge "2505.16948" in:title,body,comments` | all | 0 |
| `label:type:challenge "Frobenius light cone" in:title,body,comments` | all | #7678 and #2064, both on other problems |

Used `fetch_issue` and `fetch_issue_comments` for [#6943](https://github.com/OpenRSI-Foundation/physics-commons/issues/6943). It was filed on 24 December 2026 and closed on 25 December with a listed solution. The four comments contain no source-role correction. Repeating the all-state ID and combined challenge searches returned the same one solution and zero challenges. The source roles persisted on the live rerun.

## Decision

The evidence supports a primary-source correction to PC-6178. The problem's mathematical validity, its community solution, scoring and checking are outside the claim. All evidence is public.
