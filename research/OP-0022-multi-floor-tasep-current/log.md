# Work log for OP-0022

All times are UTC on 2026-12-21. Work stayed local to the assigned chat, with read-only public lookups. All shell computations used `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. No public issue, comment, repository or gist was created.

## 08:27–08:28 · Scope and discovery

Read the assigned brief first. Checked the repository guidance and form with GitHub file fetch. The guessed underscore form path gave 404. The repository README pointed to [the actual problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The shell's first HTTPS attempt failed DNS resolution. Retried the public GET with approved network access and disabled curl configuration loading.

Searched arXiv for 2025–2026 exclusion processes, stationary current conjectures and percolation inequalities. Opened the abstract records and primary PDFs for [a finite-graph percolation conjecture](https://arxiv.org/pdf/2609.03492) and [multi-floor TASEP](https://arxiv.org/pdf/2603.13610). The former has nearby later work on connectivity inequalities, making overlap harder to assess. Set it aside without drawing a conclusion about its status.

## 08:28–08:31 · Selection and duplicate checks

Fetched all three public data files with the following command pattern, once per filename in the audit table in [sources.md](sources.md).

```sh
curl -q --fail --silent --show-error --location --max-time 90 --compressed --output "audit/$name.json" "https://openrsi.foundation/openrsi-physics/data/$name.json"
```

All returned HTTP 200. Parsed the complete JSON with Python's json module and measured byte counts and SHA-256 digests. Used case-folded literal searches on the decoded documents and record-level searches for context. Checked 5,661 founding problems, 529 contribution problem entries, 2,047 solution entries, other contribution sections and the separate 85-problem list. Searched GitHub with is:issue, no state restriction, and terms in titles, bodies and comments. The TASEP issue concerns a slow bond. Compared it to the proposed boundary-driven process. Exact terms and near matches are recorded in [sources.md](sources.md).

Read the model, current definitions, reference limits, proved regimes and general conjecture in arXiv v2. The DOI redirect and version-suffixed arXiv web requests did not yield readable pages in the browsing tool. The canonical arXiv PDF identifies v2, and the [publisher page](https://link.springer.com/article/10.1007/s10955-026-03671-6) linked directly to the open journal PDF. Opened that PDF and compared its statements with v2. Selected exactly the flux clause of Conjecture 10. The phase profile and front dynamics are outside the question.

## 08:31–08:33 · Source comparison and hand baseline

Compared the pdf text and publisher HTML mathematics for Eq. (6). An optional publisher screenshot request failed, but both full PDF documents opened directly and the HTML preserved the floor indices. Repeated GitHub searches for the identifier, both surnames and core topic terms using separate open and closed filters. A normalized second pass over all three catalogues tested variants such as ASEP, back pressure, multiple occupancy and stationary current. Follow-up searches included the article DOI, the name of the process, alternative queueing terms and searches after the journal publication date.

Drafted the question for the explicitly modeled rates. To test a tie, set both rates to 1/3 and capacity to 2. Solving the two-site balance equations by hand gave row weights (9,9,0), (6,15,9), (4,6,9). A Python Fraction check gave total 67 and all three currents 16/67. The conjectured value 2/9 concerns the limit. This gives a useful false input for a finite-current check.

## 08:33–08:35 · Finite verification and citation search

Implemented the solver with exact rational elimination on all states, including states of zero stationary mass. Checked its output by summing predecessor flows independently. Added product measures, reflected stationary laws, a unit-exit length comparison, the tied two-floor example, synthetic indexing tests and deliberate failures. The first run recovered 16/67 at equal rates and 7014/29059 at rates 3/10 and 2/5 for the same two-site capacity. In the unit-exit check the first two currents at capacity two and entry 1/3 are 4/13 and 8/27.

The browser did not return citation API pages. Public metadata GETs worked. OpenAlex mapped the preprint DOI and journal article to one record, with one indexed citation. Its indexed subject was periodic ASEP. Direct access to that unrelated full text returned HTTP 403. It supplies no scientific claim or supporting citation here. The selected article was read in both primary PDF editions.

## 08:35–08:37 · Review and replay

Checked the draft against the 12 field labels. Passing the work log as a deliberately invalid draft with `python3 -I -B -S verify_all.py --proposal log.md` produced exit 1 and the expected issue-title error. Added the explicit two-site weights to the proposal and verified the scaled flow table used in the hand calculation. Ran the final commands with the single-thread environment above.

```sh
python3 -I -B -S verify_all.py --proposal proposal.md > verification_output.txt
python3 -I -B -S verify_all.py --proposal proposal.md | cmp - verification_output.txt
python3 -I -B -S verify_all.py | cmp - verification_output.txt
python3 -I -B -S -O verify_all.py --proposal proposal.md | cmp - verification_output.txt
```

All three comparisons were byte-identical. Seven mathematical or input controls and seven draft mutations failed as intended. The largest solve used 81 states. Recomputed the three download digests and matched them to the audit before discarding the temporary downloads. Repeated the six core all-state GitHub searches. The results were unchanged. No duplicate or resolution was identified. The current conjecture itself still requires a rigorous argument. No contributor identity, licensing acceptance or credit consent was inferred.
