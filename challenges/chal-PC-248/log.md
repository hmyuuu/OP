# PC-248 audit log

The audit ran on 28 December 2026 in Taipei time. This is a redacted summary of tool actions and public results. It omits local paths and unrelated search output. No files were posted online.

## Selection

1. Read the assignment brief, applied its exclusion list and confined screening to the assigned quantum information, measurement and tomography topics. Read the Physics Commons challenge form and public catalogue. Used full entries for the comparisons.
2. Checked the three-qutrit Bell expression on PC-1409. All 729 deterministic assignments gave a maximum of 3. Checked the two biased trine families on PC-11819 against [Eqs. (10a)–(10c)](https://arxiv.org/pdf/2008.10100v2#page=5) and the Pauli-basis assumption on PC-90299 against [Theorem 1](https://arxiv.org/pdf/2601.04444#page=2). These checks provided no basis for a challenge.
3. Compared the low-noise clauses of PC-248 and PC-90489. Fetched the live PC-248 HTML, the public JSON entry and the same record at commit `3649e15a752168632587bd2d7933631f7cda1d39`. Both the settled and open-work fields still used the Haar endpoint. The larger interval on PC-90489 led to the primary sources.

## Evidence collection

| Read-only action | Result |
| --- | --- |
| GitHub file fetch for `data/commons/p/12.json` | Entry `PC-000248` checked 19 December 2026, file blob `2ca347b0bbd70af3cb11f126aa3beeb23a340d8d` |
| Direct PDF inspection of Mao and Fang v1 and v2, and arXiv histories | Identified the version change and isolated the v2 Haar equation |
| Direct PDF inspection of Bhalerao et al. v1 and arXiv history | Theorem 1 gives equality through total error 0.0444. The proof uses explicit rational comparisons. |
| Zenodo record 25260795 and its PDF, streamed through `pdftotext -layout` | Confirmed the publication date, Theorem 1, §4.3 and Appendix A. Extracted 737 integers for a separate implementation. |
| GitHub file fetch for the issue template | Ten field labels, file blob `1d207e444a630d8ad3f532a50a5e47de800b13b1` |

The initial sandboxed site request could not resolve the host. Approved read-only requests retrieved the public pages and PDF. No third-party verification code was executed.

## Open and closed issue search

Ran GitHub issue search scoped to `repo:OpenRSI-Foundation/physics-commons is:issue` across both states (`state=all` by omitting the state filter). Repeated the title search separately for open and closed issues.

| Additional search terms | Result |
| --- | --- |
| `"PC-248" in:title,body,comments` | 11 hits including review #6260 and challenges #1946, #2250 and #2972 |
| `"PC-248" "[Challenge]"` | 5 hits including one PC-6558 solution and an unrelated PC-787 report |
| `"PC-248" "[Challenge]" in:title` | 0 open and 3 closed. The closed hits were #1946, #2250 and #2972. |
| `"PC-000248"` | 7 hits, no additional matching challenge |
| `"2612.22841"`, `"0.054303918779"`, `"0.0444" "capacity"` | No matching issue returned by these three searches |
| `"25260795"` | #3639 concerns dimensions three and higher |

Read the relevant issue bodies and comments, including the decision and completion notice on #2250. That change established the current baseline. No existing challenge or applied correction for the Bhalerao and Correia intervals was found. Links are in [sources.md](sources.md).

## Offline replay

The environment set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. The Python program uses no worker pool. It needs no downloaded files.

```sh
python3 -B verify_challenge.py > verification_output.txt
python3 -B verify_challenge.py | diff -u verification_output.txt -
```

The root signs, scalar comparisons and all 192 positive-semidefiniteness checks passed. The verifier bounds the logarithm series remainder using rational arithmetic. [The output](verification_output.txt) reports outward rate intervals for total errors 0.044, 0.0444 and 0.05.

Separate in-memory tests rejected asymmetric and indefinite matrices and a nonzero row at a zero pivot. A rank-one singular matrix passed. Changing the third seed of the first array had no effect because Appendix A replaces that coefficient. Changing the active representative (1,1,1,1,1) instead changed three entries and triggered a negative pivot. The saved data retain the original published values.

The finding concerns the public record of the exact low-noise capacity. The analysis used no hidden tests or private answer material.
