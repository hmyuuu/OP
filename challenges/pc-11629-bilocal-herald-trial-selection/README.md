# PC-11629 · When a herald changes the bilocal bound

**[Network Bell test closing the locality, detection and freedom-of-choice loopholes together](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/)** was open on 1 January 2027. The challenge concerns the trial definition in item (3) and the event-ready suggestion. The experiment remains open.

A classical relay accepts only matching bits from two independent sources. This keeps half the attempts, independently of both settings and even of each source separately. Within the selected sample the bits are perfectly correlated. The entire accepted distribution matches the ideal two-singlet experiment. Its bilocal score is $\sqrt2$, while including failures with random relay outputs gives $1$. Even a 99% success rate can give a false violation. [The proof](proof.md) derives the sharp bound $S_H^2\le\min(2,1/h)$ for the specified relay model at success rate $h$.

**Proposed edit.** Count attempts before joint filtering, or justify the bound on the selected sample. To use the ordinary bilocal bound, the allowed local models must retain their independent-source structure after selection.

## Reproduce

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The standalone verifier uses integer and rational arithmetic, no network, no file inputs and one thread. It contracts two singlets and a Bell projection independently of the analytical formula, checks all 64 conclusive and 16 erasure cells, tests the piecewise affine construction at its vertices and additional rational points, and requires 12 mutations to fail for their expected reasons. The continuum proof is in Section 4. The second command is silent on a byte match.

## Research record

1. Retrieved the [official Challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml), Git blob `1d207e444a630d8ad3f532a50a5e47de800b13b1`. [ISSUE_BODY.md](ISSUE_BODY.md) follows its ten headings. The requested role is `challenger`. The form suggests `red-team`. Publication and credit consent are left for the contributor. This is an AI-assisted draft with a public-source work log, without a session export.
2. Read the [live index](https://openrsi.foundation/openrsi-physics/data/commons/index.json), [summaries](https://openrsi.foundation/openrsi-physics/data/commons/text.json), [full card data](https://openrsi.foundation/openrsi-physics/data/commons/p/581.json) and rendered card. Entry `PC-011629` had open status, zero listed solutions, no redirect and no matching [review finding](https://openrsi.foundation/openrsi-physics/data/records/findings/index.json). The UTF-8 statement string had SHA-256 `e87e9a3b80a289536d28c369eb92134da251ab126d93266403434e11bbbb5a9a`.
3. Checked the [bilocality test and ideal table](https://arxiv.org/pdf/1112.4502#page=7), the [network fair-sampling condition](https://arxiv.org/pdf/2501.14027#page=2), and the distinction between [indirect and direct tests](https://arxiv.org/pdf/2104.10700#page=28). Cross-checked the card's [coincidence experiment](https://arxiv.org/pdf/2302.02472#page=4) and [triangle source flags](https://arxiv.org/pdf/2503.24213#page=4). The counterexample uses a joint flag at one relay. It attributes no flaw to those experiments or papers.
4. Screened issues as below, derived the counterexample, then ran the isolated verifier and compared a fresh run to [captured stdout](verification_output.txt).

## Duplicate screen · 1 January 2027 UTC

No existing challenge or resolution covering the defect was found. In [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues), searched `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments` separately for [open issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+is%3Aopen+in%3Atitle%2Cbody%2Ccomments+%22PC-11629%22) and [closed issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+is%3Aclosed+in%3Atitle%2Cbody%2Ccomments+%22PC-11629%22). Each quoted query returned fewer than the 100 requested results. Counts are per query, with overlapping hits.

| Query or group, each term searched separately unless joined by + (AND) or OR | Open | Closed |
|---|---:|---:|
| `PC-11629`, `PC-011629`, `PC-0011629`, `PC 11629`, `PC 011629`, `PC11629`, `PC011629`, `011629` | 0 each | 0 each |
| `PC_11629` OR `PC_011629` OR `PC–11629` OR `PC–011629` | 0 | 0 |
| `PC-00011629` OR `PC0011629` OR `PC 0011629` | 0 | 0 |
| `11629` | 4 | 0 |
| `2104.10700` | 0 | 1 |
| `2302.02472`, `2503.24213`, `2501.14027`, `1112.4502` | 0 each | 0 each |
| `10.1088/1361-6633/ac41bb`, `10.1103/PhysRevLett.130.190201`, `10.1103/nwzw-tqzp`, `10.1103/bqwm-ll5y`, `10.1103/PhysRevA.85.032119` | 0 each | 0 each |
| `network Bell test` | 0 | 1 |
| `network Bell` | 0 | 15 |
| `network nonlocality`, `detection loophole` | 0 each | 7 each |
| `source independence` | 2 | 14 |
| `bilocal` | 1 | 19 |
| `event-ready`, `fair sampling`, `fair-sampling` | 0 each | 2 each |
| `bilocality`, `nonbilocality`, `bilocality inequality`, `bilocal` + `herald`, `bilocal` + `postselection`, `bilocal` + `post-selection`, `network-local` + `heralding`, `entanglement swapping` + `loophole` | 0 each | 0 each |
| `entanglement swapping` + `postselection` | 0 | 3 |
| `independent sources` + `heralding` | 1 | 2 |
| `network` + `detection loophole` | 0 | 1 |

The bare number hits were a reference to issue #11629 in [#16516](https://github.com/OpenRSI-Foundation/physics-commons/issues/16516) and unrelated arXiv suffixes in [#3306](https://github.com/OpenRSI-Foundation/physics-commons/issues/3306), [#7789](https://github.com/OpenRSI-Foundation/physics-commons/issues/7789) and [#12710](https://github.com/OpenRSI-Foundation/physics-commons/issues/12710). The review ID hit [#7480](https://github.com/OpenRSI-Foundation/physics-commons/issues/7480) studies an Elegant Joint Measurement witness. The title phrase hit [#3270](https://github.com/OpenRSI-Foundation/physics-commons/issues/3270) studies the classical triangle set.

After deduplication by issue number, 8 open and 60 closed issues remained. The three challenges cover [chain visibility cutoffs](https://github.com/OpenRSI-Foundation/physics-commons/issues/10963), [two-node distillation](https://github.com/OpenRSI-Foundation/physics-commons/issues/2960) and [key-distribution data](https://github.com/OpenRSI-Foundation/physics-commons/issues/14489). [#6445](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445) bounds separable relays. [#11814](https://github.com/OpenRSI-Foundation/physics-commons/issues/11814) treats mode-dependent loss. None addresses the change of the independent-source null model under PC-11629's trial selection. This is a dated check of public records. Issue indexes can change.
