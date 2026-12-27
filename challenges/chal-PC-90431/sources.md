# Sources for PC-90431

Reviewed on 27 December 2026. All page references are to the page numbers printed in the specified arXiv PDF. The counterexample uses the public card’s definitions alone. The paper establishes the notation, context and limits of the proof step.

## Card and source of the disputed estimate

| Material opened | What was checked |
| --- | --- |
| [PC-90431, live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090431/) | First bullet of **Best known result**, the four axioms, both growth conventions, definition of the test, and the fixed-tolerance question. The public URL uses a padded identifier. |
| [Live data shard](https://openrsi.foundation/openrsi-physics/data/commons/p/4521.json) | The entry `PC-090431` has `checked` equal to 2026-12-19. The decoded `best_known` string matches the entity-decoded text in the HTML. The date is a card metadata field. No priority or freeze-date inference is needed. |
| [K. Fang, H. Fawzi and O. Fawzi, *Generalized quantum asymptotic equipartition*, v4 PDF](https://arxiv.org/pdf/2411.04035v4) · [version history](https://arxiv.org/abs/2411.04035) | The version cited on the card, dated 2 September 2026, 46 pages. Read pp. 3, 7, 9, 15–17 and 23–24. The two short quotations in `challenge.md` are from pp. 17 and 23. |
| [Publisher record for DOI 10.1007/s00220-026-05719-w](https://doi.org/10.1007/s00220-026-05719-w) | Communications in Mathematical Physics **407**, article 208, published 28 August 2026. The [publisher PDF route](https://link.springer.com/content/pdf/10.1007/s00220-026-05719-w.pdf) returned the article page. The text, equations and pagination were verified directly in the open v4 PDF. |

### Locations in the v4 PDF

| Page | Location | Check |
| --- | --- | --- |
| 3 | Theorem 1, (4) | Asymptotic order for a fixed tolerance. |
| 7, 9 | Notation, Definition 11, (24) | Binary logarithms, unnormalized type-II error minimized over all effects. No division by the acceptance probability. |
| 15–16 | Assumption 24 and Table 2 | Tensor products of one fixed state give admissible singletons. |
| 16–17 | Theorem 25, (69)–(73) | The linear-growth premise and the dependence of the constant. The upper bound uses the complementary tolerance. |
| 23 | Before (126), before (127), after (131), and (132) | The block-size requirements precede the substitution. At $n=2$, $C=d=2$ and $L=2t^3$, that substitution gives $m^3=64/t^3$. |
| 24 | (145), (146) | Lower estimate and the fixed-parameter smoothing comparison. |

## Other papers opened directly

The first six rows below complete the card’s seven linked background sources together with Fang–Fawzi–Fawzi. The next four cover the additional works named in the card text and the proposal’s bibliography. These are context checks. No comparison of record priority or assertion about the strongest known rate rests on them.

| Direct PDF | Pages | Connection |
| --- | ---: | --- |
| [1208.1400 · Second-order asymptotics for quantum hypothesis testing](https://arxiv.org/pdf/1208.1400) | 20 | i.i.d. testing |
| [2508.12901 · Error exponents of quantum state discrimination with composite correlated hypotheses](https://arxiv.org/pdf/2508.12901) | 27 | Composite testing |
| [2605.15174 · Universal quantum resource distillation via composite generalised quantum Stein’s lemma](https://arxiv.org/pdf/2605.15174) | 20 | Generalized Stein setting |
| [2502.15659 · Efficient approximation of regularized relative entropies and applications](https://arxiv.org/pdf/2502.15659) | 25 | Regularization |
| [2610.02134 · A Generalized quantum Stein lemma on von Neumann algebras](https://arxiv.org/pdf/2610.02134) | 12 | Alternative setting |
| [2601.08588 · Sample Complexity of Composite Quantum Hypothesis Testing](https://arxiv.org/pdf/2601.08588) | 7 | Composite sample complexity |
| [2612.22836v1 · Attaining the limits of quantum hypothesis testing](https://arxiv.org/pdf/2612.22836v1) | 41 | Third-order i.i.d. comparison, v1 of 14 December 2026 |
| [1208.1478 · A Hierarchy of Information Quantities for Finite Block Length Analysis of Quantum Tasks](https://arxiv.org/pdf/1208.1478) | 27 | Tomamichel–Hayashi |
| [2408.02722 · Generalized Quantum Stein’s Lemma and Second Law of Quantum Resource Theories](https://arxiv.org/pdf/2408.02722) | 52 | Hayashi–Yamasaki |
| [2408.06410 · A solution of the generalised quantum Stein’s lemma](https://arxiv.org/pdf/2408.06410) | 60 | Lami |

The accepted solution also cites [Yuxuan Zhang, *A square-root remainder for generalized quantum equipartition*, working paper 1.0, 16 December 2026](https://yuxuanzhang1995.github.io/assets/pdf/agentic/generalized-quantum-equipartition-v1.pdf). Its fixed-tolerance conclusion is compatible with this example.

## Duplicate and submission checks

- [All-state issue search](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+is%3Aissue+%22PC-90431%22&state=all&per_page=100) returned two closed issues. Both issue bodies and their comments were reviewed. The [all-state search with the challenge tag](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+is%3Aissue+%22%5BChallenge%5D%22+%22PC-90431%22&state=all&per_page=100) returned zero hits. Further queries are recorded in [log.md](log.md).
- [#3531](https://github.com/OpenRSI-Foundation/physics-commons/issues/3531) is the accepted proposal, opened 19 December 2026. [#3985](https://github.com/OpenRSI-Foundation/physics-commons/issues/3985) is the accepted solution, opened 19 December 2026. Its bounds allow explicit dependence on the tolerance. Neither issue identifies or corrects the false uniform estimate.
- [Physics Commons challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/HEAD/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the field names, type and confirmation options. No issue was filed.

## Snapshot integrity

SHA-256 digests are over the downloaded bytes except for the indicated UTF-8 field, with no extra newline.

| Item | SHA-256 |
| --- | --- |
| Live card HTML, both captures | `30f3ad064f7dbbc6e9dd46556bdbe42a3d93790491ed200bec35b64d5b252a13` |
| `best_known`, decoded JSON field encoded as UTF-8 | `8e2e2e27c77fd110766535cbe767a51f082769e2f1d069a7c389dd8897b7dc71` |
| Fang–Fawzi–Fawzi v4 PDF | `a4ddbcfa40f0f2a77d1fe773eb208451f701625cd0f5c7464da9b6f55cca79d9` |
| All-state GitHub search response | `9bd9eda2d114940a89c4c1744e237b8c1c59903fc7a1e1b6495c031b20062417` |
