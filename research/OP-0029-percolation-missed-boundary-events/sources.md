# Evidence for the boundary-event proposal

Checked 21 December 2026. I found no matching Physics Commons problem or issue and no later resolution of the stated limit in the searches below. These are dated search results. New submissions, indexing delays and differently worded results can change the assessment.

## Primary papers

I opened both primary PDFs directly, checked the versioned files against the current arXiv records, and compared the quoted mathematical content with the pages listed below.

### Lucas Flammant

*A finite-graph conjecture related to θ(p_c)=0 for Bernoulli bond percolation on ℤ^d*. [arXiv record and history](https://arxiv.org/abs/2609.03492) · [v2 PDF](https://arxiv.org/pdf/2609.03492v2). The record gives 3 September 2026 for v1 and 4 September for v2. The date typeset under the author is 7 September. The draft uses the arXiv revision date. Some search hits still show the original title.

| PDF location | What was checked |
|---|---|
| [p. 2, introduction and §2](https://arxiv.org/pdf/2609.03492v2#page=2) | The author explicitly describes the general case as open. The model permits parallel edges, a common Bernoulli parameter and extra randomness. |
| [p. 3, Definition 2.1](https://arxiv.org/pdf/2609.03492v2#page=3) | Monotonicity applies to each conditional probability given all edge states. Event indicators need not be functions of those states. |
| [p. 3, Conjecture 2.2 and Eq. (2.1)](https://arxiv.org/pdf/2609.03492v2#page=3) | One universal success factor $\varphi(\varepsilon)\to1$ must work for every allowed model. The conditional formulation requires positive hit probability. |
| [p. 3, Theorem 2.3](https://arxiv.org/pdf/2609.03492v2#page=3) | The origin and the whole boundary must lie on the boundary of the outer face in one fixed planar embedding. The success factor is $1-2\sqrt{\varepsilon}$. |
| [p. 5, Proposition 2.5 and proof](https://arxiv.org/pdf/2609.03492v2#page=5) | In the relaxed model, $5n$ fair bits index a family over all $2n$-subsets. A subset qualifies if all its bits are open, and its event requires at least $n$ additional open bits. Qualification and joint success therefore have thresholds $2n$ and $3n$ respectively. These qualifications replace actual paths. |
| [pp. 14–16, §4](https://arxiv.org/pdf/2609.03492v2#page=14) | The discussion explains the dependence of the proof on planar exploration order and the difficulty of extending it. |

**Equivalence.** Write $`S=\bigcup_b(C_b\cap A_b)`$. Since $S\subseteq H$, the draft's failure probability equals $1-\Pr(S)/\Pr(H)$. The paper's bound gives $0\le D(\varepsilon)\le1-\varphi(\varepsilon)$. Conversely, the proposed limit gives a valid factor $1-D(\varepsilon)$ on $(0,1)$. Set the factor to zero for $\varepsilon\ge1$. When $\Pr(H)=0$ the paper's unconditional inequality holds automatically. This accounts for every parameter in the original formulation.

### Joost Jorritsma

*Exploration-based proof of the Kozma–Nitzan inequality*. [arXiv record and history](https://arxiv.org/abs/2612.12949) · [v1 PDF, 8 December 2026](https://arxiv.org/pdf/2612.12949v1).

[Page 1, Eq. (1)](https://arxiv.org/pdf/2612.12949v1#page=1) gives, after relabeling,

```math
\Pr(H\cap\{o\leftrightarrow t\})\ge \Pr(H)\min_{b\in B}\Pr(b\leftrightarrow t).
```

When $A_b$ is connection to a common $t$, concatenation of open paths gives $`S=H\cap\{o\leftrightarrow t\}`$. Equation (1) then gives failure at most $\varepsilon$. On the same page, Theorem 1, Eq. (2), compares the same increasing function of two clusters, one rooted at the origin and one at a minimizing boundary vertex. Neither statement directly covers a different full-configuration event for every boundary vertex. The five-spoke example in the proposal also rules out simply transferring the factor $1-\varepsilon$.

**Later-work search.** Used the exact arXiv ID, both titles and combinations of Flammant, percolation, increasing events, boundary, proof, counterexample, gluing, Kozma–Nitzan and cluster inequality. Searched the web, arXiv full text and targeted Zenodo and GitHub results. The question here concerns arbitrary events in finite volume. Its motivation in terms of an infinite critical cluster is a separate claim.

## Physics Commons catalogs

Read the live JSON endpoints in full. The founding file reported generation on 17 December 2026 at 20:44:03 UTC. The contributions file included 556 problems, 2,220 solutions and additional revision, activity and review data. Searches covered decoded records, including statements, sources and results, regardless of status. For phrase matching I folded case and diacritics and replaced runs of punctuation or spaces by one space.

| Snapshot | Size in bytes | SHA-256 |
|---|---:|---|
| [Founding collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 26,585,156 | acad9b080d629030937260840d1526c37c9013bc5c49a68c2d0e2069dda7493a |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 10,011,575 | bd47796f87c1ef0690650c4b5f5dfaf660a7e2610499922a5a6200c1d57018fd |
| [Additional benchmark catalog](https://openrsi.foundation/openrsi-physics/data/commons.json) | 772,063 | c79b5448bde1984d156879891964c1e308481d0dbfbea06930f979ae00564026 |

Matching record counts by section follow. Several sections share records.

| Term or substring | Founding problems (5,688) | Contributed problems (556) | Solutions (2,220) | Benchmark problems (85) |
|---|---:|---:|---:|---:|
| 2609.03492, Flammant, 2612.12949, Jorritsma, each | 0 | 0 | 0 | 0 |
| percolation | 125 | 11 | 16 | 1 |
| bond percolation | 11 | 3 | 2 | 1 |
| increasing event | 1 | 0 | 1 | 0 |
| boundary vert | 3 | 1 | 0 | 0 |
| Kozma | 2 | 1 | 0 | 0 |
| Nitzan | 3 | 1 | 2 | 0 |

“Finite graph conjecture”, “boundary event”, “boundary connection”, “high probability connectivity”, “conditional connectivity” and “pre FKG” had zero hits throughout. The “increasing event” substring hits were “nonincreasing events” in PC-346 and its solution. The only other hits for “percolation” were four entries in founding metadata. Inspected the topic titles and the closest statements, including the shared background reference for PC-90507.

## GitHub issues, all states

Used the GitHub connector for [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with the repository qualifier, is:issue and quoted terms, up to 100 results per search. Leaving the state unrestricted includes open and closed issues. For the main searches I repeated them with explicit open and closed filters. The two disjoint sets reproduced the unrestricted IDs. The [work log](log.md) retains the broad set.

| Query | Open | Closed |
|---|---:|---:|
| [2609.03492](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%222609.03492%22) | 0 | 0 |
| [Flammant](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22Flammant%22) | 0 | 0 |
| [percolation](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22percolation%22) | 43 | 22 |
| [bond percolation](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22bond+percolation%22) | 8 | 5 |
| increasing events | 5 | 0 |
| boundary vertices | 5 | 5 |
| boundary vertex | 10 | 4 |
| boundary events | 1 | 0 |
| finite-graph conjecture | 1 | 3 |
| Kozma | 1 | 0 |
| Nitzan | 1 | 4 |

Explicit title, body and comment searches for Flammant and 2609.03492 also returned zero in both states. Additional searches for 2609.03492v2, 03492, Jorritsma, 2612.12949, high-probability connectivity, conditional connectivity, pre-FKG and the hyphenated Kozma–Nitzan pair returned zero. Single-word and combined topic searches help catch references that punctuation-sensitive searches miss.

### Closest records reviewed

- [PC-90507 / #3762](https://github.com/OpenRSI-Foundation/physics-commons/issues/3762) asks about successive two-point probabilities along an axis of the infinite square lattice. There is no family of vertex events.
- [PC-90130 / #1678](https://github.com/OpenRSI-Foundation/physics-commons/issues/1678) asks for a constant lower bound joining critical three-dimensional arms across scales. Its domains, parameters and target ratio differ.
- [PC-90261 / #2551](https://github.com/OpenRSI-Foundation/physics-commons/issues/2551) concerns two crossings on a graph generated by random walks.
- [#4685](https://github.com/OpenRSI-Foundation/physics-commons/issues/4685) compares directional derivatives for increasing bond observables in a three-dimensional Ising model. [#2192](https://github.com/OpenRSI-Foundation/physics-commons/issues/2192) reviews a wall-transfer argument in a layered model.

The [current problem template](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) supplied the heading order and confirmation wording. Contributor identity and consent remain for the human proposer.

## Reproduce the main catalog table

Place the three linked snapshots in the local audit_inputs directory. This optional Python snippet reruns the four columns of the table. Use the hashes above to distinguish snapshots from subsequent catalog updates.

```python
from pathlib import Path
import json, re, unicodedata

def norm(s):
    s = unicodedata.normalize("NFKD", s.lower())
    return re.sub("[^a-z0-9]+", " ", "".join(c for c in s if not unicodedata.combining(c))).strip()

terms = ("2609.03492", "Flammant", "2612.12949", "Jorritsma", "percolation",
         "bond percolation", "increasing event", "boundary vert", "Kozma", "Nitzan")
for name in ("commons_founding.json", "commons_contributions.json", "commons.json"):
    data = json.loads((Path("audit_inputs") / name).read_bytes())
    for section in ("problems", "solutions"):
        if section not in data:
            continue
        rows = data[section]
        pairs = rows.items() if isinstance(rows, dict) else enumerate(rows)
        counts = dict.fromkeys(terms, 0)
        for key, row in pairs:
            s = norm(str(key) + " " + json.dumps(row, ensure_ascii=False))
            for term in terms:
                counts[term] += norm(term) in s
        print(name, section, len(rows), counts)
```
