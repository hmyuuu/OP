# OP-0014 · Path correlations in the arboreal gas

**Recommendation — ready to propose for human review.** [The draft](proposal.md) asks whether two disjoint vertex pairs in a weighted random forest are always nonnegatively correlated in their connectivity. A proof settles the question for every finite graph. One strict negative example refutes it.

[Çiçeksiz and Ravichandran’s Conjecture 6.2](https://arxiv.org/pdf/2610.00549v1#page=35) states exactly this problem. A [14 December 2026 paper](https://hexagonmath.org/pdf/2612.02026v1#page=4) still calls it open. A [16 December result](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=4) rules out additional graph families. No general resolution or duplicate appeared in the public searches on 19 December 2026. [Commons Problem 63](https://openrsi.foundation/openrsi-physics/#commons) concerns the sign of **edge occupation**. The two signs can differ even on a square.

## Package

| File | Use |
|---|---|
| [proposal.md](proposal.md) | Draft in the order of the [current issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) |
| [sources.md](sources.md) | Direct PDF links, page references, formula checks and scope of the partial results |
| [log.md](log.md) | Literature search and live deduplication audit, including positive hits and search limitations |
| [verify_all.py](verify_all.py) | Standalone Python 3 regressions and optional small rational witness checker |
| [verification_output.txt](verification_output.txt) | Unedited standard output of the default run |

## Reproduce locally

Run from this directory with Python 3.9 or newer. No network access or third-party packages are needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_all.py | diff -u verification_output.txt -
```

An exact replay prints no diff. The program uses integer subset weights and exact fractions. One method skips cycles as it builds the forest. The second visits every subset, counts connected components by traversal and tests acyclicity by the edge count. The program compares both methods on the four-cycle grid, all 1,088 labelled graphs with four or five vertices at unit weight and a heterogeneous 11-vertex example. It also checks polynomial identities, the distinction from edge occupation and 17 deliberate failures. These are finite regressions. No proof of the general sign is claimed.

## Test one proposed disproof

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
printf '%s\n' '{"n":4,"terminals":[1,2,3,4],"edges":[[1,3,1,1],[1,4,1,1],[2,3,1,1],[2,4,1,1]]}' | python3 -I -B verify_all.py --check -
```

This deliberately unsuccessful witness gives $Z,U,V,W=15,6,6,4$ and $\Gamma=24$. Its exit code is **1**. A path may replace the final dash. The three fields are required, with no duplicates or extras.

- `n` counts vertices labelled $1$ through $n$. Isolated vertices are allowed.
- `terminals` is an ordered list of four distinct labels. Pair the first two and the last two.
- Each row of `edges` has integer entries `[u,v,p,q]` with $`1\leq u<v\leq n`$ and a positive reduced fraction $p/q$. Use each unordered pair once. Parallel edges can be combined by summing weights.

In witness mode, exit **0** requires strict negativity, **1** means a valid nonnegative example and **2** means invalid or unsupported input. The checker limits enumeration to 20 edges because the worst-case cost is exponential. Larger examples remain eligible with independently reproducible exact arithmetic. The no-argument mode returns **0** for successful tests.

## Before any public submission

No material was posted. The contributor line is a placeholder. The human proposer must supply their own credit details and decide the four confirmation and consent items. There is no public materials or AI trajectory link. The local log records the research steps and is not a full session export. The searches are dated and cannot exclude unpublished work or inaccessible issues.
