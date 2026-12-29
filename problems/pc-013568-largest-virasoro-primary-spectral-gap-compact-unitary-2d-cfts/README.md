# PC-13568 · Gap four at every positive multiple of 72

**Partial Result** · [Physics Commons card PC-013568](https://openrsi.foundation/openrsi-physics/commons/p/PC-013568/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The construction in [proof.md](proof.md) gives a compact, unitary, bosonic full CFT with a unique vacuum and **all-spin Virasoro-primary gap exactly four** for every $c_L=c_R=72n$ with $n\ge1$ integral. Thus $\Delta_{\max}(72n)\ge4$. The unrestricted supremum at these charges could be larger.

The key case is $c=72$. The [earlier construction](https://arxiv.org/abs/2611.23231) realizes gap three there and identifies lowering the central charge for gap four as a next step. We use an [extremal rank-72 lattice](https://arxiv.org/abs/1008.2862) with a subgroup of order 25,200, together with momentum–winding exchange. The proof handles a mixed gauging anomaly for nonperfect groups and bounds every nonidentity twisted sector below by $9/2$. A norm-eight orbit supplies a dimension-four primary. In fact at least 246,753 independent scalar primaries occur at this dimension.

| Scope | Conclusion |
|---|---|
| All theories in the card | Lower bound four at every $72n$ |
| Ordinary finite gaugings of parents with a chiral weight-one current on either side | Upper bound four for $c\ge10$, attained at every $72n$ |
| Even unimodular momentum–winding parents with the specific lifts in the proof | Rank 72 is the first possible rank for gap four |

The all-CFT fixed-charge optimum and its large-$c$ growth remain open. This sequence has constant gap. It establishes no positive asymptotic slope. The result uses standard full-CFT finite gauging, including its sewing and symmetry-defect rules, and the published lattice theorem. [Sections 2–4](proof.md) state the dependencies. The proof gives the additional anomaly calculation and the spectral argument.

## Reproduction

Run from this directory with Python 3.8 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The second command succeeds silently on a byte match. [verify_all.py](verify_all.py) is single-threaded, reads no data files, uses no network, and uses only integers and exact rational arithmetic from the standard library. It checks both possible character sets, all 350 elements fixing the lines individually for each choice, the remaining twist inequalities, sign and anomaly calculations, theta coefficients and current norm identities. Ten deliberate mutations must fail at the intended checks. See [verification_output.txt](verification_output.txt) for the full expected output.

These checks verify the finite calculations. They do not independently establish the lattice theorem, the CFT framework or the full analytic proof.

## Public record checked on 2026-12-30

The live card was open and matched the supplied statement. Searches of the public Physics Commons tracker for [PC-13568](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13568%22), [PC-013568](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013568%22) and [PC-0013568](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013568%22) found a [related problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/7286) and no competing solution under those identifiers. The sources checked did not reveal a prior version of this rank-72 construction. Priority is subject to further literature review.

