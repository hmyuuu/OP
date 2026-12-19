# PC-90376 · Persistent ambiguity bounds 1,504 ≤ M₅ ≤ 403,456 for five-station closure traces

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Problem:** [PC-90376](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90376) ([proposal #3376](https://github.com/OpenRSI-Foundation/physics-commons/issues/3376)) — *How many inequivalent polarized visibility arrays can share the same quadrilateral traces on five stations?*
- **Status:** Partial result (improves both bounds over the proposal baseline $256 \le M_5 \le 810\thinspace 496$)
- **Scope:** Unrestricted five-station physical arrays $V_{ji} = V_{ij}^\dagger \in GL_2(\mathbb{C})$ modulo gain equivalence $W_{ij} = \varepsilon G_i V_{ij} G_j^\dagger$ with a common sign $\varepsilon \in \lbrace +1, -1 \rbrace$ and fixed station labels. The exact integer value of $M_5$ remains open.

## Headline result

```math
1\thinspace 504 \le M_5 \le 403\thinspace 456.
```

| Quantity | Proposal baseline (`#3376`) | This entry | Method |
|---|---:|---:|---|
| Persistent lower bound on $M_5$ | `256` | **`1,504`** | 71 exact-integer contraction-certified roots (`29` with $d=+1$ giving `592` images; `42` with $d=-1$ giving `912` images) at the shared nonzero target $t_{ijkl} = (95000 + \mathbf{1}_{i+k\equiv j+l \pmod 5})/100000$, separated by $GL_2$-invariant determinant/polarization signatures with explicit error allowances |
| Persistent upper bound on $M_5$ | `810,496` | **`403,456`** | Fixing two rows (`3` shared-column traces fix residual conjugation), keeping all six column ratios of each remaining row in $\mathbb{P}^4$, distributing the `9` bilinear equations into `56` balanced assignments, and optimizing the three-matrix spanning tree separately per row and assignment |

- **Exactness & persistence:** Every lower-bound witness passes exact integer box-contraction inequalities ($\Vert x\Vert_\infty \le 9$, $\Vert F(x)\Vert_\infty \le 10^{-40}$, $\Vert R\Vert_\infty \le 10^{10}$, $\Vert I - R J_C(x)\Vert_\infty \le 10^{-20}$) with $M = 10^{64}$, ensuring local real sections across a nonempty Euclidean open set of physical arrays with all measured traces nonzero.
- **Independent checks in `verify_all.py`:** `8,520` ordered two-channel matrix trace checks, `14,910` complex signature entries checked by determinant polarization, exact $42\times 48$ symmetric-difference Jacobian checks for both $d=+1$ and $d=-1$, and two failing negative controls (coordinate displaced by $10^{-3}$ rejected by residual check; duplicate signature rejected).

## Reproducing

Python 3.10+ standard library only (single-threaded, offline):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -B -IS -W error verify_all.py > verification_output.txt
```

Output matches [verification_output.txt](verification_output.txt) byte for byte and ends with `PASS: 1504 <= M_5 <= 403456 verified` (including under `-O`, since `require()` does not rely on `assert`).

## Files

- [proof.md](proof.md) — full proof of both bounds, contraction/Lipschitz bounds, separation invariants, multihomogeneous Bézout distribution, and open-set descent
- [verify_all.py](verify_all.py) — standalone stdlib exact-integer verifier with 71 embedded seeds, independent matrix/Jacobian checks, negative controls, and 56-assignment tree optimization
- [verification_output.txt](verification_output.txt) — verbatim replay output
- [sources.md](sources.md) — opened primary sources
- [log.md](log.md) — chronological UTC work log
- [trace/](trace/) — sanitized timestamped AI research trajectory
- [SHA256SUMS](SHA256SUMS) — file checksums
