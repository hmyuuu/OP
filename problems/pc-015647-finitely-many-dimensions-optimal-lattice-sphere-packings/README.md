# PC-15647 · A section obstruction to globally optimal lattice packings

**Partial Result** · [Physics Commons PC-015647](https://openrsi.foundation/openrsi-physics/commons/p/PC-015647/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

Normalize the shortest lattice vector to length $\sqrt2$. In dimensions **10 and 11**, an explicit nonlattice packing is strictly denser than **every lattice containing a copy of either $E_7$ or $D_8$** at the same minimum. The section need not be primitive. The result also excludes nearby shapes. No hypothesis is placed on the complementary lattice or the shifts used to join the layers.

| Dimension | Upper bound on center density in the exact section class | Explicit nonlattice center density |
|---|---:|---:|
| 10 | $1/(16\sqrt3)$ | $5/128$ |
| 11 | $1/(12\sqrt6)$ | $9/256$ |

In dimension 10 the restricted bound is sharp, with a unique lattice up to isometry. Section 6 of [the proof](proof.md) shows why an $E_8$ section is forced at equality. Sharpness in dimension 11 is open.

The exclusion still applies to images $TF$ of either root lattice if all squared singular values of $T$ lie in $[1-\eta,1+\eta]$. One may take $\eta=1/150$ in dimension 10 and $\eta=1/500$ in dimension 11. These constants refer to the strict comparisons with the nonlattice examples. The sharp dimension-ten bound in the table concerns the exact section class.

### Further results

* Both exact bounds hold for one translate of the given root lattice over each site of any lattice in the orthogonal complement. The choices of translate can be nonperiodic.
* For $D_8$ over a planar lattice in dimension 10, the sharp bound even permits an independent rotation at each site. The dimension-eleven assertion uses aligned fibers.
* In dimension 9, even independently rotated $D_8$ layers at arbitrary heights have center density at most $1/(16\sqrt2)$, attained. This is a geometric result concerning the extension discussed after [Theorem 13 of arXiv:2607.25254](https://arxiv.org/pdf/2607.25254). It leaves the continuous linear programming question open.
* In dimension 13, a globally optimal lattice containing $E_7$ must have projected squared minimum $a$ satisfying $17/20<a$ and $a^6\le256/243$.

The main ingredients are an inequality for three shifts on the $D_8$ torus and a norm built from 56 weights on the $E_7$ torus. In the latter case a four-edge loop too short to represent a nonzero lattice vector supplies a second constraint. Both reduce continuous families of shifts to low-dimensional inequalities. The projection estimate from covering radius alone gives no positive base spacing for $D_8$. For $E_7$ in dimension 10 that estimate combined with the rank-three Hermite bound would give only $D\ge1/8$ for squared volume per center. The new bound is $D\ge3/4$.

## Exact open boundary

The [finiteness conjecture](https://arxiv.org/abs/2212.05119) remains open. Lattices outside the excluded section neighborhoods may still match or beat the comparison packings. There is no assertion that any dimension has been removed from $\mathrm{OPT}_{\rm Latt}$. The nonlattice examples and their densities are established constructions. The claimed new results concern the upper bounds, rigidity and exclusions in [proof.md](proof.md).

## Reproduce

From the directory containing the four files, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. Omit the pipe to see the report. [verify_all.py](verify_all.py) uses only the Python standard library, one thread, integers and exact rational arithmetic with outward root bounds. It reads no data files and makes no network calls. [verification_output.txt](verification_output.txt) is the captured standard output.

The verifier enumerates codeword pairs, the weight orbit, simplex edge cuts, gluing cases and the terminal intervals and rectangles in the proof. It also checks the distorted-section margins and requires eleven deliberate mutations to fail for their specified reasons. The classical low-rank Hermite bounds are inputs. The mathematical reductions and geometric arguments are proved in writing and require expert review.

## Public status check

On 2026-12-30 in Taipei the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015647/) displayed open status. Searches of the public Physics Commons issue tracker in titles, bodies and comments returned no matches for [PC-15647](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15647%22), [PC-015647](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015647%22), [PC-0015647](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015647%22), or the distinctive title phrase. This is a search snapshot. Priority has not been independently established. No submission was posted.
