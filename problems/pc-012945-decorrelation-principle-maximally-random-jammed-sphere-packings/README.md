# Strict jamming leaves higher correlations undetermined

**Partial Result** for [PC-12945 · Decorrelation principle for maximally random jammed sphere packings in high dimensions](https://openrsi.foundation/openrsi-physics/commons/p/PC-012945/)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Theorem

For each fixed $n\ge3$ and every power of two $d\ge12n$, [proof.md](proof.md) constructs two periodic unit sphere packings that are strictly jammed in every period cell, including all supercells. Both have exactly isotropic contact fabric, no rattlers and mean contact count $2d+o(1)$. They have the same density and **identical vector correlation measures at every order below $n$**. An order-$n$ count using only distances strictly beyond contact differs by a positive constant in the limit.

For $n=3$ the mean counts of ordered equilateral triangles of side $\sqrt{3/2}$ per center tend to $18432/7$ and $24576/7$. The difference survives continuous distance tests of fixed width and isotropic averaging. Both packings have no pair distance between one and $\sqrt{3/2}$. A typical center in either packing sees the same cubic contact graph out to $d$ contact steps with probability tending to one.

**Open gap.** The examples minimize second-moment contact anisotropy, which cannot detect cubic order. They retain a grid, are unsaturated at large $d$ and have redundant constraints. No minimization of a disorder criterion capable of rejecting this crystalline order is proved. The two MRJ limits on the card remain open. The result rules out deducing them from strict jamming, isotropic contact fabric and the asymptotic contact count alone.

## Verification

Run from this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded, offline and standard-library only. It uses integers and exact fractions. The [recorded stdout](verification_output.txt) includes support and rigidity identities, 105,840 induction steps in dimension 16, every effective cross-cell offset for the triplet pair comparison, and separate cycle counts and error bounds for $n=3,4,5,6$. All eight negative controls must be rejected for the run to pass. These finite checks support the analytic proof. They do not establish general rigidity or MRJ optimality by computation.

## Public status check

On 2026-12-30 in Taipei the live card showed open. Searches of the public Physics Commons issues for [PC-12945](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-12945%22), [PC-012945](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-012945%22) and [PC-0012945](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-0012945%22) returned no matching issues. This is a dated search result, with no claim of exhaustive priority.
