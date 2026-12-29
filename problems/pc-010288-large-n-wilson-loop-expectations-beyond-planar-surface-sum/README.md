# A finite surface sum for two-dimensional Wilson loops at every coupling

**[PC-10288](https://openrsi.foundation/openrsi-physics/commons/p/PC-010288/) · Partial Result · part (ii)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Theorem 1 in the proof](proof.md) gives a finite sum over rooted spherical maps for any fixed closed lattice walk in two dimensions, including self-intersections, inverse traversals and spurs. It applies to the Wilson action with both orientations, at every real coupling, for every increasing finite-subgraph exhaustion with free boundary. Strings factorize. **The higher-dimensional problem in part (i) remains open here.**

The construction uses a spanning tree in the planar dual. At an edge crossed by the tree, read the sides coming from the boundary or the parent square in cyclic order around each edge polygon. Insert a copy of the child square exactly between successive equal directions. The weight of that polygon is the mixed free cumulant of the incoming signs computed from the one-plaquette moments. Other edge polygons carry signed Catalan weights. No square occurs more often than the length of the walk.

For example, at $\beta=1$ the commutator of two adjacent plaquette loops has value $207/256$. Changing the dual tree in the example of §5 changes the number of maps from 133 to 151. The weighted sum stays fixed. The proof establishes this invariance as a polynomial identity in the individual face moments.

**Theorem 2** gives the joint large-rank and mesh limit for fixed strings on a fixed coarse grid. For microscopic area $s=-2\log(1-1/(4\beta))$ and bounded coarse areas, it computes the order-$s^2$ correction with remainder $O(N^{-2}+s^3)$. In particular a twice-traversed square of coarse area $A$ has expectation

$$
e^{-A}(1-A)+\frac{A e^{-A}}{12}s^2+O(N^{-2}+s^3).
$$

The proof compares this construction with [the original planar map expansion](https://arxiv.org/html/2411.11676v2), [the scaling question in §1.6](https://arxiv.org/html/2508.13827v2) and [earlier cumulant formulas for powers of simple loops](https://arxiv.org/abs/2612.21126). It makes no claim about the precise radius of the original expansion.

## Reproduction

Use Python 3.9 or later with the standard library. The verifier is deterministic, single-threaded and offline. It uses integers and exact rational arithmetic.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected stdout is [verification_output.txt](verification_output.txt). A byte comparison on a system with `cmp` is

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) compares a direct enumeration of rotation systems against centered free-word calculations in 460 cases. Additional checks cover series reversion, the correction term and finite-rank integration by parts. Eight deliberately altered calculations must fail their target equalities. Each expected failure prints `REJECT`. An unexpected equality or a failed positive test stops the program. The finite checks supplement the proofs in §§2–7.

## Public record check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010288/) displayed **open**. Searches of public repository issues and pull requests, including closed entries, found no competing submission under [PC-10288](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-10288%22), [PC-010288](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-010288%22) or [PC-0010288](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0010288%22). A title-phrase search found [issue 7037](https://github.com/OpenRSI-Foundation/physics-commons/issues/7037) on the neighboring threshold problem PC-10287. The proof uses no results from that submission. These checks are a dated search, without a claim of exhaustive priority.
