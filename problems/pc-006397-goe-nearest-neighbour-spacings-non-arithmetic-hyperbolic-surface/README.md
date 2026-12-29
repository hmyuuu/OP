# PC-6397 · Forced zero spacings on asymmetric hyperbolic surfaces

**Partial Result** for [Physics Commons PC-006397](https://openrsi.foundation/openrsi-physics/commons/p/PC-006397/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

A surface can meet all of the card's hypotheses and still have a large fraction of exactly repeated high-energy levels. The result gives a finite test once the action of the geometric commensurator on cosets of the surface group is known. **GOE convergence requires that any two cosets can be exchanged by a single group element.** When the test fails, the real representation of this finite action gives an explicit positive lower bound on the frequency of zero gaps.

All bounds below use the card's inclusive window, with multiplicity, and take the energy to infinity on each fixed surface.

| Example | Proved lower bound on the liminf fraction of zero gaps |
|---|---:|
| Genus 14, commutative algebra of sheet intertwiners | $3/7$ |
| Genus 164269, affine group over a field of order 729 | $87541/88452$ |
| Genus 673921, no covering onto a smaller smooth surface | $163669/181440$ |

Two infinite families let this lower bound approach one. In one family the deficit of the bound from one is of order $1/\sqrt{g}$, optimal in its power of the genus for this representation argument. In the other family every proper covering quotient is singular. All examples have trivial full isometry group and are non-arithmetic.

**What stays open** is the existence of even one surface with the requested GOE limit. Section 4 gives an explicit genus-three candidate whose full geometric commensurator equals its surface group. It passes the necessary test. We have no proof of GOE convergence for it. These exclusions do not refute the existential claim.

## Files and reproduction

* [proof.md](proof.md) contains the theorems, construction, proofs, sources, comparison with earlier work and precise scope of the computations.
* [verify_all.py](verify_all.py) checks the finite certificates using Python standard-library integers and rational numbers, including character calculations for five symmetric groups. It needs no data files, network, random inputs or worker processes.
* [verification_output.txt](verification_output.txt) records standard output. In that transcript, `Z1`, `Z2` and `Z10` count starting indices of runs of at least one, two and ten zero gaps respectively, as fractions of the window. `D` is the numerator in the upper bound $D/n$ for the limsup fraction of positive gaps. `rank` counts orbits on ordered pairs of sheets.

Run from this directory to print the certificate and then compare a fresh run byte for byte.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on equality. Each of ten deliberately corrupted inputs or computations must be rejected for the expected reason. The program checks finite calculations. The analytic and geometric proofs require expert review, including the external inputs specified in §8. The deck-group and gap arguments are independent of the classification of finite simple groups. The stronger no-intermediate-quotient result for the symmetric family uses a classification theorem.

## Public context

On 2026-12-30 (Asia/Taipei), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006397/) displayed open status. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) over titles, bodies and comments returned no matching issues under `PC-6397`, `PC-006397` or `PC-0006397`. Related work on another card is discussed in §8.3. Searches cannot establish priority. No submission or other public post was made.

