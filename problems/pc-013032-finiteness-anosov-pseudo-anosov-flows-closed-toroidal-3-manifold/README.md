# PC-013032 · Finiteness of Anosov and pseudo-Anosov flows

**Status — Partial Result**

[Physics Commons problem PC-13032](https://openrsi.foundation/openrsi-physics/commons/p/PC-013032/)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Proposed result

For transitive pseudo-Anosov flows on a closed, connected, orientable toroidal 3-manifold, finiteness of orbit classes on a common finite cover implies finiteness on the original manifold. Equivalences preserve the orientation of orbits and may change the marking of the manifold.

Combined with [the virtual finiteness theorems B and F](https://arxiv.org/pdf/2608.13526v1), this would prove finiteness for all transitive pseudo-Anosov flows on graph manifolds, including transitive Anosov flows. It would also cover transitive flows that are skew on each hyperbolic JSJ piece.

[The proof](proof.md) compares deck groups under self-orbit equivalences. The key step derives a finite-index group of base surface twists on each free Seifert piece. It uses a winding-number argument and the marked twist statement of Corollary 5.17 of the cited preprint. Section 10 lists the external results used.

**Remaining cases** include nontransitive flows and general transitive flows with hyperbolic JSJ pieces. The proposed descent proof requires expert review. The live card was open on 2026-12-30. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matching issue under PC-13032, PC-013032 or PC-0013032.

## Verification

Run from this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) uses the standard library, one thread, exact integers and rational numbers, and no network access. It checks 88 surface types, 10,425 framing signatures, 5,070 handle corrections, 8,384 primitive slopes, a six-class deck cocycle example and a cyclic sign action. It rejects 11 negative controls.

[Recorded stdout](verification_output.txt) is reproducible byte for byte with exit code 0. The checks cover arithmetic and finite examples. They leave the general proof and the geometric inputs to mathematical review.
