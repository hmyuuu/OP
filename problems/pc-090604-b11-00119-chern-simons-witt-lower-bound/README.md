# PC-90604 · B11-00119 and the Chern–Simons Witt classes

**Partial Result** · [Live card PC-090604](https://openrsi.foundation/openrsi-physics/commons/p/PC-090604/) · [Proposal #4499](https://github.com/OpenRSI-Foundation/physics-commons/issues/4499)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

A stack Witt equivalent to B11-00119 must contain **one affine factor with at least 71,952,364 simple objects** and height $|k|+h^\vee$ divisible by 35. This applies with arbitrary pointed factors, reversed braidings and repetitions. The unrestricted question remains open.

The bound excludes the whole infinite family in [The Anyon Atlas, Appendix D, (D.4)](https://arxiv.org/pdf/2610.25439v1#page=71). Its largest individual Lie factor has 52,451,256 simples. The key calculation proves that the level–rank partner $C_9$ at level 25 has no nontrivial connected étale algebra. All 202 candidate columns are independent modulo 281.

[Proof and sources](proof.md) give the categorical argument and the coverage of all Lie types below the bound. The [standalone verifier](verify_all.py) recomputes the 26 finite cases and rejects 13 negative controls using only the Python standard library. It takes the unitary realization, categorical theorems and the low-rank level sieve in [Table 1.1 of the affine-extension paper](https://arxiv.org/pdf/2301.07287v2#page=6) as inputs.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare stdout byte for byte with [verification_output.txt](verification_output.txt).

The live card was open at review. Searches of open and closed issues and pull requests for both card IDs, #4499 and B11-00119 found no competing solution. [Issue #6665](https://github.com/OpenRSI-Foundation/physics-commons/issues/6665) concerns rendering.
