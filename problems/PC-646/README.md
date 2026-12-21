# PC-646 · A strict extension of the planar rigidity bound

**Partial result.** The [roughening block](https://openrsi.foundation/openrsi-physics/#commons/p/PC-646) asks whether translation-breaking Gibbs states first appear at a single inverse temperature strictly above the bulk critical inverse temperature. It is listed separately from PC-13161 in the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/).

For the zero-field, unit-coupling nearest-neighbour model on $\mathbb Z^3$, the argument gives a translation-breaking Gibbs state at **every**

```math
 \beta\ge\beta_0,\qquad \beta_0=\tfrac12\log(3011/1250)\in(0.4395643490,0.4395643491).
```

The means immediately above and below the boundary-imposed split differ by more than $1/2$, uniformly in box size. This extends the classical sufficient range $`\beta>\tfrac12\log(1+\sqrt2)`$ from [van Beijeren](https://doi.org/10.1007/BF01614092). If the threshold in PC-646 exists it is at most the new bound. Existence of that threshold and the warmer ordered interval with only translation-invariant states remain unresolved.

[proof.md](proof.md) gives the derivation. Reflection produces agreement and disagreement spins. Some three-bond connections through the first reflected layer are retained when projecting onto the middle plane. The argument bounds the conditional odds of every observed edge even with all other observed edges fixed. The independent marking probability is a parameter of the proof. Its effect is summed exactly. No Monte Carlo, numerical bootstrap, empirical estimate or critical-exponent prediction is used.

## Reproduction

From this directory, use Python 3.10 or later with only its standard library.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
~~~

The expected output is [verification_output.txt](verification_output.txt). The four rejected negative controls are expected during a successful run. Both commands below must return a nonzero status.

~~~sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
~~~

[verify_all.py](verify_all.py) checks all 128 closed intervals using exact rational arithmetic and verifies the scalar comparisons. It also enumerates local colour assignments and a complete $2\times2\times3$ example. The mathematical reduction and infinite-volume argument require review. The official gated package returned HTTP 401 to an unauthenticated request. There is **no Lean verdict** or claim of a full formal proof.

## Sources and record

The problem is discussed by [Friedli and Velenik](https://doi.org/10.1017/9781316882603.004). For related reflection arguments see [Aizenman](https://arxiv.org/abs/2509.02850) and [Jiang and Lang](https://arxiv.org/abs/2611.27805). The comparison uses the [exact planar critical point](https://arxiv.org/abs/1006.5073) and [planar magnetization formula](https://arxiv.org/abs/1103.3347).

[log.md](log.md) records the source checks, parameter selection, tests and limitations. Public searches found no competing live PC-646 solution at the time checked. This is a search snapshot. No priority or independent validation is claimed. The original session remains intact. No materials were posted.

STATUS: PARTIAL
