# PC-11624 · Sequential Bell locality on two qutrits

**Partial Result** for [PC-11624](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11624) (PC-011624).

For every positive integer $K$, the [Horodecki states](https://arxiv.org/pdf/quant-ph/9806058) with
$$
3<\alpha\le 3+\frac{7}{25K}
$$
are PPT entangled and admit a causal local model for every experiment on up to $K$ copies. Both parties can use arbitrary collective instruments of any finite depth, including filters of arbitrarily small positive success probability before the settings are chosen.

[The proof](proof.md) gives a stronger algebraic bound. For two copies it covers $\alpha=3+309/2182$ and extends beyond $3.142571$. It also gives full-dimensional balls of radius $1/(150K)$ in trace norm and an unlimited-copy result when one party processes fixed blocks of at most $K$ copies with only classical information passing between blocks.

**The unrestricted question remains open.** This rules out a universal finite copy cutoff even in local dimension three. The certified interval shrinks toward a separable state as $K$ grows. The exact cutoff of the convex decomposition in the proof is not a Bell violation threshold.

## Reproduce

Use Python 3.9 or later with the standard library. From this directory run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -IB verify_all.py
```

The expected exit status is zero. Compare with [verification_output.txt](verification_output.txt). The [verifier](verify_all.py) uses exact arithmetic, rational enclosures and symbolic identities. It checks both two-copy examples and requires all 19 negative controls to fail. The proof supplies the arguments for arbitrary copy budgets and measurement depth.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

