# Two-way key of the Vollbrecht–Wolf activator η₈

**[PC-14811 / PC-014811](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14811) · Partial Result**

The sign of the two-way key rate remains open. The unrestricted rate satisfies
**0 ≤ K_D(η₈) < 0.076304522427 bits per copy**, with an exponential strong converse above the exact threshold in [the proof](proof.md).

* A protocol that always outputs a bit with joint trace-distance error at most 1% needs at least **49 copies**, or **56** if agreement is perfect. Section 6 gives a separate bound for heralded success.
* The threshold equals the one-copy relative entropy of entanglement. Two copies give exactly twice that value. Section 5 relates any strict block improvement to distillation of a specific Werner state.
* Even allowing correlated comparisons, the relative entropy to the known tensor-stable certified family exceeds **0.000023316710692 bits per copy**. This limits that method of proving zero key. It gives no positive lower bound on key.

## Reproduce

Run in this directory with Python 3.10 or later. No external packages, data files or network access are needed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py
```

[The standalone verifier](verify_all.py) checks the finite calculations with integers and rational enclosures. It rejects six deliberately corrupted inputs. [Recorded stdout](verification_output.txt) includes those expected rejections. [Proof and references](proof.md) include the all-copy arguments, the scope of the literature check and the public source of the auxiliary certificate.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
