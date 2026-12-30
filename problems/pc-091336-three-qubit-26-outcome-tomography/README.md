# PC-91336 · Rank-one tomography of pure three-qubit states

**The new lower bound is $n_1(8)\ge 25$.** This narrows the previous range $24\le n_1(8)\le 26$ to **$25\le n_1(8)\le 26$**. Whether 25 outcomes suffice remains open.

[PC-91336](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91336) ([proposal #11386](https://github.com/OpenRSI-Foundation/physics-commons/issues/11386), OP-0053) asks whether 26 rank-one outcomes suffice. Jihun Kim had already answered **yes** in [*An Explicit 26-Measurement Phase-Retrieving Frame in C8: A Five-Parameter Family and Its Exact Boundary*](https://doi.org/10.5281/zenodo.22860179) (proof candidate, v2, 20 September 2026). Theorem 1 and Corollary 3 give a polynomial sampling frame that yields a rank-one POVM after normalization. The [first version](https://doi.org/10.5281/zenodo.22847200) appeared on 19 September.

## What the proofs establish

- **Theorem A** applies to any POVM in even dimension $d\ge4$ that identifies every pure state and has at least one rank-one effect. It requires $n\ge 4d-3-2\alpha(d-2)$ outcomes, where $\alpha$ counts ones in binary. [Section 3](proof.md#3-theorem-a) follows the spinor argument in [Minwook Kim, *Complex phase retrieval with 4d−5 measurements: a complete classification of dimensions*, §7](https://github.com/rkka02/phase-retrieval-4d-5/blob/main/paper/main.tex#L1346-L1714). Varying the number of outcomes and testing the resulting half-spinor class excludes 24 outcomes at $d=8$.
- **Theorem 1** gives an independent construction of the known upper bound. [Section 2](proof.md#2-theorem-1) uses 13 pairs of Gaussian-integer vectors and a positive definite quadratic form on Hermitian matrices. The exact certificate rules out every nonzero Hermitian matrix of rank at most two in the measurement kernel. Normalizing the vectors gives the required 26-outcome POVM.

## Reproduce the checks

Run this command in the directory containing [the verifier](verify_all.py) and [its input](certificates.json) with Python 3.8 or later. It uses only the standard library.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected [transcript](verification_output.txt) ends with `-- all checks passed` and `exit code: 0`. The verifier checks the exact certificates, negative controls and the arithmetic of Theorem A in even dimensions 4 through 64. The proof for all even dimensions is in [proof.md](proof.md).

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
