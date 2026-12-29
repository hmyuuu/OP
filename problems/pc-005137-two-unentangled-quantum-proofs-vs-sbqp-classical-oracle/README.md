# PC-5137 · A classical Boolean oracle separating QMA(2) from SBQP

**Full Solution** to [Physics Commons PC-005137](https://openrsi.foundation/openrsi-physics/commons/p/PC-005137/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The answer is **yes**. The [proof](proof.md) constructs one fixed Boolean oracle $A$ and a total language $L$ with
$$
L\in\mathsf{QMA}(2)^A\setminus\mathsf{SBQP}^A.
$$
The verifier receives $2n$ and $4n$ unentangled witness qubits on nonempty inputs of length $n$. Its completeness is at least $61/64$ and its soundness is at most $79/320$. The lower bound permits coherent access to every bit of the same oracle, including the bits associated with other inputs.

## Main argument

The [classical-oracle separation from QMA](https://arxiv.org/pdf/2610.06760v2#page=3) leaves the SBQP question open. The [quantum-oracle separation](https://arxiv.org/pdf/2609.02865v1) supplies a method for lower bounds on polynomials in the entries of a unitary. Passing directly to a classical implementation could leak information through the implementation's description.

The main transfer argument is in Lemmas 1–2. Factor the target as $g=uvw$ with $u,v$ independent Haar elements of $SU(N)$ and compile the three factors separately using [unitary synthesis, Theorem A.1](https://arxiv.org/pdf/2612.20543v1#page=22). A verifier composes the factors. For a witness-free algorithm making $T$ bit queries, the average acceptance over factorizations has a polynomial approximation of degree less than $b$ in $g,\bar g$ with uniform error
$$
2^{(m+2)T-b/4},\qquad 1\le b\le N,
$$
where $m$ is the address width of each table. This bound holds for every Borel table encoding. It follows by writing each Walsh character as a product of three functions and bounding the Fourier tail of their convolution.

Lemmas 3–4 use a six-slot alternating projector and continuation in the dimension parameter. Lemmas 5–6 turn the approximation into a query lower bound even if one common acceptance threshold is chosen after the tables are fixed. Section 7 diagonalizes over uniform machines. The infinite oracle is specified by an existence proof.

## Reproduction

The four files comprise this overview, [the proof](proof.md), [the verifier](verify_all.py) and [the expected output](verification_output.txt). Run with Python 3.9 or later from the directory containing the files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison in a shell supporting `pipefail`, run

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier runs in one thread with standard-library integers and rational arithmetic. It needs no network, data files, random seed or installed packages. It checks representation dimensions, a noncommutative Fourier inversion example, an exhaustive two-query Boolean experiment, exterior-algebra signs and contractions, and all 2,073,600 permutation terms in the two-copy continuation. It also checks the numerical bounds and requires ten deliberately corrupted cases to fail. An unexpected failure or accepted mutation gives a nonzero exit status.

These finite checks are reproducibility aids. The general proof and its external theorem dependencies are in `proof.md`.

## Public status check

On 30 December 2026 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005137/) displayed “open · find a solution”. Searches of public issues and pull requests in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matching entry under `PC-5137`, `PC-005137` or `PC-0005137`. This records the search scope and carries no claim of independent review or priority.
