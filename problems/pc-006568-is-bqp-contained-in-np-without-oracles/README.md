# PC-6568 · Classical certificates for nearly sparse quantum computation

**Partial Result** for [Is bounded-error quantum polynomial time contained in NP without oracles?](https://openrsi.foundation/openrsi-physics/commons/p/PC-006568/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the result establishes

For a uniform circuit of $T$ elementary gates, suppose that after every gate the quantum state has squared Euclidean distance $O(T^{-\beta})$ from a product state on two qubits with all other qubits zero. The two designated qubits are fixed throughout the circuit. The approximating state can change, and the classical verifier receives no description of it.

| Fixed exponent | Class of total languages under this restriction |
| --- | --- |
| $\beta\ge1$ | P |
| $0\le\beta<1$ | BQP |

Thus even the case $\beta=0.99$ carries the **entire** oracle-free BQP versus NP question. The unrestricted containment remains open. The two equalities do not assume a separation of P and BQP.

The [proof](proof.md) gives four results.

1. **Deterministic simulation.** At each internal gate sum the probability outside the best $r$ computational strings, where $r$ is polynomial. If the total is logarithmic in input length, a classical polynomial-time simulation suffices. The simulator does not know which strings are best. It deletes small amplitudes without rescaling and takes a majority over shifted schedules.
2. **NP certificates.** The same logarithmic budget can be imposed just at prescribed checkpoints when the evolutions from basis columns over groups of intervals have polynomial approximate stabilizer rank on members. The verifier checks projections onto witness-supplied spans and recovers large amplitudes by prefix sums. The checkpoint budget applies on both sides. Section 3 gives the precise rank, accuracy and interval requirements.
3. **Coherent compilation.** A weakly populated probe converts the original acceptance bias into a phase. The computation uses a finite gate set and one final measurement with a constant decision gap. This is the step giving BQP for every exponent below one.
4. **A limit of sparse truncation.** For any polynomially bounded, efficiently specified superlogarithmic budget scale, an example defeats polynomial-support coordinate projections made at least once every logarithmically many gates. This concerns approximation of the state vector by that specific method. The example itself admits the certificates in item 2.

## Public checks and related work

On 2026-12-30 (UTC+8), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006568/) displayed **open** and **expert review**. Searches of the public Physics Commons issues, including closed issues and comments, found no matching entry for [PC-6568](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-6568%22), [PC-006568](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-006568%22) or [PC-0006568](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0006568%22). These are point-in-time checks.

The closest comparison for the compilation is [Universal quantum computation with little entanglement, Section III](https://arxiv.org/pdf/1204.3107), which uses repeated experiments to estimate a reduced acceptance probability. The gate-count dependence, single coherent run, cumulative simulation bound, and interval certificates are the contributions proposed here. Section 6 discusses additional work on sparse states, circuit cuts and stabilizer rank. The search cannot establish priority or replace expert review.

## Reproduction

Use Python 3.10 or newer with only the standard library. The [verifier](verify_all.py) runs in one process on a single thread, uses no network or data files, and needs no packages. Run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare stdout with [verification_output.txt](verification_output.txt). Lines marked `REJECT` are expected negative controls. The program fails if a control survives or is rejected for a different reason.

* Integer and rational tests cover the error constants, 15,552 deletion cases, 1,024 affine phase sums against enumeration, a nonorthogonal Gram projection with prefix recovery on 100 qubits, the reflection circuit, and 256 spreading masks.
* Formal polynomial arithmetic checks both components of the approximate eigenvector residual and the cancellation of the second-order phase term.
* Outward-rounded dyadic intervals with 224 fractional bits enclose the ideal probe dynamics for 11 biases. Repeated squaring evaluates $2{,}097{,}152$ cycles at $k=1024$. The check includes both decision boundaries. The intervals enclose the exact rotation model. The proof separately bounds the effect of finite-gate synthesis.
* Twelve negative controls alter the schedule, phase sums, projected span, prefix decoding, residual, phase sign, reflection gates, protection, readout dynamics, cycle count, recombination, and spreading width.

The verifier checks identities, constants and finite instances. The asymptotic claims, uniform construction and quantifiers over witnesses are mathematical arguments in [proof.md](proof.md).
