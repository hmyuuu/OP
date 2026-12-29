# PC-5147 · Circuit lower bounds for the Ettinger–Høyer measurement

**Partial Result** for [Polynomial-size implementation of the Ettinger–Høyer graph-isomorphism measurement](https://openrsi.foundation/openrsi-physics/commons/p/PC-005147/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

At the prescribed $m=\lceil\log_2(n!)\rceil+3$, approximating the effect $P$ within $1/10$ on every input requires a large number of interactions between the two sides of **every** split with at least $m/3$ whole registers on each side. The bounds hold for sufficiently large $n$.

| Model or quantity | Bound proved in [proof.md](proof.md) |
| --- | --- |
| Operator Schmidt rank of any such approximating effect across the split | Greater than $(n!)^K$ for $K=\lfloor(\log_2\log_2 n)/64\rfloor$ |
| Crossing two-qubit gates in a unitary circuit with product ancillas and a single output qubit | More than $K\log_2(n!)/4$ |
| Coherent one-way memory with no other channel | More than $K\log_2(n!)/2$ qubits |
| Binary measurements positive under partial transpose on both outcomes | Worst-case probability error above $0.11$, even with unrestricted local operations |
| Nearest-neighbor unitary circuit on a line with ordered, contiguous binary registers | $\Omega(m^3\log\log n)$ two-qubit gates |

These results leave open the existence of a uniform polynomial-size quantum circuit. The polynomial gate bounds are compatible with such a circuit. The proof uses states available under the all-input requirement, so it does not rule out algorithms limited to graph coset states.

## How the proof works

The sum of the individual swap projectors has support $P$. Counting ordered subwords shows that its normalized trace moments are governed by noncrossing partitions. In particular the normalized rank of $P$ is $n!/2^m+o(1)$. This makes the elementary dimension bound asymptotically sharp on the trivial-subgroup input.

Local representation subspaces allow the mean of the sum to be adjusted while keeping exactly $m$ registers. On those subspaces, orthogonal polynomials of the sum have many nearly equal operator Schmidt coefficients. Products of polynomials from two separated degree ranges detect the kernel and give the rank lower bound. A separate positive polynomial detects the reversal of multiplication order under partial transpose.

[Proof and references](proof.md) include the uniform estimates for growing moment order, the two error witnesses, and the assumptions behind each circuit bound.

## Reproduction

Run from the directory containing the files with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The verifier uses a single thread, integer and rational arithmetic, and no external files or network. [Expected stdout](verification_output.txt) is included verbatim. To check it byte for byte, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp verification_output.txt -
```

The finite checks include the full $n=2$ support projector in the regular group algebra, matrix and character calculations, all set partitions through length eight, support histories with composite involutions, reconstruction of ordered products, the two polynomial witnesses, and exact tuning inequalities. The nine `REJECTED` lines are expected. An escaped mutation or failed positive check causes a nonzero exit. The asymptotic proof is analytic and requires mathematical review.

## Public status check

On 2026-12-30 (UTC+8), the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-005147/) was open. Searches of public Physics Commons issue titles, bodies and comments across states found no matches for [PC-5147](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-5147%22+in%3Atitle%2Cbody%2Ccomments), [PC-005147](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-005147%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0005147](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0005147%22+in%3Atitle%2Cbody%2Ccomments). Searches using the name of the measurement and graph isomorphism returned other cards. These searches cannot establish priority.
