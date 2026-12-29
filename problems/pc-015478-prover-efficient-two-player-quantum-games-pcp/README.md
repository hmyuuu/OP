# PC-15478 · Partial Result

**Short teleportation answers constrain the Pauli spectrum of the entire test**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card PC-015478](https://openrsi.foundation/openrsi-physics/commons/p/PC-015478/) · [Mathematical proof](proof.md) · [Exact verifier](verify_all.py) · [Expected stdout](verification_output.txt)

## Main finding

One proposed route to a quantum games PCP teleports a proof, then asks one player for the corrections and the other for measurement results. We study how short **both answers** can be when the players are free to change their local measurements, retain arbitrary independent entanglement and use arbitrary classical questions. The proof must enter through ordinary teleportation with the corrections still pending.

Let $b$ be the shorter answer length in bits. For the acceptance effect $E$ on the original input, **the sum of the absolute Pauli coefficients of $2E-I$ is at most $2^{b/2}$**. This is sharp. The bound includes joint measurements across any number of independently teleported copies.

The proof uses a five-qubit state that uniquely passes two complementary-basis tests. Replacing it in one randomly chosen position by a particular orthogonal state causes both tests to fail. For $m$ positions the mean score change is at most $10(2b+6)^2/m$, even when all copies have the same defect. For example, with 65,536 positions and a 16-bit answer on either side the change is at most $1805/8192$. This excludes a gap of one half for that task.

## Consequences and limits

| Task within the model | Result | Proof |
|---|---|---|
| Test a tensor power of a fixed quantum subspace | Stabilizer subspaces admit one-bit answers. Every other nonzero subspace needs $\Omega(\sqrt m)$ bits per player for constant separation. | §§2–4 |
| Separate a good state from energy-one replacements in a constant-gap QMA-hard family | Each answer needs $\Omega(\sqrt N)$ bits for $N$ qubits, even with one prescribed good state. | §5 |
| Amplify by joint spectral functions on a constant-local family | A constant score difference from the specified defective sector forces Pauli norm at least $\exp(\Omega(\sqrt m))$. | §6 |
| Approximate the whole two-basis score on every input of the constructed YES instances | Each answer costs $\Theta(N)$ bits for fixed error below $1/4$. The logarithm of the minimum approximate Pauli norm is $\Theta(\sqrt N)$. | §7 |

**The general decision question remains open.** The card only asks for completeness on YES instances and soundness on NO instances. A decision consequence in §5.3 requires a uniform designated implementation whose score loses dependence on the data when both layers certainly fail, up to a specified error. Under these extra hypotheses logarithmic answers would imply QMA equals BQP. The card permits other uses of the witness, including preprocessing which removes the added checks.

## Context and attribution

The starting points are the [Pauli normalization problem in §§4.2–4.3](https://arxiv.org/pdf/2403.13084), the [teleportation test in Protocol 8](https://arxiv.org/pdf/2404.19754#page=26) and the [two-basis hardness input in Theorem 5.4](https://arxiv.org/pdf/2606.09588#page=24). The earlier [PC-11168 result, issue #4078](https://github.com/OpenRSI-Foundation/physics-commons/issues/4078) gives a masked classical clause lower bound via INDEX. Section 7 uses that argument on a restriction of the full two-basis score. The quantum score bound, subspace classification, coherent single-defect argument and spectral construction in §§2–6 are independent of that embedding.

## Reproduction

Run from the directory containing the four files, using Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

For a byte comparison in a shell with pipeline failure reporting, run

~~~sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The standalone script uses integer and rational arithmetic, one thread, no network and no external files or dependencies. Ten positive groups check finite instances and identities. Ten negative controls must each fail a specific mathematical check. An unexpected pass or different failure stops the run. The verifier prints no timing or environment information.

The asymptotic results and reductions require review of [proof.md](proof.md). The computations check examples, signs, constants and finite identities. They do not constitute formal proof of the universal claims.
