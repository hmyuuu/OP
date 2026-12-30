# PC-609 · Certified GOE comparison for the Dirichlet Sinai sector

**Partial Result** for [PC-000609](https://openrsi.foundation/openrsi-physics/commons/p/PC-000609/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For the first **1,024 consecutive gaps**, the uniform distance from the unit-mean bulk GOE spacing CDF lies in **[0.04972802, 0.04972934]**. The calculation keeps the prescribed area scaling throughout. It certifies the first 1,025 levels in order, including simplicity and absence of missed levels. Exactly 526 of the gaps are at most one.

The large-sample limit remains open. In particular, the finite distance provides no bound on all later prefixes.

## What the proof contributes

* **Theorem 1** gives the finite comparison above. A finite set of constraints on the circular trace gives a computable lower spectrum. A variational estimate bounds the cost of restoring the omitted constraints. Counts on both sides of every candidate and one extra count at the end establish completeness. The GOE reference uses the [even sine-kernel determinant](https://arxiv.org/pdf/math-ph/0604027), with interval bounds on the reference CDF and both sides of the empirical jumps.
* **Theorem 2** determines the angular cutoff needed by this relaxation to approximate all ordered gaps through energy \(K^2\) faster than any power of \(1/K\). If the first omitted angular order is \(K/2+d\), with \(0\le d=o(K)\), this happens exactly when \(d/[K^{1/3}(\log K)^{2/3}]\to\infty\). In that regime the log of the maximum gap error is asymptotic to \(-8d^{3/2}/(3\sqrt K)\). The lower bound uses a trial function in the first omitted channel.
* **Theorem 3** gives a constraint directly on the original CDFs. For the discrepancy in the direction GOE minus empirical, the limit inferior after multiplication by \(N^{3/4}\) is at least 0.52442702. This follows from the boundary term in Weyl's law and an upper bound on all gaps using the straight corridor. It is compatible with convergence and applies to any nonnegative mean-one reference law.

The precise open step is to prove or disprove convergence of the empirical CDF at each fixed threshold, including zero. The angular approximation controls ordered errors without supplying a distribution theorem for the resulting spectrum.

## Reproduction

Run in this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison in a shell supporting pipefail, run

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful comparison is silent. The verifier uses a single thread, standard-library integer arithmetic, no network, and no data files. The embedded centers are untrusted search proposals. It checks 2,051 spectral counts, the finite spacing statistics, the reference distribution enclosures, and the numerical constant in Theorem 3. All eight negative controls must fail for the expected reason. They alter brackets, indexing, the free spectrum, a pole test, series truncations and pivot separation.

* [proof.md](proof.md) contains the analysis, error bounds, hypotheses and references.
* [verify_all.py](verify_all.py) contains the standalone certificate.
* [verification_output.txt](verification_output.txt) is the exact stdout transcript.

The analytic arguments and external theorem applications require mathematical review. The Python certificate checks the stated finite inequalities and computations. No formal proof of the card's full checker scope is claimed.

## Public record

On 2026-12-30 the live problem statement matched the supplied sector and listed the conjecture as open. Searches of the public tracker for [PC-609](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-609%22), [PC-000609](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-000609%22) and [PC-0000609](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0000609%22) found no competing solution for this card. Public searches do not establish priority. Related work and the scope of the proposed contributions are discussed in §9 of the proof. No submission was posted.
