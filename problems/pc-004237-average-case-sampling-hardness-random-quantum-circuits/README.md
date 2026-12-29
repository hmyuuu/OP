# PC-4237 · Partial Result

**Sampling random circuits with global white noise under two kinds of access**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

[The proof](proof.md) gives two quantitative results.

* **Seeded sampling.** With NP access to the sampler's seed map, TV error $\varepsilon F$ at fidelity $F$ becomes ideal error at most $\varepsilon+\eta$ on every good circuit, for adjustable inverse-polynomial $\eta$. This improves the [published $4\varepsilon$ bound](https://arxiv.org/pdf/2111.14907#page=69), removes the extra failure fraction and requires no anticoncentration. Querying time remains linear in $1/F$ up to logarithms for fixed other parameters. Section 3 also transfers ideal sampling hardness conditionally to weak local depolarization.
* **Independent samples and partial circuit access.** On explicit anticoncentrating qubit brickwork families, a procedure given draws at fidelity $G\le F$ that skips at least one block per run has sharp typical error $(F-G)/e+o(F-G)$ for inverse-polynomial gaps. It may choose blocks adaptively and use a fixed circuit summary. From scratch the error is $F/e+o(F)$. Theorem 1 gives the full curve when some runs read every block. Corollary 6 handles adversarially approximate replies.

The architecture is chosen for prescribed polynomial budgets of samples, summary bits and blocks. **PH-hardness with unrestricted access to the circuit remains open.** The access bound permits unlimited computation and vanishes when every run reads the whole circuit.

## Reproduce

Run with Python 3.9 or later, using only the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The [offline checker](verify_all.py) uses exact rationals and rigorous intervals. It tests finite instances of inversion, counting, signed paths, Haar moments, brickwork twirling, polynomial tests, adaptive access and the error curve. Eight negative controls must fail for their specified reasons. The [recorded stdout](verification_output.txt) was compared byte for byte on repeat runs. Finite checks supplement the analytical proof.

## Public record checked 2026-12-30

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004237/) listed the conjecture as open. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments for `PC-4237`, `PC-04237` and `PC-004237` found no competing submission for this card. [Issue 5423](https://github.com/OpenRSI-Foundation/physics-commons/issues/5423) concerns a different problem with a numerical match. Related [issue 4153](https://github.com/OpenRSI-Foundation/physics-commons/issues/4153) proposes a square-grid problem and [issue 5482](https://github.com/OpenRSI-Foundation/physics-commons/issues/5482) treats multiplicative sampling with exponentially small failure. Section 9 compares the primary literature. These checks do not establish priority.
