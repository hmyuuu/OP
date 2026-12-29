# PC-7271 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Every prime-field MDS instance with fixed list density $\rho$ admits near-perfect satisfaction at limiting rate $1-\rho$.** In particular $2\mu_1(1/2)\le 1/2$, or $\mu_1(1/2)\le1/4$. At fixed limiting rates strictly between $1-\rho$ and one, all constraints can eventually be met.

The [proof](proof.md) gives a finite sufficient condition for arbitrary nonempty lists, $\sum_i(|S_i|-1)\ge (m-n)p-1$. It also gives sharp examples one unit below this condition. These examples do not force a positive fraction of missed rows at a fixed positive rate. The exact threshold remains open.

## Public record

Checked on 2026-12-30. The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007271/) was open. Searches of titles, bodies and comments in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) across open and closed issues returned no matches for PC-7271, PC-07271 or PC-007271. A separate Max-LINSAT search found [issue 7561 on PC-7272](https://github.com/OpenRSI-Foundation/physics-commons/issues/7561), reporting the stronger prior balanced rate of $0.661$ compared with the card's $0.7158$. Section 7 of the proof gives the primary references and their scope. This search cannot establish exhaustive priority.

## Reproduction

From the directory containing the four files, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

The standalone verifier uses only Python standard-library integer and rational arithmetic. It runs on one thread without network or input files. To compare every output byte, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

A successful comparison is silent. The [recorded output](verification_output.txt) includes 169,788 exponent vectors, 928,350 list tuples, both sharpness constructions, two non-GRS examples and eight deliberately false tests. Each REJECT line records a failed negative control. An unexpected outcome stops the verifier. The finite checks supplement the general argument in [proof.md](proof.md).
