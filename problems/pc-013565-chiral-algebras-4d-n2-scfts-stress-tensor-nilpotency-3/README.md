# PC-13565 · Stress-tensor nilpotency in conformal SQCD

**Partial Result** for [Classification of chiral algebras of 4d N=2 SCFTs with stress-tensor nilpotency index three](https://openrsi.foundation/openrsi-physics/commons/p/PC-013565/).

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the standard relative BRST chiral algebra of $SU(3)$ SQCD with six fundamental hypermultiplets, the stress tensor has **nilpotency index exactly three**. Equation (6) of [the proof](proof.md) gives a weight-six null explicitly. A separate vacuum-mode calculation proves that the weight-four square survives in $V/C_2(V)$.

The same calculation gives a family bound for $SU(N)$ with $2N$ fundamentals,

$$
[T]^{\lfloor N/2\rfloor+1}\ne 0,\qquad N\ge3.
$$

Thus any finite index satisfies $n\ge\lfloor N/2\rfloor+2$. Together with the known $N=2$ quadratic null, this singles out $N=3$ in this series. The argument also applies to nonzero conformal quotients. A nilpotency relation must involve products of oppositely charged fields. The abelian current fixes the ordered baryon contribution in the displayed cubic relation.

The theorem concerns the BRST construction. Its SCFT interpretation uses the [Schur-sector gauging prescription, (3.59)](https://arxiv.org/pdf/1312.5344). It addresses the SQCD example for which [the posing paper, §4.1](https://arxiv.org/pdf/2503.05975v2) gave index evidence. The general classification in PC-13565 and the exact indices for $N\ge4$ remain open here.

## Reproduction

Use Python 3.9 or newer. The verifier uses only the standard library, runs in one thread and needs no network access or input files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected stdout is [verification_output.txt](verification_output.txt). To check byte equality, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) expands the proposed null with exact arithmetic and reconstructs its 89 trace monomials from 46 negative color-current actions. It checks the baryon determinant expansion, the lower-bound identities and nine negative controls. The seven altered nulls must fail the reduction test. The other two controls test false claims about the square at $N=3$ and the cube at $N=4$.

The mathematical justification is in [proof.md](proof.md). Section 2 proves why the matter calculation detects BRST exactness. Sections 3–4 give the identity and the verification procedure. Section 5 proves that the lower-bound tests cover every relevant $C_2$ product, without assuming a strong generating set.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013565/) showed open status, with its own last check dated 2026-12-18. Searches of the [public repository](https://github.com/OpenRSI-Foundation/physics-commons) found no matching issue or pull request under [PC-13565](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-13565%22), [PC-013565](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-013565%22) or [PC-0013565](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0013565%22). A related [submission for PC-13566](https://github.com/OpenRSI-Foundation/physics-commons/issues/12189) treats an $\mathcal N=4$ Yang–Mills realization. This result concerns $\mathcal N=2$ fundamental SQCD. These searches do not establish priority.
