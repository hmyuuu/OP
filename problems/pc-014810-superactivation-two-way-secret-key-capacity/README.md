# PC-14810 • Superactivation of two-way secret-key capacity

**Partial Result.** The existence of two individually zero channels with a positive parallel rate remains unresolved.

The [proof](proof.md) gives a necessary and sufficient condition for positive capacity. A single local filter on each side of a finite Choi power must produce a violation of a quantum Fisher information bound. Equivalently one can use the sharper square-root inequality in Section 1. The resulting polynomial reformulation of the problem still requires all powers for each individual zero.

For the [Das–Bäuml–Horodecki candidate](https://arxiv.org/pdf/2612.02372), the unfiltered square-root test cannot witness positive key on any tensor product of copies of the two states, with arbitrary collective observables in each lab. Section 3 proves a stronger preservation theorem for any passing partner. With just one local success flag per side and no discussion before comparing the flags, the limiting probability of obtaining a nearly perfect bit is below 49/250 on these products. The general ceiling of 1/5 for states passing the test is sharp.

With adaptive public discussion the same channel pair generates **more than 1.6 × 10⁻¹¹ secret bits per product use** by an explicit improved protocol. The Werner factor has zero two-way key capacity. Whether the PPT activator also has zero two-way key capacity is the missing step.

## Reproduce

Run from this directory with Python 3.10 or later. The verifier is single-process, offline and uses only the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py
```

[verify_all.py](verify_all.py) checks the finite certificates, integer Choi blocks, mode formulas, Bell protocol, exact bounds and five failing negative controls. [verification_output.txt](verification_output.txt) is the expected standard output. The all-power and asymptotic arguments are mathematical proofs in Sections 1–6.

## Public record

On 2026-12-29 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014810/) displayed open status. Searches across issues and pull requests including closed entries returned zero matches for [PC-14810](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14810%22+in%3Atitle%2Cbody%2Ccomments), [PC-014810](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014810%22+in%3Atitle%2Cbody%2Ccomments) and the [exact title](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22Superactivation+of+two-way+secret-key+capacity%22+in%3Atitle%2Cbody%2Ccomments). The public default-branch tree had no path containing 14810. This is a dated search of the indexed public record.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

