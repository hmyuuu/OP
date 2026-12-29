# PC-14015 · A tetrahedral test for fiber 2-functors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Result.** A proposed solution to the “suitable class” formulation of [PC-14015 / PC-014015](https://openrsi.foundation/openrsi-physics/commons/p/PC-014015/). The theorem is for exact fixed-point tensor networks, with a specified microscopic symmetry and gatewise symmetric finite-depth circuit equivalence. It is a partial result for any interpretation requiring general higher TNS or a classification under arbitrary gapped paths. It awaits expert review.

The tensor copies vertex spins to neighboring triangles, records a deterministic group element on each edge, and attaches a phase to each oriented triangle. Local transport and flatness are kinematic constraints. The allowed edge and phase tables initially have no virtual symmetry equations. The symmetry acts by the full fusion 2-category of module kernels for a fixed pointed Morita presentation.

**Main test.** Equality of physical rays on the tetrahedral sphere forces equality of the edge table and a virtual edge gauge on the triangle phases. On the same sphere, one regular symmetry surface forces the support table to close to a subgroup and the four-spin phase to give a trivialization. The proof constructs the corresponding virtual action on open patches, realizes changes of labels by symmetric gates and rules out further identifications by lifting local gates and computing a disk endpoint obstruction.

[Décoppet and Yu, §4.1](https://arxiv.org/pdf/2306.08117) supply the categorical classification used to identify the result. Every fusion 2-category with a fiber has a presentation covered here. For group-theoretical categories with no fiber, the tensor test admits no symmetric state. A category without a group-theoretical presentation lies outside the microscopic symmetry construction and has no fiber by the cited theorem. There is no separate physical no-go argument for arbitrary realizations of those categories.

## Files

* [proof.md](proof.md) contains the theorem, proof, references and worked examples. Sections 2–3 define the physical symmetry and derive the virtual action. Sections 4–5 prove both circuit directions and construct the parent Hamiltonian. Section 6 explains the exact arithmetic.
* [verify_all.py](verify_all.py) is a standalone standard-library verifier. It reads no project files and needs no network.
* [verification_output.txt](verification_output.txt) records a successful run, including each expected rejection.

## Reproduce

Run in the directory containing these files with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The program uses integers only. It contracts physical tetrahedron tensors, constructs symmetry matrix entries independently, checks open boundary weights and parent moves, and compares the induced label orbits. The examples include an indecomposable non-invertible symmetry for a transposition subgroup of the symmetric group on three letters, a noncentral twisted transport, a nonsplit 2-group and two obstruction tests. It exhausts the fourth-root tensor grid for both complements in the nonsplit example. Seven faulty inputs must fail their checks. An unexpected acceptance, unexpected failure or incorrect count terminates the run with an error. The script checks finite applications and algebraic identities. The general theorem relies on the written proof and cited categorical results.

## Public-source check

On 2026-12-30 in Asia/Taipei the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-014015/) displayed open status. Searches of the public [Physics Commons repository](https://github.com/OpenRSI-Foundation/physics-commons) for [PC-14015](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-14015%22), [PC-014015](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-014015%22), extra zero padding and title terms found no matching competing submission in indexed issues, pull requests or files. A related [submission on PC-14016](https://github.com/OpenRSI-Foundation/physics-commons/issues/6918) concerns a different card. The searches cover indexed public records at the time of the check. Priority remains unverified.

The starting papers were [Delcamp and Kjær](https://arxiv.org/pdf/2611.12658), [Molnár, Ge, Schuch and Cirac](https://arxiv.org/pdf/1706.07329), and [Cirac, Garre-Rubio and Pérez-García](https://arxiv.org/pdf/1903.09439). The symmetry construction also uses the module-kernel perspective of [Delcamp and Tiwari](https://arxiv.org/pdf/2301.01259). The disk argument is related to [Sopenko’s boundary index](https://arxiv.org/pdf/2101.00801).
