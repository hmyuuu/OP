# PC-11696 · A local fidelity obstruction from the physical edge

**Status — Partial Result**

[Physics Commons PC-11696](https://openrsi.foundation/openrsi-physics/commons/p/PC-011696/) · [collection DOI](https://doi.org/10.5281/zenodo.25305117) · [original conjecture, end of §10](https://arxiv.org/abs/2405.17379)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

**Necessary direction.** In the exact bootstrap setting specified in [proof.md](proof.md) §§1–3, a bounded-depth local circuit on the entire disk preserves the physical edge unitary fusion category up to unitary monoidal equivalence. The proof transports both the sector labels and the complex associator, including fusion multiplicities. It uses the single-state information-convex and extraction results listed in §2. It allows exact local isometries and certain projections by including pure product registers.

**Quantitative strengthening.** For fixed inequivalent edge theories, squared fidelity is exponentially small in the number of separated boundary experiments. On regular disks even constant positive global fidelity requires propagation linear in the disk diameter. The comparison includes all output registers. Only the circuit accuracy is relaxed.

**Independent microscopic result.** Section 9 proves the obstruction directly for the two standard untwisted subgroup boundaries of every nonabelian finite-group quantum double. It needs no bootstrap reconstruction. For the two $S_3$ edges the squared fidelity is at most $(5/8)^K$ using $K$ disjoint, buffered four-panel patches. The more general sector-count argument gives $(5/6)^K$ for its own patch geometry.

**Open direction.** The proof does not construct a circuit from a monoidal equivalence. Matching the physical collar to a bulk reduction remains unresolved.

## Verification

Run from this directory with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is a deterministic single-threaded standard-library program using integers and exact fractions. It exited with code 0. [verification_output.txt](verification_output.txt) records stdout verbatim.

The checks cover the $S_3$ cut action on 1,296 allowed matrix entries, a direct partial trace on a small graph, an integer-grid arch, all omission outcomes for 2 through 12 panels, a finite sector decoder, both operation sequences on all 216 ordered group triples, separate purifications, a multiplicity-two gauge calculation, cyclic associators and the error constants. All eleven mutations must fail at their named checks. The program checks finite calculations and examples. The general proof and its cited inputs require mathematical review.

## Public status check

On 2026-12-30 the [live padded-ID card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011696/) agreed with the supplied statement and displayed open status. Read-only issue searches in [the public repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-11696, PC-011696, PC-0011696 and the title phrase found no competing issue. The numeric issue [#11696](https://github.com/OpenRSI-Foundation/physics-commons/issues/11696) concerns another problem. These checks do not establish priority.

