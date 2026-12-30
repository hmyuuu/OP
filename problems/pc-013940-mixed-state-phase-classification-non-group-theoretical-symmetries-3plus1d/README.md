# PC-013940 · Linked membranes for a ternary one-form duality

**Status — Partial Result**

[Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013940/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Run transcript](verification_output.txt)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Theorem summary

Take an odd number of copies of the ternary one-form symmetry with a single diagonal electric-magnetic duality. A membrane profile records which truncated symmetry operators, with specified electric loops and optimized neutral changes near their rims, can attain expectation modulus approaching one.

* **Bulk obstruction.** Under the Fourier gauging assumptions in §2, four state-space dimensions exclude every connected finite 2-type gauge theory with a cohomological action, including ordinary finite-group Dijkgraaf–Witten theory.
* **Lattice classification.** For neutral duality-invariant states, the possible profiles are exactly the totally isotropic Hermitian subspaces over the nine-element field. Explicit mixed projectors realize each profile with finite local correlation and Markov lengths. Two-copy probes recover its orthogonal complement, and canonical purification gives diagonal gluing on the quotient.
* **Three ternary factors.** There are 29 marked profiles. The 28 nonzero ones are pairwise incomparable under local channels with gatewise strong one-form symmetry. They give 28 distinct rank-three projections in the 183-dimensional gauged space on $S^2\times S^2$. For different nonzero labels, $P_L P_T P_L=P_L/81$.

The 28 arrows to the zero profile use strong one-form gates and covariance of the whole channel under neutral-sector duality. Literal commutation of every gate with this lattice duality forces the identity channel on that sector because the fourth power translates the lattice. The continuum channel question remains open.

These are statements about charge measurements, bulk projections and explicit representatives. A classification of condensable algebras in the gauged center, including defect decorations, and a proof of the [mixed-state proposal](https://arxiv.org/abs/2612.02573) remain open. The 29 profiles do not give a count of all phases.

## Verification

Run in this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded, offline verifier uses only standard-library integer arithmetic. It checks the rank-three enumeration, lattice lifts, stabilizers, twirls, linked disks, a finite entropy example, folding, the moment calculation on sample inputs and all 756 ordered overlaps of distinct nonzero bulk projections. Eight deliberate mutations must fail their designated checks. The transcript records a successful run. The general proofs and physical assumptions are in [proof.md](proof.md).

## Public record

The live card was open on 2026-12-30. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-13940`, `PC-013940` and `PC-0013940` returned no matches. Search coverage does not establish priority.
