# PC-12440 · A scalar susceptibility constraint and a Euclidean trace test for a QCD dilaton

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What follows

For three degenerate quarks approaching zero mass at fixed gauge parameters, assume a finite chiral condensate, the mass-source response, positive scalar spectral measure and integrable hard subtractions. Then the scalar spectral weight below invariant mass squared $Cm$, averaged over quark masses $m\in[a,2a]$, tends to zero for every fixed $C>0$.

For a nonzero limiting condensate this excludes the **simultaneous** stable-state mass formula and explicit-mass saturation of the vacuum-to-dilaton trace specified in [§4 of the proof](proof.md). They would force a lower limit of $\Sigma_0\log 2>0$ for an integral that must vanish. The proof gives an inclusive version for continuous spectra and a separate constraint on the forward trace.

With additional regularity at fixed positive Euclidean momenta, two orders of limits recover the massless scalar and mixed stress-tensor residues from five positive virtualities. The formulas allow a gapless multiparticle continuum. A sixth virtuality gives a sharp lower bound on a weighted integral of the residual trace spectrum after subtracting a bounded multiple of $mS$.

**Open gap.** The hypotheses and the residues have not been established nonperturbatively for QCD. A continuum example in §8 evades the excluded mass law while retaining a massless residue. Whether the three-flavour coupling reaches the proposed fixed point remains open.

## Verification

Run from this directory with Python 3.8 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) is single-threaded, offline and standard-library only. It checks five rational kernels and their contact cancellations by exact polynomial interpolation, tests the spectral estimates and forward normalization, and encloses a continuum example using rational endpoints. All **11** negative controls must fail for their designated reasons. [Recorded stdout](verification_output.txt) is the byte-for-byte output of a successful run. The analytic limits are proved in [proof.md](proof.md). The checks contain no simulated or measured QCD data.

## Public status check

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-012440/) displayed open on 2026-12-30. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under `PC-12440`, `PC-012440` and `PC-0012440` found no competing issue for this card. This search does not establish priority.
