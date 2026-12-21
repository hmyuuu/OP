# PC-141 · YM-C6 · SU(2) plaquette correlations in four dimensions

**Partial result for expert review.** The manuscript gives a positive one-step covariance at every positive Wilson coupling for periodic limits and almost every translation-ergodic component. It gives a uniform upper bound $`m_P=O(\beta_W^{-1/20})`$ on the exponential rate in lattice units. Whether this rate is strictly positive at fixed weak coupling remains open.

The observable is $P=\mathrm{ReTr}(U_p)/2$ for one spatial plaquette, with time separation in lattice steps. The weight is $\exp(\beta_W\sum P)$ and $\beta_W=2b$ in the collection convention. Section 8 locates spectral weight away from both endpoints of the transfer interval. The explicit sufficient threshold for the rate bound is $\beta_W\ge10^{160}$. Section 9 gives the sharp leading covariance when coupling grows first, with $`\beta_W^2 C_b(0)\to3/8`$ and ordered large-time coefficient $3/(2\pi^4)$ multiplying $t^{-8}$. These statements do not establish the continuum mass gap.

## Files

* [proof.md](proof.md) gives the result, proof, literature references and comparisons to earlier submissions. Sections 2–8 are independent of the additional pressure calculation in Section 9.
* [verify_all.py](verify_all.py) checks finite identities, constants and error budgets with integers and exact fractions.
* [verification_output.txt](verification_output.txt) is the unedited standard output of that program.
* [log.md](log.md) records the search, method development, corrections and checks.

## Reproduce locally

Use Python 3 with its standard library. The recorded run used Python 3.14.7. No network, auxiliary files or packages are needed. From the directory containing the files run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -ISB verify_all.py
python3 -ISB verify_all.py | diff -u verification_output.txt -
```

The first command after the export should exit zero. The comparison should print nothing. The four lines marked REJECTED are expected. They test a missing block reflection, an undersized first-moment bound, an insufficient difference order and a spectral cut that fails the stated estimate. To test the optimization guard separately, `python3 -ISB -O verify_all.py` should exit with code 1.

The verifier enumerates local incidence and signed words, checks algebraic stencils and the rational constants in the displayed estimates, and probes reflected grids and quaternion variations. Finite grids are regression tests. The general arguments, including conditioning, integration by parts, pressure estimates and infinite-volume limits, are in the manuscript. There is no official checker for this expert-reviewed block and no independent formal proof is claimed.

## Provenance

The live collection and issue searches were checked on 21 December 2026. The block statement and accepted results are identified by collection and issue numbers in the proof and log. The source comparison includes Chatterjee's correlation-length question and free-energy work, Shen–Zhu–Zhu on strong coupling, and Lüscher on the transfer matrix. This package was prepared with OpenAI Codex. Nothing was submitted or published. Preserve the original native session for a possible redacted export. The work log is separate from that record.

