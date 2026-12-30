# PC-8368 · How many exposed moments would the bilayer nickelate upturn require?

**Partial Result** for [Physics Commons PC-008368](https://openrsi.foundation/openrsi-physics/commons/p/PC-008368/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Answer in brief

Moment scattering can reproduce the pressure and Sr curves. The sampled zero-field curves also admit a saturating conductance correction and a temperature-dependent loss of Drude weight. The fits alone leave the origin unresolved. **The amplitude and temperature dependence impose stronger tests than the goodness of fit.**

* On [sample S3 at 13 GPa](https://doi.org/10.6084/m9.figshare.30363781), a fixed population of Hamann scatterers requires at least **0.459 mΩ cm** of saturation amplitude if the metallic background is concave in temperature squared and the three ordinates can each move by 0.001 mΩ cm. Even 1% independent errors leave a bound above 0.220 mΩ cm. This bound concerns the extrapolated amplitude parameter. The observed resistance change is much smaller.
* On the [Sr substitution x = 0.38 trace, Fig. 1g](https://arxiv.org/pdf/2603.01120v2), the low-temperature slope change excludes a plain logarithm in either resistance or conductance under stated background conditions. Between about 1.72 and 6.02 K, thermally populated dimers with **all gaps at least 3 K** give the wrong sign in the tested scattering model. Persistent or softer moments remain possible.
* An [oxygen-annealing control at fixed Sr content 0.21](https://doi.org/10.5281/zenodo.17976515) exposes a limitation of a literal one-moment-per-singly-occupied-rung model. For cycle 10 the required scatterer-to-carrier ratio exceeds 1.06, versus a maximum of about 0.559 under an ionic single-band count and six equivalent bilayers. The exclusion is conditional on those assumptions. Oxygen tuning is a separate experiment from Sr substitution.

## What the result adds

[proof.md](proof.md) develops a two-temperature bound for thermal activation, a three-temperature bound for competing magnetic and conductance contributions, and an exact interval for the singly occupied rung probability given orbital occupation and integrated even spin weight. The transport bounds allow a distribution of Kondo temperatures and current redistribution in a passive resistor network. The microscopic count adds stronger assumptions. Section 7 gives constructive fits and Section 8 explains how independent measurements could falsify each interpretation.

The calculation tests specific transport realizations of the [two-component proposal](https://arxiv.org/pdf/2606.04821v2). It does not derive resistivity from the interacting Hamiltonian, establish why the transition temperature falls, or distinguish a moment created by a defect from an intrinsic moment with the same scattering kernel. The radii used for sensitivity tests were chosen for this analysis. Actual systematic errors may differ.

## Reproduce the numerical checks

Run from this directory with Python 3, standard library only.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded and offline. It embeds 177 selected observations from three public sources, including 47 vertices of a plotted path. Section 9 of the proof gives the source links, file digests, coordinates and sampling rule. I checked the selected indices and numerical values against the public files separately. The verifier takes those inputs as given. It encloses the arithmetic with rational intervals, tests 15 explicit fitted profiles and rejects nine negative controls. [verification_output.txt](verification_output.txt) is the exact stdout.

## Status and scope

On 30 December 2026 the live card showed open status. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-8368`, `PC-08368` and `PC-008368` returned no matching issues. The proposed contribution is the combination of the proved bounds, the curve-level tests and the conditional microscopic exclusion. A search cannot establish priority. This package has not been posted or peer reviewed.

