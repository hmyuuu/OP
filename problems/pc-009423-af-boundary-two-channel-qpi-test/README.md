# PC-9423 · A two-channel test of the AF boundary mechanism

**Partial Result** for [Physics Commons PC-009423](https://openrsi.foundation/openrsi-physics/commons/p/PC-009423/) · Condensed matter / superconductivity

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

If weak spatial variation of a reconstructed band shifts the first contact with the antiferromagnetic (AF) boundary, how much quasiparticle interference (QPI) can it erase?

In the static AF plus d-wave model studied here, the contact is a saddle of the Bogoliubov energy. Its displacement makes the local density of states (LDOS) sensitive to small variations of the AF field even when the pairing amplitude is uniform. The same displacement broadens two Fourier signals separated by the AF wavevector. **The model predicts how much integrated QPI power survives averaging, using only the dependence of the spatial LDOS variance on energy resolution.** It also constrains the division of this power between the two transfers.

Let $R$ be the sum of the powers of the two averaged, impurity-centered signals divided by the sum of the average individual powers. For identical isolated scalar defects, in the scaling and normalization of [the proof](proof.md), Eq. (18) gives

$$
 R=1-\frac{\gamma}{2\pi}\frac{d^2}{d\gamma^2}
 \int_{\mathbb R}\operatorname{Var}\!\left[-\tfrac12\log((x-X)^2+\gamma^2)\right]\,dx .
$$

Here $x$ measures detuning from contact, $X$ is the local shift, and $\gamma$ is the Lorentzian half-width, all in the same scaled units. The variance is the limiting spatial variance of the clean spectrum divided by the square of its logarithmic coefficient. No distribution for $X$ needs to be fitted. Equal populations shifted by plus and minus one width give $R=3/4$. Their variance vanishes at the midpoint and peaks on both sides.

* **Two-channel constraint.** Equations (7)–(8) eliminate the common scattering strength. Repeated scattering by a fixed nonzero impurity cancels the leading opposite-gap term at $q_7$ and leaves a same-gap term at $q_4=q_7+(\pi,\pi)$ in raw conductance. The Born derivative has a different limit. The predicted residual can be hidden by a conductance ratio.
* **Heterogeneous impurities.** Equation (17) links the signed area at $q_4$ to the sum of the individual powers. It still holds when the impurity strength and local shift are correlated.
* **Geometry and density.** The logarithmic bias asymmetry predicts the split between the first contact and a tip defined on the reconstructed Fermi surface. Section 9 gives a continuous model path spanning normal-state hole densities of about 0.068 to 0.161 and a regular crossing at about 0.227 with AF order switched off. The reference bands recover the rounded crossover energies of the [2009 AF calculation](https://arxiv.org/pdf/0811.3751).

## Scope

The [problem-posing work](https://arxiv.org/pdf/2503.07726) calls for a microscopic explanation of the coincidence and its doping evolution. This result gives a quantitative test of one candidate mechanism. It establishes no one-sided onset of granularity or disappearance of the entire dispersive octet. A residual dispersing feature can occur above contact. The analysis requires large patches, narrow broadening and a single static folded band. The model path was chosen for a controlled comparison. It does not determine the AF order from hole doping or fit Bi-2212 or Bi-2201. Section 11 compares the assumptions with the measurements and describes how to falsify the prediction.

## Reproduction

The four files are complete in this directory.

| File | Purpose |
|---|---|
| [README.md](README.md) | Result, scope and instructions |
| [proof.md](proof.md) | Definitions, theorem, derivation, density table, limitations and references |
| [verify_all.py](verify_all.py) | Standalone single-threaded checks with exact rationals and outward-rounded enclosures |
| [verification_output.txt](verification_output.txt) | Saved standard output |

Run with Python 3.9 or later and the standard library only. No input, network access, packages, random seeds or external data files are needed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare without creating a new file, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A successful run prints nine expected `REJECT` lines for the mutated controls, then a final `PASS`. The finite checks cover the band hypotheses, projector and scattering algebra, power identities, momentum scans and density bounds. The stationary-phase and large-domain arguments require mathematical review.

## Provenance

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009423/) showed open status and no listed solution on 2026-12-30. Searches of [the public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) under both identifiers returned no matches. Literature and issue searches are limited checks of priority. The proposed advance is the joint LDOS and two-transfer constraint, building on existing AF reconstruction, impurity scattering and gap-inhomogeneity work. The calculation and write-up used Codex, public web and repository searches, and a local Python standard-library verifier. No new measurements or external submissions were made.

