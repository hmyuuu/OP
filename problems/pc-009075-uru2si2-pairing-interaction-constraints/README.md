# PC-9075 · The pairing interaction in superconducting URu₂Si₂

**Partial Result** · [Physics Commons PC-009075](https://openrsi.foundation/openrsi-physics/commons/p/PC-009075/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What the calculation establishes

**Longitudinal magnetic exchange can select the proposed singlet at 1.5 K in a projected model. The neutron spectrum and even the full diagonal Eliashberg mass response plus the transition temperature do not uniquely establish that selection.** The electron matrix element determines how strongly the mode scatters pairs between parts of the Fermi surface with opposite gap signs.

The [proof](proof.md) uses a dispersive, damped susceptibility based on [ambient-pressure neutron fits, Eqs. (1)–(2) and Table I](https://arxiv.org/pdf/1607.00967), with a wider test range motivated by [higher-resolution data](https://arxiv.org/pdf/1004.1899). It treats the ordering vector as reciprocal in a folded zone and assumes a common Ising pseudospin axis. It addresses three questions beyond the [static magnetic-exciton harmonic projection](https://arxiv.org/pdf/1108.4638).

| Question | Result | Location |
|---|---|---|
| When can a competing triplet win? | If the projected interaction favors the same side of the horizontal mirror at every Matsubara transfer, an equal-spin competitor matches or beats the entire scalar $E_g$ sector. | §2, Eqs. (3)–(4) |
| Can increasing the coupling always produce the required strength? | With independent reflection symmetries of the squared vertex, all active momenta within 0.082 Å$^{-1}$ of the folded center exclude $E_g$ at or above 1.5 K for every finite coupling in the wide box. The exclusion reaches 0.110 Å$^{-1}$ in the narrower box. Separate examples exceed the threshold at 0.084 and 0.113 Å$^{-1}$. | §3, Theorem 2 |
| Can different symmetries fit the same response and onset? | Two 16-patch models share every normal row sum, the boson spectrum, $0.923<\lambda_*<0.924$ and the first instability temperature. One selects $E_g$, the other $B_{1g}$. The difference of their normalized vertical scattering moments lies between 0.133 and 0.136. | §§4–5, Theorem 3 and Eq. (12) |

Section 6 proves a smooth-surface extension with exactly matched transition temperatures and arbitrarily close normal responses. The vertices may become sharply concentrated. Section 7 lists the physical assumptions that need independent tests.

The coupling is the additional first-frequency normal mass enhancement of the model. Its scale is tuned to the target. The pocket radii in the exclusions are **three-dimensional bounds relative to a common center**. Measured oscillation areas alone do not imply them. The examples are existence and exclusion tests, with no fitted microscopic vertex. Selecting a chiral combination additionally requires a quartic assumption. The actual interaction, its strength on reconstructed bands and the material's chirality remain open.

## Reproduce the certificates

Use Python 3.9 or later in the directory containing these files. The verifier uses only the standard library, a single thread, exact integers and fractions, with outward rounding for the interval estimates. It reads no files, makes no network calls and requires no installation.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare the result byte for byte without changing the saved transcript, run the following command.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The expected run ends successfully after **seven rejected negative controls**. A failed certificate or a surviving mutation raises an exception. The full frequency tail is bounded analytically for the upper certificates. Finite-support Rayleigh vectors give lower bounds. The program checks the arithmetic and angular algebra. The operator proofs, data provenance and empirical assumptions require human review.

* [proof.md](proof.md) contains the derivation, model definitions, references, interval protocol and limits.
* [verify_all.py](verify_all.py) contains the standalone numerical verifier.
* [verification_output.txt](verification_output.txt) contains its exact stdout.

## Public record and scope of the novelty claim

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009075/) displayed open status when checked on 30 December 2026. Searches of the public Physics Commons issue tracker in titles, bodies and comments found no matches for [PC-9075](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-9075%22), [PC-09075](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-09075%22) or [PC-009075](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-009075%22). Material-name searches returned other cards. The searches are time-specific and cannot establish priority. The proposed contributions are the conditional comparison and quantitative exclusions, the matched competing models, and their smooth extension. No experimental identification or peer review is claimed.
