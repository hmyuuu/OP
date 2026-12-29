# PC-16190 · Partial Result

**Compensation by spins outside the resonating hexagons**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem PC-016190](https://openrsi.foundation/openrsi-physics/commons/p/PC-016190/) · [Proof and physical interpretation](proof.md) · [Exact verifier](verify_all.py) · [Run transcript](verification_output.txt)

## Main finding

The two patterns have different ways to gain energy. Isolated six-spin rings win by $0.01707219J$ per site over the best product of singlet motifs for the overlapping pattern. The latter packs four overlapping hexagons into each 12-spin truncated tetrahedron and leaves a quarter of the spins on separate tetrahedra. Coupling those remaining spins to the resonating triangles makes up most of the deficit. This response is available directly in the nearest-neighbor spin Hamiltonian.

| Exact Taylor coefficients combined at unit argument | Overlapping minus hard-ring energy per spin in units of $J$ |
|---|---:|
| Isolated motifs | +0.01707219 |
| Through second order | +0.00261699 |
| Through third order | −0.00101892 |

These are two specified expansions with different starting points. **The sign reversal is a warning about truncation.** The polynomials explain a competition on the scale of the individual energy gains. They cannot establish the reported gap below $10^{-4}J$ per spin or decide which crystal survives unrestricted optimization.

## What holds at full coupling

[Section 3](proof.md#3-full-coupling-test-using-bond-means) gives necessary entanglement tests for arbitrary states, independent of any series convergence. Allow the bond-class means other than the tested pink contacts to vary by $\pm0.001$ around the values in [Figs. 4 and 9b of the variational study](https://arxiv.org/pdf/2509.13746v3). If every specified up contact were separable, the energy per site in units of $J$ would be at least

* $-0.480380625$ for separability between neighboring hard rings on those contacts,
* $-0.470608300$ for separability between the external dimer and active triangle in the overlapping pattern.

Both floors exclude $-0.4847$. The boxes are sensitivity tests, and the source's rounded correlations are inputs to the application. No raw Monte Carlo data or wave functions were available to the verifier.

[Section 5](proof.md#5-what-selects-the-residual-tetrahedral-singlets) also isolates a distinct effect inside the overlapping pattern. Free tetrahedral singlets first split at sixth order. The three-doublet part has norm density below $0.00002173$ in the coefficient of that order. This leaves other terms and the comparison of the two crystals open.

## Reproduction

Run from this directory with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

To compare the bytes without modifying the transcript, run

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The script is single-threaded, uses only the standard library, reads no data files and uses no network. It enumerates the specified covers, checks local spectra, bounds resolvent errors, recomputes the hard-ring contractions independently, sums sixth-order time orderings, verifies both entanglement inequalities and rejects eight deliberately false mutations. [Section 6](proof.md#6-how-to-audit-the-exact-computation) explains the arithmetic and error propagation. The graph, perturbation and spin arguments are supplied in the proof for human review.

## Scope and public record

On 2026-12-30 in Taipei the live card was open. Searches of [the public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) in titles, bodies and comments returned no matches for [PC-16190](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-16190%22), [PC-016190](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-016190%22) or [PC-0016190](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0016190%22). This is a dated search, with no guarantee of priority. The proof credits earlier results and specifies the new calculations. No submission was posted.

The open boundary is a controlled comparison of two order-retaining, reoptimized states at uniform exchange on common clusters and in the large-size limit. In particular this work cannot distinguish a genuine tie at the reported precision from a common variational bias.
