# PC-11685 · Dynamic charge fluctuations and the pseudogap in underdoped YBCO

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

The [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011685/)
asks whether dynamic charge fluctuations contribute to the loss of low-energy
electronic states on cooling. The causal fraction in YBCO remains unknown.

[The proof](proof.md) derives two tests for direct scattering by a dynamic
charge mode, with a fixed internal electronic spectrum and coupling.

* **Spectral redistribution.** A sharp bound limits the increase in
  charge damping using the total charge intensity and the energy distribution
  of the intensity lost on cooling. An unchanged folded spectrum cannot
  increase this damping. Softening at fixed total intensity can produce
  electronic depletion. The proof gives an exact example and a second
  mechanism with identical equilibrium spectra and a different response
  to intervention.
* **Momentum narrowing and height–width reconciliation.** For the damped
  mode and width calibration in Section 4 with residue $Z$ and inertia
  scale $L$ held fixed, a softening peak must narrow by a factor strictly
  below the fourth root of the cold-to-hot temperature ratio to increase
  zero-energy damping. Applying that fixed-$Z$ model to the central
  broad-peak widths of the [UD81 film, Figs. S1B and S6](https://arxiv.org/pdf/1809.04949),
  including one pixel of reading uncertainty, gives conditional fixed-$Z$
  damping ratios below 0.980 at 175 K and 0.841 at 140 K relative to
  200 K. **However, reconciling Eq. (8) with the central BP heights in
  Fig. S6A,B rules out fixed $Z$ in K for every hot mass $m_h>0$ and in H
  for low hot masses ($m_h \lesssim 50$ meV at 175 K; $m_h \lesssim 20$–$33$
  meV at 140 K).** Calibrating $Z_c/Z_h$ to match the Fig. S6A,B heights
  breaks both fixed-$Z$ bounds (`0.980` and `0.841`): at **175 K** it no
  longer excludes $\Gamma_c/\Gamma_h > 1$ even at the central readings (K
  exceeds `1.08` for all $m_h>0$, and H reaches `1.0236` in the low-mass
  limit), and at **140 K** K exceeds `1` for low hot masses ($m_h \lesssim
  10$ meV, low-mass limit `> 1.058`) while central H rises to `< 0.948`.
  The height-and-width-consistent UD81 bound therefore rests on Theorem 1's
  $Z$-independent scan-gain ceiling (`1.093`), not fixed-$Z$ Theorem 2.

**In addition, the sign can reverse within the plotted fit bars.** The film's 180 K
crossover comes from resistance. The calculations do not establish the
width calibration, a charge energy cap, electronic weight loss on that
film, or a doping series of causal effects. Section 5 separates those
assumptions from the observations and gives the full height–width
reconciliation. Section 6 specifies the missing tests.

## Verification

Run from this directory with Python 3.8 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) uses the Python standard library, one thread,
exact rational arithmetic and rational enclosures of exponential functions.
It checks polynomial identities, the figure-based interval calculations,
the energy continuum in 12 finite intervals and one tail per temperature,
and the spectral examples, plus exact Kramers–Kronig and outward-rounded
rational enclosures reconciling the Fig. S6A,B BP heights. All 13 negative
controls must fail at their specified checks. The [reference stdout](verification_output.txt) is
provided byte for byte. The checks start from the transcribed measurements
in the proof. They cannot validate experimental assumptions or replace
expert review of the derivation.

## Public record

The canonical card was open when checked on 2026-12-30. A search of the
[public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues)
under PC-11685, PC-011685 and PC-0011685 found no matching competing
submission. The numeric hit [issue 11685](https://github.com/OpenRSI-Foundation/physics-commons/issues/11685)
concerns PC-1905. This search does not establish priority.
