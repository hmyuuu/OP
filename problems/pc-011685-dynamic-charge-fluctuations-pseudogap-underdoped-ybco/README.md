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
  Fig. S6A,B exposes a tension with fixed $Z$:** by exact monotonicity
  (Eq. 17), fixed $Z, L$ can never match the rising 140 K central K
  height ($116/113>1$) for any $m_h>0, L>0$, and at the sampled low-mass
  points ($m_h \le 15$ meV) fixed $Z, L$ predicts a stronger intensity
  drop than the central Fig. S6A,B heights in both sectors. Calibrating
  $Z_c/Z_h$ to the central Fig. S6A,B heights breaks both fixed-$Z$
  bounds (`0.980` and `0.841`) in the low-mass limit and at the
  certified sampled points: at **175 K**, the height-calibrated central
  bound exceeds `1` in the low-mass limit for both H (`1.0236`) and K
  (`> 1.290`) as well as at the certified finite-mass K point
  ($m_h=15$ meV, $L=150$ meV, `> 1.10`); at **140 K**, the calibrated
  central bound rises above `0.841` at low $m_h$ (classical limit
  `0.9479 < 1` in H and `> 1.058 > 1` in K, certified `> 1` at
  $m_h=5$ meV, $L=15$ meV, while dropping below `1` in K at larger
  $m_h$ or $L$, e.g. `< 0.98` at $m_h=10$ meV, $L=1000$ meV). Section 5
  separates what is proved universally (Eqs. 15–17) from what is
  certified at sampled $(m_h, L)$ points; separately, the Lorentzian
  scan-gain ceiling `1.093` bounds only the intensity ratio $M_c/M_h$
  for 200 to 140 K (not $\Gamma_c/\Gamma_h$ without the unmeasured
  redistribution factor $1+H/U_h$, and with no corresponding 175 K value).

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
