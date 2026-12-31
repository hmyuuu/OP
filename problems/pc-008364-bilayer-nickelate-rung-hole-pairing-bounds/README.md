# Which holes break Hund-mediated pairs in a bilayer?

**Partial Result** · [PC-8364 / PC-008364](https://openrsi.foundation/openrsi-physics/commons/p/PC-008364/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

The same average $d_{z^2}$ filling can give opposite predictions for interlayer singlet pairing. In a projected bilayer model, removing one electron from a rung leaves a spin whose layer-even response suppresses pairing of the itinerant $d_{x^2-y^2}$ electrons. Removing both electrons from a rung simply removes its contribution. The difference survives a full frequency calculation with the normal self-energy.

At **0.15 holes per $z$ site**, one constructed distribution excludes this instability at every positive temperature. With the same filling, exchange, band densities and Hund vertex, placing the holes on empty rungs instead gives an instability at 40 K. These are conditional model results. The dominant interaction in actual films remains open.

## Quantitative test

[The proof](proof.md) develops three results.

- **Spin spectra.** The largest cumulative excess of layer-odd over lower-energy layer-even spin weight bounds the possible net Hund contribution. Equations (7)–(8) give a test of whether it can supply even half the critical pairing form. The dimensionless coefficient is certified between 0.23063 and 0.23070.
- **Orbital filling.** The one-electron rung gives a negative definite contribution even with an inelastic odd spin resonance. The occupation of those rungs is an independent variable when the charge distribution is unconstrained. Equation (9) shows how an absolute spin moment could determine it under the dimer assumptions.
- **Low temperatures.** Equation (11) excludes pairing for every positive temperature using bounds on spectral moments and static even weight. It avoids extrapolating a frequency cutoff or a temperature scan.

For the [strained Sr film series, Fig. 1g and Fig. 4](https://arxiv.org/pdf/2603.01120v2), identify the three 98% resistive onsets with pairing temperatures as a working hypothesis.

| Model assumption | Conditional conclusion |
|---|---|
| Half-filled $z$ parent and shared dimer gap anywhere from 44.4 to 88.8 meV | The rise from 43.2 to 45.3 K requires more than a 2% increase in $G=3N J_H^2/16$. |
| Same parent coupling at 35.3 K, all $z$ holes on different rungs | Fewer than 0.034 holes per $z$ site are allowed for any positive one-electron splitting. |
| Partly depleted parent and adjustable rung populations | Fixed $G$ reproduces the three onsets within 0.04 K and permits no instability for the fourth composition. |

Under the same half-filled parent calibration, allowing the holes to equilibrate in a projected $t$-$J$ rung with splitting $b\ge J$ gives a bound of **0.0355 holes per $z$ site** at 35.3 K without prescribing their distribution.

The last row is an inverse construction with tuned populations. To realize its first three charge distributions in the equilibrium rung model at the specific chosen splitting ($b = 400$ meV) would require lowering the empty rung by more than 0.32 eV relative to the bare model; this $>0.32$ eV figure is specific to our constructed populations at $b = 400$ meV and does not lower-bound all allowed choices of $b$ and populations (e.g., $b = 100$ meV with $G = 26$ meV, $J = 88.8$ meV, $h = 0.05, 0.06, 0.07$, and $p_1 = 0.0290, 0.0164, 0.0511$ reproduces the three onsets with an empty-rung lowering of only $\approx 24$–$37$ meV by Eq. (13)). The gap range is a sensitivity choice based on spin-wave energy scales. The study does not measure the required dimer charge probabilities. The numerical intervals concern arithmetic and the infinite frequency tail, with no allowance for experimental uncertainty. Sr content is not a measurement of orbital filling.

## Files and reproduction

- [proof.md](proof.md) gives the model, proofs, film inputs, comparisons with prior work, and limits.
- [verify_all.py](verify_all.py) verifies the numerical inequalities with integer and rational arithmetic, closed interval subdivision, finite lower witnesses and bounds on the infinite tail.
- [verification_output.txt](verification_output.txt) is the exact standard output of the run below.

Run from this directory with Python 3 using only the standard library. No network, data download or parallel workers are used.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To compare the transcript byte for byte, append ` | cmp - verification_output.txt` to the command. The seven `REJECT` lines are intentional negative controls. The final `PASS` covers the numerical certificates. The derivations, experimental interpretation and choice of approximation require expert review.

## Public record

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008364/) was open when checked on 30 December 2026. No matching issue surfaced in the public repository for [PC-8364](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-8364%22), [PC-08364](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-08364%22) or [PC-008364](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-008364%22). Adjacent work includes [film doping in a hybridization model](https://github.com/OpenRSI-Foundation/physics-commons/issues/7771) and [transport and pairing from spin fluctuations](https://github.com/OpenRSI-Foundation/physics-commons/issues/9973). The searches establish the scope of the comparison and cannot guarantee priority.
