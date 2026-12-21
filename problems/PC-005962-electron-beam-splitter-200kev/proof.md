# 200 keV coherent two-port electron splitter

## Result

A quantitative 200 keV model gives a sharp partial answer.

* The cited nanograting parameters give a balanced two-port throughput of `T_bs = 0.722645` for 1 nm amorphous carbon and `T_bs = 0.788473` for 1 nm gold. These values include the repeated-pass inelastic loss and an ideal aperture that retains only orders 0 and +1.
* At the selected operating points, the unconditional output probabilities are substantial and approximately balanced. The ideal conditional fringe visibility is above `0.9997`.
* A single-pass vacuum Kapitza–Dirac grating in the Raman–Nath regime has an exact symmetric pair of first orders, but its maximum two-selected-order throughput is only `0.677134`. The remaining population occupies the zero and higher orders.
* A Bragg-regime optical coupler can be an ideal two-state unitary in the model, but the supplied sources do not report a 200 keV demonstration of that regime. The calculation therefore does not establish the open experimental claim `T_bs ≈ 1` at 200 keV.

The strongest verified conclusion is **PARTIAL**. Coherent splitting with good balance is supported by the model. Near-lossless operation at 200 keV still needs an experiment or a device-specific loss and mode-overlap demonstration.

## Primary sources

The calculation uses the following primary sources supplied with the problem.

1. [Kruit et al., *Designs for a Quantum Electron Microscope*, arXiv:1510.05946](https://arxiv.org/abs/1510.05946). The standing-wave section identifies negligible absorption in vacuum, gives the Bragg two-state and Raman–Nath Bessel descriptions, and discusses the need to suppress higher orders.
2. [Yang et al., *An Efficient Two-Port Electron Beam Splitter via Quantum Interaction-Free Measurement*, arXiv:1808.03363](https://arxiv.org/abs/1808.03363). This paper supplies the sinusoidal-grating scattering matrix and the 200 keV examples used here. It uses `A = 0.02 pi`, `t = 1 nm`, and `lambda = 160 nm` for amorphous carbon, and `A = 0.058 pi` and `lambda = 84 nm` for gold. Its switch-point efficiencies are reported as about 55% and 63%, respectively. The switch point is the near-complete transfer point. The values below are evaluated at the first approximately balanced point, which is the operating point needed for a 50/50 interferometer.
3. [Moriova et al., *Coherent regime of Kapitza–Dirac effect with electrons*, arXiv:2511.14508](https://arxiv.org/abs/2511.14508). The experiment demonstrates coherent reversible sideband oscillations at 20 and 30 keV with a 1030 nm standing wave. It gives the ponderomotive phase-modulation parameter and the Bessel-order populations used for the vacuum comparison.
4. [Even-Haim et al., *Quantum Metrology in Transmission Electron Microscopy*, arXiv:2507.09243](https://arxiv.org/abs/2507.09243). This paper motivates a coherent two-path interferometer and notes that quantum-enhanced electron interferometry has not yet been experimentally demonstrated.

## Scattering model

For a one-dimensional sinusoidal phase grating, use the transmission function

```math
 g(x) = \exp\!\left[i\frac{A}{2}\sin\left(\frac{2\pi x}{P}\right)\right].
```

The Fourier coefficient from input order `i` to output order `j` is

```math
 S_{ji}=J_{j-i}(A/2),
```

where `J` is a Bessel function of the first kind. The numerical calculation keeps orders `m = -20, ..., 20`. Increasing the cutoff changes the reported figures by less than the displayed precision for the weak gratings used here.

The input is the direct order `m = 0`. One pass applies the grating, a scalar inelastic amplitude survival factor, and an ideal limiting aperture. For thickness `t = 1 nm` and inelastic mean free path `lambda`,

```math
 q=\exp[-t/(2\lambda)], \qquad
 P=\mathrm{diag}(\ldots,0,1,1,0,\ldots),
```

and the state after `N` passes is

```math
 |\psi_N\rangle=(PqS)^N|0\rangle.
```

The two useful unconditional probabilities relative to incident flux are

```math
 \eta_0=|\langle 0|\psi_N\rangle|^2,
 \qquad
 \eta_1=|\langle 1|\psi_N\rangle|^2,
 \qquad
 T_{\rm bs}=\eta_0+\eta_1.
```

The relative balance error and the ideal recombination visibility are

```math
 \delta=\frac{|\eta_0-\eta_1|}{T_{\rm bs}},
 \qquad
 V_0=\frac{2\sqrt{\eta_0\eta_1}}{T_{\rm bs}}.
```

A phase scan at a second 50/50 combiner gives

```math
 I_+(\phi)=\frac{1}{2}\left[T_{\rm bs}+2|\gamma|\sqrt{\eta_0\eta_1}\cos(\phi+\phi_0)\right],
```

where `gamma` is the mutual-coherence and mode-overlap factor. The calculation below sets `gamma = 1`, so the listed visibility is an ideal upper bound. A measured visibility directly estimates `|gamma|` after the small balance correction.

With the scalar-loss model, the inelastic survival and the loss budget are

```math
 S_{\rm inel}=\exp(-Nt/\lambda), \quad
 L_{\rm inel}=1-S_{\rm inel},
```

```math
 L_{\rm aperture}=S_{\rm inel}-T_{\rm bs}, \quad
 L_{\rm total}=1-T_{\rm bs}.
```

The aperture loss is the residual population removed by the repeated order filter. It includes the finite quantum-Zeno leakage into blocked orders. A separate run with no aperture reports how much population would remain outside the two useful orders if those orders were allowed to build up.

## 200 keV kinematics

For kinetic energy `K = 200 keV`, using `m_e c^2 = 510.99895 keV`,

```math
 \gamma=1+K/(m_ec^2)=1.391390237,
```

```math
 v/c=\sqrt{1-\gamma^{-2}}=0.695314471,
 \qquad
 pc=\sqrt{K(K+2m_ec^2)}=494.367859\;\mathrm{keV}.
```

The electron de Broglie wavelength is `2.507934 pm`. For a 1030 nm optical standing wave, adjacent Kapitza–Dirac orders are separated by

```math
 \Delta\theta=\frac{2\hbar k}{p}=\frac{2\lambda_e}{\lambda_{\rm opt}}
 =4.869775\;\mu\mathrm{rad}.
```

This is a resolution requirement for the mode sorter and detector. It does not create a loss by itself.

## Material-grating results at the balanced point

An integer pass count near the first 50/50 crossing is chosen for each cited material. The carbon case is exactly balanced to the shown precision at `N = 50`. The gold case is balanced at `N = 17`.

| grating | `N` | `eta_0` | `eta_1` | `T_bs` | balance error `delta` | ideal `V_0` |
|---|---:|---:|---:|---:|---:|---:|
| 1 nm amorphous carbon, `A = 0.02 pi`, `lambda = 160 nm` | 50 | 0.361299 | 0.361346 | 0.722645 | 0.000065 | 0.999999998 |
| 1 nm gold, `A = 0.058 pi`, `lambda = 84 nm` | 17 | 0.402694 | 0.385779 | 0.788473 | 0.021454 | 0.999769844 |

The corresponding loss budgets are

| grating | inelastic loss | aperture loss | total loss |
|---|---:|---:|---:|
| amorphous carbon | 0.268384 | 0.008970 | 0.277355 |
| gold | 0.183216 | 0.028311 | 0.211527 |

The aperture is doing useful work in both cases. If it is removed while retaining the same number of passes and no inelastic loss, the population outside orders 0 and +1 is `0.455925` for carbon and `0.446906` for gold. The repeated aperture prevents that population from accumulating, while the material inelastic channel remains the dominant loss in this model.

The source paper's switch-point numbers are lower because that point aims for nearly complete transfer into the +1 port. A balanced interferometer should be evaluated at the earlier 50/50 point. The two operating points answer different engineering questions.

## Vacuum Raman–Nath comparison

For a ponderomotive standing wave in the Raman–Nath regime, the order probabilities are

```math
 \eta_n=J_n(\beta)^2,
```

with `beta` continuously tunable by the optical intensity. Selecting the symmetric `n = +/-1` pair makes the outputs exactly balanced. Maximizing their sum gives

```math
 \beta_*=1.8412,
 \qquad
 \eta_{+1}=\eta_{-1}=0.338567,
 \qquad
 T_{\pm1}=0.677134.
```

The remaining `0.322866` is in the zero and higher orders. Vacuum eliminates material inelastic scattering, but a single Raman–Nath interaction therefore does not produce a nearly lossless two-port device. The Bragg limit couples only two orders in the ideal coupled-wave model and can reach `T_bs = 1` at a 50/50 setting. Establishing that regime with 200 keV electrons requires a demonstrated interaction length, laser intensity, angular acceptance, pulse overlap, and mode sorter. Those device-specific data are absent from the supplied sources.

## What a coherence measurement would establish

After the splitter, a controlled phase scan at a second combiner should be fitted to the sinusoid above. The count sum fixes `T_bs`. The two separated output counts fix `eta_0` and `eta_1`. The normalized fringe contrast gives `|gamma|`.

For Gaussian differential phase noise with standard deviation `sigma_phi`, the additional visibility factor is `exp(-sigma_phi^2/2)`. The balance values above permit `sigma_phi < 0.459 rad` for `V > 0.90` and `sigma_phi < 0.142 rad` for `V > 0.99`, assuming mode overlap is otherwise ideal. These are experimental acceptance criteria, not measured values.

## Verification

`verify_all.py` is a standalone Python standard-library program. It rejects optimized execution because assertions can disappear under `-O`, and it contains no explicit `raise` statement. The `--negative-control` mode intentionally tests the false claim that the gold case has `T_bs >= 0.99` and exits nonzero.
