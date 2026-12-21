# PC-6544 verified partial result

## Scope

This is a reproducible, conditional result for the open question on ambient-pressure superconductivity in trilayer Ruddlesden–Popper nickelate films. It does not claim a film transition. The local primary PDFs used by the checker are

- Jiang et al., *Persistent structural distortions and absent superconductivity in trilayer nickelate thin films*, arXiv:2606.20941v1.
- Zhao and Botana, *Electronic structure of Ruddlesden–Popper nickelates: Strain to mimic the effects pressure*, arXiv:2412.04391v4.
- Puphal et al., *Separating the Density Wave Phase from Zero-Resistance Superconductivity in La4Ni3O10*, arXiv:2610.38959v1.

The source PDFs were read from the prior-run directory named in the task. `verify_all.py` is standalone and uses only the Python standard library. Its optional PDF audit reads the embedded compressed streams directly and checks the plotted landmarks used below.

## Reproducibility and integrity

Run the full audit with

```text
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
python3 verify_all.py --audit-pdfs \
  jiang.pdf puphal.pdf zhao.pdf
```

The checker uses exact rational arithmetic for all decisions and encloses square roots with integer arithmetic. It has no `assert` statements. It exits with an error under `python3 -O` or `python3 -OO`, so optimization cannot remove checks. The deliberate negative controls are required to fail. They test a false pressure-to-film assignment, an overstated structural quartic bound, two overstated electronic thresholds, and a non-PSD matrix witness. The run recorded in `verification_output.txt` ends with `PASS` and reports every negative control as rejected.

## Geometric strain target from the pressure benchmark

Puphal et al. report reproducible zero resistance under enhanced in-plane compression at 17.2 and 18.9 GPa. The checker digitizes their Fig. 4e using the plotted pressure ticks and area bars. With a ±0.05-pixel reading allowance it uses

```text
p = 20 (x - 344.402) / (472.652 - 344.402)
A/A0 = 1 - 0.08 (y - 174.828) / (226.277 - 174.828)
```

The three digitized rows are centered near 16.7, 18.5, and 20.6 GPa. Thus 17.2 GPa is bracketed by the first two rows and 18.9 GPa by the second and third. The resulting area and square-equivalent in-plane lattice intervals are

| pressure | relative area change | square-equivalent `a` from 3.845 Å | `a` from monoclinic `5.4047 × 5.45129 / 2` Å |
|---|---:|---:|---:|
| 17.2 GPa | −3.317281% to −3.001367% | 3.717451 to 3.729597 Å | 3.710815 to 3.722940 Å |
| 18.9 GPa | −3.555360% to −3.197297% | 3.708296 to 3.722064 Å | 3.701677 to 3.715420 Å |

The nominal film values printed by the checker are 3.787 Å at −1.508453%, 3.756 Å at −2.314694%, and 3.720 Å at −3.250975%. The SLAO value near −2.3% therefore does not reach the first pressure bracket under this geometric comparison. This is a screening map from a bulk pressure response to an in-plane strain scale. It is not evidence that a film at the mapped strain will superconduct.

## Structural conditions

Jiang et al. find that compression suppresses the density-wave transition in La4Ni3O10 films. The transition is absent on LAO at about −1.5% and on SLAO at about −2.3%, while no superconducting transition is observed across the tested oxygen-stoichiometry range. Their microscopy and diffraction instead find persistent in-plane rotations around the c axis in the inner layer of each trilayer unit. Those rotations decrease monotonically with compression, yet remain present on SLAO. The film reaches an I4/mcm-like state with remnant rotations, whereas the bulk superconducting structure is I4/mmm with all octahedral rotations suppressed.

The checker transcribes Jiang Fig. S19. The apical-angle path is 174.478, 169.436, 166.487, 163.439, 160.796, 158.405, and 155.881 degrees across the plotted strain path from −3% to +3%. At the −2% and 0% points the digitized bounds imply respectively

```text
180 - angle(-2%) < 10.57 degrees
180 - angle(0%)  > 16.56 degrees
```

For the four plotted structural energies P, B, R, and H, the derived gaps in meV per source cell are shown below. The six columns are B−P, R−P, H−P, H−B, H−R, and H+P−B−R.

| strain | B−P | R−P | H−P | H−B | H−R | H+P−B−R |
|---:|---:|---:|---:|---:|---:|---:|
| −2% | 106.669 | 39.564 | 175.749 | 69.081 | 136.185 | 29.517 |
| 0% | 50.586 | 71.613 | 139.639 | 89.053 | 68.026 | 17.439 |
| +2% | 31.944 | 134.571 | 180.026 | 148.082 | 45.455 | 13.511 |

All these differences remain positive under the digitization intervals. A conditional quartic screening model built from the rotation and tilt gaps gives a ratio greater than 3.10 with zero state allowance and a 0.1-degree angle allowance. Allowing 5 meV state uncertainty and 1 degree of angle uncertainty still gives a ratio greater than 1.17. These are energetic screening bounds from the plotted data. They are not a microscopic pairing calculation.

A viable film target therefore needs all of the following at once

1. a coherent, phase-pure trilayer film,
2. controlled oxygen stoichiometry verified independently of the transport contacts,
3. a compressive state in the approximately −3.0% to −3.6% geometric screening range if the pressure benchmark is to be mimicked, and
4. removal of the layer-inequivalent inner-layer rotations so that the structure is effectively I4/mmm rather than the observed I4/mcm-like state.

The fourth condition is the main structural obstruction in the present film data.

## Electronic-structure obstruction under pure compression

Zhao and Botana's Fig. 4 provides the M-point bonding, antibonding, and odd-level pixel separations for −3% strain, 30 GPa, and +3% strain. The checker permits ±4 pixels in each separation, a scale of 120 to 122 pixels per eV, and a direct diagonal correction `|d|` cap. The resulting mean-level and hopping ranges are

| state | mean range in eV | hopping `t` range in eV |
|---|---:|---:|
| −3% strain | 0.617486 to 0.694444 | 0.554524 to 0.701214 |
| 30 GPa | 1.071038 to 1.155556 | 0.721862 to 0.839689 |
| +3% strain | 1.024590 to 1.108333 | 0.632510 to 0.733623 |

The 30 GPa mean is separated from the entire −3% box by more than 0.376594 eV. The +3% mean is separated from that box by more than 0.330146 eV. The pressure hopping interval starts above 0.7218 eV, while the compressed interval ends below 0.7013 eV. In the separate 40 GPa hopping-transfer comparison encoded in the source model, the required mean is 1.162 eV, over 0.467556 eV above the compressed upper box edge.

The robust frontier for the allowed direct diagonal correction is

| `|d|` cap | certified mean-threshold scale | certified fractional-threshold scale |
|---:|---:|---:|
| 0 eV | 0.18393 eV | 21.555% |
| 0.12 eV | 0.11291 eV | 13.219% |
| 0.20 eV | 0.03177 eV | 3.845% |

The values are strict lower-threshold certificates over the full pixel boxes. The exact corner calculations are printed by the checker. A symmetric direct correction remains in the obstructed regime until a critical cap of 0.225378308 eV in the `d = 0` compressed-panel analysis. These calculations support a precise design conclusion. Straightening the apical bond by compression does not reproduce the pressure electronic structure by itself. A successful design must address the missing pressure-like dz2 molecular-band alignment as well as the remnant layer-selective rotations.

## Answer to the open question

The current evidence does not establish ambient-pressure superconductivity in a phase-pure trilayer film. It does provide a falsifiable target window and structural requirements. A useful next experiment would combine a coherent film near the −3% square-equivalent strain scale with direct oxygen-content metrology, diffraction or ptychography proving layer-equivalent rotation suppression, and four-terminal transport together with a superconducting response from the same trilayer film. The response must include zero resistance and a field-dependent or otherwise independent superconducting signature. Without those measurements, the proposal remains open.

Controlled La/Pr substitution may tune the electronic filling and lattice response, but the three local source PDFs contain no validated oxygen or La/Pr composition window. No numerical composition prescription is asserted here.

## File provenance

The local PDF SHA-256 values used for the audit are

```text
3085e9885723a04ef7d03d3c423ed80caa1bc13ed4ca14ffbea3163ae0b8648d  puphal.pdf
574db17d27292e4c90da2c7f1eb6d7a355d1ad03633b83905a46ea9a40ebf13e  jiang.pdf
dd02f7fe4a117eff73d37357f4ad8022aa1fde782641b072ee3dc7dc86f9b8f5  zhao.pdf
```

The checker transcript is preserved verbatim in `verification_output.txt`.
