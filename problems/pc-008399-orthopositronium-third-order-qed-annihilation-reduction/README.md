# Orthopositronium decay at third order

**Partial Result** for [PC-8399 (PC-008399)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008399/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is determined

The box diagram in which the pair first annihilates into one virtual photon has a velocity-dependent interference with direct three-photon decay. I extract its hard slope from the three-photon cut of the equal-mass singlet vector vertex. Removing a square-root singularity before taking the derivative gives a contribution of **−21.00705** to $D_o$ in the scheme below. The subtraction proof covers the soft corners of the photon phase space. It also explains why the removed term reproduces the known free Green function contribution.

For electron QED with pole mass, on-shell coupling and the dimensionally regulated triplet current at $\overline{\rm MS}$ scale $m$, the resulting reduction is

$$
\boxed{D_o=H_3(m)+D_5+34.66334\ \text{(central inputs)}.}
$$

Here $H_3$ is the leading-velocity hard three-photon rate coefficient, including interferences. $D_5$ is the first radiative correction to the five-photon width, normalized to the leading three-photon width in units of $(\alpha/\pi)^3$. **Both remain open.** The offset includes the slope above and has a conditional range $[34.63361,34.69308]$. This range does not bound $D_o$.

| Component of the offset | Central value |
|---|---:|
| Third-order matrix element of the leading triplet current, squared and normalized | +156.40613 |
| One-loop rate times second-order matrix-element correction | +26.79127 |
| One-loop velocity correction, including the annihilation box | −148.53406 |
| **Sum** | **+34.66334** |

The proof also bounds part of $H_3$. The vertex and propagator factors multiplying the amputated virtual-photon decay amplitude contribute between −47.668 and −46.441 with the input bands in §8. Section 7 derives a separate, overlapping result for the complex pole. **Do not add these bounds to each other or add the boxed offset to a hard coefficient that already includes binding.**

The form-factor coefficients and several lower-order and ultrasoft numbers come from external calculations. The intervals rigorously propagate specified input ranges. The input ranges themselves are hypotheses. Section 6 flags a conditional discrepancy between published QED and QCD amplitude squares. The offset uses neither square.

**Revision of 2026-12-31.** The first version swapped the $F_1$ and $F_2$ rows of the singlet threshold coefficients. At commit `1138368` the file `series-nhsing-ren-4-veF1.m.gz` starts with imaginary constant $+1.5875324006618226$, and `veF2` starts with $-1.0933196899611506$. The package driver states that `veF1` is $F_1$. The $s=0$ files of the same commit confirm this: `veF1` has $F_1(0)=0$, and `veF2` has $F_2(0)=0.37100529210723376$, the known electron-loop light-by-light term of the electron $g-2$. With the corrected rows the singlet slope coefficient is $G_{\rm ann}=8.51383586$ (was $7.04188772$). Its contribution to $D_o$ is $-21.00705$ (was $-17.37516$), and the offset is $34.66334$ (was $38.29523$). The leading annihilation coefficient, the free-Green check and the bounds on $K$ do not change. See [REVISION_SUMMARY.md](REVISION_SUMMARY.md).

## How to check

Read [proof.md](proof.md) for the normalization, analytic subtraction, coefficient assembly, input provenance and open terms. Run the following in this directory with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) is single-threaded, standard-library only and offline. It uses exact polynomial operations and outward-rounded rational intervals. It tests the projection and subtraction identities, the independent vector residue and hyperfine checks, cancellation of the factorization scale, the known logarithms, the hard products and the Gram bounds. It evaluates the Laporta–Remiddi light-by-light closed form with rigorous bounds to check which file is $F_1$. All 18 altered calculations must be rejected, including a swap of the file labels and a swap of the threshold rows. [verification_output.txt](verification_output.txt) records the exact standard output. The code does not recalculate the published loop data or automate the analytic convergence proof.

## Relation to earlier work

On 2026-12-30 the live card was open. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-8399, PC-08399 and PC-008399 found no matching issue. Searching by subject identified [issue 12999 on PC-7019](https://github.com/OpenRSI-Foundation/physics-commons/issues/12999), which reports the cubic closed-loop term and non-annihilation vacuum-polarization pieces. The cubic term reappears as an overlap check only. The new claims here concern the absorptive derivative and its endpoint subtraction, the triplet width reduction and scale constraints, and the bounds for additional virtual-annihilation terms. Priority is subject to further literature and expert review. This revision answers the maintainer review in [issue 15186](https://github.com/OpenRSI-Foundation/physics-commons/issues/15186).
