# Orthopositronium decay at third order

**Partial Result** for [PC-8399 (PC-008399)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008399/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is determined

The box diagram in which the pair first annihilates into one virtual photon has a velocity-dependent interference with direct three-photon decay. I extract its hard slope from the three-photon cut of the equal-mass singlet vector vertex. Removing a square-root singularity before taking the derivative gives a contribution of **−17.37516** to $D_o$ in the scheme below. The subtraction proof covers the soft corners of the photon phase space. It also explains why the removed term reproduces the known free Green function contribution.

For electron QED with pole mass, on-shell coupling and the dimensionally regulated triplet current at $\overline{\rm MS}$ scale $m$, the resulting reduction is

$$
\boxed{D_o=H_3(m)+D_5+38.29523\ \text{(central inputs)}.}
$$

Here $H_3$ is the leading-velocity hard three-photon rate coefficient, including interferences. $D_5$ is the first radiative correction to the five-photon width, normalized to the leading three-photon width in units of $(\alpha/\pi)^3$. **Both remain open.** The offset includes the slope above and has a conditional range $[38.26549,38.32497]$. This range does not bound $D_o$.

| Component of the offset | Central value |
|---|---:|
| Third-order matrix element of the leading triplet current, squared and normalized | +156.40613 |
| One-loop rate times second-order matrix-element correction | +26.79127 |
| One-loop velocity correction, including the annihilation box | −144.90217 |
| **Sum** | **+38.29523** |

The proof also bounds part of $H_3$. The vertex and propagator factors multiplying the amputated virtual-photon decay amplitude contribute between −47.668 and −46.441 with the input bands in §8. Section 7 derives a separate, overlapping result for the complex pole. **Do not add these bounds to each other or add the boxed offset to a hard coefficient that already includes binding.**

The form-factor coefficients and several lower-order and ultrasoft numbers come from external calculations. The intervals rigorously propagate specified input ranges. The input ranges themselves are hypotheses. Section 6 flags a conditional discrepancy between published QED and QCD amplitude squares. The offset uses neither square.

## How to check

Read [proof.md](proof.md) for the normalization, analytic subtraction, coefficient assembly, input provenance and open terms. Run the following in this directory with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) is single-threaded, standard-library only and offline. It uses exact polynomial operations and outward-rounded rational intervals. It tests the projection and subtraction identities, the independent vector residue and hyperfine checks, cancellation of the factorization scale, the known logarithms, the hard products and the Gram bounds. All 16 altered calculations must be rejected. [verification_output.txt](verification_output.txt) records the exact standard output. The code does not recalculate the published loop data or automate the analytic convergence proof.

## Relation to earlier work

On 2026-12-30 the live card was open. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-8399, PC-08399 and PC-008399 found no matching issue. Searching by subject identified [issue 12999 on PC-7019](https://github.com/OpenRSI-Foundation/physics-commons/issues/12999), which reports the cubic closed-loop term and non-annihilation vacuum-polarization pieces. The cubic term reappears as an overlap check only. The new claims here concern the absorptive derivative and its endpoint subtraction, the triplet width reduction and scale constraints, and the bounds for additional virtual-annihilation terms. Priority is subject to further literature and expert review.
