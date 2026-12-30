# Long-time escape from a mixed resonance

[Physics Commons PC-13043](https://openrsi.foundation/openrsi-physics/commons/p/PC-013043/) · **Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

**When do the layer fluxes predict survival?** For each accessible layer, divide its area by its total incoming flux to obtain its mean visit time. Let $H(n)$ sum the fluxes of layers with mean visit time at least $n$. [Theorem A](proof.md#3-which-layer-fluxes-control-the-exponent) identifies an additional term in the lower logarithmic exponent from small-flux subsets of the faster layers. If $H(n)=n^{-\gamma+o(1)}$ with $\gamma>1$, the proof gives a necessary and sufficient cut inequality for the survival exponent to converge to $\gamma$. An extension handles oscillating flux profiles. No independence of crossings is assumed.

**What can be proved for a fixed map?** [Theorem B](proof.md#5-a-fixed-analytic-resonance) constructs an analytic plane twist map with a homoclinic resonance, a transverse tangle and a stable elliptic island. For uniform incoming area, the probability of at least one uninterrupted visit of length at least $n$ to a specified parabolic region is bounded above and below by positive constants times $n^{-14/5}$. Accessible areas and fluxes there scale as $s^{9/2}$ and $s^7$. The full survival exponent has liminf at least 1 and limsup at most $14/5$.

**Open gap.** The parabolic region gives one contribution. The full tail may also depend on returns and longer trapping elsewhere. Equation (21) isolates a missing bound on triple overlaps. Accessibility and scaling of a cantorus hierarchy around the island remain unproved. The examples with identical coarse data and different exponents use piecewise translations. The original convergence question for the full mixed resonance remains open.

## Verification

Run in this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) uses single-threaded integer and rational interval arithmetic offline. It checks the manifold and entrance inequalities, the elliptic twist calculation, and an entire rectangle of area $10^{-35}$ whose second preimage survives 100,002 iterates. It also checks 65,536 finite domain/time pairs, 15,309 overlap cases, five pairs of weighted excursion families, and rejects 11 deliberate mutations. [Recorded stdout](verification_output.txt) is the exact output of the command, with exit code 0.

[The proof](proof.md) supplies the infinite-time arguments and states the external theorems. The finite checks alone cannot determine the asymptotic exponent.

## Public record

The [canonical card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013043/) was marked open on 2026-12-30. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matching issues under PC-13043, PC-013043, PC-0013043 or the title at the time of the check.
