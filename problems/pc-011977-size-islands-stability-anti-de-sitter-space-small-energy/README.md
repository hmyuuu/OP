# How long do small perturbations near the AdS₄ ground mode stay regular?

**Partial Result** for [Physics Commons, problem PC-11977](https://openrsi.foundation/openrsi-physics/commons/p/PC-011977/).

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For a spherically symmetric real massless scalar coupled to gravity in global AdS₄ with reflecting boundary, let $M$ be the conserved mass parameter and $d$ the relative size of the higher modes. If $p_j$ is the fraction of initial **linear** energy in mode $j$, use
$$
 d^2=\sum_{j\ge1}\left(\frac{2j+3}{3}\right)^6 p_j .
$$
For small initial energy and small $d$, [the proof](proof.md) gives a lower bound on regular evolution without trapped round spheres in boundary time,
$$
 T\ \ge\ \frac{c}{M(d+M)} .
$$
The constant $c>0$ is independent of the data in this neighborhood and is not evaluated numerically. The evolution retains all spatial modes.

- For any fixed $S>0$, a neighborhood of directions of positive relative size survives to $S/M$ for all sufficiently small $M$. For uniform directions in the first two real mode planes, the subset $d<\rho$ has exact fraction $(3/5)^6\rho^2$. Section 8 gives the allowable radius, the multimode formula and a probability bound for infinite-mode data. Each direction is rescaled to the same nonlinear mass.
- For $d=O(M)$, including pure ground-mode data, the guaranteed lifetime is at least a constant times $M^{-2}$.

The argument constructs an approximate invariant graph through fifth order and a corrected energy controlling the high modes. It uses the spherical field equations directly. **The all-time question remains open.** The guaranteed neighborhood depends on the observation time. These bounds do not determine the measure of globally stable solutions or the generic fate of small disturbances.

## Verification

Run from this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses exact integers and fractions, one thread and no network. It checks the mode polynomials, resonance cancellations, two nonzero detunings, the local energy correction, derivative commutator and lifetime exponents. All nine negative controls are rejected. [verification_output.txt](verification_output.txt) records the complete stdout. A repeat run exited with code 0 and matched it byte for byte. The program checks finite algebraic steps. The Sobolev estimates, continuation argument and infinite-dimensional proof require mathematical review.

## Public record

On 2026-12-30 the [canonical problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-011977/) listed the problem as open. Public GitHub issue searches under OpenRSI-Foundation for PC-11977, PC-011977 and PC-0011977, plus a phrase search in [physics-commons](https://github.com/OpenRSI-Foundation/physics-commons), found no competing result. [Issue 11977](https://github.com/OpenRSI-Foundation/physics-commons/issues/11977) is about a different card. This search cannot certify priority.
