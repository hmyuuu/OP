# PC-3600 — Isometric CFT trial defects and conditional bounds on antiholomorphic insertions

[Physics Commons PC-3600](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3600) · [Submission #3870](https://github.com/OpenRSI-Foundation/physics-commons/issues/3870) · **Partial result**

## What the construction establishes

Equation (1) in [the proof](proof.md) defines an explicit mixed-chirality trial family on the continuum sphere for odd $m\ge3$. A one-particle polar isometry gives exact finite-flux density and Berry formulas without assuming plasma screening. The empty correlator is the Laughlin state. With defects the electronic coordinates remain analytic in the lowest Landau level, and the enlarged CFT uses nonlocal electron modes.

- **Limiting mean charge.** Integration of the local mean excess density gives $1/m$ excess electrons per well-separated defect in the flat bulk limit, hence $-e/m$. At finite flux the total excess over the reference occupation $\nu_n I$ is $k(1-(m-1)\nu_n)$ for $k$ defects.
- **Identical-defect trial-line holonomy.** When the bound (12) tends to zero, the holonomy of the normalized line after Aharonov–Bohm (AB) subtraction tends to $e^{i\pi/m}$ for counterclockwise exchange and $e^{2\pi i/m}$ for a full braid. The residual connection integral in the section (1) tends to zero.

## Why the physical identification remains open

At $m=3$, the local number-density moment of (5) is $J_T=-1/3$. The conventional quasielectron in the Laughlin phase has $J_E=-2/3$, and the ordinary quasihole has $J_H=+1/3$ in the same convention ([Nardin and Mazza, Eqs. (14)–(15)](https://arxiv.org/pdf/2306.13972#page=4)).

The [mutual relation following Eq. (9) of Nardin, Ardonne and Mazza](https://arxiv.org/pdf/2211.07788#page=4) gives $`\kappa_{ab}\equiv J_a+J_b-J_{ab}`$ modulo one. Assuming screened local transport and fusion with the quasihole to the vacuum, the stacked moment vanishes modulo one. The trial value would give **zero turns** for the mutual braid. The expected value is **$-1/3$ turn**. Section 3 derives this discrepancy and explains how the identical-defect result can still agree. The construction establishes neither the mixed braid nor local vacuum fusion. **Identification with the physical Laughlin quasielectron remains open.**

## Further results

- **Conditional bounds for strictly antiholomorphic rays.** Section 6 rules out making (1) antiholomorphic by a scalar gauge. If the curvature averaged over large disks tends to the AB value and the mean central occupation tends to one, the lower limit of the next orbital’s mean occupation is at least $1-1/m$. Under local weak convergence of unwrapped curvature to the AB value and the profile hypotheses of (17), a nonconstant radial profile cannot obey (18) with exponent above $2/m$ in squared-distance units. Strictly antiholomorphic insertion in the unchanged Laughlin correlator remains open.
- **Separate finite disk benchmark.** Section 7 gives the matched Berry difference for the projected proposal at $m=3$ and seven electrons. It is approximately $0.96423629$ turns at radius $4\ell$. Exact arithmetic bounds it between $0.840$ and $0.972$ turns throughout $7\le x\le9$, where $x$ is radius squared in units of $2\ell^2$.

## Reproduction

Run the [standard-library verifier](verify_all.py) with Python 3.9 or later and compare with [the recorded output](verification_output.txt).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > verification_output.txt
```

The verifier checks finite examples and the moment arithmetic. The locality and fusion assumptions enter only in the conditional comparison.
