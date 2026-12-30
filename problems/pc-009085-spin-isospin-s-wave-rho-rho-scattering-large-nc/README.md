# PC-9085 · Spin and isospin in large-N rho–rho scattering

**Status — Partial Result**

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Results

Let $A_{SI}$ be the coefficient of $1/N$ in the S-wave length with the sign convention of the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009085/). Spin comes first.

**All five channels.** At a regular threshold, five entries of a difference of forward spin matrices determine all five $32\pi m_\rho A_{SI}$. Transverse polarizations give rank three. Two mixed longitudinal and transverse entries bring the rank to five. Under the planar spectral assumptions in [the proof](proof.md), §§3–4, this gives convergent matrix bounds from physical forward $\rho^+\rho^+$ samples alone, given the subtraction order, subthreshold pole positions and a gap above threshold. Exact light-pole locations suffice without their residues. Equations (2), (5) and (8)–(12) give the reconstruction and its errors.

**Heavy doublet.** For equal heavy quarks of mass $M$ with $\kappa=C_F\alpha_s$ in the planar limit and Bohr radius $R=2/(M\kappa)$, the weak-coupling assumptions of §6 give

$$
A_{02}/R=13/6+o(1),\qquad A_{22}/R=-13/3+o(1),\qquad
(A_{02}+A_{22}/2)/R=-\kappa^2+o(\kappa^2).
$$

The combination cancels the common spin-independent exchange. The other isospins can have additional annihilation contributions.

**Open gap.** The five general fixed-mass QCD values remain undetermined. The calculation takes the leading large-$N$ amplitude before the threshold limit. It supplies neither the needed nonperturbative data nor a proof of the spectral and heavy-quark assumptions. The finite example is synthetic and the continuation can amplify measurement errors severely.

## Verification

Run in this directory with Python 3.9 or newer.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

[verify_all.py](verify_all.py) uses single-threaded standard-library rational arithmetic and no network. It checks the tensor inversion, two quadratic identities, spectral bounds, exchange integrals and spin factors. On the synthetic amplitude it encloses all five answers with 15 samples and recovers them exactly with 13 using an adaptive polynomial. All ten negative controls must fail as designed. [verification_output.txt](verification_output.txt) contains the exact stdout.

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009085/) was open. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9085%22+OR+%22PC-009085%22) found no matching issues under either ID. This is a dated search result, with no claim of priority.
