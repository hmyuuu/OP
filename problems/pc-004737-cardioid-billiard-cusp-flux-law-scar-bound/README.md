# A flux law at the cardioid cusp and a bound on a triangular scar

**Partial Result** for [Physics Commons PC-4737 (PC-004737)](https://openrsi.foundation/openrsi-physics/commons/p/PC-004737/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

For any sequence of normalized real Dirichlet eigenfunctions on the cardioid, consider a high-energy subsequential limit. Write $B$ for the spatial mass on the boundary and $A$ for the interior phase space mass on the horizontal round trip from the tip to the rightmost point. The proposed theorem gives

$$
B=2A,\qquad B\le 2/3,\qquad A\le 1/3 .
$$

Consequently **at least one third of the mass remains in the interior**. For every positive tolerance a single smooth compactly supported interior observable between zero and one detects at least this much up to that tolerance for all sufficiently high eigenfunctions.

There is a stronger restriction on paths that begin and end at the cusp. Weight each outgoing direction by the limiting mass on its path divided by its length. Include motion along the boundary as a leftward start with weight $B/8$. The distribution of the **horizontal component** of these weighted velocities is symmetric about zero. This forces equal weights on finite chains of excursions related by reversal, reflection across the horizontal axis and sign change of the horizontal component.

One application is the triangle from the tip to the points at polar angles $\pm\pi/4$ and back. The mass $T$ on its two orientations satisfies

$$
T<\frac{3+2\sqrt{2}}{1258+3+2\sqrt{2}}<\frac1{216}.
$$

A scar on the triangle requires equal outgoing weight in another direction. The interval calculation proves that this companion ray travels more than 1,258 length units before any possible return. A large weight would exceed the available total mass.

## What is proved and what remains open

[The proof](proof.md) treats the cusp directly. It obtains a uniform linear small-ball estimate, then rules out a nonzero rescaled eigenfunction within a fixed number of wavelengths of the tip. The reason is that such a profile would require an angular amplitude continuous as a functional on $L^2$ of angle, while only countably many returning directions can supply flux. Cutting out one wavelength then permits testing all odd horizontal momentum moments. Equation (18) also recovers the amount of boundary loss from the limiting interior spatial measure.

These are necessary conditions on every sequence. **The full QUE question remains open.** There is no construction of exceptional eigenfunctions here. Regular unstable periodic orbits remain possible supports, and the estimates allow some mass on the singular paths. The triangle includes the cusp. Neither its positive limiting weight nor the eventual return of its companion ray is asserted.

## Reproduction

Run in this directory with Python 3.8 or later. Only the standard library is used. The calculation is single-threaded, deterministic and offline.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) checks polynomial and exact quadratic-field identities and encloses the initial leg plus 672 reflected flights using 8,192 fractional bits. Each step checks that no earlier wall intersection was missed. Ten corrupted controls must fail at their designated checks. [verification_output.txt](verification_output.txt) contains the exact stdout. To compare another run, use

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The program checks the finite certificate. The compactness, transport, PDE estimates and limiting arguments require mathematical review. There is no Lean claim. The analytic dependencies and their use are in Sections 2, 3, 6 and 10 of the proof.

## Prior work and status check

The [classical symbolic dynamics paper](https://arxiv.org/abs/chao-dyn/9511004) studies cusp orbits and convex scattering. The [limaçon paper](https://arxiv.org/abs/nlin/0104003) treats the variational problem with fixed cusp endpoints. [Edge diffraction work](https://arxiv.org/abs/chao-dyn/9509005) concerns spectral traces, and the [quantum ergodicity review](https://arxiv.org/abs/2606.12098) discusses the distinction between density-one convergence and uniqueness. The proposed advance here is the wavelength estimate and resulting symmetry of individual limiting fluxes, with the axial identity and the quantitative scar bound as consequences.

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004737/) listed the question as open. Searches of the public Physics Commons repository for [PC-4737](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4737%22), [PC-04737](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-04737%22) and [PC-004737](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-004737%22) found no competing mathematical submission. [Issue 1453](https://github.com/OpenRSI-Foundation/physics-commons/issues/1453) discusses a defect in an earlier formal statement. This work uses the analytic problem on the card. The scope of the public search limits any claim of priority.
