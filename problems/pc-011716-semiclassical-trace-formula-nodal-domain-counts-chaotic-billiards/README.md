# PC-11716 · Nonperiodic frequencies in total nodal counts

**Partial Result** for [Physics Commons PC-011716](https://openrsi.foundation/openrsi-physics/commons/p/PC-011716/), *Semiclassical trace formula for total nodal-domain counts in chaotic planar billiards*.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

A fixed real eigenbasis can leave a measurable signal at times where the billiard has no periodic ray. The construction uses a mixing planar Dirichlet billiard obtained by folding a finite-horizon dispersing billiard. Its shortest regular periodic length is bounded below by $3/10$ in the units of the proof.

Let $C(K)$ sum the numbers of **all** nodal domains for $k_j\le K$, including domains touching a wall. Take any nonzero Schwartz probe $p$ whose Fourier transform is smooth and supported inside $(0,3/10)$. For one and the same fixed real orthonormal eigenbasis, every such probe satisfies
$$
 \lim_{X\to\infty}X^{-2}\int_X^{2X}|(p*C)(K)|\,dK=+\infty .
$$
Subtracting a smooth Weyl symbol leaves this conclusion intact. In particular the average absolute signal on this window grows faster than $X$. A trace smooth away from zero and the periodic lengths would give rapid decay there.

**Why the basis matters.** Reflection symmetry forces a nodal line along an interior axis. At many crossings, a small rotation within a repeated eigenspace joins two same-sign domains. The partner mode loses the same number of domains by rotation symmetry. Thus the total weight of the eigenvalue changes even after summing the whole eigenspace. The changes can be chosen at a density-zero set of modes, with arbitrarily small angles, to produce a trace singular at every time. All choices are made once. The basis stays fixed as the cutoff and probe vary.

## What to review

| Location in [proof.md](proof.md) | Claim or input |
| --- | --- |
| §§1–2 | Theorem 1, the geometry, finite horizon and the periodic-length gap |
| §§3–5 | Lemma 2, the main analytic step. Symmetry-preserving shape variations and the logarithmic term of the reduced Dirichlet-to-Neumann kernel rule out persistent coincident zeros. |
| §§6–7 | Boundary quantum ergodicity and the sign-correlation test supply crossings. A planar connectivity argument and a uniform area bound convert crossings into a loss of total domains. |
| §§8–9 | Sparse pair rotations give the same obstruction for the difference between two bases. A test-function argument transfers it to staircases and varying smoothing widths. |
| §10 | Theorem 3. Even after ordinary averaging with nonzero mass and width at most $X^{1-\epsilon}$, the best quartic fit has mean absolute error growing faster than $X^2$ on a fixed relative window. |
| §11 | Theorem 4. Independent fair choices between the two specified options at each marked pair give an everywhere singular trace almost surely. |
| §12 | Prior work, external mathematical inputs and verification limits |

The main external inputs are the [finite-horizon mixing theorem](https://arxiv.org/abs/1506.02836) and [boundary quantum ergodicity on ergodic tables with corners](https://arxiv.org/abs/math/0301349). The sign argument adapts an [existing correlation criterion](https://arxiv.org/abs/1505.02548). The proof supplies the symmetry-constrained shape and merger arguments. Its existence proof uses a residual set of shapes and gives no specific computed spectrum.

## Exact open boundary

This rules out a universal formula supported at zero and periodic lengths, including one permitting an $O(K)$ remainder after a fixed probe in a length gap. The stronger quartic-fit obstruction concerns low frequencies. At a fixed nonzero time, a leading formula allowing $o(K^2)$ error could still hold. The question also remains open for chaotic simple spectra, prescribed symmetry bases and ensemble means. The card leaves the admissible accuracy and smoothing scales unspecified, so the classification is **Partial Result**. The proof is proposed for expert review.

The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011716/) was open at the check on 2026-12-30 in Taipei. Searches of the public [Physics Commons tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for [PC-11716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-11716%22), [PC-011716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-011716%22) and [PC-0011716](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0011716%22) returned no matching issues. This is a limited prior-work check. No submission was made.

## Reproduce the finite checks

Run from this directory with Python 3 and the standard library.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
~~~

Compare stdout byte for byte with [verification_output.txt](verification_output.txt).

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[verify_all.py](verify_all.py) uses only integers and exact fractions. It runs in one thread without network access, external data or randomness. Eleven positive groups cover the geometry, symmetry algebra, boundary singularities, negative correlation, merger graphs, phase choices, sparse marking, inverse moments, polynomial cancellation and random-sign moment identities. Thirteen deliberate mutations must fail at their designated invariants. The graph check includes all 539 admissible canonical words through length nine and 103,067 lifted edge orientations.

These checks verify finite consequences of the proof. The PDE arguments, genericity, ergodic limits and asymptotic estimates require mathematical review.

