# PC-11308 · Free-volume entropy of high-dimensional hard-sphere crystals

**Status — Partial Result**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011308/) · [Proof](proof.md) · [Verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Result

Under the equilibrium and fixed-dimensional close-packing hypotheses in the proof, **bounded free-volume constants require exponentially many contacts**. For periodic close packings, let $Z_d$ be the mean number of touching neighbors. If $\limsup a_d \le a < \infty$, then

$$
\liminf Z_d^{1/d} \ge \left(1-\frac{1}{4a^2}\right)^{-1}.
$$

Even a fixed positive fraction of sites with only polynomially many contacts would force unbounded $a_d$. If $Z_d=O(d)$, then $a_d=\Omega(\sqrt d)$. The proof also treats nonperiodic approximations using near contacts.

A separate bound gives $a_d>1.015$ for every $d\ge 10^9$, without assuming uniformity down to melting. It retains the curved pair exclusion boundary and counts simultaneous motions in the canonical integral. For example, if melting reaches $x_m\le(4/5)^d$, uniformity requires $\liminf a_d\ge1.355$ along those dimensions. The proof gives nine positive gap thresholds and a necessary bound on neighbors beyond contact.

The actual contact growth and melting densities remain undetermined. A matching upper bound on equilibrium entropy is missing, so neither the boundedness question nor the uniform approximation is settled.

## Verification

Run from this directory with Python 3.8 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded verifier uses only the standard library, requires no network or data files, and checks rational identities, logarithm enclosures, spherical-code and probability constants, and all ten rows over the full continuous optimization interval. Eleven deliberately incorrect mutations must be rejected. The recorded run exited with code 0 and a repeated run matched its stdout byte for byte. The analytical proof and thermodynamic limits require expert review.

## Public status check

On 2026-12-30 the canonical card PC-011308 showed open status. Searches of the [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [OpenRSI Physics issues](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) under PC-11308, PC-011308 and PC-0011308 found no competing submission. [One numeric match](https://github.com/OpenRSI-Foundation/physics-commons/issues/12363) referred to a different problem about evaporation. The search cannot establish priority.
