# PC-11333 · String breaking on the two-cusp strip

**Status — Partial Result**

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011333/) · [Proof and assumptions](proof.md) · [Verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Result

A classical effective-string model on the spacelike two-cusp soft-loop contour gives a sharp comparison. With the rapidity gap defined in the proof, the intact string contributes $-\sigma b^2/(2\pi)$ to the kernel. Allowing holes with massive boundaries gives a **constant** contribution $-\sigma(R_s r+M h_s)$ at large separation. Here $\sigma$ is the tension, $r$ is the minimum width of flux retained at each source, $M$ is the boundary mass divided by tension, $R_s\cos(r/R_s)=M$ and $h_s=R_s\sin(r/R_s)$. Only differences of kernels are needed to test this prediction.

The proof controls all admissible spacelike time graphs and arbitrary finite collections of holes. Both orders of optimization agree on the small- and large-distance branches. The rapidity plateau can start while the static energy is still rising. For example, at $r=1/4$, $M=1$ in model units, both orders have reached the plateau by $b=1.784883$, while static breaking occurs at $b=2.5$. The theorem also quantifies the loss of rapidity dependence at insufficient projected staple length.

**Open gaps.** The matching of this saddle model to four-dimensional pure Yang–Mills theory and dynamical QCD is unproved. No new lattice data are claimed. The exact coefficient for one optimization order in the narrow transition interval is bounded but undetermined. See Sections 2 and 8 of the proof.

## Reproduction

Run from this directory with Python 3.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded verifier uses the standard library, exact rational polynomial algebra and outward-rounded 180-bit fixed-point intervals. It makes no network requests. It checks 22 polynomial identities, tip integrability, cutoff constants, threshold and coefficient enclosures, and rejects nine deliberately corrupted variants. The recorded run exits with code 0. The checks cover finite algebra and the worked example. The variational bounds and their scope are in the written proof.

## Public record

On 2026-12-30 the padded card linked above was open. A search of [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) across titles, bodies and comments found no matching issue for PC-11333, PC-011333 or PC-0011333. This search does not establish priority.
