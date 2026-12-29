# PC-14816 · Global continuity of two-way private capacity

**Status — Partial Result**

This note proves continuity at **every zero-key state and channel**. At normalized trace or diamond distance $x$ from such a point, the rate is at most $2x\log_2(ed)$ bits, where $d$ is the smaller dimension. The proof gives a tighter optimized formula and quadratic estimates for support-preserving changes. The qualitative zero-point conclusion overlaps [Physics Commons issue 12759](https://github.com/OpenRSI-Foundation/physics-commons/issues/12759).

For positive key, all but countably many interior points on each ray from white noise are continuous against arbitrary perturbations. The proof gives a positive-key PPT family and bounds the possible jumps.

**What remains open** is whether a vanishing rate of Bell pairs can ever raise the key rate when distillable entanglement is zero and key is positive. [Section 5](proof.md#5-exact-reduction-to-a-single-bell-pair-per-growing-block) proves that global continuity is equivalent to

$$
 \lim_{m\to\infty}\frac{K_D(\rho^{\otimes m}\otimes\Phi_2)}{m}
 =K_D(\rho)
$$

for every such fixed state. The excess is exactly the upper jump after adding one local qubit on each side.

## Reproduce

Run from this directory with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[proof.md](proof.md) contains the arguments, references, and verification scope. [verify_all.py](verify_all.py) checks finite matrix and scalar certificates using exact rationals and bounded logarithms. All seven negative controls must be rejected. [verification_output.txt](verification_output.txt) is the saved stdout. The verifier does not decide an asymptotic capacity or replace the analytical proof.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

