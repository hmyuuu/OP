# PC-13753 · Current in an ordered Bose layer next to a quantum acoustic wall

**Status — Partial Result**

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013753/) · [Proof](proof.md) · [Verifier](verify_all.py) · [Recorded output](verification_output.txt)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

A global phase twist can drive a current in the bulk while leaving an adsorbed layer nearly motionless. Theorem 1 gives a sufficient test for current in a specified layer using correlations of the untwisted, fully coupled ground state. The test also works for a signed probe at the ordering wavevector, where a uniform bulk current contributes zero.

Theorem 2 proves coexistence in a continuum Bose slab with a quantized acoustic wall. Two pairs of opposite momenta have enhanced coupling. The interaction leaves the stripe origin free. For a winning wavevector along a subsequence, an arbitrarily weak phase selector gives a density harmonic of at least $1/128$ and an **along-stripe** layer current response and matching current harmonic each of at least $1/256$ in the proof's units. The bounds are independent of slab depth. Section 5 shows how removing the selector too early can change the inferred response across stripes. Section 6 extends coexistence to a fixed Lennard-Jones pair potential under extreme wall parameters.

**The helium-4 question remains open.** The special enhancement gives a long-range interaction with only two candidate wavevectors up to sign. There is no demonstration of this regime for a physical wall, of liquid bulk structure at the chosen parameters, or of positive stiffness across the stripes. No helium simulation is claimed.

## Verification

Run in this directory with Python 3.9 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded verifier uses only the standard library and runs offline. It checks oscillator operator identities by symbolic normal ordering, projection and localization algebra, rational enclosures and the numerical bounds in both models. It rejects 17 mutations at their designated checks. The reference run exited 0 and a fresh run reproduced the recorded stdout byte for byte. The continuum arguments and physical interpretation require expert review.

## Public record check

On 2026-12-30 the live six-digit card matched the supplied statement and was marked open. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-13753`, `PC-013753`, `PC-0013753` and the title phrase “interfacial supersolidity” returned no competing issue. This records a search, without claiming priority.
