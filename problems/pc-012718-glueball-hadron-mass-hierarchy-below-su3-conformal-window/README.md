# PC-12718 · How narrow must a light singlet be?

**Status — Partial Result**

[Physics Commons card PC-012718](https://openrsi.foundation/openrsi-physics/commons/p/PC-012718/) · Glueball and hadron mass hierarchy just below the SU(3) conformal window

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Theorem

Let $r=M/H$ with $M=\Re\sqrt{s_{\rm pole}}$ and $H=M_\rho$ or $M_N$. A visible light flavor-singlet scalar or tensor must either become very narrow or enhance a specific pion-scattering observable.

Under the dispersion, unitarity, pole-to-zero and analytic bounds in [proof.md](proof.md), suppose $r\to0$, $\Gamma/M$ is bounded and the zero's two-pion projection stays bounded away from zero. If a combination of four maximal-isospin forward amplitudes is $O(r^4)$, then **$\Gamma/M=O(r^4)$**. If the leading chiral logarithm persists uniformly as in Eq. (12), then **$\Gamma/M=o(r^4)$**. The proof also treats overlapping narrow poles and gives an independent test for concentrated absorption in the maximal-isospin channel.

The gauge theory has yet to supply the required uniform bounds and the visibility of its lowest poles. The result leaves monotonicity, the limiting mass ratios and the gluonic content of the states open.

## Eight-flavor checks

[Table XI of arXiv:2505.08658v1](https://arxiv.org/html/2505.08658v1#A1) gives finite-mass central ratios $M_\sigma/M_\rho\simeq0.50337$ and $M_\sigma/M_N\simeq0.34978$ by division. These levels do not determine a tensor mass or the chiral pole ratios. Section 7 derives a finite-mass residue test with an explicit allowance for lower cuts, including two scalars. The exclusion example in §6 uses hypothetical scattering inputs.

The canonical card was marked open on 2026-12-30. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-12718, PC-012718, PC-0012718 and the title returned no competing issue. This check does not establish priority.

## Verification

Run the following command in this directory.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded, offline and uses the Python standard library. It checks exact flavor identities for 4–16 flavors, seven rational kernels, a noncommuting matrix example with repeated zeros, the finite exclusion example and the lattice interval calculations. Rational series bounds enclose the logarithms and π. All ten negative controls must fail at their designated checks.

The run exited with code 0 and its stdout matched [verification_output.txt](verification_output.txt) byte for byte. The verifier checks the finite certificates. The analytic proof and the applicability of its physical assumptions require expert review.
