# PC-11321 · The first backreaction coefficient of the smeared KS uplift

**Status — Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011321/) · [Derivation](proof.md) · [Verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Theorem

For the two-derivative smeared Klebanov–Strassler throat, put $\nu=|N_{\overline{3}}|/(g_sM^2)$. With fixed ultraviolet normalization the small-charge response is

$$
\frac{E}{E_{\rm probe}}=1-\beta\nu+o(\nu),\qquad
18.661727<\beta<18.661729.
$$

The proof constructs the unique linearized response in the stated class and evaluates the energy through the singular tip. It applies to any nonlinear solution branch satisfying the matching bounds in §2. The calculation treats the ultraviolet boundary term explicitly and uses no fit to the [published numerical energy curve](https://arxiv.org/pdf/2612.25294).

For all 30 [leading EFT candidates](https://arxiv.org/pdf/2406.13751), a stable continuation with this initial slope needs positive higher-order contributions exceeding 0.1247 times the original brane uplift after scalar relaxation. For 29 rows the required fraction exceeds 0.60. Section 7 gives the exact inequality and allows an additional initial slope from other effects.

**The compact survival question remains open.** The expansion has no controlled remainder at one brane in these examples. The nonlinear branch, localized brane metastability, compact gluing, loop and higher-derivative corrections, and full scalar Hessian remain unverified.

## Verification

Run in this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded, offline run uses outward-rounded dyadic intervals, order-12 Taylor integration over 880 panels and analytic endpoint bounds. It checks the coefficient, two local equation tests and all 30 input rows, and requires 11 negative controls to fail. The recorded run exited 0. The scalar data are embedded as decimals with sources and extraction details in §7. The verifier checks arithmetic within the stated model. It does not solve the nonlinear field equations or independently validate the input vacua.

The [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no matching issues in searches for PC-11321, PC-011321 or PC-0011321 on 2026-12-30.

