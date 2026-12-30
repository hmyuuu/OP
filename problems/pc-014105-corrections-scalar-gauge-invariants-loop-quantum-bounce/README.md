# PC-14105 · Scalar gauge data across a loop quantum bounce

**Status — Partial Result**  
[Physics Commons card PC-014105](https://openrsi.foundation/openrsi-physics/commons/p/PC-014105/) · [Public card source](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/commons/p/PC-014105/index.html)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

In a massless, single-field effective model, the explicit gauge correction cancels in the curvature $R$. Recovering the second datum from the scalar shear potential on a uniform-field slice requires a factor $1/\Omega$, where $\Omega=1-2\rho/\rho_c$. The regular physical variables continue through both zeros of $\Omega$ and the bounce. Specifying curvature and canonical momentum directly removes this extraction error.

[The proof](proof.md) compares outgoing curvature for the same incident Fourier data and separates the extraction error, background propagation and spatial gradient correction. For a pure shear input the leading extraction effect exceeds the background effect exactly when $\operatorname{arsinh}1<L<L_*$, with $\sinh(2L_*)=4L_*$ and $1.088<L_*<1.089$. Here $[-L,L]$ is the scalar clock interval.

For one complex input with unit incident curvature, the ratio of the two **changes in outgoing power** lies in $(1.21,1.23)$ at $L=0.95$ and $(0.026,0.031)$ at $L=3$. These bounds hold over $0<\epsilon\le10^{-6}$, where $\epsilon=(k/Y_i)^2$ and $Y_i$ is the incoming clock rate in conformal time. The background comparison keeps canonical inputs fixed and uses analytic continuation of a unit-gradient control. An alternate matching is reported in Section 6.

A separate test at the bounce gives an exact time reflection when the classical rule is used to reconstruct the mode from a snapshot. This is an error in the estimated state. The physical mode evolves continuously.

**Open gap.** The [effective equations](https://arxiv.org/pdf/1111.3535) and the identification of the input data are assumptions. Full LQG has not been used here to derive the observables, the continuation or the initial state. The result does not settle the hierarchy in dressed-metric or hybrid calculations or predict a primordial spectrum.

## Verification

Run from this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[The verifier](verify_all.py) is single-threaded, offline and standard-library only. It checks polynomial identities, rigorous integral enclosures, analytic remainder bounds and the finite-band inequalities. It rejects ten independent mutations. It checks the mathematical consequences of the specified model and leaves the physical postulates to expert review. [Recorded stdout](verification_output.txt) is the complete output of a successful run.
