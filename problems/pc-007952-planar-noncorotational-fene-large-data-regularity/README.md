# PC-7952 · Global regularity for a large-data class of planar FENE flows

**Partial Result** for [Physics Commons PC-007952](https://openrsi.foundation/openrsi-physics/commons/p/PC-007952/). The unrestricted problem remains open.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the full noncorotational equations on the plane, set $h_0=\psi_0/M-1$, $H=L^2(B,M\,dq)$, $\omega_0=\operatorname{curl}u_0$, and $D=\nabla_x$. For each fixed $k>2$ and $K\ge1$, the proof gives a threshold $\epsilon(k,K)>0$. Smooth compatible data satisfying

$$
 \|h_0\|_{L^\infty_x H}\le K,\qquad
 \|\omega_0\|_{L^3_x}+\|D^4u_0\|_{L^2_x}
 +\|D^3h_0\|_{L^2_x H}+\|D^4h_0\|_{L^2_x H}\le\epsilon(k,K)
$$

generate global solutions in all spatial Sobolev orders, smooth in the configuration interior. The proof includes the vanishing of the total normal flux. The threshold is qualitative. It may depend strongly on $K$.

In particular, take any fixed smooth admissible profiles $V,H_*$ with compact spatial support and $\operatorname{div}V=0$. For $0<\beta<1/3$, take

$$
 u_0(x)=R^\beta V(x/R),\qquad \psi_0(x,q)=M(q)(1+H_*(x/R,q)).
$$

For all sufficiently large $R$ the result applies. With nonzero profiles, the velocity amplitude, kinetic energy, enstrophy and weighted polymer perturbation norm all diverge as $R$ grows. The proof also constructs profiles with arbitrarily large initial peak shear stress and nonzero curl of the stress divergence. No symmetry of the spatial flow, spatial diffusion of the polymers or alteration of the stretching law is used.

## Main argument

The second moment $G=\int qq^T(\psi-M)\,dq$ leads to the scalar
$\zeta=\omega+\frac12\operatorname{curl}\operatorname{div}G$.
Its equation has viscosity $1+1/[4(k+2)]$. A cubic estimate for $\zeta$ controls the spacetime sixth power needed in the fourth derivative fluid energy. Splitting the configuration perturbation into a decaying initial part and a part driven by the velocity gradient allows two different integrability estimates for the error flux. The resulting inequality closes for small values of the displayed derivative sum. It does not rule out breakdown for arbitrary initial gradients.

## Files and reproduction

- [proof.md](proof.md) contains the theorem, examples, estimates, local continuation argument, boundary analysis and references.
- [verify_all.py](verify_all.py) runs offline using Python's standard library in a single process and thread. It uses sparse symbolic differential polynomials and exact rational arithmetic.
- [verification_output.txt](verification_output.txt) contains the unedited standard output of the following command.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The checks cover the second-moment generator, stress pairing on monomials, the corrected vorticity equation as an identity of formal derivatives, the three types of flux terms, and the interpolation, absorption and dilation exponents. Eleven mutations must each fail at the predicted check. The script does not certify the analytic inequalities, existence theory or originality. Those require expert review.

## Relation to prior work and public status

The [local and near-equilibrium theory](https://math.nyu.edu/~masmoudi/micro-well-posed.pdf) supplies the weighted gap and local framework. Its planar arbitrary-size theorem treats a corotational drift. The [large-data weak theory](https://arxiv.org/pdf/1004.4015) separates the smooth question in §7. The [2024 large-solutions result](https://arxiv.org/pdf/2408.00993) imposes low-order smallness in Theorem 2.2, condition (2.1). The proposed advance here is a criterion independent of initial energy and enstrophy for the full planar system, with the large-profile consequence above. No claim of priority beyond the sources checked is made.

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007952/) showed open status. Searches of the public issue tracker under [PC-7952](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7952%22), [PC-07952](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-07952%22) and [PC-007952](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007952%22) returned no matches. A separate FENE keyword search yielded no competing solution for this problem. These checks cannot exclude unindexed or unpublished work.
