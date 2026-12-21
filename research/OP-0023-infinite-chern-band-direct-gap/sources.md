# Primary-source audit

Checked 21 December 2026. Page numbers below count from the first PDF page. The proposal uses only the two 2026 preprints in the first table. All links to papers go to arXiv. I read the PDF text directly and checked the version lines against the abstract records.

| Paper | Exact locations and scope |
|---|---|
| Tyler Guo, [*Semiclassical Band Splitting in the Infinite Chern Band Model*](https://arxiv.org/abs/2610.21462v2), v2, 28 October 2026 | [p. 2, Eqs. (1.2)–(1.4)](https://arxiv.org/pdf/2610.21462v2#page=2) fixes the normalization. [pp. 13–14, Eq. (3.2)](https://arxiv.org/pdf/2610.21462v2#page=14) gives the Fourier gauge. [p. 31, Appendix A.2](https://arxiv.org/pdf/2610.21462v2#page=31) extends the fiber to arbitrary real $B$. [p. 33, Conjecture 1](https://arxiv.org/pdf/2610.21462v2#page=33) asks for strict ordering of the lowest pair for every $`h>0`$, $`0\le B<\pi`$ and every momentum. |
| Tyler Guo and Maciej Zworski, [*A mathematical study of periodic band inversion*](https://arxiv.org/abs/2605.08481v2), v2, 14 July 2026 | [p. 2, Eq. (1.4)](https://arxiv.org/pdf/2605.08481v2#page=2) defines the minimum direct gap. [p. 5, Eqs. (1.9), (1.12)–(1.14) and Theorem 2](https://arxiv.org/pdf/2605.08481v2#page=5) gives the effective cosine fiber and weak-potential gap. [p. 6, Theorem 3](https://arxiv.org/pdf/2605.08481v2#page=6) and [pp. 13–14, §4.1](https://arxiv.org/pdf/2605.08481v2#page=13) give the symmetry degeneracy. |

## Identifying the exact question

The main theorem of [Guo, p. 3](https://arxiv.org/pdf/2610.21462v2#page=3) concerns odd multiples of $\pi$ in the small- $h$ regime. The open question in [the introduction, p. 4](https://arxiv.org/pdf/2610.21462v2#page=4) emphasizes that limit. The numbered conjecture in Appendix A.2 explicitly quantifies over **every** positive $h$. That is the statement used here.

The [numerical study on pp. 31–33](https://arxiv.org/pdf/2610.21462v2#page=32) uses $h=0.3$, Fourier cutoff 16 and a $49\times49$ momentum grid for Figure 3. The figure reports a sampled minimum of 11.524 for $B=\pi/2$ **after rescaling**. The scale from [Eq. (A.2), p. 31](https://arxiv.org/pdf/2610.21462v2#page=31) is $`a(h)=\sqrt h\,e^{-S/h}`$ with the printed approximation $S\simeq1.250624857493$. Dividing our raw gap by that approximate scale gives about 11.5236 at the corner, consistent with the legend. This decimal comparison is illustrative. The certified interval in the proposal uses no approximate constants or assumed minimizing momentum.

[Appendix A.3, pp. 33–35](https://arxiv.org/pdf/2610.21462v2#page=35) treats fixed $B=2\pi p/q$ in lowest terms. The final display bounds the spread of the first $q$ levels by an exponentially small quantity as $h$ decreases. For $`q>1`$ this controls the first gap from above. It cannot certify a positive lower bound.

## Conversion to the lattice statement

In Guo’s convention $`D_j=-i\partial_{x_j}`$ on the $2\pi$-periodic torus. In the normalized Fourier basis $`e_{m,n}(x)=(2\pi)^{-1}\exp(i m x_1+i n x_2)`$, the kinetic operator is diagonal. The cosine in $x_2$ shifts $n$ by $\pm1$ with amplitude $1/2$. The other cosine, $`\cos(x_1+B(D_2-k_2))`$, shifts $m$ by $\pm1$ with amplitudes $\exp(\pm i B(n-k_2))/2$. The unitary $`G e_{m,n}=e^{iBmk_2}e_{m,n}`$ makes those amplitudes $\exp(\pm i Bn)/2$ in $`GHG^*`$. This is the middle identity in Eq. (3.2). Its final simplification to $(-1)^n$ requires an odd multiple of $\pi$ and is used only at the excluded endpoint.

The hopping has norm at most 2 by the triangle inequality for four weighted shifts. The diagonal has compact resolvent since its resolvent entries tend to zero. Bounded self-adjoint perturbation preserves self-adjointness on that domain and compact resolvent by the resolvent identity. Integer changes of momentum are unitary reindexings in the original Fourier gauge. For fixed $B,h$ the spectrum varies continuously with $k$ by min–max, since the change in the quadratic diagonal form is bounded by a constant times $|\Delta k|$ times the form plus a constant times the norm squared locally. Thus positivity at all momenta gives a positive minimum for each fixed pair.

Guo–Zworski use the opposite sign of $B$ in the shifted cosine. Complex conjugation of **lattice coefficients** sends each hopping phase to its conjugate and preserves the real kinetic diagonal at the same $k$. The spectra therefore agree. Their positive effective amplitude is $\gamma=V_0e^{-B/4}=h^{-2}$. Multiplying their energies by $h^2$ turns the leading term in Eq. (1.14) into $\delta=\cos(B/4)-\sin(B/4)$ on $`[0,\pi)`$ and the remainder into $O(h^{-2})$ at fixed $B$. This uses their effective Hamiltonian. No approximation at finite photon coupling enters the proposal.

## Independent checks of the two limiting statements

**Large $h$.** Here is a direct check of the leading minimum without assuming its exact location at finite $h$. Compress to $`P=\{0,1\}^2`$ at $k\in[0,1]^2$. Call the compression $A$. Subtract its mean diagonal and multiply by two. The resulting diagonal is $\pm X\pm Y$ with $X=2h^2(k_1-1/2)$, $Y=2h^2(k_2-1/2)$. With $z=e^{iB}$ the verifier expands the characteristic polynomial exactly as

```math
L^4-2(X^2+Y^2+2)L^2+(X^2-Y^2)^2+2-z-z^{-1}.
```

Its roots occur in opposite pairs. The squared gap of the **original** compression is

```math
\frac{X^2+Y^2+2-\sqrt{(X^2-Y^2)^2+4\sin^2(B/2)}}{2}
\ \ge\ 1-\sin(B/2)=\delta^2.
```

This follows from $\sqrt{a^2+b^2}\le|a|+|b|$ with equality in the displayed gap bound at $X=Y=0$.

Outside $P$ the kinetic term is at least $h^2$, so the exterior compression is at least $h^2-2$. The hopping block from $P$ to its complement has squared norm $1/2$ because its four columns have disjoint support and two entries of modulus $1/2$ each. For $`h^2>6`$ take $t=1/(h^2-6)$. Bounding the cross term by $`t\|u_P\|^2+(2t)^{-1}\|u_{P^\perp}\|^2`$ gives

```math
H\ \ge\ (A-tI)\oplus(h^2/2+1)I.
```

Write $`\lambda_1,\lambda_2`$ for the two lowest eigenvalues of $A$. A nearest-site trial vector gives $\lambda_1\le h^2/2$. Hence $`E_1\le\lambda_1`$ and $`E_2\ge\min(\lambda_2-t,h^2/2+1)`$, giving a gap at least $\delta-t$ everywhere. At the corner $`E_2\le\lambda_2`$ and $`E_1\ge\lambda_1-t`$, giving a gap at most $\delta+t$. This brackets the minimum and independently recovers the stated order of the error. Only the determinant expansion is automated in this argument.

**At $B=\pi$.** At $k=(1/2,1/2)$ define the antilinear isometry $`T e_{m,n}=(-1)^m e_{1-m,1-n}`$. Reflection preserves the kinetic diagonal. The horizontal phase $(-1)^n$ changes sign under reflection and the factor $(-1)^m$ compensates. Vertical hopping is unchanged. Thus $TH=HT$ and $T^2=-I$. A simple eigenspace would make $Tu=c u$ for a normalized eigenvector, implying $T^2u=|c|^2u$, a contradiction. The code checks the hopping and sign identities on all parity classes.

## Related work examined during screening

- [Ozawa, Price and Carusotto, *Quantum Hall effect in momentum space*, v2, 4 May 2016](https://arxiv.org/abs/1602.07523). [PDF p. 6, Eqs. (29)–(30)](https://arxiv.org/pdf/1602.07523v2#page=6) supplies an alternative search vocabulary. Exchange the axes, multiply the basis by $(-1)^{m+n}$ and use $J=1/2$, $\kappa=2h^2$, $2\pi\alpha=B$ with the center exchanged accordingly. Their discussion of nondegeneracy assumes a band of Chern number of magnitude one. It does not establish the full statement here.
- [Jagannathan, *Missing link between the 2D Quantum Hall problem and 1D quasicrystals*, v3, 26 September 2025](https://arxiv.org/abs/2506.01122). I also screened [PDF p. 4, Eq. (7)](https://arxiv.org/pdf/2506.01122#page=4). The discussion compares a conjectured transition location to data. Guo’s explicit universal inequality provides a clearer exact criterion. Only Guo’s problem is proposed.
