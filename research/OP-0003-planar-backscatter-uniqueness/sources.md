# Sources and scope

All five versioned arXiv PDFs below were opened directly on 19 December 2026. Titles, authors, version stamps and cited locations were checked against the PDFs. The page numbers are the papers’ own.

## The question

Yukun Guo and Xiaodong Liu, [A quantitative direct sampling method for inhomogeneities from multi-frequency backscattering measurements](https://arxiv.org/pdf/2604.25583v1), [arXiv:2604.25583v1](https://arxiv.org/abs/2604.25583), 28 April 2026, 21 pages.

The authors define $M_f$ and $M_s$ separately on [p. 2](https://arxiv.org/pdf/2604.25583v1#page=2). Immediately afterward they state that “the uniqueness of these inverse backscattering problems remains a long-standing open issue.” The opening of §2 on [p. 3](https://arxiv.org/pdf/2604.25583v1#page=3) again identifies the gap. This proposal selects just $M_f$ in dimension two.

| Location | Check and use |
| --- | --- |
| p. 1, (1.1)–(1.2) | The coefficient is $k^2(1+q)$ with compact support for $q$, real part greater than $-1$ and nonnegative imaginary part for $q$. In two dimensions the outgoing radial factor is $e^{ikr}/\sqrt r$. Multiplying by its inverse gives the limit in the statement. |
| p. 2, (1.3)–(1.4) and $M_f$ | Incidence is $e^{ikx\cdot\theta}$ and observation is at $-\theta$. Preserve both labels as in the equality in Theorem 2.1. Point sources and the other data set $M_s$ are excluded. |
| p. 3, (2.1)–(2.3) | Moving $k^2qu$ to the right of the free Helmholtz equation produces a minus sign. The outgoing Green function has source $-\delta$, giving a plus sign in the volume potential. Its two-dimensional far-field coefficient is $e^{i\pi/4}/\sqrt{8\pi k}$. |
| pp. 3–4, Theorem 2.1, (2.5)–(2.9) | Only the difference needs to be affine on the disk. In (2.6) the phase factor is $e^{ik\theta\cdot y}$. Equality for every angle and positive frequency is assumed here, so (2.7) requires no continuation. Equations (2.8) and (2.9) are the mass and first-moment tests rederived in the [supporting note](README.md). |

The proposal makes bounded measurability explicit for the volume equation, takes the PDE in the weak sense and identifies coefficients equal almost everywhere. Boundedness and compact support ensure that squared distance zero is exactly this equivalence. The opening of the paper does not give a specific function space for $q$. In the affine example, take zero exterior values and allow the support to touch the disk boundary. Strict containment in the open disk would force an affine difference to vanish in a collar and hence everywhere.

**Proof details checked independently.** An unspecified subset of the circle need not be a uniqueness set for analytic functions. The full-direction statement avoids this issue in the step to (2.7). The quadratic term of $e^{ik\theta\cdot x}$ has coefficient $-1/2$ multiplying $k^2(\theta\cdot x)^2$ in place of the printed $-1$ above (2.4). In two dimensions the kernel also contains a logarithm. The bound $O(k^2(1+|\log k|))=o(k)$ suffices for (2.8)–(2.9). The integral after inserting the affine formula on p. 4 is over the disk, as in (2.9), since the affine expression only holds there.

**Version boundary.** The [publisher record](https://iopscience.iop.org/article/10.1088/1361-6420/ae963b) lists *Inverse Problems* **42**, 085008, published 14 August 2026. Its public abstract still describes an open problem and mentions a uniqueness result without giving its hypotheses. The full revised article required a subscription. All numbered claims here refer to the open v1 PDF. No assertion about the exact statement in the journal revision is used.

## Optics and nearby results

- Fioralba Cakoni and Michael S. Vogelius, [Transmission Eigenvalues and Non-scattering](https://arxiv.org/pdf/2602.06250v1#page=2), arXiv:2602.06250v1, 5 February 2026, 25 pages. Page 2 describes the dielectric coefficients. Put $A_D=I$ and $n_D=1+q$ in (2), (4)–(7). Continuity of the field and normal derivative then gives the scalar whole-space model for the real positive coefficient case. This supplies optical context for the acoustically phrased source. The question includes complex contrasts as in Guo and Liu.
- Khaoula El Maddah, Matti Lassas, Tony Liimatainen, Valter Pohjola and Teemu Tyni, [Reconstruction for an inverse scattering problem with a Kerr type nonlinearity](https://arxiv.org/pdf/2606.13337v1), arXiv:2606.13337v1, 11 June 2026, 23 pages. The abstract and p. 4 distinguish the open linear problem. Equation (1) has $q(x)|u|^2$ in the index term. Theorem 1 and Corollary 3(2) on p. 3 use returns for all sufficiently small positive incident amplitudes. Such amplitude variation in the present linear field equation just rescales the field.
- Xiaodong Liu, [The Interior Inverse Scattering Problem from Backscattering Data: Spectral Comparison and Uniqueness Results](https://arxiv.org/pdf/2610.08011v1), arXiv:2610.08011v1, 6 October 2026, 29 pages. The abstract and (1.1)–(1.3) on p. 2 specify an interior point source and a Dirichlet cavity. The unknown is the domain.
- Guanghui Hu, Yubiao Zhang, Tianyi Zheng and Jun Zou, [A Paley-Wiener-Type Theorem with Applications to Inverse Medium Scattering for the Schrödinger Equation](https://arxiv.org/pdf/2610.39142v1#page=2), arXiv:2610.39142v1, 29 October 2026, 27 pages. Equation (1.1) uses a fixed additive potential in dimension three. Assumption (H) on p. 3 and Theorem 1.2(ii) on p. 4 address convex support under a boundary sign condition. Substituting $k^2 q$ for their fixed potential changes the unknown with frequency.

## Kernel check

The [NIST Digital Library of Mathematical Functions, (10.2.2)](https://dlmf.nist.gov/10.2.E2), [(10.4.3)](https://dlmf.nist.gov/10.4.E3) and [(10.8.2)](https://dlmf.nist.gov/10.8.E2) give $J_0(t)=1+O(t^2)$, $`H_0^{(1)}=J_0+iY_0`$ and the logarithmic series for $Y_0$. Hence, as $kr$ decreases to zero,

```math
\frac{i}{4}H_0^{(1)}(kr)=
\frac{i}{4}-\frac{\log(k/2)+\gamma}{2\pi}
-\frac{\log r}{2\pi}
+O\!\left((kr)^2(1+|\log(kr)|)\right)
```

where $\gamma$ is Euler’s constant. This gives both bounds used in [README.md](README.md). For large arguments, [(10.17.2) and (10.17.5)](https://dlmf.nist.gov/10.17#E5) give phase $kr-\pi/4$ at order zero. Multiplication by $i/4$ produces precisely the coefficient in Guo and Liu (2.2) at dimension two.

The all-orders angular-moment argument, the harmonic-polynomial consequence and the radial example are supporting deductions in this package. They are not attributed to a theorem in these references.

## PDF fingerprints

SHA-256 of the versioned downloads, in citation order.

```text
61d6e0292850291a227c65ea4c57c920769a901dec5896784dadc8f91e08a7c4  2604.25583v1
1b8b668fdc1acc3af4f2a72f0cc8c393535b2d606a3e139631289aeee003a7c1  2602.06250v1
96766b05335ac9a7058f0790a3a5e18d4e24e1d6777ec1f6cadc1106037e1eaa  2606.13337v1
14aaccc2f61b3092cd5cbd547e140382e51ca2553cb08573838a2ec1b1094d72  2610.08011v1
c357b39bab35c0bca27e17eee46777be21f290f6f0625352705fcb1aa2a3ff88  2610.39142v1
```
