# PC-7749 · What two Euclidean time separations can determine about the charm amplitude

**Partial Result** for [Physics Commons PC-007749](https://openrsi.foundation/openrsi-physics/commons/p/PC-007749/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

The outgoing $K\pi$ state and the intermediate charm cut place different demands on the Euclidean data. In the $B$ rest frame the intermediate resolvent is centered at $M_B$ throughout a dilepton bin. Varying $q^2$ changes the external kinematics and transition weights. **A bin average alone cannot guarantee recovery of the interference sign.**

[The paper](proof.md) gives an outgoing-pion reduction with an external kaon, an exact semidefinite description of the regulated rational response from finite data, and a sharp worst-case analysis. It keeps the two-hadron out state, both orderings, and the distinction between local matching and propagation. The inference theorems apply to a stated class of positive transfer operators and bounded insertions. The examples are synthetic. **No lattice ensemble was analyzed and no physical $B\to K\pi\ell^+\ell^-$ amplitude is claimed.**

## Quantitative results

Write $C_{mn}=\langle U|X^m JY^n|V\rangle$ for the normalized two-time array. $X$ propagates the final sector and $Y$ the sector after the charm-producing weak vertex. The target replaces the powers by two complex causal filters of norm at most one. The outgoing energy width is $\eta$, the intermediate width is $\epsilon$, and $a$ is the Euclidean time step.

| Result | Where to check |
|---|---|
| A finite Gram matrix test gives the exact joint range for rational filters. With nonzero sample data a sharp interference interval crosses zero, from $-130/8019$ to $970/2673$ in the example's units. | Sections 3–4 |
| For any sampling array closed under decreasing either separation, the exact minimax error reduces to a scalar constrained optimization over layers of the two Krylov spaces and the endpoint measures. | Section 5 |
| If neither pole is resolved, the normalized worst-case error tends to $3\sqrt3/8$. A constructive pair agrees on all $26\times26$ mixed entries and every marginal moment. Its two normalized interference values have opposite signs and magnitudes above $0.5880070780$ across the example bins. | Section 6 |
| When the conformal pole radii coincide at $r$, using all $m+n\le N$ gives rational-filter error of order $[1+(N+1)(1-r)]r^{N+1}$. Four bins around the charmonia illustrate bounds on the depth needed for a norm-based guarantee. | Sections 7–8 |
| Even given every separation, as both widths and the absolute noise budget $\sigma$ shrink, uniform consistency requires and suffices that $a\min(\eta,\epsilon)\log(1/\sigma)\to\infty$ at fixed interior centers. | Section 9 |

The normalization removes the factor $i/\epsilon$ and endpoint and insertion norm bounds from the positive-time term. The numbers above are in the resulting model units. The noise theorem concerns absolute errors on the original moments. It does not predict the covariance or achievable precision of an ensemble.

## Reproduce

The four files are this guide, [proof.md](proof.md), [verify_all.py](verify_all.py) and [verification_output.txt](verification_output.txt). Run from their directory with Python 3.9 or later. The verifier uses the standard library, exact fractions and outward-rounded rational intervals. It runs in one process and requires no network or data files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To check the archived stdout directly on a system with `cmp`, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The expected final line is `PASS | 12/12 mutations rejected | synthetic and analytic checks only`. A mutation counts as rejected only if it fails at its designated check. The executable checks the finite certificates and arithmetic. The proofs of the general results and the scattering-theory hypotheses require review.

## Scope and provenance

The live [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007749/) showed open status on 30 December 2026. Searches of the public Physics Commons repository for [PC-7749](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7749%22), [PC-07749](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-07749%22) and [PC-007749](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007749%22) found no matching issues at the time of checking. The [related single-kaon issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/4342) and earlier work on spectral inference are discussed in Section 10. The closest physical starting points are the [single-kaon reconstruction](https://arxiv.org/abs/2508.03655) and [resonant-channel scattering study](https://arxiv.org/abs/2603.17900). Priority remains subject to independent review.

The new claims concern the joint two-time inference problem, its sharp resolution and noise limits, and their implications for a binned interference calculation. A QCD prediction still requires the mixed correlators, a controlled external-state limit, continuum and volume analyses, matched short-distance terms and a justified removal of energy smearing. QCD-specific restrictions may reduce the ambiguity proved here.
