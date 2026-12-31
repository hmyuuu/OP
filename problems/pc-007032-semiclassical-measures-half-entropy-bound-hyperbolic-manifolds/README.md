# PC-7032 · Joint Hecke spectral laws and the half-entropy threshold

**Partial Result** · Mathematical physics · Spectral theory and quantum chaos

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

On a closed hyperbolic surface from a torsion-free projective norm-one group of a maximal order in an indefinite rational quaternion division algebra, take **arbitrary Laplace eigenfunctions** with frequencies tending to infinity. Along a subsequence giving a semiclassical measure $\mu$, pass to any simultaneous weak limit of the joint even Hecke spectral laws.

Let $s$ be the mass of the singular part of this **limiting** law relative to the product of the local tree spectral measures. Theorem 1 of [proof.md](proof.md) gives the exact decomposition and the bound

$$
 \mu=sL+(1-s)\mu_a,\qquad h_{\mathrm{KS}}(\mu)\ge \frac{1+s}{2}.
$$

Here $L$ is Liouville measure. The excess $s/2$ over $1/2$ is explicit and linear in $s$. At $s=1$ it forces $\mu=L$. At $s=0$ the bound gives nothing beyond $1/2$. This quantitative, $s$-dependent bound and the decomposition are the stated increment. Strictness $h_{\mathrm{KS}}(\mu)>1/2$ by itself is not claimed as new; see the next section. The distribution of squared coefficients within a Laplace eigenspace defines the Hecke law even for vectors with no individual Hecke eigenvalue. Each finite-frequency law is atomic. The theorem uses the mass that remains singular after taking the weak limit.

The result applies to a fixed prime, any finite set, or all split primes together. As contrapositive forms of the bound, equality would require absolute continuity on the full countable product. In particular the total variation distance between the limiting tail law and the reference tail law would have to tend to zero. If the public claims below are correct, equality never occurs, and these statements are vacuous. Section 7 gives a test using bounded functions of individual Hecke operators. It also shows that in the hypothetical case of equality, every fixed continuous Hecke filter retaining a positive fraction of the norm must preserve half entropy after normalization.

## Relation to public gap claims

Three public records claim strict gaps above the half-entropy bound. We read each record and the theorem statements in the two Zenodo source files. We did not check the proofs. None of the records shows peer review.

- **Cohen and Dyatlov** ([talk abstract](https://calendar.math.yale.edu/event/improved-entropy-bound-compact-hyperbolic-surfaces), Yale Mathematics Colloquium, 7 December 2026, speaker Alex Cohen, joint with Semyon Dyatlov). The abstract announces $h\ge1/2+c$ with a universal $c>0$ for semiclassical measures on compact hyperbolic surfaces. The page links no paper.
- **Peng and Wu, surfaces** ([Zenodo preprint 10.5281/zenodo.25700789](https://doi.org/10.5281/zenodo.25700789), version 1.2.0, 27 December 2026). It claims $h_{\mathrm{KS}}(\mu)\ge(\tfrac12+e_g)D_\mu\ge\tfrac12D_\mu+\varepsilon_g$ on all closed Anosov surfaces, for eigenfunctions and $o(h/\log(1/h))$ quasimodes. The constants depend on the metric and have no stated value. In curvature $-1$, $D_\mu=1$.
- **Peng and Wu, higher dimensions** ([Zenodo preprint 10.5281/zenodo.25679080](https://zenodo.org/records/25679080), version 2.0.0, 27 December 2026). It claims $h_{\mathrm{KS}}(\mu)\ge(d-1)/2+\epsilon_d$ with an explicit rational $\epsilon_d>0$ on closed real hyperbolic $d$-manifolds, $d\ge3$.

The first two claims cover every surface in Theorem 1. If either is correct, strictness holds there for all $s$, including $s=0$. Theorem 1 then adds the explicit Liouville component of mass $s$ and the explicit excess $s/2$. This excess beats the unspecified constants $c$ and $\varepsilon_g$ exactly when $s/2$ is larger than them. Under either claim, applying it to the remainder $\mu_a$ gives the conditional bound $h(\mu)\ge(1+s)/2+(1-s)c$, with $\varepsilon_g$ in place of $c$ for the second claim. Section 8 of [proof.md](proof.md) gives the comparison in detail.

## Why the joint law matters

Earlier [joint quasimode equidistribution](https://arxiv.org/abs/1112.5311) treats approximate eigenvectors of a single Hecke operator. The singular mass $s$ here can be positive even when all single-prime marginals match the reference and all finite projections are absolutely continuous. Section 8 exhibits such a law and realizes it with shrinking-window Laplace quasimodes.

The central argument in §§3–5 uses two spectral resolutions to compare a phase-space restriction with a joint spectral projection. A single positive-mass set with uniformly few orbit names at all large scales gives square-summable Hecke moments. This would force an absolutely continuous law for the restricted vector, contradicting the original singular law. For a finite set of primes the remaining rigidity input is [Theorem 1.1 in the Annals paper](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n1-p03.pdf). Section 6 proves the countable extension separately. Section 7 combines spectral filtering with the [known half-entropy estimate](https://arxiv.org/abs/math-ph/0610019).

## Limits of the claim

The card lists PC-7032 as open, last checked 2026-12-02. That date is before the talk date and the two Zenodo posting dates above. If correct, the three public claims together show that equality cannot occur on any closed hyperbolic manifold. They are not peer reviewed as far as the public records show, and we have not checked them. Our result does not depend on them and does not settle the question by itself. With our method alone, the case $s=0$ stays open. In that case every limiting law is absolutely continuous, and the proof gives no improvement over $1/2$. It neither constructs an equality example nor proves that the continuous laws in §8 occur for exact Laplace eigenfunctions. The new arguments, in particular the countable extension, require expert review. The finite-place result is independent of that extension.

## Reproduction

Run from the directory containing these files with Python 3.8 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only standard-library integers and rational numbers. It runs in one process and one thread without network access, external data, randomness or third-party packages. Its standard output is recorded in [verification_output.txt](verification_output.txt). A successful run exits with code zero. Each of the 11 negative controls must fail at its specified mathematical check. Unexpected exceptions or accepted mutations terminate the run with an error.

The checks cover tree walk moments and normalization, a tensor Parseval calculation, finite sphere restrictions, the explicit quaternion example, commutator and divisor estimates, summability, the shear matrix and time budget, wave conjugation, the paired-prime example and affine entropy algebra. These finite certificates complement the analytic proof. They do not certify the external theorems or their application.

## Public status check

On 2026-12-30 and again on 2026-12-31 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-007032/) displayed open status with expert review and a last-checked date of 2026-12-02. A search of [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons) issues and pull requests, including closed records, returned no matches for [PC-7032](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7032%22), [PC-007032](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007032%22), [PC-0007032](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0007032%22) or the title phrase “semiclassical measures attain”. These searches cannot establish priority. They did not find the three public claims above. The reviewer of issue #14221 pointed them out.
