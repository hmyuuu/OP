# PC-003719 · Axiomatic construction of pure Yang–Mills theory in three dimensions

**Partial Result** · Conditional Gaussian approximation on growing cubes and joint spectral asymptotics for pure Wilson SU(2)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003719/) · [Proof](proof.md) · [Exact verifier](verify_all.py) · [Captured stdout](verification_output.txt)

## What the result establishes

In the three-dimensional Wilson measure with action $\beta\sum_p(1-\tfrac12\operatorname{Tr}U_p)$, a cube of side $r$ lattice vertices contains order $r^3$ gauge-fixed link variables. The first estimate controls the **joint law of all of them**, together with the actual exterior beyond a specified buffer. The second identifies where the spectral weight of a local plaquette goes when energy and momentum are both rescaled.

| Result | Quantifiers and conclusion |
| --- | --- |
| Theorem 1, equations (1)–(2) | On even periodic boxes with sides at least $8L$, the conditional relative entropy of the scaled axial tree logarithms against the infinite-lattice Maxwell reference is at most $C r^3\log\beta/L$, averaged over links at distance at least $3L$. Here $\log\beta\le L,\ 8r\le L,\ L^3r\le\sqrt\beta$. |
| Growing cubes | With $L=\lfloor\beta^{1/6}r^{-1/3}\rfloor$, the entropy vanishes for $r=O(\beta^u),\ 0\le u<1/20$. It also bounds the mutual information with the remote exterior. The error for several mutually remote cubes adds in entropy. The proof gives $C_d r^d\log\beta/L$ for each fixed $d\ge2$. |
| Theorem 2 and §7 | Sparse products of unflowed plaquette energies have an absolute Gaussian comparison error $O_n(\beta^{-1/12}\sqrt{\log\beta})$, independent of the pattern diameter up to $\lfloor\beta^{1/6}\rfloor/4$. This yields off-diagonal Wick correlations at separated ultraviolet points. Bounded invariants of smeared, parallel-transported curvature have a reflection-positive Gaussian limit with a nonzero reflected norm. |
| Theorem 3, equations (5), (6), (24) | In the infinite-time ground state, for even spatial sides at least $8\lceil\beta^{1/6}\rceil$, take $h=\beta^u,\ 0<u<1/72$. The joint spectral measure of the centered spatial plaquette energy, pushed forward by $(E,k)\mapsto(hE,hk)$ and multiplied by $h^6$, tends after any positive exponential energy damping to an explicit two-particle measure. Section 8.4 also takes spatial thermodynamic limits at each coupling. The energy marginal before damping has density $s^5/(320\pi^2)$. |

**The open boundary is physical scale.** When $\beta=4/(a_{\rm lat}g_3^2)$ at fixed nonzero $g_3^2$, both $r a_{\rm lat}$ and $h a_{\rm lat}$ in these limits vanish. The spectral windows go to high physical energies. The estimates allow arbitrarily large volume but do not reach fixed physical separations. There is no construction here of the interacting continuum law on all of $\mathbb R^3$, of its full Osterwalder–Schrader correlations, or of its relativistic Hilbert space. The Gaussian limit is a short-distance statement. No physical mass gap is inferred.

## Why the argument gives these scales

1. An axial spanning tree of large boxes is built from the axial trees of small cells. The expensive path fillings of area $O(Lr)$ affect only an $O(1/r)$ proportion of faces. The mean absolute action error per site is bounded by $C(L^2r/\sqrt\beta+L^4r^3/\beta)$.
2. A Gaussian boundary penalty bounds the partition function from below using the same determinants that enter the entropy. The entropy per site is $O(\log\beta/L)$, with no upper cutoff on the volume.
3. Disjoint local curl restrictions have a uniformly bounded inverse covariance on their ranges by a reflected extension argument. A Gaussian entropy inequality and a surface trace estimate localize the cost. Retaining the tree links while conditioning allows exact removal of each random corner rotation.
4. For a sparse pattern, summing over all translations charges each face at most once per marked site. This avoids paying for the volume of the enclosing cube. The resulting two-point estimate controls the Fourier–Laplace transform at lattice samples. An explicit tightness argument in momentum rules out loss of weight between those samples.

## Prior work and the proposed advance

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003719/) displayed open on 2026-12-30. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) using [PC-3719](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-3719%22), [PC-003719](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-003719%22) and [PC-0003719](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0003719%22) found no competing submission for this card. The two hits under the shortest spelling concerned PC-90526. This is a dated search, without a priority guarantee.

* The [leading free-energy calculation](https://arxiv.org/abs/1602.01222) uses axial gauge and Gaussian comparison. [The torus state-space work](https://arxiv.org/abs/2111.12813) and [the proposed fixed-torus construction, Part IV](https://hexagonmath.org/2610.00511v1) concern positive flow times. [Part V](https://hexagonmath.org/2610.00512v1) studies short-distance and weak-coupling limits of flowed observables. None of the fixed-torus construction claims are assumed here.
* The [local weak-coupling and transfer-gap preprint](https://doi.org/10.5281/zenodo.25519731) already reports Gaussian curvature limits, a limiting plaquette spectrum and larger-scale estimates for selected bounded observables. [The anisotropic covariance preprint](https://doi.org/10.5281/zenodo.25552033) gives a faster rate for the covariance of fixed linear curvature combinations. [The exponential-moment preprint](https://doi.org/10.5281/zenodo.25566283) gives stronger plaquette tails. We claim no priority for these facts.
* The closest [local Gaussian law](https://doi.org/10.5281/zenodo.25549490) reports squared Hellinger control through side $\beta^{1/50000}$ including exterior observations, also for general translation-invariant infinite-volume Gibbs states. The proposed advance in Theorem 1 is a direct relative entropy bound through every power below $1/20$ on the stated even tori and their limits. We make no extension to all Gibbs states. A [blocked-field entropy comparison](https://doi.org/10.5281/zenodo.25552556) uses a different reference and observable.
* The closest [low-energy spectral-weight preprint](https://doi.org/10.5281/zenodo.25552454) reports the same cumulative coefficient for the spatial plaquette for $u<1/408$, with spatial sides from $\beta^{3/10}$, and a different exponent for a different observable. The proposed advance in Theorem 3 is **joint** convergence in energy and momentum, with the explicit cone density and the larger range $u<1/72$ for the plaquette. The known energy coefficient is a consistency check.

The December Zenodo comparisons use the public record abstracts. They do not certify the cited proofs or exhaust the literature. The claims of novelty concern the quantitative and joint statements above and are subject to expert review. The mathematical argument in [proof.md](proof.md) is independent of these preprints.

## Reproduction

Run from the directory containing the four files with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on a byte match. The verifier uses standard-library integers and fractions, one thread, no network and no input files. It checks explicit tree paths and plaquette fillings, quaternion identities, a finite curl projection and its restrictions, error exponents, a discrete Green recurrence, Wick factors, the cone Jacobian and both computations of the energy marginal. The finite periodic calculation explicitly removes the constant mode. It is a test case for the linear algebra. The proof uses the infinite-lattice projection.

Nine negative controls change a cube weight, a gauge rotation, a curl sign, the zero mode, an interface fraction, the spectral threshold, a derivative sign, a Wick multiplicity and an angular moment. Each must fail at its own specified check. The verifier propagates unexpected exceptions and exits unsuccessfully if any mutation survives. It is not a formal proof of the uniform estimates or limiting arguments.
