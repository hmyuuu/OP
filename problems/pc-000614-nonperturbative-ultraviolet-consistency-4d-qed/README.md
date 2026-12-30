# PC-614 · A many-flavor screening theorem for compact lattice QED

**Partial Result** for [Physics Commons PC-614](https://openrsi.foundation/openrsi-physics/commons/p/PC-000614/) (PC-000614)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is established in the manuscript

The proposed result follows the card's many-flavor lattice direction. It studies the full compact $U(1)$ gauge integral with $N$ unrooted staggered fields, including massless fields. It has two distinct ranges of validity.

* **At fixed flavor count**, a uniform bound on the fermion determinant penalizes plaquette flux and straight-cycle holonomies, even at zero mass. It yields an exponential bound for simultaneous large fluxes on arbitrary plaquette sets. At sufficiently large fixed $N+\beta$, connected clusters of magnetic-current bonds have an exponential size tail uniformly in the lattice size. This includes $\beta=0$, where the fermions alone induce the gauge action.
* **In a joint large-flavor and ultraviolet limit**, the inverse squared electromagnetic charge at fixed nonzero physical momentum in a fixed box satisfies
  $$
  (g_v^2)^{-1}=\beta+\frac{2N}{3\pi^2}\log L+O(N).
  $$
  Thus even $N g_v^2$ vanishes. The result also gives a free Maxwell limit after field rescaling, jointly with free gauge-fixed Dirac correlations for any fixed finite selection of fermion groups. The coefficient is familiar. The proposed advance is controlling the full integral uniformly in the two limits, including the strong bare coupling endpoint.

Here $L$ is the number of sites per direction, a multiple of four, $\beta$ is the inverse bare squared coupling, and $0\le m\le M/L$ is the lattice mass for fixed $M$. The fermion boundary conditions are antiperiodic in every direction. Each unrooted field accounts for four Dirac tastes. The squared charge is the variance of a unit transverse field-strength mode in the normalization fixed by the matter links. The result holds using either principal plaquette angles or their sines.

The screening theorem requires $0\le\beta\le N\log L$ and at least one of
$$
 N\ge C_0 L^4\log L,\qquad \beta\ge C_0 L^2(\log L)^2,
$$
with a sufficiently large constant depending on $M$. For example, $N=L^5$ and any fixed positive bare coupling are covered for large $L$. The second regime includes $\beta=N=L^3$. These are sufficient growth conditions. The proof does not establish their optimality.

**What remains open.** The charge estimate requires $N$ to diverge. At fixed $N$, the local magnetic-defect estimate does not control fluctuations of the entire long-wavelength photon field. No conclusion about nonzero charge in a standalone relativistic continuum theory with fixed matter content follows. Simon's conjecture remains open.

## Reading and checking the result

[proof.md](proof.md) contains the theorem and analytic argument. Sections 2–3 give the reflection and dimension reduction, including a plaquette coefficient of $1/43200000$ for $m\le1$ before combining with the cycle bounds. Sections 4–7 localize the measure and handle possible zero modes. Sections 8–9 calculate the logarithm and transfer it to the interacting observable. Section 10 proves the joint field limit and controls inverse moments by a mass comparison. Section 11 discusses prior work and the open boundary.

Run [verify_all.py](verify_all.py) in this directory with Python 3.10 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verification_output.txt](verification_output.txt) is the reference stdout. To compare without writing any additional file, use the following command in a shell with pipeline failure propagation.

```sh
set -o pipefail
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier is single-threaded and uses only standard-library integer and rational arithmetic. It has no file or network inputs. It checks twisted line products, reflected complex matrices in real form, the Schur estimate constants, spectator separation, curl and cycle ranks, the gauge cancellation and Fourier Hessian, the angular tensor, spin diagonalization and squared-mass comparisons. Some finite identities are tested on side-four factors to keep the matrices small. These tests apply to those identities separately from the theorem's side-length conditions.

Twelve negative controls deliberately change signs, factors, orders or estimates. Each must fail at its designated check. An unexpected exception or a surviving mutation fails the run. The verifier checks identities and bounds used by the argument. The infinite sequence of measures, analytic estimates and priority claims still require expert review.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-000614/) listed the question as open and agreed with the supplied statement. Searches in the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-614, PC-000614, PC-0000614 and the title found no competing solution to this card. [Issue 7239](https://github.com/OpenRSI-Foundation/physics-commons/issues/7239) mentions it when posing a different gauge-theory problem. Reviews of submission number 614 concern PC-251. This point-in-time search cannot establish priority. Nothing was submitted or posted.
