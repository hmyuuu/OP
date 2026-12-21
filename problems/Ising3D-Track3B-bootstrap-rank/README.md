# Roadmap Target

**Collection** · [3D Ising](https://openrsi.foundation/openrsi-physics/ising-3d/)  
**Track and block** · Track 3B — Properties assumed by the bootstrap  
**Problem ID** · The collection identifies this row by title and assigns no separate PC number.  
**Status** · Partial result for expert review

## Roadmap checklist

- [x] **Framework and every input.** Use random currents for the zero-field, unit-coupling nearest-neighbor ferromagnet on $\mathbb Z^3$ with spins $\pm1$, free infinite-volume limit, and fixed local observables. Define $\beta_c$ by the onset of plus magnetization. The proof derives the finite graph identities and uses [critical continuity](https://doi.org/10.1007/s00220-014-2093-y), [current mixing](https://arxiv.org/abs/2406.15243v2) and, only for block variances, [bubble divergence](https://arxiv.org/abs/2404.05700). The finite tests alone use $\exp(\beta)=2$ for exact rational weights.
- [x] **A priori controllable error estimate.** Before any comparison, equations (4), (6) and (10) of the proof bound the errors from spatial separation, finite neighborhoods and mixing. Taking the separation to infinity, then the radii $s,R,h$ to infinity in that order, gives absolute errors $o(g(x))$ for odd probes and $o(g(x)^2)$ for even probes, where $g$ is the critical spin correlation. The mixing theorem gives no numerical rate.
- [x] **Non-MC and non-bootstrap compliance.** No Monte Carlo or bootstrap numbers, fitted parameters or numerical critical coupling enter the argument or the checks.
- [x] **Benchmark comparison and remaining open gap.** This analytic result makes no numerical prediction, so there is no numerical benchmark comparison. The rank bounds apply at two specified scales. The energy covariance could decay faster than $g(x)^2$. Proving continuum unitarity and exactly one relevant scalar of each parity remains open.

---

# Critical 3D Ising · rank bounds for fixed local probes

Huai-Ming Yu and Qingyun Qian

## Result

Let $g(x)$ be the critical two-spin correlation on the simple cubic lattice. The manuscript gives a lattice argument for two statements, with no assumptions about the existence of critical exponents or a conformal limit.

- For fixed odd local probes the matrix of two-point functions divided by $g(x)$ tends to an outer product. The spin gives a nonzero representative.
- For fixed even local probes, after centering, every correlation agrees with a product of two probe-dependent factors times a single nearest-neighbor energy covariance, up to an absolute $o(g(x)^2)$ error. In particular every two-by-two covariance minor is $o(g(x)^4)$.

The distinction between an absolute and a relative bound matters. The even signal could be smaller than the error scale. Neither the total number of relevant scalars nor full continuum unitarity has been proved. There is no numerical prediction or benchmark comparison.

## Review guide

- [proof.md](proof.md) contains the statements, inputs and proof. Sections 5–7 address long connections that local mixing alone does not control. Section 8 reduces the even result to a fixed bond. Section 9 gives the block variance consequence and limitations.
- [verify_all.py](verify_all.py) checks finite identities by exact enumeration. [verification_output.txt](verification_output.txt) is its captured standard output. [log.md](log.md) records the scope search, proof revisions and replay checks.

## Reproduce locally

Run from this folder with Python 3.9 or later and only its standard library.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp verification_output.txt -
```

Both commands below must refuse to run and return exit code 1.

```sh
python3 -I -B -S -O verify_all.py
python3 -I -B -S -OO verify_all.py
```

The finite tests use $\exp(\beta)=2$ solely to make the spin and current weights rational. On an edge the spin weights are proportional to 4 and 1. The current states zero, odd and positive even have weights proportional to 4, 3 and 1. No critical coupling is supplied. The code has no network access, file inputs, random sampling, worker pool or third-party dependency.

The verifier independently computes spin moments and current weights, checks exact switching, toggle laws, marked covariances, wiring, trail prefixes, parity grouping, component removal and the local changes to adjacent bonds. Each negative control must trigger the rejecting predicate. An escaped control or a failed positive check aborts the run. The infinite-volume argument and applicability of the cited theorems require mathematical review.

