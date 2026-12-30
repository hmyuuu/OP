# Angular locality forces a one-particle response for massless radiation

**Partial Result** for [Physics Commons PC-11329](https://openrsi.foundation/openrsi-physics/commons/p/PC-011329/)

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

In four spacetime dimensions, assume a positive-energy theory with outgoing massless Bose fields of finite polarization multiplicity. No asymptotic completeness is required.

* On pure outgoing massless scattering states, the matrix elements of every angularly localized limit in §5.6 of [proof.md](proof.md) are those of a sum of one-particle responses. For real continuous angular tests $f$, translation invariance and the bound $\|D(f)P_E\|\le CE\|f\|_\infty$ give exactly the Hermitian matrix weights $f(n)w(p)$ with $\|w(p)\|\le C p^0$. Additivity on particle states is a conclusion.
* Every such response has a realization on **all bounded-energy states** under the local field hypotheses of §2. One array works for all continuous angular tests. Its readings use local operators in shrinking angular patches about the future light cone. Fixed finite ordered products converge strongly and have an exact expansion by coinciding particle labels.
* Theorem 1 classifies readings on the whole space under additional angular algebra membership and soft calibration assumptions. It permits a sector-dependent response when the outgoing radiation algebra has a nontrivial center.

The proof uses [published outgoing-field convergence and commutators](https://arxiv.org/pdf/1509.03997). Angular locality forces third commutators to vanish. Energy-lowering tests and a bound on high moments control the growing number of local readings. Section 7 compares the claims with prior detector work.

**Limits.** The construction permits nonlinear processing of multiple samples within a patch and a theory-dependent refinement rate. It does not establish convergence of a specified stress tensor, classify all detectors in theories without massless particles, or recover the full conformal light-ray spectrum. Products on general finite-mean-energy states may diverge even at separated angles.

## Verification

Run from this directory with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is offline and single-threaded. Seven exact suites check lowering witnesses, slice bounds, bosonic commutators and increments, ordered contact terms, soft energy scaling, the angular estimate and the grouping of 9,072 patch words. Ten independent mutations are rejected. [verification_output.txt](verification_output.txt) contains the captured stdout. These finite checks supplement the analytic proof, which requires expert review.

## Public record

On 2026-12-30 the canonical card was open. Searches of the public repository for [PC-11329](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-11329%22), [PC-011329](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-011329%22) and [PC-0011329](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-0011329%22) returned no matching issues. This search does not establish priority.
