# PC-003297 · Sharp high moments and nonattainment for the fractional Laplacian

**Partial Result** for [Physics Commons PC-3297](https://openrsi.foundation/openrsi-physics/commons/p/PC-003297/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For every integer $d\ge1$ and every $0<s<1$, [proof.md](proof.md) gives an explicit finite $C(d,s)$ in (2). For **every real $\gamma\ge 1+2C(d,s)$** the sharp unrestricted Lieb–Thirring constant equals

$$
 (2\pi)^{-d}\int_{\mathbb R^d}(1-|\xi|^{2s})_+^\gamma\,d\xi .
$$

**No nonzero nonnegative potential attains it**, including potentials with an infinite negative spectrum. For example, the estimates suffice for $d=1$, $s=1/2$ and $\gamma\ge10^{88}$. The bound is deliberately conservative.

The proof varies an upper cap on the potential. It controls the change of the full trace by comparing the diagonal of a Riesz mean to the free diagonal. A uniform estimate relative to the positive heat kernel difference preserves strictness when the two diagonals are arbitrarily close. Equations (22)–(25) give additional consequences.

- A two-sided deficit bound and a necessary and sufficient integral criterion for a sequence to be maximizing.
- At unit $L^p$ mass, every maximizing sequence loses all $L^p$ mass above each fixed positive height.
- The gap $L_{\gamma,d,s}-L^{(J)}_{\gamma,d,s}$ is at least $c(d,s,\gamma)J^{-1-4s/d}$ for every integer $J\ge1$, with $c(d,s,\gamma)>0$.

**Open boundary.** The proof leaves $\max(0,1-d/(2s))<\gamma<1+2C(d,s)$ unclassified. It neither identifies an optimal transition exponent nor produces an optimizer. The card's distinct Lean milestone requests an existence example in the binding range. This result does not meet that milestone. The proof is a mathematical submission for review, without Lean formalization or independent peer review.

## Context and dependencies

The [finite-rank preprint](https://arxiv.org/pdf/2610.21716) excludes finite spectra in its binding range. The present comparison treats all spectra for sufficiently high moments. It also addresses the fractional part of the high-moment question in [Section 5.3 of the survey](https://arxiv.org/pdf/2007.09326). The argument assumes the spectral setup in the card and uses standard results including the spectral theorem, min–max, Fourier inversion, the Poisson Laplace formula and bounded perturbation theory. It derives the required stable density and relative diagonal estimates in the text. No conjectural sharp constant, classification of optimizers or computer-generated spectral data is assumed.

On 2026-12-30 the live card showed open status. The public [Physics Commons tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) searches for `PC-3297`, `PC-003297` and `PC-0003297` found no competing solution for this card. Issue numbers 3297 and 3313 concern a different problem. [Issue 2805](https://github.com/OpenRSI-Foundation/physics-commons/issues/2805) concerns the related PC-2809 and leaves general high-moment sharpness open. The public searches found no earlier proof of the stated result. They cannot establish priority exhaustively.

## Reproduction and scope of checks

Run from this directory with Python 3.9 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command exits successfully without output on a byte match. The [verifier](verify_all.py) uses one thread and Python standard-library integer and rational arithmetic. It reads no data files and uses no network. The [reference stdout](verification_output.txt) includes all negative-control outcomes.

The checks cover constant budgets on 30 rational parameter pairs, polynomial extension matching, the time decompositions, noncommuting coefficients of the twice-iterated Duhamel formula through order 16, exact finite-dimensional cap variation integrals, scaling identities and the explicit example. Eleven deliberate mutations must each fail at the intended check. These are finite audits. The kernel estimates, passage to infinite rank, strictness and universal quantifiers depend on the analytic arguments in [proof.md](proof.md).
