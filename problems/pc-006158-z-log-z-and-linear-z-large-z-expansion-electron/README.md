# Exact correlation in the closed-shell hydrogenic limit

**Partial Result** · [Physics Commons PC-6158 (PC-006158)](https://openrsi.foundation/openrsi-physics/commons/p/PC-006158/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Fill all hydrogenic shells through principal quantum number $m$, with two spin states. This gives $N_m=2\sum_{j=1}^m j^2$. Let $E_C(N,Z)$ denote the pure-state Kohn–Sham correlation energy at the **interacting ground density** of the Coulomb ion with $N$ electrons and nuclear charge $Z$. Exchange uses the right derivative of the adiabatic connection at zero.

[The proof](proof.md) gives the iterated limit in hartree

$$
\boxed{\displaystyle
 \lim_{m\to\infty}\frac{\lim_{Z\to\infty} E_C(N_m,Z)}{N_m\log N_m}
 =-\frac{2(1-\log 2)}{3\pi^2}=-A_C .}
$$

At each fixed shell count the inner limit also equals the exact second-order correlation coefficient at the unperturbed Bohr density with that density held fixed. The kinetic and interaction contributions on the interacting path separately have leading coefficients $+A_C$ and $-2A_C$.

**Scope.** This addresses the card's suggested perturbative Bohr-atom case. The charge tends to infinity first with the electron number fixed. The argument gives no uniform error allowing the substitution $Z=N_m$. The neutral leading term, the value and existence of $B_C$, and the general molecular limits remain open. For the proposed neutral extension, §9 proves that whenever a linear limit exists at a reference $R$, its integer rescalings satisfy $B(S_aR)=B(R)-A_C\log a$ with consistent density choices. Thus the proposed coefficients cannot all be equal.

## What the proof adds

The [hydrogenic estimate in Eq. (8) and Appendix B](https://arxiv.org/abs/2007.01917) predicts this logarithmic behavior from a local model. The proof derives the coefficient directly from the atomic Coulomb operator in the two limits above.

- Section 2 constructs states satisfying the exact density constraint. It identifies a quadratic projection without assuming a differentiable family of local Kohn–Sham potentials.
- Sections 3–5 bound the excitation sums globally and derive two local kernel limits. The bounds include the nuclear region, the turning surface and the virtual continuum.
- Sections 6–8 show why only the direct doubles term contributes at logarithmic order. The ratio of upper to lower excitation energies supplies the logarithm. An explicit integral fixes its coefficient.

## Reproduction

Run the standalone verifier with Python 3 and its standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The expected standard output is [verification_output.txt](verification_output.txt). The following comparison succeeds silently.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) is single-threaded and offline. It uses exact integers, fractions, formal powers and rational interval bounds. Checks include two independent contractions of a finite spectral model, coefficientwise shell identities for $n=1,\ldots,20$, scaling powers, phase volumes, spin and Fourier factors, and an independent concavity bound for the square integral. It encloses $A_C$ in $[0.02072712724643659668,\,0.02072712724643659669]$.

Twelve intentional errors must be rejected with the specified reasons. Each can be run separately by appending `--mutate NAME` to the command, for example `--mutate edge` to misconnect the exchange kernel. Each such invocation should exit with code 1. The names appear in the saved output.

The program checks finite identities and bounds. The analytic proof carries the infinite-dimensional and asymptotic arguments. The card's Lean milestone for neutral atoms is outside this result.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006158/) displayed **open**, with its own last-check date of 2026-12-01. Searches of [public issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [pull requests](https://github.com/OpenRSI-Foundation/physics-commons/pulls) across states, including titles, bodies and comments, returned no matches for [PC-6158](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-6158%22), [PC-006158](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-006158%22) or [PC-0006158](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0006158%22). Search results are a dated check and cannot establish priority.

