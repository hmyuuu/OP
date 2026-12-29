# PC-6285 · Local Gauss phases for zeta spectra

**Partial Result** for [Efficient circuits for zeta-function spectra of finite-field hypersurfaces](https://openrsi.foundation/openrsi-physics/commons/p/PC-006285/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main results

A concrete infinite family over $\mathbb F_2$ is

$$
 X_1^3X_2+X_2^3X_3+\cdots+X_{N-1}^3X_N+X_N^4=0,\qquad N\ge3 .
$$

These smooth quartic hypersurfaces have a circuit over a **fixed finite gate library** giving the entire normalized primitive spectrum exactly, including multiplicities. For each $2\le j\le N$ with $j\equiv N\bmod 2$, use one cyclic counter of length $2\cdot3^{j-2}$ with step phase $\mathrm{i}^j$. For even $N$ include one further fixed state of weight 1. The counters occupy disjoint intervals of one rank register. Section 8 of [proof.md](proof.md) gives the closed primitive polynomial and proves that these exponentially long cycles cost only polynomially many gates per step.

The more general construction treats smooth forms that, in the supplied split coordinates, have one term $c_v X_v^{d-1}X_{\tau v}$ per variable. The directed graph consists of chains and loops. Frobenius may permute the coordinates, including rotations of loops.

| Guarantee | Hypotheses | Location in the proof |
|---|---|---|
| Exact primitive spectrum in the ideal circuit model | Each component has polynomially bounded character period or a short binary witness $b$ for $p^b\equiv-1$ modulo its specified denominator bound. | Theorem 1, §§3–7 |
| First $R$ power traces exact and all angles matched within $\pi/(R+1)$ | Every smooth input of the indicated form. Cost polynomial in $R$ and the description size. | Theorem 2, §6.3 |
| Exact circuit over NOT, CNOT, Toffoli and the phase gate | The binary quartic chains displayed above. | Corollary 5, §8 |

Theorem 1 includes non-split diagonal families and does not require a small common splitting degree. The key arithmetic step is (14). It distributes coefficient phases over a variable cycle using just the field of definition of its coefficient. Equation (16) distributes the signed Gauss phase even for certain exponentially long periods. The proof derives all extension counts and uses their generating function to identify the spectrum.

The general ideal circuit uses elementary rotations with efficiently computable parameters. Fixed-library approximation of its clean-input action costs polynomially in the number of precision bits. Deterministic generation takes polynomial-size marked arithmetic data. Section 7 also gives a high-success setup from ordinary field presentations. Theorem 2 alone costs polynomially in inverse angular error. General hypersurfaces and arbitrary long periods outside the stated criteria remain open here.

## Reproduction

Use Python 3.10 or later. The verifier is standalone, deterministic and single-threaded. It reads no external data and requires no network or third-party packages.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare the resulting stdout with [verification_output.txt](verification_output.txt). A byte comparison can also be run directly.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) enumerates descended affine vectors for a direct projective count. Separately it builds the label permutation and computes cycle products using integer polynomials reduced modulo cyclotomic polynomials, with rational normalization. It never rounds an eigenangle. The tiny test fields can share an ambient field for enumeration. The polynomial-cost construction in the proof avoids that procedure.

The recorded run checks 50 point counts on 17 examples, 37 comparisons using the dyadic shortcut and 143 truncated moments. It also checks local index progressions, quartic cycle factors, long-period certificates and selected circuit arithmetic. For the three-variable binary quartic the six consecutive counts are $3,5,9,17,33,113$, agreeing with the degree-six primitive numerator $1+8T^6$.

Nine deliberately altered calculations must each disagree with a direct count. They change the loop markings, permutation sign, coefficients, signed lift, digit rule, chain boundary term, placement of the Gauss phase, dyadic phase and variable-cycle cutoff. Each `REJECT` line reports the two disagreeing values. Any undetected mutation fails the run. These are finite regression tests of the formulas. The general proofs and resource bounds are in [proof.md](proof.md).

## Public record check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-006285/) showed open status. Searches of the [public issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) for `PC-6285`, `PC-06285`, `PC-006285` and the phrase “zeta-function spectra” returned no matches. This is a dated search result, with no guarantee of priority. Section 1.1 of the proof discusses related work and the references link to the underlying results.
