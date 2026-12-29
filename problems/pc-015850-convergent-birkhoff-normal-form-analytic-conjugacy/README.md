# PC-15850 · A polynomial normal form without analytic conjugacy

**Proposed Full Solution · Negative answer · Awaiting expert review**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015850/) asks whether convergence of the Birkhoff normal form forces analytic symplectic normalization at a Diophantine elliptic equilibrium. The [proof](proof.md) constructs a three-degree-of-freedom counterexample. Its frequency vector is $(1,\sqrt3,\sqrt2)$ and its Birkhoff normal form is the polynomial

$$
 B(I)=(1+I_3^2)I_1+\sqrt3(1-I_3^2)I_2+\sqrt2 I_3.
$$

The constructed Hamiltonian $H$ has a smooth symplectic normalization. **Every analytic first integral at zero is an analytic function of $H$ and $I_3$.** In particular three independent analytic actions are impossible. The quadratic part is positive definite. The action Hessian of $B$ at zero vanishes, so the result does not settle versions with an invertible action Hessian or with only two degrees of freedom.

## Where to check the argument

1. **Construction, Sections 2–4.** Complex resonances occur at $I_3=\pm i(2-\sqrt3)^n$. Two coupled sequences of shear residues solve a contraction with Lipschitz bound $1/8$. For every finite cutoff, all poles cancel in the pulled-back transverse symplectic form and energy. The energy is quadratic in the parameter, so its limit defines an analytic germ in Cartesian variables.
2. **Normal form, Section 5.** Each transverse Taylor coefficient stabilizes as a rational function of the parameter. A rotation of the third oscillator cancels the extra term in the full symplectic form.
3. **Obstruction, Section 6.** Undoing the preceding finite map exposes the next pole in one odd degree. Higher unknown terms of a first integral cannot enter that degree. Equations (9)–(12) restrict all quadratic parts of analytic first integrals to a two-dimensional space. This already answers the question.
4. **Further conclusions, Sections 7–8.** Iterating the argument identifies the full algebra of analytic first integrals. Estimates on the real parameter line give smooth normalization.

## Reproduce the checks

Use Python 3.10 or newer. The [verifier](verify_all.py) uses the standard library, runs in one process and one thread, reads no data files and makes no network requests. It uses integers and exact arithmetic in $\mathbb Q(\sqrt3)$.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The first command prints the [recorded output](verification_output.txt). The second should exit successfully with no output. Seven deliberately corrupted cases must each fail their intended check.

| Check | Finite coverage |
| --- | --- |
| Frequency norm and resonance arithmetic | 4,912 nonzero integer triples, 48 Pell pairs, exact contraction tail and kernel tests through action degree 8 |
| Coupled pole equations | First two pole pairs, including their interaction, through transverse map degree 15 |
| Symplectic and energy identities | Full four-variable jets through degrees 14 and 16 respectively. Clearing the two-pair denominator gives parameter degree at most 6, so seven distinct values suffice |
| Lift and reality | Radial primitive differentiated back to the mixed one-form, and reflection at seven parameter values |
| First-integral obstruction | Independent substitution of the first inverse along two lines at two parameters, with higher terms present, in degrees 11, 13 and 15 |

The computations test finite algebra. The proof handles convergence, all orders, and the accumulating poles. This is a proposed mathematical proof for expert assessment.

## Public record

The live card was marked open when checked on 2026-12-30. Searches of the [public tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) found no matching issue under `PC-15850`, `PC-015850` or `PC-0015850`. [Issue 2898](https://github.com/OpenRSI-Foundation/physics-commons/issues/2898) concerns a different instability question and assumes rational independence. [Question 29 in the original survey](https://webusers.imj-prg.fr/~bassam.fayad/ICM_FayadKrikorian-cor.pdf#page=10) is the formulation addressed here. Further context appears in Section 9 of the proof.
