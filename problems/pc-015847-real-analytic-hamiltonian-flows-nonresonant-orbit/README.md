# PC-15847 · Partial Result

## Uniform statistical approach to an irrational elliptic equilibrium and a Lagrangian torus

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons PC-015847](https://openrsi.foundation/openrsi-physics/commons/p/PC-015847/) asks whether a single trajectory of a real-analytic autonomous Hamiltonian can converge to a nonresonant elliptic equilibrium or an invariant Lagrangian torus. **Ordinary convergence remains open here.**

### Result

In two degrees of freedom we construct examples for both targets. They have frequencies $(-\alpha,1)$ for a specially constructed Liouville number $\alpha$. The equilibrium has quadratic Birkhoff normal form. For each target $Z$ there are arbitrarily small compact invariant sets $K$ containing $Z$ and points outside $Z$. For every $\epsilon>0$,

$$
\lim_{T\to\infty}\sup_{x\in K,\ a\in\mathbb R}
\frac{\big|\{t\in[a,a+T]:d(\Phi^t x,Z)\ge\epsilon\}\big|}{T}=0 .
$$

In particular, pick **one** point of $K$ outside $Z$. Its trajectory exists for all time, accumulates on all of $Z$ and spends asymptotically full time near $Z$ in every sufficiently long interval. It also returns arbitrarily close to its starting point. The exceptional times can be unbounded even though their upper Banach density is zero. The only invariant probability on $K$ is supported on $Z$.

The main construction retains a point away from zero inside each decreasing sequence of sets while controlling a full rotation period for *every* point of each set. This produces a time estimate uniform in both the initial condition and the start of the interval. The proof also shows that the periodic approximations force recurrence on confined forward orbits. In these examples this excludes even one off-target orbit converging pointwise. The result concerns specially chosen frequencies and makes no assertion of a positive-volume basin.

### Reading guide

| File | Contents |
| --- | --- |
| [proof.md](proof.md) | Theorem and comparisons in §1, resonant contraction and analytic realization in §§2–3, nested sets and time estimates in §§4–5, analytic coordinates and both targets in §6. Section 7 gives the nonresonant elliptic periodic orbit and return-map variants. |
| [sources.md](sources.md) | Primary references, scope of earlier constructions and public issue search. |
| [verify_all.py](verify_all.py) | Standalone exact-arithmetic checks, including 13 deliberately invalid cases. |
| [verification_output.txt](verification_output.txt) | Unedited standard output of the command below. |

### Reproduction

Run in this directory with Python 3. No dependencies, network, input data or parallel workers are required.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison on a system with `cmp`, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

Success gives no output from `cmp`. Every negative control runs a corrupted calculation through a positive check. The verifier requires rejection for the intended reason and exits with an error if any corrupted case passes or fails for another reason.

The checks use integers, rational arithmetic and sparse polynomial identities. They cover the polar and symplectic formulas, resonance, the directional difference, complex collar separation, the side on which the cutoff acts, action-box bounds, rational detuning, angular occupation, error budgets, parity and the optional clock. Finite examples include 1,728 box vertices, 192 time-window checks and 495 monomials. The arithmetic frequency examples test (13) independently of the unknown analytic norms in (14)–(16). The verifier does not generate a numerical Hamiltonian or certify the infinite construction. The approximation lemma, convergence, complex coordinates and all-time arguments in [the proof](proof.md) require mathematical review.
