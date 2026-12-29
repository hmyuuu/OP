# PC-10651 · A seven-site obstruction to the pseudofree lattice measure

**Proposed Full Solution — negative answer for the stated Euclidean lattice action**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Live card PC-010651](https://openrsi.foundation/openrsi-physics/commons/p/PC-010651/) · [Proof](proof.md) · [Exact checks](verify_all.py) · [Captured stdout](verification_output.txt)

## Result

The partition function is infinite already on a finite lattice for every sufficiently small spacing. Neither the positive quartic nor the zero-coupling pseudofree case gives a probability law. Renormalized correlations of that law therefore cannot have the requested continuum limit.

To see the obstruction, fix the exterior fields between 1 and 2. Let $r$ be the Euclidean norm of the seven field values at one site and its six spatial neighbors. With $\alpha=(1-2ba^3)/2$, one factor in $T$ is proportional to $r^{-\alpha}$. All the other factors are smooth and positive near this collapse. The singular part of $T^{-1}\Delta T$ is $\alpha(\alpha-5)/r^2$. For $0<2ba^3<1$ it drives the action to minus infinity. The local integral dominates a positive constant times

$$
\int_0^1 r^6 \exp(C/r^2)\,dr = \infty,\qquad C>0 .
$$

[Sections 2–4](proof.md) also give a global sum-of-squares identity, the sharp exponent range, and a direct test showing why the discrete one-step kernel fails to be bounded. These arguments settle the literal prescription in [the original integral, equations (44), (46)–(47)](https://arxiv.org/pdf/1101.1706v3) and [the later formulation, equations (3)–(5), (14), (18)](https://arxiv.org/pdf/1405.0332v2).

## Scope and supplementary result

The conclusion is about the specified additive action with ordinary real-field integration. A Hamiltonian defined by a joint kinetic and potential quadratic form may behave differently. Its continuum construction, and other actions with additional small-field prescriptions, remain separate questions.

Section 5 studies one concrete change, $Q_t\mapsto Q_t+\delta$ before differentiating. Under the explicit bounds (6) it proves a volume-independent correlation bound and Gaussian white-noise moments for the normalized smeared fields as the dimensionless offset vanishes and the boxes exhaust space. No claim about arbitrary offset schemes or parameter sequences outside those bounds is required for the main answer.

## Reproduction

Run from the directory containing these four files.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

The second command is silent on equality. The verifier uses integer and rational arithmetic in one process with Python's standard library. It reads no data files and uses no network. It independently expands the normalized product to second order, checks the square decomposition and the isolated pole, and evaluates 63 raw and 9 shifted traces on periodic slices. It also checks scalar inequalities and a sign expansion on a graph with cycles. Thirteen deliberate mutations must fail at their intended checks. The analytic proof covers all lattice sizes and the limiting arguments. The code is an audit of algebra and finite cases.

## Public record check

On 2026-12-30 (Asia/Taipei) the live card matched the supplied statement and showed open status. Searches of the public tracker, including titles, bodies and comments, returned no matching issues for [PC-10651](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-10651%22+in%3Atitle%2Cbody%2Ccomments), [PC-010651](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-010651%22+in%3Atitle%2Cbody%2Ccomments) or [PC-0010651](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue+%22PC-0010651%22+in%3Atitle%2Cbody%2Ccomments). This search cannot establish priority. The proposal is for expert review. Nothing was submitted online.
