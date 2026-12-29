# PC-10762 · Partial Result

## Fast Arnold diffusion on critical curves of rational hyperplane restrictions

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010762/) · [Proof](proof.md) · [Verifier](verify_all.py) · [Recorded output](verification_output.txt)

### Main result

Fix $n\ge3$ and an analytic integrable Hamiltonian $h$ with invertible Hessian. Suppose some affine hyperplane with integer normal contains a regular analytic arc on which the gradient of $h$ is normal to that plane. Then **an open dense set of unit analytic profiles produces order-one drift for every sufficiently small positive amplitude**. This uses the supremum norm on the fixed complex neighborhood with finite angular widths. The orbit stays within $O(\varepsilon)$ of the arc and takes time at most $C(f)/\varepsilon$. It can be chosen on the arc's exact energy or anywhere in an energy band of half-width $\varepsilon$.

The hypothesis allows curved arcs and mixed transverse signature. It holds locally wherever the bordered Hessian is identically singular on an open set. The proof uses the periodic angle as a clock, two orders of averaging, and a finite-time existence argument for the transverse motion.

| Result | Location in the proof |
| --- | --- |
| Open dense profiles, all small amplitudes, and a volume lower bound for definite transverse curvature | Theorem 1 and Sections 2–3 |
| Every fixed integrable part with invertible Hessian and identically singular bordered Hessian | Corollary 2 |
| Necessity of a critical arc on a rational plane for drift in time $O(1/\varepsilon)$ inside a fixed compact region | Theorem 3 and Section 4 |
| Exact classification of limiting energies when lower-dimensional rational planes have no critical arcs, including finiteness at fixed displacement, time factor and compact region | Sections 4.2–4.3 |
| Examples with one allowed limiting energy and with a countable dense set of allowed energies | Section 5 |
| Explicit constants for an entire ball of perturbations in three degrees of freedom | Section 6 |

**Scope.** The general fixed-$h$ problem remains open in this work. For instance a positive definite Hessian rules out the critical arcs used here. The converse only concerns the inverse-amplitude time scale. Section 7 compares the result with the literature, including a [December 2026 preprint](https://arxiv.org/abs/2612.36634v1) whose integrable-part hypothesis H2 excludes the family in Section 5.2.

### Quantitative example

Take $B=(-1/8,1/8)^3$, actions $(x,y,z)$, angles $(q,b,\sigma)$ and

$$
h=\tfrac12(y-x^2)^2+(1+x)z+\tfrac12 z^2,\qquad
F=-\frac{\sin(2\pi q)}{2\pi}+1-\cos(2\pi b)+r .
$$

Use the complex action and angular widths $1/4$ of Section 6. For every analytic $r$ with $\|r\|_\infty\le10^{-6}$, the unit profile $F/\|F\|_\infty$ gives an orbit on exact energy zero with

$$
x(T)-x(0)\ge \frac{1}{2048},\qquad
\varepsilon T\le\frac{3}{128},\qquad 0<\varepsilon\le10^{-4}.
$$

### Reproduction

Run from the directory containing the four files using Python 3.8 or newer.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The single-threaded verifier needs only the standard library. It uses sparse polynomial algebra and exact rational inequalities throughout. It takes no input and makes no network requests. Standard output should match [verification_output.txt](verification_output.txt) byte for byte.

The verifier checks the example identities, a mixed-signature block decomposition, cancellation of the leading oscillatory term, and bounds on the entire parameter box of Section 6. It rejects 13 deliberately altered certificates at their specified proof obligations. No sampled trajectories enter the proof. The general analytic arguments, including density and the limiting-energy classification, require expert review.

### Public record check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010762/) displayed **open**. Searches of public issues and pull requests in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) returned no match for [PC-10762](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-10762%22), [PC-010762](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-010762%22), [PC-0010762](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0010762%22) or the title phrase “Typicality of Arnold diffusion”. A broader topic search found other problems. These checks do not establish priority.
