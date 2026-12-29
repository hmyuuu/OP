# PC-7521 · Partial Result

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Physics Commons card PC-007521](https://openrsi.foundation/openrsi-physics/commons/p/PC-007521/) · [Proof and finite certificate](proof.md) · [Verifier](verify_all.py) · [Recorded stdout](verification_output.txt)

## Result

For a smooth star-shaped **toric** domain in four dimensions, suppose the periodic Reeb trajectories have zero contact volume. The argument in [proof.md](proof.md) gives
$$
 c_k(X)-2\sqrt{k\,\operatorname{vol}(X)}
 \longrightarrow -\operatorname{Ru}(X)/2=-(a+b)/2,
$$
where $a,b$ are the moment-axis intercepts. The moment boundary may have changing curvature and need not be a graph. The proof also gives an $O_X(k^{-1/32})$ remainder on a $C^\infty$ open dense set of toric profiles. For example, the domain under $y=1-3x/2+3x^2/2-x^3$ on $[0,1]$ has $c_k=\sqrt{2k}-1+O(k^{-1/32})$.

More generally, integrate Euclidean arclength along the free moment boundary, weighting irrational tangents by zero and rational tangents by the reciprocal norm of their primitive integer direction. If this integral is $M$, all accumulation values of the error are within $M/2$ of $-\operatorname{Ru}(X)/2$. A ball realizes both endpoints.

**Open boundary.** The generic conjecture for all nice star-shaped domains remains open. Toric profiles form a restricted symmetry class. For positive $M$ the interval alone does not decide convergence. No independent peer review or formal proof checking is claimed.

## What the proof adds

A sector decomposition uses many short edges near the moment curve and fewer long edges in the interior. A uniform lattice count controls even thin triangles. Choosing the internal vertices away from small-denominator directions makes the accumulated cost of the cuts tend to zero. Packing the region outside the curve and selecting a ball plateau endpoint then gives the matching upper bound. This avoids needing an ECH capacity formula for a nonconvex moment body.

The external inputs are the ECH embedding and union rules, ball spectrum, and the convex off-axis polygon bound. See [Quantitative embedded contact homology](https://arxiv.org/abs/1005.2260) and [Curvy points, the perimeter, and the complexity of convex toric domains](https://arxiv.org/abs/2506.23498v2), equation (3.3.6). The proof distinguishes that asymmetric-body formulation from the norm statement. The baseline toric results are in [ECH capacities and the Ruelle invariant](https://arxiv.org/abs/1910.08260) and [Towers of Looijenga pairs and asymptotics of ECH capacities](https://arxiv.org/abs/2101.06153). The general bounded-error result in [Packing stability and the subleading asymptotics of symplectic Weyl laws](https://arxiv.org/abs/2509.15390) is not needed for the proof.

## Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A silent comparison with exit status zero means byte equality. The script uses Python standard-library integer and rational arithmetic in one process, with no external data or network. It checks triangle supports, sawtooth sums, lattice enumeration, rational-direction counts, scaling powers, polynomial identities and ball indices. It also certifies both sides of a finite packing for a second mixed-curvature example. The resulting interval is deliberately reported at its actual width. Seven mutated checks must each fail for the expected reason.

These tests cover finite calculations. The asymptotic argument, including direction selection and passage to the limit, is in the proof. The verifier does not compute ECH from its definition.

## Public status check

On 2026-12-30 in Taipei, the live card showed open status. Searches of the public Physics Commons tracker in issue titles, bodies and comments found no matching entry for [PC-7521](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-7521%22), [PC-007521](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-007521%22), or [PC-0007521](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0007521%22). I found no matching mixed-curvature theorem in the public sources checked. These searches cannot establish priority. No submission or comment was posted.
