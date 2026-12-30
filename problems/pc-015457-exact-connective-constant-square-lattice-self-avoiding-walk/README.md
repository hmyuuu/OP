# PC-15457 · A fixed integral for the square-lattice connective constant

**Proposed Full Solution** under the explicit finite-characterization option of [Physics Commons PC-015457](https://openrsi.foundation/openrsi-physics/commons/p/PC-015457/). This proposal awaits independent mathematical review.

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

[Section 2 of the proof](proof.md#2-the-finite-expression) specifies two fixed Laurent polynomials and elementary integrals defining $A$ and $J$. The proposed answer is the unique $m\in[2,3]$ satisfying
$$
 \int_0^\infty \frac{A(u,m)}{(1+J(u,m))^2}\,du=\frac12.
$$
The left side is finite on the whole interval. Equation (8) gives $\mu_2$ directly by a definite integral without root finding. Equation (16) bounds its outer tail.

The formula uses at most five nested real integration variables for the equation and six for the direct value. All integrals are ordinary and absolutely convergent in the stated order. No walk counts, strip sizes, transfer matrices of increasing order, or inferred constants enter the definition. Two features explain the result.

1. One Fourier angle enforces every local edge match in a damped product. Reversing an oriented cycle cancels its weight. The surviving strand has unit phase. Local conditions select exactly the irreducible bridges, with no padding multiplicity.
2. A second angle converts each spatial damping power into a density of total mass one. A bounded integral then tests the critical bridge identity. The proof derives that identity for the unrestricted free-endpoint walk, including the needed half-plane inequalities.

The local matching and damping construction, the fixed integral and its convergence estimates are the proposed contribution. The bridge identity and the cycle orientation principle are classical. The [proof](proof.md) includes their arguments and links to background literature. No claim of historical priority is required for the proof.

**Scope.** The interpretation to review is whether a fixed expression by ordinary quadratures qualifies under the card. The proof expands those quadratures into a bridge sum to establish the identity. The formula itself uses elementary functions and two fixed polynomials. High oscillation and severe cancellation make direct numerical evaluation impractical. No simple algebraic form or new decimal estimate is claimed.

## Verification

From the directory containing these four files, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

For a byte comparison with [the recorded output](verification_output.txt), run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[The verifier](verify_all.py) is single-threaded and uses only Python standard-library integers and rational arithmetic. It reads no external data and makes no network requests.

| Audit | Coverage |
| --- | --- |
| Local algebra | Tuple multiplicities, all 4,753 packed residual pairs, radix and damping bounds |
| Literal angular projection | All flags in 2×2 and 4×4 regions, including inactive factors, with no rectangular boundary assumption |
| Phase cancellation | Exact powers of $\exp(i\pi/8)$ on all 25 rectangles with sides 1 through 5, checked against a separate path search |
| Renewal | Independent half-plane search and convolution inversion through length 12 |
| Integral identities | Finite mode restoration and Taylor checks of (6)–(8) through derivative order 95 at $m=8/3$ |
| Negative controls | 13 mutations, each required to fail its designated check |

For the length audit, a surviving rectangle of width $w$ and height $h$ requires at least $w+h-1$ steps to cover both coordinate ranges, and at least $3w-2$ horizontal steps by the cut condition including the entrance. For the Taylor audit, a side of length $h$ costs at least $1^2+\cdots+h^2$ in spatial degree. The tests therefore cover all contributions at their stated orders.

The verifier checks finite identities. It does not numerically integrate the final expression or mechanically prove the infinite argument. Sections 3–8 of the proof supply the analytic and combinatorial justification.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015457/) displayed open status. Searches of titles, bodies and comments across open and closed issues in the public tracker found no matches for [PC-15457](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-15457%22), [PC-015457](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-015457%22) or [PC-0015457](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0015457%22). A broader search found the related [numerical threshold question](https://github.com/OpenRSI-Foundation/physics-commons/issues/97). This check does not establish priority. No submission was posted.
