# Sharp prediction bounds for quantum circuits with advice

**Partial Result · [Physics Commons PC-4523 (PC-004523)](https://openrsi.foundation/openrsi-physics/commons/p/PC-004523/)**  
**Question** — Is BQP strictly smaller than PSPACE?

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Fix an integer $k\ge1$ and let $s=n^k$. The [proof](proof.md) constructs a total PSPACE-complete language $H_k$ decidable in deterministic space $O(s\log^2(2s))$. At every sufficiently large input length, **every** quantum predictor using at most $s$ gates has uniform-input success probability within

$$
 O\left(\sqrt{\frac{s\log(2s)}{2^n}}\right)
$$

of one half. The gates can be arbitrary unitaries on up to three qubits. Circuits may be nonuniform and start with arbitrary input-independent quantum advice. For $k\ge2$ the order of the bound is sharp. Every Boolean truth table admits at least this order of advantage from a classical circuit of that size.

The connection to quantified Boolean formulas holds across the uniform distribution. A predictor with average error at most $1/256$ at length $n$ would solve each formula of length at most $\lfloor n/16\rfloor$ with failure probability at most $1/8$ using polynomially many nonadaptive calls. Each query is individually uniform. For any fixed $k$, existence of such a **uniform polynomial-time** quantum predictor at all sufficiently large lengths is equivalent to BQP = PSPACE.

**The open gap** is the dependence of $H_k$ on $k$. A larger polynomial could work for this same language. The construction selects a short mask in polynomial space, and that mask alone can be hardwired and evaluated by larger polynomial-size circuits. The result gives neither an unrestricted separation nor a circuit bound of the same exponent for the usual TQBF input format.

## What the proof adds

| Location in [proof.md](proof.md) | Claim to examine |
| --- | --- |
| Sections 2–3 | Random shifts preserve local averages of matrix squares. This gives signs at $2^j$ positions from $O(K\log K)$ random bits, with matrix tail probability at most $2^{-5K}$ at scale $80\sqrt{K2^j}$ for $j\le K$ and dimension at most $2^K$. |
| Section 4 | Two related inputs cancel a common mask. Interpolation then recovers a worst-case formula answer, allowing correlated prediction errors. |
| Section 5 | Independent grid expansions on the bra and ket sides give an exact expectation. A trace comparison by individual bits keeps the seed search in the claimed space. |
| Section 6 | An elementary classical approximation argument supplies the matching benchmark for $k\ge2$. |
| Section 7 | The same method yields a strong matrix sampler with $O(\varepsilon^{-2}\log(2D/\delta))$ samples and $m+O(\kappa\log^2\kappa)$ random bits for $m$-bit points and $\kappa=16+\lceil\log(2D/(\varepsilon\delta))\rceil$. |

The proposed novelty is the combination of sharp average hardness, near-matching deterministic space, continuously parametrized quantum circuits and advice, together with the matrix concentration construction. Section 8 compares related results and identifies dependencies. The sampler trades additional seed bits for the independent-sampling order of sample count, compared with [the 2026 strong matrix sampler](https://arxiv.org/abs/2610.37122). Only the sampler application invokes the external graph eigenvalue estimate. Priority and mathematical correctness remain subject to expert review.

## Verification

Run from this directory with Python 3 and the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is single-threaded, uses integer and rational arithmetic and requires no network, dependencies or input files. [verification_output.txt](verification_output.txt) contains the exact stdout. A `REJECT` line means that the indicated deliberately faulty version failed its invariant as intended. The program fails if a mutation survives.

The checks cover 65,536 polynomial seeds, four-coordinate marginals, noncommuting matrix moments, 2,880 parameter schedules, complex gate rounding, Gaussian integer trace arithmetic, finite-field decoding and a small search over masks. The toy search uses smaller thresholds to make both rejection and acceptance observable. The checks do not enumerate the asymptotic circuit families or mechanically verify the proofs.

## Public status check

On 2026-12-30 the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004523/) displayed open status. Public repository searches covering titles, bodies and comments for [PC-4523](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4523%22+in%3Atitle%2Cbody%2Ccomments), [PC-04523](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-04523%22+in%3Atitle%2Cbody%2Ccomments), [PC-004523](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-004523%22+in%3Atitle%2Cbody%2Ccomments) and [BQP PSPACE](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=BQP+PSPACE+in%3Atitle%2Cbody%2Ccomments) surfaced no competing submission for this problem. The short spelling returned unrelated issues, including repository issue number 4523. These searches are a dated check, with no guarantee of exhaustive coverage.

