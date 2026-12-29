# PC-15486 · Quantum queries on the directed square grid

**Partial Result** · [Proof](proof.md) · [Verifier](verify_all.py) · [Recorded output](verification_output.txt)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

For bounded-error quantum connectivity on an $n$ by $n$ directed grid,
the proof gives
$$
 Q(n)=\Omega\!\left(\frac{n^{3/2}}{(\log n)^{3/4}}\right).
$$
This replaces the fixed power loss in the
[earlier Boolean bound, Corollary 1](https://arxiv.org/pdf/2007.03402#page=10)
with a logarithmic loss. It holds even with at most one successful
entrance to a nonbranching middle region. The unrestricted question of
a polynomial speedup over quadratic queries remains open.

* **Method limit.** The bound is sharp for nonnegative adversaries on
  ORs of prefix-count tests with total strip area $O(n^2)$ and lengths
  at most $2n$. This includes variable widths and shared literals.
* **Other outputs.** Computing every reachability bit on the central
  antidiagonal takes $\Omega(n^2/(\log n)^{3/2})$ queries. For the
  single optimum, maximum cost $O((\log n)^{3/2})$ suffices to force
  $\Omega(n^{3/2})$ queries.
* **Restricted speedup.** Under the two-cut promise in §8 with at most
  $p$ entrances, quantum and classical randomized queries are
  $\Theta(n\sqrt p)$ and $\Theta(np)$ respectively for
  $1\le p\le c_0 n/(\log_2(2n))^{3/2}$.

## Reproduce

Use Python 3.10 or later. The verifier runs single-threaded with the
standard library, uses no network or input files, and writes only to
standard output.

~~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~~

The second command should exit successfully without output. The
checks use integers, rational numbers and outward-rounded square-root
intervals. They compare direct and recursive adversary forms, solve
small grids by dynamic programming, check tree probes and simulate
the search iterations. Eight negative controls must fail at their
designated assertions and print `REJECT`. The finite checks supplement
the mathematical proof.

## Public record check

On 2026-12-29 UTC the [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015486/) displayed **Open** and gave 2026-12-19 as its last check. Searches of [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) across open and closed issues and pull requests, including titles, bodies and comments, returned no matches for [PC-15486](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-15486%22+in%3Atitle%2Cbody%2Ccomments&type=issues), [PC-015486](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-015486%22+in%3Atitle%2Cbody%2Ccomments&type=issues), [PC-0015486](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-0015486%22+in%3Atitle%2Cbody%2Ccomments&type=issues) or “directed square grid”. These searches cover indexed records at the time of checking and cannot establish priority.
