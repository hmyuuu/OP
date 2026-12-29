# PC-004586 · Partial Result

**A two-body fermionic scatterer with a controlled first encounter correction**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

One mobile fermion interacts with $N$ singly occupied dimers in a time-independent Hamiltonian. A thin layer mixes configurations, and a pair potential changes the action between visits. The [proof](proof.md) derives a periodic-ray trace formula and a short-time form factor from the energy spectrum. For $D=2^N$ and integer $9\le m\le\sqrt N/5$, in the joint limit of Eq. (6),

$$
K(m)=2m/D-2m^2/D^2+O(D^{-7/3}).
$$

The main estimate is Eq. (16). It bounds histories missed by independent configuration phases, including a family for which unsigned counting would obscure the first correction. Only one- and two-body couplings occur.

**Scope.** The classical return process is a mixing ray-splitting shift. The form factor uses smooth time bins centered at return harmonics. The comparison with the identically smoothed orthogonal benchmark through the quadratic term uses $m\to\infty$ in the stated range. A smooth fermionic mean-field flow and fixed positive fractions of the Heisenberg time remain open.

## Reproduce

Run with Python 3.10 or later, with no packages or network access.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Compare directly with [the recorded stdout](verification_output.txt) using

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The [verifier](verify_all.py) uses integers and exact fractions on one thread. It checks reflection identities, small signed path sums, all labeled undirected cycles at periods 9 and 10, exceptional maps at period 9 up to the stated symmetries, and finite error bounds. Ten deliberately false variants must fail. The small path checks use a radix larger than the tested period. The general estimates and limiting argument are proved in the manuscript.

## Public record

On 2026-12-30 (UTC+8), the [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-004586/) listed PC-4586 as open, subject to expert review, with a last check dated 2026-12-01.

Searches of the [official repository](https://github.com/OpenRSI-Foundation/physics-commons) covered open and closed issues and pull requests, including titles, bodies and comments. They returned no matches for [PC-4586](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-4586%22+in%3Atitle%2Cbody%2Ccomments&type=issues), [PC-04586](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-04586%22+in%3Atitle%2Cbody%2Ccomments&type=issues), [PC-004586](https://github.com/search?q=repo%3AOpenRSI-Foundation%2Fphysics-commons+%22PC-004586%22+in%3Atitle%2Cbody%2Ccomments&type=issues), or the phrases “Many-body semiclassical trace formula” and “interacting fermionic quantum chaos”. This check can miss unindexed or differently described work and cannot establish priority.
