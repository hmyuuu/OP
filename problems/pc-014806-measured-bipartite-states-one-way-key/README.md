# PC-14806 · Which measured bipartite states support positive one-way secret key?

**Partial Result.** For every integer $N\ge2$ there are rational two-qubit prepare-and-measure data for which the fully optimized one-way Devetak–Winter certificate is zero at every length below $N$ and positive at $N$. The two trusted POVMs are fixed across the family. The table and prescribed Alice marginal take $O(\log N)$ bits. One version allows a continuum of compatible states, including a positive definite state. A single encoder works uniformly over that entire set.

This proves the unbounded-preprocessing alternative stated on the card. It excludes a dimension-only cutoff and even a cutoff polynomial in the explicit bit length. **A general terminating decision procedure for explicit rational or algebraic inputs remains open.** The undecidability result in Section 8 concerns inputs presented by approximation programs.

[Proof and references](proof.md) include the construction, the converse for all shorter encoders, the optimized rate near onset and the dated search of Physics Commons. A [related abstract-channel preprint](https://aixiv.online/abs/2612.09943) inspired the approach. Only its abstract was accessible. The proof here derives the bounds independently and addresses the measured-source compatibility constraints.

## Reproduce

Run with Python 3.10 or newer from this directory. The verifier uses only the standard library.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) checks algebraic inequalities for the full parameter range, physical identities, exact rational instances through $N=2^{64}$, and direct entropy intervals for $N=2,3,4,5$. Six corrupted controls must be rejected. [verification_output.txt](verification_output.txt) contains the successful run's stdout. For a separate intentional failure append `--bad-certificate` to the command. It must exit with status 1.

## Sole contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
