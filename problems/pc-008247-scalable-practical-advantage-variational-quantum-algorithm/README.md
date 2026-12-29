# When can a classical solver recover a cluster of good QAOA outputs?

**Partial Result · [PC-8247 / PC-008247](https://openrsi.foundation/openrsi-physics/commons/p/PC-008247/) · Scalable practical advantage for a variational quantum algorithm**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main finding

The quantum approximate optimization algorithm (QAOA) can spread its probability over exponentially many useful bit strings. Even if each string is individually too rare to find by estimating its probability, **a classical solver can sometimes recover the same quality of answer from the distribution of individual bits or small groups of bits**. The key question is how far the classical solver can stray from an unknown center while still meeting the output requirement.

Let a trained circuit land within $r$ bit errors of some unknown center with probability at least $\eta$. Suppose a public repair routine, possibly the identity, achieves the required score on every string within $R$ errors. Both solvers must return a scored assignment at that same threshold and confidence. The [proof](proof.md) gives three results.

| Circuit and assumptions | Consequence |
|---|---|
| One QAOA layer, polynomially bounded integer cost, $1\le r\le n/2$, $R\ge\lfloor(1+\epsilon)r\rfloor$ for fixed $0<\epsilon\le1$ | For inverse-polynomial $\eta$, a classical solver needs polynomial work given efficient evaluation and repair. It searches without access to the trained angles. For constant mass, extensive radius and bounded cost range, linear query complexity is tight in the regime of §3.3. |
| Fixed number of layers on explicit integer costs of bounded arity and occurrence with polynomial range | With inverse-polynomial mass the same radius $R=r$ suffices for polynomial-time recovery given efficient repair. If the output bits split into $a$ groups with independent bits within each group, independent draws from the one-bit marginals hit the ball with probability at least $\eta^a/a$. |
| One layer with a general value oracle, $r=n/4$ | For every prescribed sublinear increase in radius there are instances with at least that much extra room where polynomially many classical queries have negligible average success. A two-setting quantum optimizer finds an optimum in $n^{o(1)}$ shots at fixed confidence. This direction uses an artificial oracle. |

For one layer the algorithm pins randomly selected coordinates and searches for high-probability patterns there. One such pattern can suppress contributions from far-away strings. The solver uses conditional one-bit probabilities to round a candidate, repairs it and verifies the cost. For local circuits, exchanging groups of bits between independent copies gives the stronger exact-radius result.

## Relevance and limits

Sections 3–4 give the classical work bounds, a sufficient repair criterion for positive one-in-three SAT, and a treatment of parity-reduced assignments at two mixer angles. The promises must be justified for any proposed benchmark. We do not claim they hold on the random instances or at the depths of [the enhanced SAT solver study](https://www.nature.com/articles/s43588-026-01007-8).

Sections 5–10 separate query complexity at matched success requirements. The finite certificate gives quantum success at least $2/3$ with fewer than $2^{101}$ total coherent and scoring calls, versus classical average success below $2^{-84}$ with up to $2^{112}$ queries, even at a more permissive score. Those are mathematical bounds at enormous sizes. No efficient implementation of the oracle is given. The optimizer compares two measured losses, and a nonadaptive portfolio could also use both settings. The construction does not establish that training itself creates an advantage.

**The practical question remains open.** The results identify classical competitors and a limitation of general simulation arguments. A practical claim still needs a useful explicit family, realistic circuit and error costs, and a comparison with the best applicable classical methods. Section 1 distinguishes the contributions from earlier work on [sparse outputs](https://arxiv.org/abs/1310.6749), [near-symmetric optimization](https://arxiv.org/abs/2411.04979) and [QAOA oracle separations](https://arxiv.org/abs/2612.17208).

## Reproduction

Use Python 3.10 or later. The [verifier](verify_all.py) uses the standard library, one thread, no network, no random trials, and only integers and exact rational arithmetic for the calculations.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Expected stdout is in [verification_output.txt](verification_output.txt). A successful run exits zero. The 13 lines beginning with `REJECT` are intentional negative controls. Each must fail at its designated check. An unexpected acceptance, a different failure, or a failed positive check stops the run.

The verifier enumerates small circuit amplitudes and marginal estimators, checks independent rounding and cyclic exchange, and verifies the full finite query certificate by sparse interpolation, a recurrence and bounds on the remaining orders. It never constructs the enormous oracle table. See §10 for the inequalities connecting the arithmetic checks to the query comparison. The asymptotic proofs require mathematical review.

## Public status check

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-008247/) was open. Searches of the public [issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [pull requests](https://github.com/OpenRSI-Foundation/physics-commons/pulls) across titles, bodies and comments found no matches for `PC-8247`, `PC-008247`, `PC-0008247` or the exact card title. Search coverage is limited to indexed records.
