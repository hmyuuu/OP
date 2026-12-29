# PC-6797 · Bounded Laplacian counts in a stadium

**Partial Result** · [Live card PC-006797](https://openrsi.foundation/openrsi-physics/commons/p/PC-006797/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What is proved

For almost every fixed $t\in[1,2]$, simultaneously for all $a>0$, the
Dirichlet stadium has infinitely many closed windows $[n^2-a,n^2+a]$
with count at most $K_1\max(1,a)$, including multiplicities. The same
conclusion holds on a dense $G_\delta$. The proof gives a uniform local
average over **any** parameter interval $I$ for all sufficiently large $n$
and $0<a\le\sqrt n$,

$$
 \int_I C_t(n,a)\,dt
 \le K\max(1,a)\left(|I|+\frac{1+\log n}{n}\right).
$$

The error term makes it possible to control exceptional parameters beyond
Lebesgue measure. For every $\beta\ge0$ the set where the original question
fails for some $a$ has zero Hausdorff measure for the gauge
$r(\log(1/r))^\beta$. Along $n_k=2^{3^k}$ the proof gives a bounded count
on at least half of the indices in lower density outside a set of zero
measure for each such gauge, with a constant depending on the gauge and width.

**Open boundary.** A zero-measure set for all these gauges may contain
individual points. The proof gives no answer for an arbitrary prescribed
$t$, including $1$ or $2$, and constructs no counterexample. It does not
supply numerical values for the asymptotic constants. The fixed-parameter
question remains open.

## What changes in the argument

[The original speed argument, §4](https://arxiv.org/pdf/0807.0666) controls
counts on subsets where individual eigenvalues move fast enough. A different
argument handles the slow alternative for the eigenfunction conclusion.
[The later dichotomy, Proposition 2.1](https://arxiv.org/pdf/2606.02426)
makes the distinction explicit.

Here the source of a resolvent is placed at a variable cross-section in
the straight part. Each transverse channel is averaged at its own complex
length scale. The sum below threshold has an integrable leading term and
a logarithmic error. Above threshold the channel amplitudes decay over the
distance from the cap. An observation estimate makes these bounds control
the full spectral count. Both reflection sectors enter the calculation.

[The proof](proof.md) also describes the limiting parameter-averaged count
on the shifted energy axis $s=E-n^2$. Every subsequential limit consists of
one copy of each graph $s=k^2/t^2$ plus a density bounded above and bounded
away from zero. A consequence is a deterministic subsequence along which,
for almost every $t$, shrinking windows about each fixed rectangle level
eventually contain one simple eigenvalue whose eigenfunction approaches
the corresponding rectangle mode in norm. There is also an absolute positive
half-width for which almost every stadium has infinitely many empty windows
about $n^2$.

## Dependencies and public record

The live card matched the provided statement on 2026-12-30 in Taipei.
Searches of the public Physics Commons tracker in titles, bodies and comments
returned no matching issue for [PC-6797](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-6797%22),
[PC-006797](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-006797%22)
or [PC-0006797](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0006797%22).
These searches cannot establish priority.

The argument builds on the [complex-parameter paper](https://arxiv.org/abs/2609.36501)
and the public [PC-7256 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/9442)
on rectangle concentration. The latter is marked AI-checked. The proof
links its pinned modules and credits the observation, junction and guide
arguments. The main count estimate and exceptional-set result use §§2–4 and
Appendix A. The sharper results additionally use §§5–8 and Appendices B–C,
including the threshold guide lemma and standard semiclassical propagation
and transverse reflection. These are analytic arguments for expert review.

## Reproduction

Run in this directory with Python 3.9 or later.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
~~~

[The verifier](verify_all.py) uses integer and rational arithmetic, including
integer square-root enclosures. It has no network, external data, child
processes or worker threads. It runs ten check suites and requires thirteen
deliberate mutations to fail at specified checks. [Recorded stdout](verification_output.txt)
includes three certified low-energy counts obtained by domain comparison.
The verifier checks finite parts of the argument. It cannot certify
compactness, PDE propagation, or an assertion about infinitely many windows.

