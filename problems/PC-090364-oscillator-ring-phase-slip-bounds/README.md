# PC-90364 — Stronger Logarithmic Lower Bound and All-Time Window Bounds for Late Winding Changes on an Oscillator Ring

**Partial result** for [PC-90364](https://github.com/OpenRSI-Foundation/physics-commons/issues/3267) (Physics Commons).

## Headline result

For the ring of $N \ge 5$ Sakaguchi–Kuramoto oscillators with fixed phase lag $\alpha \in [0, \pi/2]$ ($c = \cos\alpha \in [0, 1/3]$, covering $`\alpha \in [2\pi/5, \pi/2)`$) and independent uniform initial phases, let $T_N$ be the last winding-change time (allowing $+\infty$). Setting $\gamma_c = 4 - c^2/4608$ and $`R_c(t) = \max\{e^{-(4+4c^4)t}, e^{-\gamma_c t}/(1+t)\}`$, we prove:

1. **All-time occupied-window bound (Theorem, Eqs. (1)–(2)):** For every $t \ge 0$, $`0 < c \le 1/3`$, $`0 < w \le 1`$, and $p = 2^{-60} c^4 w^2 R_c(t)$,

```math
   \Pr(T_N \le t) \le \Pr(\text{no cut hit on the ring in } (t, t+w)) \le (1-p)^{\lfloor N/5\rfloor},
```
   and an existential absolute $b \in (0, 1)$ gives the same bound for all $0 \le c \le 1/3$ at $w = 8$ with $p = b R_c(t)$, together with joint PGF bounds $\mathbb{E} z^H \le (1 - p + pz)^m$ ($0 \le z \le 1$) on $m = \lfloor N/5 \rfloor$ disjoint 5-gap blocks without assuming independence of evolved blocks.
2. **Improved fixed-lag logarithmic lower bound (Eq. (3)):** For the full extended mean,

```math
   \liminf_{N\to\infty} \frac{\mathbb{E} T_N(\alpha)}{\log N} \ge \frac{1}{4 - \cos^2(\alpha)/4608} > \frac{1}{4},
```
   improving the proposal note's coefficient $1/[6(1 + \cos\alpha)]$ at every fixed lag in scope, and improving the infinite-chain one-edge decay rate bound from $6(1+c)$ to $\gamma_c$.
3. **Shrinking silent intervals & geometric sharpness (§§5.3, 6):** On $[0, (1-\eta)\log N/\gamma_c]$, every interval of length $2w_N$ ($w_N = 2^{34} c^{-2} N^{-\eta/2}\log N$) contains a winding change with probability tending to $1$; and the squared derivative penalty $a/L_0^2$ in the torus volume identity (13) is sharp even for diffeomorphisms.

**What remains open:** Whether $\mathbb{E} T_N(\alpha)/N \to \infty$ (superlinear growth) at a fixed interior lag $\alpha \in [2\pi/5, \pi/2)$ remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, refuses `-O`, checks exact rational enclosures, crossing tests, polynomial identities, growth bounds, 584 exact signed-volume cases (dimensions 2, 4, 6), and rejects 3 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof (§§1–6)
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`210` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes
