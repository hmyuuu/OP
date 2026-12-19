# Review of Physics Commons [#3287](https://github.com/OpenRSI-Foundation/physics-commons/issues/3287) (PC-7280)

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

**Submission:** "An entangled mixed state with a 15-label local model for every finite sequence of instruments" by DelicateNorman (X. Zhang, Z. Cui).
**Pinned materials:** [`DelicateNorman/pc-281-pentagon` at `f9a323bc`](https://github.com/DelicateNorman/pc-281-pentagon/tree/f9a323bc58a308ca440eab1bb053a2c298c798dc).
**Line numbers** below refer to [`submission/proof.md`](https://github.com/DelicateNorman/pc-281-pentagon/blob/f9a323bc58a308ca440eab1bb053a2c298c798dc/submission/proof.md) at that commit.

## Verdict: **Confirmed correct**

The fixed two-qubit Werner state at $v=37/100$ is mixed and entangled, yet one uniform prior on 15 labels reproduces every finite single-copy transcript with causal local responses. This gives a negative answer to [PC-7280](https://openrsi.foundation/openrsi-physics/commons/p/PC-007280/) and refutes [Barrett's Hypothesis 2](https://arxiv.org/pdf/quant-ph/0107045#page=4) in its individual-copy setting (§I p. 1 and §IV p. 4). The decisive step is that **any parent point chosen so far can be refined for every next instrument**.

## 1. Pinned integrity and reproduction (`OMP_NUM_THREADS=1`)

All 10 files at commit `f9a323bc58a308ca440eab1bb053a2c298c798dc` (archive SHA-256 `6fc2e0920c739dab2eb4498c66f1b1499736f9a1b995a61da5d14b0865975390`; Git tree OIDs `submission`: `3d9cc56899c2dfedf65c91ba863f925e01e4031f`, `trace`: `ca2a7d6043e6908ca4930d9b551d5dacd3eb9268`, `.`: `6a100e9db3339cf949b4866e1f0b50f223fa61c0`) passed Git blob/tree and SHA-256 verification.

| Pinned file | SHA-256 | Role |
|---|---|---|
| `submission/proof.md` | `74e4e991c1c8836b175b41b7a0889e9c6037d981558968d0f33bd99d84c3e276` | Audited proof |
| `submission/certify.py` | `6f2bc877d82635ca567e1f42ecfb7b2bf008f405d7bab1ad5a1404a3eac7faab` | Replayed |
| `submission/trees.py` | `ffcba249eaf31f82d5e5a975f78f8a4930a692bdc7b31bde777fa60ec43734d6` | Replayed |
| `submission/recompute.py` | `2871497d39082443f19e449e6eccfc8b58bf6b075d99a7286687aecb380074d9` | Replayed |
| `check_output.txt` | `6c583a266bfb2cb3760c2745a45212a82b051b8d471e36cefeaef216ca26ce80` | Exact 579-byte match ([local copy](pinned_check_output.txt)) |

Running `certify.py`, `trees.py`, and `recompute.py` in README order on Python 3.12.14 (authors used 3.12.3) with [requirements.txt](requirements.txt) reproduced all 579 bytes of `check_output.txt` verbatim.

## 2. Mathematical checks

**Witness and instruments · L10–21, 29–47, 160 · (1)–(4)**

The state has eigenvalues $211/400, 63/400$ with multiplicities 1 and 3. Partial transposition gives $-11/400, 137/400$ with the same multiplicities, excluding separability.

After prefix map $\Phi$, the next instrument has completely positive outcome maps $J_i$ with trace-preserving sum. Thus $\sum_i \Phi^\ast J_i^\ast(I) = \Phi^\ast(I)$ gives (2), including private memory and multiple Kraus operators. Zero effects have zero descendants. Rank-one parents force identical Bloch coordinates for positive children. Normalizing $(\Phi \otimes \Psi)(\rho)$ retains the disturbance. Each conditional prediction is a ratio of prefix probabilities with positive denominator. The singlet Pauli expansion gives (3).

**Pentagon · L51–89 · (5)–(7)**

Doubled angles order the normals $0,3,1,4,2$, hence neighbors $j\pm 2$. Positive edge lengths from (6) and projection increments with signs $-,-,+,+$ make all adjacent intersections feasible, even with negative bounds. Their normal cones cover the plane.

Since $1+tx \ge 3/8$, completing the square proves convexity. Jensen gives $h_j(u) \le \sum_i p_i h_j(u_i)$. Intersections depend linearly on adjacent bounds, so the averaged vertices enclose the parent polygon. Reusing barycentric weights in each child proves $K(u) \subseteq \sum_i p_i K(u_i)$, including boundary points. Reversal fails for the equal split of zero into $\pm\hat y$, where support along $z_0$ grows from `0.0732` to `0.8442`.

**Disk certificate · L116–156 · (6), (10)**

I recovered the $+4tdexw$ term from both rotations and verified all 15 coefficient enclosures and the quadratic tests. The first gap is at least $9271/100132500$.

Independently, write each unshifted Bernstein coefficient as $a(x) + \sqrt{5}\thinspace c(x)$. Squaring verifies $|m-\sqrt{5}| < \epsilon$ for $m=2.23606797749979$, $\epsilon=10^{-14}$. Each rational lower bound $a + mc - \epsilon\sum_k |c_k| - 1/3000$ for the coefficient minus $1/3000$ has positive endpoints and zero Sturm roots on $[-1,1]$. The Bernstein weights therefore give $F > 1/3000$ including the rim and $x = \pm 1$. Each denominator is at most $13/8$, giving a second gap above $64/823875$.

**Causality · L39–47, 94–111 · (4), (8), (9)**

Fifth-root sums give mean one and zero mixed moment. The plane projections sum to $2I$, giving moment $-bu/3$. By (6)–(8), $P_\lambda > 0$ and $\sum_i p_i P_{\lambda,i} = P_\lambda$ for the **same parent** under every setting. Alice's ratios telescope to $a P_\lambda$. Bob's instrument on his hidden state gives $c(1 + (3v/b) n_\lambda \cdot w)$, including $v=0$. Averaging their product recovers (3) at every depth.

This establishes [time ordering](https://arxiv.org/pdf/1308.0477#page=5) (Def. 2, (27)–(29)) with private randomness, local feedback and stopping. Unreachable histories admit normalized defaults. Fixed filter successes reweight the prior independently of future inputs. Coarse successes mix fine records. For (9), independent sign cancellations realize all seven clipped-cube vertices in singular-vector frames.

**Continuous outcomes · L162–174**

For standard Borel records and separable memory, the trace law dominates each Choi entry. Countable positivity tests and monotone diagonal sums give a positive trace-one density almost everywhere. Refining partition ratios give jointly measurable versions. Bounded vertices integrate, the first feasible triangle is measurable, and likelihood ratios telescope without conditioning on individual null records.

## 3. Independent verification and mutation controls

The standalone script [verify_review.py](verify_review.py) requires no checkout of the reviewed repository and produces [verification_output.txt](verification_output.txt) (ending in `PASS: all checks completed`):

| Section in [verify_review.py](verify_review.py) | Observed result |
|---|---|
| Exact state, moments, disk, Sturm & table mutations | Eigenvalues, 5th-root moments, $F > 1/3000$ (second gap $> 64/823875$), all 15 table `+1` mutations, cross-term sign reversal, $b=1.111$ at $x=0.9$, and $j\pm 1$ ordering rejected |
| Geometry and causal checks | 441 lifts and a 512-step path passed; reverse inclusion rejected (`0.8442 > 0.0732`); future-dependent parent missed per-label normalization by `0.01` |
| Adaptive instruments | Forward updates in both orders matched `70,756` prefix pairs across $v \in \lbrace 0.37, 0, 0.33333333, 0.3656 \rbrace$ within $1.67\times 10^{-16}$; dropping a bit flip with unchanged POVM shifted a later joint prefix by `0.315`; shifted Bob labels failed (`0.0844364`) |
| Continuous outcomes | 64- and 128-node quadratures matched analytic semicircle event probability $1/4 - 0.37(0.8)/(2\pi)$ (`0.202890136845`, max feedback error `1.67e-16`) |
| Optional `--pinned-dir` mutations | All 5 in-memory mutations against the pinned scripts failed at the intended assertions (`certify.py:39`, `certify.py:40`, `trees.py:53`, `trees.py:105`, `recompute.py:40`) |

The analytic proof establishes arbitrary finite depth; the simulations test implementations. Scope notes and literature checks are in [sources.md](sources.md).

## 4. Reproduce

Standalone (checks all independent derivations, Sturm bounds, 70,756 adaptive pairs, and continuous-outcome quadrature):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -IB verify_review.py > verification_output.txt
```

With a local checkout of `DelicateNorman/pc-281-pentagon` at `f9a323bc58a308ca440eab1bb053a2c298c798dc` (also verifies all 10 SHA-256 digests, replays `certify.py`/`trees.py`/`recompute.py` against [pinned_check_output.txt](pinned_check_output.txt), and runs the 5 in-memory mutation tests):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 -IB verify_review.py --pinned-dir /path/to/pc-281-pentagon
```
