# PC-5143 · Strong Unextendibility of Twelfth-Root $F_6 \otimes F_2$ Five-MUB Families in Dimension 12

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact negative `partial result` for [PC-5143](https://openrsi.foundation/openrsi-physics/commons/p/PC-005143/) (*Maximum number of mutually unbiased bases in dimension twelve*). Pure Python standard library; zero external dependencies.

## Headline Result (`partial result`)

1. **Strong unextendibility of all 576 quintuples.** After normalizing $w_0 = 1$, up to scalar phases and character multiplication, there are exactly 576 five-MUB quintuples $\lbrace I, A(w_0), A(w_1), A(w_2), A(w_3) \rbrace$ formed by twelfth-root diagonal phasings of $F_6 \otimes F_2$ (every triangle representative uses sixth roots only). **No single unit vector in $\mathbb{C}^{12}$**—with arbitrary complex entries—is unbiased to any of these 576 quintuples.
2. **Six-parameter matched-pair unitary deformations.** Under affine row permutations, re-anchoring, complex conjugation, and scalar/character quotients, the 576 quintuples partition into two disjoint orbits of size 288 (representatives A and B). Every column of every basis has entry ratio $\pm 1$ on six matched row pairs. Applying any independent $2 \times 2$ unitaries fixing $(1,1)$ on those six pairs keeps five valid MUBs and preserves strong unextendibility. This strictly contains the one-parameter $\theta$-family in [arXiv:2609.40311, §I.A, Eq. (S.1.3)](https://arxiv.org/abs/2609.40311).
3. **Direct integer certificate for the $\theta$-family.** Alongside the modular-rank proof (`rank12.py`, $p = 31$ and $p = 7$, exact 18-dimensional $\mathbb{Z}[\zeta]$ kernel at $s = 0$), `obstruction12.json` provides a redundant 434-term integer identity over $\mathbb{Z}[\zeta]$ requiring no modular inference.

This proves that the numerical search suggested as a first step on the `PC-5143` page (optimizing for a sixth basis unbiased to the known five) cannot succeed, even for a single vector.

## What Is Not Claimed

- Does **not** improve or bound the unrestricted maximum $N(12)$: $5 \le N(12) \le 13$ remains open.
- Does **not** exclude five-MUB families outside twelfth-root diagonal phasings of $F_6 \otimes F_2$ (and their six-parameter matched-pair rotations).
- Does **not** claim priority for the five-MUB construction, its $\theta$-family, or the finite-ansatz 5,136 / 3,840 counts and 5-basis ansatz ceiling.

## Published vs. New

- **Already published (credited):** the five-MUB construction and one-parameter $\theta$-family ([Cárdenes Wuttig and Tindall, arXiv:2609.40311](https://arxiv.org/abs/2609.40311), Eqs. 8–10 and §I.A Eq. S.1.3); the 5,136 twelfth-root / 3,840 sixth-root counts and five-basis ceiling inside those finite ansätze ([QArena MUB board](https://qarena.ai/b/mub)); and $5 \le N(12) \le 13$.
- **New here:** exact exclusion of **arbitrary** complex unbiased vectors against all 576 quintuples and all six independent row-pair rotations; the graph/orbit classification (428 classes, 702 edges, 576 triangles, 0 four-cliques, orbits `[288, 288]`); and the 434-term integer certificate for the published $\theta$-family.

## Reproduction

Pure Python 3.10+ standard library, single-threaded:

```sh
OMP_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt) (ends in `PASS`). All entry scripts insert their own directory into `sys.path` so isolated mode (`-I` / `-IS`) runs cleanly.

Optional deterministic reconstruction of `obstruction12.json` from scratch:

```sh
OMP_NUM_THREADS=1 python3 -IS -W error rebuild_obstruction.py
```

## Files

- `proof.md` — theorem statement, published-vs-new breakdown, complete proof, and reproduction notes
- `verify_all.py` — standalone exact verifier, positive soundness control, and 8 negative controls (`--rebuild` optional)
- `verification_output.txt` — verbatim output of `OMP_NUM_THREADS=1 python3 -IS -W error verify_all.py`
- `check_witness.py` — exact cyclotomic verification of `d12.json` modulo $\Phi_6$ / $\Phi_{12}$
- `witnesses.py` — generator for the dimension-12 phased Fourier witness (`d12.json`)
- `enumerate12.py` — exhaustive twelfth-root bent-vector search, triangle graph, and two-orbit coverage
- `linear.py` — sparse modular Gaussian elimination and kernel restriction
- `rank12.py` — linearized moment system, exact 18-dimensional $s=0$ kernel check, and modular rank bound
- `check_obstruction.py` — direct $\mathbb{Z}[\zeta]$ replay of `obstruction12.json`
- `rebuild_obstruction.py` — deterministic rational reconstruction of `obstruction12.json`
- `d12.json` — dimension-12 five-MUB witness (exponents of $e^{i\pi/3}$, $I$ implicit)
- `obstruction12.json` — 434-term integer identity certificate (167-bit scale $N$)
- `log.md`, `sources.md`, `trace/`, `SHA256SUMS`

## Credits and tools

Research, enumeration, and exact verification code produced with OpenAI Codex (`gpt-6.3-astra`, `xhigh`); independent read-only cross-model audit performed with Anthropic Claude Code (Opus 5.5, `xhigh`); standalone `PC-5143` repackaging and formatting assistance performed with Google Gemini. All verification scripts use only the Python standard library. No Physics Commons checking program exists for `PC-5143`.
