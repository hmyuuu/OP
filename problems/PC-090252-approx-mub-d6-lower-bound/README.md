# PC-90252 · Certified Lower Bound Above the Welch Floor in Dimension Six

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact orthonormal bases in $\mathbb{C}^6$ ($k = 4$, `easy_d6_k4`). Builds on proposal [#2439](https://github.com/OpenRSI-Foundation/physics-commons/issues/2439) and accepted lower bound [#2719](https://github.com/OpenRSI-Foundation/physics-commons/issues/2719).

## Headline Result (`partial result`)

$$\mu(6,4) > \frac{1}{\sqrt{6}} + 2^{-8\cdot 10^{47}}$$

- Improves the exponent in [#2719](https://github.com/OpenRSI-Foundation/physics-commons/issues/2719) ($2^{-10^{67}}$) by a factor of **$1.25\times 10^{19}$** (using strong unextendibility of three MUBs plus one extra unit vector from Cárdenes Wuttig–Tindall, [arXiv:2611.06917v1](https://arxiv.org/pdf/2611.06917v1#page=34)).
- A simpler route skipping the column-permutation multiplicity argument ($K = 1$, coarse volume) gives $\mu(6,4) > 1/\sqrt{6} + 2^{-10^{52}}$, still improving on `#2719`.
- Using only the no-quartet conclusion of Theorem 3 gives $\mu(6,4) > 1/\sqrt{6} + 2^{-8\cdot 10^{69}}$ (vs. `#2719`'s $2^{-10^{92}}$).

| Bound | Using strong unextendibility | Quartet-only |
| :--- | :---: | :---: |
| Prior [#2719](https://github.com/OpenRSI-Foundation/physics-commons/issues/2719) | $1/\sqrt{6} + 2^{-10^{67}}$ | $1/\sqrt{6} + 2^{-10^{92}}$ |
| This work | **$1/\sqrt{6} + 2^{-8\cdot 10^{47}}$** | **$1/\sqrt{6} + 2^{-8\cdot 10^{69}}$** |

## What Is Not Claimed

- Does **not** determine the exact value of $\mu(6,4)$.
- Does **not** improve the numerical upper-bound benchmark `0.421535` from `#2439`.
- Both gaps remain astronomically small compared with the numerical gap ($\approx 0.0133$).
- External computer-assisted certificates in `arXiv:2611.06917v1` are cited as literature inputs and were not replayed.
- Applies to exact orthonormal bases in $U(6)^4$ (the numerical $10^{-12}$ tolerance in `#2439` is not used to widen the domain).

## Reproduction

Standard library only (Python 3.10+):

```sh
OMP_NUM_THREADS=1 python3 -IS verify_all.py
```

Negative controls (each must exit `1`):

```sh
OMP_NUM_THREADS=1 python3 -IS verify_all.py --control support
OMP_NUM_THREADS=1 python3 -IS verify_all.py --control overclaim
OMP_NUM_THREADS=1 python3 -IS verify_all.py --control multiplicity
```

## Files

- `proof.md` — full derivation (50→42 phase reduction, transfer constant, perturbed critical-value lemma, multiplicity argument)
- `verify_all.py` — exact integer/rational verification of residual supports, volumes, symmetry counts, and final exponent inequalities
- `verification_output.txt` — verbatim output of `verify_all.py` (`PASS`)
- `sources.md` — primary source checks and version history
- `log.md` — chronological work log including independent cross-model audit corrections
- `trace/` — allowlist-sanitized timestamped AI trajectory (`trace.jsonl`, `README.md`)
- `SHA256SUMS` — SHA-256 manifest
