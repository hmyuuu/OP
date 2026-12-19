# PC-11614 · Generic Strong Unextendibility in the Affine Fourier Families of Order Ten

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact `partial result` for [PC-11614](https://openrsi.foundation/openrsi-physics/commons/p/PC-011614/) (*Can a pair from the affine Fourier families extend to four mutually unbiased bases in dimension ten?*). Pure Python standard library; zero external dependencies.

## Headline Result (`partial result`)

Let $d = (1, d_1, d_2, d_3, d_4)$, $D = \mathrm{diag}(d)$, and $H(D)$ be the affine Fourier Hadamard matrix in dimension 10. Call a ray *common* if it is unbiased to both $I$ and $H(D)$.

1. **Generic nonextension for $H(D)$ and $H(D)^T$.** Outside the zero set of a nonzero rational-coefficient polynomial of degree at most $2^{50}$ (hence for Haar almost every phase choice and all algebraically independent phases), **no two common rays are mutually unbiased**. Consequently the maximum number of pairwise MUBs containing $(I, H(D))$—or $(I, H(D)^T)$—is exactly **3**, and every third basis is strongly unextendible.
2. **All 46 subfamilies with multiplicity at most 3.** The same generic theorem holds within every diagonal-equality partition of positions into classes of size at most 3 (6 orbits of sizes 1, 10, 10, 10, 5, 10), including the 1-parameter curves of multiplicities `(3, 2)` (at most $2^{47}$ algebraic exceptional values each). The complete complex fibre is certified via Varchenko's hyperplane-arrangement Euler-characteristic bound (42,180 simple roots for generic $D$) and **242,866,492 exact integer overlap tests** across six complex boxes.
3. **Generic unique third basis.** For the first four orbit patterns (`01234`, `00123`, `00012`, `00112`), every common ray belongs to a unique third basis (local counts: 120, 180, 148, 156).
4. **Sharpness (Hausdorff dimension 3).** Near $D = I$, the set of unit phases admitting two mutually unbiased common rays has real Hausdorff dimension exactly **3** (certified via opposite-sign box faces and implicit-function analysis). Existence of two such rays is only a necessary condition for four bases.

## What Is Not Claimed

- Does **not** settle the existential question for every parameter $D$: a proper algebraic exceptional set (nonempty for the two-ray condition) remains open, and partition type `(4, 1)` is not excluded generically (the `00001` arrangement contains a balanced weight-zero dense edge of 8 forms and rank 7).
- Does **not** claim four bases exist anywhere or bound $N(10)$.

## Published vs. New

- **Already published (credited):** Yang, Liu, Li, and Deng ([arXiv:2611.21188](https://arxiv.org/abs/2611.21188), Theorems A–B and §4) exclude product triples and the undeformed Fourier pair $(I, F_{10})$, note by compactness an open neighborhood of $(I, F_{10})$ admits no four MUBs, and pose the affine extension problem; Sun ([arXiv:2610.12180](https://arxiv.org/abs/2610.12180), §4 and Cor. 6.2) introduces the logarithmic potential $\Phi_H$ (Varchenko's master function), critical-algebra identity, Varchenko $|\chi|$ framework, and clock/skew third basis; OpenAI Codex ([*Local classification of mutually unbiased triples at the Fourier pair in dimension ten*](https://projectdiderot.com/papers/231ef5d0-16c0-41fc-98a8-73852d03267d), Diderot preprint `OA:231ef5d0`, `2026-12-13`) gives a local classification near $D = I$ excluding four bases on an explicit small neighborhood.
- **New here:** exact verification of Varchenko's weight condition for $H(D)$ and all five multiplicity $\le 3$ subfamilies (`42,180`, `42,000`, `41,220`, `41,820`, `41,660`, `40,880`); complete certification of the complex fibres (removing 70 excluded restricted orbits, i.e., 1,400 nonphysical solutions, per row); generic nonextension for $H(D)$, $H(D)^T$, and all 46 subfamilies with explicit $2^{50}$ / $2^{47}$ degree bounds; generic uniqueness of the third basis; and the dimension-3 sharpness theorem for the two-ray condition.

## Reproduction

Python 3.12+ standard library only (zero external packages, single-threaded, ~5–7 min, ~58 MB RAM):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). Optional `--generic` checks only the generic `01234` row; `--control` exits `1` at the failed contraction assertion (`root certificate failed`). Running with `-O` is refused.

## Files

- `proof.md` — theorem statements, relation to earlier work, hyperplane-arrangement completeness, integer root/overlap bounds, constructibility transfer, uniqueness, sharpness proof, and limitations
- `verify_all.py` — standalone stdlib exact verifier (2.2 MB including embedded integer seeds)
- `verification_output.txt` — verbatim output of `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py`
- `log.md`, `sources.md`, `trace/`, `SHA256SUMS`

## Credits and tools

Derivation, continuation search, and standalone exact verifier produced with OpenAI Codex (`gpt-6.3-astra`, `xhigh`); independent read-only cross-model audit (recomputing all $2^{20}$ ranks over $\mathbb{F}_p$, checking Varchenko's conditions, 60-digit sharpness check, and full 242.9M-test replay) performed with Anthropic Claude Code (Opus 5.5, `xhigh`); packaging and GFM formatting assistance performed with Google Gemini. All verification scripts use only the Python standard library. No Physics Commons checking program exists for `PC-11614`.
