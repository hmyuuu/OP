# PC-5142 · Two Incident Butson Transitions and Four-Column Obstruction in Dimension Ten

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact `partial result` for [PC-5142](https://openrsi.foundation/openrsi-physics/commons/p/PC-005142/) (*Maximum number of mutually unbiased bases in dimension ten*). Standalone Python 3.10+ standard library verifier with an embedded single-threaded C++17 sweep kernel (optional `--python-only`).

## Headline Result (`partial result`)

Call a pair of mutually unbiased bases $(A, B)$ of $\mathbb{C}^{10}$ *admissible* if all cross ratios of $`U = \sqrt{10}A^\ast B`$ either have **odd order** or lie in $\mu_{4\cdot 101^e}$ for some $e \ge 0$ (or more generally $\mu_{4\cdot 101^e m}$ when all prime divisors of $m$ exceed an absolute bound $L$).

1. **Matching theorem & strong unextendibility.** In any set of at least four MUBs of $\mathbb{C}^{10}$, the admissible pairs form a **matching**: no two admissible pairs share a basis. Allowing **independent rephasing** of the two transitions (leaving nine arbitrary relative phases), every triple containing two incident admissible pairs reduces to either the unique nonproduct quaternary triple (36 third bases for matrix 3, 1 for matrix 9) or one of the two known fifth-root product triples (2 third bases for class 11), with 0 mixed or other cases across **966,483** double-coset alignments. Exact characteristic-zero rank certificates modulo 101 (`1256/1256` for the quaternary triple; `535/535` for each fifth-root triple) show none of these triples admits **even one further unbiased complex vector**.
2. **Odd-order collapse & valuation lifting.** Any complex Hadamard matrix of order 10 over odd roots of unity collapses after dephasing to fifth roots (§1). A valuation-domination and coupled-Jacobian (`171/171`) argument lifts the finite $\mathbb{F}_{101}$ classification to all $4\cdot 101^e$ orders (§4) and, via a compactness argument, to $4\cdot 101^e m$ for all prime divisors of $m$ exceeding an absolute bound $L$ (§8).
3. **Sharp four-column and continuous $D(u,v)$ obstruction.** For the non-Fourier pair $(I, H_3/\sqrt{10})$, four columns of a monomial image of $H_3/\sqrt{10}$ can be unbiased to the pair (two exact frames found across 1,380 alignments), but **no fifth orthogonal complex vector** is unbiased to both bases (`441/441` mod 101; drop-one control `729/784`). A two-parameter Hadamard family $D(u,v)$ through $H_3$ preserves the first four columns, yielding explicit non-Butson exclusions outside the affine Fourier families (e.g., $u = (3+4i)/5$, $v = 1$).

## What Is Not Claimed

- Does **not** determine $N(10)$ or exclude an unrestricted quartet lacking two incident admissible pairs (nor a quartet with only one admissible pair or two disjoint ones).
- Does **not** make the absolute bound $L$ in §8 explicit, and does **not** prove $D(u,v)$ lies outside the known $D_{10}^{(3)}$ family (it likely lies inside it).
- Does **not** claim priority for the simultaneous-normalization quaternary triple, its simultaneous KTZ 2025 counts, or strong unextendibility of the simultaneous Best–Kharaghani triple (an unavailable web note with a title addressing that triple appeared in search snippets and was not opened).

## Published vs. New

- **Already published (credited):** **Kharaghani, Tayfeh-Rezaie, and Zaitsev** (2025 preprint, [regular-quat-2025-f-1.pdf](https://www.cs.uleth.ca/~hadi/research/regular-quat-2025-f-1.pdf), Table 4 and Appendix B) already classify the simultaneous-normalization quaternary counts (36 and 1, under 0-based numbering and row convention) and exhibit the same quaternary triple; **Best and Kharaghani** ([arXiv:1209.4315](https://arxiv.org/abs/1209.4315), Table 1 and Theorem 3) give the simultaneous quaternary triple and show at most two mutually unbiased quaternary Hadamard matrices of order $2k$ for odd $k$. **Lampio, Szöllősi, and Östergård** ([arXiv:1204.5164](https://arxiv.org/abs/1204.5164)) and **Lampio, Östergård, and Szöllősi** ([arXiv:1707.02287](https://arxiv.org/abs/1707.02287)) classify $BH(10,4)$ and $BH(10,5)$ (with matrix numbers 1–10 in the Aalto catalogue; note matrix 9 is in Aalto class 7, and $`H_3 = D_{10}^{(3)}(1,1,1)`$). **Yang, Liu, Li, and Deng** ([arXiv:2611.21188](https://arxiv.org/abs/2611.21188), Theorems A–B, §§2.1–2.2, and §2.6) cover the product triples (including the two fifth-root cases) and the undeformed Fourier pair; **Sun** ([arXiv:2610.12180](https://arxiv.org/abs/2610.12180), Thm. 6.1) gives the Fourier factorization. The Zauner triples from LSÖ's $G_{10}$ family lie outside the two-incident-Butson hypothesis (their transitions from $I$ contain a $5\times 5$ Fourier block and a $-1$ cross ratio).
- **New here:** independent rephasing of both transitions (nine arbitrary relative phases), the general odd-order collapse to fifth roots, the mixed fourth/fifth-root exclusion and $4\cdot 101^e$ / $4\cdot 101^e m$ lifting theorems, an independent exact characteristic-zero strong-unextendibility certificate for the quaternary triple (`1256/1256`) and resulting matching theorem, and the sharp four-column and $D(u,v)$ nonextension obstruction (`441/441`).

## Reproduction

Python 3.10+ standard library and a C++17 compiler (Clang or GCC), single-threaded (~3–5 min, ~129 MB peak RSS):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). Optional `--python-only` runs the slower pure-Python reference loop for the full sweep. Running with `-O` is refused (`Assertions must be enabled`). Built-in controls verify that shifting one row phase by $i$ preserves orthogonality while breaking unbiasedness, dropping one column of either four-column frame gives rank `729/784`, and dropping the last basis in the quaternary certificate gives rank `824/1256`.

## Files

- `proof.md` — full proofs: odd-order collapse, catalogue completeness, projective rank test & identity alignments, valuation lifting, counting & separation, strong-unextendibility certificates, four-column & $D(u,v)$ obstruction, and general family/order consequences
- `verify_all.py` — standalone exact verifier with embedded catalogue data and C++17 single-threaded sweep kernel
- `verification_output.txt` — verbatim output of `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py`
- `log.md`, `sources.md`, `trace/`, `SHA256SUMS`

## Credits and tools

Derivation and standalone exact verifier produced with OpenAI Codex (`gpt-6.3-astra`, `xhigh`); independent read-only cross-model audit (rebuilding rank tests at primes 13, 41, 61, 1009 and characteristic-zero SVD, re-deriving Jacobian rank 171, verifying $D(u,v)$ on 200 random points, running 3 mutation tests, full 161 s byte-identical replay, and literature audit) performed with Anthropic Claude Code (Opus 5.5, `xhigh`); packaging and GFM formatting assistance performed with Google Gemini. No Physics Commons checking program exists for `PC-5142`.
