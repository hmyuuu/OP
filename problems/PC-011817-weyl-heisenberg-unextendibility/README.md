# PC-11817 · Strong Unextendibility of the Global Weyl–Heisenberg Family in All Prime Squares and Seven Dimensions $2q$

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact `partial result` for [PC-11817](https://openrsi.foundation/openrsi-physics/commons/p/PC-011817/) (*Unextendibility of the global Weyl–Heisenberg construction in composite dimensions*). Pure Python standard library; zero external dependencies.

## Headline Result (`partial result`)

Write $\mathcal{B}_d$ for the eigenbases of the global cyclic operators $Z$ and $XZ^j$ ($0 \le j < p$, where $p$ is the smallest prime divisor of $d$) on $\mathbb{C}^d$.

1. **Theorem 1 (all prime squares, analytic).** For **every** prime $p$, no unit vector in $\mathbb{C}^{p^2}$ is unbiased to $\mathcal{B}_{p^2}$. The proof uses a $p$-adic valuation bound on flat length $p$ Fourier transforms over $k[T]/(T^p)$ for odd $p$ (yielding a contradiction with $v(\zeta - 1) = 1/(p(p-1)) < 1/(2(p-1))$ on a four-entry ratio of the $p \times p$ grid), and a direct reality argument for $p = 2$. No computation is required.
2. **Theorem 2 (seven dimensions $d = 2q$, exact finite certificate).** For every prime $q \in \lbrace 3, 5, 7, 11, 13, 17, 19 \rbrace$, no unit vector in $\mathbb{C}^{2q}$ is unbiased to $\mathcal{B}_{2q}$. In particular this proves strong unextendibility for $d = 22, 26, 34, 38$. The proof reduces via characteristic-2 valuation arguments to an exhaustive finite-field support lemma verified over all 199,051 representative blocks (with independent polynomial-determinant and binary-rank cross-checks).
3. **Method limit at $q = 31$.** Section 4 of [proof.md](proof.md) exhibits an explicit length-31 vector over $\mathbb{F}_{2^5}$ with weights $(12, 10)$ (and third weight $28 < 29$ for slopes $l \in \lbrace 1, 2, 4, 8, 16 \rbrace$), violating the auxiliary support bound and showing that a new idea is needed for all $d = 2q$.

Both theorems prove **strong unextendibility**, excluding even a single additional unbiased vector (and therefore any additional orthonormal basis).

## What Is Not Claimed

- Does **not** settle `PC-11817` for all composite dimensions $d$: dimensions such as $d = 18, 20, 21, 24, 28, 30, 33, 35, 42, \ldots$ and $d = 2q$ for $q \ge 23$ remain open.
- The $q = 31$ witness breaks only the auxiliary characteristic-2 support lemma; it gives no extending vector in dimension $62$.
- Does **not** claim priority for the construction $\mathcal{B}_d$ or for the previously reported even composites through $d = 16$ and fixed four-basis cases $d = 9, 15$.

## Published vs. New

- **Already published (credited):** Grassl, McNulty, Mišta, and Paterek ([arXiv:1611.08962](https://arxiv.org/abs/1611.08962), Phys. Rev. A 95, 012118, §V) define $\mathcal{B}_d$ and report strong unextendibility for even composites through $d = 16$ (and separate 3-basis sets for $d = 9, 15$). McNulty and Weigert ([arXiv:2410.23997](https://arxiv.org/abs/2410.23997), §6.10, Conjecture 6.2) report the fixed four-basis cases $d = 9, 15$. Yang et al. ([arXiv:2611.21188](https://arxiv.org/abs/2611.21188)) settle $d = 10$; Damski and Życzkowski ([arXiv:2611.18232](https://arxiv.org/abs/2611.18232)) construct $p+1$ MUBs for $d = pq$; Cárdenes Wuttig and Tindall ([arXiv:2611.06917](https://arxiv.org/abs/2611.06917)) cover $d = 6$; an unrefereed Zenodo preprint ([record 24803795](https://zenodo.org/records/24803795)) treats $d = 6, 15$. Inequivalent unextendible-MUB families appear in Hegde–Mandayam ([arXiv:1508.05892](https://arxiv.org/abs/1508.05892): weak unextendibility, $p^2 - p + 1$ or $p^2 - p + 2$ bases on $\mathbb{Z}_p \times \mathbb{Z}_p$), Szántó ([arXiv:1502.05245](https://arxiv.org/abs/1502.05245): strong unextendibility for Galois MUBs of $p^2 - 1$ bases and $p \equiv 3 \pmod{4}$ sets of $p^2 - p + 2$ bases), and Mandayam et al. ([arXiv:1302.3709](https://arxiv.org/abs/1302.3709): $d/2 + 1$ Pauli-class bases in $d = 4, 8$, some strongly unextendible).
- **New here:** computer-free proof of Theorem 1 for every prime square $d = p^2$ (new for all $p \ge 5$, i.e., $d = 25, 49, 121, \ldots$, and a new computer-free proof for $d = 4, 9$); exact strong unextendibility for $d = 22, 26, 34, 38$; and the explicit $q = 31$ obstruction to the support lemma.

## Reproduction

Python 3.9+ standard library only (zero external packages, single-threaded):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt) (runs in ~9 s, ends in `PASS all checks; both negative controls rejected as expected`). Passing `--fail-control` makes the $q = 17$ overstrong bound $(q-2 \to q-1)$ exit nonzero.

## Files

- `proof.md` — theorems, related-work comparison, complete $p$-adic and characteristic-2 proofs, finite certificate tables, and the $q = 31$ method limit
- `verify_all.py` — standalone stdlib exact verifier (prime-square checks through $p = 23$, qubit lattice, 199,051 characteristic-2 blocks, polynomial determinant & binary rank cross-checks, $q = 31$ witness, 2 negative controls)
- `verification_output.txt` — verbatim output of `OMP_NUM_THREADS=1 python3 -IS -W error verify_all.py`
- `log.md`, `sources.md`, `trace/`, `SHA256SUMS`

## Credits and tools

Derivation and verification code produced with OpenAI Codex (`gpt-6.3-astra`, `xhigh`); independent read-only cross-model audit (including independent C re-verification of all 199,051 blocks and vacuity check against $`\mathbb{F}_9, \mathbb{F}_{25}`$ complete MUB sets) performed with Anthropic Claude Code (Opus 5.5, `xhigh`); packaging and formatting assistance performed with Google Gemini. All verification scripts use only the Python standard library. No Physics Commons checking program exists for `PC-11817`.
