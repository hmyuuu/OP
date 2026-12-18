# PC-90252 · Exact Algebraic Family and Certified Radius-0.008 Local Minimum

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact orthonormal bases in $\mathbb{C}^6$ ($k = 4$, `easy_d6_k4`). Cross-references proposal [#2439](https://github.com/OpenRSI-Foundation/physics-commons/issues/2439), accepted lower bound [#2719](https://github.com/OpenRSI-Foundation/physics-commons/issues/2719), and our separate global lower bound [#3294](https://github.com/OpenRSI-Foundation/physics-commons/issues/3294) ($\mu(6,4) > 1/\sqrt{6} + 2^{-8\cdot 10^{47}}$).

## Headline Result (`partial result`, no strict record below `0.421535`)

```math
c = \frac{1 + \sqrt{33}}{16} = 0.42153516540862679124066321676368308238876652862392\ldots
```

1. **Exact algebraic circle family + 4th basis.** Constructs a continuous 1-parameter algebraic family of exact unitary triples $(G_1, G_2, G_3)$ with $G_1 G_2 G_3 = I$ (90 entries of modulus $c$, 18 of modulus $(1-c)/\sqrt{3}$) and, at $\phi = 0$, an explicit exact 4th orthonormal basis $H$ unbiased to $I$ (unitarity error `0`, 108 entries of modulus $1/\sqrt{6}$). See [proof.md](proof.md).
2. **Exact quantitative local-minimum theorem.** For $0 < d \le 1/125 = 0.008$ in the unitary distance defined in [proof.md §2](proof.md), the triple alone obeys
   

```math
\mu(U_1, U_2, U_3)^2 > c^2 + \frac{d^2}{1000}.
```

   The proof uses a normal-space quadratic form, degree-8 integer Bernstein positivity on $60\times 60$ matrices, and floored integer Schur complements over $\mathbb{Q}(\sqrt{3}, \sqrt{11})$. Any quadruple with coherence strictly below $c$ must keep every triple outside this closed radius-`0.008` neighborhood of the family.
3. **Explains `#2439`'s L3 barrier.** Exact rational arithmetic ([align_l3.py](align_l3.py)) verifies that the polar-corrected three bases of `#2439`'s `L3_challenger.json` (`0.4215351654088613`) lie within $d < 2.4 \times 10^{-6}$ of this family, well inside the proven $0.008$ basin.
4. **Separation from Raynal–Lü–Englert (`arXiv:1103.1025`).** [literature.md](literature.md) proves the minimax optimum inside the RLE family equals $c$ (distinct from RLE's average-squared-distance optimum, which gives coherence $\ge 0.4256$), gives an exact $E$-certificate ($E_1 E_2 E_3 = -I$), and records a conditional phase obstruction.

## What Is Not Claimed

- Does **not** beat the strict cutoff `0.421535` (the exact value $c$ exceeds `0.421535` by $\approx 1.65408627 \times 10^{-7}$).
- Does **not** prove global optimality or determine the exact value of $\mu(6,4)$.
- The two required auxiliary instances (`med_d10_k4`, `hard_d12_k6`) in [orbit_reference.json](orbit_reference.json) are copied unchanged from `#2439`'s `L3_challenger.json`.
- The 59,300 numerical search trials summarized in [experiments/results.txt](experiments/results.txt) are observational context only and make no global-optimality claim.

## Reproduction

**Pure Python standard library (zero external packages, Python 3.10+):**

```sh
OMP_NUM_THREADS=1 python3 -IS exact_local.py
OMP_NUM_THREADS=1 python3 -IS exact_phase.py
OMP_NUM_THREADS=1 python3 -IS exact_tube.py
OMP_NUM_THREADS=1 python3 -IS align_l3.py
```

**Full decimal + exact proof + negative-control verifier (requires `mpmath`):**

```sh
OMP_NUM_THREADS=1 python3 -I verify_all.py --proof
```

Verbatim output is saved in [verification_output.txt](verification_output.txt) (ends in `PASS` and rejects all 7 negative controls, including the sharpened `11/32` inflated-quadratic shift at $k=0$ and end-to-end JSON file checks for duplicate keys and `NaN`). Running `verify_all.py --require-record` exits `1` (`strict cutoff not beaten`).

To optionally add `--official` (runs `#2439`'s unchanged `check.py --mpmath --tol 1e-14`), install NumPy and clone `radiatus-generis/approx-mub-coherence` at commit `7890cdfa42bc554f8d438a0cc832273fa0311e89` into `approx-mub-coherence/`. Verbatim output of that `--official` check is saved in [official_check_output.txt](official_check_output.txt).

## Files

- `proof.md` — exact family, 4th basis $H$, quantitative local-minimum theorem ($0 < d \le 1/125$), and phase-restriction proof
- `literature.md` — Raynal–Lü–Englert minimax proof, $E$-certificate, and conditional phase obstruction
- `exact_local.py`, `exact_phase.py`, `exact_tube.py`, `align_l3.py` — pure-stdlib exact integer/rational verifiers
- `verify_all.py` — 50/90-digit `mpmath` + `--proof` + negative-control verifier (`--official` optional)
- `make_reference.py` — regenerates `orbit_reference.json` (74 significant digits on $d=6$)
- `orbit_reference.json` — serialized algebraic reference quadruple (auxiliaries unchanged from L3)
- `inputs/L3_challenger.json` — pinned `#2439` L3 input (SHA-256 `f7b8a718...9d8e`)
- `verification_output.txt` — verbatim output of `verify_all.py --proof` (`PASS`)
- `official_check_output.txt` — verbatim output of `verify_all.py --official` against pinned `7890cdf` (`PASS`)
- `experiments/results.txt` — summary of 59,300 exploratory search trials (observational)
- `sources.md` — primary source checks
- `log.md` — chronological work log including independent cross-model audit and pre-staging polish
- `trace/` — allowlist-sanitized timestamped AI trajectory (`trace.jsonl`, `README.md`)
- `SHA256SUMS` — SHA-256 manifest
