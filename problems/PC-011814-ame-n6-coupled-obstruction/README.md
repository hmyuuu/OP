# PC-11814 · Sharp Coupled Binary–Ternary Obstructions for AME(n, 6), Eight-Qutrit 66/70, and Stabilizer AME(15, 3)

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact `partial result` for [PC-11814](https://openrsi.foundation/openrsi-physics/commons/p/PC-011814/) (*Existence of absolutely maximally entangled states of more than five six-level parties*). Standalone Python 3.10+ standard library verifier with an embedded C++17 census accelerator (optional `--pure-python`).

## Headline Result (`partial result`)

Split each six-level site into a bit and a trit with a common qutrit seed state and bit-controlled qutrit Pauli operators:

1. **Exact coupled-family maxima (`56/70` at $n = 8$, `200/252` at $n = 10$).** Under the characteristic-3 coefficient hypothesis of §1 (covering uniform bit probabilities with arbitrary root-of-unity phases, allowing arbitrary interference between branches), **both** the additive-control family (arbitrary qutrit seed) and the stabilizer-seed family (arbitrary nonlinear Pauli controls) attain at most **56/70** good four-sets on $n = 8$ and **200/252** good five-sets on $n = 10$, with explicit attaining witnesses, and contain **no** $\mathrm{AME}(n, 6)$ for any even $n \ge 8$.
2. **Odd-length stabilizer-seed exclusion & stabilizer $\mathrm{AME}(15, 3)$.** In the stabilizer-seed family, no odd-length $\mathrm{AME}(n, 6)$ exists for any $n \ge 11$ (even with arbitrary complex phases for uniform bits). The key finite result is an exhaustive exact proof that **no stabilizer $\mathrm{AME}(15, 3)$ exists** (and more generally no $\mathrm{AME}(15, 3)$ fixed by five independent qutrit Paulis supported on any ten-set, §7.4), verified across 90,339 normalized lifts in six $\mathrm{GL}(3,3)$ orbits. The 11-site stabilizer step uses Danielsen's published classification.
3. **Total purity defect `41` vs. product bound `58`.** The explicit $n = 8$ witness has total four-party purity defect $\Delta_6 = 41$, strictly below the sharp minimum $\Delta_6 \ge 58$ over all products of an eight-qubit and an eight-qutrit state (even after arbitrary site-local unitaries).
4. **Arbitrary-amplitude quantitative bounds & odd lengths.** At $n = 8$, additive control with **arbitrary complex coefficients and arbitrary seed** forces at least four cuts with defect $\ge 1/1343$ (flat-modulus nonlinear control: $\ge 1/1088$). Additive control also fails for **arbitrary complex coefficients and arbitrary seed** at $n = 13, 17, 21$, and all odd $n \ge 25$.
5. **Unrestricted eight-qutrit maximum `66/70`.** Any unrestricted eight-qutrit pure state has at most **66/70** maximally mixed four-sets (closing the interval `66 ≤ Q ≤ 68` in Gupta et al., Eq. (41), and generalizing Dahbi's stabilizer optimum in Proposition 3).

## What Is Not Claimed

- Leaves **unrestricted** $\mathrm{AME}(8, 6)$, $\mathrm{AME}(10, 6)$, nonstabilizer $\mathrm{AME}(15, 3)$, and the full $n \ge 6$ existence list open.
- Neither a common controlled seed nor the characteristic-3 coefficient condition is a normal form for arbitrary complex states.
- The 11-site stabilizer exclusion cites Danielsen's external computer classification (`arXiv:1106.2428`, §VI).

## Published vs. New

- **Already published (credited):** **Steinberg and Gühne** ([arXiv:2210.13475](https://arxiv.org/abs/2210.13475), v1 pp. 3 and 5) define the marginal condition and pose the $n > 5$ question; **Huber, Eltschka, Siewert, and Gühne** ([arXiv:1708.06298](https://arxiv.org/abs/1708.06298)) supply the all-antisymmetric shadow inequalities; **Danielsen** ([arXiv:1106.2428](https://arxiv.org/abs/1106.2428), §VI) rules out Hermitian self-dual additive $(11, 3^{11}, 6)$ codes over $\mathbb{F}_9$; **Zhang, Ning, Shi, and Zhang** ([arXiv:2411.12208](https://arxiv.org/abs/2411.12208)) give the binary $T_4$ graph; **Zhang, Han, and Zhang** ([arXiv:2608.13907](https://arxiv.org/abs/2608.13907), §4.2, Lemma 4.7, Thm. 4.9) supply the ten-site covering framework and binary witness; **Dahbi** ([arXiv:2605.05167](https://arxiv.org/abs/2605.05167), Props. 3–4) proves the stabilizer eight-qutrit optimum `66` ($p_4 \le 33/35$) and product count `56`; **Hontarenko and Życzkowski** ([arXiv:2610.17170](https://arxiv.org/abs/2610.17170), App. E Eq. (77)) illustrate the controlled-seed scope; **Pandya** ([arXiv:2612.00509](https://arxiv.org/abs/2612.00509), §III.A, §IV Eqs. (5)–(7), Table III, App. C) establishes the even $N$ single-branch condition and flags $\mathrm{AME}(15,3)$ open; **Gupta et al.** ([arXiv:2612.03319](https://arxiv.org/abs/2612.03319), Eq. (41)) attain 66 and leave `66 ≤ Q ≤ 68` open.
- **New here:** exact coupled-family maxima `56/70` and `200/252` and even $n \ge 8$ exclusions allowing arbitrary branch interference; the odd-length stabilizer-seed exclusions for $n \ge 11$ including exhaustive nonexistence of stabilizer $\mathrm{AME}(15, 3)$ and its 5-stabilizer Lie-algebra extension (§7.4); the $\Delta_6 = 41$ witness vs. product bound `58`; quantitative bounds `1/1343` and `1/1088` and odd-length additive-control exclusions ($13, 17, 21, \ge 25$); and the **unrestricted** eight-qutrit upper bound `66/70`.

## Reproduction

Python 3.10+ standard library and a C++17 compiler (Clang or GCC), single-threaded (~30 s, ~62 MB Python RSS / ~118 MB peak during C++17 compile):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). Default mode cross-checks the first lift of every orbit against the independent pure-Python implementation; `--pure-python` runs the entire 15-site sweep in Python (~6 h, ~0.25 s per lift). Built-in controls verify the six-site wheel product (`20/20`), edge deletion (`12/20`), moving one control target (`50/70`, total `127/2`), even-size parity cancellation at bias `1/3`, and relaxing the 15-qutrit deep threshold from `7` to `6`.

## Files

- `proof.md` — full proofs: group-algebra descent, dimension/parity & ten-site lemmas, eight-qutrit/product shadow bounds, quantitative arbitrary-amplitude bounds, exact witnesses, odd-length & 15-qutrit stabilizer/Lie-algebra obstructions, unrestricted $d=6$ checks, and ten-site counting appendix
- `verify_all.py` — standalone exact verifier with embedded C++17 census accelerator and `--pure-python` reference path
- `verification_output.txt` — verbatim output of `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py`
- `log.md`, `sources.md`, `trace/`, `SHA256SUMS`

## Credits and tools

Derivation and standalone exact verifier produced with OpenAI Codex (`gpt-6.3-astra`, `xhigh`); independent read-only cross-model audit (rebuilding the full $6^8$ state and $n=10$ block purities, independent C++ census over 542,034 codes and 6 $\mathrm{GL}(3,3)$ orbits, 8 mutation tests, Danielsen §VI verification, and 31 s byte-identical replay) performed with Anthropic Claude Code (Opus 5.5, `xhigh`); packaging and GFM formatting assistance performed with Google Gemini. No Physics Commons checking program exists for `PC-11814`.
