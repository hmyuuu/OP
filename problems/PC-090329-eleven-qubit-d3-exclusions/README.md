# PC-90329 · Exact Structural Exclusions at Dimension 33 and $K_{\mathrm{CWS}} \le 40$ for Eleven-Qubit Distance-Three Codes

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

Exact `partial result` for [PC-90329](https://openrsi.foundation/openrsi-physics/commons/p/PC-090329/) (*Does an eleven-qubit distance-three quantum error-correcting code of dimension thirty-three exist?*, proposal [#3037](https://github.com/OpenRSI-Foundation/physics-commons/issues/3037)). Pure Python 3.10+ standard library; zero external dependencies or numerical solvers.

## Headline Result (`partial result`)

Let $C$ be any eleven-qubit distance-three code `((11, K, 3))_2` with no purity, stabilizer, or CWS assumption:

1. **No Pauli checks of weight 1–4 for $K \ge 33$ (impure codes included).** Every nonidentity Pauli acting as a scalar on $C$ has weight at least **5**; quantitatively $A_3 + A_4 \le 742/747 < 1$ (and $A_2 \le 51/19 < 3$).
2. **At most two independent Pauli checks for $K \ge 33$ (impure codes included).** Equivalently, every stabilizer code containing $C$ has dimension at least **512**, and any CWS code with $K \ge 33$ must have a classical word set of affine dimension at least **9**.
3. **No nine distinct Pauli translates of a common 4D stabilizer code.** An exhaustive binary packing enumeration (slice size 18: 2,658 leaves / 5 isometry classes / 76,915 matchings / 38 direction sets / 0 completions; slice size 20: 24 leaves / 1 class / 27,792 matchings / 0 direction sets / 0 completions) rules out nine translates of any 4D stabilizer code (and hence any $> 32$-dim union of translates of any stabilizer code of dimension $\ge 4$).
4. **Exact bound $K_{\mathrm{CWS}} \le 40$.** An exact parity argument (§1.1) excludes $K_{\mathrm{CWS}} = 41$ (`342 ≤ 246` contradiction), and the pure bound excludes $K_{\mathrm{CWS}} \ge 42$. This holds for **all** CWS codes (pure or impure, standard form or not).
5. **Sharp rank-32 witness & endpoint recovery.** Section 4 constructs an explicit `((11, 32, 3))_2` stabilizer code with six independent checks (including $I^{\otimes 7}X^{\otimes 4}$), 529/529 KL checks, 91 weight-3 logical Paulis, and eight translates of a 4D stabilizer code, showing the threshold $K = 32$ is sharp. Equations (2)–(3) also give a short analytic recovery of $K \le 42$ and $K_{\mathrm{pure}} \le 41$.

## What Is Not Claimed

- Does **not** decide whether an unrestricted `((11, 33, 3))_2` code exists or determine $`K_{\max}^{(2)}(11, 3) \in \{32, \dots, 42\}`$.
- Arbitrary CWS word sets of affine dimension 9–11 (with $K \le 40$) and general nonadditive codes remain open.

## Published vs. New

- **Already published (credited):** **Calderbank, Rains, Shor, and Sloane** ([quant-ph/9608006](https://arxiv.org/abs/quant-ph/9608006)) establish the GF(4) stabilizer framework and the optimal `[[11, 5, 3]]_2` stabilizer code ($K = 32$); **Rigby, Olivier, and Jarvis** ([arXiv:1907.04537](https://arxiv.org/abs/1907.04537)) review the CWS setting (introduced by Cross, Smith, Smolin, and Zeng) and perform a heuristic PLS scan across all 45,144 eleven-vertex graph classes (finding no $K \ge 33$); **E. M. Rains** ([quant-ph/9611001](https://arxiv.org/abs/quant-ph/9611001)) introduces the quantum shadow enumerator and spin-flip nonnegativity ($f \ge 0$); **Anglès Munné and Huber** ([arXiv:2603.19901](https://arxiv.org/abs/2603.19901), Table 1 and Eq. (40)) prove the rational Terwilliger SDP bounds $K \le 42$ unrestricted and $K_{\mathrm{pure}} \le 41$ pure; **Östergård, Baicheva, and Kolev** (*IEEE Trans. Inf. Theory* 45 (1999), [72.html](https://users.aalto.fi/~pat/72.html)) provide classical binary code tables used for exploration only (the verifier takes no external tables).
- **New here:** the impure-code shadow inequality (2) excluding weight 1–4 checks ($A_3 + A_4 \le 742/747$), the impurity-free proof of at most two independent Pauli checks for $K \ge 33$, the exhaustive exclusion of nine Pauli translates of any 4D stabilizer code, the rigorous non-heuristic proof of $K_{\mathrm{CWS}} \le 40$, and the short analytic recovery of $K \le 42$ / $K_{\mathrm{pure}} \le 41$.

## Reproduction

Python 3.10+ standard library only (zero external packages, single-threaded, ~18 s, ~22 MB peak RSS):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). Running with `-O` is refused. Built-in controls verify that `u = 1/8` passes the rank-42 scalar inequality, the 6-check witness with an undetected error is rejected, the affine-dim-7 size-9 clique control passes, and the two-triple / four-pair matching controls are recovered.

## Files

- `proof.md` — full proofs: impure shadow inequality & weight-1–4 exclusion, $K_{\mathrm{CWS}} \le 40$ parity bound, at-most-2-checks proof (including 3-qubit parity split), 9-translate binary packing reduction & enumeration, sharp rank-32 witness, and remaining gap
- `verify_all.py` — standalone pure-stdlib exact verifier (integers, bit sets, rational arithmetic)
- `verification_output.txt` — verbatim output of `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -IS -W error verify_all.py`
- `log.md`, `sources.md`, `trace/`, `SHA256SUMS`

## Credits and tools

Derivation and standalone pure-stdlib verifier produced with OpenAI Codex (`gpt-6.3-astra`, `xhigh`); independent read-only cross-model audit (re-deriving Parts 1, 2, and 4 with zero hidden purity assumptions, testing 3,224 random graph states, independently confirming dim-7 SAT/cliques and dim-8 `m = 18` isometry classes — with dim-8 stage-2 completion reviewed by hand and positive controls rather than independent SAT recomputation — plus 18.4 s byte-identical replay) performed with Anthropic Claude Code (Opus 5.5, `xhigh`); packaging and GFM formatting assistance performed with Google Gemini. No Physics Commons checking program exists for `PC-90329`.
