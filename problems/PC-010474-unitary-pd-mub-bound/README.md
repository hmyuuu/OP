# PC-10474 · Bounded-Degree Limits of the Unitary-Group Positive-Definite Bound for MUBs

Partial result on OpenRSI Physics Commons problem [`PC-10474`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10474) (*Limit of the unitary-group positive-definite bound on mutually unbiased bases*).
Final verifier uses **Python 3.10+ standard library only** — zero external packages, zero floating point, ~1.3 s, ~45 MB peak RSS.

## Headline Result (`partial result`)

Let $`B_{\le k}(d)`$ be the Delsarte infimum over real positive definite polynomials of total degree $\le k$ in $`U, \overline{U}`$ on $U(d)$ with Haar average $1$ and nonpositive values on flat unitaries $\mathcal{H}(d)$.

1. **Theorem A (all $d \ge 2$, $4 \le k \le 7$).** $`B_{\le k}(d) = d + 1`$ for every $d \ge 2$ and every $4 \le k \le 7$. (For $0 \le k \le 3$, the feasible set is empty.) For $d \ge 6$ and **every** complex Hadamard matrix $H \in \mathcal{H}(d)$, the $M \times M$ orbit measure $`\mu_{[H]}`$ is a feasible dual certificate through degree $7$, with zero slack on $`\pi_2 = (2, 0, \dots, 0, -2)`$.
2. **Theorem B ($d = 6$, $4 \le k \le 9$).** For $H = F_6$, $`T_{F_6} \succeq -\frac{1}{6} I`$ on the 131-dimensional space $`E_4^M`$, certified by exact integer Bareiss Schur elimination (`rank = 59`, `nullity = 72`). Hence $`B_{\le 8}(6) = B_{\le 9}(6) = 7`$. We also prove the full exact characteristic polynomial of the normalized operator on $`E_4^M`$.
3. **Exact $H$-dependence witness ($d = 6$).** Exact Eisenstein-integer traces show that $F_6$ and Tao's $M \times M$-inequivalent matrix $S_6$ agree identically on $`\pi_1, \pi_2, \pi_3`$ ($0, -1/6, 1/9$) and separate strictly at weight $8$ ($-19/360$ vs. $-5/72$) and weight $10$ ($-1/30$ vs. $1/36$).

## What Is Not Claimed

- Does **not** settle whether the unrestricted infimum $B(d)$ equals $d + 1$ for every $d \ge 2$ (BDK Conjecture 1.11 remains open).
- Degrees $k \ge 10$ at $d = 6$ and degrees $k \ge 8$ at non-prime-power $d \ge 10$ are not certified here.

## Published vs. New

- **Already published (credited):** Bandeira, Doppelbauer, and Kunisky ([arXiv:2202.13259](https://arxiv.org/abs/2202.13259)) prove $`B_{\le 6}(6) = 7`$ (Theorem 1.10), establish the $M \times M$ orbit dual framework (Lemma 2.8, Definition 3.4, §4.2), and record $N(d) = d + 1$ for prime powers (Proposition 1.3), which with the normalized KMW quartic (Eq. (2), citing Kolountzakis, Matolcsi, and Weiner 2018) gives $B(d) = d + 1$. McNulty and Weigert ([arXiv:2410.23997](https://arxiv.org/abs/2410.23997), §6.11) restate Theorem 1.10 and the open conjecture. Tao ([arXiv:math/0306134](https://arxiv.org/abs/math/0306134)) constructs the order-6 matrix $S_6$.
- **New here:** the all-dimension degree $\le 7$ dual feasibility theorem using only flatness (Theorem A, $4 \le k \le 7$), the exact degree $\le 9$ certificate $`B_{\le 8}(6) = B_{\le 9}(6) = 7`$ and complete 131-dimensional spectrum for $F_6$ (Theorem B), and the exact Eisenstein separation witness between $F_6$ and $S_6$ at weights $8$ and $10$.

## Reproduction

Pure Python 3.10+ standard library only (zero external packages, single-threaded, ~1.3 s, ~45 MB peak RSS):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py
```

Verbatim output is saved in [verification_output.txt](verification_output.txt). Running with `-O` is refused (`exit 1`). Passing `--fail-control` intentionally asserts the rejected bound $`T_{F_6} \succeq -\frac{1}{7} I`$ at $r = 4$ (`exit 1`). Any unrecognized flag exits nonzero.

## Files

- `proof.md` — full proofs of Theorems A and B, degree truncation ($k \le 3$ empty set), exact spectrum, $H$-dependence witness, controls, and open scope
- `verify_all.py` — standalone pure-stdlib exact verifier (polynomials in $`\mathbb{Q}[d]`$, Pieri branching, cyclotomic reduction, Bareiss PSD elimination, exact rank, Eisenstein traces, negative controls)
- `verification_output.txt` — verbatim deterministic output (`SUMMARY: ALL PASS`)
- `log.md` — collaborative derivation, independent cross-model audit, and correction log
- `sources.md` — verified references consulted
- `trace/` — sanitized AI activity traces (`01_solver.jsonl` and `02_referee_verifier.jsonl`) with `trace/README.md`
- `SHA256SUMS` — SHA-256 digests of all entry files except itself
