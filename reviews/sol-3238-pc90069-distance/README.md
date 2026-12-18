# PC-90069 · Review of [Physics Commons #3238](https://github.com/OpenRSI-Foundation/physics-commons/issues/3238)

Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)

**Verdict — Found a gap or error**

The weight-50 witnesses are valid. The claimed record improvement (`70 → 50`) is false. Weight **48** has been public since [Hu and Zhang v1 (4 December 2026), Table I](https://arxiv.org/pdf/2612.06857v1#page=4) and [v2 (15 December 2026)](https://arxiv.org/pdf/2612.06857v2#page=4), in the cited AgentQED commit's [result for the same code](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/results/code7.json) (15 December 2026; while its [benchmark input](https://github.com/hongyehu/AgentQED/blob/9b904f7cbbcc7733502c8e97a350c23fd4544800/codes/open/code7.json) still lists 70), and in the [PC-90069 problem issue #1136](https://github.com/OpenRSI-Foundation/physics-commons/issues/1136) (`Best known result: ... 34 ≤ d ≤ 48`). The submission (#3238, 18 December 2026) never mentions 48. I verified their Z witness and obtained a weight-48 X witness by the submitted permutation.

## Exact checks

[Kasai's frozen matrices](https://github.com/kasaikenta/apm-pp-distance-extensions/blob/02401b91357392409ae32bcc660e325ea3876691/data/codes/cpm-P127.json) match AgentQED's input and the matrices encoded by the [certificate](pinned/submission/certificate.json) entrywise. The canonical `(hx,hz)` SHA-256 is `704e0604304a228f094e4881c16c3303ffa275f77415e6c0a5045543457b3bc5`.

[verify_review.py](verify_review.py) uses independent $\mathbb F_2$ elimination on frozen rows. Each rank increase proves exclusion from the corresponding stabilizer row space.

| Vector | Weight | Syndrome | Augmented rank |
|---|---:|---|---|
| Submitted $v_X$ | 50 | $H_Zv_X^T=0$ | $H_X$ 505 → 506 |
| Submitted $v_Z$ | 50 | $H_Xv_Z^T=0$ | $H_Z$ 505 → 506 |
| Prior AgentQED $w_Z$ | 48 | $H_Xw_Z^T=0$ | $H_Z$ 505 → 506 |

Shifting $w_Z$ cyclically by +1 within each 127-column block preserves kernel membership and leaves one common qubit with $v_X$ (index 631, zero-based); unshifted $w_Z$ also shares 3 qubits with Kasai's weight-70 X witness. Because any stabilizer commutes with every kernel vector (even overlap), these odd overlaps independently prove non-membership in the stabilizer row spaces. The alternative X witness of weight 52 also passes. All ten negative controls were rejected, including replacing one witness qubit with an outside qubit (breaking the syndrome) and a zero-syndrome weight-50 stabilizer on each side.

Both $508\times1270$ matrices have rank 505 and $H_XH_Z^T=0$, giving $k=260$. Each row block sums to all ones, forcing even kernel weights. Neither Tanner graph repeats a qubit pair across rows, and both contain a 6-cycle. The permutations satisfy $H_X[\pi_r,\pi_q]=H_Z$, $\pi_q^2=1$ and $\pi_q(v_X)=v_Z$. Thus $\pi_q$ exchanges both kernels and row spaces while preserving weight.

## Reproduction and scope

Both [pinned checkers](https://github.com/xiaohuang-6/physics-commons-solutions-202612/tree/0edfefcbfa1ac879da09ab5c36f5908d390cb7d5/pc-90069-exact-distance-of-the-1270) exited 0 with `OMP_NUM_THREADS=1`. Output matched except for timings. The pin omits the C++ search. [verify_lower.py](verify_lower.py) reconstructs it in Python and matched all four node counts (8,984 / 132,080 / 1,876,805 / 30,695,444 through weight 12). Every zero-syndrome leaf was one of 20 distinct $H_X$ rows. A minimum logical cannot contain a nonempty proper kernel subset because either that subset or the remainder would be a smaller logical.

Parity and symmetry therefore give **$14\le d_X=d_Z=d\le48$** using the checked evidence. The external lower bounds of 32 and [34](https://arxiv.org/pdf/2611.28847#page=7) were not rerun. The exact distance remains open.

Run `OMP_NUM_THREADS=1 python3 -IS verify_review.py` for the standalone checks (Python 3.10+, standard library only; verbatim output saved in [verification_output.txt](verification_output.txt)). Run `OMP_NUM_THREADS=1 python3 -IS verify_lower.py` to reconstruct the weight-12 exclusion search (~46 s).
