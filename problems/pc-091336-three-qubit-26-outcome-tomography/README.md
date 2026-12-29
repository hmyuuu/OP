# PC-91336 (OP-0053 / #11386): A rank-one measurement with 26 outcomes that identifies every pure state of three qubits

- **Status:** Full Solution (**Yes** — 26 outcomes suffice, and $25 \le n_1(8) \le 26$).
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Summary
- **Theorem 1 (Full Solution: Yes):** Explicitly constructs 26 nonzero vectors $a_1,\dots,a_{26} \in \mathbb{Z}[i]^8$ (13 pairs $\{a, J\bar{a}\}$) together with an exact $28\times 27$ matrix $Y$ over $\mathbb{Z}[i]$ ($X = YY^* \succeq 0$, $\kappa = 256$) certifying that $F(Q) = \kappa\sum_j (a_j^* Q a_j)^2 + 2\,\mathrm{tr}(X C_2(Q))$ is strictly positive definite on $\mathrm{Herm}(8)$ (all 64 leading principal minors $>0$ and exact $LDL^T$ over $\mathbb{Q}$). Hence $\phi_j = S^{-1/2}a_j$ is a 26-outcome rank-one POVM that identifies every pure state of three qubits.
- **Theorem A (Lower bound):** For every even $d \ge 4$, $n_1(d) \ge 4d - 3 - 2\alpha(d-2)$, giving $n_1(8) \ge 25$ (so $25 \le n_1(8) \le 26$).

## Reproducibility
```bash
python3 -I -B verify_all.py
```
