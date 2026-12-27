# PC-90307 · Two inequivalent state-exclusion bounds

**Local challenge draft for CHAL-0019.** The [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090307/) identifies a semidefinite program (SDP) with a weighted optimization. Its own full-rank noisy trine gives incompatible answers.

| Example | SDP value $R=-\ln\kappa$ | Weighted value $W$ |
|---|---:|---:|
| Card's noisy trine at noise $1/20$ | $\ln20$ | $\le(2/3)\ln39$ |
| Independent qubit triple below | $\ln5$ | $\ln3$ |

The first gap is at least 0.55335 nats. The comparison uses exact inequalities. The open question asks for a general formula for the asymptotic exclusion exponent. This audit leaves that question and the validity of the SDP converse intact.

## Reproduce

Run the following in the delivery directory. Python 3.9 or later with its standard library suffices. No network, solver, local data or random seed is needed.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_challenge.py
```

Compare the printed lines with [verification_output.txt](verification_output.txt). The [verifier](verify_challenge.py) checks the matrix certificates and scalar inequalities using rational arithmetic. For the trine it stores the off-diagonal entry as a rational coefficient of $\sqrt3$. Only the displayed logarithms use floating point. The arguments covering every possible weight vector and every feasible operator are in [challenge.md](challenge.md) and below.

## Independent example with both optima known

Take $\rho_1=\mathrm{diag}(a,b)$ and $\rho_2=\mathrm{diag}(b,a)$ for $a=9/10$, $b=1/10$. Let $\rho_3$ have both diagonal entries $1/2$ and both off-diagonal entries $1/5$. Its eigenvalues are $3/10$ and $7/10$. This ensemble has no common eigenbasis.

Since $bI$ is feasible and each diagonal entry of any feasible $Y$ is at most $b$, the SDP gives $\kappa=2b=1/5$.

For any weights, try $\omega=\rho_1$ and $\omega=\rho_2$. Their mutual max-relative entropies are $\ln9$, and both divergences to $\rho_3$ are at most $\ln3$ because $3\rho_3\succeq aI$. The smaller of the two objective values is at most their average, bounded by $`(s_1+s_2)\ln9/2+s_3\ln3=\ln3`$.

For the reverse inequality take $s=(1/2,1/2,0)$. For arbitrary Hermitian trace-one $\omega$ put $x=\omega_{11}$ and $`\lambda_j=\exp D_{\max}(\omega\|\rho_j)`$. Both ratios are at least one by trace. If $x$ is outside $[b,a]$, one ratio is at least $a/b=9$ by a diagonal entry. Inside this interval,

```math
\lambda_1\lambda_2\ge\frac{(1-x)x}{b^2}\ge\frac{ab}{b^2}=9,
\qquad x(1-x)-ab=(x-b)(a-x)\ge0.
```

Thus the weighted infimum for these weights is at least $\ln3$, proving $W=\ln3$ exactly. The proof covers nonpositive $\omega$ as well.

## Files and review

[challenge.md](challenge.md) contains the issue draft. [sources.md](sources.md) locates the card, the two primary PDFs and the duplicate checks. [log.md](log.md) records the audit and its limits. The draft uses the ambiguity category because the card prescribes incompatible values for one named bound. Both papers contain the faulty equality. No priority or freeze-date violation is alleged.

Nothing has been posted. Publication terms and optional credit permissions remain unchecked for the contributor. The audit log is a selected record, and no private session export is packaged.
