# OP-0028 · Can a zero-energy flat band return?

**Research assessment — ready to propose.** [Huang and Stubbs, Section 5, p. 17](https://arxiv.org/pdf/2608.31147v1#page=17) leave open whether the standard first-harmonic graphene model can recover an exactly flat zero-energy band at any nonzero same-sublattice coupling. Their result restricts possible returns to isolated values for each fixed simple real magic parameter. The 21 December 2026 searches found no Physics Commons duplicate or subsequent resolution.

## Review package

| File | Purpose |
|---|---|
| [proposal.md](proposal.md) | Issue title on the first line, followed by the twelve [New problem] fields. |
| [sources.md](sources.md) | Primary PDF locations, scope of theorems, literature checks and duplicate-search results. |
| [log.md](log.md) | Redacted activity record, search details and snapshot fingerprints. |
| [verify_all.py](verify_all.py) | Offline Python 3 standard-library check of the local obstruction, draft and negative controls. |
| [verification_output.txt](verification_output.txt) | Unedited standard output of the successful default run. |

The `audit/` directory holds local research evidence, including downloaded public records. It is unnecessary for replaying the checker. Keep it separate from any public materials. No issue was filed. The proposer’s name, affiliation, publication confirmation and credit consent remain for the person submitting. The activity log is a summary of work performed. No full session export or public materials URL was created.

## Replay

From this directory, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
```

The default command checks the adjacent draft and performs 12 rejection tests in memory. It exits 0 only if the positive cases pass and every bad input is rejected for the expected reason. For a byte comparison in a shell that supports process substitution, run

```sh
cmp verification_output.txt <(python3 -I -B -S verify_all.py)
```

Use `--math-only` to run the file by itself without the draft. Use `--proposal PATH` to check another copy of this draft. The format checks guard the local, unconfirmed version and selected formulas. They are intentionally specific to this proposal. Two examples that must each exit 1 are

```sh
python3 -I -B -S verify_all.py --inject coefficient
python3 -I -B -S verify_all.py --inject momentum
```

## What is verified

The program reconstructs the Taylor calculation in [Huang and Stubbs, pp. 15–16](https://arxiv.org/pdf/2608.31147v1#page=16). Write $X=Kz$, $Y=K\bar z$, $u=U/K$, $v=V$, $q=Kp$, $t=\varepsilon\alpha_\star/2$ and $b=\beta/K^3$. Here $p$ is the first chiral zero-mode component normalized to have linear term $z$. The wave with index $\ell$ has exponent $i(X\omega^{-\ell}+Y\omega^\ell)/2$. Summing the three phases keeps a monomial $X^mY^n$ precisely when $\ell$'s phase weight $a-m+n$ is divisible by three, with $a=1$ for $u$ and $a=0$ for $v$.

From the paper’s rotation and reflection symmetries the pure $X$ terms through degree six are $X+ibX^4$. Equation (4.11) fixes the rest via $\partial_Y q=t u q(-X,-Y)$. Integrating in $Y$ with zero integration constant and adding the pure $X$ terms gives a recursion. Each iteration gains at least two degrees because $u(0)=0$. Degree six for $q$ suffices through degree seven in the product since both factors of $q$ vanish at the origin.

Using exact rational coefficients and $i^2=-1$, the program compares every term through degree seven of $\mathrm{Im}(v q(-X,-Y)\overline{q(X,Y)})$ with Eq. (4.13) in these variables. Conjugation interchanges $X,Y$. Cancelling the coefficient of $X^4Y$ forces $b=(6t-1)/48$. The coefficient of $X^5Y^2$ then equals

```math
\frac{3}{256}\left(72(t-1/12)^2+\frac12\right)\ge \frac{3}{512}.
```

This lower bound is on a **normalized Taylor coefficient**. It gives no numerical bound on the bandwidth or the range of excluded couplings. The verifier assumes the paper’s analytic zero-mode structure. The compression argument, analytic Fredholm step and any proposed global solution require mathematical review.
