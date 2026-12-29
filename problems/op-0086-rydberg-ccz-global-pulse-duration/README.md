# OP-0086 · Global Rydberg CCZ gate duration

**No.** A common measurable drive with $|u|\le1$ cannot implement the specified gate by $S=10.8$. In the perfect-blockade model, the certified interval has width $4\times10^{-12}$,

$$
10.813394220002 < S_{\min} < 10.813394220006,
\qquad S=\Omega_{\max}T_{\rm physical}.
$$

For sectors $k=1,2,3$, the drive couples the two levels with strength $\sqrt k\,u/2$. The gate requires zero final Rydberg amplitude and ground amplitudes $(z,-z^2,z^3)$ for a common $|z|=1$.

## Check the answer

Read [proof.md](proof.md), Sections 1–3, and run the standalone check with Python 3.8 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B threshold.py
```

This check needs no data files. The proof uses the ground amplitude as an entire function of squared coupling. A residue inequality at four points would force a cubic to be nonpositive somewhere on $[-1,1]$. Exact rational intervals give a uniform positive lower bound greater than $17/10^6$.

## Check the full interval

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B verify_all.py
```

The verifier uses only the standard library and includes the standalone check. It recomputes both certificates from the files here, with no optimization step. A successful run ends with `ALL CHECKS PASSED` and the strict bracket. See [verification_output.txt](verification_output.txt) for the recorded run.

| File | Purpose |
|---|---|
| [proof.md](proof.md) | Analytic argument, formulas for both certificates, and rounding guarantees |
| [threshold.py](threshold.py) | Standalone four-point decision with exact fraction endpoints |
| [verify_all.py](verify_all.py) | Interval proof of the tighter bounds, independent pulse derivative checks, and negative controls |
| [nodes.txt](nodes.txt) | 80 shifts in units of $10^{-7}$ used to sharpen the lower bound |
| [ramps.txt](ramps.txt) | 3,073 base phase vertices in units of $10^{-13}$ radians |

Sections 4–5 describe the tighter bounds. The upper witness uses 3,072 linear phase ramps with seven block offsets and an adjustable duration. The offsets and duration at the center are stored in `verify_all.py`. A contraction proves an exact solution within $5.4\times10^{-23}$ of the center in the eight real parameters. The rounded data specify the center. The proof does not assert that it is itself an exact gate or that the global minimum equals either endpoint.

The files check the finite inequalities of a mathematical proof. The contour estimate and the dynamical arguments are given in the text for human review. The derivation uses the OP-0086 statement and the supplied pulse as a numerical starting point. It is independent of the earlier two-atom duration bound.

## Contributor

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
