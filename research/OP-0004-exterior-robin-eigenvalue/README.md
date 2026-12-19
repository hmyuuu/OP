# The second bound state outside a planar obstacle

[Read the proposal](proposal.md) · [Primary sources](sources.md) · [Literature and duplicate checks](log.md) · [Recorded output](verification_output.txt)

At a fixed perimeter and a common attractive Robin coupling, does a circular obstacle give the highest second energy? The [October 2026 paper](https://arxiv.org/pdf/2610.34320v1#page=10) leaves this comparison open. The disk gives a sharp reference value because it is itself an allowed obstacle.

The [verifier](verify_all.py) checks the **disk side** of the comparison. For example, at radius one and coupling $-2$ it certifies

```math
-1.773103214766 < \lambda_2^{-2}(E_1) < -1.773103214762,
\qquad E_R=\lbrace z\in\mathbb R^2:\lvert z\rvert>R\rbrace .
```

A counterexample at those parameters would require a rigorous lower bound for the other exterior above the disk level. A few trial functions alone give upper bounds.

## Replay

Run in this directory with Python 3.9 or newer. The script uses only the standard library, needs no network access and reads no data files.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error verify_all.py | cmp - verification_output.txt
```

The default run checks six cases and requires eleven mutations to fail for their specified reasons. It refuses optimized Python. To test an individual certificate, supply six whitespace-separated arguments in this order.

```text
R alpha x_lo x_hi E_lo E_hi
```

```sh
python3 -B -IS -W error verify_all.py --check 1 -2 1.331579218358 1.331579218359 -1.773103214766 -1.773103214762
```

Use integers, finite decimals with digits on both sides of the point, or fractions with positive integer denominators. Each token permits an optional leading minus and at most 48 characters. Fractions require denominators without leading zeros. Each decimal is exact. The radius must be positive.

- If $\alpha R\ge -1$, the disk level equals zero. Supply four zeros after the parameters. This includes the threshold, where zero need not be a bound state.
- If $`\alpha R<-1`$, give strict positive lower and upper endpoints for the dimensionless root $x$ below. Give two ordered negative energy endpoints enclosing the entire transformed interval $`[-(x_{\mathrm{hi}}/R)^2,-(x_{\mathrm{lo}}/R)^2]`$.
- Exit 0 confirms the certificate. Exit 1 means invalid input or insufficient separation at the fixed depth. Very near the threshold a correct narrow bracket can fail to certify. Exit 2 indicates an unknown command.

## Why the bounds are rigorous

For $`\alpha R<-1`$, the angular modes of order one give the second level. With $K_j$ the modified Bessel function of the second kind, [Krejčiřík and Lotoreichik, Proposition 2.4(ii) and Eq. (2.13)](https://arxiv.org/pdf/2307.14286v1#page=7) give

```math
F(x)=\frac{xK_0(x)}{K_1(x)}=-\alpha R-1,\qquad
\lambda_2^\alpha(E_R)=-\frac{x^2}{R^2}.
```

Here is the derivation of the rational enclosures used in this package. For $`x>0`$ put $w(t)=\exp(-x\cosh t)$, $v=\tanh(t/2)$ and

```math
M_n=\int_0^\infty w(t)v^{2n}\,dt,\qquad r_n=M_{n+1}/M_n,\qquad n=0,1,2,\ldots .
```

By [NIST DLMF 10.32.9](https://dlmf.nist.gov/10.32#E9), $`M_0=K_0(x)`$ and $`\int_0^\infty w(t)\cosh(t) dt=K_1(x)`$. Each $r_n$ lies strictly between zero and one. Integrate the derivative of $wv^{2n+1}$ on the half-line. The endpoint terms vanish since $v(0)=0$ and $w$ decays at infinity. Using $v'=(1-v^2)/2$ and $v\sinh t=\cosh t-1$ gives

```math
(2n+1)(M_n-M_{n+1})
=2x\int_0^\infty w(t)v^{2n}(\cosh t-1)\,dt.
```

At $n=0$ this reads $`1-r_0=2x(K_1/K_0-1)`$. Subtract the identity for $n+1$ from the one for $n$. Since $(1-v^2)(\cosh t-1)=2v^2$, the right side becomes $4xM_{n+1}$. Rearranging yields

```math
r_n=\frac{2n+1}{4n+4+4x-(2n+3)r_{n+1}},
\qquad F(x)=\frac{2x^2}{2x+1-r_0}.
```

Both maps increase with their ratio argument on $[0,1]$ and have positive denominators there. Start with $0\le r_{96}\le1$ and propagate both endpoints down to $r_0$ with exact fractions. This encloses the entire unknown tail at finite depth. Each negative-level check requires the **upper** bound on $F(x_{\mathrm{lo}})$ to lie below the target and the **lower** bound on $F(x_{\mathrm{hi}})$ to lie above it.

For an independent uniqueness argument, $`K_1/K_0`$ is the mean of $\cosh t$ for density $w/M_0$. Differentiation in $x$ gives minus its variance, strictly negative. The exponential decay justifies differentiation locally for $`x>0`$. Thus $F$ is continuous and strictly increasing. The formula with $`0<r_0<1`$ gives $`2x^2/(2x+1)<F(x)<x`$, so every positive target has a unique root.

## What the threshold tells us

For a fixed admissible noncircular obstacle of perimeter $2\pi R$, the [exterior Steklov bound and duality](https://arxiv.org/pdf/2511.09490v4#page=8) give $`\lambda_2^{-1/R}(E)<0`$. This observation yields a short check on the direction of the conjecture. Choose $`s>0`$ small enough that $\lambda_2^{-1/R}(E)\le -s^2/R^2$. When

```math
0<-\alpha R-1\le\frac{2s^2}{2s+1},
```

we have $`F(s)>-\alpha R-1`$, hence $`x<s`$. Decreasing $\alpha$ decreases or preserves every Rayleigh quotient. Consequently

```math
\lambda_2^\alpha(E)\le\lambda_2^{-1/R}(E)
\le -s^2/R^2 < -x^2/R^2=\lambda_2^\alpha(E_R).
```

This deduction gives a window depending on the individual obstacle. The checker does not establish an admissible $s$ for a given shape or compare general exteriors at arbitrary couplings. Those steps require spectral analysis.
