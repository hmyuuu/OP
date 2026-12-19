# OP-0011 · Finite-band inverse scattering

[The draft](proposal.md) asks whether the **complete complex far field on any bounded positive wavenumber interval of nonzero length uniquely determines a real Schwartz potential in three dimensions**. [Qiu, Xu and Zhao, §5](https://arxiv.org/pdf/2610.14978#page=12) explicitly leave this open. The model is scalar Helmholtz scattering with the additive potential held fixed as the wavenumber changes. A dielectric model with a fixed contrast multiplying $k^2$ would give a different problem.

The [source notes](sources.md) check the paper's formulation and the two mathematical results used in the baseline. The [search log](log.md) records the duplicate checks and their limits. No material was posted. The proposal uses the current [Physics Commons issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The human attribution line is a placeholder and the consent boxes are deliberately blank.

## Reproduce the arithmetic

Use Python 3.8 or later. The script runs offline with the standard library, reads no companion files in its default mode and uses exact rational arithmetic.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B verify_all.py
python3 -I -B verify_all.py | cmp - verification_output.txt
python3 -I -B verify_all.py --example | python3 -I -B verify_all.py --check
```

The [saved output](verification_output.txt) is the complete standard output of the first Python command. The default run expects two valid cases and 21 rejections. The following commands each fail with exit code 1 when run individually.

```sh
python3 -I -B verify_all.py --negative false-counterexample
python3 -I -B verify_all.py --negative no-tail
python3 -I -B verify_all.py --negative duplicate-key
```

`--example` prints the exact schema for `--check`. All values are strings. Rational numbers must be reduced, with positive denominators and no leading zeros. Use the model and claim shown in the example. For the fixed profile below, vary $`0<k_-<K<3/2`$ and real rational $t\ne0$. Supply the exact transfer radius, both quadratic coefficient bounds below, and any positive lower bound verified by the remainder estimate. A rejection means the control failed its stated test. It does not decide the general inverse problem.

## A false counterexample and a rigorous way to reject it

Consider $V_1=tq$ and $V_2=0$. We construct $q$ so that all its linearized data vanish, yet **the exact forward amplitude has strictly positive real part** for sufficiently small nonzero real $t$. This example is a check on proposed answers. It is an independent calculation using the [paper's amplitude](https://arxiv.org/pdf/2610.14978#page=3) and [outgoing kernel](https://arxiv.org/pdf/2610.14978#page=5).

### 1. Hide all first-order data

Use $`\widehat f(p)=\int e^{-ip\cdot x}f(x)\,dx`$ with inverse factor $(2\pi)^{-3}$. Set $`\widehat q(p)=c\,g(|p|)`$ where $`c>0`$ gives $`\|q\|_2=1`$ and

```math
g(r)=
\begin{cases}
\exp\!\left(-1/[(r-3)(4-r)]\right), &3<r<4,\\
0,&\text{otherwise}.
\end{cases}
```

The profile is smooth with flat endpoints because the exponential beats any inverse power of the distance to each endpoint. Its radial extension is zero near the origin. The inverse transform is real by evenness, and repeated integration by parts gives Schwartz decay of every derivative. The free field is $e_d(x)=e^{ikd\cdot x}$. Replacing $u_{tq}$ by $e_d$ in the amplitude integral gives $-t\widehat q(k(\theta-d))/(4\pi)=0$ since $`|k(\theta-d)|\le 2K<3`$. Thus the pair also passes the exact necessary Fourier test. It cannot satisfy the extra moment divergence in the proposal, since that would force this nonzero $q$ to vanish.

### 2. Keep the quadratic term

Let $R_k$ be convolution with $e^{ik|x|}/(4\pi|x|)$, and write $Tf=R_k(qf)$. With $`L\ge\|q\|_1`$ and $`M\ge\|T\|_{\infty\to\infty}`$, the integral equation $u=e_d-tTu$ gives a norm-convergent series when $`|t|M<1`$. In the forward direction $\theta=d$, the amplitude is $`4\pi A_{tq}=-t\int \overline{e_d}\,q u\,dx`$. The vanished linear term and the minus sign in the integral equation give

```math
4\pi A_{tq}(k,d,d)=t^2 B(k,d)+E,\qquad
B=\langle qe_d,R_k(qe_d)\rangle,\qquad
|E|\le\frac{|t|^3 LM^2}{1-|t|M}.
```

Here the inner product conjugates its first entry. The remainder follows by summing the field series from power two onward and multiplying by $|t|L$. The bounded series solution has a rapidly decaying source $qu$ and the outgoing kernel selects the physical solution. Equivalently, the outgoing solution is bounded by local regularity and its far-field asymptotics, so contraction identifies it with this series.

Since $\widehat{qe_d}(\xi)=\widehat q(\xi-kd)$, the multiplier of the outgoing resolvent is evaluated away from its singular sphere. Substituting $p=\xi-kd$ and using Plancherel gives

```math
B=(2\pi)^{-3}\int_{3\le |p|\le4}
\frac{|\widehat q(p)|^2}{|p|^2+2k\,d\cdot p}\,dp .
```

Indeed the denominator is $|p+kd|^2-k^2$, in the interval $`[3(3-2K),4(4+2K)]`$ by $|d\cdot p|\le |p|$ and monotonicity of $r^2-2Kr$ for $r\ge3$. Its strict positivity justifies the outgoing limit in the integral. The numerator integrates to one with the prefactor. Hence

```math
\frac1{4(4+2K)}\le B\le\frac1{3(3-2K)}.
```

### 3. Bound the whole tail without numerical integration

Write $s=(r-3)(4-r)$ and $v=1/s$ inside the shell. From $v^m e^{-v}\le m!$, $|s'|\le1$ and $s''=-2$,

```math
g'=e^{-v}v^2s',\qquad
g''=e^{-v}\left[(v^4-2v^3)(s')^2+v^2s''\right].
```

Consequently $|g'|\le2$, $|g''|\le40$ and the radial Laplacian has magnitude below $42$. On $[10/3,11/3]$, $s\ge2/9$ and $`g>3^{-5}`$. The ratio of full shell volume to this inner shell volume is $`999/331<4`$. For $G(p)=g(|p|)$, normalization and Plancherel therefore give

```math
\|\,|x|^2q\,\|_2=\frac{\|\Delta G\|_2}{\|G\|_2}
\le42\cdot2\cdot3^5=20412 .
```

Cauchy–Schwarz with $(1+|x|^2)^{-1}$ gives $`\|q\|_1\le\pi(1+20412)<100000=L`$. The weight has squared norm $`4\pi\int_0^\infty r^2/(1+r^2)^2\,dr=\pi^2`$ by $r=\tan u$. For $T$, split at $|x-y|=1$. On the inner ball Cauchy–Schwarz gives a bound $1/\sqrt{4\pi}$ using $`\|q\|_2=1`$, and outside use $L/(4\pi)$. Their sum is below $10000=M$.

### 4. Test the reference certificate

For $[k_-,K]=[1/2,1]$ and $t=10^{-16}$ the coefficient lies in $[1/24,1/3]$. For every $k$ in this band and every $d$,

```math
\frac{4\pi\mathrm{Re}A_{tq}(k,d,d)}{t^2}
\ge \frac1{24}-\frac{10^9}{999999999999}
>\frac1{48}.
```

The zero potential has zero amplitude. This one strictly positive bound rules out equality even though every first-order measurement agrees. The [checker](verify_all.py) recomputes the arithmetic in these bounds and tests the input format. The integral identities and uniform estimates are the written argument for expert review. No finite set of test cases settles injectivity.
