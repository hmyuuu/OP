# Independent review of PC-90393, submission #3544

**Verdict — Found a gap or error.** The seven finite witnesses are valid. The sign-change exponent and Fourier bounds hold. The smooth-ring theorem can be proved at the claimed regularity and constant after correcting the argument. Proposition 4B draws an asymptotic conclusion from three sizes, two of which have twice the stated gap ratio. Five strict gap bounds and several claimed numerical maxima are false. These errors warrant revision even though much of the submission survives.

I reviewed the [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/3544), [pinned paper](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/submission/solution.md) and [verifier](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/submission/verify.py) on 2026-12-21. Line numbers below refer to those exact files. The issue body matches the local TARGET.md. I evaluated the submission as a **partial** result at its posting date. Its acceptance label and the checker's JSON carry no mathematical weight in this assessment.

| Claim | Finding |
|---|---|
| Theorem 1 | Correct with a qualification about the notation for a sufficient spectral lower bound |
| Theorem 2 | Correct for the cyclic count on the full reflected ring |
| Lemma 3.1 | Correct formulas, incorrect numerical substitution on line 214 |
| Theorem 3 | True for a fixed odd lift as defined on line 219. Lines 229–238 and 254 need repairs |
| Theorem 4A | Correct for the specified inverse-square model |
| Proposition 4B | Finite spectral values reproduced. Gap ratios are 8, 8, 4. Asymptotic proof missing. A separate proof of the bounded-gap obstruction is given below |
| Theorem 5 | All seven strict R and D bounds, signs, ranks and symmetry conclusions independently certified. Five gap comparisons fail |
| Section 6 | Linear-gap conjecture would suffice. Some search values presented as maxima admit explicit counterexamples |

## Line-by-line mathematical audit

### Lines 5–84 and 90–153 · parity and the Fourier estimate

- **5–11, 50–62.** The question matches [Zhang and Cui, #3406](https://github.com/OpenRSI-Foundation/physics-commons/issues/3406). Reflection is a property of the positions. For masses normalized to sum one, $`D=2\|v\|_1`$. Omit the diagonal difference rather than evaluating the singular function at zero. An even input gives opposite off-axis outputs and zero axial output. For $V=(0,v,-v)$, the force is $(-2b^Tv,-B^Tv,-B^Tv)$. These are exactly the two kernel conditions of [the proposers' note, lines 54–70](https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md#L54-L70).
- **64–84.** Adding the sine terms gives $`2\sin x_i\cos x_j`$, including $i=j$. The axial column contributes $\sin x_i$. The full sine matrix acts as $\beta\sin\theta$ and $-\alpha\cos\theta$ on the two parity components. Thus $A_p^Tv=(\alpha/2)c(x)$, where $`A_p=A_{\rm pure}`$. With full row rank, a nonzero solution must have $s^Tv\ne0$. Dividing by that scalar gives the consistency condition $c(x)\perp\ker A_p$ and the scalar pseudoinverse test. Conversely their conjunction yields the required solution. The scalar test by itself does not suffice.
- **90–106.** Normalize positions modulo one. The ordered pair potential has derivative proportional to $-f$ in the angular difference. The constant difference from the proposers' smooth potential has zero gradient. In the fixed order chamber, convexity and equilibrium give the tangent-plane inequality in line 104. Same-signed lifted differences differ by at most one, and the total ordered off-diagonal weight is at most one. The bound $4\pi^2$ follows with no extra factor of two.
- **106–116.** The kernel comparison follows from $\sin^2 u\ge u^2\cos u$ on $[0,\pi/2]$, proved by differentiation in [§10 of the cited note](https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md#L251-L277). After cutting at a trial midpoint the other cells fill $`[m_i/2,1-m_i/2]`$. Midpoint convexity gives $2\log(1/m_i)$, then entropy is at most $\log N$. Arc overlap for $r\le1/2$ gives the stated triangular kernel, including zero overlap at antipodes. The diagonal integral is at most one, the off-diagonal integral at most $\mathcal E/2$, and the subtracted constant integrates to $`\log(2m_*)`$. Equation (2.1) follows using $`Nm_*\le R`$. This reproduces the proposers' §§9–11.
- **119–143.** The convolution phase is correct for the specified half-open arc. The even and odd Fourier coefficients are real and purely imaginary, respectively. Nonnegative summands justify termwise integration and restriction to a different interval for each mode. Integrating $1-u^2/3$ against $du/u$ costs at most $\pi^2/24$. Each integral is also nonnegative, which justifies the positive part. The two first modes give the factor two in (2.3). $N\ge4K$ is a sufficient subrange of $`N>2K e^{\pi^2/24}`$.
- **13–26, 145–153, 332–338.** Use the smallest of the $n$ singular values, equivalently the minimum over unit inputs to $A_p^T$. The norm bounds give $\sigma_{\min}\le N|\alpha|/D$ and the sharper $1/\sqrt2$ coefficient in line 153. The abstract's intermediate bound follows directly from $\sqrt{n(4n+1)}\le2\sqrt{n(2n+1)}$. Averaging with the reflection preserves equilibrium and keeps every mean between the original extremes. Hence the linear lower bound in §6 for positive **even** equilibria suffices. Replace the ambiguous $\gg$ by $\sigma_{\min}\sqrt{\log N}/N\to\infty$ uniformly at fixed $K$, or state a sufficiently large explicit coefficient. The usual Vinogradov interpretation with an arbitrary positive constant is compatible with (2.4).

### Lines 28–33 and 155–173 · sign changes

**156–169.** Read $s$ on the full circular sequence of differences with zeros removed, as in [the note, §§2 and 12](https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md#L313-L338). Counting just the positive semicircle would give the wrong result even at $N=9$. For the signed half-difference $\nu$, $|\nu|\le\sigma$ and $`\|\nu\|_{\rm TV}=D`$. Off the windows hitting a cut, taking absolute value commutes with averaging. Reflection takes window start $t$ to $-t-r$ up to endpoints, so the two squared deviations add. Cauchy–Schwarz with weights $\sqrt{|U|},\sqrt{1-|U|}$ gives (167). If $`sm_*\ge D`$, including $`m_*\ge1/2`$, then $N\le Rs/D$.

**169–173.** Otherwise $`u_0=sm_*/D<1`$ and $D/s\le1/2$. The antiderivative is $\log u-2u+u^2/2$. Dropping $`2u_0-u_0^2/2>0`$, using (2.1) and substituting $`m_*\le R/N`$ gives exactly (2.5). The right side decreases with $D$ for $R\ge1$. At $D=0.1$ the exponent is 101. The old constant in the note, line 336, divided by the new one has base-ten logarithm $974.17546$. The “more than 900” comparison is valid. The exponent decreases by 100, so “halving” is approximate.

### Lines 35–40 and 177–216 · regular spectrum

- **179–198.** Pairing modes $r,N-r$ gives the factor $1/2$ in (3.1) and eigenvalues $\pm i\lambda_k$. The paired partial fraction expansion is [NIST DLMF 4.22.5](https://dlmf.nist.gov/4.22.E5). Differentiation is locally justified away from poles by absolute locally uniform convergence of the derivative series. The differentiated factor and alternating signs are correct.
- **200–208.** The sum of the integrated absolute values is finite. The two Laplace tails produce the denominator $1+e^{-2\pi s}$. With $z=e^{-x+i\alpha}$, the imaginary part of $(z-z^N)/(1-z)$ gives line 204. Reflection doubles that sine sum. The change of variable contributes $N^2/(4\pi^2)$ and the quotient is $\tanh(Nx/2)$. Strict positivity leaves only the constant mode in the kernel, including $N=3$.
- **186–195, 210–216.** Lower-bound the denominator's reciprocal first using positive $\tanh$, then replace $\tanh$ by $1-2e^{-Nx}$. The integrals are $2\log 2$ and at most $1/N^2$ for the loss. Both factors in (3.2) increase with $N$. At $N=5$ the displayed coefficient is **0.1000855204237**, not 0.1051. The lower bound $0.10$ survives. On $[\alpha,1]$, $`\cosh x-1\le(\cosh1-1)x^2<3x^2/4`$. The chord bound for sine and $`\tanh\pi>0.9`$ give $18\sqrt2/(25\pi^2)=0.103168650285\ldots$. Thus (3.3) holds.

### Lines 218–268 · smooth profiles

The quantifiers require a **fixed** orientation-preserving odd $C^4$ lift with derivative bounded away from zero. They provide no common threshold for arbitrary $N$-dependent interpolants.

**223–238 — regularity gap.** The coefficients at order two are correct. The relative $O(t^4)$ remainders and the $O(t^2)$ remainder in line 236 do not follow. For example, near an interior point $a$ perturb the identity by $`\epsilon\,{\rm sgn}(z)|z|^{9/2}`$, $z=\phi-a$. Use a smooth local cutoff, extend by odd reflection about zero and periodically extend the perturbation. Small $\epsilon$ preserves a positive derivative. At midpoint $a$, write $p=9/2$, $b=\epsilon 2^{1-p}$. For $`t>0`$ the difference quotient is $1+bt^{p-1}$ and the endpoint derivative product is $(1+pbt^{p-1})^2$. Thus $h(a)=0$ but the leading remainder is $2(p-1)bt^{p-3}$, of order $t^{3/2}$.

**Repair.** Fix the second coordinate $\psi$ and work locally with $t=\phi-\psi$. Set

```math
 L=\int_0^1\Psi'(\psi+ut)\,du,\qquad
 P=\Psi'(\psi+t)\Psi'(\psi),\qquad H=P/L^2-1.
```

These are uniformly $C^3$, $L\ge c_1$, and $H(0)=H_t(0)=0$. Hence $`H/t^2=\int_0^1(1-u)H_{tt}(\psi,ut)\,du`$ extends with one bounded derivative. With $a_0(z)=\cos(z/2)/(4\sin^2(z/2))-z^{-2}$ smoothly extended by $-1/24$, the scaled remainder is

```math
 \widetilde R={\rm sgn}(t)\,[H/t^2+P a_0(tL)-a_0(t)] .
```

The bracket is uniformly $C^1$. Expansion at zero recovers the stated jump coefficient $P(0)h(\psi)$. Assigning zero on the diagonal costs at most the jump variation. Compactness away from the diagonal now gives the required uniform column variation and bound.

**240–252.** The diagonal congruence is exact. Even $\Psi'$ preserves oddness of $w$, so the zero Fourier mode vanishes. The cyclic difference multiplier gives $2|\sin(\pi k/N)|\ge4|k|/N$. Summing both signs, over $N$ columns and using $`\sum_{k>M}k^{-2}\le1/M`$, gives exactly $V_0 N/(2\sqrt{2M})$. The unprojected Frobenius bound also holds.

**254 — three corrections.** Put $L_0=\log 2/(2\pi)$. The manuscript discards the finite-size loss and writes $`\sqrt3/2-1/8>3/4`$, whereas the left side is $0.7410254\ldots$. Choose $M$ to make the projected remainder coefficient at most $L_0/16$, then $N\ge8M$ large enough for (3.2) to give $0.99L_0 N$. The high case gives $`(0.99\sqrt3/2-1/16)L_0>3L_0/4`$. In the low case retain the actual coefficient $`(4C_0+1)/2-C_0=C_0+1/2`$, since $C_0$ alone might be zero. Finally the force at **both** paired sites is $-B_p^Tv$, correcting the $\mp$ sign. The squared norm identity survives. Two factors $c_2^{-1}$ and the block factor $1/\sqrt2$ yield $`3\log2/(8\sqrt2\pi c_2^2)>\log2/(4\pi c_2^2)`$.

**256–268.** This argument needs only the repaired variation estimate and Lemma 3.1. The bound on $\alpha$, variation of $g$, and its high-frequency tail give (262). The low projection costs at most $`(C_0+c_2^2)N\|w\|`$. For a hypothetical nonzero $w$, take integer $M\ge\max(1,400C_3^2)$ then sufficiently large $N\ge8M$. Each projected norm is at most half the original, contradicting orthogonality. Full row rank follows for signed inputs.

### Lines 42–43 and 272–302 · nearest neighbors and Proposition 4B

**276–294.** In the defined model $d_i^{-2}$ is the leading small-gap force. A literal truncation of the pure chord matrix would instead keep $`f_p(d_i)`$. Multiplying the equilibrium equation by $u_i$ gives the constant $W$, and the circumference fixes its square-root formula. The edge inequality $2\sqrt K/(K+1)\ge K^{-1/2}$ proves $W\ge1/(4\pi^2K)$. With the specified shift the correct sign is $S^{-1}-S$, as on line 283. Reverse the sign in line 43 and the checker banners. Include the conjugate eigenvalues as well on line 290. Oddness gives the smallest nonzero magnitude $2\sin(\pi/N)$. Applying the estimate to $U^{-1}v\perp{\bf1}$ costs $u_{\max}^{-2}$ and gives at least $N(1-\pi^2/(6N^2))/(2\pi K^3)$, stronger than (287). Positivity **with bounded ratio** controls telescoping products. For arbitrary positive gaps on an odd cycle the log equations for NN masses are solvable since $I+S$ is invertible. Positivity alone does not control their ratio.

**296–302.** For the half-circle list $`a_0,\ldots,a_n`$ of verify.py lines 525–536, the full list in the same units is

```math
 a_0,\ldots,a_{n-1},\,2a_n,\,a_{n-1},\ldots,a_0.
```

There is no satellite at $\pi$. At $N=31,51$ the final half-gap is 4. At 61 it is 1. The following independent calculations use interval elimination on $`A_pA_p^T`$. The singular value brackets have radius 0.00005, and the pseudoinverse entries below are approximate.

| $N$ | Full gap ratio | $\sigma_{\min}$ center | $\sigma_{\min}/N$ rounded | $s^T(A_p^T)^+c$ | Right kernel |
|---:|---:|---:|---:|---:|---|
|31|8|0.3330|0.0107|4.785319695|mixed|
|51|8|0.3271|0.0064|4.822355739|mixed|
|61|4|0.3419|0.0056|5.114101124|mixed|

These do refute a pointwise universal scalar bound below one. The line 302 product $16^k$ applies only on the relevant uninterrupted alternating segment. Across the wall the pattern changes. That product for the NN model supplies no bound on the discarded long-range couplings. Three finite ratios $`\sigma_{\min}/N>0`$ allow a smaller positive constant or a larger threshold in $\Omega(N)$. This is the main missing inference.

### A separate proof of the bounded-gap obstruction

This is **reviewer-supplied** work. It gives the asymptotic counterexample missing from lines 296–302. It addresses the geometry-only claim. It does not assume a positive coorbital equilibrium or decide the conjecture in §6.

1. **Geometry.** Take $N=12m+1$, $n=6m$ and wall index $4m$ in the checker. The half list sums to $15m+1$. In units $h=\pi/(15m+1)$, all gaps are 1 or 4 except the unique seam of length 2. The gap ratio is 4, and only horizontal reflection survives. Relative to the positive wall the sites locally have coordinates

```math
   \ldots,-10,-6,-5,-1,0,1,5,6,10,11,\ldots .
```

   The pattern extends for order $m$ sites on each side.
2. **Infinite line.** Use this infinite pattern and the skew operator $`T_{ij}={\rm sgn}(x_i-x_j)/|x_i-x_j|^2`$ with zero diagonal. Its absolute row and column sums are bounded. Remove the site $+1$. Pair the remaining sites in blocks $(5j-1,5j)$ for $j\le0$ and $(5j,5j+1)$ for $`j>0`$. The within-block operator $J$ consists of signed quarter-turns. The off-block part $E$ has block row norm at offset $r\ne0$ bounded by $b_r=2/(5|r|-1)^2$, with $b_0=0$. Thus $`\rho=\sum b_r\le\pi^2/24<1`$. The same estimate holds for columns. So $J+E$ is invertible by a Neumann series.
3. **Localization.** Give the removed site value one and solve the other rows with $(J+E)^{-1}$ against minus its column. The forcing in block $j$ is bounded by $a_j=C/(1+|j|)^2$. The term with $k$ off-block factors is bounded blockwise by $`b^{*k}*a`$. Of the $k+1$ offsets summing to $j$, one has size at least $|j|/(k+1)$. Bounding that factor pointwise and summing the rest gives at most

```math
   \frac{C'(k+1)^2}{(1+|j|)^2}
   \big(\rho^k+k\rho^{k-1}\|a\|_1\big)
```

   with the second term absent for $k=0$. The series converges. The resulting vector $z$ is in $\ell^1\cap\ell^2$ and decays quadratically. Its remaining row vanishes by $\langle z,Tz\rangle=0$ and the chosen entry one.
4. **Back to the circle.** Truncate to the removed site and $|j|\le L=\lfloor m/10\rfloor$ blocks. The omitted $\ell^2$ norm is $O(L^{-3/2})$. Embed the truncation at the positive wall. On rows within $|j|\le2L$, compare $h^2 F_p$ with $T$. The scaled kernel error per entry is $O(h^2)$ uniformly, since the angular differences stay in a fixed subinterval of $(-\pi,\pi)$ and the singularity cancels. The $\ell^1$ bound costs only $`O(\sqrt m\,h^2)`$ in output norm. The infinite-line truncation costs $O(L^{-3/2})$ by boundedness of $T$. Every other circular row is separated from the support by at least a constant times $L$ raw units in circular distance, so it contributes $O(L^{-2})$ pointwise. The total scaled residual is $O(m^{-3/2})$. Subtract the reflected copy. The supports are disjoint and the matrix anticommutes with reflection, giving an odd vector $V$ of norm bounded below with $`\|F_p V\|_2=O(\sqrt N)`$. The parity norm identity gives $`\|A_p^Tv\|/\|v\|\le\|F_p V\|/\|V\|`$. Consequently $`\sigma_{\min}(A_p)/N=O(N^{-1/2})\to0`$.
5. **Mixed signs on this family.** In fact no nonzero nonnegative pure null vector exists for all sufficiently large $m$. Normalize its largest off-axis entry to 1, since an axis-only vector fails. For $`0<kh\le\pi`$, $0\le h^2 f_p(kh)\le1/k^2$ by the sine inequality above, and for fixed $k$ this tends to $1/k^2$. At the second positive site, five units from the axis, the next forward gap is 4. The opposing force there is at most $\sum_{k\ge4}k^{-2}\le1/3$, so the axis entry is below 9 for large $m$. For an off-axis maximizer in an ordinary short pair, test the force at its partner. The same test works for a triple's middle site by choosing an endpoint. The opposite gap is 4, so the opposite force is at most $`1/3+9/16<0.99`$, whereas the unit-distance contribution tends to one. For a triple endpoint use the other endpoint, and for a seam site use its seam partner. The contribution at distance two tends to $1/4$. The opposite sites start at 4 and 5 units, with the next at 9 or farther. The axis is order $m$ away. Hence the opposite force is at most $`1/16+1/25+1/8+o(1)<1/4`$, again impossible. This covers all sites. In particular the nontrivial right kernel of the rectangular pure block has mixed signs.

This establishes failure of a uniform linear gap under the gap-ratio assumption alone. It does not establish that every individual ring with a linear-size singular value must have a positive equilibrium. Avoid that stronger reading of “strictly necessary.”

### Lines 45–46 and 306–324 · finite certificates

**308–313.** I treated each input string as an exact decimal. The unknowns consist of two angles and $n-1$ entries of the odd direction. The independent checker constructs the odd force by summing individual signed source columns of the full matrix and differentiating them by the chain rule. It encloses $G(z_0)$ and $G'(X)$ on the stated $10^{-20}$ boxes. With a fixed rounded preconditioner $C$, all seven satisfy

```math
 \eta<4.55\,10^{-45},\qquad q<7.62\,10^{-18},\qquad
 \eta+10^{-20}q<10^{-20}.
```

These are bounds from my implementation. The original enclosure uses a different formula and also reports $`q<10^{-17}`$. Contractivity implies $CG'$, hence both factors, are invertible. The fixed point is an actual zero, unique within the box.

The retained mean minor has $`\|I-C_B B_{\rm sub}\|_\infty<1.04\,10^{-18}`$ in the independent run. For a trial mean vector $u_0$ the error is bounded by $`\|C_B(b_{\rm rhs}-B_{\rm sub}u_0)\|_\infty/(1-q_B)`$. The minor gives rank at least $n-1$, and $y_p=1$ in the exact left kernel gives the reverse inequality and forces the deleted row. Thus the two parity equations hold exactly. The full nullity is three. All mass lower endpoints are positive. Each certified gap is distinct from the gap across $\pi$, which fixes that gap's midpoint under every symmetry. The stabilizer of the midpoint in $O(2)$ is precisely identity and horizontal reflection.

**314–324.** Approximate separations and independently checked strict bounds are shown in radians. The last column concerns the original **strict gap comparison** only.

| $N$ | $`R<`$ | $`D>`$ | $s$ | Separation, approximate | Safe strict lower bound | Printed gap claim |
|---:|---:|---:|---:|---:|---:|---|
|9|1.933876|0.101995|2|1.171542713|1.17|true|
|11|3.470893|0.101996|2|0.0218651241|0.0218|false|
|13|2.772032|0.105002|4|0.0196513472|0.0196|false|
|15|5.360321|0.101995|6|0.00723501961|0.00723|false|
|17|4.709100|0.102002|8|0.000844692820|0.000844|false|
|19|10.991939|0.104999|10|0.00143458749|0.00143|true|
|21|15.355362|0.105001|12|0.0700846928|0.0700|false|

For each false entry even the **upper** endpoint is below the printed threshold. The issue's $`D>0.1019`$ and all rounded strict R and D claims hold by direct integer comparisons. Every Cartesian row interval contains zero. I separately exported the actual replay midpoints, recomputed all forces using Cartesian chords and oriented areas, and checked all seven residuals to their printed precision. The largest was approximately $1.10931603587\times10^{-37}$ at 19, within the stated cap. These are midpoint diagnostics. Contraction and the rank argument establish existence.

### Lines 328–338 and the research log · numerical scope

The [log, lines 32–37](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/log.md#L32-L37) specifies $x(w)$ as the minimizer of the **pure** inverse-chord energy. This solves $A_p w=0$. For the coorbital equation one would also need $c(x)^T w=0$ at those same sites. The trials therefore require a separate justification to represent the conjectured positive coorbital class.

I searched binary profiles and then certified individual examples with the standalone checker. Put mass 5 at the indicated indices of $`w=(w_0,w_1,\ldots,w_n)`$, mass 1 elsewhere and mirror each pair. For each fixed profile, solve the pure positive-side equations, certify a root by contraction at radius $10^{-36}$, then solve $`A_p A_p^T z=A_p c`$ by interval elimination. Strict convexity on ordered lifts modulo common translation identifies the root with the unique pure minimizer. Here $s^Tz$ is enclosed within $5\times10^{-9}$ of the indicated value.

| $N$ | Indices of mass 5 | Reported maximum | Independently attainable $s^Tz$ |
|---:|---|---:|---:|
|9|0, 3|1.967|1.96683708|
|13|0, 5|1.282 in log|1.40876659|
|17|0, 7|1.066|1.11508839|
|21|1, 6, 8|0.942|0.98086081|
|25|1, 8, 10|0.846|0.88543062|

The last four examples exceed even the upper rounding limits of the claimed maxima. The first reproduces a rounded value without proving optimality. At $N=9$ and $w=(5,5,1,1,1)$, $\sigma_{\min}/N=0.06030705\pm5\times10^{-9}$, so 0.064 is unsafe as a general lower bound. The search observations should be described as sample values. The explicit §6 conjecture remains separate from them.

Further checks of [the log](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/log.md) and [README](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/README.md) follow.

- **Log lines 19–24.** On a regular ring $`s^T(A_p^T)^+c=N/(2\lambda_1)`$, by applying the pure force to the sine mode. The four reported decimals reproduce. The Nyquist value divided by $N$ tends to $\log2/(2\pi)$ by dominated convergence in (3.1). For $k=1$, on $`0<x<1`$ one may replace the reciprocal denominator by $2/(x^2+\alpha^2)+O(1)$ uniformly, $\alpha=2\pi/N$. Replacing $\tanh(Nx/2)$ by one costs $O(1)$ in the integral by rescaling $Nx$. The integral is $2\log N+O(1)$, giving $\lambda_1\sim N\log N/\pi$. The Nyquist minimum also follows from concavity of $\lambda_k$ on the integer half-spectrum. Its centered second difference is $`-2\sum_{r=1}^n\cos(\pi r/N)\sin(2\pi kr/N)<0`$, by the sum of the two positive half-integer sine sums $\sum_{r=1}^n\sin((2k\pm1)\pi r/N)=\tfrac12\cot((2k\pm1)\pi/(2N))$. For the endpoint comparison, $\sin(2\pi/N)\ge\sin(\pi/N)$ and the integral for mode 1 is at least that for mode $n$.
- **Log lines 26–34.** The half-line quadratic form follows from the Laplace integral with linearly independent exponentials. The literal universal 0.22849 in the small-grid remark already fails at $n=2$, $x=(2.00655,3.141)$, where the singular value is $0.22848718\pm5\times10^{-8}$. For $N=41$ the explicit checker rule would put the wall at odd index 13 and produce no doubled short gap, with $\sigma_{\min}\simeq267.58613$. The log's optimizer may have used a different profile. No coordinates are given for that run.
- **Log lines 7–37, 45–49.** The trial counts, unarchived optimized rings and profiles through 161, and pre-rounding Newton residuals lack sufficient inputs for exact replay. They are exploratory and cannot be certified from the six files. No absence of rank drops follows from failed searches. A 45-digit saved center need not have a 65-digit working residual. The independent verification uses the saved data. The README copy command assumes an earlier local directory layout. Run from the pinned PC-90393 folder as below. The log and Part B overstate what sampled checks prove.

## Verifier audit and reproduction

I fetched the [six files at the pin](https://github.com/H-Freax/physics-commons-submissions/tree/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393) directly from GitHub, verified their Git blob IDs, and checked the six SHA-256 digests again after replay. TARGET.md was the only local source in the review folder. The isolated unmodified run on Python 3.14.7, mpmath 1.3.0 and NumPy 2.5.5 exited 0 and matched [the pinned transcript](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/check_output.txt) byte for byte. I used a disposable environment under the temporary replay directory. No publication or change to the sources was made.

| Lines of verify.py | Audit |
|---|---|
|30–61, 86–144|Correct $f'$, diagonal factor two, off-diagonal chain rule and placement of $y_p=1$.|
|64–83, 147–194, 196–246|The inverse and residual strategy works. Ordinary mp.mpf row sums, division by $1-\kappa$, and endpoint construction use nearest rounding with guard digits. No directed error budget is supplied for those scalar operations. At 245 the assertion checks $10^{-6}$, and 246 checks inclusion. Neither enforces both smaller thresholds on paper.|
|248–309|Order, gap comparison, minor and sign logic are sound for the supplied inputs. The D assertion enforces only $0.1$. The reported six-place R and D values need independent comparisons.|
|310–368|The Cartesian check uses the midpoint and a $10^{-18}$ tolerance. The code checks the rank-one identity. It computes the dipoles without testing (2.3). Values are cast to binary floats.|
|375–414|Numerical integration at four cutoffs and three sinc scales, then one truncated Fourier test. The observed difference $`9.85\,10^{-5}`$ passes the $10^{-4}$ threshold. These do not prove the general inequalities.|
|416–476|Selected modes only, with the actual integral tolerance $10^{-25}$. The smooth map's derivative is $0.7+0.4\cos\phi+0.6\cos^2\phi\ge19/30$. All five spectral rows reproduce with independent interval brackets.|
|479–554|NN code compares positive edge magnitudes. It cannot detect a global sign reversal. SSH code uses floating SVD, checks a singular value below 1 and mixed signs, and prints the scalar without testing its lower bound. The gap ratio is computed before reflection.|
|557–611|The displayed gap lower limit is nearest-rounded to three significant figures. R and D use a float conversion before ceil/floor. No required size list or replay digest is checked. The final theorem labels are hard-coded. Python optimization would also disable the assert statements.|

**Controls.** The original checker rejected a displaced angle, a tiny odd amplitude and a negative axial input. It recomputed quantities when advisory metadata was corrupted. With an empty list it still exited 0 and returned a true validity flag with no witnesses. The independent checker requires all seven sizes. Its mutations run after input authentication so they exercise the named mathematical checks. It rejects the altered data, a tighter false R cap, a change to two NN edges preserving circumference, omission of the imaginary Fourier term, removal of the finite-size hyperbolic tangent, a nonunique gap, and the incorrect printed comparisons. Unexpected acceptance or rejection for the wrong reason raises an exception. Optimized-mode standalone execution also passed.

**Independent arithmetic.** `verify_review.py` uses Python integers with interval endpoints in units $10^{-100}$. It bounds $\pi$ by Machin's identity with alternating-series remainders, computes sine and cosine at each midpoint by Taylor series with tail below one unit for $|t|\le7$, and bounds variation by the linear term and quadratic remainder. Square roots use integer floors and outward upper bounds. Decimal elimination only proposes a preconditioner, checked anew with integers. For spectral brackets the shifted Gram matrix has positive pivots at the lower endpoint and a negative pivot at the upper endpoint. The same interval elimination at zero shift evaluates the pseudoinverse action. Mixed signs follow by fixing the axial coordinate to one and certifying an invertible square solve with a negative component. The printed floating quadrature and Parseval diagnostics supplement the proofs. Small printed approximations to enclosures are labeled as such.

For reproduction, let `REPLAY` designate a disposable copy of the pinned PC-90393 directory and use an environment with NumPy and mpmath for the original only.

```sh
python3 -IB "$REPLAY/submission/verify.py"
python3 -B -IS -W error verify_review.py
python3 -B -IS -W error verify_review.py --pinned-dir "$REPLAY"
```

The standard-library runs never execute submitted code. The second command tests generated cases. The third adds the exact seven-box audit from the original JSON. For the additional midpoint diagnostic, this optional export can be run **inside the disposable copy** with the original environment. It is separate from the independent proof.

```python
import json, mpmath, runpy, sys
from pathlib import Path
v = runpy.run_path("submission/verify.py")
snap = {}
def capture(frame, event, result):
    if event == "return" and frame.f_code is v["certify_witness"].__code__:
        f = frame.f_locals
        snap[f["N"]] = [[mpmath.nstr(x, 78) for x in f[k]]
                        for k in ("thetas", "masses")]
sys.setprofile(capture)
for row in json.loads(Path("submission/witnesses_data.json").read_text()):
    v["certify_witness"](row)
sys.setprofile(None)
Path("mid.json").write_text(json.dumps(snap))
```

Append `--midpoints "$REPLAY/mid.json"` to the last audit command. The export rounding is covered by $10^{-72}$ padding. `verification_output.txt` preserves the verbatim replay, submitted-checker probes and independent audit, including the false comparisons. The only pinned content needed for the seven-box check is the authenticated JSON, which is not bundled here.

## Sources opened directly and priority check

- **Lines 342–345.** Both named primary references are genuine. [#3406](https://github.com/OpenRSI-Foundation/physics-commons/issues/3406) supplies the normalized question and sign convention. The [pinned Zhang–Cui proof](https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/proof.md) supplies the parity split (§3), transverse normalization and deleted-row method (§§4–5), existence at every odd size from nine (§§6–8), and the estimates in §§9–12. Its §§13–14 and the [audit output](https://github.com/DelicateNorman/odd-coorbital-masses/blob/200a683af8b877bdf19eab27f9561a913fc2225e/audit_output.txt) give ratios approximately 9.482451, 12.666637 and 4.762392. The original §13 even states $`R_{17}<4.768`$. The seven new bounds improve the cited three and give four further explicit small ratios. The four sizes already had existence results. “Record” here means improvement over the located certificates, with no optimality claim.
- **Line 347.** I opened the background papers as well. [Deng, Hampton and Wang](https://arxiv.org/pdf/2203.00163) treat even examples and the odd kernel distinction in §5. [William Chuang](https://zenodo.org/records/24051853/files/coorbital_asymmetric.pdf), Proposition 4, Theorems 5 and 13 and §7, treats the even fixed-point-free reflection and explains the rectangular obstruction. [Xingbo Xu](https://arxiv.org/pdf/1505.05246), Proposition 3.1, addresses regular polygons. None supplies the general smooth-profile proof or these certificates.
- **Overlap.** I searched all states of the Physics Commons repository for PC-90393, PC-090393, coorbital and references to 3544, then cross-checked public web searches on the title, spectral result and numerical claims. [#3542](https://github.com/OpenRSI-Foundation/physics-commons/issues/3542) was filed 2026-12-19 at 10:08:32 UTC, seven seconds before #3544. Its [pinned proof](https://github.com/hmyuuu/OP/blob/330beb6a7c149d3250b0ec7230dca38044f18a4c/problems/PC-090393-odd-coorbital-rings-bounds/proof.md) §§1–4 gives the stronger $CRsT/\log T$ dependence, §5 an odd-rank and dipole criterion, §6 $`R_9<1.951`$, and §7 a smoothness obstruction. Although its theorem is framed with a mass-ratio cap, its nullity argument uses a normalized gap floor after the initial step. A fixed smooth diffeomorphism supplies that floor and bounded gap variation directly. Thus even the signed full-rank conclusion substantially overlaps. The explicit pure singular-value constant, exact polygon formula, different proof and stronger finite bounds distinguish #3544. The two commit timestamps were 10:06:44 and 10:08:21 UTC. Chronology does not establish dependence.
- **Later developments.** [Bo Chen, #3587](https://github.com/OpenRSI-Foundation/physics-commons/issues/3587) at 11:08:30 UTC gives a [different cut-current argument](https://github.com/bochencs/pc90393-odd-coorbital-ring-asymmetry-obstruction/blob/36bcf564c95f6c79e909e2aeb908c71117311364/PROOF.md) reporting $R\ge cN\sqrt{\log((N+1)/2)}$ for any positive asymmetric equilibrium. [#3641](https://github.com/OpenRSI-Foundation/physics-commons/issues/3641) reviews it. [#3625](https://github.com/OpenRSI-Foundation/physics-commons/issues/3625) credits the polygon symbol and studies bounded total log compression. [#3653](https://github.com/OpenRSI-Foundation/physics-commons/issues/3653) treats unrestricted-gap residuals. These later works are priority context. The original question's subsequent negative resolution does not prove the stronger conjecture about $A_p$. The open-status sentence should be dated. I found no earlier identical package, and the search cannot establish exhaustive priority.

**Recommended correction.** Retain Theorems 1, 2, 4A and the seven witnesses. Repair Theorem 3, separate finite evidence from the new infinite-family argument in 4B, correct the five gap comparisons, revise the maxima and mark the chronology. These changes exceed copyediting.

VERDICT: Found a gap or error
