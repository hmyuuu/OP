# A two-site exposure lower bound for an exact blockaded CZ

## Result

**No.** In the model of [PC-90370](https://github.com/OpenRSI-Foundation/physics-commons/issues/3314), every exactly closing pulse satisfies

```math
 C > 2h = 2.931542 > 2.931287735220,\qquad h=1.465771 .
```

In particular the infimum is at least $2.931542$. The proof is computer-assisted. The finite witness is embedded in the accompanying standalone Python verifier. No optimization software or external data are needed to check it.

The proof uses a polynomial estimate on an interval of length **half the proposed lower bound**. At the upper end of that interval the estimate changes sign under negation of the entire joint input state. Running the estimate from both ends of the pulse gives opposite values at one physical state. This avoids having to prescribe the two local phases, the duration, or the exposure at which a particular state coordinate crosses zero.

## Model and notation

Use $`(a,r)=(g_1,r_1)`$, $`(b,s)=(g_2,r_2)`$ and $`(g,p,q)=(G,b_1,b_2)`$. Set $`v_j=-i u_j`$. For $z=(a,r,b,s,g,p,q)$, let $F_v(z)$ denote the vector field

```math
\begin{aligned}
 2\dot a&=-\bar v_1 r,& 2\dot r&=v_1 a,&
 2\dot b&=-\bar v_2 s,& 2\dot s&=v_2 b,\\
 2\dot g&=-\bar v_1p-\bar v_2q,&
 2\dot p&=v_1 g,& 2\dot q&=v_2 g .
\end{aligned}
```

Here $`|v_1|,|v_2|\le1`$ independently. The running cost and total exposure are

```math
 c=(|r|^2+|s|^2+|p|^2+|q|^2)/4,\qquad C=\int_0^T c(z(t))\,dt .
```

The fixed input 00 contributes zero. Direct differentiation preserves

```math
 |a|^2+|r|^2=|b|^2+|s|^2=|g|^2+|p|^2+|q|^2=1 .
```

Call this product of spheres $K$. The initial state is $z_0=(1,0,1,0,1,0,0)$ and at exact closure $r=s=p=q=0,\ g=-ab$. Write $Jz=(a,r,b,s,-g,-p,-q)$. This linear map commutes with the evolution, preserves $c$, and maps the endpoint to $(a,0,b,0,ab,0,0)$, with $|a|=|b|=1$.

## A sufficient inequality on half the exposure interval

Use a real function $V(x,z)$, continuous and piecewise polynomial in $x\in[0,h]$ with polynomial dependence on the real and imaginary parts of $z$. Let $E(x)\ge 0$ be piecewise polynomial on the same intervals. The following properties suffice.

1. $V(0,(a,0,b,0,ab,0,0))=V(0,z_0)=I$ for any $|a|=|b|=1$, and $`I>\int_0^h E(x)\,dx`$.
2. $V(h,Jz)=-V(h,z)$ on $K$.
3. For all $z\in K$, all allowed $v$, and within each piece,

```math
   D_zV(x,z)[F_v(z)]+c(z)\,\partial_x V(x,z)\ \ge\ -c(z) E(x). \tag{1}
```

   Here the differential is real-linear. Each piece can use its own one-sided derivatives at its ends.

To see this, suppose $C\le 2h$. The case $C=0$ would force all excited amplitudes identically zero by continuity, keeping the ground amplitudes constant and preventing CZ. Otherwise let $\lambda=2h/C\ge1$. Use the clock $`x(t)=\lambda\int_0^t c\,dt`$ up to a time $`t_*`$ at which the integral equals $C/2$. Apply (1) with $v/\lambda$ and multiply by $\lambda$. The vector field is homogeneous for real scaling, so along the actual trajectory

```math
 \frac{d}{dt} V(x(t),z(t))\ge -\dot x(t) E(x(t)).
```

Integrating yields $`V(h,z(t_*))\ge I-\int_0^h E>0`$. This works for bounded measurable controls on any finite interval. The state and clock are absolutely continuous. One may integrate separately between successive knot levels, using continuity at each join. On a clock plateau the cost vanishes, and all amplitudes are constant there by the equations.

Now run $\tilde z(t)=J z(T-t)$ from $0$ to $`T-t_*`$. This obeys the same equations with fields $-v_j(T-t)$, starts at the rephased initial state of property 1, and also spends $C/2$. Thus $`V(h,Jz(t_*))>0`$, contradicting property 2. No pulse symmetry has been assumed.

## Checking both complex controls

The witness is invariant under four independent phase rotations. Each row below lists the variables multiplied by the same unit complex number, with all other state variables unchanged.

| Rotation | State variables | Field also rotated |
|---|---|---|
| First input phase | $a,r,g,p,q$ | none |
| Second input phase | $b,s,g,p,q$ | none |
| First optical phase | $r,p$ | $v_1$ |
| Second optical phase | $s,q$ | $v_2$ |

The displayed equations transform covariantly and $c$ is invariant. The first two rotations give the initial phase freedom. The last two transport (1) at $v=(1,1)$, **for all states**, to every pair with $`|v_1|=|v_2|=1`$. For fixed $x,z$ inequality (1) is affine in the four real control components. Each disk is the convex hull of its circle, and taking products of convex combinations covers the bidisk. Hence the one drift calculation suffices. In it $p,q$ remain distinct, unrestricted complex coordinates subject only to normalization.

## Finite certificate

The Python file contains a Base85-encoded XZ stream holding JSON. In order, its seven entries are the integer knots (in millionths of exposure), the Bernstein degree $d$, a positive integer scale $S$, a list of state words, the integer coefficient rows for $V$, lists of words for the square factors, and the integer triangular arrays for those factors. This description plus the data specifies the mathematical witness independently of the search.

### State polynomials

A word is a commutative product of letters from $a,r,b,s,g,p,q$, with uppercase letters denoting complex conjugates. The empty word represents 1. Let $\sigma$ exchange the two sites, swapping $a,b$, $r,s$ and $p,q$, including their conjugates. Write

```math
 [w](z)=\tfrac12\mathrm{Re}(w(z)+w(\sigma z)).
```

Words related by sorting, conjugation or site exchange have identical brackets. A coefficient row $n=(n_w)$ represents the polynomial $`\sum_w (n_w/S)[w]`$. The checker requires equal counts of lowercase and uppercase letters in each of the four rotation groups, in each word of $V$. Site exchange permutes these groups, so the bracket also has the required invariances. At $z_0$, precisely the words with no excited letters contribute, each with value 1. Odd total count of joint letters $g,p,q$ and conjugates in every nonzero term of the last row gives property 2.

All bracket calculations use linearity and the three substitutions

```math
 aA=1-rR,\qquad bB=1-sS,\qquad gG=1-pP-qQ ,
```

where $A,B,G,R,S,P,Q$ in these word identities are uppercase letters. Each substitution removes a ground pair, so expansion terminates. Sorting and identifying equivalent bracket words after substitution preserves the polynomial on $K$.

### Exposure interpolation and differentiation

Let $x_k$ be the knots in exposure units. Put $`\Delta_k=x_{k+1}-x_k`$, $`t=(x-x_k)/\Delta_k`$ and $B_i^d(t)=\binom di t^i(1-t)^{d-i}$. On this interval set

```math
 V(x,z)=\sum_{i=0}^d B_i^d(t) V_i(z),
```

where $V_i$ is coefficient row $kd+i$ in zero-based indexing. Consecutive intervals share one endpoint row. In the same degree- $d$ basis, the $i$-th coefficient of $\partial_x V$ is

```math
 W_i=\frac{i(V_i-V_{i-1})+(d-i)(V_{i+1}-V_i)}{\Delta_k}.
```

Terms with zero prefactor are omitted. This follows by differentiating the Bernstein basis and raising degree from $d-1$ to $d$.

The verifier forms four times the left hand side of (1) at unit real fields $v_j=1$, coefficient by coefficient,

```math
 P_{ki}=4D_z V_i[F_{(1,1)}]+4c W_i.
```

In a word, for each ordered pair $(a,r),(b,s),(g,p),(g,q)$ and their conjugate pairs, replace each occurrence of the first letter by the second with coefficient $-2$ and each occurrence of the second by the first with coefficient $+2$, summing the terms. This is the product rule for the first term, including both contributions to $\dot g$. The calculation commutes with taking brackets because the fixed-field vector field is real and site symmetric. For the other term, multiply by $rR+sS+pP+qQ$ before reduction.

### Positive part and residual

For every $k,i$ the data give blocks of words $`m=(m_1,\ldots,m_n)`$ and lower triangular integer arrays $L$ in row order. Subtract from $P_{ki}$ the sum over those blocks of

```math
 \frac{1}{S^2}\sum_{\ell,j=1}^n (LL^{\mathsf T})_{\ell j}
 [\overline{m_\ell}m_j].
```

Each block is nonnegative. It averages, over the original and exchanged states, the sum over columns $a$ of $`\big|\sum_j L_{ja}m_j/S\big|^2`$. The off-diagonal entries therefore count twice when iterating over a triangle. Positivity is immediate even for rank deficient arrays.

Write the reduced remainder as $`\sum_w e_{kiw}[w]`$ and put $`E_{ki}=\sum_w|e_{kiw}|`$. Every nonzero residual word must have at least two excited letters from $r,s,p,q$ and their conjugates. Each excited letter has absolute value at most $\sqrt{4c}$, while all letters have absolute value at most 1. Hence $|[w]|\le4c$, also at zero running cost. It follows that $`P_{ki}\ge -4c E_{ki}`$. Take

```math
 E(x)=\sum_{i=0}^d B_i^d(t) E_{ki},\qquad
 \int_0^h E(x)\,dx=\sum_k\frac{\Delta_k}{d+1}\sum_i E_{ki}.
```

Nonnegativity of the basis functions proves (1) across every interval. The integral formula uses $`\int_0^1 B_i^d(t)\,dt=1/(d+1)`$. The estimate is independent of total pulse duration, which is essential when $c$ can be arbitrarily small.

For an interval of integer width $D=10^6\Delta_k$, the common denominator used to form the remainder is $D S^2$. Thus the multipliers for the fourfold state derivative, the differenced coefficient times $4c$, and the unscaled Gram product are $DS,10^6 S,-D$, respectively. These are all integer operations. Only rational comparisons and summation remain.

## Verification and provenance

Run `python3 -B verify_all.py` in the deliverables directory. The only dependencies are Python 3 and its standard library. The file's SHA-256 digest, including the embedded witness, is `9f4be97895519ab193579cbea7e97d9c843e33ff5cc81c6af2a00f7527abcb7e`. The verifier rejects optimized execution and tests a negative control by increasing the first entry of the first square factor by $10^6 S$. This must fail the residual budget check.

The data have $S=10^{12}$, $d=3$, 59 state words of degree at most 7 and 61 coefficient rows. The 20 intervals have 80 Bernstein coefficients of the drift, each with 14 square blocks of words of degree at most 4. The exact checks give

```math
\begin{aligned}
 h &=1465771/10^6,\\
 I &=374999/10^{12},\\
 \int_0^h E(x)\,dx
   &=\frac{1915823938725678822443}{250000000000000000000000000000}
     <8\cdot10^{-9},\\
 I-\int_0^h E(x)\,dx
   &=\frac{91833926061274321177557}{250000000000000000000000000000}
     > 3.67\cdot10^{-7}.
\end{aligned}
```

This proves property 1 with a strictly positive margin. Properties 2 and 3 follow from the parity and polynomial checks above. Thus the contradiction applies even at $C=2h$.

For context on how the witness was found, I searched over site-symmetric, phase-invariant state polynomials. I eliminated terms in the drift with only one excited letter, imposed shared rows at exposure knots and kept degree-seven terms constant across the clock so the cost times the clock derivative would have degree at most eight. A numerical semidefinite search used square factors built from monomials vanishing at zero excitation. For each block I grouped words with identical input phase charges and optical charges differing by at most one unit on the first site, then averaged over site exchange. I refined the coefficient equations numerically by adjusting both the polynomial and the factors of the positive matrices. The last short interval extends the first 19 by keeping the state-dependent part fixed, increasing the constant term linearly and shifting the earlier constants down to maintain continuity and final parity. The verifier treats this piece just like the others.

The numerical search only supplied candidate coefficients. In a separate cross-check I expanded the site and conjugation averages into individual complex monomials, differentiated in the ordinary power basis in the clock variable and converted back to Bernstein form. This reproduced the same rational initial value, integrated error and remaining margin. The proof needs only the included verifier.

## Scope and comparison

[Zhao et al., arXiv:2611.07388v2, Secs. III–V and Appendix B](https://arxiv.org/abs/2611.07388v2) give the benchmark $2.931287735220$ for a global field in Theorem 2 and ask the site-resolved question on p. 11. Their [version 1.1 archive](https://doi.org/10.5281/zenodo.24150284) accompanies that work. I use their accumulated-exposure approach and construct a separate certificate on the full two-site state space. No result from their numerical certificates is needed for the lower bound proved here.

The [Zhang–Cui proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3314) and its [pinned supporting note](https://github.com/DelicateNorman/two-site-rydberg-exposure/blob/c146ce11fb09de385570f21e85a1a1302ea41467/proof.md) report an overlap bound of about $2.48007937$ for exposure weighted by the root mean square of the two field magnitudes. That also bounds $C$ from below. The new result raises the lower bound on $C$ by more than $0.45146$. It does not assert the same improvement for that root-mean-square weighted integral.

A weighted consequence that does follow is

```math
 \int_0^T \max(|u_1|,|u_2|)\,c\,dt>2.931542 .
```

Indeed, writing $`m=\max(|u_1|,|u_2|)`$, the two-half proof works with $mc$ in the clock, the split and the definition of $\lambda$, applying (1) to $v/(\lambda m)$ and multiplying by $\lambda m$ where $`m>0`$. At $m=0$ the state and clock derivatives vanish. If the weighted total were zero, the ground derivatives would vanish almost everywhere because either the fields or all excited amplitudes would vanish there, precluding CZ.

Taking both fields equal shows the new bound also applies to the global model. The improvement over the specified threshold is exactly $0.000254264780$. The argument leaves open whether the two infima coincide. Equation (31) of [Zhao et al.](https://arxiv.org/pdf/2611.07388v2) reports a global upper bound of $2.935875225844105$, so this comparison still allows both equality and a strict advantage for site addressing. Their piecewise constant witness also gives an upper bound for continuous controls in the infimum sense. For a constant frame of length $l$, multiply its two fields by the same continuous envelope with linear rise and fall of length $\epsilon$ each and a unit plateau of length $l-\epsilon$, where $`0<\epsilon<l`$. The envelope has area $l$, exactly preserving the endpoint by time reparametrization. Its extra exposure is at most $3\epsilon/4$ since $c\le3/4$. Adjacent frames meet at zero field, and the sum of the overheads can be made arbitrarily small. This upper-bound comparison relies on the reported source result and is separate from the self-contained exclusion proof.
