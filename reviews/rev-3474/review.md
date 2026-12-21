# Referee report on PC-90389, solution #3474

**Verdict — Confirmed correct as a partial result.** For the optimal least RMS response in the stated real Earth-term model, I obtain

```math
0.04645 < E \le \liminf_{L\to\infty}\frac{-\log S(L,N)}{H}
\le \limsup_{L\to\infty}\frac{-\log S(L,N)}{H}\le F < 17.652,
\qquad H=L^2/N,
```

where $E=0.04645359896148526\ldots$ and $F=17.65143925134491966\ldots$. This holds under both growth assumptions in the submission. It gives the advertised bounds with $\sqrt L$ for the specified ceiling sequence. Existence of the limit, its value and optimality of the designs remain open.

**Scope and evidence.** I read the [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/3474), its local brief and the [pinned tree](https://github.com/DelicateNorman/pc-90389-radial/tree/378b860e0f18d8ffa82ce0635561ad30d8feaa9e). All 12 blob IDs matched. The line numbers below refer to the [pinned proof text](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/proof.md). I cross-checked the [12-page PDF](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/proof.pdf), including its page 11 node table. I checked the asymptotic arguments by hand and verified the scalar inequalities independently with rational bounds. The finite tests below exercise specific identities. Neither a numerical array search nor acceptance status was used to infer the theorem.

## Claim and quantifiers

**Lines 1–38.** The [problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90389) uses a client-side route. I checked its [underlying record, key PC-090389](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/4519.json) directly against [proposal #3388](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388). The statements agree. Probability area, real signed skies through degree $L$ including the monopole, a unit sky norm, unordered distinct pairs, and the direction and factor $1/4$ in the kernel all agree. Assigning zero at exceptional directions changes no integral. The space of restricted polynomials equals this harmonic span by harmonic decomposition and $|n|^2=1$.

Write $\ell=L/N$. The hypotheses give $\ell=o(1)$, $H=L\ell=o(L)$, $\log L=o(H)$, and eventually $`L<N<L^2`$, so $\log N=o(H)$. Any fixed polynomial cost in $L,N$ is harmless. For the ceiling sequence $H/\sqrt L=L^{3/2}/\lceil L^{3/2}\rceil\to1$. The cap proof fixes an arbitrary array, then constructs a sky making **every** response small. The ring proof fixes an array independently of the sky, then identifies **one** sufficiently large pair for each sky. The latter also ensures $`S>0`$ eventually. No maximizer of the design supremum is needed.

## Audit of the cap argument, pages 2–5

**40–46, tangent frame.** Direct contraction gives $m\cdot n=m\cdot m=0$ and $m\cdot\bar m=2$. With $D=(1+|c|^2)(1+|z|^2)$ one gets $p\cdot m=2(c-z)(1+\bar c z)/D$ and $1-u=2|c-z|^2/D$. This gives the displayed $F_c$, its limit $z^2/(1+|z|^2)$ at infinity, and $|F_c|=(1+u)/2$. For $a_p=p\cdot m$, $`\Re(a_p\bar a_q)=p\cdot q-uv`$ and $|a_p|^2=1-u^2$. Taking the real part after squaring gives exactly $K$, including its sign. Thus $|K|\le1$ almost everywhere.

**48–68, cap and truncation.** The mean count in a closed cap is $N(1-\cos(A\ell))/2\le A^2 H/4$. Label its boundary near. The far ratios obey $|v_i|\le\tan(s\ell/2)/\tan(A\ell/2)\le s/A$, also at infinity with ratio zero. Multiplying the triangle sum first by $1-v_2$ gives $`\sum_{j<m_0}v_1^j(1-v_2^{m_0-j})`$. Multiplication by $1-v_1$ proves the exact remainder on lines 61–62. There are $m_0$ degree- $m_0$ terms after the leading one, each multiplied by a factor of modulus at most two. The full product has modulus at most one. This proves (2) uniformly up to $s=A$ without summing an infinite tail or dividing by a small gap. The one-far case has just the single power, and the near-near error is zero.

**71–75, real rank.** There are three contributions to the span.

| Pair type | Valid real dimension bound | Justification |
|---|---:|---|
| Near and near | $k(k-1)/2$ | Keep the exact symmetric real kernel of each unordered pair. There is one real functional per such pair. |
| Near and far | $2(k+3)(m_0+3)$ | Put the near $F_c$ first. Clearing all near conjugate denominators adds at most $k-1$ to the degree in $\bar z$. The conjugate far numerator adds at most three there. In $z$ the near numerator has degree at most three and the series at most $m_0-1$. Include the conjugate orientation. |
| Far and far | $`(m_0+6)(m_0+7)/2`$ | Two cubic numerators and total truncation order $\le m_0-1$ give total degree $\le m_0+5$. This polynomial space already contains the conjugates. |

The common radial factor can be removed for dimension counting. Multiplication by the clearing factors is injective modulo a null set. A real-independent list of real-valued functions is complex-independent by separating real and imaginary parts of a dependence. Summing these bounds and using $k\le k_0 H$ proves (3). In particular, **no second constraint on the imaginary part of a near-near product is required**. The mixed and far constraints are counted separately. Only the original bounded approximants enter the functionals.

**77–100, continuous profile.** For $T(r)=2d\arccos(r/A)/(\pi r)$ the positive density on $(a,A)$ is

```math
-T'(r)=\frac{2d}{\pi}\left(\frac{\arccos(r/A)}{r^2}+\frac{1}{r\sqrt{A^2-r^2}}\right).
```

It has finite mass $T(a)$ and no endpoint atoms. Extend the same formula to $`s>0`$ when $`s<a`$. In the extended integral the boundary terms vanish at $s$ and $A$. The derivative of $\arccos(r/u)$ in $u$ is $r/(u\sqrt{u^2-r^2})$. The integrand is nonnegative, so interchanging the two integrals is valid. The change $t=(r^2-s^2)/(u^2-s^2)$ yields $`\frac12\int_0^1[t(1-t)]^{-1/2}dt=\pi/2`$. Hence the extension gives exactly $d\log(A/s)$, including zero at $s=A$ by continuity. Removing $`r<a`$ decreases the result for $`s<a`$ and leaves it unchanged for $s\ge a$. At the center the actual $J(0)$ is finite.

**102–114, integer layers.** Outside each layer the affine argument maps $`[-1,\cos(r_j\ell)]`$ to $[-1,1]$. For $s\le r_j$, its excess over one is $(r_j^2-s^2)\ell^2(1+O(\ell^2))/2$ by the two-sine product, with exact zero at equality. This proves the uniform inverse-cosh estimate even at the transition. For $b\ge0$, $b-\log 2\le\log\cosh b\le b$. With $\Delta=(A-a)/P$, the profile variation in a cell is at most $\sqrt{2A\Delta}$. After division by $H$ the errors are $O(\ell^2+P/H+P/L+\sqrt{\Delta})=o(1)$. The degree sum is at most $L\eta$. All factors are positive and nonincreasing in $s$ on the inner cap, so the lower estimate at $a$ applies throughout it. Zeros farther out only help the upper bound.

**118–136, compression.** For a real orthonormal basis the projection diagonal is constant by rotations and integrates to $(m+1)^2$. The compressed indicator has eigenvalues in $[0,1]$ and trace $\rho(m+1)^2$. The portion below $\rho/L$ contributes at most $\rho(m+1)^2/L$, so the number retained is at least $(1-1/L)\rho(m+1)^2$. Using $\rho\sim a^2\ell^2/4$ gives the coefficient in (5), larger than the rank coefficient by $5.2603873542\ldots\times10^{-6}$.

**139–146, exact cancellation and normalization.** On that real subspace impose $`g\mapsto\int_{s\le A}g V\widetilde K_{pq}\,d\sigma=0`$ for all pairs. The image rank is bounded by (3), even after multiplication by $V$. A unit vector in the joint kernel exists eventually. For near-near pairs this annihilates the actual kernel on the cap. For every such unit vector the inner mass is at least $\rho/L$, and the degree of the product is at most $L$. The log of the lower norm bound is $H J(a)-o(H)+\frac12\log(\rho/L)=EH+o(H)$. In the cap, $H J(s)+m_0\log(s/A)\le0$ for $`s>0`$, and $\log(2m_0+1)=o(H)$. Outside it $|VK|\le1$. Integrating against $|g|$ costs at most one in each region. After normalization, the uniform estimate on every response proves $\liminf\ge E$.

## Audit of the ring construction, pages 6–11

**150–166, real transform.** The coordinate $n_z=\tanh t$ gives the stated probability area. For $|c|=1$, use $\bar c=1/c$ in the stereographic formula. The finite geometric identity for $1/(1-c\bar z)$ selects the four indices $j-2,j-1,j,j+1$ in $[0,M-1]$. Their numerator reduces to $\bar z^{j-2}(1+r^2-r^4-r^6)$, proving the formula for $C_j$. Expanding the real part into two ordered products gives the direct and complementary terms of $B_{jk}$ with factor $1/2$. The same finite identity works for $`r>1`$.

**168–178, removing diagonals and retaining reflection.** Shifting both indices multiplies a coefficient by $b/c$, so the second difference has exactly zero diagonal and modulus at most $4/M^2$ per ordered coefficient. Even at $i,l=M-6$ the largest shifted index is $M-2$. Put $U=(1-r^4)^2/(4|1-\bar z^M|^2)$. The two contributions before averaging become

```math
U(1-r^2)^2\bar z^i z^l,\qquad
U z^{M-4-i}\bar z^{M-4-l}(1-r^{-2})^2
=W z^{M-6-i}\bar z^{M-6-l}.
```

The last expression is $`W(z^*)\overline{z^*}^{\,i}(z^*)^l`$ for $`z^*=1/\bar z`$, since $`W(z^*)=r^{2M-12}W(z)`$. Also $|1-\bar z^M|\ge1-r^M\ge1-r^4$ inside for $M\ge4$. Outside, the reflection law offsets even the maximal total degree $2M-12$. Thus the terms are integrable. Changing variables under the area-preserving reflection replaces $f$ by its even part $g$. Summing absolute coefficients gives (6). Complex tests only combine the available real pair data.

**183–194, covering and visibility.** Here $M=\mu L+O(1)$, $J\sim N/(2\mu L)\to\infty$, $J/L\to0$, $2MJ\le N$, and $\delta J=o(1)$. Distinct planes admit distinct rotated grids because there are only finitely many prohibited rotation angles at each step. Each ring uses its own coordinate origin. The bound $1\le B\le L+1$ follows by unit norm and the projection diagonal. Choose the representative of the nearest plane through the nearer half-meridian. The reflections $x\mapsto-x$ and $x\mapsto2\delta-x$ compose in either order to translations by $\pm2\delta$. At most $\pi/(4J\delta)+1=o(L)$ translations are needed. Intermediate longitudes differ from the relevant plane by at most $\pi/(2J)+5\delta$, an upper bound on spherical distance as well. At a pole the maximizer is fixed.

If $|g|$ for each of the two planes is bounded there by $E_0$, each reflection negates $f$ up to $2E_0$. The endpoint at longitude zero has $|f|\le E_0$. The restriction to a latitude circle has trigonometric degree at most $L$, hence derivative at most $LB$ by Bernstein. Adding the translation errors, endpoint bound and final displacement gives $`B\le 4LE_0+E_0+B/10`$, whence $E_0\ge0.9B/(4L+1)\ge1/(6L)$. The bound is attained or exceeded somewhere by compactness. Reflect to the inside. Signed spherical latitude $\lambda=\arcsin(\tanh t)$ satisfies $t=\lambda+O(\lambda^3)$. Since $\delta=o(\ell)$ and $\pi/(2J)\sim\pi\mu\ell$, the stated bound on $t_0$ follows.

**196–217, parity and analytic neighborhood.** The two real half-turn projections sum to $g$, so at least one has modulus $\ge1/(12L)$ at the selected point. Even $M$ makes $W$ half-turn invariant. A test of the chosen parity removes only the other parity upon integration. Frequencies separated by $M$ may still interact. The even integer $s$ can be rounded with relative error $o(1)$ since $N/L\to\infty$. Then $h/H\to\pi\mu/x_0$ and $`st_0\le x_0+o(1)`$.

For $`|y|<1`$ the Cayley quotient lies in the right half-plane. The indicated logarithm maps into $`|\Im t|<b=\pi/(2s)`$. A primitive of $\mathrm{sech} t$ exists there for large $s$, and $|\cosh(u+iv)|^2=\sinh^2 u+\cos^2 v$. Integration along the vertical segment gives $|\Im\lambda|\le b\sec b$. For a fixed real longitude the restriction is a degree- $L$ trigonometric polynomial in latitude on the entire great circle, with supremum at most $L+1$. The absolute bound after continuation is therefore $(2L+1)(L+1)e^{Lb\sec b}$, uniformly in longitude. Integration for each longitude coefficient preserves analyticity by the finite latitude expansion and preserves this bound. Its logarithm is $(\pi/2+o(1))h$, proving (7).

**219–235, finite disk decomposition.** Parseval on subcircles and monotone convergence give $`\|D\|_{H^2}\le B_L`$. For a real node $v$, $k_v$ has norm one and $\langle D,k_v\rangle=\sqrt{1-v^2}D(v)$ with inner product linear in the first argument. The orthogonal residual vanishes at $v$. Division by $b_v$ is analytic after removal there and preserves the norm since $|b_v|$ tends uniformly to one on circles of radius tending to one. At each step the squared norm decreases by $|c_j|^2$, including at a repeated node. Iteration leaves the product of the $b_v$ times a residual of norm at most $B_L$. The norm of the evaluation functional is $(1-|y|^2)^{-1/2}$ by the geometric series and Cauchy–Schwarz. This proves (8) without infinite-system assumptions.

**240–270, polynomial and coefficient cost.** For $p=48$, $`h-1/2-96/\alpha<h'\le h-1/2`$, $n=\alpha h'$ and $q=\beta h'$. Eventually $`q>0`$. The product over signed nodes equals $`\prod_j(1-u_j^2 y^2)^q`$, positive at all finite positive $r$. The angular monomial has nonnegative integer exponents since $l\ge|m|$ with the prescribed parity. Each of the $n$ factors consumes one $(1+w)/2$ with $w=r^s$. Previous nodes give the difference of two monomials with absolute coefficients $(1-v)/2,(1+v)/2$, later ones give the sum, and the current one gives $\sqrt{1-v^2}(1+w)/2$. All three norms are at most one. Submultiplicativity and $`\sum|c_j|\le\sqrt n B_L`$ prove (10). Even $s$ gives separate degree at most $(l+L+sn)/2\le\mu L+1/2\le M-6$, since $sn\le\alpha L$.

**274–305, both tails and a uniform remainder.** In the inner hemisphere $r^l\le e^{-hx}$ and $(1+r^s)/2=(1+Y)^{-1}$. In the outer hemisphere use the reciprocal radius $`\rho=1/r<1`$. Reflection contributes $\rho^{2M-12}$, and rewriting $V$ costs $\rho^{-l-sn}$. The net power is at least $2(\mu L+10)-12-(L+1)-\alpha L=L+7$. Pairing ensures the other radial factors depend only on $Y^2$. Multiplying by the Blaschke modulus replaces $1-u_j^2Y^2$ by $|Y^2-u_j^2|$ in each block. The remaining evaluation cost is $\cosh(x/2)\le e^{x/2}$. Consequently the radial error is bounded by

```math
e^{-(h-1/2)x}(1+Y)^{-n}\prod_j |Y^2-u_j^2|^q
\le e^{-h'\Phi(Y)}.
```

This identity of exponents uses the exact integers above and also holds at a node by zero error. It is uniform as $Y\uparrow1$. Summing at most $2L+1$ modes, multiplying by $`\|G\|_\infty\le L+1`$ and using unit area give the asserted integrated error. Replacing $h'$ by $h+O(1)$ only after taking the infimum avoids any nonuniform log expansion.

**309–320, positive signal and RMS.** On the specified rectangle the total change of $G$ is at most $3L(L+1)L^{-4}=o(1/L)$ by Bernstein in each coordinate and $d\lambda/dt=\mathrm{sech}t$. This gives $|G|\ge1/(24L)$. For $\epsilon=L^{-4}$ both $1-e^{-2t}$ and $1-e^{-4t}$ are at least $\epsilon$ there eventually. The denominator of $W$ is at most 16. The area is $\gtrsim\epsilon^2$ since $t=o(1)$. Also $s\epsilon=o(1)$, $Y$ stays in a compact subinterval of $`[0,1)`$, and $\log V=-h\Psi(Y)+O(1)$ there from $l-L=O(1)$ and $h-h'=O(1)$. The function $\Psi$ increases because $`J'>0`$ and all its denominator corrections are nondecreasing.

The real quantity $G^2 WV$ is nonnegative over the whole sphere. The rectangle alone gives at least a constant times $`L^{-2}\epsilon^6\exp[-(D_*+o(1))h]`$. Polynomial losses disappear in $o(h)$. The positive slack in (11) makes the integrated error negligible. Taking absolute values, applying parity, (6) and (10) leaves a pair of size at least $`\exp[-(D_*+\pi/2+o(1))h]`$. Even after filling unused array slots, the full RMS is at least this value divided by $\sqrt{\binom N2}$, hence at least the value divided by $N$. All estimates are uniform in the sky, so the minimum followed by the supremum gives $\limsup\le F$.

## Scalar audit, pages 11–12 and accompanying code

**322–338.** The 48 positive integers, in order, match the PDF, markup, data file and the independent regeneration. The file SHA-256 is `a2b44d60ce8ea99860c4f56913731af5c0d836d1d3b5b15438467ee66381b2fd`. The following intervals have outward-rounded endpoints from the independent calculation. The data file was read from the [pinned submission](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/nodes.txt).

| Quantity | Lower endpoint | Upper endpoint |
|---|---:|---:|
| $\eta$ | 0.1159341832979682135 | 0.1159341832979682136 |
| Cap surplus | 0.0000052603873542004 | 0.0000052603873542005 |
| $E$ | 0.0464535989614852622 | 0.0464535989614852623 |
| $`D_*`$ | 1.6076059223960368767 | 1.6076059223960368768 |
| $`C_*`$ | 3.1784563470610064175 | 3.1784563470610064176 |
| Largest of the 49 cell minima | 3.1784563561850072835 | 3.1784563561850072836 |
| $`C_*-D_*-\pi/2`$ | 0.0000540978700729216 | 0.0000540978700729217 |
| $`F=(\pi\mu/x_0)(D_*+\pi/2)`$ | 17.6514392513449196662 | 17.6514392513449196663 |

**342–354, extrema.** The two derivatives have the correct signs and coefficients, with $\beta=31/1920$. Since $|Y\pm u_j|\le1+Y$, the second derivative is at least

```math
(1-Y)^{-2}-(1+Y)^{-2}=4Y/(1-Y^2)^2.
```

Thus $`\Phi'(0)=2+\alpha>0`$ settles the first interval. The derivative starts at $-\infty$ just right of each positive node and tends to $+\infty$ at the next left limit or at 1. The 48 interior minima and the left endpoint exhaust the possibilities. The smallest is in $`(u_4,u_5)`$ and the largest cell minimum is at zero.

**Submitted [Arb check](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/certify.py), lines 6–80.** Lines 6–29 guard assertions, set 145 bits, check cap quantities and validate the node count, range and order. Lines 32–51 implement the functions and signal parameters directly. Lines 52–67 take the left endpoint and 38 bisections per remaining interval. Midpoint rounding is safe because both endpoint signs and strict containment of each final bracket are checked. A ball containing zero in a required sign check fails. Each entire bracket is evaluated by interval arithmetic. Lines 68–80 give a hull and enforce strict slack and exponent bounds. The printed lower bound $5.40978698141376\ldots\times10^{-5}$ is slightly conservative, consistent with the independent enclosure. The code asserts negativity for the all-zero control. The stronger magnitude on line 357 follows from the printed ball and my independent check.

**Submitted [integer check](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/integer.py), lines 7–61 and [guide](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/README.md), lines 24–34.** Put $w=e^{-x}$, $T=10^9$ and use signed integers $v$. Then $(Y-v/T)/(1+Y)=((T-v)-(T+v)w)/(2T)$. The 96 factors form $P(w)$ and $e^{-\Phi}=w|P(w)|^{31/1920}$. The log is strictly concave on every root-free interval by the negative second derivatives of the log absolute linear terms and of $\log w$. Only positive nodes produce internal roots. The end $w=0$ has value zero. On the final interval the product expression increases up to $w=1$ by the checked positive log derivative there.

Lines 17–26 compute a product $p$ and its derivative $t$ in the integer coordinate $i=2^{50}w$, so the sign of $(1920p+31it)/p$ is the desired sign. Lines 36–51 take positive nodes in descending order, hence roots in ascending order. The floor of each scaled root and the previous floor plus one are on the correct sides. An exact grid root at the right probe would trip the nonzero product check. The signs and strict concavity justify the one-step brackets, including a possible exact stationary point. Lines 29–33 bound the linear absolute values by their endpoint maxima and $w$ by its right endpoint. The powers $1920$ and $96\cdot31$ clear exactly the denominators indicated in the script. Lines 52–58 use the degree-31 Taylor sum with positive order-32 remainder for $e^{-x}$. Independently I get

```math
3.17845634 < -\log(0.0416498986)=3.1784563449460784665\ldots < C_* .
```

This validates the strict comparison and its direction.

**Independent method.** The accompanying offline verifier imports only the standard library. It reconstructs nodes from a smooth initial mesh by Newton iteration on the 48 differences $\Phi(z_i)-\Phi(0)$, where $z_i$ are trial interior minima. The Jacobian at stationarity is $`2\beta z_i^2/[u_j(z_i^2-u_j^2)]`$. The fixed signal endpoint plays no part in this solve. The regenerated file digest binds the solution to the pin. Rounding, convergence and floating-point derivative signs are unnecessary for the subsequent inequalities once the witnesses have been obtained.

Each suggested point $z$ is converted to an exact rational and checked to lie in its cell. In every interior cell $\Phi''\ge4u_1$. Minimizing a supporting quadratic gives

```math
\Phi(z)-\Phi'(z)^2/(8u_1) \le \min_{\rm cell}\Phi\le\Phi(z).
```

I evaluate the slope exactly and the logs by enclosing the product of rational factors. No root bracket is used for the certificate. Binary range reduction sends each log argument to $`[1,2)`$, where the atanh series argument is at most $1/3$. Machin's formula gives $\pi$ and $2\arctan\sqrt{(A-a)/(A+a)}$ gives the cap angle. Integer square root, geometric bounds on all series tails and outward rational rounding to multiples of $10^{-36}$ suffice. The endpoint uses the positive exponential series through order 42 with a tail bounded by twice the next term. The script checks all inequalities with exact rational endpoint comparisons. Printed decimal endpoints are rounded outward again.

**357–359, sensitivity.** Doubling the leading near-near cost gives surplus $-0.01165595379424\ldots$. With all nodes at zero, maximizing $w((1-w)/2)^\alpha$ gives $w=1/(1+\alpha)$, the cost stated on line 357 and slack $-0.38330435114061\ldots$. Both advertised controls fail as claimed for these parameters.

## Replay and failed mutations

The replay used a disposable copy and an isolated Python 3.14.7 environment. The authors report 3.12.3. All five numerical package versions match their guide, with numerical library thread counts set to one. [Reference output](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/check_output.txt) and the raw run are distinguished in `verification_output.txt`. All four unmodified scripts exited zero.

* The Arb and integer outputs and the [supplementary checks](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/independent.py) matched their recorded blocks. I checked the triangular polynomial identities, density substitution $r=A\cos t$ with factor $1+t\tan t$, degree floors, and repeated projection of $1/(1-cy)$. One projection and division multiplies this test kernel by $(c-v)/(1-vc)$. The 15 quadratures, four finite layer runs, 36 kernel identities and 18 detectable omissions reproduced. The 512-layer value $0.0450328236755$ is a finite approximation to the growth at the inner edge.
* The [search](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/submission/propose.py) solves equal-error equations at fixed $\alpha$. It returned $x=1.0041376213930224$, trial exponent $17.651078359991814$ and residual $1.1311840353300795\times10^{-11}$. The recorded values end in slightly different digits. Both round to the same 48 integers. The proof uses $x_0=1.00410$ and the certified $F$ above.
* I also checked the [log](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/log.md) against the tests and the [selected trace](https://github.com/DelicateNorman/pc-90389-radial/blob/378b860e0f18d8ffa82ce0635561ad30d8feaa9e/trace/actions.jsonl). The trace contains 62 entries in nondecreasing start order. Exploratory values and redacted history are outside the mathematical certificate.

| Mutation in a fresh copy | Arb failure | Integer failure | Independent result |
|---|---|---|---|
| Replace the second positive node by the first | Line 28, order | Line 11, distinctness | Order rejected |
| Delete the last positive node | Line 27, count | Line 11, count | Count rejected |
| Subtract 0.002 from the last node | Line 72, $`C_*<D_*+\pi/2`$ | Line 31 via 49, product comparison | Slack $-0.00129107905034406\ldots$ |

All six failures were assertion failures. The last mutation retains strict ordering. A separate independent shift down by $10^{-6}$ leaves slack $0.0000534162251998574\ldots$, positive but below the claimed $0.000054$. These numerical controls bypass the digest check. They establish sensitivity, with no uniqueness inference.

Additional independent diagnostics checked 30 exact polynomial remainders, 21 radii, 112 general pairs including infinity and close directions, and 1,260 ordered-index combinations from the original real off-diagonal kernel on grids of 8, 14 and 20. The worst grid residual was $2.11\times10^{-16}$. Dropping reflection or reverse order failed all 1,260 comparisons at tolerance $10^{-11}$. A first difference failed 1,164. The normalized angular cross moment of 8 and $-6$ at $M=14,r=0.92$ is $0.92^{14}\approx0.31119$, so discarding those aliases would be wrong. An exact rational polynomial projection test with 12 repeated signed stages checked the energy loss, clearing, coefficient norm and residual at 11 points. Removing the final term failed at all five off-node points.

To repeat the independent check, run `python3 -I -B verify_review.py`. Add `--pinned-dir /path/to/checkout` to compare the regenerated bytes with the data and manuscript. No third-party submission files are bundled or executed by this verifier. The original scripts can be replayed separately with the pinned guide. The transcript records the original runs and both independent modes.

## Source audit and priority

I opened the issue links, the source files at the cited commits and the four exact arXiv PDF versions. The physical papers establish conventions and comparisons. The proof supplies its own estimates for the mathematical operator.

| Source and pinpoint | Comparison |
|---|---|
| [#3388](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388) and [Zhang and Cui at b896d2f, §§1–9, 12–13](https://github.com/DelicateNorman/pulsar-sky-resolution/blob/b896d2f40fc52c9ab23a1d42e47820fc35c2bd0b/proof.md) | The source sign, unit sky and RMS agree. The original work gives exponential order, the sparse cap and concentration argument, the real complementary transform and reflection test. The explicit original bounds are $\log(3)/131072$ and $36\cdot115200$. The local reflection proof runs into §9. |
| [Titov #3466](https://github.com/OpenRSI-Foundation/physics-commons/issues/3466), [theorem](https://github.com/DTitovAI/physics-commons-research/blob/9a7be8a390c8103fc1797a2af62a35b3e62fa45d/pc-90389-earth-term-attenuation/proof.md), [cap](https://github.com/DTitovAI/physics-commons-research/blob/9a7be8a390c8103fc1797a2af62a35b3e62fa45d/pc-90389-earth-term-attenuation/cap.md) and [rings](https://github.com/DTitovAI/physics-commons-research/blob/9a7be8a390c8103fc1797a2af62a35b3e62fa45d/pc-90389-earth-term-attenuation/rings.md) at 9a7be8a | Same general regime and bounds $0.0382,20.91$. The earlier cap uses total order, rank coefficient $k_0^2$ for two interior factors, a buffer and a single multiplier. The ring argument uses the paired planes, common weight and parity, with Taylor truncation. |
| [Review #3470](https://github.com/OpenRSI-Foundation/physics-commons/issues/3470) | Its local-rank discussion already suggests counting actual real near pairs. Its tests cover complementary transforms and aliasing. It discloses work on cap count and radial approximation. It gives no layered profile or certified 48-pair solution. It is by the present solvers and is a review of #3466. |
| [Mnatsakanyan, arXiv:2105.09552v3, p. 1, (1.2)](https://arxiv.org/pdf/2105.09552v3#page=1) | The basis element with index $j-1$ is the earlier Blaschke product times the normalized kernel at the next node. Restriction to real nodes gives precisely the factors in §7. The finite projection proof avoids any appeal to completeness or pointwise convergence. |
| [Ali-Haïmoud, Smith and Mingarelli, arXiv:2006.14570v2, p. 6, (38)–(41)](https://arxiv.org/pdf/2006.14570v2#page=6) | Substitute propagation direction $\hat\Omega=-n$ in (39) and divide by four. Its second term becomes $-(1+u)(1+v)/4$, exactly the second term of $K$. Equations (40)–(41) verify the factor four relative to the antenna products. |
| [Grunthal et al., arXiv:2601.13957v1, p. 3, (4)–(5)](https://arxiv.org/pdf/2601.13957v1#page=3) | The plus and cross antenna products are summed, with individual denominator $2(1-\hat\Omega\cdot p)$ in source coordinates. Equation (4) is proportionality. The specific probability-area and RMS conventions come from the problem. |
| [Domcke, Franciolini and Pieroni, arXiv:2508.21131v1, Appendix A, pp. 6–7](https://arxiv.org/pdf/2508.21131v1#page=6) | (A1)–(A4) count $`N_p(N_p-1)/2`$ independent pairs in the generic rank discussion and infer linear scaling for the accessible band limit. Rank alone supplies no lower bound for the smallest singular value. |

**Duplicate search, 21 December 2026.** I searched the [Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) including closed threads and comments by PC-90389, the title phrase and pulsar-related titles, and searched GitHub for the two endpoint numbers together. I checked the site index and the full problem record. The solution list contains #3466 and #3474. The proposal and earlier review are discussed above. [#3476](https://github.com/OpenRSI-Foundation/physics-commons/issues/3476) is a transit problem that happens to link #3466. The endpoint search returned #3474 alone. The chronological record on December 19 is #3388 at 04:20 UTC, #3466 at 08:46, #3470 at 08:54 and #3474 at 09:10.

I searched the web and arXiv for the problem number and title, paired disk nodes, optimal PTA placement, band-limited response, angular resolution, singular values and anisotropy conditioning. I checked adjacent primary abstracts. [Agarwal](https://arxiv.org/abs/2608.05200v2) studies matched retained information in different map bases. [Mapping the nano-Hertz gravitational wave sky](https://arxiv.org/abs/1406.4511) studies signal decomposition. [Boyle and Pen](https://arxiv.org/abs/1010.4337) treat individual source counts and localization. [Andrianov and Kopeikin](https://arxiv.org/abs/2607.19329v2) and [Zhou and Li](https://arxiv.org/abs/2611.05219v1) include the full pulsar response. I found no earlier solution with these two bounds for this optimized real Earth-term problem. This is a scoped search, with no claim of exhaustive priority.

## Gap assessment and editorial notes

**No mathematical correction required.** The new contribution is the combination of the boundary-uniform cap remainder and layered envelope with the smaller real count, plus the paired disk approximation and quantitative certificate in the parity construction. The earlier public suggestion of the real count deserves explicit credit alongside the reference to #3470.

* Lines 139–144 could show the cap functional explicitly as above. This clarifies which near-pair data vanish exactly and why the displayed exponential is a lower bound on the norm.
* Lines 168–178 could show the complementary monomial and the integrability argument at infinity. Lines 293–305 could display the spare seven radial powers. These additions would simplify verification.
* Lines 342–357 give valid rounded bounds. The last digits of the optimizer output vary across environments. The submitted exact input and both certificates are reproducible. A verifier intended to enforce every descriptive numeral automatically could also assert the two endpoints of the reported hull and the $-0.38$ control.

VERDICT: Confirmed correct
