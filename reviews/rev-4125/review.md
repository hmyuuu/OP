# Review of Physics Commons #4125 · PC-1039

**Recommendation — request a revision.** The submission reproduces, and the finite numerical inequalities have substantial independent support. The claimed proof of an **exact** asymptotic rate fails. The printed integration domain also makes the spectral identity false as written. Additional dispersion and interchange assumptions need to be stated or derived. These conclusions concern the claimed partial results. The author explicitly leaves the full problem open.

Reviewed [issue #4125](https://github.com/OpenRSI-Foundation/physics-commons/issues/4125) from the supplied target and the [nine-file submission at 8e1ee52](https://github.com/xiaohuang-6/pc-1039-scalar-bootstrap-aks/tree/8e1ee52d5c10a5d35fd20d472654628f88de80c9). Line numbers below refer to [proof.md](https://github.com/xiaohuang-6/pc-1039-scalar-bootstrap-aks/blob/8e1ee52d5c10a5d35fd20d472654628f88de80c9/proof.md) and [verify.py](https://github.com/xiaohuang-6/pc-1039-scalar-bootstrap-aks/blob/8e1ee52d5c10a5d35fd20d472654628f88de80c9/verify.py) at that commit. No public comment or submission was made.

| Claim | Assessment |
|---|---|
| All-even-spin positivity of the two specified dual weights | The analytic estimates and interval case coverage check out for these inputs. |
| Theorems 1 and 2 applied to amplitudes | Conditional on the projected dispersion identity and allowable exchanges. The hypotheses on line 21 need a bridge to lines 43–53. |
| Theorem 3 | The finite numerical table checks out. Correct the domain, justify the fixed- $s$ dispersion step and keep the strip and norm assumptions explicit. |
| Section 5 | The algebraic numbers are accurate. The reduction to a polynomial and the claimed exact screening rate are unproved. The comparison of two actual normalized constants on line 243 is false. |
| PC-1039 | The upper bound exceeds the numerical elastic benchmark. The conditional bounds involve a norm and finitely many production probabilities at one energy. There is no uniform bound on these quantities, extremizing sequence or proof of strict decrease in the full problem. |

## Decisive checks and required changes

### 1. The spectral domain has a second branch

Lines 173–188 use $`D(s,t)=\{a,b\ge4,\ b\le b^-(s;t,a)\}`$. Write $d=s-4,\ z(x)=1+2x/d=\cosh\theta_x$. The smaller root obeys $`z(b^-)=\cosh(\theta_t-\theta_a)`$. The definition therefore gives $`\theta_b\le\lvert \theta_t-\theta_a\rvert`$. The required inequality is $`\theta_a+\theta_b\le\theta_t`$. The absolute value matters.

Take **$s=12,\ t=64,\ a=400,\ b=5$**. The kernel polynomial evaluated at $b$ is

```math
 K=(64-400-5)^2-4(400)(5)(1+64/8)=44281>0 .
```

The midpoint of its two real roots in $b$ is $64+400+2(64)(400)/8=6864$. Hence $`5<b^-`$. This is an interior point of the printed domain, yet $`400>64`$ and $`400>17.676823`$. It contradicts the universal cap on line 186 in precisely the crossed strip used in the proof. This is a kinematic counterexample, independent of any amplitude model.

The forbidden region has positive measure. The $`Q_JQ_J`$ product formula integrates the outer variable from the **larger** root to infinity. For separated inputs concentrated near 400 and 5, the printed domain adds a positive contribution near 64 to the absolute integrand in line 174. Tonelli cannot remove it. The domain is also asymmetric in the two inputs. Use $a,b\ge4,\ z(t)\ge z(a)z(b)+\sqrt{(z(a)^2-1)(z(b)^2-1)}$, or add $a\le t$ to the smaller-root test. See [Martin–Roy, equations (9)–(15)](https://arxiv.org/pdf/1710.07140#page=2) and [Correia–Sever–Zhiboedov, equations (3.9)–(3.13), (3.18)](https://arxiv.org/pdf/2006.08221#page=19). Code lines 2230–2249 already start at the larger root. They bypass the defect in the text.

### 2. The asymptotic inference fails for the actual kernels

Lines 229–234 infer a degree- $K$ polynomial in $u^2$ from a large-spin, fixed-argument asymptotic. Already at $K=1$, with $z=(u+u^{-1})/2$,

```math
 Q_2(z)=\tfrac12(3z^2-1)\log\frac{1+u}{1-u}-\tfrac32z
       =\tfrac{16}{15}u^3+\tfrac{16}{35}u^5+\cdots .
```

Every subsequent odd power has a positive coefficient. Even after removing a common $u^3$, the series does not terminate. A fixed-spin tail equivalent at $u=0$, or a fixed- $u$ exponential equivalent as $J$ grows, gives no error estimate for signed sums with large cancellations. Code lines 1944–1965 only evaluate radicals.

For the **monomial model** the shifted Chebyshev calculation gives the stated per-spin factor $\sqrt{\chi(2R^2-1)}=\chi(R)$. Omitting spin zero requires treating the missing constant term, for instance by multiplying a degree- $K-1$ polynomial by $u^2$. This preserves the exponential rate in that model. The comparison at $`R>1`$ requires $`s>64/3`$ for this choice of threshold. The $R\to\infty$ comparison is formal with $t_{\rm MP}=16$.

A revision could restrict the conclusion to this model. For a physical rate, specify the extremal quantity, norm, admissible data and asymptotic limit. One route to a lower estimate is the integral transform

```math
 Q_j((u+u^{-1})/2)=\int_0^u
 \frac{y^j\,dy}{\sqrt{(1-y/u)(1-uy)}} .
```

It follows by expanding the last factor after $y=ur$ and integrating beta moments, or by the Legendre recurrence starting with $`Q_0,Q_1`$. The polynomial is **inside** the transform. One must control the transformed norm, signs and endpoint mass, and supply a matching upper estimate for an exact optimum. Section 4 gives a uniform lower estimate only from $289/42$, above $16/3$. The [cited paper, §5.2 and Appendix C](https://arxiv.org/pdf/2601.22145v1#page=46) distinguishes (5.5), its polynomial model, from (5.8)–(5.10), its physical-kernel discussion. Equations (C.13)–(C.18) use exact monomial moments.

**Line 243 gives a separately testable error.** Both entries divided there are lower bounds. Their quotient is about 2.57. Independent enclosures give

```math
 4.875<\mu_8^{(M_{-3})}/\mu_7^{(M_{-3})}<4.988.
```

The raw integral ranges are $0.608222701$ – $0.614777094$ and $2.997387223$ – $3.033510685$. The normalized ratio uses both actual sup norms as well. A raw ratio near 4.95 is plausible. The analogous squared Chebyshev expression at $289/42$ is 5.5064059564. Two finite entries cannot establish convergence.

### 3. Specify the analytic input to the two dispersion arguments

- **Lines 21, 43–48.** The $K_2$ term is obtained by eliminating $M(4/3,t)$ via crossing and a dispersion relation at fixed transfer $4/3$. The stated fixed-transfer range ends at zero. The calculation also uses $A_s(v,4/3)$ and its positive weighted integral. A converging angular expansion at each finite $v$ does not establish the large- $v$ bound or the required twice-subtracted representation there. State the larger dispersive domain or give a continuation argument with its hypotheses. When $t\le-4/3$, the subtraction value $u=8/3-t$ reaches the crossed cut. Continue the **combined** kernel or prescribe consistent boundary values. The removable pole for each even spin is correctly handled in the algebra.
- **Lines 21, 52–53.** The ellipse endpoints give a pointwise domain under appropriate axiomatic assumptions. Uniform summability through $v=4$, including angular arguments of order $1/(v-4)$, needs proof. Pointwise geometric convergence does not give a uniform integrable majorant there. The weights have simple zeros. Their zero extensions are Lipschitz and fail to be smooth at the endpoints. Hilbert-transform duality needs a specified pairing and control of the $s$-dependent angular factors. A useful simplification for $J\ge2$ is the exact cancellation of the averaged pole residue. With $x=1-(s-4)/(v-4)$, its averaged pole term is $(1+x)P'_J(x)/(J(J+1)(v-4)x)$, regular at $x=0$. Control the spin sum of these regularized terms and treat $J=0$ separately. On the high-energy tail the asserted $v^{-3}A_s(v,4/3)$ integrability suffices. Supply that input and the local threshold estimates, or assume the smeared Roy identity directly.
- **Lines 23, 166–180.** Full Froissart–Gribov projection at $s=64+i0$ needs a crossed dispersion relation at that boundary value, including absence of any arc or subtraction contribution of spin two and higher. Convergence of the discontinuity integral alone only controls the cut term. A quadratic term in the dispersion variable illustrates what such a test cannot detect. This observation is not a counterexample amplitude. The strip hypothesis covers only part of the cut. State the full projection as a hypothesis or prove it with the required growth and boundary controls. Also, the parenthetical implication from little- $o$ to absolute convergence is insufficient by itself. A magnitude $t^2/\log t$ has the stated little- $o$ behavior and a divergent $t^{-3}$ integral. The separate integrability assumption should stay.
- The ellipse enlarged by **elastic equality** and the equality itself should be distinguished from the relaxed disk constraint. Where lines 14, 21 and 23 differ, use the weaker assumption only for conclusions proved from it. The first two theorems can be read as dual implications given line 53. I found no counterexample to their numerical inequalities under that reading.

## Proof and implementation audit in line order

| Proof lines | Code lines | Check |
|---|---|---|
| 3–19 | 2214–2226 | From $`\lvert 1+i\rho f\rvert ^2=1-2\rho\mathrm{Im}f+\rho^2\lvert f\rvert ^2`$ the two inequalities and phase formula follow for $`s>4`$. At threshold take limits. Orthogonality and the identical-pair factor give $`\sigma_{\rm el}=8\pi\sum(2J+1)\lvert f_J\rvert ^2/s`$. Subtraction from the optical theorem gives $8\pi/(s-4)$ times the weighted sum of production probabilities. |
| 21–37 | — | See the analytic qualifications above and citation audit below. “Unconditional” has only the limited meaning of avoiding a higher conjectured multiparticle threshold. |
| 43–53 | 2173–2211 | With the requisite dispersion inputs, folding removes the factor two in the angular average. The subtraction constant projects to $2\lambda$. Integration against a weight of mass $1/2$ gives line 53 with both negative tails. The two-subtraction denominators give precisely $`K_1,K_2`$. |
| 57–70 | 149–199, 323–401 | Expand $1/(v-x)$ about $4/3$. The three linear terms cancel. For $`v>12`$ the remaining terms give the stated positive lower bound. The $t,u$ intervals together produce $\log(1+8u/v)/(4u)$. Integration by parts for the log term and division of $w(u)-w(u_v)$ give the closed form and its PV sign. At $v=4,12$ use the vanishing-weight limit. |
| 72–81 | 223–303, 402–501 | Both common-denominator identities hold. Read rational formulas off their poles. For $`s>v`$ the signs agree in the divided difference since $`x_t+x_0=2(v-8/3+t)/(v-4)`$. Its limit is $`2P'_J(x_0)/(v-4)`$. The $2v+t-4$ sign requires $s\le12$ over the folded range. It limits this argument and does not prove universal optimality of that cutoff. |
| 85–91 | 200–303, 776–847 | The positive coefficients, scaled difference of powers, derivative sum and Bessel derivative estimate follow by the Legendre recurrence and the cosine integral. The product deficit is bounded by $(k^3-k)/(3M)$, capped at 1. The ratio $13/10$ applies to successive **error majorants**, not to $`c_{k+1}/c_k`$ after $c_k=0$. The implemented geometric tails are sufficient. $P_0$ is constant in $x$. |
| 92–105 | 1130–1204, 1521–1548, 1690–1746 | The Laplace subarc and $\phi_0$ estimates hold for $`e^{\alpha-\theta}\le\gamma_0<1`$. The log derivative of $g$ has the claimed sign. $`s-v>(s-4)/2`$ gives $c_u/4$. Both partial derivatives of $K_{12}$ and its lower-edge derivative have the required signs on the actual triangle $s\le12$. |
| 113–136 | 149–192, 2266–2278 | Both coefficient vectors, endpoint factors and exact masses agree. The stated 10 and 5 are degrees of the inner Bernstein polynomials. The full weights have degrees 12 and 7. The deficit is the Cauchy–Schwarz support function of the unit disk minus its attained value. With $\rho=\sqrt{(s-4)/s}$, substitution of the cross section gives exactly the $1/(16\pi)$ coefficient. The truncated sum in line 126 excludes $J=0$. |
| 140–150 | 736–774, 1207–1247, 1839–1855 | All six rational moments agree by beta integrals. The factor bounds follow by bounding each dimensionless factor at fixed $v$, then taking the adverse endpoint in $1/v$. The lower expressions reduce to $`(1-4/(3v))^2/[(1+a/v)(1-8/(3v))]`$, $a=8,4$, decreasing in $1/v$ here. Alternation gives 0.36 in 1a. In 1b $M\ge10229.76$ suffices for the eight-term cutoff after the constant. |
| 151 | 1255–1296 | The $48\times24\times24$ cover uses a mid-argument Bessel enclosure, sign-dependent $K_1$, positive $I_0$, and subtracts both moment errors. The independent series test below avoids Bessel comparisons. |
| 152 | 933–1039, 1307–1434, 1782–1838 | $v\ge12$ gives $`\lvert P_J(x_t)\rvert \le1`$. The positive $I_2$ and increasing $`P_J(x_0)`$ cover all spins above each threshold. Lower spins use the alternating bound, Bessel comparison or interval bisection. The single skipped initial slice is covered explicitly in two pieces at 12.25 using the endpoint quotient $w/(1-u)$. The description of step size is wrong. Code uses $\max(20,\lfloor v/16\rfloor)$, so the first step at 200 is 20. The boxes still touch. The floating small-spin comparison agrees with the exact rational criterion on all integer left endpoints from 200 to 4000. Below 200 the relevant endpoints are half-integers or integers with exact-threshold spacing at least 0.08 apart from ties. |
| 153–154 | 904–932, 1042–1204, 1442–1570 | For $`4<v\le5.2`$, the large-negative- $t$ cells supply a positive $`P_J(x_t)K_1`$ term. Code also charges the negative $K_2$ against $M_{\rm mid}$. At the transition it bounds the combined $K_{12}$. The symmetric PV piece has no log on $[4,2v-4]$. The tail uses $c_u/4$ where $`\lvert x_t\rvert >1`$. In the direct calculation the exact rational log coefficient is identically zero since $`\int_0^1P_J=0`$ for even $J\ge2$. The power division and derivative enclosures cover $d\to0$. |
| 155 | 1573–1779 | For $v\ge5.2$, the three cell types are below, above or straddling $v-8/3+t=1/4$. Straddlers take the smaller lower bound and charge the possible negative piece. The $v$-variation bound uses the larger of the two opposite-sign derivative contributions. For $v\ge8$, $`\lvert x_t\rvert \le1`$ and the endpoint logarithm is bounded by vanishing of $w(12)$. The comparison of consecutive $J(J+1)/q^J$ terms makes the infinite spin tail valid past the accepted threshold. |
| 156–158 | 583–707, 2284–2298 | $s=4+8r^2$ gives $`ds/\rho=8\sqrt{2(1+2r^2)}\,dr`$. The sign of the added penalty is correct. The smooth logarithm integral decreases, Bernstein derivative bounds enclose the PV polynomial and weight, and the endpoint estimates handle $u\log u$. Lines 697–705 take the larger of two bounds for the jump cell. “Exact splitting” is inaccurate but the maximum is safe. |
| 166–181 | 502–540, 2214–2251 | Projecting the two crossed denominators with $`\int_{-1}^1P_J(x)/(z-x)\,dx=2Q_J(z)`$ gives $`C=1/[4\pi^2(s-4)]`$. For the corrected support, the product identity and $Q_J=O(t^{-J-1})$ give absolute convergence under the stated moment assumption. The convolution prefactor is $\rho C/2$. Thus $`s_{\rm el}(64)=256/15>16`$, and the remaining spin coefficient is $240\pi^2/(2\rho_2(64))$. The analytic and support caveats above apply. |
| 182–188 | 1925–1941 | On the corrected domain, $\theta\le3\theta_0$ bounds both inner angles by $2\theta_0$. The triple-angle formula yields $4(3t+4)^2/(t-4)^2$, decreasing to $`676/9>64`$ at 16. The physical cap grows with $t$ since $K$ increases with $t$ at fixed outer energy on that branch. Its endpoint is $`17.6768225378<64/3`$. Both crossed boundaries exceed the relevant $t$. With absorptive convergence the positive even-wave expansion then gives the stated lower bound throughout the strip. Use almost-everywhere statements at thresholds. |
| 189–192 | 1915–1984 | $K$ decreases in both square coordinates. At $11/2,11/2$ its first zero is $4+121/42=289/42$, on the correct branch. The opposite corner gives $3072-4096/(t-4)$. Multiplication by $(16\pi)^2$ gives $w_{\rm el}=1/\sqrt{t(3t-16)}$. No Cauchy–Schwarz loss occurs in this square restriction. |
| 196–202 | 1986–2005, 2085–2100 | Sum the spin identity with signed coefficients. Discard negative coefficients only on the probability side. Bound the absolute remainder pairing by $`N_\infty\int t^{-3}\lvert d\rho\rvert`$ or $`N_2(\int t^{-2}\lvert \rho\rvert ^2dt)^{1/2}`$. The latter requires a density. The substitution $y=16/t$ gives the stated $1/4$. Rearrangement gives the conditional square-root bound, with $\mu$ divided by a norm upper bound and $\kappa$ by a lower bound. |
| 204–206 | 849–901, 2008–2081 | $15/49$ and $135/199$ are the extreme disk moduli and $`(135/199)^2<0.461`$. For $k\le8$ the post-140 ratio is at most $`149(0.64)/141<1`$. Cauchy bounds the tail coefficients. The implementation uses a degree-four midpoint polynomial with interval fifth-order remainder, 96 sections and eight subcells each. With $F=t^3H$, the squared norm integrand is $y^2F^2/16^3$. The maximum of subcell lower bounds is a valid lower bound on the supremum. |
| 208–223 | 2102–2133 | All eight rows agree numerically with the replay. The probability condition $\varepsilon=0$ must carry through the final examples, including $K=8$. The unrounded lower bound on the critical norm is strictly above 50.1431. |
| 227–253 | 1944–1965 | Both radical tables pass. The exact rate and ratio claims fail the tests above. Growth of $\kappa_K$ for an unspecified continuation beyond eight kernels is unproved. Even a bounded remainder above the tested cutoffs need not be excluded by the finite inequalities. |

## Numerical replication

The disposable copy ran `sh verify.sh` with Python 3.14.7 and python-flint 0.9.0, 192 bits and assertions enabled. Exit 0 in 239.34 s. Both elapsed-time fields differ from the pinned 448.03 s. Every other byte agrees. The README and candidate metadata instead say 452.2 s. The trajectory has 280 JSON records, 52 marked for possible truncation, and its last output ends with the pinned log. I parsed the trajectory as data. No historical command was executed.

| Quantity | First weight | Second weight |
|---|---:|---:|
| $`C_1/C_2`$ | 4.747956178 | 4.770167278 |
| Cases 1a, 1b, 1c, replay lower bounds | 12.743633, 4.587287, 4.369254 | 13.266038, 4.652220, 9.430375 |
| Linear lower coefficient | 4.056424 | 4.222711 |
| Case 2 boxes / maximum tail threshold | 2485 / 150 | 1702 / 130 |
| Case 3 boxes / maximum tail threshold | 770 / 36 | 651 / 36 |
| Darboux upper before decimal ceiling, approximate | 2.747520774926788 | 0.969884394807449 |
| Independent 4096-cell enclosure, rounded outward | [2.728883, 2.733957] | [0.957744, 0.961586] |
| Independent GL144 diagnostic | 2.7314183038 | 0.9595664359 |

The threshold conclusion at 2.66 uses the internal $D_2$ upper bound. It gives $5(2.66-D_{2,\rm hi})=8.45057802596\ldots$, hence 8.450578. Substitution of 0.969885 alone gives 8.450575. The ceiling is $2\sqrt{1.5(5.5)}+8\mathrm{asinh}(\sqrt{1.5}/2)=10.3798040883\ldots$, so the quoted fraction exceeds 81%. The same distinction between internal and displayed numbers matters for the derived table entries.

**What was checked independently.** `verify_review.py` runs with the standard library. Its default checks use the two small weight vectors, exact rational tests, separate dual integration and an analytic $K=1$ example. With `--pinned-dir PATH` it also reads the submitted coefficients and output, recomputes all eight kernels, compares the paper table and checks six core source hashes. It does not import the submitted verifier. `verification_output.txt` contains the verbatim replay, a second guarded run, both independent modes, all negative controls and the short guard wrapper.

- For the middle large- $v$ range I integrated the Legendre series termwise using exact beta moments on 240 slices of $\tilde\lambda^2$. The $`P_J(x_t)`$ lower polynomial ends at odd order 11. Subsequent magnitudes decrease because the argument bound is 10.24 and the factorial ratios dominate. For positive terms I used the product-deficit lower bound, for negative terms the coefficient upper bound 1, and for $`P_J(x_0)`$ positive orders through 8. The cost of replacing the scaled $`K_1/c_1`$ by 1 is bounded by $`C_1\max(1-k_{1,l},k_{1,h}-1)`$. The resulting lower bounds are 19.973305 and 21.218766.
- The dual enclosure uses local Taylor bounds on the weight and PV quotient with global second-derivative Bernstein bounds. The smooth log integral has absolute derivative at most $1/(2v^2)$. The independent calculation uses 72-digit Decimal arithmetic with $10^{-32}$ padding per cell. The GL check instead subtracts the moving pole before integration. The additional 664 positive finite-spin evaluations at two quadrature orders are **diagnostics**. Exhaustive coverage of Cases 2 and 3 rests on the reviewed interval code and replay.
- For the screening kernels put $p=30/(30+t)$. Neumann's integral gives $H=p^3P(p)$, with coefficient of $p^{n-2}$ in $P$ equal to $`\sum_j\alpha_j\int_0^1 x^n P_j(x)\,dx`$ for even $n\ge2$, using the coefficient indexed by spin $j$. Rodrigues' formula gives consecutive moment ratio $(n-j)/(n+j+3)$ from $j$ to $j+2$. The omitted absolute moments are bounded by 1. I used $n\le160$ on the tail and $n\le352$ on the elastic interval with geometric remainders. Bernstein subdivision bounds $27000(1-p)^3P(p)$ on $[0,15/23]$. I integrated $27000p^2(1-p)^2P(p)^2$ directly and bounded the norm error by the triangle inequality. The Bernstein coefficients of the truncated $H$ increase on $[15/23,45/53]$. Endpoint sums with a uniform error allowance bound the objective. The integer calculations account for coefficient conversion and subdivision floors.

| K | Independent $N_\infty$ ≈ | Independent $N_2$ ≈ | Raw integral range, rounded outward |
|---:|---:|---:|---:|
| 1 | 1.0000000000 | .0011998996 | [.000022176, .000022243] |
| 2 | 1.0000087673 | .0083496561 | [.000460329, .000462122] |
| 3 | 1.0001049382 | .0059572627 | [.001388170, .001395568] |
| 4 | 1.0000743749 | .0059062749 | [.005711225, .005750246] |
| 5 | 1.0002517669 | .0061979454 | [.026307164, .026522499] |
| 6 | 1.0006186949 | .0062903772 | [.125245489, .126434078] |
| 7 | 1.0007482022 | .0063250493 | [.608222701, .614777094] |
| 8 | 1.0007172595 | .0063414969 | [2.997387223, 3.033510685] |

The paper's 112 non-index cells match numerically, including both endpoints in each interval. The independent enclosures support the minimum $H_K$, both norm intervals, both $\mu$ and $\kappa$ directions, the $M=1,10$ limits, both remainder lower bounds and the critical norm in **each** row. In particular the $K=5$ limit 2.302375 and $K=8$ limits 1.208751 and 1.725245 survive. At $K=8$ the reported 50.06392, 7862.007 and strict cutoff 50.1431 survive as conditional consequences. The table's different formatting means “verbatim” is too strong.

## Verifier limitations and controls

**Rounding.** Lines 70–103 convert a binary endpoint to a radius-free 30- or 40-digit string before applying Decimal floor or ceiling. The conversion can discard which side of a decimal grid point the endpoint occupies. At $1-2^{-160}$ the two lower helpers return 1. At $1+2^{-160}$ the upper helpers also return 1. These are wrong directions. In the second full run I extracted the exact dyadic value $m2^e$ from each endpoint and compared the printed number to it as a rational. **All 154 actual calls passed.** Preserve the comparison as an assertion or implement floor and ceiling on the exact dyadic fraction.

**Diagnostics.** Lines 710–733 use Newton midpoints with no root enclosure or quadrature remainder. The four replay discrepancies are $`1.9783242\,10^{-41}`$, $`2.1341083\,10^{-20}`$, $`6.1153406\,10^{-36}`$ and $`1.5556138\,10^{-17}`$. They compare numerical approximants. Lines 2139–2170 integrate the already angle-integrated smooth kernel in one dimension. Lines 2173–2211 use a test amplitude with infinitely many spins but explicitly sum $J=0,2,\ldots,34$. Lines 2214–2251 test spins 2, 4, 6 for the crossed pole and 2, 4 for the product formula. Neither the quadrature error nor the omitted test spins are certified by these tests. This limitation is separate from the exhaustive dual positivity loop. The unused helper at 1858–1904 does not establish the domain in line 177.

**Acceptance conditions.** The driver at 2261–2334 checks thresholds 2.75 and 1.10, iterates over kernels present in the file, and prints a summary using the last row. It does not assert every advertised constant, the precise ordered set of eight $K$'s or every metadata field. Use ordinary Python with assertions enabled. The independent comparator checks the data against the paper even when a generic success banner would be insufficient.

**Negative controls.** A separate run of the unchanged submitted code with the second entry of the first Bernstein vector set to $-1$ stopped at line 2270, exit 1. Eight independent `--mutate` runs each exited 1. They change a positive weight, reverse a kernel sign, omit the physical branch restriction, start the square too early, introduce odd spin, demand the stronger threshold value from the rounded bound alone, shrink a known supremum bound or use the upper divisor for $\kappa$. Both unmutated modes exited 0. No pinned source files are redistributed with the independent checker.

## Primary sources and priority

The [public problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1039) is a dynamic shell. I read its [public source record PC-001039](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/main/data/commons/p/51.json) directly. It asks about attainability with full production channels and a sharp bound or strict decrease. The present partial result is germane. It imposes extra dispersive and spectral hypotheses.

| Primary work opened | What the source supports |
|---|---|
| [Paulos et al., 1708.06765](https://arxiv.org/pdf/1708.06765) | Higher-dimensional scalar primal construction, couplings and elastic saturation. See the higher-dimensional examples and Appendix D.5. |
| [Guerrieri, Penedones and Vieira, 1810.12849](https://arxiv.org/pdf/1810.12849) | Four-dimensional $O(3)$ pion bootstrap and scattering lengths. This is methodological context for a different external multiplet. |
| [Martin and Roy, 1710.07140](https://arxiv.org/pdf/1710.07140#page=2) | Equations (9)–(15) supply the triangular domain, cap and positivity. Equation (17) concerns high-energy inelasticity. Equations (20)–(21) retain a contour term for a truncated Froissart–Gribov projection. |
| [Correia, Sever and Zhiboedov, 2006.08221](https://arxiv.org/pdf/2006.08221#page=19) | Section 3 gives the support step function, product identity and spin/convergence qualifications. Figure 4 shows both elastic curves. This source supports the corrected domain. |
| [He and Kruczenski, 2103.11484](https://arxiv.org/pdf/2103.11484) | Section 3 treats a regularized convex problem and its dual. The role of regularization matters in comparing bounds. |
| [Guerrieri and Sever, 2106.10257v2](https://arxiv.org/pdf/2106.10257v2#page=10) | Equation (8) and Appendix A give the subtracted kernels. Figure 4, Appendix G and the main discussion support the $2.7272$ numerical comparison, $2.75$ attribution to their [26], $\mu_e^2=12$ and a spin cutoff. Figure 4 labels extrapolation in $L$, while the body describes power-law extrapolation in $N_w$ at $L=0,2,4$. Report that distinction. This earlier numerical value is smaller than 2.747521. |
| [Kruczenski, Penedones and van Rees, 2203.02421](https://arxiv.org/pdf/2203.02421#page=4) | Higher-dimensional scalar optimization, near-elastic saturation and the obstruction from particle production. |
| [Elias Miró, Guerrieri and Gümüş, 2210.01502](https://arxiv.org/pdf/2210.01502#page=28) | Section 4 compares positivity, linearized unitarity and dual bounds. It does not establish the specific finite certificates. |
| [Antunes, Costa and Pereira, 2301.13219v2](https://arxiv.org/html/2301.13219v2) | Direct v2 HTML, discussion of Figure 11, confirms the approximate 2.66 relaxed benchmark. The [later PDF](https://arxiv.org/pdf/2301.13219#page=6) agrees. |
| [Gümüş, Leflot, Tourkine and Zhiboedov, 2601.22145v1](https://arxiv.org/pdf/2601.22145v1#page=49) | Section 4 gives 2.384. Table 2 gives 2.661336 for the elastic computation and 2.657629 at $J_{\min}=10$ with input from $c_0=40\pi$. These are numerical benchmarks. Section 5.2 explicitly freezes backreaction and drops crossing for the screening input. Appendix C uses all monomials starting at zero. |
| [Elias Miró, Guerrieri and Gümüş, 2605.06613v1](https://arxiv.org/pdf/2605.06613v1#page=24) | The cusp table gives 2.66 at B. It supports the benchmark precision stated there. |
| [Roy, Phys. Lett. B 36 (1971), 353–356](https://www.infomall.org/sites/dsc/jpac/ScatteringRef/1970s/EXACT%20INTEGRAL%20EQUATION%20FOR%20PION-PION%20SCATTERING%20INVOLVING%20ONLY%20PHYSICAL%20REGION%20PARTIAL%20WAVES%20-%20Roy%20-%201971.pdf) | Original text uses the two-subtraction framework for $`\lvert t\rvert <4`$ and crossing to eliminate subtraction functions. This helps identify the input missing from line 21. |
| [Martin I](https://link.springer.com/article/10.1007/BF02720568) and [Martin II](https://link.springer.com/article/10.1007/BF02719361) | Opened the publisher summaries. Part I discusses the enlarged analytic domain and additional use of elastic unitarity. Part II concerns the pion amplitude and extensions with exceptions. Springer lists both volumes in 1966, while Guerrieri–Sever cite I as 1965. I could not inspect the paywalled full proofs. |
| [López and Mennessier, Nucl. Phys. B 118 (1977), 426–444](https://doi.org/10.1016/0550-3213%2877%2990237-1) | I opened the [publisher record](https://api.elsevier.com/content/article/pii/0550321377902371) and read the [Elsevier abstract via INSPIRE](https://inspirehep.net/literature/110068). The abstract identifies the symmetric-point bound. The original numerical table was inaccessible through the publisher and archive routes. I verified the value 2.75 through Guerrieri–Sever Figure 4 and reference [26] only. |
| [Aks, J. Math. Phys. 6 (1965), 516–532](https://doi.org/10.1063/1.1704305) | Opened the [original issue scan, p. 516 onward](https://electronicsandbooks.com/edt/manual/Magazine/J/Journal%20of%20Mathematical%20Physics/PDF/V06/JMP1965V06N04.pdf#page=23). The theorem excludes nontrivial scattering with production absent under its analytic hypotheses. It gives no uniform numerical gap at the relaxed supremum. |

**Duplicate search.** On 2026-12-21 I searched the public [Physics Commons issue tracker](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-001039%22) across states for both problem identifiers, “Aks screening”, “scalar S-matrix”, “S-matrix bootstrap”, “particle production”, “quartic coupling”, “Mennessier”, 2.747521, 2.7272 and 2.661336. The exact padded ID and 2.747521 each returned only #4125. The unpadded ID also matched unrelated items. I found no earlier solution addressing this result. Web and arXiv searches for the bound, screening, inelasticity and dual quartic optimization led principally to the works above. The dual framework, strip positivity and Chebyshev model have clear antecedents. The explicit weights, interval coverage and finite even-spin table appear distinct within this search. I would remove absolute priority language. The supplied directory contained only the target file. I did not inspect unrelated local ledgers or rely on their claimed counts.

**Disposition.** Retain the numerical certificates with their analytic prerequisites. Correct the spectral support everywhere, supply the missing dispersion and exchange arguments, and withdraw or prove the physical asymptotic claim. Correct the normalized-ratio comparison, rounding helpers, diagnostic descriptions, degree labels and runtime metadata.

VERDICT: Found a gap or error
