# Profiling a power correction can amplify a change of perturbative scale in thrust

**PC-11662 · Partial Result**

## 1. Question and scope

How large a change in the extracted coupling can originate in bins *away* from the Z pole when the high-statistics Z-pole theory is unchanged? And how much freedom in the shape of a leading power correction would be needed to move a fit by the 0.0045 difference between 0.1136 and 0.1181 on the [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-011662/)?

I give a reproducible comparison on measured data with a controlled change of one ingredient at a time. The main results are a paired fixed-moment and free-moment scale test, and bounds over an infinite-dimensional class of cumulative power corrections. The polynomial sign argument below is also applicable to other bin templates with the same dependence on the parameters.

Everything numerical in the theorems pertains to the finite model defined below, including the rounded inputs. In particular, neither scale choice is identified with a particular published extraction. I use the name $a$ for the five-flavour $\overline{\rm MS}$ reference coupling, with reference energy $Z=91.2$ GeV as in the data. I use GeV throughout for energies and the fitted shift moment $H$. The fitted variable $\tau=1-T$ is dimensionless.

### Theorem 1. Paired refits

Take the 28 bins, two weights, four-cell interpolation and first-power model of Sections 2–4. Compare the cubic prediction at a common scale $Z$ (labeled 3 in the program) to the cubic hard coefficients at $\mu=Q$ with running coupling (RG). For the flat profile, freeze $H$ at the common-scale optimum rounded to six decimals, or fit it separately in each calculation. All these minimizers are unique. The following numbers are rounded.

| Weights | Frozen $H$ | $a_3$ free | $a_{\rm RG}$ free | $H_{\rm RG}$ free | Frozen shift | Free shift | Free / frozen shift |
|---|---:|---:|---:|---:|---:|---:|---:|
| Diagonal | 1.192849 | 0.11376707 | 0.11818051 | 0.844826 | 0.0004465432 | 0.004413440 | 9.88357 |
| Minimum overlap | 1.066795 | 0.11367860 | 0.11709145 | 0.863403 | 0.0005856706 | 0.003412848 | 5.82725 |

The change has support only in the 20 higher-energy bins before the refit. For example, at the same $a=0.116$, $H=1$ and flat profile, RG reduces their predictions by 1.5045% to 3.1679%. The eight Z bins are identical functions of both fit parameters. The large change in the free fit requires a simultaneous decrease of $H$. This is one mechanism by which a correction at higher energies can affect even a determination strongly weighted toward the Z pole.

### Theorem 2. Profile dependence and a curvature threshold

Write T for a shift of the cumulative distribution, D for a shift of the local density with inclusive renormalization, and $+$ and $-$ for the rising and falling double quadratics of Section 4. The following are **refitted couplings**, with the same data and free $H$ in every column.

| Order | Weights | Flat | T+ | T− | D+ | D− |
|---|---|---:|---:|---:|---:|---:|
| 3 | diagonal | 0.11376707 | 0.11601172 | 0.11200017 | 0.11337801 | 0.11418143 |
| 3 | minimum overlap | 0.11367860 | 0.11503469 | 0.11285689 | 0.11347267 | 0.11391897 |
| RG | diagonal | 0.11818051 | 0.11996941 | 0.11677546 | 0.11787069 | 0.11851196 |
| RG | minimum overlap | 0.11709145 | 0.11846642 | 0.11623894 | 0.11687906 | 0.11733725 |

For T, allow any $C^1$ profile $h$ equal to one through 0.11 with $h'$ Lipschitz of constant at most $K$ up to 0.15. Impose no monotonicity and use one profile at all energies. With $K_0=40000/529$, the exact maximum in each row occurs for T+. The minimum occurs for T− in the first three rows. In the fourth the minimum lies strictly between 0.11623500 and 0.11623894. Consequently **even the largest upward shift is less than 0.002245**. No condition on the profile beyond 0.15 is used in this bound.

Let $K_*$ be the infimum of $K$ for which some T profile raises that row's own flat optimum by at least 0.0045. It is bracketed below. The last two columns show what it costs to realize the target using the positive quadratic at the upper bracket, with $H$ refitted. Loss is the weighted sum of squared residuals.

| Order | Weights | Open interval for $K_*$ | Flat loss | Witness loss |
|---|---|---:|---:|---:|
| 3 | diagonal | (151.573970, 151.573971) | 17.95881 | 21.96505 |
| 3 | minimum overlap | (220.951295, 220.951296) | 21.48206 | 30.29083 |
| RG | diagonal | (200.859730, 200.859731) | 15.81793 | 17.84480 |
| RG | minimum overlap | (225.202419, 225.202420) | 21.06470 | 27.34910 |

These are thresholds for the **location** of a minimum. No loss cut is imposed. The witnesses change $h(0.15)$ by about 12.1% to 18.0%, compared with 6.05% for T+. The bounds concern curvature, not a necessary point value for arbitrary profiles. The curvature prior is motivated by a published ansatz and has no claimed first-principles QCD status.

## 2. Data, weights and external inputs

The experiment measures thrust with the standard momentum definition
$$
T=\max_{|\mathbf n|=1}\frac{\sum_i |\mathbf n\cdot\mathbf p_i|}{\sum_i|\mathbf p_i|}.
$$
I keep the published observable in both arms. There is no conversion of tracks or bins to another mass prescription. For the definition, the standard scheme attribution and the treatment of the two systematic errors see [arXiv:2301.03607, Eq. (2.1), Sections 6.1.1 and 6.3](https://arxiv.org/pdf/2301.03607). The theory coefficients are massless. Keeping one definition fixed removes an explicit change of scheme from this comparison. It supplies no estimate of the actual mass corrections.

The numerical inputs in `LEP1` and `LEP2` come from [ALEPH, HEPData 12794 v1](https://www.hepdata.net/record/ins636645), [Table 54](https://doi.org/10.17182/hepdata.12794.v1/t54) and [Tables 55](https://doi.org/10.17182/hepdata.12794.v1/t55), [56](https://doi.org/10.17182/hepdata.12794.v1/t56), [57](https://doi.org/10.17182/hepdata.12794.v1/t57), [58](https://doi.org/10.17182/hepdata.12794.v1/t58), [59](https://doi.org/10.17182/hepdata.12794.v1/t59), [60](https://doi.org/10.17182/hepdata.12794.v1/t60), [61](https://doi.org/10.17182/hepdata.12794.v1/t61). Use whole bins contained in $[6/Q,0.15]$. Endpoints in the table are given in hundredths of $\tau$.

| $Q$ | Edges | Count |
|---|---|---:|
| 91.2 | 7, 8, 9, 10, 11, 12, 13, 14, 15 | 8 |
| 133 | 6, 8, 12 | 2 |
| 161, 172, 183, 189, 200, 206 | 4, 6, 8, 12 | 18 |

Table 54 is in $T$ and its order is reversed. The Jacobian magnitude is one. All entries $y_i$ are normalized densities averaged over bins. Denote the statistical error by $s_i$ and the sum of squared systematic errors by $v_i$ (two terms at $Z$, one elsewhere). Use $W=C^{-1}$ with independent energy blocks. Within a block take either
$$
 C^{\rm diag}_{ij}=\delta_{ij}(s_i^2+v_i),\qquad
 C^{\rm min}_{ij}=\delta_{ij}s_i^2+\min(v_i,v_j).
$$
Both are positive definite because the second term in the latter is the Gram matrix of the indicators of $[0,v_i]$ and all $s_i>0$. Minimum overlap follows a familiar prescription in the cited Section 6.1.1. Here statistics are independently weighted in both cases. Neither matrix claims to reconstruct the full covariance of normalized, unfolded data. There is no theory error in $W$.

The other numerical source is [arXiv:0904.1077, Table 1 and Section 3](https://arxiv.org/pdf/0904.1077). `ABC` gives the central values of $\tau$-weighted LO, NLO and NNLO coefficients normalized to the Born cross section for 23 successive width-0.01 cells with centers 0.025 to 0.245. I interpret them as cell means of the weighted densities and condition on their printed values. Their Monte Carlo and slicing uncertainties are **not propagated**. The input formulas for perturbative normalization, scale dependence and the beta function are external QCD results from Eqs. (19)–(23) there. This work does not derive those results. The spectral interpolation, weights and fit below specify an independent numerical experiment.

## 3. Constructing the two predictions

Use $p_{\pi}=3.14159265359$ and $z=1.20205690316$ as finite values of $\pi$ and $\zeta(3)$. Set $x=a/(2p_{\pi})$, $b_0=23/3$, $b_1=116/3$, $b_2=9769/54$ and $L=\log(Z/Q)$ rounded to 12 decimal places. For each table triple $A,B,C$ form
$$
 B_t=\frac{3(243/4-44z)+1/4+5(8z-11)}3,\quad
 D_2=B-2A,\quad D_3=C-2B+(4-B_t)A .
$$
Indeed multiplying the Born-normalized series by $1-2x+(4-B_t)x^2$ gives those coefficients through $x^3$ at $Q$.

For **3** the mean of $\tau f$ in this cell is
$$
 m=A x+(D_2+b_0LA)x^2+
 [D_3+2 b_0 L D_2+(b_1 L/2+b_0^2 L^2)A]x^3 .
$$
For **RG** use $m=A X_1+D_2 X_2+D_3 X_3$, where $X_k$ is the explicit polynomial approximation of Section 7 to $u(-L)^k$, for
$$
 u(0)=x,\qquad u'(t)=b(u)=-b_0u^2-\tfrac12 b_1u^3-\tfrac14 b_2u^4.
$$
Expanding the evolution gives $u(-L)=x+b_0Lx^2+(b_0^2L^2+b_1L/2)x^3+O(x^4)$. Thus the two **underlying perturbative prescriptions** agree through NNLO. The verification separately controls the approximation to evolution. At $Z$ the polynomial powers are exact. Using a common scale across energies is a deliberately correlated scale test that reaches $\mu/Q=91.2/206$ at the top energy. It is not an assertion about a recommended scale band.

### Reconstruction from weighted bins

Let $w=1/100$, cell $j=[jw,(j+1)w]$ and $v=\tau/w-j$. Denote the weighted means above by $m_j$. Use shared edge values
$$
 e_j=\frac{7(m_{j-1}+m_j)-m_{j-2}-m_{j+1}}{12jw},\quad 4\le j\le23 .
$$
This four-cell stencil recovers the center-edge value of any cubic weighted density. Odd powers about the edge cancel, constants are reproduced, and for the quadratic the two same-side cell averages are proportional to 1 and 7. Division by $jw$ converts to $f$. Let $c_j=(j+1/2)w$, $d_j=e_{j+1}-e_j$. On cells 4 through 22 take
$$
 f=e_j+d_jv+k_jv(1-v),\qquad
 k_j=\frac{6}{c_j}\big[m_j-c_je_j-w(j/2+1/3)d_j\big].
$$
The mean of $\tau v(1-v)$ is $c_j/6$, proving exact recovery of $m_j$. The unweighted cell mean is $e_j+d_j/2+k_j/6$. Average these with equal cell weights within each experimental bin to get $F_i(a)$. The program checks continuity, both integral identities, positivity and total reconstructed mass below one over the reconstructed segment. For positivity the quadratic Bernstein controls in $v$ are $e_j,e_j+(d_j+k_j)/2,e_{j+1}$.

For the normalized density prescription it suffices to extend $f$ outside $[0.04,0.23]$ to a continuous piecewise smooth nonnegative density of integral one, zero at 0 and 0.5. Such an extension exists by tapering the endpoint values over arbitrarily small lengths and adding a nonnegative bump for the remaining mass. No fitted edge or integral against $h'$ below depends on the extension.

## 4. Two ways to apply a varying power correction

The window, onset and transition are motivated by [arXiv:2412.15164, Eqs. (5.5), (5.7) and Fig. 16](https://arxiv.org/pdf/2412.15164). That study includes resummation and a more elaborate shape function and quotes a small extra uncertainty from its three-jet model. Here the question is what the placement of a profile does in a common first-power benchmark. The following two operators are defined explicitly, without assigning either implementation to a particular code.

Let $t$ be $(\tau-0.11)/0.115$ clipped to $[0,1]$. Use
$$
 s(\tau)=
 \begin{cases}2t^2&t\le1/2,\\1-2(1-t)^2&t>1/2,\end{cases}
 \qquad h=1+\eta s,\quad \eta\in\{0,1/4,-1/4\}.
$$
Thus $|h(0.15)-1|=32/529$ for the nonflat choices. The full quarter variation is reached at 0.225. On the fit window the nonflat choices have constant second derivative $\pm 40000/529$ after onset. Later onsets with the same end can have larger curvature and are not automatically covered by $K_0$.

Write $\epsilon=H/Q$ and $S' = f$. Define the finite model by keeping the constant and linear terms in $\epsilon$. No higher-power remainder estimate is assumed.

* **T, cumulative shift.** Expand $S(\tau-\epsilon h(\tau))$ to $S-\epsilon hf$. A bin $[l,r]$ of width $b_i$ therefore has predicted density $F_i+HG_i^{\rm T}$ with
$$
 G_i^{\rm T}=\frac{h(l)f(l)-h(r)f(r)}{Q_i b_i}.
$$
Equivalently an event displacement $\tau\mapsto\tau+\epsilon h(\tau)$ changes the density at first order by $-\epsilon(hf)'$. This follows by testing against a smooth function and integrating by parts. It also explains why adjoining bins have cancelling internal fluxes.

* **D, local density shift.** Expand $f(\tau-\epsilon h(\tau))$ and normalize it over the full domain. The unnormalized change is $-\epsilon h f'$. Its integral is $\epsilon J$, where $J=\int f h'$ by the endpoint condition. Expanding the normalization gives
$$
 G_i^{\rm D}=G_i^{\rm T}+\frac{1}{Q_i}
 \left(\frac{1}{b_i}\int_l^r f h'-F_i J\right).
$$
Here $f,J$ are evaluated at the bin's energy. All products of the specified perturbative templates in the normalization term are retained. This is an expansion in $H/Q$ only. The two operators agree identically when $h$ is constant.

For the rising profile, the extra local term in D partly compensates the outward boundary flux in T. The global subtraction also acts in bins below onset. The difference is of first power even with the same $h$. To evaluate it, `jac` integrates the piecewise cubic $f\,ds$ exactly, splitting at 0.1675 and 0.225. On the rising half $ds/dv=16(j+v-11)/529$ and on the second half it is $16(22.5-j-v)/529$. An independent check on the common-scale cells uses integration by parts with Simpson quadrature, exact on cubics by substitution of the four monomials.

$H$ is an effective shift coefficient. In a convention with constant shift $2\Omega_1/Q$ it plays the role of $2\Omega_1$ only at the level of that shift. There is no conversion here to a renormalon-subtracted matrix element. Actual three-jet dynamics need not reduce to any common function $h$.

## 5. Global fits and finite certificates

Write $\langle x,y\rangle=x^TWy$. For $0.09\le a\le0.14$ minimize
$$
 {\cal L}(a,H)=\|y-F(a)-HG(a)\|_W^2.
$$
One can allow all real $H$ in profiling. All reported minimizers are verified interior to $0<H<3$. The one-unit contours use the unrestricted profile. Put $R=y-F$, $g=G/a$, which is polynomial since $G$ has zero constant term. Form
$$
 P=\langle R,R\rangle,\quad U=\langle R,g\rangle,\quad V=\langle g,g\rangle .
$$
Completing the square gives
$$
 H_*(a)=U/(aV),\qquad \ell(a)=P-U^2/V,\qquad
 V^2\ell'(a)=N=P'V^2-2UU'V+U^2V'.
$$
The verifier proves $V>0$, $N'>0$ and opposite endpoint signs of $N$ over the entire domain. Thus $\ell$ strictly decreases and then strictly increases, giving a unique global minimum. For the frozen tests it directly certifies positive second derivative of the fixed-$H$ loss and brackets its first derivative's zero. The observed amplification is a ratio of *finite* shifts. It uses no linearization in $a$ or in the fitted change of $H$.

The identity for $\ell$ shows how a scale difference is amplified. Refitting removes from the residual its projection on the power correction direction. The high-weight bins can then be fit by moving $a$ and $H$ in opposite directions. Quantitatively the common-scale flat frozen fits give 0.1137670725 and 0.1136786030, moving to 0.1142136157 and 0.1142642736 after changing scale. Compare the much larger free shifts in Theorem 1. The scale effect also depends on which power correction is used. With diagonal weights the free scale change is 0.003957692 for T+ and 0.004775284 for T−. Adding separate shifts from different fits would discard this interaction.

### Exact arithmetic and the polynomial sign test

Only rational inputs are used. Natural logarithms are rounded after bounding the tail of $2\sum_{j=1,3,\ldots,59}z_0^j/j$ by $2|z_0|^{61}/[61(1-z_0^2)]$, with $z_0=(Z-Q)/(Z+Q)$. This follows by integrating the geometric series. All matrix operations and polynomial manipulations use rational or integer arithmetic.

For a polynomial of degree at most $n$ on $[l,r]$, the Bernstein coefficient at index $j$ of the monomial $a^i$ is
$$
 \sum_{k=0}^i \frac{\binom jk\binom{n-j}{i-k}}{\binom ni} r^k l^{i-k}.
$$
To prove this, take $n$ independent draws of $r$ with probability $t$ and $l$ otherwise. The product of the first $i$ draws has expectation $(l+(r-l)t)^i$. Conditional on $j$ total draws of $r$, its expectation is the displayed coefficient. The conditioning weights are nonnegative and sum to one. This proves the sign test and its tensor version by iteration. `bern_matrix` clears a common positive denominator. For tensor polynomials the program keeps common degrees and denominators across each axis.

`bisect` isolates each sign crossing by 46 rational halvings. Direct monomial interval bounds on the positive bracket enclose $H_*$ and $\ell_{\min}$. At both endpoints $m$ of the latter enclosure the program brackets both zeros of $(P-m-1)V-U^2$. The monotonicity just proved encloses both roots at the true minimum level plus one. Each printed decimal is rounded only when the enclosing endpoints round identically, apart from the explicitly stated open bounds. See [the transcript](verification_output.txt) for all contours. For instance, the flat common-scale contours cover 0.1096236–0.1178090 with diagonal weights and 0.1105618–0.1167433 with minimum overlap. These are loss contours, with no confidence or coverage interpretation assumed.

## 6. A certificate over functions, including nonmonotone shapes

The main simplification is that the cumulative shift uses only bin edges. The sole edges above onset are $0.12,0.13,0.14,0.15$. Write $h_j=h(jw)$ and set
$$
 z_{11}=16(h_{12}-1),\qquad
 z_i=8(h_{i+1}-2h_i+h_{i-1}),\quad i=12,13,14.
$$
With $h'(.11)=0$, integration of the Lipschitz inequality bounds $|h_{12}-1|$ by $Kw^2/2$. Any subsequent second difference is an integral of a difference of slopes separated by $w$, of absolute value at most $Kw^2$. Hence $|z_i|\le A_K=K/1250$. Summing the differences recovers
$$
 h_j=1+\frac{(j-11)z_{11}+2\sum_{11<i<j}(j-i)z_i}{16}
 \quad (12\le j\le15).
$$
The box is an outer bound. Independent choices of the four differences need not come from a single admissible function. Crucially, its two equal-sign extreme corners are attained by
$$
 h(\tau)=1\pm\tfrac12 K\,\max(0,\tau-0.11)^2
 \quad\text{through }0.15 .
$$

For T, $g$ is affine in $z$. Thus $U$ has degree at most one, $V$ at most two and $N$ at most four in these variables. `tensor_score` forms them from the constant and four coordinate responses. The 70 monomial positions of degree at most four are retained. The following finite sign checks establish Theorem 2.

1. For each row let $K_b$ be the upper endpoint of the claimed threshold bracket. On the full box for $K_b$ the verifier certifies $V>0$ and $\partial_a N>0$ on the whole coupling range. It certifies $N<0$ at 0.105 and $N>0$ at 0.123. On that smaller interval $U>0$ and $3aV-U>0$. Thus every fit in this box has a unique interior optimum. The verification uses the preceding tensor sign test, with degree four in each shape coordinate for the score. Each fixed-$a$ score section has $5^4=625$ controls.
2. At $K_0$, bracket the root for the all-positive corner. At its **lower** bracket endpoint every shape control except the pure positive corner control is positive. Since every control increases with $a$ by the derivative certificate, at the corner root all controls are nonnegative and the pure corner is zero. Every other profile has its root at or below this value. The negative corner proof uses the upper bracket endpoint and negative signs. In the last row only, the latter test is replaced by negativity of every control at 0.11623500 and a feasible negative-corner witness below 0.11623894. The verifier also checks the corner fits against direct T± calculations.
3. Let $a_f$ be the row's flat optimum and $a_t=a_f+0.0045$. For the lower endpoint $K_l$ of the stated threshold interval every control of $N$ is positive at the **lower** bound for $a_t$ over the $K_l$ box. All these roots are strictly below target. At $K_b$ the all-positive corner score is negative even at the **upper** bound for $a_t$. The feasible quadratic thus overshoots. Strict signs and continuity under rescaling the box give an open bracket for the infimum. This argument needs no assumption that each fitted coupling varies monotonically with curvature.

This proves the claimed upper limit uniformly, including profiles which change curvature sign inside a bin. A scan of selected onset points or of the box vertices alone would lack this guarantee.

## 7. Running-coupling error and scope of the certificate

Here is the precise RG template and its relation to the three-loop equation in Section 3. Use the given finite constants and rounded logarithms. For $Q=Z$ take $X_k=x^k$. Otherwise let $t=-L$, define $p_0(X)=X^k$ and
$$
 p_{n+1}(X)=\frac{t}{n+1}b(X)p_n'(X).
$$
By repeated differentiation along the flow, the Taylor sum through degree 17 in evolution time is $p(x)=\sum_{n=0}^{17}p_n(x)$. Local existence and uniqueness for a locally Lipschitz ordinary differential equation and Taylor's theorem with remainder are used here. The polynomial vector field is smooth, the solution decreases while positive and cannot cross the equilibrium zero. It stays bounded, so exists over the whole required interval. At order $n$ the nonzero coefficients of $p_n$ all have sign $(-1)^n$ by induction. The absolute Taylor remainder is therefore at most $|p_{18}(0.14/(2p_{\pi}))|$.

To keep certificates small, write the Taylor sum divided by $a$ in powers of $a-0.115$. Keep powers 0 through 7, return to the monomial basis in $a$, round its coefficients to 17 decimal places, and multiply by $a$ to define $X_k$. For discarded coefficients $c_i$ the uniform additional error is at most $0.14\sum_{i\ge8}|c_i|0.025^i$. The code also adds the weighted absolute rounding differences at 0.14. `rg` checks the combined error $e_{Qk}<7\cdot10^{-16}$ for every energy and power. These enclosures describe computational error alone.

For the RG T rows and the two RG threshold witnesses the program also transfers the fitted coupling to the exact three-loop flow. For a given fixed shape express $R_i$ and $G_i$ in the independent basis $1,X_1,X_2,X_3$ with coefficients $r_{ik},g_{ik}$. Uniformly over $0\le H\le3$, the change in residual $i$ is bounded by
$$
 E_i=\sum_{k=1}^3 (|r_{ik}|+3|g_{ik}|)e_{Q_i k}.
$$
The check $\sum |W_{ij}|E_i E_j<\delta^2$ with $\delta=4\cdot10^{-11}$ bounds the change in the residual norm by $\delta$. Let $m$ be the finite model's minimum loss, verified below 25. At any exact-flow optimum on the same compact rectangle the polynomial residual norm is at most $\sqrt m+2\delta$ by two applications of the triangle inequality and comparison at the polynomial minimizer. Its squared value is at most $m+4\delta(5+\delta)$. At distance $2\cdot10^{-7}$ outside the bracket on each side, `transfer` verifies that the unrestricted polynomial profile already exceeds this bound. By monotonicity the exact-flow coupling must lie inside the expanded bracket.

The much finer printed thresholds, continuum extrema and amplification ratios are for the finite templates. The transfer argument applies to the indicated fixed profiles with a refitted moment. It makes no claim of that finer precision for extrema of an exact-flow family, for density products, or for QCD.

## 8. Sensitivity, reproducibility and open gap

All auxiliary checks retain the same bin contents. With the common-scale cubic, diagonal weights and a flat shift, a simpler edge interpolation $(m_{j-1}+m_j)/(2jw)$ gives 0.11380764, a change of about 0.000041. Dropping the cubic term instead gives 0.11566637 and raises the loss to 38.81414. Dropping only the second Z systematic from the diagonal weights gives 0.11980126. Statistics alone give 0.12102205. These last two are stress tests. Both quoted systematics belong in the main fits. The sign pattern for T± and D± survives all four changes. It can differ when the moment is frozen, as shown by the extra frozen rows in the transcript.

Run the command in [README.md](README.md). The standalone [verifier](verify_all.py) contains the full numerical data needed for this result. It calculates the fit tables from those values and verifies candidate threshold brackets by inequalities. The negative controls first require the unmutated T+ score to bracket the common-scale diagonal optimum at its stated precision. They then reverse the Z data, remove the inverse energy factor, change the profile sign, interchange the two operators, drop a systematic, remove the cubic term or omit a boundary flux, one at a time. All seven must fail the same bracket test. They check sensitivity of the calculation. In a separate online input audit, all 28 selected edge pairs, energies, central densities and error columns matched the eight HEPData tables exactly. The offline verifier uses the embedded numbers and does not repeat that source lookup.

**Physical limitation.** The main comparison establishes that power-correction profiling can amplify a specific higher-order scale difference to nearly the size of the card's spread in a real, restricted data fit. It also bounds a family of three-jet-inspired deformations in this benchmark. Neither the size of this scale difference nor its sign can be attributed to the two published thrust extractions from this test. Large logarithms at small $\tau$, higher powers in $H/(Q\tau)$, high-order coefficient uncertainty, heavy flavour, QED, and mass-dependent hadronization are uncontrolled here. The smallest allowed $Q\tau$ is only 6 GeV by design. A good weighted loss cannot validate those omissions. The comparison does not test archived-event unfolding or provide cross-observable covariances.

A direct discriminant for a resummed reanalysis is to hold the Z prediction fixed, exchange only the higher-energy templates, and publish the two shifts with the moment frozen and refitted. Repeating the boundary-flux test with those same predictions would distinguish scale sensitivity from the assumed three-jet transition. Establishing the physical attribution still requires common resummed and matched predictions, matched experimental and mass definitions across observables, calibrated nonperturbative and perturbative variations, and a joint uncertainty analysis including reprocessed data. Whether the event shapes agree with one another, lattice QCD or a world average after those controls remains unresolved.
