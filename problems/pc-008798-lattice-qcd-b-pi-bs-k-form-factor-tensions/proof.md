# A recoil test of the lattice scalar form factors in $B\to\pi$ and $B_s\to K$

**PC-8798 (PC-008798) · Partial Result**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Could different overall matchings of the temporal and spatial currents account for the disagreement? We test this explanation directly in published physical-limit summaries. We allow **two arbitrary positive relative normalizations**, retain the correlations between form factors and avoid a common shape ansatz in the test. The kaon test needs only three reported observables between $20.8$ and $23.4\ {\rm GeV}^2$. It works even though the newer RBC/UKQCD calculation supplies no vector value at the lower point.

For a fixed Gaussian summary model, the minimum quadratic discrepancy exceeds 10.82 in a two-coordinate pion test and 19.15 in a three-coordinate kaon test. Simultaneous last-place perturbations of the input tables still give floors of 8.60 and 17.0. We convert the shortfall into a lower bound on the size of a recoil-dependent correction, then into a necessary sensitivity to an omitted vector pole for a specified class of extrapolators. Finally, three-source fits give a quantitative ambiguity in the common scalar curve. With one affine temporal bias allowed, the kaon inference for $f_0(20.8)$ separates into two bands. The choice of which summary carries the bias matters more than the conditional fit error.

The results concern the **published estimators**. They neither assign fault to a collaboration nor resolve the microscopic cause. Statistical calibrations are conditional, including on the choice of tests. This is an exploratory reanalysis.

## 1. Question, evidence and data contract

[FLAG 2024, §§8.3.1, 8.3.3 and App. B.2](https://arxiv.org/pdf/2411.04268) identifies the strongly constrained scalar slope, reports $43.6/12$ for the pion fit and a reduced chi-square of 3.82 for the kaon fit, and discusses the omission of a vector pole from fits to the temporal form factor. [RBC/UKQCD 2023, Fig. 13](https://arxiv.org/pdf/2303.11280) finds a sizable effect of the chiral-continuum fit basis. [The Fermilab/MILC study, §3 and Fig. 6](https://arxiv.org/pdf/2604.06880) finds agreement within one standard deviation under its own change of basis. The [2026 frontier report, pp. 35–36](https://arxiv.org/pdf/2610.19917) still calls for clarification. [The Bayesian form-factor analysis, §4](https://arxiv.org/pdf/2303.11285) already compares the three kaon data sets. The contributions of this analysis are the uniform normalization tests, their conversion to a pole-response requirement and the inference allowing uncertainty in where a temporal bias enters.

Write $t=q^2$ in ${\rm GeV}^2$ and all masses and energies in GeV. Our inputs are $N_f=2+1$ results. Each row below is a single correlated source. F denotes Fermilab/MILC in the relevant channel.

| Code | Input and precise locator | Numerical treatment |
|---|---|---|
| F, pion | [1503.07839](https://arxiv.org/pdf/1503.07839), Eqs. (5.1), (5.3)–(5.4), Table XIV | Lattice-only order-four coefficients and correlation matrix |
| J | [JLQCD 2022](https://arxiv.org/pdf/2203.04938), Tables V–VI | Both form factors at 19.15, 23.65, 26.40. Add statistical and systematic covariances |
| R15 | [RBC/UKQCD 2015](https://arxiv.org/pdf/1501.05373), Tables VI and VIII | Pion only, both at 19, 22.6, 25.1. Use separate statistical and systematic correlations. Infer systematic percentage by quadrature subtraction from the printed total |
| F, kaon | [1901.02561](https://arxiv.org/pdf/1901.02561), Eqs. (6.3), (6.6)–(6.7), Tables IX–X | Lattice-only order-four coefficients with the $B\pi$ cut |
| R23 | [RBC/UKQCD 2023](https://arxiv.org/pdf/2303.11280), Tables VII–VIII | $f_+$ at 17.6 and 23.4, $f_0$ at 17.6, 20.8, 23.4. Add statistical, fit-systematic and other covariances |
| H | [2303.11285](https://arxiv.org/pdf/2303.11285), §4.1, Table 1, representing [HPQCD 2014](https://arxiv.org/pdf/1406.2279) | Both at 17, 20.36, 23.73. Use the printed total covariance reconstructed from errors and correlations |

The [verifier](verify_all.py) contains the input numbers. Order is vector first, then scalar, increasing $t$ within each. For quoted standard deviations $s$ and correlation $C$, each contribution is ${\rm diag}(s) C {\rm diag}(s)$. We use the finer R23 entries directly from the original paper. H is a secondary reconstruction. The 2023 kaon RBC/UKQCD analysis supersedes the 2015 one. We follow FLAG in excluding the older pion HPQCD result with incomplete correlations.

Use $M,h$ for the external heavy and light masses, $P$ for the vector-pole mass, $p=P^2$, $b=(M-h)^2$ and $c$ for the cut. Our pion convention is $(M,h,P)=(5.279,0.13957,5.325)$, $c=(M+h)^2$. This choice is explicit because the historical coefficient table does not itself specify every mass to full precision. Two other conventions are tested below. For kaons use $(5.36682,0.493677,5.32465)$, $c=(5.27931+0.1349766)^2$ and $s_0=5.68^2$ from Table IX.

Define $t_0=c-\sqrt{c(c-b)}$ and
$$
 z(t)=\frac{\sqrt{c-t}-\sqrt{c-t_0}}{\sqrt{c-t}+\sqrt{c-t_0}},
 \qquad B_j(z)=z^j-(-1)^{j+N}\frac jN z^N .
$$
The BCL representation used for F has $N=4$,
$$
 f_+(t)=\frac{\sum_{j=0}^{N-1}b_j^+ B_j(z)}{1-t/p},
 \qquad f_0(t)=\frac{\sum_{j=0}^{N-1}b_j^0 z^j}{D(t)},
\quad D_\pi=1,\quad D_K=1-t/s_0 .
$$
For any matrix $W$ of these evaluation rows, take the mean $W\hat b$ and covariance $W C_b W^T$. Do not invert the eight-coefficient covariance. The zero-transfer constraint and table precision make that unsafe. In particular the printed F pion correlation matrix and the separate J components are not all positive definite. The verifier checks positive pivots on the **actual projected blocks** used as covariances, combining error components first. Only these finite-dimensional summaries enter the Gaussian model. No eigenvalue clipping, new independent pseudo-measurements or inflation is used.

In the reference model each source estimates its own mean vector with centered Gaussian errors and the specified fixed covariance. Distinct sources in a channel are independent as in the FLAG combination. This is a working assumption even for H and F, which share an ensemble. No cross-channel independence is needed. Scale setting, truncation and other systematics need not actually be Gaussian. All algebraic discrepancy bounds survive as numerical statements if the distributional interpretation is dropped.

## 2. A necessary condition independent of the common fit

### Rest-frame coordinates

Let $E=(M^2+h^2-t)/(2M)$, $w=E^2-h^2$, $\Delta=M^2-h^2$. Define $T=\langle V^0\rangle$ and $\langle V^i\rangle=p_h^i S$ in the parent rest frame with the standard relativistic normalization. $T$ has units of GeV and $S$ is dimensionless. The spatial coefficient is defined by continuity at zero momentum. Resolving the vector matrix element along the parent and daughter momenta gives
$$
 T=-\frac{2Mw}{t} f_+ + \frac{(M-E)\Delta}{t}f_0,\qquad
 S=(1+\Delta/t)f_+-\frac{\Delta}{t}f_0.
$$
Indeed $2Mf_+=T+(M-E)S$ and $\Delta f_0=(M-E)T+wS$. These inverse identities are checked pointwise. A shift confined to $T$ therefore shifts **both** physical form factors.

As a diagnostic, at each partner's own nodes form the difference from F. Below are the quadratic forms of that difference with the inverse sum covariance. The joint column uses every reported value. The other columns are marginal and cannot be added. Only nodes having both values enter $T,S$.

| Partner | Joint | $f_+$ | $f_0$ | $T$ | $S$ |
|---|---:|---:|---:|---:|---:|
| J | 25.5165 | 4.7725 | 11.6534 | 12.9040 | 3.8346 |
| R15 | 3.3283 | 0.4594 | 1.9697 | 2.2310 | 0.5048 |
| R23 | 41.9934 | 0.1440 | 22.8327 | 22.7310 | 2.8857 |
| H | 13.7365 | 6.1936 | 11.9037 | 13.3352 | 2.5630 |

Dimensions are $6,3,3,3,3$ except for R23 where they are $5,2,3,2,2$. The joint statistic minus its vector marginal measures the scalar discrepancy conditional on the vector residual, by the Schur complement identity. This gives 20.74 for J and 41.85 for R23, each in three scalar coordinates. The corresponding values are 2.87 for R15 and 7.54 for H. In the pion case F and J differ by less than 1.2 combined marginal standard deviations at each scalar node, yet their central scalar increases from 19.15 to 23.65 are 0.26651 and 0.20300.

### Test and result

Let $Y$ stand for a partner. Suppose the means at the tested nodes obey
$$
 T_Y(t)=u[T_F(t)+e_t],\qquad S_Y(t)=v S_F(t),\qquad
 u,v>0,\quad |e_t|\le\epsilon .
$$
Here the correction is in F units, before matching. It parametrizes a **relative** error. At $\epsilon=0$ even independent, arbitrarily large constant matching changes for each component are allowed. For nonzero $\epsilon$ we keep the spatial relation exact. A recoil-dependent spatial error is an alternative outside this model.

* For J take $L=19.15,\ H=26.40$ and the two estimated residuals $u(\hat T_{F,i}+e_i)-\hat T_{Y,i}$, $i=L,H$. This necessary test removes $v$ completely. F gives $(2.57738,5.46174)$, J gives $(2.80933,5.07759)$. We also replace $H$ by 23.65 because 26.40 lies at the edge of the physical region beyond F's quoted 17–26 window.
* For R23 take $L=20.8,\ H=23.4$. Put $a=(M-E_L)/\Delta,\ d=w_L/\Delta$. Use the three residuals
$$
 \begin{pmatrix}
 au(\hat T_{F,L}+e_L)+dv\hat S_{F,L}-\hat f_{0,Y,L}\\
 u(\hat T_{F,H}+e_H)-\hat T_{Y,H}\\
 v\hat S_{F,H}-\hat S_{Y,H}
 \end{pmatrix}.
$$
At $L$ the separate F contributions before rescaling are 0.548578 and 0.038856 while the R23 scalar is 0.6843. At $H$, F gives $(T,S)=(4.45098,5.57870)$, R23 gives $(4.91659,5.48137)$. Both nodes are inside the approximate F simulation window of 19–24 discussed in §V of [1901.02561](https://arxiv.org/pdf/1901.02561). No $f_{+,Y,L}$ is imputed. In particular this test avoids the frequently compared lower points at 17–17.6.

Write the residual as $r=X(k)\hat b-Y_0\hat y+g(k,e)$, $k=(u,v)$ or $u$, using the preceding rows and partner summary $\hat y$. Propagate **both** uncertainties at each trial normalization,
$$
 V(k)=X(k) C_b X(k)^T+Y_0 C_y Y_0^T,\qquad
 Q_\epsilon=\inf_{k,e} r^T V(k)^{-1} r .
$$
This is also the profiled least-squares distance to the mean constraints. At fixed $k,e$, minimizing the squared whitened displacement subject to the linear constraints gives the minimum-norm solution by projection onto their row space. Its squared length is exactly the displayed form. Any common physical curve satisfying the relations must pass these necessary conditions, whatever its truncation order. F itself is still a BCL reconstruction.

| Test | Nominal $Q_0$ bracket | Trial gains for upper end | Floor with table rounding |
|---|---:|---:|---:|
| J, 19.15–26.40 | (10.82, 10.826) | 0.91108 | 8.60 |
| J, 19.15–23.65 | (9.42, 9.428) | 0.94383 | 7.40 |
| R23, 20.8–23.4 | (19.15, 19.157) | 1.123924, 1.0238 | 17.00 |
| H, 20.36–23.73, temporal only | (9.75, 9.758) | 1.0177 | not tested |

**Calibration.** At the true gains and corrections under the null, the unminimized statistic is central chi-square in the number of coordinates. Taking an infimum can only decrease it. Thus use two or three degrees of freedom **without subtracting fitted gains**. For the main J and R23 tests, the rounding floors imply individual upper tail bounds 0.014 and 0.00072. Even allowing arbitrary Gaussian dependence between F and R23 with fixed marginals gives an individual bound below 0.04. Indeed the true residual covariance is at most $2V$ by the scalar variance inequality in every direction, so the reference quadratic form at the true gains is dominated by $2\chi^2_3$. This last argument does not establish the same robustness for J.

We also invert the tests with independently signed corrections at the two nodes.

| Pair | Cut | Excluded $\epsilon$ through, nominal (GeV) | Excluded through, rounding box (GeV) |
|---|---:|---:|---:|
| F and J, outer nodes | 7.4 | 0.049 | 0.020 |
| F and R23, upper nodes | 9.5 | 0.036 | 0.032 |

Each cut has upper probability below 0.025. Thus for this fixed pair of tests the two lower limits on the required maximum absolute correction have simultaneous coverage at least 95% by the union bound under the reference assumptions. These are conservative exclusions, not fitted amplitudes. With pion tuples $(5.279,0.1349766,5.325)$ and $(5.280,0.140,5.324)$ the box exclusion still reaches 0.015 GeV. The sensitivity checks and the later model search are exploratory. The coverage statement does not adjust for selecting scientific questions after seeing data.

## 3. Certificate for the continuous nuisance parameters

This section gives the proof underlying `cover` in the verifier. For any fixed dual vector $\lambda$, completing a square yields
$$
 r^T V^{-1}r\ \ge\ 2\lambda^Tr-\lambda^T V\lambda .
$$
At fixed inputs and corrections the right side is concave in the gains. This follows because the variance of an affine combination of the projected estimates is convex. It suffices that the covariance on the relevant projected F rows is positive semidefinite and the total residual covariance is positive definite. This avoids any assumption of positive definiteness on unused coefficient directions.

Bisect the largest side of a gain box in $[0,2]^m$ as needed. Pick one rational $\lambda$ per box by solving at its center with $e_L=+\epsilon,e_H=-\epsilon$ and rounding to 0.001. This choice is only a search heuristic. At *every* vertex charge the full worst-case linear cost
$2u\epsilon(a|\lambda_1|+|\lambda_2|)$, using $a=1$ for the temporal-only tests. If the remaining lower bound exceeds the target on all vertices it does so everywhere in the box, for all allowed corrections. For a gain $k_j\ge2$, retain only its isolated high-node coordinate, multiplying the coordinate by $2/k_j$ and its variance by the square of that factor. The F gain is then 2 and the partner coefficient ranges over $[0,1]$. A scalar dual at the two ends covers this entire tail regardless of the other gain. The test fails closed if a box is unresolved. The nominal zero-correction upper ends are verified by substitution in the rationalized model.

**Numerical domain.** The tables, masses and node labels are decimal rationals. Square roots are floored with a verified gap below $10^{-18}$. A rational $\bar z$ with denominator $10^{15}$ is validated by opposite signs at $\bar z\pm10^{-15}$ of
$$
 (1+z)^4 c(c-b)-(1-z)^4(c-t)^2.
$$
The polynomial is strictly increasing on $(-1,1)$. The nominal fit tables use this rational $\bar z$ throughout. In the local lower certificates we additionally allow $10^{-10}$ absolute error in **each** entry of each F gain matrix. This contains the exact $z$ map. The vector basis derivatives are at most 6, the inverse pole factors below 20 and 5 for vector and scalar, the two current projection coefficients below 10 in magnitude, and the extra low-node factors below 1. The product bounds times $10^{-15}$ are smaller than the allowance. The grids are fixed labels. We do not vary the masses continuously or recover unreported kinematic digits.

The rounding test varies central values and standard deviations separately. For both F pion rows of eight numbers the radii are
$(0.0005,0.005,0.005,0.05,0.0005,0.005,0.005,0.05)$.
The F pion correlations and J entries have radius 0.0005. F kaon and R23 entries have radius 0.00005. Only off-diagonal correlations vary. This covers half a unit at each printed last place, assuming rounding to nearest. All projected covariances must still be valid. We do not assume that every corner is physically realizable.

For clarity, let $l$ be a vector of nominal weights on one source, with absolute perturbations $\eta_i$, and let its reported means be $m_i\pm d_i$. Charge
$\sum_i(|l_i|d_i+\eta_i(|m_i|+d_i))$ against its linear form. For each covariance component set $x_i=l_i s_i$, $z_i=|l_i|h_i+\eta_i(s_i+h_i)$ for standard-deviation radii $h_i$, and $M_i=|x_i|+z_i$. For common correlation radius $\rho$ an upper bound on the variance is
$$
 x^TCx+2\sum_i z_i |(Cx)_i|+(\sum_i z_i)^2
       +\rho\big[(\sum_i M_i)^2-\sum_i M_i^2\big].
$$
Expand the perturbed quadratic form, use $|C_{ij}|\le1$ in the second-order term and bound the off-diagonal perturbation separately. The F weight radius is $10^{-10}\|\lambda\|_1\sum k_j$, and the partner design is exact. Apply the bounds at vertices for each fixed admissible underlying table. Concavity is required of the true dual expression, not of its interval enclosure.

## 4. What would the missing vector pole have to do?

A change of coordinates is exact. A truncation of the functional dependence in one basis need not agree with a truncation in another. The following benchmark isolates **only the physical pole omitted from a fit to $T$** and includes the readjustment of the fitted regular polynomial. This is narrower than the full lattice extrapolation.

Suppose $f_+$ has pole part $R/(1-t/p)$ and $f_0$ is regular at $p$. The principal part in $T$ is
$$
 G(t)=\kappa R \frac p{p-t},\qquad
 \kappa=\frac{2M[h^2-E(p)^2]}p .
$$
This follows by evaluating the analytic multiplier of the pole at $p$. In particular using the **physical-node** $w(t)$ in the residue would include regular pieces and could give the wrong sign. Here $\kappa$ is 0.006521 for the pion and 0.090683 for the kaon. Evaluating the pole-stripped F polynomial at $p$ gives nominal $R=0.5903\pm0.0496$ and $0.6204\pm0.0561$, respectively. These extrapolations are only scales for the calculation. They are correlated with the data and impose no prior.

**Response bound.** Let $\mathcal L_t$ be any linear prediction row from samples at $t_i\in[A,b]$ to a tested $t\in[A,b]$. Suppose it reproduces all $q(t)/D(t)$ of polynomial degree at most two. This includes full-rank weighted quadratic fits to $D T$ with the appropriate input and output rescaling. An affine prediction rule has the same response if its linear part has this property. Set $\Lambda=\max_t\|\mathcal L_t\|_1$ over the tested outputs in unscaled $T$ units. If the spatial component is intact, the change from restoring just the pole and refitting the regular terms satisfies
$$
 |G(t)-\mathcal L_t G|\ \le\ |R|(1+\Lambda)\,U_A,\qquad
 U_A=\kappa p\frac{b-A}{2(p-b)(p-A)}
 \left(\frac{\sqrt{p-A}-\sqrt{p-b}}{\sqrt{p-A}+\sqrt{p-b}}\right)^2
 \begin{cases}1&\pi,\\ (s_0-p)/(s_0-b)&K.\end{cases}
$$

**Proof.** Map the interval to $x\in[-1,1]$ with midpoint $m$ and half-width $r$. Let $a=(p-m)/r>1,\ \delta=a-\sqrt{a^2-1}$. For Chebyshev polynomials $C_j(\cos\theta)=\cos(j\theta)$ set $W=C_3-2\delta C_2+\delta^2 C_1$. On the interval, the real part of $e^{i\theta}(e^{i\theta}-\delta)^2$ is $W$, so $|W|\le2\delta(a-x)$. Also $W(a)=(1-\delta^2)^2/(2\delta^3)$ by $a=(\delta+\delta^{-1})/2$. Then $[1-W(x)/W(a)]/(a-x)$ is a quadratic approximating $1/(a-x)$ with error at most $\delta^2/(a^2-1)$. Rescale by $1/r$ to get the stated error factor for $1/(p-t)$. For kaons use $D(t)/(p-t)=1/s_0+D(p)/(p-t)$, then divide by $D(t)\ge D(b)>0$. Finally subtract the reproduced approximant from $G$ before applying evaluation minus prediction. The triangle inequality gives $1+\Lambda$. This argument allows signed rows and correlated least squares. $\square$

| Channel | $U_0$ below (GeV) | $U_{14}$ below (GeV) | Necessary $(1+\Lambda)\lvert R\rvert$ for $A=14$, nominal | With table rounding |
|---|---:|---:|---:|---:|
| Pion | 0.01520 | 0.00880 | $>5.5681$ | $>2.2727$ |
| Kaon | 0.01946 | 0.00668 | $>5.3892$ | $>4.7904$ |

Divide the excluded correction sizes in §2 by the upper bounds on $U_{14}$. For example a kaon row norm of 4 with $|R|\le0.8$ gives at most $0.02672$ GeV. Even the box test excludes that explanation under the stated assumptions. The number 14 is a benchmark lower endpoint, not a reconstruction of the ensembles.

This isolates a measurable requirement on an analysis systematic. It does **not** prove that actual fits have small row norms. Unphysical masses change the pole locations and residues, regularization can spoil polynomial reproduction, $S$ may change, and the final compression into BCL coefficients can transmit errors. These mechanisms are outside the theorem. A useful check on a real analysis is to inject the ensemble-specific pole term upstream, repeat the extraction, and publish the changes in the temporal current at the four main nodes together with the temporal–spatial covariance. The benchmark gives a control calculation for the response at fixed masses.

## 5. Joint fits and the cost of uncertainty about the source

We now impose a common BCL curve per channel and test a specific, low-dimensional extension. This part uses nominal rational inputs only. It is separate from the lower bounds.

### Data compression and fit design

Evaluate F once on three nodes per form factor. Grid A uses the J scalar nodes for the pion and the R23 scalar nodes for the kaon, including an F vector value at 20.8. Grid B changes **only F** to $(19.5,22.5,25.5)$ or $(19,21,23.4)$, respectively. Never stack the two grids. The other sources retain their native nodes. There are 18 pion and 17 kaon observations. Low kaon nodes in the joint analysis can require extrapolation of a source's own fit. The upper-node test in §2 is useful precisely because of this limitation.

Use the §1 expansion with common order $N=3,4$, imposing $f_+(0)=f_0(0)$. With $z_0=z(0)$ and $r=(z/z_0)^{N-1}$ the scalar numerator is
$$
 r\sum_{j<N} b_j^+ B_j(z_0)+
 \sum_{j<N-1} b_j^0 (z^j-rz_0^j).
$$
The common curve thus has $2N-1$ coefficients. Besides the kaon choice $D=1-t/s_0$ (P), test $D=1$ (N) at order four. The kaon F **input** retains its original denominator throughout. The scalar factor is a fitting convention and makes no assertion about a stable scalar bound state.

Allow one source at a time to report
$$
 T_{\rm source}(t)=T_{\rm common}(t)+\alpha+\beta(E-h),\qquad
 S_{\rm source}(t)=S_{\rm common}(t).
$$
The added rows in the vector and scalar designs are respectively $(1,E-h)/(2M)$ and $(M-E)(1,E-h)/\Delta$. The intercept is the temporal shift at zero recoil, in GeV. The slope is dimensionless. Both shifts satisfy the kinematic equality at $t=0$. This is an effective discrepancy model over the observed nodes. Many physical and statistical mechanisms could give such a trend.

For designs $D_i$, summaries $y_i$ and covariances $V_i$, compute
$$
 U=(\sum D_i^T V_i^{-1}D_i)^{-1},\qquad
 \hat\theta=U\sum D_i^T V_i^{-1}y_i .
$$
Every inverted block and normal matrix passes positive-pivot tests. Compute chi-square by substituting the fitted coefficients into all blocks. No unitarity constraint or experimental data enter. The following table lists chi-squares. The degrees of freedom in parentheses apply to the common fit and to each shifted fit, respectively.

| Channel, grid, order, scalar | Common | Shift F | Shift J or R23 | Shift R15 or H | df |
|---|---:|---:|---:|---:|---:|
| Pion A 3 N | 44.54 | 25.01 | 33.75 | 28.20 | (13,11) |
| Pion B 3 N | 45.21 | 22.79 | 33.68 | 28.99 | (13,11) |
| Pion A 4 N | 34.63 | 14.23 | 5.86 | 25.91 | (11,9) |
| Pion B 4 N | 28.52 | 18.06 | 6.70 | 17.93 | (11,9) |
| Kaon A 3 P | 62.62 | 40.78 | 32.58 | 62.07 | (12,10) |
| Kaon B 3 P | 62.52 | 41.48 | 32.64 | 61.96 | (12,10) |
| Kaon A 4 P | 44.32 | 8.06 | 9.93 | 43.78 | (10,8) |
| Kaon B 4 P | 44.45 | 7.64 | 14.35 | 43.78 | (10,8) |
| Kaon A 4 N | 43.60 | 6.44 | 12.45 | 43.05 | (10,8) |
| Kaon B 4 N | 45.39 | 6.62 | 17.07 | 43.92 | (10,8) |

These fits use explicit compression choices and have different dimensions from FLAG's fits. The comparisons do not presume an exact reproduction of FLAG. At order four the J trend absorbs the pion discrepancy most efficiently on both grids. For kaons an F trend works across both denominator choices. H alone does almost nothing. A trend on R23 also substantially lowers the quadratic form. These are comparisons at equal parameter count. They cannot determine whether an apparent outlier has an error or the other sources have a shared bias.

### Extrapolation stress test

Some high-recoil extrapolations are extreme. For example the free order-four grid A pion fit shifting F gives $f(0)=1.7263$, and the kaon A P fit shifting R23 gives 1.7967. A reduced residual at large $t$ cannot license those extrapolations. We therefore show exactly what happens when a common zero-transfer value $x$ is imposed. We choose $0.2\le x\le0.4$ as a transparent sensitivity interval. **This interval is an assumption**, not a new determination, prior probability distribution or external measurement.

Let $l^T\theta=f_+(0)$ on the common curve, $z_*=l^T\hat\theta,\ v_*=l^TU l$. Constrained least squares gives
$$
 \hat\theta_x=\hat\theta+U l(x-z_*)/v_*,
 \quad U_x=U-Ull^TU/v_*,
 \quad Q_x=Q+(x-z_*)^2/v_* .
$$
These equations follow by minimizing the normal-form quadratic on the affine hyperplane. Thus the minimum on the **continuous** interval uses $x$ nearest $z_*$. Every target linear in the coefficients takes its extrema at the endpoints and has constant conditional variance.

Consider $\Delta_\pi=f_0(23.65)-f_0(19.15)$, equivalent to a secant slope after division by $4.50\ {\rm GeV}^2$, and $F_K=f_0(20.8)$. With order four, grid A and $x=0.30$ the differences between assignments persist.

| Channel | Shift on | $Q_x/{\rm df}$ | Target | Conditional sd |
|---|---|---:|---:|---:|
| Pion | J | 6.272 / 10 | 0.27871 | 0.01203 |
| Pion | F | 21.302 / 10 | 0.22455 | 0.01083 |
| Kaon P | F | 8.250 / 9 | 0.68314 | 0.01664 |
| Kaon P | R23 | 19.520 / 9 | 0.60123 | 0.01152 |

For the first and third rows the verifier also checks the constrained normal equations directly by eliminating $b_0^+$. The common coefficients $(b^+_0,\ldots,b^+_3,b^0_0,\ldots,b^0_2)$ and the two shifts are

| Channel | Vector | Scalar, omitting dependent term | $(\alpha,\beta)$ |
|---|---|---|---|
| Pion | 0.408121, −0.576578, −0.213578, 2.647581 | 0.494679, −1.804343, 2.094303 | −0.303644, 1.020538 |
| Kaon P | 0.380400, −0.709005, 0.737946, 3.514087 | 0.257945, 0.162425, 0.147074 | −0.463051, −0.570138 |

These are illustrative conditional fits. The transcript supplies their common values and the full upper-triangular conditional covariance for the six grid A predictions in vector-then-scalar order. Rounding the table above is for display. Use the verifier for evaluations.

### A confidence construction that leaves the bias location unknown

For each channel fix the order-four family above, allowing both grids, the specified scalar variants, any single shifted source and any $x$ in the stress interval. Zero shift is nested. For each grid, variant and location, discard the whole subfamily only if $\min_x Q_x>23.3$. For each retained subfamily take the range of fitted target means over the full interval, expanded on either side by 2.15 conditional standard deviations. Take the hull within each shift location, then the **union** over locations.

Suppose at least one fixed member correctly describes the selected summaries with their fixed Gaussian covariance and the target is its common-curve functional. Whiten the data. For that member the residual is the projection of standard normal noise onto the complement of a full-rank affine design, giving chi-square with 10 or 9 degrees of freedom. The probability of discarding its subfamily is bounded above by $\Pr(\chi^2_{10}>23.3)<0.01$. Its target error divided by its fixed standard deviation is standard normal, with two-sided probability below 0.04 beyond 2.15. If neither event occurs, the reported union covers the target. This proves at least 95% **per-target** coverage in that family. No independence across grids or multiplicity discount for picking a preferred fit is needed because the construction keeps the union. This is a property of a fixed procedure, not unconditional coverage for QCD or for a search over other bias shapes.

The resulting hulls, rounded outwards, are

| Target | Shift F | Shift J or R23 | Shift R15 or H |
|---|---|---|---|
| $\Delta_\pi$ | [0.2001, 0.2484] | [0.2474, 0.3054] | [0.2012, 0.2328] |
| $F_K$ | [0.6462, 0.7199] | [0.5745, 0.6266] | discarded |

For the pion the union is connected. For the kaon the two locations give disjoint sets even with the conservative expansions. This gap is **model dependent**. It illustrates how much precision would be attributed to choosing the location. It is not evidence that QCD forbids intermediate values. Two biased sources, recoil dependence in $S$, non-Gaussian systematics or another extrapolation model could fill it.

## 6. Interpretation and reproducibility

Constant temporal and spatial matching differences cannot by themselves give an adequate account under the stated summary model. In particular the kaon signal survives removal of the extrapolation-sensitive low nodes and even a worst-case cross-source covariance check. The pole benchmark shows why just noticing a forbidden singularity in a truncated fit does not settle its numerical impact. A quantitative test must include the response of the fitted regular terms. The affine trends are a way to expose ambiguity, not corrections recommended for a CKM analysis.

An independent high-precision measurement of $f_0^{B_s K}(20.8)$ and the pion scalar difference at 19.15 and 23.65 would directly distinguish the fitted branches. To diagnose the cause, it would be especially useful to compare the same ensembles and correlated resamples under both bases, with common current matching, and release $T,S$ before and after chiral-continuum and $z$ fits. The present tables cannot separate quark-mass dependence, lattice-spacing terms, excited states, matching with recoil dependence, or covariance misestimation. The two channels still lack an independently validated universal fit with a demonstrated uncertainty budget.

The [verifier](verify_all.py) uses integer and rational operations. The local bounds include the design enclosures in §3. Joint fit numbers are exact for the defined rationalized designs, with no last-digit robustness claim for the global inference. For chi-square tails it uses the even-degree exponential formula and, at three degrees of freedom, the bound $\sqrt{2/\pi}\,e^{-x/2}(x+1)/\sqrt{x}$ obtained by integrating the normal tail by parts. The same normal bound controls the target error. It replaces $\sqrt{2/\pi}$ by 0.8 and bounds $e^{-x}$ above by the reciprocal positive Taylor sum through degree 60. The probability interpretation uses the standard Gaussian projection theorem, the normal tail inequality and the data assumptions of §1. No spectral or dispersive theorem for the underlying QCD amplitudes is assumed beyond the explicitly conditional pole calculation.

Eight negative controls alter correlations, errors, coefficient signs, kinematic conventions, node order or the demanded discrepancy. The program requires each to fail. The [saved output](verification_output.txt) is a deterministic record of the checks. Source transcription, distributional assumptions, literature priority and the microscopic explanation are outside what an offline numerical certificate can verify.
