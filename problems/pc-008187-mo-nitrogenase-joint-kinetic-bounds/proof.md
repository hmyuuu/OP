# How fast must N₂ capture and N–N cleavage be in Mo-nitrogenase?

**PC-8187 (PC-008187) · Partial Result · 30 December 2026**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Abstract

Two obligatory elementary steps compete for the same cofactor's time. A test of each step against one inverse second misses both that constraint and its temperature dependence. I use five ammonia turnover measurements to derive a joint feasibility region for the two forward rates. No attribution of the measured Arrhenius slope to a microscopic step is needed.

At the central values, **20 °C alone gives the exact five-temperature test if the two rate-equivalent barriers are constant**. The equal-barrier ceiling is 17.4198 kcal/mol. More generally, if neither effective barrier rises between 20 and 50 °C, the minimum time required by one crossing of each step can account for at most **26.19%** of the 50 °C turnover time. If the potential barriers are retained as lower bounds on effective activation enthalpies, the corresponding maximum drops to **6.68%**. These are two different hypotheses about corrections.

I also give sharp bounds obtained without specifying either activation enthalpy. Two serial waits with arbitrary constant activation enthalpies and prefactors can explain at most **91.062%** of turnover time uniformly over the five temperatures. Allowing any positive distribution of fixed enthalpies in [0,36] kcal/mol gives **91.856%**. I prove global optimality to numerical enclosures using zero counts and a signed linear combination of the measurements. A separate test of the delay inferred from argon controls illustrates how easily an apparent rejection of a chemical model can disappear under measurement variation.

These results exclude regions of the corrected rate plane. The in-enzyme barriers, transmission factors and route fractions remain unknown.

## 1. Physical inputs and units

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008187/) concerns the concerted conversion of pre-positioned N₂ to the Fe-bound HNNH species (step C, capture) and the later hydrogen transfer with N–N scission and formation of the first NH₃ (step L, cleavage). I use the **potential-energy ranges** 26–29 and 32–36 kcal/mol from [the complete cycle, Scheme 1 and §§7.2–7.3](https://doi.org/10.1002/cbic.70429). These are nominal model values, without statistical status. The [subsequent discussion, §5.2](https://doi.org/10.1002/cbic.70570) also distinguishes the competition for the reaction space from capture. Thus the forward hazard for C is conditional on a competent precursor, including the incoming molecule. A second-order rate constant for binding from solution cannot be inserted directly.

The [2022 steady-state model, abstract](https://pubmed.ncbi.nlm.nih.gov/36103672/) assigns $1\pm0.1\ {\rm s}^{-1}$ to reduction of bound N₂. The [2025 kinetic model](https://doi.org/10.1021/acscatal.5c05136) allows ligand-dependent probabilities of electron transfer. Neither a fitted lumped rate nor a rate of electron delivery determines a particular elementary hazard. I use product counts instead.

### 1.1 Data ledger

Source S is [Table S1, page S2 of the supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13812686.1/mmc1.pdf) to [Temperature-dependent N₂ reduction and energy demands of Mo- and V-nitrogenases](https://doi.org/10.1016/j.jbc.2026.113663). Source M uses total electron fluxes in [the main article, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13812686/#tbl1) and the same S1 ammonia values. See also the [archived full text](https://pmc-oa-opendata.s3.amazonaws.com/PMC13812686.1/PMC13812686.1.xml), Figs. 1, 2 and 4–7. The ammonia and hydrogen entries are product molecules per **whole** MoFe protein per second. The electron columns count electrons per whole protein per second. Only the Mo enzyme is used. Nitrogen measurements are at 1 atm N₂.

| °C | H₂ under Ar, $a$ | H₂ under N₂, $h_2$ | NH₃ under N₂, $n$ | Ar electrons, M | N₂ electrons, M |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.75 ± 0.03 | 0.25 ± 0.01 | 0.21 ± 0.01 | 1.5 ± 0.1 | 1.1 ± 0.1 |
| 20 | 4.24 ± 0.02 | 1.29 ± 0.02 | 1.26 ± 0.04 | 8.5 ± 0.1 | 6.4 ± 0.2 |
| 30 | 10.45 ± 0.20 | 3.18 ± 0.05 | 2.89 ± 0.03 | 20.1 ± 0.4 | 15.0 ± 0.2 |
| 40 | 19.21 ± 0.62 | 6.88 ± 0.09 | 4.87 ± 0.03 | 38.4 ± 1.2 | 28.4 ± 0.3 |
| 50 | 27.29 ± 1.06 | 10.49 ± 0.61 | 5.84 ± 0.15 | 54.6 ± 2.1 | 38.5 ± 1.7 |

Write $A,N$ for total electron rates under Ar and N₂. In S,
$A=2a,\ N=2h_2+3n$. The obligatory hydrogen is already in $h_2$. Using $4n+2h_2$ would double count it. At 30 °C, S gives $A=20.90$ and $N=15.03$. The Ar value differs from M by 0.80, beyond last-place rounding of the means. I keep the two readings separate. **The primary test uses only $n$.**

Treat the reported average rates as stationary. Each protein has two catalytic halves, and each completed N₂ gives two NH₃. Hence the average productive current per nominal cofactor is $J=n/4$, and its time budget per N₂ is $C_T=1/J=4/n$. No independence of the two halves is needed. An inactive fraction would tighten the budget per active site. The interpretation presumes negligible endpoint inventories on the scale of the reported product totals and attributes the measured ammonia to N₂ reduction. The source checks linearity via hydrogen evolution under Ar. Stationarity under N₂ remains a modeling assumption.

### 1.2 Sensitivity convention

A printed $v\pm d$ permits $v'\in[v-wd-p,v+wd+p]$. For product columns I use either $p=0$ or an additional half last place $p=0.005$, and for the M electron columns $10p$. The parameter $w$ multiplies the **printed** spread. This is a deterministic sensitivity analysis using independent rectangles. It is not a confidence calculation. In particular M totals and ammonia are physically correlated. The rectangles allow more variation than enforcing their covariance could. Only temperatures and reported central values are taken as fixed in statements labeled central.

## 2. A two-step time constraint

Let $P_i$ be the fraction of aggregate cofactor time in precursor states eligible for step $i$, $i=C,L$. These sets are disjoint on one cofactor. Define $k_i$ as gross forward crossings per unit eligible time. The necessary inequalities also hold with upper bounds on the conditional intensities in these states. Parallel microscopic channels for one step must be included together. The boundaries refer to chemically defined states, with a consistent convention for recrossings.

**Proposition 1.** If fraction $f$ of productive N₂ uses both steps, then

$$
 fJ\left(\frac1{k_C}+\frac1{k_L}\right)\le 1.
 \tag{1}
$$

Indeed each such N₂ requires both crossings, so $P_i k_i\ge fJ$. Add the inequalities after division by $k_i$ and use $P_C+P_L\le1$. This counting argument admits reverse events, missed delivery cycles, nonexponential waiting, kinetic heterogeneity and other products. It only needs well-defined time averages. For distinct required fractions $f_i$, substitute $f_i/k_i$ in the sum. If one uses actual gross rates and $r_i$ forward crossings per total N₂, $P_i=Jr_i/k_i$. This explains the distinction between minimum required time and actual occupancy.

Below $f=1$ unless indicated. Write $W=1/k_C+1/k_L$. The quantity $W/C_T$ measures the minimum time share due to one crossing of each. It equals the precursor time share for one visit each without retries using the actual rates. A bound on $W$ by itself does **not** limit additional occupancy from repeated attempts. All subsequent upper bounds on explained time can also be applied to actual waits $r_i/k_i$ if the stated temperature hypotheses hold for those waits.

The feasible set $W\le C_T$ is sharp given just these time constraints. A serial renewal model with two exponential waits of the specified means and a remaining nonnegative mean $C_T-W$ realizes the current. Zero remaining time can be taken as a limit. This construction establishes sharpness for time accounting only. It supplies no chemical model of the remaining events.

### 2.1 Rate-equivalent barriers

Use Kelvin, seconds and thermochemical kcal/mol. Define
$$
 \nu_T=k_{\rm B}T/h,\quad
 G_i(T)=RT\log(\nu_T/k_i),\quad
 g_T(D)=RT\log(\nu_T D).
$$
Here $R=k_{\rm B}N_A/4184$, with the [exact SI defining constants](https://www.nist.gov/si-redefinition/meet-constants). For a [transition-state description](https://goldbook.iupac.org/terms/view/T06470) with consistent standard state, $G_i=\Delta G_i^\ddagger-RT\log\kappa_i$, with multiplicities included once. The rate definition works more generally. Define the net lowering from nominal potential height $E_i$ by $\delta_i=E_i-G_i$. This quantity combines all differences between the potential model and the effective rate. It cannot be assigned to tunneling alone.

For any positive time budget $D$ the exact joint test is
$$
 \exp\!\left(\frac{E_C-\delta_C-g_T(D)}{RT}\right)
 +\exp\!\left(\frac{E_L-\delta_L-g_T(D)}{RT}\right)\le1.
 \tag{2}
$$
Use $D=C_T$ for (1). The other budgets in this table require §5's extra assumptions.

| °C | $C_T$, s | $g_T(C_T)$ | $B_S$, s | $B_M$, s | $g_T(B_S)$ | $g_T(B_M)$ |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 19.04762 | 18.20423 | 4.69841 | 5.07937 | 17.41664 | 17.46051 |
| 20 | 3.17460 | 17.82358 | 0.79365 | 0.78431 | 17.01599 | 17.00910 |
| 30 | 1.38408 | 17.95169 | 0.38874 | 0.35119 | 17.18668 | 17.12548 |
| 40 | 0.82136 | 18.23932 | 0.21485 | 0.21389 | 17.40482 | 17.40204 |
| 50 | 0.68493 | 18.72531 | 0.20179 | 0.20197 | 17.94053 | 17.94109 |

At 20 °C each step separately requires more than $E_i-17.823577$ kcal/mol of lowering if both rates are finite. These marginal infima are approximately 8.1764–11.1764 and 14.1764–18.1764. They cannot both be saturated.

**A route fraction test.** For the most favorable nominal pair $(26,32)$, leaving both barriers unchanged limits $f$ to below $2.70\times10^{-11}$ at 20 °C. Even net lowerings of at most 8 and 14 respectively give $f\le0.36936$, or $f\le0.38304$ at the most favorable $w=1,p=0.005$ ammonia value. In contrast, lowerings 9 and 15 give equal effective heights of 17, which clear the entire central total-time test by the next result. These pairs illustrate the discrimination required of a future calculation. They are not estimates of corrections.

## 3. When one temperature suffices

Let $T_* = 293.15$ K, $g_i=g_{T_i}(D_i)$ for temperature index $i=0,\ldots,4$ in increasing order, and $g_*=g_1$. Define $u,v$ as the two terms of (2) at $T_*$. If both $G$'s are constant over the measured points, their combined time fraction at temperature $T_i$ is
$$
 F_i=e^{(g_*-g_i)/(RT_i)}(u^{r}+v^{r}),\qquad r=T_*/T_i .
 \tag{3}
$$
On the simplex $u,v\ge0,\ u+v\le1$, the maximum of the parenthesis is 1 for $r\ge1$ by superadditivity of the power, and $2^{1-r}$ for $0<r<1$ by concavity. The two extremes correspond to concentrating the time on one step or splitting it equally. Values with a zero wait are limiting cases.

**Theorem 2.** For the central measurements, the 20 °C simplex is necessary and sufficient for the five time inequalities with constant rate-equivalent heights. This applies separately to each budget below.

| Budget | 20 °C equal-height ceiling | max at 10 °C | max at 30 °C | max at 40 °C | max at 50 °C |
|---|---:|---:|---:|---:|---:|
| Total $C_T$ | 17.419784 | 0.508394 | 0.827126 | 0.535896 | 0.261881 |
| $B_S$ | 16.612200 | 0.490644 | 0.770691 | 0.559581 | 0.252746 |
| $B_M$ | 16.605306 | 0.448319 | 0.843389 | 0.555894 | 0.249828 |

The table evaluates (3) at the extrema, with values rounded for display. Every entry outside 20 °C is strictly below 1, proving sufficiency. The equal-height ceiling is $g_*-RT_*\log2$. All five inequalities refer to the measured temperatures, with no interpolation guarantee.

**Corollary for varying barriers.** Suppose each effective height increases by at most $d$ between 20 and 50 °C. The warm bound in (3) is multiplied by at most $\exp[d/(RT_4)]$. This follows termwise and needs no assumptions about the intervening points. For $D=C_T$, set $d=0$ to get the following bounds. The last column inverts the inequality for $F_4\ge1/2$.

| Ammonia box $(w,p)$ | Upper bound on $F_4$ if neither height increases | Minimum rise of at least one height for half the time, kcal/mol |
|---|---:|---:|
| central | 0.261882 | 0.41529 |
| (1, 0.005) | 0.277849 | 0.37729 |
| (2, 0.005) | 0.293583 | 0.34192 |

Here $g_*$ is maximized and $g_4$ minimized over the box. For example a constant downward energy shift plus a temperature-independent enhancement factor $\kappa\ge1$ gives $G=E-\delta_{\rm energy}-RT\log\kappa$, satisfying the nonincrease condition. A negative activation entropy or a strongly temperature-dependent transmission can escape this class.

## 4. What if corrections change only the prefactors?

A constant correction in kcal/mol and a constant rate multiplier have different thermal signatures. Put
$$
 x_i=(1/T_i-1/T_2)/R,\quad t_j(T)=1/k_j(T),\qquad
 H_{j,i4}=\frac{\log[T_i t_j(T_i)/(T_4 t_j(T_4))]}{x_i-x_4}.
$$
Here $j\in\{C,L\}$. The $H$'s are secants of **individual** scaled waits. They equal activation enthalpies for constant-enthalpy Eyring kinetics with constant prefactors. In contrast the four adjacent secants of the measured $T C_T$ are about 28.98, 14.07, 9.23 and 3.02 kcal/mol. Their variation motivates retaining all five points.

**Theorem 3.** Assume $H_{C,i4}\ge26,\ H_{L,i4}\ge32$ for $i<4$. In particular this includes treating the nominal barriers as activation enthalpies with arbitrary constant rate multipliers. Let $s_j=t_j(T_4)/C_{T_4}$, and $Y_i=T_i C_{T_i}$. The exact projected time region in the nonnegative quadrant, including its limiting edges, is
$$
 \sum_{j=C,L} M_{ij}s_j\le1,\qquad
 M_{ij}=\frac{Y_4}{Y_i}\exp[L_j(x_i-x_4)],\quad
 (L_C,L_L)=(26,32).
 \tag{4}
$$
Necessity follows by exponentiating the secant floors. Conversely one can choose each secant equal to its floor using a single constant prefactor per step, then allocate the surplus time as in Proposition 1. This converse concerns the class specified by the floors, with no additional temperature constraints.

| °C | $M_{iC}$ | $M_{iL}$ |
|---:|---:|---:|
| 10 | 12.508643 | 46.821432 |
| 20 | 14.987617 | 38.993545 |
| 30 | 7.626047 | 14.125618 |
| 40 | 3.135301 | 4.225312 |
| 50 | 1 | 1 |

Only 10 and 20 °C are active. The lines intersect near $(0.0365815,0.0115847)$. The 20 °C row alone gives $s_C+s_L\le0.066722$, attained in the limit $s_L\to0$. The 10 °C row gives $s_L\le0.021358$. The marginal infima for the **50 °C** rates are 21.88192 and 68.35929 s⁻¹. At $w=1,p=0.005$, maximizing $Y_i$ for $i<4$ and minimizing $Y_4$ gives the most permissive fractional region. The two fraction bounds become 0.071030 and 0.023612, and the rate infima become 21.10042 and 63.47648 s⁻¹. In converting back to rates $Y_4$ cancels.

For example, suppose the corrected 50 °C rates are $30,100\ {\rm s}^{-1}$. Each alone clears its marginal requirement. Even at the lowest allowed slopes the combined demands at 10 and 20 °C are **1.292 and 1.299 times** the available time. The pair remains excluded throughout the wider one-spread box. This exclusion would not follow from a 50 °C rate comparison alone.

## 5. A conditional test using electron delivery

Sections 2–4 with $D=C_T$ permit overlap with Fe protein cycling. This section asks what follows from an additional, falsifiable accounting model. Use $A/2$ as the reference rate of electron-delivery opportunities per cofactor. Assume that delivering the observed $N/2$ electrons per cofactor per second claims at least $N/A$ of its time and that the charged time does not overlap the two chemical waits. This requires a transferable reference speed. Under those assumptions the available time and the equivalent number of lost opportunities per N₂ are
$$
 B_T=C_T(1-N/A),\qquad m_T=(A/2)B_T=2(A-N)/n .
 \tag{5}
$$
One interpretation has opportunities at a fixed mean pace, with certain intervals unavailable for productive delivery. Counting a missed cycle and also charging its duration as chemical waiting would count the same loss twice. If productive delivery is faster in a different state or the charged intervals overlap, $W\le B_T$ need not hold. Equation (5) is not a measurement of ATP hydrolysis.

**Explicit compatibility witness.** Set both effective heights to 16 kcal/mol at all five points. Even taking the smallest available $B_T$ at every temperature in the $w=1,p=0.005$ boxes gives $W/B_T<0.405$ for S and $<0.576$ for M. One can allocate $C_T N/A$ to delivery and $B_T-W$ to remaining waits. This is an existence example for the time constraints. Such a height would require at least 10 and 16 kcal/mol of lowering even at the low ends of the nominal ranges. Its physical attainability has not been established.

**Test with an unknown constant loss.** Suppose the whole deficit consists of the two waits plus an unknown $b\ge0$ reference cycles per N₂, independent of temperature. Thus
$W_T=2(m_T-b)/A_T$.
If $m_{50}>m_{20}$, then for positive waits
$$
 \frac{W_{20}}{W_{50}}=
 \frac{A_{50}}{A_{20}}\frac{m_{20}-b}{m_{50}-b}
 \le \frac{B_{20}}{B_{50}} .
$$
Here and below temperature subscripts 20 and 50 denote °C. The ratio $T_{20} W_{20}/(T_{50} W_{50})$ is a weighted average of $\exp[H_{j,14}(x_1-x_4)]$ with weights proportional to the warm waits. At least one secant must therefore satisfy
$$
 \min_j H_{j,14}\le\frac{\log(T_{20}B_{20}/(T_{50}B_{50}))}{x_1-x_4}.
 \tag{6}
$$
This remains true for any number of positive serial terms in $W$. The right side is largest at the maximum cold and minimum warm deficits. The extremal corners follow from monotonicity of (5) in the printed variables. For S, for example, $B=4(1-h_2/a)/n-6/a$, with $a>h_2$ throughout the boxes used here.

| Reading | $w,p$ | max $m_{20}$ | min $m_{50}$ | upper bound in (6), kcal/mol |
|---|---|---:|---:|---:|
| S | 0, 0 | 3.3651 | 5.5068 | 7.982 |
| M | 0, 0 | 3.3333 | 5.5137 | 7.902 |
| S | 1, 0 | 3.8033 | 4.1035 | 10.318 |
| M | 1, 0 | 3.9344 | 4.1068 | 10.472 |
| S | 1, 0.005 | 3.8765 | 4.0884 | 10.452 |
| M | 1, 0.005 | 4.1152 | 4.0701 | separation lost |

Thus for either reading with one printed spread and no padding, assigning all additional time to the pair and a constant loss requires at least one effective slope **more than 15.52 kcal/mol below** the smaller nominal barrier. For padded M, the argument allowing unknown $b$ no longer gives this conclusion.

Even allowing a variable nonnegative leftover, if every term of interest has $H_{j,14}\ge26$, its combined fraction of $B_{50}$ is bounded by
$$
 \frac{T_{20}B_{20}}{T_{50}B_{50}}\exp[-26(x_1-x_4)] .
$$
This uses only $W_{20}\le B_{20}$ and the slope floors. It is below 0.057 centrally and below 0.089 for both one-spread padded readings. This weaker test survives the loss of separation.

## 6. A five-temperature inverse problem without assigned slopes

Does the shape of the data permit the two proposed waits to account for essentially the whole budget at **all** five temperatures? The following test quantifies the least time that has to be assigned elsewhere at some temperature if those waits have fixed Eyring parameters. Remaining time may include all other steps, gating, returns or idle time. There is no assumption that the true enzyme should attain the optimum.

For any of the budgets $D_i$, let $Y_i=T_iD_i$, with allowed range $[\ell_i,u_i]$. Let $F(x_i)$ now denote a **scaled time** $T_iW_i$. Consider two classes.

* **Pair.** $F(x)=a e^{Hx}+c e^{Kx}$, with $a,c\ge0$, arbitrary real $H,K$. This allows separate constant effective enthalpies and prefactors. Coefficients have units K s and equal the contributions at 30 °C.
* **Band.** $F(x)=\int_{[0,36]}e^{Hx}\,d\mu(H)$ for any finite nonnegative measure. This permits any number of additive fixed-enthalpy waits in the specified range, including a continuum. The range is a sensitivity hypothesis motivated by the stated heights. The two classes are not nested. Parallel competing paths generally add rates, so this integral should not be interpreted as a mixture of parallel rates.

Define $q^*$ as the supremum of $q\in[0,1]$ such that some $F$ and some allowed data satisfy
$$
 qY_i\le F(x_i)\le Y_i\qquad(0\le i\le4).
 \tag{7}
$$
This is the most favorable **minimum explained fraction** across the temperatures. Equivalently $q\ell_i\le F_i\le u_i$ for every $i$. To see sufficiency choose $Y_i=\max(\ell_i,F_i)$. The intervals are filled because each row maps a connected rectangle continuously to a real interval, independently across temperatures. For C the interval endpoints use ammonia alone. For S and M they follow by (5).

### 6.1 Results

**Theorem 4.** The optima of (7) are enclosed as follows. The verifier constructs both a feasible function and a global obstruction in every row.

| Budget | $w,p$ | Pair $q^*$ | Band $q^*$ |
|---|---|---|---|
| Total | 0, 0 | [0.910619898, 0.910619899] | [0.918558740, 0.918558741] |
| Total | 1, 0.005 | [0.943906270, 0.943906271] | [0.958710808, 0.958710809] |
| Total | 2, 0.005 | [0.974319968, 0.974319969] | [0.992017741, 0.992017742] |
| $B_S$ | 0, 0 | [0.833328211, 0.833328212] | [0.846425698, 0.846425699] |
| $B_M$ | 0, 0 | [0.876201582, 0.876201583] | [0.885895413, 0.885895414] |

For instance even two unconstrained fixed enthalpies leave at least 8.938% of total central time elsewhere at some measured temperature. In the two-spread padded box, they still leave at least 2.568%. This is a joint shape constraint. Allowing other steps their own temperature dependence is quite consistent with the result.

The central pair witness has slopes about 4.132 and 34.495 kcal/mol and amplitudes 304.710 and 77.373 K s. These values are extremizers of a mathematical problem. They give no physical estimates or assignments to capture and cleavage. Exchanging the labels cannot affect (7).

### 6.2 Proof of the certificates

**Common lower bound.** For a positive trial $f$ in the relevant class set
$$
 s=\max_i f_i/u_i,\qquad
 q_{\rm lo}=\min\left(1,\frac{\min_i f_i/\ell_i}{s}\right).
$$
Then $f/s$ is feasible at $q_{\rm lo}$. The code takes an upper enclosure of $s$ and lower enclosures in the numerator.

**Zero-count lemma.** A nonzero real linear combination of $m$ exponentials with distinct real exponents has at most $m-1$ real zeros counting multiplicity. Divide by the smallest exponential, then differentiate. The derivative has at most $m-1$ terms. Between successive distinct zeros there is a derivative zero, and a zero of multiplicity $d$ contributes $d-1$ at the same point. Induct from a single exponential, treating a constant separately. This also shows linear independence, or one may take a limit after dividing by the largest exponential.

**Pair upper bound.** For any positive two-term trial $f$, put
$$
 U_2=\frac{\max_{i=0,2,4} f_i/\ell_i}{\min_{i=1,3} f_i/u_i}.
$$
If $q>U_2$, choose $\rho$ strictly between $1/\min_{\rm odd}(f_i/u_i)$ and $q/\max_{\rm even}(f_i/\ell_i)$. A feasible $F$ has $F-\rho f$ strictly positive at even indices and strictly negative at odd indices. The $x_i$'s are strictly ordered. Four distinct zeros of a nonzero sum with at most four terms are impossible. Thus $q^*\le U_2$, including coincident or arbitrarily large exponents.

**Band upper bound.** Write $v(H)_i=e^{Hx_i}$. Choose an interior $h_0$ and use the signed four-column minors of the matrix with rows
$$
 v(0),\quad v(h_0),\quad v'(h_0),\quad v(36)
$$
to produce a null vector $\lambda$ normalized by $\lambda_4=1$. The derivative has entries $x_i e^{h_0 x_i}$. Laplace expansion with a repeated row proves the null identities exactly. The verifier checks the normalizing minor is nonzero and the signs are $+,-,+,-,+$.

The function $P(H)=\lambda\cdot v(H)$ has zeros at 0 and 36 and a double zero at $h_0$. These exhaust its four possible zeros by the lemma. Since $x_0$ is the largest exponent and $\lambda_0>0$, $P$ is positive above 36, crosses at 36, and stays nonpositive throughout [0,36]. Integration gives $\lambda\cdot F\le0$ for the entire band class. Applying (7) yields
$$
 q^*\le U_{\rm band}=
 \frac{-\sum_{\rm odd}\lambda_i u_i}{\sum_{\rm even}\lambda_i\ell_i}.
 \tag{8}
$$
No enthalpy grid or finite-support assumption enters this upper bound. The lower bound uses masses at $0,h_0,36$.

The trial values were found by seeking $f_i=q\ell_i$ at even indices and $f_i=u_i$ at odd ones. Solving these five nonlinear equations is only a way of finding good witnesses. Exact decimal trials are given in `TRIALS` in the code. Neither convergence nor uniqueness of the numerical fit is used in the proof. An approximate double root could give an erroneous sign. The zero here is imposed on the **exact** cofactor vector for a rational $h_0$, independently of numerical fit error.

**A nuisance term.** Under (5) one can also add $b z_i$ to the band function, $z_i=2T_i/A_i$, for an unknown constant cost in reference cycles. For central data, positivity implies $0\le b\le\min_i m_i$. Increase the numerator of (8) by at most
$\min_i m_i\max(0,\lambda\cdot z)$. This gives upper bounds 0.887479 and 0.952908 for S and M. These last two bounds are not claimed sharp.

### 6.3 How much data variation restores exact agreement?

To avoid interpreting the last decimals of measured means as exact physics, let $w_*$ be the infimum width multiplier permitting $F_i=Y_i$ at every temperature. The following certified brackets use the pads shown. They ask about a full-time explanation by the stated functions. There is no nuisance term in this table.

| Budget | $p$ | Pair $w_*$ | Band $w_*$ |
|---|---:|---|---|
| Total | 0.005 | [2.8025013, 2.8025033] | [2.2390823, 2.2390843] |
| $B_S$ | 0 | [0.6653987, 0.6654007] | [0.6057738, 0.6057758] |
| $B_M$ | 0 | [0.4186521, 0.4186541] | [0.3696539, 0.3696559] |

For each left endpoint the corresponding dual or alternation bound is strictly below 1. At each right endpoint an explicit unscaled trial lies strictly inside every permitted interval. Nesting of boxes proves the bracket. In particular, **the central failure of two Eyring terms to reproduce the whole argon-subtracted delay disappears within one printed spread** for either reading. This sensitivity is compatible with (6). Exact agreement then uses one low slope. Total-time agreement by just two terms is a stronger demand and fails even at twice the printed spread plus the ammonia rounding allowance.

## 7. Reproducibility, scope and open physics

`verify_all.py` uses exact fractions, with enclosing rational intervals rounded outward after interval operations. For $0\le z\le1/8$ it sums the exponential through degree 24 and bounds the tail by twice the first omitted term, since all successive ratios are below $1/2$. Squaring after halving the argument and reciprocation for negative arguments preserve enclosure. For the logarithm reduce by powers of two to $1\le y\le2$ and use $z=(y-1)/(y+1)$. After the odd term 79 of the atanh series the omitted log tail is bounded by $2z^{81}/[81(1-z^2)]$. The series follows by integrating the geometric series for $1/(1-z^2)$. These bounds and elementary calculus, determinant expansion and the counting argument above suffice. There is no reliance on a numerical optimizer, external theorem package or kinetic simulator.

The verifier checks inequalities on transcribed inputs. It cannot authenticate the source, infer data covariance, verify the precursor assignments, or confirm the physical assumptions about rate corrections and time overlap. The [related public submission on PC-8188](https://github.com/OpenRSI-Foundation/physics-commons/issues/13078) addresses reaction-path motion and model tunneling factors. None of its numerical claims enter the certificates here.

**What remains open.** The data alone admit a fast pair with time left for other reactions, and exclude a slow pair even if every other event is instantaneous. Deciding between them requires precursor-specific free energies, state populations and dynamical corrections on a common convention, with aggregation over parallel channels. A measured total temperature slope cannot provide these quantities separately. Under a proposed rate model, (2) tests throughput directly, (4) tests a pair of temperature laws jointly, and (7) tests whether those waits can account for a stated share of the measured timing. Failing only the last test can require other sources of delay while leaving the proposed microscopic path intact.
