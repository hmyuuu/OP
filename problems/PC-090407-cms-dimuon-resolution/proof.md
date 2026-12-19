# A per-muon table giving a fitted Z width of 1.1817 GeV on PC-90407

**Result.** On the 13 held-out Run2016G runs, the [submitted table](submission.zip) gives **$S=1.1817365$ GeV**. The pinned pilot gives $1.2115156$ GeV on exactly the same pairs. The reduction is **$0.0297791\pm0.0031304$ GeV** (2.458%, 9.51 paired standard errors, 100 resamples). The unmodified v1.1 checker accepted the table and reported a candidate record at verification **0**. Official level 2 requires independent retraining and audit. This is an empirical upper bound on the attainable score for these data. It neither establishes a minimum nor confers an official record.

**There is a separate result without momentum-spectrum shrinkage.** The same two impact-parameter corrections followed by a constant scale give **$1.2036934$ GeV**, improving on the pilot by $0.0078222\pm0.0023453$ GeV (0.646%, 3.34 paired errors). This is the cleaner comparison for readers interested in tracking. The lowest score uses a sample-dependent momentum prior. It can compress the local momentum response and changes the interpretation of a fit that fixes the natural width.

These are independent results obtained using [CMS open data, DOI 10.7483/OPENDATA.CMS.ZQS3.LGLP](https://doi.org/10.7483/OPENDATA.CMS.ZQS3.LGLP), with the [CMS legacy validated luminosity sections](https://opendata.cern.ch/record/14220). I acknowledge the CMS Collaboration and CERN for making the data available. All analysis choices and claims here are the author's responsibility. Neither CMS nor CERN has endorsed these results or released these calibrations.

## Evidence and scope

I used [Yue Ma's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3276) and the [v1.1 materials at commit ae94c10d](https://github.com/yuema137/physics-commons-tasks/tree/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution). The [task specification](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/task.md), [checker](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/check.py) and [fit implementation](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/dimuon.py) define every score in this report.

I retrieved the ROOT metadata and all baskets required by the [reference selection](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/skim.py) from the nine [manifest files](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/data_manifest.json) by HTTP byte range. I checked the validation JSON's SHA-256 and Adler-32. I did not download or hash all unused ROOT branches. I ran the reference per-file selection serially, concatenated the outputs and sorted by run, luminosity section and event. The complete 1,492,071-row skim matched the pinned content SHA-256 exactly.

```text
591913983a1ed383ff539d5635bd6dbdba77d4c7fda327d6d304fa3b9e77f8e3
```

The events pass the specified double-muon triggers and good-section list. Tight muons have $`|\eta|<2.4`$, $`p_T>5`$ GeV, $`|d_{xy}|<0.2`$ cm and $`|d_z|<0.5`$ cm. The leading two must have opposite signs and exceed 20 and 10 GeV respectively. Raw mass must lie in (2.5,4.5), (8,12) or (60,120) GeV. I used the exact [chronological run lists](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/split.json).

| Use | Runs | Range | Pairs |
|---|---:|---:|---:|
| Fit coefficients and spectrum | 35 | 278820–279841 | 906,116 |
| Choose model and hyperparameters | 11 | 279844–280018 | 228,939 |
| Evaluate frozen tables | 13 | 280024–280385 | 357,016 |

All three new tables were fixed and evaluated on validation before the first new test score. The main choice was gain 3. Controls use gain 0 and gain 1. All test attempts, including controls and reference comparisons, are documented in the archive. During development I also tried pilot rescalings, uncertainty interactions and direct fits of momentum-dependent response curves to mass residuals. Some direct fits moved the barrel peak too far on validation. I used the inclusive single-muon spectrum for the last stage. The fit uses no simulation. The inference fields are confined to the muon's own $`\eta,\phi,q,p_T,d_{xy}^{BS},d_{xy},\sigma(d_{xy})`$ and original relative momentum uncertainty. The reference skim contains isolation columns for digest compatibility. They are never supplied to training or inference.

## Construction

Write $p=p_T$ in GeV, $q=\pm1$, and $k=q/p$. Each table updates $k$, then replaces $p$ by $q/k$. The checker assigns an internal-edge tie to the right bin, clamps out-of-range indices and flattens the indices in C order. Other fields stay at their original values.

| Stage | Axes in lookup order | Bins | Curvature update |
|---|---|---:|---|
| 1 | $\eta,\phi$ | 224 | Rochester UL2016 postVFP $a k+b$ |
| 2 | $\eta,p,d_{xy}^{BS}$ | 648 | $`k+c_B d_{xy}^{BS}`$ |
| 3 | $`\eta,\sigma(d_{xy}),d_{xy}`$ | 648 | $`k+c_V d_{xy}`$ |
| 4 | $q,\eta,\mathrm{relPtErr},p$ | 9,504 | $ak+b$ |

There are 11,024 bins. The offline verifier checks all coefficients, edge lists and feature names. The first stage copies the pinned Rochester data table unchanged. The scale method is described by [Bodek et al.](https://arxiv.org/abs/1208.3710). The beam-spot idea comes from [CMS, JHEP 01 (2021) 148, §5](https://doi.org/10.1007/JHEP01(2021)148). The [proposal's pilot](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/reference/pilot.py) already uses a linearized pair-mass fit. The new fit estimates both vertex terms jointly, shares coefficients between signs and detector sides, regularizes their interactions and downweights mass tails smoothly.

### Joint geometry fit

I used training pairs with Rochester mass $`76<m<106`$ GeV. The absolute- $\eta$ edges are $0,.5,.8,1,1.2,1.4,1.6,1.8,2,2.1,2.2,2.3,2.4$. The beam-spot auxiliary edges in GeV are $0,24,30,36,44,55,75,110,170,10000$. The primary-vertex auxiliary edges for the reported transverse impact-parameter error in cm are $0,.00135,.00155,.0018,.0021,.0026,.0035,.005,.010,1$. Set the beam term to zero for $p\ge170$ or outside the central $`[-0.016,0.016)`$ cm bin and the vertex term to zero outside $`[-0.010,0.010)`$ cm. Training uses absolute-value cuts and absolute eta. The stored table mirrors the eta bins with the checker's right-edge convention, which determines exact negative-edge ties.

For each active term let $e$ be the eta index and $t$ the auxiliary index. Fit

```math
 c(e,t)=c_0(e)+s_1 u_e+s_2 v_t+s_3 w_{et}.
```

The two terms have independent parameters. The initial beam vector is
$(.04,.05,.065,.075,.08,.07,.06,.075,.09,.115,.14,.175)$
in $`(\mathrm{GeV\,cm})^{-1}`$, a fixed starting shape. The primary-vertex vector starts at zero. The effect scales are $(.10,.022,.018)$ and $(.032,.022,.012)$ respectively. Write the resulting muon curvature as $`K_i=k_i+\mathrm{initial\ term}_i+X_i\beta`$, where $X_i$ includes both signed distances and the effect scales.

For fixed directions and massless muons,
$`m^2=2p_1p_2[\cosh(\eta_1-\eta_2)-\cos(\phi_1-\phi_2)]`$.
Consequently the log mass changes by $`-\tfrac12\sum_i\log(K_i/k_i)`$. For each training pair define

```math
 y=91.08\log(m/90.95)-45.54\sum_i\log(K_i/k_i),\quad
 A=45.54\sum_i X_i/K_i,\quad W_{jj}=\exp[-y_j^2/(2h_j^2)] .
```

Here $h=2,2.4,2.9$ GeV in the three max- $|\eta|$ categories. The 90.95 GeV center is a fixed training choice. The checker's fitted Z target remains 91.08 GeV. With $W$ held fixed and $y(\beta+d)\simeq y-Ad$, differentiating $`\|W^{1/2}(y-Ad)\|^2+7\|\beta+d\|^2`$ gives

```math
 d=(A^\top WA+7I)^{-1}(A^\top Wy-7\beta).
```

The matrix is positive definite since its quadratic form is at least $`7\|d\|^2`$. Start at zero and perform seven updates $\beta\gets\beta+1.35d$, recomputing weights and derivatives. This defines an algorithm with a unique linear solve per step. It makes no convergence or global-optimality assumption. Geometry coefficients are rounded to 12 decimals. Only the training surrogate uses the massless response. The checker recomputes both four-vectors with $m_\mu=0.1056583755$ GeV for every score.

### Spectrum term and its limitation

For motivation, suppose $Y=\log p=\theta+\epsilon$ with independent Gaussian noise of constant variance $s^2$. If $f$ is the density of $Y$, differentiating the Gaussian convolution gives
$`s^2 f'(y)=\int(\theta-y)\varphi_s(y-\theta)\,dP(\theta)`$.
Division by $f(y)$ yields the posterior mean shift $s^2(\log f)'(y)$, [Tweedie's formula](https://doi.org/10.1198/jasa.2011.tm11181). For a density $H$ in $p$, the log-coordinate score is $1+pH'(p)/H(p)$. The actual data have varying uncertainties and the model uses a pooled histogram. This identity motivates the shape only. In particular, gain 3 is a validation-tuned multiplier, with no claim of posterior optimality.

I pooled both post-geometry muons from **all** training pairs. The half-GeV histogram has edges 0 through 150.5 GeV. Smooth its counts with a Gaussian of standard deviation 3.3 bins and compute the derivative with the corresponding first derivative filter, dividing by 0.5 GeV. Evaluate $1+pH'/\max(H,1)$ at bin centers and interpolate to knots at 25, 29, 32, 35, every integer 37 through 56, then 59, 62, 66, 71, 77, 85, 95, 110 GeV. Multiply by a piecewise linear taper $T$ with values $0,1,1,0$ at 25, 33, 75, 110. Use relative-error edges 0, the odd thousandths from .007 through .039, then 1. Take bin midpoints with outer representatives .006 and .041, capped at .030.

At each knot form the relative curvature change $-g s^2 T(1+pH'/\max(H,1))$ for gain $g$. Apply the following slope limiter to every curve. Sweep left-to-right 120 times, resetting the two endpoint changes to zero after each sweep. For adjacent changes $v,w$ at $`x_i,x_{i+1}`$, set $`\rho=x_i/x_{i+1}`$, $`a_*=(v-\rho w)/(1-\rho)`$ and

```math
 d_*=(a_*-\mathrm{clip}(a_*,-.099,.099))(1-\rho)/(1+\rho).
```

Replace $(v,w)$ by $`(v-d_*,w+d_*)`$. Substitution shows that this clips the intercept of the interpolated change for that segment. Later segments can affect earlier ones, so the verifier checks the actual final table.

In each of the absolute-eta bands with edges $0,.9,1.6,2.1,2.4$, subtract the taper times the sum of interpolated training changes divided by the sum of training tapers, then apply the limiter again. This centers the first-pass change before re-limiting. Add the constant factor 1.0002 to the resulting changes to obtain the curvature ratio $R(p)$. Outside the knots the ratio equals 1.0002. For a linear segment $R(p)=a+dp$, $kR(p)=ak+qd$. Thus a table with charge bins and $b=qd$ implements the interpolant. Its coefficients are rounded to 14 decimals.

At fixed other fields $p'=p/R(p)$ has logarithmic slope $a/R(p)$ inside a segment. Since the denominator is affine and positive, endpoints suffice for bounding both ratio and slope. Checking every endpoint as a decimal rational gives $`0.99129 < R < 1.01918`$ and $`0.88475 < a/R < 1.04998`$. The maximum jump in $R$ from rounding is $8.3\times10^{-13}$. These bounds concern stage 4 alone. The gain-zero table has exactly $R=1.0002$, hence unit logarithmic slope.

For test pairs within 3 GeV of 91.08 in Rochester mass, the means of the two muons' stage-4 logarithmic slopes, averaged by category, are 0.9930, 0.9911 and 0.9845. This measures the local response to a common fractional change of the stage-4 inputs at fixed other fields. **A narrower fitted core does not establish an equal improvement in intrinsic detector resolution.** The prior can also shrink genuine mass variation. The scale tests constrain peak locations in specified populations and leave room for such behavior. I would use the gain-zero result to assess the tracking improvement and would validate any spectrum term anew for other processes or mass measurements.

## Held-out checks

The fixed Rochester Z set uses $`70<m<110`$ GeV. Its 296,534 pairs all enter the fit. Each category has 120 quarter-GeV bins from 75 to 105 GeV plus underflow and overflow. The fit normalizes the model over 70–110 GeV, assigning the two end integrals to the tail bins. The score is $`S=\sum_j n_j\sigma_j/\sum_j n_j`$. No correction changes the $n_j$.

| Maximum $`\lvert\eta\rvert`$ | Pairs | Pilot $\sigma$ | Gain 0 $\sigma$ | Gain 3 $\sigma$ | Gain 3 fitted $M$ | Gain 3 deviance / 116 |
|---|---:|---:|---:|---:|---:|---:|
| [0, 0.9) | 57,529 | 0.75613 | 0.75441 | 0.73930 | 91.08758 | 101.05 / 116 |
| [0.9, 1.6) | 109,141 | 1.10827 | 1.09912 | 1.08223 | 91.06608 | 115.40 / 116 |
| [1.6, 2.4) | 129,864 | 1.50002 | 1.49061 | 1.46136 | 91.05255 | 131.73 / 116 |

Masses and widths are in GeV. The model uses the Lorentzian with $M$ free and $\Gamma=2.4955$ GeV, convolved with a normalized Crystal Ball kernel. For $t=u/\sigma$ the kernel is proportional to $\exp(-t^2/2)$ for $`t>-\alpha`$ and $(n/\alpha)^n\exp(-\alpha^2/2)(n/\alpha-\alpha-t)^{-n}$ otherwise. The kernel support is $[-25,25]$ GeV. Add a normalized exponential background with free slope and signal fraction. The binned fit minimizes $2\sum(\mu-N+N\log(N/\mu))$ with zero-count terms interpreted by continuity. The checker calls this deviance chi-square. The first two fitted tail exponents are very close to the allowed lower bound 1.01. The quantitative finding depends on this line-shape convention.

![Measured test spectra by category and signed bin differences](peaks.svg)

The main table retains 286,534 pairs in the open 75–105 GeV interval versus 286,308 with Rochester, a gain of 226. Its 99th percentile relative curvature change is 0.03927 (limit 0.124). The 90th and 99th percentiles in quoted-error units are 0.78055 and 1.88938 (limits 1.4 and 8.4). All stages preserve the sign on test. All three category peaks are within 0.028 GeV of 91.08 (limit 0.08), with deviance per degree of freedom below 1.14 (limit 3).

The prompt sets require both $`|d_{xy}^{BS}|<0.01`$ cm. The Rochester intervals (2.8,3.4) and (8.7,10.3) GeV select 13,644 and 6,844 pairs. Gaussian plus linear fits in the checker's narrower (2.9,3.3) and (9.0,9.9) windows give **3.097309** and **9.459318** GeV. Relative to 3.096900 and 9.46040 GeV these are $+1.32$ and $-1.14$ in units of $10^{-4}$, within limits of 8 and 11 in those units.

| Muon eta interval | −2.4 to −1.6 | −1.6 to −0.8 | −0.8 to 0 | 0 to 0.8 | 0.8 to 1.6 | 1.6 to 2.4 |
|---|---:|---:|---:|---:|---:|---:|
| $\mu^+$ shift, GeV | −0.07886 | −0.03016 | +0.03308 | +0.03511 | −0.03241 | −0.08787 |
| $\mu^-$ shift, GeV | −0.05976 | −0.02210 | +0.00421 | +0.02031 | −0.00701 | −0.05725 |

These are the 12 separate gain-3 Z shifts from 91.08 GeV. The maximum absolute shift is 0.08788 GeV against a limit of 0.17. Both controls also pass all guards.

## Comparison and uncertainty

| Correction | Validation S | Test S | Paired improvement over pilot, 100 draws |
|---|---:|---:|---:|
| Raw, diagnostic, fails scale | 1.277183 | 1.280840 | — |
| Rochester only | 1.284751 | 1.288222 | — |
| Rochester plus published-coefficient beam-spot table | 1.199951 | 1.213656 | — |
| Proposal pilot | 1.201344 | 1.211516 | reference |
| Joint geometry and constant scale, gain 0 | 1.199110 | 1.203693 | 0.007822 ± 0.002345 |
| Joint geometry and spectrum, gain 1 | 1.186089 | 1.192471 | 0.019045 ± 0.002454 |
| Joint geometry and spectrum, gain 3 | 1.175591 | 1.181736 | 0.029779 ± 0.003130 |

These are v1.1 fits in GeV, including the proposal's baseline tables rerun here. The proposal separately reports 1.2130 GeV for an exact off-checker implementation of the published functional form. I did not re-evaluate that variant. The illustrative 1.15 GeV target remains unmet.

For each draw the checker uses a single vector of independent Poisson(1) weights over the 2,369 test luminosity sections, sorted by run and section, with NumPy seed 20261218. The same weights apply to each table and category. Refit each weighted histogram, retaining the original category fractions. Take the sample standard deviation of paired score differences. The baseline comparison requires both $`\Delta=S_{\rm pilot}-S\ge S_{\rm pilot}/200=0.00605758`$ GeV and $`\Delta>3s_\Delta`$. For gain 3 the latter cutoff is 0.00939131 GeV. For gain 0 it is 0.00703586 GeV. Both inequalities hold in both comparisons. The 100-draw standard error of $S$ itself is 0.009754 GeV for gain 3. The gain-3 improvement over gain 0 is $0.021957\pm0.002424$ GeV paired.

Extending the same sequence through draw 500 gives $s_\Delta=0.00303457$ GeV for gain 3 and $0.00217078$ GeV for gain 0 (ratios 9.81 and 3.60). No bootstrap fit was flagged invalid. This extension measures sensitivity to bootstrap Monte Carlo noise. It uses the same test data. The quoted ratios are comparisons to the stated bootstrap threshold, without a multiple-testing correction. None of these uncertainties accounts for model misspecification, training variation or drift to later detector conditions.
## Verification and reproducibility

The [submission archive](submission.zip) contains the main correction and manifest at root, both alternative submissions, the deterministic trainer, a serial skim adapter, dependency versions, the attempt log, the figure, local checker stdout and the code and aggregates for both statistical checks. Its README gives full replay commands against the [pinned source](https://github.com/yuema137/physics-commons-tasks/tree/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution). No data upload, repository commit or evaluator action was performed. A content-addressed source archive is supplied in place of a new Git commit.

| Identifier | SHA-256 |
|---|---|
| Submission zip | `4463fbccb80c7c917836ae7549a0759394bd5a922169f49f42165c32e3661bd8` |
| Training source | `ea7dedf6f7f36e2da16cbee9d49cf9ed84f01c22192c39251d71020b854d13e3` |
| Main correction | `1f46ca8b2edfa2a666e7f71af840c6cc37bc2f53b70e63d005667552f239a25b` |

A fresh local training run reproduced the main correction and manifest byte for byte. Training has no random seed. The local run used one computational thread, CPython 3.14.7, NumPy 2.5.5, SciPy 1.18.1 and iminuit 2.33.0. The main training run took 3.57 s and peaked at 1.62 GB RSS. The local checker with 100 resamples took 31.94 s and peaked at 0.57 GB. Training and checking require no network with the pinned data and dependencies in place. The uncompressed skim is 202,929,978 bytes. The extracted submission occupies about 1.04 MB beyond the inputs and environment.

Run the [standalone verifier](verify_all.py) with Python 3. It embeds the full archive so the proof package can be recovered even if only the three requested text files travel together.

```sh
python3 verify_all.py
python3 verify_all.py --export recovered.zip
```

The [captured stdout](verification_output.txt) is from the first command. The verifier checks manifest disjointness, table bounds, exact rational response bounds, histogram partitions, fitted masses and guards. It independently calculates all 126 reported validation and test fit deviances from integer bin counts and fitted parameters. It integrates the discretized Breit–Wigner by prefix differences for each shifted kernel sample, avoiding the checker's FFT. It checks the scores and the strict and non-strict thresholds with rational arithmetic on serialized decimal widths, comparing squared differences to nine times the paired sample variance. It rejects optimization mode and exercises four failing controls.

The offline certificate is conditional on the saved empirical aggregates. It cannot authenticate individual detector events or certify that Minuit found a global optimum. Reconstructing those aggregates requires the pinned skim and the scientific dependencies. The unmodified checker, separate audit and repeat training are local checks. Under the [proposal's verification rules](https://github.com/yuema137/physics-commons-tasks/blob/ae94c10dc7fb00dfa3ee96d81c198573688e2740/tasks/cms-dimuon-resolution/task.md#12-verification), only an independent level-2 evaluation may award a milestone or record.

