# Review of Physics Commons #4493 • PC-15120

**Verdict — Minor issues only for the stated partial result.** The two LRG2 deletion effects, their model-dependent noise-free benchmarks, the dominance of the angle-averaged component and the stated inconclusive decision reproduce. Nothing in this review identifies the physical cause of the low distance. The submission should narrow the power claim, credit a close precursor, and correct several supporting numbers.

I reviewed [the issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/4493) as recorded in `TARGET.md` and [the materials at 3f34357e3cf2245cf54853e909d56a3500865cb6](https://github.com/chenyangsu/openrsi-pc-15120/tree/3f34357e3cf2245cf54853e909d56a3500865cb6) on 2026-12-21. The local target directory contained only `TARGET.md`. It names the repository without a revision. I chose the sole commit returned by GitHub, timestamped 09:21:10 UTC, 31 seconds before the issue. The archive's embedded commit matched. SHA-256 of the downloaded tarball was `0769cbc4b4f601b3437e82b4874f9884288cd1d0fcc988c23debaa01aaaf1a8f`. All runs and deliberately broken copies were disposable. No online changes were made.

There is no theorem or official checker here. The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15120) and the pinned `problem.json` ask about the origin and reproducibility of the leverage. The mathematical steps are likelihood, covariance and resampling arguments. The checks below distinguish numerical identities, empirical calibration and inference. C1 means DR2 BAO with the three-parameter CMB compression. C2 adds DESY5. HA denotes the full best-fit flat CPL model, H0 the full best-fit flat ΛCDM model, and HArest a CPL fit excluding LRG2.

## Issue and README, in order

| Target lines | Check and result |
|---|---|
| TARGET 1–10, 14–22 | Correct problem and partial scope. GitHub intake confirms review by reproduction. No earlier solution to the same Commons ID was found. Substantial prior work outside Commons is discussed below. |
| TARGET 12, README 3–18 | Both signed deletion contrasts reproduce. Geometry and precision here mean noiseless data generated at the *fitted CPL signal*, with the given likelihood, redshifts and error matrices. The baseline changes if one changes the generating parameters. |
| README 20–33, TARGET 42 | Recounted every draw and seven-bin maximum. No HA test rejects after the specified correction. The ordering of the noise-free effects fails the second branch of the rule. Both combinations give “inconclusive.” Prior timing is self-reported. |
| README 35–44 | Deletions in the rotated basis use their own full reference. Both the individual effects and an additional average over the two possible deletion orders support the distance attribution. |
| README 46–50, TARGET 44 | The inferred distance, pulls and replacements reproduce with the public covariance. The increment and eBOSS comparisons rely on explicit assumptions. Independent replication and the possibility of a systematic error remain open. |
| README 52–58 | The profile comparisons and empirical shift counts reproduce. The power run measures a different alternative from the ΛCDM-plus-offset explanation. The fixed-background exercise is a close numerical replication with a different parameter box. |
| README 60–93 | All 23 manifest entries verified. The default pipeline reuses six completed mock files. The public archive includes no raw survey inputs. Reproduction details below. |
| TARGET 24–33, README 95–114 | Primary sources and numerical comparisons audited below. |
| TARGET 35–40, 46–48 | Tool use, identity and consent are submitter declarations. The absent trajectory cannot establish analysis chronology. |

### Profile fits and noise-free reference

Write Δ = min χ²(ΛCDM) − min χ²(CPL), and S₁(k) = Δ(full) − Δ(without k). Both models are refitted in both terms. A negative S₁ is possible. Profile differences do not partition Δ among bins, and Δ is neither a Bayes factor nor a posterior model probability.

| Quantity | C1 | C2 |
|---|---:|---:|
| Full χ², ΛCDM | 15.162278 | 1664.666187 |
| Full χ², CPL | 7.135259 | 1646.679378 |
| Full Δ | 8.027020 | 17.986809 |
| Δ without LRG2 | 3.892647 | 14.193729 |
| S₁, LRG2 | 4.134373 | 3.793080 |
| Noise-free full Δ | 8.369721 | 17.601345 |
| Noise-free S₁, LRG1 | 1.735401 | 1.028588 |
| Noise-free S₁, LRG2 | 1.507184 | 0.834671 |
| Observed minus noise-free S₁, LRG2 | 2.627189 | 2.958408 |
| Independent refit, observed / noise-free LRG2 | 4.134912 / 1.507355 | 3.793460 / 0.834751 |
| HArest noise-free LRG1 / LRG2 | 0.8612 / 0.7171 | 0.8962 / 0.7118 |

The generating CPL vector is feasible for every noise-free deletion, so its noiseless minimum is zero. The remaining ΛCDM mismatch gives the benchmark. The benchmark amounts to 36.46% and 22.01% of observed S₁, respectively. These ratios are descriptive. Fitting the generating model on the same data absorbs some of the bin's fluctuation. Nonlinear fitting and boundaries can also separate a noise-free value from a sampling mean. The measured HA means are 1.53146 and 0.82595, with SDs 2.62947 and 1.82272.

### Simulation counts and decision

| Data and generator | LRG2 / N | Any bin / N | 95% exact interval, LRG2 | 95% exact interval, any | Holm, bin / any |
|---|---:|---:|---|---|---|
| C1 HA | 155/1000 | 410/1000 | .13311–.17894 | .37932–.44121 | .46753 / .46753 |
| C2 HA | 57/1000 | 218/1000 | .04345–.07322 | .19277–.24490 | .23177 / .46753 |
| C1 H0 | 2/1000 | 16/1000 | .00024–.00721 | .00917–.02585 | .01798 / .08492 |
| C2 H0 | 0/1000 | 1/1000 | 0–.00368 | .000025–.00556 | .00799 / .01399 |
| C1 HArest | 24/500 | 80/500 | .03099–.07058 | .12905–.19513 | secondary |
| C2 HArest | 20/500 | 83/500 | .02460–.06110 | .13444–.20157 | secondary |

Both tails use the observed LRG2 threshold and ≥, with a maximum over the *same* draw for the second. I inverted the binomial tails directly, including 1 − 0.025^(1/1000) for zero successes. The intervals quantify Monte Carlo uncertainty at a fixed generator. For the primary family, sort (k+1)/(N+1), multiply by 8 down to 1, take cumulative maxima and cap at 1. The ordered adjusted numerators over 1001 are 8, 14, 18, 85, 232, 468, 468, 468. Only the two H0 bin tests and C2 H0 maximum reject. The plus-one convention does not make a data-fitted parametric bootstrap an exact test of a composite null. Holm tolerates dependence among valid tests. Shared seeds make these comparisons correlated. The any-bin calculation covers the seven bins, with no adjustment for how the models, data combinations and statistics were selected historically.

All 5,000 archived records were present with distinct consecutive indices within each run and no recorded exception. The independent simulation used the same normal draws, a fresh cosmology calculation and fresh fits. It gave **154/1000** in C1 HA and the same counts as above in the other eleven cells. At zero-based index 924 the old and new margins relative to their own observed thresholds were +0.000318 and −0.000195. The maximum still exceeded threshold. The submitted routine reproduced the entire stored record for this and eight other targeted draws. This is a one-count numerical sensitivity, immaterial to the decision.

### Distance decomposition and replication

For m = D_M/r_d and h_D = D_H/r_d, V = (z m² h_D)^(1/3), F = m/h_D. The Jacobian rows are (2V/(3m), V/(3h_D)) and (1/h_D, −m/h_D²). First-order propagation gives J C Jᵀ. The code applies the nonlinear map to both central values and predictions, linearizing the covariance at each realization. Its full Δ changes by −0.24978 and −0.16213. Deleting a component takes a marginal covariance submatrix, with the full fit in the same coordinates.

| LRG2 channel | C1 observed / noise-free | C2 observed / noise-free |
|---|---:|---:|
| Delete V | 3.64319 / 1.26148 | 3.82793 / 0.83337 |
| Delete F | 0.61650 / 0.25909 | −0.05807 / 0.00002 |

The individual contrasts need not sum. As a separate check I deleted both in the rotated basis and averaged the marginal effect of V over its two possible orders, (S_pair + S_V − S_F)/2, assigning the remainder to F. Applying this to observed and noise-free fits and subtracting gives **2.297 and 0.272** in C1 and **3.002 and −0.051** in C2 for V and F, respectively. Thus V accounts for about 89% of the rotated excess in C1 and slightly more than the net excess in C2. This convention is a robustness check. LRG1 has opposing C1 single deletions of −1.99035 and +2.18387.

| Point used with the remaining DR2 bins | V ± propagated SD | C1 pull, ΛCDM / CPL | C1 S₁ / baseline | C2 S₁ / baseline |
|---|---:|---:|---:|---:|
| DR2 | 16.05064 ± .11265 | −2.31 / −1.39 | 4.1344 / 1.5072 | 3.7931 / .8347 |
| DR1 | 15.90447 ± .19631 | −2.12 / −1.59 | 1.5948 / .3343 | 2.1718 / .2965 |
| Inferred increment | 16.11725 ± .13770 | −1.48 / −.76 | 2.7352 / .9568 | 1.9252 / .5291 |
| eBOSS DR16 | 16.26384 ± .20532 | +.31 / +.75 | .3720 / .3308 | −.1961 / .2290 |

The held-out C1 predictions at z = .706 are 16.33342 ± .04787 and 16.23622 ± .07247. Add measurement and prediction variances for independent noise. The respective C2 pulls are −2.61 and −1.73. The eBOSS comparison uses its own z = .698, with ΛCDM prediction 16.19772. Only the direct difference uses the rescaling factors 1.0092814 and 0.9952202. A replacement leaves the same rest-of-data Δ, so 4.264598 − 3.892647 = 0.371952. Noise-free replacement benchmarks use separately refitted generators.

For independent Gaussian old and new estimates combined by inverse variance, P₂ = P₁ + P_N and P₂ x₂ = P₁ x₁ + P_N x_N. Hence C_N = (P₂ − P₁)⁻¹ and x_N = C_N(P₂ x₂ − P₁ x₁). Independently, W = C₂(C₁ − C₂)⁻¹ gives x_N = x₂ + W(x₂ − x₁) and C_N = C₂ + W C₂. The eigenvalues of C₁ − C₂ are .05298 and .25960. This is well defined. It gives (17.58262, 19.18232) and the DR1–increment rotated χ² of 3.95247 on two degrees of freedom, p = .13859. DR2 reprocessed DR1. The algebra cannot establish that the nesting assumption holds.

For a cross-covariance X, the difference covariance is C₁ + C₂ − X − Xᵀ. The prescription X = ρ√C₁√C₂ with symmetric roots is a valid joint construction for |ρ| ≤ 1, one of many possible cross-covariances. At ρ = 0 and .57 the DR2-minus-eBOSS V pulls are −1.484 and −2.054, and the joint rotated p-values are .1931 and .0434. The unrotated values are .1946 and .0446. The assumed overlap matters. Neither the increment nor the overlapping earlier surveys provide a clean independent replication.


## Implementation audit by line range

All paths below are relative to the pinned repository. The original scripts and saved tables were read separately from the review code.

| Code | Mathematical or numerical check |
|---|---|
| `code/data.py` 7–14, 17–108 | Correct compressed vector order (θ*, ω_b, ω_b+ω_c), units and 10⁻⁹ covariance scaling. All inter-bin entries are zero. DR2 has 13 measurements in 7 bins and DR1 has 12. Lyα is radial first in DR2. The reader uses labels. Row removal takes the marginal covariance. Swaps append an independent block. |
| `data.py` 112–170, `like.py` 137–169 | For C = LLᵀ use L⁻¹ residuals. For a supplied precision LLᵀ use Lᵀ. Projection away from the whitened all-ones vector solves the normal equation for the constant magnitude. The marginal likelihood differs by a parameter-independent factor at fixed covariance. D_L = (1+z_hel)D_M(z_HD). Correct columns, cuts and covariance handling in all four SN sets. |
| `cosmo.py` 14–67 | The massive species uses the Fermi–Dirac energy integral with its present density matched to CAMB. Flat closure subtracts radiation, cold matter, baryons and massive neutrinos once. Integrating d ln ρ_DE/d ln a = −3[1+w₀+w_a(1−a)] gives a^(−3(1+w₀+w_a)) exp[−3w_a(1−a)]. This fixes the sign used in H². |
| `cosmo.py` 70–156, `build_camb_tables.py` 12–67 | Correct c/H, c∫d ln a/(aH), sound speed and θ* = r_s(z*)/D_M(z*). The low grid covers the redshifts used. Rebuilt the 15×16 calibration and reproduced the 56 accepted validation points. Max relative errors in θ*, r_d, D_M and H were 1.26353×10⁻⁵, 1.06600×10⁻⁵, 1.99551×10⁻⁶ and 3.43958×10⁻⁷. The first is 0.0511 of the marginal θ* SD. These sample maxima do not bound the whole prior. Spline support and the validation region are narrower than the optimizer's box. |
| `like.py` 13–135, 146–229 | BAO alone uses h_ref = .68 with free Ω_m and h r_d. CMB fits vary physical densities and h. The nested point is (−1,0). Multiple starts include that solution. The 1000 max(0,w₀+w_a) residual is a soft constraint, while the posterior sampler imposes the strict prior. No saved primary full or whole-bin fit violates the sign constraint. 42 C1 HA full fits touch w_a = −3. Fit success flags are returned but not enforced or archived. Independent fits address this risk for S₁. |
| `influence.py` 13–106 | Full and deleted parameter sets are refitted. Taking the w block of (JᵀJ)⁻¹ profiles the nuisance directions in the linear approximation. S₂ is a **squared** Mahalanobis distance. For the prediction, linearize the excluded model at the retained fit. The independent residual covariance is C_kk + J_k (J_rᵀJ_r)⁻¹ J_kᵀ. It is approximate for nonlinear models, particularly near bounds. Component S₂ uses the native full-fit metric even though its displacement is in the transformed fit. |
| `influence.py` 109–138, `mocks.py` 21–89 | Gaussian draws use lower Cholesky factors for BAO, CMB and SN in that order. Seed pairs are (20261220, i). Setting the noise to zero yields the fiducial prediction. The same indices across model and data choices reuse random numbers. Matching n and seed or a lock file triggers a skip without validating the code revision or file contents. I checked the saved indices, fiducials, statistics and simulations separately. |
| `realdata.py` 20–55, 75–124 | Confirmed both releases and C0–C5, including ν in Ω_m. The quoted Gaussian equivalent uses the two-sided normal tail matched to χ²₂. It is a convention with boundary limitations. Holm is recomputed per seven-bin predictive family. LRG2 native LCDM predictive χ² values 6.26557 and 7.63706 give adjusted p = .30517 and .15372. They test a different question from S₁. DR1 QSO is isotropic. Its requested F deletion is a no-op and should be marked unavailable in secondary tables. |
| `realdata.py` 58–72, `make_results.py` 65–73 | The ±1 sweep is centered on the transformed fit. The summary computes [Δ(+1)−Δ(−1)]/2. The sign and magnitude of a literal +1 change are given below. |
| `repro.py` 22–149, `controls.py` 18–93 | Verified the two covariance bases, all three DR1–DR2 correlation choices, increment, held-out errors, direct rescaling and swap identities. Scaling both distances by the same positive factor changes V proportionally and leaves F fixed. The injection test has a directional limitation. |
| `summarize.py` 14–89 | Counts, quantiles, exact intervals, secondary tests, mock predictive tails, dominance, KS statistics, plus-one values and the complete eight-test correction recompute. The share statistic has an extra selection cut. |
| `power.py` 19–67 | Cutoff 6.19292076 is the empirical 95th percentile. Counts for shifts 0, −1, −2, −3, +2 are 12, 53, 134, 215, 0 of 300. All agree in the independent refit. These are unadjusted, one-sided operating characteristics with shared draws. |
| `fixedbg.py` 15–99 | E_k = exp[(χ²_null,k − χ²_CPL,k(θ̂_−k))/2]. This scores the held-out pair without refitting it. E_LRG2/ΣE = .786909, distinct from S₁/Δ = .522366. Independent fit gives Δ = 16.89426 and share .786927. The archived HA exceedances are 41 and 194 of 1000. |
| `mcmc.py` 15–91 | 32 walkers × 8000 steps, discard 2000. Saved arrays contain every fifth flattened sample, 38,400 vectors each. Recomputed thinned means and SDs and the three shifts from the unthinned summaries. The stored arrays alone cannot reproduce the original autocorrelation estimates. The seed sets initial positions only. Splitting interacting walkers into groups is an informal diagnostic. |
| `make_results.py` 18–88, `figures.py` 36–235 | The original summary rebuild matches both JSON reports byte-for-byte. Figures 1–7 use the stated bin order, common LRG2 cutoff, rotated contrasts, pulls, replacement benchmarks, Fisher ellipses and paired power. In figure 6, 6.18 corresponds to 95.45% for two degrees of freedom. Use 5.99 for exactly 95%. Figure 7's strict > label should agree with ≥ in code. |
| `download_data.sh`, `run_all.sh` 5–21, `run_mocks.sh` 6–13 | Paths, input hashes, seed reuse and six requested sample sizes checked. The power command fixes three workers even if NPROC is reduced, contrary to the general worker-limit comment. |

## Corrections and scope by claim

1. **`notes/claims.json` 3–6, `log.md` 24.** The C1 archived posterior means and SDs are −.44359 ± .21736 and −1.67129 ± .63140. C2 w₀ is −.76148 ± .05753. Minimum n/τ is **61.69579**, so write “about 62” in place of ≥62. The reported upper bound on the grouped R̂ holds for the archived summaries. A new ensemble need not match it. The full-CMB comparisons in C2–C4 are useful benchmarks with different likelihoods.
2. **Lines 9–12, README 58.** Say “close reproduction.” The Kim comparator and differences are detailed below. The fixed-background bootstrap tails are compatible with their smaller experiment and measure a separate statistic from the primary free-background S₁ tails.
3. **Lines 15–18.** LRG1 is highest noiselessly in both primary fits. In HA draws LRG1 and LRG2 lead 32.7% and 26.4% in C1, 31.1% and 25.7% in C2. The HArest values .86/.72 are for C1. The C2 values are .90/.71.
4. **Lines 21–24.** DR2 S₁/noiseless S₁ ranges from 2.74311 to **6.58876**, i.e. 2.7–6.6 at one decimal. This is a ratio of statistics, with no causal fraction identified. DR2 C0 through C5 have full Δ of 4.66368, 8.02702, 17.98681, 7.57628, 13.79623 and 10.79222. The independent sensitivity runs are in the transcript.
5. **Lines 27–42, README 26–33.** The decisions hold. “No rejection” is more precise than calling a .057 upper tail typical. The lower Clopper–Pearson endpoint is .043454, which rounds directly to .043 at three decimals. For 1/1000 the lower endpoint is positive. Preserve extra digits for rare tails. A zero observed count gives an upper confidence limit, never a deterministic probability bound.
6. **Lines 45–48.** The HA V tails are .147 and .045 before multiplicity correction. The F tails are .279 and .621. “No statistically compelling F excess” fits both. The literal C1 F excess is positive (.35741).
7. **Lines 51–54.** The reported −2.06 and −1.69 are centered slopes. Actual Δ(+1)−Δ(0) equals **−1.90532 and −1.65198**. The distance pulls and F range .551–.962 check.
8. **Lines 57–66.** The survey comparison is suggestive, as the issue states. In `notes/novelty.json` 36, replace “replication” by “comparison.” The DR1 and inferred increment estimates share the negative DR2 sign. The eBOSS estimate is slightly above prediction.
9. **Lines 69–72.** The script reports full minus deleted. For the movement *on deletion*, use (−.1420,+.3801), (−.1637,+.4506) and (−.0177,+.0500) for C0, C1 and C2. The squared distances .4710, .5783 and .1160 are invariant to this reversal.
10. **Lines 75–78, README 57, TARGET 44.** The simulation adds the offset to **HA**. It does not measure power for separating an HA fluctuation from an offset around ΛCDM. A −2σ shift has 134/300 detections, .4467 with nominal interval [.38952,.50488]. “Less than half” describes the point estimate. The interval reaches above .5. Because the cutoff was estimated using the same first 300 null seeds plus 700 others, an ordinary fixed-threshold binomial interval omits threshold uncertainty and dependence. A supplemental review check applied the same −2σ shift around H0 and the same HA cutoff. It produced **1/300**, illustrating why the generating model matters. This comparison alone is no calibrated classifier of the two explanations.
11. **Lines 81–84, `notes/prespec.json` 2, 28–45.** The specified branch is indeed inconclusive. The file dates its writing around 22:04. `log.md` 17–19 says 22:07 and lists the first deletion around 22:05 and noise-free results around 22:06. The log says approximate times were reconstructed. One retrospective commit cannot certify the ordering. Describe this as the author's stated plan and reconcile the timestamps.
12. **Controls and deviations.** The planned +2σ control does **not** trigger the upper-tail S₁ test. It gives −2.085 and −2.385. The corresponding CPL predictive χ² values 2.827 and 3.264 have p = .243 and .196. The negative shift is the relevant direction. The H0 QSO uniformity KS p-values are .0110 and .0146, with common seeds. The C2 H0 LRG3+ELG1 placebo fraction is .024. These deserve disclosure, without treating several unadjusted checks as independent failures. `summarize.py` 41 conditions secondary shares on Δ > 1 (612 and 602 H0 draws retained), absent from the plan. Placebo point estimates lack the promised intervals. None of these cuts enters the eight primary counts.


## Primary sources opened and prior art

Line numbers in this table identify the reference fields in `notes/sources.json`. I opened the papers themselves and the data and likelihood sources. For Wang I used the original arXiv paper because the alternate mirror in `problem.json` was unavailable.

| Line and primary source | What the source supports |
|---|---|
| 7 · [DESI DR2 II](https://arxiv.org/html/2503.14738v3) | Tables 3–6, §III.3 and Appendix A. LRG2 has 1,613,562 tracers. Table 4 reports **16.050 ± .110** for the marginalized V distance. README 48's **16.051 ± .113** is derived from the pinned Gaussian m,h_D pair and first-order covariance. Label it accordingly. Footnote 12 supports the √(N₁/N₂) approximation and §III.3.2 gives a .57 overlap estimate, without determining a unique matrix X. The reported LRG2 α_AP discrepancy is 1.93σ, distinct from the review's propagated F calculation. The CMB vector and all nine scaled covariance entries check, with the θ* refinement below. DESI reports Δχ²_MAP with the opposite sign. The corresponding positive magnitudes are 4.7, 8.0, 21.0, 10.7 and 17.4. Only the 8.0 comparison uses this CMB compression. |
| 16 · [DESI DR1 VI](https://arxiv.org/pdf/2404.03002) | Tables 1 and 3 and the CPL discussion. LRG2 at .706 has 771,875 tracers, m = 16.85 ± .32 and h_D = 20.08 ± .60. The published BAO and external-data MAP comparison magnitudes 3.7, 9.5, 18.1, 8.7 and 15.2 have the stated dataset ordering. The compressed fits need not equal the full CMB results. |
| 25 · [Wang et al.](https://arxiv.org/pdf/2405.02168) | The table on PDF p. 5 shows the DR1 component ablation with Pantheon+, (−.834,−.73) to (−.857,−.61) when LRG2 V is dropped. The distance interpretation predates this submission. |
| 34 · [Kim, Mota and Tamosiunas v3](https://arxiv.org/pdf/2607.28918) | §§3, 4.2, Table 5 and Appendix B.4. Fixed h=.6766, Ω_m=.3111 and r_d=147.05 Mpc. The 16.86 improvement, 78.6% LRG2 share and 3.2%/18% tails in 500 CPL simulations check. The ΛCDM comparator uses 200 draws. Their [LOO solver](https://github.com/jinyoungkim927/desi-evalue-paper/blob/71e9ebbb18a658130b34568b41972559e391bd2c/code/evalue_analysis.py#L406-L429) uses five starts and [−2,0] × [−4,3]. Their [bootstrap](https://github.com/jinyoungkim927/desi-evalue-paper/blob/71e9ebbb18a658130b34568b41972559e391bd2c/code/loo_benchmark.py#L46-L92) uses (−.856,−.430) and different seeds. The submitted solver uses three starts, [−3,1] × [−3,2] and a sign penalty. |
| 43 · [Li et al.](https://arxiv.org/pdf/2606.21826) | §II.3, especially PDF p. 6, reviews the dependence on bin and compression and cautions about interpretation. It is secondary evidence for the open motivation. The precise geometry-versus-fluctuation test comes from the problem formulation. |
| 52 · [Lemos and Lewis](https://arxiv.org/pdf/2302.12911) | Table 1, early ΛCDM column, gives 100θ* = 1.04103 ± .00026. This supports .0104103 in place of the rounded DESI .01041. Use DESI's definition of ω_bc = ω_b+ω_c and its .14208 mean. The exploratory neutrino addition in log line 7 was superseded in line 13. |
| 61 · [Ó Colgáin et al.](https://arxiv.org/pdf/2504.04417) | Single DR2 bin removals already identify the importance of LRG2 for w₀ > −1. |
| 70 · [Chaudhary et al.](https://arxiv.org/pdf/2508.10514) | The DR2 tracer study attributes much of the BAO preference to LRG1–2 and discusses SN combinations. |
| 79 · [Karim, Speagle and Hložek](https://arxiv.org/pdf/2609.04334) | Figure 1 and PDF pp. 6–7. LRG2 log predictive score differences range from −1.21 to −1.99. The paper distinguishes relative predictive performance from absolute fit and defers the V/F analysis. This differs from a refitted profile Δ. |
| 88 · [Qin and Lin](https://arxiv.org/pdf/2612.28183) | Tracer subsets with θ and BBN priors and DESY5 or Union3 show model-dependent drivers. This includes a different CPL emphasis, which limits generalization of the LRG2 ranking. |
| 97 · [Liu, Wang and Zhao](https://arxiv.org/pdf/2407.04385) | Joint DR1 LRG exclusions reduce their density-ratio discrepancy from 2.6σ to 1.2σ. |
| 106 · [Gupta Choudhury et al.](https://arxiv.org/pdf/2607.13009) | Figure 3b addresses a localized feature near z=.47. It targets a different redshift and statistic. |
| 115 · [DES five-year SN paper](https://arxiv.org/html/2401.02929v3) | Sample selection gives 1,635 DES plus 194 external objects. Input length is 1,829. The covariance and simulations use the Gaussian Hubble-diagram approximation. |
| 124 · [Brout et al.](https://arxiv.org/html/2202.04077v2) | Pantheon+ has 1,701 light curves. The Cobaya z_HD > .01 cut retains 1,590 rows here. |
| 133 · [Rubin et al.](https://arxiv.org/pdf/2311.12098) | Union3 and UNITY1.5 provenance. The sensitivity run uses the released 22-bin compression. |
| 142 · [Popovic et al.](https://arxiv.org/pdf/2511.07517) | Recalibrated DES-Dovekie sample. The pinned table has 1,820 objects. It is a sensitivity check on correlated data. |
| 151 · [Alam et al., SDSS-IV eBOSS](https://arxiv.org/pdf/2007.08991) | PDF p. 13, BAO-only rows, z rounded to .70, m = 17.86 ± .33 and h_D = 19.33 ± .53. The release file gives .698. |
| 160 · [Alam et al., BOSS DR12](https://arxiv.org/pdf/1607.03155) | DR12 distance provenance at .51. For the actual BAO-only m,h_D pair use the DR12 LRG file and the SDSS-IV summary on p. 13 above. DR12 consensus measurements include other information. |
| 169, 178 · [Cobaya BAO pin](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db), [SN pin](https://github.com/CobayaSampler/sn_data/tree/61d96434cafc2770928322c38e5a750e686368ae) | Verified both commit URLs and downloaded all 23 files through the manifest script. Seven manifest files are also bound by a combined digest in the independent verifier. |
| 187 · [Cobaya SN readers](https://github.com/CobayaSampler/cobaya/tree/b76b6fed2a6c8c5594c6f92d5058bef10079746a/cobaya/likelihoods/sn), [base class](https://github.com/CobayaSampler/cobaya/blob/b76b6fed2a6c8c5594c6f92d5058bef10079746a/cobaya/likelihoods/base_classes/sn.py) | Opened the four readers and base class. Confirmed DESY5 MUERR_FINAL², the Pantheon+ cut, Union3 z convention, packed Dovekie precision, luminosity distance and constant-magnitude projection. The submission gives no likelihood-code revision. The linked revision pins the files used for this audit. |

### Closest earlier work and duplicate search

**Add Robert Morong's July 2026 [Anatomy of a 2–3σ Hint, §§5–6](https://github.com/GrobeStreet/de-stress-lab/blob/7f0b317167fc5646739da664044313f2154c1484/whitepaper.md#L41-L51) to `notes/novelty.json` 36–38.** The GitHub revision predates this submission. With the sign convention translated, Morong already reports the same free-background BAO plus compressed CMB deletion statistic, maximum influence 4.125 for LRG2, 78/5000 = .0156 selected ΛCDM tail, a low held-out isotropic distance with unremarkable anisotropy, and DR1 and eBOSS substitutions. His global-conditioned tail is 34/70. It asks a different question from the unconditional .016. His paper is prior public work, irrespective of publication status. Its argument and overlap matter even though the full fit and computational approximations differ.

I searched the Commons issue index for both spellings of the ID, LRG2, intermediate-redshift BAO and DESI DR2. Only #4493 matched the problem or LRG2. Related [#190](https://github.com/OpenRSI-Foundation/physics-commons/issues/190), [#633](https://github.com/OpenRSI-Foundation/physics-commons/issues/633) and [#3163](https://github.com/OpenRSI-Foundation/physics-commons/issues/3163) cover a density drawdown, a Hubble-loss bound and a cold-mass residual. Direct paper, code, web and arXiv searches for LRG2 influence, Asimov or noise-free geometry, bootstrap, distance components and swaps found substantial overlap but no exact duplicate of the combined analysis. The search cannot establish absolute priority. The clearest incremental work is the matched C1/C2 noise-free ranking, free-background HA and HArest calibration of S₁, component deletion against those baselines, and inferred increment under the nesting assumption.


## Replay and independent verification

**Submitted code.** I inspected the archive paths and file types before extraction. All external inputs and Python packages stayed in the disposable replay tree. Python 3.12.16 from the requirements comment was unavailable in the local uv catalog. I used managed CPython 3.12.14 with all 17 exact package versions, including CAMB 2.0.5, NumPy 2.5.5, SciPy 1.18.1 and emcee 3.1.6. The measurement of a single DESY5 mock process was about 260 MiB peak RSS. The three-worker run plus parent was comfortably below 4 GiB. BLAS and OpenMP used one thread per process.

I ran the submitted downloader, verified the populated inputs again, then ran `summarize.py` and `make_results.py` on the original archive. Both outputs matched byte for byte. I also ran the unmodified `NPROC=3 bash code/run_all.sh` through exit 0, including fresh calibration, profile fits, swaps, controls, the paired power run, six ensembles, 2,000 fixed-background simulations and seven figures in each format. Its standard cache path reused the 5,000 saved free-background mock records. I separately regenerated nine targeted records with the submitted simulator and all 5,000 with the independent method below.

CAMB tables matched numerically. The seven JSON files for CAMB validation, real-data fits, controls, survey comparisons, power, fixed-background runs and mock tests were byte-identical. The combined report changed only in MCMC fields. All rerun w₀ and w_a means differed from their archived counterparts by less than .060 of the relevant archived SD. The fresh C0 full chain gave n/τ = 45.84 and maximum grouped R̂ = 1.01182, with an emcee autocorrelation warning. There was also a sampler warning about an invalid subtraction. This weakens precise convergence claims. The primary effect estimates and their simulated thresholds use the profile solver.

**Independent implementation.** `verify_review.py` imports no submission code, reads no survey inputs unless a populated materials root is supplied, and makes no network requests. It constructs a new 7×9 early-physics grid in (ω_b,ω_bc), obtains radiation densities from CAMB, integrates in log(1+z) by Legendre quadrature, and checks both model optima directly against CAMB. The four comparisons gave relative discrepancies below 1.2×10⁻⁶ for the BAO vector and 4.0×10⁻⁷ for θ*. It represents the smooth SN relation with 16 Chebyshev nodes, eliminates the magnitude by QR, and retains the parameter-independent residual when comparing absolute χ². Individual reference fits use a dogleg method. Batched simulations use a separate Gauss–Newton solver with step reduction and a constrained w_a face.

The independent cosmology uses an approximate high-redshift endpoint correction and ΛCDM early grid, so the separate calculation is a numerical robustness test. In each run the 99th percentile absolute S₁ difference was below .00077. The largest individual difference was .0114438 in C1 H0. The verifier uses explicit acceptance tolerances for independent refits and requires exact archived counts. It also checks the reported aggregate files, all 35,000 whole-bin deletions, component identities, intervals and multiplicity. It does not certify global optimality, independently regenerate the full unthinned posterior, or model unknown survey cross-covariances.

**How to run.** From the directory with the verifier, the first command needs only the standard library. The second expects the extracted pinned materials root with its original results, NumPy and SciPy. If all 23 manifest inputs are present it also uses CAMB for the independent physics and simulation checks. A manifest-only checkout reports the skipped physics stage explicitly. The third command is an intentional failure.

```sh
python3 -B verify_review.py
python3 -B verify_review.py --pinned-dir "$MATERIALS_ROOT"
python3 -B verify_review.py --mutate reverse-deletion
```

`verification_output.txt` contains the replay streams with section headings, comparisons, independent results and negative controls. The five standalone mutations each returned exit 1. In-memory changes to a saved S₁ and a tail count were rejected. A separate on-disk sign flip in the combined DR2 C1 result also returned exit 1. The review files contain no survey files, mock collections, chains or submission source copies.

**Disposition.** Retain the partial result with its model and overlap qualifications. Revise the power interpretation, identify the earlier overlapping work, reconcile the plan chronology, and correct the secondary figures above. The primary numbers remain supported and the cause remains unresolved.

VERDICT: Minor issues only

