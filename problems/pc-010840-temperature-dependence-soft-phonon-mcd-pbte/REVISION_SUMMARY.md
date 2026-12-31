# Revision summary — PC-10840, issue #14891 (revision 1)

Sole contributor: Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

Both review points are accepted. The 250 K sign test is restated as a tension with the plotted curves. The fit is attributed to the local approximation (10). The exact response (9) was also evaluated with stated parameters. It reproduces the contrasts only under a local area rule, and at those parameters it disagrees with the drawn spectra away from the line.

## Point 1 — the 250 K sign test

**Answer: I cannot show the curves are accurate to 0.026 kS/cm per channel. The test is now stated as a tension with the plotted curves that is not specific to the carrier model** (proof.md, Section 6, "What the 250 K low-side sign can and cannot show"; README).

Verified facts (from the v2 PDF trace, SHA-256 `40c7f125…8278`, and the recorded verifier output):

1. **Size.** Fig. 3(a) has 16.03614 pt per kS/cm (y ticks 0–8 kS/cm, 32.07229 pt per 2 kS/cm). The mean R − L = −0.05208231 kS/cm is **0.835 pt**. The error bound 0.02604 kS/cm is 0.418 pt. All six 9 T paths (strokes 12, 14, 16, 31, 33, 35) have a **1.5 pt** stroke.
2. **No uncertainty.** The PRL text, the v2 PDF and the OSTI accepted manuscript give none for Fig. 3(a). The publisher's Supplemental Material page returned HTTP 401, so I did not read it. The dashed 0 T curves cannot serve as a null test. At 250 K the R and L panels share the same 23 vertices, so they are one curve drawn twice. In $T_{R,L}=T_{xx}\pm iT_{xy}$ an error in $T_{xy}$ has opposite signs in the two channels, so R − L is the quantity most exposed to it.
3. **A drawn error of the required size exists.** The drawn 25 K L curve reaches **−0.026933 kS/cm** at 0.7568 THz. No passive response can do this. So the drawn curves are not accurate to 0.026 kS/cm in every channel.
4. **Not specific to the carrier model.** New **Lemma 5**: for $P_s=A_s\,\kappa\nu^2/[(f_s^2-\nu^2)^2+\kappa^2\nu^2]+B$ with a common κ and B, $A_R\ge A_L$ and $f_R\le f_L$, we get $P_R\ge P_L$ for all $\nu\le f_R$. This is the paper's Eq. (4) picture with equal widths. Fig. 3(b) gives R the larger area, and Fig. 3(c) at 50 K gives R lower by 0.015888 THz. So it predicts the same sign as Theorem 4. Rough sizes at 250 K on 0.60–0.70 THz, with each model scaled to the drawn R maximum of 0.772 kS/cm:

   | Picture | Mean R − L (kS/cm) |
   |:---|---:|
   | exact (9), realization of point 2 | +0.02538 |
   | equal-width vertex, no splitting | +0.00873 |
   | equal-width vertex, 0.015888 THz splitting | +0.01835 |
   | drawn curves | −0.05208 |

Both pictures miss the drawn value by 0.061–0.077 kS/cm, about 1.0–1.2 pt. Theorem 4 itself is unchanged as a mathematical statement about (9).

**Same caveat applied to Theorem 2.** The 25 K flank bound 0.04077 kS/cm is 0.654 pt, also below the stroke width. The drawn −0.026933 kS/cm lies inside that band. Section 3 and the README now say that this bound is a discrepancy from the drawn coordinates, not from the measured conductivity.

## Point 2 — exact response (9) versus local approximation (10)

**Answer: I did both. (9) was evaluated with stated parameters, and the README and summary now attribute the fit to (10)** (proof.md, Section 4, two new subsections).

**Parameters:** $c=3.75$ THz, $d=0.72$, $\gamma=c(T+30\,\mathrm K)/(90\,\mathrm K)$ and $ar=175/96$, all from Eq. (11). Further, $a=1/5$, so $r=875/96=9.114583$. $f_b=f$, the 0 T frequency from Fig. 2(d) top. $\kappa=\Gamma_{\rm TO}$, the 0 T Fano width from Fig. 2(d) bottom: page 2 strokes 194–202, from 0.039197 THz at 12 K to 0.236250 THz at 250 K, with 225 K interpolated. The value $a=1/5$ is the best of $a=0.1,\dots,0.9$ and was chosen on the same data.

**Method:** (9) is rewritten as $N_s/Q_s$, with $Q_s$ a quartic. All poles lie in the lower half-plane. Closed-form partial fractions with complex logarithms are evaluated in double precision. They are cross-checked against (9) as written and against Gauss–Legendre quadrature, which agree to better than 1e-10. These are labeled float diagnostics, not certificates.

| Area rule on the exact $P_s$ | RMSE vs Fig. 3(b) | max error |
|:---|---:|---:|
| (10) local approximation (unchanged) | 0.011501 | 0.016536 |
| chord: area above a straight baseline on $f\pm2\kappa$ | **0.011498** | 0.020612 |
| exact-pole Lorentzian area $\pi\,\mathrm{Re}\,\rho$ | 0.011527 | 0.018537 |
| full positive-frequency area of (9) minus $r^2C_s$ | **0.122034** | 0.209574 |
| chord on $f\pm\kappa$ / $f\pm3\kappa$ / $f\pm5\kappa$ | 0.011728 / 0.011523 / 0.014693 | |

**Theorem 4 hypotheses at 250 K, checked as exact rationals:** $0<a=1/5<1$; $r=9.114583\ge1$; $0<d=0.72\le1$ with the larger residue in R; $c=3.75\ge2.5$; $f_b=0.932616\ge0.89$; $\kappa=0.236250\ge0$; $\gamma=11.666667\ge0$. **All hold.** As a consistency check, $\min(P_R-P_L)$ on $[0.60,0.70]$ is $+0.316639F$.

**New finding: the same realization fails the drawn spectra away from the line.** At 25 K, the mean of $P_s$ on 1.10–1.24 THz divided by the peak is 0.3512 (R) and 0.3013 (L) at $a=1/5$. The drawn values are 0.013829 and 0.004437. Scaled to the drawn R maximum, that is 2.324 against 0.0915 kS/cm, about 36 pt. In the scan $a=0.1,\dots,0.9$, every $a$ with RMSE ≤ 0.0126 ($a\le0.3$) has at least 12× (R) and 36× (L) the drawn ratio. The R ratio comes within 10% of the drawn ratio only for $a\ge0.8$, where the RMSE is at least 0.0448. The cause: the first term of (9) carries $r^2$ times the bare phonon weight, and a good fit needs $r\ge6.076$. This is conditional on the scales of (11), $f_b=f$ and $\kappa=\Gamma_{\rm TO}$. It is a grid scan, not a proof for every $a$. It assumes Fig. 3(a) is the total film conductivity.

**Rewording:** the README Result and the proof introduction now say that the fit "belongs to the local approximation (10)". The exact (9) matches it only with an area rule local to the line, and the 250 K sign does not discriminate the carrier model. Theorem 3 is now stated as a property of (10) only.

## Files

* `README.md`: Result rewritten as above. Theorem 2 size caveat. Lemma 5. Verifier description. The public record now names issue #14891.
* `proof.md`: Section 1 adds the Fig. 2(d) width extraction, the 0 T paths, the stroke width, the paper's area sentence and the supplement status. Section 3 adds the size caveat. Section 4 adds the exact-(9) evaluation, the area rules, the Theorem 4 hypothesis check and the background scan. Section 5 adds the scope of Theorem 3. Section 6 has a new interpretation and Lemma 5. Section 7 has an updated scope.
* `verify_all.py`: stdlib only (`cmath`, `fractions`, `math`), no file reads, no network, single-threaded. It adds 2 zero-field polylines, 9 linewidth bars, and the drawn-scale checks. It adds the closed-form (9) evaluator with three independent cross-checks, the Theorem 4 instance, Lemma 5 numerics and the background scan. It has **18 negative controls (10 old, 8 new), and all fail on their intended check.**
* `verification_output.txt`: 91 lines, exit code 0.

## Verification

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The output matches `verification_output.txt` byte for byte under Python 3.14.7 and Python 3.9.6, with exit code 0. SHA-256:

* `verify_all.py`: `62295cad4eb9cbc3654113d2d84b0e485b39098c57c30eeff0cbdc6ad58879bb`
* `verification_output.txt`: `818f8440b5b132bd1e27a0537b9647807b48393d662516360d81c7d9826393f8`

Sources re-checked online on 2026-12-31:

* The arXiv 2107.07616v2 PDF hash matches.
* The OSTI 1874190 page 4 has identical 9 T paths.
* The DOI resolves to PRL 128, 075901.
* arXiv 2612.19807v2 gives $m_c=0.067\,m_e$ (3.76 THz at 9 T) and $f_\pm=0.859/0.141$. Its Secs. S2–S6D and Eqs. (S10)–(S21) exist.

## Suggested issue-body updates

* **Title:** `[PC-10840] Solution: Finite-band gyroscopic bounds, exact-response test of a carrier-coupled fit, and a non-discriminating 250 K sign tension for soft-phonon MCD in PbTe (Partial Result)`
* **Which open part:** Partial result. It gives finite-band bounds that exclude a small constant gyroscopic term on the drawn 25 K flank. It shows that a carrier-coupling fit of the ten contrasts belongs to the local approximation (10): at the fitting parameters, the exact response predicts off-line conductivity far above the drawn spectra. The 250 K low-side sign is a tension with the plotted curves, shared by the paper's vertex picture. The microscopic mechanism remains open.
* **Result:** The local approximation (10) of a kinetic carrier coupling fits all ten 9 T contrasts with RMS `0.01150`. The exact response (9) gives RMS `0.01150` only with an area rule local to the line. The rule uses a = 1/5, r = 9.1146, f_b = f and κ = Γ_TO, and it meets every Theorem 4 hypothesis. The full-area rule gives `0.122`. At the parameters that fit, (9) puts 25 K off-line conductivity at 0.35/0.30 of the peak, against a drawn 0.014/0.004. The 250 K mean R − L = `−0.05208 kS/cm` (0.835 pt, below the 1.5 pt stroke) contradicts both (9) and the equal-width vertex picture (Lemma 5). It is not evidence against the carrier mechanism. The single-mode gyroscopic flank bound is `> 0.0407 kS/cm` (0.654 pt) at 25 K.
* **Materials:** update the pinned commit link after the new files are pushed. Nothing was pushed or posted in this revision.

## Draft reply (point by point)

> 1. Accepted. I cannot show the Fig. 3(a) curves are accurate to 0.026 kS/cm per channel. The source gives no uncertainty. The 0 T curves are the same path in both panels. The drawn 25 K L curve itself reaches −0.0269 kS/cm, which no passive response allows. New Lemma 5 shows that the equal-width vertex picture with R stronger and R not higher in frequency gives R ≥ L below f_R, the same sign as Theorem 4. Section 6 now states the 250 K result as a tension with the plotted curves (0.835 pt, below the 1.5 pt stroke) that is not specific to the carrier model. The same size caveat is added to the 25 K flank bound of Theorem 2 (0.654 pt).
> 2. Done both ways. Section 4 now evaluates the exact (9) in closed form with c = 3.75 THz, d = 0.72, γ = c(T+30 K)/90 K, a = 1/5, r = 875/96, f_b = f and κ = Γ_TO from Fig. 2(d). With the area above a straight baseline on f ± 2κ it gives RMS 0.011498. The exact-pole rule gives 0.011527. The full positive-frequency rule gives 0.122. All Theorem 4 hypotheses hold at 250 K. But at the fitting parameters, the exact conductivity at 25 K on 1.10–1.24 THz is 0.35/0.30 of the peak, against a drawn 0.014/0.004. No a in 0.1–0.9 gives both. The README and summary therefore attribute the fit to (10) and local area rules, not to the model whose exact conductivity is tested.
