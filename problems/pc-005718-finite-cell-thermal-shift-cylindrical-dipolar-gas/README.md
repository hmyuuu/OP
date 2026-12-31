# PC-5718 — Partial Result (revision 1): exact sum-rule thresholds for the finite-cell contrast crossing; the conditional thermal-shift bracket is withdrawn

**Card:** PC-5718 (`PC-005718`), *Ab-initio low-temperature shift of the modulation boundary in a cylindrical dipolar gas*. Atomic & molecular / ultracold gases.
**Live card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-005718/
**Posing paper:** J. Sánchez-Baena, R. Bombín, J. Boronat, arXiv:2610.23687v1 (16 Oct 2026).
**Claim type:** **Partial Result** (not a Full Solution).

## Contributor

| Name | Affiliation | Link | Handle | Role |
|---|---|---|---|---|
| Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver |

## What changed in revision 1

1. **Hypothesis H1 examined; Theorem 4 withdrawn.** H1 put the contrast-0.4 crossing on the fluid side, where $\chi^{-1}=s(a_s-a_*)>0$. In mean field with a continuous transition the crossing lies below $a_*$ and does not move with $N$. The paper itself calls its transition continuous. A certified two-mode quasi-1D eGPE model of the card's tube confirms this: $a_*\in(24.90,24.92)\,a_0$, and the $\hat C_1=0.4$ point lies in $(23.8,24.0)\,a_0$, where $\chi^{-1}_{\rm RPA}<-8.0\times10^{-4}\,\varepsilon_0$. The same window holds for $N=300,600,1200$. Therefore the shift bracket, the $1/L_x$ law, the zero-bulk-shift conclusion and the intercept reading are **withdrawn**.
2. **No two-sided estimator relation.** The first-harmonic contrast $\hat C_1$ and the paper's max–min contrast $C_{\rm mm}$ satisfy only $\hat C_1\le4C_{\rm mm}/[\pi(1-C_{\rm mm})]$. Explicit profiles show that no other bound exists. The comparison with the paper's $7.00\,a_0$ shift is removed.
3. **Prior work credited.** Theorems 1 and 2 are known. With $A=\rho_{-k}/\sqrt N$ they follow from the Falk–Bruch inequality (Phys. Rev. **180**, 442 (1969)), as stated in Lemma 4.2, Corollary 4.3 and Eq. (4.10) of Björnberg–Ueltschi, arXiv:2204.12896, Sec. 4.1.

## What this work gives

1. **Known inequalities (Thms 1, 2; Falk–Bruch).** $k_BT\chi(k)\le S(k)\le\sqrt{E_k\chi/2}\,\coth(\beta\sqrt{E_k/2\chi})$. Weaker forms: $S\le k_BT\chi+E_k/(6k_BT)$, and $S^2\le E_k\chi/2$ at $T=0$. These are not new.
2. **Exact threshold theorem (Thm 3; new application).** $\hat C_1\ge0.4$ in the 300-atom cell needs $S(k^*)\ge12$, and at $T=0$ it needs $\chi(k^*)\ge5836.1\,\varepsilon_0^{-1}$. At $572$ nK a centroid crossing needs $\chi\ge149.38\,\varepsilon_0^{-1}$, and with kurtosis $\le2$ it has $\chi\le298.77\,\varepsilon_0^{-1}$.
3. **Exact pin of $\chi^{-1}$ (Cor. 3.1).** Where $\hat C_1\ge0.4$ at $T=0$, the exact $\chi^{-1}$ lies in $(0,1.714\times10^{-4}]\,\varepsilon_0$. That bound scales as $N^{-2}$, so H1 with fixed parameters would drive every crossing to $a_*$. Mean field does not.
4. **H1 examination (Sec. 6).** Exact positivity of $\chi$, the Landau location $a_{\rm MF}(c)=a_*-bc^2/2s$, and the certified model result above.
5. **Estimator relation (Sec. 7).** One-sided bound only. $C_{\rm mm}=0.4$ allows any $\hat C_1\in[0,0.8489]$.
6. **Parameter audit.** $n_{1D}=365.66\,\mu$m$^{-1}$, $\varepsilon_0/k_B=7.1208\,\mu$K, $T=572$ nK $=0.0803\,\varepsilon_0$. The paper's $C_6=0.02978$ is the 4-s.f. value of $2277$ a.u., the upper edge of the Li et al. range.

## Exact versus approximate

- **Known exact:** Lemmas 1–5, Theorems 1–2, the Falk–Bruch form (FB).
- **Exact (new, elementary):** Theorem 3, Corollaries 3.1–3.2, Propositions 5, 6, 9, 10. Theorem 3(d) assumes a kurtosis bound and monotone contrast.
- **Exact within mean field:** Proposition 7 (continuous transition ⇒ crossing below $a_*$, independent of $N$).
- **Rigorous within a model:** Theorem 8 (two-mode quasi-1D eGPE, fixed Gaussian width). The model's $a_*\approx24.9\,a_0$ is far from the 3D eGPE $42.37\,a_0$. It illustrates the structure only and gives no number for the card.
- **Non-rigorous cross-check:** `scratch/variational_tube.py` (10-harmonic ansatz: $\hat C_1=0.4$ at $24.48\,a_0$, $0.43\,a_0$ below $a_*$).
- **Withdrawn:** old Theorem 4 and everything derived from it.

## Open gaps

The main task of the card is still open: a converged $T=0$ ab-initio crossing in the $40r_0$ cell, plus the finite-size series. This work produces no QMC data. After the withdrawal there is no valid estimate of the finite-size part of the published shift. See proof.md Sec. 10 (G1–G6).

## Files

- `proof.md`: statements, proofs, numbers, sources with quotes, withdrawals, open gaps.
- `verify_all.py`: standalone verifier. Python stdlib only, no network, single thread, exact `Fraction` plus outward-rounded rational interval arithmetic, no floats. It runs 30 positive checks and 25 negative-control mutations; every mutation must fail. Mutations N14–N25 target the three reviewer points.
- `verification_output.txt`: byte-for-byte stdout of the command below (identical across two runs).
- `scratch/variational_tube.py`: non-rigorous floating-point cross-check of proof.md Sec. 6.4 (stdlib only, about 10 s).

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
python3 -I -B scratch/variational_tube.py
```

Expected: exit status 0 and last line `RESULT: ALL VERIFIED` for the verifier (about 11 s).

## Sources (all checked online on 2026-12-31)

- arXiv:2610.23687v1, full HTML text: https://arxiv.org/html/2610.23687v1
- H. Falk and L. W. Bruch, *Susceptibility and Fluctuation*, Phys. Rev. **180**, 442–444 (1969), DOI 10.1103/PhysRev.180.442 (APS abstract page and Crossref record).
- J. E. Björnberg and D. Ueltschi, *Reflection positivity and infrared bounds for quantum spin systems*, arXiv:2204.12896v2, Sec. 4.1.
- R. N. Bisset, R. M. Wilson, D. Baillie, P. B. Blakie, Phys. Rev. A **94**, 033619 (2016), arXiv:1605.04964, Eqs. (5), (8) (LHY term).
- P. B. Blakie, D. Baillie, L. Chomaz, F. Ferlaino, Phys. Rev. Research **2**, 043318 (2020), arXiv:2004.12577, Eq. (2) (quasi-1D interaction).
- H. Li et al., J. Phys. B **50**, 014005 (2017), arXiv:1607.05628v1 (Dy $C_6$).
- NIST CODATA 2022 and NIST Atomic Weights and Isotopic Compositions ($^{162}$Dy).
