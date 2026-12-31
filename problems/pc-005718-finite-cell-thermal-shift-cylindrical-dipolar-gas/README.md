# PC-5718 — Partial Result: the finite-cell contrast threshold has a built-in thermal shift

**Card:** PC-5718 (`PC-005718`), *Ab-initio low-temperature shift of the modulation boundary in a cylindrical dipolar gas*. Atomic & molecular / ultracold gases.
**Live card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-005718/
**Posing paper:** J. Sánchez-Baena, R. Bombín, J. Boronat, arXiv:2610.23687v1 (16 Oct 2026).
**Claim type:** **Partial Result** (not a Full Solution).

## Contributor

| Name | Affiliation | Link | Handle | Role |
|---|---|---|---|---|
| Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver |

## What is new

The paper sets a phase boundary where the PIMC density contrast falls through $C=0.4$, in a 300-atom periodic cell. It compares this at $T\simeq0.5T_c$ with an eGPE $C\to0$ point at $T=0$. This work shows, from exact sum rules, that such a finite-cell threshold moves to larger $a_s$ when the gas is heated, **even if the bulk boundary does not move**.

1. **Exact sandwich (Thm 1, 2).** For the full microscopic Hamiltonian in the cell: $k_BT\chi(k)\le S(k)\le k_BT\chi(k)+E_k/(6k_BT)$ at $T>0$, and $S(k)^2\le E_k\chi(k)/2$ at $T=0$.
2. **Exact estimator identities (Lemma 4).** The single-slice intrinsic first-harmonic estimator has $\mathbb E|X|^2=NS(k)$. The bead-averaged (centroid) estimator has $\mathbb E|X|^2=Nk_BT\chi(k)$.
3. **Threshold theorem (Thm 3).** A contrast of $0.4$ at $T=0$ needs $\chi(k^*)\ge N^2c^4/(8E_k)=5836\,\varepsilon_0^{-1}$. At $572$ nK, $\chi\ge298.8\,\varepsilon_0^{-1}$ is already enough ($\kappa=2$). The ratio is 0.0512. A crossing of a fixed contrast threshold in a fluid is always a finite-size crossover.
4. **Conditional shift bracket (Thm 4).** Assume the RPA/Bogoliubov form $\chi^{-1}=s(a_s-a_*)$. Then the estimator-induced shift at $572$ nK is $\Delta_{\rm fs}\in[2.41,5.08]\,u_{\rm eff}\,a_0$, and it scales exactly as $1/L_x$. With the mean-field tube width ($u_{\rm MF}=2.28$) this is $[5.5,11.6]\,a_0$. The paper's same-cell shift is $7.00\pm0.95\,a_0$. **A zero bulk shift is therefore not excluded** by the published numbers.
5. **Parameter audit.** The card is consistent: $n_{1D}=365.66\,\mu$m$^{-1}$, $\varepsilon_0/k_B=7.1208\,\mu$K, and $T=572$ nK $=0.0803\,\varepsilon_0$. The paper's $C_6=0.02978$ is the 4-s.f. value of $C_6=2277$ a.u. This is the upper edge of the Li et al. range $2271$–$2277$ a.u., and not the isotropic $2.27\times10^3$ a.u.
6. **Protocol.** proof.md Sec. 7 gives a concrete PIGS/PIMC finite-size protocol that would close the card. It fits $a_{\rm cell}(T,L)-a_{\rm cell}(0,L)=\Delta a_{\rm bulk}+B/L$.

## Exact versus approximate

- **Exact theorems:** Lemmas 1–6 and Theorems 1–3. They hold for the card's Hamiltonian (dipolar plus $r^{-12}$/$r^{-6}$ core plus transverse trap, periodic in $x$).
- **Exact conditional theorem:** Theorem 4, under H1 (linear $\chi^{-1}(a_s)$ with the same slope at both temperatures) and H2 (estimator kurtosis $\le\kappa$).
- **Model inputs (not theorems):** the slope $s=2n_{1D}\hbar^2(1+\lambda)/(m\sigma^2)$, and the Gaussian width $u_{\rm MF}$. The LHY correction $\lambda$ is not computed.
- **Heuristic only:** the remark that there is no crystalline long-range order in the infinite tube at $T>0$.

## Open gaps

The main task of the card is still open: a converged $T=0$ ab-initio crossing in the $40r_0$ cell, plus the finite-size series. This work does not produce new QMC data. Other open items: the true values of $u_{\rm eff}$, H1 and $\kappa$; the difference between eGPE and exact $T=0$ results; and the paper's own estimator, which is not $\hat C_1$. See proof.md Sec. 9 (G1–G6).

## Files

- `proof.md`: full statements, proofs, numbers, sources with exact quotes, open gaps.
- `verify_all.py`: standalone verifier. Python stdlib only, no network, single thread, exact `Fraction` plus outward-rounded rational interval arithmetic, no floats. It runs 22 positive checks and 14 negative-control mutations, and every mutation must fail.
- `verification_output.txt`: byte-for-byte stdout of the command below.

## Reproduce

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Expected result: exit status 0, and the last line is `RESULT: ALL VERIFIED`. Run time is about 1 s.

## Sources (all checked online on 2026-12-31)

- arXiv:2610.23687v1, full HTML text: https://arxiv.org/abs/2610.23687
- H. Li et al., J. Phys. B **50**, 014005 (2017), arXiv:1607.05628v1, Table 6 and Sec. 3.2 (Dy $C_6$).
- NIST CODATA 2022: $h$, $\hbar$, $k_B$, $m_u$, $a_0$, $E_h$ (physics.nist.gov/cuu).
- NIST Atomic Weights and Isotopic Compositions: $m(^{162}\mathrm{Dy})=161.9268056(20)$ u.
- GitHub `OpenRSI-Foundation/physics-commons`: no issue exists for PC-5718, PC-05718 or PC-005718 (searched 2026-12-31).
