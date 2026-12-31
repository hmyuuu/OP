# PC-3055 (PC-003055) — Partial Result

**Problem.** Persistence of the low-temperature super-Arrhenius-to-Arrhenius crossover under isobaric cooling and in fragile liquids.
Live page: https://openrsi.foundation/openrsi-physics/commons/p/PC-003055/
Field: condensed matter / glasses and disorder.

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Classification:** **Partial Result.** This is not a full solution.

---

## 1. The question

Ciamarra (arXiv:2610.36071; Appl. Phys. Lett. 129, 160502 (2026)) writes the apparent activation energy as $E_{\rm app} = d\ln\tau/d(1/T)$. The parabolic law of hierarchical facilitation predicts $E_{\rm app} = 2J^2(1/T - 1/T_o)$, which grows without bound. Isochoric simulations show something else. For Kob–Andersen (data of Das & Sastry, arXiv:2204.04411) and for a swap-equilibrated polydisperse soft-sphere liquid (Guiselin, Scalliet & Berthier, arXiv:2103.01569), $E_{\rm app}$ reaches a plateau. The plateau lasts about two decades of $\tau$ for Kob–Andersen and about four decades for the polydisperse liquid. The paper asks "whether the approach to Arrhenius behavior persists along isobaric paths and in more fragile liquids". If it does not, the observations "would instead reveal a dependence on thermodynamic path or on the class of glass former".

## 2. Main results

All results assume **density scaling (DS)**: $\ln\tau = L(\Gamma) - p_\rho\ln\rho - p_T\ln T + \text{const}$ with $\Gamma = h(\rho)/T$. Newtonian reduced units give $p = (1/3, 1/2)$. Raw-time power-law scaling gives $p = (0,0)$. The log-expansivity of a path is $a = -d\ln\rho/d\ln T$; on an isobar $a = \alpha_P T$. Write $\gamma = d\ln h/d\ln\rho$.

| # | Statement | Status |
|---|---|---|
| Lemma 0 | Pure inverse-power-law mixtures $\epsilon_{ij}(\sigma_{ij}/r)^n$ obey DS **exactly**, with $h = \rho^{n/3}$. This includes any polydisperse or non-additive set of $\sigma_{ij}$, with Newtonian dynamics. | Proved. Exact rational Verlet check. |
| Thm 1 | **Exact path identity.** $E_{\rm path} = (E_V - p_T T)(1+\gamma a) + p_T T - p_\rho T a$. For $p = 0$ this is Casalini–Roland Eq. (3), $E_V/E_P = (1+\gamma\alpha_P T)^{-1}$, which is known. The new part is the exact reduced-unit terms. | Proved. 165 exact equalities checked. |
| Thm 2 | **Path invariance of the asymptotic class.** As $T\to0$, $E_P$ is bounded if and only if $E_V$ is bounded. If $E_V \to b\,h(\rho)$ (Arrhenius), then $E_P \to b\,h(\rho_0)$. If $E_V\to\infty$ (parabolic), then $E_P\to\infty$. | Proved. |
| Cor 2′ | A crossover that depends on the thermodynamic path is possible **only where DS fails**. | Proved. |
| Cor 3 | The plateau covers the **same window of reduced relaxation time $\tilde\tau$** on isochores and isobars. Raw times differ by an $O(1)$ factor, $(\rho_V/\rho_P)^{1/3+n/6}$ for IPL. The isobaric crossover is not harder to reach in simulated time. | Proved. |
| Prop 4 + Lemma 5 | On a finite window, $E_P = L'(\Gamma)\,c(T)$ plus $O(T)$ terms. Here $c = d\Gamma/d\beta = h(1+\gamma a)$ is purely thermodynamic. Bound: $\max c/\min c \le (T_{hi}/T_{lo})^{\Lambda}(1+\Lambda)$. With constant $\gamma$ and $\alpha_P$: $d\ln c/d\ln T = -(\gamma\alpha_PT)^2/(1+\gamma\alpha_PT)$. The drift is **second order** and makes $E_P$ rise slowly on cooling. | Proved. Interval-arithmetic example. |
| Prop 5 | $m_P = (m_V - p_T/\ln10)(1+\gamma a_g) + (p_T - p_\rho a_g)/\ln 10$. Under DS, higher isobaric fragility is a bounded thermodynamic factor. It cannot change whether the crossover exists. | Proved. |
| Cor 6 | **Path-independent test.** $L'(\Gamma) = (E_P - p_T T + p_\rho T a)/[h(1+\gamma a)]$. Isobaric $\tau(T)$, the equation of state and $\gamma$ give the isochoric slope. The crossover exists if and only if $L'$ saturates. | Proved. |

**Answer to the card, as far as it goes:**
- **Isobaric cooling.** If DS holds at the plateau states, the crossover **does persist** under isobaric cooling. It persists exactly when it exists isochorically. It covers the same window of $\tilde\tau$. On the isobar it appears as a plateau with a slow, second-order thermodynamic drift. For pure IPL mixtures this follows without any further assumption.
- **Fragile liquids.** **Not decided.** Under DS the question reduces to whether $L'(\Gamma)$ saturates. That is an isochoric property. Higher isobaric fragility alone cannot remove the crossover.

## 3. Open gaps

1. DS at the deepest supercooled states is **not proved** for the two systems in the source paper. The Guiselin et al. model uses $(\sigma/r)^{12}$ plus a smoothing polynomial $c_0 + c_2(r/\sigma)^2 + c_4(r/\sigma)^4$ cut at $1.25\sigma_{ij}$ (their Methods, Eq. (2)). Lemma 0 does not apply to it exactly; check B2 shows this. Kob–Andersen follows DS only approximately: $\gamma = 5.0$ (Coslovich & Roland, arXiv:0709.1090), and the generalized $h(\rho)$ of Bøhling et al. (arXiv:1112.1602) improves on the power law. Note: the source paper also mentions an "$r^{-10}$" polydisperse model, in the context of its Refs. [13, 36]. Its Fig. 2 data come from Guiselin et al.
2. Highly fragile molecular liquids: whether $L'$ saturates is unknown. Corollary 6 gives the test, but we ran no data analysis.
3. No new isobaric simulation was run. Simon, Barrat & Berthier (arXiv:2506.21290, PRX 16, 011035 (2026), Sec. IV.2) say that for atomistic models along an isobaric path with an extended dynamic range, "No such data set is available".
4. The toy isobar in the verifier, $P = \rho T(1+n/2) + (n/3)\rho^{1+n/3}$, is illustrative only. Its numbers are not predictions for any material.

## 4. Files

- `proof.md` — full statements and proofs, source checks, gaps.
- `verify_all.py` — standalone verifier. Standard library only. No network. Single thread. It uses exact `Fraction` arithmetic, exact forward-mode autodiff and rigorous rational interval arithmetic. It has 17 checks and **15 negative-control mutations**. Each mutation must make at least one check fail.
- `verification_output.txt` — exact stdout of
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py`.
  It was run twice and the two outputs are byte-for-byte identical. The exit code is 0.

## 5. Sources (each checked online, in the arXiv abstract/metadata and in the HTML or PDF full text)

- M. Pica Ciamarra, "The Glass Transition: From Competing Theories to Discriminating Tests", arXiv:2610.36071; Appl. Phys. Lett. 129, 160502 (2026); DOI 10.1063/5.0358961. Uses Eqs. (7), (12), (13), Sec. III.2 and Sec. IV.
- B. Guiselin, C. Scalliet, L. Berthier, arXiv:2103.01569; Nat. Phys. 18, 468 (2022); DOI 10.1038/s41567-022-01508-z. Methods, Eq. (2): potential, $x_c = 1.25$, $\rho = 1$, NVE MD in 3d.
- P. Das, S. Sastry, "Crossover in dynamics in the Kob-Andersen binary mixture glass-forming liquid", arXiv:2204.04411. The paper states NVT and number density 1.2. The journal reference J. Non-Cryst. Solids: X 14, 100098 (2022) is taken from Ciamarra's reference list.
- R. Casalini, C. M. Roland, "Why liquids are fragile", arXiv:cond-mat/0503489; DOI 10.1103/PhysRevE.72.031503. Eqs. (2)–(4).
- D. Coslovich, C. M. Roland, arXiv:0709.1090; J. Phys. Chem. B 112, 1329 (2008); DOI 10.1021/jp710457e. Reports $\gamma = 5.0$ for $m = 12$, including Kob–Andersen.
- L. Bøhling, T. S. Ingebrigtsen, A. Grzybowski, M. Paluch, J. C. Dyre, T. B. Schrøder, arXiv:1112.1602; New J. Phys. 14, 113035 (2012). Eq. (9), $\tilde\tau = f(g(\tilde\rho)/T)$, and the reduced time definition.
- N. Gnan, T. B. Schrøder, U. R. Pedersen, N. P. Bailey, J. C. Dyre, arXiv:0905.3497; J. Chem. Phys. 131, 234504 (2009). Exact IPL isomorphs.
- R. Simon, J.-L. Barrat, L. Berthier, arXiv:2506.21290; Phys. Rev. X 16, 011035 (2026); DOI 10.1103/4twk-33j7. NPT at $P = 30$, Sec. IV.2. The APS page itself could not be fetched; bibliographic data come from arXiv metadata.

A GitHub search of OpenRSI-Foundation/physics-commons for `PC-3055`, `PC-03055` and `PC-003055` found no issue about this card.
