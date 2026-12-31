# PC-3355 — Partial Result: exact constraints on the excess momentum tails of spin impurities co-expanding with a ⁴He* BEC

- **Card:** Physics Commons PC-3355 (`PC-003355`), https://openrsi.foundation/openrsi-physics/commons/p/PC-003355/ (status "open", fetched 2026-12-31)
- **Field:** atomic_molecular / ultracold-gases
- **Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
- **Classification:** **Partial Result.** No mechanism is proven. This is not a full solution.

The bath is a **Bose–Einstein condensate** of metastable ⁴He (m_J=+1), as stated on the card. It is not a Fermi gas, which is how the task that reached me described it.

## Summary of results

| # | Result | Status |
|---|---|---|
| 1 | **Window sum rules.** The fitted "tail" on 2–6 µm⁻¹ holds 31–44 % of all impurities (Fig. 4) and 1.4–3.5 bath atoms per impurity (Fig. 5a), at energies of order μ. A strict k⁻⁴ law to k→∞ is forbidden by energy conservation. | Exact (Thm 1) + digitised data |
| 2 | The window is at kξ₀ ≈ 0.89–2.66, outside the Tan regime. Bogoliubov depletion at 2 µm⁻¹ is only 25.6 % of its C/k⁴ asymptote. | Interval arithmetic |
| 3 | The measured impurity amplitude exceeds the in-trap I–B contact by **173–380×** at all 7 Fig. 4 points. Released contact (adiabatic or sudden) is excluded. | Exact arithmetic on data |
| 4 | **Castin–Dum invariant:** Σ_i(λ̇_i(∞)/ω_i)² = 2, so Σ_i k_edge,i² = 4mμ/ħ² for any anisotropy. | Exact (Thm 2) |
| 5 | **Mean-field kick bound:** \|Δp_i\| ≤ ħk_edge,i for every impurity or bath atom in the TF mean field; \|Δk\| ≤ √2/ξ₀ (classical and operator-norm quantum). Mean field cannot make an algebraic tail from a thermal cloud. | Exact (Thm 3, Cor. 3a) |
| 6 | **Bath atoms beyond hydrodynamics:** the data have ≥ 1.22 bath atoms per impurity beyond the TF support \|k\| ≤ 2.17 µm⁻¹, carrying ≥ 3.3 μ per impurity. Each impurity must eject bath atoms through a process beyond TF hydrodynamics. | Exact (Cor. 3b) + data |
| 7 | **Amplification factor:** inside the cloud the map is k(∞)=k_edge·s+η·k(0) with η_d=(1/d)B(1/d,1/2): η₁=2, η₂=π/2, η₃=1.402182. For the 110/400/420 Hz trap, certified η = (1.1104, 1.5241, 1.5487). Thermal momenta are amplified, not damped. | Exact (Thm 4) + certified ODE enclosure |
| 8 | Classical mean-field + thermal-impurity Monte Carlo fails to reproduce both normalisation-free shape ratios Q=P[2,3]/P[0.2,1] and R=P[4,6]/P[2,3] of Fig. 6, at every temperature 1–300 nK. | **Numerical, not certified** |

**Open:** the actual dynamical process. The results reduce it to a sharp target. The process is beyond mean field and triggered by impurities. It must eject ≥ 1 bath atom per impurity with ≳ 3μ, and populate 4–6 µm⁻¹ without broadening the impurity core. Section 7 of `proof.md` lists candidates and why each is unsettled.

## Files
- `proof.md`: statements, proofs, data analysis, limitations.
- `verify_all.py`: standalone verifier. Python stdlib only, no network, single thread, deterministic. It embeds the digitised figure coordinates. Sections are tagged `[EXACT]` (Fraction), `[INTERVAL]` (outward-rounded enclosures), `[DECIMAL]` (40-digit arithmetic on data inputs), `[NUMERICAL]` (non-certified Monte Carlo). It has 30 main checks and 12 negative-control mutations. Each mutation must fail.
- `verification_output.txt`: exact stdout of the command below.

## Run
```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```
Runtime is about 15 s. Exit code 0 means all main checks pass and all negative controls fail as required. I ran it twice; both runs exited 0 and matched `verification_output.txt` byte for byte.

## Sources (all accessed 2026-12-31 and checked against the primary pages)
- Problem page: https://openrsi.foundation/openrsi-physics/commons/p/PC-003355/. The GitHub issue search of OpenRSI-Foundation/physics-commons for PC-3355 / PC-03355 / PC-003355 found no related issues. Nothing was posted.
- H. Cayla et al., Phys. Rev. Lett. 130, 153401 (2023), doi:10.1103/PhysRevLett.130.153401, arXiv:2204.10697v2. I read the LaTeX source and the vector figures.
- J. A. Ross et al., Sci. Rep. 12, 13178 (2022), doi:10.1038/s41598-022-16477-9, arXiv:2103.15283 (card "progress" reference; context only).
- P. Massignan et al., Rev. Mod. Phys. 98, 035002 (2026), arXiv:2501.09618 (card "survey" reference; context only).
- Y. Castin, R. Dum, Phys. Rev. Lett. 77, 5315 (1996), doi:10.1103/PhysRevLett.77.5315. I checked the scaling equations in arXiv:2607.18944 (source).
- C. Qu, L. P. Pitaevskii, S. Stringari, Phys. Rev. A 94, 063635 (2016), doi:10.1103/PhysRevA.94.063635 (adiabatic decay of the contact; cited by the source paper).
- R. Chang et al., Phys. Rev. Lett. 117, 235303 (2016), doi:10.1103/PhysRevLett.117.235303.
- CODATA 2022 (NIST): https://physics.nist.gov/cgi-bin/cuu/Value?hbar , ?bohrrada0 , ?u , ?k
- NIST Atomic Weights and Isotopic Compositions (He): A_r(⁴He) = 4.00260325413(6).

## Honest limits
TF scaling stands in for the full GP bath. a = 142 a₀ is taken without an uncertainty. The digitised data have no error bars. The plotted Fig. 6 ρ_I/N_I integrates to only 0.68–0.72. The impurity temperature is unknown and is scanned. Result 8 is numerical evidence only. See `proof.md` §8.
