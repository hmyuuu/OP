# PC-2613 (PC-002613) — Partial Result

**Problem:** Microscopic stabilization of a gapped PH-Pfaffian phase by Landau-level
mixing and quenched disorder.
Live card: https://openrsi.foundation/openrsi-physics/commons/p/PC-002613/

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
(sole contributor).

**Claim type: Partial Result.** Not a full solution. The microscopic GaAs question
(finite width, spinful LL mixing, stated disorder ensemble, thermodynamic limit)
stays open. We give four exact statements that restrict any answer.

## Results (proofs in `proof.md`)

1. **Theorem 1 — PH selection and fingerprint.** In the 16-fold family T_k
   (c_half = 1 + k/2), PH conjugation acts as k ↦ −2 − k on both the shift
   (S ↦ 2 − S) and the central charge (c ↦ 1 − c). PH-Pfaffian (k = −1, S = 1,
   κ_xy = 5/2) is the only real fixed point. Modulo 16 there is a second fixed class,
   k ≡ 7, so anyon data alone cannot certify PH-Pf. The sign-free invariant
   θ(e/4)² is i, 1, −i for Pf, PH-Pf, aPf. Gauss sums are checked exactly in Q(ζ_16).
2. **Theorem 2 — first-order LL mixing.** The PH-even part of the three-body mixing
   term is two-body (Lemma 2.1). So first-order mixing = a two-body PH-symmetric
   Hamiltonian H_e(κ) plus a PH-odd term κH_o. The odd term gives zero energy to any
   PH eigenstate and lowers the better of a Pf/aPf pair by |κ⟨H_o⟩|. So first-order
   "mixing alone" can favour PH-Pf only through a two-body PH-symmetric problem.
3. **Theorem 3 — spectral gap vs localization.** If disorder makes a Pf/aPf mosaic
   with arbitrarily long domain walls (walls carry net c = 2, Δσ_xy = 0), the
   neutral spectral gap is ≤ 4πv/L + η(L) → 0. A disorder-made PH-Pf has at most a
   mobility gap in the neutral sector. The charge gap is not forced to close.
4. **Theorem 4 — discrete intermediate values.** Tuning from aPf (κ_xy = 3/2) to
   Pf (7/2) must pass a 5/2 plateau or a thermal-metal interval, unless a
   non-generic transition (−2 → 0, or |Δk| ≥ 3) occurs.

## Verification

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

* Python standard library only. No network. Single thread. Run time about 2 s.
* Exact arithmetic: `fractions.Fraction`, exact cyclotomic field Q(ζ_16), exact
  Fock-space matrices (8 orbitals, 4 particles, dim 70). Eigenvalues are certified
  by exact LDL^T inertia counts (Sylvester) and bisection.
* 46 checks pass, including 14 negative-control mutations, and every mutation is
  detected.
* `verification_output.txt` is the exact stdout. Two runs gave byte-identical
  output (SHA-256 `4cd06fdbb5549107d396a53b17accacb83ab3d261e9dff2a7f3b3f9533362fbe`).

## Sources (each verified online on 2026-12-31 from arXiv, APS or the live card)

| Ref | What we use |
|---|---|
| Ma, Peterson, Scarola, Yang, arXiv:2208.07908 (Encycl. Cond. Matter Phys., 2nd ed., 2023) | card source: state at 5/2 "still under debate" |
| Paul, Tiwari, Melcer, Umansky, Heiblum, arXiv:2311.15787 (PRL 133, 076601 (2024), per card) | single upstream Majorana at 5/2, 7/2 |
| Graham, Abouelkomsan, Fu, arXiv:2610.18967 (2026) | mixing favours anti-Pfaffian (ν = 3/2, strong mixing) |
| Banerjee et al., arXiv:1710.00492 (DOI 10.1038/s41586-018-0184-1) | measured κ_xy = 2.5 κ_0 T |
| Kitaev, Ann. Phys. 321, 2 (2006), arXiv:cond-mat/0506438 | Eqs. (57), (58), (62), (172), Table 1 |
| Mishmash, Mross, Alicea, Motrunich, PRB 98, 081107 (2018), arXiv:1804.01107 | S_MR = 3, S_PH = 1; PH-Pf trial ≈ CFL |
| Balram, Barkeshli, Rudner, PRB 98, 035127 (2018), arXiv:1803.10427 | aPf S = −1; half-LL κ_xy values; PH-symmetric flux 2N − 1 |
| Levin, Halperin, Rosenow, PRL 99, 236806 (2007), arXiv:0707.0483 | anti-Pfaffian as PH conjugate |
| Lee, Ryu, Nayak, Fisher, arXiv:0707.0478 (DOI 10.1103/PhysRevLett.99.236807) | anti-Pfaffian |
| Son, PRX 5, 031027 (2015), arXiv:1502.03446 | s-wave pairing → PH-symmetric non-Abelian phase |
| Zucker & Feldman, PRL 117, 096802 (2016), arXiv:1603.03754 | PH-Pf order robust to PH breaking |
| Bishara & Nayak, PRB 80, 121302 (2009), arXiv:0906.2516 | two- and three-body mixing pseudopotentials |
| Sodemann & MacDonald, PRB 87, 245425 (2013), arXiv:1302.3896 | same, to second order |
| Rezayi, PRL 119, 026801 (2017), arXiv:1704.03026 | mixing selects anti-Pfaffian |
| Simon, PRB 97, 121406 (2018), arXiv:1801.09687 | non-equilibrated aPf edge alternative |
| Mross, Oreg, Stern, Margalit, Heiblum, PRL 121, 026801 (2018), arXiv:1711.06278 | puddle mechanism |
| Wang, Vishwanath, Halperin, PRB 98, 045112 (2018), arXiv:1711.11557 | network; mostly thermal metal |
| Lian & Wang, PRB 97, 165124 (2018), arXiv:1801.10149 | Pf/aPf domain walls, phase diagram |
| Chalker et al., PRB 65, 012506 (2001), arXiv:cond-mat/0009463 | class D metal / localized / quantized phases |
| Read & Green, PRB 61, 10267 (2000), arXiv:cond-mat/9906453 | paired states |
| Aizenman & Wehr, PRL 62, 2503 (1989) | uniqueness of Gibbs state, 2D random-field Ising |

Not verified (so not relied on): Aizenman–Wehr, CMP 130, 489 (1990) (page not
reachable). The PRL 133 journal reference for arXiv:2311.15787 is from the live card,
not from the arXiv page.

GitHub check: searches for `PC-2613`, `PC-02613` and `PC-002613` in
OpenRSI-Foundation/physics-commons found no issue for this card. A related but
different problem exists (#7210: whether a PH-symmetric half-filled level must be
gapless).

## Honest scope

* No claim about the actual GaAs ground state.
* Theorem 2 is first order and variational. Theorem 3 rests on effective-theory
  hypotheses (M1)–(M3). Theorem 4 assumes quantized κ_xy on localized intervals.
* The 70-dimensional Fock model only checks the PH algebra. It is not a GaAs model.
* The statements are elementary. Their combination and exact forms are, as far as
  we know, new. We did not do an exhaustive literature search.

## Files

`README.md` (this file), `proof.md` (theorems and proofs), `verify_all.py`
(verifier), `verification_output.txt` (its exact stdout).
