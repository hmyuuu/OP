# PC-1277 (PC-001277) — Atomic-fragment model for molecular parity violation

**Status: Partial Result.** This is not a full solution. See `proof.md` §10 for the open gaps.
**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
**Card:** https://openrsi.foundation/openrsi-physics/commons/p/PC-001277/ (source paper: Chirality 22:870–884 (2010), DOI 10.1002/chir.20911)

## What this contributes

The card asks for a model with three features. It combines reusable relativistic atomic matrix elements with a bonding description. It predicts E_PV and its normal-mode derivatives. It is tested outside its fit.

We define a *relativistic atomic-fragment* (RAF) model. Each heavy atom A contributes a PV matrix element W_A, which couples s1/2 to p1/2. It also contributes spin-orbit and p1/2/p3/2 radial data. A real spin-free bonding Hamiltonian h(Q) describes the bonding. For this model we prove:

| Result | Statement | Type |
|---|---|---|
| **Lemma P** | The Kramers Pfaffian of the {s,p}⊗spin block M⊗1 + aX⁺ + bX⁻ is an explicit quartic. It is symmetric in a ↔ b for symmetric M, and not for general M. | exact theorem (conceptual proof + symbolic check) |
| **Theorem S** | SO and PV on the *same single p channel* of atom A give spec H(λ) = spec H(−λ). So E_PV from A's own SO is **identically zero**, at all orders, for any filling and any real h. | exact theorem |
| **Cor. C / D** | The cancellation holds for rank-one aligned multi-channel SO and for a *uniform* p1/2/p3/2 radial defect. It fails otherwise (certified counterexamples). | exact theorem |
| **Theorem K** | First-order E_PV = 2W_Aζ_c Σ_{i,a}(s_i[P_a,Q_a,Q_i] − s_a[P_i,Q_a,Q_i])/(ε_i−ε_a). This is a triple-product chirality kernel, and the same-channel term vanishes term by term. | exact theorem |
| **Theorem V** | Certified E_PV and dE_PV/dQ from a Kramers-reduced secular polynomial, using Sturm root isolation and interval arithmetic. | exact method |
| Prop. M | E_PV(mirror) = −E_PV exactly. | exact |

**Consequence for fragment models.** E_PV = Σ_A W_A [Σ_{B≠A} ζ_B K_AB(Q) + D_A(Q)] + …, where:
- the diagonal term W_Aζ_A K_AA is exactly zero and must not be fitted;
- the one-centre relativistic term D_A needs non-uniform p1/2/p3/2 radial ratios together with an anisotropic on-site field.

**Prior art.** Sunaga & Saue (arXiv:2107.00682) state that single-centre contributions vanish non-relativistically [Hegstrom, Rein & Sandars 1980]. Our first-order Corollary K′(a) is the finite-basis form of that known fact. The new parts are:
- the all-order, any-h theorem with exact conditions;
- the radial-uniformity criterion;
- the triple-product kernel;
- the certified evaluation and derivative method.

## Certified demonstration (toy H₂X₂-type model, dimensionless — *not* physical predictions)

We certify the E_PV(φ) torsion curve, for example +1.379845266379e-02·W at φ = 90°. We also certify the two-centre kernel K₁₂(φ) and the torsional and stretch derivatives. The analytic torsional derivative agrees with a certified central difference to 7·10⁻⁸ relative. The verifier also confirms the exact zeros predicted by the theorems.

## Not done (main gaps)

- No comparison with four-component relativistic calculations. The published data (Bast et al. 2011) could not be retrieved.
- No physical W_A, ζ_A or radial ratios for real elements.
- The theorems are for effective one-electron models. They do not cover self-consistent spin-dependent response or two-electron SO.
- One observation (R16) is verified only in an instance.

## Files

- `proof.md`: all statements, proofs, scope, literature and gaps.
- `verify_all.py`: stdlib-only, zero-network, single-threaded verifier. It uses exact Fraction / Gaussian-rational arithmetic and outward-rounded dyadic intervals. It runs 58 checks, including **14 negative-control mutations** that must be rejected and are rejected.
- `verification_output.txt`: the exact stdout of the command below.

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The command exits with 0 and prints `SUMMARY: 58/58 checks passed (14 negative-control mutations caught)`. It needs about 1 minute and less than 100 MB.
