# PC-3296 — Partial Result: energy precision alone cannot fix Belyakov-scale mesoscopic observables

**Card:** Physics Commons **PC-3296** (`PC-003296`), "Belyakov's formula for mesoscopic one-body observables in the true ground state of a dilute spin-1/2 Fermi gas"
**Live page:** https://openrsi.foundation/openrsi-physics/commons/p/PC-003296/
**Source paper of the card:** N. Benedikter, E. L. Giacomelli, A. B. Lauritsen, S. Lill, arXiv:2602.12067

**Contributor (sole):** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Claim type: Partial Result.** This is not a Full Solution. The conjecture for the exact ground state stays open.

## What is proved

The full statements and proofs are in `proof.md`.

1. **Theorem A (no-go, sharp exponent).** Start from a ground state that is a momentum eigenstate. Permute M spin-↑ plane-wave modes. This gives two states in the same spin sector. Each has excess energy density **O(λ ρ^{7/3+3α})**. Their values of ⟨N_q⟩ differ by **≥ c λ ρ^{5/3+3α}**. The constant λ > 0 is arbitrary, and α ∈ (0, 2/9) includes the card's range α < 1/27. Consequences:
   * The card's suggested first step ("approximate ground states with energy error o(ρ^{7/3}) satisfy the bound") is **false as stated**.
   * A criterion based on the energy alone needs precision **o(ρ^{7/3+3α})**. An error c·ρ^{7/3+3α}, for any c > 0, is not enough.
   * For α ∈ (1/360, 1/27), some states have energy error below the precision ρ^{7/3+1/120} proved for the arXiv:2602.12067 trial state and still violate the Belyakov asymptotics at leading order. That theorem uses the structure of the trial state, not only its energy.
2. **Proposition B (exact Hellmann–Feynman bracketing).** ⟨N_q⟩ of any state lies between the difference quotients of the ground-state energy E_L(μ) of H + μL³N_q, up to (excess)/μ.
3. **Corollary C.** The conjecture follows from a linear-response expansion of E_L(±μ) with error o(μρ^{5/3+3α}). Such an expansion can hold only for μ ≤ (6C₁/(2π)³) ρ^{2/3}(1+o(1)). So this route also needs precision o(ρ^{7/3+3α}). This is the same exponent as in Theorem A.

The proofs use only V ≥ 0, V even, V ∈ L¹ ∩ L², translation invariance, the Pauli principle and the variational principle. They do not depend on the Huang–Yang theorem or on arXiv:2602.12067.

## What is NOT proved (open gaps)

* The card's conjecture itself, for the exact ground state, is **not** decided.
* Hypothesis (H_μ) of Corollary C, a linear-response expansion of the perturbed Huang–Yang energy, is **not** proved.
* The counterexamples are pure states but not translation invariant. Their translation averages are translation-invariant **mixed** states. We have no translation-invariant **pure** counterexamples.
* We do not prove that the exponent 7/3 + 3α is the exact threshold. For balls that meet the Fermi sphere, a smaller threshold is expected. That claim is heuristic only.
* We give **no Lean formalization**, although the card's checker is a Lean checker.

## Files

| File | Content |
|---|---|
| `README.md` | this summary |
| `proof.md` | statements, lemmas, complete proofs, gap list, claim-to-check map, verified references |
| `verify_all.py` | standalone exact verifier (stdlib only, no network, single thread, no floats in checks) |
| `verification_output.txt` | exact stdout of the command below |

## Verification

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

The verifier runs these checks:

* **16 exact checks.**
  * T1–T10 test every finite-dimensional identity and inequality of the proof. Examples: the leg expansion of Γ(U)*VΓ(U), the vanishing of the one-leg terms in momentum eigenstates, the fermionic trace bound, all Cauchy–Schwarz bounds, the swap rules, the kinetic-excess identity, and the random-subset averaging. They run on a 4-site spin-½ ring with Gaussian-integer arithmetic.
  * T11–T15 check the constants and exponents. They use a rigorous Machin enclosure of π.
  * T16 is a lattice-count sanity check. It is not a proof step.
* **16 negative-control mutations.** Each mutation must make its target check fail.

The script exits 0 only if all checks pass and all mutations are detected. We ran it twice. Both runs exited 0, and both outputs matched `verification_output.txt` byte for byte.

The toy model checks operator identities exactly. It does not check the asymptotic statements numerically. Those are proved analytically in `proof.md`, and only their exponent and constant bookkeeping is machine-checked.

## Sources checked (2026-12-31)

* The live card page, fetched directly.
* arXiv:2602.12067 (v2 LaTeX source; all quoted equations were taken from it), arXiv:2409.17914 and arXiv:2505.22340, all fetched directly.
* A search of public GitHub issues and PRs in OpenRSI-Foundation/physics-commons for `PC-3296`, `PC-03296` and `PC-003296` found no prior submission for this card.
* An arXiv search found no later work that resolves the conjecture.
