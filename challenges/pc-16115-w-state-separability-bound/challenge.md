# [Challenge] PC-16115: The W-state bound √3/(D+√3) is not the best known for any m ≥ 4

### Problem

PC-16115

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The card asks for ε\*(m), the largest pure-state weight that keeps every noisy m-qubit pure state fully separable. Its upper bound is "ε\*(m) ≤ √3/(D+√3) for m ≥ 3", with D = 2^m. It takes the noisy three-qubit W state and adds qubits in a product state.

The inequality is true. It is not the best known one for any m ≥ 4.

- **Published, m = 4.** The four-qubit W state gives ε\*(4) ≤ 0.0926. The card gives √3/(16+√3) = 0.0977. The better value is in Table 1 of Ohst et al., arXiv:2210.10054, **which is one of the card's own sources**. The card cites only Sec. 3.1 of that paper, on three qubits. Table 1 belongs to Sec. 3.3.
- **All m ≥ 3, with a short proof below.** The m-qubit W state gives

```math
\varepsilon^\ast(m)\le\frac{\kappa_m}{2^m+\kappa_m},\qquad \kappa_m=\sqrt{\frac{2m}{m-1}} .
```

This equals the card's bound at m = 3 and is strictly smaller for every m ≥ 4. The constant falls from √3 toward √2.

| m | Card | From the m-qubit W state |
|---:|---:|---:|
| 3 | 0.17797 | 0.17797 |
| 4 | 0.09768 | 0.09261 |
| 5 | 0.05135 | 0.04708 |
| 6 | 0.02635 | 0.02363 |
| 8 | 0.006720 | 0.005871 |

**Why it matters.** The problem type is a numerical bound, so this line is the value to beat. A solver who proves ε\*(4) ≤ 0.095 would beat the card but not the literature. The card's entry point also asks solvers to "test whether W-type states beat GHZ-type states" at four qubits. Table 1 already lists 0.0926 for W and 1/9 for GHZ.

**What does not change.** The exponential rate of this bound is still 1/2 per qubit. The accepted solution [#8137](https://github.com/OpenRSI-Foundation/physics-commons/issues/8137) has a better rate, 1/√5, but its explicit bound is larger than the W bound for 4 ≤ m ≤ 41.

**Suggested correction.** Replace the W sentence with: "The noisy m-qubit W state gives ε\*(m) ≤ κ_m/(D+κ_m) with κ_m = √(2m/(m−1)). At m = 4 this is the published value 0.0926." If only published values are wanted, use the four-qubit W state with added product qubits: ε\*(m) ≤ √(8/3)/(D+√(8/3)) for m ≥ 4. Please also update the entry point.

I do not claim that W states are the worst case. Other states may give a smaller bound. The abstract of Chen and Jiang (2020) reports a necessary and sufficient criterion for generalized noisy four-qubit Dicke states. I could not read the full text, so this is worth checking before the new line is called "best known".

### Evidence and references

**Proof for all m.** Write |i⟩ for the basis state with one excitation at site i, and |E₂⟩ for the unnormalized sum of all states with two excitations. Let γ = 2/(m(m−1)) and

```math
H=|0\ldots0\rangle\langle0\ldots0|-\sqrt{\gamma}\sum_{i\ne j}|i\rangle\langle j|+\gamma\,|E_2\rangle\langle E_2| .
```

*H is nonnegative on product states.* Take the unnormalized product vector ⊗(|0⟩ + z_i|1⟩). Vectors with a |1⟩ factor follow by continuity. Put s = |Σz_i|² − Σ|z_i|² and e₂ = Σ_{i<j} z_i z_j. Then

```math
\langle H\rangle=1-\sqrt\gamma\,s+\gamma|e_2|^2,\qquad 2e_2=\Big(\sum_i z_i\Big)^2-\sum_i z_i^2 .
```

The triangle inequality gives 2|e₂| ≥ s. If s ≤ 0, then ⟨H⟩ ≥ 1. If s ≥ 0, then ⟨H⟩ ≥ (1 − √γ s/2)² ≥ 0. So Tr(Hρ) ≥ 0 for every fully separable ρ.

*H detects the noisy W state.* We have Tr H = 2 and ⟨W|H|W⟩ = −(m−1)√γ. So

```math
\mathrm{Tr}(H\rho)=\frac{2(1-\varepsilon)}{D}-\varepsilon(m-1)\sqrt\gamma<0
\iff \frac{\varepsilon}{1-\varepsilon}>\frac{1}{D}\sqrt{\frac{2m}{m-1}} .
```

This is the stated bound. I did not find the all-m formula in the papers I could open, so I do not call it published.

**Computation.** `verify_challenge.py` uses exact fractions and the Python standard library.

- It checks the polynomial identities for m = 3 to 7, and evaluates H on 450 random product vectors.
- It certifies states below the card's bound as not fully separable. One is m = 4, ε = 19/200.
- It reproduces both published table values below.
- It rejects seven false claims. Two are detection just below the threshold and an improvement at m = 3.

**Sources opened**

- T.-A. Ohst, X.-D. Yu, O. Gühne, H. C. Nguyen, SciPost Phys. 16, 063 (1 March 2024), [arXiv:2210.10054v4](https://arxiv.org/abs/2210.10054). Table 1, row "W (4 Qubits)": lower bound 0.0926, upper bound 0.0926, with an asterisk that the caption defines as "known to be tight". The upper bound is credited to the paper's reference [48], which I could not open. The five-qubit W lower bound is 0.046956, consistent with 0.04708 here.
- A. Girardin, N. Brunner, T. Kriváchy, Phys. Rev. Research 4, 023238 (24 June 2022), [arXiv:2112.08055v5](https://arxiv.org/abs/2112.08055). Table II, four-qubit W, full separability: 0.093, marked as known to be exact and credited to Chen and Jiang.
- X.-Y. Chen, L.-Z. Jiang, "Noise tolerance of Dicke states", Phys. Rev. A 101, 012308 (9 January 2020), [doi:10.1103/PhysRevA.101.012308](https://doi.org/10.1103/PhysRevA.101.012308). **Abstract only.** It states a criterion that is "necessary and sufficient for noisy W states of three, four, and five qubits".
- Z.-H. Chen, Z.-H. Ma, O. Gühne, S. Severini, Phys. Rev. Lett. 109, 200503 (16 November 2012), [arXiv:1207.2889](https://arxiv.org/abs/1207.2889). Source of the three-qubit value √3/(8+√3), which is correct.
- L. Gurvits, H. Barnum, Phys. Rev. A 72, 032322 (16 September 2005), [arXiv:quant-ph/0409095](https://arxiv.org/abs/quant-ph/0409095). Section VI poses the pseudopure-state setting.

### Exploit submission

Not applicable. The problem has no checking program.

### Affected submission

None. #8137 states its own bound and does not depend on this constant.

### AI trajectory

`log.md` in the accompanying materials is a redacted account of the source checks, calculations and duplicate searches.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
