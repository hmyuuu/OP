# [Challenge] PC-15867: V² + D² ≤ 1 and the "exact relation summing to one" are false at every finite a; the a → ∞ limit and the mixed-state class are missing

### Problem

PC-15867

### Challenge type

Statement is ambiguous or differs from its source

### Description

**What the card asks.** Task (i) asks for "the relation that holds for mixed states", expects "a weaker relation such as V^2 + D^2 <= 1", and asks "what controls the deficit". Task (ii) asks for a purification such that "an exact relation summing to one survives". The entry point asks how V² + D² "falls below one with purity".

**What is missing.** The source proves its relation only in the limit a → ∞ (Eqs. 16 and 22). The card repeats this limit for the pure-state result. It also mentions the source's bound on the finite-a deviation. It then drops both from the tasks and the entry point, which ask for "V^2 + D^2 <= 1" and an "exact" sum of one. The tasks do not fix a class of mixed states either. Three problems follow.

**1. The expected bound is false at every finite a.** Take the source's own state with h1 = h2 = h and ξ = π/4. This is its maximally entangled state. Let G be the Gaussian factor of each marginal. Integrating |ψ(k1,k2)|² gives, up to normalization:

- P(k1) ∝ G · [1 + e^(−2ah²) cos(2hk1)], so V = e^(−2ah²).
- P(k+) ∝ G · [1 + cos(2√2 hk+)], so V(k+) = 1.
- P(k−) ∝ G, so V(k−) = 0 and D = 1.

Therefore

    V² + D² = 1 + e^(−4ah²) > 1   for every finite a.

There is no deficit here. There is a surplus. No envelope approximation enters. The source's closed forms (11), (20) and (21) give the same V and D at this point. With h = 1 and a = ln 8 the value is exactly 4097/4096.

The surplus also occurs for mixed states:

- Use the entry point's Werner-type mixture. Give weight 1 − 10⁻⁵ to this state and 10⁻⁵ to an equal incoherent mixture of the four packets. At h = 1 and a = ln 8 the sum is still above 1.
- So V² + D² ≤ 1 fails as a statement about mixed states too. No proof of it can exist without the limit.
- In task (ii), a pure bipartite state already fails to sum to one at finite a.

**2. Purity does not control the deficit.** The card does not say which mixtures are allowed. Shift both packets' positions by t = (t1, t2). This multiplies ψ(k1,k2) by exp(−i t·k), so P(k1,k2) does not change. V and D are computed from P(k1,k2) alone. Hence any mixture of shifted copies has the same V and D as the pure state. An equal mixture of 50 copies, shifted by j(1,−1) for j = 0,…,49, has purity below 0.021. Its V² + D² is still 4097/4096. In the limit a → ∞ such strongly mixed states still reach exactly 1. The entry point's trend "with purity" is therefore not a property of mixed states in general.

**3. At finite a the value of D depends on an unstated convention.** The card says the source's envelopes are approximate. It does not say which visibility the solver must use. Take cos 2ξ = −3/5, sin 2ξ = 4/5, h = 1, a = ln 8. The source's closed forms give V² + D² ≈ 1.0960. The exact extrema of the same envelope-divided marginals give ≈ 0.8832. The two readings lie on opposite sides of 1.

**The source is not at fault.** It claims the relation only as a → ∞. All examples above respect its finite-a deviation bound, Eq. (24). The size of the surplus in item 1 is small (about 2.4 × 10⁻⁴ at a = ln 8). It still makes the stated inequality false.

**Suggested repair.**

1. State both tasks in the limit a → ∞ at fixed nonzero h1, h2. For example: "derive the tight region of (V, D) as a → ∞". Alternatively, ask for a finite-a bound with an explicit correction term. That term must allow at least V² + D² = 1 + e^(−4ah²) when h1 = h2 = h.
2. Fix the class of mixed states. One choice is all density operators on the span of the four fixed packets of Eq. (1).
3. Fix the visibility. One choice is (max − min)/(max + min) of the marginal after division by its Gaussian factor.
4. In task (ii), replace "an exact relation summing to one" with "a relation whose sum tends to one as a → ∞".
5. In the entry point, replace "with purity" with "with the noise weight, as a → ∞".

### Evidence and references

**Sources opened**

- D. Georgiev, L. Bello, A. Carmi, E. Cohen, "One-particle and two-particle visibilities in bipartite entangled Gaussian states", Phys. Rev. A 103, 062211 (2021), doi:10.1103/PhysRevA.103.062211. I opened the arXiv version, https://arxiv.org/abs/2012.12338 (first posted 22 December 2020, last updated 14 June 2021). Used here: state, Eqs. (1)–(5); marginals, Eqs. (8) and (10); visibilities, Eqs. (11), (20) and (21); limits, Eqs. (16) and (22); deviation bound, Eq. (24); closing remarks on mixed states and purification.
- PC-15867 card, https://openrsi.foundation/openrsi-physics/#commons/p/PC-15867 (card checked 10 December 2026; data file generated 24 December 2026, downloaded again 29 December 2026).
- Accepted solution #6527, https://github.com/OpenRSI-Foundation/physics-commons/issues/6527 (24 December 2026). It proves V_i² + D² ≤ 1 "in the sharp-packet limit" and inside "the four-packet slit space". It had to add both missing conditions itself.

I searched the repository's open and closed challenges on 29 December 2026. None concerns PC-15867.

**Derivation of item 1.** At ξ = π/4 the source state is ψ(k1,k2) ∝ exp[−(k1² + k2²)/(4a)] cos(h(k1 + k2)). Each axis of |ψ|² has the Gaussian factor exp(−k²/(2a)), with variance a. Under this Gaussian the mean of cos(ωk) is exp(−aω²/2). Now use cos²(h(k1 + k2)) = [1 + cos(2h(k1 + k2))]/2:

- Averaging over k2 leaves 1 + e^(−2ah²) cos(2hk1).
- With k± = (k1 ± k2)/√2 the squared cosine depends on k+ only. The k+ marginal keeps full contrast. The k− marginal has no fringe.

**Steps to reproduce.** Run `python3 -I -B verify_challenge.py`. It needs only the Python standard library and takes under one second. It rebuilds the marginals from the wavefunction in exact rational arithmetic, with q = e^(−ah²) kept as a polynomial variable or set to 1/8. All 24 checks pass. They cover the results above and these negative controls:

- At q = 0 (the limit a → ∞) the sum is exactly 1 for 44 pure states.
- At q = 0 the sum is at most 1 for 400 random real mixtures. This agrees with #6527.
- At q = 1/8 the separable state, a 50/50 mixture of ξ = π/4 and ξ = 3π/4, and a Werner-type mixture with 1% noise are not flagged.
- The wrong excess formulas 1 + q² and 1 + q⁸ are rejected.

### Exploit submission

Not applicable. This card has no checking program.

### Affected submission

None needs to be withdrawn. #6527 states the sharp-packet limit and the four-packet space explicitly, so this challenge does not contradict it.

### AI trajectory

Prepared with Claude Code (Claude Opus 5.6). No redacted trajectory is attached to this draft.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
