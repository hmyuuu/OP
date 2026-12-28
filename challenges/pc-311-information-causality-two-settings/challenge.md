# [Challenge] PC-311: record line says information causality fails only from three settings; the cited abstract gives a two-setting counterexample

### Problem

PC-311

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

**The line.** The first `settled` entry of PC-311 (*Operational principles for the limits of quantum Bell correlations*) reads:

> "A 2026 preprint refuted the general sufficiency of information causality via post-quantum counterexamples with three binary settings per party, even as a separate 2026 preprint claims generalized IC recovers the 2-setting boundary (characterized mathematically by Barizien and Bancal in 2025)."

It links `https://arxiv.org/abs/2610.06604`, locator "Abstract". It is live on the problem page as of 28 December 2026.

**What is wrong.**

1. *The setting count is out of date.* The abstract at that link (v2, 16 December 2026) puts the counterexample "in the minimal Bell scenario, where Alice and Bob each choose between two binary measurements". Its last sentence says information causality (IC) fails "already in the minimal Bell scenario". Three settings was the v1 result (5 October 2026).

2. *The contrast with the two-setting case is false.* The line tells a reader that generalized IC still recovers the two-setting boundary. The explicit two-setting behaviour P\* (v2, Eq. (4)) is post-quantum and obeys generalized IC for every database size and every finite-copy adaptive protocol (v2, Theorem 2 and Corollary 2).

3. *Two different boundaries are treated as one.* The "separate preprint", arXiv:2609.10508, derives the Tsirelson–Landau–Masanes (TLM) criterion from generalized IC. That paper says TLM is necessary and sufficient for a quantum realization when ⟨a_x⟩ = ⟨b_y⟩ = 0. With marginals included, it says TLM is equivalent to macroscopic locality. Barizien and Bancal describe the full quantum set, whose points have eight real parameters including the marginals. P\* separates the two: it satisfies TLM strictly and is not quantum. This part of the line did not depend on v2.

**Why it matters.** PC-311 asks for a principle that works in *every* finite bipartite scenario. The line suggests that IC already solves the two-setting case, so that only three or more settings need a new or stronger principle. In fact any IC-based proposal must already be strengthened at two settings with non-uniform marginals.

**Suggested replacement for the line** (link `https://arxiv.org/abs/2610.06604v2`; locator "Abstract; Eq. (4); Theorem 2; Corollary 2; Lemma C1"):

> "Pompili and Weilenmann (2026, v2) refuted the sufficiency of information causality already with two binary settings per party: an explicit post-quantum behavior with non-uniform marginals obeys generalized IC for all database sizes and finite-copy adaptive protocols. Generalized IC does imply the Tsirelson–Landau–Masanes criterion for renormalised correlators (Gachechiladze and Miklin 2026, arXiv:2609.10508), which fixes the two-setting quantum set only for uniform marginals. The full two-setting quantum set was characterized by Barizien and Bancal (2025)."

Please also point the two `sources` entries that are pinned to `2610.06604v1` to v2.

**Relation to an earlier challenge.** Issue #2141 (upheld) reported v2 against a different problem, PC-2373. That entry was corrected and now records the two-setting P\*. PC-311 was not part of that report and still states the opposite. PC-345 already limits the TLM result to normalized correlators. This challenge asks for the same correction in PC-311.

**What is not affected.** PC-311 stays open: ruling out IC does not supply the principle it asks for. The problem statement and the other `settled` entries are not challenged. The line's first half did match v1 when the entry was last checked (29 November 2026).

### Evidence and references

**Sources opened**

- M. Pompili and M. Weilenmann, *Information causality does not single out the set of quantum correlations*, arXiv:2610.06604. [v1](https://arxiv.org/abs/2610.06604v1), 5 October 2026: abstract, "3 inputs and 2 outputs per party". [v2](https://arxiv.org/abs/2610.06604v2), 16 December 2026: abstract; Eq. (4) = Eq. (S85); Theorems 1–3; Corollary 2; Lemma C1; Eqs. (S88)–(S95). The arXiv comment says "v2 simplifies the result to the minimal Bell scenario". Supplementary Section C.1 concludes that IC "does not recover the full eight-dimensional quantum set in the (2, 2, 2, 2) Bell scenario when non-uniform marginals are taken into account, even though it recovers the quantum boundary of the four-dimensional correlator region".
- M. Gachechiladze and N. Miklin, *Information Causality Characterizes the Set of Quantum Correlations in the Simplest Bell Scenario*, [arXiv:2609.10508v1](https://arxiv.org/abs/2609.10508v1), 9 September 2026: page 2 (scope of the TLM criterion) and Theorem 1.
- V. Barizien and J.-D. Bancal, *Quantum statistics in the minimal Bell scenario*, Nature Physics 21, 577–582 (2025), [doi:10.1038/s41567-025-02782-3](https://doi.org/10.1038/s41567-025-02782-3). Read as [arXiv:2406.09350v1](https://arxiv.org/abs/2406.09350v1); journal details from Crossref.
- [Issue #2141](https://github.com/OpenRSI-Foundation/physics-commons/issues/2141), and the live entries PC-311, PC-345 and PC-2373 in `data/commons_founding.json`, read 28 December 2026.

Both 2026 papers are preprints.

**The counterexample.** Columns are ab = 00, 01, 10, 11.

| xy | 00 | 01 | 10 | 11 |
|---|---|---|---|---|
| 00 | 1/16 | 3/16 | 0 | 3/4 |
| 01 | 1/4 | 0 | 1/4 | 1/2 |
| 10 | 1/16 | 3/16 | 0 | 3/4 |
| 11 | 0 | 1/4 | 1/2 | 1/4 |

**Independent checks** (`verify_challenge.py`, Python standard library, exit code 0)

1. *P\* is a valid two-setting behaviour.* Exact: normalised, no-signalling, p(a=0|x) = 1/4, p(b=0|y) = 1/16 and 1/2, CHSH = 9/4.

2. *P\* is not quantum.* Let E_x and F_y project onto outcome 0, and let ‖·‖ be the norm after acting on the state. For every commuting quantum model,

   ‖10(E₀ − E₀F₁) − F₀‖² + ‖10(F₀ − E₀F₀) + F₁‖² + ‖10(F₀ − E₁F₀) − F₁‖² + ‖10E₁F₁ − F₀‖² ≥ 0.

   All unobservable terms cancel, which leaves

   100[p(01|01) + p(10|00) + p(10|10) + p(00|11)] − 20p(00|00) + 2p_B(0|0) + 2p_B(0|1) ≥ 0.

   P\* gives −20/16 + 2/16 + 1 = **−1/8**. This is a quantitative form of the paper's Lemma C1.

3. *P\* satisfies TLM.* The squared renormalised correlators are 1/5, 1/3, 1/5, 1/3 (the last correlator is negative). The largest TLM sum is 2 arcsin(1/√5) + 2 arcsin(1/√3). It is below π because 1/5 + 1/3 < 1.

4. *P\* meets the hypothesis of the paper's IC theorems.* The hypothesis is Σ_y η_xy ≤ 1 for each x, where η_xy is a contraction coefficient of relative entropy. A second-derivative argument gives exact rational bounds η_x0 ≤ 1/4 and η_x1 ≤ 2/3, so each sum is at most **11/12**. The paper's closed forms sum to about 0.724.

5. *Small protocols.* Over 65,536 deterministic one-copy protocols with a two-bit database and a one-bit message, P\* never exceeds the IC bound (floating point, tolerance 10⁻¹²).

The step from check 4 to "all database sizes and all finite-copy adaptive protocols" uses the paper's Theorem 2 and Corollary 2. I verified the hypothesis, not an independent proof of the theorem.

**Negative controls.** The PR box violates the IC bound by exactly one bit and admits no contraction bound below 1. An isotropic box with CHSH 3.2 fails TLM. The certificate in check 2 is non-negative on all 16 local deterministic points and on 3,000 exact two-qubit quantum points. A certificate with one flipped sign and too-small contraction bounds are both rejected.

**Reproduce:** `python3 verify_challenge.py` (offline), or add `--live` to confirm that the quoted line is still served.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

This work came from an autonomous AI session. No redacted trajectory has been exported yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
