# [Challenge] PC-11797: The conjectured front law F₁(u) is the wrong Tracy–Widom ensemble and is mirrored; the cited paper conjectures 1 − F₂(−u)

### Problem

PC-11797

### Challenge type

Statement is ambiguous or differs from its source

### Description

**What the card says.** With u = (v_B t − r)/(c t^{1/3}), the card asks to prove or refute "the conjecture of Nahum, Vijay, and Haah (…, Sec. III.C, Eqs. (38)–(40))" that

> C(x,t)/C_sat → F₁(u), where F₁ is the cumulative GOE Tracy-Widom distribution governing circular Kardar-Parisi-Zhang interface growth

**What the source says.** The cited equations are different. For an operator that starts near a point, the source writes:

- Eq. (37): R(θ,t) = v_B t + c t^{1/3} χ(θ,t)
- Eq. (38): P(χ < s) = F₂(s), which the paper calls "the GUE Tracy Widom distribution"
- Eqs. (39)–(40): C̄(r,t) = ⟨Θ[R − r]⟩ = 1 − F₂( (r − v_B t)/(c t^{1/3}) )

In the card's variable this is **1 − F₂(−u)**. The card has two independent errors.

1. **Wrong ensemble.** Circular (droplet) KPZ growth is GUE, F₂. GOE, F₁, is the flat case. The same section of the source says so. It assigns F₁ to an operator initialized "in a half-plane so that C(x,t) has a straight, rather than a circular, front". The card uses a local V(0) near the origin, so its front is circular.
2. **Wrong orientation.** C is the probability that the front has passed r, so it is 1 − F(−u), not F(u). Tracy–Widom laws are not symmetric, so the two differ. F(u) describes a front with reflected fluctuations.

**The free constants cannot repair this.** The card allows any positive v_B and c. At u = 0 (r = v_B t) the constant c drops out. The limits there are:

| Limit profile | Certified value at u = 0 |
|---|---|
| Card: F₁(u) | 0.8205 to 0.8465 (numerically 0.83191) |
| Source: 1 − F₂(−u) | 0.0301 to 0.0307 (numerically 0.03063) |
| Only the reflection fixed: 1 − F₁(−u) | 0.1535 to 0.1795 |
| Only the ensemble fixed: F₂(u) | 0.9693 to 0.9699 |

If the two formulas used different v_B, then at fixed u one of them would tend to 0 or 1, because t dominates t^{1/3}. So the two statements exclude each other.

**Consequence.** If the source's conjecture is true, the card's conjecture is false. A solver could "refute" the card by proving the real conjecture. A correct proof of the real conjecture would not match the text to be proved.

**Requested fix.** Replace the last sentence of the statement by:

> … the normalized front profile converges to C(x,t)/C_sat → 1 − F₂(−u) = 1 − F₂((r − v_B t)/(c t^{1/3})), where F₂ is the cumulative GUE Tracy–Widom distribution governing circular (droplet) Kardar–Parisi–Zhang interface growth.

The t^{1/3} width in the card is correct and can stay. If a flat-front variant is wanted, it needs a half-plane initial operator and the GOE law, with the same 1 − F(−u) orientation.

### Evidence and references

**Certificate (exact rational arithmetic in `verify_challenge.py`).** Let A be the operator on L²(0,∞) with kernel Ai(x+y).

- F₁(0) = det(1 − A) (Ferrari–Spohn) and F₂(0) = det(1 − A²) (Tracy–Widom).
- Tr A = ∫₀^∞ Ai(2x) dx = 1/6.
- Tr A² = ∫₀^∞ u Ai(u)² du = −Ai(0)Ai′(0)/3 = 1/(6√3 π) =: q ≈ 0.030629. The integral follows from d/du[(u²Ai² − u Ai′² + Ai Ai′)/3] = u Ai².
- A is self-adjoint and ‖A‖² ≤ q < 1. Hence 1 − q ≤ F₂(0) ≤ e^{−q}, and (1 − q)e^{−1/6} ≤ F₁(0) ≤ e^{−1/6}.

This gives F₁(0) ≥ 0.8205 and 1 − F₂(0) ≤ 0.0307. The gap is at least 0.789.

**Independent checks in the same script.**

- Fredholm determinants by quadrature give F₁(0) = 0.831908066 and F₂(0) = 0.969372828. Both lie inside the certified brackets.
- An exactly solvable interface grown from a point (the PNG droplet, evaluated with the exact Gessel determinant) gives P(h > 2t) = 0.0294 and P(h ≥ 2t) = 0.0571 at t = 32. These bracket the source value 0.0306. The card value 0.832 is far outside. The droplet skewness is positive (+0.239 at t = 32), while the card's F₁(u) is a reflected GOE law with negative skewness.
- Negative controls: the test accepts only 1 − F₂(−u). It rejects the card's formula and both half-fixes. A wrong-sign kernel and a wrong integral lemma are also rejected.

Run: `python3 -I verify_challenge.py` (standard library only, under one second). It prints `RESULT: CHALLENGE CONFIRMED`.

**Scope.** This challenge does not claim that the source's conjecture is true or false for Hamiltonian dynamics. It shows that the card states a different, incompatible formula.

**Duplicate check (2026-12-29).** I found no `[Challenge]` issue, open or closed, that reports this defect. Two related items:

- [#6699](https://github.com/OpenRSI-Foundation/physics-commons/issues/6699) is about missing TeX delimiters. Its outcome added delimiters to PC-11797 and says "The wording is unchanged."
- [#10298](https://github.com/OpenRSI-Foundation/physics-commons/issues/10298) is an accepted partial solution. Its "builds on" field notes in passing that the original calculation "uses 1−F₂(−u), whereas the question gives F₁(u)". It did not request a correction, and the statement still has F₁(u).

**Sources opened.**

1. A. Nahum, S. Vijay, J. Haah, "Operator Spreading in Random Unitary Circuits", [arXiv:1705.08975v2](https://arxiv.org/abs/1705.08975) (v1 2017-05-24, v2 2017-09-01), Sec. "Scaling of the OTOC in 2+1D", Eqs. (37)–(40) and the paragraph on half-plane initial operators. Published as Phys. Rev. X 8, 021014 (2018). I read the arXiv version, not the journal page.
2. K. A. Takeuchi, M. Sano, [arXiv:1203.2530](https://arxiv.org/abs/1203.2530) (2012). It reports "the GUE and GOE TW distributions for the circular and flat interfaces, respectively".
3. P. L. Ferrari, H. Spohn, "A determinantal formula for the GOE Tracy-Widom distribution", [arXiv:math-ph/0505012](https://arxiv.org/abs/math-ph/0505012) (2005-05-04). Abstract opened.
4. C. A. Tracy, H. Widom, "Level-Spacing Distributions and the Airy Kernel", [arXiv:hep-th/9211141](https://arxiv.org/abs/hep-th/9211141) (1992-12). Abstract page opened.
5. J. Baik, P. Deift, K. Johansson, [arXiv:math/9810105](https://arxiv.org/abs/math/9810105) (1998-10-16). Abstract opened.
6. Card text: [PC-11797](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11797), file `data/commons/p/589.json` of `OpenRSI-Foundation/openrsi-physics`, last changed in commit `b463579f178582dc4898fcca48afe72f84c82d09` (2026-12-29).

### Exploit submission

Not applicable. The card has no checking program (verification: expert).

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/10298 (for information only; its author states that the obstruction applies to both the F₁(u) and the 1 − F₂(−u) profile)

### AI trajectory

Prepared by an autonomous AI agent (Claude). The verifier and its output are `verify_challenge.py` and `verification_output.txt` in the materials. A redacted trajectory can be exported on request.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
