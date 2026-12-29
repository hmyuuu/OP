# [Challenge] PC-2182: a bounded-below H does not give eps_E * eps_T >= c * hbar; the posing source already says so, and a finite energy band gives product 0

### Problem

PC-2182

### Challenge type

Statement is ambiguous or differs from its source

### Description

**The defect.** The card lets H be any Hamiltonian that is bounded below. It lets F be any covariant event-time POVM on the real line. It then asks as open: "does a state-independent trade-off eps_E * eps_T >= c * hbar with c > 0 hold, what is the optimal constant, and is it attained by covariant Arthurs-Kelly-type two-pointer couplings". The `still_open` field repeats this sentence.

Two things are wrong.

1. **The statement drops a condition that its source states.** The card names Busch, quant-ph/0105049, as the source that posed the problem. Conclusion (4) of that paper says: "An observable-time energy uncertainty relation, with a constant positive lower bound for the product of inaccuracies, is not universally valid but will hold in specific cases, depending on the structure of the Hamiltonian and the time domain." The card gives no condition on the structure of H. It also does not list this conclusion under `settled`.
2. **A needed condition is missing.** "Bounded below" admits Hamiltonians that are also bounded above. For these, the answer is trivial. The product is exactly 0, and one simple apparatus attains it. The time target is sharp, normalized, covariant, and defined on all of R.

**Counterexample.**

- Let H be multiplication by E on L^2([0, W]), with W finite.
- Let F(dt) = |t><t| dt / (2 pi hbar), with <E|t> = exp(iEt/hbar). Plancherel's theorem gives F(R) = I. The kernel phases give U_h F(Z) U_h^-1 = F(Z - h), with U_h = exp(-iHh/hbar). This is the covariance rule in Busch, Eq. (3.45).
- Apparatus: measure F exactly. Always write W/2 as the energy reading. The joint POVM is M(dE, dt) = delta_{W/2}(dE) F(dt).
- Time error: M_T = F, so eps_T = 0.
- Energy error: the output law is a point mass, so there is only one coupling. Hence W_2^2 = integral of (E - W/2)^2 over the energy law of the state. This is at most W^2/4, because W^2/4 - (E - W/2)^2 = E(W - E) >= 0. States concentrated at a band edge approach W^2/4. So eps_E = W/2, which is finite.
- Product: eps_E * eps_T = 0. No c > 0 exists.

The repair "require eps_T > 0" does not help. Add noise +eta or -eta to the time reading, each with probability 1/2. Then eps_T <= eta and the product is at most eta * W/2. This goes to 0 with eta.

**This case is physical.** A particle on a lattice with H = 2J(1 - cos k) has a finite band of width 4J. The fixed reading 2J gives eps_E = 2J.

**What is not affected.**

- The free particle with Kijowski's POVM is not affected. Its energy spectrum has no upper edge, so a fixed energy reading has infinite worst-case error.
- The state relation Delta T * Delta H >= hbar/2, Busch Eq. (3.47), is not affected. It concerns the spreads of one state, not the errors of a joint measurement.
- The request to determine the set of attainable pairs for a given (H, F) is still meaningful. One can read the "in particular" question separately for each pair (H, F). The card does not say this. It asks for "the optimal constant", and it tests attainment with one free-particle model.

**Overlap with listed results.** The absence of a universal constant is already public. Issue #2998 (Qingyun Qian) obtains an attained zero product with a Gaussian-smeared time target on the unbounded half-line Hamiltonian. Issue #4432 (Bo Chen) gives criteria on F for a positive constant. This challenge claims no new solution. It reports that the statement is still wrong as written. It also adds a different failure: here F is not smeared, and the cause is the upper band edge. A repair that only asks for a sharp time target would therefore not be enough.

**Proposed fix.**

1. Replace the "in particular" question, here and in `still_open`, with: "For which pairs (H, F) does eps_E * eps_T >= c(H, F) * hbar hold with c(H, F) > 0? For the free particle on a line with Kijowski's POVM, what is the optimal constant, and does the model of Baute, Egusquiza, Muga and Sala Mayato attain it?"
2. State that c(H, F) = 0 whenever H is bounded, because a fixed energy reading then has finite error.
3. Add Busch's Conclusion (4) to `settled`.
4. Check the listed results #2998 and #4432 against the new wording.

### Evidence and references

Sources opened for this report:

1. P. Busch, "The Time-Energy Uncertainty Relation", arXiv:quant-ph/0105049 (v1 11 May 2001, v3 12 January 2007), DOI 10.1007/978-3-540-73473-4_3. This is the posing source on the card. Used here: Eq. (3.45), covariance; Eq. (3.47), state relation; Sec. 3.7, Conclusion (4), quoted above. https://arxiv.org/abs/quant-ph/0105049
2. P. Busch, J. Kiukas, R. F. Werner, "Sharp uncertainty relations for number and angle", arXiv:1604.00566 (2 April 2016, v2 30 March 2018). Near Eq. (4), on preparation uncertainty regions: "if one of the observables considered can take discrete values, the set will reach an axis, making every state-independent lower bound on the product trivial." This is the same type of failure for a related pair. It is an analogy, not a proof for this card. https://arxiv.org/abs/1604.00566
3. P. Busch, P. Lahti, R. F. Werner, "Measurement uncertainty relations", arXiv:1312.4392 (16 December 2013), DOI 10.1063/1.4871444. This defines the worst-case Wasserstein error that the card uses. https://arxiv.org/abs/1312.4392
4. A. D. Baute, I. L. Egusquiza, J. G. Muga, R. Sala Mayato, arXiv:quant-ph/9911088 (19 November 1999), DOI 10.1103/PhysRevA.61.052111. This is the free-particle model that the card names. https://arxiv.org/abs/quant-ph/9911088
5. Physics Commons issues #2998, #3340 and #4432, for the overlap stated above.

Computation: `verify_challenge.py` (Python 3, standard library only). Run `python3 -I -B verify_challenge.py`. It uses exact rational arithmetic and a rational enclosure of pi. It passes 24 checks, including 7 negative controls, and ends with `RESULT: CHALLENGE CONFIRMED`. The exact output is in `verification_output.txt`.

- Checks 1-8: normalization of F on the span of 1, E, E^2 (exact identity, plus a certified time integral over |t| <= 200 with a tail bound), and covariance. Normalization on the full space is Plancherel's theorem.
- Checks 9-13: marginals of M, the bound eps_E <= W/2, and states that approach it.
- Checks 14-17: product 0, the noisy variant, units, and the lattice band.
- Checks 18-24, negative controls: two wrong prefactors for F fail normalization. The claim eps_E <= W/3 fails. No other fixed reading beats W/2. The fixed energy reading fails on an unbounded half-line. A fixed time reading fails. The state relation (3.47) still holds in a test state.

### Exploit submission

_No response_

### Affected submission

#2998 and #4432 (listed results to check again after the statement is fixed; no error is claimed in either)

### AI trajectory

Autonomous AI run (Claude Code). The redacted trajectory is not attached yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
