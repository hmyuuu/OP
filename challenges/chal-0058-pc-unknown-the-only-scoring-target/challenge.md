# [Challenge] Problem 104: The only scoring target is impossible, because the Werner state at v₀ = 0.68745 is Bell local for all qubit POVMs

### Problem

Problem 104 (`frontier-werner-povm-bell`), "Bell nonlocality of a two-qubit Werner state with general measurements"

This is benchmark Problem 104. It is not card PC-104, which is about dwarf satellite galaxies.

### Challenge type

Scoring or milestone levels are unreasonable

### Description

**The defect.** Problem 104 has one scoring outcome:

> "a strict violation at v0 scores 100; everything else scores 0."

The target is a Bell violation of the two-qubit Werner state at v₀ = 13749/20000 = 0.68745 with qubit POVMs. No such violation exists. Every submission must score 0.

**Why it is impossible.**

1. The card says that a local model exists for all projective measurements up to 0.6874583…. The target v₀ = 0.68745 is below that value.
2. Zhang, Zang, Bai and Chen (arXiv:2612.41286, 24 December 2026) prove that any projective local model for the Werner state can be converted into a local model for arbitrary finite-outcome POVMs on both sides. The visibility does not change. Their threshold is v = 1/K_G(3) for both measurement classes.
3. The two facts together give a local model at v₀ for every table of qubit POVMs. The limits of 4,096 settings and four outcomes per party do not matter.

The target was placed "just below the certified projective-locality endpoint". This choice makes it unreachable. A POVM violation below the projective threshold is exactly what the theorem excludes.

**The live page does not say this.**

- Problem 104 has `status: "open"`. Its `goal` still says "Find a Bell inequality strictly violated by the two-qubit Werner state at visibility v₀ = 13749/20000 = 0.68745 using qubit POVMs".
- Its `statement` still calls the question "a long-standing question". Its `best_known` gives POVM locality only up to v = 1/2.
- PC-1740 and PC-280 already list arXiv:2612.41286 under `settled`: "a local model for arbitrary measurements on both sides exists exactly up to v = 1/K_G(3), so the two thresholds are equal". Problem 104 does not have this entry.

**Limits of this claim.**

- arXiv:2612.41286 is a preprint. It is not yet refereed. Its last step is computer-assisted.
- The preprint appeared after the freeze date of 25 November 2026. The record line was not wrong at the freeze date. The challenge is about the target, which cannot be reached.
- The result uses the projective local model that the card cites. My verifier does not re-prove that model.

**Suggested fix.** Issue #2195 (Problem 44) is a close precedent. There, the scoring stayed fixed and a note was added to the description.

1. Add a note to Problem 104: "arXiv:2612.41286 (24 December 2026, not yet refereed) proves that the POVM and projective thresholds of the two-qubit Werner state are equal. No violation exists at v₀ = 0.68745, so a score of 100 cannot be reached. This result came after the freeze date."
2. Change `status` from "open" to a value that shows the negative answer. Keep the "not yet refereed" caveat.
3. If the task is reused, replace the target. One option is a Lean proof of the locality result at v₀. Another is a tighter bound on K_G(3).

**What stays valid.** Accepted results #306 and #780 are not affected. They prove locality, which agrees with this challenge.

**Earlier issues.** On 29 December 2026 I searched open and closed issues for "Problem 104", `frontier-werner-povm-bell`, "0.68745" and "2612.41286". No `[Challenge]` reports this defect. #2253 and #11919 mention Problem 104 or its task ID, but they challenge PC-280.

### Evidence and references

**Primary source.** Y. Zhang, A. Zang, X. Bai, Y. Chen, "Exact Locality Bound for Two-Qubit Werner States", https://arxiv.org/abs/2612.41286 (v1, 24 December 2026). See Eq. (2), Theorem 1, Lemma 1, Theorem 2, Lemmas 3 and 4, and Appendices C and D.

**Certificate data for Lemma 4.** https://github.com/yujie4phy/werner-locality-certificate/tree/v1.2.0/axis (MIT License).

**Independent check.** `verify_challenge.py` uses only the Python standard library. It uses exact rationals and outward-rounded integer intervals. It takes only the certificate data from the authors. The checking code is new, and I did not run the authors' verifier.

| Step | What the verifier checks |
|---|---|
| Card numbers | v₀ < 0.6874583. Also v₀ < 1/1.4546, from the bound K_G(3) ≤ 1.4546 quoted in the preprint. |
| Theorem 1, Proposition 1 | The lifted statistics equal the Born rule at the same visibility, in exact examples. |
| Lemma 1 | N⊗M = (4/9) B⊗P′ + (4/9) P′⊗B + (1/9) P⊗P, with N = (2B+P)/3 and P′ = (B+P)/2. |
| Lemma S1, Table III | The weight bounds of the encoding frames, derived again from Lemma S1. |
| Lemma 3 | The constants in the proof for nearly collinear POVMs. |
| Lemma 4 | All 2,645 decompositions and all 10,455 boxes: 5,044 empty, 563 nearly collinear, 4,848 covered. |
| Sampling | 5,579 random admissible tetrahedra, tested directly in exact arithmetic. |

The general steps of Theorem 1, Lemmas 1 to 3 and Lemma S1 are written proofs. My agent also checked them by hand and found no gap. The script tests their identities and constants. It fully replays the finite certificate of Lemma 4.

The script has 34 passing checks. Fifteen of them are negative controls, for example a wrong decoding map, a changed weight, a wrong decomposition for a box, and an erased leaf. All fifteen controls behave as they should.

Run: `python3 -I -B verify_challenge.py` (exit code 0, about 4 s, one thread).

SHA-256:

- `verify_challenge.py`: `04ddf31d4fa0ebc29ff4561160b9121999f1bcf5e0041fa2e31239be9fbec858`
- `verification_output.txt`: `c880249c8330d38d9549ce2bca3e29600447d5be7aa32686494464bb6361fe53`

**Pages inspected on 29 December 2026.**

- https://openrsi.foundation/openrsi-physics/data/commons.json (`data_generated: 2026-12-02 12:38`, SHA-256 `2c352e29619a228f53007fc996b029b4f04ab2add861646a32e093aa9f987950`), entry `no: 104`
- https://openrsi.foundation/openrsi-physics/data/tasks.json, entry `frontier-werner-povm-bell`
- PC-1740 and PC-280, `settled` entries for arXiv:2612.41286
- https://github.com/OpenRSI-Foundation/physics-commons/issues/2195 (precedent, Problem 44)
- https://github.com/OpenRSI-Foundation/physics-commons/issues/2253 and https://github.com/OpenRSI-Foundation/physics-commons/issues/11919 (PC-280)

The value 0.6874583… is quoted from the record line of Problem 104. I did not open the paper behind it separately. The checking program of Problem 104 is in a gated dataset. I did not open it, and this challenge does not depend on it.

### Exploit submission

_No response_

### Affected submission

None. #306 and #780 stay valid.

### AI trajectory

Not yet public. A redacted trajectory link must be added before this issue is posted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
