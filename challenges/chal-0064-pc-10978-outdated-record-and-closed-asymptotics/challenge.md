# [Challenge] PC-10978: The statement says no general upper bound on c_2(d) is known, but two accepted results on the same card prove one and close the asymptotic questions

### Problem

PC-10978

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

This report concerns the record text, the target and the first step of the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-010978/) (checked 29 Dec 2026). It does not dispute the two accepted results. The exact value of $c_2(d)$ at fixed $d$ stays open.

**Defect 1. The record sentence is false.** The statement says:

> No explicit upper bound valid for general d is known.

- #6933 (accepted 25 Dec 2026) proves $c_2(d)\le 1-\frac{3q-r}{64(d-1)}\le\frac{255}{256}$ for every $d=3q+r\ge3$, with $0\le r<3$.
- #10048 (accepted 27 Dec 2026) proves $c_2(d)\le\frac{39}{40}$ for every $d\ge3$. It also gives smaller bounds for large $d$, for example $c_2(d)<0.76$ for $d\ge53000$.
- The attached script checks both uniform bounds again, in exact arithmetic.

**Defect 2. The target is already met.** The statement asks the solver to:

> determine c_2(d) for d >= 3, or at least prove explicit d-dependent or uniform upper bounds on it.

- #6933 and #10048 both meet the "or at least" option.
- The option sets no value to beat. A weaker bound, such as $c_2(d)\le\frac{999}{1000}$, also meets the text.

**Defect 3. The "in particular" questions are closed.** The statement asks whether $c_2(d)$ "stays bounded away from 1 uniformly in d". It also asks for the lim inf and the lim sup.

- Either uniform bound answers the first question. The answer is yes.
- #10048 reports $\lim_{d\to\infty}c_2(d)=6-4\sqrt2\approx0.3431$. This gives the lim inf and the lim sup together.
- The card's own "Already settled" list contains this limit. The page therefore contradicts itself.

**Defect 4. The first step repeats finished work.** The card suggests:

> Derive an analytic witness giving an explicit upper bound for symmetric or uniformly random rank-one measurements in general dimension.

- #6933 uses a symmetric frame for its finite bound. It uses a random frame for its asymptotic bound.
- #10048 also uses symmetric frames and random frames.

**Defect 5. The lower bound is old.** "Known facts" gives $c_2(d)\ge\frac18$. Better bounds are recorded:

- The settled list gives $c_2(d)\ge\frac14$ for every $d\ge3$. #3275 (PC-3662, accepted 19 Dec 2026) also implies this. It proves success probability at least $\frac14$, and the card's own argument turns success probability into visibility.
- At small $d$, the sibling cards give more. A simulation without an ancilla is also a simulation with one ancillary qubit. So #1267 (PC-90053, accepted 16 Dec 2026) implies $c_2(4)\ge\frac{307}{500}$. A public note cited on PC-90047 implies $c_2(3)\ge\frac{141}{200}$.

**Best defense.** The sentence in Defect 1 was correct for the source paper. Brinster et al. (v2, 8 Jul 2026) say that generic upper bounds with a qubit ancilla are not known. The card was last checked on 14 Dec 2026, before both results. The settled list now shows the newer facts, and the status is "partial progress". But the catalogue file says "The full problem statement is authoritative." A solver who follows the statement will repeat #6933. The same type of conflict was upheld in #1377 (PC-307) and #2096 (PC-5220).

**Requested repair.** Keep the definitions, both results and their credit. Change these parts:

1. Replace the sentence in Defect 1 with: "For every d >= 3, 1/4 <= c_2(d) <= 39/40, and c_2(d) -> 6 - 4 sqrt(2) as d -> infinity (#10048, which sharpens #6933; both AI-checked)."
2. Replace the text from "Problem:" up to "as d -> infinity." with: "Problem: determine c_2(d) for one or more fixed d >= 3, or improve the best recorded lower or upper bound at a stated d. For d = 3 and d = 4 the upper bounds are 0.9519 and 0.9652. Lower bounds without an ancilla (PC-90047, PC-90053) also apply. For large d, see the table in #10048."
3. Replace the first step with: "Find a witness that gives c_2(3) < 0.9519."
4. Replace 1/8 with 1/4 as the uniform lower bound. Keep 1/8 as the earlier result of Kotowski and Oszmaniec.

### Evidence and references

**Independent check.** `verify_challenge.py` uses only the Python standard library and exact arithmetic. It passes 33 checks, including 8 negative controls. Command: `python3 -I -B verify_challenge.py`.

The method follows the two accepted proofs. The code is separate.

1. A branch is a projective measurement on $\mathbb C^d\otimes\mathbb C^2$. At most $2d$ of its labels have a nonzero effect.
2. Split $\mathbb C^d$ into orthogonal blocks. In a block of dimension $k$, use $k^2$ unit vectors $g_i$ with projectors $P_i$ and $\sum_iP_i=kI$. The target effects are $P_i/k$. In a block of dimension 1, use one projector.
3. The score of a branch with effects $F_i$ is $S=\sum_i\langle g_i,F_ig_i\rangle$. The target has score $d$. White noise has score 1.
4. By the Cauchy–Schwarz inequality and trace-norm duality, the score $R$ of one block obeys the next bound. Here $p_i$ is the share of label $i$ in $R$.

```math
R\le\Bigl(\mathrm{Tr}\sqrt{B}\Bigr)^2,\qquad B=\sum_i p_iP_i .
```

5. **Bound 255/256.** Use $q$ blocks with $k=3$ and $r$ blocks of dimension 1. All distinct squared overlaps in a $k=3$ block are $\frac14$. With $l$ active labels, the block loses at least $\frac{9-l}{8l}\ge\frac{9-l}{64}$. A branch misses at least $3q-r$ labels, so $td+1-t\le d-\frac{3q-r}{64}$.
6. **Bound 39/40.** Use blocks with $k=3$ and $k=4$. The script checks that each Gram matrix is at least $\frac34I$. It then checks that a block with $l$ active labels loses at least $\frac{k}{40}+\frac{2k-l}{30}$. The sum over blocks gives $(d-1)(1-t)\ge\frac{d}{40}$. The case $d=5$ uses one block with $k=4$ and one block of dimension 1.

The negative controls show that the check is sensitive. For example, the argument gives no bound if a branch can use $3d$ labels. It also gives no bound for the four-label qubit measurement at $d=2$, where the card correctly says $t_2=1$.

**Limits of this check.**

- The script checks the finite identities and inequalities. Steps 1 to 4 are written arguments, which I checked by hand.
- I read the proof of $c_2(d)\ge\frac14$ in #10048 and found no error. The script does not check it.
- I did not verify the proofs of #3275, #1267 or the note with $\frac{141}{200}$. Only Defect 5 uses them.
- I did not verify the proof of the limit $6-4\sqrt2$ or the large-$d$ table. I cite them at the card's own level, "AI-checked". Defects 1, 2 and 4, and the first question in Defect 3, do not depend on them.
- The bound 39/40 does not improve the card's values at $d=3$ and $d=4$. It is new for $d\ge5$.

**Sources opened**

- [Card page at commit `a1b1567`](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a1b1567586e22725ed3a66ce33e06a33172e064d/commons/p/PC-010978/index.html), and [`commons_founding.json`](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), downloaded 29 Dec 2026. The quote "The full problem statement is authoritative." is from its `about` field.
- [#6933](https://github.com/OpenRSI-Foundation/physics-commons/issues/6933), Q. Qian, opened 24 Dec 2026, [accepted 25 Dec 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/6933#issuecomment-8052237790). [proof.md](https://github.com/QingyunQian/OpenProblemHunter/blob/b1340f48cf7cfcfa2111831e646739193081c607/problems/PC-010978-result/proof.md) §§1–4.
- [#10048](https://github.com/OpenRSI-Foundation/physics-commons/issues/10048), B. Chen, opened and [accepted 27 Dec 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/10048#issuecomment-8118962365). [EFFECTIVE.md](https://github.com/bochencs/pc10978-one-ancilla-qubit-projective-simulation-threshold/blob/aff0b9b8caf392baf8280bfa7cee44dc47255b32/EFFECTIVE.md) §§1–2, [BOUNDS.md](https://github.com/bochencs/pc10978-one-ancilla-qubit-projective-simulation-threshold/blob/aff0b9b8caf392baf8280bfa7cee44dc47255b32/BOUNDS.md) §1, and the opening sections of [EXACT.md](https://github.com/bochencs/pc10978-one-ancilla-qubit-projective-simulation-threshold/blob/aff0b9b8caf392baf8280bfa7cee44dc47255b32/EXACT.md).
- Brinster et al., "Robust certification of non-projective measurements: theory and experiment", [arXiv:2511.04446v2](https://arxiv.org/abs/2511.04446), 8 Jul 2026. Table II gives 0.9519 and 0.9652. The text next to Table II gives the 1/8 bound and says that generic upper bounds are not known.
- Kotowski and Oszmaniec, "Pretty-good simulation of all quantum measurements by projective measurements", [arXiv:2501.09339v1](https://arxiv.org/abs/2501.09339), 16 Jan 2025. It gives the success probability 1/8 with one auxiliary qubit.
- [#3275](https://github.com/OpenRSI-Foundation/physics-commons/issues/3275), opened 18 Dec 2026, accepted 19 Dec 2026, and [#1267](https://github.com/OpenRSI-Foundation/physics-commons/issues/1267), opened and accepted 16 Dec 2026. I read the issue pages only.
- "Unrestricted projective simulation in dimensions three and four", [Result.md at commit `ed298cb`](https://github.com/sparklesviii23/solved-conjectures/blob/ed298cb7801d7264a9007f155f26668b4d3e2622/research/hesse-n22/workspace/try/free-mass-cover/Result.md). It states $\frac{141}{200}\le v_3$ and $\frac35\le v_4$. The file shows no date.
- Precedents, both upheld: [#1377](https://github.com/OpenRSI-Foundation/physics-commons/issues/1377#issuecomment-7793823674) and [#2096](https://github.com/OpenRSI-Foundation/physics-commons/issues/2096).

No `[Challenge]` issue for PC-10978, open or closed, was found on 29 Dec 2026.

### Exploit submission

None. This card has no checking program.

### Affected submission

None is disputed. #6933 and #10048 are the accepted results that the statement does not reflect.

### AI trajectory

- **Harness and model:** Claude Code (`claude-opus-5-6`) did the card audit, the source checks, the verifier and this draft.
- **Materials:** `challenge.md`, `verify_challenge.py` and `verification_output.txt`.
- The redacted session trace is not published yet. Add its link here before submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
