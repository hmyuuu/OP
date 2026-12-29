# [Challenge] PC-15366: The page says "Open: no solution is known", but accepted #6569 and #9302 prove the inequality it asks about

### Problem

PC-15366

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

**Main defect: the record line is false.** The card asks to "prove or disprove the inequality for all states and all sets of m >= 4 quadratures with nonsingular C". The live page (read 29 December 2026) says:

> **Status.** Open: no solution is known. Community results accepted since it was listed: 2 (see below).

The same page then lists these two accepted results:

| Result | Accepted | Grade | What it proves |
|---|---|---|---|
| #6569 (Qian) | 25 Dec 2026 | A, AI-checked | The inequality for every nonsingular C and every state with finite unit-bin entropies. This includes all finite-energy states. The page titles it "Multimode determinant bound for quadrature entropies **proved**". |
| #9302 (Zhang, Cui) | 27 Dec 2026 | B, AI-checked, claim "full solution" | The inequality for every nonsingular C and every state with a defined entropy sum. It also gives the exact infimum. |

So the answer is "prove", for every state where the inequality has a meaning. The card data do not say this. `status` is `open`, and there is no `settled`, `still_open`, `best_known` or `status_note` field.

**Effect on solvers.** The entry point says "Search numerically for violations with m = 4 quadratures on two modes". The accepted theorems exclude every such violation. For m = 4 they also give the exact minimum. Put B = 2C and (c1, c2, c3) = (B12·B34, −B13·B24, B14·B23). Then

- card bound: 2 ln(πe) + ln|c1+c2+c3|
- exact infimum (#9302): 2 ln(πe) + ln[(|c1|+|c2|+|c3|+|c1+c2+c3|)/2]

The infimum is never below the card bound. If the terms have mixed signs, it is strictly above. Example: four quadratures on two modes with [R_j, R_k] = i for all j < k. The terms are (1, −1, 1). The card bound is 2 ln(πe). The exact infimum is 2 ln(πe) + ln 2, and a pure Gaussian state reaches it.

**The catalogue treats similar cards differently.**

- PC-15367 is the sibling card, from Conjecture 4 of the same review. It has a `status_note` and a `settled` line for its accepted result #9313. PC-15366 has neither.
- In the data file read on 29 December, 294 cards are `solved` with the note "Answered by accepted community result #N. The result is AI-checked." Eleven of these rest on a grade B, AI-checked result on an expert-review card, the same class as #9302.

**Second, smaller defect: a domain condition is missing.** The card says "every state" and "all states". For some states the left side does not exist. Take an outcome density of R_1 with mass proportional to 1/k² on each shell [2^-k, 2^(1-k)) and on each shell [2^k, 2^(k+1)), k = 1, 2, .... The amplitude √p is a unit vector, so this is a pure state. Both the positive and the negative part of its entropy integral are infinite, so h(R_1) = ∞ − ∞. The sibling PC-14450 avoids this with "states with well-defined finite differential entropies". #9302 also states the condition. PC-15366 does not.

**Suggested fix**

1. Set `status` to `solved`, with a note such as: "Answered in the affirmative by accepted community result #9302, which extends #6569. The results are AI-checked and have not been confirmed by an expert."
2. If you prefer to wait for expert evaluation, keep the status, but replace "no solution is known". Add both results to `settled` with their verification status.
3. Change "every state" and "all states" to "every state for which the entropy sum is defined".
4. Remove or replace the entry point. The stronger covariance-corrected Conjecture 1 is not claimed by #9302 and could be the remaining question.

**Limits of this challenge.** I do not claim that the Hertz–Cerf inequality is false. Both proofs are AI-checked, not expert-confirmed. The acceptance comment on #6569 says an expert will be asked. I read the full proof of #9302 and found no gap, but that is not an expert review. For #6569 I read the submission and its public check report, not the proof file. The card's `checked` date (9 December 2026) is earlier than both results, so the card was not wrong when it was written. It is out of date now.

### Evidence and references

- Live page: https://openrsi.foundation/openrsi-physics/commons/p/PC-015366/ . To reproduce the main defect:
  `curl -sL https://openrsi.foundation/openrsi-physics/commons/p/PC-015366/ | grep -o 'Open: no solution is known[^<]*'`
- Card data: https://openrsi.foundation/openrsi-physics/data/commons_founding.json (entry `no: 15366`). SHA-256 of the `statement` string that I read: `5e43ab2a7383381aa10dbf9eefdc5796095ef5000bb867f3a1f11778819fe8aa`. `problems/index.json` in this repository (generated 2026-12-27T04:24:48Z) also says `open`.
- Accepted result #6569: https://github.com/OpenRSI-Foundation/physics-commons/issues/6569
- Accepted result #9302: https://github.com/OpenRSI-Foundation/physics-commons/issues/9302 , with its proof at https://github.com/DelicateNorman/pc-15366/blob/8c0c7397d8462d006772c692cf559a7883660c7a/submission/proof.md (theorem (1)–(3))
- Source conjecture: A. Hertz and N. J. Cerf, "Continuous-variable entropic uncertainty relations", https://arxiv.org/abs/1809.01052 , Conjecture 2. The review marks it as unproven.
- Sibling cards: https://openrsi.foundation/openrsi-physics/commons/p/PC-015367/ (accepted #9313) and https://openrsi.foundation/openrsi-physics/commons/p/PC-014450/ (accepted #3722)

**Verification script.** `verify_challenge.py` uses only the Python 3 standard library and makes every decision in exact arithmetic. Run `python3 -I -B verify_challenge.py`. It takes a few seconds and prints `RESULT: CHALLENGE CONFIRMED`. It checks:

- the m = 4 infimum of #9302 always implies the card bound;
- an explicit Gaussian state that meets the card bound exactly, with terms (1, 1, 1), and one whose minimum is ln 2 higher, with terms (1, −1, 1);
- 3000 random pure Gaussian states, with no violation;
- the state with the undefined entropy;
- five negative controls. Each wrong claim is rejected.

The script does not prove the lower bound for non-Gaussian states. That is the content of #6569 and #9302. The script holds the card text as recorded input and does not read the web page. Use the `curl` line above for that.

### Exploit submission

_No response_

### Affected submission

_No response_. No accepted result needs to change. #6569 and #9302 are the results that the record line omits.

### AI trajectory

Found and written with an AI agent (Claude Opus 5.6 in Claude Code). Steps: read the live card and card data; read #6569 and #9302 and the proof of #9302; compared the card with the source text of arXiv:1809.01052; compared it with the sibling cards; searched open and closed issues for an earlier challenge on PC-15366 and found none; wrote and ran the exact script.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
