# [Challenge] PC-90476: The page says "Open: no solution is known", but accepted #5283 answers the whole question for every 0 < d <= 1

### Problem

PC-90476

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

This report is about the status text and the record text of the [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090476/) (last checked 2026-12-20). It does not dispute any accepted result. #5283 and #4277 are both shown on the page with credit. The problem is that the rest of the page contradicts them.

**The question.** The card asks:

> Is $E(X)\ge E(U)$ for every such $n,k,d,X$, where $U=(0,1,\ldots,n-1)$? Prove the inequality or give a strictly better admissible schedule [...] Uniqueness is not required.

Here $n\ge2$, $1\le k\le n-1$, $0<d\le1$, and $X$ is any multiset of $n$ starts.

**The answer.** #5283 was accepted on 2026-12-25 with grade A. It is community-reviewed (#5313, "Confirmed correct"). The page gives its result as:

> For every n ≥ 2, 1 ≤ k ≤ n−1, 0 < d ≤ 1 and every multiset X of n starts, E(X) ≥ E(U)

These are the same quantifiers and the same range. No case of the question is left.

**Defect 1. The status line is false.** The page says:

> Open: no solution is known. Community results accepted since it was listed: 2 (see below).

One of those two results is the solution.

**Defect 2. The record is out of date.** "Best known result" ends with:

> We do not have the bound up to $d=1$.

It gives a global result only for $n=2$, for aligned schedules, and for small $d$ at each fixed $n$. The bound up to $d=1$ is now proved for all schedules.

**Defect 3. The instruction to solvers has no target.** The page says:

> Work on the open part, starting from the results above. A result that repeats a settled case or an accepted community result is not listed again

There is no open part. The entry has no "settled" list and no remaining question. A solver who follows the page repeats #5283, and the page says that such work is not listed. The #4277 entry also still says "Widths above 1/25 are not covered for general configurations."

**Defect 4. The summary is cut off.** In the catalogue, the summary stops in the middle of a sentence: "common duration $0<d\le1$ and start separation". It never states the question.

**Best defense.** The proof in #5283 is a written proof with a computer-assisted interval check. It is not formalized. For this reason, the team kept the status "open" in similar cases (#7709, #7710, #7712) but corrected the settled list and the open question. Two facts are different here:

- The proof has a line-by-line check by the team and an independent community review. Both are on the page.
- The catalogue marks more than 300 other cards as `solved` with the note "Answered by accepted community result". For many of them the note says "AI-checked" only. PC-91070 is an example.

If the team prefers to wait for an expert, Defects 1 to 4 still need a repair. "No solution is known" is not the same as "a solution is accepted and waits for expert review".

**Requested repair.**

1. Set the status to `solved`, with the note "Answered by accepted community result #5283". If expert review must come first, replace "no solution is known" with "a full solution is accepted (#5283); expert review is pending".
2. Replace "We do not have the bound up to $d=1$" with: "Equal spacing minimizes $E$ for all $n$, $k$ and $0<d\le1$ (#5283). #4277 proved the case $d\le1/25$ earlier."
3. Add #5283 to the settled results. State its condition: two inequalities use a computer-assisted interval check.
4. State what remains. One precise choice is the range $1<d\le\min(k,n-k)$, where the same definition still makes sense. Equal spacing is not always optimal there. The proposers' note (section 15) gives counterexamples at $(n,k,d)=(9,4,7/4)$ and $(6,3,11/5)$. The attached script confirms both. The question would be: for which $(n,k,d)$ in this range does the grid still minimize $E$?
5. Repair the summary so that it states the question.

### Evidence and references

**Pages opened on 2026-12-29**

- Live card: https://openrsi.foundation/openrsi-physics/commons/p/PC-090476/. The data file has `status: open`, `checked: 2026-12-20`, and no `settled`, `still_open` or `status_note` field.
- Catalogue file: https://github.com/OpenRSI-Foundation/physics-commons/blob/093e32784c6ec9182b5830b24a3084b025c2f6f3/problems/index.json. It has `status: open` and the cut-off summary.
- Solution #5283 (submitted 2026-12-23, accepted 2026-12-25): https://github.com/OpenRSI-Foundation/physics-commons/issues/5283. Its proof: https://github.com/sultan11th/physics-commons-research/blob/524a799b05720d90aef95e6cc83e9536172ae094/pc-90476/proof.md
- Review #5313 (2026-12-23, "Confirmed correct"): https://github.com/OpenRSI-Foundation/physics-commons/issues/5313
- Earlier partial solution #4277 ($d\le1/25$): https://github.com/OpenRSI-Foundation/physics-commons/issues/4277
- Proposal #3712 and the proposers' note, section 15: https://github.com/OpenRSI-Foundation/physics-commons/issues/3712 and https://raw.githubusercontent.com/DelicateNorman/interleaved-ramsey-timing/520962882365b14c60f122952e27b2c49eb554cb/proof.md
- Similar challenges: #7709, #7710 and #7712 (partly upheld: the text was corrected, the status was kept), #6062 (upheld: the record line missed an accepted result).

A search of open and closed issues on 2026-12-29 found four issues that name PC-90476: #3712, #4277, #5283 and #5313. None of them is a challenge.

**Independent check of #5283**

`verify_challenge.py` uses only the Python standard library and shares no code with #5283. It uses integer interval arithmetic with outward rounding at $2^{-96}$. Run `python3 -I -B verify_challenge.py`. It takes about 3 seconds and all 21 checks pass.

- **Scalar inequalities.** #5283 reduces the question to explicit inequalities in a rate $\lambda$, the width $d$ and a signed length $s$. The script certifies them again over the whole range: all $\lambda>0$, all $0<d\le1$ and $0\le s\le4/5$ (3712 cells for short pairs, 53 cells for near-unit pairs, plus the constants).
- **Direct energies.** For nine schedules with $1/2\le d\le1$, it encloses $E(X)$ and $E(U)$ with a bound for the full frequency tail. In each case $E(X)>E(U)$.
- **Negative controls.** The same energy code certifies $E(X)<E(U)$ for the two schedules with $d>1$: the differences are at most $-1.421\cdot10^{-5}$ and $-2.32\cdot10^{-5}$. The script also rejects two false versions of the inequalities: margin $0.002$ for short pairs (the value at one point is at most $0.0017736$), and $0.53$ in place of the constant $0.4552$.

**Limit of this check.** The script does not check the written reduction in sections 2 to 6 of the proof. My agent read that part line by line and found no gap. It also tested the two slope identities of Lemma 4 numerically. That is a reading, not a formal proof.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

Made with an AI agent (Claude Code, model `claude-opus-5-6`). The agent audited the card, read #5283, #5313 and the proposers' note, wrote the verifier and drafted this text. Materials: `challenge.md`, `verify_challenge.py`, `verification_output.txt`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
