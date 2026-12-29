# [Challenge] PC-13543: The card says "no solution is known", but its whole question was proved in public 17 days before its last check

### Problem

[PC-13543](https://openrsi.foundation/openrsi-physics/commons/p/PC-013543/) · Optimality of mutually unbiased measurement pairs under jointly measurable noise

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The card asks for the smallest value of $\eta^{\rm jm}$ over all pairs of orthonormal bases:

> Is this the smallest possible value over basis pairs at every d ≥ 3? Equivalently, prove this lower bound for every pair or find a pair in some such dimension violating it.

Its status line says:

> Open: no solution is known.

**The status line is false.** The answer is yes, for every $d\ge3$. A complete proof was merged in public in [mxym/math #111](https://github.com/mxym/math/pull/111) on 18 November 2026. The card was last checked on 5 December 2026, 17 days later.

**The card contradicts itself.** Lower on the same page, the review note of 25 December 2026 says that the theorem in #111

> is the whole of PC-13543.

The header still says "open · find a solution". The status, the evidence line and the question were not changed.

**The task cannot be completed as posed.** The card offers two ways to finish.

| What the card asks for | What happens |
| --- | --- |
| "prove this lower bound for every pair" | Already done. A correct full proof, [#6944](https://github.com/OpenRSI-Foundation/physics-commons/issues/6944), was not accepted because #111 came first. |
| "find a pair in some such dimension violating it" | Impossible. The bound is a theorem. |

The suggested first step is also spent. It asks for a gradient search over basis pairs in dimensions three to six. The theorem covers all of them.

**We checked the theorem independently.** The proof is short and is given below. An exact program confirms it.

**Suggested fix**

1. Change the status to solved for pairs of orthonormal bases: "The minimum is $(1+1/\sqrt d)/2$ for every $d\ge3$. Mutually unbiased bases attain it." Credit mxym/math #111.
2. Remove "Open: no solution is known" and the suggested gradient search.
3. If the card stays open, ask one of the questions that the review note itself names as open:
   - the sharp bound for general measurements (POVMs). [#12037](https://github.com/OpenRSI-Foundation/physics-commons/issues/12037) is under review and claims part of this;
   - a classification of the basis pairs that attain the minimum.

### Evidence and references

**Sources opened**

- Card: [PC-13543](https://openrsi.foundation/openrsi-physics/commons/p/PC-013543/), read on 29 December 2026, and its [review findings](https://openrsi.foundation/openrsi-physics/data/records/findings/PC-013543.json).
- Card source: S. Designolle, M. Farkas, J. Kaniewski, [arXiv:1906.00448](https://arxiv.org/abs/1906.00448), June 2019; New J. Phys. 21, 113053 (2019). Eqs. (44)–(45) define $\eta^{\rm jm}$. The conjecture follows Eq. (84): "we conjecture that pairs of MUBs in any dimension cannot be outperformed by any pair of rank-one projective measurements."
- Earlier proof: [PROOF.md at commit ed3e4b9](https://github.com/mxym/math/blob/ed3e4b99717c0f0bf2b4c661397ce03bbb5d4600/research/jointly-measurable-noise-basis-pairs/PROOF.md), merged on 18 November 2026 at 23:33 UTC.
- [#6944](https://github.com/OpenRSI-Foundation/physics-commons/issues/6944), 24 December 2026, with the maintainers' reply of 25 December: "We found no error in the proof, but the same theorem with the same construction was already public before this issue was opened."
- [#4049](https://github.com/OpenRSI-Foundation/physics-commons/issues/4049), an upheld challenge of the same kind. PC-6350 was already settled, and its listing was updated.

**Definitions**

$P_i$ and $Q_j$ are the rank-one projectors of the two bases. Write $r=\sqrt d$, $D=4(d+r)$, $\eta=(1+1/r)/2$ and $\Phi_P(X)=\sum_iP_iXP_i$. A *parent* is an array of positive operators that sums to $I$. Its row and column sums are the two measurements.

To prove $\eta^{\rm jm}\ge\eta$ we need two parents: one for the noise, and one for the mixture.

**Step 1: parent of the mixture**

```math
D\,G_{ij}=(P_i+rP_iQ_j)^\dagger(P_i+rP_iQ_j)+(Q_j+rQ_jP_i)^\dagger(Q_j+rQ_jP_i)\ \ge 0 .
```

Its row sum is $D\sum_jG_{ij}=I+(2d+4r)P_i+d\,\Phi_Q(P_i)$. Its total is $I$. Also $D\eta=2(d+2r+1)$ and $D(1-\eta)=2(d-1)$. So the row sum equals $\eta P_i+(1-\eta)N_i$ with

```math
N_i=\frac12\left[\frac{I-P_i}{d-1}+\frac{d\,\Phi_Q(P_i)-P_i}{d-1}\right].
```

The column noise $M_j$ is the same with $P$ and $Q$ exchanged.

**Step 2: parent of the noise**

For $d\ge3$ define

```math
K_i^P(X)=\frac{1}{(d-1)(d-2)}\sum_{\substack{k<l\\ k,l\ne i}}(P_k-P_l)\,X\,(P_k-P_l),
\qquad
H_{ij}=\tfrac12\left[K_i^P(Q_j)+K_j^Q(P_i)\right]\ \ge 0 .
```

Counting the pairs $(k,l)$ gives

```math
K_i^P(I)=\frac{I-P_i}{d-1},\qquad \sum_iK_i^P(X)=\frac{d\,\Phi_P(X)-X}{d-1}.
```

Hence $\sum_jH_{ij}=N_i$, $\sum_iH_{ij}=M_j$, and the total is $I$. The noise is jointly measurable, so $\eta^{\rm jm}\ge\eta$ for **every** pair of bases.

**Step 3: unbiased bases attain the bound**

For unbiased bases the largest eigenvalue of $P_i+Q_j$ is $1+1/\sqrt d$. Let $G'$ be a parent of a mixture with visibility $t$. The noise terms are nonnegative, so

```math
2td\le\sum_{ij}{\rm Tr}\left[(P_i+Q_j)G'_{ij}\right]\le\left(1+\tfrac1{\sqrt d}\right)d .
```

Hence $t\le\eta$. ∎

**The strongest defences of the card**

- *The page already links the earlier proof.* It does, in a note about a rejected submission. That note does not change the status. A reader who looks at the header, the status line or the question is still told that the problem is open.
- *The earlier proof is AI-assisted and has no external peer review.* True. But the maintainers found no error in the same argument and used it to decide #6944. Steps 1–3 can be checked by hand, and our program checks them exactly.
- *The card says only "Provisionally open".* That label concerns later confirmation. The next line says that the literature search found no solution. One had been public for 17 days.
- *The case d = 2 behaves differently.* Yes. There the minimum is $2(\sqrt2-1)\approx0.828$, below $(1+1/\sqrt2)/2\approx0.854$ (Eqs. (69) and (77) of the source). The card rightly asks only about $d\ge3$. Step 2 divides by $d-2$, so it does not claim $d=2$.
- *General measurements are still open.* The card does not ask about them. It asks only about pairs of orthonormal bases.

**Computation.** `verify_challenge.py` uses only the Python standard library and exact arithmetic, with no floating point. Run `python3 -I -B verify_challenge.py`; it takes about four seconds. The output is in `verification_output.txt`: 40/40 checks, 6 negative controls rejected, `RESULT: CHALLENGE CONFIRMED`.

- **All pairs at once.** For $d=3,\dots,7$ it proves the marginal and normalization identities of $G$ and $H$ in the free algebra of two projective measurements. No basis is chosen, so the identities hold for every pair.
- **All dimensions.** It checks the coefficients of Step 1 as polynomials in $\sqrt d$. The pair counts of Step 2 are elementary, and it confirms them for $d=3,\dots,39$. The written proof covers every $d\ge3$.
- **Concrete bases.** For eight exact pairs in $d=3,4,5$ it tests that every $G_{ij}$ and $H_{ij}$ is positive. One pair is nearly equal and shares a vector.
- **Attainment.** It checks Step 3 for the Fourier pair in $d=3$ and a Hadamard pair in $d=4$. It checks the eigenvalue equation of $P_i+Q_j$ for $d=2,\dots,59$.

**Negative controls.** Six false claims are rejected:

- one half of $H$, $K_i^P(Q_j)$ alone, is already the noise parent;
- $P_k+P_l$ can replace $P_k-P_l$ in $K_i^P$;
- the cross term of $G$ can have weight $r$ instead of $2r$;
- unbiased bases in $d=3$ stay compatible at $\eta+1/1000$;
- $P_i+Q_j\le(1+1/\sqrt d-1/1000)I$ for unbiased bases in $d=3$;
- positive noise effects are enough. In $d=2$ the leftover noise is positive but sharp and does not commute, so it is not jointly measurable.

**What is new here.** The proof is not ours. It is the proof of mxym/math #111, and #6944 gave the same construction later. New here are the report that the status, evidence line and question still say "open", and a separate exact check of the theorem. We searched open and closed issues in this repository for the card number, the paper identifier and the main terms. We found #6944 and #12037, which are both solutions, and no challenge to this card.

### Exploit submission

_No response_

### Affected submission

None. #6944 and #12037 are used as evidence and are not disputed.

### AI trajectory

Claude Code (`claude-opus-5-6`) did the card audit, read the sources, wrote the verifier and wrote this text. The redacted session trace will be linked here before submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
