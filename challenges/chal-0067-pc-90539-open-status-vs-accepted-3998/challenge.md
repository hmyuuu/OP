# [Challenge] PC-90539: The card is still marked open, but accepted grade-A result #3998 answers its whole question "no"

### Problem

PC-90539

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The card asks one yes/no question: is the mixed-state bosonic stellar rank additive under tensor products for **every** pair of states of finite rank? It names the smallest case itself:

> even in the minimal nontrivial case of two single-mode states with $r^\star(\rho) = r^\star(\sigma) = 1$, must $r^\star(\rho \otimes \sigma) = 2$, or does there exist a pair of mixed states [...] exhibiting **strict subadditivity**

**The answer is no.** Such a pair exists. The card's own accepted result [#3998](https://github.com/OpenRSI-Foundation/physics-commons/issues/3998) (claim "full solution", accepted 22 December 2026, raised to grade A on 23 December 2026) gives a full-support state with $r^\star(\rho)=r^\star(\rho\otimes\rho)=1$.

**The card still says the question is open.** I read the data file on 29 December 2026. It was generated on 24 December 2026, after #3998 was accepted.

| Card field | Current text | Problem |
| --- | --- | --- |
| `status` | `open` | The full question is settled. |
| `community_status` | "advanced by the community" | #3998 is a full answer, not an advance. |
| `best_known`, first sentence | "full additivity for two general mixed states remains open" | False since #3998. |
| `best_known`, last item | for the exact mixed-state rank only the two-sided bound "is known" | It is now known that the upper bound can be strict. |
| `best_known`, third item | the obstruction "vanishes completely for **full-support** mixed states" | It stops there. The full-support counterexample is missing. |

A solver who reads the status and the record line will repeat finished work.

**Suggested fix**

1. Set the status to solved. Say that the answer is no, and that the proof is AI-checked and awaits expert confirmation.
2. Put #3998 in the record line. Remove "remains open".
3. State what is left. For example: "The question as posed is answered: stellar rank is not additive for mixed states. Not settled here: the exact value of $\lim_n r^\star(\rho^{\otimes n})/n$ for a given state, and which pairs of mixed states are additive." Accepted [#4696](https://github.com/OpenRSI-Foundation/physics-commons/issues/4696) shows that this limit is positive for every fixed finite-mode state of finite positive rank. It does not compute it.

There is a precedent. PC-9504 also had one yes/no question and an accepted negative answer. After the upheld challenge [#13089](https://github.com/OpenRSI-Foundation/physics-commons/issues/13089) it is marked solved. Its `still_open` text begins "The question as posed is answered", and it says that the proofs are AI-checked.

### Evidence and references

**Sources opened**

1. The PC-90539 record in the site's `data/commons_founding.json`, generated 2026-12-24T09:56:37Z and read on 29 December 2026. The record has `checked: 2026-12-21`.
2. U. Chabaud and S. Mehraban, "Holomorphic representation of quantum computations", Quantum 6, 831 (2022), [arXiv:2111.00117](https://arxiv.org/abs/2111.00117). This is the source of the question. After Eq. (94) it says: "We leave the full additivity of the stellar rank for mixed states as an interesting open question."
3. Accepted result [#3998](https://github.com/OpenRSI-Foundation/physics-commons/issues/3998) by N. Polikarpova, its maintainer comments, and its [article at the pinned commit](https://github.com/polioyster-ux/stellar-rank-counterexample/blob/774e474d6d25d226f879e3ce01c7611eec6bc35b/Article.tex).
4. Accepted result [#4696](https://github.com/OpenRSI-Foundation/physics-commons/issues/4696) by Q. Qian and H.-M. Yu. I read the issue text.
5. The PC-9504 record and challenge [#13089](https://github.com/OpenRSI-Foundation/physics-commons/issues/13089), as the precedent.

**A short proof that can be checked by hand**

The proof below does not depend on #3998 being correct. The card allows continuous ensembles, and the proof uses them.

*Setting.* Write $x=|\alpha|^2=\tfrac32u$ with $0\le u\le1$.

- $C_u$ is the phase-averaged coherent state at $u$. It is a mixture of states of rank 0.
- $D_u$ is the phase average of $D(\alpha)|1\rangle$ at the same $u$. The stellar function of $D(\alpha)|1\rangle$ is a constant times $(z-\bar\alpha)e^{\alpha z}$. So $D_u$ is a mixture of states of rank 1.

*Step 1. One operator, two forms.* Let $F(u)=3(1-u)^2\ge0$ and $M=\int_0^1F(u)\,D_u\,du$. The photon-number laws of $C$ and $D$ are

```math
p_n(x)=e^{-x}\frac{x^n}{n!},\qquad
q_n(x)=e^{-x}\frac{x^{n-1}(n-x)^2}{n!}=p_n+\frac{d}{dx}\Big(x\frac{dp_n}{dx}\Big).
```

Both operators are diagonal in photon number. Integrate by parts twice. There is no boundary term, because $F(1)=F'(1)=0$. This gives

```math
M=\int_0^1 m(u)\,C_u\,du,\qquad m(u)=F+\frac{d}{dx}\Big(x\frac{dF}{dx}\Big)=3u^2+2u-1=(3u-1)(u+1).
```

*Step 2. The state.* Let $P$ and $Q$ be the coherent mixtures with densities $\max(m,0)$ and $\max(-m,0)$. Then $M=P-Q$, with $\mathrm{Tr}\,P=\tfrac{32}{27}$ and $\mathrm{Tr}\,Q=\tfrac5{27}$. Define

```math
R=2P-Q=M+P\ge0,\qquad \rho=R/\mathrm{Tr}\,R,\qquad \mathrm{Tr}\,R=\tfrac{59}{27}.
```

$R=M+P$ is a mixture of displaced single photons and coherent states. So $r^\star(\rho)\le1$. It has full support, because $P$ already does.

*Step 3. Two copies cost no more than one.* Expand with $M=P-Q$:

```math
R\otimes R=M\otimes 2P+2P\otimes M+Q\otimes Q .
```

All three terms are positive mixtures of product states. In each product at most one mode holds a displaced photon. So $r^\star(\rho\otimes\rho)\le1$.

*Step 4. $\rho$ is not a mixture of pure Gaussian states.*

- For every $t>1$, $\mathrm{Tr}(\rho\,t^{\hat n})$ is finite, because the intensity is at most $\tfrac32$. A pure Gaussian state $e^{az^2/2+bz+c}$ with $a\ne0$ has an infinite value once $t|a|\ge1$. So almost every component has $a=0$ and is a coherent state.
- Then $\rho$ would have a positive density over coherent states with the same factorial moments. The mean of $(1-u)^{10}\ge0$ would be nonnegative. Its exact value in $\rho$ is

```math
-\frac{16417327}{498196413}\approx-0.03295 .
```

This is a contradiction, so $r^\star(\rho)=1$.

*Step 5. Lower bound for two copies.* If $\rho\otimes\rho$ were a mixture of pure Gaussian states, then its marginal $\rho$ would be a mixture of Gaussian states. Step 4 excludes that. So

```math
r^\star(\rho\otimes\rho)=1<2=r^\star(\rho)+r^\star(\rho).
```

**Computation.** `verify_challenge.py` uses only the Python standard library and exact rational arithmetic. It runs in under one second. It checks:

- the two forms of $M$, by the density identity and by exact photon-number weights in $\mathbb Q+\mathbb Q\,e^{-3/2}$ for $n=0,\ldots,60$;
- the signs and traces of $P$, $Q$ and $R$;
- the two-copy identity, by coefficients and on a $61\times61$ rational grid of densities;
- the negative mean in step 4.

It does not check the squeezing argument in step 4 or the marginal argument in step 5. Those are the written proofs above.

**Negative controls.** The program correctly rejects each of these:

1. Weight 1 or 19/10 in place of 2 in $R=2P-Q$: the two-copy remainder has a negative $P\otimes P$ term.
2. Scale 1 in place of $\tfrac32$: the two forms of $M$ disagree.
3. A changed constant in $m$: the two forms of $M$ disagree.
4. True coherent mixtures $P$ and $Q$: the step 4 test does not fire.
5. The pure state $|1\rangle\otimes|1\rangle$: its stellar polynomial has degree 2. The additivity for pure states that the card quotes is not affected.

**Strongest defences of the card**

- *"The card already lists #3998."* It does, under community solutions. The status and the record line contradict it.
- *"#3998 is only AI-checked."* The proof above fits on one page and is separate. PC-9504 is marked solved on AI-checked proofs too.
- *"#4696 left questions open."* Those are new questions about many copies. The card asks only whether additivity holds for every pair.

**Limits and disclosure**

- The counterexample is not new. #3998 has priority. It uses another state and the same displaced-photon identity.
- The state $\rho$ above is the two-copy case of the family in #4696, and step 3 is that construction written as one line. Huai-Ming Yu, who makes this challenge, is a listed contributor of #4696 and of [#5413](https://github.com/OpenRSI-Foundation/physics-commons/issues/5413) on this card.
- I read the article of #3998. I did not re-run its programs.
- A search of open and closed issues on 29 December 2026 found no earlier challenge to PC-90539.

### Exploit submission

_No response_

### Affected submission

None. Accepted results #3998 and #4696 are used as evidence and are not disputed.

### AI trajectory

To be added before posting: a link to the redacted session trace. Harness and model: Claude Code (`claude-opus-5-6`).

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
