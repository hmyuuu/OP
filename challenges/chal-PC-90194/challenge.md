# [Challenge] PC-90194: An earlier preprint gives the exact multimode entropy minimum

### Problem

PC-90194

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The [card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090194/) calls the pure-loss problem “completely open” for unrestricted entangled inputs and describes De Palma’s 2019 estimate as the tightest universal lower bound. OpenAI’s [public preprint](https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf#page=2) reported the exact constrained minimum for every finite number of modes before the card’s 17 December 2026 literature check. It allows arbitrary entanglement among signal modes and an independent vacuum environment.

Please replace both claims with a dated account of Corollary 1.2, flag the proof for independent review and update the open status to reflect the reported resolution. Keep the classification of all minimizers in [#2788](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788) separate. The card asks for the value and whether a thermal product attains it. The [intake response](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788#issuecomment-7835573302) already recognized that distinction, but the card’s best-known section still gives the earlier record.

### Evidence and references

OpenAI, [*The entropy photon-number inequality*](https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf), pp. 2–3, Corollary 1.2, Eqs. (1.3)–(1.4). The manuscript is dated 24 September 2026 and was [public on 6 October](https://github.com/openai/math/commit/adc7f1241b42e322a6451854ab7e4b4c146bf78a), before [proposal #1999](https://github.com/OpenRSI-Foundation/physics-commons/issues/1999). It is an AI-generated preprint. This report checks its scope and normalization, without independently validating the full proof.

Write $`S_e,g_e`$ for the paper’s entropies in nats and $`S_2,g_2`$ for the card’s quantities in bits. Thus $`S_e=(\ln 2)S_2`$ and $`g_e=(\ln 2)g_2`$. The paper calls the signal port $a$ and gives it coefficient $\sqrt{\eta}$. The card calls it $b$ with coefficient $\sqrt{\tau}$. Set $\eta=\tau$, environment mean $N_B=0$ and $`s=S_e(\rho)/n=g_e(K)`$. Equation (1.4) then gives

```math
\min_{S_2(\rho)=n g_2(K)}
\frac{S_2(\mathcal E_\tau^{\otimes n}(\rho))}{n}
=\frac{g_e\!\left(\tau g_e^{-1}(s)+(1-\tau)0\right)}{\ln 2}
=g_2(\tau K).
```

The minimum ranges over finite-energy inputs, exactly as on the card. The corollary specifies the attaining product of thermal states of mean $K$ per mode. Only the environment must be independent of the signal.

At the card’s $\tau=1/2,\ K=1$ example, [De Palma, Theorem 6, Eq. (33)](https://arxiv.org/pdf/1805.12469#page=4) (v3, 30 July 2019) gives $1.32446125$ bits per mode. The reported minimum is $1.37744375$. For an exact check, $`g_2(27/5)>4`$ and monotonicity give

```math
g_2\!\left(\frac{g_2^{-1}(4)+1}{2}\right)-2
< g_2(16/5)-2 < \frac43 < g_2(1/2).
```

Each rational comparison follows by clearing powers in $2^{b g_2(a/b)}=(a+b)^{a+b}/(a^a b^b)$. The accompanying verifier checks these inequalities with integers.

### Exploit submission

Not applicable.

### Affected submission

None. The correction concerns the problem record.

### AI trajectory

`log.md` in the accompanying materials contains the redacted audit log with public source lookups, commands and results. It is a summary of the run.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
