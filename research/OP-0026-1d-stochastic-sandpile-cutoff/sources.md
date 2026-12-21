# Sources and verification notes

## Primary paper

Concetta Campailla, Robin Kaiser, Ecaterina Sava-Huss and Julia Überbacher, *Stochastic sandpile on ℤ mixes in linear time*. The [arXiv record](https://arxiv.org/abs/2612.07571) and [version record](https://arxiv.org/abs/2612.07571v1) identify v1, submitted on 4 December 2026 at 14:42:02 UTC. The [primary PDF](https://arxiv.org/pdf/2612.07571v1) carries that version stamp and a 7 December manuscript date. The proposal uses the submission date. The latest record showed only v1 on 21 December. This is a preprint.

I opened both the current and versioned PDFs directly. The references below use the printed page numbers. The checks concern the statements and their application here. They do not constitute a referee report on the full paper.

| Passage checked | What carries into this draft |
|---|---|
| [§1.1, pp. 2–3](https://arxiv.org/pdf/2612.07571v1#page=2) | The index is the right sink position $m$. There are $m-1$ interior sites and $m+1$ possible addition sites. At height at least two, a toppling sends two independent fair nearest-neighbor steps. |
| [§1.1, p. 4](https://arxiv.org/pdf/2612.07571v1#page=4) | The chain has stationary law $\pi_m$. Take the largest TV distance over stable starts, then the first time at or below the level. Theorem 1.2 divides by $m-1$ and gives lower constant $1/2$ and upper constant $4/a+\log(2)/(2\log(5/3))$ for fixed $`0<a<1`$. The abstract agrees. |
| [§2, Lemma 2.1, pp. 5–6](https://arxiv.org/pdf/2612.07571v1#page=5) | Two consecutive legal half-topplings at one unstable vertex implement one full toppling. The abelian property allows the leftmost legal site rule. A sink addition is a holding step. The general chain discussion also states irreducibility, aperiodicity and uniqueness. |
| [§4.3.1, Lemma 4.4, p. 19](https://arxiv.org/pdf/2612.07571v1#page=19) | The empty start realizes the worst distance. The proof factors a stable start into commuting addition kernels preserving stationarity and uses contraction in TV. This is a statement about each time, without any assertion that the maximizer is unique. |
| [§4.3.1, Proposition 4.3, p. 20](https://arxiv.org/pdf/2612.07571v1#page=20) | The finite upper bound is $\lceil4m/a\rceil+\lceil((m-1)\log(2)/2-\log(a))/\log(5/3)\rceil$. The verifier finds the second ceiling as the smallest nonnegative integer $t$ satisfying $a^2(5/3)^{2t}\ge 2^{m-1}$. Dividing by $m-1$ and taking a limsup gives the upper constant in Theorem 1.2. |
| [§4.3.2, pp. 21–22](https://arxiv.org/pdf/2612.07571v1#page=21) | Proposition 4.4 gives domination of independent fair site occupations in stationarity. Proposition 4.5 uses the event that more than $t$ particles remain, which is impossible after $t$ additions from empty. Hence $`d_m(t)\ge\pi_m(S_m>t)\ge\Pr(\mathrm{Bin}(m-1,1/2)>t)`$, where $S_m$ is the particle count. This yields the lower constant and a finite diagnostic. |
| [§5, pp. 22–23](https://arxiv.org/pdf/2612.07571v1#page=23) | The authors explicitly pose cutoff as Conjecture 5.4. The numerator uses $\varepsilon$, the denominator $1-\varepsilon$, and $`0<\varepsilon<1/2`$ is fixed. Conjecture 5.3 additionally concerns a limiting speed and density. Those claims are outside this proposal. |

**Two conventions worth preserving.** The paper writes the mixing time as $t_{\mathrm{mix}}^{(m)}(a)$. Here $T_m(a)$ abbreviates only that function. The paper also uses $T_m$ without an argument for a filling time in its proof. The sentence introducing that auxiliary construction on p. 19 mentions the interior, whereas §1.1, the [proof of Proposition 4.2 on p. 18](https://arxiv.org/pdf/2612.07571v1#page=18), the uniform-start probability $m/(2m+2)$ on p. 20 and the nonsink probability $(m-1)/(m+1)$ on p. 22 all count both endpoints. The draft and program use the explicit chain definition throughout.

## Deductions checked separately

The lower and upper limits from Theorem 1.2 bound $T_m(1-\varepsilon)/m$ away from zero and infinity for each fixed admissible $\varepsilon$ once $m$ is large. Subtracting one from the cutoff ratio therefore gives a quantity tending to zero exactly when the difference between the two times is $o(m)$. Monotonicity in the threshold makes the difference nonnegative. If this fails, some fixed positive multiple of $m$ is attained or exceeded infinitely often at one fixed $\varepsilon$. None of this requires convergence of the individual scaled times.

The finite fractions reported by the program are local calculations. They are not numerical data attributed to the paper.

## Public records used for screening

The [Physics Commons issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) supplies the section names and consent text. The [repository guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt) identifies the [founding catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), [community contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) and [additional collection](https://openrsi.foundation/openrsi-physics/data/commons.json). The [repository issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20sandpile) covers open and closed proposals and related discussions. The screening log records counts and near matches.
