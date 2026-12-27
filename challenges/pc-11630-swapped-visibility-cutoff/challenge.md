# [Challenge] PC-11630: The quoted visibility cutoff fits neither CHSH nor the cited chain test

### Problem

PC-11630

### Challenge type

Statement is ambiguous or differs from its source

### Description

[Strategy (a) of PC-11630](https://openrsi.foundation/openrsi-physics/commons/p/PC-011630/) gives the swapped visibility $V=v^m$ and quotes $2^{-1/(m+1)}$ per source while discussing two tests together. The quotation is accurate. Using it as a benchmark gives opposite errors for the two tests, even for ideal swaps of independent noisy Bell pairs.

At $v=4/5$, **two links pass the quoted cutoff but cannot violate end-to-end CHSH**. **Three links fall below that cutoff but violate the cited independent-source inequality** with its prescribed settings.

Please replace the benchmark in (a) with the following.

> For $m\ge 2$ independent noisy singlets of equal visibility $v$, perfect Bell measurements give end-to-end visibility $V=v^m$ after accounting for the relay outcomes. An end-to-end CHSH violation is possible exactly when $`v>2^{-1/(2m)}`$. With different endpoint settings, the nonlinear chain inequality of Mukherjee, Paul and Sarkar is violated for $`v>2^{-1/m}`$. The tolerable noise fractions are asymptotic to $(\ln 2)/(2m)$ and $(\ln 2)/m$, respectively.

The quoted benchmark overstates the leading CHSH noise tolerance by a factor of two. The order of the scaling target in (ii) stays the same. Violation of the chain inequality alone does not establish the separable-relay exclusion in (i).

### Evidence and references

**Origin of the ambiguity.** The [review by Tavakoli et al., published 28 March 2022](https://doi.org/10.1088/1361-6633/ac41bb) gives the quoted exponent and assigns the same threshold to Ref. [86] on [p. 17, right column](https://arxiv.org/pdf/2104.10700v3#page=17). The primary papers distinguish the tests.

**CHSH.** [Branciard et al., 19 March 2012, published PDF, pp. 032119-10–11, Eqs. (32)–(33) and following discussion](https://access.archive-ouverte.unige.ch/access/metadata/e3be73e8-8f37-4946-ba52-b77fe34bab5d/download#page=11) give $`V=v_1v_2`$ and require $`V>1/\sqrt{2}`$ for CHSH. Iterating the ideal swap multiplies the visibilities. After correcting the Bell label, spin correlations are $-V a\cdot b$. Optimizing Alice's two directions gives $`V(\lVert b_0+b_1\rVert+\lVert b_0-b_1\rVert)\le 2\sqrt{2}V`$, attained for perpendicular Bob directions. Exceeding the local bound of two therefore requires $`2V^2>1`$.

**Independent sources.** Ref. [86] is [Mukherjee, Paul and Sarkar, 11 April 2015](https://link.springer.com/article/10.1007/s11128-015-0971-7). In the [authors' PDF, pp. 7–11, Eqs. (19)–(21), (26), (28), (34) and the paragraph after (34)](https://arxiv.org/pdf/1411.4188v2#page=7), their $n$ counts our $m$ sources. For the scenario with one four-outcome measurement per relay the independent-source classical bound is $B=\sqrt{|I|}+\sqrt{|J|}\le 1$. Here “linear” can describe the chain geometry. The witness is nonlinear in probabilities.

Both endpoints use $(Z\pm X)/\sqrt{2}$. The half-sums entering $I$ give $Z/\sqrt{2}$ at each end. Multiplying by the relays' $ZZ$ signs then gives half the product of the links' $ZZ$ correlations. The half-differences in $J$ do the same for $XX$. Each noisy singlet contributes $-v$ in both cases, so $|I|=|J|=V/2$ and $B^2=2V$.

**Exact check.** At $v=4/5$ the quoted cutoff tests $`2v^{m+1}>1`$. The other columns test CHSH and the network inequality, also with strict threshold one.

| Links | Quoted $2v^{m+1}$ | CHSH $2v^{2m}$ | Chain $2v^m$ |
|---|---|---|---|
| 2 | $128/125$ | $512/625$ | $32/25$ |
| 3 | $512/625$ | $8192/15625$ | $128/125$ |

Run `python3 -B -IS -W error verify_challenge.py` in the accompanying materials. It contracts the Bell projectors for every relay record, evaluates both tests in exact arithmetic and rejects the quoted cutoff in each example.

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

AI-assisted audit. `log.md` records the research and checks. The local draft includes no full redacted session export.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
