# PC-11630 · Two visibility thresholds for a Bell chain

[Challenge draft](challenge.md) · [Source checks](sources.md) · [Research log](log.md) · [Verifier](verify_challenge.py) · [Recorded output](verification_output.txt)

At a per-link visibility of $4/5$, the cutoff quoted in [strategy (a)](https://openrsi.foundation/openrsi-physics/commons/p/PC-011630/) predicts success for two links and failure for three. The swapped state fails CHSH in both cases. The nonlinear network inequality used in the cited work is violated in both cases, with different endpoint settings.

| Number of links $m$ | Swapped visibility $V$ | Quoted test $2v^{m+1}$ | Spin CHSH $(S/2)^2$ | Chain $B^2$ |
|---|---|---|---|---|
| 2 | $16/25$ | $128/125$ | $512/625$ | $32/25$ |
| 3 | $64/125$ | $512/625$ | $8192/15625$ | $128/125$ |

Each of the last three columns passes strictly above one. The quoted test is just the algebraic translation of the reported cutoff. The two physical tests use $2V^2$ and $2V$ respectively. The difference affects finite chains and the leading coefficient of the tolerable noise. Both still scale as $1/m$ in noise tolerance. The challenge concerns the benchmark only. It makes no claim about the existence of a better relay-certifying witness.

## Reproduction

From this directory, run the following commands with Python 3. The verifier uses the standard library, one thread, integer and rational arithmetic, and no network or input files.

```sh
python3 -B -IS -W error verify_challenge.py
python3 -B -IS -W error verify_challenge.py | diff -u verification_output.txt -
```

The first command should exit zero and the comparison should produce no diff. The four `REJECTED` lines are expected. The script refuses optimized Python so disabled assertions cannot give a false pass.

## What the code verifies

1. **Swap identity.** Each link is a Bell projector with weight $u$ plus $I_4/4$ with weight $1-u$. The code contracts the middle qubits against each Bell projector. For every choice of both input Bell labels and the relay outcome, it checks the four corners of the square of visibilities. The unnormalized output and the proposed formula are affine in each input visibility separately. Agreement at the four corners therefore proves the identity throughout the square. There are $4^3\cdot4=256$ matrix comparisons.
2. **No discarded outcomes.** For each relay record the code propagates the subnormalized end state, checks its probability $4^{1-m}$ and checks the Bell label. Each of the $ZZ$ and $XX$ signs multiplies across the input links and the relay outcomes. A noisy singlet contributes a minus sign to each. The CHSH calculation uses the record to correct these signs. The network calculation includes the record in the observed correlators.
3. **Independent check on linearity.** For the network settings the code matches every probability to an ordinary local model. First sample the complete relay record uniformly. Write $`s_Z,s_X`$ for the resulting Bell signs and take a fair sign $r$. With probability $V/2$ the endpoints output $r,s_Zr$. With probability $V/2$ they output $(-1)^x r,(-1)^y s_Xr$. Otherwise they output independent fair signs. This single shared random variable includes all coins and the record. The model reproduces all $4^{m-1}\cdot16$ cells, yet the nonlinear test excludes independent sources. Every deterministic assignment is itself possible with independent sources by ignoring the source variables. Any linear bound valid for those assignments also holds for their mixture.
4. **Controls.** Perfect and fully mixed cases test the endpoints. A pair of unequal links with $V=1/2$ checks equality in the network inequality. Negative controls substitute the quoted cutoff for each physical test, discard the relay record and flip one outcome's $X$ sign.

The analytic optimization of CHSH and the independent-source bound are given in the draft and [derivation](sources.md#derivation). The script checks the realizing measurements and finite witnesses. It does not fetch papers or search issues.

## Draft status

Local only. The six files include a work log. A full redacted session export is outside this package. Publication, authorship and profile-display choices remain unchecked for the contributor.
