# PC-9169 — Commuting-operator perfection of the original nonhalting games

**Full Solution — proposed proof, not independently peer reviewed.**

For every nonhalting machine, the original Section 12.2 output has
commuting-operator value **one**. The construction builds a trace by
induction on word length at all recursion indices simultaneously.
It starts with compatible single-context distributions. A four-cycle
identity, proved separately using the one-side structure of READ,
allows the induction to proceed without a final recursion index.

[Proof](proof.md) · [Exact checks](verify_all.py) · [Expected stdout](verification_output.txt)

**Dependencies.** The proof uses the published finite completeness
of [JNVWY, v4](https://arxiv.org/pdf/2001.04383v4), Theorem 8.3(1),
only with a trivial input decider and the same sampler, and ordinary
PCP completeness, Theorem 10.28(3). See proof §4 for the hiding-test
notation and the exact use of the former theorem. No new upper-bound
search, replacement verifier, or commuting-model soundness is used.

**Reproduce** with Python 3.9+ (standard library, no network):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

Five `REJECT` lines are expected: mutations must fail. The checker
uses integer, symbolic and rational arithmetic. It checks the finite
arguments and a matrix regression example, not the infinite proof or
the full machine-dependent game.

**Public check (2026-12-30 Taipei).** The [live card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9169)
matches the supplied problem. No competing solution was found in
[Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons)
issues, pull requests or default-branch search for PC-9169, PC-09169
and PC-009169. The short-ID issue hits concerned PC-91027, not this
problem. This is a search snapshot, not a priority guarantee.

**Sole contributor**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver
