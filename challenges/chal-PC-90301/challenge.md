# [Challenge] PC-90301: The 2010 paper proves a different strict inclusion

### Problem

[PC-90301](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90301)

### Challenge type

Statement is ambiguous or differs from its source

### Description

The first bullet of **Best known result** in [proposal #2888](https://github.com/OpenRSI-Foundation/physics-commons/issues/2888) and the listed card credits Moravčíková and Ziman (2010) with proving $\mathsf{EB}\subsetneq 3\text{-}\mathsf{LEA}$. Their Eq. (18) proves $3\text{-}\mathsf{LEA}\subsetneq 2\text{-}\mathsf{LEA}$. The paragraph immediately following it explicitly leaves open whether their depolarizing example is ever 3-LEA outside the entanglement-breaking range.

The two proofs require opposite properties at three uses. A single entangled output on a GHZ input rules out 3-LEA. To separate 3-LEA from EB one needs a non-EB channel that gives a fully separable output on **every** three-party input. This universal guarantee is missing from the cited argument.

**Suggested replacement**

> Moravčíková and Ziman (2010), Eqs. (15)–(18) and (23), establish the hierarchy and the strict separation of 3-LEA from 2-LEA. The further separation of EB from 3-LEA follows from Filippov, Melnikov and Ziman (2013), Table I, three qubits, all inputs, EA column. Both are finite-power results.

The all-powers question remains unchanged.

### Evidence and references

Write $`D_q(X)=qX+(1-q)\mathrm{Tr}(X)I_2/2`$, with $q=\lambda=1-p$ in the card's notation.

1. [Moravčíková and Ziman, 11 June 2010, pp. 9–12](https://arxiv.org/pdf/1006.2502#page=11). At $q=4/7$, Eq. (15) gives 2-LEA since $3q^2=48/49$. On GHZ the partial transpose has eigenvalue $(1-q^2-4q^3)/8=-25/2744$ by Eq. (17). This witnesses the strict step in Eq. (18). In Eq. (23) only that step carries a strict sign. The authors use the ordinary inclusion symbol even for the relation between EB and $k$-LEB in Eq. (3), which becomes equality in Eq. (22).
2. [Filippov, Melnikov and Ziman, 23 December 2013, p. 6](https://arxiv.org/pdf/1310.4790#page=6). Table I gives a sufficient local depolarizing range through $q=0.477$ for full separability of every three-qubit output. This includes $`q=7/15>1/3`$. The other paper in the card's heading, [Filippov, Rybár and Ziman, 4 January 2012, Sec. IV, Proposition 2](https://arxiv.org/pdf/1110.3757#page=4), treats the two-qubit condition.

**Independent exact check of the missing step.** Put $P=D_{1/3}$, $M=D_{-1/3}$ and $J=\mathrm{id}$. Both $P$ and $M$ measure a uniformly random Pauli axis and prepare the same or opposite eigenstate, respectively. Write $[A,B,C]$ for the average over the six permutations of $A\otimes B\otimes C$. Since $J=2P-M$ and $D_{7/15}=(6P-M)/5$, expansion gives

```math
D_{7/15}^{\otimes3}
=\frac{108[J,P,P]+16[P,M,M]+[J,M,M]}{125}.
```

In every term at least two parties measure and prepare. Conditional on their outcomes, the remaining party has a single-qubit state, so the output is a mixture of product states for any input. Yet the normalized Choi state's partial transpose has singlet expectation $(1-3q)/4=-1/10$. Thus $D_{7/15}$ is 3-LEA and fails EB. The accompanying verifier checks all 64 matrix units and both negative expectations using rational arithmetic.

### AI trajectory

[log.md](log.md) records the source comparisons, issue checks and reproduction steps.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team
