# PC-9844 · How many bits does a distributed quantum witness test need?

**Partial Result · PC-009844 · Quantum information**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The [proof](proof.md) gives a one-round game for every QMA problem with logarithmic questions, a fixed number of players, efficient honest strategies and soundness against unrestricted finite entanglement. Two questions per player still require polynomial-length answers. The main result identifies an obstruction to shortening those answers while preserving how the strategy treats individual witnesses.

## Main result

Suppose a replacement protocol gets copies of an unknown proof through a fixed Clifford encoding that protects against losing any single player's share. It may choose the code for the instance, mix all logical qubits in that code, use arbitrary extra entanglement independent of the proof, and measure all its copies locally. On one yes instance, require it to retain acceptance at least 2/3 for every proof on which the original strategy wins surely, and at most 1/3 for proofs on which that strategy wins at most 1/3.

For every fixed player count, the following bounds hold with $N$ logical data qubits, even with unrestricted question length.

| Task | Total answer cost | Where proved |
|---|---|---|
| Preserve those thresholds for a family using parity of cubic monomials | $\Omega(N)$ bits | §§2–3, 7–9 |
| Preserve them for a family checking disjoint four-bit clauses, even for one violation | $\Omega(\sqrt N)$ bits | §§4–5, 7–9 |
| Honestly check any polynomial-size system of quadratic equations in either basis, on a prescribed encoding | Three players, three bits each, logarithmic questions | §6 |

The first lower bound also gives an average-case obstruction for an uncontrolled cubic in one of the two bases. The second uses a three-party communication bound for detecting a unique intersection with arbitrary prior entanglement. A counting argument after two conditional resamplings gives the required cancellation. The upper bound for quadratic checks assumes honest measurement of the encoding.

**What remains open.** PC-9844 requires a winning strategy on some suitable witness for each yes instance. It permits joint preprocessing before separation and only imposes soundness on no instances. The hard verifier families include a satisfiable extra factor that a protocol with that freedom could omit. The bounds leave the unrestricted conjecture open. The constant number of players in the long-answer construction is very large because its amplification uses disjoint groups.

## Reproduction

Run from the directory containing these four files with Python 3.10 or later. The [standalone verifier](verify_all.py) uses integer and rational arithmetic, a single thread, the standard library and no network. The [saved transcript](verification_output.txt) is its complete standard output.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The second command is silent on a byte match. The verifier checks a joint four-player code, all 2,825 subspaces of six binary coordinates, the cubic derivative, the quadratic protocol, Pauli relations, two Parseval identities, soundness constants and the signed counting argument. It enumerates the small resampling laws from hypergeometric probabilities and checks the switching ratios independently. The smallest case has no legal forward switches. The next has 396, all checked. Each of eleven mutations must fail at its specified assertion. An unexpected exception or a surviving mutation fails the run.

These checks cover finite instances and quantitative inequalities. The general proofs and the exact external dependencies are in [proof.md](proof.md), especially §§4.3, 7 and 10. No formal proof assistant certification or independent peer review is claimed.

## Public record

The [live problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009844/) displayed **open**, expert review, last checked 2026-12-05. Its statement agrees with the fixed-prover, one-round, logarithmic-question, constant-answer formulation. It allows the protocol to choose the witness and requires soundness for every finite entanglement dimension.

### Issue search

The 2026-12-30 search of Physics Commons covered titles, bodies and comments, including closed issues. The search for [PC-9844](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-9844%22%20in%3Atitle%2Cbody%2Ccomments) returned [#10350](https://github.com/OpenRSI-Foundation/physics-commons/issues/10350), a PC-141 post that links to *issue number* 9844. The searches for [PC-09844](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-09844%22%20in%3Atitle%2Cbody%2Ccomments) and [PC-009844](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-009844%22%20in%3Atitle%2Cbody%2Ccomments) returned no hits. No competing submission for this card was identified. Search results can change and cannot certify priority.

A [topic search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22games%20PCP%22%20in%3Atitle%2Cbody%2Ccomments) found two particularly close records for other cards. These descriptions summarize what the submissions claim.

* [PC-11168, issue #4078](https://github.com/OpenRSI-Foundation/physics-commons/issues/4078) treats Pauli norm obstructions, including near-saturation and scalar spectral filters, a structured XZ case, decoupling and masked-clause compression barriers, and a three-share CSS template.
* [PC-15478, issue #14043](https://github.com/OpenRSI-Foundation/physics-commons/issues/14043) treats two-player teleportation, including Pauli norm bounds, nonaffine repeated energy predicates and a five-qubit construction. A lower bound on reproducing an energy test on each input leaves freedom to change the test or its completeness criterion.

### Literature

* [The status of the quantum PCP conjecture (games version), §§1.3–1.4, Conjecture 2 and §4](https://arxiv.org/pdf/2403.13084) gives the relevant efficiency and communication targets and explains the failure of an earlier energy amplification argument. A complexity inclusion with unrestricted honest provers does not supply the required strategy.
* [Succinct arguments for QMA from standard assumptions via compiled nonlocal games, pp. 5–6, Protocols 3–8 and Theorems 6.21 and 7.5](https://arxiv.org/pdf/2404.19754) discusses the oracularizability hypothesis behind nonlocal answer reduction. The two-prover protocol includes long measurement outcomes. The paper's fully succinct compiled argument has computational soundness.
* [Derandomised Tensor Product Gap Amplification for Quantum Hamiltonians, Theorem 1.4 and the discussion of quantum games PCP](https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.15/LIPIcs.CCC.2026.15.html) gives a constant-gap streaming verification result with polynomially many terms. The discussion singles out succinct answers as a remaining problem.
* [Probabilistically Checking Quantum Proofs, with Interaction, §§1.1–1.3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol383-ccc2026/html/LIPIcs.CCC.2026.4/LIPIcs.CCC.2026.4.html) gives a quantum interactive oracle proof for QMA and discusses an open two-prover variant with logarithmic messages. Its verifier's limited access to a quantum proof differs from a bound on classical answer length in one round.
