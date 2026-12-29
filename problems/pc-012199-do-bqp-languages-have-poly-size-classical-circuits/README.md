# PC-12199 · How small can the Schmidt tails of a quantum decision circuit be?

**Partial Result · Ordinary BQP versus P/poly remains open**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

The results concern total languages, one bounded-error decision per input and ordinary circuits without oracles. The main distinction is between a small amount of entanglement at **one instant** and the amount that accumulates over **all gates needed for one answer**.

## Main results

Cut a line of qubits at the bond of a two-qubit gate. Just after that gate, write the exact state in Schmidt form and sum the squared coefficients after the largest $r$. Call this discarded probability $d_r$. The simulator never needs to know those coefficients.

| Hypothesis or construction | Result |
| --- | --- |
| A polynomial-size nearest-neighbor circuit has $\sum d_r=O(\log(n+2))$ on every input for polynomial $r$. | Deterministic polynomial-size Boolean circuits suffice. Uniform families give P. |
| A polynomial-size circuit with arbitrary pair gates has $d_r=O(1/T)$ for polynomial $r$ across every cut after every gate on every input, where $T$ counts all gates. | A balanced tree gives the same classical upper bound. |
| For a fixed $0<\alpha<1$, every prefix must be within squared distance $T^{-\alpha}$ of a product state supported on at most four basis strings. | Every BQP language still has a uniform line circuit satisfying this restriction with one final measurement. |

Thus the exponent one marks a change in what is known from these bounds. At any fixed smaller positive exponent, proving P/poly containment even under the last restriction would answer the full card affirmatively. The results leave open the interval between logarithmic and small positive polynomial total discarded probability. They give no unconditional lower bound against classical circuits.

## Reading the proof

* [Theorems 1 and 2](proof.md#1-model-and-statements) state the bounds. Sections 2–3 compare a computed truncation with the unknown exact state and give a rational implementation without a singular-value gap.
* [Section 4](proof.md#4-accumulating-a-decision-phase-with-a-rarely-occupied-flag) constructs the single-measurement circuit. The flag activates a computation with small amplitude. A sequence of rotations converts the answer into a small relative phase, which builds up coherently over many cycles. Section 4.4 exhibits exponential Schmidt ranks at a positive fraction of gates while the sum of discarded probabilities is logarithmic.
* [Theorem 3](proof.md#5-a-simultaneous-obstruction-on-finite-test-sets) gives a further equivalent form of a negative answer. A separating BQP language would have balanced, polynomial-size sets of inputs on which small circuits rarely achieve both high success on a logarithmic batch and small cumulative tails. One set must work for every circuit and fixed tree within the specified bound. The theorem supplies no explicit separating language or efficient procedure to find such sets.
* [Section 6](proof.md#6-relation-to-earlier-results-and-limitations) distinguishes the contributions from exact-rank simulation, sparse-output results and repeated weak trials. The related-work discussion covers the literature located in the searches.

## Offline reproduction

Run with Python 3.9 or later. [verify_all.py](verify_all.py) uses the standard library, one thread, integer and rational arithmetic, and outward-rounded intervals. It reads no inputs and needs no network. The expected standard output is [verification_output.txt](verification_output.txt).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

A matching run of this command prints nothing and exits with code zero. Run the portion before the pipe to see the individual checks. The eight lines beginning with `REJECT` are expected. Each altered calculation must fail its designated check. An accepted mutation or an unrelated failure causes a nonzero exit.

The finite checks cover rotated compression examples, rational row rotations, gate-path schedules, nonzero sparse truncations, the reversible control sequence, both signs of the commutator, phase accumulation by interval matrix powering, the paired-wire construction, and the batch hybrid identity. An interval printed as `[a,b]e-9` has endpoints $a/10^9$ and $b/10^9$. The powered matrices use ideal pulses in equation (7). The proof separately budgets compilation and work-register errors. The verifier checks finite instances and algebraic bounds. The asymptotic proofs and the uniformity and nonuniformity arguments are in [proof.md](proof.md).

## Problem and prior work

The [live Physics Commons card PC-12199](https://openrsi.foundation/openrsi-physics/commons/p/PC-012199/) lists the problem as provisionally open, last checked on 2026-12-05. It asks whether **each total language** in uniform BQP has a family of deterministic, bounded-fan-in Boolean circuits, one per input length, correct on every input. The polynomial bounding the family may depend on the language.

[The Acrobatics of BQP, §1.1, question (v)](https://arxiv.org/pdf/2111.10409#page=4) asks this question and explains the role of fixed random tapes in the corresponding BPP inclusion. [Quantum Advantage has Few Complexity Implications, Theorems 1.3 and 4.1](https://arxiv.org/pdf/2611.05303#page=23) gives a classical oracle $O$ and a language in $\mathrm{BQP}^O$ for which every nonuniform classical probabilistic polynomial-time algorithm with access to $O$ has error at least a fixed $\delta>0$ on uniformly random inputs at every sufficiently large length. The threshold length can depend on the algorithm. This rules out a proof of containment that holds relative to every classical oracle. The ordinary question remains open.

### Public issue check

On 2026-12-30, searches across issue titles, bodies and comments in [Physics Commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) and [OpenRSI-Physics](https://github.com/OpenRSI-Foundation/openrsi-physics/issues) found no competing submission under [PC-12199](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-12199%22+in%3Atitle%2Cbody%2Ccomments), [PC-012199](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-012199%22+in%3Atitle%2Cbody%2Ccomments), [PC-0012199](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0012199%22+in%3Atitle%2Cbody%2Ccomments) or the title fragment “Do BQP languages”. The one numerical match, [issue 5170](https://github.com/OpenRSI-Foundation/physics-commons/issues/5170), concerns PC-3375 and cites an unrelated paper whose identifier ends in 12199. These searches cannot establish priority.
