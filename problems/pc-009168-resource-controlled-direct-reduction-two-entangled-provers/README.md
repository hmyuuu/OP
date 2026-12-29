# PC-9168 · Eliminating provers by testing teleportation with fresh Pauli keys

**Partial Result** for [Resource-controlled direct reduction to two entangled provers](https://openrsi.foundation/openrsi-physics/commons/p/PC-009168/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Main result

A one-round game can be reduced directly to a classical interactive
proof with two entangled provers if the players being removed have a
public polynomial bound on the size of their answer circuits and
the number of wires those circuits use. The two retained players
and the initial state preparation have no such bound. Soundness
holds against all finite-dimensional entangled strategies.

**For three players, one of whom gets a bit and returns a bit, there
is no honest strategy size restriction.** The two remaining players
can have arbitrary classical interfaces. The same holds for any
number of removed players with this binary interface. The preparation
algorithm uses the given measurement circuits and their inverses.
It does not diagonalize the shared state or search for a witness.

| Source case | What the verifier must know about the removed players |
| --- | --- |
| One round, arbitrary question and answer lengths | A polynomial bound on the wires and gates needed after the questions arrive |
| One question bit and one answer bit per removed player | Only the interfaces |
| Polynomially many efficiently indexed questions, arbitrary answer bit length | A polynomial bound on the input Hilbert space dimension and the number of questions, independent of the answer circuit size |
| An initial interaction with B, then adaptive interaction with the removed players, then a final interaction with A | A polynomial bound on the removed players' circuits and wires after preparation, with fixed middle message slots |

In these cases the output has completeness at least **3/4** and
soundness at most **1/4**. The transformation and new verifier
run in polynomial time in the card's public parameters, with the
indicated public polynomials fixed. The honest map has polynomial
overhead in those parameters and the original strategy resources.
The amplification uses many sequential trials. The bounds are
asymptotic and have large exponents.

**Remaining problem.** The construction does not cover an unrestricted
third one-round player with arbitrary interfaces and no public circuit
bound. It also leaves general interleaving of the two unrestricted
players with the removed players open.

## How the reduction works

B answers its original question before touching any delegated
measurements. A supplies teleportation data before learning its own
question. Tests certify a supply of Bell pairs and a set of labeled
gate states. Each simulated gate uses a new random Pauli key. Equation
(5) in the proof identifies the whole quantum state at each adaptive
measurement prefix, averaged over the hidden labels, with a weighted
state from an independently sampled test path. This prevents exponential
loss in the number of corrections. The proof then constructs an
original separated strategy using fresh pairs during preparation.
Each removed player receives a disjoint register.

Read [the proof](proof.md) for the protocol and estimates. Sections
4–7 give the extraction, prefix identity and soundness argument.
Section 8 specifies the score and amplification. Sections 9–11
prove the two circuit conversions and the interactive extension.
Section 12 gives related work.

## Reproduction

Run this command with a standard Python 3 installation.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) uses only integer arithmetic, exact
fractions, integer pairs for quadratic numbers and rational interval
bounds. It uses one thread and no network or external data.
[verification_output.txt](verification_output.txt) contains the
expected stdout. A successful run ends with ten expected rejections
and exit status zero. Each negative control must fail the associated
positive check or the program stops with an error.

The checks include the magic square signs, Pauli shifts, all 112 gate
and bank indices, Choi expansions, a controlled-H prefix with an
entangled reference, 65,536 frame updates, adaptive readout identities
on matrix units, noncommuting projector trees, finite cyclic
register examples, port projector
overlaps, angle enclosures and score bounds. The faulty cases change
the square parity, a Bell bit, gate correction, incoming mask, bank
index, retiring mask, projector completion, cyclic direction, port overlap and signed
score weight. These are finite checks of the mathematical argument.
The dimension-independent inequalities and the quantification over
strategies rely on the written proof.

## Public record

On 2026-12-30 the [live card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009168/)
displayed **Open**, with its own last check dated 2026-12-05.
Public searches of the Physics Commons repository across issue and
pull request titles, bodies and comments returned no matches for
[PC-9168](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-9168%22+in%3Atitle%2Cbody%2Ccomments),
[PC-009168](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-009168%22+in%3Atitle%2Cbody%2Ccomments)
or [PC-0009168](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-0009168%22+in%3Atitle%2Cbody%2Ccomments).
An exact-title search also returned no match. This records the
search scope and cannot establish priority.

