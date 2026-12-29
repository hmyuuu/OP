# PC-11611 · Implications between the Boolean and permutation dense-oracle conjectures

**Full Solution to the implication question** · [Physics Commons PC-011611](https://openrsi.foundation/openrsi-physics/commons/p/PC-011611/)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Answer

**Yes. The full Boolean conjecture implies the full permutation conjecture.** The proof covers correlated tuples of unequal sizes and coherent access to both directions. It imposes no restriction on query adaptivity.

In fact the permutation conjecture, even for one permutation, is equivalent to a Boolean bound allowing a polynomial factor in the logarithm of the table length. The proof leaves open whether this factor can be removed in the reverse implication. Both results are conditional implications. They do not establish either pseudorandomness conjecture unconditionally.

For $M=\sum_i N_i$ and $L=\lceil\log_2(2M)\rceil$, a Boolean bound $C T^a\delta^b$ gives a permutation bound
$$
C' T^a L^{9a+2b+2}\delta^{\min(b,1/2)}
$$
for $T\ge1$. For fixed component count, $L$ is at most a constant plus the largest $\log_2 N_i$.

## Reading the proof

[proof.md](proof.md) contains the full argument. Its central estimate is Lemma 5. The random bits encode edge clocks of a shuffle. Prescribing bits can affect every ring on a touched edge. Lemma 5 controls the effect of prescribing whole clocks, which is enough for all bit patterns simultaneously.

| Section | What to check |
| --- | --- |
| 1 | Conjectures, quantitative statement and the decoder guarantee |
| 2–3 | Graph pruning after pinning positions and the entropy bound on the remaining graph |
| 4 | The maximum over restrictions, the cost of pins and the cancellation in (10)–(13) |
| 5–6 | Change of measure, finite bit prefixes and a common success event for every address |
| 7 | Quantum query simulation bound and the two extreme density ranges |
| 8 | Exact orientation encoding for the converse with a logarithmic size factor |

The decoder is a query-complexity construction. It may use arbitrary computation between probes, including hardwired graphs. Its constants are large. It requires no computationally efficient sampler for the given dense law.

## Reproduce the checks

Run in the directory containing the four files with Python 3.10 or later.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

To check the reference output byte for byte on a shell supporting pipelines, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

[verify_all.py](verify_all.py) runs single-threaded with the standard library and no network, input files or random sampling. [verification_output.txt](verification_output.txt) is its exact stdout. A successful comparison is silent.

The checks use integers, rational numbers and explicit series remainders. They cover the constants for $2\le L\le256$, a graph where pruning is necessary, the capped penalty, and active restrictions on $S_3\times S_2$. The clock checks enclose the transition probabilities by truncating the Poisson series and compare the resulting parity bias with an independent exponential formula. A separate eight-bit schedule model tests every bit prescription. The reverse test exhausts all permutations of six positions and every forward and inverse partial assignment.

Eight deliberately invalid variants must each fail for a specified reason. They change the prefix precision, graph neighborhood, saturation threshold, joint law, prescribed swaps, trace direction, bit weighting or orientation law. The verifier exits unsuccessfully if a variant passes or fails for a different reason. These finite audits check the construction and calculations. The proof of the general result is mathematical.

## Public context

The implication and single-permutation questions are posed in [*QMA vs. QCMA and Pseudorandomness*, §1.6, questions 1 and 2](https://arxiv.org/pdf/2411.14416#page=9). The definitions here follow the linked card. A public [Physics Commons issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-011611%22) on 2026-12-30, also checked with PC-11611, PC-0011611 and the title, found no competing submission for this card. The numerical issue match [#11611](https://github.com/OpenRSI-Foundation/physics-commons/issues/11611) concerns PC-816. This search does not establish priority.
