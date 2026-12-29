# PC-15301 · Can QMA-hard local Hamiltonians satisfy computational ETH at low energy?

**Partial result** · [Proof and exact hypotheses](proof.md)

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

For the unamplified two-copy energy test, the promise asks one Gaussian draw to reproduce the acceptance probability to negligible error on **every** window input, with high probability over that draw. Under the absolute-change reading, this is impossible for a non-clustered window containing two or more states when the angle satisfies $0<t\le f/100$, the lower envelope is $0<f\le1/2$, both are at least inverse polynomial, and polynomially many operators are sampled independently. As $m$ grows, the probability of uniform error $o(t^2f^2/\sqrt m)$ tends to zero. The bound allows arbitrary leakage through the energy filter.

* Theorem 1 uses two draws and independent swaps to cancel the quadratic terms in the probability difference. Theorem 2 gives an exponentially small exception bound in large windows even for jointly chosen exterior entries.
* Section 5 extends the two-sided obstruction through $t=\pi/4$ under diagonal matching and sufficient filter precision. It also treats the signed inequality printed in the paper, which can hold even when absolute changes are large.
* Theorem 3 gives a finite, singleton-allowed promise that is **UniqueQMA-complete**. QMA-hardness in that regime is equivalent to equality of QMA and UniqueQMA under deterministic polynomial-time many-one reductions.

The general card remains open. In particular the proof does not settle the classes' equality or a constant-error version. Section 1 explains how infeasible Gaussian draws are counted.

## Reproduction

Run with Python 3 from the directory containing the files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The single-threaded verifier has no network or data-file inputs. It uses integer, rational, Gaussian rational and rigorous interval calculations. It checks constants, exact two-copy identities including leakage, probability estimates, a realignment example, clock spectra and energy margins. Ten intentionally incorrect variants must fail. These finite checks complement the general proofs. [Recorded stdout](verification_output.txt) is byte-identical to a repeat run.

## Public record

On 2026-12-29 UTC the [live Physics Commons card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015301/) displayed PC-15301 as provisionally open (E1), last checked 2026-12-19. It cited the [ITCS 2026 paper](https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/LIPIcs.ITCS.2026.10/LIPIcs.ITCS.2026.10.pdf) for the question and prior progress.

The [public repository](https://github.com/OpenRSI-Foundation/physics-commons) returned zero matches for each of [PC-15301](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20in%3Atitle%2Cbody%2Ccomments%20%22PC-15301%22), [PC-015301](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20in%3Atitle%2Cbody%2Ccomments%20%22PC-015301%22), [PC-0015301](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20in%3Atitle%2Cbody%2Ccomments%20%22PC-0015301%22) and [“computational ETH”](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20in%3Atitle%2Cbody%2Ccomments%20%22computational%20ETH%22) on that date. The queries covered titles, bodies and comments of open and closed issues and pull requests. GitHub marked all four searches complete. This check covers only records indexed under those terms at the time.
