# Exact ground-state hits and limits of local repair on Sidon-28

**Partial Result · [PC-8347 (PC-008347)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008347/)**

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## What was established

On the public [Jülich D-Wave archive](https://github.com/ml-uhh/qubo-benchmark/tree/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/results/s28-qac), **113 of 126** returned configurations at 142 spins have exactly minimum energy. At **473 through 1,322 spins, all 873 valid returns provably miss**. The small endpoint uses exact elimination on every instance. A strictly better explicit configuration suffices to rule out a hit at the large endpoint. All energies use the Ising bonds before QUBO translation.

The large-size obstruction persists even with considerable freedom to repair a returned sample. On **all 747 valid returns at 586 spins and above**, no path of single-spin flips, of any length or order, reaches any ground state if each step increases normalized energy by at most \(1/14\). Ties and repeated flips are allowed. At 1,151 and 1,322 spins the exclusion holds even at \(8/14\) per step. It applies to the one retained vector, with no claim about repairing other reads from the same call.

The certificates also strictly improve **341** of the archive's classical reference objectives. Five improvements break reported device/classical ties. This matters when scoring zero-tolerance success. The witnesses can use the device return as a starting point and have no associated standalone classical runtime.

## What this means for scaling

The [archived solver wrapper](https://github.com/ml-uhh/qubo-benchmark/blob/68ab9f51e4af928088cf1bccd57a6c25fa68bcac/benchmark/solvers.py) requests 1,000 reads using automatic embedding and keeps one minimum-energy sample. This is a separate fixed protocol on the logical problems. Its records do not identify an optimized anneal duration or supply the original error-corrected read stream.

Subject to the sampling model in [the proof](proof.md#5-from-one-batch-per-instance-to-median-restart-cost), the simultaneous confidence bounds for median calls to 99% success are as follows. Each call is a fresh batch. The bounds tolerate dropping any one of 126 indices per size and leave nine missing returns at the largest size unconstrained.

| Spins | Raw median calls | Also valid with best-so-far single-spin repair |
|---|---:|---|
| 142 | ≤ 5 | Any repair retaining the input as a candidate |
| 473 | ≥ 47 | Raw bound only |
| 586 | ≥ 47 | Per-step increase ≤ 1/14 |
| 707, 843, 991 | ≥ 47 | Per-step increase ≤ 4/14 |
| 1,151 | ≥ 47 | Per-step increase ≤ 8/14 |
| 1,322 | ≥ 41 | Per-step increase ≤ 8/14 |

The familywise error bound is below 0.009 under independent, representative batch sampling. No independence among the 1,000 reads of a batch is required. With constant anneal cost per batch the endpoint growth is at least **8.2-fold**. For full device time multiply this floor by the ratio of the large to small per-batch device costs, or use cost bounds as in section 6 of the proof. Actual full-device costs and the sampling assumptions cannot be recovered from these files. A stronger joint bound constrains the harmonic mean of the large-size medians.

**The optimized quantum versus classical growth comparison remains open under both clocks.** The archive supplies neither a QAC duration sweep nor matched tuned zero-tolerance parallel tempering with isoenergetic cluster moves and simulated bifurcation. None of the conclusions transfers automatically to an optimized solver. The 126-index panel is fixed by the linked archive. The cited comparison paper describes 125 per size. The proof does not assume a particular omitted index or a confirmed byte match with that experiment.

## Reproduction

Use Python 3.10 or later, from the directory containing the four files.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

[verify_all.py](verify_all.py) is self-contained, single-threaded and offline. It embeds the bonds, original record bytes, comparison CSV and integer flip sets. It reads the record format as inert bytes. It never unpickles objects. The verifier reconstructs the energies, solves all 126 smallest instances, maximizes the possible improvement in each repair region, checks the statistical inequalities, and requires eight deliberately corrupted claims or inputs to fail. [verification_output.txt](verification_output.txt) contains the command's exact stdout, including every small-size ground energy.

[proof.md](proof.md) gives the definitions, numbers at all 11 sizes, proof, protocol limits, references and data format. The archive and the public problem status were checked on 2026-12-30. No result has been submitted or posted.
