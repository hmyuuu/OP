# OP-0085 · When can four Pauli settings fail?

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

**Partial result.** If a stabilizer state on $n$ qubits needs five or more Pauli settings, every single setting reads at most $n-13$ independent stabilizers. This holds for all $n$.

On **18 qubits**, a state needing five settings must have maximum setting rank exactly five and minimum nonidentity stabilizer weight between five and eight. In particular a weight-four stabilizer rules it out. A weight-five stabilizer gives a further test. Measuring its support along its own letters must leave one of the 1,194 certified 13-qubit candidates up to local axes and permutations.

The verifier independently establishes that four settings suffice through 17 qubits. The proposal's interval $18\le n_5\le29$ remains unchanged. The existence question on 18–28 qubits is open in this work.

## Reproduce the checks

Use Python 3.10 or newer with the standard library. Keep `certificates.zip` next to `verify_all.py`. The program reads the archive directly.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
```

A successful run exits with status zero after rejecting all 11 negative controls. The recorded run used Python 3.14.7 and took about 144 seconds on the test machine. The checks are deterministic and single-threaded. They require no network connection, external class database, package installation or compilation.

| File | Purpose |
|---|---|
| [proof.md](proof.md) | Theorems, lifting arguments, finite reductions and archive specification |
| [verify_all.py](verify_all.py) | Independent exact verifier |
| [certificates.zip](certificates.zip) | Graph lists, binary witnesses, local equivalences and setting families |
| [verification_output.txt](verification_output.txt) | Standard output of the full run |

## How the result is certified

The verifier counts labelled stabilizer subspaces to establish completeness of the connected lists through 11 sites. It checks covers of all connected extensions through 12 sites and rank witnesses through 15 sites. For the general theorem it tests one added site at a time on ten possible residual graphs. For the 18-qubit weight-four exclusion it checks families of settings that cover every ordered triple of neighbourhoods on each required 14-site representative.

The original problem materials supply the six reserved graph labels and the earlier bounds. The 29-qubit Paley result is cited as background and is outside this verifier. The archive contains only data. C and Python searches were used to discover witnesses, and the acceptance tests use direct binary linear algebra and exhaustive finite checks.
