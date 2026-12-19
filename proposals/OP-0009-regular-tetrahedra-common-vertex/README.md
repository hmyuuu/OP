# How many regular tetrahedra can share one vertex?

**OP-0009 · Local proposal · 19 December 2026**

Two 2026 preprints leave the maximum at **20, 21 or 22**. The [draft issue](proposal.md) asks for the exact integer. The local verifier independently constructs 20 unit-edge tetrahedra and checks the area ceiling of 22. It makes no claim about the feasibility of 21 or 22.

| File | Purpose |
| --- | --- |
| [proposal.md](proposal.md) | Issue title followed by the fields of the Physics Commons problem form |
| [sources.md](sources.md) | Primary PDF locations, status evidence and derivations |
| [log.md](log.md) | Literature searches, live duplicate audit and development notes |
| [verify_all.py](verify_all.py) | Self-contained checker, certificate generator and rejection tests |
| [verification_output.txt](verification_output.txt) | Unedited standard output from the default run |

## Reproduce the checks

Use Python 3.8 or later. No packages, data files, network access or random seeds are needed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B verify_all.py
python3 -B verify_all.py | diff -u verification_output.txt -
python3 -B verify_all.py --emit | python3 -B verify_all.py --check
```

The first command after the export checks the construction, all 190 pairs, a shared-face example, the area bound and 15 negative controls. Each `REJECT` line reports an expected failure. A missed rejection or a rejection for the wrong reason stops the run with an error. A successful comparison prints nothing.

## Check a candidate

Run `python3 -B verify_all.py --check < candidate.json`. The checker reads exactly one JSON object with two keys.

- `n` is an integer from 20 through 22.
- `cones` is an array of exactly `n` triples. Each triple lists three vectors, each an array of three signed integers. Decimal literals, booleans, duplicate keys and extra fields are rejected.

A single example triple is `[[1,16,25],[16,25,1],[25,1,16]]`. Within one triple the three squared lengths must equal the same positive integer $q$, and every distinct pair must have dot product $q/2$. Dividing by $\sqrt q$ gives the three unit-edge endpoints of the tetrahedron whose fourth vertex is the origin. Each triple can have its own $q$. The command `--emit` prints a complete, valid example with 20 triples.

A successful candidate run certifies $M\ge n$. Combined with the area bound, a valid 22-piece example would settle the problem. A 21-piece example would still leave 22 to exclude. The input format covers only a class of exact constructions. A valid solution can use other exact coordinates, certified existence proofs or unrestricted exclusion arguments. The checker cannot certify global infeasibility.

## Exact construction

Take the following two triples as rows of vectors.

```text
A = (1,16,25)     (16,25,1)      (25,1,16)
B = (20,263,447)  (21,-256,451)  (437,3,280)
```

Apply all eight independent coordinate sign choices to A. Apply all four sign choices on the first and third coordinates to B, followed by each of the three cyclic coordinate shifts. Each transformation acts on all three vectors of the same triple. This gives $8+4\cdot3=20$ tetrahedra. The squared lengths are $882$ and $269378$. The checker finds strict separation away from the common vertex for every pair. [The derivations](sources.md#independent-checks) explain why the integer tests suffice.

## Draft status

The [official form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) requires a contributor and personal declarations for submission. The draft leaves identity and consent to the contributor. No issue, public materials or trajectory were posted. [The log](log.md) records the searches and computations. It is a summary, separate from a full session export.
