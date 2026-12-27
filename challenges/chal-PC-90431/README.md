# PC-90431 · Offline challenge packet

**Proposed issue title**

[Challenge] PC-90431: No finite constant gives the stated upper bound uniformly in the error tolerance

**Finding.** The first bullet of [Best known result](https://openrsi.foundation/openrsi-physics/commons/p/PC-090431/) asserts a finite-block upper bound for every tolerance. Two identical maximally mixed qubit hypotheses force the constant to be at least $t^2$ for every positive integer $t$, already at block length two. The proposed edit restores a fixed-tolerance asymptotic statement. The card’s square-root question and the accepted solution are outside this challenge.

## Files

| File | Purpose |
| --- | --- |
| [challenge.md](challenge.md) | Issue-form draft, proof, PDF quotations, proposed edit and non-sensitivity check |
| [verify_challenge.py](verify_challenge.py) | Standalone exact verifier and three negative controls |
| [verification_output.txt](verification_output.txt) | Unedited stdout from the successful run |
| [sources.md](sources.md) | Live card, direct PDF links, publication dates, page references and hashes |
| [log.md](log.md) | Screening scope, all-state duplicate searches and redacted tool and test results |

## Reproduce offline

From this directory, with Python 3 and no third-party packages, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py
python3 -I -B -S verify_challenge.py | cmp - verification_output.txt
```

The first command prints the exact certificate, rejects three invalid cases internally and exits 0. The comparison is silent on a byte-for-byte match. To exercise each refusal separately, run the commands below one at a time. Each should exit 1.

```sh
python3 -I -B -S -O verify_challenge.py
python3 -I -B -S -OO verify_challenge.py
python3 -I -B -S verify_challenge.py --negative-control underaccept
python3 -I -B -S verify_challenge.py --negative-control nonoptimal
python3 -I -B -S verify_challenge.py --negative-control equality
```

## Review status

No issue was posted. The draft leaves all confirmations, license acceptance and credit choices unchecked for the contributor. The AI activity record is partial. The broader screen encountered inaccessible PDFs outside this finding. The counterexample, its source check and its reproduction do not depend on any inaccessible paper.
