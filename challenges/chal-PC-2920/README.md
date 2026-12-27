# CHAL-0020 · PC-2920

**The coherent benchmark is underspecified.** An entangled source and a coherent source give identical photon-count distributions in a lossy two-frequency interferometer. Two locally calibrated ways of combining the same counts give a strict error gap over a finite interval. Exchanging the processing reverses the comparison.

The proposed correction requires a common risk and optimization of the coherent benchmark. This is a statement challenge. It makes no claim to have solved the ranging problem or found a flaw in solution #6635.

## Materials

| File | Purpose |
| --- | --- |
| [challenge.md](challenge.md) | Draft with the ten issue-form fields, optical construction and proof |
| [sources.md](sources.md) | Pinned listing, primary PDFs, dates and duplicate checks |
| [log.md](log.md) | Redacted audit record and scope of verification |
| [verify_challenge.py](verify_challenge.py) | Offline checks using integers and rational numbers |
| [verification_output.txt](verification_output.txt) | Output from the verified run |

## Reproduce

From this directory, using Python 3 and its standard library, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -I -B -S verify_challenge.py
```

The last line should be `PASS`. The script verifies 572 photon-count probabilities in fixed input sectors at one delay and one loss setting. It also checks the rational bound over the entire stated rectangle. The proof in the draft covers arbitrary photon numbers by number conservation.

## Release notes

No issue was posted. The required publication agreement and optional credit permissions remain unchecked for the contributor. The AI record is a redacted summary, without a full session export. No private test or hidden answer was accessed.
