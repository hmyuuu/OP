# PC-15463: photon budgets of the quoted success rates

The card says existing schemes reach the minimum of d − 2 auxiliary photons. For odd d, the cited 2025 scheme uses d − 1. The quoted values 1/6 (d = 3) and 1/15 (d = 5) therefore cost two and four photons, not one and three.

| File | Content |
|---|---|
| `challenge.md` | Text for the GitHub challenge form |
| `verify_challenge.py` | Exact and numerical checks, standard library only |
| `verification_output.txt` | Output of the script |
| `sources.md` | Card text, paper locations, duplicate search |
| `log.md` | Redacted activity log |

## Reproduce

No network access or packages are needed. The run takes about two seconds on one thread (Python 3.10 or later).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IBS verify_challenge.py > /tmp/out.txt
diff /tmp/out.txt verification_output.txt && echo identical
```

## What is checked

- **Exact:** success probability, photon count and validity of every accepted record for (d, D) = (3,4), (4,4), (5,6). Also 1/81 and 1/9 for the one-photon qutrit scheme.
- **Double precision:** the five qutrit entries of Table IV in arXiv:2505.16816.
- **Negative controls:** an ancilla with a missing term, an ancilla with a missing photon, and the literal reading of the card. Each fails as expected.

## Limits

- The checks concern the published schemes. They do not bound the best possible success probability at any photon number.
- The value 2/25 from solution #7405 is quoted and was not re-derived.

The licence and credit-consent boxes in `challenge.md` are left open for the contributor.

STATUS: READY_TO_CHALLENGE
