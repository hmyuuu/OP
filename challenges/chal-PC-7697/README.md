# PC-7697 · Which star states pay the penalty?

**Finding.** The card points to a formula that charges the allowed states one energy unit per star. Its prose says those states must be enforced. Following the printed formula produces a ground space of dimension at least 16,776,851 to the power of the number of stars, invalidating the fourfold premise at the dimer endpoint.

[Read the challenge draft](challenge.md) for the proof and proposed replacement. [Sources](sources.md) gives the live links and the 13-card scope. [Audit log](log.md) records the duplicate searches and validation runs.

## Reproduce offline

Use Python 3.8 or newer with only the standard library. Run these commands from this directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_challenge.py
python3 -I -B -S verify_challenge.py | cmp - verification_output.txt
```

The first command runs the proof checks and three negative controls. The comparison is silent on success. The script never downloads data. It enumerates one star and uses the tensor-product argument in the draft for all compatible system sizes.

Each command below must exit with status 1. The optimized modes exit before the calculation.

```sh
python3 -O verify_challenge.py
python3 -OO verify_challenge.py
python3 verify_challenge.py --negative complement
python3 verify_challenge.py --negative omit-penalty
python3 verify_challenge.py --negative supported-word
```

## Limits and publication

The result establishes a discrepancy with the accepted manuscript of Schuch et al. The card’s intended penalty is recoverable from its prose. Proving a uniform spectral gap for a corrected path remains a separate task.

No online submission was made. The draft leaves contributor details, licensing and credit consents to the submitter. The form calls for a redacted session export for autonomous work. This package contains a reproducibility log only. A full session export was outside the authorized filesystem boundary.
