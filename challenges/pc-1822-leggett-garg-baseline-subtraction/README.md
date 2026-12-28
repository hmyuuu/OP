# CHAL-0033 · PC-1822

**Recommendation: challenge the definition of the current correlator.** The card defines a detector current with a baseline $I_0$. It then gives an autocorrelation formula that is true only after $I_0$ is subtracted, and it never says to subtract it. The paper that poses the problem does subtract it, in Eq. (52).

As written, a signal that never changes, read by a detector that never disturbs it, violates the card's Leggett–Garg inequality. All values below are divided by the bound $(\Delta I/2)^2$, at $I_0=10\,\Delta I$.

| Case | Raw current (card) | Baseline subtracted (source) |
|---|---:|---:|
| Bound for macrorealism | 1 | 1 |
| Constant $Q=+1$, no back-action | **441** | 1 |
| Quantum oscillation, $\cos\Omega\tau=1/2$, weak coupling | 401.5 | **1.5** |

With the source definition, only the quantum case violates the bound. With the card's wording both do, and the constant signal scores higher. For $`|I_0/\Delta I|>(1+\sqrt{37})/6\approx1.18`$ every macrorealist history violates it.

The fix is one sentence. The open question stays the same.

- [challenge.md](challenge.md): the draft issue
- [sources.md](sources.md): equations, versions, dates, checksums and duplicate searches
- [log.md](log.md): what was done, including rejected candidates
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt): exact checks

## Reproduce offline

Python 3.9 or later. Standard library only, one thread, about two seconds.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -IBS verify_challenge.py                       # exit 0
python3 -IBS verify_challenge.py | diff -u verification_output.txt -
python3 -IBS verify_challenge.py --mutate omit-baseline  # exit 1
```

The other mutations are `subtract-baseline`, `threshold` and `discriminates`. Each must exit 1. `--card FILE` also checks a saved copy of the [card JSON](https://openrsi.foundation/openrsi-physics/data/records/PC-001822.json) for the quoted text.

## Likely objection

A reader may say that "autocorrelation" already implies a subtraction. The usual implied subtraction is the measured mean, and that gives $G-\langle Q\rangle^2$, which is not the card's formula either. Only subtracting $I_0$ gives it.

## Before posting

Nothing has been posted. The license box and both credit boxes in `challenge.md` are unticked, because the contributor must decide those personally. The form requires the license box.

STATUS: READY_TO_CHALLENGE
