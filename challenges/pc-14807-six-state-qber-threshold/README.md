# CHAL-0027 · PC-14807

**Recommendation: challenge the upper bound in the record line.** The card says the one-way QBER threshold of six-state QKD obeys e\* ≤ 0.1623. The attack it cites only proves e\* ≤ 0.1624346.

| Source | Upper bound printed | Supported by the attack? |
|---|---:|---|
| PC-14807, from the 2005 PRL | 0.1623 | No |
| Same authors, longer 2005 PRA | 0.163 | Yes |
| Exact value derived here | 0.1624345647… | Yes, and it is optimal for per-copy measurements |

At QBER 0.1623 the attack leaves at least 9.23e-6 bits of classical one-way rate per sifted bit. No other per-copy measurement by Eve brings it to zero.

**Size of the defect.** The shift is 0.00013 in QBER. The case rests on an exact proof and on two of the card's own sources disagreeing. It does not rest on a large numerical change.

**Limits.** This does not show that key is secure at 0.1623. A collective attack could still prove a bound below 0.1623. The lower bound 0.14593 is not challenged.

## Files

- [challenge.md](challenge.md): draft in the GitHub form layout
- [sources.md](sources.md): card text, paper passages, duplicate searches
- [log.md](log.md): redacted record of the work
- [verify_challenge.py](verify_challenge.py) and [verification_output.txt](verification_output.txt)

## Reproduce

Python 3.9 or later, standard library only, single thread, well under a minute.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -IBS verify_challenge.py | diff -u verification_output.txt -
```

The command prints nothing when the output matches. Threshold and rate signs use exact fractions. Four negative controls must be rejected, including the card's own claim. Running with `-O` is refused.

## Before posting

Nothing has been posted. The contributor must decide on the license box and the two credit boxes, which are left unchecked. The challenge type uses the form's "record line is wrong" option, whose wording also mentions missed or late results. Neither of those applies here.

STATUS: READY_TO_CHALLENGE
