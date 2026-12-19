# Can four nonbinary quantum measurements be algebraically fourfold unbiased?

- **Author:** Huai-Ming Yu · Independent researcher · [hmyuuu](https://github.com/hmyuuu)
- **Type:** OpenRSI Physics Commons · New problem (`arXiv:2609.20728v1`) · 19 December 2026

Four measurements are known for which every triple obeys the stronger, ordered-product form of unbiasedness. The open question is whether the four measurements together can obey it for **some** common outcome count above two and some finite rank. The [proposal](proposal.md) gives the exact identity and the source. For four settings the maximum achievable order is either three or four.

| File | Contents |
| --- | --- |
| [proposal.md](proposal.md) | Issue title and the six requested scientific fields, in form order |
| [sources.md](sources.md) | Versioned sources, page references and scope of the later three-setting work |
| [pilot.md](pilot.md) | Supporting obstruction for four-outcome triples from Theorem 7 and the fourth-moment calculation |
| [verify_all.py](verify_all.py) | Standalone exact reference checks, Gram determinants and candidate validation |
| [crosscheck.py](crosscheck.py) | Optional independent rank check by direct matrix products modulo 101 |
| [verification_output.txt](verification_output.txt) | Recorded checks, expected failures and exit statuses |
| [log.md](log.md) | Search record, near matches, scope and verification history |
| [trace/](trace/) | Sanitized timestamped AI research trajectory |

## Reproduce

Run in this directory with Python 3 and its standard library. The main script uses no files in its default mode. Run without optimization. The checker is offline and uses no third-party packages. Tested with CPython 3.14.7.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py
python3 -B -IS -W error crosscheck.py
```

Both commands exit 0 and end in `PASS`. The main program checks all 192 pair and 768 triple identities for Appendix C, Eq. (C3), computes all 256 fourth moments, and verifies a binary fourfold positive control outside the proposed domain. It checks the four full-rank linear maps of the [pilot](pilot.md). A pass certifies the checks in the package. The general existence question remains open.

Run the negative control separately. It exits **1** after passing all pair and triple checks and failing the first fourfold test.

```sh
python3 -B -IS -W error verify_all.py --fail-control
```

## Check a candidate

```sh
python3 -B -IS -W error verify_all.py --candidate witness.json
```

The input is a JSON object with exactly two keys.

- `denominator` is a positive integer $D$.
- `settings` is an array with shape `[4][n][d][d][2]`. The indices are setting, outcome, row, column and real or imaginary component. Each final pair `[u,v]` consists of integers representing $(u+iv)/D$. The script infers $n\ge 3$, $d$ and $r=d/n$. Diagnostics use zero-based indices.

To obtain a fully populated input example, run the first command below. The second command intentionally rejects the paper's triple-wise example as a fourfold witness.

```sh
python3 -B -IS -W error verify_all.py --example > example.json
python3 -B -IS -W error verify_all.py --candidate example.json
```

The candidate path checks projectivity, rank, within-setting orthogonality and completeness, followed by orders two, three and four. For order $k$, the left side has $k+1$ matrix factors. After clearing denominators, multiply the sum of numerator products by $n^{k-1}$ and compare with $(k-1)!D^k$ times the anchor numerator. There is no tolerance. A valid witness exits 0 with `PASS`. Invalid inputs or a failed identity exit nonzero.

This input format covers Gaussian rationals. A proof or construction using other exact numbers needs its own verification. Nonexistence for all finite dimensions and outcome counts requires a general argument. The [pilot](pilot.md) only covers the stated family.
