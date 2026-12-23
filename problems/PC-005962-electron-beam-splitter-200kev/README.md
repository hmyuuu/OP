# PC-5962 · Coherent electron splitting at 200 keV

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5962) · Submission #4455 · `pc-intake:revision-1` · **Partial result**

For the fixed 1 nm gratings in [Yang et al., Fig. 4(a,b)](https://arxiv.org/pdf/1808.03363#page=18), the following probabilities refer to incident flux. The first three probability columns sum to one, up to rounding. The last column gives the optimum with exact equality enforced by attenuating the brighter output after the final aperture.

| Material | Passes | Two ports near balance | Inelastic removal | Aperture removal | Two ports after equalization |
|---|---:|---:|---:|---:|---:|
| Amorphous carbon | 50 | 0.722645 | 0.266854 | 0.010501 | 0.722598 |
| Gold | 17 | 0.788473 | 0.180316 | 0.031211 | 0.771557 |

The calculation separates losses at each pass and certifies the exact-balance optimum over all integer counts under that final attenuation constraint. Yang's quoted 55% and 63% apply to near-complete transfer at the later switch. Section 3 of the [proof](proof.md) compares the actual plotted intensities at 50 and 17 passes, including a small mismatch in the carbon crossing.

For the ideal single-pass Raman–Nath pair $(-1,+1)$, the global maximum is 0.677134. This reproduces [van Rens (2019), p. 137, Eqs. (10.29)–(10.30) and accompanying text](https://pure.tue.nl/ws/files/133422586/20190919_van_Rens.pdf#page=154). Near-lossless 200 keV operation and actual coherence remain open experimentally.

## Reproduce offline

[verify_all.py](verify_all.py) uses the Python 3 standard library in a single process and thread. Run from this directory. The two comparisons should be silent, and both runs should end in `STATUS: PASS`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -IS -W error verify_all.py > run1.txt
python3 -B -IS -W error verify_all.py > run2.txt
cmp run1.txt run2.txt
cmp run1.txt verification_output.txt
```

For each row below, run `python3 -B -IS -W error` followed by the indicated arguments. The first three intentionally fail with `NEGATIVE_CONTROL_EXPECTED_FAIL`. The last two must refuse optimized execution.

| Arguments | Expected exit | What the verifier rejects |
|---|---:|---|
| `verify_all.py --negative-control-loss` | 1 | Old attenuation-only allocation, even though it conserves total flux |
| `verify_all.py --negative-control` | 1 | At least 99% gold throughput at 17 passes |
| `verify_all.py --negative-control-grid` | 1 | Treating 1.8412 as the exact maximizing modulation |
| `-O verify_all.py` | 2 | Optimization level 1 |
| `-OO verify_all.py` | 2 | Optimization level 2 |

The [positive transcript](verification_output.txt) contains only standard output from a successful run. The [verification log](log.md) records source checks and test results. [REVISION_NOTES.md](REVISION_NOTES.md) contains the proposed issue text and reply.
