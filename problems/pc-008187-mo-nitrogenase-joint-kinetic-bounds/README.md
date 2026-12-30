# Joint kinetic limits on N₂ capture and N–N cleavage in Mo-nitrogenase

**Partial Result** for [Physics Commons PC-8187 (PC-008187)](https://openrsi.foundation/openrsi-physics/commons/p/PC-008187/) · 30 December 2026

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

Both reactions have to fit into the time available on the same cofactor. The [published ammonia measurements at five temperatures](https://pmc-oa-opendata.s3.amazonaws.com/PMC13812686.1/mmc1.pdf) turn this observation into a joint test of two proposed forward rates. At 20 °C the central data allow **3.1746 seconds per N₂ per cofactor** for the entire cycle. For a route carrying all productive flux, the two reciprocal rates together must fit within that time.

* **Constant effective barriers.** Passing the 20 °C test is necessary and sufficient to pass all five total-time inequalities. Two equal barriers must each be at most about **17.420 kcal/mol**. For the most favorable nominal potential barriers, even lowerings of 8 and 14 kcal/mol would allow the pair to carry at most 36.94% of productive flux at 20 °C.
* **Temperature dependence.** If neither effective barrier increases from 20 to 50 °C, the time required for one passage through each step can occupy at most **26.19%** of the 50 °C cycle. With the stronger hypothesis that the effective activation enthalpies retain floors of 26 and 32 kcal/mol, the central data require 50 °C rates of at least **21.88 and 68.35 s⁻¹**, respectively. Even a pair of 30 and 100 s⁻¹ then fails the joint test.
* **Unknown constant activation enthalpies.** The largest fraction of turnover time that two fixed-parameter Eyring waits can explain at every measured temperature is **91.062%** to three decimal places. A proof by zero counting and an explicit feasible pair certify the optimum. A second certificate covers an arbitrary positive distribution of serial waits with enthalpies in [0,36] kcal/mol.

The analysis also tests a stricter model that reserves time for electron delivery. The [main article, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13812686/#tbl1) and its supplement imply different 30 °C argon electron rates, 20.1 and 20.90 s⁻¹ per protein. Both readings are carried through separately. The main bounds above use only ammonia. The uncertainty tests vary the printed data within boxes and make no probability claims.

**What remains unresolved.** These are bounds on corrected rates. No in-enzyme free energies or transmission coefficients were calculated. A sufficiently fast pair passes all the time constraints, and the data alone cannot decide whether the proposed path is used. Time left unexplained by the two reactions can belong to other parts of the cycle.

## Materials and verification

* [proof.md](proof.md) gives the source data, assumptions, derivations, numerical witnesses and limitations. Sections 2–4 test candidate rates, section 5 examines electron delivery and section 6 proves the global bounds.
* [verify_all.py](verify_all.py) is an offline, single-threaded Python standard-library verifier. It uses rational intervals and checks eight deliberately invalid mutations. No downloads, other files or fitted optimizer are needed.
* [verification_output.txt](verification_output.txt) contains the complete standard output. To check it byte for byte from this directory, run

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py | cmp - verification_output.txt
```

The verifier labels total time as C, the supplementary-data residual as S and the main-table residual as M. In the exact-fit tests, 2 denotes two waits and 3 denotes the continuum bound certified by a three-mass witness. The eight REJECT lines are expected. The analytic proof and transcription of measurements require human review.

## Scope of the contribution

The [complete-cycle proposal, §7.3](https://doi.org/10.1002/cbic.70429) already identifies the barrier discrepancy. The [temperature study](https://doi.org/10.1016/j.jbc.2026.113663) reports overall scaling in a mixed kinetic regime. The contribution here is the joint feasible region, the sharp five-temperature limits and the measured-data sensitivity needed to distinguish throughput from attribution of the delay.

On 30 December 2026 the live card was open. Searches of [the public issue repository](https://github.com/OpenRSI-Foundation/physics-commons/issues) for PC-8187, PC-08187 and PC-008187, including comments, found no competing result on this card. The middle spelling matched an unrelated reference in issue 13135. A topic search found [issue 13078 on PC-8188](https://github.com/OpenRSI-Foundation/physics-commons/issues/13078), which studies tunneling using reaction-path models. This analysis uses none of its inferred rates. The searches do not establish priority over all unpublished or unindexed work.
