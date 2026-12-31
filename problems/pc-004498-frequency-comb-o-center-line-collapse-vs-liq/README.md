# PC-4498: the O-center is comb-dark at 150 K because its line collapses, not because it must be quenched

**Type: Partial Result** (conditional refutation of light-induced quenching as the necessary cause; no new experiment)

**Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Result

- The only published full-range comb scan among the cited experiments was taken with the crystal at 150(1) K.
- At that temperature, fluorine hops broaden the O-center line to about 100 MHz. The comb spacing is 75 MHz.
- The comb folds the line into a flat pedestal of about 1.0 count/s. A certified bound limits its structure to 18 % (0.18 count/s). The scan scatter is 1.85 counts/s.
- So the O-center is invisible with zero quenching. The missing signal is not evidence for quenching.
- The other two comb experiments scanned D-center lines only. The O line was at least 8.6 MHz away, modulo the comb spacing.
- Quenching alone fits less well. With rates from the same crystal, a 1 MHz line would still show at 13 sigma (4.6 sigma in the worst single stress test). With rates from crystal C10 it would show at 6.2 sigma, but only 2.3 sigma under stress. That case is not closed.
- Test: warm the crystal to 293 K and scan f_rep - 75 054 000 Hz = 8.22 to 8.27 Hz. Collapse predicts that the O line appears on warming. Quenching predicts the opposite temperature trend.

## Method

1. Exact alias map of all lines modulo f_rep. It reproduces the four strong published peaks.
2. Stochastic Liouville model of the hopping O-center, folded by the comb. The bound uses fixed-point arithmetic with explicit error control.
3. Exact least-squares limit at the O position, from data points read out of the published vector figure.
4. Rate-equation budget for quenching, scaled from published lifetimes, with stress tests.

## Main dependencies and gaps

- The result depends on the hop rate in arXiv:2612.15403, a recent preprint.
- It depends on the stated crystal temperature of 150 K.
- The quenching rates are scaled between crystals and beam sizes.
- The decisive experiment has not been done.

`proof.md` gives the proofs, all inputs, the full gap list and the references.

## Files and reproduction

- `proof.md`: full argument
- `verify_all.py`: verifier (Python standard library only, no network, one thread, about 15 s)
- `verification_output.txt`: exact output

```
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py > out.txt
cmp out.txt verification_output.txt
```

The verifier has 8 negative controls. Each one changes an input and must break a claim.

## Sources

arXiv: 2406.18719, 2409.11590, 2507.01180, 2604.16640, 2612.15403, 2612.12630, 2509.00041, 2412.12339. Thesis: F. Schaden, TU Wien 2026.

This work was prepared with AI assistance.
